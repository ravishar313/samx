//! Google Cloud Storage (`gs://bucket/object`) resolution and OAuth2 authentication.
//!
//! Authentication order:
//! 1. `GCS_OAUTH_TOKEN` / `GOOGLE_OAUTH_ACCESS_TOKEN`
//! 2. `GOOGLE_APPLICATION_CREDENTIALS` JSON (`service_account` RS256 JWT or `authorized_user`)
//! 3. Application Default Credentials (`~/.config/gcloud/application_default_credentials.json`)
//! 4. GCE metadata server (unless `GCE_METADATA_DISABLED` is truthy)
//! 5. Anonymous request (public buckets)

use std::io::{self, Read};
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use base64::Engine;
use base64::engine::general_purpose::{STANDARD, URL_SAFE_NO_PAD};
use ring::rand::SystemRandom;
use ring::signature::{RSA_PKCS1_SHA256, RsaKeyPair};

use super::json::Json;
use super::{agent, env_nonempty, env_truthy, home_dir, metadata_agent, percent_encode};

const GCS_SCOPE: &str = "https://www.googleapis.com/auth/devstorage.read_only";
const DEFAULT_TOKEN_URI: &str = "https://oauth2.googleapis.com/token";

struct CachedToken {
    source: String,
    token: String,
    expires_at: Instant,
}

static TOKEN_CACHE: OnceLock<Mutex<Option<CachedToken>>> = OnceLock::new();

pub(super) fn parse_gs_url(url: &str) -> io::Result<(&str, &str)> {
    let rest = url.strip_prefix("gs://").ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, format!("not a GCS URL: {url}"))
    })?;
    let no_q = rest.split_once('?').map_or(rest, |(p, _)| p);
    let (bucket, object) = no_q.split_once('/').unwrap_or((no_q, ""));
    if bucket.is_empty() || object.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("GCS URL must include bucket and object: {url}"),
        ));
    }
    Ok((bucket, object))
}

fn endpoint() -> String {
    if let Some(ep) =
        env_nonempty("GCS_ENDPOINT_URL").or_else(|| env_nonempty("STORAGE_EMULATOR_HOST"))
    {
        let ep = ep.trim_end_matches('/');
        if ep.starts_with("http://") || ep.starts_with("https://") {
            ep.to_string()
        } else {
            format!("http://{ep}")
        }
    } else {
        "https://storage.googleapis.com".to_string()
    }
}

fn json_escape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for c in s.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            '\t' => out.push_str("\\t"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out
}

fn decode_pem_pkcs8(pem: &str) -> io::Result<Vec<u8>> {
    let mut b64 = String::with_capacity(pem.len());
    let mut inside = false;
    for line in pem.lines() {
        let l = line.trim();
        if l.starts_with("-----BEGIN ") && l.ends_with("PRIVATE KEY-----") {
            inside = true;
            continue;
        }
        if l.starts_with("-----END ") && l.ends_with("PRIVATE KEY-----") {
            break;
        }
        if inside {
            b64.push_str(l);
        }
    }
    if b64.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing PEM private key block in GCS credentials",
        ));
    }
    STANDARD.decode(b64.as_bytes()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid base64 in GCS private key",
        )
    })
}

fn parse_token_response(
    resp: ureq::http::Response<ureq::Body>,
    label: &str,
) -> io::Result<(String, u64)> {
    let code = resp.status().as_u16();
    let mut buf = Vec::new();
    resp.into_body()
        .into_reader()
        .take(1 << 20)
        .read_to_end(&mut buf)?;
    if code != 200 {
        return Err(io::Error::new(
            io::ErrorKind::PermissionDenied,
            format!("GCS OAuth token exchange ({label}) failed with HTTP {code}"),
        ));
    }
    let text = String::from_utf8(buf)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF-8 OAuth response"))?;
    let j = super::json::parse(&text)?;
    let tok = j
        .get("access_token")
        .and_then(Json::as_str)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "missing access_token in OAuth response",
            )
        })?
        .to_string();
    let ttl = j.get("expires_in").and_then(Json::as_u64).unwrap_or(3600);
    Ok((tok, ttl))
}

fn exchange_service_account(j: &Json) -> io::Result<(String, u64)> {
    let email = j
        .get("client_email")
        .and_then(Json::as_str)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing client_email"))?;
    let pem = j
        .get("private_key")
        .and_then(Json::as_str)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing private_key"))?;
    let token_uri = j
        .get("token_uri")
        .and_then(Json::as_str)
        .filter(|s| !s.is_empty())
        .unwrap_or(DEFAULT_TOKEN_URI);

    let der = decode_pem_pkcs8(pem)?;
    let key = RsaKeyPair::from_pkcs8(&der).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid PKCS#8 RSA private key in GCS credentials",
        )
    })?;
    let now = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_secs();
    let hdr = URL_SAFE_NO_PAD.encode(b"{\"alg\":\"RS256\",\"typ\":\"JWT\"}");
    let claims = format!(
        "{{\"iss\":\"{}\",\"scope\":\"{GCS_SCOPE}\",\"aud\":\"{}\",\"exp\":{},\"iat\":{now}}}",
        json_escape(email),
        json_escape(token_uri),
        now + 3600,
    );
    let payload = URL_SAFE_NO_PAD.encode(claims.as_bytes());
    let signing_input = format!("{hdr}.{payload}");
    let mut sig = vec![0u8; key.public().modulus_len()];
    let rng = SystemRandom::new();
    key.sign(&RSA_PKCS1_SHA256, &rng, signing_input.as_bytes(), &mut sig)
        .map_err(|_| io::Error::other("failed to sign GCS service-account JWT"))?;
    let assertion = format!("{signing_input}.{}", URL_SAFE_NO_PAD.encode(&sig));
    let body = format!(
        "grant_type=urn%3Aietf%3Aparams%3Aoauth%3Agrant-type%3Ajwt-bearer&assertion={assertion}"
    );
    let resp = agent()
        .post(token_uri)
        .header("Content-Type", "application/x-www-form-urlencoded")
        .send(body.as_bytes())
        .map_err(|e| io::Error::other(format!("GCS token request failed: {e}")))?;
    parse_token_response(resp, "service_account")
}

fn exchange_authorized_user(j: &Json) -> io::Result<(String, u64)> {
    let client_id = j
        .get("client_id")
        .and_then(Json::as_str)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing client_id"))?;
    let client_secret = j
        .get("client_secret")
        .and_then(Json::as_str)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing client_secret"))?;
    let refresh_token = j
        .get("refresh_token")
        .and_then(Json::as_str)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "missing refresh_token"))?;
    let token_uri = j
        .get("token_uri")
        .and_then(Json::as_str)
        .filter(|s| !s.is_empty())
        .unwrap_or(DEFAULT_TOKEN_URI);
    let body = format!(
        "client_id={}&client_secret={}&refresh_token={}&grant_type=refresh_token",
        percent_encode(client_id, true),
        percent_encode(client_secret, true),
        percent_encode(refresh_token, true),
    );
    let resp = agent()
        .post(token_uri)
        .header("Content-Type", "application/x-www-form-urlencoded")
        .send(body.as_bytes())
        .map_err(|e| io::Error::other(format!("GCS token refresh failed: {e}")))?;
    parse_token_response(resp, "authorized_user")
}

fn load_credentials_file(path: &Path) -> io::Result<(String, u64)> {
    let text = std::fs::read_to_string(path)?;
    let j = super::json::parse(&text)?;
    match j.get("type").and_then(Json::as_str) {
        Some("service_account") => exchange_service_account(&j),
        Some("authorized_user") => exchange_authorized_user(&j),
        Some(other) => Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("unsupported GCS credential type: {other}"),
        )),
        None => Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "missing `type` in GCS credentials file",
        )),
    }
}

fn default_adc_path() -> Option<PathBuf> {
    if cfg!(windows) {
        env_nonempty("APPDATA").map(|a| {
            PathBuf::from(a)
                .join("gcloud")
                .join("application_default_credentials.json")
        })
    } else {
        home_dir().map(|h| {
            h.join(".config")
                .join("gcloud")
                .join("application_default_credentials.json")
        })
    }
}

fn load_gce_metadata_token() -> Option<(String, u64)> {
    if env_truthy("GCE_METADATA_DISABLED") {
        return None;
    }
    let resp = metadata_agent()
        .get("http://metadata.google.internal/computeMetadata/v1/instance/service-accounts/default/token")
        .header("Metadata-Flavor", "Google")
        .call()
        .ok()?;
    parse_token_response(resp, "gce_metadata").ok()
}

fn cached_or_fetch(
    source: &str,
    fetch: impl FnOnce() -> io::Result<(String, u64)>,
) -> io::Result<String> {
    let cache = TOKEN_CACHE.get_or_init(|| Mutex::new(None));
    if let Ok(guard) = cache.lock()
        && let Some(c) = guard.as_ref()
        && c.source == source
        && Instant::now() < c.expires_at
    {
        return Ok(c.token.clone());
    }
    let (token, ttl) = fetch()?;
    let margin = ttl.min(60);
    if let Ok(mut guard) = cache.lock() {
        *guard = Some(CachedToken {
            source: source.to_string(),
            token: token.clone(),
            expires_at: Instant::now() + Duration::from_secs(ttl.saturating_sub(margin)),
        });
    }
    Ok(token)
}

fn resolve_token() -> io::Result<Option<String>> {
    if let Some(tok) =
        env_nonempty("GCS_OAUTH_TOKEN").or_else(|| env_nonempty("GOOGLE_OAUTH_ACCESS_TOKEN"))
    {
        return Ok(Some(tok));
    }
    if let Some(path) = env_nonempty("GOOGLE_APPLICATION_CREDENTIALS") {
        let key = format!("file:{path}");
        let tok = cached_or_fetch(&key, || load_credentials_file(Path::new(&path)))?;
        return Ok(Some(tok));
    }
    if let Some(adc) = default_adc_path().filter(|p| p.is_file()) {
        let key = format!("adc:{}", adc.display());
        if let Ok(tok) = cached_or_fetch(&key, || load_credentials_file(&adc)) {
            return Ok(Some(tok));
        }
    }
    static GCE_NEGATIVE: OnceLock<Mutex<Option<Instant>>> = OnceLock::new();
    let neg_cache = GCE_NEGATIVE.get_or_init(|| Mutex::new(None));
    if let Ok(guard) = neg_cache.lock()
        && let Some(until) = *guard
        && Instant::now() < until
    {
        return Ok(None);
    }
    if let Ok(tok) = cached_or_fetch("gce", || {
        load_gce_metadata_token().ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "no gce"))
    }) {
        return Ok(Some(tok));
    }
    if let Ok(mut guard) = neg_cache.lock() {
        *guard = Some(Instant::now() + Duration::from_secs(60));
    }
    Ok(None)
}

pub(super) fn resolve_get(gs_url: &str) -> io::Result<(String, Vec<(String, String)>)> {
    let (bucket, object) = parse_gs_url(gs_url)?;
    let ep = endpoint();
    let enc_bucket = percent_encode(bucket, true);
    let enc_object = percent_encode(object, true);
    let mut url = format!("{ep}/storage/v1/b/{enc_bucket}/o/{enc_object}?alt=media");
    if let Some(proj) = env_nonempty("GCS_USER_PROJECT") {
        url.push_str("&userProject=");
        url.push_str(&percent_encode(&proj, true));
    }
    let mut headers = Vec::new();
    if let Some(tok) = resolve_token()? {
        headers.push(("Authorization".to_string(), format!("Bearer {tok}")));
    }
    Ok((url, headers))
}
