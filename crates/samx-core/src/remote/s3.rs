//! Amazon S3 (`s3://bucket/key`) resolution and AWS Signature Version 4 signing using `ring`.
//!
//! Credential resolution order (skipped when `AWS_NO_SIGN_REQUEST` is truthy):
//! 1. `AWS_ACCESS_KEY_ID` + `AWS_SECRET_ACCESS_KEY` (+ optional `AWS_SESSION_TOKEN`)
//! 2. Shared credentials file (`AWS_SHARED_CREDENTIALS_FILE` or `~/.aws/credentials`)
//! 3. Web identity / IRSA (`AWS_WEB_IDENTITY_TOKEN_FILE` + `AWS_ROLE_ARN`)
//! 4. ECS container credentials (`AWS_CONTAINER_CREDENTIALS_RELATIVE_URI` / `..._FULL_URI`)
//! 5. EC2 IMDSv2 (unless `AWS_EC2_METADATA_DISABLED` is truthy)
//! 6. Unsigned request (public buckets)

use std::collections::HashMap;
use std::io;
use std::io::Read;
use std::path::PathBuf;
use std::sync::{Mutex, OnceLock};
use std::time::{Duration, Instant, SystemTime, UNIX_EPOCH};

use ring::{digest, hmac};

use super::{env_nonempty, env_truthy, home_dir, metadata_agent, percent_encode};

const EMPTY_SHA256: &str = "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855";

#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Credentials {
    pub(super) access_key: String,
    pub(super) secret_key: String,
    pub(super) session_token: Option<String>,
}

struct CachedCreds {
    creds: Credentials,
    expires_at: Instant,
}

static METADATA_CACHE: OnceLock<Mutex<Option<CachedCreds>>> = OnceLock::new();
static BUCKET_REGIONS: OnceLock<Mutex<HashMap<String, String>>> = OnceLock::new();

pub(super) fn parse_s3_url(url: &str) -> io::Result<(&str, &str, Option<&str>)> {
    let rest = url.strip_prefix("s3://").ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, format!("not an S3 URL: {url}"))
    })?;
    let (no_q, query) = match rest.split_once('?') {
        Some((p, q)) => (p, Some(q)),
        None => (rest, None),
    };
    let (bucket, key) = no_q.split_once('/').unwrap_or((no_q, ""));
    if bucket.is_empty() || key.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("S3 URL must include bucket and key: {url}"),
        ));
    }
    Ok((bucket, key, query))
}

fn region_for(bucket: &str) -> String {
    if let Some(cache) = BUCKET_REGIONS.get()
        && let Ok(guard) = cache.lock()
        && let Some(r) = guard.get(bucket)
    {
        return r.clone();
    }
    env_nonempty("AWS_REGION")
        .or_else(|| env_nonempty("AWS_DEFAULT_REGION"))
        .unwrap_or_else(|| "us-east-1".to_string())
}

/// Cache a bucket's region learned from S3's `x-amz-bucket-region` response header.
/// Returns `true` only when the region is syntactically valid and differs from the region that
/// would currently be selected for the bucket (avoiding redundant retries on genuine 403s).
pub(super) fn remember_bucket_region(s3_url: &str, new_region: &str) -> bool {
    if new_region.is_empty()
        || new_region.len() > 64
        || !new_region
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-')
    {
        return false;
    }
    let Ok((bucket, _, _)) = parse_s3_url(s3_url) else {
        return false;
    };
    if region_for(bucket) == new_region {
        return false;
    }
    let cache = BUCKET_REGIONS.get_or_init(|| Mutex::new(HashMap::new()));
    if let Ok(mut guard) = cache.lock() {
        guard.insert(bucket.to_string(), new_region.to_string());
        true
    } else {
        false
    }
}

fn host_header(https_url: &str) -> String {
    let (default_port, rest) = if let Some(r) = https_url.strip_prefix("https://") {
        (Some(":443"), r)
    } else if let Some(r) = https_url.strip_prefix("http://") {
        (Some(":80"), r)
    } else {
        (None, https_url)
    };
    let authority = rest.split(['/', '?']).next().unwrap_or("");
    if let Some(dp) = default_port {
        authority.strip_suffix(dp).unwrap_or(authority).to_string()
    } else {
        authority.to_string()
    }
}

pub(super) fn format_amz_date(unix_secs: u64) -> (String, String) {
    let days = (unix_secs / 86_400) as i64;
    let secs = unix_secs % 86_400;
    let (h, m, s) = (secs / 3600, (secs % 3600) / 60, secs % 60);
    // Howard Hinnant's civil-from-days algorithm (Gregorian, epoch 1970-01-01).
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = (z - era * 146_097) as u64;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let mut y = yoe as i64 + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let mo = if mp < 10 { mp + 3 } else { mp - 9 };
    if mo <= 2 {
        y += 1;
    }
    let date = format!("{y:04}{mo:02}{d:02}");
    let datetime = format!("{date}T{h:02}{m:02}{s:02}Z");
    (date, datetime)
}

fn hex_lower(bytes: &[u8]) -> String {
    const HEX: &[u8; 16] = b"0123456789abcdef";
    let mut out = String::with_capacity(bytes.len() * 2);
    for &b in bytes {
        out.push(HEX[(b >> 4) as usize] as char);
        out.push(HEX[(b & 0x0f) as usize] as char);
    }
    out
}

fn hmac_sha256(key: &[u8], msg: &[u8]) -> hmac::Tag {
    let k = hmac::Key::new(hmac::HMAC_SHA256, key);
    hmac::sign(&k, msg)
}

fn percent_decode_once(s: &str) -> Vec<u8> {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%'
            && i + 2 < b.len()
            && b[i + 1].is_ascii_hexdigit()
            && b[i + 2].is_ascii_hexdigit()
            && let Ok(hex) = std::str::from_utf8(&b[i + 1..i + 3])
            && let Ok(v) = u8::from_str_radix(hex, 16)
        {
            out.push(v);
            i += 3;
            continue;
        }
        out.push(b[i]);
        i += 1;
    }
    out
}

fn percent_encode_bytes(bytes: &[u8], encode_slash: bool) -> String {
    const HEX: &[u8; 16] = b"0123456789ABCDEF";
    let mut out = String::with_capacity(bytes.len());
    for &b in bytes {
        let unreserved = b.is_ascii_alphanumeric()
            || matches!(b, b'-' | b'_' | b'.' | b'~')
            || (!encode_slash && b == b'/');
        if unreserved {
            out.push(b as char);
        } else {
            out.push('%');
            out.push(HEX[(b >> 4) as usize] as char);
            out.push(HEX[(b & 0x0f) as usize] as char);
        }
    }
    out
}

pub(super) fn canonical_query(query: Option<&str>) -> String {
    let Some(q) = query.filter(|q| !q.is_empty()) else {
        return String::new();
    };
    let mut pairs: Vec<(String, String)> = q
        .split('&')
        .filter(|p| !p.is_empty())
        .map(|p| match p.split_once('=') {
            Some((k, v)) => (
                percent_encode_bytes(&percent_decode_once(k), true),
                percent_encode_bytes(&percent_decode_once(v), true),
            ),
            None => (
                percent_encode_bytes(&percent_decode_once(p), true),
                String::new(),
            ),
        })
        .collect();
    pairs.sort();
    pairs
        .into_iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join("&")
}

/// Compute AWS SigV4 headers for a `GET` request with an empty body at `unix_secs`.
pub(super) fn sign_get_headers(
    https_url: &str,
    canonical_uri: &str,
    query: Option<&str>,
    region: &str,
    creds: &Credentials,
    request_payer: Option<&str>,
    unix_secs: u64,
) -> Vec<(String, String)> {
    let (date, amz_date) = format_amz_date(unix_secs);
    let host = host_header(https_url);
    let mut hdrs: Vec<(&str, String)> = vec![
        ("host", host),
        ("x-amz-content-sha256", EMPTY_SHA256.to_string()),
        ("x-amz-date", amz_date.clone()),
    ];
    if let Some(payer) = request_payer {
        hdrs.push(("x-amz-request-payer", payer.to_string()));
    }
    if let Some(tok) = creds.session_token.as_deref() {
        hdrs.push(("x-amz-security-token", tok.to_string()));
    }
    hdrs.sort_by(|a, b| a.0.cmp(b.0));

    let mut canonical_headers = String::new();
    let mut signed_headers = String::new();
    for (i, (k, v)) in hdrs.iter().enumerate() {
        canonical_headers.push_str(k);
        canonical_headers.push(':');
        canonical_headers.push_str(v.trim());
        canonical_headers.push('\n');
        if i > 0 {
            signed_headers.push(';');
        }
        signed_headers.push_str(k);
    }

    let cq = canonical_query(query);
    let canonical_req = format!(
        "GET\n{canonical_uri}\n{cq}\n{canonical_headers}\n{signed_headers}\n{EMPTY_SHA256}"
    );
    let req_hash = hex_lower(digest::digest(&digest::SHA256, canonical_req.as_bytes()).as_ref());
    let scope = format!("{date}/{region}/s3/aws4_request");
    let string_to_sign = format!("AWS4-HMAC-SHA256\n{amz_date}\n{scope}\n{req_hash}");

    let k_date = hmac_sha256(
        format!("AWS4{}", creds.secret_key).as_bytes(),
        date.as_bytes(),
    );
    let k_region = hmac_sha256(k_date.as_ref(), region.as_bytes());
    let k_service = hmac_sha256(k_region.as_ref(), b"s3");
    let k_signing = hmac_sha256(k_service.as_ref(), b"aws4_request");
    let sig = hex_lower(hmac_sha256(k_signing.as_ref(), string_to_sign.as_bytes()).as_ref());

    let auth = format!(
        "AWS4-HMAC-SHA256 Credential={}/{scope}, SignedHeaders={signed_headers}, Signature={sig}",
        creds.access_key
    );
    let mut out = vec![
        ("Authorization".to_string(), auth),
        ("x-amz-content-sha256".to_string(), EMPTY_SHA256.to_string()),
        ("x-amz-date".to_string(), amz_date),
    ];
    if let Some(tok) = creds.session_token.as_deref() {
        out.push(("x-amz-security-token".to_string(), tok.to_string()));
    }
    if let Some(payer) = request_payer {
        out.push(("x-amz-request-payer".to_string(), payer.to_string()));
    }
    out
}

fn load_shared_credentials() -> Option<Credentials> {
    let path = env_nonempty("AWS_SHARED_CREDENTIALS_FILE")
        .map(PathBuf::from)
        .or_else(|| home_dir().map(|h| h.join(".aws").join("credentials")))?;
    let text = std::fs::read_to_string(path).ok()?;
    let profile = env_nonempty("AWS_PROFILE")
        .or_else(|| env_nonempty("AWS_DEFAULT_PROFILE"))
        .unwrap_or_else(|| "default".to_string());
    let mut in_section = false;
    let (mut ak, mut sk, mut st) = (None, None, None);
    for raw in text.lines() {
        let line = raw.trim();
        if line.is_empty() || line.starts_with('#') || line.starts_with(';') {
            continue;
        }
        if let Some(sec) = line.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
            if in_section {
                break;
            }
            in_section = sec.trim() == profile;
            continue;
        }
        if !in_section {
            continue;
        }
        if let Some((k, v)) = line.split_once('=') {
            let val = v.trim().to_string();
            if val.is_empty() {
                continue;
            }
            match k.trim().to_ascii_lowercase().as_str() {
                "aws_access_key_id" => ak = Some(val),
                "aws_secret_access_key" => sk = Some(val),
                "aws_session_token" => st = Some(val),
                _ => {}
            }
        }
    }
    Some(Credentials {
        access_key: ak?,
        secret_key: sk?,
        session_token: st,
    })
}

fn xml_tag<'a>(xml: &'a str, tag: &str) -> Option<&'a str> {
    let open = format!("<{tag}>");
    let close = format!("</{tag}>");
    let start = xml.find(&open)? + open.len();
    let end = xml[start..].find(&close)? + start;
    Some(xml[start..end].trim())
}

fn read_text_bounded(r: impl Read, max: u64) -> Option<String> {
    let mut buf = Vec::new();
    r.take(max).read_to_end(&mut buf).ok()?;
    String::from_utf8(buf).ok()
}

fn load_web_identity(region: &str) -> Option<CachedCreds> {
    let token_file = env_nonempty("AWS_WEB_IDENTITY_TOKEN_FILE")?;
    let role_arn = env_nonempty("AWS_ROLE_ARN")?;
    let token = std::fs::read_to_string(token_file).ok()?;
    let token = token.trim();
    if token.is_empty() {
        return None;
    }
    let session = env_nonempty("AWS_ROLE_SESSION_NAME").unwrap_or_else(|| "samx".to_string());
    let endpoint = if env_nonempty("AWS_STS_REGIONAL_ENDPOINTS").as_deref() == Some("legacy") {
        "https://sts.amazonaws.com/".to_string()
    } else {
        format!("https://sts.{region}.amazonaws.com/")
    };
    let body = format!(
        "Action=AssumeRoleWithWebIdentity&Version=2011-06-15&RoleArn={}&RoleSessionName={}&WebIdentityToken={}",
        percent_encode(&role_arn, true),
        percent_encode(&session, true),
        percent_encode(token, true),
    );
    let resp = super::agent()
        .post(&endpoint)
        .header("Content-Type", "application/x-www-form-urlencoded")
        .send(body.as_bytes())
        .ok()?;
    if resp.status().as_u16() != 200 {
        return None;
    }
    let xml = read_text_bounded(resp.into_body().into_reader(), 1 << 20)?;
    Some(CachedCreds {
        creds: Credentials {
            access_key: xml_tag(&xml, "AccessKeyId")?.to_string(),
            secret_key: xml_tag(&xml, "SecretAccessKey")?.to_string(),
            session_token: xml_tag(&xml, "SessionToken").map(str::to_string),
        },
        expires_at: Instant::now() + Duration::from_secs(3000),
    })
}

fn parse_json_creds(text: &str) -> Option<CachedCreds> {
    let j = super::json::parse(text).ok()?;
    Some(CachedCreds {
        creds: Credentials {
            access_key: j.get("AccessKeyId")?.as_str()?.to_string(),
            secret_key: j.get("SecretAccessKey")?.as_str()?.to_string(),
            session_token: j.get("Token").and_then(|v| v.as_str()).map(str::to_string),
        },
        expires_at: Instant::now() + Duration::from_secs(300),
    })
}

fn load_ecs_credentials() -> Option<CachedCreds> {
    let url = if let Some(rel) = env_nonempty("AWS_CONTAINER_CREDENTIALS_RELATIVE_URI") {
        format!("http://169.254.170.2{rel}")
    } else {
        env_nonempty("AWS_CONTAINER_CREDENTIALS_FULL_URI")?
    };
    let mut req = metadata_agent().get(&url);
    if let Some(auth) = env_nonempty("AWS_CONTAINER_AUTHORIZATION_TOKEN") {
        req = req.header("Authorization", &auth);
    }
    let resp = req.call().ok()?;
    if resp.status().as_u16() != 200 {
        return None;
    }
    let text = read_text_bounded(resp.into_body().into_reader(), 1 << 20)?;
    parse_json_creds(&text)
}

fn load_imds_credentials() -> Option<CachedCreds> {
    if env_truthy("AWS_EC2_METADATA_DISABLED") {
        return None;
    }
    let tok_resp = metadata_agent()
        .put("http://169.254.169.254/latest/api/token")
        .header("X-aws-ec2-metadata-token-ttl-seconds", "21600")
        .send_empty()
        .ok()?;
    if tok_resp.status().as_u16() != 200 {
        return None;
    }
    let imds_tok = read_text_bounded(tok_resp.into_body().into_reader(), 4096)?;
    let imds_tok = imds_tok.trim();
    let role_resp = metadata_agent()
        .get("http://169.254.169.254/latest/meta-data/iam/security-credentials/")
        .header("X-aws-ec2-metadata-token", imds_tok)
        .call()
        .ok()?;
    if role_resp.status().as_u16() != 200 {
        return None;
    }
    let roles = read_text_bounded(role_resp.into_body().into_reader(), 4096)?;
    let role = roles.lines().next()?.trim();
    if role.is_empty() {
        return None;
    }
    let cred_url = format!(
        "http://169.254.169.254/latest/meta-data/iam/security-credentials/{}",
        percent_encode(role, true)
    );
    let cred_resp = metadata_agent()
        .get(&cred_url)
        .header("X-aws-ec2-metadata-token", imds_tok)
        .call()
        .ok()?;
    if cred_resp.status().as_u16() != 200 {
        return None;
    }
    let text = read_text_bounded(cred_resp.into_body().into_reader(), 1 << 20)?;
    parse_json_creds(&text)
}

fn resolve_credentials(region: &str) -> Option<Credentials> {
    if env_truthy("AWS_NO_SIGN_REQUEST") {
        return None;
    }
    if let (Some(ak), Some(sk)) = (
        env_nonempty("AWS_ACCESS_KEY_ID"),
        env_nonempty("AWS_SECRET_ACCESS_KEY"),
    ) {
        return Some(Credentials {
            access_key: ak,
            secret_key: sk,
            session_token: env_nonempty("AWS_SESSION_TOKEN"),
        });
    }
    if let Some(c) = load_shared_credentials() {
        return Some(c);
    }
    let cache = METADATA_CACHE.get_or_init(|| Mutex::new(None));
    if let Ok(guard) = cache.lock()
        && let Some(cached) = guard.as_ref()
        && Instant::now() < cached.expires_at
    {
        return Some(cached.creds.clone());
    }
    static METADATA_NEGATIVE: OnceLock<Mutex<Option<Instant>>> = OnceLock::new();
    let neg_cache = METADATA_NEGATIVE.get_or_init(|| Mutex::new(None));
    if let Ok(guard) = neg_cache.lock()
        && let Some(until) = *guard
        && Instant::now() < until
    {
        return None;
    }
    let Some(fetched) = load_web_identity(region)
        .or_else(load_ecs_credentials)
        .or_else(load_imds_credentials)
    else {
        if let Ok(mut guard) = neg_cache.lock() {
            *guard = Some(Instant::now() + Duration::from_secs(60));
        }
        return None;
    };
    let creds = fetched.creds.clone();
    if let Ok(mut guard) = cache.lock() {
        *guard = Some(fetched);
    }
    Some(creds)
}

pub(super) fn resolve_get(s3_url: &str) -> io::Result<(String, Vec<(String, String)>)> {
    let (bucket, key, query) = parse_s3_url(s3_url)?;
    let reg = region_for(bucket);
    let enc_bucket = percent_encode(bucket, true);
    let enc_key = percent_encode(key, false);
    let custom_ep =
        env_nonempty("AWS_ENDPOINT_URL_S3").or_else(|| env_nonempty("AWS_ENDPOINT_URL"));
    let force_path_env = env_nonempty("AWS_S3_FORCE_PATH_STYLE");
    let path_style = match force_path_env.as_deref() {
        Some(v) => {
            matches!(v.to_ascii_lowercase().as_str(), "1" | "true" | "yes" | "on")
                || bucket.contains('.')
        }
        None => custom_ep.is_some() || bucket.contains('.'),
    };

    let (base_url, canonical_uri) = if let Some(ep) = custom_ep {
        let ep = ep.trim_end_matches('/');
        let (scheme, rest) = ep.split_once("://").unwrap_or(("https", ep));
        let (host, ep_path) = match rest.find('/') {
            Some(i) => (&rest[..i], &rest[i..]),
            None => (rest, ""),
        };
        if path_style {
            let uri = format!("{ep_path}/{enc_bucket}/{enc_key}");
            (format!("{scheme}://{host}{uri}"), uri)
        } else {
            let uri = format!("{ep_path}/{enc_key}");
            (format!("{scheme}://{enc_bucket}.{host}{uri}"), uri)
        }
    } else if path_style {
        let uri = format!("/{enc_bucket}/{enc_key}");
        (format!("https://s3.{reg}.amazonaws.com{uri}"), uri)
    } else {
        let uri = format!("/{enc_key}");
        (
            format!("https://{enc_bucket}.s3.{reg}.amazonaws.com{uri}"),
            uri,
        )
    };

    let https_url = match query {
        Some(q) if !q.is_empty() => format!("{base_url}?{q}"),
        _ => base_url,
    };

    let payer = env_nonempty("AWS_REQUEST_PAYER");
    let headers = if let Some(creds) = resolve_credentials(&reg) {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_secs();
        sign_get_headers(
            &https_url,
            &canonical_uri,
            query,
            &reg,
            &creds,
            payer.as_deref(),
            now,
        )
    } else if let Some(p) = payer {
        vec![("x-amz-request-payer".to_string(), p)]
    } else {
        Vec::new()
    };
    Ok((https_url, headers))
}
