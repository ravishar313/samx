//! Synchronous remote streaming and buffered `Range` reader for `samx-core`.
//!
//! Supports `http://`, `https://`, `s3://`, `gs://`, and `htsget://` alignment inputs, sidecar
//! indexes (`.bai`/`.csi`/`.crai`), indexed FASTA references, and CRAM `REF_PATH` downloads.
//! Designed without an async runtime so it compiles cleanly for static `musl`, Windows MSVC,
//! macOS, and Python wheels.

#[cfg(feature = "remote")]
mod gcs;
#[cfg(feature = "remote")]
mod htsget;
#[cfg(any(feature = "remote", test))]
mod json;
#[cfg(feature = "remote")]
mod s3;

use std::io;
#[cfg(feature = "remote")]
use std::io::{Read, Seek, SeekFrom};
#[cfg(feature = "remote")]
use std::path::PathBuf;
#[cfg(feature = "remote")]
use std::sync::{Mutex, OnceLock};
#[cfg(feature = "remote")]
use std::time::Duration;

/// Initial and minimum HTTP `Range` fetch window (256 KiB).
#[cfg(feature = "remote")]
const MIN_WINDOW: usize = 256 << 10;
/// Maximum HTTP `Range` fetch window after consecutive forward reads (1 MiB).
#[cfg(feature = "remote")]
const MAX_WINDOW: usize = 1 << 20;
#[cfg(feature = "remote")]
const MAX_RETRIES: usize = 4;

/// Whether `path` uses a remote URL scheme supported by this module.
///
/// Only matches `http://`, `https://`, `s3://`, `gs://`, and `htsget://` so Windows drive letters
/// (`C:\…`) and `file://` paths are never treated as remote URLs.
pub fn is_url(path: &str) -> bool {
    path.starts_with("http://")
        || path.starts_with("https://")
        || path.starts_with("s3://")
        || path.starts_with("gs://")
        || path.starts_with("htsget://")
}

/// Append `ext` (e.g. `".bai"`) to `url`, preserving any `?query` suffix.
pub(crate) fn append_ext(url: &str, ext: &str) -> String {
    match url.split_once('?') {
        Some((base, q)) => format!("{base}{ext}?{q}"),
        None => format!("{url}{ext}"),
    }
}

/// Replace the last `.suffix` on the path portion of `url` with `ext`, preserving `?query`.
pub(crate) fn replace_ext(url: &str, ext: &str) -> Option<String> {
    let (base, q) = match url.split_once('?') {
        Some((b, q)) => (b, Some(q)),
        None => (url, None),
    };
    let after_scheme = base.find("://").map_or(0, |i| i + 3);
    let last_slash = base[after_scheme..].rfind('/').map(|i| after_scheme + i)?;
    let dot = base[last_slash + 1..].rfind('.').filter(|&i| i > 0)?;
    let stem = &base[..last_slash + 1 + dot];
    Some(match q {
        Some(q) => format!("{stem}{ext}?{q}"),
        None => format!("{stem}{ext}"),
    })
}

/// Parse the total length from an HTTP `Content-Range` header (e.g. `bytes 0-99/1234` or
/// `bytes */0`).
#[cfg(any(feature = "remote", test))]
fn parse_content_range_total(value: &str) -> Option<u64> {
    let rest = value.trim().strip_prefix("bytes ")?;
    let (_, total) = rest.split_once('/')?;
    total.trim().parse().ok()
}

#[cfg(feature = "remote")]
pub(super) fn env_nonempty(name: &str) -> Option<String> {
    std::env::var(name).ok().filter(|v| !v.is_empty())
}

#[cfg(feature = "remote")]
pub(super) fn env_truthy(name: &str) -> bool {
    env_nonempty(name)
        .is_some_and(|v| matches!(v.to_ascii_lowercase().as_str(), "1" | "true" | "yes" | "on"))
}

#[cfg(feature = "remote")]
pub(super) fn home_dir() -> Option<PathBuf> {
    env_nonempty("HOME")
        .or_else(|| env_nonempty("USERPROFILE"))
        .map(PathBuf::from)
}

#[cfg(feature = "remote")]
pub(super) fn percent_encode(s: &str, encode_slash: bool) -> String {
    const HEX: &[u8; 16] = b"0123456789ABCDEF";
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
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

#[cfg(feature = "remote")]
pub(super) fn agent() -> &'static ureq::Agent {
    static AGENT: OnceLock<ureq::Agent> = OnceLock::new();
    AGENT.get_or_init(|| {
        // `ring` avoids cmake/nasm on static musl and Windows MSVC; rustls 0.23.49+ marks it
        // deprecated because it lacks post-quantum key exchange.
        #[allow(deprecated)]
        let _ = rustls::crypto::ring::default_provider().install_default();
        let tls = ureq::tls::TlsConfig::builder()
            .provider(ureq::tls::TlsProvider::Rustls)
            .root_certs(ureq::tls::RootCerts::WebPki)
            .build();
        ureq::Agent::config_builder()
            .tls_config(tls)
            .timeout_connect(Some(Duration::from_secs(30)))
            .timeout_recv_response(Some(Duration::from_secs(120)))
            .timeout_recv_body(Some(Duration::from_secs(120)))
            .max_redirects(10)
            .http_status_as_error(false)
            .user_agent(concat!("samx/", env!("CARGO_PKG_VERSION")))
            .build()
            .into()
    })
}

/// Short-timeout agent for link-local cloud metadata endpoints (IMDSv2, ECS, GCE).
#[cfg(feature = "remote")]
pub(super) fn metadata_agent() -> &'static ureq::Agent {
    static META: OnceLock<ureq::Agent> = OnceLock::new();
    META.get_or_init(|| {
        ureq::Agent::config_builder()
            .timeout_connect(Some(Duration::from_secs(1)))
            .timeout_recv_response(Some(Duration::from_secs(2)))
            .timeout_recv_body(Some(Duration::from_secs(2)))
            .max_redirects(0)
            .http_status_as_error(false)
            .build()
            .into()
    })
}

#[cfg(feature = "remote")]
fn is_retryable_status(code: u16) -> bool {
    matches!(code, 429 | 500 | 502 | 503 | 504)
}

#[cfg(feature = "remote")]
pub(super) fn status_error(url: &str, code: u16) -> io::Error {
    let kind = match code {
        404 | 410 => io::ErrorKind::NotFound,
        401 | 403 => io::ErrorKind::PermissionDenied,
        408 | 504 => io::ErrorKind::TimedOut,
        _ => io::ErrorKind::Other,
    };
    io::Error::new(kind, format!("HTTP {code} for {url}"))
}

#[cfg(feature = "remote")]
fn resolve_get(url: &str) -> io::Result<(String, Vec<(String, String)>)> {
    if url.starts_with("s3://") {
        s3::resolve_get(url)
    } else if url.starts_with("gs://") {
        gcs::resolve_get(url)
    } else {
        Ok((url.to_string(), Vec::new()))
    }
}

#[cfg(feature = "remote")]
pub(super) fn get_with_retry(
    url: &str,
    range: Option<&str>,
    extra_headers: &[(String, String)],
) -> io::Result<ureq::http::Response<ureq::Body>> {
    for attempt in 0..=MAX_RETRIES {
        let mut req = agent().get(url);
        if let Some(r) = range {
            req = req.header("Range", r);
        }
        for (k, v) in extra_headers {
            req = req.header(k.as_str(), v.as_str());
        }
        match req.call() {
            Ok(resp) => {
                let code = resp.status().as_u16();
                if is_retryable_status(code) && attempt < MAX_RETRIES {
                    std::thread::sleep(Duration::from_millis(100u64 << attempt));
                    continue;
                }
                return Ok(resp);
            }
            Err(e) => {
                let retryable = matches!(
                    e,
                    ureq::Error::Timeout(_) | ureq::Error::Io(_) | ureq::Error::ConnectionFailed
                );
                if retryable && attempt < MAX_RETRIES {
                    std::thread::sleep(Duration::from_millis(100u64 << attempt));
                    continue;
                }
                return Err(io::Error::other(format!(
                    "HTTP request failed for {url}: {e}"
                )));
            }
        }
    }
    unreachable!("retry loop always returns")
}

#[cfg(feature = "remote")]
fn fetch_url_with_retry(
    url: &str,
    range: Option<&str>,
) -> io::Result<ureq::http::Response<ureq::Body>> {
    let mut region_retried = false;
    let mut attempt = 0;
    loop {
        let (target, headers) = resolve_get(url)?;
        let mut req = agent().get(&target);
        if url.starts_with("s3://") {
            // S3 returns 301 + `x-amz-bucket-region` without a `Location` header; handle it
            // directly instead of letting ureq error with `missing a location header`.
            req = req
                .config()
                .max_redirects(0)
                .max_redirects_will_error(false)
                .build();
        }
        if let Some(r) = range {
            req = req.header("Range", r);
        }
        for (k, v) in &headers {
            req = req.header(k.as_str(), v.as_str());
        }
        match req.call() {
            Ok(resp) => {
                let code = resp.status().as_u16();
                if url.starts_with("s3://")
                    && matches!(code, 301 | 400 | 403)
                    && !region_retried
                    && let Some(new_reg) = resp
                        .headers()
                        .get("x-amz-bucket-region")
                        .and_then(|v| v.to_str().ok())
                        .map(str::trim)
                        .filter(|s| !s.is_empty())
                    && s3::remember_bucket_region(url, new_reg)
                {
                    region_retried = true;
                    continue;
                }
                if is_retryable_status(code) && attempt < MAX_RETRIES {
                    std::thread::sleep(Duration::from_millis(100u64 << attempt));
                    attempt += 1;
                    continue;
                }
                return Ok(resp);
            }
            Err(e) => {
                let retryable = matches!(
                    e,
                    ureq::Error::Timeout(_) | ureq::Error::Io(_) | ureq::Error::ConnectionFailed
                );
                if retryable && attempt < MAX_RETRIES {
                    std::thread::sleep(Duration::from_millis(100u64 << attempt));
                    attempt += 1;
                    continue;
                }
                return Err(io::Error::other(format!(
                    "HTTP request failed for {url}: {e}"
                )));
            }
        }
    }
}

/// Download an entire remote URL into memory, failing if it exceeds `max_bytes`.
#[cfg(feature = "remote")]
pub fn read_bytes(url: &str, max_bytes: u64) -> io::Result<Vec<u8>> {
    if url.starts_with("htsget://") {
        let mut out = Vec::new();
        htsget::open_stream(url)?
            .take(max_bytes.saturating_add(1))
            .read_to_end(&mut out)?;
        if out.len() as u64 > max_bytes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("remote resource exceeds maximum size ({max_bytes} bytes): {url}"),
            ));
        }
        return Ok(out);
    }
    let resp = fetch_url_with_retry(url, None)?;
    let code = resp.status().as_u16();
    if code != 200 {
        return Err(status_error(url, code));
    }
    let mut out = Vec::new();
    resp.into_body()
        .into_reader()
        .take(max_bytes.saturating_add(1))
        .read_to_end(&mut out)?;
    if out.len() as u64 > max_bytes {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("remote resource exceeds maximum size ({max_bytes} bytes): {url}"),
        ));
    }
    Ok(out)
}

#[cfg(not(feature = "remote"))]
pub fn read_bytes(url: &str, _max_bytes: u64) -> io::Result<Vec<u8>> {
    Err(unsupported_err(url))
}

#[cfg(not(feature = "remote"))]
fn unsupported_err(url: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::Unsupported,
        format!("remote URLs require the `remote` Cargo feature: {url}"),
    )
}

/// Buffered HTTP/HTTPS reader supporting `Read` and `Seek` via `Range` requests.
///
/// If the server ignores `Range` and replies with `200 OK` on the initial read at offset 0, the
/// reader transparently falls back to sequential streaming (seeking away from the current offset
/// then returns `Unsupported`).
#[cfg(feature = "remote")]
pub struct RemoteReader {
    url: String,
    pos: u64,
    len: Option<u64>,
    probed: bool,
    buf: Vec<u8>,
    buf_start: u64,
    seq_window: usize,
    stream: Option<Mutex<Box<dyn Read + Send + 'static>>>,
}

#[cfg(feature = "remote")]
impl RemoteReader {
    /// Open a handle to `url`, issuing the initial 256 KiB `Range` read immediately so `404`/`403`
    /// and connection failures surface at open time (matching `File::open`) without adding an extra
    /// round-trip before the first read.
    pub fn open(url: impl Into<String>) -> io::Result<Self> {
        let url = url.into();
        if !is_url(&url) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unsupported remote URL: {url}"),
            ));
        }
        if url.starts_with("htsget://") {
            let stream = htsget::open_stream(&url)?;
            return Ok(Self {
                url,
                pos: 0,
                len: None,
                probed: true,
                buf: Vec::new(),
                buf_start: 0,
                seq_window: MIN_WINDOW,
                stream: Some(Mutex::new(Box::new(stream))),
            });
        }
        let mut r = Self {
            url,
            pos: 0,
            len: None,
            probed: false,
            buf: Vec::new(),
            buf_start: 0,
            seq_window: MIN_WINDOW,
            stream: None,
        };
        r.fetch_range(0)?;
        Ok(r)
    }

    /// Open `url` lazily without a network call (used only in tests or when callers probe `len` first).
    #[cfg(test)]
    pub(crate) fn open_lazy(url: impl Into<String>) -> io::Result<Self> {
        let url = url.into();
        Ok(Self {
            url,
            pos: 0,
            len: None,
            probed: false,
            buf: Vec::new(),
            buf_start: 0,
            seq_window: MIN_WINDOW,
            stream: None,
        })
    }

    /// Issue a 1-byte `GET Range` (works on presigned S3/GCS GET URLs where `HEAD` is forbidden)
    /// to discover the total object length.
    fn probe_len(&mut self) -> io::Result<u64> {
        if let Some(len) = self.len {
            return Ok(len);
        }
        let resp = fetch_url_with_retry(&self.url, Some("bytes=0-0"))?;
        let code = resp.status().as_u16();
        let total = resp
            .headers()
            .get("content-range")
            .and_then(|v| v.to_str().ok())
            .and_then(parse_content_range_total);
        let content_len = resp
            .headers()
            .get("content-length")
            .and_then(|v| v.to_str().ok())
            .and_then(|s| s.parse::<u64>().ok());
        match code {
            206 => {
                self.probed = true;
                let len = total.ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::Unsupported,
                        format!("server omitted Content-Range length for {}", self.url),
                    )
                })?;
                self.len = Some(len);
                // Keep the 1 fetched byte if we didn't have a buffer yet.
                if self.buf.is_empty() && len > 0 {
                    let mut b = Vec::with_capacity(1);
                    resp.into_body().into_reader().take(1).read_to_end(&mut b)?;
                    self.buf_start = 0;
                    self.buf = b;
                }
                Ok(len)
            }
            416 => {
                self.probed = true;
                let len = total.unwrap_or(0);
                self.len = Some(len);
                Ok(len)
            }
            200 => {
                self.probed = true;
                self.len = content_len;
                Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!("server does not support HTTP Range requests: {}", self.url),
                ))
            }
            _ => Err(status_error(&self.url, code)),
        }
    }

    fn fetch_range(&mut self, offset: u64) -> io::Result<()> {
        let prev_end = self.buf_start.saturating_add(self.buf.len() as u64);
        if self.probed && !self.buf.is_empty() && offset == prev_end {
            self.seq_window = (self.seq_window * 2).min(MAX_WINDOW);
        } else {
            self.seq_window = MIN_WINDOW;
        }
        let end = offset.saturating_add(self.seq_window as u64 - 1);
        let range = format!("bytes={offset}-{end}");
        let resp = fetch_url_with_retry(&self.url, Some(&range))?;
        let code = resp.status().as_u16();
        let total = resp
            .headers()
            .get("content-range")
            .and_then(|v| v.to_str().ok())
            .and_then(parse_content_range_total);
        let content_len = resp
            .headers()
            .get("content-length")
            .and_then(|v| v.to_str().ok())
            .and_then(|s| s.parse::<u64>().ok());
        match code {
            206 => {
                self.probed = true;
                if let Some(t) = total {
                    self.len = Some(t);
                }
                self.buf.clear();
                resp.into_body()
                    .into_reader()
                    .take(self.seq_window as u64 + 1)
                    .read_to_end(&mut self.buf)?;
                self.buf_start = offset;
                Ok(())
            }
            200 => {
                self.probed = true;
                if let Some(cl) = content_len {
                    self.len = Some(cl);
                }
                if offset == 0 {
                    self.buf.clear();
                    self.buf_start = 0;
                    self.stream = Some(Mutex::new(Box::new(resp.into_body().into_reader())));
                    Ok(())
                } else {
                    Err(io::Error::new(
                        io::ErrorKind::Unsupported,
                        format!("server does not support HTTP Range requests: {}", self.url),
                    ))
                }
            }
            416 => {
                self.probed = true;
                if let Some(t) = total {
                    self.len = Some(t);
                } else {
                    self.len = Some(offset);
                }
                self.buf.clear();
                self.buf_start = offset;
                Ok(())
            }
            _ => Err(status_error(&self.url, code)),
        }
    }
}

#[cfg(feature = "remote")]
impl Read for RemoteReader {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        if out.is_empty() {
            return Ok(0);
        }
        if let Some(len) = self.len
            && self.pos >= len
        {
            return Ok(0);
        }
        if let Some(stream) = self.stream.as_mut() {
            let n = stream
                .get_mut()
                .unwrap_or_else(|e| e.into_inner())
                .read(out)?;
            self.pos += n as u64;
            return Ok(n);
        }
        let buf_end = self.buf_start.saturating_add(self.buf.len() as u64);
        if self.pos < self.buf_start || self.pos >= buf_end {
            self.fetch_range(self.pos)?;
            if let Some(stream) = self.stream.as_mut() {
                let n = stream
                    .get_mut()
                    .unwrap_or_else(|e| e.into_inner())
                    .read(out)?;
                self.pos += n as u64;
                return Ok(n);
            }
        }
        let off = (self.pos - self.buf_start) as usize;
        let avail = &self.buf[off..];
        let n = avail.len().min(out.len());
        out[..n].copy_from_slice(&avail[..n]);
        self.pos += n as u64;
        Ok(n)
    }
}

#[cfg(feature = "remote")]
impl Seek for RemoteReader {
    fn seek(&mut self, from: SeekFrom) -> io::Result<u64> {
        let target = match from {
            SeekFrom::Start(n) => n,
            SeekFrom::Current(0) => return Ok(self.pos),
            SeekFrom::Current(d) => self.pos.checked_add_signed(d).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid seek to a negative offset",
                )
            })?,
            SeekFrom::End(d) => {
                let len = self.probe_len()?;
                len.checked_add_signed(d).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "invalid seek to a negative offset",
                    )
                })?
            }
        };
        if self.stream.is_some() && target != self.pos {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("remote stream is not seekable: {}", self.url),
            ));
        }
        self.pos = target;
        Ok(target)
    }
}

#[cfg(test)]
mod tests;
