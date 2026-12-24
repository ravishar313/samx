//! GA4GH htsget (`htsget://host/path?query`) streaming reader.
//!
//! Fetches the JSON ticket over HTTPS (or HTTP when `HTSGET_INSECURE` is truthy), optionally
//! sending `Authorization: Bearer $HTSGET_AUTH_TOKEN`, then streams the returned `htsget.urls`
//! blocks in order (supporting `http://`, `https://`, and `data:` URIs).

use std::collections::VecDeque;
use std::io::{self, Cursor, Read};

use base64::Engine;
use base64::engine::general_purpose::STANDARD;

use super::json::Json;
use super::{
    ExactLengthReader, env_nonempty, env_truthy, get_with_retry, parse_content_range, status_error,
};

const MAX_TICKET_BYTES: u64 = 16 << 20;

pub(super) struct TicketBlock {
    url: String,
    headers: Vec<(String, String)>,
}

pub(super) struct HtsgetStream {
    remaining: VecDeque<TicketBlock>,
    current: Option<Box<dyn Read + Send + 'static>>,
}

fn ticket_url(url: &str) -> io::Result<String> {
    let rest = url.strip_prefix("htsget://").ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("not an htsget URL: {url}"),
        )
    })?;
    if rest.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "empty htsget URL",
        ));
    }
    let scheme = if env_truthy("HTSGET_INSECURE") {
        "http"
    } else {
        "https"
    };
    Ok(format!("{scheme}://{rest}"))
}

pub(super) fn decode_data_uri(uri: &str) -> io::Result<Vec<u8>> {
    let rest = uri
        .strip_prefix("data:")
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "invalid data: URI"))?;
    let (meta, body) = rest.split_once(',').ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "data: URI missing ',' separator",
        )
    })?;
    if meta.ends_with(";base64") {
        let clean: Vec<u8> = body.bytes().filter(|b| !b.is_ascii_whitespace()).collect();
        STANDARD
            .decode(&clean)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "invalid base64 in data: URI"))
    } else {
        Ok(percent_decode(body))
    }
}

fn percent_decode(s: &str) -> Vec<u8> {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%'
            && i + 2 < b.len()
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

pub(super) fn parse_ticket(text: &str) -> io::Result<VecDeque<TicketBlock>> {
    let root = super::json::parse(text)?;
    let urls = root
        .get("htsget")
        .and_then(|h| h.get("urls"))
        .and_then(Json::as_arr)
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "htsget ticket missing `htsget.urls` array",
            )
        })?;
    let mut blocks = VecDeque::with_capacity(urls.len());
    for entry in urls {
        let url = entry
            .get("url")
            .and_then(Json::as_str)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "htsget entry missing `url`")
            })?
            .to_string();
        if !url.starts_with("http://") && !url.starts_with("https://") && !url.starts_with("data:")
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("unsupported URL scheme in htsget ticket: {url}"),
            ));
        }
        let mut headers = Vec::new();
        if let Some(hobj) = entry.get("headers").and_then(Json::as_obj) {
            for (k, v) in hobj {
                if let Some(vs) = v.as_str() {
                    headers.push((k.clone(), vs.to_string()));
                }
            }
        }
        blocks.push_back(TicketBlock { url, headers });
    }
    Ok(blocks)
}

pub(super) fn open_stream(url: &str) -> io::Result<HtsgetStream> {
    let t_url = ticket_url(url)?;
    let mut headers = vec![(
        "Accept".to_string(),
        "application/vnd.ga4gh.htsget.v1.2.0+json, application/json".to_string(),
    )];
    if let Some(tok) = env_nonempty("HTSGET_AUTH_TOKEN") {
        headers.push(("Authorization".to_string(), format!("Bearer {tok}")));
    }
    let resp = get_with_retry(&t_url, None, &headers)?;
    let code = resp.status().as_u16();
    if code != 200 {
        return Err(status_error(url, code));
    }
    let mut raw = Vec::new();
    resp.into_body()
        .into_reader()
        .take(MAX_TICKET_BYTES + 1)
        .read_to_end(&mut raw)?;
    if raw.len() as u64 > MAX_TICKET_BYTES {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "htsget ticket exceeds maximum size",
        ));
    }
    let text = String::from_utf8(raw)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "non-UTF-8 htsget ticket"))?;
    let remaining = parse_ticket(&text)?;
    Ok(HtsgetStream {
        remaining,
        current: None,
    })
}

/// Parse a single HTTP `Range: bytes=<start>-<end?>` header value.
fn parse_request_range(val: &str) -> Option<(u64, Option<u64>)> {
    let rest = val.trim().strip_prefix("bytes=")?;
    if rest.contains(',') {
        return None;
    }
    let (s, e) = rest.split_once('-')?;
    let start: u64 = s.trim().parse().ok()?;
    let end = if e.trim().is_empty() {
        None
    } else {
        let end: u64 = e.trim().parse().ok()?;
        if end < start {
            return None;
        }
        Some(end)
    };
    Some((start, end))
}

impl HtsgetStream {
    fn open_next(&mut self) -> io::Result<bool> {
        let Some(block) = self.remaining.pop_front() else {
            return Ok(false);
        };
        if block.url.starts_with("data:") {
            let bytes = decode_data_uri(&block.url)?;
            self.current = Some(Box::new(Cursor::new(bytes)));
            return Ok(true);
        }
        let req_range_raw = block
            .headers
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case("range"))
            .map(|(_, v)| v.as_str());
        let req_range = req_range_raw.and_then(parse_request_range);
        let resp = get_with_retry(&block.url, None, &block.headers)?;
        let code = resp.status().as_u16();
        let content_len = resp
            .headers()
            .get("content-length")
            .and_then(|v| v.to_str().ok())
            .and_then(|s| s.parse::<u64>().ok());
        if req_range_raw.is_some() && code == 200 {
            let ok_zero_range = match req_range {
                Some((0, None)) => true,
                Some((0, Some(end))) => content_len == end.checked_add(1),
                _ => false,
            };
            if !ok_zero_range {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "htsget block server ignored Range header (HTTP 200) for {}",
                        block.url
                    ),
                ));
            }
        }
        if code != 200 && code != 206 {
            return Err(status_error(&block.url, code));
        }
        let cr = if code == 206 {
            resp.headers()
                .get("content-range")
                .and_then(|v| v.to_str().ok())
                .and_then(parse_content_range)
        } else {
            None
        };
        if code == 206
            && let Some((req_start, req_end)) = req_range
        {
            let Some((start, end)) = cr.and_then(|c| c.span) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "htsget block HTTP 206 missing valid Content-Range for {}",
                        block.url
                    ),
                ));
            };
            if start != req_start {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "htsget block Content-Range start {start} != requested {req_start} for {}",
                        block.url
                    ),
                ));
            }
            let total = cr.and_then(|c| c.total);
            let short_span = match req_end {
                Some(re) => end != re && total.is_none_or(|t| end.saturating_add(1) != t),
                None => total.is_some_and(|t| end.saturating_add(1) < t),
            };
            if short_span {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!(
                        "htsget block HTTP 206 returned short span {start}-{end} for {}",
                        block.url
                    ),
                ));
            }
        }
        let range_len = cr.and_then(|c| c.span).map(|(s, e)| e - s + 1);
        if let (Some(cl), Some(rl)) = (content_len, range_len)
            && cl != rl
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "htsget block Content-Length {cl} != Content-Range length {rl} for {}",
                    block.url
                ),
            ));
        }
        let reader = resp.into_body().into_reader();
        if let Some(expected) = range_len.or(content_len) {
            self.current = Some(Box::new(ExactLengthReader {
                inner: reader,
                expected,
                read: 0,
                url: block.url,
                kind: "htsget block",
            }));
        } else {
            self.current = Some(Box::new(reader));
        }
        Ok(true)
    }
}

impl Read for HtsgetStream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        loop {
            if let Some(cur) = self.current.as_mut() {
                let n = cur.read(buf)?;
                if n > 0 {
                    return Ok(n);
                }
                self.current = None;
            }
            if !self.open_next()? {
                return Ok(0);
            }
        }
    }
}
