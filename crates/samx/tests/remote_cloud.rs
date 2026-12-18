#![cfg(feature = "remote")]
//! End-to-end tests for S3 (`s3://`), GCS (`gs://`), and GA4GH htsget (`htsget://`) remote reads,
//! plus `sort`, `depth`, `mpileup`, `flagstat`, and `REF_PATH=s3://…` against loopback mock
//! servers.

use std::collections::HashMap;
use std::fs;
use std::io::{BufRead, BufReader, Read, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

use md5::{Digest, Md5};

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("samx-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create temp dir");
        Self(dir)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

#[derive(Clone, Debug)]
struct RecordedReq {
    method: String,
    target: String,
    headers: HashMap<String, String>,
    body: String,
}

type Handler = dyn Fn(&RecordedReq) -> (u16, Vec<(String, String)>, Vec<u8>) + Send + Sync;

struct MockServer {
    addr: String,
    stop: Arc<AtomicBool>,
    log: Arc<Mutex<Vec<RecordedReq>>>,
    handle: Option<thread::JoinHandle<()>>,
}

impl MockServer {
    fn start(handler: Arc<Handler>) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind");
        let addr = listener.local_addr().unwrap().to_string();
        let stop = Arc::new(AtomicBool::new(false));
        let log = Arc::new(Mutex::new(Vec::new()));
        let st = Arc::clone(&stop);
        let lg = Arc::clone(&log);
        let handle = thread::spawn(move || {
            while !st.load(Ordering::Relaxed) {
                let Ok((mut conn, _)) = listener.accept() else {
                    break;
                };
                if st.load(Ordering::Relaxed) {
                    break;
                }
                let h = Arc::clone(&handler);
                let l = Arc::clone(&lg);
                thread::spawn(move || serve(&mut conn, &*h, &l));
            }
        });
        Self {
            addr,
            stop,
            log,
            handle: Some(handle),
        }
    }

    fn base(&self) -> String {
        format!("http://{}", self.addr)
    }

    fn take_log(&self) -> Vec<RecordedReq> {
        std::mem::take(&mut *self.log.lock().unwrap())
    }
}

impl Drop for MockServer {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        let _ = std::net::TcpStream::connect(&self.addr);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

fn serve(conn: &mut std::net::TcpStream, handler: &Handler, log: &Mutex<Vec<RecordedReq>>) {
    let mut reader = BufReader::new(conn.try_clone().unwrap());
    let mut req_line = String::new();
    if reader.read_line(&mut req_line).is_err() || req_line.is_empty() {
        return;
    }
    let mut parts = req_line.split_whitespace();
    let method = parts.next().unwrap_or("GET").to_string();
    let target = parts.next().unwrap_or("/").to_string();
    let mut headers = HashMap::new();
    loop {
        let mut line = String::new();
        if reader.read_line(&mut line).is_err() || line.trim().is_empty() {
            break;
        }
        if let Some((k, v)) = line.split_once(':') {
            headers.insert(k.trim().to_ascii_lowercase(), v.trim().to_string());
        }
    }
    let cl: usize = headers
        .get("content-length")
        .and_then(|v| v.parse().ok())
        .unwrap_or(0);
    let mut body_bytes = vec![0u8; cl];
    if cl > 0 {
        let _ = reader.read_exact(&mut body_bytes);
    }
    let rec = RecordedReq {
        method,
        target,
        headers,
        body: String::from_utf8_lossy(&body_bytes).into_owned(),
    };
    log.lock().unwrap().push(rec.clone());
    let (status, resp_hdrs, resp_body) = handler(&rec);
    let reason = match status {
        200 => "OK",
        206 => "Partial Content",
        301 => "Moved Permanently",
        400 => "Bad Request",
        401 => "Unauthorized",
        403 => "Forbidden",
        404 => "Not Found",
        416 => "Range Not Satisfiable",
        _ => "Error",
    };
    let mut head = format!(
        "HTTP/1.1 {status} {reason}\r\nContent-Length: {}\r\nConnection: close\r\n",
        resp_body.len()
    );
    for (k, v) in resp_hdrs {
        head.push_str(&format!("{k}: {v}\r\n"));
    }
    head.push_str("\r\n");
    let _ = conn.write_all(head.as_bytes());
    let _ = conn.write_all(&resp_body);
}

fn range_response(data: &[u8], range: Option<&str>) -> (u16, Vec<(String, String)>, Vec<u8>) {
    if let Some(r) = range
        && let Some(spec) = r.strip_prefix("bytes=")
        && let Some((s, e)) = spec.split_once('-')
        && let Ok(start) = s.parse::<usize>()
    {
        if start >= data.len() {
            return (
                416,
                vec![("Content-Range".into(), format!("bytes */{}", data.len()))],
                Vec::new(),
            );
        }
        let end = if e.is_empty() {
            data.len() - 1
        } else {
            e.parse::<usize>()
                .unwrap_or(data.len() - 1)
                .min(data.len() - 1)
        };
        return (
            206,
            vec![(
                "Content-Range".into(),
                format!("bytes {start}-{end}/{}", data.len()),
            )],
            data[start..=end].to_vec(),
        );
    }
    (200, Vec::new(), data.to_vec())
}

fn b64_encode(bytes: &[u8]) -> String {
    const TBL: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let b0 = u32::from(chunk[0]);
        let b1 = u32::from(*chunk.get(1).unwrap_or(&0));
        let b2 = u32::from(*chunk.get(2).unwrap_or(&0));
        let n = (b0 << 16) | (b1 << 8) | b2;
        out.push(TBL[((n >> 18) & 63) as usize] as char);
        out.push(TBL[((n >> 12) & 63) as usize] as char);
        out.push(if chunk.len() > 1 {
            TBL[((n >> 6) & 63) as usize] as char
        } else {
            '='
        });
        out.push(if chunk.len() > 2 {
            TBL[(n & 63) as usize] as char
        } else {
            '='
        });
    }
    out
}

fn samx() -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_samx"));
    c.env("AWS_EC2_METADATA_DISABLED", "true")
        .env("GCE_METADATA_DISABLED", "true")
        .env_remove("AWS_ACCESS_KEY_ID")
        .env_remove("AWS_SECRET_ACCESS_KEY")
        .env_remove("AWS_SESSION_TOKEN")
        .env_remove("AWS_REGION")
        .env_remove("AWS_DEFAULT_REGION")
        .env_remove("AWS_PROFILE")
        .env_remove("AWS_SHARED_CREDENTIALS_FILE")
        .env_remove("AWS_ENDPOINT_URL")
        .env_remove("AWS_ENDPOINT_URL_S3")
        .env_remove("AWS_REQUEST_PAYER")
        .env_remove("GCS_OAUTH_TOKEN")
        .env_remove("GOOGLE_OAUTH_ACCESS_TOKEN")
        .env_remove("GOOGLE_APPLICATION_CREDENTIALS")
        .env_remove("GCS_ENDPOINT_URL")
        .env_remove("STORAGE_EMULATOR_HOST")
        .env_remove("GCS_USER_PROJECT")
        .env_remove("HTSGET_AUTH_TOKEN")
        .env_remove("HTSGET_INSECURE");
    c
}

fn run_ok(cmd: &mut Command) -> Vec<u8> {
    let out = cmd.output().expect("spawn samx");
    assert!(
        out.status.success(),
        "samx failed ({:?}):\n{}",
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

fn make_fixtures(dir: &Path) -> (PathBuf, PathBuf, PathBuf, String) {
    let seq = "ACGTACGTNNTTGGCCAACCGGTTAACCGGAATTCCGGAA".repeat(10);
    let mut hasher = Md5::new();
    hasher.update(seq.as_bytes());
    let m5: String = hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    let fa = dir.join("ref.fa");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    run_ok(samx().args(["faidx", fa.to_str().unwrap()]));

    let sam = dir.join("in.sam");
    let mut text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\tM5:{m5}\n",
        seq.len()
    );
    for i in 0..20 {
        let pos = 1 + i * 15;
        let read = &seq[pos - 1..pos - 1 + 20];
        let qual = "I".repeat(20);
        text.push_str(&format!(
            "r{i:02}\t0\tchr1\t{pos}\t60\t20M\t*\t0\t0\t{read}\t{qual}\n"
        ));
    }
    fs::write(&sam, &text).unwrap();

    let bam = dir.join("sample.bam");
    let cram = dir.join("sample.cram");
    run_ok(samx().args([
        "view",
        "-b",
        "--no-PG",
        "-o",
        bam.to_str().unwrap(),
        sam.to_str().unwrap(),
    ]));
    run_ok(samx().args(["index", bam.to_str().unwrap()]));
    run_ok(samx().args([
        "view",
        "-C",
        "--no-PG",
        "-T",
        fa.to_str().unwrap(),
        "-o",
        cram.to_str().unwrap(),
        bam.to_str().unwrap(),
    ]));
    run_ok(samx().args(["index", cram.to_str().unwrap()]));
    (bam, cram, fa, m5)
}

#[test]
fn s3_gcs_htsget_and_core_readers() {
    let tmp = TempDir::new("remote-cloud");
    let (bam_path, cram_path, fa_path, m5) = make_fixtures(&tmp.0);
    let bam = Arc::new(fs::read(&bam_path).unwrap());
    let bai = Arc::new(fs::read(tmp.0.join("sample.bam.bai")).unwrap());
    let cram = Arc::new(fs::read(&cram_path).unwrap());
    let crai = Arc::new(fs::read(tmp.0.join("sample.cram.crai")).unwrap());
    let ref_seq = Arc::new(
        "ACGTACGTNNTTGGCCAACCGGTTAACCGGAATTCCGGAA"
            .repeat(10)
            .into_bytes(),
    );

    let exp_view = run_ok(samx().args(["view", "-h", "--no-PG", bam_path.to_str().unwrap()]));
    let exp_reg = run_ok(samx().args([
        "view",
        "-h",
        "--no-PG",
        bam_path.to_str().unwrap(),
        "chr1:50-120",
    ]));
    let exp_flagstat = run_ok(samx().args(["flagstat", bam_path.to_str().unwrap()]));
    let exp_sort =
        run_ok(samx().args(["sort", "--no-PG", "-O", "sam", bam_path.to_str().unwrap()]));
    let exp_depth = run_ok(samx().args(["depth", "-r", "chr1:50-120", bam_path.to_str().unwrap()]));
    let exp_mpileup = run_ok(samx().args([
        "mpileup",
        "-r",
        "chr1:50-120",
        "--no-BAQ",
        bam_path.to_str().unwrap(),
    ]));
    let exp_cram_reg = run_ok(samx().args([
        "view",
        "--no-PG",
        "-T",
        fa_path.to_str().unwrap(),
        cram_path.to_str().unwrap(),
        "chr1:50-120",
    ]));

    // 1. S3 mock server (path-style /my-bucket/...).
    let (b, bi, c, ci, rs, m5c) = (
        Arc::clone(&bam),
        Arc::clone(&bai),
        Arc::clone(&cram),
        Arc::clone(&crai),
        Arc::clone(&ref_seq),
        m5.clone(),
    );
    let s3_srv = MockServer::start(Arc::new(move |req| {
        let path = req
            .target
            .split_once('?')
            .map_or(req.target.as_str(), |(p, _)| p);
        let rng = req.headers.get("range").map(String::as_str);
        if path == "/my-bucket/sample.bam" {
            range_response(&b, rng)
        } else if path == "/my-bucket/sample.bam.bai" {
            range_response(&bi, rng)
        } else if path == "/my-bucket/sample.cram" {
            range_response(&c, rng)
        } else if path == "/my-bucket/sample.cram.crai" {
            range_response(&ci, rng)
        } else if path == format!("/my-bucket/md5/{m5c}") {
            range_response(&rs, rng)
        } else {
            (404, Vec::new(), Vec::new())
        }
    }));

    let s3_base = s3_srv.base();
    let s3_cmd = |args: &[&str]| {
        let mut c = samx();
        c.args(args)
            .env("AWS_ENDPOINT_URL", &s3_base)
            .env("AWS_ACCESS_KEY_ID", "AKIAIOSFODNN7EXAMPLE")
            .env(
                "AWS_SECRET_ACCESS_KEY",
                "wJalrXUtnFEMI/K7MDENG/bPxRfiCYEXAMPLEKEY",
            )
            .env("AWS_SESSION_TOKEN", "sess-1")
            .env("AWS_REGION", "us-east-1")
            .env("AWS_REQUEST_PAYER", "requester");
        c
    };

    assert_eq!(
        run_ok(&mut s3_cmd(&[
            "view",
            "-h",
            "--no-PG",
            "s3://my-bucket/sample.bam"
        ])),
        exp_view
    );
    assert_eq!(
        run_ok(&mut s3_cmd(&[
            "view",
            "-h",
            "--no-PG",
            "s3://my-bucket/sample.bam",
            "chr1:50-120"
        ])),
        exp_reg
    );
    assert_eq!(
        run_ok(&mut s3_cmd(&["flagstat", "s3://my-bucket/sample.bam"])),
        exp_flagstat
    );
    assert_eq!(
        run_ok(&mut s3_cmd(&[
            "mpileup",
            "-r",
            "chr1:50-120",
            "--no-BAQ",
            "s3://my-bucket/sample.bam"
        ])),
        exp_mpileup
    );
    // CRAM with REF_PATH=s3://… (remove local ref.fa first so UR cannot satisfy it).
    fs::remove_file(&fa_path).unwrap();
    fs::remove_file(tmp.0.join("ref.fa.fai")).unwrap();
    let ref_cache = tmp.0.join("cache");
    assert_eq!(
        run_ok(
            s3_cmd(&[
                "view",
                "--no-PG",
                "s3://my-bucket/sample.cram",
                "chr1:50-120"
            ])
            .env("REF_PATH", "s3://my-bucket/md5/%s")
            .env("REF_CACHE", format!("{}/%2s/%2s/%s", ref_cache.display()))
        ),
        exp_cram_reg
    );
    let s3_log = s3_srv.take_log();
    assert!(!s3_log.is_empty());
    for req in &s3_log {
        let auth = req
            .headers
            .get("authorization")
            .expect("missing SigV4 Authorization");
        assert!(auth.starts_with("AWS4-HMAC-SHA256 Credential=AKIAIOSFODNN7EXAMPLE/"));
        assert_eq!(
            req.headers.get("x-amz-security-token").map(String::as_str),
            Some("sess-1")
        );
        assert_eq!(
            req.headers.get("x-amz-request-payer").map(String::as_str),
            Some("requester")
        );
        assert!(req.headers.contains_key("x-amz-date"));
        assert!(req.headers.contains_key("x-amz-content-sha256"));
    }

    // 2. GCS mock server (JSON API + OAuth Bearer + authorized_user token refresh).
    let (b, bi) = (Arc::clone(&bam), Arc::clone(&bai));
    let gcs_srv = MockServer::start(Arc::new(move |req| {
        if req.method == "POST" && req.target == "/token" {
            assert!(req.body.contains("grant_type=refresh_token"));
            assert!(req.body.contains("refresh_token=ref-tok"));
            return (
                200,
                vec![("Content-Type".into(), "application/json".into())],
                br#"{"access_token":"refreshed-tok","expires_in":3600}"#.to_vec(),
            );
        }
        let rng = req.headers.get("range").map(String::as_str);
        if req
            .target
            .starts_with("/storage/v1/b/my-bucket/o/dir%2Fsample.bam?alt=media")
        {
            range_response(&b, rng)
        } else if req
            .target
            .starts_with("/storage/v1/b/my-bucket/o/dir%2Fsample.bam.bai?alt=media")
        {
            range_response(&bi, rng)
        } else {
            (404, Vec::new(), Vec::new())
        }
    }));

    assert_eq!(
        run_ok(
            samx()
                .args([
                    "view",
                    "-h",
                    "--no-PG",
                    "gs://my-bucket/dir/sample.bam",
                    "chr1:50-120"
                ])
                .env("STORAGE_EMULATOR_HOST", &gcs_srv.addr)
                .env("GCS_OAUTH_TOKEN", "tok-123")
                .env("GCS_USER_PROJECT", "proj-1")
        ),
        exp_reg
    );
    let gcs_log = gcs_srv.take_log();
    assert!(gcs_log.iter().any(|r| {
        r.headers.get("authorization").map(String::as_str) == Some("Bearer tok-123")
            && r.target.contains("userProject=proj-1")
    }));

    let adc_path = tmp.0.join("adc.json");
    fs::write(
        &adc_path,
        format!(
            r#"{{"type":"authorized_user","client_id":"cid","client_secret":"csec","refresh_token":"ref-tok","token_uri":"{}/token"}}"#,
            gcs_srv.base()
        ),
    )
    .unwrap();
    assert_eq!(
        run_ok(
            samx()
                .args(["view", "-h", "--no-PG", "gs://my-bucket/dir/sample.bam"])
                .env("STORAGE_EMULATOR_HOST", gcs_srv.base())
                .env("GOOGLE_APPLICATION_CREDENTIALS", &adc_path)
        ),
        exp_view
    );
    let adc_log = gcs_srv.take_log();
    assert!(
        adc_log
            .iter()
            .any(|r| r.method == "POST" && r.target == "/token")
    );
    assert!(adc_log.iter().any(|r| {
        r.headers.get("authorization").map(String::as_str) == Some("Bearer refreshed-tok")
    }));

    // 3. htsget mock server (data: inline + HTTP Range block with custom header).
    let mid = bam.len() / 2;
    let first_b64 = b64_encode(&bam[..mid]);
    let (b, bi) = (Arc::clone(&bam), Arc::clone(&bai));
    let addr_cell: Arc<Mutex<String>> = Arc::new(Mutex::new(String::new()));
    let ac = Arc::clone(&addr_cell);
    let hg_srv = MockServer::start(Arc::new(move |req| {
        let rng = req.headers.get("range").map(String::as_str);
        if req.target == "/reads/sample?format=BAM" {
            assert_eq!(
                req.headers.get("authorization").map(String::as_str),
                Some("Bearer htok-9")
            );
            let base = ac.lock().unwrap().clone();
            let ticket = format!(
                r#"{{"htsget":{{"format":"BAM","urls":[{{"url":"data:application/octet-stream;base64,{first_b64}"}},{{"url":"{base}/raw/sample.bam","headers":{{"Range":"bytes={mid}-","X-Ticket":"ok"}}}}]}}}}"#
            );
            (
                200,
                vec![("Content-Type".into(), "application/json".into())],
                ticket.into_bytes(),
            )
        } else if req.target == "/raw/sample.bam" {
            if let Some(t) = req.headers.get("x-ticket") {
                assert_eq!(t, "ok");
            }
            range_response(&b, rng)
        } else if req.target == "/raw/sample.bam.bai" {
            range_response(&bi, rng)
        } else {
            (404, Vec::new(), Vec::new())
        }
    }));
    *addr_cell.lock().unwrap() = hg_srv.base();

    assert_eq!(
        run_ok(
            samx()
                .args([
                    "view",
                    "-h",
                    "--no-PG",
                    &format!("htsget://{}/reads/sample?format=BAM", hg_srv.addr),
                ])
                .env("HTSGET_INSECURE", "1")
                .env("HTSGET_AUTH_TOKEN", "htok-9")
        ),
        exp_view
    );

    // 4. Core reader migrations over HTTP (sort + indexed depth).
    let http_bam = format!("{}/raw/sample.bam", hg_srv.base());
    assert_eq!(
        run_ok(samx().args(["sort", "--no-PG", "-O", "sam", &http_bam])),
        exp_sort
    );
    assert_eq!(
        run_ok(samx().args(["depth", "-r", "chr1:50-120", &http_bam])),
        exp_depth
    );

    // 5. S3 cross-region auto-detection via 301 + x-amz-bucket-region (no AWS_REGION set).
    let (b, bi) = (Arc::clone(&bam), Arc::clone(&bai));
    let xr_srv = MockServer::start(Arc::new(move |req| {
        let auth = req
            .headers
            .get("authorization")
            .map(String::as_str)
            .unwrap_or("");
        let path = req
            .target
            .split_once('?')
            .map_or(req.target.as_str(), |(p, _)| p);
        let rng = req.headers.get("range").map(String::as_str);
        if path == "/eu-bucket/denied.bam" {
            return (
                403,
                vec![("x-amz-bucket-region".into(), "us-east-1".into())],
                Vec::new(),
            );
        }
        if !auth.contains("/eu-west-2/s3/aws4_request") {
            return (
                301,
                vec![("x-amz-bucket-region".into(), "eu-west-2".into())],
                Vec::new(),
            );
        }
        if path == "/eu-bucket/sample.bam" {
            range_response(&b, rng)
        } else if path == "/eu-bucket/sample.bam.bai" {
            range_response(&bi, rng)
        } else {
            (404, Vec::new(), Vec::new())
        }
    }));
    assert_eq!(
        run_ok(
            samx()
                .args([
                    "view",
                    "-h",
                    "--no-PG",
                    "s3://eu-bucket/sample.bam",
                    "chr1:50-120",
                ])
                .env("AWS_ENDPOINT_URL", xr_srv.base())
                .env("AWS_ACCESS_KEY_ID", "AKIAIOSFODNN7EXAMPLE")
                .env(
                    "AWS_SECRET_ACCESS_KEY",
                    "wJalrXUtnFEMI/K7MDENG/bPxRfiCYEXAMPLEKEY",
                )
        ),
        exp_reg
    );
    let xr_log = xr_srv.take_log();
    // First request tried default us-east-1 and got 301; subsequent requests (.bam + .bai) used eu-west-2.
    assert!(
        xr_log[0]
            .headers
            .get("authorization")
            .is_some_and(|a| a.contains("/us-east-1/s3/aws4_request"))
    );
    assert!(
        xr_log[1..]
            .iter()
            .all(|r| r.headers["authorization"].contains("/eu-west-2/s3/aws4_request"))
    );

    // Same-region 403 must not loop/retry.
    let denied = samx()
        .args(["view", "s3://eu-bucket/denied.bam"])
        .env("AWS_ENDPOINT_URL", xr_srv.base())
        .env("AWS_ACCESS_KEY_ID", "AKIAIOSFODNN7EXAMPLE")
        .env(
            "AWS_SECRET_ACCESS_KEY",
            "wJalrXUtnFEMI/K7MDENG/bPxRfiCYEXAMPLEKEY",
        )
        .output()
        .unwrap();
    assert!(!denied.status.success());
    assert_eq!(xr_srv.take_log().len(), 1);
}
