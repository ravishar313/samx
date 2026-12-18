#![cfg(feature = "remote")]
//! End-to-end tests for HTTP/HTTPS remote alignment reads, indexed Range slicing (BAM + CRAM),
//! `##idx##` index URLs, remote `-T` FASTA references, and CRAM `REF_PATH` -> `REF_CACHE` caching.

use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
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

struct FileServer {
    base: String,
    stop: Arc<AtomicBool>,
    handle: Option<thread::JoinHandle<()>>,
}

impl FileServer {
    fn start(root: PathBuf) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind");
        let addr = listener.local_addr().unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let st = Arc::clone(&stop);
        let handle = thread::spawn(move || {
            while !st.load(Ordering::Relaxed) {
                let Ok((mut conn, _)) = listener.accept() else {
                    break;
                };
                if st.load(Ordering::Relaxed) {
                    break;
                }
                let root = root.clone();
                thread::spawn(move || serve(&mut conn, &root));
            }
        });
        Self {
            base: format!("http://{addr}"),
            stop,
            handle: Some(handle),
        }
    }
}

impl Drop for FileServer {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        let _ = std::net::TcpStream::connect(self.base.trim_start_matches("http://"));
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

fn serve(conn: &mut std::net::TcpStream, root: &Path) {
    let mut reader = BufReader::new(conn.try_clone().unwrap());
    let mut line = String::new();
    if reader.read_line(&mut line).is_err() || line.is_empty() {
        return;
    }
    let raw_path = line.split_whitespace().nth(1).unwrap_or("/");
    let clean = raw_path
        .split_once('?')
        .map_or(raw_path, |(p, _)| p)
        .trim_start_matches('/');
    let mut range: Option<String> = None;
    loop {
        let mut h = String::new();
        if reader.read_line(&mut h).is_err() || h.trim().is_empty() {
            break;
        }
        if let Some((k, v)) = h.split_once(':')
            && k.eq_ignore_ascii_case("range")
        {
            range = Some(v.trim().to_string());
        }
    }
    let target = root.join(clean);
    let Ok(data) = fs::read(&target) else {
        let _ = conn
            .write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n");
        return;
    };
    if let Some(r) = range
        && let Some(spec) = r.strip_prefix("bytes=")
        && let Some((s, e)) = spec.split_once('-')
        && let Ok(start) = s.parse::<usize>()
    {
        if start >= data.len() {
            let hdr = format!(
                "HTTP/1.1 416 Range Not Satisfiable\r\nContent-Range: bytes */{}\r\nContent-Length: 0\r\nConnection: close\r\n\r\n",
                data.len()
            );
            let _ = conn.write_all(hdr.as_bytes());
            return;
        }
        let end = e
            .parse::<usize>()
            .unwrap_or(data.len() - 1)
            .min(data.len() - 1);
        let slice = &data[start..=end];
        let hdr = format!(
            "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end}/{}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
            data.len(),
            slice.len()
        );
        let _ = conn.write_all(hdr.as_bytes());
        let _ = conn.write_all(slice);
        return;
    }
    let hdr = format!(
        "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
        data.len()
    );
    let _ = conn.write_all(hdr.as_bytes());
    let _ = conn.write_all(&data);
}

fn samx() -> Command {
    Command::new(env!("CARGO_BIN_EXE_samx"))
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

#[test]
fn remote_bam_cram_and_ref_path() {
    let tmp = TempDir::new("remote-http");
    let www = tmp.0.join("www");
    let md5_dir = www.join("md5");
    let bad_dir = www.join("bad");
    fs::create_dir_all(&md5_dir).unwrap();
    fs::create_dir_all(&bad_dir).unwrap();

    // 400 bp synthetic reference on chr1.
    let seq = "ACGTACGTNNTTGGCCAACCGGTTAACCGGAATTCCGGAA".repeat(10);
    let mut hasher = Md5::new();
    hasher.update(seq.as_bytes());
    let m5: String = hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect();
    fs::write(md5_dir.join(&m5), seq.as_bytes()).unwrap();
    fs::write(bad_dir.join(&m5), b"WRONG_SEQUENCE").unwrap();

    let fa = www.join("ref.fa");
    fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    run_ok(samx().args(["faidx", fa.to_str().unwrap()]));

    let sam_path = tmp.0.join("in.sam");
    let mut sam_text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\tM5:{m5}\n",
        seq.len()
    );
    for i in 0..20 {
        let pos = 1 + i * 15;
        let read = &seq[pos - 1..pos - 1 + 20];
        let qual = "I".repeat(20);
        sam_text.push_str(&format!(
            "r{i:02}\t0\tchr1\t{pos}\t60\t20M\t*\t0\t0\t{read}\t{qual}\n"
        ));
    }
    fs::write(&sam_path, &sam_text).unwrap();

    let bam = www.join("sample.bam");
    let alt_bai = www.join("alt.bai");
    let cram = www.join("sample.cram");
    run_ok(samx().args([
        "view",
        "-b",
        "--no-PG",
        "-o",
        bam.to_str().unwrap(),
        sam_path.to_str().unwrap(),
    ]));
    run_ok(samx().args(["index", bam.to_str().unwrap()]));
    fs::copy(www.join("sample.bam.bai"), &alt_bai).unwrap();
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

    let srv = FileServer::start(www.clone());
    let bam_url = format!("{}/sample.bam", srv.base);
    let cram_url = format!("{}/sample.cram", srv.base);
    let fa_url = format!("{}/ref.fa", srv.base);

    // 1. Sequential BAM read.
    let exp_all = run_ok(samx().args(["view", "-h", "--no-PG", bam.to_str().unwrap()]));
    let got_all = run_ok(samx().args(["view", "-h", "--no-PG", &bam_url]));
    assert_eq!(got_all, exp_all);

    // 2. Indexed BAM region slicing (auto-discovered .bai).
    let exp_reg = run_ok(samx().args([
        "view",
        "-h",
        "--no-PG",
        bam.to_str().unwrap(),
        "chr1:50-120",
    ]));
    let got_reg = run_ok(samx().args(["view", "-h", "--no-PG", &bam_url, "chr1:50-120"]));
    assert_eq!(got_reg, exp_reg);

    // 3. Explicit ##idx## index URL.
    let idx_spec = format!("{bam_url}##idx##{}/alt.bai", srv.base);
    let got_idx = run_ok(samx().args(["view", "-h", "--no-PG", &idx_spec, "chr1:50-120"]));
    assert_eq!(got_idx, exp_reg);

    // 4. Remote CRAM indexed slicing with remote -T FASTA.
    let exp_cram = run_ok(samx().args([
        "view",
        "--no-PG",
        "-T",
        fa.to_str().unwrap(),
        cram.to_str().unwrap(),
        "chr1:50-120",
    ]));
    let got_cram =
        run_ok(samx().args(["view", "--no-PG", "-T", &fa_url, &cram_url, "chr1:50-120"]));
    assert_eq!(got_cram, exp_cram);

    // Remove local FASTA so steps 5 & 6 cannot fall back to @SQ UR:.
    fs::remove_file(&fa).unwrap();
    fs::remove_file(www.join("ref.fa.fai")).unwrap();

    // 5. Remote CRAM REF_PATH -> atomic REF_CACHE population (`%2s` consumes chars, htslib-style).
    let cache_root = tmp.0.join("refcache");
    let cache_tmpl = format!("{}/%2s/%2s/%s", cache_root.display());
    let ref_path = format!("{}/md5/%s", srv.base);
    let got_refpath = run_ok(
        samx()
            .env("REF_PATH", &ref_path)
            .env("REF_CACHE", &cache_tmpl)
            .args(["view", "--no-PG", &cram_url, "chr1:50-120"]),
    );
    assert_eq!(got_refpath, exp_cram);
    let cached_file = cache_root.join(&m5[0..2]).join(&m5[2..4]).join(&m5[4..]);
    assert_eq!(fs::read(&cached_file).unwrap(), seq.as_bytes());
    let parent_entries: Vec<_> = fs::read_dir(cached_file.parent().unwrap())
        .unwrap()
        .map(|e| e.unwrap().file_name().to_string_lossy().into_owned())
        .collect();
    assert_eq!(
        parent_entries,
        vec![m5[4..].to_string()],
        "leftover temp files in REF_CACHE"
    );

    // 6. Corrupted REF_PATH response (MD5 mismatch) is rejected and not cached.
    let bad_cache = tmp.0.join("badcache");
    let bad_status = samx()
        .env("REF_PATH", format!("{}/bad/%s", srv.base))
        .env("REF_CACHE", format!("{}/%s", bad_cache.display()))
        .args(["view", "--no-PG", &cram_url])
        .output()
        .unwrap();
    assert!(
        !bad_status.status.success(),
        "corrupted REF_PATH should fail"
    );
    assert!(
        !bad_cache.join(&m5).exists(),
        "corrupted REF_PATH must not poison REF_CACHE"
    );

    // 7. Missing URL fails cleanly.
    let miss = samx()
        .args(["view", &format!("{}/missing.bam", srv.base)])
        .output()
        .unwrap();
    assert!(!miss.status.success());
}
