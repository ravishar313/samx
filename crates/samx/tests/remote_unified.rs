#![cfg(feature = "remote")]
//! End-to-end tests verifying unified remote I/O across all subcommands wired in PR 2:
//! `stats`, `fastq`, `fasta`, `dict`, `cram-size`, `quickcheck`, `head`, `cat`, `reheader`,
//! `index` (to local output), `depth`/`coverage` on remote CRAM, `idxstats` (index-only without
//! downloading the full BAM), `samples -i`, `reference -e`, CRAM write with remote `-T`,
//! `faidx` with `##idx##`, and `htsget://` CLI region translation.

use std::collections::HashMap;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::net::TcpListener;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};
use std::thread;

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("samx-unified-{tag}-{}", std::process::id()));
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

struct LoggedServer {
    base: String,
    host_port: String,
    stop: Arc<AtomicBool>,
    requests: Arc<Mutex<Vec<String>>>,
    bam_bytes_sent: Arc<AtomicUsize>,
    handle: Option<thread::JoinHandle<()>>,
}

impl LoggedServer {
    fn start(root: PathBuf, htsget_bam: PathBuf) -> Self {
        let listener = TcpListener::bind("127.0.0.1:0").expect("bind");
        let addr = listener.local_addr().unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let requests = Arc::new(Mutex::new(Vec::new()));
        let bam_bytes_sent = Arc::new(AtomicUsize::new(0));
        let st = Arc::clone(&stop);
        let reqs = Arc::clone(&requests);
        let bbs = Arc::clone(&bam_bytes_sent);
        let host_port = addr.to_string();
        let hp = host_port.clone();
        let handle = thread::spawn(move || {
            while !st.load(Ordering::Relaxed) {
                let Ok((mut conn, _)) = listener.accept() else {
                    break;
                };
                if st.load(Ordering::Relaxed) {
                    break;
                }
                let root = root.clone();
                let htsget_bam = htsget_bam.clone();
                let reqs = Arc::clone(&reqs);
                let bbs = Arc::clone(&bbs);
                let hp = hp.clone();
                thread::spawn(move || serve(&mut conn, &root, &htsget_bam, &hp, &reqs, &bbs));
            }
        });
        Self {
            base: format!("http://{addr}"),
            host_port,
            stop,
            requests,
            bam_bytes_sent,
            handle: Some(handle),
        }
    }
}

impl Drop for LoggedServer {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        let _ = std::net::TcpStream::connect(&self.host_port);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

fn serve(
    conn: &mut std::net::TcpStream,
    root: &Path,
    htsget_bam: &Path,
    host_port: &str,
    requests: &Mutex<Vec<String>>,
    bam_bytes_sent: &AtomicUsize,
) {
    let mut reader = BufReader::new(conn.try_clone().unwrap());
    let mut line = String::new();
    if reader.read_line(&mut line).is_err() || line.is_empty() {
        return;
    }
    let raw_path = line.split_whitespace().nth(1).unwrap_or("/").to_string();
    requests.lock().unwrap().push(raw_path.clone());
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
    let (path_only, _query) = raw_path.split_once('?').unwrap_or((&raw_path, ""));
    if path_only == "/htsget/reads" {
        let ticket = format!(
            "{{\"htsget\":{{\"format\":\"BAM\",\"urls\":[{{\"url\":\"http://{host_port}/htsget/blob\"}}]}}}}"
        );
        let hdr = format!(
            "HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
            ticket.len()
        );
        let _ = conn.write_all(hdr.as_bytes());
        let _ = conn.write_all(ticket.as_bytes());
        return;
    }
    if path_only == "/htsget/blob" {
        let data = fs::read(htsget_bam).unwrap();
        let hdr = format!(
            "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
            data.len()
        );
        let _ = conn.write_all(hdr.as_bytes());
        let _ = conn.write_all(&data);
        return;
    }
    let clean = path_only.trim_start_matches('/');
    let target = root.join(clean);
    let Ok(data) = fs::read(&target) else {
        let _ = conn
            .write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n");
        return;
    };
    let is_idxstats_bam = clean == "idxstats_only.bam";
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
        if is_idxstats_bam {
            bam_bytes_sent.fetch_add(slice.len(), Ordering::Relaxed);
        }
        let _ = conn.write_all(hdr.as_bytes());
        let _ = conn.write_all(slice);
        return;
    }
    let hdr = format!(
        "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
        data.len()
    );
    if is_idxstats_bam {
        bam_bytes_sent.fetch_add(data.len(), Ordering::Relaxed);
    }
    let _ = conn.write_all(hdr.as_bytes());
    let _ = conn.write_all(&data);
}

fn samx() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_samx"))
}

fn run_ok(args: &[&str], env: &HashMap<&str, &str>) -> Vec<u8> {
    let mut cmd = Command::new(samx());
    cmd.args(args);
    for (k, v) in env {
        cmd.env(k, v);
    }
    let out = cmd.output().expect("spawn samx");
    assert!(
        out.status.success(),
        "samx {:?} failed (status {:?})\nstderr: {}",
        args,
        out.status,
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

#[test]
fn unified_remote_subcommands_match_local() {
    let tmp = TempDir::new("all");
    let root = tmp.0.join("srv");
    fs::create_dir_all(&root).unwrap();

    let ref_fa = root.join("ref.fa");
    fs::write(
        &ref_fa,
        b">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    )
    .unwrap();
    let empty_env = HashMap::new();
    run_ok(&["faidx", ref_fa.to_str().unwrap()], &empty_env);
    let alt_fai = root.join("custom.fai");
    fs::copy(root.join("ref.fa.fai"), &alt_fai).unwrap();

    let sam_path = root.join("in.sam");
    fs::write(
        &sam_path,
        b"@HD\tVN:1.6\tSO:coordinate\n\
          @SQ\tSN:chr1\tLN:64\n\
          @RG\tID:rg1\tSM:sampleA\n\
          r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\tMD:Z:10\n\
          r2\t0\tchr1\t21\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rg1\tMD:Z:10\n",
    )
    .unwrap();
    let new_hdr = root.join("hdr.sam");
    fs::write(
        &new_hdr,
        b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:64\n@RG\tID:rg1\tSM:sampleA\n@CO\treheadered\n",
    )
    .unwrap();

    let bam_path = root.join("sample.bam");
    run_ok(
        &[
            "view",
            "-b",
            "-o",
            bam_path.to_str().unwrap(),
            sam_path.to_str().unwrap(),
        ],
        &empty_env,
    );
    run_ok(&["index", bam_path.to_str().unwrap()], &empty_env);

    // Copy for idxstats-only verification.
    let idx_bam = root.join("idxstats_only.bam");
    fs::copy(&bam_path, &idx_bam).unwrap();
    fs::copy(
        root.join("sample.bam.bai"),
        root.join("idxstats_only.bam.bai"),
    )
    .unwrap();

    // Build CRAM with embedded reference + .crai for depth/coverage/cram-size/reference -e.
    let cram_path = root.join("embed.cram");
    run_ok(
        &[
            "view",
            "-C",
            "-T",
            ref_fa.to_str().unwrap(),
            "--output-fmt-option",
            "embed_ref=1",
            "-o",
            cram_path.to_str().unwrap(),
            bam_path.to_str().unwrap(),
        ],
        &empty_env,
    );
    run_ok(&["index", cram_path.to_str().unwrap()], &empty_env);

    let srv = LoggedServer::start(root.clone(), bam_path.clone());
    let bam_url = format!("{}/sample.bam", srv.base);
    let idx_bam_url = format!("{}/idxstats_only.bam", srv.base);
    let cram_url = format!("{}/embed.cram", srv.base);
    let ref_url = format!("{}/ref.fa", srv.base);
    let sam_url = format!("{}/in.sam", srv.base);
    let hdr_url = format!("{}/hdr.sam", srv.base);

    // 1. stats
    let local_stats = run_ok(&["stats", bam_path.to_str().unwrap()], &empty_env);
    let remote_stats = run_ok(&["stats", &bam_url], &empty_env);
    let strip_cmd = |b: &[u8]| {
        String::from_utf8_lossy(b)
            .lines()
            .filter(|l| !l.starts_with("# The command line was:"))
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(strip_cmd(&remote_stats), strip_cmd(&local_stats));

    // 2. fastq + fasta
    assert_eq!(
        run_ok(&["fastq", &bam_url], &empty_env),
        run_ok(&["fastq", bam_path.to_str().unwrap()], &empty_env)
    );
    assert_eq!(
        run_ok(&["fasta", &bam_url], &empty_env),
        run_ok(&["fasta", bam_path.to_str().unwrap()], &empty_env)
    );

    // 3. dict
    let local_dict = run_ok(
        &["dict", "--no-header", ref_fa.to_str().unwrap()],
        &empty_env,
    );
    let remote_dict = run_ok(&["dict", "--no-header", &ref_url], &empty_env);
    let strip_ur = |b: &[u8]| {
        String::from_utf8_lossy(b)
            .lines()
            .map(|l| {
                l.split('\t')
                    .filter(|f| !f.starts_with("UR:"))
                    .collect::<Vec<_>>()
                    .join("\t")
            })
            .collect::<Vec<_>>()
            .join("\n")
    };
    assert_eq!(strip_ur(&remote_dict), strip_ur(&local_dict));

    // 4. cram-size
    assert_eq!(
        run_ok(&["cram-size", &cram_url], &empty_env),
        run_ok(&["cram-size", cram_path.to_str().unwrap()], &empty_env)
    );

    // 5. quickcheck (BAM + CRAM)
    run_ok(&["quickcheck", &bam_url, &cram_url], &empty_env);

    // 6. head
    assert_eq!(
        run_ok(&["head", "-n", "1", &bam_url], &empty_env),
        run_ok(&["head", "-n", "1", bam_path.to_str().unwrap()], &empty_env)
    );

    // 7. cat (remote BAM + remote CRAM)
    let cat_bam_out = tmp.0.join("cat.bam");
    run_ok(
        &[
            "cat",
            "--no-PG",
            "-o",
            cat_bam_out.to_str().unwrap(),
            &bam_url,
            &bam_url,
        ],
        &empty_env,
    );
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &["view", "-c", cat_bam_out.to_str().unwrap()],
            &empty_env
        ))
        .trim(),
        "4"
    );
    let cat_cram_out = tmp.0.join("cat.cram");
    run_ok(
        &[
            "cat",
            "--no-PG",
            "-o",
            cat_cram_out.to_str().unwrap(),
            &cram_url,
            &cram_url,
        ],
        &empty_env,
    );
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &["view", "-c", cat_cram_out.to_str().unwrap()],
            &empty_env
        ))
        .trim(),
        "4"
    );

    // 8. reheader (streaming remote BAM + remote header; -i on remote must fail cleanly)
    let reh_bam = run_ok(&["reheader", "-P", &hdr_url, &bam_url], &empty_env);
    let reh_path = tmp.0.join("reh.bam");
    fs::write(&reh_path, &reh_bam).unwrap();
    let reh_hdr = String::from_utf8_lossy(&run_ok(
        &["view", "-H", reh_path.to_str().unwrap()],
        &empty_env,
    ))
    .into_owned();
    assert!(reh_hdr.contains("@CO\treheadered"));
    let bad_inplace = Command::new(samx())
        .args(["reheader", "-i", &hdr_url, &cram_url])
        .output()
        .unwrap();
    assert!(!bad_inplace.status.success());

    // 9. index remote BAM -> local .bai, and reject remote default destination cleanly
    let local_bai = tmp.0.join("built.bai");
    run_ok(
        &["index", "-o", local_bai.to_str().unwrap(), &bam_url],
        &empty_env,
    );
    assert_eq!(
        fs::read(&local_bai).unwrap(),
        fs::read(root.join("sample.bam.bai")).unwrap()
    );
    let bad_idx = Command::new(samx())
        .args(["index", &bam_url])
        .output()
        .unwrap();
    assert!(!bad_idx.status.success());

    // 10. depth & coverage on remote CRAM (both sequential and indexed)
    assert_eq!(
        run_ok(&["depth", &cram_url], &empty_env),
        run_ok(&["depth", cram_path.to_str().unwrap()], &empty_env)
    );
    assert_eq!(
        run_ok(&["depth", "-r", "chr1:1-15", &cram_url], &empty_env),
        run_ok(
            &["depth", "-r", "chr1:1-15", cram_path.to_str().unwrap()],
            &empty_env
        )
    );
    assert_eq!(
        run_ok(&["coverage", &cram_url], &empty_env),
        run_ok(&["coverage", cram_path.to_str().unwrap()], &empty_env)
    );

    // 11. idxstats on remote BAM: reads remote .bai directly and matches local output
    assert_eq!(
        run_ok(&["idxstats", &idx_bam_url], &empty_env),
        run_ok(&["idxstats", idx_bam.to_str().unwrap()], &empty_env)
    );
    assert!(
        srv.requests
            .lock()
            .unwrap()
            .iter()
            .any(|p| p == "/idxstats_only.bam.bai"),
        "idxstats should have fetched remote .bai"
    );
    assert!(
        srv.bam_bytes_sent.load(Ordering::Relaxed)
            <= fs::metadata(&idx_bam).unwrap().len() as usize,
        "idxstats should not re-download the BAM multiple times"
    );

    // 12. samples -i on remote BAM & CRAM
    assert_eq!(
        String::from_utf8_lossy(&run_ok(&["samples", "-i", &bam_url], &empty_env))
            .lines()
            .next(),
        Some(format!("sampleA\t{bam_url}\tY").as_str())
    );
    assert_eq!(
        String::from_utf8_lossy(&run_ok(&["samples", "-i", &cram_url], &empty_env))
            .lines()
            .next(),
        Some(format!("sampleA\t{cram_url}\tY").as_str())
    );

    // 13. reference on remote SAM and reference -e on remote CRAM (with region)
    assert_eq!(
        run_ok(&["reference", &sam_url], &empty_env),
        run_ok(&["reference", sam_path.to_str().unwrap()], &empty_env)
    );
    assert_eq!(
        run_ok(
            &["reference", "-e", "-r", "chr1:1-20", &cram_url],
            &empty_env
        ),
        run_ok(
            &[
                "reference",
                "-e",
                "-r",
                "chr1:1-20",
                cram_path.to_str().unwrap()
            ],
            &empty_env
        )
    );

    // 14. CRAM write with remote -T reference URL
    let out_cram = tmp.0.join("remote_ref_out.cram");
    run_ok(
        &[
            "view",
            "-C",
            "-T",
            &ref_url,
            "-o",
            out_cram.to_str().unwrap(),
            bam_path.to_str().unwrap(),
        ],
        &empty_env,
    );
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &["view", "-c", "-T", &ref_url, out_cram.to_str().unwrap()],
            &empty_env
        ))
        .trim(),
        "2"
    );

    // 15. faidx with ##idx## remote index URL
    let fa_with_idx = format!("{ref_url}##idx##{}/custom.fai", srv.base);
    assert_eq!(
        run_ok(&["faidx", &fa_with_idx, "chr1:1-10"], &empty_env),
        b">chr1:1-10\nACGTACGTAC\n"
    );

    // 16. htsget:// CLI region translation (verifies referenceName/start/end query + filtering)
    let mut htsget_env = HashMap::new();
    htsget_env.insert("HTSGET_INSECURE", "1");
    let htsget_url = format!("htsget://{}/htsget/reads", srv.host_port);
    let hts_out = run_ok(&["view", &htsget_url, "chr1:1-15"], &htsget_env);
    let hts_text = String::from_utf8_lossy(&hts_out);
    assert!(
        hts_text.contains("r1\t"),
        "expected r1 in region: {hts_text}"
    );
    assert!(
        !hts_text.contains("r2\t"),
        "r2 should be outside chr1:1-15: {hts_text}"
    );
    let reqs = srv.requests.lock().unwrap();
    assert!(
        reqs.iter()
            .any(|p| p == "/htsget/reads?referenceName=chr1&start=0&end=15"),
        "expected GA4GH htsget 0-based region query, got: {reqs:?}"
    );
}

#[test]
fn htsget_multi_region_dedup_end_clamping_fai_query_and_ref_path_order() {
    let tmp = TempDir::new("remote_edge_cases");
    let root = tmp.0.join("srv");
    fs::create_dir_all(&root).unwrap();
    let empty_env = HashMap::new();

    // 400 bp reference for spanning-read & end-clamping tests.
    let seq = "ACGT".repeat(100);
    let ref_fa = root.join("ref.fa");
    fs::write(&ref_fa, format!(">chr1\n{seq}\n")).unwrap();
    run_ok(&["faidx", ref_fa.to_str().unwrap()], &empty_env);

    // One 200M read spanning chr1:150-349 (overlaps both chr1:100-200 and chr1:300-400).
    let read_seq = &seq[149..349];
    let read_qual = "I".repeat(200);
    let sam_path = root.join("span.sam");
    fs::write(
        &sam_path,
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:400\n\
             span1\t0\tchr1\t150\t60\t200M\t*\t0\t0\t{read_seq}\t{read_qual}\n"
        ),
    )
    .unwrap();
    let bam_path = root.join("span.bam");
    run_ok(
        &[
            "view",
            "-b",
            "--write-index",
            "-o",
            bam_path.to_str().unwrap(),
            sam_path.to_str().unwrap(),
        ],
        &empty_env,
    );

    // Compute MD5 of chr1 via `samx dict` and stage a remote bare-sequence file at /refs/<m5>.
    let dict_out =
        String::from_utf8(run_ok(&["dict", ref_fa.to_str().unwrap()], &empty_env)).unwrap();
    let m5 = dict_out
        .lines()
        .find(|l| l.starts_with("@SQ\t"))
        .unwrap()
        .split('\t')
        .find_map(|f| f.strip_prefix("M5:"))
        .unwrap()
        .to_string();
    let refs_dir = root.join("refs");
    fs::create_dir_all(&refs_dir).unwrap();
    fs::write(refs_dir.join(&m5), &seq).unwrap();

    // Also stage a local REF_PATH directory with the SAME valid sequence to test ordering.
    let local_refs = tmp.0.join("local_refs");
    fs::create_dir_all(&local_refs).unwrap();
    fs::write(local_refs.join(&m5), &seq).unwrap();

    let srv = LoggedServer::start(root.clone(), bam_path.clone());
    let mut htsget_env = HashMap::new();
    htsget_env.insert("HTSGET_INSECURE", "1");
    let htsget_url = format!("htsget://{}/htsget/reads", srv.host_port);

    // 1. `view -c -M` MUST deduplicate spanning reads across regions (1, matching local BAM).
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &[
                "view",
                "-c",
                "-M",
                bam_path.to_str().unwrap(),
                "chr1:100-200",
                "chr1:300-400"
            ],
            &empty_env,
        ))
        .trim(),
        "1"
    );
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &[
                "view",
                "-c",
                "-M",
                &htsget_url,
                "chr1:100-200",
                "chr1:300-400"
            ],
            &htsget_env,
        ))
        .trim(),
        "1"
    );

    // 2. Without `-M`, `view -c` intentionally emits the spanning read once per region (2, matching local BAM).
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &[
                "view",
                "-c",
                bam_path.to_str().unwrap(),
                "chr1:100-200",
                "chr1:300-400"
            ],
            &empty_env,
        ))
        .trim(),
        "2"
    );
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &["view", "-c", &htsget_url, "chr1:100-200", "chr1:300-400"],
            &htsget_env,
        ))
        .trim(),
        "2"
    );

    // 3. htsget `end` past `@SQ LN` (400) is clamped to `end=400`.
    assert_eq!(
        String::from_utf8_lossy(&run_ok(
            &["view", "-c", &htsget_url, "chr1:150-5000"],
            &htsget_env,
        ))
        .trim(),
        "1"
    );
    {
        let reqs = srv.requests.lock().unwrap();
        assert!(
            reqs.iter()
                .any(|p| p == "/htsget/reads?referenceName=chr1&start=149&end=400"),
            "expected clamped end=400 in htsget request, got: {reqs:?}"
        );
    }

    // 4. Remote FASTA with `?query` preserves query on `.fai` lookup.
    let fa_query_url = format!("{}/ref.fa?token=abc", srv.base);
    assert_eq!(
        run_ok(&["faidx", &fa_query_url, "chr1:1-8"], &empty_env),
        b">chr1:1-8\nACGTACGT\n"
    );
    {
        let reqs = srv.requests.lock().unwrap();
        assert!(
            reqs.iter().any(|p| p == "/ref.fa.fai?token=abc"),
            "expected .fai?token=abc request, got: {reqs:?}"
        );
    }

    // 5. Left-to-right REF_PATH ordering + single remote MD5 fetch during CRAM write without REF_CACHE.
    let bam_m5 = tmp.0.join("with_m5.bam");
    let sam_m5 = tmp.0.join("with_m5.sam");
    fs::write(
        &sam_m5,
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:400\tM5:{m5}\n\
             span1\t0\tchr1\t150\t60\t200M\t*\t0\t0\t{read_seq}\t{read_qual}\n"
        ),
    )
    .unwrap();
    run_ok(
        &[
            "view",
            "-b",
            "-o",
            bam_m5.to_str().unwrap(),
            sam_m5.to_str().unwrap(),
        ],
        &empty_env,
    );

    // 5a. Local entry first in REF_PATH: must NOT hit remote `/refs/<m5>`.
    let sep = if cfg!(windows) { ";" } else { ":" };
    let local_first = format!("{}/%s{sep}{}/refs/%s", local_refs.display(), srv.base);
    let cram_local_first = tmp.0.join("local_first.cram");
    let out = Command::new(samx())
        .env("REF_PATH", &local_first)
        .env_remove("REF_CACHE")
        .args([
            "view",
            "-C",
            "-o",
            cram_local_first.to_str().unwrap(),
            bam_m5.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "local-first REF_PATH failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let remote_hits_before = srv
        .requests
        .lock()
        .unwrap()
        .iter()
        .filter(|p| p.starts_with("/refs/"))
        .count();
    assert_eq!(
        remote_hits_before, 0,
        "local REF_PATH entry should have satisfied lookup before remote"
    );

    // 5b. Remote entry first in REF_PATH (no REF_CACHE): hits remote `/refs/<m5>` ONCE
    //     (reused from in-memory cache between md5_of and load).
    let remote_first = format!("{}/refs/%s{sep}{}/%s", srv.base, local_refs.display());
    let cram_remote_first = tmp.0.join("remote_first.cram");
    let out = Command::new(samx())
        .env("REF_PATH", &remote_first)
        .env_remove("REF_CACHE")
        .args([
            "view",
            "-C",
            "-o",
            cram_remote_first.to_str().unwrap(),
            bam_m5.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "remote-first REF_PATH failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let remote_hits_after = srv
        .requests
        .lock()
        .unwrap()
        .iter()
        .filter(|p| p.starts_with("/refs/"))
        .count();
    assert_eq!(
        remote_hits_after, 1,
        "remote-first REF_PATH should fetch /refs/<m5> exactly once, got {remote_hits_after}"
    );
}
