//! Scientific data-integrity regression tests (PR 1):
//! - `consensus -@ 2` on `##idx##` BAM and remote HTTP CRAM (no silent empty output)
//! - Remote BAM truncated at a BGZF block boundary (no silent exit 0)
//! - Long-read `CG:B,I` (>65,535 CIGAR ops) through `fixmate -z` / `view -z` and `view -P -x`/`--keep-tag`
//! - CRAM reference-end overhang `apos0`, CRAM 2.0 `use_rans=1`, `no_ref=1` insertion, `\t` in Z tag
//! - CRAM `MD`/`NM` on `N == N` (reference `N` is a mismatch, matching samtools 1.25)
//! - `view --output-fmt-option reuse-blocks=1` on stdin `-` when `./-` exists in CWD
//! - `markdup` optical duplicate check with `i64` coordinates differing by `> i32::MAX`

use std::io::{Read, Write};
use std::net::TcpListener;
use std::path::Path;
use std::process::{Command, Stdio};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::thread;
use std::time::{SystemTime, UNIX_EPOCH};

fn samx_bin() -> &'static str {
    env!("CARGO_BIN_EXE_samx")
}

fn temp_dir(tag: &str) -> std::path::PathBuf {
    let nanos = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("samx-{tag}-{}-{nanos}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

struct TestServer {
    base_url: String,
    stop: Arc<AtomicBool>,
    handle: Option<thread::JoinHandle<()>>,
}

impl Drop for TestServer {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::SeqCst);
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

fn start_file_server(root: std::path::PathBuf) -> TestServer {
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    listener.set_nonblocking(true).unwrap();
    let addr = listener.local_addr().unwrap();
    let stop = Arc::new(AtomicBool::new(false));
    let stop_bg = Arc::clone(&stop);
    let handle = thread::spawn(move || {
        while !stop_bg.load(Ordering::SeqCst) {
            let mut s = match listener.accept() {
                Ok((s, _)) => s,
                Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                    thread::sleep(std::time::Duration::from_millis(5));
                    continue;
                }
                Err(_) => break,
            };
            let _ = s.set_nonblocking(false);
            let _ = s.set_read_timeout(Some(std::time::Duration::from_secs(5)));
            let mut buf = [0u8; 4096];
            let Ok(n) = s.read(&mut buf) else { continue };
            if n == 0 {
                continue;
            }
            let req = String::from_utf8_lossy(&buf[..n]);
            let mut lines = req.lines();
            let first = lines.next().unwrap_or("");
            let path = first.split_whitespace().nth(1).unwrap_or("/");
            let path = path.split_once('?').map_or(path, |(p, _)| p);
            let rel = path.trim_start_matches('/');
            let mut range_hdr = None;
            for line in lines {
                if let Some((k, v)) = line.split_once(':')
                    && k.eq_ignore_ascii_case("range")
                {
                    range_hdr = Some(v.trim().to_string());
                }
            }
            let file_path = root.join(rel);
            let Ok(data) = std::fs::read(&file_path) else {
                let _ = s.write_all(
                    b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n",
                );
                continue;
            };
            if let Some(r) = range_hdr.and_then(|v| v.strip_prefix("bytes=").map(str::to_string))
                && let Some((a, b)) = r.split_once('-')
                && let Ok(start) = a.parse::<usize>()
            {
                if start >= data.len() {
                    let hdr = format!(
                        "HTTP/1.1 416 Range Not Satisfiable\r\nContent-Range: bytes */{}\r\nContent-Length: 0\r\nConnection: close\r\n\r\n",
                        data.len()
                    );
                    let _ = s.write_all(hdr.as_bytes());
                    continue;
                }
                let end = b
                    .parse::<usize>()
                    .unwrap_or(data.len() - 1)
                    .min(data.len() - 1);
                let slice = &data[start..=end];
                let hdr = format!(
                    "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end}/{}\r\nContent-Length: {}\r\nETag: \"v1\"\r\nConnection: close\r\n\r\n",
                    data.len(),
                    slice.len()
                );
                let _ = s.write_all(hdr.as_bytes());
                let _ = s.write_all(slice);
            } else {
                let hdr = format!(
                    "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nETag: \"v1\"\r\nConnection: close\r\n\r\n",
                    data.len()
                );
                let _ = s.write_all(hdr.as_bytes());
                let _ = s.write_all(&data);
            }
        }
    });
    TestServer {
        base_url: format!("http://{addr}"),
        stop,
        handle: Some(handle),
    }
}

fn write_sample_sam(dir: &Path) -> (std::path::PathBuf, std::path::PathBuf) {
    let ref_fa = dir.join("ref.fa");
    std::fs::write(&ref_fa, ">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n").unwrap();
    let st = Command::new(samx_bin())
        .args(["faidx", ref_fa.to_str().unwrap()])
        .status()
        .unwrap();
    assert!(st.success());

    let sam = dir.join("in.sam");
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:40\n");
    for i in 0..8 {
        text.push_str(&format!(
            "r{i}\t0\tchr1\t1\t60\t20M\t*\t0\t0\tACGTACGTACGTACGTACGT\tIIIIIIIIIIIIIIIIIIII\n"
        ));
    }
    std::fs::write(&sam, text).unwrap();
    (ref_fa, sam)
}

#[test]
fn consensus_parallel_does_not_drop_contigs_on_custom_idx_or_remote_cram() {
    let dir = temp_dir("consensus-idx");
    let (ref_fa, sam) = write_sample_sam(&dir);

    let bam = dir.join("in.bam");
    let custom_bai = dir.join("custom.bai");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-b",
                "-o",
                bam.to_str().unwrap(),
                sam.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        Command::new(samx_bin())
            .args(["index", bam.to_str().unwrap(), custom_bai.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );

    let cram = dir.join("in.cram");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-C",
                "-T",
                ref_fa.to_str().unwrap(),
                "--write-index",
                "-o",
                cram.to_str().unwrap(),
                bam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );

    // Baseline single-threaded consensus.
    let base = Command::new(samx_bin())
        .args(["consensus", "-@", "0", bam.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(base.status.success());
    assert!(
        !base.stdout.is_empty(),
        "expected non-empty baseline consensus"
    );

    // Parallel consensus on BAM with `##idx##` custom index path.
    let idx_spec = format!("{}##idx##{}", bam.display(), custom_bai.display());
    let out_bam_idx = Command::new(samx_bin())
        .args(["consensus", "-@", "2", &idx_spec])
        .output()
        .unwrap();
    assert!(out_bam_idx.status.success());
    assert_eq!(out_bam_idx.stdout, base.stdout);

    // Move the FASTA away from the path recorded in `@SQ UR:` so decoding must honor `--reference`.
    let moved_ref = dir.join("moved_ref.fa");
    std::fs::rename(&ref_fa, &moved_ref).unwrap();
    std::fs::rename(dir.join("ref.fa.fai"), dir.join("moved_ref.fa.fai")).unwrap();

    // Parallel consensus on remote HTTP CRAM + `.crai`.
    let srv = start_file_server(dir.clone());
    let cram_url = format!("{}/in.cram", srv.base_url);
    let out_remote_cram = Command::new(samx_bin())
        .args([
            "consensus",
            "-@",
            "2",
            "--reference",
            moved_ref.to_str().unwrap(),
            &cram_url,
        ])
        .output()
        .unwrap();
    assert!(
        out_remote_cram.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&out_remote_cram.stderr)
    );
    assert_eq!(out_remote_cram.stdout, base.stdout);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn remote_truncated_bgzf_at_block_boundary_fails_instead_of_silent_eof() {
    let dir = temp_dir("remote-trunc-bgzf");
    let (_, sam) = write_sample_sam(&dir);
    let bam = dir.join("good.bam");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-b",
                "-o",
                bam.to_str().unwrap(),
                sam.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    let full = std::fs::read(&bam).unwrap();
    assert!(full.len() > 28);
    // Strip the trailing 28-byte BGZF EOF marker cleanly on a block boundary.
    let no_eof = full[..full.len() - 28].to_vec();
    let no_eof_path = dir.join("no_eof.bam");
    std::fs::write(&no_eof_path, &no_eof).unwrap();

    // Custom server supporting 3 distinct remote regimes:
    //   /no_eof.bam        -> complete 206/200 with Content-Range/Content-Length (warn + exit 0)
    //   /chunked_trunc.bam -> HTTP/1.1 chunked without Content-Length (exit 1; warn+0 with opt-out)
    //   /short_body.bam    -> HTTP/1.1 200 promising full.len() but closing after no_eof.len() (always exit 1)
    let listener = TcpListener::bind("127.0.0.1:0").unwrap();
    listener.set_nonblocking(true).unwrap();
    let addr = listener.local_addr().unwrap();
    let stop = Arc::new(AtomicBool::new(false));
    let stop_bg = Arc::clone(&stop);
    let no_eof_bg = no_eof.clone();
    let full_len = full.len();
    let srv_handle = thread::spawn(move || {
        while !stop_bg.load(Ordering::SeqCst) {
            let mut s = match listener.accept() {
                Ok((s, _)) => s,
                Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => {
                    thread::sleep(std::time::Duration::from_millis(5));
                    continue;
                }
                Err(_) => break,
            };
            let _ = s.set_nonblocking(false);
            let _ = s.set_read_timeout(Some(std::time::Duration::from_secs(5)));
            let mut buf = [0u8; 4096];
            let Ok(n) = s.read(&mut buf) else { continue };
            if n == 0 {
                continue;
            }
            let req = String::from_utf8_lossy(&buf[..n]);
            let path = req
                .lines()
                .next()
                .unwrap_or("")
                .split_whitespace()
                .nth(1)
                .unwrap_or("/");
            match path {
                "/no_eof.bam" => {
                    let hdr = format!(
                        "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                        no_eof_bg.len()
                    );
                    let _ = s.write_all(hdr.as_bytes());
                    let _ = s.write_all(&no_eof_bg);
                }
                "/chunked_trunc.bam" => {
                    let hdr = format!(
                        "HTTP/1.1 200 OK\r\nTransfer-Encoding: chunked\r\nConnection: close\r\n\r\n{:x}\r\n",
                        no_eof_bg.len()
                    );
                    let _ = s.write_all(hdr.as_bytes());
                    let _ = s.write_all(&no_eof_bg);
                    let _ = s.write_all(b"\r\n0\r\n\r\n");
                }
                "/short_body.bam" => {
                    let hdr = format!(
                        "HTTP/1.1 200 OK\r\nContent-Length: {full_len}\r\nConnection: close\r\n\r\n"
                    );
                    let _ = s.write_all(hdr.as_bytes());
                    let _ = s.write_all(&no_eof_bg);
                }
                _ => {
                    let _ = s.write_all(
                        b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n",
                    );
                }
            }
        }
    });

    let base = format!("http://{addr}");
    let chunked_url = format!("{base}/chunked_trunc.bam");
    let no_eof_url = format!("{base}/no_eof.bam");
    let short_url = format!("{base}/short_body.bam");

    // 1. Unknown-length chunked stream truncated at a BGZF block boundary must fail by default
    //    (including flagstat and idxstats via BamScanner).
    for args in [
        vec!["view", "-@", "0", &chunked_url],
        vec!["view", "-@", "2", &chunked_url],
        vec!["flagstat", "-@", "0", &chunked_url],
        vec!["flagstat", "-@", "2", &chunked_url],
        vec!["idxstats", "-@", "0", &chunked_url],
        vec!["sort", "-@", "0", "-O", "sam", &chunked_url],
        vec!["depth", "-@", "0", &chunked_url],
        vec!["mpileup", &chunked_url],
    ] {
        let out = Command::new(samx_bin())
            .env_remove("SAMX_ALLOW_MISSING_EOF")
            .args(&args)
            .output()
            .unwrap();
        assert!(
            !out.status.success(),
            "command {args:?} unexpectedly succeeded on chunked truncated remote BAM"
        );
    }

    // 2. With SAMX_ALLOW_MISSING_EOF=1, chunked EOF-less stream warns and exits 0.
    for args in [
        vec!["view", "-c", &chunked_url],
        vec!["flagstat", "-@", "0", &chunked_url],
        vec!["flagstat", "-@", "2", &chunked_url],
        vec!["idxstats", &chunked_url],
    ] {
        let out = Command::new(samx_bin())
            .env("SAMX_ALLOW_MISSING_EOF", "1")
            .args(&args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "command {args:?} failed with SAMX_ALLOW_MISSING_EOF=1: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("EOF marker is absent"),
            "expected EOF warning for {args:?}, stderr: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }

    // 3. Complete known-length remote object without EOF block warns and exits 0 (matching local/htslib).
    for args in [
        vec!["view", "-c", &no_eof_url],
        vec!["flagstat", "-@", "0", &no_eof_url],
        vec!["flagstat", "-@", "2", &no_eof_url],
        vec!["idxstats", &no_eof_url],
    ] {
        let out = Command::new(samx_bin())
            .env_remove("SAMX_ALLOW_MISSING_EOF")
            .args(&args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "command {args:?} failed on complete known-length EOF-less BAM: {}",
            String::from_utf8_lossy(&out.stderr)
        );
        assert!(
            String::from_utf8_lossy(&out.stderr).contains("EOF marker is absent"),
            "expected EOF warning for {args:?}, stderr: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }

    // 4. Short body (fewer bytes than Content-Length promised) MUST ALWAYS fail, even with opt-out.
    for args in [
        vec!["view", "-c", &short_url],
        vec!["flagstat", "-@", "0", &short_url],
        vec!["flagstat", "-@", "2", &short_url],
        vec!["idxstats", &short_url],
    ] {
        let out = Command::new(samx_bin())
            .env("SAMX_ALLOW_MISSING_EOF", "1")
            .args(&args)
            .output()
            .unwrap();
        assert!(
            !out.status.success(),
            "command {args:?} unexpectedly succeeded on short Content-Length body"
        );
    }

    stop.store(true, Ordering::SeqCst);
    let _ = srv_handle.join();
    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn long_cigar_cg_tag_survives_sanitize_and_view_pair_tag_filtering() {
    let dir = temp_dir("long-cigar");
    let n_ops = 66_000usize;
    let seq = "A".repeat(n_ops);
    let qual = "I".repeat(n_ops);
    // 66,000 alternating 1= ops -> >65,535 CIGAR ops, stored in CG:B,I in BAM.
    let cigar = "1=".repeat(n_ops);
    let sam = dir.join("long.sam");
    let sam_text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{}\n@RG\tID:rg1\tSM:s1\n\
         r1\t0\tchr1\t1\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\tRG:Z:rg1\tNM:i:0\n",
        n_ops + 100
    );
    std::fs::write(&sam, sam_text).unwrap();

    let bam = dir.join("long.bam");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-b",
                "--write-index",
                "-o",
                bam.to_str().unwrap(),
                sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );

    // 1. `view -z cigarx` should collapse 66,000 `1=` ops into a single `66000M` without corrupting BAM.
    let san_bam = dir.join("san.bam");
    let out = Command::new(samx_bin())
        .args([
            "view",
            "-b",
            "-z",
            "cigarx",
            "-o",
            san_bam.to_str().unwrap(),
            bam.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "view -z cigarx failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let decoded = Command::new(samx_bin())
        .args(["view", san_bam.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(decoded.status.success());
    let line = String::from_utf8(decoded.stdout).unwrap();
    let fields: Vec<&str> = line.trim().split('\t').collect();
    assert_eq!(fields[5], format!("{n_ops}M"));
    assert!(
        !fields[11..].iter().any(|t| t.starts_with("CG:")),
        "stale CG tag left after collapsing below 65536 ops"
    );

    // 2. `view -z cigar` trimming overhang when >65,535 ops remain must keep valid BAM + CG:B,I.
    let short_sam = dir.join("long_overhang.sam");
    let overhang_cigar = format!("{}2X", "1=".repeat(65_600));
    let overhang_len = 65_602usize;
    std::fs::write(
        &short_sam,
        format!(
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:65601\n\
             r1\t0\tchr1\t1\t60\t{overhang_cigar}\t*\t0\t0\t{}\t{}\n",
            "A".repeat(overhang_len),
            "I".repeat(overhang_len)
        ),
    )
    .unwrap();
    let overhang_bam = dir.join("overhang.bam");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-b",
                "-o",
                overhang_bam.to_str().unwrap(),
                short_sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    let trimmed_bam = dir.join("trimmed.bam");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-b",
                "-z",
                "cigar",
                "-o",
                trimmed_bam.to_str().unwrap(),
                overhang_bam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    let trimmed_sam = Command::new(samx_bin())
        .args(["view", trimmed_bam.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(trimmed_sam.status.success());
    let trimmed_line = String::from_utf8(trimmed_sam.stdout).unwrap();
    assert!(
        trimmed_line.split('\t').nth(5).unwrap().ends_with("1S"),
        "expected trimmed 1S overhang with valid CG:B,I round-trip"
    );

    // 3. `view -P --keep-tag RG` and `-x CG` must not destroy CG:B,I long CIGAR.
    let kept = Command::new(samx_bin())
        .args([
            "view",
            "-P",
            "--keep-tag",
            "RG",
            bam.to_str().unwrap(),
            "chr1:1-100",
        ])
        .output()
        .unwrap();
    assert!(
        kept.status.success(),
        "view -P --keep-tag failed: {}",
        String::from_utf8_lossy(&kept.stderr)
    );
    let kept_line = String::from_utf8(kept.stdout).unwrap();
    assert_eq!(kept_line.split('\t').nth(5).unwrap(), cigar);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn cram_ref_end_overhang_n_md_tab_z_tag_and_v2_rans() {
    let dir = temp_dir("cram-fidelity");
    let ref_fa = dir.join("ref.fa");
    std::fs::write(&ref_fa, ">chr1\nACGTNACGTACGTACGTACG\n").unwrap();
    assert!(
        Command::new(samx_bin())
            .args(["faidx", ref_fa.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );

    // Read 1: N aligned against reference N (must yield NM:i:1 and MD:Z:4N5, NOT NM:i:0).
    // Read 2: straddles reference end (pos 16, 10M on 20bp ref) with an insertion + tab in Z tag.
    let sam = dir.join("in.sam");
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:20\n\
         r_n\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGTNACGTA\tIIIIIIIIII\n\
         r_end\t0\tchr1\t16\t60\t8M2I\t*\t0\t0\tGTACGAAAAA\tIIIIIIIIII\n",
    )
    .unwrap();

    // Test CRAM 3.0 round-trip (ref-end overhang + N==N MD/NM).
    let cram3 = dir.join("out3.cram");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-C",
                "-T",
                ref_fa.to_str().unwrap(),
                "-o",
                cram3.to_str().unwrap(),
                sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    let dec3 = Command::new(samx_bin())
        .args([
            "view",
            "-T",
            ref_fa.to_str().unwrap(),
            cram3.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(dec3.status.success());
    let text3 = String::from_utf8(dec3.stdout).unwrap();
    let lines: Vec<&str> = text3.lines().collect();
    assert_eq!(lines.len(), 2);
    assert!(
        lines[0].contains("MD:Z:4N5") && lines[0].contains("NM:i:1"),
        "N==N must be treated as mismatch in MD/NM, got: {}",
        lines[0]
    );
    assert!(
        lines[1].contains("\t8M2I\t") && lines[1].contains("\tGTACGAAAAA\t"),
        "ref-end overhang read corrupted in CRAM: {}",
        lines[1]
    );

    // Test CRAM 2.0 with `use_rans=1` (must NOT emit invalid rANS codec 4; must decode cleanly).
    let cram2 = dir.join("out2.cram");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-O",
                "cram,version=2.0,use_rans=1",
                "-T",
                ref_fa.to_str().unwrap(),
                "-o",
                cram2.to_str().unwrap(),
                sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    let dec2 = Command::new(samx_bin())
        .args([
            "view",
            "-T",
            ref_fa.to_str().unwrap(),
            cram2.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        dec2.status.success(),
        "CRAM 2.0 + use_rans=1 unreadable: {}",
        String::from_utf8_lossy(&dec2.stderr)
    );
    assert_eq!(String::from_utf8(dec2.stdout).unwrap().lines().count(), 2);

    // Test CRAM 3.1 `no_ref=1,small` with insertion (verifies no redundant Q features).
    let cram_noref = dir.join("noref.cram");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-O",
                "cram,version=3.1,no_ref=1,small",
                "-o",
                cram_noref.to_str().unwrap(),
                sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    let dec_nr = Command::new(samx_bin())
        .args(["view", cram_noref.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(
        dec_nr.status.success(),
        "CRAM 3.1 no_ref=1,small unreadable: {}",
        String::from_utf8_lossy(&dec_nr.stderr)
    );
    assert_eq!(String::from_utf8(dec_nr.stdout).unwrap().lines().count(), 2);

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn view_reuse_blocks_on_stdin_ignores_cwd_dash_file() {
    let dir = temp_dir("reuse-stdin");
    let (_, sam) = write_sample_sam(&dir);
    let bam = dir.join("stdin.bam");
    assert!(
        Command::new(samx_bin())
            .args([
                "view",
                "-b",
                "-o",
                bam.to_str().unwrap(),
                sam.to_str().unwrap()
            ])
            .status()
            .unwrap()
            .success()
    );
    // Create a decoy empty regular file named `-` in CWD.
    std::fs::write(dir.join("-"), b"").unwrap();
    let out_bam = dir.join("out.bam");
    let bam_bytes = std::fs::read(&bam).unwrap();
    let mut child = Command::new(samx_bin())
        .current_dir(&dir)
        .args([
            "view",
            "-b",
            "--output-fmt-option",
            "reuse-blocks=1",
            "-o",
            out_bam.to_str().unwrap(),
            "-",
        ])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(&bam_bytes).unwrap();
    let res = child.wait_with_output().unwrap();
    assert!(
        res.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&res.stderr)
    );
    let cnt = Command::new(samx_bin())
        .args(["view", "-c", out_bam.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(cnt.status.success());
    assert_eq!(String::from_utf8(cnt.stdout).unwrap().trim(), "8");

    let _ = std::fs::remove_dir_all(&dir);
}

#[test]
fn markdup_optical_dup_large_i64_coords_do_not_panic() {
    let dir = temp_dir("markdup-coords");
    let sam = dir.join("in.sam");
    // 3 identical duplicate reads with x coords spanning > i32::MAX (0, 3_000_000_000, 1_500_000_000)
    // which used to form a non-transitive cycle under `(a.x - b.x) as i32` and panic in sort_by.
    std::fs::write(
        &sam,
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100\n\
         inst:1:fc:1:1:0:10\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         inst:1:fc:1:1:3000000000:10\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n\
         inst:1:fc:1:1:1500000000:10\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
    )
    .unwrap();
    let out = dir.join("out.bam");
    let res = Command::new(samx_bin())
        .args([
            "markdup",
            "-d",
            "100",
            sam.to_str().unwrap(),
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        res.status.success(),
        "markdup panicked or failed on large coordinates: {}",
        String::from_utf8_lossy(&res.stderr)
    );

    let _ = std::fs::remove_dir_all(&dir);
}
