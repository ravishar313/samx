//! Regression tests for issues #18, #19, #20, #21, #23, #24, and #27.

use std::fs;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Output, Stdio};

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("samx-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).expect("create temp dir");
        Self(dir)
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }
}

impl Drop for TempDir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn samx(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_samx"))
        .args(args)
        .output()
        .expect("run samx")
}

fn samx_stdin(args: &[&str], input: &[u8]) -> Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_samx"))
        .args(args)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn samx");
    child
        .stdin
        .take()
        .unwrap()
        .write_all(input)
        .expect("write stdin");
    child.wait_with_output().expect("wait samx")
}

fn build_fixture(dir: &TempDir) -> (PathBuf, PathBuf, PathBuf, PathBuf) {
    let seq = "ACGT".repeat(15_000);
    let ref_path = dir.path("r.fa");
    {
        let mut f = fs::File::create(&ref_path).unwrap();
        writeln!(f, ">c").unwrap();
        for chunk in seq.as_bytes().chunks(80) {
            f.write_all(chunk).unwrap();
            f.write_all(b"\n").unwrap();
        }
    }
    let out = samx(&["faidx", ref_path.to_str().unwrap()]);
    assert!(out.status.success(), "{out:?}");

    let sam_path = dir.path("m.sam");
    {
        let mut f = fs::File::create(&sam_path).unwrap();
        writeln!(f, "@HD\tVN:1.6\tSO:coordinate").unwrap();
        writeln!(f, "@SQ\tSN:c\tLN:{}", seq.len()).unwrap();
        writeln!(f, "@RG\tID:g1").unwrap();
        writeln!(f, "@RG\tID:g2").unwrap();
        for i in 0..600usize {
            let pos = 1 + i * 20;
            let rg = if i % 2 == 0 { "g1" } else { "g2" };
            let bases = &seq[pos - 1..pos + 19];
            writeln!(
                f,
                "r{i}\t0\tc\t{pos}\t60\t20M\t*\t0\t0\t{bases}\tIIIIIIIIIIIIIIIIIIII\tRG:Z:{rg}"
            )
            .unwrap();
        }
    }

    let cram_path = dir.path("m.cram");
    let out = samx(&[
        "view",
        "-C",
        "-T",
        ref_path.to_str().unwrap(),
        "--output-fmt-option",
        "seqs_per_slice=50",
        "--output-fmt-option",
        "slices_per_container=3",
        "-o",
        cram_path.to_str().unwrap(),
        sam_path.to_str().unwrap(),
    ]);
    assert!(out.status.success(), "{out:?}");

    let out = samx(&["index", cram_path.to_str().unwrap()]);
    assert!(out.status.success(), "{out:?}");

    let bam_path = dir.path("m.bam");
    let out = samx(&[
        "view",
        "-b",
        "-o",
        bam_path.to_str().unwrap(),
        sam_path.to_str().unwrap(),
    ]);
    assert!(out.status.success(), "{out:?}");

    (ref_path, sam_path, cram_path, bam_path)
}

#[test]
fn issue_18_cram_multislice_region_queries_do_not_duplicate_records() {
    let dir = TempDir::new("issue18");
    let (ref_path, _, cram_path, _) = build_fixture(&dir);
    let r = ref_path.to_str().unwrap();
    let c = cram_path.to_str().unwrap();

    for extra in [&[][..], &["-@0"][..], &["-@4"][..], &["-M"][..]] {
        let mut args = vec!["view", "-c"];
        args.extend_from_slice(extra);
        args.extend_from_slice(&["-T", r, c, "c"]);
        let out = samx(&args);
        assert!(out.status.success(), "{args:?}: {out:?}");
        assert_eq!(String::from_utf8_lossy(&out.stdout).trim(), "600");
    }

    let out = samx(&["view", "-c", "-T", r, c, "c:1-4000"]);
    assert!(out.status.success(), "{out:?}");
    assert_eq!(String::from_utf8_lossy(&out.stdout).trim(), "200");
}

#[test]
fn issue_19_flagstat_and_idxstats_reject_truncated_first_bgzf_block() {
    let dir = TempDir::new("issue19");
    let (_, _, _, bam_path) = build_fixture(&dir);
    let bytes = fs::read(&bam_path).unwrap();

    for n in [1usize, 2, 10, 18, 25, 30, 40, 50] {
        let p = dir.path(&format!("trunc_{n}.bam"));
        fs::write(&p, &bytes[..n]).unwrap();
        for cmd in ["flagstat", "idxstats"] {
            let out = samx(&[cmd, p.to_str().unwrap()]);
            assert!(
                !out.status.success(),
                "{cmd} unexpectedly succeeded on {n}-byte truncated BAM"
            );
        }
    }
}

#[test]
fn issue_20_cram_header_crc32_and_eof_container_validated() {
    let dir = TempDir::new("issue20");
    let (ref_path, _, cram_path, _) = build_fixture(&dir);
    let r = ref_path.to_str().unwrap();
    let c = cram_path.to_str().unwrap();

    let orig_hdr = samx(&["view", "-H", "--no-PG", "-T", r, c]);
    assert!(orig_hdr.status.success());

    let bytes = fs::read(&cram_path).unwrap();
    let hdr_body_len = u32::from_le_bytes(bytes[26..30].try_into().unwrap()) as usize;
    let hdr_end = (26 + 23 + hdr_body_len).min(bytes.len());
    let mut_path = dir.path("mut_hdr.cram");
    for pos in 26..hdr_end {
        let mut mutated = bytes.clone();
        mutated[pos] ^= 1;
        fs::write(&mut_path, &mutated).unwrap();
        let out = samx(&["view", "-H", "--no-PG", "-T", r, mut_path.to_str().unwrap()]);
        if out.status.success() {
            assert_eq!(
                out.stdout, orig_hdr.stdout,
                "bit flip at header offset {pos} produced silent header corruption"
            );
        }
    }

    // Truncated EOF container body (last 5 bytes removed) must fail.
    let trunc_eof = dir.path("trunc_eof.cram");
    fs::write(&trunc_eof, &bytes[..bytes.len() - 5]).unwrap();
    let out = samx(&["view", "-c", "-T", r, trunc_eof.to_str().unwrap()]);
    assert!(
        !out.status.success(),
        "truncated CRAM EOF container was accepted"
    );

    // Corrupted EOF container body CRC must fail.
    let mut bad_eof_bytes = bytes;
    let last = bad_eof_bytes.len() - 5;
    bad_eof_bytes[last] ^= 1;
    let bad_eof = dir.path("bad_eof.cram");
    fs::write(&bad_eof, &bad_eof_bytes).unwrap();
    let out = samx(&["view", "-c", "-T", r, bad_eof.to_str().unwrap()]);
    assert!(
        !out.status.success(),
        "bit-flipped CRAM EOF container was accepted"
    );
}

#[test]
fn issue_21_cram_v21_corrupt_deflate_rejected() {
    let dir = TempDir::new("issue21");
    let (ref_path, sam_path, _, _) = build_fixture(&dir);
    let r = ref_path.to_str().unwrap();
    let cram21 = dir.path("v21.cram");
    let out = samx(&[
        "view",
        "-C",
        "-T",
        r,
        "--output-fmt-option",
        "version=2.1",
        "-o",
        cram21.to_str().unwrap(),
        sam_path.to_str().unwrap(),
    ]);
    assert!(out.status.success(), "{out:?}");

    let orig = samx(&["view", "--no-PG", "-T", r, cram21.to_str().unwrap()]);
    assert!(orig.status.success());

    let bytes = fs::read(&cram21).unwrap();
    let mut_path = dir.path("mut21.cram");
    let step = ((bytes.len().saturating_sub(140)) / 30).max(1);
    for pos in (100..bytes.len() - 40).step_by(step) {
        let mut mutated = bytes.clone();
        mutated[pos] ^= 1;
        fs::write(&mut_path, &mutated).unwrap();
        let out = samx(&["view", "--no-PG", "-T", r, mut_path.to_str().unwrap()]);
        if out.status.success() {
            assert_eq!(
                out.stdout, orig.stdout,
                "CRAM 2.1 bit flip at offset {pos} produced silent record corruption"
            );
        }
    }
}

#[test]
fn issue_23_view_read_group_filter_on_cram() {
    let dir = TempDir::new("issue23");
    let (ref_path, _, cram_path, _) = build_fixture(&dir);
    let r = ref_path.to_str().unwrap();
    let c = cram_path.to_str().unwrap();

    // Sequential scan filtering to g1 (half the records) with output header pruned.
    let out = samx(&["view", "-h", "-r", "g1", "-T", r, c]);
    assert!(out.status.success(), "{out:?}");
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(text.contains("@RG\tID:g1\n"));
    assert!(!text.contains("@RG\tID:g2\n"));
    let body_lines = text.lines().filter(|l| !l.starts_with('@')).count();
    assert_eq!(body_lines, 300);

    // Indexed region query filtering to g2.
    let out = samx(&["view", "-r", "g2", "-T", r, c, "c:1-4000"]);
    assert!(out.status.success(), "{out:?}");
    let body_lines = String::from_utf8_lossy(&out.stdout).lines().count();
    assert_eq!(body_lines, 100);
}

#[test]
fn issue_24_cram_flagstat_and_idxstats_threaded_match_single_threaded() {
    let dir = TempDir::new("issue24");
    let (_, _, cram_path, _) = build_fixture(&dir);
    let c = cram_path.to_str().unwrap();

    for cmd in ["flagstat", "idxstats"] {
        let st = samx(&[cmd, "-@0", c]);
        let mt = samx(&[cmd, "-@4", c]);
        assert!(st.status.success(), "{cmd} -@0: {st:?}");
        assert!(mt.status.success(), "{cmd} -@4: {mt:?}");
        assert_eq!(st.stdout, mt.stdout, "{cmd} -@0 vs -@4 output mismatch");
    }
}

#[test]
fn issue_27_small_compat_fixes() {
    let dir = TempDir::new("issue27");
    let (_, _, cram_path, _) = build_fixture(&dir);

    // 27a: view -H rejects non-alignment text (both file and stdin).
    let txt = dir.path("plain.txt");
    fs::write(&txt, b"hello world\n").unwrap();
    assert!(
        !samx(&["view", "-H", txt.to_str().unwrap()])
            .status
            .success()
    );
    assert!(
        !samx_stdin(&["view", "-H", "-"], b"hello world\n")
            .status
            .success()
    );

    // 27b: samx index in.cram out.crai overwrites an existing .crai file.
    let out_crai = dir.path("custom.crai");
    let first = samx(&[
        "index",
        cram_path.to_str().unwrap(),
        out_crai.to_str().unwrap(),
    ]);
    assert!(first.status.success(), "{first:?}");
    assert!(Path::new(&out_crai).exists());
    let second = samx(&[
        "index",
        cram_path.to_str().unwrap(),
        out_crai.to_str().unwrap(),
    ]);
    assert!(second.status.success(), "{second:?}");

    // 27c: empty B: array with trailing comma parses cleanly.
    let b_sam = dir.path("empty_b.sam");
    fs::write(
        &b_sam,
        b"@HD\tVN:1.6\n@SQ\tSN:c\tLN:100\nr1\t0\tc\t1\t60\t4M\t*\t0\t0\tACGT\tIIII\tXB:B:c,\tXC:B:f,\n",
    )
    .unwrap();
    let out = samx(&["view", "-S", b_sam.to_str().unwrap()]);
    assert!(out.status.success(), "{out:?}");
    let text = String::from_utf8_lossy(&out.stdout);
    assert!(text.contains("XB:B:c"));
    assert!(text.contains("XC:B:f"));
}
