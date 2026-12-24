//! Tests for PR 3 (`fix/genomics-robustness`):
//! - `--input-fmt-option ignore_md5=1` on CRAM (mismatched ref MD5 + corrupted block CRC32,
//!   sequential, threaded, indexed, `stats`, `head`)
//! - `--input-fmt-option name_prefix=...` on lossy-names CRAM (`view`, `-@ 2`, `fastq`, `head`)
//! - `flagstat` / `idxstats` header-dependent input filter (`library==`) regression
//! - Corrupt CSI header (`min_shift=64, depth=0`) rejected cleanly without shift overflow

use std::fs;
use std::io::Read;
use std::path::PathBuf;
use std::process::Command;

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("samx-robust-{tag}-{}", std::process::id()));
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

fn samx() -> PathBuf {
    PathBuf::from(env!("CARGO_BIN_EXE_samx"))
}

#[test]
fn cram_ignore_md5_and_name_prefix_options() {
    let tmp = TempDir::new("cram_opts");
    let ref_orig = tmp.0.join("orig.fa");
    let ref_alt = tmp.0.join("alt.fa");
    // Same length (64 bp) but a base inside the slice span (pos 15) is mutated so
    // the slice reference MD5 differs.
    fs::write(
        &ref_orig,
        b">chr1\nACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    )
    .unwrap();
    fs::write(
        &ref_alt,
        b">chr1\nACGTACGTACGTACATACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT\n",
    )
    .unwrap();
    for r in [&ref_orig, &ref_alt] {
        let st = Command::new(samx())
            .args(["faidx", r.to_str().unwrap()])
            .status()
            .unwrap();
        assert!(st.success());
    }

    let sam = tmp.0.join("in.sam");
    fs::write(
        &sam,
        b"@HD\tVN:1.6\tSO:coordinate\n\
          @SQ\tSN:chr1\tLN:64\n\
          orig_pair\t99\tchr1\t10\t60\t10M\t=\t25\t25\tCGTACGTACG\tIIIIIIIIII\n\
          orig_pair\t147\tchr1\t25\t60\t10M\t=\t10\t-25\tACGTACGTAC\tIIIIIIIIII\n",
    )
    .unwrap();

    let cram = tmp.0.join("lossy.cram");
    let out = Command::new(samx())
        .args([
            "view",
            "-C",
            "-T",
            ref_orig.to_str().unwrap(),
            "--output-fmt-option",
            "lossy_names=1",
            "-o",
            cram.to_str().unwrap(),
            sam.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "CRAM encode failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let idx = Command::new(samx())
        .args(["index", cram.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(idx.status.success());

    // 1. Decoding against mismatched reference fails without ignore_md5=1.
    let fail = Command::new(samx())
        .args([
            "view",
            "-T",
            ref_alt.to_str().unwrap(),
            cram.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !fail.status.success(),
        "mismatched reference should fail without ignore_md5=1"
    );

    // 2. Decoding against mismatched reference succeeds with ignore_md5=1 across view (-@0/-@2),
    //    indexed view, stats (-@0/-@2), head, and fastq.
    for extra in [vec![], vec!["-@", "2"]] {
        let mut args = vec!["view"];
        args.extend(extra.iter().copied());
        args.extend([
            "-T",
            ref_alt.to_str().unwrap(),
            "--input-fmt-option",
            "ignore_md5=1",
            "--input-fmt-option",
            "name_prefix=CUSTOMPFX",
            cram.to_str().unwrap(),
        ]);
        let ok_seq = Command::new(samx()).args(&args).output().unwrap();
        assert!(
            ok_seq.status.success(),
            "ignore_md5=1 {args:?} failed: {}",
            String::from_utf8_lossy(&ok_seq.stderr)
        );
        let seq_text = String::from_utf8_lossy(&ok_seq.stdout);
        let qnames: Vec<&str> = seq_text
            .lines()
            .map(|l| l.split('\t').next().unwrap_or(""))
            .collect();
        assert_eq!(qnames.len(), 2, "expected 2 records, got: {seq_text}");
        assert!(
            qnames.iter().all(|q| q.starts_with("CUSTOMPFX:")),
            "expected CUSTOMPFX: read names, got: {qnames:?}"
        );
    }

    let st_fail = Command::new(samx())
        .args([
            "stats",
            "--reference",
            ref_alt.to_str().unwrap(),
            cram.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !st_fail.status.success(),
        "stats with mismatched --reference should fail without ignore_md5=1"
    );
    for extra in [vec![], vec!["-@", "2"]] {
        let mut args = vec!["stats"];
        args.extend(extra.iter().copied());
        args.extend([
            "--reference",
            ref_alt.to_str().unwrap(),
            "--input-fmt-option",
            "ignore_md5=1",
            cram.to_str().unwrap(),
        ]);
        let st = Command::new(samx()).args(&args).output().unwrap();
        assert!(
            st.status.success(),
            "stats {args:?} failed: {}",
            String::from_utf8_lossy(&st.stderr)
        );
        assert!(String::from_utf8_lossy(&st.stdout).contains("SN\traw total sequences:\t2"));
    }

    let head_out = Command::new(samx())
        .args([
            "head",
            "-n",
            "1",
            "-T",
            ref_alt.to_str().unwrap(),
            "--input-fmt-option",
            "ignore_md5=1",
            "--input-fmt-option",
            "name_prefix=HEADPFX",
            cram.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        head_out.status.success(),
        "head ignore_md5=1 failed: {}",
        String::from_utf8_lossy(&head_out.stderr)
    );
    assert!(
        String::from_utf8_lossy(&head_out.stdout)
            .lines()
            .any(|l| l.starts_with("HEADPFX:")),
        "expected HEADPFX: in head output"
    );

    let fq_out = Command::new(samx())
        .args([
            "fastq",
            "-T",
            ref_orig.to_str().unwrap(),
            "--input-fmt-option",
            "name_prefix=FQPFX",
            cram.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        fq_out.status.success(),
        "fastq name_prefix failed: {}",
        String::from_utf8_lossy(&fq_out.stderr)
    );
    assert!(
        String::from_utf8_lossy(&fq_out.stdout).contains("@FQPFX:"),
        "expected @FQPFX: in fastq output"
    );

    // Indexed region query with both ignore_md5=1 and name_prefix=REGPFX.
    let ok_reg = Command::new(samx())
        .args([
            "view",
            "-T",
            ref_alt.to_str().unwrap(),
            "--input-fmt-option",
            "ignore_md5=1",
            "--input-fmt-option",
            "name_prefix=REGPFX",
            cram.to_str().unwrap(),
            "chr1:1-20",
        ])
        .output()
        .unwrap();
    assert!(
        ok_reg.status.success(),
        "ignore_md5=1 indexed failed: {}",
        String::from_utf8_lossy(&ok_reg.stderr)
    );
    let reg_text = String::from_utf8_lossy(&ok_reg.stdout);
    assert_eq!(reg_text.lines().count(), 1, "expected 1 record in region");
    assert!(
        reg_text.starts_with("REGPFX:"),
        "expected REGPFX: name in indexed query, got: {reg_text}"
    );

    // 3. Corrupted CRAM block CRC32 (both EOF block and data-container block):
    //    fails by default, succeeds with ignore_md5=1.
    let orig_bytes = fs::read(&cram).unwrap();
    for (tag, flip_idx) in [
        ("eof", orig_bytes.len() - 1),
        ("data", orig_bytes.len() - 39),
    ] {
        let mut bad_crc = orig_bytes.clone();
        bad_crc[flip_idx] ^= 0xff;
        let bad_cram = tmp.0.join(format!("bad_crc_{tag}.cram"));
        fs::write(&bad_cram, &bad_crc).unwrap();

        let crc_fail = Command::new(samx())
            .args([
                "view",
                "-T",
                ref_orig.to_str().unwrap(),
                bad_cram.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            !crc_fail.status.success(),
            "corrupted {tag} block CRC32 must fail without ignore_md5=1"
        );
        let crc_ok = Command::new(samx())
            .args([
                "view",
                "-T",
                ref_orig.to_str().unwrap(),
                "--input-fmt-option",
                "ignore_md5=1",
                bad_cram.to_str().unwrap(),
            ])
            .output()
            .unwrap();
        assert!(
            crc_ok.status.success(),
            "corrupted {tag} block CRC32 should succeed with ignore_md5=1: {}",
            String::from_utf8_lossy(&crc_ok.stderr)
        );
        assert_eq!(String::from_utf8_lossy(&crc_ok.stdout).lines().count(), 2);
    }
}

#[test]
fn flagstat_and_idxstats_header_filter_library_works() {
    let tmp = TempDir::new("header_filter");
    let sam = tmp.0.join("lib.sam");
    fs::write(
        &sam,
        b"@HD\tVN:1.6\tSO:coordinate\n\
          @SQ\tSN:chr1\tLN:1000\n\
          @RG\tID:rgA\tLB:libA\n\
          @RG\tID:rgB\tLB:libB\n\
          r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rgA\n\
          r2\t0\tchr1\t30\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rgA\n\
          r3\t0\tchr1\t50\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\tRG:Z:rgB\n",
    )
    .unwrap();
    let bam = tmp.0.join("lib.bam");
    assert!(
        Command::new(samx())
            .args([
                "view",
                "-b",
                "-o",
                bam.to_str().unwrap(),
                sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );

    let fs_out = Command::new(samx())
        .args([
            "flagstat",
            "--input-fmt-option",
            "filter=library==\"libA\"",
            bam.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(fs_out.status.success());
    let fs_text = String::from_utf8_lossy(&fs_out.stdout);
    assert!(
        fs_text.starts_with("2 + 0 in total"),
        "expected 2 + 0 in total for library==libA, got:\n{fs_text}"
    );

    let idx_out = Command::new(samx())
        .args([
            "idxstats",
            "--input-fmt-option",
            "filter=library==\"libA\"",
            bam.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(idx_out.status.success());
    let idx_text = String::from_utf8_lossy(&idx_out.stdout);
    assert!(
        idx_text.starts_with("chr1\t1000\t2\t0"),
        "expected chr1\\t1000\\t2\\t0 for library==libA, got:\n{idx_text}"
    );
}

#[test]
fn corrupt_csi_min_shift_rejected_cleanly_without_overflow() {
    let tmp = TempDir::new("csi_shift");
    let sam = tmp.0.join("in.sam");
    fs::write(
        &sam,
        b"@HD\tVN:1.6\tSO:coordinate\n\
          @SQ\tSN:chr1\tLN:1000\n\
          r1\t0\tchr1\t10\t60\t10M\t*\t0\t0\tACGTACGTAC\tIIIIIIIIII\n",
    )
    .unwrap();
    let bam = tmp.0.join("in.bam");
    let csi = tmp.0.join("in.bam.csi");
    assert!(
        Command::new(samx())
            .args([
                "view",
                "-b",
                "-o",
                bam.to_str().unwrap(),
                sam.to_str().unwrap(),
            ])
            .status()
            .unwrap()
            .success()
    );
    assert!(
        Command::new(samx())
            .args(["index", "-c", bam.to_str().unwrap()])
            .status()
            .unwrap()
            .success()
    );

    // Inflate the valid CSI, patch min_shift=64 and depth=0 (which previously panicked in
    // debug builds / masked shifts in release builds in BamIndex::offsets), and recompress.
    let raw_gz = fs::read(&csi).unwrap();
    let mut raw = Vec::new();
    flate2::read::MultiGzDecoder::new(&raw_gz[..])
        .read_to_end(&mut raw)
        .unwrap();
    assert_eq!(&raw[..4], b"CSI\x01");
    raw[4..8].copy_from_slice(&64i32.to_le_bytes());
    raw[8..12].copy_from_slice(&0i32.to_le_bytes());
    let bad_blk = samx_core::faidx::bgzf::compress_block(&raw, 6).unwrap();
    let mut bad_gz = bad_blk;
    bad_gz.extend_from_slice(
        b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00",
    );
    fs::write(&csi, &bad_gz).unwrap();

    // Both `view -c` and `depth -r` must exit non-zero cleanly (no panic).
    for args in [
        vec!["view", "-c", bam.to_str().unwrap(), "chr1:1-100"],
        vec!["depth", "-r", "chr1:1-100", bam.to_str().unwrap()],
    ] {
        let out = Command::new(samx()).args(&args).output().unwrap();
        assert!(
            !out.status.success(),
            "{args:?} unexpectedly succeeded on corrupt min_shift=64 CSI"
        );
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !stderr.contains("panicked"),
            "{args:?} panicked on corrupt CSI: {stderr}"
        );
    }
}
