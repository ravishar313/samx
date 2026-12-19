//! Tests for PR 3 (`fix/genomics-robustness`):
//! - `--input-fmt-option ignore_md5=1` on CRAM (sequential & indexed)
//! - `--input-fmt-option name_prefix=...` on lossy-names CRAM
//! - `index -c` reading 64-bit `@SQ LN >= 2^32` from BAM text header

use std::fs;
use std::io::Write;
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

    // 2. Decoding against mismatched reference succeeds with ignore_md5=1 (sequential + indexed).
    let ok_seq = Command::new(samx())
        .args([
            "view",
            "-T",
            ref_alt.to_str().unwrap(),
            "--input-fmt-option",
            "ignore_md5=1",
            "--input-fmt-option",
            "name_prefix=CUSTOMPFX",
            cram.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        ok_seq.status.success(),
        "ignore_md5=1 sequential failed: {}",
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
}

#[test]
fn bam_index_reads_64bit_sq_length_from_text_header() {
    let tmp = TempDir::new("huge_sq");
    let bam_path = tmp.0.join("huge.bam");

    // Construct a valid minimal BAM whose text @SQ LN is 5_000_000_000 (> 2^32) and binary l_ref=0.
    let text = b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrHuge\tLN:5000000000\n";
    let mut raw = Vec::new();
    raw.extend_from_slice(b"BAM\x01");
    raw.extend_from_slice(&(text.len() as u32).to_le_bytes());
    raw.extend_from_slice(text);
    raw.extend_from_slice(&1u32.to_le_bytes()); // n_ref = 1
    let name = b"chrHuge\0";
    raw.extend_from_slice(&(name.len() as u32).to_le_bytes());
    raw.extend_from_slice(name);
    raw.extend_from_slice(&0u32.to_le_bytes()); // binary l_ref overflowed to 0

    let mut f = fs::File::create(&bam_path).unwrap();
    let blk = samx_core::faidx::bgzf::compress_block(&raw, 6).unwrap();
    f.write_all(&blk).unwrap();
    f.write_all(b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00").unwrap();
    drop(f);

    // Building CSI index should auto-adjust min_shift for the 5 Gbp reference (default 14+3*5=29
    // bits = 512 Mbp is too small, so min_shift must be bumped >= 18 to cover 5 Gbp).
    let csi_path = tmp.0.join("huge.bam.csi");
    let out = Command::new(samx())
        .args([
            "index",
            "-c",
            "-o",
            csi_path.to_str().unwrap(),
            bam_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "index -c failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    let idx =
        samx_core::rawbam::load_index(bam_path.to_str().unwrap(), Some(csi_path.to_str().unwrap()))
            .unwrap();
    let span_bits = u32::from(idx.min_shift()) + 3 * u32::from(idx.depth());
    assert!(
        (1u64 << span_bits) >= 5_000_000_000,
        "expected CSI addressable range >= 5 Gbp, got 2^{span_bits} (min_shift={}, depth={})",
        idx.min_shift(),
        idx.depth()
    );
}
