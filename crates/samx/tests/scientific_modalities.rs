//! Scientific modality integration tests:
//! - PacBio HiFi (`=`/`X` CIGARs, 15–18 kb reads) across BAM/CRAM roundtrip, calmd, mpileup, stats, depth, consensus
//! - ONT ultra-long (>65,535 CIGAR ops -> `CG:B,I`) + `MM`/`ML` base-modification tags across view, sort, fixmate, fastq
//! - Spliced RNA-seq (`N` intron skips) across depth, mpileup, coverage, consensus
//! - Deep amplicon pileup (600x stack + depth capping) across depth and mpileup
//! - CLI `view --output-fmt-option reuse-blocks=1 --write-index` parity vs normal `view -b`

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

struct TempDir(PathBuf);

impl TempDir {
    fn new(tag: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("samx-mod-{tag}-{}", std::process::id()));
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

fn run_ok(args: &[&str]) -> Vec<u8> {
    let out = Command::new(samx())
        .args(args)
        .output()
        .expect("spawn samx");
    assert!(
        out.status.success(),
        "samx {:?} failed (exit {:?}):\n{}",
        args,
        out.status.code(),
        String::from_utf8_lossy(&out.stderr)
    );
    out.stdout
}

fn make_ref_seq(len: usize) -> Vec<u8> {
    const BASES: [u8; 4] = *b"ACGT";
    (0..len)
        .map(|i| BASES[(i.wrapping_mul(31).wrapping_add(i >> 3)) & 3])
        .collect()
}

fn write_fasta(path: &Path, name: &str, seq: &[u8]) {
    let mut buf = Vec::with_capacity(seq.len() + seq.len() / 60 + 32);
    buf.extend_from_slice(b">");
    buf.extend_from_slice(name.as_bytes());
    buf.push(b'\n');
    for chunk in seq.chunks(60) {
        buf.extend_from_slice(chunk);
        buf.push(b'\n');
    }
    fs::write(path, buf).unwrap();
    run_ok(&["faidx", path.to_str().unwrap()]);
}

#[test]
fn pacbio_hifi_eqx_long_reads() {
    let tmp = TempDir::new("hifi");
    let ref_len = 20_000;
    let ref_seq = make_ref_seq(ref_len);
    let ref_fa = tmp.0.join("hifi.fa");
    write_fasta(&ref_fa, "chrHiFi", &ref_seq);

    // Build 4 long reads (15 kb) covering pos 1001..16001 with an explicit SNP at read offset 5000
    // (1-based ref pos 6001), a 3 bp insertion at offset 8000, and a 2 bp deletion at offset 11000,
    // encoded with `=`/`X`/`I`/`D` CIGAR operations and PacBio HiFi tags.
    let start0 = 1000usize;
    let mut read_seq = Vec::with_capacity(15_001);
    read_seq.extend_from_slice(&ref_seq[start0..start0 + 5000]);
    let alt_base = match ref_seq[start0 + 5000] {
        b'A' => b'G',
        _ => b'A',
    };
    read_seq.push(alt_base);
    read_seq.extend_from_slice(&ref_seq[start0 + 5001..start0 + 8000]);
    read_seq.extend_from_slice(b"ACG"); // 3I
    read_seq.extend_from_slice(&ref_seq[start0 + 8000..start0 + 11000]);
    // 2D skips ref_seq[start0 + 11000 .. start0 + 11002]
    read_seq.extend_from_slice(&ref_seq[start0 + 11002..start0 + 15000]);
    let cigar = "5000=1X2999=3I3000=2D3998=";
    let qual = vec![b'I'; read_seq.len()]; // Q40

    let sam = tmp.0.join("hifi.sam");
    let mut sam_text = format!("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrHiFi\tLN:{ref_len}\n");
    for i in 0..4 {
        sam_text.push_str(&format!(
            "m64001/100{i}/ccs\t0\tchrHiFi\t{}\t60\t{cigar}\t*\t0\t0\t{}\t{}\tnp:i:12\trq:f:0.999\n",
            start0 + 1,
            std::str::from_utf8(&read_seq).unwrap(),
            std::str::from_utf8(&qual).unwrap(),
        ));
    }
    fs::write(&sam, &sam_text).unwrap();

    let bam = tmp.0.join("hifi.bam");
    let cram = tmp.0.join("hifi.cram");
    run_ok(&[
        "view",
        "-b",
        "--no-PG",
        "-o",
        bam.to_str().unwrap(),
        sam.to_str().unwrap(),
    ]);
    run_ok(&["index", bam.to_str().unwrap()]);
    run_ok(&[
        "view",
        "-C",
        "-T",
        ref_fa.to_str().unwrap(),
        "--no-PG",
        "-o",
        cram.to_str().unwrap(),
        bam.to_str().unwrap(),
    ]);

    // BAM preserves exact `=`/`X` CIGARs, SEQ, QUAL, and CCS tags; CRAM normalizes `=`/`X` to `M`
    // (per CRAM spec) while preserving exact SEQ, QUAL, positions, tags, and synthesizing MD/NM.
    let from_bam = String::from_utf8(run_ok(&["view", "--no-PG", bam.to_str().unwrap()])).unwrap();
    let bam_lines: Vec<&str> = from_bam.lines().collect();
    assert_eq!(bam_lines.len(), 4);
    for line in &bam_lines {
        let fields: Vec<&str> = line.split('\t').collect();
        assert_eq!(fields[5], cigar);
        assert_eq!(fields[9].as_bytes(), read_seq.as_slice());
        assert_eq!(fields[10].as_bytes(), qual.as_slice());
        assert!(line.contains("\tnp:i:12"));
        assert!(line.contains("\trq:f:0.999"));
    }

    let from_cram = String::from_utf8(run_ok(&[
        "view",
        "-T",
        ref_fa.to_str().unwrap(),
        "--no-PG",
        cram.to_str().unwrap(),
    ]))
    .unwrap();
    let cram_lines: Vec<&str> = from_cram.lines().collect();
    assert_eq!(cram_lines.len(), 4);
    for (bl, cl) in bam_lines.iter().zip(cram_lines.iter()) {
        let bf: Vec<&str> = bl.split('\t').collect();
        let cf: Vec<&str> = cl.split('\t').collect();
        assert_eq!(cf[0..5], bf[0..5]);
        assert_eq!(cf[5], "8000M3I3000M2D3998M");
        assert_eq!(
            cf[6..11],
            bf[6..11],
            "CRAM roundtrip altered SEQ/QUAL/mate fields"
        );
        assert!(cl.contains("\tnp:i:12"));
        assert!(cl.contains("\trq:f:0.999"));
        assert!(cl.contains("\tNM:i:6"));
    }

    // calmd should compute MD/NM tags without corrupting the 15 kb read.
    let calmd = String::from_utf8(run_ok(&[
        "calmd",
        "--no-PG",
        bam.to_str().unwrap(),
        ref_fa.to_str().unwrap(),
    ]))
    .unwrap();
    assert!(
        calmd.contains("NM:i:6"),
        "expected NM:i:6 (1 mismatch + 3I + 2D) in calmd output"
    );

    // stats should report 4 sequences and average length == read_seq.len().
    let stats = String::from_utf8(run_ok(&["stats", bam.to_str().unwrap()])).unwrap();
    assert!(stats.contains("SN\tsequences:\t4\n"));
    assert!(stats.contains(&format!("SN\tmaximum length:\t{}\n", read_seq.len())));

    // mpileup at the SNP position (6001) should show depth 4 and 4 alt bases.
    let mp = String::from_utf8(run_ok(&[
        "mpileup",
        "-f",
        ref_fa.to_str().unwrap(),
        "-r",
        "chrHiFi:6001-6001",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let mp_cols: Vec<&str> = mp.trim().split('\t').collect();
    assert_eq!(mp_cols[1], "6001");
    assert_eq!(mp_cols[3], "4");
    assert_eq!(mp_cols[4], String::from_utf8(vec![alt_base; 4]).unwrap());

    // depth -a at the deletion (12001..12002) must report 0 vs flanking matches (12000, 12003) == 4.
    let depth = String::from_utf8(run_ok(&[
        "depth",
        "-a",
        "-r",
        "chrHiFi:12000-12003",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    assert_eq!(
        depth,
        "chrHiFi\t12000\t4\nchrHiFi\t12001\t0\nchrHiFi\t12002\t0\nchrHiFi\t12003\t4\n"
    );

    // consensus should call the alt base at position 6001.
    let cons = String::from_utf8(run_ok(&[
        "consensus",
        "-f",
        "fasta",
        "-r",
        "chrHiFi:6000-6002",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let cons_seq: String = cons.lines().filter(|l| !l.starts_with('>')).collect();
    assert_eq!(
        cons_seq.as_bytes()[1],
        alt_base,
        "consensus missed HiFi SNP: {cons_seq}"
    );
}

#[test]
fn ont_ultralong_cg_and_basemods() {
    let tmp = TempDir::new("ont");
    // 66,000 CIGAR operations (> 65,535): forces BAM `CG:B,I` encoding!
    // Use 33,000 repeats of `1M1I` -> 66,000 ops, 66,000 query bases, 33,000 ref bases.
    let pairs = 33_000usize;
    let qlen = pairs * 2;
    let rlen = pairs;
    let ref_len = rlen + 1000;
    let cigar = "1M1I".repeat(pairs);
    let seq = "AC".repeat(pairs);
    let qual = "I".repeat(qlen);

    let sam = tmp.0.join("ont.sam");
    let sam_text = format!(
        "@HD\tVN:1.6\tSO:coordinate\n\
         @SQ\tSN:chrONT\tLN:{ref_len}\n\
         ont_ultra_1\t0\tchrONT\t101\t60\t{cigar}\t*\t0\t0\t{seq}\t{qual}\tMM:Z:C+m?,0,2,5;\tML:B:C,240,12,200\n"
    );
    fs::write(&sam, &sam_text).unwrap();

    // Write BAM (triggers CG:B,I encoding) and verify on-disk proxy CIGAR + CG:B,I tag AND view roundtrip.
    let bam = tmp.0.join("ont.bam");
    run_ok(&[
        "view",
        "-b",
        "--no-PG",
        "-o",
        bam.to_str().unwrap(),
        sam.to_str().unwrap(),
    ]);
    {
        use samx_core::bgzf_out::RawBlockReader;
        use std::io::Cursor;
        let raw_bam = fs::read(&bam).unwrap();
        let mut rd = RawBlockReader::new(Cursor::new(raw_bam.as_slice()), 0);
        let mut plain = Vec::new();
        while let Some((_, block)) = rd.next_block().unwrap() {
            plain.extend_from_slice(&block);
        }
        assert_eq!(&plain[..4], b"BAM\x01");
        let l_text = u32::from_le_bytes(plain[4..8].try_into().unwrap()) as usize;
        let mut p = 8 + l_text;
        let n_ref = u32::from_le_bytes(plain[p..p + 4].try_into().unwrap()) as usize;
        p += 4;
        for _ in 0..n_ref {
            let l_name = u32::from_le_bytes(plain[p..p + 4].try_into().unwrap()) as usize;
            p += 4 + l_name + 4;
        }
        let rec_len = u32::from_le_bytes(plain[p..p + 4].try_into().unwrap()) as usize;
        let rec = &plain[p + 4..p + 4 + rec_len];
        let n_cigar_op = u16::from_le_bytes(rec[12..14].try_into().unwrap());
        assert_eq!(
            n_cigar_op, 2,
            "expected on-disk proxy CIGAR (2 ops: kS rlenN) for >65535-op read"
        );
        let l_read_name = usize::from(rec[8]);
        let l_seq = u32::from_le_bytes(rec[16..20].try_into().unwrap()) as usize;
        let aux = &rec[32 + l_read_name + 8 + l_seq.div_ceil(2) + l_seq..];
        assert!(
            aux.windows(4).any(|w| w == b"CGBI"),
            "expected on-disk CG:B,I aux tag in BAM record"
        );
    }
    let roundtrip = String::from_utf8(run_ok(&["view", "--no-PG", bam.to_str().unwrap()])).unwrap();
    let cols: Vec<&str> = roundtrip.trim_end().split('\t').collect();
    assert_eq!(cols[0], "ont_ultra_1");
    assert_eq!(cols[5], cigar, "CG:B,I CIGAR roundtrip corrupted");
    assert_eq!(cols[9].len(), qlen);
    assert!(roundtrip.contains("\tMM:Z:C+m?,0,2,5;"), "MM tag lost");
    assert!(roundtrip.contains("\tML:B:C,240,12,200"), "ML tag lost");

    // `view -z` (sanitize) must preserve CG:B,I and MM/ML.
    let san = String::from_utf8(run_ok(&[
        "view",
        "-z",
        "all",
        "--no-PG",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let san_cols: Vec<&str> = san.trim_end().split('\t').collect();
    assert_eq!(san_cols[5], cigar, "view -z dropped CG:B,I");
    assert!(san.contains("\tMM:Z:C+m?,0,2,5;"));

    // `sort` + `index -c` + indexed region query must preserve CG:B,I and MM/ML.
    let sorted = tmp.0.join("ont.sorted.bam");
    run_ok(&[
        "sort",
        "--no-PG",
        "-o",
        sorted.to_str().unwrap(),
        bam.to_str().unwrap(),
    ]);
    run_ok(&["index", "-c", sorted.to_str().unwrap()]);
    for region in ["chrONT:100-500", "chrONT:20000-20500", "chrONT:33000-33101"] {
        let queried = String::from_utf8(run_ok(&[
            "view",
            "--no-PG",
            sorted.to_str().unwrap(),
            region,
        ]))
        .unwrap();
        let q_cols: Vec<&str> = queried.trim_end().split('\t').collect();
        assert_eq!(
            q_cols[5], cigar,
            "sort/index/query ({region}) dropped CG:B,I"
        );
        assert!(queried.contains("\tML:B:C,240,12,200"));
    }

    // `sort -n` + `fixmate` must preserve CG:B,I and MM/ML.
    let qname_bam = tmp.0.join("ont.qname.bam");
    run_ok(&[
        "sort",
        "-n",
        "--no-PG",
        "-o",
        qname_bam.to_str().unwrap(),
        bam.to_str().unwrap(),
    ]);
    let fm_bam = tmp.0.join("ont.fm.bam");
    run_ok(&[
        "fixmate",
        "--no-PG",
        qname_bam.to_str().unwrap(),
        fm_bam.to_str().unwrap(),
    ]);
    let fm_sam = String::from_utf8(run_ok(&["view", "--no-PG", fm_bam.to_str().unwrap()])).unwrap();
    let fm_cols: Vec<&str> = fm_sam.trim_end().split('\t').collect();
    assert_eq!(fm_cols[5], cigar, "fixmate dropped CG:B,I");
    assert!(fm_sam.contains("\tMM:Z:C+m?,0,2,5;"));

    // `fastq -T MM,ML` must carry base-mod tags into FASTQ headers.
    let fq = String::from_utf8(run_ok(&["fastq", "-T", "MM,ML", bam.to_str().unwrap()])).unwrap();
    let fq_lines: Vec<&str> = fq.lines().collect();
    assert_eq!(fq_lines.len(), 4);
    assert!(
        fq_lines[0].contains("MM:Z:C+m?,0,2,5;"),
        "fastq header missing MM: {}",
        fq_lines[0]
    );
    assert!(
        fq_lines[0].contains("ML:B:C,240,12,200"),
        "fastq header missing ML: {}",
        fq_lines[0]
    );
    assert_eq!(fq_lines[1].len(), qlen);
}

#[test]
fn rnaseq_spliced_n_cigar() {
    let tmp = TempDir::new("rna");
    let ref_seq = make_ref_seq(2000);
    let ref_fa = tmp.0.join("rna.fa");
    write_fasta(&ref_fa, "chrRNA", &ref_seq);

    // Exon 1: 1-based 101..=150 (50 bp), Intron: 151..=650 (500 bp N), Exon 2: 651..=700 (50 bp)
    let mut read_seq = Vec::with_capacity(100);
    read_seq.extend_from_slice(&ref_seq[100..150]);
    read_seq.extend_from_slice(&ref_seq[650..700]);
    let qual = "I".repeat(100);

    let sam = tmp.0.join("rna.sam");
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrRNA\tLN:2000\n");
    for i in 0..10 {
        text.push_str(&format!(
            "rna_{i}\t0\tchrRNA\t101\t60\t50M500N50M\t*\t0\t0\t{}\t{qual}\n",
            std::str::from_utf8(&read_seq).unwrap()
        ));
    }
    fs::write(&sam, &text).unwrap();
    let bam = tmp.0.join("rna.bam");
    run_ok(&[
        "view",
        "-b",
        "--no-PG",
        "-o",
        bam.to_str().unwrap(),
        sam.to_str().unwrap(),
    ]);
    run_ok(&["index", bam.to_str().unwrap()]);

    // `depth -a` must report 10 in exons and 0 across the 500 bp intron.
    let depth = String::from_utf8(run_ok(&["depth", "-a", bam.to_str().unwrap()])).unwrap();
    let mut exon_10 = 0usize;
    let mut intron_0 = 0usize;
    for line in depth.lines() {
        let mut it = line.split('\t');
        let _chr = it.next().unwrap();
        let pos: usize = it.next().unwrap().parse().unwrap();
        let cov: usize = it.next().unwrap().parse().unwrap();
        if (101..=150).contains(&pos) || (651..=700).contains(&pos) {
            assert_eq!(cov, 10, "expected depth 10 at exon pos {pos}");
            exon_10 += 1;
        } else {
            assert_eq!(cov, 0, "expected depth 0 outside exons at pos {pos}");
            if (151..=650).contains(&pos) {
                intron_0 += 1;
            }
        }
    }
    assert_eq!(exon_10, 100);
    assert_eq!(intron_0, 500);

    // `coverage` must report exactly 100 covered bases (exons only, not intron).
    let cov = String::from_utf8(run_ok(&["coverage", bam.to_str().unwrap()])).unwrap();
    let data_line = cov.lines().nth(1).unwrap();
    let cov_cols: Vec<&str> = data_line.split('\t').collect();
    assert_eq!(cov_cols[3], "10", "numreads");
    assert_eq!(cov_cols[4], "100", "covbases should exclude N intron");

    // `mpileup` across the intron must emit 11 intron sites, depth 10, all `>` skips.
    let mp = String::from_utf8(run_ok(&[
        "mpileup",
        "-f",
        ref_fa.to_str().unwrap(),
        "-r",
        "chrRNA:200-210",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let mp_lines: Vec<&str> = mp.lines().collect();
    assert_eq!(
        mp_lines.len(),
        11,
        "expected 11 mpileup rows across 200-210"
    );
    for line in mp_lines {
        let cols: Vec<&str> = line.split('\t').collect();
        assert_eq!(cols[3], "10", "expected intron skip depth 10: {line}");
        assert_eq!(
            cols[4], ">>>>>>>>>>",
            "unexpected non-skip bases in intron mpileup: {line}"
        );
    }

    // `consensus` across exon 1 interior (excluding the splice-adjacent base marked ref_skip
    // by samtools's `consensus_pileup.c`) must match exact reference exon bases.
    let cons = String::from_utf8(run_ok(&[
        "consensus",
        "-f",
        "fasta",
        "-r",
        "chrRNA:101-149",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let cons_seq: String = cons.lines().filter(|l| !l.starts_with('>')).collect();
    assert_eq!(cons_seq.as_bytes(), &ref_seq[100..149]);
}

#[test]
fn deep_amplicon_pileup() {
    let tmp = TempDir::new("amp");
    let ref_seq = make_ref_seq(500);
    let ref_fa = tmp.0.join("amp.fa");
    write_fasta(&ref_fa, "chrAmp", &ref_seq);

    let ref_base = ref_seq[149]; // 1-based pos 150
    let alt_base = if ref_base == b'A' { b'G' } else { b'A' };
    let mut alt_read = ref_seq[99..199].to_vec();
    alt_read[50] = alt_base;
    let ref_read = &ref_seq[99..199];
    let qual = "I".repeat(100);

    let sam = tmp.0.join("amp.sam");
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chrAmp\tLN:500\n");
    for i in 0..600 {
        let seq = if i % 2 == 0 { ref_read } else { &alt_read };
        text.push_str(&format!(
            "amp_{i:04}\t0\tchrAmp\t100\t60\t100M\t*\t0\t0\t{}\t{qual}\n",
            std::str::from_utf8(seq).unwrap()
        ));
    }
    fs::write(&sam, &text).unwrap();
    let bam = tmp.0.join("amp.bam");
    run_ok(&[
        "view",
        "-b",
        "--no-PG",
        "-o",
        bam.to_str().unwrap(),
        sam.to_str().unwrap(),
    ]);
    run_ok(&["index", bam.to_str().unwrap()]);

    // Uncapped depth at pos 150 must equal 600.
    let depth = String::from_utf8(run_ok(&[
        "depth",
        "-d",
        "0",
        "-r",
        "chrAmp:150-150",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    assert_eq!(depth.trim(), "chrAmp\t150\t600");

    // `mpileup -d 1000` at pos 150 must report 300 ref matches (`.`) and 300 alt bases.
    let mp = String::from_utf8(run_ok(&[
        "mpileup",
        "-d",
        "1000",
        "-f",
        ref_fa.to_str().unwrap(),
        "-r",
        "chrAmp:150-150",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let cols: Vec<&str> = mp.trim().split('\t').collect();
    assert_eq!(cols[3], "600");
    let n_ref = cols[4].bytes().filter(|&b| b == b'.').count();
    let n_alt = cols[4].bytes().filter(|&b| b == alt_base).count();
    assert_eq!(n_ref, 300);
    assert_eq!(n_alt, 300);

    // Verify explicit `mpileup -d 50` depth capping works cleanly (`depth -d` is deprecated/uncapped in samtools 1.25).
    let mp_cap = String::from_utf8(run_ok(&[
        "mpileup",
        "-d",
        "50",
        "-f",
        ref_fa.to_str().unwrap(),
        "-r",
        "chrAmp:150-150",
        bam.to_str().unwrap(),
    ]))
    .unwrap();
    let cap_cols: Vec<&str> = mp_cap.trim().split('\t').collect();
    assert_eq!(cap_cols[3], "50");
}

#[test]
fn view_reuse_blocks_cli_and_index_parity() {
    let tmp = TempDir::new("reuse");
    // Generate ~3,000 records (~300 KiB uncompressed) so multiple BGZF blocks are written.
    // Keep the first half purely mapped so filtered `-F 4` runs also reuse whole blocks.
    let seq = "ACGT".repeat(25);
    let qual = "I".repeat(100);
    let sam = tmp.0.join("multi.sam");
    let mut text = String::from("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:500000\n");
    for i in 0..3000usize {
        let pos = 100 + i * 100;
        if i >= 1500 && i % 20 == 19 {
            text.push_str(&format!(
                "r{i:04}\t4\tchr1\t{pos}\t0\t*\t*\t0\t0\t{seq}\t{qual}\n"
            ));
        } else {
            text.push_str(&format!(
                "r{i:04}\t0\tchr1\t{pos}\t60\t100M\t*\t0\t0\t{seq}\t{qual}\n"
            ));
        }
    }
    fs::write(&sam, &text).unwrap();

    // Compress input at level 1 (`-1`) so reused blocks differ in raw compressed bytes from
    // default level-6 `view -b` recompression, proving `reuse-blocks=1` actually triggered.
    let in_bam = tmp.0.join("in.bam");
    run_ok(&[
        "view",
        "-b",
        "-1",
        "--no-PG",
        "-o",
        in_bam.to_str().unwrap(),
        sam.to_str().unwrap(),
    ]);

    // 1. Unfiltered BAM copy with reuse-blocks=1 + inline BAI index vs normal view -b.
    let std_bam = tmp.0.join("std.bam");
    let std_bai = tmp.0.join("std.bam.bai");
    let reuse_bam = tmp.0.join("reuse.bam");
    let reuse_bai = tmp.0.join("reuse.bam.bai");

    run_ok(&[
        "view",
        "-b",
        "--no-PG",
        "--write-index",
        "-o",
        &format!("{}##idx##{}", std_bam.display(), std_bai.display()),
        in_bam.to_str().unwrap(),
    ]);
    run_ok(&[
        "view",
        "-b",
        "--no-PG",
        "--output-fmt-option",
        "reuse-blocks=1",
        "--write-index",
        "-o",
        &format!("{}##idx##{}", reuse_bam.display(), reuse_bai.display()),
        in_bam.to_str().unwrap(),
    ]);

    assert_ne!(
        fs::read(&std_bam).unwrap(),
        fs::read(&reuse_bam).unwrap(),
        "reuse-blocks=1 produced raw bytes identical to level-6 recompression (reuse did not trigger)"
    );
    run_ok(&["quickcheck", reuse_bam.to_str().unwrap()]);
    let std_sam = run_ok(&["view", "-h", "--no-PG", std_bam.to_str().unwrap()]);
    let reuse_sam = run_ok(&["view", "-h", "--no-PG", reuse_bam.to_str().unwrap()]);
    assert_eq!(
        std_sam, reuse_sam,
        "reuse-blocks=1 unfiltered BAM differs from standard view"
    );

    let std_reg = run_ok(&[
        "view",
        "--no-PG",
        std_bam.to_str().unwrap(),
        "chr1:150000-160000",
    ]);
    let reuse_reg = run_ok(&[
        "view",
        "--no-PG",
        reuse_bam.to_str().unwrap(),
        "chr1:150000-160000",
    ]);
    assert!(!std_reg.is_empty());
    assert_eq!(
        std_reg, reuse_reg,
        "reuse-blocks=1 inline BAI query differs from standard view"
    );

    // 2. Filtered BAM copy (-F 4) with reuse-blocks=1 vs normal view -b -F 4.
    let std_filt = tmp.0.join("std_filt.bam");
    let reuse_filt = tmp.0.join("reuse_filt.bam");
    run_ok(&[
        "view",
        "-b",
        "-F",
        "4",
        "--no-PG",
        "-o",
        std_filt.to_str().unwrap(),
        in_bam.to_str().unwrap(),
    ]);
    run_ok(&[
        "view",
        "-b",
        "-F",
        "4",
        "--no-PG",
        "--output-fmt-option",
        "reuse-blocks=1",
        "-o",
        reuse_filt.to_str().unwrap(),
        in_bam.to_str().unwrap(),
    ]);
    assert_ne!(
        fs::read(&std_filt).unwrap(),
        fs::read(&reuse_filt).unwrap(),
        "reuse-blocks=1 filtered run did not reuse level-1 mapped blocks"
    );
    run_ok(&["quickcheck", reuse_filt.to_str().unwrap()]);
    let std_filt_sam = run_ok(&["view", "-h", "--no-PG", std_filt.to_str().unwrap()]);
    let reuse_filt_sam = run_ok(&["view", "-h", "--no-PG", reuse_filt.to_str().unwrap()]);
    assert_eq!(
        std_filt_sam, reuse_filt_sam,
        "reuse-blocks=1 filtered BAM differs from standard view"
    );
}

#[test]
fn new_fuzz_entrypoints_smoke() {
    // Build valid length-prefixed BAM record streams (with mixed tids so filtering drops records,
    // and a 4-byte prefix choosing exact 49-byte block boundaries so blocks are reused).
    let mut valid_recs = Vec::new();
    for i in 0..12u32 {
        let tid = (i % 3) as i32;
        let mut rec = Vec::new();
        rec.extend_from_slice(&tid.to_le_bytes()); // tid
        rec.extend_from_slice(&(100 + i as i32 * 10).to_le_bytes()); // pos
        rec.extend_from_slice(&[3, 60, 0, 0]); // l_read_name=3, mapq=60, bin=0
        rec.extend_from_slice(&1u16.to_le_bytes()); // n_cigar=1
        rec.extend_from_slice(&0u16.to_le_bytes()); // flag=0
        rec.extend_from_slice(&4u32.to_le_bytes()); // l_seq=4
        rec.extend_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&(-1i32).to_le_bytes());
        rec.extend_from_slice(&0i32.to_le_bytes());
        rec.extend_from_slice(b"r0\0");
        rec.extend_from_slice(&(4u32 << 4).to_le_bytes()); // 4M
        rec.extend_from_slice(&[0x12, 0x48]); // ACGT
        rec.extend_from_slice(&[30, 31, 32, 33]);
        valid_recs.extend_from_slice(&(rec.len() as u32).to_le_bytes());
        valid_recs.extend_from_slice(&rec);
    }
    let mut reuse_mode1_all = vec![1u8, 4u8, 45, 41, 41, 41];
    reuse_mode1_all.extend_from_slice(&valid_recs);
    let mut reuse_mode1_filt = vec![1u8, 0x24u8, 45, 41, 41, 41];
    reuse_mode1_filt.extend_from_slice(&valid_recs);
    let mut reuse_skip_clamp = vec![0x01u8, 0x1f];
    reuse_skip_clamp.extend_from_slice(&[0u8; 20]);

    for sample in [
        &b""[..],
        b"{}",
        b"{\"htsget\":{\"urls\":[{\"url\":\"data:;base64,QUJD\"}]}}",
        b"bytes 0-99/100",
        b"data:text/plain;base64,!!!invalid!!!",
        b"[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[[",
        &[0u8; 64],
        &[0xffu8; 96],
        &valid_recs,
        &reuse_mode1_all,
        &reuse_mode1_filt,
        &reuse_skip_clamp,
    ] {
        #[cfg(feature = "remote")]
        {
            samx_core::remote::fuzzing::fuzz_json(sample);
            samx_core::remote::fuzzing::fuzz_htsget(sample);
        }
        samx_core::pileup::baq::fuzz_simd_parity(sample);
        samx_core::raw::sam::fuzz_seq_qual(sample);
        samx::cmd::view::fuzzing::fuzz_sam_par(sample);
        samx::cmd::view::fuzzing::fuzz_reuse_blocks(sample);
    }
}
