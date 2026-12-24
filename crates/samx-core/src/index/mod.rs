//! BAI/CSI index building, a port of htslib 1.25's `sam_index_build3` path (`sam_index`,
//! `hts_idx_push`, `hts_idx_finish`, `hts_idx_save_as`) that produces byte-identical files.
//!
//! What needs htslib-specific care (and is why noodles' indexer is not used):
//! * bins are written in htslib's `khash` bucket order ([`khash`]);
//! * chunk boundaries are htslib `bgzf_tell` offsets, including its end-of-block and empty-block
//!   behaviour ([`bgzf::Reader`]);
//! * small bins are merged into their parents, chunks starting in the same block are merged, and
//!   the meta pseudo-bin carries the per-reference offsets and mapped/unmapped counts
//!   ([`hts_idx`]);
//! * CSI files are BGZF-compressed with libdeflate 1.14 at level 7, as htslib does ([`deflate`]);
//! * `samtools index -@N` on BGZF SAM parses in background threads, so every record after the
//!   header gets the end-of-data offset; for inputs where that is deterministic samx reproduces it.

pub(crate) mod bgzf;
pub(crate) mod deflate;
mod hts_idx;
mod khash;
pub(crate) mod records;

use std::io::{self, BufReader, Read};

/// libdeflate's CRC-32 (zlib polynomial).
pub use deflate::crc32;
pub use hts_idx::{HtsIdx, IdxFormat, adjust_csi_settings, reg2bin};

use records::{BamRecords, Rec, SamRecords, Target};

/// `SAM_NBYTES`: how much the htslib SAM reader thread reads ahead per chunk.
const SAM_NBYTES: u64 = 240_000;

/// Options for [`build`].
#[derive(Clone, Copy, Debug)]
pub struct BuildOptions {
    /// `> 0` builds a CSI index with this minimum shift; otherwise BAI (samtools passes 0).
    pub min_shift: i32,
    /// Inflate worker threads (samtools' `-@`, or samx's default when it was not given).
    pub threads: i32,
    /// `-@` was given: BGZF SAM then gets the offsets of htslib's threaded SAM reader (see the
    /// module docs). Default threads keep single-threaded samtools' index.
    pub threads_given: bool,
}

/// Why an index could not be built, mapped to `sam_index_build3`'s return codes.
#[derive(Debug)]
pub enum BuildError {
    /// -2: the input could not be opened.
    Open(io::Error),
    /// -3: not a format that can be indexed.
    Unindexable,
    /// CRAM input: `.crai` building is not implemented in samx.
    Cram,
    /// -1: building failed; htslib-style log lines.
    Failed(Vec<String>),
}

impl From<String> for BuildError {
    fn from(m: String) -> Self {
        BuildError::Failed(vec![m])
    }
}

/// Default index file name (`hts_idx_save`): `<input>.bai` or `<input>.csi`.
pub fn default_index_name(input: &str, format: IdxFormat) -> String {
    match format {
        IdxFormat::Bai => format!("{input}.bai"),
        IdxFormat::Csi => format!("{input}.csi"),
    }
}

/// The index format samtools writes for a `min_shift` argument.
pub fn format_for(min_shift: i32) -> IdxFormat {
    if min_shift > 0 {
        IdxFormat::Csi
    } else {
        IdxFormat::Bai
    }
}

/// Open `path` (`-` is stdin) and build its index file contents.
pub fn build_from_path(path: &str, opts: BuildOptions) -> Result<Vec<u8>, BuildError> {
    if path == "-" {
        return build(io::stdin().lock(), opts);
    }
    if crate::remote::is_url(path) {
        let s = crate::io::open_stream(path).map_err(BuildError::Open)?;
        if let Some(re) = s.remote_eof() {
            crate::hts_log::set_opened_eof_remote(re);
        }
        let res = build_with(
            BufReader::with_capacity(1 << 16, s),
            opts,
            bgzf::Reader::with_read_thread,
        );
        crate::hts_log::take_opened_eof_state();
        return res;
    }
    let mut f = crate::io::open_file(path).map_err(BuildError::Open)?;
    if f.metadata().is_ok_and(|m| m.is_dir()) {
        return Err(BuildError::Open(crate::hts_log::os_error(21)));
    }
    crate::hts_log::set_opened_eof(crate::hts_log::check_eof(&mut f));
    // A file can be handed to a read-ahead thread (htslib's multithreaded BGZF reader), which
    // takes the compressed reads off the thread that parses records.
    build_with(
        BufReader::with_capacity(1 << 16, f),
        opts,
        bgzf::Reader::with_read_thread,
    )
}

/// Build the index file contents (BAI bytes, or BGZF-compressed CSI) for a BAM or BGZF SAM
/// stream.
pub fn build<R: Read>(input: R, opts: BuildOptions) -> Result<Vec<u8>, BuildError> {
    build_with(input, opts, bgzf::Reader::with_threads)
}

/// The BGZF reader over the bytes already read for detection, then the rest of the input.
type Chained<R> = io::Chain<io::Cursor<Vec<u8>>, R>;

/// [`build`], opening the BGZF reader (with `-@` threads) with `open`.
fn build_with<R: Read>(
    mut input: R,
    opts: BuildOptions,
    open: impl FnOnce(Chained<R>, i32) -> bgzf::Reader<Chained<R>>,
) -> Result<Vec<u8>, BuildError> {
    let mut head = [0u8; 18];
    let n = bgzf::read_full(&mut input, &mut head).map_err(BuildError::Open)?;
    let head = &head[..n];
    if n == 0 {
        return Err(BuildError::Unindexable);
    }
    if head.len() >= 6 && head.starts_with(b"CRAM") && (1..=7).contains(&head[4]) && head[5] <= 7 {
        return Err(BuildError::Cram);
    }
    match bgzf::check_header(head) {
        Some(true) => {}
        Some(false) => {
            return Err(BuildError::Failed(vec![
                "[E::sam_index_build3] input not BGZF compressed".into(),
            ]));
        }
        None => {
            return Err(if looks_like_sam(head) {
                BuildError::Failed(vec![
                    "[E::sam_index_build3] SAM file not BGZF compressed".into(),
                ])
            } else {
                BuildError::Unindexable
            });
        }
    }
    // `-@`: inflate on worker threads (offsets are unaffected).
    let mut r = open(io::Cursor::new(head.to_vec()).chain(input), opts.threads);
    // Peek at the decompressed start to tell BAM from SAM (htslib's hts_detect_format2).
    let mut probe = [0u8; 256];
    let n = r
        .peek_into(&mut probe)
        .map_err(|e| BuildError::Failed(vec![e.to_string()]))?;
    let probe = &probe[..n];
    crate::hts_log::take_opened_eof();
    if probe.starts_with(b"BAM\x01") {
        r.warn_if_eof_absent();
        build_bam(r, opts)
    } else if !probe.is_empty() && looks_like_sam(probe) {
        build_sam(r, opts)
    } else {
        Err(BuildError::Unindexable)
    }
}

/// A rough version of htslib's SAM detection: a header line or a tab-separated alignment line.
fn looks_like_sam(s: &[u8]) -> bool {
    for p in [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"] {
        if s.starts_with(p) {
            return true;
        }
    }
    let line = s.split(|&b| b == b'\n').next().unwrap_or(s);
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let num = |c: &[u8]| !c.is_empty() && c.iter().all(u8::is_ascii_digit);
    cols.len() >= 9 && num(cols[1]) && num(cols[3]) && num(cols[4])
}

fn csi_settings(
    targets: &[Target],
    opts: BuildOptions,
) -> Result<(IdxFormat, i32, i32), BuildError> {
    if opts.min_shift <= 0 {
        return Ok((IdxFormat::Bai, 14, 5));
    }
    if opts.min_shift > 35 {
        // htslib's arithmetic overflows here (samtools loops or misbehaves).
        return Err(BuildError::Failed(vec![format!(
            "[E::hts_adjust_csi_settings] min_shift {} is too large",
            opts.min_shift
        )]));
    }
    let max_len = targets.iter().map(|t| t.len).max().unwrap_or(0).max(0);
    let mut min_shift = opts.min_shift;
    let mut n_lvls = 0;
    if let Some(w) = adjust_csi_settings(max_len.min(i64::MAX / 4), &mut min_shift, &mut n_lvls) {
        eprintln!("[W::hts_adjust_csi_settings] {w}");
    }
    Ok((IdxFormat::Csi, min_shift, n_lvls))
}

fn push_err(e: String, rec: &Rec, targets: &[Target]) -> BuildError {
    let (name, len) = usize::try_from(rec.tid)
        .ok()
        .and_then(|t| targets.get(t))
        .map_or(("(null)".to_string(), 0), |t| {
            (String::from_utf8_lossy(&t.name).into_owned(), t.len)
        });
    BuildError::Failed(vec![
        e,
        format!(
            "[E::sam_index] Read '{}' with ref_name='{name}', ref_length={len}, flags={}, pos={} \
             cannot be indexed",
            String::from_utf8_lossy(&rec.qname),
            rec.flag,
            rec.pos + 1
        ),
    ])
}

fn finish(mut idx: HtsIdx, final_offset: u64) -> Result<Vec<u8>, BuildError> {
    idx.finish(final_offset);
    let raw = idx.serialize();
    match idx.format() {
        IdxFormat::Bai => Ok(raw),
        IdxFormat::Csi => bgzf::compress(&raw).map_err(|e| BuildError::Failed(vec![e.to_string()])),
    }
}

fn build_bam<R: Read>(mut r: bgzf::Reader<R>, opts: BuildOptions) -> Result<Vec<u8>, BuildError> {
    let targets = records::read_bam_header(&mut r)?;
    let (fmt, min_shift, n_lvls) = csi_settings(&targets, opts)?;
    let mut idx = HtsIdx::new(targets.len(), fmt, r.tell(), min_shift, n_lvls);
    let mut reader = BamRecords::new(targets.len());
    let mut rec = Rec::default();
    while reader.next(&mut r, &mut rec)? {
        idx.push(rec.tid, rec.pos, rec.end, r.tell(), rec.is_mapped())
            .map_err(|e| push_err(e, &rec, &targets))?;
    }
    let end = r.tell();
    finish(idx, end)
}

fn build_sam<R: Read>(mut r: bgzf::Reader<R>, opts: BuildOptions) -> Result<Vec<u8>, BuildError> {
    let fail = |e: io::Error| BuildError::Failed(vec![e.to_string()]);
    // sam_hdr_build_from_sam_file: header lines while the next byte is '@'.
    let mut text = Vec::new();
    let mut line = Vec::new();
    let mut pending: Option<Vec<u8>> = None;
    loop {
        if !r.getline(&mut line).map_err(fail)? {
            break;
        }
        if line.first() != Some(&b'@') {
            // No header at all: htslib keeps this first line and parses it as the first record.
            pending = Some(std::mem::take(&mut line));
            break;
        }
        text.extend_from_slice(&line);
        text.push(b'\n');
        if r.peek().map_err(fail)? != Some(b'@') {
            break;
        }
    }
    let hdr_lines = memchr::memchr_iter(b'\n', &text).count() as u64;
    let header = crate::header::Header::from_text(text)
        .map_err(|e| BuildError::Failed(vec![format!("[E::sam_hdr_read] {e}")]))?;
    // A record that failed to parse: htslib's lines are written.
    let failed = |m: String| BuildError::Failed(if m.is_empty() { Vec::new() } else { vec![m] });
    let parsed = header.parsed().clone();
    let targets: Vec<Target> = parsed
        .reference_sequences()
        .iter()
        .map(|(name, rs)| Target {
            name: name.to_vec(),
            len: usize::from(rs.length()) as i64,
        })
        .collect();
    let (fmt, min_shift, n_lvls) = csi_settings(&targets, opts)?;
    let mut idx = HtsIdx::new(targets.len(), fmt, r.tell(), min_shift, n_lvls);
    let mut sam = SamRecords::new(parsed);
    let mut rec = Rec::default();
    // htslib's `fp->lineno` (header lines included).
    let mut lineno = hdr_lines;
    if let Some(first) = pending {
        lineno += 1;
        // Read with the header: no `sam_read1_sam` warning when it fails.
        sam.parse(&first, None, &mut rec).map_err(failed)?;
        idx.push(rec.tid, rec.pos, rec.end, r.tell(), rec.is_mapped())
            .map_err(|e| push_err(e, &rec, &targets))?;
    }
    // With threads, htslib's SAM reader thread reads up to SAM_NBYTES ahead before the first
    // record comes back. If that reaches EOF, every record's offset is the end-of-data offset;
    // otherwise the offsets depend on thread timing and samx uses the true ones.
    let threaded = opts.threads_given && opts.threads > 0;
    let mut delayed: Option<Vec<(Rec, u64)>> = threaded.then(Vec::new);
    let start = r.upos();
    loop {
        if !r.getline(&mut line).map_err(fail)? {
            break;
        }
        lineno += 1;
        // Multi-threaded SAM parsing reports no line.
        let at = (!threaded).then_some(lineno);
        sam.parse(&line, at, &mut rec).map_err(failed)?;
        let off = r.tell();
        if let Some(d) = delayed.as_mut() {
            d.push((rec.clone(), off));
            if r.upos() - start > SAM_NBYTES {
                for (rec, off) in delayed.take().unwrap() {
                    idx.push(rec.tid, rec.pos, rec.end, off, rec.is_mapped())
                        .map_err(|e| push_err(e, &rec, &targets))?;
                }
            }
            continue;
        }
        idx.push(rec.tid, rec.pos, rec.end, off, rec.is_mapped())
            .map_err(|e| push_err(e, &rec, &targets))?;
    }
    let end = r.tell();
    if let Some(d) = delayed {
        for (rec, _) in d {
            idx.push(rec.tid, rec.pos, rec.end, end, rec.is_mapped())
                .map_err(|e| push_err(e, &rec, &targets))?;
        }
    }
    finish(idx, end)
}

/// htslib's `nonexistent_or_index` check in `samtools index`: true if `path` cannot be opened
/// or looks like an index file (BAI/CSI/TBI/CRAI/GZI/FAI).
pub fn nonexistent_or_index(path: &str) -> bool {
    let mut buf = Vec::new();
    if path == "-" {
        if io::stdin()
            .lock()
            .take(1 << 16)
            .read_to_end(&mut buf)
            .is_err()
        {
            return false;
        }
    } else {
        let Ok(f) = crate::io::open_file(path) else {
            return true;
        };
        if f.take(1 << 16).read_to_end(&mut buf).is_err() {
            return false;
        }
    }
    let lower = path.to_ascii_lowercase();
    let ext = lower.rsplit('.').next().unwrap_or("");
    let is_index_magic = |s: &[u8]| {
        s.len() >= 4
            && (s.starts_with(b"BAI\x01") || s.starts_with(b"CSI\x01") || s.starts_with(b"TBI\x01"))
    };
    if is_index_magic(&buf) {
        return true;
    }
    if let Some(is_bgzf) = bgzf::check_header(&buf) {
        let mut s = [0u8; 256];
        let got = if is_bgzf {
            bgzf::Reader::new(&buf[..]).read(&mut s)
        } else {
            flate2::read::MultiGzDecoder::new(&buf[..]).read(&mut s)
        };
        if let Ok(n) = got {
            let s = &s[..n];
            if is_index_magic(s) {
                return true;
            }
            if ext == "crai" && s.is_empty() {
                return true;
            }
            // CRAI: gzip text with six integer columns.
            let line = s.split(|&b| b == b'\n').next().unwrap_or(s);
            let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
            if cols.len() == 6
                && cols
                    .iter()
                    .all(|c| !c.is_empty() && c.iter().all(|b| b.is_ascii_digit() || *b == b'-'))
            {
                return true;
            }
        }
    }
    if ext == "gzi" && !buf.is_empty() {
        return true;
    }
    if ext == "fai" {
        let line = buf.split(|&b| b == b'\n').next().unwrap_or(&buf);
        let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
        if cols.len() == 5
            && cols[1..]
                .iter()
                .all(|c| !c.is_empty() && c.iter().all(u8::is_ascii_digit))
        {
            return true;
        }
    }
    false
}

/// BGZF-compress `data` exactly as htslib writes a CSI file (exposed for fuzzing and tests).
pub fn bgzf_compress(data: &[u8]) -> io::Result<Vec<u8>> {
    bgzf::compress(data)
}

/// Decompress a whole BGZF stream (exposed for fuzzing and tests).
pub fn bgzf_decompress(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut r = bgzf::Reader::new(data);
    let mut out = Vec::new();
    let mut buf = vec![0u8; 1 << 16];
    loop {
        let n = r.read(&mut buf)?;
        out.extend_from_slice(&buf[..n]);
        if n < buf.len() {
            return Ok(out);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> Vec<u8> {
        let p = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data/small")
            .join(name);
        crate::io::read_file(p).unwrap()
    }

    fn opts(min_shift: i32, threads: i32) -> BuildOptions {
        BuildOptions {
            min_shift,
            threads,
            threads_given: true,
        }
    }

    /// Deterministic mini-fuzz: corrupt or truncate the decompressed stream of small BAM and
    /// BGZF-SAM fixtures at many positions; building must return (Ok or Err), never panic.
    #[test]
    fn malformed_inputs_do_not_panic() {
        for name in [
            "index/placed_unmapped.bam",
            "index/cg.bam",
            "view/sorted.bam",
            "view/sorted.sam.gz",
            "index/noheader.sam.gz",
        ] {
            let raw = bgzf_decompress(&fixture(name)).unwrap();
            let limit = raw.len().min(400);
            for i in 0..limit {
                for v in [0u8, 0xff, raw[i] ^ 0x80] {
                    let mut m = raw.clone();
                    m[i] = v;
                    let z = bgzf_compress(&m).unwrap();
                    let _ = build(&z[..], opts(0, 0));
                    if i % 7 == 0 {
                        let _ = build(&z[..], opts(14, 1));
                    }
                }
                let z = bgzf_compress(&raw[..i]).unwrap();
                let _ = build(&z[..], opts(0, 0));
            }
            // Damage and truncation of the compressed bytes.
            let z = fixture(name);
            for i in (0..z.len()).step_by(3) {
                let mut m = z.clone();
                m[i] ^= 0x55;
                let _ = build(&m[..], opts(0, 0));
                let _ = build(&z[..i], opts(0, 0));
            }
        }
    }

    #[test]
    fn detects_formats() {
        assert!(matches!(
            build(&b""[..], opts(0, 0)),
            Err(BuildError::Unindexable)
        ));
        assert!(matches!(
            build(&b"CRAM\x03\x00rest"[..], opts(0, 0)),
            Err(BuildError::Cram)
        ));
        assert!(matches!(
            build(&b"@HD\tVN:1.6\n"[..], opts(0, 0)),
            Err(BuildError::Failed(_))
        ));
        let empty = bgzf_compress(b"").unwrap();
        assert!(matches!(
            build(&empty[..], opts(0, 0)),
            Err(BuildError::Unindexable)
        ));
    }

    #[test]
    fn huge_min_shift_is_an_error() {
        let bam = fixture("view/sorted.bam");
        assert!(matches!(
            build(&bam[..], opts(36, 0)),
            Err(BuildError::Failed(_))
        ));
        assert!(build(&bam[..], opts(35, 0)).is_ok());
    }
}
