//! `samx samples`: a port of samtools 1.25 `bam_samples.c`. Lists the samples (`SM` of the `@RG`
//! lines, or the tag given with `-T`) of SAM/BAM/CRAM files with their path, whether the file is
//! indexed (`-i`) and which of the given fasta files matches its `@SQ` lines (`-f`, `-F`). A file's
//! samples come out in the iteration order of htslib's string hash table (see [`khash`]).

mod hdrcheck;
mod khash;

use samx_core::hts_log;
use std::fs::File;
use std::io::{BufWriter, IsTerminal, Read, Write};

use anyhow::Result;
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::region::find_index;
use samx_core::sort::{Input, OpenError, errno_text};
use samx_core::stats::load_index;

use super::htsopts::{self, Ev};
use khash::StrSet;

const USAGE: &str = "\
Usage: samtools samples [options] <input> [...]
       samtools samples [options] -X f1.bam f2.bam f1.bam.bai f2.bai 
       find dir1 dir2 -type f \\(-name \"*.bam\" -o -name \"*.cram\" \\) | samtools samples [options]
       find dir1 dir2 -type f \\(-name \"*.bam\" -o -name \"*.bai\" \\) | sort | paste - - | samtools samples -X [options]

Options:
  -?              print help and exit
  -h              add the columns header before printing the results
  -i              test if the file is indexed.
  -T <tag>        provide the sample tag name from the @RG line [SM].
  -o <file>       output file [stdout].
  -f <file.fa>    load an indexed fasta file in the collection of references. Can be used multiple times.
  -F <file.txt>   read a file containing the paths to indexed fasta files. One path per line.
  -X              use a custom index file.

 Using -f or -F will add a column containing the path to the reference or \".\" if the reference was not found.

";

fn print_error(msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools samples: {msg}");
}

/// A loaded `.fai`: the fasta's path and its sequences in index order.
struct Reference {
    filename: String,
    seqs: Vec<(Vec<u8>, u64)>,
}

struct Params {
    out: Box<dyn Write>,
    tag: [u8; 2],
    /// In load order; `samples` links them newest first, so lookups run backwards.
    refs: Vec<Reference>,
    test_index: bool,
}

/// `load_dictionary`: `fai_load`, which builds the index when it is missing.
fn load_dictionary(p: &mut Params, filename: &str) -> bool {
    match Faidx::load3(filename, None, None, FaFormat::Fasta) {
        Ok(fa) => {
            let seqs = fa
                .index
                .entries
                .iter()
                .enumerate()
                .map(|(i, e)| (fa.index.name(i).to_vec(), e.len))
                .collect();
            p.refs.push(Reference {
                filename: filename.to_string(),
                seqs,
            });
            true
        }
        Err(()) => {
            // `print_error` adds `errno`: that of `fai_build3_core` failing to open the FASTA
            // (`bgzf_open` reads its start, so a directory fails too), or else the ENOENT of
            // `fai_load3` not finding the `.fai`, which a failed build leaves in place.
            let errno = samx_core::io::open_file(filename)
                .and_then(|mut f| f.read(&mut [0u8; 1]))
                .err()
                .map(|e| format!(": {}", samx_core::hts_log::errno_text(&e)))
                .or_else(|| {
                    (!std::path::Path::new(&format!("{filename}.fai")).exists())
                        .then(|| ": No such file or directory".to_string())
                })
                .unwrap_or_default();
            print_error(&format!("Cannot load index from \"{filename}\"{errno}"));
            false
        }
    }
}

/// `hts_getline(…, KS_SEP_LINE, …)` over a whole text (a gzip-compressed one is inflated, as
/// `hts_open` would): the lines without their `\n` or `\r\n`.
fn text_lines(mut data: Vec<u8>) -> Vec<Vec<u8>> {
    if data.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        let mut d = flate2::read::MultiGzDecoder::new(&data[..]);
        let _ = d.read_to_end(&mut out);
        data = out;
    }
    let mut lines: Vec<Vec<u8>> = data
        .split(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\r").unwrap_or(l).to_vec())
        .collect();
    // text after the last newline is a line; nothing after it is not
    if data.is_empty() || data.ends_with(b"\n") {
        lines.pop();
    }
    lines
}

/// `load_dictionaries`: one fasta path per line of `filename`.
fn load_dictionaries(p: &mut Params, filename: &str) -> bool {
    let data = match samx_core::io::read_file(filename) {
        Ok(d) => d,
        Err(e) => {
            hts_log::open_failed_io(filename, &e);
            print_error(&format!("Cannot open \"{filename}\": {}", errno_text(&e)));
            return false;
        }
    };
    for line in text_lines(data) {
        if !load_dictionary(p, &String::from_utf8_lossy(&line)) {
            return false;
        }
    }
    true
}

/// What `sam_index_load3` would look for, from the file's content (`fp->format.format`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum IndexKind {
    /// BAM, or SAM text: a BAI or CSI.
    Bai,
    Crai,
    /// FASTQ/FASTA and anything else: htslib has no index for it.
    None,
}

fn index_kind(path: &str) -> IndexKind {
    let Ok(mut f) = samx_core::io::open_stream(path) else {
        return IndexKind::Bai;
    };
    let mut head = vec![0u8; 1 << 16];
    let mut n = 0;
    while n < head.len() {
        match f.read(&mut head[n..]) {
            Ok(0) | Err(_) => break,
            Ok(k) => n += k,
        }
    }
    head.truncate(n);
    if head.starts_with(b"CRAM") {
        return IndexKind::Crai;
    }
    if head.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(&head[..])
            .take(64)
            .read_to_end(&mut out);
        head = out;
    }
    if head.starts_with(b"BAM\x01") {
        return IndexKind::Bai;
    }
    let sam_header = [&b"@HD\t"[..], b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"]
        .iter()
        .any(|p| head.starts_with(p));
    let first_line = head.split(|&b| b == b'\n').next().unwrap_or(&head);
    let record = first_line.iter().filter(|&&b| b == b'\t').count() >= 8;
    if head.first() == Some(&b'>') || (head.first() == Some(&b'@') && !sam_header && !record) {
        return IndexKind::None;
    }
    IndexKind::Bai
}

/// Whether htslib recognises the file as something `sam_open` reads. Unreadable and empty files
/// are left to the open itself.
fn readable_format(path: &str) -> bool {
    let Ok(mut f) = samx_core::io::open_stream(path) else {
        return true;
    };
    let mut head = Vec::new();
    if Read::by_ref(&mut f)
        .take(1 << 16)
        .read_to_end(&mut head)
        .is_err()
    {
        return true;
    }
    if head.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(&head[..])
            .take(1024)
            .read_to_end(&mut out);
        head = out;
    }
    head.truncate(1024);
    hdrcheck::readable_format(&head)
}

/// Whether `path` is SAM text (plain or compressed), as opposed to BAM or CRAM.
fn is_sam_text(path: &str) -> bool {
    !matches!(binary_magic(path), Some(b"BAM\x01" | b"CRAM"))
}

fn is_bam(path: &str) -> bool {
    binary_magic(path) == Some(b"BAM\x01")
}

/// The first four (decompressed) bytes of the file.
fn binary_magic(path: &str) -> Option<&'static [u8; 4]> {
    let Ok(mut f) = samx_core::io::open_stream(path) else {
        return None;
    };
    let mut head = Vec::new();
    let _ = Read::by_ref(&mut f).take(1 << 16).read_to_end(&mut head);
    if head.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(&head[..])
            .take(8)
            .read_to_end(&mut out);
        head = out;
    }
    if head.starts_with(b"BAM\x01") {
        Some(b"BAM\x01")
    } else if head.starts_with(b"CRAM") {
        Some(b"CRAM")
    } else {
        None
    }
}

/// `kget_int32`/`kget_int64` on a `.crai` text: the value, or `None` where htslib gives up.
fn crai_int(s: &[u8], pos: &mut usize) -> Option<i64> {
    let mut p = *pos;
    while p < s.len() && (s[p] == b' ' || s[p] == b'\t') {
        p += 1;
    }
    let mut sign = 1i64;
    if p < s.len() && s[p] == b'-' {
        sign = -1;
        p += 1;
    }
    if p >= s.len() || !s[p].is_ascii_digit() {
        return None;
    }
    let mut v = 0i64;
    while p < s.len() && s[p].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add(i64::from(s[p] - b'0'));
        p += 1;
    }
    *pos = p;
    Some(sign * v)
}

/// `cram_index_load`: whether the `.crai` at `path` loads for a file with `nref` references.
fn crai_loads(path: &str, nref: usize) -> bool {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    let Ok(raw) = samx_core::io::read_bytes(path, MAX_INDEX_BYTES) else {
        return false;
    };
    crai_loads_bytes(&raw, nref)
}

fn crai_loads_bytes(raw: &[u8], nref: usize) -> bool {
    const MAX_CRAI_UNCOMPRESSED: u64 = 256 << 20;
    let text = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        if flate2::read::MultiGzDecoder::new(raw)
            .take(MAX_CRAI_UNCOMPRESSED.saturating_add(1))
            .read_to_end(&mut out)
            .is_err()
            || out.len() as u64 > MAX_CRAI_UNCOMPRESSED
        {
            return false;
        }
        out
    } else {
        raw.to_vec()
    };
    if text.is_empty() {
        return false;
    }
    let mut pos = 0;
    let mut current: i64 = -1;
    let mut populated = std::collections::HashSet::new();
    while pos < text.len() {
        let mut vals = [0i64; 6];
        for v in &mut vals {
            match crai_int(&text, &mut pos) {
                Some(x) => *v = x,
                None => return false,
            }
        }
        // refid, start, end, offset, slice, len; the int32 columns wrap like C `int`s
        let refid = vals[0] as i32 as i64;
        if refid < -1 || refid >= nref as i64 {
            return false;
        }
        if refid != current {
            // "Index is not sorted": a reference that already has entries
            if populated.contains(&refid) {
                return false;
            }
            current = refid;
        }
        populated.insert(refid);
        while pos < text.len() && text[pos] != b'\n' {
            pos += 1;
        }
        pos += 1;
    }
    true
}

/// `hts_idx_check_local`/`sam_index_load3(…, HTS_IDX_SILENT_FAIL)`: is there an index htslib
/// can load for `fname`? `index` names it (`-X`); `fname##idx##index` does too.
fn has_index(fname: &str, index: Option<&str>, nref: usize) -> bool {
    let (file, index) = match (index, fname.split_once("##idx##")) {
        (Some(i), _) => (fname, Some(i.to_string())),
        (None, Some((f, i))) => (f, Some(i.to_string())),
        (None, None) => (fname, None),
    };
    match index_kind(file) {
        IndexKind::None => false,
        IndexKind::Bai => {
            if samx_core::remote::is_url(file)
                || index.as_deref().is_some_and(samx_core::remote::is_url)
            {
                return samx_core::stats::load_index_logged(file, index.as_deref()).is_some();
            }
            let path = match index {
                Some(i) => Some(i),
                None => find_index(file, ".bai").map(|p| p.to_string_lossy().into_owned()),
            };
            path.is_some_and(|p| {
                let ok = load_index(&p).is_some();
                if !ok {
                    hts_log::idx_read_lines(std::path::Path::new(&p));
                }
                ok
            })
        }
        // `cram_index_load` logs even with `HTS_IDX_SILENT_FAIL`.
        IndexKind::Crai => {
            if samx_core::remote::is_url(file)
                || index.as_deref().is_some_and(samx_core::remote::is_url)
            {
                const MAX_INDEX_BYTES: u64 = 256 << 20;
                return match samx_core::region::load_index_bytes(
                    file,
                    index.as_deref(),
                    ".crai",
                    MAX_INDEX_BYTES,
                ) {
                    Ok(raw) => crai_loads_bytes(&raw, nref),
                    Err(_) => {
                        eprintln!(
                            "[E::cram_index_load] Could not retrieve index file for '{fname}'"
                        );
                        false
                    }
                };
            }
            let path = match index {
                Some(i) => i,
                None => match find_index(file, ".crai") {
                    Some(p) => p.to_string_lossy().into_owned(),
                    None => {
                        eprintln!(
                            "[E::cram_index_load] Could not retrieve index file for '{fname}'"
                        );
                        return false;
                    }
                },
            };
            if samx_core::io::open_file(&path).is_err() {
                eprintln!("[E::cram_index_load] Could not open index file '{path}'");
                return false;
            }
            crai_loads(&path, nref)
        }
    }
}

/// The value of tag `key` on the `i`th `@RG` line pairs, as `sam_hdr_find_tag_pos` reports it:
/// `None` when the line has no such tag or its value is empty.
fn rg_values<'a>(header: &'a Header, key: [u8; 2]) -> impl Iterator<Item = Option<&'a [u8]>> {
    // htslib indexes @RG lines by their ID: a later line with an ID seen before is not counted.
    let mut ids: std::collections::HashSet<&'a [u8]> = std::collections::HashSet::new();
    header
        .text()
        .split(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
        .filter(|l| l.starts_with(b"@RG\t"))
        .filter(move |l| {
            let id = l
                .split(|&b| b == b'\t')
                .skip(1)
                .find(|f| f.starts_with(b"ID"))
                .map_or(&b""[..], |f| f.get(3..).unwrap_or(&[]));
            ids.insert(id)
        })
        .map(move |l| {
            l.split(|&b| b == b'\t')
                .skip(1)
                .find(|f| f.len() >= 2 && f[..2] == key)
                .filter(|f| f.get(2) == Some(&b':') && f.len() >= 4)
                .map(|f| &f[3..])
        })
}

/// `print_sample`
fn print_sample(
    p: &mut Params,
    ref_seqs: &[(Vec<u8>, u32)],
    has_index: bool,
    sample: &[u8],
    fname: &str,
) -> std::io::Result<()> {
    let mut line = Vec::with_capacity(sample.len() + fname.len() + 16);
    line.extend_from_slice(sample);
    line.push(b'\t');
    line.extend_from_slice(fname.as_bytes());
    if p.test_index {
        line.extend_from_slice(if has_index { b"\tY" } else { b"\tN" });
    }
    if !p.refs.is_empty() {
        // The newest reference is first in samtools' list, so it wins among matches.
        let found = p.refs.iter().rev().find(|r| {
            r.seqs.len() == ref_seqs.len()
                && r.seqs.iter().zip(ref_seqs).all(|((n, len), (hn, hlen))| {
                    // `faidx_seq_len` saturates at INT_MAX; `target_len` is a `uint32_t`
                    n == hn && (*len).min(i32::MAX as u64) as u32 == *hlen
                })
        });
        line.push(b'\t');
        match found {
            Some(r) => line.extend_from_slice(r.filename.as_bytes()),
            None => line.push(b'.'),
        }
    }
    line.push(b'\n');
    p.out.write_all(&line)
}

/// Open a path given as raw bytes (a C string read from standard input).
#[cfg(unix)]
fn open_raw(raw: &[u8]) -> std::io::Result<File> {
    use std::os::unix::ffi::OsStrExt;
    samx_core::io::open_file(std::ffi::OsStr::from_bytes(raw))
}

#[cfg(not(unix))]
fn open_raw(raw: &[u8]) -> std::io::Result<File> {
    samx_core::io::open_file(String::from_utf8_lossy(raw).as_ref())
}

/// `print_samples`: `true` on success.
fn print_samples(p: &mut Params, fname: &str, bai: Option<&str>) -> bool {
    if !readable_format(fname) {
        hts_log::open_failed(fname, hts_log::ENOEXEC, true);
        print_error(&format!(
            "Failed to open \"{fname}\" for reading: Exec format error"
        ));
        return false;
    }
    let header = match Input::open(fname, None, 0) {
        Ok((_, h)) => h,
        Err(OpenError::Open(e)) => {
            print_error(&format!(
                "Failed to open \"{fname}\" for reading: {}",
                errno_text(&e)
            ));
            return false;
        }
        Err(OpenError::Header) => {
            print_error(&format!("Failed to read the header from \"{fname}\""));
            return false;
        }
    };
    if !hdrcheck::valid(header.text(), is_sam_text(fname)) {
        print_error(&format!("Failed to read the header from \"{fname}\""));
        return false;
    }
    let ref_seqs: Vec<(Vec<u8>, u32)> = header
        .parsed()
        .reference_sequences()
        .iter()
        .map(|(name, r)| {
            let len = usize::from(r.length()) as u64;
            (
                name.as_slice().to_vec(),
                len.min(u64::from(u32::MAX)) as u32,
            )
        })
        .collect();
    let indexed = p.test_index && has_index(fname, bai, ref_seqs.len());
    if is_bam(fname) {
        // `sam_hdr_count_lines` parses a BAM header's text now, logging what htslib logs.
        let targets = ref_seqs.iter().map(|(n, l)| (n.as_slice(), i64::from(*l)));
        if let Ok(mut h) = samx_core::hrecs::Hashes::with_targets(targets) {
            let _ = samx_core::hrecs::parse_lines_into(&mut h, &header.sam_text());
        }
    }

    let mut set = StrSet::new();
    let mut count = 0usize;
    for v in rg_values(&header, p.tag) {
        let Some(v) = v else { continue };
        // C strings: a value stops at a NUL
        let v = v.split(|&b| b == 0).next().unwrap_or(v);
        if set.contains(v) {
            continue;
        }
        set.insert(v);
        count += 1;
    }
    // Like stdio, a failed write only shows up at the final flush.
    if count == 0 {
        let _ = print_sample(p, &ref_seqs, indexed, b".", fname);
    } else {
        for s in set.iter() {
            let _ = print_sample(p, &ref_seqs, indexed, s, fname);
        }
    }
    true
}

pub fn run(args: &[String]) -> Result<u8> {
    // `getopt_long` with no long-option table: `--help` is `invalid option -- '-'`.
    let parsed = htsopts::getopt_short(args, "?hiXo:f:F:T:");
    let mut p = Params {
        out: Box::new(std::io::sink()),
        tag: *b"SM",
        refs: Vec::new(),
        test_index: false,
    };
    let mut print_header = false;
    let mut has_index_file = false;
    let mut out_filename: Option<String> = None;
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            // getopt reports unknown options as '?', which prints the usage and succeeds
            Ev::Bad(m) => {
                eprintln!("samples: {m}");
                let _ = write!(std::io::stdout(), "{USAGE}");
                return Ok(0);
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'h' => print_header = true,
            'o' => out_filename = Some(optarg),
            'i' => p.test_index = true,
            'f' => {
                if !load_dictionary(&mut p, &optarg) {
                    return Ok(1);
                }
            }
            'F' => {
                if !load_dictionaries(&mut p, &optarg) {
                    return Ok(1);
                }
            }
            'T' => {
                if optarg.len() != 2 {
                    print_error(&format!("Length of tag \"{optarg}\" is not 2."));
                    return Ok(1);
                }
                p.tag = [optarg.as_bytes()[0], optarg.as_bytes()[1]];
            }
            '?' => {
                let _ = write!(std::io::stdout(), "{USAGE}");
                return Ok(0);
            }
            'X' => has_index_file = true,
            _ => {
                eprint!("{USAGE}");
                return Ok(1);
            }
        }
    }
    let files = parsed.positional;

    // no file and the input is the terminal: print the usage
    if files.is_empty() && std::io::stdin().is_terminal() {
        eprint!("{USAGE}");
        return Ok(1);
    }

    p.out = match &out_filename {
        Some(name) => match samx_core::io::create_file(name) {
            Ok(f) => Box::new(BufWriter::new(f)),
            Err(e) => {
                print_error(&format!(
                    "Cannot open \"{name}\" for writing: {}",
                    errno_text(&e)
                ));
                return Ok(1);
            }
        },
        None => Box::new(BufWriter::new(std::io::stdout())),
    };

    if print_header {
        let mut h = Vec::from(&b"#"[..]);
        h.extend_from_slice(&p.tag);
        h.extend_from_slice(b"\tPATH");
        if p.test_index {
            h.extend_from_slice(b"\tINDEX");
        }
        if !p.refs.is_empty() {
            h.extend_from_slice(b"\tREFERENCE");
        }
        h.push(b'\n');
        let _ = p.out.write_all(&h);
    }

    let mut status = 0u8;
    if files.is_empty() {
        // each line of standard input is the path of a file
        let mut data = Vec::new();
        let _ = std::io::stdin().lock().read_to_end(&mut data);
        for line in text_lines(data) {
            // a C string: the name ends at a NUL
            let raw_line = line.split(|&b| b == 0).next().unwrap_or_default();
            let line = String::from_utf8_lossy(raw_line).into_owned();
            let mut bai: Option<String> = None;
            let mut name = line.as_str();
            if has_index_file {
                // the path and the index are separated by a tab
                match line.split_once('\t') {
                    Some((f, i)) if !i.is_empty() => {
                        name = f;
                        bai = Some(i.to_string());
                    }
                    _ => {
                        // `errno` left by the terminal check of standard input.
                        print_error(&format!(
                            "Expected path-to-bam(tab)path-to-index but got \"{line}\": Inappropriate ioctl for device"
                        ));
                        status = 1;
                        break;
                    }
                }
            }
            // A name that is not UTF-8 and does not open: htslib's lines carry its raw bytes.
            let raw = if has_index_file {
                raw_line.split(|&b| b == b'\t').next().unwrap_or_default()
            } else {
                raw_line
            };
            if std::str::from_utf8(raw).is_err()
                && let Err(e) = open_raw(raw)
            {
                let reason = errno_text(&e);
                let _ = std::io::stdout().flush();
                let mut err = std::io::stderr().lock();
                if hts_log::enabled(1) {
                    let _ = err.write_all(b"[E::hts_open_format] Failed to open file \"");
                    let _ = err.write_all(raw);
                    let _ = writeln!(err, "\" : {reason}");
                }
                let _ = err.write_all(b"samtools samples: Failed to open \"");
                let _ = err.write_all(raw);
                let _ = writeln!(err, "\" for reading: {reason}");
                status = 1;
                break;
            }
            if !print_samples(&mut p, name, bai.as_deref()) {
                status = 1;
                break;
            }
        }
    } else if has_index_file {
        if !files.len().is_multiple_of(2) {
            print_error(
                "Odd number of filenames detected! Each BAM file should have an index file",
            );
            status = 1;
        } else {
            let n = files.len() / 2;
            for i in 0..n {
                if !print_samples(&mut p, &files[i], Some(&files[i + n])) {
                    status = 1;
                    break;
                }
            }
        }
    } else {
        for f in &files {
            if !print_samples(&mut p, f, None) {
                status = 1;
                break;
            }
        }
    }

    if p.out.flush().is_err() {
        print_error("Cannot flush output");
        status = 1;
    }
    Ok(status)
}

/// Entry point for the `samples` fuzz target (not a public API).
pub mod fuzzing {
    use std::io::{self, Read, Write};
    use std::path::PathBuf;
    use std::sync::OnceLock;

    use super::{Params, hdrcheck, load_dictionaries, load_dictionary, print_samples};

    const MAX_INPUT: usize = 1 << 20;

    fn scratch() -> Option<&'static PathBuf> {
        static DIR: OnceLock<Option<PathBuf>> = OnceLock::new();
        DIR.get_or_init(|| {
            let d = std::env::temp_dir().join(format!("samx-samples-fuzz-{}", std::process::id()));
            std::fs::create_dir_all(&d).ok().map(|_| d)
        })
        .as_ref()
    }

    fn within_gzip_limit(bytes: &[u8]) -> bool {
        if !bytes.starts_with(&[0x1f, 0x8b]) {
            return true;
        }
        let mut out = Vec::new();
        let _ = flate2::read::MultiGzDecoder::new(bytes)
            .take((MAX_INPUT as u64) + 1)
            .read_to_end(&mut out);
        out.len() <= MAX_INPUT
    }

    /// Fuzz `samx samples`: two option bytes, then `aln`, optional `idx`, and optional `fasta`
    /// bytes separated by `0xfe`. Covers header validation (`hdrcheck`), `@RG` sample tag scanning,
    /// index probing (BAI/CSI/CRAI), and FASTA reference matching without panics or OOM.
    pub fn fuzz_input(data: &[u8]) {
        let Some((&[o0, o1], rest)) = data.split_first_chunk::<2>() else {
            return;
        };
        let mut parts = rest.splitn(3, |&b| b == 0xfe);
        let aln_bytes = parts.next().unwrap_or(&[]);
        let idx_bytes = parts.next().unwrap_or(&[]);
        let fa_bytes = parts.next().unwrap_or(&[]);
        if aln_bytes.len() > MAX_INPUT
            || idx_bytes.len() > MAX_INPUT
            || fa_bytes.len() > MAX_INPUT
            || !within_gzip_limit(aln_bytes)
            || !within_gzip_limit(idx_bytes)
            || !within_gzip_limit(fa_bytes)
        {
            return;
        }

        // Exercise header and format validation directly on raw input bytes.
        let _ = hdrcheck::readable_format(aln_bytes);
        let _ = hdrcheck::valid(aln_bytes, o1 & 4 != 0);

        let Some(dir) = scratch() else {
            return;
        };
        for name in [
            "in.sam",
            "in.bam",
            "in.cram",
            "in.sam.bai",
            "in.sam.csi",
            "in.bam.bai",
            "in.bam.csi",
            "in.cram.crai",
            "custom.idx",
            "ref.fa",
            "ref.fa.fai",
            "ref.fa.gzi",
            "refs.txt",
        ] {
            let _ = std::fs::remove_file(dir.join(name));
        }

        let (in_path, is_cram) = match o0 & 3 {
            0 => (dir.join("in.sam"), false),
            1 => {
                let Ok(z) = samx_core::index::bgzf_compress(aln_bytes) else {
                    return;
                };
                let p = dir.join("in.bam");
                if std::fs::write(&p, z).is_err() {
                    return;
                }
                (p, false)
            }
            2 => (dir.join("in.bam"), false),
            _ => (dir.join("in.cram"), true),
        };
        if (o0 & 3) != 1 && std::fs::write(&in_path, aln_bytes).is_err() {
            return;
        }

        let mut custom_idx: Option<String> = None;
        if o0 & 4 != 0 && !idx_bytes.is_empty() {
            let (idx_path, bytes) = if o1 & 8 != 0 {
                let p = dir.join("custom.idx");
                custom_idx = Some(p.to_string_lossy().into_owned());
                let b = if is_cram && o1 & 1 != 0 {
                    let mut enc =
                        flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
                    if enc.write_all(idx_bytes).is_err() {
                        return;
                    }
                    match enc.finish() {
                        Ok(z) => z,
                        Err(_) => return,
                    }
                } else {
                    idx_bytes.to_vec()
                };
                (p, b)
            } else if is_cram {
                let b = if o1 & 1 != 0 {
                    let mut enc =
                        flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
                    if enc.write_all(idx_bytes).is_err() {
                        return;
                    }
                    match enc.finish() {
                        Ok(z) => z,
                        Err(_) => return,
                    }
                } else {
                    idx_bytes.to_vec()
                };
                (dir.join("in.cram.crai"), b)
            } else if o0 & 8 != 0 {
                let b = if o1 & 1 != 0 {
                    match samx_core::index::bgzf_compress(idx_bytes) {
                        Ok(z) => z,
                        Err(_) => return,
                    }
                } else {
                    idx_bytes.to_vec()
                };
                let name = if (o0 & 3) == 0 {
                    "in.sam.csi"
                } else {
                    "in.bam.csi"
                };
                (dir.join(name), b)
            } else {
                let name = if (o0 & 3) == 0 {
                    "in.sam.bai"
                } else {
                    "in.bam.bai"
                };
                (dir.join(name), idx_bytes.to_vec())
            };
            if std::fs::write(&idx_path, &bytes).is_err() {
                return;
            }
        }

        let mut p = Params {
            out: Box::new(io::sink()),
            tag: if o0 & 64 != 0 { *b"LB" } else { *b"SM" },
            refs: Vec::new(),
            test_index: o0 & 4 != 0,
        };

        if o0 & 16 != 0 {
            let fa_path = dir.join("ref.fa");
            let fa_data = if o0 & 32 != 0 && !fa_bytes.is_empty() {
                fa_bytes
            } else {
                b">chr1\nACGT\n"
            };
            if std::fs::write(&fa_path, fa_data).is_ok() {
                let fa_str = fa_path.to_string_lossy();
                if o1 & 2 != 0 {
                    let fofn = dir.join("refs.txt");
                    if std::fs::write(&fofn, format!("{fa_str}\n")).is_ok() {
                        let _ = load_dictionaries(&mut p, &fofn.to_string_lossy());
                    }
                } else {
                    let _ = load_dictionary(&mut p, &fa_str);
                }
            }
        }

        let in_str = in_path.to_string_lossy();
        let _ = print_samples(&mut p, &in_str, custom_idx.as_deref());
    }
}
