//! `samx cat`: a port of samtools 1.25 `cat` (`bam_cat.c`).
//!
//! BAM inputs are concatenated by copying their BGZF blocks raw: the output gets a new header
//! (the first input's, or `-h FILE`'s, plus the `@RG` lines of all inputs that it lacks, plus an
//! `@PG` line), the part of each input's header block that follows the header is recompressed,
//! and everything after that block is copied byte for byte except the EOF marker.
//!
//! CRAM inputs are concatenated by copying their containers into a CRAM written by samx-core's
//! CRAM writer (`cram_out.rs`); `-q` prints container counts from the `.crai` index (`cram.rs`).

mod bam;
mod cram;
mod cram_out;
mod detect;

use std::fs::File;
use std::io::{self, BufRead, BufReader, Cursor, Read, Write};

use anyhow::Result;
use samx_core::header::{Header, line_tag};
use samx_core::hts_log;
use samx_core::io::{AlignmentReader, ReaderOptions};

use super::htsopts::{self, Ev, Global, hd_to_top};

const USAGE: &str = "\
Usage: samtools cat [options] <in1.bam>  [... <inN.bam>]
       samtools cat [options] <in1.cram> [... <inN.cram>]

Concatenate BAM or CRAM files, first those in <bamlist.fofn>, then those
on the command line.

Options: -b FILE  list of input BAM/CRAM file names, one per line
         -h FILE  copy the header from FILE [default is 1st input file]
         -o FILE  output BAM/CRAM
         --no-PG  do not add a PG line

CRAM only options for filtering:
         -r REG   filter to region REG.
                  REG can also be #:cstart-cend for specific container numbers
         -p N/M   Specify part N of M (where N is 1 to M inclusive)
         -f       Fast mode: don't filter containers to exactly match region
         -q       Query the total number of indexed containers

Standard options:
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

const NO_PG: u32 = 1;
const OTHER: u32 = '?' as u32;

/// `SAM_OPT_GLOBAL_OPTIONS('-', '-', '-', 0, '-', '-')` plus `--no-PG`: the disabled options are
/// still in the table, as `'?'`.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, OTHER),
    ("input-fmt-option", true, OTHER),
    ("output-fmt", true, OTHER),
    ("output-fmt-option", true, htsopts::code::OUTPUT_FMT_OPTION),
    ("reference", true, OTHER),
    ("threads", true, OTHER),
    ("write-index", false, htsopts::code::WRITE_INDEX),
    ("verbosity", true, htsopts::code::VERBOSITY),
    ("no-PG", false, NO_PG),
];

fn usage_err() -> Result<u8> {
    let _ = io::stdout().flush();
    eprint!("{USAGE}");
    Ok(1)
}

fn error(msg: impl std::fmt::Display) {
    let _ = io::stdout().flush();
    eprintln!("samtools cat: {msg}");
}

/// What the command line asks for, in the order samtools handles it.
#[derive(Debug, PartialEq, Eq)]
enum Op {
    Header(String),
    Out(String),
    List(String),
    NoPg,
    Region(String),
    Part(String),
    Query,
    Fast,
    Global(u32, String),
    /// `'?'`: an unknown or disabled option.
    Usage,
}

/// `getopt_long(argc, argv, "h:o:b:r:p:qf", lopts)`: the options and the file names.
fn parse_args(args: &[String]) -> (Vec<Op>, Vec<String>) {
    let parsed = htsopts::getopt_all(args, "h:o:b:r:p:qf", LONG);
    let ops = parsed
        .events
        .into_iter()
        .map(|ev| match ev {
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("cat: {m}");
                Op::Usage
            }
            Ev::Opt(c, a) => {
                let a = a.unwrap_or_default();
                match c {
                    NO_PG => Op::NoPg,
                    OTHER => Op::Usage,
                    c if c == htsopts::code::OUTPUT_FMT_OPTION
                        || c == htsopts::code::WRITE_INDEX
                        || c == htsopts::code::VERBOSITY =>
                    {
                        Op::Global(c, a)
                    }
                    _ => match char::from_u32(c).unwrap_or('\0') {
                        'h' => Op::Header(a),
                        'o' => Op::Out(a),
                        'b' => Op::List(a),
                        'r' => Op::Region(a),
                        'p' => Op::Part(a),
                        'q' => Op::Query,
                        'f' => Op::Fast,
                        _ => Op::Usage,
                    },
                }
            }
        })
        .collect();
    (ops, parsed.positional)
}

/// `hts_readlines`: the lines of a (plain or gzip) text file, or the comma separated list after a
/// leading `:` when no such file can be opened. Empty lines are skipped.
fn read_lines(name: &str) -> Option<Vec<String>> {
    if let Ok(raw) = samx_core::io::read_bytes(name, 256 << 20) {
        return parse_lines(&raw);
    }
    name.strip_prefix(':')
        .map(|l| l.split(',').map(str::to_string).collect())
}

fn parse_lines(raw: &[u8]) -> Option<Vec<String>> {
    let data = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        flate2::read::MultiGzDecoder::new(raw)
            .read_to_end(&mut out)
            .ok()?;
        out
    } else {
        raw.to_vec()
    };
    Some(
        data.split(|&b| b == b'\n')
            .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
            .filter(|l| !l.is_empty())
            .map(|l| String::from_utf8_lossy(l).into_owned())
            .collect(),
    )
}

/// What an input turned out to be.
enum Kind {
    Bam(bam::Scanned),
    /// A BGZF stream that starts like a BAM but whose header cannot be read.
    BamDamaged(bam::ScanError),
    Cram,
    Other,
}

/// An opened input with its first bytes inspected.
struct Source {
    kind: Kind,
    /// `bgzf_check_EOF` of the file (`Some(false)`: no EOF block).
    eof: Option<bool>,
    /// The stream positioned after what [`bam::scan_header`] consumed (stdin only: it cannot
    /// be reopened).
    stdin: Option<BufReader<Box<dyn Read>>>,
}

fn open_source(path: &str) -> io::Result<Source> {
    let is_stdin = path == "-";
    let is_remote = samx_core::remote::is_url(path);
    let (inner, eof): (Box<dyn Read>, Option<bool>) = if is_stdin {
        (Box::new(io::stdin()), hts_log::check_eof_path(path))
    } else if is_remote {
        (Box::new(samx_core::io::open_stream(path)?), None)
    } else {
        let mut f = samx_core::io::open_file(path)?;
        let eof = hts_log::check_eof(&mut f);
        (Box::new(f), eof)
    };
    let mut r = BufReader::with_capacity(1 << 16, inner);
    let head = r.fill_buf()?;
    let kind = if head.starts_with(b"CRAM") {
        Kind::Cram
    } else if head.starts_with(&[0x1f, 0x8b]) {
        match bam::scan_header(&mut r) {
            Ok(s) => Kind::Bam(s),
            Err(bam::ScanError::NotBam) => Kind::Other,
            Err(e) => Kind::BamDamaged(e),
        }
    } else {
        Kind::Other
    };
    // Keep the opened stream for stdin (cannot reopen) and remote BAM (avoid a second fetch);
    // remote CRAM is reopened as a seekable ByteStream by `cram_out::CramIn`.
    let keep = is_stdin || (is_remote && matches!(kind, Kind::Bam(_)));
    Ok(Source {
        kind,
        eof,
        stdin: keep.then_some(r),
    })
}

enum HeaderError {
    /// `sam_open` failed.
    Open,
    /// `sam_hdr_read` failed.
    Read,
}

/// `sam_open(f, "r")` + `sam_hdr_read` for `-h FILE`: any alignment file, and what htslib takes
/// for SAM text; other text fails, FASTA/FASTQ gives an empty header.
fn load_header_file(f: &str) -> Result<Header, HeaderError> {
    use detect::Text;
    let opts = ReaderOptions::default();
    if f != "-" {
        let mut head = Vec::new();
        samx_core::io::open_stream(f)
            .and_then(|file| file.take(1 << 16).read_to_end(&mut head))
            .map_err(|e| {
                hts_log::open_failed_io(f, &e);
                HeaderError::Open
            })?;
        let text = if head.starts_with(b"CRAM") {
            None
        } else if head.starts_with(&[0x1f, 0x8b]) {
            let mut inner = Vec::new();
            let _ = flate2::read::MultiGzDecoder::new(&head[..])
                .take(1024)
                .read_to_end(&mut inner);
            (!inner.starts_with(b"BAM\x01")).then_some(inner)
        } else {
            Some(head)
        };
        if let Some(text) = text {
            match detect::classify(&text) {
                Text::Sam => {}
                Text::FastaQ => {
                    return Header::from_text(Vec::new()).map_err(|_| HeaderError::Read);
                }
                Text::Empty | Text::Other => return Err(HeaderError::Read),
            }
        }
    }
    let mut r = AlignmentReader::open(f, &opts).map_err(|_| HeaderError::Open)?;
    r.read_header().map_err(|_| HeaderError::Read)
}

/// A header from decompressed-BGZF bytes exactly as `sam_hdr_read` makes it.
fn header_of(raw: Vec<u8>) -> io::Result<Header> {
    AlignmentReader::from_reader(Box::new(Cursor::new(raw)), &ReaderOptions::default())?
        .read_header()
}

/// `(ID, line)` of every `@RG` line, or `None` when one has no ID.
fn rg_lines(h: &Header) -> Option<Vec<(Vec<u8>, Vec<u8>)>> {
    let mut out = Vec::new();
    for line in h.text().split(|&b| b == b'\n') {
        if line.starts_with(b"@RG\t") {
            out.push((line_tag(line, b"ID")?.to_vec(), line.to_vec()));
        }
    }
    Some(out)
}

/// The `@RG` merge of `cat_check_merge_hdr`: lines of `old` whose ID `new` lacks are added.
fn merge_rg(new: &mut Header, old: &Header) -> Result<(), String> {
    let old_rg = rg_lines(old).ok_or("failed to read @RG line")?;
    let mut have: Vec<Vec<u8>> = rg_lines(new)
        .ok_or("failed to read @RG line")?
        .into_iter()
        .map(|(id, _)| id)
        .collect();
    for (id, line) in old_rg {
        if !have.contains(&id) {
            // `sam_hdr_add_lines` appends the line at the end of the header.
            let mut text = new.text().to_vec();
            if !text.is_empty() && !text.ends_with(b"\n") {
                text.push(b'\n');
            }
            text.extend_from_slice(&line);
            text.push(b'\n');
            new.set_text(text).map_err(|e| e.to_string())?;
            have.push(id);
        }
    }
    Ok(())
}

/// The output as `bam_cat` writes it to `out`: header, then each input's remains. Errors are the
/// messages samtools prints; what was written stays written (and the EOF marker follows).
fn write_all(
    out: &mut File,
    header: &[u8],
    inputs: &mut [(String, Prepared)],
) -> Result<(), String> {
    let werr = |_: io::Error| "Error writing to output".to_string();
    out.write_all(&bam::compress_segment(header).map_err(werr)?)
        .map_err(werr)?;
    let mut buf = Vec::new();
    // `ebuf` of `bam_cat` is not reset between files (or initialised for the first one).
    let mut ebuf = [0u8; bam::EOF_SIZE];
    for (name, p) in inputs.iter_mut() {
        if !p.leftover.is_empty() {
            out.write_all(&bam::compress_segment(&p.leftover).map_err(werr)?)
                .map_err(werr)?;
        }
        let copied = match p.stdin.as_mut() {
            Some(s) => bam::copy_raw(s, out, &mut buf, &mut ebuf),
            None => {
                let mut file = samx_core::io::open_file(&*name).map_err(|e| {
                    format!("fail to open file '{name}': {}", hts_log::errno_text(&e))
                })?;
                bam::copy_file(out, &mut file, p.offset, &mut buf, &mut ebuf)
            }
        };
        match copied {
            Ok(()) => {}
            Err(bam::CopyError::Truncated) => {
                return Err(format!("[bam_cat] ERROR: truncated file?: '{name}'."));
            }
            Err(bam::CopyError::Read(e)) => return Err(format!("error reading '{name}': {e}")),
            Err(bam::CopyError::Write(e)) => return Err(werr(e)),
        }
        if !bam::tail_is_eof(&ebuf) {
            eprintln!(
                "[bam_cat] WARNING: Unexpected block structure in file '{name}'. Possible output corruption."
            );
            out.write_all(&ebuf).map_err(werr)?;
        }
    }
    Ok(())
}

/// Everything kept from a BAM input between the header check and the copy.
struct Prepared {
    offset: u64,
    leftover: Vec<u8>,
    stdin: Option<BufReader<Box<dyn Read>>>,
}

pub fn run(args: &[String]) -> Result<u8> {
    let (ops, positional) = parse_args(args);
    let mut ret: u8 = 0;
    let mut usage = false;
    let mut header_arg: Option<Header> = None;
    let mut outfn: Option<String> = None;
    let mut infns: Vec<String> = Vec::new();
    let (mut no_pg, mut query, mut fast) = (false, false, false);
    let mut reg: Option<String> = None;
    let mut part: Option<String> = None;
    let mut global = Global::default();
    for op in ops {
        match op {
            Op::Header(f) => match load_header_file(&f) {
                Ok(h) => header_arg = Some(h),
                Err(HeaderError::Open) => {
                    eprintln!("[main_cat] ERROR: fail to read the header from '{f}'.");
                    return Ok(1);
                }
                Err(HeaderError::Read) => {
                    eprintln!("[main_cat] ERROR: failed to read the header from '{f}'.");
                    return Ok(1);
                }
            },
            Op::Out(f) => outfn = Some(f),
            Op::List(f) => match read_lines(&f) {
                Some(l) => infns.extend(l),
                None => {
                    error(format!("Invalid file list \"{f}\""));
                    ret = 1;
                }
            },
            Op::NoPg => no_pg = true,
            Op::Region(r) => reg = Some(r),
            // Only `cram_cat` uses these.
            Op::Part(p) => part = Some(p),
            Op::Fast => fast = true,
            Op::Query => query = true,
            Op::Global(c, a) => {
                if !global.apply(c, &a) {
                    usage = true;
                }
            }
            Op::Usage => usage = true,
        }
    }
    infns.extend(positional);
    if infns.is_empty() || usage {
        return usage_err();
    }

    let pg = (!no_pg).then(samx_core::pg::command_line);
    // `hts_open` drops an `##idx##` suffix (bam_cat's `bgzf_open` later does not).
    let first = match open_source(infns[0].split_once("##idx##").map_or(&infns[0], |(f, _)| f)) {
        Ok(s) => s,
        Err(e) => {
            hts_log::open_failed_io(
                infns[0].split_once("##idx##").map_or(&infns[0], |(f, _)| f),
                &e,
            );
            error(format!(
                "failed to open file '{}': {}",
                infns[0],
                hts_log::errno_text(&e)
            ));
            return Ok(1);
        }
    };
    match first.kind {
        Kind::Cram => {
            let r = if query {
                cram::query_ncont(&infns, reg.as_deref())
            } else {
                let opts = cram_out::Options {
                    header: header_arg,
                    out: outfn.unwrap_or_else(|| "-".to_string()),
                    pg,
                    reg,
                    part,
                    fast,
                    out_opts: global.out_opts,
                };
                cram_out::run(&infns, opts, first.stdin)
            };
            Ok(if r == 0 { ret } else { r })
        }
        Kind::Other => {
            eprintln!("[main_cat] ERROR: input is not BAM or CRAM");
            Ok(1)
        }
        Kind::Bam(_) | Kind::BamDamaged(_) => {
            let r = cat_bam(first, &infns, header_arg, outfn, pg);
            Ok(if r == 0 { ret } else { r })
        }
    }
}

fn cat_bam(
    first: Source,
    infns: &[String],
    header_arg: Option<Header>,
    outfn: Option<String>,
    pg: Option<String>,
) -> u8 {
    // `cat_check_merge_hdr`: open every input, check its format and read its header.
    let mut headers: Vec<Header> = Vec::new();
    let mut prepared: Vec<(String, Prepared)> = Vec::new();
    let mut first = Some(first);
    let mut raw_header: Vec<u8> = Vec::new();
    for (i, name) in infns.iter().enumerate() {
        let src = match first.take().map_or_else(|| open_source(name), Ok) {
            Ok(s) => s,
            Err(e) => {
                hts_log::open_failed_io(name.split_once("##idx##").map_or(name, |(f, _)| f), &e);
                error(format!(
                    "fail to open file '{name}': {}",
                    hts_log::errno_text(&e)
                ));
                return 1;
            }
        };
        let scan = match src.kind {
            Kind::Bam(s) => {
                // `sam_hdr_read` -> `bam_hdr_read` checks the EOF block.
                if src.eof == Some(false) {
                    hts_log::bam_hdr_read_eof_warning();
                }
                s
            }
            Kind::BamDamaged(e) => {
                eprintln!(
                    "[cat_check_merge_hdr] ERROR: header reading for file '{name}' filed: {e}."
                );
                return 1;
            }
            Kind::Cram | Kind::Other => {
                error(format!("File {name} is of different format!"));
                return 1;
            }
        };
        let bam::Scanned {
            raw,
            header,
            leftover,
        } = scan;
        let offset = raw.len() as u64;
        match header_of(raw) {
            Ok(h) => headers.push(h),
            Err(e) => {
                eprintln!(
                    "[cat_check_merge_hdr] ERROR: header reading for file '{name}' filed: {e}."
                );
                return 1;
            }
        }
        if i == 0 {
            raw_header = header;
        }
        prepared.push((
            name.clone(),
            Prepared {
                offset,
                leftover,
                stdin: src.stdin,
            },
        ));
    }

    // The header: `-h FILE`'s or the first input's with the other inputs' @RG lines.
    let verbatim = infns.len() == 1 && pg.is_none() && header_arg.is_none();
    let header_bytes = if verbatim {
        // Nothing is edited, so htslib writes the header text as it read it, after
        // `sam_hdr_read`'s `sam_hdr_sanitise`.
        sanitise_raw_header(raw_header)
    } else {
        let had_h = header_arg.is_some();
        let mut new_h = header_arg.unwrap_or_else(|| headers[0].clone());
        if had_h {
            // `sam_hdr_dup(h)` drops htslib's records: the copy's first lookup parses the text
            // again, logging what reading it logged.
            let targets: Vec<(Vec<u8>, i64)> = new_h
                .parsed()
                .reference_sequences()
                .iter()
                .map(|(n, r)| (n.to_vec(), usize::from(r.length()) as i64))
                .collect();
            let _ = samx_core::hrecs::Hashes::fill(
                targets.iter().map(|(n, l)| (n.as_slice(), *l)),
                new_h.text(),
            );
        }
        for old in headers.iter().skip(usize::from(!had_h)) {
            if let Err(m) = merge_rg(&mut new_h, old) {
                eprintln!("[cat_check_merge_hdr] ERROR: {m}");
                return 1;
            }
        }
        // The header is parsed here (`@HD` first), then rewritten from its records.
        if hd_to_top(&mut new_h).is_err() {
            return 1;
        }
        if let Some(cl) = &pg
            && new_h.add_pg(cl).is_err()
        {
            return 1;
        }
        new_h.to_bam_bytes()
    };

    let outname = outfn.as_deref().unwrap_or("-");
    let mut out = match open_out(outname) {
        Ok(o) => o,
        Err(e) => {
            error(format!(
                "fail to open output file '{outname}': {}",
                hts_log::errno_text(&e)
            ));
            return 1;
        }
    };
    let res = write_all(&mut out, &header_bytes, &mut prepared);
    // `bgzf_close` also on failure: the EOF marker ends whatever was written.
    let close = out.write_all(&bam::EOF_BLOCK).and_then(|()| out.flush());
    match (res, close) {
        (Ok(()), Ok(())) => 0,
        (Err(m), _) => {
            eprintln!("{m}");
            1
        }
        (Ok(()), Err(_)) => {
            eprintln!("[main_cat] Error on closing '{outname}'.");
            1
        }
    }
}

/// The output file; stdout is a duplicate of its descriptor, unbuffered (the copy loop writes
/// megabytes at a time, and `sendfile` needs the descriptor).
fn open_out(path: &str) -> io::Result<File> {
    if path == "-" {
        #[cfg(unix)]
        {
            use std::os::fd::AsFd;
            Ok(File::from(io::stdout().as_fd().try_clone_to_owned()?))
        }
        #[cfg(windows)]
        {
            use std::os::windows::io::AsHandle;
            Ok(File::from(io::stdout().as_handle().try_clone_to_owned()?))
        }
    } else {
        samx_core::io::create_file(path)
    }
}

/// Fuzz entry point (fuzz/fuzz_targets/cat_records.rs). Must never panic.
pub fn fuzz(data: &[u8]) {
    // Options and file lists.
    let args: Vec<String> = data
        .split(|&b| b == 0)
        .take(32)
        .map(|a| String::from_utf8_lossy(a).into_owned())
        .collect();
    let _ = parse_args(&args);
    let _ = parse_lines(data);

    // The BGZF/BAM header walk on the bytes as given and as the content of a BGZF stream.
    let mut wrapped = None;
    if data.len() <= 1 << 20
        && let Ok(mut w) = bam::compress_segment(data)
    {
        w.extend_from_slice(&bam::EOF_BLOCK);
        wrapped = Some(w);
    }
    for stream in std::iter::once(data.to_vec()).chain(wrapped) {
        if let Ok(s) = bam::scan_header(&mut &stream[..]) {
            if let Ok(h) = header_of(s.raw.clone()) {
                let mut a = h.clone();
                let _ = merge_rg(&mut a, &h);
                let _ = hd_to_top(&mut a);
                let _ = a.add_pg("samx cat x");
                let _ = a.to_bam_bytes();
            }
            let mut rest = &stream[s.raw.len()..];
            let (mut buf, mut ebuf) = (Vec::new(), [0u8; bam::EOF_SIZE]);
            let _ = bam::copy_raw(&mut rest, &mut io::sink(), &mut buf, &mut ebuf);
            let _ = bam::tail_is_eof(&ebuf);
        }
    }

    cram::fuzz_index(data);
    cram_out::fuzz(data);
    let _ = detect::classify(data);

    // Header text as `-h`/`@RG` merging sees it.
    if let Ok(h) = Header::from_text(data.to_vec()) {
        let mut a = h.clone();
        let _ = merge_rg(&mut a, &h);
    }
}

/// `sam_hdr_sanitise` on a decompressed BAM header (`BAM\1`, `l_text`, text, references): a
/// text whose last line has no `\n` gets one, written over the first NUL (or appended), and
/// `l_text` grows to cover it. Anything malformed is left alone (it was refused earlier).
fn sanitise_raw_header(mut raw: Vec<u8>) -> Vec<u8> {
    let Some(l_text) = raw
        .get(4..8)
        .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]) as usize)
    else {
        return raw;
    };
    if l_text == 0 || raw.len() < 8 + l_text {
        return raw;
    }
    let text = &raw[8..8 + l_text];
    let i = text.iter().position(|&b| b == 0).unwrap_or(l_text);
    let last = if i == 0 { b'\n' } else { text[i - 1] };
    if last == b'\n' {
        return raw;
    }
    // The warning came with the header read (`header_of`).
    if i < l_text {
        raw[8 + i] = b'\n';
    } else {
        raw.insert(8 + l_text, b'\n');
        let n = (l_text + 1) as u32;
        raw[4..8].copy_from_slice(&n.to_le_bytes());
    }
    raw
}

#[cfg(test)]
mod sanitise_tests {
    use super::sanitise_raw_header;

    fn hdr(text: &[u8]) -> Vec<u8> {
        let mut v = b"BAM\x01".to_vec();
        v.extend_from_slice(&(text.len() as u32).to_le_bytes());
        v.extend_from_slice(text);
        v.extend_from_slice(&0u32.to_le_bytes());
        v
    }

    #[test]
    fn adds_missing_newline() {
        let cases: [(&[u8], &[u8]); 4] = [
            (b"@HD\tVN:1.6", b"@HD\tVN:1.6\n"),
            (b"@HD\tVN:1.6\0\0", b"@HD\tVN:1.6\n\0"),
            (b"@HD\tVN:1.6\n\0", b"@HD\tVN:1.6\n\0"),
            (b"", b""),
        ];
        for (input, want) in cases {
            assert_eq!(sanitise_raw_header(hdr(input)), hdr(want));
        }
    }
}
