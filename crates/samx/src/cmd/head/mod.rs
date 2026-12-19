//! `samx head`: a port of samtools 1.25 `main_head` (`sam_view.c`).
//!
//! Prints the header (`sam_hdr_str`: the SAM text as htslib keeps it, the sanitised BAM text, or
//! CRAM text rebuilt from its parsed lines) or its first `-h` lines, then the first `-n` records
//! as SAM. The input is opened the way `hts_open` does (see [`crate::cmd::quickcheck`]); BGZF
//! BAM and CRAM records come through samx-core's fast readers.

mod samrec;

use std::io::{self, BufReader, BufWriter, IsTerminal, Write};

use anyhow::Result;
use samx_core::filter::RecordFilter;
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, ReaderOptions};

use crate::cmd::htsopts::{Ev, Global, code, getopt};
use crate::cmd::quickcheck::detect::{Compression, Exact, Format};
use crate::cmd::quickcheck::stream::{Bgzf, Src};
use crate::cmd::quickcheck::{self, Opened, TextIn, samhdr};

const USAGE: &str = "\
Usage: samtools head [OPTION]... [FILE]
Options:
  -h, --headers INT   Display INT header lines [all]
  -n, --records INT   Display INT alignment record lines [none]
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -T, --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
";

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 'T', '@')` plus `--headers` and `--records`.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, 'T' as u32),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("headers", true, 'h' as u32),
    ("records", true, 'n' as u32),
];

/// C `strtoull(s, NULL, 0)`: leading space, a sign (a negative value wraps), `0x` hex or `0`
/// octal, digits up to the first non-digit; `ULLONG_MAX` on overflow, 0 with no digits.
pub fn strtoull(s: &str) -> u64 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut base = 10u64;
    if i < b.len() && b[i] == b'0' {
        if b.get(i + 1).is_some_and(|&c| c == b'x' || c == b'X')
            && b.get(i + 2).is_some_and(u8::is_ascii_hexdigit)
        {
            base = 16;
            i += 2;
        } else {
            base = 8;
        }
    }
    let mut v: u64 = 0;
    let mut overflow = false;
    while i < b.len() {
        let d = match b[i] {
            c @ b'0'..=b'9' => u64::from(c - b'0'),
            c @ b'a'..=b'f' => u64::from(c - b'a') + 10,
            c @ b'A'..=b'F' => u64::from(c - b'A') + 10,
            _ => break,
        };
        if d >= base {
            break;
        }
        match v.checked_mul(base).and_then(|x| x.checked_add(d)) {
            Some(x) => v = x,
            None => overflow = true,
        }
        i += 1;
    }
    if overflow {
        u64::MAX
    } else if neg {
        v.wrapping_neg()
    } else {
        v
    }
}

/// The part of `text` `fputs` prints (up to the first NUL).
fn cstr(text: &[u8]) -> &[u8] {
    memchr::memchr(0, text).map_or(text, |p| &text[..p])
}

/// The header lines `main_head` prints: everything, or the first `n` lines.
fn header_part(text: &[u8], all: bool, n: u64) -> &[u8] {
    let text = cstr(text);
    if all {
        return text;
    }
    let mut lim = 0usize;
    let mut k = 0u64;
    while k < n {
        match memchr::memchr(b'\n', &text[lim..]) {
            Some(p) => lim += p + 1,
            None => return text,
        }
        k += 1;
    }
    &text[..lim]
}

/// `puts(line)`: the formatted record up to its first NUL, then a newline.
fn put_record(out: &mut impl Write, line: &[u8]) -> io::Result<()> {
    let body = line.strip_suffix(b"\n").unwrap_or(line);
    out.write_all(cstr(body))?;
    out.write_all(b"\n")
}

/// The header `filter=` is evaluated against (htslib's `fp->bam_header`): the header text with
/// the references records use (the references alone when samx cannot parse the text).
fn filter_header<'a>(text: &[u8], refs: impl Iterator<Item = (&'a [u8], i64)>) -> Header {
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    let seqs: noodles::sam::header::ReferenceSequences = refs
        .map(|(name, len)| {
            let len = std::num::NonZero::new(len.max(1) as usize)
                .unwrap_or(std::num::NonZero::<usize>::MIN);
            (name.to_vec().into(), Map::<ReferenceSequence>::new(len))
        })
        .collect();
    Header::from_text_and_refs(text.to_vec(), seqs.clone())
        .or_else(|_| Header::from_text_and_refs(Vec::new(), seqs))
        .or_else(|_| Header::from_text(Vec::new()))
        .expect("an empty header parses")
}

/// `--input-fmt-option filter=` against `header`, built only when there is one.
fn input_filter(o: &Opts, header: impl FnOnce() -> Header) -> Option<RecordFilter> {
    o.ga.in_opts
        .iter()
        .any(|(n, _)| n.eq_ignore_ascii_case("filter"))
        .then(|| super::htsopts::input_filter(&o.ga.in_opts, &header()))
        .flatten()
}

/// `sam_passes_filter` on a raw record: `Err` fails the read (htslib printed why).
fn keep(filter: Option<&RecordFilter>, rec: &[u8]) -> Result<bool, Failure> {
    match filter {
        None => Ok(true),
        Some(f) => f.keep_raw(rec).map_err(|_| Failure::Records),
    }
}

/// head's text reader feeds the FASTA/FASTQ parser its lines (`hts_getline`: the `\r` rules
/// follow the compression, as [`TextIn::getline_into`] does).
impl<R: io::Read> samx_core::fastq::LineRead for TextIn<R> {
    fn read_line_into(&mut self, buf: &mut Vec<u8>, _gz_lines: bool) -> io::Result<bool> {
        self.getline_into(buf)
            .map_err(|()| io::Error::other("read error"))
    }
}

struct Opts {
    all_headers: bool,
    nheaders: u64,
    nrecords: u64,
    ga: Global,
}

enum Failure {
    /// `sam_hdr_read` failed.
    Header,
    /// `sam_open` failed (already reported).
    Open,
    /// A record could not be read or formatted.
    Records,
    /// Opening failed and the message is printed.
    Opened,
    /// samtools dereferences a NULL header text (FASTA/FASTQ input) and is killed by SIGSEGV.
    Crash,
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt(args, "h:n:T:@:", LONG);
    let mut o = Opts {
        all_headers: true,
        nheaders: 0,
        nrecords: 0,
        ga: Global::default(),
    };
    for ev in parsed.events {
        let ok = match ev {
            Ev::Opt(c, Some(v)) if c == 'h' as u32 => {
                o.all_headers = false;
                o.nheaders = strtoull(&v);
                true
            }
            Ev::Opt(c, Some(v)) if c == 'n' as u32 => {
                o.nrecords = strtoull(&v);
                true
            }
            Ev::Opt(c, _) if c == '?' as u32 => false,
            Ev::Opt(c, v) => {
                let c = if c == 'T' as u32 { code::REFERENCE } else { c };
                o.ga.apply(c, v.as_deref().unwrap_or(""))
            }
            Ev::Bad(m) => {
                eprintln!("head: {m}");
                false
            }
        };
        if !ok {
            eprint!("{USAGE}");
            return Ok(1);
        }
    }
    let files = parsed.positional;
    if files.is_empty() && io::stdin().is_terminal() {
        let _ = write!(io::stdout(), "{USAGE}");
        let _ = io::stdout().flush();
        return Ok(0);
    }
    if files.len() > 1 {
        eprint!("{USAGE}");
        return Ok(1);
    }
    let fname = files.first().map_or("-", String::as_str);
    let stdout = io::stdout();
    let mut out = BufWriter::with_capacity(1 << 17, stdout.lock());
    let result = head(fname, &o, &mut out);
    out.flush()?;
    match result {
        Ok(()) => Ok(0),
        Err(Failure::Header) => {
            if fname == "-" {
                eprintln!("samtools head: failed to read the header");
            } else {
                eprintln!("samtools head: failed to read the header from \"{fname}\"");
            }
            Ok(1)
        }
        Err(Failure::Open) => Ok(1),
        Err(Failure::Records) => {
            eprintln!("samtools head: \"{fname}\" is truncated");
            Ok(1)
        }
        Err(Failure::Opened) => Ok(1),
        Err(Failure::Crash) => {
            // samtools dereferences a NULL header text and is killed by SIGSEGV: no message.
            Ok(139)
        }
    }
}

/// Below this many records `head` runs single-threaded unless `-@` is given.
const THREADS_MIN_RECORDS: u64 = 5000;

/// Open failures are reported here; header and record failures by the caller.
fn head(fname: &str, o: &Opts, out: &mut impl Write) -> Result<(), Failure> {
    let path = fname.split_once("##idx##").map_or(fname, |(p, _)| p);
    if samx_core::remote::is_url(path) {
        return match samx_core::io::open_stream(path) {
            Ok(stream) => {
                if let Some(re) = stream.remote_eof() {
                    samx_core::hts_log::set_opened_eof_remote(re);
                }
                let res = head_input(fname, Some(stream), o, out);
                samx_core::hts_log::take_opened_eof_state();
                res
            }
            Err(e) => {
                samx_core::hts_log::open_failed_io(path, &e);
                let why = samx_core::hts_log::errno_text(&e);
                eprintln!("samtools head: failed to open \"{fname}\" for reading: {why}");
                Err(Failure::Opened)
            }
        };
    }
    let opened = quickcheck::hopen(fname).and_then(|f| {
        // A directory opens; reading it fails (EISDIR) inside `hts_hopen`.
        if f.metadata().is_ok_and(|m| m.is_dir()) {
            Err(samx_core::hts_log::from_os(samx_core::hts_log::os_error(
                samx_core::hts_log::EISDIR,
            )))
        } else {
            Ok(f)
        }
    });
    match opened {
        Ok(mut file) => {
            samx_core::hts_log::set_opened_eof(samx_core::hts_log::check_eof(&mut file));
            head_input(fname, Some(file), o, out)
        }
        Err(e) => {
            let path = fname.split_once("##idx##").map_or(fname, |(p, _)| p);
            samx_core::hts_log::open_failed_io(path, &e);
            let why = samx_core::hts_log::errno_text(&e);
            if fname == "-" {
                eprintln!("samtools head: failed to open standard input for reading: {why}");
            } else {
                eprintln!("samtools head: failed to open \"{fname}\" for reading: {why}");
            }
            Err(Failure::Opened)
        }
    }
}

/// [`head`] on an opened input (`None`: it could not be opened).
fn head_input<R: io::Read + 'static>(
    fname: &str,
    input: Option<R>,
    o: &Opts,
    out: &mut impl Write,
) -> Result<(), Failure> {
    let open_failed = || {
        if fname == "-" {
            eprintln!("samtools head: failed to open standard input for reading");
        } else {
            // `print_error_errno`: htslib's errno (a missing CRAM reference is EINVAL).
            let path = fname.split_once("##idx##").map_or(fname, |(p, _)| p);
            let why = if samx_core::remote::is_url(path) {
                "Invalid argument".to_string()
            } else {
                match samx_core::io::open_file(fname) {
                    Err(e) => super::htsopts::errno_text(&e),
                    Ok(_) if std::path::Path::new(fname).is_dir() => "Is a directory".to_string(),
                    Ok(_) => "Invalid argument".to_string(),
                }
            };
            eprintln!("samtools head: failed to open \"{fname}\" for reading: {why}");
        }
        Failure::Open
    };
    // The default threads only pay for themselves on a long read: starting them (and the
    // read-ahead/inflate batches they queue, which `Drop` then waits for) costs more than
    // reading a header or a few thousand records single-threaded. `-@` is honoured as given.
    let threads = if o.ga.threads_given {
        o.ga.nthreads.max(0) as usize
    } else if o.nrecords < THREADS_MIN_RECORDS {
        0
    } else {
        samx_core::threads::default_extra()
    };
    let ropts = ReaderOptions {
        reference: o.ga.input_reference(),
        fai_list: None,
        threads,
        minimal: false,
        shared_reference: false,
    };
    let records = o.nrecords > 0;
    let Some((fmt, opened)) = input.and_then(|f| quickcheck::hts_open(fname, f, &ropts, records))
    else {
        return Err(open_failed());
    };
    // `hts_hfile`: the formats read through an hFILE.
    let has_hfile = matches!(
        fmt.exact,
        Exact::Bam
            | Exact::Bcf
            | Exact::Cram
            | Exact::Text
            | Exact::Vcf
            | Exact::Fasta
            | Exact::Fastq
            | Exact::Sam
    );
    super::htsopts::apply_block_size(&o.ga.in_opts, fname, has_hfile);
    let wr = |r: io::Result<()>| r.map_err(|_| Failure::Records);
    match opened {
        Opened::Cram { lines, records } => {
            let text = samhdr::rebuild(&lines);
            wr(out.write_all(header_part(&text, o.all_headers, o.nheaders)))?;
            let Some((header, mut reader)) = records else {
                return Ok(());
            };
            reader.set_decode_md(o.ga.decode_md());
            reader.set_ignore_md5(o.ga.ignore_md5());
            if let Some(p) = o.ga.name_prefix() {
                reader.set_raw_name_prefix(p.as_bytes());
            } else {
                reader.set_name_prefix(fname);
            }
            reader.set_filter(super::htsopts::input_filter(&o.ga.in_opts, &header));
            let names = samx_core::raw::ref_names(&header);
            let mut n = 0u64;
            let mut line = Vec::new();
            let r = reader.for_each_raw_cram(header.parsed(), |rec| {
                line.clear();
                samx_core::raw::sam::format_record(&names, rec, &mut line)?;
                put_record(out, &line)?;
                n += 1;
                Ok(n < o.nrecords)
            });
            r.map(|_| ()).map_err(|_| Failure::Records)
        }
        Opened::Other(src) => match fmt.exact {
            Exact::Bam => bam(src, &fmt, &ropts, o, out),
            Exact::Sam => sam(src, &fmt, o, out),
            Exact::Fasta | Exact::Fastq => {
                // `hts_open_format` applies the `fastq_*` options (`filter=` does not apply).
                let mut fq_opts = samx_core::fastq::Opts::default();
                let applied =
                    fq_opts.apply_all(o.ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())));
                if let Err(m) = applied {
                    eprintln!("{m}");
                    return Err(fastq_open_failed(fname));
                }
                if o.all_headers || o.nheaders > 0 {
                    return Err(Failure::Crash);
                }
                let text = TextIn::new(&fmt, src).map_err(|_| Failure::Records)?;
                if o.nrecords == 0 {
                    return Ok(());
                }
                let kind = if fmt.exact == Exact::Fasta {
                    samx_core::fastq::Kind::Fasta
                } else {
                    samx_core::fastq::Kind::Fastq
                };
                let mut rd = samx_core::fastq::Reader::new(text, kind, false);
                *rd.opts_mut() = fq_opts;
                let mut rec = Vec::new();
                let mut line = Vec::new();
                for _ in 0..o.nrecords {
                    match rd.read(&mut rec) {
                        Ok(true) => {}
                        Ok(false) => break,
                        Err(e) => {
                            // htslib's log line, when it prints one.
                            let parse = e
                                .get_ref()
                                .and_then(|x| x.downcast_ref::<samx_core::fastq::ParseError>());
                            if let Some(samx_core::fastq::ParseError(Some(m))) = parse {
                                eprintln!("{m}");
                            }
                            return Err(Failure::Records);
                        }
                    }
                    line.clear();
                    wr(samx_core::raw::sam::format_record::<&[u8]>(
                        &[],
                        &rec,
                        &mut line,
                    ))?;
                    wr(put_record(out, &line))?;
                }
                Ok(())
            }
            // `sam_hdr_read` only reads SAM, BAM, CRAM, FASTA and FASTQ.
            _ => Err(Failure::Header),
        },
    }
}

fn bam<R: io::Read + 'static>(
    src: Src<R>,
    fmt: &Format,
    ropts: &ReaderOptions,
    o: &Opts,
    out: &mut impl Write,
) -> Result<(), Failure> {
    let wr = |r: io::Result<()>| r.map_err(|_| Failure::Records);
    let mut line = Vec::new();
    let mut rec = Vec::new();
    let eof = samx_core::hts_log::take_opened_eof();
    if fmt.compression == Compression::Bgzf {
        // samx-core's BGZF reader (libdeflate, optional inflate threads).
        let input: Box<dyn io::BufRead> = Box::new(BufReader::new(src.into_rest()));
        let mut reader = AlignmentReader::from_reader(input, ropts).map_err(|_| Failure::Header)?;
        let Some(bg) = reader.bam_stream() else {
            return Err(Failure::Header);
        };
        if eof == Some(false) {
            samx_core::hts_log::bam_hdr_read_eof_warning();
        }
        let last: std::cell::RefCell<Option<io::Error>> = std::cell::RefCell::new(None);
        let calls = std::cell::Cell::new(0u32);
        let h = samhdr::bam_hdr_read(&mut |b| {
            calls.set(calls.get() + 1);
            bg.read(b).map_err(|e| {
                *last.borrow_mut() = Some(e);
            })
        });
        let Some(h) = h else {
            let magic = calls.get() <= 1;
            match last.borrow().as_ref() {
                Some(e) => {
                    samx_core::hts_log::error_lines(&e.to_string());
                    samx_core::hts_log::error(
                        "bam_hdr_read",
                        if magic {
                            "Invalid BAM binary header"
                        } else {
                            "Error reading BGZF stream"
                        },
                    );
                }
                None if magic => {
                    samx_core::hts_log::error("bam_hdr_read", "Invalid BAM binary header");
                }
                None => samx_core::hts_log::error("bam_hdr_read", "Truncated BAM header"),
            }
            return Err(Failure::Header);
        };
        let text = samhdr::sanitise(&h.text).map_err(|_| Failure::Header)?;
        wr(out.write_all(header_part(&text, o.all_headers, o.nheaders)))?;
        let names: Vec<&[u8]> = h.refs.iter().map(|(n, _)| n.as_slice()).collect();
        let n_targets = names.len() as i32;
        let filter = input_filter(o, || bam_filter_header(&text, &h));
        let mut n = 0u64;
        while n < o.nrecords {
            match samx_core::raw::next_record(bg, n_targets, &mut rec) {
                Ok(true) => {}
                Ok(false) => break,
                Err(e) => {
                    let m = e.to_string();
                    if m.starts_with("[E::bgzf") {
                        samx_core::hts_log::error_lines(&m);
                    }
                    return Err(Failure::Records);
                }
            }
            if !keep(filter.as_ref(), &rec)? {
                continue;
            }
            n += 1;
            line.clear();
            wr(samx_core::raw::sam::format_record(&names, &rec, &mut line))?;
            wr(put_record(out, &line))?;
        }
        return Ok(());
    }
    // Uncompressed or plain-gzip BAM.
    let mut bg = Bgzf::new(src).map_err(|_| Failure::Header)?;
    if eof == Some(false) {
        samx_core::hts_log::bam_hdr_read_eof_warning();
    }
    let h = samhdr::bam_hdr_read(&mut |b| bg.read(b)).ok_or(Failure::Header)?;
    let text = samhdr::sanitise(&h.text).map_err(|_| Failure::Header)?;
    wr(out.write_all(header_part(&text, o.all_headers, o.nheaders)))?;
    let names: Vec<&[u8]> = h.refs.iter().map(|(n, _)| n.as_slice()).collect();
    let n_targets = names.len() as i32;
    let filter = input_filter(o, || bam_filter_header(&text, &h));
    let mut n = 0u64;
    while n < o.nrecords {
        if !next_bam_record(&mut bg, n_targets, &mut rec)? {
            break;
        }
        if !keep(filter.as_ref(), &rec)? {
            continue;
        }
        n += 1;
        line.clear();
        wr(samx_core::raw::sam::format_record(&names, &rec, &mut line))?;
        wr(put_record(out, &line))?;
    }
    Ok(())
}

/// `hts_open_format` failing on a `fastq_*` option (the message printed): the `ENOENT` left
/// from before.
fn fastq_open_failed(fname: &str) -> Failure {
    let path = fname.split_once("##idx##").map_or(fname, |(p, _)| p);
    samx_core::hts_log::open_failed(path, samx_core::hts_log::ENOENT, false);
    let what = if fname == "-" {
        "standard input".to_string()
    } else {
        format!("\"{fname}\"")
    };
    eprintln!("samtools head: failed to open {what} for reading: No such file or directory");
    Failure::Open
}

/// [`filter_header`] of a BAM file's header (`text` sanitised).
fn bam_filter_header(text: &[u8], h: &samhdr::BamHeader) -> Header {
    filter_header(
        text,
        h.refs.iter().map(|(n, l)| (n.as_slice(), i64::from(*l))),
    )
}

/// `bam_read1` + `sam_read1_bam` over [`Bgzf`]: `Ok(false)` at a clean EOF.
fn next_bam_record<R: io::Read>(
    bg: &mut Bgzf<R>,
    n_targets: i32,
    rec: &mut Vec<u8>,
) -> Result<bool, Failure> {
    let mut b4 = [0u8; 4];
    match bg.read(&mut b4) {
        Ok(0) => return Ok(false),
        Ok(4) => {}
        _ => return Err(Failure::Records),
    }
    let len = i32::from_le_bytes(b4);
    if len < 32 {
        return Err(Failure::Records);
    }
    let want = len as usize;
    rec.clear();
    while rec.len() < want {
        let have = rec.len();
        let step = (want - have).min(1 << 20);
        rec.resize(have + step, 0);
        if bg.read(&mut rec[have..]) != Ok(step) {
            return Err(Failure::Records);
        }
    }
    samx_core::sort::record::from_bam_block(rec, n_targets).map_err(|_| Failure::Records)?;
    Ok(true)
}

fn sam<R: io::Read>(
    src: Src<R>,
    fmt: &Format,
    o: &Opts,
    out: &mut impl Write,
) -> Result<(), Failure> {
    let mut text = TextIn::new(fmt, src).map_err(|_| Failure::Header)?;
    let (mut h, mut pending) =
        quickcheck::read_sam_header(fmt, &mut text).map_err(|_| Failure::Header)?;
    // htslib's `fp->lineno`: the header lines read so far (each kept with its `\n`).
    let mut lineno = memchr::memchr_iter(b'\n', &h.text).count() as u64;
    if !h.has_sq()
        && let Some(fn_aux) = o.ga.input_reference()
    {
        h.add_fai(&fn_aux.to_string_lossy())
            .map_err(|_| Failure::Header)?;
    }
    let (hdr_text, refs, names) = h.finish_with_names().map_err(|_| Failure::Header)?;
    let wr = |r: io::Result<()>| r.map_err(|_| Failure::Records);
    wr(out.write_all(header_part(&hdr_text, o.all_headers, o.nheaders)))?;
    if o.nrecords == 0 {
        return Ok(());
    }
    let filter = input_filter(o, || {
        filter_header(&hdr_text, refs.iter().map(|(n, l)| (n.as_slice(), *l)))
    });
    let mut parser = samrec::Parser::new(&refs, names);
    let mut line = Vec::new();
    let mut l = Vec::new();
    let mut n = 0u64;
    while n < o.nrecords {
        // The first line of a headerless file is read with the header, and fails to parse
        // without `sam_read1_sam`'s warning.
        let first = pending.is_some();
        match pending.take() {
            Some(p) => l = p,
            None => match text.getline_into(&mut l) {
                Ok(true) => {}
                Ok(false) => break,
                Err(()) => return Err(Failure::Records),
            },
        }
        lineno += 1;
        if let Some(f) = &filter {
            // `sam_read1`: the line is parsed, then filtered.
            match parser.passes(&l, f) {
                Ok(true) => {}
                Ok(false) => continue,
                Err(e) => {
                    if matches!(e, samrec::FormatError::Parse) && !first {
                        noodles::sam::samx_log::log(
                            format!("[W::sam_read1_sam] Parse error at line {lineno}").as_bytes(),
                        );
                    }
                    return Err(Failure::Records);
                }
            }
        }
        n += 1;
        if filter.is_some() {
            line.clear();
            wr(parser
                .format_passed(&l, &mut line)
                .map_err(|_| io::Error::other("format")))?;
            wr(put_record(out, &line))?;
            continue;
        }
        // Most lines print as they are (and have no NUL for `puts` to stop at).
        if parser.verbatim(&l) {
            wr(out.write_all(&l))?;
            wr(out.write_all(b"\n"))?;
            continue;
        }
        line.clear();
        if let Err(e) = parser.format(&l, &mut line) {
            if matches!(e, samrec::FormatError::Parse) && !first {
                noodles::sam::samx_log::log(
                    format!("[W::sam_read1_sam] Parse error at line {lineno}").as_bytes(),
                );
            }
            return Err(Failure::Records);
        }
        wr(put_record(out, &line))?;
    }
    Ok(())
}

/// Fuzzing entry points (see `fuzz/fuzz_targets/head_input.rs`).
pub mod fuzzing {
    use std::io::Cursor;

    use super::{Global, Opts, head_input};

    /// head on in-memory file bytes: the first byte picks the name (its extension steers format
    /// detection), the next two the header and record counts (0xff: all headers); the rest is
    /// the file. Must never panic. The body's lines also go through the SAM record fast path,
    /// which must agree with the parsing path.
    pub fn fuzz_head(data: &[u8]) {
        const NAMES: [&str; 4] = ["x", "x.bam", "x.sam.gz", "x.cram"];
        let [sel, h, n, body @ ..] = data else {
            return;
        };
        let ga = Global {
            threads_given: true,
            ..Global::default()
        };
        let o = Opts {
            all_headers: *h == 0xff,
            nheaders: u64::from(*h),
            nrecords: u64::from(*n),
            ga,
        };
        let name = NAMES[usize::from(*sel) % NAMES.len()];
        let mut out = Vec::new();
        let _ = head_input(name, Some(Cursor::new(body.to_vec())), &o, &mut out);
        super::samrec::fuzz_verbatim(body);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn strtoull_like_glibc() {
        assert_eq!(strtoull("10"), 10);
        assert_eq!(strtoull(" 1"), 1);
        assert_eq!(strtoull("0x2"), 2);
        assert_eq!(strtoull("0X1f"), 31);
        assert_eq!(strtoull("010"), 8);
        assert_eq!(strtoull("08"), 0);
        assert_eq!(strtoull("0x"), 0);
        assert_eq!(strtoull("0xg"), 0);
        assert_eq!(strtoull("-1"), u64::MAX);
        assert_eq!(strtoull("-2"), u64::MAX - 1);
        assert_eq!(strtoull("99999999999999999999999"), u64::MAX);
        assert_eq!(strtoull("-99999999999999999999999"), u64::MAX);
        assert_eq!(strtoull("abc"), 0);
        assert_eq!(strtoull("1x"), 1);
        assert_eq!(strtoull("+3"), 3);
        assert_eq!(strtoull(""), 0);
    }

    #[test]
    fn header_lines() {
        let t = b"@HD\tVN:1.6\n@SQ\tSN:a\tLN:1\n";
        assert_eq!(header_part(t, true, 0), &t[..]);
        assert_eq!(header_part(t, false, 0), b"");
        assert_eq!(header_part(t, false, 1), b"@HD\tVN:1.6\n");
        assert_eq!(header_part(t, false, 5), &t[..]);
        assert_eq!(header_part(b"@HD\0x\n", true, 0), b"@HD");
        assert_eq!(header_part(b"@CO\tx", false, 1), b"@CO\tx");
    }

    #[test]
    fn puts_stops_at_nul() {
        let mut o = Vec::new();
        put_record(&mut o, b"a\tb\0c\n").unwrap();
        assert_eq!(o, b"a\tb\n");
    }
}
