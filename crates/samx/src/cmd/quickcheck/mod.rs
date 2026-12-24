//! `samx quickcheck`: a port of samtools 1.25 `main_quickcheck` (`bam_quickcheck.c`).
//!
//! For each file: can htslib open it ([`detect`] is `hts_detect_format2`), is it sequence data,
//! does its header read (and name any references, unless `-u`), does it end with an EOF marker
//! (BGZF and CRAM only), and does it close cleanly (a BGZF read error while reading the header
//! makes `bgzf_close` fail). The exit status is the bitwise OR of every file's failures.

pub(crate) mod detect;
pub(crate) mod samhdr;
pub(crate) mod stream;

use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom, Write};

use anyhow::Result;
use samx_core::io::{AlignmentReader, ReaderOptions};

use crate::cmd::htsopts::{Ev, getopt_short};
use detect::{Category, Compression, Exact, Format};
use stream::{Bgzf, Src};

const QC_FAIL_OPEN: u8 = 2;
const QC_NOT_SEQUENCE: u8 = 4;
const QC_BAD_HEADER: u8 = 8;
const QC_NO_EOF_BLOCK: u8 = 16;
const QC_FAIL_CLOSE: u8 = 32;

const USAGE: &str = "\
Usage: samtools quickcheck [options] <input> [...]
Options:
  -v              verbose output (repeat for more verbosity)
  -q              suppress warning messages
  -u              unmapped input (do not require targets in header)

Notes:

1. By default quickcheck will emit a warning message if and only if a file
   fails the checks, in which case the exit status is non-zero.  Under normal
   behaviour with valid data it will be silent and has a zero exit status.
   The warning messages are purely for manual inspection and should not be\x20
   parsed by scripts.

2. In order to use this command programmatically, you should check its exit
   status.  One way to use quickcheck might be as a check that all BAM files in
   a directory are okay:

\tsamtools quickcheck *.bam && echo 'all ok' \\
\t   || echo 'fail!'

   The first level of verbosity lists only files that fail to stdout.
   To obtain a parsable list of files that have failed, use this option:

\tsamtools quickcheck -qv *.bam > bad_bams.fofn \\
\t   && echo 'all ok' \\
\t   || echo 'some files failed check, see bad_bams.fofn'
";

/// The standard input as a `File` (a duplicate of fd 0), so it can be sought when it is a
/// regular file, as htslib's `hopen("-")` can.
pub(crate) fn stdin_file() -> io::Result<File> {
    #[cfg(unix)]
    {
        use std::os::fd::AsFd;
        Ok(File::from(io::stdin().as_fd().try_clone_to_owned()?))
    }
    #[cfg(windows)]
    {
        use std::os::windows::io::AsHandle;
        Ok(File::from(io::stdin().as_handle().try_clone_to_owned()?))
    }
}

/// `hopen(fn, "r")` (the `##idx##` part of a name is dropped first, as `hts_open` does).
pub(crate) fn hopen(name: &str) -> io::Result<File> {
    let path = name.split_once("##idx##").map_or(name, |(p, _)| p);
    if path == "-" {
        stdin_file()
    } else {
        samx_core::io::open_file(path)
    }
}

/// `bgzf_check_EOF`: 1 = EOF marker present, 0 = absent, 2 = not seekable, -1 = error.
/// Restores the stream position so handles cloned via `File::try_clone` keep reading in place.
fn bgzf_check_eof<F: Read + Seek>(f: &mut F) -> i32 {
    let start = match f.stream_position() {
        Ok(pos) => pos,
        Err(e)
            if matches!(
                e.kind(),
                io::ErrorKind::NotSeekable | io::ErrorKind::Unsupported
            ) =>
        {
            return 2;
        }
        Err(_) => return -1,
    };
    let res = match f.seek(SeekFrom::End(-28)) {
        Ok(_) => {
            let mut buf = [0u8; 28];
            if stream_read_full(f, &mut buf) == Some(28) {
                i32::from(&buf == samx_eof_block())
            } else {
                -1
            }
        }
        Err(e)
            if matches!(
                e.kind(),
                io::ErrorKind::NotSeekable | io::ErrorKind::Unsupported
            ) =>
        {
            return 2;
        }
        // A file shorter than 28 bytes (EINVAL) has no EOF block.
        Err(e) if e.kind() == io::ErrorKind::InvalidInput => return 0,
        Err(_) => return -1,
    };
    if f.seek(SeekFrom::Start(start)).is_err() {
        return -1;
    }
    res
}

fn samx_eof_block() -> &'static [u8; 28] {
    b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"
}

fn stream_read_full<F: Read>(f: &mut F, buf: &mut [u8]) -> Option<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(_) => return None,
        }
    }
    Some(n)
}

/// `cram_check_EOF`: as [`bgzf_check_eof`], 3 for CRAM before 2.1 (no EOF container).
/// Restores the stream position so handles cloned via `File::try_clone` keep reading in place.
fn cram_check_eof<F: Read + Seek>(f: &mut F, major: i32, minor: i32) -> i32 {
    const T21: [u8; 30] = [
        0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
    ];
    const T3: [u8; 38] = [
        0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00,
        0x00, 0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00,
        0x01, 0x00, 0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
    ];
    let template: &[u8] = if major < 2 || (major == 2 && minor == 0) {
        return 3;
    } else if major == 2 && minor == 1 {
        &T21
    } else {
        &T3
    };
    let start = match f.stream_position() {
        Ok(pos) => pos,
        Err(e)
            if matches!(
                e.kind(),
                io::ErrorKind::NotSeekable | io::ErrorKind::Unsupported
            ) =>
        {
            return 2;
        }
        Err(_) => return -1,
    };
    let res = match f.seek(SeekFrom::End(-(template.len() as i64))) {
        Ok(_) => {
            let mut buf = vec![0u8; template.len()];
            if stream_read_full(f, &mut buf) == Some(template.len()) {
                buf[8] &= 0x0f;
                i32::from(buf == template)
            } else {
                -1
            }
        }
        Err(e)
            if matches!(
                e.kind(),
                io::ErrorKind::NotSeekable | io::ErrorKind::Unsupported
            ) =>
        {
            return 2;
        }
        Err(e) if e.kind() == io::ErrorKind::InvalidInput => return 0,
        Err(_) => return -1,
    };
    if f.seek(SeekFrom::Start(start)).is_err() {
        return -1;
    }
    res
}

/// An open input as `hts_open` leaves it: the detected format and the reader positioned at the
/// start (for CRAM, after the header `cram_dopen` read).
pub(crate) enum Opened<R> {
    Cram {
        /// The header lines as htslib holds them.
        lines: Vec<samhdr::Line>,
        /// The header as samx-core reads it and the reader positioned at the first container,
        /// when records are wanted.
        records: Option<(Box<samx_core::header::Header>, Box<AlignmentReader>)>,
    },
    Other(Src<R>),
}

/// `hts_open(fn, "r")`: `None` when htslib cannot open the file. `records`: whether CRAM
/// records will be read (else only the header is, without samx-core parsing it too).
pub(crate) fn hts_open<R: Read + 'static>(
    name: &str,
    input: R,
    ropts: &ReaderOptions,
    records: bool,
) -> Option<(Format, Opened<R>)> {
    let mut src = Src::new(input);
    let head = src.peek(2048).ok()?.to_vec();
    let path = name.split_once("##idx##").map_or(name, |(p, _)| p);
    let fmt = detect::detect(&head, path)?;
    if !fmt.openable() {
        return None;
    }
    if fmt.exact == Exact::Cram {
        // `cram_dopen` reads the file definition and the header container from the raw file.
        if !head.starts_with(b"CRAM") || head.len() < 26 || head[4] > 4 {
            return None;
        }
        let input: Box<dyn io::BufRead> = Box::new(BufReader::new(src.into_rest()));
        if !records {
            let text = cram_header_text(input).ok()?;
            let lines = samhdr::parse_lines(&text).ok()?;
            return Some((
                fmt,
                Opened::Cram {
                    lines,
                    records: None,
                },
            ));
        }
        let mut reader = AlignmentReader::from_reader(input, ropts)
            .inspect_err(|e| samx_core::hts_log::reference_open_failed(path, e))
            .ok()?;
        let header = reader.read_header().ok()?;
        let lines = samhdr::parse_lines(header.text()).ok()?;
        return Some((
            fmt,
            Opened::Cram {
                lines,
                records: Some((Box::new(header), Box::new(reader))),
            },
        ));
    }
    // Formats read through `bgzf_hopen` refuse legacy RAZF files.
    if fmt.compression == Compression::Razf {
        return None;
    }
    Some((fmt, Opened::Other(src)))
}

/// The SAM header text of a CRAM file: the file definition, then the header container's
/// header block (as samx-core reads it, without parsing the text).
fn cram_header_text(input: Box<dyn io::BufRead>) -> io::Result<Vec<u8>> {
    let mut r = noodles::cram::io::Reader::new(input);
    let mut text = Vec::new();
    let mut hr = r.header_reader();
    hr.read_magic_number()?;
    hr.read_format_version()?;
    hr.read_file_id()?;
    let mut cr = hr.container_reader()?;
    {
        let mut raw = cr.raw_sam_header_reader()?;
        raw.read_to_end(&mut text)?;
    }
    cr.discard_to_end()?;
    Ok(text)
}

/// What `sam_hdr_read` makes of a SAM header (`sam_hdr_build_from_sam_file`): the header, or
/// `Err` when htslib fails. Lines are read up to the first one not starting with `@`; that line
/// (if any) is returned too, as htslib keeps it for the first record.
pub(crate) fn read_sam_header<R: Read>(
    fmt: &Format,
    text: &mut TextIn<R>,
) -> Result<(samhdr::SamFileHeader, Option<Vec<u8>>), ()> {
    if !matches!(
        fmt.compression,
        Compression::None | Compression::Gzip | Compression::Bgzf
    ) {
        // `hts_getline`: "Unsupported compressed format".
        return Err(());
    }
    let mut h = samhdr::SamFileHeader::default();
    let mut pending = None;
    let mut next_c = Some(b'@');
    let mut line = Vec::new();
    while next_c == Some(b'@') {
        if !text.getline_into(&mut line)? {
            break;
        }
        if line.first() != Some(&b'@') {
            pending = Some(line);
            break;
        }
        h.add_line(&line)?;
        next_c = text.peek()?;
    }
    Ok((h, pending))
}

/// Text input after `hts_open`: uncompressed through the `hFILE`, or through BGZF.
pub(crate) enum TextIn<R> {
    Raw(Src<R>),
    Bgzf(Box<Bgzf<R>>),
}

impl<R: Read> TextIn<R> {
    pub(crate) fn new(fmt: &Format, src: Src<R>) -> io::Result<Self> {
        Ok(if fmt.compression == Compression::None {
            TextIn::Raw(src)
        } else {
            TextIn::Bgzf(Box::new(Bgzf::new(src)?))
        })
    }

    /// One line (`hts_getline`: `kgetline2` uncompressed, `bgzf_getline` through BGZF) into
    /// `line` (cleared first), without its `\n`: `Ok(false)` at EOF.
    pub(crate) fn getline_into(&mut self, line: &mut Vec<u8>) -> Result<bool, ()> {
        match self {
            TextIn::Raw(s) => s.getline_into(line).map_err(|_| ()),
            TextIn::Bgzf(b) => b.getline_into(line),
        }
    }

    /// `bgzf_peek` / `hpeek(…, 1)`: the next byte, `None` at EOF.
    pub(crate) fn peek(&mut self) -> Result<Option<u8>, ()> {
        match self {
            TextIn::Raw(s) => s.peek(1).map(|b| b.first().copied()).map_err(|_| ()),
            TextIn::Bgzf(b) => b.peek(),
        }
    }

    /// Whether a BGZF read failed (`bgzf_close` then fails).
    fn read_error(&self) -> bool {
        matches!(self, TextIn::Bgzf(b) if b.err)
    }
}

struct Unseekable;

impl Read for Unseekable {
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        Ok(0)
    }
}

impl Seek for Unseekable {
    fn seek(&mut self, _: SeekFrom) -> io::Result<u64> {
        Err(io::Error::from(io::ErrorKind::NotSeekable))
    }
}

/// EOF check handle used when opening the secondary remote stream failed: unlike [`Unseekable`],
/// its `seek` returns a generic error so `quickcheck` reports `QC_NO_EOF_BLOCK` instead of
/// silently passing as "not seekable".
struct EofOpenError(io::Error);

impl Read for EofOpenError {
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        Err(io::Error::other(self.0.to_string()))
    }
}

impl Seek for EofOpenError {
    fn seek(&mut self, _: SeekFrom) -> io::Result<u64> {
        Err(io::Error::other(self.0.to_string()))
    }
}

struct Check {
    verbose: u32,
    quiet: bool,
    unmapped: bool,
}

impl Check {
    fn err(&self, state: &mut u8, flag: u8, msg: String) {
        *state |= flag;
        if !self.quiet || self.verbose >= 2 {
            eprint!("{msg}");
        }
    }

    fn note(&self, msg: String) {
        if self.verbose >= 3 {
            eprint!("{msg}");
        }
    }

    /// One file's failures.
    fn file(&self, name: &str) -> u8 {
        self.note(format!("checking {name}\n"));
        let path = name.split_once("##idx##").map_or(name, |(p, _)| p);
        if samx_core::remote::is_url(path) {
            return match samx_core::io::open_stream(path) {
                Ok(input) => {
                    if path.starts_with("htsget://") {
                        self.check(name, Some(input), &mut Unseekable)
                    } else {
                        match samx_core::io::open_stream(path) {
                            Ok(mut eof_handle) => self.check(name, Some(input), &mut eof_handle),
                            Err(e) => self.check(name, Some(input), &mut EofOpenError(e)),
                        }
                    }
                }
                Err(_) => self.check(name, None::<io::Empty>, &mut io::Cursor::new([0u8; 0])),
            };
        }
        match hopen(name).and_then(|f| Ok((f.try_clone()?, f))) {
            Ok((input, mut eof_handle)) => {
                #[cfg(windows)]
                if !samx_core::io::is_disk_file(&eof_handle) {
                    return self.check(name, Some(input), &mut Unseekable);
                }
                self.check(name, Some(input), &mut eof_handle)
            }
            Err(_) => self.check(name, None::<io::Empty>, &mut io::Cursor::new([0u8; 0])),
        }
    }

    /// The checks on an input opened as `name` (`None`: it could not be opened), with a second
    /// handle on it for the EOF check.
    fn check<R: Read + 'static, E: Read + Seek>(
        &self,
        name: &str,
        input: Option<R>,
        eof_handle: &mut E,
    ) -> u8 {
        let mut state = 0u8;
        let opened = input.and_then(|f| hts_open(name, f, &ReaderOptions::default(), false));
        let Some((fmt, opened)) = opened else {
            self.err(
                &mut state,
                QC_FAIL_OPEN,
                format!("{name} could not be opened for reading.\n"),
            );
            return state;
        };
        self.note(format!("opened {name}\n"));
        let mut read_error = false;
        if fmt.category != Category::Sequence {
            self.err(
                &mut state,
                QC_NOT_SEQUENCE,
                format!("{name} was not identified as sequence data.\n"),
            );
        } else {
            self.note(format!("{name} is sequence data\n"));
            let nref: Option<usize> = match opened {
                Opened::Cram { lines, .. } => {
                    Some(lines.iter().filter(|l| l.typ == *b"SQ").count())
                }
                Opened::Other(src) => match fmt.exact {
                    Exact::Fasta | Exact::Fastq => Some(0),
                    Exact::Bam => match Bgzf::new(src) {
                        Ok(mut bg) => {
                            // `bam_hdr_read` checks the EOF marker first.
                            if bgzf_check_eof(eof_handle) == 0 {
                                samx_core::hts_log::bam_hdr_read_eof_warning();
                            }
                            let h = samhdr::bam_hdr_read(&mut |b| bg.read(b));
                            read_error = bg.err;
                            h.filter(|h| samhdr::sanitise(&h.text).is_ok())
                                .map(|h| h.refs.len())
                        }
                        Err(_) => None,
                    },
                    _ => match TextIn::new(&fmt, src) {
                        Ok(mut t) => {
                            let r = read_sam_header(&fmt, &mut t)
                                .and_then(|(h, _)| h.finish())
                                .ok()
                                .map(|(_, refs)| refs.len());
                            read_error = t.read_error();
                            r
                        }
                        Err(_) => None,
                    },
                },
            };
            match nref {
                None => self.err(
                    &mut state,
                    QC_BAD_HEADER,
                    format!("{name} caused an error whilst reading its header.\n"),
                ),
                Some(0) if !self.unmapped => self.err(
                    &mut state,
                    QC_BAD_HEADER,
                    format!("{name} had no targets in header.\n"),
                ),
                Some(n) => self.note(format!("{name} has {n} targets in header.\n")),
            }
        }
        let eof = if fmt.compression == Compression::Bgzf {
            bgzf_check_eof(eof_handle)
        } else if fmt.exact == Exact::Cram {
            cram_check_eof(eof_handle, fmt.major, fmt.minor)
        } else {
            3
        };
        match eof {
            r if r < 0 => self.err(
                &mut state,
                QC_NO_EOF_BLOCK,
                format!("{name} caused an error whilst checking for EOF block.\n"),
            ),
            0 => self.err(
                &mut state,
                QC_NO_EOF_BLOCK,
                format!("{name} was missing EOF block when one should be present.\n"),
            ),
            1 => self.note(format!("{name} has good EOF block.\n")),
            2 => self.note(format!(
                "{name} cannot be checked for EOF block as it is not seekable.\n"
            )),
            _ => self.note(format!(
                "{name} cannot be checked for EOF block because its filetype does not contain one.\n"
            )),
        }
        if read_error {
            self.err(
                &mut state,
                QC_FAIL_CLOSE,
                format!("{name} did not close cleanly.\n"),
            );
        }
        state
    }
}

/// Fuzzing entry points (see `fuzz/fuzz_targets/quickcheck_input.rs`).
pub mod fuzzing {
    use std::io::Cursor;

    /// quickcheck on in-memory file bytes: the first byte picks the name (its extension steers
    /// format detection) and `-u`; the rest is the file. Must never panic.
    pub fn fuzz_quickcheck(data: &[u8]) -> u8 {
        const NAMES: [&str; 8] = [
            "x",
            "x.bam",
            "x.sam.gz",
            "x.cram",
            "x.fai",
            "x.gzi",
            "x.vcf.bgz",
            "x.fqi",
        ];
        let Some((&sel, body)) = data.split_first() else {
            return 0;
        };
        let c = super::Check {
            verbose: 0,
            quiet: true,
            unmapped: sel & 0x80 != 0,
        };
        let name = NAMES[usize::from(sel) % NAMES.len()];
        let mut eof = Cursor::new(body.to_vec());
        c.check(name, Some(Cursor::new(body.to_vec())), &mut eof)
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt_short(args, "vqu");
    let mut c = Check {
        verbose: 0,
        quiet: false,
        unmapped: false,
    };
    for ev in parsed.events {
        match ev {
            Ev::Opt(o, _) if o == 'u' as u32 => c.unmapped = true,
            Ev::Opt(o, _) if o == 'v' as u32 => c.verbose += 1,
            Ev::Opt(o, _) if o == 'q' as u32 => c.quiet = true,
            Ev::Opt(..) => {}
            Ev::Bad(m) => {
                eprintln!("quickcheck: {m}");
                eprint!("{USAGE}");
                return Ok(1);
            }
        }
    }
    let files = parsed.positional;
    if files.is_empty() {
        let _ = write!(io::stdout(), "{USAGE}");
        let _ = io::stdout().flush();
        return Ok(1);
    }
    if c.verbose >= 2 {
        eprintln!("verbosity set to {}", c.verbose);
    }
    // `hts_verbose = 0`, or 3 from `-vvvv`.
    samx_core::hts_log::set_verbosity(if c.verbose >= 4 { 3 } else { 0 });
    let mut ret = 0u8;
    let stdout = io::stdout();
    for name in &files {
        let state = c.file(name);
        if state > 0 && c.verbose >= 1 {
            let mut o = stdout.lock();
            let _ = writeln!(o, "{name}");
            let _ = o.flush();
        }
        ret |= state;
    }
    Ok(ret)
}
