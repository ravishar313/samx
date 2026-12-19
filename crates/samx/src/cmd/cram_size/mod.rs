//! `samx cram-size`: a port of samtools 1.25 `cram_size.c` (`samtools cram-size`), reporting the
//! uncompressed and compressed size of every CRAM block content id, the compression methods used
//! and the data series stored in it. Only container and block metadata is read: data blocks are
//! skipped, never decompressed (see `cram.rs`); the compression header is decoded just far enough
//! to know each codec's blocks and description (see `comp.rs`).

mod comp;
mod cram;
pub mod fuzzing;

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufWriter, IsTerminal, Write};

use anyhow::Result;

use self::comp::Cid2Ds;
use self::cram::{FileSrc, Reader, Source, StreamSrc};
use super::htsopts::{Ev, add_fmt_option, getopt, parse_int_value};
use super::quickcheck::detect::{Exact, detect};

const USAGE: &str = "Usage: samtools cram_size [-ve] [-o out.size] [in.cram]\n";

// ----- compression methods (`enum comp_expanded`)

const COMP_MAX: usize = 53;
const GZIP_1: usize = 9;
const GZIP_9: usize = 10;
const BZIP2_1: usize = 11;
const RANS4X8_O0: usize = 20;
const RANS4X16_O0: usize = 22;
const RANSNX16_STRIPE: usize = 38;
const RANSNX16_CAT: usize = 39;
const ARITH_O0: usize = 40;
const ARITH_STRIPE: usize = 48;
const ARITH_CAT: usize = 49;
const ARITH_EXT: usize = 50;
const TOK3_RANS: usize = 51;
const TOK3_ARITH: usize = 52;

const METHOD_CHAR: &[u8; COMP_MAX] = b".gblr0afn_GbbbbbbbbBrR010101014545454582aAaAaAaAaaanN";

const METHOD_STR: [&str; COMP_MAX] = [
    "raw",
    "gzip",
    "bzip2",
    "lzma",
    "r4x8",
    "rNx16",
    "arith",
    "fqzcomp",
    "tok3",
    "gzip-min",
    "gzip-max",
    "bzip2-1",
    "bzip2-2",
    "bzip2-3",
    "bzip2-4",
    "bzip2-5",
    "bzip2-6",
    "bzip2-7",
    "bzip2-8",
    "bzip2-9",
    "r4x8-o0",
    "r4x8-o1",
    "r4x16-o0",
    "r4x16-o1",
    "r4x16-o0R",
    "r4x16-o1R",
    "r4x16-o0P",
    "r4x16-o1P",
    "r4x16-o0PR",
    "r4x16-o1PR",
    "r32x16-o0",
    "r32x16-o1",
    "r32x16-o0R",
    "r32x16-o1R",
    "r32x16-o0P",
    "r32x16-o1P",
    "r32x16-o0PR",
    "r32x16-o1PR",
    "rNx16-xo0",
    "rNx16-cat",
    "arith-o0",
    "arith-o1",
    "arith-o0R",
    "arith-o1R",
    "arith-o0P",
    "arith-o1P",
    "arith-o0PR",
    "arith-o1PR",
    "arith-stripe",
    "arith-cat",
    "arith-ext",
    "tok3-rans",
    "tok3-arith",
];

/// `cram_expand_method` followed by `comp_method2expanded`. `d` holds the first (up to 9) bytes
/// of the stored block, `size` is its compressed size.
fn expand(method: u8, d: &[u8; 9], size: i32) -> usize {
    let at = |i: usize| -> Option<u8> { (size as i64 > i as i64).then_some(d[i]) };
    match method {
        1 => match at(8) {
            Some(4) => GZIP_1,
            Some(2) => GZIP_9,
            _ => 1,
        },
        2 => match at(3) {
            Some(c @ b'1'..=b'9') => BZIP2_1 + (c - b'1') as usize,
            _ => 2,
        },
        4 => match at(0) {
            Some(1) => RANS4X8_O0 + 1,
            _ => RANS4X8_O0,
        },
        5 => {
            let f = at(0).unwrap_or(0);
            if f & 0x08 != 0 {
                return RANSNX16_STRIPE;
            }
            if f & 0x20 != 0 {
                return RANSNX16_CAT;
            }
            let x32 = at(0).is_some() && f & 0x04 != 0;
            RANS4X16_O0
                + (f & 1) as usize
                + 2 * usize::from(f & 0x40 != 0)
                + 4 * usize::from(f & 0x80 != 0)
                + 8 * usize::from(x32)
        }
        6 => {
            let f = at(0).unwrap_or(0);
            if f & 0x08 != 0 {
                return ARITH_STRIPE;
            }
            if f & 0x20 != 0 {
                return ARITH_CAT;
            }
            if f & 0x04 != 0 {
                return ARITH_EXT;
            }
            ARITH_O0
                + (f & 3) as usize
                + 2 * usize::from(f & 0x40 != 0)
                + 4 * usize::from(f & 0x80 != 0)
        }
        8 => match at(8) {
            Some(1) => TOK3_ARITH,
            _ => TOK3_RANS,
        },
        m => m as usize,
    }
}

// ----- aggregation per content id

struct Cu {
    csize: [i64; COMP_MAX],
    usize_: [i64; COMP_MAX],
}

#[derive(Default)]
struct CuMap {
    idx: HashMap<i32, usize>,
    items: Vec<(i32, Box<Cu>)>,
    hint: usize,
}

impl CuMap {
    fn add(&mut self, cid: i32, comp: usize, csize: i32, usize_: i32) {
        // Blocks come in content-id order, so the next entry is usually the one wanted.
        let at = match self.items.get(self.hint) {
            Some((k, _)) if *k == cid => self.hint,
            _ => match self.idx.get(&cid) {
                Some(&i) => i,
                None => {
                    self.items.push((
                        cid,
                        Box::new(Cu {
                            csize: [0; COMP_MAX],
                            usize_: [0; COMP_MAX],
                        }),
                    ));
                    self.idx.insert(cid, self.items.len() - 1);
                    self.items.len() - 1
                }
            },
        };
        let cu = &mut self.items[at].1;
        cu.csize[comp] = cu.csize[comp].wrapping_add(csize as i64);
        cu.usize_[comp] = cu.usize_[comp].wrapping_add(usize_ as i64);
        self.hint = at + 1;
    }
}

impl Cu {
    fn total_csize(&self) -> i64 {
        self.csize.iter().fold(0i64, |a, &b| a.wrapping_add(b))
    }
    fn total_usize(&self) -> i64 {
        self.usize_.iter().fold(0i64, |a, &b| a.wrapping_add(b))
    }
    /// `sort_cusize`: methods by descending compressed size, ties by method number.
    fn sorted(&self) -> [usize; COMP_MAX] {
        let mut idx: [usize; COMP_MAX] = std::array::from_fn(|i| i);
        idx.sort_by(|&a, &b| self.csize[b].cmp(&self.csize[a]).then(a.cmp(&b)));
        idx
    }
}

fn put_series(out: &mut Vec<u8>, cid2ds: &Cid2Ds, cid: i32) {
    for d in cid2ds.query(cid) {
        if d > 65535 {
            out.extend_from_slice(&[b' ', (d >> 16) as u8, (d >> 8) as u8, d as u8]);
        } else {
            out.extend_from_slice(&[b' ', (d >> 8) as u8, d as u8]);
        }
    }
}

fn put_ratio(out: &mut Vec<u8>, csize: i64, usize_: i64, method: &str, width: usize) {
    let f = (100.0 * (csize as f64 + 0.0001)) / (usize_ as f64 + 0.0001);
    if f > 999.0 {
        let _ = write!(out, "   >999% {method:<width$}");
    } else {
        let _ = write!(out, " {f:6.2}% {method:<width$}");
    }
}

/// `report_size`: the table, or `None` when no container was decoded (nothing is printed then).
fn report(
    out: &mut dyn Write,
    verbose: bool,
    ref_blk: i32,
    cu: &CuMap,
    cid2ds: Option<&Cid2Ds>,
) -> Option<i64> {
    let cid2ds = cid2ds?;
    let mut buf: Vec<u8> = Vec::new();
    let mut tot = 0i64;
    let _ = writeln!(
        buf,
        "#   Content_ID  Uncomp.size    Comp.size   Ratio Method{}  Data_series",
        if verbose { "    " } else { "" }
    );
    let mut order: Vec<&(i32, Box<Cu>)> = cu.items.iter().collect();
    order.sort_by_key(|(k, _)| *k);
    for (cid, cu) in order {
        let cid = *cid;
        if verbose {
            let idx = cu.sorted();
            let mut first = true;
            for (c, &comp) in idx.iter().enumerate() {
                if cu.csize[comp] == 0 && c > 0 {
                    break;
                }
                if !first {
                    buf.push(b'\n');
                }
                first = false;
                put_id(&mut buf, cid);
                let _ = write!(buf, " {:12} {:12}", cu.usize_[comp], cu.csize[comp]);
                put_ratio(
                    &mut buf,
                    cu.csize[comp],
                    cu.usize_[comp],
                    METHOD_STR[comp],
                    11,
                );
                put_series(&mut buf, cid2ds, cid);
            }
        } else {
            let csize = cu.total_csize();
            let usize_ = cu.total_usize();
            let mut cstr = String::new();
            for &comp in &cu.sorted() {
                if cu.csize[comp] == 0 {
                    break;
                }
                cstr.push(METHOD_CHAR[comp] as char);
            }
            if cstr.is_empty() {
                cstr.push('.');
            }
            put_id(&mut buf, cid);
            let _ = write!(buf, " {usize_:12} {csize:12}");
            put_ratio(&mut buf, csize, usize_, &cstr, 7);
            put_series(&mut buf, cid2ds, cid);
        }
        if cid >= 0 && cid == ref_blk {
            buf.extend_from_slice(b" embedded_ref");
        }
        buf.push(b'\n');
        tot = tot.wrapping_add(cu.total_csize());
    }
    let _ = out.write_all(&buf);
    Some(tot)
}

fn put_id(buf: &mut Vec<u8>, cid: i32) {
    if cid < 0 {
        buf.extend_from_slice(b"BLOCK     CORE");
    } else {
        let _ = write!(buf, "BLOCK {cid:8}");
    }
}

// ----- the container loop

#[derive(Default)]
struct State {
    cu: CuMap,
    cid2ds: Option<Cid2Ds>,
    ref_blk_used: i32,
    nseqs: i64,
    nbases: i64,
    ncont: i64,
    nslice: i64,
}

/// `itf8_size`
fn itf8_size(v: i64) -> i64 {
    if v & !0x7f == 0 {
        1
    } else if v & !0x3fff == 0 {
        2
    } else if v & !0x1f_ffff == 0 {
        3
    } else if v & !0xfff_ffff == 0 {
        4
    } else {
        5
    }
}

/// `cram_dopen`: the file definition and the SAM header container (format detection has passed).
/// `None` means htslib could not open the file as CRAM (after its own messages); the CRAM major
/// and minor version otherwise.
fn open<S: Source>(rd: &mut Reader<S>) -> Option<(u8, u8)> {
    let mut def = [0u8; 26];
    if !rd.read_exact(&mut def) || &def[..4] != b"CRAM" || def[4] == 0 {
        return None;
    }
    let (major, minor) = (def[4], def[5]);
    if major > 4 {
        rd.log().e(
            "cram_read_file_def",
            format_args!(
                "CRAM version number mismatch. Expected 1.x, 2.x, 3.x or 4.x, got {major}.{minor}"
            ),
        );
        return None;
    }
    if major == 1 {
        let len = rd.i32le()?;
        if len < 0 {
            return None;
        }
        rd.read_vec(len as usize)?;
        return Some((major, minor));
    }
    let c = rd.container(major, minor)?;
    if c.num_blocks < 1 {
        return None;
    }
    let b = rd.block(major)?;
    let text = b.uncompress(major, rd.check_crc, rd.log())?;
    let hl = i32::from_le_bytes(text.get(..4)?.try_into().ok()?);
    if hl < 0 || (b.head.usize_ as i64) - 4 < hl as i64 {
        return None;
    }
    let size = |h: &cram::BlockHead| {
        h.csize as i64
            + 2
            + 4 * i64::from(major >= 3)
            + itf8_size(h.cid as i64)
            + itf8_size(h.usize_ as i64)
            + itf8_size(h.csize as i64)
    };
    let mut len = size(&b.head);
    for _ in 1..c.num_blocks {
        let (h, _) = rd.block_peek(major)?;
        len += size(&h);
    }
    if c.length > 0 && len > 0 && c.length as i64 > len && !rd.skip((c.length as i64 - len) as u64)
    {
        return None;
    }
    Some((major, minor))
}

/// The container loop of `cram_size`. `Err` is "Failed in decoding CRAM file".
fn scan<S: Source>(
    rd: &mut Reader<S>,
    (major, minor): (u8, u8),
    st: &mut State,
    out: &mut dyn Write,
    encodings: bool,
) -> Result<(), ()> {
    while let Some(c) = rd.container(major, minor) {
        if c.is_empty_marker() {
            rd.block_peek(major).ok_or(())?;
            continue;
        }
        st.nseqs = st.nseqs.wrapping_add(c.num_records as i64);
        st.nbases = st.nbases.wrapping_add(c.num_bases);

        let b = rd.block(major).ok_or(())?;
        let hdr = {
            let text;
            let payload = if b.head.method != 0 {
                text = b.uncompress(major, rd.check_crc, rd.log()).ok_or(())?;
                &text[..]
            } else {
                &b.data[..]
            };
            comp::decode(payload, major, rd.log()).ok_or(())?
        };
        if encodings {
            let body = hdr.describe();
            let _ = out.write_all(b"Container encodings\n");
            let _ = out.write_all(if body.is_empty() { b"(null)" } else { &body });
            let _ = out.write_all(b"\n");
        }
        st.cid2ds.get_or_insert_with(Cid2Ds::default).update(&hdr);
        st.ncont += 1;
        st.nslice = st.nslice.wrapping_add(c.num_landmarks as i64);

        for _ in 0..c.num_landmarks {
            let b = rd.block(major).ok_or(())?;
            let sh = {
                let text;
                let payload = if b.head.method != 0 {
                    text = b.uncompress(major, rd.check_crc, rd.log()).ok_or(())?;
                    &text[..]
                } else {
                    &b.data[..]
                };
                comp::slice_header(payload, b.head.ctype, major, rd.log()).ok_or(())?
            };
            if sh.ref_base_id >= 0 {
                if st.ref_blk_used == -1 {
                    st.ref_blk_used = sh.ref_base_id;
                } else if st.ref_blk_used != sh.ref_base_id && !rd.quiet {
                    eprintln!(
                        "Embedded reference is not consistently using the same Content-Id.\n\
                         Reported figures for reference will be invalid."
                    );
                }
            }
            for _ in 0..sh.num_blocks {
                let (h, first) = rd.block_peek(major).ok_or(())?;
                let cid = if h.ctype == 5 { -1 } else { h.cid };
                st.cu
                    .add(cid, expand(h.method, &first, h.csize), h.csize, h.usize_);
            }
        }
    }
    Ok(())
}

/// C's `strerror` text for an OS error (Rust appends " (os error N)").
fn strerror(e: &io::Error) -> String {
    samx_core::hts_log::errno_text(e)
}

/// `hts_hopen` and `sam_hdr_read` on the opened input `fname`, then `cram_size` and `sam_close`;
/// `true` is success (exit status 0).
pub(crate) fn cram_size<S: Source>(
    mut rd: Reader<S>,
    out: &mut dyn Write,
    verbose: bool,
    encodings: bool,
    fname: &str,
    implicit_stdin: bool,
) -> bool {
    let log = rd.log();
    let quiet = rd.quiet;
    let say = |m: &str| {
        if !quiet {
            eprintln!("samtools cram_size: {m}");
        }
    };
    let hopen_failed = |why: &str| {
        log.e("hts_hopen", format_args!("Failed to open file {fname}"));
        say(&format!("failed to open file '{fname}': {why}"));
        false
    };
    // `hts_detect_format2`
    let format = match rd.peek(2048) {
        Ok(head) => detect(head, fname),
        Err(e) => return hopen_failed(&strerror(&e)),
    };
    // errno when `cram_dopen` fails: what was left before it, from `isatty(0)` when no file was
    // named, else from an earlier failed lookup.
    let dopen_errno = if implicit_stdin {
        "Inappropriate ioctl for device"
    } else {
        "No such file or directory"
    };
    match format {
        Some(f) if f.exact == Exact::Cram => {}
        None => return hopen_failed(dopen_errno),
        Some(f) if !f.openable() => return hopen_failed("Exec format error"),
        // `sam_hdr_read` fails on an empty file, quietly.
        Some(f) if f.exact == Exact::Empty => return false,
        Some(_) => {
            say("Input is not a CRAM file");
            say("Failed in decoding CRAM file");
            return false;
        }
    }
    let Some(version) = open(&mut rd) else {
        return hopen_failed(dopen_errno);
    };
    let mut st = State {
        ref_blk_used: -1,
        ..Default::default()
    };
    let r = scan(&mut rd, version, &mut st, out, encodings);
    // On failure the figures gathered so far are reported anyway.
    let tot = report(out, verbose, st.ref_blk_used, &st.cu, st.cid2ds.as_ref());
    let ok = matches!((r, tot), (Ok(()), Some(_)));
    if !ok {
        say("Failed in decoding CRAM file");
    }
    // `hts_close`
    let eof_warning = || {
        if rd.eof == 2 {
            log.w(
                "hts_close",
                format_args!("EOF marker is absent. The input is probably truncated"),
            );
        }
    };
    let Some(tot) = tot.filter(|_| ok) else {
        eof_warning();
        return false;
    };
    let end = rd.pos() as i64;
    let _ = write!(
        out,
        "\nNumber of containers  {:18}\n\
         Number of slices      {:18}\n\
         Number of sequences   {:18}\n\
         Number of bases       {:18}\n\
         Total file size       {:18}\n\
         Format overhead size  {:18}\n",
        st.ncont,
        st.nslice,
        st.nseqs,
        st.nbases,
        end,
        end.wrapping_sub(tot)
    );
    eof_warning();
    true
}

// ----- command line

/// `lopts` of `main_cram_size`: `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', '-', '-')`; the disabled
/// ones return `?`.
const LONG: &[(&str, bool, u32)] = &[
    ("output", true, 'o' as u32),
    ("verbose", false, 'v' as u32),
    ("encodings", false, 'e' as u32),
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, 129),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, '?' as u32),
    ("threads", true, '?' as u32),
    ("write-index", false, 134),
    ("verbosity", true, 135),
];

pub fn run(argv: &[String]) -> Result<u8> {
    let p = getopt(argv, "vo:e", LONG);
    let (mut verbose, mut encodings, mut usage) = (false, false, false);
    let mut outfile: Option<File> = None;
    let mut in_opts = Vec::new();
    let mut verbosity = 3;
    for ev in &p.events {
        match ev {
            Ev::Opt(c, Some(path)) if *c == 'o' as u32 => match samx_core::io::create_file(path) {
                Ok(f) => outfile = Some(f),
                Err(e) => {
                    eprintln!("{path}: {}", strerror(&e));
                    return Ok(1);
                }
            },
            Ev::Opt(c, _) if *c == 'v' as u32 => verbose = true,
            Ev::Opt(c, _) if *c == 'e' as u32 => encodings = true,
            Ev::Opt(129, Some(v)) => {
                if !add_fmt_option(&mut in_opts, v) {
                    usage = true;
                }
            }
            Ev::Opt(134, _) => {}
            Ev::Opt(135, Some(v)) => {
                if let Some(n) = parse_int_value(v) {
                    verbosity = n;
                    samx_core::hts_log::set_verbosity(n);
                } else {
                    eprintln!("Invalid verbosity value.");
                    usage = true;
                }
            }
            Ev::Bad(m) => {
                eprintln!("cram-size: {m}");
                usage = true;
            }
            _ => usage = true,
        }
    }
    let stdin = io::stdin();
    if (p.positional.is_empty() && stdin.is_terminal()) || usage {
        let _ = write!(io::stdout(), "{USAGE}");
        let _ = io::stdout().flush();
        return Ok(0);
    }
    let fname = p.positional.first().map_or("-", String::as_str);
    let mut sink: Box<dyn Write> = match outfile {
        Some(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
        None => Box::new(BufWriter::with_capacity(1 << 16, io::stdout().lock())),
    };
    let ok = if fname == "-" {
        cram_size(
            Reader::new(StreamSrc(stdin.lock())).with_verbosity(verbosity),
            &mut sink,
            verbose,
            encodings,
            fname,
            p.positional.is_empty(),
        )
    } else if samx_core::remote::is_url(fname) {
        let s = match samx_core::io::open_stream(fname) {
            Ok(s) => s,
            Err(e) => {
                eprintln!(
                    "samtools cram_size: failed to open file '{fname}': {}",
                    strerror(&e)
                );
                return Ok(1);
            }
        };
        cram_size(
            Reader::new(StreamSrc(s)).with_verbosity(verbosity),
            &mut sink,
            verbose,
            encodings,
            fname,
            false,
        )
    } else {
        let f = match samx_core::io::open_file(fname) {
            Ok(f) => f,
            // Windows: a directory does not open; on Linux it does and its first read fails.
            Err(e) if samx_core::hts_log::errno_of(&e) == Some(samx_core::hts_log::EISDIR) => {
                let ok = cram_size(
                    Reader::new(StreamSrc(samx_core::io::DirReader)).with_verbosity(verbosity),
                    &mut sink,
                    verbose,
                    encodings,
                    fname,
                    false,
                );
                let _ = sink.flush();
                return Ok(u8::from(!ok));
            }
            Err(e) => {
                eprintln!(
                    "samtools cram_size: failed to open file '{fname}': {}",
                    strerror(&e)
                );
                return Ok(1);
            }
        };
        match f.metadata() {
            Ok(m) if m.is_file() => {
                let len = m.len();
                cram_size(
                    Reader::new(FileSrc::new(f, len)).with_verbosity(verbosity),
                    &mut sink,
                    verbose,
                    encodings,
                    fname,
                    false,
                )
            }
            _ => cram_size(
                Reader::new(StreamSrc(f)).with_verbosity(verbosity),
                &mut sink,
                verbose,
                encodings,
                fname,
                false,
            ),
        }
    };
    let _ = sink.flush();
    Ok(u8::from(!ok))
}
