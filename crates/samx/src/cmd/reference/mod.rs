//! `samx reference`: samtools 1.25 `reference.c`.
//!
//! Without `-e` the reference is rebuilt from each read's SEQ, CIGAR and `MD:Z` (`MD2ref`);
//! with `-e` it is copied from the embedded reference blocks of a CRAM file (`cram2ref`, in
//! [`embed`]). Uncovered bases are `N`.

mod embed;
pub mod fuzzing;
mod sam;

use std::fs::File;
use std::io::{self, BufWriter, IsTerminal, Write};

use anyhow::Result;

use super::htsopts::{self, Ev, Global, code};
use samx_core::header::Header;
use samx_core::io::Format;
use samx_core::pileup::bam::Bam;
use samx_core::pileup::input::{Input, InputOpts, Itr, OpenError};
use samx_core::region;

/// htslib `HTS_POS_MAX`; samx iterators use `i64::MAX` for "no end", which is above it.
const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;

const SHORT: &str = "@:qo:er:";

/// `{"output", "quiet", "embedded", "region"}` and `SAM_OPT_GLOBAL_OPTIONS('-', '-', '-', '-',
/// '-', '@')`: every global option but `--threads`, `--write-index` and `--verbosity` is `?`.
const LONG: &[(&str, bool, u32)] = &[
    ("output", true, 'o' as u32),
    ("quiet", false, 'q' as u32),
    ("embedded", false, 'e' as u32),
    ("region", true, 'r' as u32),
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, '?' as u32),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, '?' as u32),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

pub fn run(args: &[String]) -> Result<u8> {
    run_threads(args, samx_core::threads::default_extra())
}

/// [`run`] with `extra` decode threads when `-@` is not given (the fuzz target uses none).
pub(crate) fn run_threads(args: &[String], extra: usize) -> Result<u8> {
    let mut verbose = true;
    let mut use_embedded = false;
    let mut reg: Option<String> = None;
    let mut out_file: Option<File> = None;
    let mut usage = false;
    let mut ga = Global::default();

    // samtools' getopt loop carries on after `?` (a later `-o` still opens its file).
    let parsed = htsopts::getopt_all(args, SHORT, LONG);
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("reference: {m}");
                usage = true;
                continue;
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'o' => match samx_core::io::create_file(&v) {
                Ok(f) => out_file = Some(f),
                Err(e) => {
                    eprintln!("{v}: {}", samx_core::sort::errno_text(&e));
                    return Ok(1);
                }
            },
            'q' => verbose = false,
            'e' => use_embedded = true,
            'r' => reg = Some(v),
            '?' => usage = true,
            _ => {
                if !ga.apply(c, &v) {
                    usage = true;
                }
            }
        }
    }

    if (parsed.positional.is_empty() && io::stdin().is_terminal()) || usage {
        let mut so = io::stdout().lock();
        let _ = so.write_all(
            b"Usage: samtools reference [-@ N] [-r region] [-e] [-q] [-o out.fa] [in.cram]\n",
        );
        let _ = so.flush();
        return Ok(0);
    }

    let fname = parsed.positional.first().map_or("-", String::as_str);
    let mut out: Box<dyn Write> = match out_file {
        Some(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
        None => Box::new(BufWriter::with_capacity(1 << 16, io::stdout().lock())),
    };

    let ret = if use_embedded {
        match embed::open(fname) {
            Ok(mut e) => {
                let idx = match &reg {
                    Some(_) => match embed::load_index(fname, e.header()) {
                        Some(i) => Some(i),
                        None => {
                            eprintln!(
                                "samtools reference: Failed to load the index: No such file or directory"
                            );
                            return Ok(1);
                        }
                    },
                    None => None,
                };
                embed::cram2ref(&mut e, idx.as_ref(), reg.as_deref(), &mut *out, verbose)
            }
            Err(embed::OpenFail::Open(m)) => {
                match m.as_str() {
                    "No such file or directory" => {
                        samx_core::hts_log::open_failed(fname, samx_core::hts_log::ENOENT, false)
                    }
                    "Is a directory" => {
                        samx_core::hts_log::open_failed(fname, samx_core::hts_log::EISDIR, true)
                    }
                    _ => {}
                }
                eprintln!("samtools reference: failed to open file '{fname}': {m}");
                return Ok(1);
            }
            Err(embed::OpenFail::Header) => return Ok(1),
        }
    } else {
        let threads = if ga.threads_given {
            ga.nthreads.max(0) as usize
        } else {
            extra
        };
        let opts = InputOpts {
            reference: None,
            threads,
            decode_md: true,
            shared_reference: false,
            filter: None,
        };
        match Input::open(fname, None, reg.is_some(), &opts) {
            Ok(inp)
                if reg.is_none()
                    && inp.format == Format::Sam
                    && fname != "-"
                    && !samx_core::remote::is_url(fname) =>
            {
                let h = inp.header.clone();
                drop(inp);
                sam::md2ref(fname, &h, &mut *out, verbose)
            }
            Ok(mut inp) => md2ref(&mut inp, reg.as_deref(), &mut *out, verbose),
            Err(OpenError::Open(m)) => {
                eprintln!("samtools reference: failed to open file '{fname}': {m}");
                return Ok(1);
            }
            Err(OpenError::Header) => return Ok(1),
            Err(OpenError::Index) => {
                samx_core::hts_log::idx_failure(fname, None);
                eprintln!(
                    "samtools reference: Failed to load the index: No such file or directory"
                );
                return Ok(1);
            }
        }
    };
    let flushed = out.flush().is_ok();
    Ok(if ret < 0 || !flushed { 255 } else { 0 })
}

pub(crate) fn tid2name(h: &Header, tid: i32) -> Option<&[u8]> {
    let t = usize::try_from(tid).ok()?;
    h.parsed()
        .reference_sequences()
        .get_index(t)
        .map(|(n, _)| n.as_ref())
}

/// `sam_hdr_tid2len`: 0 for an unknown `tid`.
pub(crate) fn tid2len(h: &Header, tid: i32) -> i64 {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.parsed().reference_sequences().get_index(t))
        .map_or(0, |(_, r)| r.length().get() as i64)
}

/// `dump_ref`: print `buf[..ref_len]` (or the part of it inside `iter`) as 60-column FASTA.
/// `false` on a write error, or where samtools reads outside its buffer (a region that
/// starts past the data, which crashes samtools).
pub(crate) fn dump_ref(
    out: &mut dyn Write,
    h: &Header,
    iter: Option<&mut Itr>,
    ref_id: i32,
    buf: &[u8],
    ref_len: u64,
    verbose: bool,
) -> bool {
    let name = tid2name(h, ref_id).unwrap_or(b"(null)");
    let mut line = Vec::with_capacity(name.len() + 48);
    line.push(b'>');
    line.extend_from_slice(name);
    let (start, len) = match iter {
        Some(it) => {
            if it.end >= HTS_POS_MAX {
                it.end = ref_len as i64;
            }
            if it.beg > 0 || (it.end as u64) < ref_len {
                line.extend_from_slice(format!(":{}-{}", it.beg + 1, it.end).as_bytes());
                let lim = ref_len.min(it.end as u64);
                let beg = it.beg as u64;
                if beg > lim {
                    line.push(b'\n');
                    let _ = out.write_all(&line);
                    eprintln!("samtools reference: region starts after the end of the data");
                    return false;
                }
                (beg as usize, (lim - beg) as usize)
            } else {
                (0, ref_len as usize)
            }
        }
        None => (0, ref_len as usize),
    };
    line.push(b'\n');
    let seq = &buf[start..start + len];
    // 60 bases a line, written in blocks through one small buffer.
    const BLOCK: usize = 60 * 1024;
    let mut text = line;
    text.reserve(BLOCK + BLOCK / 60);
    for block in seq.chunks(BLOCK) {
        for chunk in block.chunks(60) {
            text.extend_from_slice(chunk);
            text.push(b'\n');
        }
        if out.write_all(&text).is_err() {
            return false;
        }
        text.clear();
    }
    if !text.is_empty() && out.write_all(&text).is_err() {
        return false;
    }
    if verbose {
        let n = count_n(seq);
        let cov = 100.0 - n as f64 * 100.0 / len as f64;
        let cov = if cov.is_nan() {
            "-nan".to_string()
        } else {
            format!("{cov:.2}")
        };
        eprintln!("Dump ref {ref_id} len {len}, coverage {cov}%");
    }
    true
}

/// The number of `N`s in `s` (a byte counter per block of 255, which vectorises).
fn count_n(s: &[u8]) -> usize {
    s.chunks(255)
        .map(|c| usize::from(c.iter().fold(0u8, |a, &b| a + u8::from(b == b'N'))))
        .sum()
}

/// `MIN(iter->end, sam_hdr_tid2len(h, iter->tid))` Ns for a region without data.
pub(crate) fn dump_empty_region(
    out: &mut dyn Write,
    h: &Header,
    it: &mut Itr,
    verbose: bool,
) -> bool {
    let len = it.end.min(tid2len(h, it.tid)).max(0) as u64;
    let buf = vec![b'N'; len as usize];
    let tid = it.tid;
    dump_ref(out, h, Some(it), tid, &buf, len, verbose)
}

const BAM_CMATCH: i32 = 0;
const BAM_CDEL: i32 = 2;
const BAM_CEQUAL: i32 = 7;
const BAM_CDIFF: i32 = 8;
const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// `cig_skip` in `build_ref`: I, N, S, H, P and the undefined codes are passed over.
const CIG_SKIP: [bool; 16] = [
    false, true, false, true, true, true, true, false, false, true, true, true, true, true, true,
    true,
];

/// `bam_cigar_type`
fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> (op << 1)) & 3
}

struct Cig<'a> {
    cigar: &'a [u32],
    ind: usize,
    op: u32,
    len: u32,
}

impl Cig<'_> {
    /// `next_cigar_op`: the next base's operation (passing over skipped ones, which move
    /// `spos` along the query when they consume it), or -1 at the end.
    fn next(&mut self, spos: &mut i32) -> i32 {
        loop {
            while self.len == 0 {
                if self.ind < self.cigar.len() {
                    self.op = self.cigar[self.ind] & 0xf;
                    self.len = self.cigar[self.ind] >> 4;
                    self.ind += 1;
                } else {
                    return -1;
                }
            }
            if CIG_SKIP[self.op as usize] {
                *spos =
                    spos.wrapping_add(((cigar_type(self.op) & 1).wrapping_mul(self.len)) as i32);
                self.len = 0;
                continue;
            }
            self.len -= 1;
            return self.op as i32;
        }
    }
}

/// `bam_seqi(bam_get_seq(b), i)`, reading on into the record's later bytes as htslib would
/// for a CIGAR longer than SEQ.
fn seqi(b: &Bam, i: i32) -> u8 {
    let Ok(i) = usize::try_from(i) else { return 0 };
    let s = b.seq();
    let byte = if i / 2 < s.len() {
        s[i / 2]
    } else {
        let seq_off = b.data.len() - b.aux().len() - b.l_qseq() - s.len();
        b.data.get(seq_off + i / 2).copied().unwrap_or(0)
    };
    if i & 1 == 0 { byte >> 4 } else { byte & 0xf }
}

/// `strtol(s, &end, 10)` on a string starting with a digit, as an `int`: (value, digits).
fn strtol_int(s: &[u8]) -> (i32, usize) {
    let n = s.iter().take_while(|c| c.is_ascii_digit()).count();
    let mut v: i64 = 0;
    for &c in &s[..n] {
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    (v as i32, n)
}

fn incompatible() -> i32 {
    eprintln!("samtools MD2ref: MD:Z and CIGAR are incompatible");
    -1
}

/// `build_ref`: write the bases `b`'s MD:Z and SEQ give into `r`. 1 done, 0 no MD:Z, -1 bad.
fn build_ref(b: &Bam, r: &mut [u8]) -> i32 {
    let md = match b.aux_get(b"MD") {
        Some(v) if v[0] == b'Z' => &v[1..],
        _ => return 0,
    };
    let md = &md[..md.iter().position(|&c| c == 0).unwrap_or(md.len())];
    walk_md(b.pos(), &b.cigar, b.l_qseq() as i32, |i| seqi(b, i), md, r)
}

/// The MD:Z walk of `build_ref` on a record's position, CIGAR, SEQ (`seq(i)`: the 4-bit code
/// of base `i`) and MD value.
fn walk_md(
    pos: i64,
    cigar: &[u32],
    l_qseq: i32,
    seq: impl Fn(i32) -> u8,
    md: &[u8],
    r: &mut [u8],
) -> i32 {
    let mut cig = Cig {
        cigar,
        ind: 0,
        op: 0,
        len: 0,
    };
    let put = |r: &mut [u8], iref: i32, c: u8| {
        if let Ok(i) = usize::try_from(iref)
            && i < r.len()
        {
            r[i] = c;
        }
    };
    let r_len = r.len();
    let mut iseq: i32 = 0;
    let mut iref = pos as i32;
    let mut m = 0usize;
    while iseq < l_qseq && m < md.len() {
        let c = md[m];
        if c.is_ascii_digit() {
            let (mut len, n) = strtol_int(&md[m..]);
            m += n;
            while iseq < l_qseq && len != 0 {
                let op = cig.next(&mut iseq);
                if op < 0 {
                    return -1;
                }
                if op != BAM_CMATCH && op != BAM_CEQUAL {
                    return incompatible();
                }
                put(r, iref, SEQ_NT16[usize::from(seq(iseq) & 0xf)]);
                iseq = iseq.wrapping_add(1);
                iref = iref.wrapping_add(1);
                len = len.wrapping_sub(1);
                // The rest of this M/= operator within the MD run and SEQ, without the
                // per-base CIGAR step (same writes as the loop above).
                // A negative count (an MD number past `int`) never reaches 0 within SEQ.
                let room = if len >= 0 { i64::from(len) } else { i64::MAX };
                let k = room
                    .min(i64::from(cig.len))
                    .min(i64::from(l_qseq) - i64::from(iseq))
                    .max(0);
                if k > 0 {
                    let lo = i64::from(iref);
                    if lo >= 0 && lo + k <= r_len as i64 && lo + k <= i64::from(i32::MAX) {
                        for (j, d) in r[lo as usize..(lo + k) as usize].iter_mut().enumerate() {
                            *d = SEQ_NT16[usize::from(seq(iseq + j as i32) & 0xf)];
                        }
                    } else {
                        for j in 0..k as i32 {
                            put(
                                r,
                                iref.wrapping_add(j),
                                SEQ_NT16[usize::from(seq(iseq + j) & 0xf)],
                            );
                        }
                    }
                    cig.len -= k as u32;
                    iseq += k as i32;
                    iref = iref.wrapping_add(k as i32);
                    len = len.wrapping_sub(k as i32);
                }
            }
        } else if c == b'^' {
            m += 1;
            while m < md.len() && md[m].is_ascii_alphabetic() {
                let op = cig.next(&mut iseq);
                if op < 0 {
                    return -1;
                }
                if op != BAM_CDEL {
                    return incompatible();
                }
                put(r, iref, md[m]);
                m += 1;
                iref = iref.wrapping_add(1);
            }
        } else {
            let op = cig.next(&mut iseq);
            if op < 0 {
                return -1;
            }
            if op != BAM_CMATCH && op != BAM_CDIFF {
                return incompatible();
            }
            put(r, iref, c);
            m += 1;
            iref = iref.wrapping_add(1);
            iseq = iseq.wrapping_add(1);
        }
    }
    1
}

/// `MD2ref`: 0 or -1.
fn md2ref(inp: &mut Input, reg: Option<&str>, out: &mut dyn Write, verbose: bool) -> i32 {
    let h = inp.header.clone();
    let h = &h;
    let n_targets = h.parsed().reference_sequences().len() as i32;
    let mut iter: Option<Itr> = None;
    // `*` on an indexed BAM: the shared reader has no unplaced-read query for BAM, so stream
    // the file and keep the records after the placed ones (tid -1), which is what htslib's
    // HTS_IDX_NOCOOR iterator reads from a sorted file.
    let mut nocoor = false;
    match reg {
        Some(reg) => {
            let r = region::parse(reg, h).ok();
            if r == Some(region::Region::Unmapped) && inp.format == Format::Bam {
                nocoor = true;
                // htslib's BAM iterator for `*` (hts_itr_query with HTS_IDX_NOCOOR) leaves tid,
                // beg and end at calloc's 0, so a `*` with no reads names reference 0.
                iter = Some(Itr {
                    tid: 0,
                    beg: 0,
                    end: 0,
                });
                inp.stream_all();
            } else {
                match r.and_then(|r| inp.query_region(&r)) {
                    Some(it) => iter = Some(it),
                    None => {
                        eprintln!("samtools reference: failed to parse region '{reg}'");
                        return -1;
                    }
                }
            }
        }
        None => inp.stream_all(),
    }

    let mut b = Bam::default();
    let mut last_tid = -99i32;
    let mut ref_len = 0usize;
    let mut buf: Vec<u8> = Vec::new();
    let mut read_err = false;
    loop {
        match inp.next(&mut b) {
            Ok(true) => {}
            Ok(false) => break,
            Err(_) => {
                read_err = true;
                break;
            }
        }
        if iter.is_none() && inp.check_range(&b, n_targets).is_err() {
            read_err = true;
            break;
        }
        if nocoor && b.tid() != -1 {
            continue;
        }
        if b.tid() != last_tid {
            if last_tid >= 0
                && !dump_ref(
                    out,
                    h,
                    iter.as_mut(),
                    last_tid,
                    &buf,
                    ref_len as u64,
                    verbose,
                )
            {
                return -1;
            }
            last_tid = b.tid();
            ref_len = tid2len(h, last_tid) as usize;
            if ref_len > 0 {
                buf.clear();
                buf.resize(ref_len, b'N');
            }
        }
        if build_ref(&b, &mut buf[..ref_len]) < 0 {
            return -1;
        }
    }

    if last_tid >= 0 {
        if !dump_ref(
            out,
            h,
            iter.as_mut(),
            last_tid,
            &buf,
            ref_len as u64,
            verbose,
        ) {
            return -1;
        }
    } else if let Some(it) = iter.as_mut()
        && !dump_empty_region(out, h, it, verbose)
    {
        return -1;
    }
    if read_err { -1 } else { 0 }
}
