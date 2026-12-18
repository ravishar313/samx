//! `samx targetcut`: samtools 1.25 `cut_target.c` (`main_cut_target`).
//!
//! Per position, a consensus base and quality from the pileup (`gencns`, htslib's error model),
//! then per reference a two-state HMM over the positions (`process_cns`) whose "in target"
//! runs are printed as SAM-like lines. With `-f`, reads get BAQ (`sam_prob_realn(b, ref, len,
//! APPLY|EXTEND)`) before they enter the pileup.
//!
//! Input is decoded on its own thread (samx_core::pileup::input); everything else follows
//! samtools step by step, including its quirks: the backtrack never sets position 0's state, the
//! last reference is processed even after a read error, and `--threads` is rejected.

pub mod errmod;
pub mod fuzzing;

use std::io::{self, BufWriter, Write};
use std::sync::Arc;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use anyhow::Result;
use samx_core::faidx::Faidx;
use samx_core::header::Header;
use samx_core::pileup::bam::SEQ_NT16_INT;
use samx_core::pileup::baq::Baq;
use samx_core::pileup::input::{Input, InputOpts, OpenError};
use samx_core::pileup::{Bam, Plp, PlpError};

use super::htsopts::{self, Ev, Global, code};
use errmod::{Drand48, ErrMod, c_int};

/// `BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP`
pub const SKIP_FLAGS: u16 = 0x4 | 0x100 | 0x200 | 0x400;

const SHORT: &str = "f:Q:i:o:0:1:2:";

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 'f', '-')`
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, 'f' as u32),
    ("threads", true, '?' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

/// `score_param_t`: emission scores `e[state][class]` and transition scores `p[from][to]`.
#[derive(Clone, Copy)]
struct Param {
    e: [[i32; 3]; 2],
    p: [[i32; 2]; 2],
}

const G_PARAM: Param = Param {
    e: [[0, 0, 0], [-4, 1, 6]],
    p: [[0, -14000], [0, 0]],
};

fn usage() -> Result<u8> {
    let _ = io::stdout().flush();
    eprintln!("Usage: samtools targetcut [-Q minQ] [-i inPen] [-0 em0] [-1 em1] [-2 em2] <in.bam>");
    eprint!("{}", global_help("-.--f--."));
    Ok(1)
}

pub use super::htsopts::global_help;

fn print_error(msg: &str) {
    let _ = io::stdout().flush();
    eprintln!("samtools targetcut: {msg}");
}

pub fn tid2name(h: &Header, tid: i32) -> &[u8] {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.parsed().reference_sequences().get_index(t))
        .map_or(&[][..], |(n, _)| n.as_ref())
}

fn tid2len(h: &Header, tid: i32) -> i64 {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.parsed().reference_sequences().get_index(t))
        .map_or(0, |(_, r)| usize::from(r.length()) as i64)
}

/// `bam_plp_auto` (the 32-bit API): positions from `INT_MAX` on are an error.
pub fn plp_auto32<D: Default, F>(
    plp: &mut Plp<D>,
    read: &mut F,
) -> std::result::Result<Option<(i32, i64)>, PlpError>
where
    F: FnMut(&mut Bam) -> io::Result<bool>,
{
    match plp.auto(read)? {
        Some((_, p)) if p >= i64::from(i32::MAX) => {
            let _ = io::stdout().flush();
            eprintln!("[E::bam_plp_auto] Position {p} too large");
            Err(PlpError::PosTooLarge(p))
        }
        r => Ok(r),
    }
}

/// Log a pileup error as htslib does (read errors were reported by the reader).
pub fn report_plp_error(e: &PlpError) {
    let _ = io::stdout().flush();
    match e {
        PlpError::Unsorted(m) if m.starts_with("Unsorted") => {
            eprintln!("[E::bam_plp64_next] {m}")
        }
        PlpError::Unsorted(m) => eprintln!("[E::bam_plp_push] {m}"),
        PlpError::Cigar => eprintln!("[E::resolve_cigar2] {e}"),
        _ => {}
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    run_to(
        args,
        &mut io::stdout().lock(),
        samx_core::threads::default_extra(),
    )
}

/// `run` writing to `out`, with `extra` extra threads (0 for the fuzz target).
pub(crate) fn run_to(args: &[String], out: &mut dyn Write, extra: usize) -> Result<u8> {
    let parsed = htsopts::getopt(args, SHORT, LONG);
    let mut usage_flag = false;
    let mut min_baseq = 13i32;
    let mut param = G_PARAM;
    let mut ga = Global::default();
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("targetcut: {m}");
                usage_flag = true;
                continue;
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'Q' => min_baseq = htsopts::atoi(&v),
            'i' => param.p[0][1] = htsopts::atoi(&v).wrapping_neg(),
            '0' => param.e[1][0] = htsopts::atoi(&v),
            '1' => param.e[1][1] = htsopts::atoi(&v),
            '2' => param.e[1][2] = htsopts::atoi(&v),
            '?' => usage_flag = true,
            'f' => {
                ga.apply(code::REFERENCE, &v);
            }
            _ => {
                if !ga.apply(c, &v) {
                    usage_flag = true;
                }
            }
        }
    }
    let mut fai = None;
    if let Some(r) = &ga.reference {
        match Faidx::load3(r, None, None, samx_core::faidx::index::Format::Fasta) {
            Ok(f) => fai = Some(f),
            Err(()) => {
                let _ = io::stdout().flush();
                eprintln!("[main_cut_target] fail to load the fasta index.");
            }
        }
    }
    if usage_flag || parsed.positional.is_empty() {
        return usage();
    }
    let path = &parsed.positional[0];
    // With BAQ, the extra threads realign reads; the reader decodes on its own thread only.
    let baq_workers = if fai.is_some() { extra } else { 0 };
    let opts = InputOpts {
        reference: ga.input_reference(),
        threads: if baq_workers > 0 { 0 } else { extra },
        decode_md: false,
        shared_reference: false,
        filter: samx_core::pileup::input::input_filter(
            ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        ),
    };
    let mut input = match Input::open(path, None, false, &opts) {
        Ok(i) => i,
        Err(OpenError::Open(m)) => {
            print_error(&format!("can't open \"{path}\": {m}"));
            return Ok(1);
        }
        Err(_) => {
            print_error(&format!("couldn't read header for \"{path}\""));
            return Ok(1);
        }
    };
    input.stream_all();
    let header = input.header.clone();

    let mut out = BufWriter::with_capacity(1 << 16, out);
    let mut ct = Ct {
        min_baseq,
        bases: Vec::new(),
        em: ErrMod::default(),
        rng: Drand48::new(),
    };
    let mut plp: Plp<()> = Plp::new();
    let mut src = Source::new(input, fai, header.clone(), baq_workers);
    let mut read = |b: &mut Bam| src.next(b);

    let mut status = 0u8;
    let mut lasttid = -1i32;
    let mut l: i64 = 0;
    let mut cns: Vec<u16> = Vec::new();
    let mut read_failed = false;
    let mut write_ok = true;
    loop {
        let (tid, pos) = match plp_auto32(&mut plp, &mut read) {
            Ok(Some(p)) => p,
            Ok(None) => break,
            Err(e) => {
                report_plp_error(&e);
                read_failed = true;
                break;
            }
        };
        if tid < 0 {
            break;
        }
        if tid != lasttid {
            write_ok &= process_cns(&mut out, &param, tid2name(&header, lasttid), l, &cns);
            l = tid2len(&header, tid);
            cns.clear();
            cns.resize(usize::try_from(l).unwrap_or(0), 0);
            lasttid = tid;
        }
        if pos < l {
            let entries = plp.entries();
            cns[pos as usize] = ct.gencns(&plp, entries);
        } else {
            let _ = out.flush();
            print_error(&format!(
                "alignments in \"{path}\" extend beyond reference length in header"
            ));
            status = 1;
            break;
        }
    }
    if status == 0 {
        write_ok &= process_cns(&mut out, &param, tid2name(&header, lasttid), l, &cns);
        if read_failed {
            let _ = out.flush();
            print_error(&format!("error reading from \"{path}\""));
            status = 1;
        }
    }
    if out.flush().is_err() || !write_ok {
        // printf's failures go unnoticed by samtools; a closed pipe ends the run quietly.
        return Ok(status);
    }
    Ok(status)
}

struct Ct {
    min_baseq: i32,
    bases: Vec<u16>,
    em: ErrMod,
    rng: Drand48,
}

impl Ct {
    /// `gencns`: `qual<<10 | base<<8 | min(depth, 255)`, or 0 when no base passes.
    fn gencns(&mut self, plp: &Plp<()>, entries: &[samx_core::pileup::Entry]) -> u16 {
        self.bases.clear();
        for p in entries {
            let b = plp.bam(p.node);
            if p.is_refskip || p.is_del || p.qpos as usize >= b.l_qseq() {
                continue;
            }
            let qpos = p.qpos as usize;
            let base_q = i32::from(b.qual()[qpos]);
            if base_q < self.min_baseq {
                continue;
            }
            let base = SEQ_NT16_INT[b.seqi(qpos) as usize];
            if base > 3 {
                continue;
            }
            let q = base_q.min(i32::from(b.mapq())).clamp(4, 63);
            self.bases
                .push((q << 5 | i32::from(b.is_rev()) << 4 | i32::from(base)) as u16);
        }
        let k = self.bases.len();
        if k == 0 {
            return 0;
        }
        let q = self.em.cal(&mut self.bases, &mut self.rng);
        let mut sum = [0i32; 4];
        for (i, s) in sum.iter_mut().enumerate() {
            *s = c_int(f64::from(q[i << 2 | i]) + 0.499).wrapping_shl(2) | i as i32;
        }
        for i in 1..4 {
            let mut j = i;
            while j > 0 && sum[j] < sum[j - 1] {
                sum.swap(j, j - 1);
                j -= 1;
            }
        }
        let qual = (sum[1] >> 2) - (sum[0] >> 2);
        let k = k.min(255) as i32;
        let ret = qual.min(63).wrapping_shl(2) | (sum[0] & 3);
        (ret << 8 | k) as u16
    }
}

/// `process_cns`: the HMM over one reference and its output lines. `false` on a write error.
fn process_cns(out: &mut impl Write, g: &Param, name: &[u8], l: i64, cns: &[u16]) -> bool {
    let l = usize::try_from(l).unwrap_or(0).min(cns.len());
    if l == 0 {
        return true;
    }
    let mut b = vec![0u8; l];
    let mut prev = [0i32; 2];
    for i in 0..l {
        let c = if cns[i] == 0 {
            0
        } else if cns[i] >> 8 == 0 {
            1
        } else {
            2
        };
        let mut curr = [0i32; 2];
        let tmp0 = prev[0].wrapping_add(g.e[0][c]).wrapping_add(g.p[0][0]);
        let tmp1 = prev[1].wrapping_add(g.e[0][c]).wrapping_add(g.p[1][0]);
        if tmp0 > tmp1 {
            curr[0] = tmp0;
            b[i] = 0;
        } else {
            curr[0] = tmp1;
            b[i] = 1;
        }
        let tmp0 = prev[0].wrapping_add(g.e[1][c]).wrapping_add(g.p[0][1]);
        let tmp1 = prev[1].wrapping_add(g.e[1][c]).wrapping_add(g.p[1][1]);
        if tmp0 > tmp1 {
            curr[1] = tmp0;
        } else {
            curr[1] = tmp1;
            b[i] |= 1 << 1;
        }
        prev = curr;
    }
    let mut s: usize = if prev[0] > prev[1] { 0 } else { 1 };
    for i in (1..l).rev() {
        b[i] |= (s as u8) << 2;
        s = usize::from(b[i] >> s & 1);
    }
    let mut line = Vec::with_capacity(256);
    let mut start: Option<usize> = None;
    for i in 0..=l {
        let st = if i < l { b[i] >> 2 & 3 } else { 0 };
        if i == l || (st == 0 && start.is_some()) {
            if let Some(s) = start {
                line.clear();
                line.extend_from_slice(name);
                let _ = write!(line, ":{}-{i}\t0\t", s + 1);
                line.extend_from_slice(name);
                let _ = write!(line, "\t{}\t60\t{}M\t*\t0\t0\t", s + 1, i - s);
                for &c in &cns[s..i] {
                    let c = c >> 8;
                    line.push(if c == 0 {
                        b'N'
                    } else {
                        b"ACGT"[usize::from(c & 3)]
                    });
                }
                line.push(b'\t');
                for &c in &cns[s..i] {
                    line.push(33 + (c >> 8 >> 2) as u8);
                }
                line.push(b'\n');
                if out.write_all(&line).is_err() {
                    return false;
                }
            }
            start = None;
        } else if st != 0 && start.is_none() {
            start = Some(i);
        }
    }
    true
}

/// `read_aln`: records that pass the flag filter, realigned (BAQ) when there is a reference.
// One per run: the size of the inline variant does not matter.
#[allow(clippy::large_enum_variant)]
enum Source {
    Inline {
        input: Input,
        fai: Option<Faidx>,
        header: Header,
        n_targets: i32,
        baq: Baq,
        ref_tid: i32,
        rf: Vec<u8>,
    },
    /// BAQ on worker threads: batches arrive in input order.
    Threaded {
        rx: Receiver<Batch>,
        cur: Vec<Bam>,
        at: usize,
        done: bool,
        _worker: std::thread::JoinHandle<()>,
    },
}

enum Batch {
    Recs(Vec<Bam>),
    Err(io::Error),
    End,
}

const BAQ_BATCH: usize = 2048;
const BAQ_BATCH_BYTES: usize = 4 << 20;

impl Source {
    fn new(input: Input, fai: Option<Faidx>, header: Header, workers: usize) -> Source {
        let n_targets = header.parsed().reference_sequences().len() as i32;
        match fai {
            Some(fai) if workers > 0 => {
                let (tx, rx) = sync_channel(4);
                let worker = std::thread::spawn(move || {
                    baq_producer(input, fai, &header, n_targets, workers, &tx)
                });
                Source::Threaded {
                    rx,
                    cur: Vec::new(),
                    at: 0,
                    done: false,
                    _worker: worker,
                }
            }
            fai => Source::Inline {
                input,
                fai,
                header,
                n_targets,
                baq: Baq::default(),
                ref_tid: -1,
                rf: Vec::new(),
            },
        }
    }

    fn next(&mut self, b: &mut Bam) -> io::Result<bool> {
        match self {
            Source::Inline {
                input,
                fai,
                header,
                n_targets,
                baq,
                ref_tid,
                rf,
            } => loop {
                if !input.next(b)? {
                    return Ok(false);
                }
                input.check_range(b, *n_targets)?;
                if b.flag() & SKIP_FLAGS != 0 {
                    continue;
                }
                if let Some(fai) = fai.as_mut()
                    && b.tid() >= 0
                {
                    if b.tid() != *ref_tid {
                        *rf = fai.fetch(tid2name(header, b.tid())).unwrap_or_default();
                        *ref_tid = b.tid();
                    }
                    baq.realn(b, rf, 1 << 1 | 1);
                }
                return Ok(true);
            },
            Source::Threaded {
                rx, cur, at, done, ..
            } => loop {
                if *done {
                    return Ok(false);
                }
                if *at < cur.len() {
                    std::mem::swap(b, &mut cur[*at]);
                    *at += 1;
                    return Ok(true);
                }
                match rx.recv() {
                    Ok(Batch::Recs(v)) => {
                        *cur = v;
                        *at = 0;
                    }
                    Ok(Batch::Err(e)) => {
                        *done = true;
                        return Err(e);
                    }
                    Ok(Batch::End) => {
                        *done = true;
                        return Ok(false);
                    }
                    Err(_) => {
                        *done = true;
                        return Err(io::Error::other("BAQ worker thread failed"));
                    }
                }
            },
        }
    }
}

/// Read and filter records, fetch each reference as `read_aln` does (on a change of `tid`),
/// realign batches on `workers` threads and send them on in order.
fn baq_producer(
    mut input: Input,
    mut fai: Faidx,
    header: &Header,
    n_targets: i32,
    workers: usize,
    tx: &SyncSender<Batch>,
) {
    let mut ref_tid = -1i32;
    let mut rf: Arc<Vec<u8>> = Arc::new(Vec::new());
    let mut baqs: Vec<Baq> = (0..workers).map(|_| Baq::default()).collect();
    loop {
        let mut recs: Vec<Bam> = Vec::with_capacity(BAQ_BATCH);
        let mut refs: Vec<Arc<Vec<u8>>> = Vec::with_capacity(BAQ_BATCH);
        let mut bytes = 0usize;
        let mut stop: Option<Batch> = None;
        while recs.len() < BAQ_BATCH && (recs.is_empty() || bytes < BAQ_BATCH_BYTES) {
            let mut b = Bam::default();
            match input.next(&mut b) {
                Ok(true) => {}
                Ok(false) => {
                    stop = Some(Batch::End);
                    break;
                }
                Err(e) => {
                    stop = Some(Batch::Err(e));
                    break;
                }
            }
            if let Err(e) = input.check_range(&b, n_targets) {
                stop = Some(Batch::Err(e));
                break;
            }
            if b.flag() & SKIP_FLAGS != 0 {
                continue;
            }
            if b.tid() >= 0 && b.tid() != ref_tid {
                rf = Arc::new(fai.fetch(tid2name(header, b.tid())).unwrap_or_default());
                ref_tid = b.tid();
            }
            bytes += b.data.len();
            refs.push(rf.clone());
            recs.push(b);
        }
        if !recs.is_empty() {
            let per = recs.len().div_ceil(workers).max(1);
            std::thread::scope(|s| {
                let mut jobs = recs
                    .chunks_mut(per)
                    .zip(refs.chunks(per))
                    .zip(baqs.iter_mut());
                let first = jobs.next();
                for ((chunk, rs), baq) in jobs {
                    s.spawn(move || realn_all(chunk, rs, baq));
                }
                if let Some(((chunk, rs), baq)) = first {
                    realn_all(chunk, rs, baq);
                }
            });
            if tx.send(Batch::Recs(recs)).is_err() {
                return;
            }
        }
        if let Some(s) = stop {
            let _ = tx.send(s);
            return;
        }
    }
}

fn realn_all(recs: &mut [Bam], refs: &[Arc<Vec<u8>>], baq: &mut Baq) {
    let mapped = recs
        .iter_mut()
        .zip(refs)
        .filter(|(b, _)| b.tid() >= 0)
        .map(|(b, r)| (b, r.as_slice()));
    baq.realn_batch(mapped, 1 << 1 | 1);
}
