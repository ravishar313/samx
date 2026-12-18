//! `astats_t` and the statistics of samtools 1.25 `amplicon_stats.c`: amplicon locations from
//! the primer BED (`bed2amplicon`), the position-to-amplicon lookup, per-read accumulation
//! (`accumulate_stats`), folding a file's statistics into the combined ones (`append_lstats`)
//! and the report (`dump_stats`).

#![allow(clippy::needless_range_loop, clippy::result_unit_err)]

use std::collections::HashMap;
use std::hash::{BuildHasherDefault, Hasher};

use samx_core::sort::record::RawRecord;

use super::khash;
use crate::cmd::ampliconclip::bed::List;
use crate::cmd::rawbam as rb;

pub const MAX_DEPTH: usize = 5;
pub const MAX_PRIMER_PER_AMPLICON: usize = 4;

/// The settings `accumulate_stats` and `dump_stats` use (`astats_args_t`).
#[derive(Clone, Debug)]
pub struct Args {
    pub flag_require: u32,
    pub flag_filter: u32,
    pub max_delta: i32,
    pub min_depth: [i32; MAX_DEPTH],
    pub max_amp: i32,
    pub max_amp_len: i32,
    pub depth_bin: f64,
    pub tlen_adj: i32,
    pub tcoord_min_count: i32,
    pub tcoord_bin: i32,
    pub multi_ref: bool,
}

impl Default for Args {
    fn default() -> Self {
        Args {
            flag_require: 0,
            flag_filter: 0x10B04,
            max_delta: 30,
            min_depth: [1, 0, 0, 0, 0],
            max_amp: 1000,
            max_amp_len: 1000,
            depth_bin: 0.01,
            tlen_adj: 0,
            tcoord_min_count: 10,
            tcoord_bin: 1,
            multi_ref: true,
        }
    }
}

/// A word-at-a-time multiply-rotate hash (FxHash style, with a final mix for the table's high
/// control bits) for the read-name table, which is only looked up, never iterated.
#[derive(Default)]
pub struct NameHasher(u64);

const NAME_K: u64 = 0x517c_c1b7_2722_0a95;

impl NameHasher {
    #[inline]
    fn add(&mut self, w: u64) {
        self.0 = (self.0.rotate_left(5) ^ w).wrapping_mul(NAME_K);
    }
}

impl Hasher for NameHasher {
    #[inline]
    fn finish(&self) -> u64 {
        let h = self.0;
        (h ^ (h >> 31)).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (h >> 17)
    }
    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        let (chunks, r) = bytes.as_chunks::<8>();
        for c in chunks {
            self.add(u64::from_le_bytes(*c));
        }
        if !r.is_empty() {
            let mut w = [0u8; 8];
            w[..r.len()].copy_from_slice(r);
            self.add(u64::from_le_bytes(w));
        }
    }
    #[inline]
    fn write_usize(&mut self, n: usize) {
        self.add(n as u64);
    }
}

/// `amplicon_t`
#[derive(Clone, Debug, Default)]
pub struct Amplicon {
    pub left: [i64; MAX_PRIMER_PER_AMPLICON],
    pub nleft: usize,
    pub right: [i64; MAX_PRIMER_PER_AMPLICON],
    pub nright: usize,
    pub max_left: i64,
    pub min_right: i64,
    pub min_left: i64,
    pub max_right: i64,
}

/// `astats_t`, sized for `namp` amplicons (samtools sizes it for `max_amp`; only the first
/// `namp` are ever used).
#[derive(Clone, Debug)]
pub struct Stats {
    pub nseq: i32,
    pub nfiltered: i32,
    pub nfailprimer: i32,
    pub max_amp_len: i32,
    pub max_len: i64,
    pub nreads: Vec<i64>,
    pub nreads2: Vec<i64>,
    pub nfull_reads: Vec<f64>,
    pub nrperc: Vec<f64>,
    pub nrperc2: Vec<f64>,
    pub nbases: Vec<i64>,
    pub nbases2: Vec<i64>,
    /// `[namp][max_amp_len]`
    pub coverage: Vec<i64>,
    pub covered_perc: Vec<[f64; MAX_DEPTH]>,
    pub covered_perc2: Vec<[f64; MAX_DEPTH]>,
    /// `[namp + 1]`: index 0 is "no amplicon".
    pub tcoord: Vec<khash::Map>,
    pub amp_dist: Vec<[i32; 3]>,
    pub depth_valid: Vec<i32>,
    pub depth_all: Vec<i32>,
    /// `depth_valid` and `depth_all` are zero outside `[lo, hi)` (empty when `lo >= hi`): the
    /// positions written since the last reset. samtools clears and adds the whole reference;
    /// samx only this range, which gives the same values.
    pub depth_span: (usize, usize),
    pub qend: HashMap<Vec<u8>, i64, BuildHasherDefault<NameHasher>>,
}

impl Stats {
    /// `stats_alloc`; `None` where samtools' `calloc` fails (a negative `-a` or an overflowing
    /// `max_amp * max_amp_len`).
    pub fn alloc(max_len: i64, namp: usize, max_amp: i32, max_amp_len: i32) -> Option<Self> {
        if max_amp < 0 || max_amp.wrapping_mul(max_amp_len) < 0 || max_len < 0 {
            return None;
        }
        let cov = namp * max_amp_len.max(0) as usize;
        Some(Stats {
            nseq: 0,
            nfiltered: 0,
            nfailprimer: 0,
            max_amp_len,
            max_len,
            nreads: vec![0; namp],
            nreads2: vec![0; namp],
            nfull_reads: vec![0.0; namp],
            nrperc: vec![0.0; namp],
            nrperc2: vec![0.0; namp],
            nbases: vec![0; namp],
            nbases2: vec![0; namp],
            coverage: vec![0; cov],
            covered_perc: vec![[0.0; MAX_DEPTH]; namp],
            covered_perc2: vec![[0.0; MAX_DEPTH]; namp],
            tcoord: vec![khash::Map::new(); namp + 1],
            amp_dist: vec![[0; 3]; namp],
            depth_valid: vec![0; max_len as usize],
            depth_all: vec![0; max_len as usize],
            depth_span: (usize::MAX, 0),
            qend: HashMap::default(),
        })
    }

    /// `stats_reset`
    pub fn reset(&mut self) {
        self.nseq = 0;
        self.nfiltered = 0;
        self.nfailprimer = 0;
        self.nreads.fill(0);
        self.nreads2.fill(0);
        self.nfull_reads.fill(0.0);
        self.nrperc.fill(0.0);
        self.nrperc2.fill(0.0);
        self.nbases.fill(0);
        self.nbases2.fill(0);
        self.coverage.fill(0);
        self.covered_perc.fill([0.0; MAX_DEPTH]);
        self.covered_perc2.fill([0.0; MAX_DEPTH]);
        // Common keys are kept with a zero count; rare ones are deleted (bucket layout matters).
        for t in &mut self.tcoord {
            for k in 0..t.end() {
                if t.exists(k) {
                    if t.val(k) < 5 {
                        t.del(k);
                    } else {
                        *t.val_mut(k) = 0;
                    }
                }
            }
        }
        self.qend.clear();
        let (lo, hi) = self.depth_span;
        if lo < hi {
            self.depth_valid[lo..hi].fill(0);
            self.depth_all[lo..hi].fill(0);
        }
        self.depth_span = (usize::MAX, 0);
        self.amp_dist.fill([0; 3]);
    }

    /// Positions `[lo, hi)` of the depth arrays are about to be written.
    #[inline]
    fn touch(&mut self, lo: usize, hi: usize) {
        self.depth_span.0 = self.depth_span.0.min(lo);
        self.depth_span.1 = self.depth_span.1.max(hi);
    }

    #[inline]
    fn cov(&self, anum: usize, off: i64) -> i64 {
        let mal = i64::from(self.max_amp_len);
        if off < 0 || off >= mal {
            return 0;
        }
        let i = (anum as i64).saturating_mul(mal).saturating_add(off);
        usize::try_from(i)
            .ok()
            .and_then(|i| self.coverage.get(i))
            .copied()
            .unwrap_or(0)
    }

    /// Over `j` in `[j0, stop)`: how many positions, and how many with
    /// `cov(anum, j - offset) >= md` (wrapping), as samtools' loop counts them. Positions outside
    /// the `max_amp_len` window have coverage 0, so a long span (BED coordinates near the `i64`
    /// limits give ~2^63 positions, which samtools walks one by one) is counted from the window.
    fn span_count(&self, anum: usize, j0: i64, stop: i64, offset: i64, md: i64) -> (i128, i128) {
        if j0 >= stop {
            return (0, 0);
        }
        let span = i128::from(stop) - i128::from(j0);
        let mal = i64::from(self.max_amp_len).max(0);
        let mut covered = 0i128;
        if span <= i128::from(mal) {
            for j in j0..stop {
                if self.cov(anum, j.wrapping_sub(offset)) >= md {
                    covered += 1;
                }
            }
            return (span, covered);
        }
        let mut inside = 0i128;
        for t in 0..mal {
            let j = offset.wrapping_add(t);
            if j >= j0 && j < stop {
                inside += 1;
                if self.cov(anum, t) >= md {
                    covered += 1;
                }
            }
        }
        if md <= 0 {
            covered += span - inside;
        }
        (span, covered)
    }
}

/// `amplicons_t`: one reference of the SAM header.
#[derive(Debug, Default)]
pub struct Ref {
    pub namp: usize,
    pub len: i64,
    /// Index into the BED's references (`None`: no primers on this reference).
    pub sites: Option<usize>,
    pub amp: Vec<Amplicon>,
    pub lstats: Option<Box<Stats>>,
    pub gstats: Option<Box<Stats>>,
    pub name: Vec<u8>,
    pub first_amp: usize,
}

/// `count_amplicon`
pub fn count_amplicon(sites: &List) -> usize {
    let mut namp = 0;
    let mut last_rev = false;
    for e in &sites.bp {
        if !e.rev && last_rev {
            namp += 1;
        }
        last_rev = e.rev;
    }
    namp + 1
}

/// `bed2amplicon`: fill `amp`, print the AMPLICON lines; `Err` after printing samtools' error.
#[allow(clippy::too_many_arguments)]
pub fn bed2amplicon(
    args: &Args,
    sites: &List,
    amp: &mut [Amplicon],
    namp: &mut usize,
    do_title: bool,
    rname: &[u8],
    first_amp: usize,
    o: &mut Vec<u8>,
) -> Result<i64, ()> {
    let mut max_right: i64 = 0;
    *namp = 0;
    let mut last_rev = false;
    let init = |a: &mut Amplicon| {
        a.max_left = 0;
        a.min_right = i64::MAX;
        a.min_left = i64::MAX;
        a.max_right = 0;
    };
    init(&mut amp[0]);
    if do_title {
        o.extend_from_slice(b"# Amplicon locations from BED file.\n");
        o.extend_from_slice(
            b"# LEFT/RIGHT are <start>-<end> format and comma-separated for alt-primers.\n",
        );
        if args.multi_ref {
            o.extend_from_slice(b"#\n# AMPLICON\tREF\tNUMBER\tLEFT\tRIGHT\n");
        } else {
            o.extend_from_slice(b"#\n# AMPLICON\tNUMBER\tLEFT\tRIGHT\n");
        }
    }
    let mut j: usize = 0;
    for (i, e) in sites.bp.iter().enumerate() {
        if i == 0 && e.rev {
            eprintln!("[ampliconstats] error: BED file should start with the + strand primer");
            return Err(());
        }
        if !e.rev && last_rev {
            j += 1;
            if j as i64 >= i64::from(args.max_amp) {
                eprintln!(
                    "[ampliconstats] error: too many amplicons ({j}). Use -a option to raise this."
                );
                return Err(());
            }
            init(&mut amp[j]);
        }
        let a = &mut amp[j];
        if !e.rev {
            if i == 0 || last_rev {
                if j > 0 {
                    o.push(b'\n');
                }
                if args.multi_ref {
                    o.extend_from_slice(b"AMPLICON\t");
                    o.extend_from_slice(rname);
                    o.extend_from_slice(format!("\t{}", j + 1 + first_amp).as_bytes());
                } else {
                    o.extend_from_slice(format!("AMPLICON\t{}", j + 1).as_bytes());
                }
            }
            if a.nleft >= MAX_PRIMER_PER_AMPLICON {
                eprintln!(
                    "samtools ampliconstats: too many primers per amplicon ({MAX_PRIMER_PER_AMPLICON})."
                );
                return Err(());
            }
            a.left[a.nleft] = e.right;
            a.nleft += 1;
            let r1 = e.right.wrapping_add(1);
            if a.max_left < r1 {
                a.max_left = r1;
            }
            if a.min_left > r1 {
                a.min_left = r1;
            }
            o.push(if a.nleft > 1 { b',' } else { b'\t' });
            o.extend_from_slice(format!("{}-{}", e.left.wrapping_add(1), e.right).as_bytes());
        } else {
            if a.nright >= MAX_PRIMER_PER_AMPLICON {
                eprintln!(
                    "samtools ampliconstats: too many primers per amplicon ({MAX_PRIMER_PER_AMPLICON})"
                );
                return Err(());
            }
            a.right[a.nright] = e.left;
            a.nright += 1;
            let l1 = e.left.wrapping_sub(1);
            if a.min_right > l1 {
                a.min_right = l1;
            }
            if a.max_right < l1 {
                a.max_right = l1;
                let alen = a.max_right.wrapping_sub(a.min_left).wrapping_add(1);
                if alen >= i64::from(args.max_amp_len) {
                    eprintln!(
                        "[ampliconstats] error: amplicon longer ({}) than max_amp_len option ({})",
                        alen.wrapping_add(1) as i32,
                        args.max_amp_len
                    );
                    return Err(());
                }
                if max_right < a.max_right {
                    max_right = a.max_right;
                }
            }
            o.push(if a.nright > 1 { b',' } else { b'\t' });
            o.extend_from_slice(format!("{}-{}", e.left.wrapping_add(1), e.right).as_bytes());
        }
        last_rev = e.rev;
    }
    if !last_rev {
        o.push(b'\n');
        eprintln!("[ampliconstats] error: bed file does not end on a reverse strand primer.");
        return Err(());
    }
    j += 1;
    *namp = j;
    o.push(b'\n');
    if j as i64 >= i64::from(args.max_amp) {
        eprintln!("[ampliconstats] error: too many amplicons ({j}). Use -a option to raise this.");
        return Err(());
    }
    Ok(max_right)
}

/// Entries per page of a [`Table`].
const PAGE_BITS: usize = 12;
const PAGE: usize = 1 << PAGE_BITS;

/// A position-to-amplicon table: -1 everywhere except where [`Table::fill`] set something. Pages
/// of [`PAGE`] entries exist only once something other than -1 is written to them, so a table
/// over a long reference costs only the pages around the primers (samtools' flat `int` tables
/// take 4 bytes a base).
#[derive(Default)]
pub struct Table {
    pages: Vec<Option<Box<[i32]>>>,
}

impl Table {
    #[inline]
    fn get(&self, i: i64) -> i32 {
        if i < 0 {
            return -1;
        }
        let i = i as usize;
        match self.pages.get(i >> PAGE_BITS) {
            Some(Some(p)) => p[i & (PAGE - 1)],
            _ => -1,
        }
    }

    /// Set entries `lo..hi` to `v`.
    fn fill(&mut self, lo: usize, hi: usize, v: i32) {
        let mut at = lo;
        while at < hi {
            let pi = at >> PAGE_BITS;
            let stop = hi.min((pi + 1) << PAGE_BITS);
            if pi >= self.pages.len() {
                if v == -1 {
                    // Nothing past the last page holds anything else.
                    return;
                }
                self.pages.resize_with(pi + 1, || None);
            }
            let slot = &mut self.pages[pi];
            if slot.is_none() && v != -1 {
                *slot = Some(vec![-1i32; PAGE].into_boxed_slice());
            }
            if let Some(p) = slot {
                p[at & (PAGE - 1)..(at & (PAGE - 1)) + (stop - at)].fill(v);
            }
            at = stop;
        }
    }
}

/// The position-to-amplicon tables (`pos2start`, `pos2end`): shared by all references and
/// files and re-filled for each new reference, as in samtools. Positions at or past the current
/// reference's length keep what an earlier, longer reference left.
#[derive(Default)]
pub struct Lookup {
    pub start: Table,
    pub end: Table,
    /// Where the tables may hold something other than -1: `(end table, lo, hi)` index ranges
    /// set by earlier calls. samtools refills `[0, len)` with -1 each time; samx clears these.
    set: Vec<(bool, usize, usize)>,
}

impl Lookup {
    /// `initialise_amp_pos_lookup`
    pub fn init(&mut self, args: &Args, r: &Ref) {
        let max_len = r.len;
        // Positions below the reference length go back to -1; past it they keep what an
        // earlier, longer reference left.
        let n = max_len.max(0) as usize;
        let mut kept = Vec::new();
        for (is_end, lo, hi) in self.set.drain(..) {
            let tab = if is_end {
                &mut self.end
            } else {
                &mut self.start
            };
            let h = hi.min(n);
            if lo < h {
                tab.fill(lo, h, -1);
            }
            if hi > n {
                kept.push((is_end, lo.max(n), hi));
            }
        }
        self.set = kept;
        let d = i64::from(args.max_delta);
        for (i, a) in r.amp.iter().take(r.namp).enumerate() {
            for (prims, is_end) in [(&a.left[..a.nleft], false), (&a.right[..a.nright], true)] {
                let tab = if is_end {
                    &mut self.end
                } else {
                    &mut self.start
                };
                for &p0 in prims {
                    let lo = p0.saturating_sub(d).max(1);
                    let hi = p0.saturating_add(d).min(max_len);
                    if lo <= hi {
                        // 1-based lo..=hi
                        tab.fill((lo - 1) as usize, hi as usize, i as i32);
                        self.set.push((is_end, (lo - 1) as usize, hi as usize));
                    }
                }
            }
        }
    }

    #[inline]
    fn get(t: &Table, i: i64) -> i32 {
        t.get(i)
    }
}

const BAM_FPAIRED: u16 = 1;
const BAM_FUNMAP: u16 = 4;
const BAM_FMUNMAP: u16 = 8;
const BAM_FREVERSE: u16 = 16;
const BAM_FSECONDARY: u16 = 256;
const BAM_FSUPPLEMENTARY: u16 = 2048;

/// `accumulate_stats` for a record on reference `r`.
pub fn accumulate(args: &Args, r: &mut Ref, lk: &Lookup, b: &[u8]) {
    let Some(stats) = r.lstats.as_deref_mut() else {
        return;
    };
    let amp = &r.amp;
    // `int len = amps[ref].len;`
    let len = i64::from(r.len as i32);
    stats.nseq = stats.nseq.wrapping_add(1);
    let flag = b.flag();
    let fl = u32::from(flag);
    if fl & args.flag_require != args.flag_require || fl & args.flag_filter != 0 {
        stats.nfiltered = stats.nfiltered.wrapping_add(1);
        return;
    }
    let paired = flag & BAM_FPAIRED != 0;
    let mut start = i64::from(b.pos());
    let mut mstart = start;
    let mut end = samx_core::sort::record::endpos(b);
    let (mut prev_start, mut prev_end) = (0i32, 0i32);
    if paired && flag & (BAM_FSUPPLEMENTARY | BAM_FSECONDARY) == 0 {
        let name = b.qname();
        match stats.qend.remove(name) {
            Some(v) => {
                prev_start = (v & 0xffff_ffff) as i32;
                prev_end = (v >> 32) as i32;
                mstart = mstart.max(i64::from(prev_end));
            }
            None => {
                stats
                    .qend
                    .insert(name.to_vec(), start | end.wrapping_shl(32));
            }
        }
    }
    let stop = end.min(len);
    let mut i = mstart;
    if i < stop {
        // samtools indexes `depth_all` with whatever the positions are; samx counts only the
        // positions inside the array.
        let lo = i.clamp(0, stats.max_len) as usize;
        let hi = stop.clamp(0, stats.max_len) as usize;
        if lo < hi {
            stats.touch(lo, hi);
            for d in &mut stats.depth_all[lo..hi] {
                *d = d.wrapping_add(1);
            }
        }
        i = stop;
    }
    if i < end {
        eprintln!(
            "samtools ampliconstats: record {} overhangs end of reference",
            String::from_utf8_lossy(b.qname())
        );
    }
    let anum: i32 = if flag & BAM_FREVERSE != 0 || !paired {
        if end > 0 && end - 1 < len {
            Lookup::get(&lk.end, end - 1)
        } else {
            -1
        }
    } else if start >= 0 && start < len {
        Lookup::get(&lk.start, start)
    } else {
        -1
    };
    if end == start && args.flag_filter & u32::from(BAM_FUNMAP) != 0 {
        stats.nfiltered = stats.nfiltered.wrapping_add(1);
        return;
    }
    if anum == -1 {
        stats.nfailprimer = stats.nfailprimer.wrapping_add(1);
    }
    if anum >= 0 {
        let a = &amp[anum as usize];
        let c = end.min(a.min_right.wrapping_add(1)) - start.max(a.max_left);
        if c > 0 {
            let an = anum as usize;
            stats.nreads[an] += 1;
            stats.nbases[an] = stats.nbases[an].wrapping_add(c);
            if start < 0 {
                start = 0;
            }
            if end > len {
                end = len;
            }
            let ostart = start.max(a.min_left.wrapping_sub(1));
            let oend = end.min(a.max_right);
            let offset = a.min_left.wrapping_sub(1);
            let mal = i64::from(stats.max_amp_len);
            let row = an as i64 * mal;
            // Positions ostart..oend at offsets k - offset, those inside the amplicon's row.
            let lo = ostart.saturating_sub(offset).max(0);
            let hi = oend.saturating_sub(offset).min(mal);
            if lo < hi
                && let Some(cov) = stats
                    .coverage
                    .get_mut((row + lo) as usize..(row + hi) as usize)
            {
                for c in cov {
                    *c += 1;
                }
            }
        } else {
            stats.nfailprimer = stats.nfailprimer.wrapping_add(1);
        }
    }

    let isize = i64::from(rb::isize(b));
    let t_end: i64;
    let mut oth_anum: i32 = -1;
    if paired {
        let mut te = if flag & BAM_FREVERSE != 0 { end } else { start } + isize;
        te += if isize > 0 {
            -i64::from(args.tlen_adj)
        } else {
            i64::from(args.tlen_adj)
        };
        if te > 0 && te < len && isize != 0 {
            oth_anum = if flag & BAM_FREVERSE != 0 {
                Lookup::get(&lk.start, te)
            } else {
                Lookup::get(&lk.end, te)
            };
        }
        t_end = te;
    } else {
        oth_anum = Lookup::get(&lk.start, start);
        t_end = end;
    }

    let mut astatus = 2i32;
    if anum != -1 && oth_anum != -1 {
        astatus = if oth_anum == anum { 0 } else { 1 };
        if start <= t_end {
            stats.amp_dist[anum as usize][astatus as usize] += 1;
        }
    } else if anum >= 0 {
        astatus = 2;
        stats.amp_dist[anum as usize][2] += 1;
    }

    if astatus == 0 && flag & (BAM_FUNMAP | BAM_FMUNMAP) == 0 {
        let an = anum as usize;
        let inc = if paired { 0.5 } else { 1.0 };
        let ml = stats.max_len;
        if prev_end != 0 && mstart > i64::from(prev_end) {
            let lo = i64::from(prev_start).clamp(0, ml) as usize;
            let hi = i64::from(prev_end).clamp(0, ml) as usize;
            if lo < hi {
                stats.touch(lo, hi);
                for d in &mut stats.depth_valid[lo..hi] {
                    *d = d.wrapping_sub(1);
                }
            }
            stats.nfull_reads[an] -= inc;
        } else {
            let lo = mstart.clamp(0, ml) as usize;
            let hi = end.clamp(0, ml) as usize;
            if lo < hi {
                stats.touch(lo, hi);
                for d in &mut stats.depth_valid[lo..hi] {
                    *d = d.wrapping_add(1);
                }
            }
            stats.nfull_reads[an] += inc;
        }
    }

    if paired && isize <= 0 {
        return;
    }
    let start = i64::from(b.pos());
    let t_end = if paired { start + isize - 1 } else { end };
    let lo = (start + 1).min(i64::from(u32::MAX));
    let hi = (t_end + 1).min(i64::from(u32::MAX));
    let key = (lo | hi.wrapping_shl(32)) as u64;
    let Some(t) = stats.tcoord.get_mut((anum + 1) as usize) else {
        return;
    };
    let (k, ret) = t.put(key);
    let v = t.val_mut(k);
    if ret == 0 {
        *v = v.wrapping_add(1);
    } else {
        *v = 1;
    }
    *v |= i64::from(astatus) << 32;
}

/// `append_lstats`
pub fn append_lstats(l: &Stats, g: &mut Stats, namp: usize, all_nseq: i32) {
    g.nseq = g.nseq.wrapping_add(l.nseq);
    g.nfiltered = g.nfiltered.wrapping_add(l.nfiltered);
    g.nfailprimer = g.nfailprimer.wrapping_add(l.nfailprimer);
    for a in 0..=namp {
        // a = -1 in samtools is index 0 here.
        for (_, key, val) in l.tcoord[a].iter() {
            if val == 0 {
                continue;
            }
            let (kg, ret) = g.tcoord[a].put(key);
            let gv = g.tcoord[a].val_mut(kg);
            *gv = if ret == 0 { *gv & 0xFFFF_FFFF } else { 0 }.wrapping_add(val);
        }
        if a == 0 {
            continue;
        }
        let a = a - 1;
        g.nreads[a] = g.nreads[a].wrapping_add(l.nreads[a]);
        g.nreads2[a] = g.nreads2[a].wrapping_add(l.nreads[a].wrapping_mul(l.nreads[a]));
        g.nfull_reads[a] += l.nfull_reads[a];
        let nrperc = if all_nseq != 0 {
            100.0 * l.nreads[a] as f64 / f64::from(all_nseq)
        } else {
            0.0
        };
        g.nrperc[a] += nrperc;
        g.nrperc2[a] += nrperc * nrperc;
        g.nbases[a] = g.nbases[a].wrapping_add(l.nbases[a]);
        g.nbases2[a] = g.nbases2[a].wrapping_add(l.nbases[a].wrapping_mul(l.nbases[a]));
        for d in 0..MAX_DEPTH {
            g.covered_perc[a][d] += l.covered_perc[a][d];
            g.covered_perc2[a][d] += l.covered_perc[a][d] * l.covered_perc[a][d];
        }
        for d in 0..3 {
            g.amp_dist[a][d] = g.amp_dist[a][d].wrapping_add(l.amp_dist[a][d]);
        }
    }
    // Zero outside the local span: adding there changes nothing.
    let (lo, hi) = l.depth_span;
    let hi = hi.min(g.depth_valid.len()).min(l.depth_valid.len());
    if lo < hi {
        g.touch(lo, hi);
        for (gd, ld) in g.depth_valid[lo..hi].iter_mut().zip(&l.depth_valid[lo..hi]) {
            *gd = gd.wrapping_add(*ld);
        }
        for (gd, ld) in g.depth_all[lo..hi].iter_mut().zip(&l.depth_all[lo..hi]) {
            *gd = gd.wrapping_add(*ld);
        }
    }
}

/// `append_stats`
pub fn append_stats(refs: &mut [Ref]) {
    let all_nseq = refs
        .iter()
        .filter_map(|r| r.lstats.as_deref())
        .fold(0i32, |s, st| {
            s.wrapping_add(
                st.nseq
                    .wrapping_sub(st.nfiltered)
                    .wrapping_sub(st.nfailprimer),
            )
        });
    for r in refs.iter_mut() {
        if r.sites.is_none() {
            continue;
        }
        if let (Some(l), Some(g)) = (r.lstats.as_deref(), r.gstats.as_deref_mut()) {
            append_lstats(l, g, r.namp, all_nseq);
        }
    }
}

/// `tcoord_t`
#[derive(Clone, Copy, Debug)]
struct Tcoord {
    start: i32,
    end: i32,
    freq: u32,
    status: u32,
}

/// `tcoord_freq_sort`, with C's wrapping subtractions.
fn tcoord_cmp(t1: &Tcoord, t2: &Tcoord) -> i32 {
    if t1.freq != t2.freq {
        return t2.freq.wrapping_sub(t1.freq) as i32;
    }
    if t1.start != t2.start {
        return t1.start.wrapping_sub(t2.start);
    }
    t1.end.wrapping_sub(t2.end)
}

/// glibc's `qsort` (`msort_with_tmp`: a top-down merge sort that takes from the left run on
/// `cmp <= 0`), so a comparator that is not a total order sorts as in samtools.
fn msort<T: Copy>(v: &mut [T], cmp: &impl Fn(&T, &T) -> i32) {
    let n = v.len();
    if n <= 1 {
        return;
    }
    let n1 = n / 2;
    msort(&mut v[..n1], cmp);
    msort(&mut v[n1..], cmp);
    let mut tmp = Vec::with_capacity(n);
    let (mut i, mut j) = (0, n1);
    while i < n1 && j < n {
        if cmp(&v[i], &v[j]) <= 0 {
            tmp.push(v[i]);
            i += 1;
        } else {
            tmp.push(v[j]);
            j += 1;
        }
    }
    tmp.extend_from_slice(&v[i..n1]);
    let k = tmp.len();
    v[..k].copy_from_slice(&tmp);
}

/// `aggregate_tcoord`
fn aggregate_tcoord(bin: i32, tpos: &mut Vec<Tcoord>) {
    let n = tpos.len();
    msort(tpos, &tcoord_cmp);
    let mut j = 0usize;
    while j < n {
        let mut j2 = j + 1;
        while j2 < n {
            if tpos[j].freq != tpos[j2].freq {
                break;
            }
            if tpos[j2].start.wrapping_sub(tpos[j].start) >= bin {
                break;
            }
            j2 += 1;
        }
        // size_t arithmetic: j2 - 1 > j
        if j2 - 1 > j {
            let mut m = (j2 - 1 + j) / 2;
            while m > 1 && tpos[m].start == tpos[m - 1].start {
                m -= 1;
            }
            let mut j3 = m + 1;
            while j3 < j2 {
                if tpos[m].start != tpos[j3].start {
                    break;
                }
                if tpos[m].end.wrapping_sub(tpos[j3].end) >= bin {
                    break;
                }
                j3 += 1;
            }
            if j3 - 1 > m {
                m = (j3 - 1 + m) / 2;
            }
            tpos.swap(j, m);
            j = j2 - 1;
        }
        j += 1;
    }
    let half = bin / 2;
    let mut k = 0usize;
    for j in 0..n {
        if tpos[j].freq == 0 {
            continue;
        }
        if k < j {
            tpos[k] = tpos[j];
        }
        for j2 in j + 1..n {
            if tpos[j].start.wrapping_sub(tpos[j2].start).wrapping_abs() < half
                && tpos[j].end.wrapping_sub(tpos[j2].end).wrapping_abs() < half
                && tpos[j].status == tpos[j2].status
            {
                tpos[k].freq = tpos[k].freq.wrapping_add(tpos[j2].freq);
                tpos[j2].freq = 0;
            }
        }
        k += 1;
    }
    tpos.truncate(k);
}

/// glibc `%.Nf` (NaN as x86 produces it from an invalid operation: `-nan`).
fn pf(o: &mut Vec<u8>, v: f64, prec: usize) {
    use std::io::Write as _;
    if v.is_nan() {
        o.extend_from_slice(if v.is_sign_negative() {
            b"-nan"
        } else {
            b"nan"
        });
    } else if v.is_infinite() {
        o.extend_from_slice(if v < 0.0 { b"-inf" } else { b"inf" });
    } else {
        let _ = write!(o, "{v:.prec$}");
    }
}

/// x86's `a / b`: an invalid operation (0/0) gives the negative default NaN.
#[inline]
fn div(a: f64, b: f64) -> f64 {
    let r = a / b;
    if r.is_nan() && !a.is_nan() && !b.is_nan() {
        -f64::NAN
    } else {
        r
    }
}

/// x86's `sqrt`: the square root of a negative number is the negative default NaN.
#[inline]
fn sqrt(v: f64) -> f64 {
    if v < 0.0 { -f64::NAN } else { v.sqrt() }
}

/// What `dump_stats` reports on: one file's (`F`) or the combined (`C`) statistics.
pub struct Dump<'a> {
    pub args: &'a Args,
    pub kind: u8,
    pub name: &'a [u8],
    pub nfile: i32,
    /// The number of `@SQ` lines (TCOORD rows for "no amplicon" only with exactly one).
    pub nref: usize,
}

fn line_start(o: &mut Vec<u8>, kind: u8, tag: &str, name: &[u8]) {
    o.push(kind);
    o.extend_from_slice(tag.as_bytes());
    o.push(b'\t');
    o.extend_from_slice(name);
}

/// Run-length encoded depth (`DP_ALL` / `DP_VALID`).
fn depth_rle(o: &mut Vec<u8>, depth: &[i32], len: i64, bin: f64) {
    let len = len.min(depth.len() as i64).max(0) as usize;
    let mut i = 0usize;
    while i < len {
        // A run from a zero depth has low = high = 0 (for a finite bin): it goes on exactly
        // while the depth stays 0, so find the next non-zero depth directly.
        if depth[i] == 0 && bin.is_finite() {
            let j = depth[i + 1..len]
                .iter()
                .position(|&d| d != 0)
                .map_or(len, |p| i + 1 + p);
            o.extend_from_slice(format!("\t0,{}", j - i).as_bytes());
            i = j;
            continue;
        }
        let mut dmin = depth[i];
        let mut dmax = depth[i];
        let mut dmid = f64::from(dmin.wrapping_add(dmax)) / 2.0;
        let mut low = dmid * (1.0 - bin);
        let mut high = dmid * (1.0 + bin);
        let mut j = i + 1;
        while j < len {
            let d = depth[j];
            let df = f64::from(d);
            if df < low || df > high {
                break;
            }
            if dmin > d {
                dmin = d;
                dmid = f64::from(dmin.wrapping_add(dmax)) / 2.0;
                low = dmid * (1.0 - bin);
                high = dmid * (1.0 + bin);
            } else if dmax < d {
                dmax = d;
                dmid = f64::from(dmin.wrapping_add(dmax)) / 2.0;
                low = dmid * (1.0 - bin);
                high = dmid * (1.0 + bin);
            }
            j += 1;
        }
        o.extend_from_slice(format!("\t{},{}", dmid as i32, j - i).as_bytes());
        i = j;
    }
}

/// `dump_stats`; `Err` after printing samtools' error.
pub fn dump(d: &Dump<'_>, refs: &mut [Ref], local: bool, o: &mut Vec<u8>) -> Result<(), ()> {
    let args = d.args;
    let kind = d.kind;
    let k = char::from(kind);
    let name = d.name;
    let nfile = f64::from(d.nfile);
    fn pick(r: &Ref, local: bool) -> Option<&Stats> {
        r.sites?;
        if local {
            r.lstats.as_deref()
        } else {
            r.gstats.as_deref()
        }
    }
    let depths = || {
        let mut v = vec![args.min_depth[0]];
        let mut dd = 1;
        while dd < MAX_DEPTH && args.min_depth[dd] != 0 {
            v.push(args.min_depth[dd]);
            dd += 1;
        }
        v
    };
    let too_long =
        |s: &Stats, a: &Amplicon| a.min_right.wrapping_sub(a.min_left) > i64::from(s.max_amp_len);
    let too_long_msg = || {
        eprintln!(
            "[ampliconstats] error: Maximum amplicon length ({}) exceeded for '{}'",
            args.max_amp,
            String::from_utf8_lossy(name)
        );
    };

    o.extend_from_slice(b"# Summary stats.\n");
    o.extend_from_slice(
        format!("# Use 'grep ^{k}SS | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        let nmatch = s.nseq.wrapping_sub(s.nfiltered).wrapping_sub(s.nfailprimer);
        let mut name_ref = name.to_vec();
        if args.multi_ref {
            name_ref.push(b'\t');
            name_ref.extend_from_slice(&r.name);
        }
        for (label, v) in [
            ("raw total sequences:", s.nseq),
            ("filtered sequences:", s.nfiltered),
            ("failed primer match:", s.nfailprimer),
            ("matching sequences:", nmatch),
        ] {
            line_start(o, kind, "SS", &name_ref);
            o.extend_from_slice(format!("\t{label}\t{v}\n").as_bytes());
        }
        for md in depths() {
            let (mut start, mut covered, mut total) = (0i64, 0i64, 0i64);
            for (i, a) in r.amp.iter().take(r.namp).enumerate() {
                let offset = a.min_left.wrapping_sub(1);
                if too_long(s, a) {
                    too_long_msg();
                    return Err(());
                }
                let j = start.max(a.max_left.wrapping_sub(1));
                let stop = start.max(a.min_right);
                let (n, c) = s.span_count(i, j, stop, offset, i64::from(md));
                // int64_t counters: wrap as samtools' would.
                total = total.wrapping_add(n as i64);
                covered = covered.wrapping_add(c as i64);
                start = start.max(a.min_right);
            }
            line_start(o, kind, "SS", &name_ref);
            o.extend_from_slice(
                format!(
                    "\tconsensus depth count < {md} and >= {md}:\t{}\t{covered}\n",
                    total - covered
                )
                .as_bytes(),
            );
        }
    }

    o.extend_from_slice(b"# Absolute matching read counts per amplicon.\n");
    o.extend_from_slice(
        format!("# Use 'grep ^{k}READS | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    line_start(o, kind, "READS", name);
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        for i in 0..r.namp {
            o.extend_from_slice(format!("\t{}", s.nreads[i]).as_bytes());
        }
    }
    o.push(b'\n');
    line_start(o, kind, "VDEPTH", name);
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        for i in 0..r.namp {
            o.extend_from_slice(format!("\t{}", s.nfull_reads[i] as i32).as_bytes());
        }
    }
    o.push(b'\n');
    if kind == b'C' {
        o.extend_from_slice(b"CREADS\tMEAN");
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            for i in 0..r.namp {
                o.push(b'\t');
                pf(o, div(s.nreads[i] as f64, nfile), 1);
            }
        }
        o.push(b'\n');
        o.extend_from_slice(b"CREADS\tSTDDEV");
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            for i in 0..r.namp {
                let n1 = s.nreads[i] as f64;
                let v = if d.nfile > 1 && s.nreads2[i] > 0 {
                    sqrt(div(s.nreads2[i] as f64, nfile) - div(n1, nfile) * div(n1, nfile))
                } else {
                    0.0
                };
                o.push(b'\t');
                pf(o, v, 1);
            }
        }
        o.push(b'\n');
    }

    o.extend_from_slice(b"# Read percentage of distribution between amplicons.\n");
    o.extend_from_slice(
        format!("# Use 'grep ^{k}RPERC | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    line_start(o, kind, "RPERC", name);
    let all_nseq = refs
        .iter()
        .filter_map(|r| pick(r, local))
        .fold(0i32, |a, s| {
            a.wrapping_add(s.nseq.wrapping_sub(s.nfiltered).wrapping_sub(s.nfailprimer))
        });
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        for i in 0..r.namp {
            o.push(b'\t');
            if kind == b'C' {
                pf(o, div(s.nrperc[i], nfile), 3);
            } else {
                let v = if all_nseq != 0 {
                    div(100.0 * s.nreads[i] as f64, f64::from(all_nseq))
                } else {
                    0.0
                };
                pf(o, v, 3);
            }
        }
    }
    o.push(b'\n');
    if kind == b'C' {
        o.extend_from_slice(b"CRPERC\tMEAN");
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            for i in 0..r.namp {
                o.push(b'\t');
                pf(o, div(s.nrperc[i], nfile), 3);
            }
        }
        o.push(b'\n');
        o.extend_from_slice(b"CRPERC\tSTDDEV");
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            for i in 0..r.namp {
                let n1 = s.nrperc[i];
                let v = div(s.nrperc2[i], nfile) - div(n1, nfile) * div(n1, nfile);
                o.push(b'\t');
                pf(o, if v > 0.0 { sqrt(v) } else { 0.0 }, 3);
            }
        }
        o.push(b'\n');
    }

    o.extend_from_slice(b"# Read depth per amplicon.\n");
    o.extend_from_slice(
        format!("# Use 'grep ^{k}DEPTH | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    line_start(o, kind, "DEPTH", name);
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        for (i, a) in r.amp.iter().take(r.namp).enumerate() {
            let nseq = s.nseq.wrapping_sub(s.nfiltered).wrapping_sub(s.nfailprimer);
            let alen = a.min_right.wrapping_sub(a.max_left).wrapping_add(1);
            o.push(b'\t');
            pf(
                o,
                if nseq != 0 {
                    div(s.nbases[i] as f64, alen as f64)
                } else {
                    0.0
                },
                1,
            );
        }
    }
    o.push(b'\n');
    if kind == b'C' {
        o.extend_from_slice(b"CDEPTH\tMEAN");
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            let nseq = s.nseq.wrapping_sub(s.nfiltered).wrapping_sub(s.nfailprimer);
            for (i, a) in r.amp.iter().take(r.namp).enumerate() {
                let alen = a.min_right.wrapping_sub(a.max_left).wrapping_add(1);
                o.push(b'\t');
                pf(
                    o,
                    if nseq != 0 {
                        div(div(s.nbases[i] as f64, alen as f64), nfile)
                    } else {
                        0.0
                    },
                    1,
                );
            }
        }
        o.push(b'\n');
        o.extend_from_slice(b"CDEPTH\tSTDDEV");
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            for (i, a) in r.amp.iter().take(r.namp).enumerate() {
                let alen = a.min_right.wrapping_sub(a.max_left).wrapping_add(1) as f64;
                let n1 = div(s.nbases[i] as f64, alen);
                let v = div(div(s.nbases2[i] as f64, alen * alen), nfile)
                    - div(n1, nfile) * div(n1, nfile);
                o.push(b'\t');
                pf(o, if v > 0.0 { sqrt(v) } else { 0.0 }, 1);
            }
        }
        o.push(b'\n');
    }

    if kind == b'F' {
        o.extend_from_slice(b"# Percentage coverage per amplicon\n");
        o.extend_from_slice(
            format!("# Use 'grep ^{k}PCOV | cut -f 2-' to extract this part.\n").as_bytes(),
        );
        for (dd, md) in depths().into_iter().enumerate() {
            o.push(kind);
            o.extend_from_slice(format!("PCOV-{md}\t").as_bytes());
            o.extend_from_slice(name);
            for r in refs.iter_mut() {
                if r.sites.is_none() {
                    continue;
                }
                let amp = &r.amp;
                let namp = r.namp;
                let Some(s) = (if local {
                    r.lstats.as_deref_mut()
                } else {
                    r.gstats.as_deref_mut()
                }) else {
                    continue;
                };
                for (i, a) in amp.iter().take(namp).enumerate() {
                    if too_long(s, a) {
                        too_long_msg();
                        return Err(());
                    }
                    let offset = a.min_left.wrapping_sub(1);
                    let j = a.max_left.wrapping_sub(1);
                    let (_, c) = s.span_count(i, j, a.min_right, offset, i64::from(md));
                    // samtools' `int covered`.
                    let covered = c as i32;
                    let alen = a.min_right.wrapping_sub(a.max_left).wrapping_add(1);
                    let v = div(100.0 * f64::from(covered), alen as f64);
                    s.covered_perc[i][dd] = v;
                    o.push(b'\t');
                    pf(o, v, 2);
                }
            }
            o.push(b'\n');
        }
    } else if kind == b'C' {
        for (dd, md) in depths().into_iter().enumerate() {
            o.extend_from_slice(format!("CPCOV-{md}\tMEAN").as_bytes());
            for r in refs.iter() {
                let Some(s) = pick(r, local) else { continue };
                for i in 0..r.namp {
                    o.push(b'\t');
                    pf(o, div(s.covered_perc[i][dd], nfile), 1);
                }
            }
            o.push(b'\n');
            o.extend_from_slice(format!("CPCOV-{md}\tSTDDEV").as_bytes());
            for r in refs.iter() {
                let Some(s) = pick(r, local) else { continue };
                for i in 0..r.namp {
                    let n1 = div(s.covered_perc[i][dd], nfile);
                    let v = div(s.covered_perc2[i][dd], nfile) - n1 * n1;
                    o.push(b'\t');
                    pf(o, if v > 0.0 { sqrt(v) } else { 0.0 }, 1);
                }
            }
            o.push(b'\n');
        }
    }

    for (title, tag, valid) in [
        (
            "# Depth per reference base for ALL data.\n",
            "DP_ALL",
            false,
        ),
        (
            "# Depth per reference base for full-length valid amplicon data.\n",
            "DP_VALID",
            true,
        ),
    ] {
        o.extend_from_slice(title.as_bytes());
        o.extend_from_slice(
            format!("# Use 'grep ^{k}{tag} | cut -f 2-' to extract this part.\n").as_bytes(),
        );
        for r in refs.iter() {
            let Some(s) = pick(r, local) else { continue };
            line_start(o, kind, tag, name);
            if args.multi_ref {
                o.push(b'\t');
                o.extend_from_slice(&r.name);
            }
            let depth = if valid { &s.depth_valid } else { &s.depth_all };
            depth_rle(o, depth, r.len, args.depth_bin);
            o.push(b'\n');
        }
    }

    o.extend_from_slice(b"# Distribution of aligned template coordinates.\n");
    o.extend_from_slice(
        format!("# Use 'grep ^{k}TCOORD | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    let mut tpos: Vec<Tcoord> = Vec::new();
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        let first = if d.nref == 1 { 0 } else { 1 };
        for t in first..=r.namp {
            tpos.clear();
            for (_, key, val) in s.tcoord[t].iter() {
                if val & 0xFFFF_FFFF == 0 {
                    continue;
                }
                tpos.push(Tcoord {
                    start: (key & 0xffff_ffff) as i32,
                    end: (key >> 32) as i32,
                    freq: (val & 0xffff_ffff) as u32,
                    status: (val >> 32) as u32,
                });
            }
            if args.tcoord_bin > 1 {
                aggregate_tcoord(args.tcoord_bin, &mut tpos);
            }
            line_start(o, kind, "TCOORD", name);
            // i + 1 + first_amp with i = t - 1
            o.extend_from_slice(format!("\t{}", t + r.first_amp).as_bytes());
            let min = args.tcoord_min_count as u32;
            for p in &tpos {
                if p.freq < min {
                    continue;
                }
                o.extend_from_slice(
                    format!("\t{},{},{},{}", p.start, p.end, p.freq, p.status).as_bytes(),
                );
            }
            o.push(b'\n');
        }
    }

    o.extend_from_slice(b"# Classification of amplicon status.  Columns are\n");
    o.extend_from_slice(b"# number with both primers from this amplicon, number with\n");
    o.extend_from_slice(b"# primers from different amplicon, and number with a position\n");
    o.extend_from_slice(b"# not matching any valid amplicon primer site\n");
    o.extend_from_slice(
        format!("# Use 'grep ^{k}AMP | cut -f 2-' to extract this part.\n").as_bytes(),
    );
    line_start(o, kind, "AMP", name);
    o.extend_from_slice(b"\t0");
    let mut total = [0i32; 3];
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        for i in 0..r.namp {
            for (t, v) in total.iter_mut().zip(s.amp_dist[i]) {
                *t = t.wrapping_add(v);
            }
        }
    }
    o.extend_from_slice(format!("\t{}\t{}\t{}\n", total[0], total[1], total[2]).as_bytes());
    for r in refs.iter() {
        let Some(s) = pick(r, local) else { continue };
        for i in 0..r.namp {
            line_start(o, kind, "AMP", name);
            let a = s.amp_dist[i];
            o.extend_from_slice(
                format!("\t{}\t{}\t{}\t{}\n", i + 1 + r.first_amp, a[0], a[1], a[2]).as_bytes(),
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merge_sort_is_stable() {
        let mut v: Vec<(i32, i32)> = vec![(2, 0), (1, 1), (2, 2), (1, 3), (0, 4)];
        msort(&mut v, &|a: &(i32, i32), b: &(i32, i32)| a.0 - b.0);
        assert_eq!(v, vec![(0, 4), (1, 1), (1, 3), (2, 0), (2, 2)]);
    }

    #[test]
    fn rle() {
        let mut o = Vec::new();
        depth_rle(&mut o, &[0, 0, 5, 5, 6, 100], 6, 0.01);
        assert_eq!(o, b"\t0,2\t5,2\t6,1\t100,1");
        o.clear();
        depth_rle(&mut o, &[10, 11, 12, 30], 4, 0.2);
        assert_eq!(o, b"\t11,3\t30,1");
    }

    #[test]
    fn nan_prints_like_glibc() {
        let mut o = Vec::new();
        pf(&mut o, div(0.0, 0.0), 1);
        o.push(b' ');
        pf(&mut o, div(1.0, 0.0), 1);
        o.push(b' ');
        pf(&mut o, -0.0, 2);
        assert_eq!(o, b"-nan inf -0.00");
    }
}
