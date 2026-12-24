//! `stats_t` and `collect_stats` from samtools 1.25 `stats.c`.
//!
//! The data layout differs from samtools where that is faster (base counts are kept per cycle
//! and 4-bit code, and folded into samtools' A/C/G/T/N/other and read-oriented tables when
//! printing), but every counter, every order-dependent rule and every quirk is samtools'.

use std::collections::{HashMap, HashSet};

use super::isize::{IN, Isize, OTHER, OUT};
use super::rec::*;

pub const BWA_MIN_RDLEN: i32 = 35;
pub const DEFAULT_CHUNK_NO: usize = 8;
pub const DEFAULT_PAIR_MAX: u32 = 10000;
pub const ERROR_LIMIT: u32 = 200;
pub const NQUALS: usize = 257;
pub const NGC: usize = 200;

const READ_ORDER_FIRST: u32 = 1;
const READ_ORDER_LAST: u32 = 2;

/// `error()`: samtools prints the message and exits 1.
#[derive(Debug)]
pub struct Fatal(pub String);

macro_rules! fatal {
    ($($a:tt)*) => { return Err(Fatal(format!($($a)*))) };
}
pub(crate) use fatal;

/// The `-r` reference: `faidx_fetch_seq64` by name.
pub trait RefFetch {
    /// Bases `beg..=end` (clamped as htslib does), or htslib's negative length on failure.
    fn fetch(&mut self, name: &[u8], beg: i64, end: i64) -> Result<Vec<u8>, i64>;
}

/// `stats_info_t` (options shared by every stats object).
pub struct Info {
    pub flag_require: i32,
    pub flag_filter: i32,
    pub gcd_bin_size: i32,
    pub nisize: i32,
    pub trim_qual: i32,
    pub isize_main_bulk: f32,
    pub cov_min: i32,
    pub cov_max: i32,
    pub cov_step: i32,
    pub filter_readlen: i32,
    pub split_tag: Option<String>,
    pub split_prefix: Option<String>,
    pub remove_overlaps: bool,
    pub cov_threshold: i32,
    pub ref_stats: bool,
    pub ref_chunksz: i32,
    /// The command line as samtools prints it (after getopt's permutation).
    pub argv: Vec<String>,
    /// Header references: name and length.
    pub targets: Vec<(Vec<u8>, i64)>,
    pub has_fai: bool,
}

impl Info {
    pub fn new(argv: Vec<String>) -> Self {
        Info {
            flag_require: 0,
            flag_filter: 0,
            gcd_bin_size: 20000,
            nisize: 8000,
            trim_qual: 0,
            isize_main_bulk: 0.99,
            cov_min: 1,
            cov_max: 1000,
            cov_step: 1,
            filter_readlen: -1,
            split_tag: None,
            split_prefix: None,
            remove_overlaps: false,
            cov_threshold: 0,
            ref_stats: false,
            ref_chunksz: 1024 * 1024,
            argv,
            targets: Vec::new(),
            has_fai: false,
        }
    }

    /// `sam_hdr_tid2name`
    pub fn tid2name(&self, tid: i32) -> &[u8] {
        usize::try_from(tid)
            .ok()
            .and_then(|t| self.targets.get(t))
            .map_or(b"" as &[u8], |t| &t.0)
    }

    pub fn tid2name_opt(&self, tid: i32) -> Option<&[u8]> {
        usize::try_from(tid)
            .ok()
            .and_then(|t| self.targets.get(t))
            .map(|t| t.0.as_slice())
    }

    /// `sam_hdr_tid2len`
    pub fn tid2len(&self, tid: i32) -> i64 {
        usize::try_from(tid)
            .ok()
            .and_then(|t| self.targets.get(t))
            .map_or(0, |t| t.1)
    }
}

#[derive(Clone, Copy, Default)]
pub struct GcDepth {
    pub gc: f32,
    pub depth: u32,
}

#[derive(Default)]
pub struct RoundBuffer {
    pub pos: i64,
    pub size: i32,
    pub start: i32,
    pub buffer: Vec<i32>,
}

#[inline]
fn lidx2ridx(offset: i32, size: i32, refpos: i64, pos: i64) -> i32 {
    ((i64::from(offset) + (pos - refpos) % i64::from(size)) % i64::from(size)) as i32
}

impl RoundBuffer {
    /// `round_buffer_resize`
    fn resize(&mut self, needed: i64) -> Result<(), Fatal> {
        if needed <= i64::from(self.size) {
            return Ok(());
        }
        if needed > i64::from(i32::MAX / 2) {
            fatal!("The coverage buffer would need {needed} entries\n");
        }
        let mut new_size: i64 = if self.size > 0 { self.size.into() } else { 1 };
        while new_size < needed {
            new_size *= 2;
        }
        let mut nbuf = vec![0i32; new_size as usize];
        if !self.buffer.is_empty() {
            let st = self.start as usize;
            let n = self.size as usize - st;
            nbuf[..n].copy_from_slice(&self.buffer[st..self.size as usize]);
            nbuf[n..n + st].copy_from_slice(&self.buffer[..st]);
        }
        self.buffer = nbuf;
        self.size = new_size as i32;
        self.start = 0;
        Ok(())
    }

    /// `round_buffer_insert_read`, `[from, to)` 0-based.
    pub fn insert(&mut self, from: i64, to: i64) -> Result<(), Fatal> {
        if from < self.pos {
            fatal!(
                "The reads are not sorted ({from} comes after {}).\n",
                self.pos
            );
        }
        if to - self.pos > i64::from(self.size) {
            self.resize(to - self.pos)?;
        }
        let mut ifrom = lidx2ridx(self.start, self.size, self.pos, from);
        let ito = lidx2ridx(self.start, self.size, self.pos, to);
        if ifrom > ito {
            for v in &mut self.buffer[ifrom as usize..self.size as usize] {
                *v += 1;
            }
            ifrom = 0;
        }
        if ifrom < ito {
            for v in &mut self.buffer[ifrom as usize..ito as usize] {
                *v += 1;
            }
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Default)]
pub struct Acgtno {
    pub a: u64,
    pub c: u64,
    pub g: u64,
    pub t: u64,
    pub n: u64,
    pub other: u64,
}

/// The barcode tags samtools collects (`bc_tags`): sequence tag, quality tag.
const BARCODE_TAGS: [([u8; 2], [u8; 2]); 4] = [
    (*b"BC", *b"QT"),
    (*b"CR", *b"CY"),
    (*b"OX", *b"BZ"),
    (*b"RX", *b"QX"),
];

/// The aux tags `collect` reads, found in one pass (`Rec::aux_scan`).
const AUX_TAGS: [[u8; 2]; 10] = [
    *b"RG", *b"NM", *b"BC", *b"QT", *b"CR", *b"CY", *b"OX", *b"BZ", *b"RX", *b"QX",
];
const AUX_RG: usize = 0;
const AUX_NM: usize = 1;
/// `BARCODE_TAGS[i]` are at `AUX_BARCODE + 2 * i` and `+ 1`.
const AUX_BARCODE: usize = 2;
type AuxTags<'a> = [Option<&'a [u8]>; 10];

/// `barcode_info_t` with its counters.
pub struct Barcode {
    pub tag_name: [u8; 2],
    pub qual_name: [u8; 2],
    pub nbases: u32,
    pub tag_sep: i32,
    pub max_qual: i32,
    pub acgtno: Vec<Acgtno>,
    /// `[base * NQUALS + qual]`
    pub quals: Vec<u64>,
}

/// `regions_t`: 1-based inclusive intervals of one reference.
#[derive(Clone, Default)]
pub struct Regions {
    pub npos: usize,
    pub cpos: usize,
    pub pos: Vec<(i64, i64)>,
}

/// `refstats`
#[derive(Default)]
pub struct RefStats {
    pub refseq_total_count: i32,
    pub refseq_count: i32,
    pub combinedlen: i64,
    pub minlen: i64,
    pub maxlen: i64,
    pub avglen: f32,
    pub avggc: f32,
    pub refseq_name: Vec<Option<Vec<u8>>>,
    pub reflen: Vec<i64>,
    pub refgc: Vec<f32>,
    pub ref_n: Vec<i64>,
}

/// `pair_t`: the first-seen mate's aligned chunks (for `-p`).
pub struct Pair {
    first: u32,
    chunks: Vec<(i64, i64)>,
}

/// `khash_t(qn2pair)`, shared by every stats object (as in samtools).
#[derive(Default)]
pub struct Pairs(HashMap<Box<[u8]>, Pair>);

impl Pairs {
    /// `cleanup_overlaps`: drop templates whose last chunk ends before `max`.
    fn cleanup(&mut self, max: i64) -> u32 {
        let before = self.0.len();
        self.0
            .retain(|_, v| !v.chunks.last().is_none_or(|c| c.1 < max));
        (before - self.0.len()) as u32
    }
}

/// `stats_t`
pub struct Stats {
    pub nbases: i32,
    pub nindels: i32,
    pub max_qual: i32,
    max_qual_alloc: i32,
    /// `quals_1st` / `quals_2nd`: `[qual * nbases + cycle]`.
    pub quals: [Vec<u64>; 2],
    pub gc_1st: Vec<u64>,
    pub gc_2nd: Vec<u64>,
    /// Base counts of first (0, 1) and last (2, 3) fragments, forward (0, 2) and reverse (1, 3)
    /// reads: `[cycle * 16 + 4-bit code]`.
    pub bases: [Vec<u64>; 4],
    pub read_lengths: Vec<u64>,
    pub read_lengths_1st: Vec<u64>,
    pub read_lengths_2nd: Vec<u64>,
    pub insertions: Vec<u64>,
    pub deletions: Vec<u64>,
    pub ins_cycles_1st: Vec<u64>,
    pub ins_cycles_2nd: Vec<u64>,
    pub del_cycles_1st: Vec<u64>,
    pub del_cycles_2nd: Vec<u64>,
    pub isize: Isize,
    pub mapping_qualities: [u64; 256],

    pub max_len: i32,
    pub max_len_1st: i32,
    pub max_len_2nd: i32,
    pub is_sorted: bool,

    pub total_len: u64,
    pub total_len_1st: u64,
    pub total_len_2nd: u64,
    pub total_len_dup: u64,
    pub nreads_1st: u64,
    pub nreads_2nd: u64,
    pub nreads_other: u64,
    pub nreads_filtered: u64,
    pub nreads_dup: u64,
    pub nreads_unmapped: u64,
    pub nreads_single_mapped: u64,
    pub nreads_paired_and_mapped: u64,
    pub nreads_properly_paired: u64,
    pub nreads_paired_tech: u64,
    pub nreads_anomalous: u64,
    pub nreads_mq0: u64,
    pub nbases_mapped: u64,
    pub nbases_mapped_cigar: u64,
    pub nbases_trimmed: u64,
    pub nmismatches: u64,
    pub nreads_qcfailed: u64,
    pub nreads_secondary: u64,
    pub nreads_supplementary: u64,
    pub checksum: [u32; 3],

    pub igcd: u32,
    pub gcd: Vec<GcDepth>,
    pub tid: i32,
    pub gcd_pos: i64,
    pub pos: i64,

    pub ncov: i32,
    pub cov: Vec<u64>,
    pub cov_rbuf: RoundBuffer,

    rseq_buf: Vec<u8>,
    rseq_pos: i64,
    nrseq_buf: i64,
    /// Mismatches per cycle, `[cycle * NQUALS + qual]`, with `-r`.
    pub mpc_buf: Option<Vec<u64>>,

    pub nregions: usize,
    pub reg_from: i64,
    pub reg_to: i64,
    pub regions: Option<Vec<Regions>>,
    pub chunks: Vec<(i64, i64)>,
    pub nchunks: usize,

    /// `sum_qual` (a double in samtools; exact while below 2^53).
    pub sum_qual: u64,
    pub rg_hash: Option<HashSet<Vec<u8>>>,
    pub split_name: Option<Vec<u8>>,

    pub pair_count: u32,
    pub target_count: u64,
    last_pair_tid: u32,
    last_read_flush: u32,

    pub barcodes: Vec<Barcode>,
    pub error_number: u32,
    pub rstat: Option<RefStats>,
}

/// `realloc_rseq_buffer` size.
fn rseq_size(nbases: i32, gcd_bin_size: i32) -> i32 {
    let n = nbases.wrapping_mul(10);
    if gcd_bin_size > n { gcd_bin_size } else { n }
}

impl Stats {
    /// `stats_init` + `init_stat_structs` (without regions / read groups).
    pub fn new(info: &mut Info) -> Result<Self, Fatal> {
        let nbases = 300;
        if info.cov_step > info.cov_max.wrapping_sub(info.cov_min).wrapping_add(1) {
            info.cov_step = info.cov_max.wrapping_sub(info.cov_min);
            if info.cov_step <= 0 {
                info.cov_step = 1;
            }
        }
        if info.cov_step == 0 {
            // C divides by zero here (SIGFPE).
            std::process::exit(136);
        }
        let span = info.cov_max.wrapping_sub(info.cov_min);
        let ncov = 3i32.wrapping_add(span / info.cov_step);
        info.cov_max = info
            .cov_min
            .wrapping_add((span / info.cov_step + 1).wrapping_mul(info.cov_step))
            .wrapping_sub(1);
        if ncov <= 0 {
            fatal!("Out of memory");
        }
        let rsize = rseq_size(nbases, info.gcd_bin_size).max(0) as usize;
        let n = nbases as usize;
        Ok(Stats {
            nbases,
            nindels: nbases,
            max_qual: 0,
            max_qual_alloc: 2,
            quals: [vec![0; 2 * n], vec![0; 2 * n]],
            gc_1st: vec![0; NGC],
            gc_2nd: vec![0; NGC],
            bases: std::array::from_fn(|_| vec![0; n * 16]),
            read_lengths: vec![0; n],
            read_lengths_1st: vec![0; n],
            read_lengths_2nd: vec![0; n],
            insertions: vec![0; n],
            deletions: vec![0; n],
            ins_cycles_1st: vec![0; n + 1],
            ins_cycles_2nd: vec![0; n + 1],
            del_cycles_1st: vec![0; n + 1],
            del_cycles_2nd: vec![0; n + 1],
            isize: Isize::new(if info.nisize != 0 {
                info.nisize.wrapping_add(1)
            } else {
                0
            }),
            mapping_qualities: [0; 256],
            max_len: 0,
            max_len_1st: 0,
            max_len_2nd: 0,
            is_sorted: true,
            total_len: 0,
            total_len_1st: 0,
            total_len_2nd: 0,
            total_len_dup: 0,
            nreads_1st: 0,
            nreads_2nd: 0,
            nreads_other: 0,
            nreads_filtered: 0,
            nreads_dup: 0,
            nreads_unmapped: 0,
            nreads_single_mapped: 0,
            nreads_paired_and_mapped: 0,
            nreads_properly_paired: 0,
            nreads_paired_tech: 0,
            nreads_anomalous: 0,
            nreads_mq0: 0,
            nbases_mapped: 0,
            nbases_mapped_cigar: 0,
            nbases_trimmed: 0,
            nmismatches: 0,
            nreads_qcfailed: 0,
            nreads_secondary: 0,
            nreads_supplementary: 0,
            checksum: [0; 3],
            igcd: 0,
            gcd: Vec::new(),
            tid: -1,
            gcd_pos: -1,
            pos: 0,
            ncov,
            cov: vec![0; ncov as usize],
            cov_rbuf: RoundBuffer {
                pos: 0,
                size: nbases * 5,
                start: 0,
                buffer: vec![0; n * 5],
            },
            rseq_buf: vec![0; rsize],
            rseq_pos: -1,
            nrseq_buf: 0,
            mpc_buf: info.has_fai.then(|| vec![0; NQUALS * n]),
            nregions: 0,
            reg_from: 0,
            reg_to: 0,
            regions: None,
            chunks: Vec::new(),
            nchunks: 0,
            sum_qual: 0,
            rg_hash: None,
            split_name: None,
            pair_count: 0,
            target_count: 0,
            last_pair_tid: (-2i32) as u32,
            last_read_flush: 0,
            barcodes: BARCODE_TAGS
                .into_iter()
                .map(|(t, q)| Barcode {
                    tag_name: t,
                    qual_name: q,
                    nbases: 0,
                    tag_sep: -1,
                    max_qual: -1,
                    acgtno: Vec::new(),
                    quals: Vec::new(),
                })
                .collect(),
            error_number: 0,
            rstat: None,
        })
    }

    /// `realloc_qual_buffers` for a new `max_qual`, keeping `nbases` cycles per row.
    fn grow_quals(&mut self, new_max_qual: i32) -> Result<(), Fatal> {
        let mq = new_max_qual + 2;
        if mq <= self.max_qual_alloc {
            return Ok(());
        }
        let n = self.nbases as usize;
        let need = (mq as usize).checked_mul(n).ok_or_else(|| {
            Fatal(format!(
                "Could not realloc quality buffers: size overflow ({mq} * {n})\n"
            ))
        })?;
        for q in &mut self.quals {
            if need > q.len() && q.try_reserve(need - q.len()).is_err() {
                fatal!(
                    "Could not realloc quality buffers, out of memory ({} bytes)\n",
                    need.saturating_mul(std::mem::size_of::<u64>())
                );
            }
            q.resize(need, 0);
        }
        self.max_qual_alloc = mq;
        Ok(())
    }

    /// `realloc_buffers(stats, seq_len)`
    fn realloc_buffers(&mut self, seq_len: i32, info: &Info) -> Result<(), Fatal> {
        fn try_resize<T: Clone>(
            v: &mut Vec<T>,
            need: usize,
            val: T,
            seq_len: i32,
        ) -> Result<(), Fatal> {
            if need > v.len() && v.try_reserve(need - v.len()).is_err() {
                fatal!(
                    "Could not realloc buffers, out of memory for sequence length {} ({} bytes)\n",
                    seq_len,
                    need.saturating_mul(std::mem::size_of::<T>())
                );
            }
            v.resize(need, val);
            Ok(())
        }
        let old = self.nbases as usize;
        let n64 = 2 * (1 + i64::from(seq_len) - i64::from(self.nbases)) + i64::from(self.nbases);
        if n64 > i64::from(i32::MAX) / 16 {
            fatal!(
                "Could not realloc buffers, the sequence too long: {} ({})\n",
                seq_len,
                n64 * NQUALS as i64 * 8
            );
        }
        let n = n64 as usize;
        /// Fallibly allocate a zeroed `Vec<u64>` via `alloc_zeroed` so the OS keeps untouched
        /// pages demand-paged (avoiding eagerly faulting every page on long reads).
        fn try_zeroed_u64_vec(len: usize) -> Option<Vec<u64>> {
            if len == 0 {
                return Some(Vec::new());
            }
            let layout = std::alloc::Layout::array::<u64>(len).ok()?;
            if layout.size() > isize::MAX as usize {
                return None;
            }
            // SAFETY: `layout` has non-zero size <= isize::MAX, proper u64 alignment, and
            // `alloc_zeroed` returns either null (handled below) or zero-initialized memory
            // valid for `len` initialized `u64` elements.
            let ptr = unsafe { std::alloc::alloc_zeroed(layout) as *mut u64 };
            if ptr.is_null() {
                return None;
            }
            Some(unsafe { Vec::from_raw_parts(ptr, len, len) })
        }
        // quals: rows of `old` cycles become rows of `n`.
        for q in &mut self.quals {
            let rows = self.max_qual_alloc as usize;
            let total = rows.checked_mul(n).ok_or_else(|| {
                Fatal(format!(
                    "Could not realloc buffers, the sequence too long: {seq_len}\n"
                ))
            })?;
            let Some(mut nq) = try_zeroed_u64_vec(total) else {
                fatal!(
                    "Could not realloc buffers, the sequence too long: {} ({})\n",
                    seq_len,
                    total.saturating_mul(std::mem::size_of::<u64>())
                );
            };
            for r in 0..rows {
                nq[r * n..r * n + old].copy_from_slice(&q[r * old..r * old + old]);
            }
            *q = nq;
        }
        if let Some(m) = &mut self.mpc_buf {
            let need = n.checked_mul(NQUALS).ok_or_else(|| {
                Fatal(format!(
                    "Could not realloc buffers, the sequence too long: {seq_len}\n"
                ))
            })?;
            try_resize(m, need, 0, seq_len)?;
        }
        for b in &mut self.bases {
            let need = n.checked_mul(16).ok_or_else(|| {
                Fatal(format!(
                    "Could not realloc buffers, the sequence too long: {seq_len}\n"
                ))
            })?;
            try_resize(b, need, 0, seq_len)?;
        }
        for v in [
            &mut self.read_lengths,
            &mut self.read_lengths_1st,
            &mut self.read_lengths_2nd,
            &mut self.insertions,
            &mut self.deletions,
        ] {
            try_resize(v, n, 0, seq_len)?;
        }
        for v in [
            &mut self.ins_cycles_1st,
            &mut self.ins_cycles_2nd,
            &mut self.del_cycles_1st,
            &mut self.del_cycles_2nd,
        ] {
            try_resize(v, n + 1, 0, seq_len)?;
        }
        self.nbases = n as i32;
        self.cov_rbuf.resize(i64::from(seq_len) * 5)?;
        self.realloc_rseq_buffer(info)?;
        Ok(())
    }

    fn realloc_rseq_buffer(&mut self, info: &Info) -> Result<(), Fatal> {
        let n = rseq_size(self.nbases, info.gcd_bin_size);
        if (self.rseq_buf.len() as i64) < i64::from(n) {
            let need = n as usize;
            if self
                .rseq_buf
                .try_reserve(need - self.rseq_buf.len())
                .is_err()
            {
                fatal!(
                    "Could not realloc reference sequence buffer, out of memory ({need} bytes)\n"
                );
            }
            self.rseq_buf.resize(need, 0);
        }
        Ok(())
    }

    /// `realloc_gcd_buffer`: `hts_expand0` to hold `igcd + 1` bins.
    fn realloc_gcd_buffer(&mut self, info: &Info) -> Result<(), Fatal> {
        let need = self.igcd as usize + 1;
        if need > self.gcd.len() {
            let m = need.checked_next_power_of_two().ok_or_else(|| {
                Fatal("Could not realloc GC-depth buffer: size overflow\n".into())
            })?;
            if self.gcd.try_reserve(m - self.gcd.len()).is_err() {
                fatal!(
                    "Could not realloc GC-depth buffer, out of memory ({} bytes)\n",
                    m.saturating_mul(std::mem::size_of::<GcDepth>())
                );
            }
            self.gcd.resize(m, GcDepth::default());
        }
        self.realloc_rseq_buffer(info)
    }

    /// `ngcd`
    pub fn ngcd(&self) -> usize {
        self.gcd.len()
    }

    /// `update_checksum`
    fn update_checksum(&mut self, r: &Rec<'_>) {
        self.checksum[0] = self.checksum[0].wrapping_add(crc32(r.qname));
        if r.l_qseq == 0 {
            return;
        }
        self.checksum[1] = self.checksum[1].wrapping_add(crc32(r.seq));
        self.checksum[2] = self.checksum[2].wrapping_add(crc32(r.quals));
    }

    /// `collect_barcode_stats`
    fn collect_barcode_stats(&mut self, r: &Rec<'_>, aux: &AuxTags<'_>) {
        for tag in 0..self.barcodes.len() {
            let (tname, qname) = (self.barcodes[tag].tag_name, self.barcodes[tag].qual_name);
            let Some(bc) = aux[AUX_BARCODE + 2 * tag] else {
                continue;
            };
            let Some(barcode) = samx_core::sort::record::aux2z(bc) else {
                continue;
            };
            let blen = barcode.len() as u32;
            if blen == 0 {
                continue;
            }
            let b = &mut self.barcodes[tag];
            if b.nbases == 0 {
                b.nbases = blen;
                b.acgtno = vec![Acgtno::default(); blen as usize];
                b.quals = vec![0; blen as usize * NQUALS];
            }
            if blen > b.nbases {
                eprintln!(
                    "Barcodes with tag {} differ in length at sequence '{}'",
                    String::from_utf8_lossy(&tname),
                    String::from_utf8_lossy(r.qname)
                );
                continue;
            }
            let mut error_flag = false;
            for (i, &ch) in barcode.iter().enumerate() {
                let a = &mut b.acgtno[i];
                match ch {
                    b'A' => a.a += 1,
                    b'C' => a.c += 1,
                    b'G' => a.g += 1,
                    b'T' => a.t += 1,
                    b'N' => a.n += 1,
                    _ => {
                        if b.tag_sep >= 0 {
                            if b.tag_sep != i as i32 {
                                if self.error_number < ERROR_LIMIT {
                                    eprintln!(
                                        "Barcode separator for tag {} is in a different position or wrong barcode content('{}') at sequence '{}'",
                                        String::from_utf8_lossy(&tname),
                                        String::from_utf8_lossy(barcode),
                                        String::from_utf8_lossy(r.qname)
                                    );
                                    self.error_number += 1;
                                }
                                error_flag = true;
                            }
                        } else {
                            b.tag_sep = i as i32;
                        }
                    }
                }
                if error_flag {
                    break;
                }
            }
            if error_flag {
                continue;
            }
            let Some(qt) = aux[AUX_BARCODE + 2 * tag + 1] else {
                continue;
            };
            let Some(barqual) = samx_core::sort::record::aux2z(qt) else {
                continue;
            };
            if barqual.len() as u32 == blen {
                for (i, &c) in barqual.iter().enumerate() {
                    // `char` is signed on x86-64.
                    let q = i32::from(c as i8) - 33;
                    if q >= 0 && (q as usize) < NQUALS {
                        b.quals[i * NQUALS + q as usize] += 1;
                        if q > b.max_qual {
                            b.max_qual = q;
                        }
                    }
                }
            } else {
                let e = self.error_number;
                self.error_number = e.wrapping_add(1);
                if e < ERROR_LIMIT {
                    eprintln!(
                        "{} length and {} length don't match for sequence '{}'",
                        String::from_utf8_lossy(&tname),
                        String::from_utf8_lossy(&qname),
                        String::from_utf8_lossy(r.qname)
                    );
                }
            }
        }
    }

    /// `collect_orig_read_stats`; returns the GC count.
    fn collect_orig_read_stats(
        &mut self,
        r: &Rec<'_>,
        info: &Info,
        aux: &AuxTags<'_>,
    ) -> Result<u32, Fatal> {
        let seq_len = r.l_qseq;
        self.total_len += seq_len as u64;
        if r.flag & BAM_FQCFAIL != 0 {
            self.nreads_qcfailed += 1;
        }
        if r.flag & BAM_FPAIRED != 0 {
            self.nreads_paired_tech += 1;
        }
        let order = read_order(r.flag);
        let reverse = r.flag & BAM_FREVERSE != 0;
        let mut gc_count = 0u32;
        if order == READ_ORDER_FIRST || order == READ_ORDER_LAST {
            let k = usize::from(order == READ_ORDER_LAST) * 2 + usize::from(reverse);
            gc_count = count_bases(&mut self.bases[k], r.seq, seq_len, reverse);
        }
        let ngc1 = (NGC - 1) as i64;
        let gc_idx_min = (i64::from(gc_count) * ngc1 / seq_len as i64) as i32;
        let mut gc_idx_max = ((i64::from(gc_count) + 1) * ngc1 / seq_len as i64) as i32;
        if gc_idx_max >= NGC as i32 {
            gc_idx_max = NGC as i32 - 1;
        }
        let which = match order {
            READ_ORDER_FIRST => {
                self.nreads_1st += 1;
                self.total_len_1st += seq_len as u64;
                for i in gc_idx_min..gc_idx_max {
                    self.gc_1st[i as usize] += 1;
                }
                Some(0)
            }
            READ_ORDER_LAST => {
                self.nreads_2nd += 1;
                self.total_len_2nd += seq_len as u64;
                for i in gc_idx_min..gc_idx_max {
                    self.gc_2nd[i as usize] += 1;
                }
                Some(1)
            }
            _ => {
                self.nreads_other += 1;
                None
            }
        };
        if info.trim_qual > 0 {
            self.nbases_trimmed += bwa_trim_read(info.trim_qual, r.quals, reverse) as u64;
        }
        if let Some(w) = which {
            let mx = r.quals.iter().copied().max().unwrap_or(0);
            if i32::from(mx) > self.max_qual {
                self.grow_quals(i32::from(mx))?;
                self.max_qual = i32::from(mx);
            }
            let n = self.nbases as usize;
            // A slice, not the Vec: its pointer and length stay in registers across the stores.
            let q: &mut [u64] = &mut self.quals[w];
            if reverse {
                for (i, &qual) in r.quals.iter().rev().enumerate() {
                    q[qual as usize * n + i] += 1;
                }
            } else {
                for (i, &qual) in r.quals.iter().enumerate() {
                    q[qual as usize * n + i] += 1;
                }
            }
            // Separately, so that it vectorizes.
            self.sum_qual += r.quals.iter().map(|&q| u64::from(q)).sum::<u64>();
        }
        if order == READ_ORDER_FIRST {
            self.collect_barcode_stats(r, aux);
        }
        if r.flag & BAM_FUNMAP != 0 {
            self.nreads_unmapped += 1;
        } else {
            self.nbases_mapped += seq_len as u64;
            if r.qual == 0 {
                self.nreads_mq0 += 1;
            }
            if !is_paired_and_mapped(r.flag) {
                self.nreads_single_mapped += 1;
            } else {
                self.nreads_paired_and_mapped += 1;
                if is_properly_paired(r.flag) {
                    self.nreads_properly_paired += 1;
                }
                if r.tid != r.mtid {
                    self.nreads_anomalous += 1;
                }
            }
        }
        Ok(gc_count)
    }

    /// `count_indels`
    fn count_indels(&mut self, r: &Rec<'_>, info: &Info) -> Result<(), Fatal> {
        let is_fwd = r.flag & BAM_FREVERSE == 0;
        let order = read_order(r.flag);
        let mut icycle: i32 = 0;
        let read_len = r.l_qseq as i32;
        for (cig, ncig) in r.cigar() {
            let ncig = ncig as i32;
            if ncig == 0 {
                continue;
            }
            if cig == BAM_CINS {
                let idx = if is_fwd {
                    icycle
                } else {
                    read_len - icycle - ncig
                };
                if idx < 0 {
                    fatal!("FIXME: read_len={read_len} vs icycle={icycle}\n");
                }
                if idx >= self.nbases {
                    fatal!(
                        "FIXME: {} vs {}, {}:{} {}\n",
                        idx,
                        self.nbases,
                        String::from_utf8_lossy(info.tid2name(r.tid)),
                        r.pos + 1,
                        String::from_utf8_lossy(r.qname)
                    );
                }
                if order == READ_ORDER_FIRST {
                    self.ins_cycles_1st[idx as usize] += 1;
                }
                if order == READ_ORDER_LAST {
                    self.ins_cycles_2nd[idx as usize] += 1;
                }
                icycle += ncig;
                if ncig <= self.nindels {
                    self.insertions[(ncig - 1) as usize] += 1;
                }
                continue;
            }
            if cig == BAM_CDEL {
                let idx = if is_fwd {
                    icycle - 1
                } else {
                    read_len - icycle - 1
                };
                if idx < 0 {
                    continue;
                }
                if idx >= self.nbases {
                    fatal!("FIXME: {} vs {}\n", idx, self.nbases);
                }
                if order == READ_ORDER_FIRST {
                    self.del_cycles_1st[idx as usize] += 1;
                }
                if order == READ_ORDER_LAST {
                    self.del_cycles_2nd[idx as usize] += 1;
                }
                if ncig <= self.nindels {
                    self.deletions[(ncig - 1) as usize] += 1;
                }
                continue;
            }
            if cig != BAM_CREF_SKIP && cig != BAM_CHARD_CLIP && cig != BAM_CPAD {
                icycle += ncig;
            }
        }
        Ok(())
    }

    /// `count_mismatches_per_cycle`
    fn count_mismatches_per_cycle(
        &mut self,
        r: &Rec<'_>,
        read_len: i32,
        info: &Info,
    ) -> Result<(), Fatal> {
        let is_fwd = r.flag & BAM_FREVERSE == 0;
        let (mut iread, mut icycle) = (0usize, 0i32);
        let mut iref = r.pos - self.rseq_pos;
        let max_len = self.max_len;
        let nbases = i64::from(self.nbases);
        let Some(mpc) = self.mpc_buf.as_mut() else {
            return Ok(());
        };
        for (cig, ncig) in r.cigar() {
            let ncig_i = ncig as i32;
            match cig {
                BAM_CINS => {
                    iread += ncig as usize;
                    icycle += ncig_i;
                    continue;
                }
                BAM_CDEL => {
                    iref += i64::from(ncig);
                    continue;
                }
                BAM_CSOFT_CLIP => {
                    icycle += ncig_i;
                    iread += ncig as usize;
                    continue;
                }
                BAM_CHARD_CLIP => {
                    icycle += ncig_i;
                    continue;
                }
                BAM_CREF_SKIP | BAM_CPAD => continue,
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {}
                _ => fatal!(
                    "TODO: cigar {}, {}:{} {}\n",
                    cig,
                    String::from_utf8_lossy(info.tid2name(r.tid)),
                    r.pos + 1,
                    String::from_utf8_lossy(r.qname)
                ),
            }
            if i64::from(ncig_i) + iref > self.nrseq_buf {
                fatal!(
                    "FIXME: {}+{} > {}, {}, {}:{}\n",
                    ncig_i,
                    iref,
                    self.nrseq_buf,
                    String::from_utf8_lossy(r.qname),
                    String::from_utf8_lossy(info.tid2name(r.tid)),
                    r.pos + 1
                );
            }
            for _ in 0..ncig {
                let cread = r.base(iread);
                let cref = self.rseq_buf[iref as usize];
                if cread == 15 {
                    let idx = if is_fwd {
                        icycle
                    } else {
                        read_len - icycle - 1
                    };
                    if idx > max_len {
                        fatal!("mpc: {idx}>{max_len}\n");
                    }
                    let idx = i64::from(idx) * NQUALS as i64;
                    if idx >= NQUALS as i64 * nbases || idx < 0 {
                        fatal!("FIXME: mpc_buf overflow\n");
                    }
                    mpc[idx as usize] += 1;
                } else if cref != 0 && cread != 0 && cref != cread {
                    let qual = r.quals[iread].wrapping_add(1);
                    let idx = if is_fwd {
                        icycle
                    } else {
                        read_len - icycle - 1
                    };
                    if idx > max_len {
                        fatal!(
                            "mpc: {}>{} ({} {} {})\n",
                            idx,
                            max_len,
                            String::from_utf8_lossy(info.tid2name(r.tid)),
                            r.pos + 1,
                            String::from_utf8_lossy(r.qname)
                        );
                    }
                    let idx = i64::from(idx) * NQUALS as i64 + i64::from(qual);
                    if idx >= NQUALS as i64 * nbases || idx < 0 {
                        fatal!("FIXME: mpc_buf overflow\n");
                    }
                    mpc[idx as usize] += 1;
                }
                iref += 1;
                iread += 1;
                icycle += 1;
            }
        }
        Ok(())
    }

    /// `read_ref_seq`
    fn read_ref_seq(
        &mut self,
        tid: i32,
        pos: i64,
        mut end: i64,
        info: &Info,
        fai: &mut dyn RefFetch,
    ) -> Result<(), Fatal> {
        let mut m = self.rseq_buf.len() as i64;
        if end < pos + m - 1 {
            end = pos + m - 1;
        } else if m < end - pos {
            m = end - pos;
            self.rseq_buf.resize(m as usize, 0);
        }
        let _ = end;
        let name = info.tid2name(tid);
        let seq = match fai.fetch(name, pos, pos + m - 1) {
            Ok(s) => s,
            Err(_) => fatal!(
                "Failed to fetch the sequence \"{}\"\n",
                String::from_utf8_lossy(name)
            ),
        };
        let len = seq.len();
        for (d, &c) in self.rseq_buf.iter_mut().zip(&seq) {
            *d = match c {
                b'A' | b'a' => 1,
                b'C' | b'c' => 2,
                b'G' | b'g' => 4,
                b'T' | b't' => 8,
                _ => 0,
            };
        }
        if len < self.rseq_buf.len() {
            self.rseq_buf[len..].fill(0);
        }
        self.nrseq_buf = len as i64;
        self.rseq_pos = pos;
        self.tid = tid;
        Ok(())
    }

    /// `fai_gc_content`
    fn fai_gc_content(&self, pos: i64, len: i32) -> f32 {
        let i = pos - self.rseq_pos;
        let mut ito = i + i64::from(len);
        if ito > self.nrseq_buf {
            ito = self.nrseq_buf;
        }
        let (mut gc, mut count) = (0u32, 0u32);
        if i < ito {
            for &c in &self.rseq_buf[i as usize..ito as usize] {
                if c == 2 || c == 4 {
                    gc += 1;
                    count += 1;
                } else if c == 1 || c == 8 {
                    count += 1;
                }
            }
        }
        if count != 0 {
            gc as f32 / count as f32
        } else {
            0.0
        }
    }

    /// `round_buffer_flush`
    pub fn round_buffer_flush(&mut self, mut pos: i64, info: &Info) -> Result<(), Fatal> {
        let rb = &mut self.cov_rbuf;
        if pos == rb.pos {
            return Ok(());
        }
        let new_pos = pos;
        if pos == -1 || pos - rb.pos >= i64::from(rb.size) {
            pos = rb.pos + i64::from(rb.size) - 1;
        }
        if pos < rb.pos {
            fatal!(
                "Expected coordinates in ascending order, got {} after {}\n",
                pos,
                rb.pos
            );
        }
        let mut ifrom = rb.start;
        let ito = lidx2ridx(rb.start, rb.size, rb.pos, pos - 1);
        let (min, max, n, step) = (info.cov_min, info.cov_max, self.ncov, info.cov_step);
        let cov = &mut self.cov;
        let mut take = |v: &mut i32| {
            if *v != 0 {
                cov[coverage_idx(min, max, n, step, *v) as usize] += 1;
                *v = 0;
            }
        };
        if ifrom > ito {
            for v in &mut rb.buffer[ifrom as usize..rb.size as usize] {
                take(v);
            }
            ifrom = 0;
        }
        if ifrom <= ito {
            for v in &mut rb.buffer[ifrom as usize..=ito as usize] {
                take(v);
            }
        }
        rb.start = if new_pos == -1 {
            0
        } else {
            lidx2ridx(rb.start, rb.size, rb.pos, pos)
        };
        rb.pos = new_pos;
        Ok(())
    }

    /// `remove_overlaps`, `[pmin, pmax)` 0-based.
    fn remove_overlaps(
        &mut self,
        r: &Rec<'_>,
        pairs: &mut Pairs,
        mut pmin: i64,
        pmax: i64,
    ) -> Result<(), Fatal> {
        let order = u32::from(r.flag & BAM_FREAD1 != 0) * READ_ORDER_FIRST
            + u32::from(r.flag & BAM_FREAD2 != 0) * READ_ORDER_LAST;
        if r.flag & BAM_FPAIRED == 0
            || r.flag & BAM_FMUNMAP != 0
            || i64::from(r.isize).abs() >= 2 * r.l_qseq as i64
            || (order != READ_ORDER_FIRST && order != READ_ORDER_LAST)
        {
            if pmin >= 0 {
                self.cov_rbuf.insert(pmin, pmax)?;
            }
            return Ok(());
        }
        let qname = r.qname;
        match pairs.0.get_mut(qname) {
            None => {
                if pmin == -1 {
                    return Ok(());
                }
                let mut chunks = Vec::with_capacity(DEFAULT_CHUNK_NO);
                chunks.push((pmin, pmax));
                pairs.0.insert(
                    qname.into(),
                    Pair {
                        first: order,
                        chunks,
                    },
                );
                self.pair_count = self.pair_count.wrapping_add(1);
            }
            Some(pc) => {
                if order == pc.first {
                    if pmin == -1 {
                        return Ok(());
                    }
                    pc.chunks.push((pmin, pmax));
                } else {
                    if pmin == -1 {
                        pairs.0.remove(qname);
                        self.pair_count = self.pair_count.wrapping_sub(1);
                        return Ok(());
                    }
                    for &(beg, end) in &pc.chunks {
                        if pmin >= end {
                            continue;
                        }
                        if pmax <= beg {
                            break;
                        }
                        if pmin < beg {
                            self.cov_rbuf.insert(pmin, beg)?;
                            pmin = beg;
                        }
                        if pmax <= end {
                            self.nbases_mapped_cigar =
                                self.nbases_mapped_cigar.wrapping_sub((pmax - pmin) as u64);
                            return Ok(());
                        }
                        self.nbases_mapped_cigar =
                            self.nbases_mapped_cigar.wrapping_sub((end - pmin) as u64);
                        pmin = end;
                    }
                }
            }
        }
        self.cov_rbuf.insert(pmin, pmax)
    }

    /// `is_in_regions`
    fn is_in_regions(&mut self, r: &Rec<'_>) -> Result<bool, Fatal> {
        let Some(regions) = self.regions.as_mut() else {
            return Ok(true);
        };
        if r.tid < 0 || r.tid as usize >= self.nregions {
            return Ok(false);
        }
        if !self.is_sorted {
            fatal!("The BAM must be sorted in order for -t to work.\n");
        }
        let reg = &mut regions[r.tid as usize];
        if reg.cpos == reg.npos {
            return Ok(false);
        }
        let mut i = reg.cpos;
        while i < reg.npos && reg.pos[i].1 <= r.pos {
            i += 1;
        }
        if i >= reg.npos {
            reg.cpos = reg.npos;
            return Ok(false);
        }
        let endpos = r.endpos();
        if endpos < reg.pos[i].0 {
            return Ok(false);
        }
        reg.cpos = i;
        self.reg_from = reg.pos[i].0;
        self.reg_to = reg.pos[i].1;
        self.nchunks = 0;
        while i < reg.npos {
            if r.pos < reg.pos[i].1 && endpos >= reg.pos[i].0 {
                let c = ((r.pos + 1).max(reg.pos[i].0), endpos.min(reg.pos[i].1));
                // `chunks` holds `nchunks` entries in C (a heap overflow otherwise).
                if self.nchunks < self.chunks.len() {
                    self.chunks[self.nchunks] = c;
                } else {
                    self.chunks.push(c);
                }
                self.nchunks += 1;
            }
            i += 1;
        }
        Ok(true)
    }

    /// `collect_stats`
    pub fn collect(
        &mut self,
        r: &Rec<'_>,
        info: &Info,
        fai: Option<&mut dyn RefFetch>,
        pairs: &mut Pairs,
    ) -> Result<(), Fatal> {
        if !self.is_in_regions(r)? {
            return Ok(());
        }
        let aux: AuxTags<'_> = r.aux_scan(&AUX_TAGS);
        if let Some(rg_hash) = &self.rg_hash {
            // samtools looks up `rg + 1` as a C string whatever the tag's type.
            let Some(v) = aux[AUX_RG] else {
                return Ok(());
            };
            let v = &v[1..];
            let s = &v[..v.iter().position(|&b| b == 0).unwrap_or(v.len())];
            if !rg_hash.contains(s) {
                return Ok(());
            }
        }
        let flag = i32::from(r.flag);
        if info.flag_require != 0 && (flag & info.flag_require) != info.flag_require {
            self.nreads_filtered += 1;
            return Ok(());
        }
        if info.flag_filter != 0 && (flag & info.flag_filter) != 0 {
            self.nreads_filtered += 1;
            return Ok(());
        }
        if info.filter_readlen != -1 && r.l_qseq as i64 != i64::from(info.filter_readlen) {
            return Ok(());
        }
        self.update_checksum(r);
        if r.flag & BAM_FSECONDARY != 0 {
            self.nreads_secondary += 1;
            return Ok(());
        }
        if r.flag & BAM_FSUPPLEMENTARY != 0 {
            self.nreads_supplementary += 1;
        }
        let seq_len = r.l_qseq as i32;
        if seq_len == 0 {
            return Ok(());
        }
        let order = read_order(r.flag);
        let mut read_len = seq_len;
        for (op, len) in r.cigar() {
            if op == BAM_CHARD_CLIP {
                read_len = read_len.wrapping_add(len as i32);
            }
        }
        if read_len >= self.nbases {
            self.realloc_buffers(read_len, info)?;
        }
        if self.max_len < read_len {
            self.max_len = read_len;
        }
        if order == READ_ORDER_FIRST && self.max_len_1st < read_len {
            self.max_len_1st = read_len;
        }
        if order == READ_ORDER_LAST && self.max_len_2nd < read_len {
            self.max_len_2nd = read_len;
        }
        if r.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FQCFAIL | BAM_FDUP) == 0
        {
            self.mapping_qualities[r.qual as usize] += 1;
        }
        let mut gc_count = 0u32;
        if r.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) == 0 {
            if r.flag & BAM_FDUP != 0 {
                self.total_len_dup += seq_len as u64;
                self.nreads_dup += 1;
            }
            let rl = read_len as usize;
            self.read_lengths[rl] += 1;
            if order == READ_ORDER_FIRST {
                self.read_lengths_1st[rl] += 1;
            }
            if order == READ_ORDER_LAST {
                self.read_lengths_2nd[rl] += 1;
            }
            gc_count = self.collect_orig_read_stats(r, info, &aux)?;
        }
        if r.flag & BAM_FUNMAP != 0 {
            return Ok(());
        }
        self.count_indels(r, info)?;

        if is_paired_and_mapped(r.flag) && r.flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) == 0 {
            let mut isize = r.isize.wrapping_abs();
            if info.nisize > 0 && isize > info.nisize {
                isize = info.nisize;
            }
            if isize > 0 || r.tid == r.mtid {
                let pos_fst = r.mpos - r.pos;
                let is_fst: i64 = if r.flag & BAM_FREAD1 != 0 { 1 } else { -1 };
                let is_fwd: i64 = if r.flag & BAM_FREVERSE != 0 { -1 } else { 1 };
                let is_mfwd: i64 = if r.flag & BAM_FMREVERSE != 0 { -1 } else { 1 };
                let field = if is_fwd * is_mfwd > 0 {
                    OTHER
                } else if is_fst * pos_fst > 0 {
                    if is_fst * is_fwd > 0 { IN } else { OUT }
                } else if is_fst * pos_fst < 0 {
                    if is_fst * is_fwd > 0 { OUT } else { IN }
                } else {
                    IN
                };
                self.isize.inc(isize, field);
            }
        }

        if let Some(nm) = aux[AUX_NM] {
            self.nmismatches = self
                .nmismatches
                .wrapping_add(samx_core::sort::record::aux2i(nm) as u64);
        }

        if r.n_cigar() == 0 {
            fatal!("FIXME: mapped read with no cigar?\n");
        }
        let mut readlen = seq_len;
        if self.regions.is_some() {
            let mut iref = r.pos + 1;
            for (cig, n) in r.cigar() {
                let ncig_init = i64::from(n as i32);
                let mut ncig = ncig_init;
                if ncig == 0 {
                    continue;
                }
                if cig == BAM_CDEL {
                    readlen = readlen.wrapping_add(ncig as i32);
                } else if cig == BAM_CMATCH || cig == BAM_CEQUAL || cig == BAM_CDIFF {
                    if iref < self.reg_from {
                        ncig -= self.reg_from - iref;
                    }
                    if iref + ncig_init - 1 > self.reg_to {
                        ncig -= iref + ncig_init - 1 - self.reg_to;
                    }
                    // `ncig` is an int in C.
                    let mut ncig = ncig as i32;
                    if ncig < 0 {
                        ncig = 0;
                    }
                    self.nbases_mapped_cigar =
                        self.nbases_mapped_cigar.wrapping_add(ncig as i64 as u64);
                    iref += i64::from(n);
                } else if cig == BAM_CINS {
                    iref += ncig;
                    if iref >= self.reg_from && iref <= self.reg_to {
                        self.nbases_mapped_cigar =
                            self.nbases_mapped_cigar.wrapping_add(ncig as u64);
                    }
                }
            }
        } else {
            for (cig, n) in r.cigar() {
                if cig == BAM_CMATCH || cig == BAM_CINS || cig == BAM_CEQUAL || cig == BAM_CDIFF {
                    self.nbases_mapped_cigar = self.nbases_mapped_cigar.wrapping_add(u64::from(n));
                }
                if cig == BAM_CDEL {
                    readlen = readlen.wrapping_add(n as i32);
                }
            }
        }

        if self.tid == r.tid && r.pos < self.pos {
            self.is_sorted = false;
        }
        self.pos = r.pos;

        if !self.is_sorted {
            return Ok(());
        }
        if self.tid == -1 || self.tid != r.tid {
            self.round_buffer_flush(-1, info)?;
        }
        self.last_read_flush = self.last_read_flush.wrapping_add(1);
        if self.pair_count > DEFAULT_PAIR_MAX && self.last_read_flush > DEFAULT_PAIR_MAX {
            self.pair_count = self.pair_count.wrapping_sub(pairs.cleanup(r.pos));
            self.last_read_flush = 0;
        }
        if self.last_pair_tid != r.tid as u32 {
            self.pair_count = self.pair_count.wrapping_sub(pairs.cleanup(i64::MAX - 1));
            self.last_pair_tid = r.tid as u32;
            self.last_read_flush = 0;
        }

        let readlen = i64::from(readlen);
        let bin = i64::from(info.gcd_bin_size);
        if let Some(fai) = fai {
            let mut inc_ref: i64 = 0;
            let mut inc_gcd = false;
            if self.rseq_pos == -1
                || self.tid != r.tid
                || self.rseq_pos + self.nrseq_buf < r.pos + readlen
            {
                inc_ref = r.pos + readlen;
                inc_gcd = true;
            } else if self.gcd_pos + bin < r.pos + readlen {
                inc_gcd = true;
                if self.rseq_pos + self.nrseq_buf < r.pos + bin {
                    inc_ref = r.pos + bin;
                }
            }
            if inc_gcd {
                self.igcd += 1;
                if self.igcd as usize >= self.ngcd() {
                    self.realloc_gcd_buffer(info)?;
                }
                if inc_ref != 0 {
                    self.read_ref_seq(r.tid, r.pos, inc_ref, info, fai)?;
                }
                self.gcd_pos = r.pos;
                let gc = self.fai_gc_content(self.gcd_pos, info.gcd_bin_size);
                self.gcd[self.igcd as usize].gc = gc;
            }
            self.count_mismatches_per_cycle(r, read_len, info)?;
        } else if self.gcd_pos == -1 || self.tid != r.tid || r.pos - self.gcd_pos > bin {
            self.tid = r.tid;
            self.gcd_pos = r.pos;
            self.igcd += 1;
            if self.igcd as usize >= self.ngcd() {
                self.realloc_gcd_buffer(info)?;
            }
        }
        let g = &mut self.gcd[self.igcd as usize];
        g.depth = g.depth.wrapping_add(1);
        if !info.has_fai {
            g.gc += gc_count as f32 / seq_len as f32;
        }

        self.round_buffer_flush(r.pos, info)?;
        if self.regions.is_some() {
            let mut p = r.pos;
            let mut j = 0usize;
            let mut i = 0usize;
            let cig: Vec<(u32, u32)> = r.cigar().collect();
            while j < cig.len() && i < self.nchunks {
                let (op, oplen) = cig[j];
                let oplen = i64::from(oplen);
                if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                    let pmin = p.max(self.chunks[i].0 - 1);
                    let pmax = (p + oplen).min(self.chunks[i].1);
                    if pmax > pmin {
                        if info.remove_overlaps {
                            self.remove_overlaps(r, pairs, pmin, pmax)?;
                        } else {
                            self.cov_rbuf.insert(pmin, pmax)?;
                        }
                    }
                }
                let pnew = p + if cigar_type(op) & 2 != 0 { oplen } else { 0 };
                if pnew >= self.chunks[i].1 {
                    i += 1;
                } else {
                    j += 1;
                    p = pnew;
                }
            }
        } else {
            let mut p = r.pos;
            for (op, oplen) in r.cigar() {
                let oplen = i64::from(oplen);
                if op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF {
                    if info.remove_overlaps {
                        self.remove_overlaps(r, pairs, p, p + oplen)?;
                    } else {
                        self.cov_rbuf.insert(p, p + oplen)?;
                    }
                }
                if cigar_type(op) & 2 != 0 {
                    p += oplen;
                }
            }
        }
        if info.remove_overlaps {
            self.remove_overlaps(r, pairs, -1, -1)?;
        }
        Ok(())
    }
}

/// G+C bases among the two 4-bit codes of a packed byte (C = 2, G = 4).
const GC_PAIR: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut b = 0;
    while b < 256 {
        t[b] = (((0x14u32 >> (b >> 4)) & 1) + ((0x14u32 >> (b & 15)) & 1)) as u8;
        b += 1;
    }
    t
};

/// Count the bases of one read into `[cycle * 16 + code]`; returns the G+C count.
#[inline]
fn count_bases(cnt: &mut [u64], seq: &[u8], len: usize, reverse: bool) -> u32 {
    let pairs = len / 2;
    let mut gc = 0u32;
    if reverse {
        // Packed byte j holds cycles len-1-2j (high nibble) and len-2-2j (low nibble): one
        // 32-entry row pair, walked from the end.
        let rows = &mut cnt[(len & 1) * 16..len * 16];
        for (row, &b) in rows
            .as_chunks_mut::<32>()
            .0
            .iter_mut()
            .rev()
            .zip(&seq[..pairs])
        {
            row[16 + (b >> 4) as usize] += 1;
            row[(b & 15) as usize] += 1;
            gc += u32::from(GC_PAIR[b as usize]);
        }
        if len & 1 == 1 {
            let hi = seq[pairs] >> 4;
            cnt[hi as usize] += 1;
            gc += (0x14u32 >> hi) & 1;
        }
    } else {
        for (row, &b) in cnt[..pairs * 32]
            .as_chunks_mut::<32>()
            .0
            .iter_mut()
            .zip(&seq[..pairs])
        {
            row[(b >> 4) as usize] += 1;
            row[16 + (b & 15) as usize] += 1;
            gc += u32::from(GC_PAIR[b as usize]);
        }
        if len & 1 == 1 {
            let hi = seq[pairs] >> 4;
            cnt[(len - 1) * 16 + hi as usize] += 1;
            gc += (0x14u32 >> hi) & 1;
        }
    }
    gc
}

/// `coverage_idx`
#[inline]
fn coverage_idx(min: i32, max: i32, n: i32, step: i32, depth: i32) -> i32 {
    if depth < min {
        return 0;
    }
    if depth > max {
        return n - 1;
    }
    1 + (depth - min) / step
}

/// `bwa_trim_read`
fn bwa_trim_read(trim_qual: i32, quals: &[u8], reverse: bool) -> i32 {
    let len = quals.len() as i32;
    if len < BWA_MIN_RDLEN {
        return 0;
    }
    let max_trimmed = len - BWA_MIN_RDLEN + 1;
    let (mut sum, mut max_sum, mut max_l) = (0i32, 0i32, 0i32);
    for l in 0..max_trimmed {
        let q = quals[if reverse { l } else { len - 1 - l } as usize];
        sum = sum.wrapping_add(trim_qual - i32::from(q));
        if sum < 0 {
            break;
        }
        if sum > max_sum {
            max_sum = sum;
            max_l = l;
        }
    }
    max_l
}

#[inline]
fn read_order(flag: u16) -> u32 {
    if flag & BAM_FPAIRED != 0 {
        u32::from(flag & BAM_FREAD1 != 0) * READ_ORDER_FIRST
            + u32::from(flag & BAM_FREAD2 != 0) * READ_ORDER_LAST
    } else {
        READ_ORDER_FIRST
    }
}

#[inline]
fn is_paired_and_mapped(flag: u16) -> bool {
    flag & BAM_FPAIRED != 0 && flag & BAM_FUNMAP == 0 && flag & BAM_FMUNMAP == 0
}

#[inline]
fn is_properly_paired(flag: u16) -> bool {
    flag & (BAM_FPAIRED | BAM_FPROPER_PAIR) == (BAM_FPAIRED | BAM_FPROPER_PAIR)
        && flag & BAM_FUNMAP == 0
}

/// `hts_crc32` (zlib CRC-32)
#[inline]
pub fn crc32(b: &[u8]) -> u32 {
    samx_core::index::crc32(b)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aux_tags_match_barcodes() {
        for (i, (t, q)) in BARCODE_TAGS.iter().enumerate() {
            assert_eq!(AUX_TAGS[AUX_BARCODE + 2 * i], *t);
            assert_eq!(AUX_TAGS[AUX_BARCODE + 2 * i + 1], *q);
        }
        assert_eq!(AUX_TAGS[AUX_RG], *b"RG");
        assert_eq!(AUX_TAGS[AUX_NM], *b"NM");
    }

    /// `count_bases` against the per-base definition (`bam_seqi` at each cycle).
    #[test]
    fn count_bases_matches_naive() {
        let mut x = 0x9e37_79b9u32;
        for len in 0..40usize {
            for reverse in [false, true] {
                let seq: Vec<u8> = (0..len.div_ceil(2))
                    .map(|_| {
                        x ^= x << 13;
                        x ^= x >> 17;
                        x ^= x << 5;
                        x as u8
                    })
                    .collect();
                let base = |i: usize| (seq[i >> 1] >> ((!i & 1) << 2)) & 0xf;
                let mut want = vec![0u64; 40 * 16];
                let mut want_gc = 0;
                for i in 0..len {
                    let b = base(i);
                    let cycle = if reverse { len - 1 - i } else { i };
                    want[cycle * 16 + b as usize] += 1;
                    want_gc += u32::from(b == 2 || b == 4);
                }
                let mut got = vec![0u64; 40 * 16];
                let gc = count_bases(&mut got, &seq, len, reverse);
                assert_eq!((got, gc), (want, want_gc), "len {len} reverse {reverse}");
            }
        }
    }
}
