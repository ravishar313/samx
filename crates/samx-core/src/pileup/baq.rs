//! BAQ (per-Base Alignment Quality): htslib 1.25 `probaln_glocal` (probaln.c),
//! `sam_prob_realn` and `sam_cap_mapq` (realn.c).
//!
//! The floating point work is done in the same order and precision as htslib's optimised C
//! (no fused multiply-add, `float` parameters where htslib has them), so the qualities come out
//! bit-identical. Buffers are kept between reads instead of allocated per read.
//!
//! [`Baq::realn_batch`] runs the HMM of several reads at once, one read per SIMD lane
//! (AVX-512, AVX2 or NEON), for reads whose matrices have the same shape. Each lane does the
//! scalar code's operations in the scalar code's order, so the results are the same bits.

use super::bam::{
    BAM_CDEL, BAM_CDIFF, BAM_CEQUAL, BAM_CHARD_CLIP, BAM_CINS, BAM_CMATCH, BAM_CREF_SKIP,
    BAM_CSOFT_CLIP, BAM_FUNMAP, Bam, SEQ_NT16_INT, SEQ_NT16_TABLE,
};

pub const BAQ_APPLY: i32 = 1;
pub const BAQ_EXTEND: i32 = 2;
pub const BAQ_REDO: i32 = 4;
const BAQ_ILLUMINA: i32 = 1 << 3;

const EI: f64 = 0.25;
const EM: f64 = 0.333_333_333_33;

/// `probaln_par_t`
#[derive(Clone, Copy, Debug)]
pub struct Par {
    pub d: f32,
    pub e: f32,
    pub bw: i32,
}

fn qual2prob() -> &'static [f32; 256] {
    static T: std::sync::OnceLock<[f32; 256]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0f32; 256];
        for (i, v) in t.iter_mut().enumerate() {
            *v = 10f64.powf(-(i as f64) / 10.0) as f32;
        }
        t
    })
}

/// `seq_nt16_int[seq_nt16_table[c]]` for a reference character.
fn ref_code() -> &'static [u8; 256] {
    static T: std::sync::OnceLock<[u8; 256]> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut t = [0u8; 256];
        for (c, v) in t.iter_mut().enumerate() {
            *v = SEQ_NT16_INT[SEQ_NT16_TABLE[c] as usize];
        }
        t
    })
}

/// C's `(int)x` on x86-64 (`cvttsd2si`): NaN and out-of-range values give `INT_MIN`.
#[inline]
fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2_147_483_648.0 || x <= -2_147_483_649.0 {
        i32::MIN
    } else {
        x as i32
    }
}

/// Maximum scratch buffer elements retained across [`Baq::glocal`] calls (8 MiB per `f64`
/// matrix buffer). Short and normal reads reuse the buffers with zero reallocation, while
/// outlier long/wide-band reads release their multi-megabyte buffers back to the allocator.
const MAX_RETAIN_ELEMS: usize = 1 << 20;

/// Reusable work space for [`Baq::realn`] and [`Baq::glocal`].
#[derive(Default)]
pub struct Baq {
    f: Vec<f64>,
    b: Vec<f64>,
    s: Vec<f64>,
    qual: Vec<f32>,
    pub state: Vec<i32>,
    pub q: Vec<u8>,
    tseq: Vec<u8>,
    tref: Vec<u8>,
    bq: Vec<u8>,
    left: Vec<u8>,
    /// What [`Baq::realn`] returned for each record of the last [`Baq::realn_batch`], in the
    /// order they were given.
    pub codes: Vec<i32>,
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    wide: wide::Work,
}

/// The band and the model's constants of one `probaln_glocal` call: all that depends only on
/// the two lengths and the parameters, so reads that agree on those can share a kernel run.
struct Geom {
    bw: i32,
    /// Cells of one matrix row.
    i_dim: usize,
    /// `sM`, which is also `sI`.
    sm: f64,
    m: [f64; 9],
    b_m: f64,
    b_i: f64,
}

impl Geom {
    /// For `l_ref > 0` and `l_query > 0`. `None` when a row is too large to index.
    fn new(l_ref: i32, l_query: i32, c: &Par) -> Option<Geom> {
        let mut bw = l_ref.max(l_query);
        if bw > c.bw {
            bw = c.bw;
        }
        if bw < (l_ref - l_query).abs() {
            bw = (l_ref - l_query).abs();
        }
        let bw2 = i64::from(bw) * 2 + 1;
        let i_dim = if bw2 < i64::from(l_ref) {
            (bw2 as usize).checked_mul(3)?.checked_add(6)?
        } else {
            (l_ref as usize).checked_mul(3)?.checked_add(6)?
        };
        let sm = 1.0 / (2 * i64::from(l_query) + 2) as f64;
        let si = sm;
        let (d, e) = (c.d, c.e);
        let m: [f64; 9] = [
            f64::from((1.0f32 - d) - d) * (1.0 - sm),
            f64::from(d) * (1.0 - sm),
            f64::from(d) * (1.0 - sm),
            f64::from(1.0f32 - e) * (1.0 - si),
            f64::from(e) * (1.0 - si),
            0.0,
            f64::from(1.0f32 - e),
            0.0,
            f64::from(e),
        ];
        Some(Geom {
            bw,
            i_dim,
            sm,
            m,
            b_m: f64::from((1.0f32 - d) / l_ref as f32),
            b_i: f64::from(d / l_ref as f32),
        })
    }
}

/// The phred-scaled likelihood from the forward pass's scaling factors `s[0..=l_query + 1]`.
#[inline]
fn likelihood(s: impl Iterator<Item = f64>, l_ref: i32, l_query: i32) -> i32 {
    let mut p = 1.0f64;
    let mut pr1 = 0.0f64;
    for sv in s {
        p *= sv;
        if p < 1e-100 {
            pr1 += -4.343 * p.ln();
            p = 1.0;
        }
    }
    pr1 += -4.343 * (p * f64::from(l_ref) * f64::from(l_query)).ln();
    c_int(pr1 + 0.499)
}

/// The quality of a query base from its largest posterior `max` and the sum of its row.
#[inline]
fn posterior_qual(max: f64, sum: f64) -> u8 {
    let max = max / sum;
    let kq = c_int(-4.343 * (1.0 - max).ln() + 0.499);
    if kq > 100 { 99 } else { kq as u8 }
}

/// What [`Baq::prepare`] found for a record.
enum Prep {
    /// No HMM to run: the code `sam_prob_realn` returns.
    Done(i32),
    Run(Job),
}

/// One HMM to run: the query is `Baq::tseq` and the reference `Baq::tref[..span]`.
#[derive(Clone, Copy)]
struct Job {
    conf: Par,
    /// Where the reference window starts.
    xb: i32,
    span: usize,
}

/// Zero the cells of forward row `i` (band ending at `end`) that the next row (or, for the
/// `last` row, the final sum) reads without this row writing them. A cell is `l` values (one
/// per SIMD lane; 1 in the scalar code).
#[inline]
fn zero_edges(fi: &mut [f64], l: usize, bw: i32, i: i32, end: i32, last: bool) {
    let n = fi.len().min(6 * l);
    fi[..n].fill(0.0);
    let hi = (set_u(bw, i, end) + 3) * l;
    if last {
        if hi < fi.len() {
            fi[hi..].fill(0.0);
        }
    } else {
        for v in fi.iter_mut().skip(hi).take(3 * l) {
            *v = 0.0;
        }
    }
}

#[inline]
fn set_u(bw: i32, i: i32, k: i32) -> usize {
    let x = (i - bw).max(0);
    ((k - x + 1) * 3) as usize
}

/// One row of the backward pass (everything but the row buffers).
struct BackRow<'a> {
    ev: [f64; 4],
    qyi1: u8,
    m: &'a [f64; 9],
    e1: f64,
    e4: f64,
    n: f64,
    lr: usize,
}

impl BackRow<'_> {
    /// # Safety
    /// `xi + 2 < bi.len()`, `yi + 1 < bi1.len()` and (if `end < lr`) `yi + 3 < bi1.len()`,
    /// `beg <= end`, `beg >= 1`, `end <= lr`, `lr <= rf.len()`, and xi, yi are the cells of
    /// `k = end`.
    #[inline(always)]
    #[allow(clippy::too_many_arguments)]
    unsafe fn run<const Y: bool>(
        &self,
        bi: &mut [f64],
        bi1: &[f64],
        rf: &[u8],
        mut xi_5: f64,
        beg: usize,
        end: usize,
        mut xi: usize,
        mut yi: usize,
    ) {
        let m = self.m;
        let (e1, e4, n) = (self.e1, self.e4, self.n);
        let mut k = end;
        // SAFETY: see the function contract.
        unsafe {
            if k >= self.lr {
                // ee = 0 past the reference end.
                let ee = 0.0;
                let b1 = *bi1.get_unchecked(yi + 1);
                let v1 = ee * m[3] + e4 * b1;
                let v0 = ee * m[0] + e1 * b1 + m[2] * xi_5;
                let v2 = if Y {
                    ee * m[6] + m[8] * xi_5
                } else {
                    (ee * m[6] + m[8] * xi_5) * 0.0
                };
                xi_5 = v2;
                *bi.get_unchecked_mut(xi + 1) = v1 * n;
                *bi.get_unchecked_mut(xi) = v0 * n;
                *bi.get_unchecked_mut(xi + 2) = v2 * n;
                if k == beg {
                    return;
                }
                k -= 1;
                xi = xi.wrapping_sub(3);
                yi = yi.wrapping_sub(3);
            }
            loop {
                let r = *rf.get_unchecked(k);
                let ee = *self.ev.get_unchecked(
                    (usize::from((r | self.qyi1) > 3) << 1) | usize::from(r == self.qyi1),
                ) * *bi1.get_unchecked(yi + 3);
                let b1 = *bi1.get_unchecked(yi + 1);
                let v1 = ee * m[3] + e4 * b1;
                let v0 = ee * m[0] + e1 * b1 + m[2] * xi_5;
                let v2 = if Y {
                    ee * m[6] + m[8] * xi_5
                } else {
                    (ee * m[6] + m[8] * xi_5) * 0.0
                };
                xi_5 = v2;
                *bi.get_unchecked_mut(xi + 1) = v1 * n;
                *bi.get_unchecked_mut(xi) = v0 * n;
                *bi.get_unchecked_mut(xi + 2) = v2 * n;
                if k == beg {
                    return;
                }
                k -= 1;
                xi = xi.wrapping_sub(3);
                yi = yi.wrapping_sub(3);
            }
        }
    }
}

impl Baq {
    /// `probaln_glocal` with `state` and `q` wanted: fills `self.state` and `self.q` (length
    /// `query.len()`). Returns the phred-scaled likelihood, or `None` (INT_MIN) on bad input.
    pub fn glocal(&mut self, rf: &[u8], query: &[u8], iqual: &[u8], c: &Par) -> Option<i32> {
        if rf.len() > i32::MAX as usize
            || query.len() >= (i32::MAX - 2) as usize
            || iqual.len() < query.len()
        {
            return None;
        }
        let l_ref = rf.len() as i32;
        let l_query = query.len() as i32;
        self.state.clear();
        self.state.try_reserve(query.len()).ok()?;
        self.state.resize(query.len(), 0);
        self.q.clear();
        self.q.try_reserve(query.len()).ok()?;
        self.q.resize(query.len(), 0);
        if l_ref == 0 || l_query == 0 {
            return Some(0);
        }
        let g = Geom::new(l_ref, l_query, c)?;
        let (bw, i_dim, sm, m, b_m, b_i) = (g.bw, g.i_dim, g.sm, g.m, g.b_m, g.b_i);
        let si = sm;
        let lq = l_query as usize;
        let total = (lq + 1).checked_mul(i_dim)?;
        // htslib callocs both matrices. Here they keep whatever the last read left, and the
        // cells htslib reads before writing (so sees as zero) are zeroed as each row is done:
        // forward row i reads row i - 1 inside its band, cells 0..6 and the three cells after
        // the band; the last forward row is read everywhere; backward row i reads row i + 1
        // inside its band and cell 1. Row 1 leaves its deletion cells unset.
        let f = &mut self.f;
        if f.len() < total {
            if f.try_reserve(total - f.len()).is_err() {
                self.shrink_oversized();
                return None;
            }
            f.resize(total, 0.0);
        }
        let b = &mut self.b;
        if b.len() < total {
            if b.try_reserve(total - b.len()).is_err() {
                self.shrink_oversized();
                return None;
            }
            b.resize(total, 0.0);
        }
        let s = &mut self.s;
        s.clear();
        if s.try_reserve(lq + 2).is_err() {
            self.shrink_oversized();
            return None;
        }
        s.resize(lq + 2, 0.0);
        let q2p = qual2prob();
        let qual = &mut self.qual;
        qual.clear();
        if qual.try_reserve(lq).is_err() {
            self.shrink_oversized();
            return None;
        }
        qual.extend(iqual[..lq].iter().map(|&x| q2p[x as usize]));

        // forward
        f[set_u(bw, 0, 0)] = 1.0;
        s[0] = 1.0;
        {
            let fi = &mut f[i_dim..2 * i_dim];
            let end = l_ref.min(bw.saturating_add(1));
            zero_edges(fi, 1, bw, 1, end, lq == 1);
            let mut sum = 0.0f64;
            let q0 = f64::from(qual[0]);
            for k in 1..=end {
                let r = rf[(k - 1) as usize];
                let ev = if r > 3 || query[0] > 3 {
                    1.0
                } else if r == query[0] {
                    1.0 - q0
                } else {
                    q0 * EM
                };
                let u = set_u(bw, 1, k);
                fi[u] = ev * b_m;
                fi[u + 1] = EI * b_i;
                fi[u + 2] = 0.0;
                sum += fi[u] + fi[u + 1];
            }
            s[1] = sum;
        }
        for i in 2..=l_query {
            let (prev, cur) = f.split_at_mut(i as usize * i_dim);
            let fi1 = &prev[(i as usize - 1) * i_dim..];
            let fi = &mut cur[..i_dim];
            let qli = f64::from(qual[(i - 1) as usize]);
            let beg = 1.max(i - bw);
            let end = l_ref.min(i.saturating_add(bw));
            let qyi = query[(i - 1) as usize];
            let ev = [qli * EM, 1.0 - qli, 1.0, 1.0];
            let mm = 1.0 / s[(i - 1) as usize];
            let xm = [
                mm * m[0],
                mm * m[3],
                mm * m[6],
                EI * mm * m[1],
                EI * mm * m[4],
            ];
            let mut xi = set_u(bw, i, beg);
            let mut yi = set_u(bw, i - 1, beg - 1);
            let mut sum = 0.0f64;
            zero_edges(fi, 1, bw, i, end, i == l_query);
            if beg <= end {
                // Every cell this row touches, checked once (the band always fits a row).
                assert!(
                    set_u(bw, i, end) + 2 < fi.len() && set_u(bw, i - 1, end - 1) + 4 < fi1.len()
                );
                assert!(end as usize <= rf.len() && beg >= 1);
                // SAFETY: indices are within the bounds asserted above: xi and yi grow by 3 per
                // step up to their values at `k = end`, and `k - 1` stays in `0..end`.
                unsafe {
                    // htslib reads these two cells of the (zeroed) row before writing them.
                    let mut l_x0 = m[2] * 0.0;
                    let mut l_x2 = m[8] * 0.0;
                    let (kb, ke) = (beg as usize, end as usize);
                    for k in kb..=ke {
                        let r = *rf.get_unchecked(k - 1);
                        let cond = (usize::from((r | qyi) > 3) << 1) | usize::from(r == qyi);
                        let z0 = xm[0] * *fi1.get_unchecked(yi);
                        let z1 = xm[1] * *fi1.get_unchecked(yi + 1);
                        let z2 = xm[2] * *fi1.get_unchecked(yi + 2);
                        let z3 = xm[3] * *fi1.get_unchecked(yi + 3);
                        let z4 = xm[4] * *fi1.get_unchecked(yi + 4);
                        let x0 = *ev.get_unchecked(cond) * (z0 + z1 + z2);
                        let x1 = z3 + z4;
                        let x2 = l_x0 + l_x2;
                        *fi.get_unchecked_mut(xi) = x0;
                        *fi.get_unchecked_mut(xi + 1) = x1;
                        *fi.get_unchecked_mut(xi + 2) = x2;
                        sum += x0 + x1 + x2;
                        l_x0 = m[2] * x0;
                        l_x2 = m[8] * x2;
                        xi += 3;
                        yi += 3;
                    }
                }
            }
            s[i as usize] = sum;
        }
        {
            let mm = 1.0 / s[lq];
            let row = &f[lq * i_dim..];
            let mut sum = 0.0f64;
            for k in 1..=l_ref {
                let u = set_u(bw, l_query, k);
                if u < 3 || u >= i_dim {
                    continue;
                }
                sum += mm * row[u] * sm + mm * row[u + 1] * si;
            }
            s[lq + 1] = sum;
        }
        let pr = likelihood(s.iter().copied(), l_ref, l_query);

        // backward
        {
            let row = &mut b[lq * i_dim..(lq + 1) * i_dim];
            row[..3].fill(0.0);
            for k in 1..=l_ref {
                let u = set_u(bw, l_query, k);
                if u < 3 || u >= i_dim {
                    continue;
                }
                row[u] = sm / s[lq] / s[lq + 1];
                row[u + 1] = si / s[lq] / s[lq + 1];
            }
        }
        let e1 = EI * m[1];
        let e4 = EI * m[4];
        for i in (1..l_query).rev() {
            let beg = 1.max(i - bw);
            let end = l_ref.min(i.saturating_add(bw));
            let (lo, hi) = b.split_at_mut((i as usize + 1) * i_dim);
            let bi = &mut lo[i as usize * i_dim..];
            let bi1 = &hi[..i_dim];
            if beg > end {
                // An empty row is all zeros in htslib (cannot happen: bw >= |l_ref - l_query|).
                bi.fill(0.0);
                continue;
            }
            bi[..3].fill(0.0);
            let qli1 = f64::from(qual[i as usize]);
            let qyi1 = query[i as usize];
            // Row i + 1 is read up to cell `set_u(end) + 1`, and `set_u(end + 1)` unless the
            // band ends at the reference end.
            let top = set_u(bw, i + 1, end) + if end < l_ref { 3 } else { 1 };
            assert!(set_u(bw, i, end) + 2 < bi.len() && top < bi1.len());
            let rw = BackRow {
                ev: [qli1 * EM, 1.0 - qli1, 1.0, 1.0],
                qyi1,
                m: &m,
                e1,
                e4,
                n: 1.0 / s[i as usize],
                lr: l_ref as usize,
            };
            // htslib starts from `bi[set_u(end) + 5]`, which is never written: it is past the
            // band, or (with a narrow reference) cell 2 of row i + 1.
            // SAFETY: xi and yi are largest at `k = end`, asserted in bounds above; `rf[k]` is
            // read only for `k < l_ref`.
            unsafe {
                let (xi, yi) = (set_u(bw, i, end), set_u(bw, i + 1, end));
                // `* y` with y = 1.0 is exact, so row i > 1 skips it (one multiply less on the
                // loop-carried chain).
                if i > 1 {
                    rw.run::<true>(bi, bi1, rf, 0.0, beg as usize, end as usize, xi, yi);
                } else {
                    rw.run::<false>(bi, bi1, rf, 0.0, beg as usize, end as usize, xi, yi);
                }
            }
        }
        // MAP
        for i in 1..=l_query {
            let fi = &f[i as usize * i_dim..(i as usize + 1) * i_dim];
            let bi = &b[i as usize * i_dim..(i as usize + 1) * i_dim];
            let beg = 1.max(i - bw);
            let end = l_ref.min(i.saturating_add(bw));
            let mm = 1.0 / s[i as usize];
            let mut sum = 0.0f64;
            let mut max = 0.0f64;
            let mut max_k: i32 = -1;
            let mut u = set_u(bw, i, beg);
            let (beg, end) = (beg as u32, end as u32);
            if beg <= end {
                assert!(set_u(bw, i, end as i32) + 1 < i_dim);
                // SAFETY: u is largest at `k = end`, asserted in bounds above.
                unsafe {
                    for k in beg..=end {
                        let k = k as i32;
                        let z1 = mm * *fi.get_unchecked(u) * *bi.get_unchecked(u);
                        let z2 = mm * *fi.get_unchecked(u + 1) * *bi.get_unchecked(u + 1);
                        let which = z2 > z1;
                        let zm = if which { z2 } else { z1 };
                        // Branch-free `if zm > max { max = zm; max_k = ... }` (max is never NaN).
                        let gt = zm > max;
                        max = if gt { zm } else { max };
                        max_k = if gt {
                            ((k - 1) << 2) | i32::from(which)
                        } else {
                            max_k
                        };
                        sum += z1 + z2;
                        u += 3;
                    }
                }
            }
            self.state[(i - 1) as usize] = max_k;
            self.q[(i - 1) as usize] = posterior_qual(max, sum);
        }
        self.shrink_oversized();
        Some(pr)
    }

    fn shrink_oversized(&mut self) {
        if self.f.capacity() > MAX_RETAIN_ELEMS {
            self.f = Vec::new();
        }
        if self.b.capacity() > MAX_RETAIN_ELEMS {
            self.b = Vec::new();
        }
        if self.s.capacity() > MAX_RETAIN_ELEMS {
            self.s = Vec::new();
        }
        if self.qual.capacity() > MAX_RETAIN_ELEMS {
            self.qual = Vec::new();
        }
    }

    /// `sam_prob_realn(b, ref, ref_len, flag)`. `rf` is the whole reference sequence (as text).
    /// Returns htslib's code (0 done, -1 nothing to do, -3 already done, -4 failure).
    pub fn realn(&mut self, b: &mut Bam, rf: &[u8], flag: i32) -> i32 {
        match self.prepare(b, rf, flag) {
            Prep::Done(code) => code,
            Prep::Run(job) => self.run_scalar(b, flag, &job),
        }
    }

    /// [`Self::realn`] for every `(record, whole reference sequence)` of `recs`: each record
    /// ends up exactly as `realn` leaves it, and `self.codes` gets what `realn` returns, in
    /// the order of `recs`. Reads whose HMM matrices have the same shape run together, one per
    /// SIMD lane, where the CPU has the instructions; the others take the scalar code.
    pub fn realn_batch<'a>(
        &mut self,
        recs: impl Iterator<Item = (&'a mut Bam, &'a [u8])>,
        flag: i32,
    ) {
        #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
        {
            let lanes = wide::max_lanes();
            if lanes > 1 {
                self.realn_wide(recs, flag, lanes);
                return;
            }
        }
        self.codes.clear();
        for (b, rf) in recs {
            let code = self.realn(b, rf, flag);
            self.codes.push(code);
        }
    }

    /// The HMM (scalar) and what follows it for the read [`Self::prepare`] just set up.
    fn run_scalar(&mut self, b: &mut Bam, flag: i32, job: &Job) -> i32 {
        let tref = std::mem::take(&mut self.tref);
        let tseq = std::mem::take(&mut self.tseq);
        let code = self.hmm_post(b, flag, &tref[..job.span], &tseq, job);
        self.tref = tref;
        self.tseq = tseq;
        code
    }

    /// `probaln_glocal` of `tseq` on `tref`, then [`Self::post`].
    fn hmm_post(&mut self, b: &mut Bam, flag: i32, tref: &[u8], tseq: &[u8], job: &Job) -> i32 {
        let r = self.glocal(tref, tseq, b.qual(), &job.conf);
        // htslib checks for INT_MIN, which a NaN likelihood also gives.
        if matches!(r, None | Some(i32::MIN)) {
            return -4;
        }
        Self::post(
            &mut self.bq,
            &mut self.left,
            b,
            flag,
            job.xb,
            &self.state,
            &self.q,
        );
        0
    }

    /// `sam_prob_realn` up to the HMM: the BQ/ZQ tags already there, and the window of the
    /// reference the read is aligned to. Leaves the query in `self.tseq` and the window in
    /// `self.tref[..span]`.
    fn prepare(&mut self, b: &mut Bam, rf: &[u8], flag: i32) -> Prep {
        let apply = flag & BAQ_APPLY != 0;
        let redo = flag & BAQ_REDO != 0;
        let system = flag & (0xff << 3);
        let ref_len = rf.len() as i64;
        let l_qseq = b.l_qseq();
        let mut conf = Par {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        if l_qseq > 1000 || system > BAQ_ILLUMINA {
            conf.d = 1e-7;
            conf.e = 1e-1;
        }
        if b.flag() & BAM_FUNMAP != 0 || l_qseq == 0 || b.qual_at(0) == 0xff {
            return Prep::Done(-1);
        }
        let tag_ok = |v: &[u8]| -> bool {
            v[0] == b'Z' && v[1..].iter().position(|&c| c == 0).unwrap_or(v.len() - 1) == l_qseq
        };
        let mut has_bq = false;
        let mut fix_bq = false;
        if let Some(v) = b.aux_get(b"BQ") {
            has_bq = true;
            if !redo && !tag_ok(v) {
                fix_bq = true;
            }
        }
        let mut has_zq = false;
        if let Some(v) = b.aux_get(b"ZQ") {
            if !tag_ok(v) {
                return Prep::Done(-4);
            }
            has_zq = true;
        }
        if has_bq && redo {
            b.aux_del(b"BQ");
            has_bq = false;
        }
        if has_bq && has_zq {
            b.aux_del(b"ZQ");
            has_zq = false;
        }
        if !has_zq && fix_bq {
            b.aux_del(b"BQ");
            has_bq = false;
        }
        if has_bq || has_zq {
            if (apply && has_zq) || (!apply && has_bq) {
                return Prep::Done(-3);
            }
            if has_bq && apply {
                if let Some(at) = b.aux_z_offset(b"BQ") {
                    let tag: Vec<u8> = b.data[at..at + l_qseq].to_vec();
                    let qual = b.qual_mut();
                    for (q, &t) in qual.iter_mut().zip(&tag) {
                        *q = if i32::from(*q) + 64 < i32::from(t) {
                            0
                        } else {
                            (i32::from(*q) - (i32::from(t) - 64)) as u8
                        };
                    }
                    b.aux_rename(b"BQ", b"ZQ");
                }
            } else if has_zq
                && !apply
                && let Some(at) = b.aux_z_offset(b"ZQ")
            {
                let tag: Vec<u8> = b.data[at..at + l_qseq].to_vec();
                let qual = b.qual_mut();
                for (q, &t) in qual.iter_mut().zip(&tag) {
                    *q = (i32::from(*q) + (i32::from(t) - 64)) as u8;
                }
                b.aux_rename(b"ZQ", b"BQ");
            }
            return Prep::Done(0);
        }
        // the start and end of the alignment
        let pos = b.pos();
        let (mut x, mut y) = (pos, 0i64);
        let (mut yb, mut ye, mut xb, mut xe) = (-1i64, -1i64, -1i64, -1i64);
        for &c in &b.cigar {
            let (op, l) = (c & 0xf, i64::from(c >> 4));
            match op {
                BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                    if yb < 0 {
                        yb = y;
                    }
                    if xb < 0 {
                        xb = x;
                    }
                    ye = y + l;
                    xe = x + l;
                    x += l;
                    y += l;
                }
                BAM_CSOFT_CLIP | BAM_CINS => y += l,
                BAM_CDEL => x += l,
                BAM_CREF_SKIP => return Prep::Done(-1),
                _ => {}
            }
        }
        if xb == -1 {
            return Prep::Done(-1);
        }
        // xb, xe, ... are `int` in htslib.
        let (mut xb, mut xe, yb, ye) = (xb as i32, xe as i32, yb as i32, ye as i32);
        // C `int` arithmetic: a corrupt CIGAR can overflow it, which wraps (as the release
        // build always did; spelled out so overflow-checked builds agree).
        let lq = l_qseq as i32;
        let mut bw = 7;
        let diff = xe
            .wrapping_sub(xb)
            .wrapping_sub(ye.wrapping_sub(yb))
            .wrapping_abs();
        if diff > bw {
            bw = diff.wrapping_add(3);
        }
        conf.bw = bw;
        xb = xb.wrapping_sub(yb.wrapping_add(bw / 2));
        if xb < 0 {
            xb = 0;
        }
        xe = xe.wrapping_add(lq.wrapping_sub(ye).wrapping_add(bw / 2));
        if xe.wrapping_sub(xb).wrapping_sub(lq) > bw {
            xb = xb.wrapping_add(xe.wrapping_sub(xb).wrapping_sub(lq).wrapping_sub(bw) / 2);
            xe = xe.wrapping_sub(xe.wrapping_sub(xb).wrapping_sub(lq).wrapping_sub(bw) / 2);
        }
        // glocal
        self.tseq.clear();
        for &p in b.seq() {
            self.tseq.push(SEQ_NT16_INT[usize::from(p >> 4)]);
            self.tseq.push(SEQ_NT16_INT[usize::from(p & 15)]);
        }
        // bam_seqi past a short sequence field reads 0 here (see `Bam::seqi`).
        self.tseq.resize(l_qseq, SEQ_NT16_INT[0]);
        self.tref.clear();
        let mut i = xb;
        while i < xe {
            if i64::from(i) >= ref_len || rf[i as usize] == 0 {
                xe = i;
                break;
            }
            self.tref.push(ref_code()[rf[i as usize] as usize]);
            i += 1;
        }
        // `xe - xb < 0` in C `int` (wrapping). A span that only looks non-negative after
        // wrapping, longer than the reference read, makes htslib read past its buffer: -4 here.
        let span = xe.wrapping_sub(xb);
        if span < 0 || span as usize > self.tref.len() {
            return Prep::Done(-4);
        }
        Prep::Run(Job {
            conf,
            xb,
            span: span as usize,
        })
    }

    /// `sam_prob_realn` after the HMM: the BQ (or, with `BAQ_APPLY`, ZQ) tag and the new
    /// qualities from the HMM's `state` and `q`. `xb` is where the reference window starts.
    fn post(
        bq: &mut Vec<u8>,
        left: &mut Vec<u8>,
        b: &mut Bam,
        flag: i32,
        xb: i32,
        state: &[i32],
        q: &[u8],
    ) {
        let apply = flag & BAQ_APPLY != 0;
        let extend = flag & BAQ_EXTEND != 0;
        let l_qseq = b.l_qseq();
        let pos = b.pos();
        let xb64 = i64::from(xb);
        let n_cigar = b.cigar.len();
        bq.clear();
        bq.extend_from_slice(b.qual());
        let qual = b.qual();
        if !extend {
            let (mut x, mut y) = (pos, 0usize);
            for &c in &b.cigar {
                let (op, mut l) = (c & 0xf, (c >> 4) as usize);
                if l == 0 {
                    continue;
                }
                match op {
                    BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                        if l > l_qseq - y {
                            l = l_qseq - y;
                        }
                        for i in y..y + l {
                            if (state[i] & 3) != 0
                                || i64::from(state[i] >> 2) != x - xb64 + (i - y) as i64
                            {
                                bq[i] = 0;
                            } else {
                                bq[i] = bq[i].min(q[i]);
                            }
                        }
                        x += l as i64;
                        y += l;
                    }
                    BAM_CSOFT_CLIP | BAM_CINS => {
                        if l > l_qseq - y {
                            l = l_qseq - y;
                        }
                        y += l;
                    }
                    BAM_CDEL => x += l as i64,
                    _ => {}
                }
            }
            for i in 0..l_qseq {
                bq[i] = qual[i].wrapping_sub(bq[i]).wrapping_add(64);
            }
        } else {
            if left.len() < l_qseq {
                left.resize(l_qseq, 0);
            }
            let (mut x, mut y) = (pos, 0usize);
            let mut len = 0usize;
            for k in 0..n_cigar {
                let c = b.cigar[k];
                let op = c & 0xf;
                let mut l = (c >> 4) as usize;
                let is_m = matches!(op, BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF);
                if is_m {
                    if k + 1 < n_cigar {
                        let next = b.cigar[k + 1] & 0xf;
                        if matches!(next, BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF) {
                            len += l;
                            continue;
                        }
                    }
                    l += len;
                    len = 0;
                }
                if l == 0 {
                    continue;
                }
                if is_m {
                    if l > l_qseq - y {
                        l = l_qseq - y;
                    }
                    if l > 0 {
                        let base = x - xb64;
                        let bqs = &mut bq[y..y + l];
                        let left = &mut left[..l];
                        for (j, ((o, &st), &qv)) in bqs
                            .iter_mut()
                            .zip(&state[y..y + l])
                            .zip(&q[y..y + l])
                            .enumerate()
                        {
                            *o = if (st & 3) != 0 || i64::from(st >> 2) != base + j as i64 {
                                0
                            } else {
                                qv
                            };
                        }
                        // min(running max from the left, running max from the right)
                        let mut acc = 0u8;
                        for (lv, &v) in left.iter_mut().zip(bqs.iter()) {
                            acc = acc.max(v);
                            *lv = acc;
                        }
                        let mut acc = 0u8;
                        for (o, &lv) in bqs.iter_mut().zip(left.iter()).rev() {
                            acc = acc.max(*o);
                            *o = lv.min(acc);
                        }
                    }
                    x += l as i64;
                    y += l;
                } else if op == BAM_CSOFT_CLIP || op == BAM_CINS {
                    if l > l_qseq - y {
                        l = l_qseq - y;
                    }
                    y += l;
                } else if op == BAM_CDEL {
                    x += l as i64;
                }
            }
            for i in 0..l_qseq {
                // C int arithmetic stored in a uint8_t: wraps above 255.
                bq[i] = qual[i].saturating_sub(bq[i]).wrapping_add(64);
            }
        }
        let mut tag = std::mem::take(bq);
        if apply {
            let qm = b.qual_mut();
            for (qv, &t) in qm.iter_mut().zip(&tag) {
                *qv = qv.wrapping_sub(t.wrapping_sub(64));
            }
            tag.push(0);
            b.aux_append(b"ZQ", b'Z', &tag);
        } else {
            tag.push(0);
            b.aux_append(b"BQ", b'Z', &tag);
        }
        tag.clear();
        *bq = tag;
    }
}

/// `sam_cap_mapq(b, ref, ref_len, thres)`: the capped mapping quality, or -1 to skip the read.
pub fn cap_mapq(b: &Bam, rf: &[u8], thres: i32) -> i32 {
    let thres = if thres < 0 { 40 } else { thres };
    let ref_len = rf.len() as i64;
    let at = |p: i64| -> u8 {
        if p >= ref_len || p < 0 {
            0
        } else {
            rf[p as usize]
        }
    };
    // `mm`, `q`, `len`, `clip_q` and the query offset `y` are C `int`s: they wrap. A wrapped
    // (negative) `y` indexes the bytes before the qualities, as htslib does.
    let (mut mm, mut q, mut len, mut clip_q) = (0i32, 0i32, 0i32, 0i32);
    let (mut x, mut y) = (b.pos(), 0i32);
    'cig: for &c in &b.cigar {
        let (op, l) = (c & 0xf, i64::from(c >> 4));
        match op {
            BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                let mut j = 0;
                // The bases up to the reference end (or a NUL), all inside the read: one tight
                // loop over the slices. Anything else takes the base-by-base loop below.
                let n = if x < 0 || x >= ref_len || l <= 0 {
                    0
                } else {
                    let s = &rf[x as usize..][..(l.min(ref_len - x)) as usize];
                    s.iter().position(|&c| c == 0).unwrap_or(s.len())
                };
                let y0 = y as usize;
                if n > 0 && y >= 0 && y0 + n <= b.l_qseq() {
                    let (seq, qual) = (b.seq(), &b.qual()[y0..y0 + n]);
                    for (k, (&r, &qz)) in rf[x as usize..][..n].iter().zip(qual).enumerate() {
                        let z = y0 + k;
                        let c1 = (seq[z >> 1] >> ((!z & 1) << 2)) & 0xf;
                        let c2 = SEQ_NT16_TABLE[r as usize];
                        if c2 != 15 && c1 != 15 && qz >= 13 {
                            len = len.wrapping_add(1);
                            if c1 != 0 && c1 != c2 {
                                mm = mm.wrapping_add(1);
                                q = q.wrapping_add(i32::from(qz.min(33)));
                            }
                        }
                    }
                    j = n as i64;
                }
                while j < l {
                    let z = y.wrapping_add(j as i32);
                    if x + j >= ref_len || at(x + j) == 0 {
                        break;
                    }
                    let c1 = b.seqi_c(z);
                    let c2 = SEQ_NT16_TABLE[at(x + j) as usize];
                    let qz = b.qual_at_c(z);
                    // C `int` sums: they wrap.
                    if c2 != 15 && c1 != 15 && qz >= 13 {
                        len = len.wrapping_add(1);
                        if c1 != 0 && c1 != c2 && qz >= 13 {
                            mm = mm.wrapping_add(1);
                            q = q.wrapping_add(i32::from(qz.min(33)));
                        }
                    }
                    j += 1;
                }
                if j < l {
                    break 'cig;
                }
                x += l;
                y = y.wrapping_add(l as i32);
                len = len.wrapping_add(l as i32);
            }
            BAM_CDEL => {
                let mut j = 0;
                while j < l {
                    if x + j >= ref_len || at(x + j) == 0 {
                        break;
                    }
                    j += 1;
                }
                if j < l {
                    break 'cig;
                }
                x += l;
            }
            BAM_CSOFT_CLIP => {
                // `qual[y + j]` for j < l, `y + j` wrapping as a C `int`. Outside the record
                // every quality reads as 0: sum only the bytes that are there (a huge clip
                // would otherwise loop hundreds of millions of times).
                let (lo, hi) = b.qual_c_range();
                let (mut start, mut left) = (i64::from(y), l);
                while left > 0 {
                    // Up to i32::MAX, then on from i32::MIN.
                    let seg = left.min(i64::from(i32::MAX) - start + 1);
                    for z in start.max(lo)..(start + seg).min(hi) {
                        clip_q = clip_q.wrapping_add(i32::from(b.qual_at_c(z as i32)));
                    }
                    left -= seg;
                    start = i64::from(i32::MIN);
                }
                y = y.wrapping_add(l as i32);
            }
            BAM_CHARD_CLIP => clip_q = clip_q.wrapping_add((l as i32).wrapping_mul(13)),
            BAM_CINS => y = y.wrapping_add(l as i32),
            BAM_CREF_SKIP => x += l,
            _ => {}
        }
    }
    let mut t = 1.0f64;
    for i in 0..mm {
        t *= f64::from(len) / f64::from(i + 1);
    }
    t = f64::from(q) - 4.343 * t.ln() + f64::from(clip_q) / 5.0;
    if t > f64::from(thres) {
        return -1;
    }
    if t < 0.0 {
        t = 0.0;
    }
    t = ((f64::from(thres) - t) / f64::from(thres)).sqrt() * f64::from(thres);
    c_int(t + 0.499)
}

/// The HMM of [`Baq::glocal`] for several reads at once, one read per SIMD lane.
///
/// Reads run together only when their matrices have exactly the same shape (query and
/// reference lengths, band and parameters), so every lane has the same band in every row and
/// nothing is padded. A lane's arithmetic is the scalar code's, in its order: plain IEEE
/// multiplies, adds and divides (never fused), and selects on `>` and `==` (false on NaN, as
/// in the scalar code) where that has branches or table lookups. The logarithms stay scalar.
#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
mod wide {
    #[cfg(target_arch = "aarch64")]
    use std::arch::aarch64::*;
    #[cfg(target_arch = "x86_64")]
    use std::arch::x86_64::*;

    use super::*;

    /// Reads kept waiting for others of their shape (within a batch their order is free).
    const WINDOW: usize = 512;
    /// The most cells of one read's matrix the kernels take: at eight lanes, 1 MiB of forward
    /// matrix. Reads of up to about 320 bases fit; longer ones rarely share a shape.
    const MAX_CELLS: usize = 1 << 14;

    /// What makes two HMMs the same shape: all that [`Geom::new`] reads.
    #[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
    struct Shape {
        lq: usize,
        l_ref: usize,
        bw: i32,
        d: u32,
        e: u32,
    }

    impl Shape {
        fn of(job: &Job, lq: usize) -> Shape {
            Shape {
                lq,
                l_ref: job.span,
                bw: job.conf.bw,
                d: job.conf.d.to_bits(),
                e: job.conf.e.to_bits(),
            }
        }

        /// The band and constants, when the kernels take the shape: both sequences there, a
        /// band of at least one, and a matrix of at most `MAX_CELLS` cells.
        fn geom(&self) -> Option<Geom> {
            if self.lq == 0 || self.l_ref == 0 || self.lq > MAX_CELLS || self.l_ref > MAX_CELLS {
                return None;
            }
            let par = Par {
                d: f32::from_bits(self.d),
                e: f32::from_bits(self.e),
                bw: self.bw,
            };
            let g = Geom::new(self.l_ref as i32, self.lq as i32, &par)?;
            (g.bw >= 1 && (self.lq + 1) * g.i_dim <= MAX_CELLS).then_some(g)
        }
    }

    /// A read waiting for its HMM.
    struct Pend<'a> {
        b: &'a mut Bam,
        job: Job,
        shape: Shape,
        /// Its place in `Baq::codes`.
        code_at: usize,
        /// Its reference window, then its query, in the arena.
        data_at: usize,
    }

    impl Pend<'_> {
        /// The reference window and the query.
        fn seqs<'r>(&self, arena: &'r [u8]) -> (&'r [u8], &'r [u8]) {
            let (l_ref, lq) = (self.shape.l_ref, self.shape.lq);
            arena[self.data_at..][..l_ref + lq].split_at(l_ref)
        }
    }

    /// The kernel for the next reads of a shape, `n` of them left, when the widest kernel of
    /// the CPU has `lanes` lanes. 0: the scalar code.
    fn pick(lanes: usize, n: usize) -> usize {
        if n >= lanes {
            return lanes;
        }
        // A CPU with the 8-lane kernel has the 4-lane one too.
        let w = if lanes == 8 && n <= 4 { 4 } else { lanes };
        // A kernel costs the same full or not (spare lanes repeat a read): worth it when more
        // than half full.
        if 2 * n > w { w } else { 0 }
    }

    impl Baq {
        /// [`Baq::realn_batch`] with kernels of up to `lanes` lanes.
        pub(super) fn realn_wide<'a>(
            &mut self,
            recs: impl Iterator<Item = (&'a mut Bam, &'a [u8])>,
            flag: i32,
            lanes: usize,
        ) {
            self.codes.clear();
            let mut arena = std::mem::take(&mut self.wide.arena);
            arena.clear();
            let mut pend: Vec<Pend<'a>> = Vec::new();
            for (b, rf) in recs {
                let job = match self.prepare(b, rf, flag) {
                    Prep::Done(code) => {
                        self.codes.push(code);
                        continue;
                    }
                    Prep::Run(job) => job,
                };
                let shape = Shape::of(&job, self.tseq.len());
                if shape.geom().is_none() {
                    let code = self.run_scalar(b, flag, &job);
                    self.codes.push(code);
                    continue;
                }
                pend.push(Pend {
                    b,
                    job,
                    shape,
                    code_at: self.codes.len(),
                    data_at: arena.len(),
                });
                self.codes.push(0);
                arena.extend_from_slice(&self.tref[..job.span]);
                arena.extend_from_slice(&self.tseq);
                if pend.len() == WINDOW {
                    self.flush(&mut pend, &arena, flag, lanes);
                    pend.clear();
                    arena.clear();
                }
            }
            self.flush(&mut pend, &arena, flag, lanes);
            arena.clear();
            self.wide.arena = arena;
        }

        /// Run the waiting reads: those of one shape together, a kernel's worth at a time.
        fn flush(&mut self, pend: &mut [Pend<'_>], arena: &[u8], flag: i32, lanes: usize) {
            pend.sort_unstable_by_key(|p| p.shape);
            for group in pend.chunk_by_mut(|a, b| a.shape == b.shape) {
                let g = group[0]
                    .shape
                    .geom()
                    .expect("checked when the read was queued");
                let mut at = 0;
                while at < group.len() {
                    let left = group.len() - at;
                    let width = pick(lanes, left);
                    if width == 0 {
                        for p in &mut group[at..] {
                            let (tref, tseq) = p.seqs(arena);
                            let code = self.hmm_post(p.b, flag, tref, tseq, &p.job);
                            self.codes[p.code_at] = code;
                        }
                        break;
                    }
                    let n = width.min(left);
                    self.run_lanes(&mut group[at..at + n], arena, flag, &g, width);
                    at += n;
                }
            }
        }

        /// One kernel run of `width` lanes for the reads of `group` (one shape, at most
        /// `width` of them), then what follows the HMM for each.
        fn run_lanes(
            &mut self,
            group: &mut [Pend<'_>],
            arena: &[u8],
            flag: i32,
            g: &Geom,
            width: usize,
        ) {
            let shape = group[0].shape;
            if !self.wide.begin(g, shape.l_ref, shape.lq, width) {
                for p in group.iter_mut() {
                    let (tref, tseq) = p.seqs(arena);
                    let code = self.hmm_post(p.b, flag, tref, tseq, &p.job);
                    self.codes[p.code_at] = code;
                }
                return;
            }
            for lane in 0..width {
                // The spare lanes of a kernel that is not full repeat the last read.
                let p = &group[lane.min(group.len() - 1)];
                let (tref, tseq) = p.seqs(arena);
                self.wide.load(lane, tref, tseq, p.b.qual());
            }
            self.wide.run(g);
            for (lane, p) in group.iter_mut().enumerate() {
                let pr = self.wide.finish(lane, &mut self.state, &mut self.q);
                // htslib checks for INT_MIN, which a NaN likelihood also gives.
                let code = if pr == i32::MIN {
                    -4
                } else {
                    Self::post(
                        &mut self.bq,
                        &mut self.left,
                        p.b,
                        flag,
                        p.job.xb,
                        &self.state,
                        &self.q,
                    );
                    0
                };
                self.codes[p.code_at] = code;
            }
        }
    }

    /// The kernels' buffers, kept between runs. A cell of a matrix is `lanes` values, one per
    /// lane, next to each other: one vector load.
    #[derive(Default)]
    pub(super) struct Work {
        /// The reference windows and queries of the reads that wait.
        arena: Vec<u8>,
        lanes: usize,
        l_ref: usize,
        lq: usize,
        /// The forward matrix: rows `0..=lq` (row 0 is not used).
        f: Vec<f64>,
        /// Two rows of the backward matrix: row `i` is row `i & 1` here.
        b: Vec<f64>,
        /// The scaling factors of rows `0..=lq + 1`.
        s: Vec<f64>,
        /// The codes of the reference bases.
        rf: Vec<f64>,
        /// For each query base its code, then (`lq` cells on) its emission on a match, then
        /// on a mismatch. An ambiguous base has 1 for both.
        qv: Vec<f64>,
        /// For each query base its largest posterior, then (`lq` cells on) the sum of its
        /// row, then the state of the largest.
        out: Vec<f64>,
    }

    impl Work {
        /// Size the buffers for `lanes` reads of `l_ref` reference and `lq` query bases.
        /// Returns `false` if allocation fails (callers fall back to scalar BAQ).
        pub(super) fn begin(&mut self, g: &Geom, l_ref: usize, lq: usize, lanes: usize) -> bool {
            fn grow(v: &mut Vec<f64>, n: usize) -> bool {
                if v.len() < n {
                    if v.try_reserve(n - v.len()).is_err() {
                        return false;
                    }
                    v.resize(n, 0.0);
                }
                true
            }
            let Some(row) = g.i_dim.checked_mul(lanes) else {
                return false;
            };
            let Some(f_len) = lq.checked_add(1).and_then(|x| x.checked_mul(row)) else {
                return false;
            };
            let Some(b_len) = row.checked_mul(2) else {
                return false;
            };
            let Some(s_len) = lq.checked_add(2).and_then(|x| x.checked_mul(lanes)) else {
                return false;
            };
            let Some(rf_len) = l_ref.checked_mul(lanes) else {
                return false;
            };
            let Some(q_len) = lq.checked_mul(3).and_then(|x| x.checked_mul(lanes)) else {
                return false;
            };
            if !(grow(&mut self.f, f_len)
                && grow(&mut self.b, b_len)
                && grow(&mut self.s, s_len)
                && grow(&mut self.rf, rf_len)
                && grow(&mut self.qv, q_len)
                && grow(&mut self.out, q_len))
            {
                return false;
            }
            (self.lanes, self.l_ref, self.lq) = (lanes, l_ref, lq);
            // s[0]
            self.s[..lanes].fill(1.0);
            true
        }

        /// Put a read in lane `lane`: its reference window, query and qualities.
        pub(super) fn load(&mut self, lane: usize, tref: &[u8], tseq: &[u8], qual: &[u8]) {
            let (l, lq) = (self.lanes, self.lq);
            assert!(lane < l && tref.len() == self.l_ref && tseq.len() == lq && qual.len() >= lq);
            let q2p = qual2prob();
            for (k, &r) in tref.iter().enumerate() {
                self.rf[k * l + lane] = f64::from(r);
            }
            for (i, (&c, &ql)) in tseq.iter().zip(qual).enumerate() {
                let p = f64::from(q2p[ql as usize]);
                let (hit, miss) = if c > 3 { (1.0, 1.0) } else { (1.0 - p, p * EM) };
                self.qv[i * l + lane] = f64::from(c);
                self.qv[(lq + i) * l + lane] = hit;
                self.qv[(2 * lq + i) * l + lane] = miss;
            }
        }

        /// The HMM of the lanes.
        pub(super) fn run(&mut self, g: &Geom) {
            dispatch(g, self);
        }

        /// What [`Baq::glocal`] gives for the read of lane `lane`: `state`, `q` and the
        /// likelihood.
        pub(super) fn finish(&self, lane: usize, state: &mut Vec<i32>, q: &mut Vec<u8>) -> i32 {
            let (l, lq) = (self.lanes, self.lq);
            state.clear();
            q.clear();
            for i in 0..lq {
                let at = i * l + lane;
                state.push(self.out[2 * lq * l + at] as i32);
                q.push(posterior_qual(self.out[at], self.out[lq * l + at]));
            }
            likelihood(
                (0..lq + 2).map(|i| self.s[i * l + lane]),
                self.l_ref as i32,
                lq as i32,
            )
        }
    }

    /// The lanes of the widest kernel this CPU runs (0: none).
    #[cfg(target_arch = "x86_64")]
    pub(super) fn max_lanes() -> usize {
        if !std::arch::is_x86_feature_detected!("avx2") {
            0
        } else if std::arch::is_x86_feature_detected!("avx512f") {
            8
        } else {
            4
        }
    }

    /// The lanes of the widest kernel this CPU runs.
    #[cfg(target_arch = "aarch64")]
    pub(super) fn max_lanes() -> usize {
        2
    }

    #[cfg(target_arch = "x86_64")]
    fn dispatch(g: &Geom, w: &mut Work) {
        let lanes = w.lanes;
        match lanes {
            // SAFETY: the CPU has AVX-512F.
            8 if std::arch::is_x86_feature_detected!("avx512f") => unsafe { hmm_avx512(g, w) },
            // SAFETY: the CPU has AVX2.
            4 if std::arch::is_x86_feature_detected!("avx2") => unsafe { hmm_avx2(g, w) },
            n => unreachable!("no BAQ kernel of {n} lanes on this CPU"),
        }
    }

    #[cfg(target_arch = "aarch64")]
    fn dispatch(g: &Geom, w: &mut Work) {
        assert_eq!(w.lanes, 2);
        // SAFETY: every aarch64 target of Rust has NEON.
        unsafe { hmm_neon(g, w) }
    }

    /// # Safety
    /// The CPU must have AVX-512F.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx512f")]
    unsafe fn hmm_avx512(g: &Geom, w: &mut Work) {
        // SAFETY: the caller's contract is that of `hmm` for `__m512d`.
        unsafe { hmm::<__m512d>(g, w) }
    }

    /// # Safety
    /// The CPU must have AVX2.
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn hmm_avx2(g: &Geom, w: &mut Work) {
        // SAFETY: the caller's contract is that of `hmm` for `__m256d`.
        unsafe { hmm::<__m256d>(g, w) }
    }

    /// # Safety
    /// The CPU must have NEON.
    #[cfg(target_arch = "aarch64")]
    #[target_feature(enable = "neon")]
    unsafe fn hmm_neon(g: &Geom, w: &mut Work) {
        // SAFETY: the caller's contract is that of `hmm` for `float64x2_t`.
        unsafe { hmm::<float64x2_t>(g, w) }
    }

    /// `N` `f64`s, one per read. Each operation is the IEEE one of the scalar code in every
    /// lane.
    ///
    /// # Safety
    /// The CPU must have the instructions of the type that implements this, and the calls
    /// must be compiled into a function with that target feature (the methods are always
    /// inlined). `load` reads and `store` writes `N` values at `p`.
    trait Lanes: Copy {
        const N: usize;
        unsafe fn splat(x: f64) -> Self;
        unsafe fn load(p: *const f64) -> Self;
        unsafe fn store(self, p: *mut f64);
        unsafe fn vadd(self, o: Self) -> Self;
        unsafe fn vmul(self, o: Self) -> Self;
        unsafe fn vdiv(self, o: Self) -> Self;
        /// `if a > b { t } else { f }` in each lane (`f` when either is NaN).
        unsafe fn if_gt(a: Self, b: Self, t: Self, f: Self) -> Self;
        /// `if a == b { t } else { f }` in each lane (`f` when either is NaN).
        unsafe fn if_eq(a: Self, b: Self, t: Self, f: Self) -> Self;
    }

    #[cfg(target_arch = "x86_64")]
    impl Lanes for __m512d {
        const N: usize = 8;
        #[inline(always)]
        unsafe fn splat(x: f64) -> Self {
            // SAFETY: the CPU has AVX-512F (the trait's contract).
            unsafe { _mm512_set1_pd(x) }
        }
        #[inline(always)]
        unsafe fn load(p: *const f64) -> Self {
            // SAFETY: the CPU has AVX-512F and `p` has 8 values (the trait's contract).
            unsafe { _mm512_loadu_pd(p) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f64) {
            // SAFETY: the CPU has AVX-512F and `p` has room for 8 values.
            unsafe { _mm512_storeu_pd(p, self) }
        }
        #[inline(always)]
        unsafe fn vadd(self, o: Self) -> Self {
            // SAFETY: the CPU has AVX-512F.
            unsafe { _mm512_add_pd(self, o) }
        }
        #[inline(always)]
        unsafe fn vmul(self, o: Self) -> Self {
            // SAFETY: the CPU has AVX-512F.
            unsafe { _mm512_mul_pd(self, o) }
        }
        #[inline(always)]
        unsafe fn vdiv(self, o: Self) -> Self {
            // SAFETY: the CPU has AVX-512F.
            unsafe { _mm512_div_pd(self, o) }
        }
        #[inline(always)]
        unsafe fn if_gt(a: Self, b: Self, t: Self, f: Self) -> Self {
            // SAFETY: the CPU has AVX-512F.
            unsafe { _mm512_mask_blend_pd(_mm512_cmp_pd_mask::<_CMP_GT_OQ>(a, b), f, t) }
        }
        #[inline(always)]
        unsafe fn if_eq(a: Self, b: Self, t: Self, f: Self) -> Self {
            // SAFETY: the CPU has AVX-512F.
            unsafe { _mm512_mask_blend_pd(_mm512_cmp_pd_mask::<_CMP_EQ_OQ>(a, b), f, t) }
        }
    }

    #[cfg(target_arch = "x86_64")]
    impl Lanes for __m256d {
        const N: usize = 4;
        #[inline(always)]
        unsafe fn splat(x: f64) -> Self {
            // SAFETY: the CPU has AVX (the trait's contract).
            unsafe { _mm256_set1_pd(x) }
        }
        #[inline(always)]
        unsafe fn load(p: *const f64) -> Self {
            // SAFETY: the CPU has AVX and `p` has 4 values (the trait's contract).
            unsafe { _mm256_loadu_pd(p) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f64) {
            // SAFETY: the CPU has AVX and `p` has room for 4 values.
            unsafe { _mm256_storeu_pd(p, self) }
        }
        #[inline(always)]
        unsafe fn vadd(self, o: Self) -> Self {
            // SAFETY: the CPU has AVX.
            unsafe { _mm256_add_pd(self, o) }
        }
        #[inline(always)]
        unsafe fn vmul(self, o: Self) -> Self {
            // SAFETY: the CPU has AVX.
            unsafe { _mm256_mul_pd(self, o) }
        }
        #[inline(always)]
        unsafe fn vdiv(self, o: Self) -> Self {
            // SAFETY: the CPU has AVX.
            unsafe { _mm256_div_pd(self, o) }
        }
        #[inline(always)]
        unsafe fn if_gt(a: Self, b: Self, t: Self, f: Self) -> Self {
            // SAFETY: the CPU has AVX.
            unsafe { _mm256_blendv_pd(f, t, _mm256_cmp_pd::<_CMP_GT_OQ>(a, b)) }
        }
        #[inline(always)]
        unsafe fn if_eq(a: Self, b: Self, t: Self, f: Self) -> Self {
            // SAFETY: the CPU has AVX.
            unsafe { _mm256_blendv_pd(f, t, _mm256_cmp_pd::<_CMP_EQ_OQ>(a, b)) }
        }
    }

    #[cfg(target_arch = "aarch64")]
    impl Lanes for float64x2_t {
        const N: usize = 2;
        #[inline(always)]
        unsafe fn splat(x: f64) -> Self {
            // SAFETY: the CPU has NEON (the trait's contract).
            unsafe { vdupq_n_f64(x) }
        }
        #[inline(always)]
        unsafe fn load(p: *const f64) -> Self {
            // SAFETY: the CPU has NEON and `p` has 2 values (the trait's contract).
            unsafe { vld1q_f64(p) }
        }
        #[inline(always)]
        unsafe fn store(self, p: *mut f64) {
            // SAFETY: the CPU has NEON and `p` has room for 2 values.
            unsafe { vst1q_f64(p, self) }
        }
        #[inline(always)]
        unsafe fn vadd(self, o: Self) -> Self {
            // SAFETY: the CPU has NEON.
            unsafe { vaddq_f64(self, o) }
        }
        #[inline(always)]
        unsafe fn vmul(self, o: Self) -> Self {
            // SAFETY: the CPU has NEON.
            unsafe { vmulq_f64(self, o) }
        }
        #[inline(always)]
        unsafe fn vdiv(self, o: Self) -> Self {
            // SAFETY: the CPU has NEON.
            unsafe { vdivq_f64(self, o) }
        }
        #[inline(always)]
        unsafe fn if_gt(a: Self, b: Self, t: Self, f: Self) -> Self {
            // SAFETY: the CPU has NEON.
            unsafe { vbslq_f64(vcgtq_f64(a, b), t, f) }
        }
        #[inline(always)]
        unsafe fn if_eq(a: Self, b: Self, t: Self, f: Self) -> Self {
            // SAFETY: the CPU has NEON.
            unsafe { vbslq_f64(vceqq_f64(a, b), t, f) }
        }
    }

    /// The emissions of the query bases `q` (their match and mismatch values `hit` and
    /// `miss`) against the reference bases `r`: the scalar code's `ev[cond]`.
    ///
    /// # Safety
    /// That of [`Lanes`].
    #[inline(always)]
    unsafe fn emit<V: Lanes>(r: V, q: V, hit: V, miss: V) -> V {
        // SAFETY: the caller's contract.
        unsafe { V::if_gt(r, V::splat(3.0), V::splat(1.0), V::if_eq(r, q, hit, miss)) }
    }

    /// The posteriors of row `i` from its forward and (just computed) backward cells: the
    /// scalar code's MAP loop, `k` ascending as there, so the sums and the ties come out the
    /// same.
    ///
    /// # Safety
    /// That of [`Lanes`], and the buffers of `w` sized by [`Work::begin`] for `g` and
    /// `V::N` lanes.
    #[inline(always)]
    unsafe fn map_row<V: Lanes>(g: &Geom, w: &mut Work, i: i32) {
        let l = V::N;
        let (bw, i_dim, lq, iu) = (g.bw, g.i_dim, w.lq, i as usize);
        let rs = i_dim * l;
        let beg = 1.max(i - bw);
        let end = (w.l_ref as i32).min(i.saturating_add(bw));
        assert!((1..=lq).contains(&iu) && (beg > end || set_u(bw, i, end) + 1 < i_dim));
        // SAFETY: `u` is a cell of row `i`, largest at `k = end`, checked above to be in the
        // row with the cell after it; row `i` is in `f`, row `i & 1` in `b`, and `s` and
        // `out` have their cells for `i` (the sizes `hmm` checked).
        unsafe {
            let fi = w.f.as_ptr().add(iu * rs);
            let bi = w.b.as_ptr().add((iu & 1) * rs);
            let mm = V::splat(1.0).vdiv(V::load(w.s.as_ptr().add(iu * l)));
            let mut sum = V::splat(0.0);
            let mut max = V::splat(0.0);
            let mut max_k = V::splat(-1.0);
            if beg <= end {
                let mut u = set_u(bw, i, beg) * l;
                for k in beg..=end {
                    let z1 = mm.vmul(V::load(fi.add(u))).vmul(V::load(bi.add(u)));
                    let z2 = mm.vmul(V::load(fi.add(u + l))).vmul(V::load(bi.add(u + l)));
                    // The state `((k - 1) << 2) | which`, exact in an `f64`.
                    let st = f64::from((k - 1) << 2);
                    let zm = V::if_gt(z2, z1, z2, z1);
                    let zk = V::if_gt(z2, z1, V::splat(st + 1.0), V::splat(st));
                    max_k = V::if_gt(zm, max, zk, max_k);
                    max = V::if_gt(zm, max, zm, max);
                    sum = sum.vadd(z1.vadd(z2));
                    u += 3 * l;
                }
            }
            let o = w.out.as_mut_ptr().add((iu - 1) * l);
            max.store(o);
            sum.store(o.add(lq * l));
            max_k.store(o.add(2 * lq * l));
        }
    }

    /// `probaln_glocal` for the `V::N` reads loaded in `w`: [`Baq::glocal`] with a vector
    /// for each of its values, up to the posteriors (left in `w.out` for [`Work::finish`]).
    /// Only two rows of the backward matrix are kept: each row's posteriors are taken as soon
    /// as it is done.
    ///
    /// # Safety
    /// That of [`Lanes`].
    #[inline(always)]
    unsafe fn hmm<V: Lanes>(g: &Geom, w: &mut Work) {
        let l = V::N;
        let (bw, i_dim, m) = (g.bw, g.i_dim, &g.m);
        let (lr, lq) = (w.l_ref, w.lq);
        let (l_ref, l_query) = (lr as i32, lq as i32);
        // The values of one row.
        let rs = i_dim * l;
        assert!(w.lanes == l && lr >= 1 && lq >= 1 && bw >= 1);
        assert!(w.f.len() >= (lq + 1) * rs && w.b.len() >= 2 * rs && w.s.len() >= (lq + 2) * l);
        assert!(w.rf.len() >= lr * l && w.qv.len() >= 3 * lq * l && w.out.len() >= 3 * lq * l);
        // SAFETY: the CPU runs `V` (the caller's contract). Every pointer below is into a
        // buffer whose size is checked above: `s`, `rf`, `qv` and `out` are indexed by a row
        // `0..=lq + 1`, a reference base `0..lr` or a query base `0..lq`; the cells of the
        // rows of `f` and `b` are the scalar code's, checked row by row as it does. A
        // pointer into `f` or `b` is taken after the last use of the buffer as a slice.
        unsafe {
            let (zero, one) = (V::splat(0.0), V::splat(1.0));
            let ei = V::splat(EI);
            let (m0, m1, m2) = (V::splat(m[0]), V::splat(m[1]), V::splat(m[2]));
            let (m3, m4) = (V::splat(m[3]), V::splat(m[4]));
            let (m6, m8) = (V::splat(m[6]), V::splat(m[8]));
            let sm = V::splat(g.sm);
            let rf = w.rf.as_ptr();
            // The query bases' codes, and their emissions on a match and on a mismatch.
            let qc = w.qv.as_ptr();
            let (qh, qm) = (qc.add(lq * l), qc.add(2 * lq * l));
            let s = w.s.as_mut_ptr();

            // forward
            {
                let end = l_ref.min(bw.saturating_add(1));
                zero_edges(&mut w.f[rs..2 * rs], l, bw, 1, end, lq == 1);
                assert!(set_u(bw, 1, end) + 3 <= i_dim);
                let fi = w.f.as_mut_ptr().add(rs);
                let (q, hit, miss) = (V::load(qc), V::load(qh), V::load(qm));
                let b_m = V::splat(g.b_m);
                let x1 = V::splat(EI * g.b_i);
                let mut sum = zero;
                for k in 1..=end {
                    let r = V::load(rf.add((k - 1) as usize * l));
                    let x0 = emit(r, q, hit, miss).vmul(b_m);
                    let u = set_u(bw, 1, k) * l;
                    x0.store(fi.add(u));
                    x1.store(fi.add(u + l));
                    zero.store(fi.add(u + 2 * l));
                    sum = sum.vadd(x0.vadd(x1));
                }
                sum.store(s.add(l));
            }
            for i in 2..=l_query {
                let iu = i as usize;
                let beg = 1.max(i - bw);
                let end = l_ref.min(i.saturating_add(bw));
                zero_edges(
                    &mut w.f[iu * rs..(iu + 1) * rs],
                    l,
                    bw,
                    i,
                    end,
                    i == l_query,
                );
                let mut sum = zero;
                if beg <= end {
                    assert!(set_u(bw, i, end) + 2 < i_dim && set_u(bw, i - 1, end - 1) + 4 < i_dim);
                    let fp = w.f.as_mut_ptr();
                    let fi1 = fp.add((iu - 1) * rs).cast_const();
                    let fi = fp.add(iu * rs);
                    let q = V::load(qc.add((iu - 1) * l));
                    let hit = V::load(qh.add((iu - 1) * l));
                    let miss = V::load(qm.add((iu - 1) * l));
                    let mm = one.vdiv(V::load(s.add((iu - 1) * l)));
                    let xm0 = mm.vmul(m0);
                    let xm1 = mm.vmul(m3);
                    let xm2 = mm.vmul(m6);
                    let xm3 = ei.vmul(mm).vmul(m1);
                    let xm4 = ei.vmul(mm).vmul(m4);
                    let mut xi = set_u(bw, i, beg) * l;
                    let mut yi = set_u(bw, i - 1, beg - 1) * l;
                    // htslib reads these two cells of the (zeroed) row before writing them.
                    let mut l_x0 = m2.vmul(zero);
                    let mut l_x2 = m8.vmul(zero);
                    for k in beg..=end {
                        let r = V::load(rf.add((k - 1) as usize * l));
                        let z0 = xm0.vmul(V::load(fi1.add(yi)));
                        let z1 = xm1.vmul(V::load(fi1.add(yi + l)));
                        let z2 = xm2.vmul(V::load(fi1.add(yi + 2 * l)));
                        let z3 = xm3.vmul(V::load(fi1.add(yi + 3 * l)));
                        let z4 = xm4.vmul(V::load(fi1.add(yi + 4 * l)));
                        let x0 = emit(r, q, hit, miss).vmul(z0.vadd(z1).vadd(z2));
                        let x1 = z3.vadd(z4);
                        let x2 = l_x0.vadd(l_x2);
                        x0.store(fi.add(xi));
                        x1.store(fi.add(xi + l));
                        x2.store(fi.add(xi + 2 * l));
                        sum = sum.vadd(x0.vadd(x1).vadd(x2));
                        l_x0 = m2.vmul(x0);
                        l_x2 = m8.vmul(x2);
                        xi += 3 * l;
                        yi += 3 * l;
                    }
                }
                sum.store(s.add(iu * l));
            }
            {
                let mm = one.vdiv(V::load(s.add(lq * l)));
                let row = w.f.as_ptr().add(lq * rs);
                let mut sum = zero;
                for k in 1..=l_ref {
                    // A multiple of 3 below `i_dim`, itself one: the next cell is in the row.
                    let u = set_u(bw, l_query, k);
                    if u < 3 || u >= i_dim {
                        continue;
                    }
                    let a = mm.vmul(V::load(row.add(u * l))).vmul(sm);
                    let c = mm.vmul(V::load(row.add((u + 1) * l))).vmul(sm);
                    sum = sum.vadd(a.vadd(c));
                }
                sum.store(s.add((lq + 1) * l));
            }

            // backward, and after each row its posteriors (MAP)
            {
                let cur = (lq & 1) * rs;
                w.b[cur..cur + 3 * l].fill(0.0);
                let row = w.b.as_mut_ptr().add(cur);
                let v = sm
                    .vdiv(V::load(s.add(lq * l)))
                    .vdiv(V::load(s.add((lq + 1) * l)));
                for k in 1..=l_ref {
                    let u = set_u(bw, l_query, k);
                    if u < 3 || u >= i_dim {
                        continue;
                    }
                    v.store(row.add(u * l));
                    v.store(row.add((u + 1) * l));
                }
            }
            map_row::<V>(g, w, l_query);
            let e1 = V::splat(EI * m[1]);
            let e4 = V::splat(EI * m[4]);
            for i in (1..l_query).rev() {
                let iu = i as usize;
                let beg = 1.max(i - bw);
                let end = l_ref.min(i.saturating_add(bw));
                let (cur, next) = ((iu & 1) * rs, ((iu + 1) & 1) * rs);
                if beg > end {
                    // An empty row is all zeros in htslib (cannot happen: the band is at
                    // least the difference of the lengths).
                    w.b[cur..cur + rs].fill(0.0);
                } else {
                    w.b[cur..cur + 3 * l].fill(0.0);
                    // Row i + 1 is read up to cell `set_u(end) + 1`, and `set_u(end + 1)`
                    // unless the band ends at the reference end.
                    let top = set_u(bw, i + 1, end) + if end < l_ref { 3 } else { 1 };
                    assert!(set_u(bw, i, end) + 2 < i_dim && top < i_dim);
                    let bp = w.b.as_mut_ptr();
                    let (bi, bi1) = (bp.add(cur), bp.add(next).cast_const());
                    let q = V::load(qc.add(iu * l));
                    let hit = V::load(qh.add(iu * l));
                    let miss = V::load(qm.add(iu * l));
                    let n = one.vdiv(V::load(s.add(iu * l)));
                    let mut xi = set_u(bw, i, end) * l;
                    let mut yi = set_u(bw, i + 1, end) * l;
                    let mut xi_5 = zero;
                    let mut k = end;
                    loop {
                        // ee = 0 past the reference end.
                        let ee = if k >= l_ref {
                            zero
                        } else {
                            let r = V::load(rf.add(k as usize * l));
                            emit(r, q, hit, miss).vmul(V::load(bi1.add(yi + 3 * l)))
                        };
                        let b1 = V::load(bi1.add(yi + l));
                        let v1 = ee.vmul(m3).vadd(e4.vmul(b1));
                        let v0 = ee.vmul(m0).vadd(e1.vmul(b1)).vadd(m2.vmul(xi_5));
                        let mut v2 = ee.vmul(m6).vadd(m8.vmul(xi_5));
                        // htslib's `* y`: 0 in row 1, and 1 (exact, so skipped) in the others.
                        if i == 1 {
                            v2 = v2.vmul(zero);
                        }
                        xi_5 = v2;
                        v1.vmul(n).store(bi.add(xi + l));
                        v0.vmul(n).store(bi.add(xi));
                        v2.vmul(n).store(bi.add(xi + 2 * l));
                        if k == beg {
                            break;
                        }
                        k -= 1;
                        xi -= 3 * l;
                        yi -= 3 * l;
                    }
                }
                map_row::<V>(g, w, i);
            }
        }
    }
}

/// Fuzzing entry point verifying SIMD `Baq::realn_batch` matches scalar `Baq::realn`
/// bit-for-bit on arbitrary reads and references (not a stable public API).
pub fn fuzz_simd_parity(data: &[u8]) {
    if data.len() < 32 {
        return;
    }
    const BASES: [u8; 5] = *b"ACGTN";
    let mode = data[0];
    let flag = match mode & 3 {
        0 => BAQ_APPLY,
        1 => BAQ_APPLY | BAQ_EXTEND,
        2 => BAQ_APPLY | BAQ_REDO,
        _ => 0,
    };
    let read_len = 8 + usize::from(data[1] % 96);
    let n_reads = 1 + usize::from(data[2] % 10);
    let ref_len = read_len + 80;
    let mut rf = Vec::with_capacity(ref_len);
    for i in 0..ref_len {
        rf.push(BASES[usize::from(data[3 + (i % (data.len() - 3))]) % 5]);
    }
    let mut recs = Vec::with_capacity(n_reads);
    for r in 0..n_reads {
        let base_off = 3 + ((r * 17) % (data.len() - 3));
        let pos = usize::from(data[base_off] % 32) as i32;
        let len = if mode & 4 == 0 {
            read_len
        } else {
            (read_len + (r % 5)).min(ref_len - pos as usize - 8)
        };
        // Mix pure M, insertion (M-I-M), and deletion (M-D-M) CIGARs across reads.
        let mut cigar = Vec::with_capacity(3);
        let indel_kind = data[(base_off + 1) % data.len()] & 7;
        if indel_kind == 1 && len >= 8 {
            let a = (len / 3) as u32;
            let ins = 1 + u32::from(data[(base_off + 2) % data.len()] % 3);
            let b = (len as u32) - a - ins;
            cigar.push(a << 4); // M
            cigar.push((ins << 4) | 1); // I
            cigar.push(b << 4); // M
        } else if indel_kind == 2 && len >= 8 {
            let a = (len / 2) as u32;
            let del = 1 + u32::from(data[(base_off + 2) % data.len()] % 3);
            let b = (len as u32) - a;
            cigar.push(a << 4); // M
            cigar.push((del << 4) | 2); // D
            cigar.push(b << 4); // M
        } else {
            cigar.push((len as u32) << 4); // M
        }
        let mut d = Vec::with_capacity(32 + 2 + cigar.len() * 4 + len.div_ceil(2) + len + len + 8);
        d.extend_from_slice(&0i32.to_le_bytes()); // tid
        d.extend_from_slice(&pos.to_le_bytes());
        d.extend_from_slice(&[2, 60, 0, 0]);
        d.extend_from_slice(&(cigar.len() as u16).to_le_bytes()); // n_cigar
        d.extend_from_slice(&0u16.to_le_bytes()); // flag
        d.extend_from_slice(&(len as u32).to_le_bytes());
        d.extend_from_slice(&(-1i32).to_le_bytes());
        d.extend_from_slice(&(-1i32).to_le_bytes());
        d.extend_from_slice(&0i32.to_le_bytes());
        d.extend_from_slice(b"r\0");
        for op in cigar {
            d.extend_from_slice(&op.to_le_bytes());
        }
        let mut seq = Vec::with_capacity(len);
        for i in 0..len {
            let b = data[(base_off + i) % data.len()];
            seq.push(if b & 7 == 0 {
                BASES[usize::from(b >> 3) % 5]
            } else {
                rf[(pos as usize + i).min(rf.len() - 1)]
            });
        }
        for pair in seq.chunks(2) {
            let hi = SEQ_NT16_TABLE[usize::from(pair[0])];
            let lo = pair.get(1).map_or(0, |&c| SEQ_NT16_TABLE[usize::from(c)]);
            d.push((hi << 4) | lo);
        }
        let miss_qual = data[(base_off + 3) % data.len()] == 0xff;
        for i in 0..len {
            let q = if miss_qual {
                0xff
            } else {
                data[(base_off + i + 7) % data.len()] % 94
            };
            d.push(q);
        }
        // Occasionally attach pre-existing BQ or ZQ tags to exercise tag-handling paths.
        match data[(base_off + 4) % data.len()] & 15 {
            1 => {
                d.extend_from_slice(b"BQZ");
                for i in 0..len {
                    d.push(64 + (data[(base_off + i) % data.len()] % 20));
                }
                d.push(0);
            }
            2 => {
                d.extend_from_slice(b"ZQZ");
                for i in 0..len {
                    d.push(64 + (data[(base_off + i) % data.len()] % 20));
                }
                d.push(0);
            }
            _ => {}
        }
        let mut b = Bam::default();
        if b.load(d).is_ok() {
            recs.push(b);
        }
    }
    let mut want = recs.clone();
    let mut got = recs;
    let (mut scalar, mut simd) = (Baq::default(), Baq::default());
    let want_codes: Vec<i32> = want
        .iter_mut()
        .map(|b| scalar.realn(b, &rf, flag))
        .collect();
    simd.realn_batch(got.iter_mut().map(|b| (b, rf.as_slice())), flag);
    assert_eq!(want_codes, simd.codes);
    for (a, b) in want.iter().zip(&got) {
        assert_eq!(a.data, b.data);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn glocal_rejects_short_iqual() {
        let mut baq = Baq::default();
        let par = Par {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        assert_eq!(
            baq.glocal(&[0, 1, 2, 3], &[0, 1, 2, 3], &[30, 30], &par),
            None
        );
    }

    #[test]
    fn glocal_shrinks_oversized_buffers_and_retains_normal_ones() {
        let mut baq = Baq::default();
        let par_small = Par {
            d: 0.001,
            e: 0.1,
            bw: 10,
        };
        let rf_small = vec![0u8; 150];
        let q_small = vec![0u8; 150];
        let iq_small = vec![30u8; 150];
        assert!(
            baq.glocal(&rf_small, &q_small, &iq_small, &par_small)
                .is_some()
        );
        assert!(baq.f.capacity() > 0 && baq.f.capacity() <= MAX_RETAIN_ELEMS);
        assert!(baq.b.capacity() > 0 && baq.b.capacity() <= MAX_RETAIN_ELEMS);

        // 25_001 * (51 * 3 + 6) = 3_975_159 > MAX_RETAIN_ELEMS (1 << 20).
        let par_big = Par {
            d: 0.001,
            e: 0.1,
            bw: 25,
        };
        let rf_big = vec![0u8; 25_000];
        let q_big = vec![0u8; 25_000];
        let iq_big = vec![30u8; 25_000];
        assert!(baq.glocal(&rf_big, &q_big, &iq_big, &par_big).is_some());
        assert_eq!(baq.state.len(), 25_000);
        assert_eq!(baq.q.len(), 25_000);
        assert_eq!(baq.f.capacity(), 0);
        assert_eq!(baq.b.capacity(), 0);

        // Subsequent normal read works cleanly after buffers were released.
        assert!(
            baq.glocal(&rf_small, &q_small, &iq_small, &par_small)
                .is_some()
        );
        assert!(baq.f.capacity() > 0 && baq.f.capacity() <= MAX_RETAIN_ELEMS);
        assert!(baq.b.capacity() > 0 && baq.b.capacity() <= MAX_RETAIN_ELEMS);
    }

    /// A deterministic source of test data (xorshift).
    struct Rng(u64);

    impl Rng {
        fn bits(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, n: usize) -> usize {
            (self.bits() % n as u64) as usize
        }

        fn base(&mut self) -> u8 {
            b"ACGT"[self.below(4)]
        }
    }

    const M: u32 = BAM_CMATCH;
    const I: u32 = BAM_CINS;
    const D: u32 = BAM_CDEL;
    const S: u32 = BAM_CSOFT_CLIP;

    /// CIGARs (length, operation) of 100 query bases with as many reference bases between the
    /// first and the last match: away from the reference's ends they all give the HMM the
    /// same shape (106 reference bases, band 7).
    const SAME: [&[(u32, u32)]; 5] = [
        &[(100, M)],
        &[(6, S), (94, M)],
        &[(90, M), (10, S)],
        &[(40, M), (2, I), (20, M), (2, D), (38, M)],
        &[(30, BAM_CEQUAL), (1, BAM_CDIFF), (69, BAM_CEQUAL)],
    ];

    /// CIGARs of other shapes: net insertions and deletions (a long one widens the band),
    /// other lengths, a hard clip, and a reference skip (no BAQ).
    const OTHER: [&[(u32, u32)]; 9] = [
        &[(50, M), (2, I), (48, M)],
        &[(50, M), (3, D), (50, M)],
        &[(3, S), (40, M), (1, I), (30, M), (2, D), (26, M)],
        &[(50, M), (12, D), (50, M)],
        &[(36, M)],
        &[(75, M)],
        &[(4, S), (140, M), (6, S)],
        &[(5, BAM_CHARD_CLIP), (20, M), (10, I), (20, M)],
        &[(50, M), (100, BAM_CREF_SKIP), (50, M)],
    ];

    /// Flags for [`Baq::realn`]: the tag only, applied, extended, redone, and both sets of
    /// parameters (a `system` above `BAQ_ILLUMINA` takes the second).
    const FLAGS: [i32; 8] = [
        0,
        BAQ_APPLY,
        BAQ_EXTEND,
        BAQ_APPLY | BAQ_EXTEND,
        BAQ_APPLY | BAQ_EXTEND | BAQ_REDO,
        BAQ_REDO,
        BAQ_APPLY | BAQ_EXTEND | BAQ_ILLUMINA,
        BAQ_APPLY | BAQ_EXTEND | (2 << 3),
    ];

    /// Batch sizes that leave every kernel full, part full and with one read over.
    const SIZES: [usize; 7] = [1, 3, 5, 7, 8, 9, 17];

    /// A record in BAM form: mapped at `pos` with `seq` (as text) unless `flag` says otherwise.
    fn rec(
        pos: usize,
        flag: u16,
        cigar: &[(u32, u32)],
        seq: &[u8],
        qual: &[u8],
        aux: &[u8],
    ) -> Bam {
        assert_eq!(seq.len(), qual.len());
        let mut d = Vec::new();
        d.extend_from_slice(&0i32.to_le_bytes());
        d.extend_from_slice(&(pos as i32).to_le_bytes());
        // l_read_name, mapq, bin
        d.extend_from_slice(&[2, 60, 0, 0]);
        d.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        d.extend_from_slice(&flag.to_le_bytes());
        d.extend_from_slice(&(seq.len() as u32).to_le_bytes());
        // the mate's reference and position, and the template length
        d.extend_from_slice(&(-1i32).to_le_bytes());
        d.extend_from_slice(&(-1i32).to_le_bytes());
        d.extend_from_slice(&0i32.to_le_bytes());
        d.extend_from_slice(b"r\0");
        for &(len, op) in cigar {
            d.extend_from_slice(&((len << 4) | op).to_le_bytes());
        }
        for pair in seq.chunks(2) {
            let hi = SEQ_NT16_TABLE[pair[0] as usize];
            let lo = pair.get(1).map_or(0, |&c| SEQ_NT16_TABLE[c as usize]);
            d.push((hi << 4) | lo);
        }
        d.extend_from_slice(qual);
        d.extend_from_slice(aux);
        let mut b = Bam::default();
        b.load(d).expect("a well-formed record");
        b
    }

    /// 3000 reference bases: random, with a homopolymer, a two-base repeat, a run of `N` and,
    /// near the end, a NUL (where htslib's reference ends).
    fn reference(rng: &mut Rng) -> Vec<u8> {
        let mut rf: Vec<u8> = (0..3000).map(|_| rng.base()).collect();
        rf[600..800].fill(b'A');
        for (i, c) in rf[900..1100].iter_mut().enumerate() {
            *c = b"AC"[i & 1];
        }
        rf[1500..1510].fill(b'N');
        rf[2900] = 0;
        rf
    }

    /// The bases of a read at `pos` that follows `cigar` along `rf`, with every `noise`-th
    /// base changed where it is aligned (0: none).
    fn bases(rng: &mut Rng, rf: &[u8], pos: usize, cigar: &[(u32, u32)], noise: usize) -> Vec<u8> {
        let mut seq = Vec::new();
        let mut x = pos;
        for &(len, op) in cigar {
            for _ in 0..len {
                match op {
                    BAM_CMATCH | BAM_CEQUAL | BAM_CDIFF => {
                        let c = rf.get(x).copied().unwrap_or(b'A');
                        let change = noise > 0 && seq.len() % noise == noise - 1;
                        seq.push(match (change, c) {
                            (false, _) => c,
                            (true, b'G') => b'T',
                            (true, _) => b'G',
                        });
                        x += 1;
                    }
                    BAM_CINS | BAM_CSOFT_CLIP => seq.push(rng.base()),
                    BAM_CDEL | BAM_CREF_SKIP => x += 1,
                    _ => {}
                }
            }
        }
        seq
    }

    /// `n` qualities: high, low, random, the extremes, or a ramp.
    fn quals(rng: &mut Rng, kind: usize, n: usize) -> Vec<u8> {
        (0..n)
            .map(|i| match kind {
                0 => 40,
                1 => 2,
                2 => rng.below(42) as u8,
                3 => [0, 93, 20, 41][i % 4],
                _ => (i % 60) as u8,
            })
            .collect()
    }

    /// A read of 100 matched bases at `pos`, with a few mismatches and random qualities.
    fn simple(rng: &mut Rng, rf: &[u8], pos: usize, flag: u16, aux: &[u8]) -> Bam {
        let cigar = [(100, M)];
        let seq = bases(rng, rf, pos, &cigar, 7);
        let qual = quals(rng, 2, seq.len());
        rec(pos, flag, &cigar, &seq, &qual, aux)
    }

    /// A `Z` tag of `n` characters.
    fn tag(name: &[u8; 2], n: usize, c: u8) -> Vec<u8> {
        let mut t = name.to_vec();
        t.push(b'Z');
        t.resize(3 + n, c);
        t.push(0);
        t
    }

    /// Reads whose HMMs all have the same shape, so they fill kernels.
    fn same_shape(rng: &mut Rng, rf: &[u8]) -> Vec<Bam> {
        (0..24)
            .map(|n| {
                let cigar = SAME[n % SAME.len()];
                // Up to 729: some in the homopolymer.
                let pos = 200 + 23 * n;
                let seq = bases(rng, rf, pos, cigar, [0, 9, 4][n % 3]);
                let qual = quals(rng, (n / SAME.len()) % 5, seq.len());
                rec(pos, 0, cigar, &seq, &qual, b"")
            })
            .collect()
    }

    /// Reads of every kind: each CIGAR over the reference's ordinary and odd stretches, then
    /// reads at and past its ends, reads BAQ leaves alone, and reads that have the tags.
    fn mixed(rng: &mut Rng, rf: &[u8]) -> Vec<Bam> {
        let mut v = Vec::new();
        for (n, cigar) in SAME.iter().chain(&OTHER).cycle().take(70).enumerate() {
            let pos = 150 + 37 * n;
            let seq = bases(rng, rf, pos, cigar, [0, 9, 4][n % 3]);
            let qual = quals(rng, n % 5, seq.len());
            v.push(rec(pos, 0, cigar, &seq, &qual, b""));
        }
        for pos in [
            0, 1, 2, 3, 4, 2795, 2797, 2800, 2850, 2899, 2900, 2950, 3000, 3100,
        ] {
            v.push(simple(rng, rf, pos, 0, b""));
        }
        v.push(simple(rng, rf, 400, BAM_FUNMAP, b""));
        let mut no_qual = simple(rng, rf, 410, 0, b"");
        no_qual.qual_mut()[0] = 0xff;
        v.push(no_qual);
        let nm: &[u8] = b"NMC\x02";
        let tags = [
            nm.to_vec(),
            tag(b"BQ", 100, b'B'),
            tag(b"BQ", 50, b'B'),
            tag(b"ZQ", 100, b'A'),
            tag(b"ZQ", 99, b'A'),
            [tag(b"BQ", 100, b'C'), tag(b"ZQ", 100, b'A')].concat(),
            [nm.to_vec(), tag(b"BQ", 100, b'@')].concat(),
        ];
        for (n, aux) in tags.iter().enumerate() {
            v.push(simple(rng, rf, 420 + 11 * n, 0, aux));
        }
        v
    }

    /// Every pool, flag and batch size through `run`, against [`Baq::realn`] on one record
    /// after the other: the same codes and the same bytes.
    fn check(mut run: impl FnMut(&mut Baq, &mut [Bam], &[u8], i32)) {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let rf = reference(&mut rng);
        let pools = [same_shape(&mut rng, &rf), mixed(&mut rng, &rf)];
        // Both keep their buffers from one batch to the next, as the commands do.
        let (mut one, mut many) = (Baq::default(), Baq::default());
        for (p, pool) in pools.iter().enumerate() {
            for flag in FLAGS {
                for n in SIZES.into_iter().chain([pool.len()]) {
                    let mut want = pool[..n].to_vec();
                    let codes: Vec<i32> =
                        want.iter_mut().map(|b| one.realn(b, &rf, flag)).collect();
                    let mut got = pool[..n].to_vec();
                    run(&mut many, &mut got, &rf, flag);
                    assert_eq!(codes, many.codes, "pool {p}, flag {flag}, {n} reads");
                    for (i, (a, b)) in want.iter().zip(&got).enumerate() {
                        assert_eq!(a.data, b.data, "pool {p}, flag {flag}, {n} reads: read {i}");
                    }
                }
            }
        }
    }

    #[test]
    fn realn_batch_matches_realn() {
        check(|baq, recs, rf, flag| baq.realn_batch(recs.iter_mut().map(|b| (b, rf)), flag));
    }

    /// The test reads do what they are meant to: BAQ runs on most, with each code seen.
    #[test]
    fn test_reads_cover_the_codes() {
        let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
        let rf = reference(&mut rng);
        let mut baq = Baq::default();
        let mut same = same_shape(&mut rng, &rf);
        baq.realn_batch(same.iter_mut().map(|b| (b, rf.as_slice())), BAQ_APPLY);
        assert!(baq.codes.iter().all(|&c| c == 0));
        assert!(same.iter().all(|b| b.aux_get(b"ZQ").is_some()));
        let mut all = mixed(&mut rng, &rf);
        baq.realn_batch(all.iter_mut().map(|b| (b, rf.as_slice())), BAQ_APPLY);
        for code in [0, -1, -3, -4] {
            assert!(baq.codes.contains(&code), "no read with code {code}");
        }
        let done = baq.codes.iter().filter(|&&c| c == 0).count();
        assert!(done > 60, "BAQ ran on {done} reads only");
    }

    /// The lanes of each kernel this CPU runs.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    fn kernels() -> Vec<usize> {
        match wide::max_lanes() {
            0 => Vec::new(),
            8 => vec![8, 4],
            n => vec![n],
        }
    }

    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[test]
    fn every_kernel_matches_realn() {
        for lanes in kernels() {
            check(|baq, recs, rf, flag| {
                baq.realn_wide(recs.iter_mut().map(|b| (b, rf)), flag, lanes);
            });
        }
    }

    /// A reference window, a query and its qualities.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    type Case = (Vec<u8>, Vec<u8>, Vec<u8>);

    /// An HMM's input of the given lengths. Most are a read that follows its reference with
    /// some noise; `kind` picks the ones whose posteriors tie exactly or vanish: a query or a
    /// reference of `N`s (every emission is 1), a homopolymer, and the extreme qualities.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    fn case(rng: &mut Rng, kind: usize, l_ref: usize, lq: usize) -> Case {
        fn code(rng: &mut Rng) -> u8 {
            [0, 1, 2, 3, 0, 1, 2, 3, 4][rng.below(9)]
        }
        let mut tref: Vec<u8> = (0..l_ref).map(|_| code(rng)).collect();
        let mut tseq: Vec<u8> = (0..lq)
            .map(|i| match tref.get(i + 3) {
                Some(&c) if rng.below(10) > 0 => c,
                _ => code(rng),
            })
            .collect();
        let mut qual: Vec<u8> = (0..lq).map(|_| rng.below(42) as u8).collect();
        match kind % 11 {
            1 => tseq.fill(4),
            2 => {
                tref.fill(0);
                tseq.fill(0);
                qual.fill(30);
            }
            3 => qual.fill(0),
            4 => qual.fill(93),
            5 => tref.fill(4),
            6 => qual.fill(255),
            7 => {
                tref.fill(2);
                tseq.fill(2);
                qual.fill(0);
            }
            _ => {}
        }
        (tref, tseq, qual)
    }

    /// The kernels against [`Baq::glocal`] itself: the same likelihood, states and qualities
    /// for every lane, over the usual shapes and the smallest and most lopsided ones.
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    #[test]
    fn kernels_match_glocal() {
        // Reference bases, query bases and the band asked for.
        let shapes = [
            (106, 100, 7),
            (104, 100, 7),
            (109, 100, 7),
            (112, 100, 15),
            (156, 150, 7),
            (30, 36, 7),
            (40, 40, 2),
            (20, 8, 7),
            (8, 20, 7),
            (5, 3, 7),
            (3, 5, 7),
            (2, 1, 7),
            (1, 2, 7),
            (1, 1, 7),
        ];
        let mut rng = Rng(0x2545_f491_4f6c_dd1d);
        let (mut scalar, mut baq) = (Baq::default(), Baq::default());
        let (mut state, mut q) = (Vec::new(), Vec::new());
        let mut kind = 0;
        for lanes in kernels() {
            for (l_ref, lq, bw) in shapes {
                for d in [0.001f32, 1e-7] {
                    let par = Par { d, e: 0.1, bw };
                    let g = Geom::new(l_ref as i32, lq as i32, &par).expect("a small shape");
                    // Three runs, so that every kind of input meets the two-lane kernel too.
                    for _ in 0..3 {
                        let mut reads: Vec<Case> = Vec::new();
                        for _ in 0..lanes {
                            reads.push(case(&mut rng, kind, l_ref, lq));
                            kind += 1;
                        }
                        baq.wide.begin(&g, l_ref, lq, lanes);
                        for (lane, (tref, tseq, qual)) in reads.iter().enumerate() {
                            baq.wide.load(lane, tref, tseq, qual);
                        }
                        baq.wide.run(&g);
                        for (lane, (tref, tseq, qual)) in reads.iter().enumerate() {
                            let what = format!("{lanes} lanes, {l_ref}x{lq}, d {d}, lane {lane}");
                            let pr = scalar.glocal(tref, tseq, qual, &par);
                            let got = baq.wide.finish(lane, &mut state, &mut q);
                            assert_eq!(pr, Some(got), "{what}: likelihood");
                            assert_eq!(scalar.state, state, "{what}: state");
                            assert_eq!(scalar.q, q, "{what}: q");
                        }
                    }
                }
            }
        }
    }
}
