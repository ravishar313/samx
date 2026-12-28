//! `samtools sort` orderings (`bam1_lt` / `heap_lt` in `bam_sort.c`).
//!
//! Each ordering is a key computed once per record plus a comparison that may also look at the
//! record bytes. The comparisons return exactly the sign samtools' do, even where those are not
//! a consistent order (NaN tags, integers beyond 2^53 against floats): the engine replays klib's
//! merge sort and heap, so it never relies on the comparison being a total order.

use std::cmp::Ordering;
use std::collections::HashMap;

use super::record::{
    BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FUNMAP, RawRecord, aux_get, aux2a, aux2f, aux2i,
    aux2z, endpos, real_cigar,
};

/// A sort order: a per-record key and a comparison.
pub trait Order: Sync {
    type Key: Copy + Send + Sync;
    /// The comparison is a total order on the key alone (coordinate), so any stable sort gives
    /// samtools' `ks_radixsort` result.
    const TOTAL: bool = false;
    /// The comparison is a strict weak order (one stable result, however the sort gets there),
    /// so the merges of a sort may be split between threads.
    const CONSISTENT: bool = false;
    /// `Some(natural)` when the comparison is exactly the read names' (`strnum_cmp` with
    /// `natural`) and then the flag rank, which lets a block be sorted on copies of the names.
    fn by_name(&self) -> Option<bool> {
        None
    }
    /// The key for `rec`, or the message samtools prints when it cannot be built.
    fn key(&self, rec: &[u8]) -> Result<Self::Key, String>;
    fn cmp(&self, a: &[u8], ka: &Self::Key, b: &[u8], kb: &Self::Key) -> Ordering;
}

/// Coordinate key: reference (unplaced last), position, strand (`ks_radixsort` / `heap_lt`).
#[inline]
pub fn coord_key(rec: &[u8]) -> u128 {
    let tid = rec.tid() as u32 as u128;
    let pos = ((rec.pos() as i64 + 1) as u64).wrapping_shl(1) | rec.is_rev() as u64;
    (tid << 64) | pos as u128
}

pub struct Coordinate;

impl Order for Coordinate {
    type Key = u128;
    const TOTAL: bool = true;
    #[inline]
    fn key(&self, rec: &[u8]) -> Result<u128, String> {
        Ok(coord_key(rec))
    }
    #[inline]
    fn cmp(&self, _: &[u8], ka: &u128, _: &[u8], kb: &u128) -> Ordering {
        ka.cmp(kb)
    }
}

/// The number of leading bytes `a` and `b` share.
#[inline]
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    let n = a.len().min(b.len());
    let mut i = 0;
    while i + 8 <= n {
        let x = u64::from_le_bytes(a[i..i + 8].try_into().expect("8 bytes"))
            ^ u64::from_le_bytes(b[i..i + 8].try_into().expect("8 bytes"));
        if x != 0 {
            return i + (x.trailing_zeros() / 8) as usize;
        }
        i += 8;
    }
    while i < n && a[i] == b[i] {
        i += 1;
    }
    i
}

/// `strnum_cmp` (natural) or `strcmp` (ASCII) on C strings.
pub fn strnum_cmp(a: &[u8], b: &[u8], natural: bool) -> Ordering {
    if !natural {
        return a.cmp(b);
    }
    // Identical leading tokens compare equal (both strings take the same steps through them),
    // so start at the token holding the first difference: back to the start of a digit run,
    // where the leading zeros are skipped. A NUL inside the shared bytes ends both C strings.
    let mut m = common_prefix(a, b);
    if a[..m].contains(&0) {
        return Ordering::Equal;
    }
    while m > 0 && a[m - 1].is_ascii_digit() {
        m -= 1;
    }
    strnum_cmp_from(a, b, m)
}

/// htslib's `strnum_cmp` from offset `from` in both strings.
fn strnum_cmp_from(a: &[u8], b: &[u8], from: usize) -> Ordering {
    let at = |s: &[u8], i: usize| -> i32 { s.get(i).copied().unwrap_or(0) as i32 };
    let dig = |c: i32| (b'0' as i32..=b'9' as i32).contains(&c);
    let (mut pa, mut pb) = (from, from);
    while at(a, pa) != 0 && at(b, pb) != 0 {
        let (ca, cb) = (at(a, pa), at(b, pb));
        if !dig(ca) || !dig(cb) {
            if ca != cb {
                return (ca - cb).cmp(&0);
            }
            pa += 1;
            pb += 1;
        } else {
            while at(a, pa) == b'0' as i32 {
                pa += 1;
            }
            while at(b, pb) == b'0' as i32 {
                pb += 1;
            }
            while dig(at(a, pa)) && at(a, pa) == at(b, pb) {
                pa += 1;
                pb += 1;
            }
            let diff = at(a, pa) - at(b, pb);
            while dig(at(a, pa)) && dig(at(b, pb)) {
                pa += 1;
                pb += 1;
            }
            if dig(at(a, pa)) {
                return Ordering::Greater;
            } else if dig(at(b, pb)) {
                return Ordering::Less;
            } else if diff != 0 {
                return diff.cmp(&0);
            }
        }
    }
    if at(a, pa) != 0 {
        Ordering::Greater
    } else if at(b, pb) != 0 {
        Ordering::Less
    } else {
        Ordering::Equal
    }
}

/// `strnum_cmp` when `a[..8] == b[..8]` and neither contains NUL in the first 8 bytes.
#[inline]
fn strnum_cmp_after_8(a: &[u8], b: &[u8]) -> Ordering {
    let mut m = 8 + common_prefix(&a[8..], &b[8..]);
    if a[8..m].contains(&0) {
        return Ordering::Equal;
    }
    while m > 0 && a[m - 1].is_ascii_digit() {
        m -= 1;
    }
    strnum_cmp_from(a, b, m)
}

/// READ1, READ2, (PRIMARY), SUPPLEMENTARY, SECONDARY.
#[inline]
pub(super) fn flag_rank(f: u16) -> u16 {
    ((f & 0xc0) << 8) | ((f & 0x100) << 3) | ((f & 0x800) >> 3)
}

#[inline]
fn name_cmp(a: &[u8], b: &[u8], natural: bool) -> Ordering {
    strnum_cmp(a.qname(), b.qname(), natural)
        .then_with(|| flag_rank(a.flag()).cmp(&flag_rank(b.flag())))
}

#[derive(Clone, Copy, Debug)]
pub struct QueryNameKey {
    /// First 8 bytes of `qname`, NUL-padded on the right.
    prefix: [u8; 8],
    flag_rank: u16,
}

pub struct QueryName {
    pub natural: bool,
}

impl Order for QueryName {
    type Key = QueryNameKey;
    /// Names order as their token strings do (the `natural_order_is_consistent` test), then
    /// by flag rank.
    const CONSISTENT: bool = true;
    #[inline]
    fn by_name(&self) -> Option<bool> {
        Some(self.natural)
    }
    #[inline]
    fn key(&self, rec: &[u8]) -> Result<QueryNameKey, String> {
        let q = rec.qname();
        let mut prefix = [0u8; 8];
        let n = q.len().min(8);
        prefix[..n].copy_from_slice(&q[..n]);
        Ok(QueryNameKey {
            prefix,
            flag_rank: flag_rank(rec.flag()),
        })
    }
    #[inline]
    fn cmp(&self, a: &[u8], ka: &QueryNameKey, b: &[u8], kb: &QueryNameKey) -> Ordering {
        let pa = u64::from_be_bytes(ka.prefix);
        let pb = u64::from_be_bytes(kb.prefix);
        let ord = if pa != pb {
            if !self.natural {
                pa.cmp(&pb)
            } else {
                let i = ((pa ^ pb).leading_zeros() >> 3) as usize;
                let ca = ka.prefix[i];
                let cb = kb.prefix[i];
                if (!ca.is_ascii_digit() || !cb.is_ascii_digit())
                    && (i == 0 || !ka.prefix[i - 1].is_ascii_digit())
                {
                    ca.cmp(&cb)
                } else {
                    let mut m = i;
                    while m > 0 && ka.prefix[m - 1].is_ascii_digit() {
                        m -= 1;
                    }
                    strnum_cmp_from(a.qname(), b.qname(), m)
                }
            }
        } else if (pa & 0xff) == 0 {
            Ordering::Equal
        } else if !self.natural {
            a.qname()[8..].cmp(&b.qname()[8..])
        } else {
            strnum_cmp_after_8(a.qname(), b.qname())
        };
        ord.then_with(|| ka.flag_rank.cmp(&kb.flag_rank))
    }
}

/// A tag value as `bam1_cmp_by_tag` compares it (`normalize_type` classes).
#[derive(Clone, Copy, Debug)]
pub enum TagVal {
    Missing,
    /// Integer types (`c`).
    Int(i64),
    /// `f` / `d`.
    Float(f64),
    /// `A`.
    Char(u8),
    /// `Z` / `H` (class `H`): offset and length of the string in the record.
    Str(u32, u32),
    /// Anything else (`B` arrays, unknown types): only the type byte matters.
    Other(u8),
}

impl TagVal {
    fn class(&self) -> u8 {
        match self {
            TagVal::Missing => 0,
            TagVal::Int(_) => b'c',
            TagVal::Float(_) => b'f',
            TagVal::Char(_) => b'A',
            TagVal::Str(..) => b'H',
            TagVal::Other(t) => *t,
        }
    }
}

pub struct ByTag {
    /// The tag as samtools stores it: a one-character `-t` leaves a NUL second byte, which no
    /// tag matches.
    pub tag: [u8; 2],
    /// Secondary order: read name (`-n`/`-N` given) or position.
    pub by_name: bool,
    pub natural: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct TagKey {
    val: TagVal,
    coord: u128,
}

/// `va != vb ? (va < vb ? -1 : 1) : 0`, so a NaN compares greater on either side.
fn float_cmp(a: f64, b: f64) -> Ordering {
    if a == b {
        Ordering::Equal
    } else if a < b {
        Ordering::Less
    } else {
        Ordering::Greater
    }
}

impl ByTag {
    fn core(&self, a: &[u8], ka: &TagKey, b: &[u8], kb: &TagKey) -> Ordering {
        if self.by_name {
            name_cmp(a, b, self.natural)
        } else {
            ka.coord.cmp(&kb.coord)
        }
    }
}

impl Order for ByTag {
    type Key = TagKey;
    fn key(&self, rec: &[u8]) -> Result<TagKey, String> {
        let aux = rec.aux();
        let base = rec.len() - aux.len();
        let val = match aux_get(aux, self.tag) {
            Ok(Some(i)) => {
                let v = &aux[i..];
                match v[0] {
                    b'c' | b'C' | b's' | b'S' | b'i' | b'I' => TagVal::Int(aux2i(v)),
                    b'f' | b'd' => TagVal::Float(aux2f(v)),
                    b'A' => TagVal::Char(aux2a(v)),
                    b'Z' | b'H' => {
                        let s = aux2z(v).unwrap_or_default();
                        TagVal::Str((base + i + 1) as u32, s.len() as u32)
                    }
                    t => TagVal::Other(t),
                }
            }
            // A corrupted aux block makes bam_aux_get return NULL: no tag.
            _ => TagVal::Missing,
        };
        Ok(TagKey {
            val,
            coord: coord_key(rec),
        })
    }

    fn cmp(&self, a: &[u8], ka: &TagKey, b: &[u8], kb: &TagKey) -> Ordering {
        let (va, vb) = (ka.val, kb.val);
        match (va, vb) {
            (TagVal::Missing, TagVal::Missing) => return self.core(a, ka, b, kb),
            (TagVal::Missing, _) => return Ordering::Less,
            (_, TagVal::Missing) => return Ordering::Greater,
            _ => {}
        }
        let (ca, cb) = (va.class(), vb.class());
        let t = match (ca, cb) {
            _ if ca == cb => match (va, vb) {
                (TagVal::Int(x), TagVal::Int(y)) => x.cmp(&y),
                (TagVal::Float(x), TagVal::Float(y)) => float_cmp(x, y),
                (TagVal::Char(x), TagVal::Char(y)) => x.cmp(&y),
                (TagVal::Str(oa, la), TagVal::Str(ob, lb)) => {
                    a[oa as usize..(oa + la) as usize].cmp(&b[ob as usize..(ob + lb) as usize])
                }
                _ => Ordering::Equal,
            },
            (b'c', b'f') | (b'f', b'c') => {
                let f = |v: TagVal| match v {
                    TagVal::Int(x) => x as f64,
                    TagVal::Float(x) => x,
                    _ => 0.0,
                };
                float_cmp(f(va), f(vb))
            }
            _ => return ca.cmp(&cb),
        };
        t.then_with(|| self.core(a, ka, b, kb))
    }
}

/// `template_coordinate_key_t`.
#[derive(Clone, Copy, Debug)]
pub struct TemplateKey {
    tid1: i32,
    tid2: i32,
    pos1: i64,
    pos2: i64,
    neg1: bool,
    neg2: bool,
    library: u32,
    cid: (u32, u32),
    mid: (u32, u32),
    upper: bool,
}

pub struct TemplateCoordinate {
    /// Library names; index 0 is "" (no read group, or one without `LB`).
    libraries: Vec<Vec<u8>>,
    /// Read group ID -> library index (`lookup_libraries`: the first `@RG` with an ID wins).
    by_rg: HashMap<Vec<u8>, u32>,
}

impl TemplateCoordinate {
    /// `lookup_libraries` from the header text. `Err` when an `@RG` line has no ID.
    pub fn new(header_text: &[u8]) -> Result<Self, ()> {
        let mut libraries = vec![Vec::new()];
        let mut by_rg = HashMap::new();
        for line in header_text.split(|&b| b == b'\n') {
            if !line.starts_with(b"@RG\t") {
                continue;
            }
            let id = crate::header::line_tag(line, b"ID").ok_or(())?;
            let Some(lb) = crate::header::line_tag(line, b"LB") else {
                continue;
            };
            if !by_rg.contains_key(id) {
                libraries.push(lb.to_vec());
                by_rg.insert(id.to_vec(), (libraries.len() - 1) as u32);
            }
        }
        Ok(Self { libraries, by_rg })
    }
}

/// `unclipped_start(b, 0)` (1-based).
fn unclipped_start(rec: &[u8]) -> i64 {
    let mut clipped = 0i64;
    for c in real_cigar(rec).ops() {
        match c & 0xf {
            4 => clipped += (c >> 4) as i64,
            5 => {}
            _ => break,
        }
    }
    rec.pos() as i64 - clipped + 1
}

/// `unclipped_end(b, 0)` (1-based).
fn unclipped_end(rec: &[u8]) -> i64 {
    let mut clipped = 0i64;
    for c in real_cigar(rec).ops().rev() {
        match c & 0xf {
            4 => clipped += (c >> 4) as i64,
            5 => {}
            _ => break,
        }
    }
    endpos(rec) + clipped
}

/// One `<num><op>` step of the MC-tag CIGAR walks: `strtol` when a digit starts the run,
/// else a count of 1 for the character itself.
fn mc_step(s: &[u8], i: &mut usize) -> i64 {
    if s.get(*i).is_some_and(u8::is_ascii_digit) {
        let mut v: i64 = 0;
        while let Some(&d) = s.get(*i).filter(|d| d.is_ascii_digit()) {
            v = v.saturating_mul(10).saturating_add((d - b'0') as i64);
            *i += 1;
        }
        v
    } else {
        1
    }
}

/// `unclipped_other_start(mpos, MC, 0)`.
fn unclipped_other_start(op: i64, cigar: &[u8]) -> i64 {
    let mut clipped = 0i64;
    let mut i = 0;
    while i < cigar.len() && cigar[i] != b'*' {
        let num = mc_step(cigar, &mut i);
        match cigar.get(i) {
            Some(b'S') => clipped = clipped.wrapping_add(num),
            Some(b'H') => {}
            _ => break,
        }
        i += 1;
    }
    // C overflows (wraps) here for clip counts `strtol` clamped to LONG_MAX.
    op.wrapping_sub(clipped).wrapping_add(1)
}

/// `unclipped_other_end(mpos, MC, 0)`.
fn unclipped_other_end(op: i64, cigar: &[u8]) -> i64 {
    let mut refpos = 0i64;
    let mut skip = true;
    let mut i = 0;
    while i < cigar.len() && cigar[i] != b'*' {
        let num = mc_step(cigar, &mut i);
        match cigar.get(i) {
            Some(b'M' | b'D' | b'N' | b'=' | b'X') => {
                refpos = refpos.wrapping_add(num);
                skip = false;
            }
            Some(b'S') if !skip => refpos = refpos.wrapping_add(num),
            None => break,
            _ => {}
        }
        i += 1;
    }
    op.wrapping_add(refpos)
}

/// `template_coordinate_key_compare_mid`: ignore a trailing `/<char>`.
fn compare_mid(a: &[u8], b: &[u8]) -> Ordering {
    let trim = |s: &[u8]| -> usize {
        if s.len() >= 2 && s[s.len() - 2] == b'/' {
            s.len() - 2
        } else {
            s.len()
        }
    };
    a[..trim(a)].cmp(&b[..trim(b)])
}

impl Order for TemplateCoordinate {
    type Key = TemplateKey;

    fn key(&self, rec: &[u8]) -> Result<TemplateKey, String> {
        let aux = rec.aux();
        let base = rec.len() - aux.len();
        let get = |tag: [u8; 2]| aux_get(aux, tag).ok().flatten();
        let mut k = TemplateKey {
            tid1: i32::MAX,
            tid2: i32::MAX,
            pos1: i64::MAX,
            pos2: i64::MAX,
            neg1: false,
            neg2: false,
            library: 0,
            cid: (0, 0),
            mid: (0, 0),
            upper: false,
        };
        if let Some(i) = get(*b"RG")
            && aux[i] == b'Z'
            && let Some(rg) = aux2z(&aux[i..])
            && let Some(&l) = self.by_rg.get(rg)
        {
            k.library = l;
        }
        let flag = rec.flag();
        if flag & BAM_FUNMAP == 0 {
            k.tid1 = rec.tid();
            k.neg1 = rec.is_rev();
            k.pos1 = if k.neg1 {
                unclipped_end(rec)
            } else {
                unclipped_start(rec)
            };
        }
        if flag & BAM_FPAIRED != 0 && flag & BAM_FMUNMAP == 0 {
            let Some(i) = get(*b"MC") else {
                return Err(
                    "[bam_sort] error: no MC tag. Please run samtools fixmate on file first."
                        .into(),
                );
            };
            let Some(cigar) = aux2z(&aux[i..]) else {
                return Err(
                    "[bam_sort] error: MC tag wrong type. Please use the MC tag provided \
                            by samtools fixmate."
                        .into(),
                );
            };
            k.tid2 = rec.mtid();
            k.neg2 = flag & BAM_FMREVERSE != 0;
            let mpos = rec.mpos() as i64;
            k.pos2 = if k.neg2 {
                unclipped_other_end(mpos, cigar)
            } else {
                unclipped_other_start(mpos, cigar)
            };
        }
        let string = |tag: [u8; 2], what: &str| -> Result<(u32, u32), String> {
            match get(tag) {
                None => Ok((0, 0)),
                Some(i) => match aux2z(&aux[i..]) {
                    Some(s) => Ok(((base + i + 1) as u32, s.len() as u32)),
                    None => Err(format!(
                        "[bam_sort] error: {what} tag wrong type (not a string)."
                    )),
                },
            }
        };
        k.cid = string(*b"CB", "CB")?;
        k.mid = string(*b"MI", "MI")?;
        let lower = k.tid1 < k.tid2
            || (k.tid1 == k.tid2 && k.pos1 < k.pos2)
            || (k.tid1 == k.tid2 && k.pos1 == k.pos2 && !k.neg1);
        if !lower {
            k.upper = true;
            std::mem::swap(&mut k.tid1, &mut k.tid2);
            std::mem::swap(&mut k.pos1, &mut k.pos2);
            std::mem::swap(&mut k.neg1, &mut k.neg2);
        }
        Ok(k)
    }

    fn cmp(&self, a: &[u8], ka: &TemplateKey, b: &[u8], kb: &TemplateKey) -> Ordering {
        fn s(r: &[u8], (o, l): (u32, u32)) -> &[u8] {
            &r[o as usize..(o + l) as usize]
        }
        // samtools subtracts the tids as ints, which wraps for INT32_MAX (unmapped) minus -1
        // (a mate on RNEXT *): the comparison is then not even antisymmetric, as in samtools.
        ka.tid1
            .wrapping_sub(kb.tid1)
            .cmp(&0)
            .then(ka.tid2.wrapping_sub(kb.tid2).cmp(&0))
            .then(ka.pos1.cmp(&kb.pos1))
            .then(ka.pos2.cmp(&kb.pos2))
            .then(kb.neg1.cmp(&ka.neg1))
            .then(kb.neg2.cmp(&ka.neg2))
            .then_with(|| {
                self.libraries[ka.library as usize].cmp(&self.libraries[kb.library as usize])
            })
            .then_with(|| s(a, ka.cid).cmp(s(b, kb.cid)))
            .then_with(|| compare_mid(s(a, ka.mid), s(b, kb.mid)))
            .then_with(|| a.qname().cmp(b.qname()))
            .then(ka.upper.cmp(&kb.upper))
    }
}

#[cfg(test)]
mod tests {
    /// A C string as the tokens `strnum_cmp` walks: a digit run is a marker in the digit range,
    /// its length without leading zeros and those digits; any other byte is itself. Comparing
    /// two of these bytewise is a total order.
    fn tokens(s: &[u8]) -> Vec<u8> {
        let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
        let mut out = Vec::new();
        let mut i = 0;
        while i < s.len() {
            if s[i].is_ascii_digit() {
                let mut j = i;
                while j < s.len() && s[j].is_ascii_digit() {
                    j += 1;
                }
                while i < j && s[i] == b'0' {
                    i += 1;
                }
                out.push(b'0');
                out.push((j - i) as u8);
                out.extend_from_slice(&s[i..j]);
                i = j;
            } else {
                out.push(s[i]);
                i += 1;
            }
        }
        out
    }

    #[test]
    fn natural_order_is_consistent() {
        // Every string up to a length over alphabets around the digit range, with and without
        // NUL: `strnum_cmp` must agree with the bytewise order of the token strings.
        for (alpha, max) in [(&b"019/:aA"[..], 4usize), (&b"\x0005a"[..], 5)] {
            let mut all: Vec<Vec<u8>> = vec![Vec::new()];
            let mut from = 0;
            for _ in 0..max {
                let to = all.len();
                for i in from..to {
                    for &c in alpha {
                        let mut s = all[i].clone();
                        s.push(c);
                        all.push(s);
                    }
                }
                from = to;
            }
            let toks: Vec<Vec<u8>> = all.iter().map(|s| tokens(s)).collect();
            for (a, ta) in all.iter().zip(&toks) {
                for (b, tb) in all.iter().zip(&toks) {
                    assert_eq!(strnum_cmp(a, b, true), ta.cmp(tb), "{a:?} {b:?}");
                }
            }
        }
        // Longer random names.
        let mut state = 0x243f_6a88_85a3_08d3u64;
        let mut rnd = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % n as u64) as usize
        };
        let alpha = b"00112399:/.aB_";
        for _ in 0..300_000 {
            let mut mk = |base: &[u8]| {
                let mut s = base[..rnd(base.len() + 1)].to_vec();
                for _ in 0..rnd(12) {
                    s.push(alpha[rnd(alpha.len())]);
                }
                s
            };
            let a = mk(b"");
            let b = mk(&a);
            assert_eq!(
                strnum_cmp(&a, &b, true),
                tokens(&a).cmp(&tokens(&b)),
                "{a:?} {b:?}"
            );
        }
    }

    #[test]
    fn strnum_prefix_skip_matches_full_walk() {
        let alpha = b"a0012:_9x\0";
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut rnd = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % n as u64) as usize
        };
        for _ in 0..200_000 {
            let base: Vec<u8> = (0..rnd(12)).map(|_| alpha[rnd(alpha.len())]).collect();
            let mut mk = || {
                let mut s = base.clone();
                for _ in 0..rnd(3) {
                    let at = rnd(s.len() + 1);
                    match rnd(3) {
                        0 if at < s.len() => s[at] = alpha[rnd(alpha.len())],
                        1 => s.insert(at, alpha[rnd(alpha.len())]),
                        _ if at < s.len() => {
                            s.remove(at);
                        }
                        _ => {}
                    }
                }
                s
            };
            let (a, b) = (mk(), mk());
            assert_eq!(
                super::strnum_cmp(&a, &b, true),
                super::strnum_cmp_from(&a, &b, 0),
                "{:?} vs {:?}",
                String::from_utf8_lossy(&a),
                String::from_utf8_lossy(&b)
            );
        }
    }

    use super::*;

    #[test]
    fn natural_names() {
        let c = |a: &str, b: &str| strnum_cmp(a.as_bytes(), b.as_bytes(), true);
        assert_eq!(c("a2", "a10"), Ordering::Less);
        assert_eq!(c("a01", "a1"), Ordering::Equal);
        assert_eq!(c("a1b", "a01"), Ordering::Greater);
        assert_eq!(c("r12x", "r13"), Ordering::Less);
        assert_eq!(c("B", "a"), Ordering::Less);
        assert_eq!(c("abc", "ab"), Ordering::Greater);
        assert_eq!(c("a007", "a7b"), Ordering::Less);
        assert_eq!(c("x100", "x99"), Ordering::Greater);
    }

    #[test]
    fn mc_walks() {
        assert_eq!(unclipped_other_start(99, b"5S10M"), 95);
        assert_eq!(unclipped_other_start(99, b"3H5S10M"), 95);
        assert_eq!(unclipped_other_end(99, b"5S10M4S"), 99 + 14);
        assert_eq!(unclipped_other_end(99, b"*"), 99);
        assert_eq!(compare_mid(b"12/A", b"12/B"), Ordering::Equal);
        assert_eq!(compare_mid(b"12", b"123"), Ordering::Less);
    }

    fn bam_rec(qname: &[u8], flag: u16) -> Vec<u8> {
        let mut rec = vec![0u8; 32 + qname.len() + 1];
        rec[8] = (qname.len() + 1) as u8;
        rec[14..16].copy_from_slice(&flag.to_le_bytes());
        rec[32..32 + qname.len()].copy_from_slice(qname);
        rec
    }

    #[test]
    fn query_name_fast_key_matches_name_cmp() {
        let edges: &[&[u8]] = &[
            b"",
            b"0",
            b"01",
            b"1",
            b"a",
            b"a01",
            b"a1",
            b"a1b",
            b"read",
            b"read_1",
            b"read_a",
            b"read_10",
            b"read_1a",
            b"read1234",
            b"read1234a",
            b"read1234b",
            b"read123456",
            b"read123457",
            b"1234567",
            b"12345670",
            b"12345678",
            b"123456789",
            b"read\x80",
            b"read\xff",
        ];
        let flags = [0u16, 0x40, 0x80, 0x100, 0x800, 0x940];
        for natural in [true, false] {
            let ord = QueryName { natural };
            for &qa in edges {
                for &qb in edges {
                    for &fa in &flags {
                        for &fb in &flags {
                            let ra = bam_rec(qa, fa);
                            let rb = bam_rec(qb, fb);
                            let ka = ord.key(&ra).unwrap();
                            let kb = ord.key(&rb).unwrap();
                            assert_eq!(
                                ord.cmp(&ra, &ka, &rb, &kb),
                                name_cmp(&ra, &rb, natural),
                                "natural={natural} qa={qa:?} qb={qb:?} fa={fa:#x} fb={fb:#x}"
                            );
                        }
                    }
                }
            }
        }

        let alpha = b"a0012:_9x\x80\xff";
        let mut state = 0x517c_c1b7_2722_0a95u64;
        let mut rnd = |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % n as u64) as usize
        };
        for natural in [true, false] {
            let ord = QueryName { natural };
            for _ in 0..100_000 {
                let mut mk = || {
                    let len = rnd(18);
                    let mut q = Vec::with_capacity(len);
                    for _ in 0..len {
                        q.push(alpha[rnd(alpha.len())]);
                    }
                    bam_rec(&q, flags[rnd(flags.len())])
                };
                let (ra, rb) = (mk(), mk());
                let ka = ord.key(&ra).unwrap();
                let kb = ord.key(&rb).unwrap();
                assert_eq!(ord.cmp(&ra, &ka, &rb, &kb), name_cmp(&ra, &rb, natural));
            }
        }
    }
}
