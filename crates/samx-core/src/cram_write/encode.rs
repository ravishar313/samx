//! One CRAM 3.x container from raw BAM records.
//!
//! What a record decodes to depends on what the encoder chose to store, so the per-record logic
//! is a port of htslib 1.25 `process_one_read` / `cram_encode_aux` (`cram/cram_encode.c`):
//! which MD/NM tags are dropped (htslib's decoder regenerates them, at the end of the tags),
//! `RG:Z` moving to the RG data series, the `cF` tag of embedded-consensus mode, flags limited
//! to 12 bits, `*` sequences stored as N-runs of the query length with 0xFF qualities, the
//! feature codes per CIGAR operation (and their quirks past the reference end), and the errors.
//! How it is stored is samx's own: every data series in its own external block, records always
//! "detached" (mate fields stored as htslib's decoder rebuilds them for the pairs htslib would
//! attach, see `mates`), and fixed codecs per block instead of htslib's trial compression.

use std::collections::HashMap;
use std::sync::Arc;

use super::fmt::{
    self, ContainerHeader, content_type, method, put_block, put_container_header, put_itf8,
    put_ltf8,
};
use super::mates::{self, Link, MateIn, MateOut};
use crate::sort::record::{RawRecord, aux_get, cg_cigar};

/// Data series and their external block content ids.
pub(super) mod ds {
    pub const BF: usize = 1;
    pub const CF: usize = 2;
    pub const RI: usize = 3;
    pub const RL: usize = 4;
    pub const AP: usize = 5;
    pub const RG: usize = 6;
    pub const RN: usize = 7;
    pub const MF: usize = 8;
    pub const NS: usize = 9;
    pub const NP: usize = 10;
    pub const TS: usize = 11;
    pub const NF: usize = 12;
    pub const TL: usize = 13;
    pub const FN: usize = 14;
    pub const FC: usize = 15;
    pub const FP: usize = 16;
    pub const DL: usize = 17;
    pub const BB: usize = 18;
    pub const BB_LEN: usize = 19;
    pub const BS: usize = 20;
    pub const IN: usize = 21;
    pub const RS: usize = 22;
    pub const PD: usize = 23;
    pub const HC: usize = 24;
    pub const SC: usize = 25;
    pub const MQ: usize = 26;
    pub const BA: usize = 27;
    pub const QS: usize = 28;
    pub const N: usize = 29;
}

/// Content id of an embedded reference block (clear of the series and of tag keys).
const EMBED_ID: i32 = 30;

const BAM_FUNMAP: u16 = 4;
const BAM_FMUNMAP: u16 = 8;
const BAM_FMREVERSE: u16 = 32;

const CF_PRESERVE_QUAL: i32 = 1;
const CF_DETACHED: i32 = 2;
const CF_MATE_DOWNSTREAM: i32 = 4;
const CF_NO_SEQ: i32 = 8;

const SEQ_NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// `CRAM_SUBST_MATRIX`: for reference A, C, G, T, N, the base of substitution codes 0-3.
const SUBST_MATRIX: &[u8; 20] = b"CGTNGTANCATNGCANACGT";

/// Encoder settings (htslib `cram_fd` fields set from `--output-fmt-option`).
#[derive(Clone, Debug)]
pub struct EncOpts {
    /// CRAM major version (2 or 3).
    pub major: u8,
    /// CRAM minor version (0 or 1).
    pub minor: u8,
    pub level: i32,
    pub use_bzip2: bool,
    pub use_lzma: bool,
    pub use_rans: bool,
    pub use_tok: bool,
    pub use_fqz: bool,
    pub use_arith: bool,
    pub store_md: bool,
    pub store_nm: bool,
    pub ap_delta: bool,
    /// `lossy_names`: attached reads lose their names (also `tlen_approx`, `tlen_zero`).
    pub lossy_names: i32,
}

impl EncOpts {
    /// htslib's `CRAM_ge31`: the 3.1 codecs and unmapped-slice layout.
    pub fn ge31(&self) -> bool {
        self.major > 3 || (self.major == 3 && self.minor >= 1)
    }
}

/// How a container treats the reference.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum RefMode {
    /// Bases are stored as differences to the external reference.
    Ref,
    /// No reference: every base is stored (`no_ref`).
    NoRef,
    /// The reference is stored in the slice (`embed_ref=1`).
    Embed,
    /// A consensus made from the reads is stored in the slice (`embed_ref=2`).
    Consensus,
}

/// What every container shares.
pub(super) struct Shared {
    pub opts: EncOpts,
    /// `@RG` ID -> index in header order (`sam_hrecs_find_rg`).
    pub rg: HashMap<Vec<u8>, i32>,
}

/// A container's worth of records, ready to encode.
pub(super) struct Job {
    pub data: Vec<u8>,
    /// End offset of each record in `data`.
    pub ends: Vec<usize>,
    /// Records per slice.
    pub slices: Vec<usize>,
    pub record_counter: i64,
    pub multi: bool,
    pub mode: RefMode,
    /// Uppercase reference sequences by reference id (those the records need).
    pub refs: Vec<(i32, Arc<Vec<u8>>)>,
    /// `RefMode::Consensus`: each slice's consensus.
    pub cons: Vec<Consensus>,
}

/// Where a slice ended up (for the `.crai`).
#[derive(Clone, Debug)]
pub(super) struct SliceInfo {
    pub ref_id: i32,
    pub start: i64,
    pub span: i64,
    /// Offset of the slice from the end of the container header (its landmark).
    pub landmark: usize,
    pub size: usize,
    /// Multi-reference slices: `(ref id, first start, last end)` per reference, in order of
    /// first appearance.
    pub per_ref: Vec<(i32, i64, i64)>,
    /// Multi-reference slices with a record before the previous one of the same reference
    /// (`cram_index_build_multiref` fails there): how many `per_ref` lines it writes first.
    pub unsorted: Option<usize>,
}

pub(super) struct Encoded {
    pub bytes: Vec<u8>,
    pub slices: Vec<SliceInfo>,
    /// htslib's warnings while encoding, in record order; the writer prints them in container
    /// order so stderr matches a single-threaded run.
    pub warnings: Vec<String>,
}

#[derive(Debug)]
pub struct EncodeError(pub String);

impl std::fmt::Display for EncodeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}

fn err<T>(m: impl Into<String>) -> Result<T, EncodeError> {
    Err(EncodeError(m.into()))
}

/// htslib `cram_sub_matrix`: `[ref & 0x1f][base & 0x1f]` -> substitution code.
fn sub_matrix() -> [[u8; 32]; 32] {
    let mut m = [[4u8; 32]; 32];
    for row in m.iter_mut() {
        row[(b'A' & 0x1f) as usize] = 0;
        row[(b'C' & 0x1f) as usize] = 1;
        row[(b'G' & 0x1f) as usize] = 2;
        row[(b'T' & 0x1f) as usize] = 3;
        row[(b'N' & 0x1f) as usize] = 4;
    }
    for i in (0..20).step_by(4) {
        let r = (b"ACGTN"[i >> 2] & 0x1f) as usize;
        m[r][..20].fill(3);
        for k in 0..4 {
            m[r][(SUBST_MATRIX[i + k] & 0x1f) as usize] = k as u8;
        }
    }
    m
}

/// `L2`: A/C/G/T (either case) -> 0-3, N/n -> 4, anything else 5.
fn l2(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' => 3,
        b'N' | b'n' => 4,
        _ => 5,
    }
}

/// The compression header's substitution matrix bytes (one per reference base, the 2-bit code
/// of each other base in ACGTN order).
fn sm_bytes() -> [u8; 5] {
    let mut out = [0u8; 5];
    for (r, rb) in b"ACGTN".iter().enumerate() {
        let others: Vec<u8> = b"ACGTN".iter().copied().filter(|b| b != rb).collect();
        let mut byte = 0u8;
        for (k, &code_base) in SUBST_MATRIX[r * 4..r * 4 + 4].iter().enumerate() {
            let pos = others.iter().position(|&b| b == code_base).expect("ACGTN");
            byte |= (k as u8) << (6 - 2 * pos);
        }
        out[r] = byte;
    }
    out
}

/// Container-level state: the tag dictionary and the tag keys in use.
#[derive(Default)]
struct Dict {
    td: Vec<Vec<u8>>,
    td_map: HashMap<Vec<u8>, i32>,
    /// Tag keys (`c1 << 16 | c2 << 8 | type`) in first-use order.
    keys: Vec<u32>,
    key_set: HashMap<u32, ()>,
}

/// One slice's blocks.
struct SliceBuf {
    ds: Vec<Vec<u8>>,
    /// Read lengths (RL), for fqzcomp.
    rls: Vec<usize>,
    tags: Vec<(u32, Vec<u8>)>,
    tag_idx: HashMap<u32, usize>,
}

impl SliceBuf {
    fn new() -> Self {
        Self {
            ds: vec![Vec::new(); ds::N],
            rls: Vec::new(),
            tags: Vec::new(),
            tag_idx: HashMap::new(),
        }
    }
    #[inline]
    fn int(&mut self, s: usize, v: i32) {
        put_itf8(&mut self.ds[s], v);
    }
    #[inline]
    fn byte(&mut self, s: usize, v: u8) {
        self.ds[s].push(v);
    }
    fn tag(&mut self, key: u32) -> &mut Vec<u8> {
        let i = *self.tag_idx.entry(key).or_insert_with(|| {
            self.tags.push((key, Vec::new()));
            self.tags.len() - 1
        });
        &mut self.tags[i].1
    }
}

/// Per-record features in progress (positions are 1-based read positions).
struct Feat<'s> {
    buf: &'s mut SliceBuf,
    n: i32,
    prev: i64,
}

impl Feat<'_> {
    fn add(&mut self, code: u8, pos: i64) {
        self.buf.byte(ds::FC, code);
        self.buf.int(ds::FP, (pos - self.prev) as i32);
        self.prev = pos;
        self.n += 1;
    }
}

/// The reference a record is encoded against (htslib `c->ref`, `c->ref_start`, `c->ref_end`):
/// bases from 1-based position `start` on, and the end position htslib compares against.
#[derive(Clone, Copy)]
struct RefView<'a> {
    seq: Option<&'a [u8]>,
    start: i64,
    end: i64,
}

impl<'a> RefView<'a> {
    fn none() -> Self {
        Self {
            seq: None,
            start: 1,
            end: 0,
        }
    }
    fn whole(seq: Option<&'a [u8]>) -> Self {
        Self {
            seq,
            start: 1,
            end: seq.map_or(0, |s| s.len() as i64),
        }
    }
    /// The base at 0-based position `p` (0 where htslib's buffer holds zeroes).
    #[inline]
    fn at(&self, p: i64) -> u8 {
        let i = p - (self.start - 1);
        match self.seq {
            Some(s) if i >= 0 && (i as usize) < s.len() => s[i as usize],
            _ => 0,
        }
    }
}

/// An `embed_ref=2` consensus for one slice (`cram_generate_reference`): `seq[0]` is at 1-based
/// position `start`, and `end` is htslib's `c->ref_end` for it.
#[derive(Clone, Debug)]
pub(super) struct Consensus {
    pub seq: Vec<u8>,
    pub start: i64,
    pub end: i64,
}

/// Per-record results used at slice level.
struct RecOut {
    apos: i64,
    aend: i64,
    /// The decoder's alignment end (no reference clipping).
    aend_dec: i64,
    bases: i64,
    /// `cram_flags` without the mate bits.
    cf: i32,
}

struct Enc<'a> {
    sh: &'a Shared,
    mode: RefMode,
    dict: Dict,
    sub: [[u8; 32]; 32],
    seq: Vec<u8>,
    md: Vec<u8>,
    aux_buf: Vec<u8>,
    warnings: Vec<String>,
    td_line: Vec<u8>,
}

/// `kputuw`
fn put_uint(v: &mut Vec<u8>, n: i64) {
    let mut b = itoa_buf();
    v.extend_from_slice(fmt_u64(&mut b, n.max(0) as u64));
}

fn itoa_buf() -> [u8; 20] {
    [0; 20]
}

fn fmt_u64(buf: &mut [u8; 20], mut n: u64) -> &[u8] {
    let mut i = buf.len();
    loop {
        i -= 1;
        buf[i] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    &buf[i..]
}

/// Bytes of one aux value after its 3-byte key (`None`: unknown type or truncated).
fn aux_value_len(aux: &[u8], at: usize) -> Option<usize> {
    let t = *aux.get(at + 2)?;
    let v = at + 3;
    Some(match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' => aux.get(v..)?.iter().position(|&c| c == 0)? + 1,
        b'B' => {
            let sub = *aux.get(v)?;
            let n = u32::from_le_bytes(aux.get(v + 1..v + 5)?.try_into().ok()?) as usize;
            let sz = match sub {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            5 + n.checked_mul(sz)?
        }
        _ => return None,
    })
}

/// `expected_template_count`: how many reads a template has, for `lossy_names`.
fn expected_template_count(b: &[u8]) -> i32 {
    let mut expected = if b.flag() & 1 != 0 { 2 } else { 1 };
    let aux = b.aux();
    let tc = aux_get(aux, *b"TC").ok().flatten();
    if let Some(v) = tc {
        let n = aux2i_end(aux, v) as i32;
        expected = expected.max(n);
    }
    if tc.is_none() && matches!(aux_get(aux, *b"SA"), Ok(Some(_))) {
        expected = i32::MAX;
    }
    expected
}

/// `bam_aux2i_end` on the value at `v` (type byte first).
fn aux2i_end(aux: &[u8], v: usize) -> i64 {
    let t = aux[v];
    let d = &aux[v + 1..];
    match t {
        b'c' if !d.is_empty() => d[0] as i8 as i64,
        b'C' if !d.is_empty() => d[0] as i64,
        b's' if d.len() >= 2 => i16::from_le_bytes([d[0], d[1]]) as i64,
        b'S' if d.len() >= 2 => u16::from_le_bytes([d[0], d[1]]) as i64,
        b'i' if d.len() >= 4 => i32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i64,
        // htslib returns it as `int`.
        b'I' if d.len() >= 4 => u32::from_le_bytes([d[0], d[1], d[2], d[3]]) as i32 as i64,
        _ => 0,
    }
}

/// The record's CIGAR and aux data as htslib holds them in memory: `bam_tag2cigar` moves a long
/// CIGAR out of `CG:B,I` and deletes the tag.
pub(super) fn cigar_and_aux(rec: &[u8]) -> (Vec<u32>, std::borrow::Cow<'_, [u8]>) {
    if let Some((s, arr)) = cg_cigar(rec) {
        let cigar = arr
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
            .collect();
        let aux = rec.aux();
        // `s` indexes the CG type byte; the tag starts two bytes earlier.
        let tag_start = s - 2;
        let tag_end = s + 6 + arr.len();
        let mut a = aux[..tag_start].to_vec();
        a.extend_from_slice(&aux[tag_end.min(aux.len())..]);
        return (cigar, std::borrow::Cow::Owned(a));
    }
    let cigar = rec
        .cigar_bytes()
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| u32::from_le_bytes(*c))
        .collect();
    (cigar, std::borrow::Cow::Borrowed(rec.aux()))
}

impl<'a> Enc<'a> {
    /// `process_one_read` + `cram_encode_aux` + the record's part of `cram_encode_slice_read`.
    #[allow(clippy::too_many_arguments)]
    fn record(
        &mut self,
        b: &[u8],
        buf: &mut SliceBuf,
        rf: RefView<'_>,
        multi: bool,
        ap_base: &mut i64,
        pos_sorted: bool,
    ) -> Result<RecOut, EncodeError> {
        let no_ref = matches!(self.mode, RefMode::NoRef);
        let flags = b.flag();
        let len = b.l_seq() as i64;
        let (cigar, aux) = cigar_and_aux(b);
        let aux: &[u8] = &aux;
        let has_md = matches!(aux_get(aux, *b"MD"), Ok(Some(_)));
        let has_nm = matches!(aux_get(aux, *b"NM"), Ok(Some(_)));
        let mut verbatim_nm = self.sh.opts.store_nm;
        let mut verbatim_md = self.sh.opts.store_md;
        let mut cf_tag = 0u8;
        if self.mode == RefMode::Consensus {
            cf_tag = if has_md { 0 } else { 1 };
            cf_tag |= if has_nm { 0 } else { 2 };
        }
        let ref_id = b.tid();
        let v3 = self.sh.opts.major >= 3;
        // CRAM 2 without a reference stores every base as a 'B' feature with its quality.
        let mut cram_flags = 0;
        if !no_ref || v3 {
            cram_flags |= CF_PRESERVE_QUAL;
        }
        if len <= 0 && v3 {
            cram_flags |= CF_NO_SEQ;
        }
        let apos = b.pos() as i64 + 1;
        if apos < 0 {
            return err("invalid position");
        }
        // Sequence as bases.
        self.seq.clear();
        let seq_off = 32 + b.l_read_name() + 4 * b.n_cigar();
        let packed = &b[seq_off..seq_off + (len as usize).div_ceil(2)];
        for i in 0..len as usize {
            let nib = (packed[i >> 1] >> (if i & 1 == 0 { 4 } else { 0 })) & 0xf;
            self.seq.push(SEQ_NT16[nib as usize]);
        }
        let qual_off = seq_off + (len as usize).div_ceil(2);
        let qual = &b[qual_off..qual_off + len as usize];
        let seq_at = |s: &[u8], i: i64| -> u8 {
            if i >= 0 && (i as usize) < s.len() {
                s[i as usize]
            } else {
                0
            }
        };

        let ref_end = rf.end;
        let md_track = has_md && rf.seq.is_some() && !no_ref;
        self.md.clear();
        let mut nm: i64 = 0;
        let fake_qual: i64;
        let aend: i64;
        let aend_dec: i64;
        let mut nfeat = 0;

        if flags & BAM_FUNMAP == 0 {
            let mut apos0 = apos - 1;
            let mut spos: i64 = 0;
            let mut md_last = apos0;
            if apos0 < 0 {
                return err("Mapped read with position <= 0 is disallowed");
            }
            let mut f = Feat { buf, n: 0, prev: 0 };
            for &c in &cigar {
                let op = c & 0xf;
                let mut cig_len = (c >> 4) as i64;
                match op {
                    // M, =, X: htslib doesn't trust = and X.
                    0 | 7 | 8 => {
                        let mut l: i64 = 0;
                        if !no_ref && len > 0 {
                            let end = if cig_len + apos0 < ref_end {
                                cig_len
                            } else {
                                ref_end - apos0
                            };
                            if end > len {
                                return err("CIGAR and query sequence are of different length");
                            }
                            while l < end {
                                let sp = seq_at(&self.seq, spos + l);
                                let rp = rf.at(apos0 + l);
                                if rp == b'N' && sp == b'N' {
                                    verbatim_nm = true;
                                    verbatim_md = true;
                                }
                                if rp != sp {
                                    if md_track {
                                        put_uint(&mut self.md, apos0 + l - md_last);
                                        self.md.push(rp);
                                        md_last = apos0 + l + 1;
                                    }
                                    nm += 1;
                                    if sp == 0 {
                                        break;
                                    }
                                    let q = seq_at(qual, spos + l);
                                    self.substitution(&mut f, spos + l, sp, q, rp);
                                }
                                l += 1;
                            }
                            spos += l;
                            apos0 += l;
                        }
                        if l < cig_len && len > 0 {
                            let rem = cig_len - l;
                            if no_ref && !v3 {
                                while l < cig_len && spos < len {
                                    let base = self.seq[spos as usize];
                                    let q = qual[spos as usize];
                                    f.add(b'B', spos + 1);
                                    f.buf.byte(ds::BA, base);
                                    f.buf.byte(ds::QS, q);
                                    l += 1;
                                    spos += 1;
                                }
                            } else if no_ref {
                                // 'b': a run of bases.
                                let n = rem;
                                f.add(b'b', spos + 1);
                                put_itf8(&mut f.buf.ds[ds::BB_LEN], n as i32);
                                for i in 0..n {
                                    let base = seq_at(&self.seq, spos + i);
                                    f.buf.byte(ds::BB, base);
                                }
                                spos += n;
                            } else {
                                // Off the end of the reference.
                                verbatim_nm = true;
                                verbatim_md = true;
                                while l < cig_len && spos < len {
                                    let base = self.seq[spos as usize];
                                    let q = qual[spos as usize];
                                    f.add(b'B', spos + 1);
                                    f.buf.byte(ds::BA, base);
                                    f.buf.byte(ds::QS, q);
                                    l += 1;
                                    spos += 1;
                                }
                            }
                            apos0 += rem;
                        } else if len == 0 {
                            verbatim_nm = true;
                            verbatim_md = true;
                            apos0 += cig_len;
                            spos += cig_len;
                        }
                    }
                    // D
                    2 => {
                        if md_track {
                            put_uint(&mut self.md, apos0 - md_last);
                            if apos0 < ref_end {
                                self.md.push(b'^');
                                let n = (ref_end - apos0).min(cig_len);
                                for p in apos0..apos0 + n {
                                    self.md.push(rf.at(p));
                                }
                            }
                        }
                        nm += cig_len;
                        f.add(b'D', spos + 1);
                        f.buf.int(ds::DL, cig_len as i32);
                        apos0 += cig_len;
                        md_last = apos0;
                    }
                    // N
                    3 => {
                        f.add(b'N', spos + 1);
                        f.buf.int(ds::RS, cig_len as i32);
                        apos0 += cig_len;
                        md_last += cig_len;
                    }
                    // I
                    1 => {
                        if len > 0 && spos + cig_len > len {
                            if len >= spos {
                                cig_len = len - spos;
                            } else {
                                return err("CIGAR and query sequence are of different length");
                            }
                        }
                        if cig_len == 1 {
                            let base = if len > 0 {
                                seq_at(&self.seq, spos)
                            } else {
                                b'N'
                            };
                            f.add(b'i', spos + 1);
                            f.buf.byte(ds::BA, base);
                        } else {
                            f.add(b'I', spos + 1);
                            for i in 0..cig_len {
                                let base = if len > 0 {
                                    seq_at(&self.seq, spos + i)
                                } else {
                                    b'N'
                                };
                                f.buf.byte(ds::IN, base);
                            }
                            f.buf.byte(ds::IN, 0);
                        }
                        if no_ref && cram_flags & CF_PRESERVE_QUAL == 0 && len > 0 {
                            for _ in 0..cig_len {
                                let q = seq_at(qual, spos);
                                f.add(b'Q', spos + 1);
                                f.buf.byte(ds::QS, q);
                                spos += 1;
                            }
                        } else {
                            spos += cig_len;
                        }
                        nm += cig_len;
                    }
                    // S
                    4 => {
                        if len > 0 && spos + cig_len > len {
                            if len >= spos {
                                cig_len = len - spos;
                            } else {
                                return err("CIGAR and query sequence are of different length");
                            }
                        }
                        f.add(b'S', spos + 1);
                        for i in 0..cig_len {
                            let base = if len > 0 {
                                seq_at(&self.seq, spos + i)
                            } else {
                                b'N'
                            };
                            f.buf.byte(ds::SC, base);
                        }
                        f.buf.byte(ds::SC, 0);
                        if no_ref && cram_flags & CF_PRESERVE_QUAL == 0 {
                            for _ in 0..cig_len {
                                let q = if len > 0 { seq_at(qual, spos) } else { 0xff };
                                f.add(b'Q', spos + 1);
                                f.buf.byte(ds::QS, q);
                                spos += 1;
                            }
                        } else {
                            spos += cig_len;
                        }
                    }
                    // H
                    5 => {
                        f.add(b'H', spos + 1);
                        f.buf.int(ds::HC, cig_len as i32);
                    }
                    // P
                    6 => {
                        f.add(b'P', spos + 1);
                        f.buf.int(ds::PD, cig_len as i32);
                    }
                    _ => return err(format!("Unknown CIGAR op code {op}")),
                }
            }
            if len > 0 && spos != len {
                return err("CIGAR and query sequence are of different length");
            }
            fake_qual = spos;
            aend_dec = apos0.max(apos);
            aend = if no_ref {
                apos0
            } else {
                apos0.min(ref_end.max(0))
            };
            nfeat = f.n;
            if md_track {
                put_uint(&mut self.md, apos0 - md_last);
            }
        } else {
            cram_flags |= CF_PRESERVE_QUAL;
            aend = apos.min(ref_end);
            aend_dec = apos;
            for &base in &self.seq {
                buf.byte(ds::BA, base);
            }
            fake_qual = 0;
        }

        // Aux data.
        let rg = self.aux(
            b,
            aux,
            buf,
            flags,
            len,
            no_ref,
            verbatim_md,
            verbatim_nm,
            nm,
            cf_tag,
        )?;

        // Qualities (CRAM_FLAG_PRESERVE_QUAL_SCORES is always set for CRAM 3; CRAM 2 without a
        // reference stored them with the features).
        let rl = if cram_flags & CF_PRESERVE_QUAL == 0 {
            if len == 0 {
                if fake_qual >= 0 {
                    fake_qual
                } else {
                    aend - apos + 1
                }
            } else {
                len
            }
        } else if len == 0 {
            if fake_qual > 0 {
                let q = &mut buf.ds[ds::QS];
                q.resize(q.len() + fake_qual as usize, 0xff);
            }
            fake_qual
        } else {
            buf.ds[ds::QS].extend_from_slice(qual);
            len
        };

        // Record fields in decode order (CF, RN and the mate fields once the slice's mates are
        // known; each series has its own block).
        if multi {
            buf.int(ds::RI, ref_id);
        }
        buf.int(ds::RL, rl as i32);
        buf.rls.push(rl as usize);
        if pos_sorted {
            buf.int(ds::AP, (apos - *ap_base) as i32);
            *ap_base = apos;
        } else {
            buf.int(ds::AP, apos as i32);
        }
        buf.int(ds::RG, rg);
        if flags & BAM_FUNMAP == 0 {
            buf.int(ds::FN, nfeat);
            buf.int(ds::MQ, i32::from(b[9]));
        }
        Ok(RecOut {
            apos,
            aend,
            aend_dec,
            bases: rl,
            cf: cram_flags,
        })
    }

    /// `cram_add_substitution`
    fn substitution(&self, f: &mut Feat<'_>, spos: i64, base: u8, qual: u8, rf: u8) {
        if l2(base) < 4 || (l2(base) < 5 && l2(rf) < 4) {
            f.add(b'X', spos + 1);
            let code = self.sub[(rf & 0x1f) as usize][(base & 0x1f) as usize];
            f.buf.byte(ds::BS, code);
        } else {
            f.add(b'B', spos + 1);
            f.buf.byte(ds::BA, base);
            f.buf.byte(ds::QS, qual);
        }
    }

    /// `cram_encode_aux`: tag values to their blocks, the tag line to the dictionary (TL
    /// series), and the read group (returned, -1 for none).
    #[allow(clippy::too_many_arguments)]
    fn aux(
        &mut self,
        b: &[u8],
        aux_in: &[u8],
        buf: &mut SliceBuf,
        flags: u16,
        len: i64,
        no_ref: bool,
        verbatim_md: bool,
        verbatim_nm: bool,
        nm: i64,
        cf_tag: u8,
    ) -> Result<i32, EncodeError> {
        let aux: &[u8] = if cf_tag != 0 {
            self.aux_buf.clear();
            self.aux_buf.extend_from_slice(aux_in);
            self.aux_buf.extend_from_slice(&[b'c', b'F', b'C', cf_tag]);
            &self.aux_buf
        } else {
            aux_in
        };
        let qname = || String::from_utf8_lossy(b.qname()).into_owned();
        let mut rg = -1;
        self.td_line.clear();
        let mut p = 0usize;
        let mapped = flags & BAM_FUNMAP == 0;
        while p < aux.len() && aux[p] != 0 {
            if aux.len() - p < 4 {
                return err("Corrupted aux data");
            }
            let (c1, c2, t) = (aux[p], aux[p + 1], aux[p + 2]);
            if c1 == b'R' && c2 == b'G' && t == b'Z' {
                let v = p + 3;
                let Some(n) = aux[v..].iter().position(|&c| c == 0) else {
                    return err(format!("Unterminated RG:Z tag for read \"{}\"", qname()));
                };
                // Each RG:Z tag sets the read group, the last one winning: one missing from the
                // header stays a tag and resets it, so a header read group before it is lost
                // (htslib's `cram_encode_aux`).
                if let Some(&id) = self.sh.rg.get(&aux[v..v + n]) {
                    rg = id;
                    p = v + n + 1;
                    continue;
                }
                rg = -1;
                self.warnings.push(format!(
                    "[W::cram_encode_aux] Missing @RG header for RG \"{}\"",
                    String::from_utf8_lossy(&aux[v..v + n])
                ));
            }
            if c1 == b'M' && c2 == b'D' && t == b'Z' && len > 0 && !no_ref && mapped && !verbatim_md
            {
                let v = p + 3;
                let stored = &aux[v..];
                let n = stored.iter().position(|&c| c == 0);
                // strncasecmp(MD, stored, remaining) == 0: equal up to the NUL of either.
                let s = &stored[..n.unwrap_or(stored.len())];
                if !self.md.is_empty() && s.eq_ignore_ascii_case(&self.md) {
                    let Some(n) = n else {
                        return err(format!("Unterminated MD:Z tag for read \"{}\"", qname()));
                    };
                    p = v + n + 1;
                    continue;
                }
            }
            if c1 == b'N' && c2 == b'M' && len > 0 && !no_ref && mapped && !verbatim_nm {
                let nm_ = aux2i_end(aux, p + 2);
                if nm_ == nm {
                    p += match t {
                        b'A' | b'C' | b'c' => 4,
                        b'S' | b's' => 5,
                        b'I' | b'i' | b'f' => 7,
                        _ => return err("[E::cram_encode_aux] Unhandled type code for NM tag"),
                    };
                    continue;
                }
            }
            let key = (u32::from(c1) << 16) | (u32::from(c2) << 8) | u32::from(t);
            self.td_line.extend_from_slice(&[c1, c2, t]);
            let Some(vlen) = aux_value_len(aux, p) else {
                return err(match t {
                    b'Z' | b'H' => format!(
                        "Unterminated {}{}:{} tag for read \"{}\"",
                        c1 as char,
                        c2 as char,
                        t as char,
                        qname()
                    ),
                    b'B' => "Unknown sub-type for aux type 'B'".into(),
                    _ => format!("Unknown aux type '{}'", t as char),
                });
            };
            if t == b'd' {
                return err("[E::cram_encode_aux] Unsupported SAM aux type 'd'");
            }
            let v = p + 3;
            if v + vlen > aux.len() {
                return err("Corrupted aux data");
            }
            if self.dict.key_set.insert(key, ()).is_none() {
                self.dict.keys.push(key);
            }
            let blk = buf.tag(key);
            if matches!(t, b'B' | b'Z' | b'H') {
                put_itf8(blk, vlen as i32);
                blk.extend_from_slice(&aux[v..v + vlen]);
            } else {
                blk.extend_from_slice(&aux[v..v + vlen]);
            }
            p = v + vlen;
        }
        let tl = match self.dict.td_map.get(&self.td_line) {
            Some(&i) => i,
            None => {
                let i = self.dict.td.len() as i32;
                self.dict.td.push(self.td_line.clone());
                self.dict.td_map.insert(self.td_line.clone(), i);
                i
            }
        };
        buf.int(ds::TL, tl);
        Ok(rg)
    }
}

fn le_i32(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

/// Block compression choices (samx's own; htslib picks by trial).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Kind {
    /// ITF8 integers / small symbol alphabets.
    Ints,
    /// Bases.
    Bases,
    Quals,
    Names,
    /// Strings (Z/H tags).
    Text,
    /// Other tag values.
    Binary,
}

fn compress(o: &EncOpts, kind: Kind, src: &[u8], lens: &[usize]) -> (u8, Vec<u8>) {
    use noodles::cram::codecs::samx as codec;
    if o.level == 0 || src.len() < 16 {
        return (method::RAW, src.to_vec());
    }
    let v31 = o.ge31();
    let gz = || fmt::gzip(src, o.level.clamp(1, 12)).map(|d| (method::GZIP, d));
    let order1 = src.len() >= 64;
    let entropy = |o1: bool| -> Option<(u8, Vec<u8>)> {
        if v31 && o.use_arith {
            codec::arith(u8::from(o1), src)
                .ok()
                .map(|d| (method::ARITH, d))
        } else if v31 && o.use_rans {
            Some((method::RANSNX16, super::rans::encode_nx16(o1, src)))
        } else if o.major >= 3 && o.use_rans {
            codec::rans4x8(o1, src).ok().map(|d| (method::RANS4X8, d))
        } else {
            gz()
        }
    };
    let general = || -> Option<(u8, Vec<u8>)> {
        if o.use_lzma {
            codec::lzma(o.level.clamp(0, 9) as u32, src)
                .ok()
                .map(|d| (method::LZMA, d))
        } else if o.use_bzip2 {
            codec::bzip2(o.level.clamp(1, 9) as u32, src)
                .ok()
                .map(|d| (method::BZIP2, d))
        } else {
            gz()
        }
    };
    let r = match kind {
        Kind::Ints => entropy(false),
        Kind::Quals
            if v31 && o.use_fqz && !lens.is_empty() && lens.iter().sum::<usize>() == src.len() =>
        {
            // fqzcomp codes records with qualities only (a zero length breaks its record walk).
            let lens: Vec<usize> = lens.iter().copied().filter(|&l| l > 0).collect();
            (!lens.is_empty())
                .then(|| codec::fqzcomp(&lens, src).ok())
                .flatten()
                .map(|d| (method::FQZCOMP, d))
                .or_else(|| entropy(order1))
        }
        Kind::Bases | Kind::Quals | Kind::Binary => entropy(order1),
        Kind::Names if v31 && o.use_tok => codec::tok3(src)
            .ok()
            .map(|d| (method::TOK3, d))
            .or_else(general),
        Kind::Names | Kind::Text => general(),
    };
    match r {
        Some((m, d)) if d.len() < src.len() => (m, d),
        _ => (method::RAW, src.to_vec()),
    }
}

fn series_kind(s: usize) -> Kind {
    match s {
        ds::BA | ds::BB | ds::IN | ds::SC => Kind::Bases,
        ds::QS => Kind::Quals,
        ds::RN => Kind::Names,
        _ => Kind::Ints,
    }
}

const SERIES_KEYS: [(&[u8; 2], usize); 27] = [
    (b"BF", ds::BF),
    (b"CF", ds::CF),
    (b"RI", ds::RI),
    (b"RL", ds::RL),
    (b"AP", ds::AP),
    (b"RG", ds::RG),
    (b"RN", ds::RN),
    (b"MF", ds::MF),
    (b"NS", ds::NS),
    (b"NP", ds::NP),
    (b"TS", ds::TS),
    (b"NF", ds::NF),
    (b"TL", ds::TL),
    (b"FN", ds::FN),
    (b"FC", ds::FC),
    (b"FP", ds::FP),
    (b"DL", ds::DL),
    (b"BB", ds::BB),
    (b"BS", ds::BS),
    (b"IN", ds::IN),
    (b"RS", ds::RS),
    (b"PD", ds::PD),
    (b"HC", ds::HC),
    (b"SC", ds::SC),
    (b"MQ", ds::MQ),
    (b"BA", ds::BA),
    (b"QS", ds::QS),
];

fn enc_external(out: &mut Vec<u8>, id: i32) {
    put_itf8(out, 1);
    put_itf8(out, fmt::itf8_len(id) as i32);
    put_itf8(out, id);
}

fn enc_huffman_const(out: &mut Vec<u8>, v: i32) {
    let mut p = Vec::new();
    put_itf8(&mut p, 1);
    put_itf8(&mut p, v);
    put_itf8(&mut p, 1);
    put_itf8(&mut p, 0);
    put_itf8(out, 3);
    put_itf8(out, p.len() as i32);
    out.extend_from_slice(&p);
}

fn enc_byte_array_stop(out: &mut Vec<u8>, stop: u8, id: i32) {
    put_itf8(out, 5);
    put_itf8(out, 1 + fmt::itf8_len(id) as i32);
    out.push(stop);
    put_itf8(out, id);
}

fn enc_byte_array_len(out: &mut Vec<u8>, len: &[u8], val: &[u8]) {
    put_itf8(out, 4);
    put_itf8(out, (len.len() + val.len()) as i32);
    out.extend_from_slice(len);
    out.extend_from_slice(val);
}

/// A map (preservation map, encodings): byte size, entry count, entries.
fn put_map(out: &mut Vec<u8>, n: usize, body: &[u8]) {
    let mut inner = Vec::new();
    put_itf8(&mut inner, n as i32);
    inner.extend_from_slice(body);
    put_itf8(out, inner.len() as i32);
    out.extend_from_slice(&inner);
}

/// `v3`: CRAM 3 (CRAM 2 has no BB series).
fn compression_header(dict: &Dict, ap_delta: bool, rr: bool, rn: bool, v3: bool) -> Vec<u8> {
    let mut out = Vec::new();
    // Preservation map.
    let mut pm = Vec::new();
    pm.extend_from_slice(b"RN");
    pm.push(u8::from(rn));
    pm.extend_from_slice(b"AP");
    pm.push(u8::from(ap_delta));
    pm.extend_from_slice(b"RR");
    pm.push(u8::from(rr));
    pm.extend_from_slice(b"SM");
    pm.extend_from_slice(&sm_bytes());
    pm.extend_from_slice(b"TD");
    let mut td = Vec::new();
    for line in &dict.td {
        td.extend_from_slice(line);
        td.push(0);
    }
    put_itf8(&mut pm, td.len() as i32);
    pm.extend_from_slice(&td);
    put_map(&mut out, 5, &pm);

    // Data series encodings.
    let mut de = Vec::new();
    let mut n_series = 0;
    for (key, s) in SERIES_KEYS {
        if s == ds::BB && !v3 {
            continue;
        }
        n_series += 1;
        de.extend_from_slice(key);
        let id = s as i32;
        match s {
            ds::RN => enc_byte_array_stop(&mut de, 0, id),
            ds::IN | ds::SC => enc_byte_array_stop(&mut de, 0, id),
            ds::BB => {
                let mut l = Vec::new();
                enc_external(&mut l, ds::BB_LEN as i32);
                let mut v = Vec::new();
                enc_external(&mut v, id);
                enc_byte_array_len(&mut de, &l, &v);
            }
            _ => enc_external(&mut de, id),
        }
    }
    put_map(&mut out, n_series, &de);

    // Tag encodings.
    let mut te = Vec::new();
    for &key in &dict.keys {
        put_itf8(&mut te, key as i32);
        let id = key as i32;
        match (key & 0xff) as u8 {
            b'B' | b'Z' | b'H' => {
                let mut l = Vec::new();
                enc_external(&mut l, id);
                let mut v = Vec::new();
                enc_external(&mut v, id);
                enc_byte_array_len(&mut te, &l, &v);
            }
            t => {
                let n = match t {
                    b'A' | b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    _ => 4,
                };
                let mut l = Vec::new();
                enc_huffman_const(&mut l, n);
                let mut v = Vec::new();
                enc_external(&mut v, id);
                enc_byte_array_len(&mut te, &l, &v);
            }
        }
    }
    put_map(&mut out, dict.keys.len(), &te);
    out
}

/// Encode a container.
pub(super) fn encode(sh: &Shared, job: &Job) -> Result<Encoded, EncodeError> {
    let mut enc = Enc {
        sh,
        mode: job.mode,
        dict: Dict::default(),
        sub: sub_matrix(),
        seq: Vec::new(),
        md: Vec::new(),
        aux_buf: Vec::new(),
        warnings: Vec::new(),
        td_line: Vec::new(),
    };
    let rec_at = |i: usize| -> &[u8] {
        let s = if i == 0 { 0 } else { job.ends[i - 1] };
        &job.data[s..job.ends[i]]
    };
    let ref_of = |tid: i32| -> Option<&[u8]> {
        job.refs
            .iter()
            .find(|(t, _)| *t == tid)
            .map(|(_, s)| s.as_slice())
    };
    let no_ref = matches!(job.mode, RefMode::NoRef);

    // AP as deltas when every slice's positions are non-decreasing (or pos_delta is set).
    let mut pos_sorted = !job.multi;
    if pos_sorted && !sh.opts.ap_delta {
        let mut i = 0;
        'outer: for &n in &job.slices {
            let mut last = i64::MIN;
            for k in i..i + n {
                let p = rec_at(k).pos() as i64 + 1;
                if p < last {
                    pos_sorted = false;
                    break 'outer;
                }
                last = p;
            }
            i += n;
        }
    }
    // htslib chooses the AP codec from deltas it counts from each slice's first record
    // (`process_one_read`) but writes deltas from the slice header's start. When every counted
    // delta is 0 (each slice's records share its first record's position) the codec is a
    // zero-bit Huffman code and every record decodes at the header's start: 0 for a CRAM 3.1
    // unmapped slice, which so loses its positions.
    let ap_const = pos_sorted && {
        let mut i = 0;
        job.slices.iter().all(|&n| {
            let p0 = rec_at(i).pos();
            let same = (i..i + n).all(|k| rec_at(k).pos() == p0);
            i += n;
            same
        })
    };
    // Multi-reference containers keep using the last reference for unplaced records.
    let first_ref = rec_at(0).tid();
    let mut cur_ref = if no_ref { -1 } else { first_ref };

    struct SliceOut {
        buf: SliceBuf,
        ref_id: i32,
        start: i64,
        span: i64,
        n: usize,
        per_ref: Vec<(i32, i64, i64)>,
        unsorted: Option<usize>,
        embed: Option<Vec<u8>>,
        md5: [u8; 16],
    }
    let mut slices = Vec::with_capacity(job.slices.len());
    let mut base_count: i64 = 0;
    let mut r = 0usize;
    for (si, &n) in job.slices.iter().enumerate() {
        let mut buf = SliceBuf::new();
        let tid0 = rec_at(r).tid();
        // The slice header's start; AP deltas count from it (htslib: the smallest position).
        let mut min_ap = i64::MAX;
        for k in r..r + n {
            min_ap = min_ap.min(rec_at(k).pos() as i64 + 1);
        }
        // CRAM 3.1 writes unmapped slices as -1/0/0; 3.0 keeps the positions.
        let (ref_id, start) = if job.multi {
            (-2, 0)
        } else if tid0 < 0 && sh.opts.ge31() {
            (-1, 0)
        } else {
            (tid0, min_ap)
        };
        // AP deltas count from the slice header's start (`cram_encode_slice`), 0 for a CRAM 3.1
        // unmapped slice. (`process_one_read`'s `s->last_apos`, from the first record, only
        // feeds the codec statistics.)
        let mut ap_base = start;
        let mut last = i64::MIN;
        let mut per_ref: Vec<(i32, i64, i64)> = Vec::new();
        let (mut unsorted, mut last_ref, mut last_pos) = (None, -9i32, -9i64);
        let mut mates: Vec<MateIn<'_>> = Vec::with_capacity(n);
        let mut cfs: Vec<i32> = Vec::with_capacity(n);
        let lossy = sh.opts.lossy_names;
        let discard = if lossy != 0 {
            let t: Vec<(&[u8], i32)> = (r..r + n)
                .map(|k| {
                    let b = rec_at(k);
                    (b.qname(), expected_template_count(b))
                })
                .collect();
            mates::discardable(&t)
        } else {
            Vec::new()
        };
        for k in r..r + n {
            let b = rec_at(k);
            let tid = b.tid();
            if job.multi && !no_ref && tid >= 0 && tid != cur_ref {
                cur_ref = tid;
            }
            let rf = if no_ref {
                RefView::none()
            } else if job.mode == RefMode::Consensus {
                let c = &job.cons[si];
                RefView {
                    seq: Some(&c.seq),
                    start: c.start,
                    end: c.end,
                }
            } else if job.multi {
                RefView::whole(ref_of(cur_ref))
            } else {
                RefView::whole(ref_of(first_ref))
            };
            if ap_const {
                ap_base = b.pos() as i64 + 1;
            }
            let o = enc.record(b, &mut buf, rf, job.multi, &mut ap_base, pos_sorted)?;
            mates.push(MateIn {
                name: b.qname(),
                flags: b.flag(),
                ref_id: tid,
                apos: o.apos,
                aend: o.aend,
                aend_dec: o.aend_dec,
                mate_ref: b.mtid(),
                np: (b.mpos() as i64 + 1).max(0),
                tlen: i64::from(le_i32(&b[28..32])),
                discard: discard.get(k - r).copied().unwrap_or(false),
            });
            cfs.push(o.cf);
            base_count += o.bases;
            last = last.max(o.aend);
            if job.multi {
                // `cram_index_build_multiref`: one entry per run of a reference.
                if unsorted.is_none() && tid == last_ref && o.apos < last_pos {
                    unsorted = Some(per_ref.len() - 1);
                }
                (last_ref, last_pos) = (tid, o.apos);
                match per_ref.last_mut() {
                    Some(e) if e.0 == tid => e.2 = e.2.max(o.aend),
                    _ => per_ref.push((tid, o.apos, o.aend)),
                }
            }
        }
        // CF, RN, BF and the mate fields. Without lossy_names every read is stored detached, with
        // what htslib's decoder makes of the pairs it would attach; with it they are attached
        // (and nameless) as in htslib.
        let att = mates::attach(&mates, lossy);
        for (i, m) in mates.iter().enumerate() {
            if lossy != 0 && att.link[i] != Link::Detached {
                buf.int(ds::BF, i32::from(m.flags & 0xfff));
                if let Link::Downstream(j) = att.link[i] {
                    buf.int(ds::CF, cfs[i] | CF_MATE_DOWNSTREAM);
                    buf.int(ds::NF, (j - i - 1) as i32);
                } else {
                    buf.int(ds::CF, cfs[i]);
                }
                continue;
            }
            buf.int(ds::CF, cfs[i] | CF_DETACHED);
            // Read name, NUL-terminated (`bam_name_len` includes the NUL).
            buf.ds[ds::RN].extend_from_slice(m.name);
            buf.ds[ds::RN].push(0);
            let a = if lossy != 0 { None } else { att.dec[i] };
            let o = a.unwrap_or(MateOut {
                flags: m.flags,
                mate_ref: m.mate_ref,
                np: m.np,
                tlen: m.tlen,
            });
            buf.int(ds::BF, i32::from(o.flags & 0xfff));
            let mut mf = 0;
            if o.flags & BAM_FMUNMAP != 0 {
                mf |= 2;
            }
            if o.flags & BAM_FMREVERSE != 0 {
                mf |= 1;
            }
            buf.int(ds::MF, mf);
            buf.int(ds::NS, o.mate_ref);
            buf.int(ds::NP, o.np as i32);
            buf.int(ds::TS, o.tlen as i32);
        }
        let span = if ref_id >= 0 || (ref_id == -1 && !sh.opts.ge31()) {
            (last - start + 1).max(0)
        } else {
            0
        };
        let mut md5 = [0u8; 16];
        let mut embed = None;
        if ref_id >= 0 && !no_ref && !job.multi {
            // `c->ref + ref_seq_start - c->ref_start`, `ref_seq_span` bytes.
            let (seq, base): (Option<&[u8]>, i64) = if job.mode == RefMode::Consensus {
                let c = &job.cons[si];
                (Some(&c.seq), c.start)
            } else {
                (ref_of(ref_id), 1)
            };
            if let Some(seq) = seq {
                let s0 = (start - base).max(0) as usize;
                let mut part = seq
                    .get(s0..(s0 + span as usize).min(seq.len()))
                    .unwrap_or(&[])
                    .to_vec();
                // htslib reads past what it filled in as zeroes.
                part.resize(span as usize, 0);
                if matches!(job.mode, RefMode::Embed | RefMode::Consensus) && span > 0 {
                    embed = Some(part.clone());
                }
                md5 = noodles::cram::md5::digest(&part);
            }
        }
        slices.push(SliceOut {
            buf,
            ref_id,
            start,
            span,
            n,
            per_ref,
            unsorted,
            embed,
            md5,
        });
        r += n;
    }

    // Compression header.
    let rr = matches!(job.mode, RefMode::Ref);
    let v3 = sh.opts.major >= 3;
    let ch = compression_header(&enc.dict, pos_sorted, rr, sh.opts.lossy_names == 0, v3);
    let mut body = Vec::new();
    put_block(
        &mut body,
        v3,
        method::RAW,
        content_type::COMPRESSION_HEADER,
        0,
        ch.len(),
        &ch,
    );
    let mut landmarks = Vec::with_capacity(slices.len());
    let mut infos = Vec::with_capacity(slices.len());
    let mut n_blocks = 1;
    let mut counter = job.record_counter;
    for s in &slices {
        let landmark = body.len();
        landmarks.push(landmark as i32);
        // External blocks.
        let mut blocks = Vec::new();
        let mut ids = Vec::new();
        let mut n = 1; // core
        for (id, data) in s.buf.ds.iter().enumerate() {
            if data.is_empty() {
                continue;
            }
            let (m, d) = compress(&sh.opts, series_kind(id), data, &s.buf.rls);
            put_block(
                &mut blocks,
                v3,
                m,
                content_type::EXTERNAL,
                id as i32,
                data.len(),
                &d,
            );
            ids.push(id as i32);
            n += 1;
        }
        for (key, data) in &s.buf.tags {
            if data.is_empty() {
                continue;
            }
            let kind = if matches!((key & 0xff) as u8, b'Z' | b'H') {
                Kind::Text
            } else {
                Kind::Binary
            };
            let (m, d) = compress(&sh.opts, kind, data, &[]);
            put_block(
                &mut blocks,
                v3,
                m,
                content_type::EXTERNAL,
                *key as i32,
                data.len(),
                &d,
            );
            ids.push(*key as i32);
            n += 1;
        }
        let mut embed_id = -1;
        if let Some(e) = &s.embed {
            let (m, d) = compress(&sh.opts, Kind::Bases, e, &[]);
            put_block(
                &mut blocks,
                v3,
                m,
                content_type::EXTERNAL,
                EMBED_ID,
                e.len(),
                &d,
            );
            ids.push(EMBED_ID);
            embed_id = EMBED_ID;
            n += 1;
        }
        // Slice header.
        let mut sh_b = Vec::new();
        put_itf8(&mut sh_b, s.ref_id);
        put_itf8(&mut sh_b, s.start as i32);
        put_itf8(&mut sh_b, s.span as i32);
        put_itf8(&mut sh_b, s.n as i32);
        if v3 {
            put_ltf8(&mut sh_b, counter);
        } else {
            put_itf8(&mut sh_b, counter as i32);
        }
        counter += s.n as i64;
        put_itf8(&mut sh_b, n);
        put_itf8(&mut sh_b, ids.len() as i32);
        for id in &ids {
            put_itf8(&mut sh_b, *id);
        }
        put_itf8(&mut sh_b, embed_id);
        sh_b.extend_from_slice(&s.md5);
        put_block(
            &mut body,
            v3,
            method::RAW,
            content_type::SLICE_HEADER,
            0,
            sh_b.len(),
            &sh_b,
        );
        // Core block (empty: every series is external).
        put_block(&mut body, v3, method::RAW, content_type::CORE, 0, 0, &[]);
        body.extend_from_slice(&blocks);
        n_blocks += 1 + n;
        infos.push(SliceInfo {
            ref_id: s.ref_id,
            start: s.start,
            span: s.span,
            landmark,
            size: body.len() - landmark,
            per_ref: s.per_ref.clone(),
            unsorted: s.unsorted,
        });
    }
    let (c_ref, c_start, c_span) = if job.multi {
        (-2, 0, 0)
    } else {
        let s0 = &slices[0];
        let mut span = s0.span;
        for s in &slices[1..] {
            if s.start + s.span > s0.start + span {
                span = s.start + s.span - s0.start;
            }
        }
        (s0.ref_id, s0.start, span)
    };
    let mut out = Vec::with_capacity(body.len() + 64);
    put_container_header(
        &mut out,
        v3,
        &ContainerHeader {
            length: body.len() as i32,
            ref_id: c_ref,
            start: c_start,
            span: c_span,
            n_records: job.ends.len() as i32,
            record_counter: job.record_counter,
            bases: base_count,
            n_blocks,
            landmarks,
        },
    );
    out.extend_from_slice(&body);
    Ok(Encoded {
        bytes: out,
        slices: infos,
        warnings: enc.warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn substitution_matrix_bytes() {
        // Reference A: C->0, G->1, T->2, N->3.
        assert_eq!(sm_bytes()[0], 0b00_01_10_11);
        let m = sub_matrix();
        assert_eq!(m[(b'A' & 0x1f) as usize][(b'C' & 0x1f) as usize], 0);
        assert_eq!(m[(b'C' & 0x1f) as usize][(b'G' & 0x1f) as usize], 0);
        assert_eq!(m[(b'N' & 0x1f) as usize][(b'A' & 0x1f) as usize], 0);
        // Non-ACGTN references keep the natural order.
        assert_eq!(m[(b'R' & 0x1f) as usize][(b'T' & 0x1f) as usize], 3);
    }

    /// fqzcomp over a quality block with reads that have no qualities (fuzz crash: the encoder's
    /// record walk underflowed on a zero length).
    #[test]
    fn fqzcomp_skips_empty_reads() {
        let o = EncOpts {
            major: 3,
            minor: 1,
            level: 5,
            use_bzip2: false,
            use_lzma: false,
            use_rans: true,
            use_tok: true,
            use_fqz: true,
            use_arith: false,
            store_md: false,
            store_nm: false,
            ap_delta: false,
            lossy_names: 0,
        };
        let src: Vec<u8> = (0..40).map(|i| 20 + (i % 7) as u8).collect();
        for lens in [&[0, 20, 0, 20][..], &[20, 20, 0], &[0, 0]] {
            let src = &src[..lens.iter().sum::<usize>()];
            let (_, out) = compress(&o, Kind::Quals, src, lens);
            assert!(!out.is_empty() || src.is_empty());
        }
    }
}
