//! Raw BAM records as `samtools sort` sees them.
//!
//! A record is kept as the bytes htslib's `bam_write1` would write for it (the BAM record without
//! its 4-byte `block_size`). [`from_bam_block`] ports `bam_read1` + `sam_read1_bam`: the same
//! validation, and the same in-memory fix-ups that change what gets written back (a missing
//! read-name NUL is added, the `bin` field is recomputed, a `CG` tag holding a long CIGAR is
//! moved to the end of the aux data).

use crate::index::reg2bin;

pub const BAM_FPAIRED: u16 = 1;
pub const BAM_FUNMAP: u16 = 4;
pub const BAM_FMUNMAP: u16 = 8;
pub const BAM_FREVERSE: u16 = 16;
pub const BAM_FMREVERSE: u16 = 32;
const BAM_CSOFT_CLIP: u32 = 4;
const BAM_CREF_SKIP: u32 = 3;
/// `BAM_CIGAR_TYPE`: bit 1 = consumes query, bit 2 = consumes reference, per op code.
const BAM_CIGAR_TYPE: u32 = 0x3C1A7;
/// `sizeof(bam1_t)` on 64-bit htslib: the per-record overhead `samtools sort` counts against
/// `-m`.
pub const BAM1_T_SIZE: usize = 80;

#[inline]
pub fn le_u32(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

#[inline]
pub fn le_i32(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

#[inline]
fn le_u16(b: &[u8]) -> u16 {
    u16::from_le_bytes([b[0], b[1]])
}

/// Field accessors on a raw record (the bytes after `block_size`; at least 32 long).
pub trait RawRecord {
    fn bytes(&self) -> &[u8];

    #[inline]
    fn tid(&self) -> i32 {
        le_i32(&self.bytes()[0..])
    }
    #[inline]
    fn pos(&self) -> i32 {
        le_i32(&self.bytes()[4..])
    }
    /// `l_read_name`; 0 stands for 256, the length `bam_read1` gives an unterminated
    /// 255-character name (only `bam_write1` refuses it).
    #[inline]
    fn l_read_name(&self) -> usize {
        match self.bytes()[8] {
            0 => 256,
            n => n as usize,
        }
    }
    #[inline]
    fn n_cigar(&self) -> usize {
        le_u16(&self.bytes()[12..]) as usize
    }
    #[inline]
    fn flag(&self) -> u16 {
        le_u16(&self.bytes()[14..])
    }
    #[inline]
    fn l_seq(&self) -> usize {
        le_u32(&self.bytes()[16..]) as usize
    }
    #[inline]
    fn mtid(&self) -> i32 {
        le_i32(&self.bytes()[20..])
    }
    #[inline]
    fn mpos(&self) -> i32 {
        le_i32(&self.bytes()[24..])
    }
    #[inline]
    fn is_rev(&self) -> bool {
        self.flag() & BAM_FREVERSE != 0
    }
    /// `bam_get_qname` as a C string (up to the first NUL).
    #[inline]
    fn qname(&self) -> &[u8] {
        let b = self.bytes();
        let q = &b[32..32 + self.l_read_name()];
        match memchr0(q) {
            Some(i) => &q[..i],
            None => q,
        }
    }
    #[inline]
    fn cigar_bytes(&self) -> &[u8] {
        let s = 32 + self.l_read_name();
        &self.bytes()[s..s + 4 * self.n_cigar()]
    }
    /// The aux data (after the qualities).
    #[inline]
    fn aux(&self) -> &[u8] {
        let l = self.l_seq();
        let s = 32 + self.l_read_name() + 4 * self.n_cigar() + l.div_ceil(2) + l;
        let b = self.bytes();
        &b[s.min(b.len())..]
    }
}

impl RawRecord for [u8] {
    #[inline]
    fn bytes(&self) -> &[u8] {
        self
    }
}

#[inline]
fn memchr0(s: &[u8]) -> Option<usize> {
    s.iter().position(|&b| b == 0)
}

fn cigar_type(c: u32) -> u32 {
    (BAM_CIGAR_TYPE >> ((c & 0xf) << 1)) & 3
}

/// `bam_cigar2rqlens`
pub fn cigar_lens(cigar: impl Iterator<Item = u32>) -> (i64, i64) {
    let (mut r, mut q) = (0i64, 0i64);
    for c in cigar {
        let t = cigar_type(c);
        let l = (c >> 4) as i64;
        if t & 1 != 0 {
            q += l;
        }
        if t & 2 != 0 {
            r += l;
        }
    }
    (r, q)
}

fn ops(b: &[u8]) -> impl Iterator<Item = u32> + '_ {
    b.as_chunks::<4>().0.iter().map(|c| u32::from_le_bytes(*c))
}

/// `aux_type2size`
fn aux_type2size(t: u8) -> usize {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => t as usize,
        _ => 0,
    }
}

/// htslib `skip_aux`: `s` indexes the type byte; returns the index after the value, `None` when
/// the data is bad.
pub fn skip_aux(aux: &[u8], s: usize) -> Option<usize> {
    let end = aux.len();
    if s >= end {
        return Some(end);
    }
    let size = aux_type2size(aux[s]);
    let s = s + 1;
    match size {
        0x5a | 0x48 => Some(match memchr0(&aux[s..]) {
            Some(i) => s + i + 1,
            None => end,
        }),
        0x42 => {
            if end - s < 5 {
                return None;
            }
            let size = aux_type2size(aux[s]);
            let n = le_u32(&aux[s + 1..]);
            let s = s + 5;
            // `size * n` is computed in 32 bits (and wraps).
            let bytes = (size as u32).wrapping_mul(n) as usize;
            if size == 0 || end - s < bytes {
                return None;
            }
            Some(s + bytes)
        }
        0 => None,
        size => {
            if end - s < size {
                return None;
            }
            Some(s + size)
        }
    }
}

/// `bam_aux_get`: `Ok(Some(i))` with `aux[i]` the type byte, `Ok(None)` when absent, `Err` for
/// corrupted aux data.
pub fn aux_get(aux: &[u8], tag: [u8; 2]) -> Result<Option<usize>, CorruptAux> {
    let mut s = 0usize;
    while aux.len().saturating_sub(s) >= 3 {
        if aux[s] == tag[0] && aux[s + 1] == tag[1] {
            let e = skip_aux(aux, s + 2).ok_or(CorruptAux)?;
            if (aux[s + 2] == b'Z' || aux[s + 2] == b'H') && aux[e - 1] != 0 {
                return Err(CorruptAux);
            }
            return Ok(Some(s + 2));
        }
        s = skip_aux(aux, s + 2).ok_or(CorruptAux)?;
    }
    Ok(None)
}

/// The htslib function that logs "Corrupted aux data" when [`aux_get`] fails on `aux`:
/// `bam_aux_get` for a damaged value of the wanted tag, `bam_aux_next` for one it walks past.
pub fn aux_get_fail_site(aux: &[u8], tag: [u8; 2]) -> &'static str {
    let mut s = 0usize;
    while aux.len().saturating_sub(s) >= 3 {
        if aux[s] == tag[0] && aux[s + 1] == tag[1] {
            return "bam_aux_get";
        }
        match skip_aux(aux, s + 2) {
            Some(n) => s = n,
            None => return "bam_aux_next",
        }
    }
    "bam_aux_next"
}

/// Corrupted aux data (`bam_aux_get` fails with `EINVAL`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CorruptAux;

/// `bam_aux2i`
pub fn aux2i(v: &[u8]) -> i64 {
    match v[0] {
        b'c' => v[1] as i8 as i64,
        b'C' => v[1] as i64,
        b's' => i16::from_le_bytes([v[1], v[2]]) as i64,
        b'S' => u16::from_le_bytes([v[1], v[2]]) as i64,
        b'i' => le_i32(&v[1..]) as i64,
        b'I' => le_u32(&v[1..]) as i64,
        _ => 0,
    }
}

/// `bam_aux2f`
pub fn aux2f(v: &[u8]) -> f64 {
    match v[0] {
        b'd' => f64::from_le_bytes(v[1..9].try_into().unwrap_or([0; 8])),
        b'f' => f32::from_le_bytes([v[1], v[2], v[3], v[4]]) as f64,
        _ => aux2i(v) as f64,
    }
}

/// `bam_aux2A`
pub fn aux2a(v: &[u8]) -> u8 {
    if v[0] == b'A' { v[1] } else { 0 }
}

/// `bam_aux2Z`: the string (without NUL) for `Z`/`H` values, `None` otherwise.
pub fn aux2z(v: &[u8]) -> Option<&[u8]> {
    if v[0] == b'Z' || v[0] == b'H' {
        let s = &v[1..];
        Some(match memchr0(s) {
            Some(i) => &s[..i],
            None => s,
        })
    } else {
        None
    }
}

/// The CIGAR htslib holds in memory: the one in the record, or the `CG` tag's when
/// `bam_tag2cigar` would move it (a `<l_seq>S<n>N` placeholder plus `CG:B,I`).
pub fn real_cigar(rec: &[u8]) -> RealCigar<'_> {
    if let Some((_, arr)) = cg_cigar(rec) {
        return RealCigar(arr);
    }
    RealCigar(rec.cigar_bytes())
}

pub struct RealCigar<'a>(pub(crate) &'a [u8]);

impl<'a> RealCigar<'a> {
    pub fn ops(&self) -> impl DoubleEndedIterator<Item = u32> + ExactSizeIterator + 'a {
        self.0
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
    }
}

/// `bam_tag2cigar`'s test: `Some((index of the CG type byte in aux, real CIGAR bytes))`.
pub(crate) fn cg_cigar(rec: &[u8]) -> Option<(usize, &[u8])> {
    cg_lookup(rec).ok().flatten()
}

/// Whether `rec` stores its real CIGAR in a `CG:B,I` aux tag (SAMv1 §4.2.2).
pub fn has_cg_cigar(rec: &[u8]) -> bool {
    cg_cigar(rec).is_some()
}

/// [`cg_cigar`], with `Err` where `bam_tag2cigar` fails: the CIGAR looks like a placeholder
/// and the aux data is corrupted.
#[inline]
fn cg_lookup(rec: &[u8]) -> Result<Option<(usize, &[u8])>, CorruptAux> {
    // Almost every record fails this first test; keep it cheap and inlined.
    let n_cigar = rec.n_cigar();
    let l_seq = rec.l_seq() as u32;
    let at = 32 + rec.l_read_name();
    let first = match rec.get(at..at + 4) {
        Some(c) if n_cigar > 0 => u32::from_le_bytes(c.try_into().expect("4 bytes")),
        _ => return Ok(None),
    };
    if first != BAM_CSOFT_CLIP | (l_seq << 4) {
        return Ok(None);
    }
    cg_lookup_slow(rec, n_cigar)
}

#[inline(never)]
fn cg_lookup_slow(rec: &[u8], n_cigar: usize) -> Result<Option<(usize, &[u8])>, CorruptAux> {
    if rec.tid() < 0 || rec.pos() < 0 {
        return Ok(None);
    }
    let aux = rec.aux();
    let Some(s) = aux_get(aux, *b"CG")? else {
        return Ok(None);
    };
    if aux[s] != b'B' || !(aux[s + 1] == b'I' || aux[s + 1] == b'i') {
        return Ok(None);
    }
    let cg_len = le_u32(&aux[s + 2..]) as usize;
    if cg_len < n_cigar || cg_len >= 1 << 29 {
        return Ok(None);
    }
    Ok(Some((s, &aux[s + 6..s + 6 + 4 * cg_len])))
}

/// `bam_endpos`
pub fn endpos(rec: &[u8]) -> i64 {
    let rlen = if rec.flag() & BAM_FUNMAP != 0 {
        0
    } else {
        cigar_lens(real_cigar(rec).ops()).0
    };
    rec.pos() as i64 + if rlen == 0 { 1 } else { rlen }
}

/// Why a record could not be read (all are `bam_read1`/`sam_read1` failures: samtools sort
/// reports "truncated file").
#[derive(Debug)]
pub struct ReadError(pub String);

impl ReadError {
    /// A reader's error, as the line the command prints before its own: none (an empty
    /// message) when the reader logged htslib's messages already (a CRAM reference that cannot
    /// be loaded, a SAM line that failed to parse).
    pub fn io(e: &std::io::Error) -> Self {
        if crate::hts_log::already_logged(e) {
            Self(String::new())
        } else {
            Self(e.to_string())
        }
    }

    /// Print the message (if any) on its own line.
    pub fn print(&self) {
        if !self.0.is_empty() {
            eprintln!("{}", self.0);
        }
    }
}

/// Port of `bam_read1` (+ the reference-range check in `sam_read1_bam`) on one record body
/// (`block_size` bytes, already read). `rec` is rewritten in place into what `bam_write1` writes.
pub fn from_bam_block(rec: &mut Vec<u8>, n_targets: i32) -> Result<(), ReadError> {
    let corrupt = || ReadError("[E::bam_read1] Corrupted BAM record".into());
    let block_len = rec.len();
    if block_len < 32 {
        return Err(corrupt());
    }
    let tid = le_i32(&rec[0..]);
    let pos = le_i32(&rec[4..]);
    let mut l_qname = rec[8] as usize;
    let flag = le_u16(&rec[14..]);
    let n_cigar = le_u16(&rec[12..]) as usize;
    let l_qseq = le_i32(&rec[16..]);
    let mtid = le_i32(&rec[20..]);
    let l_extranul = (4 - l_qname % 4) % 4;
    let new_l_data = (block_len - 32) + l_extranul;
    if new_l_data > i32::MAX as usize || l_qseq < 0 || l_qname < 1 {
        return Err(corrupt());
    }
    let l_qseq = l_qseq as usize;
    if (n_cigar << 2) + l_qname + l_extranul + l_qseq.div_ceil(2) + l_qseq > new_l_data {
        return Err(corrupt());
    }
    if rec[32 + l_qname - 1] != 0 {
        // fixup_missing_qname_nul: the name gets a NUL; it is written back one byte longer.
        // A 255-character name becomes 256 bytes, stored as 0 (see `l_read_name`): SAM output
        // prints it, `bam_write1` refuses it.
        rec.insert(32 + l_qname, 0);
        l_qname += 1;
        rec[8] = l_qname as u8;
    }

    // bam_tag2cigar(b, 0, 0)
    let mut converted = false;
    let cg = cg_lookup(rec).map_err(|CorruptAux| {
        // bam_aux_get fails (not just "no CG tag"): bam_read1 returns -4.
        ReadError(format!(
            "[E::bam_aux_next] Corrupted aux data for read {} flag {flag}",
            String::from_utf8_lossy(rec.qname())
        ))
    })?;
    if let Some((cg_at, arr)) = cg {
        let real: Vec<u8> = arr.to_vec();
        let real_n = real.len() / 4;
        let aux_start = rec.len() - rec.aux().len();
        let cg_tag = aux_start + cg_at - 2;
        let cg_end = cg_at + 6 + real.len() + aux_start;
        if l_qseq != 0 {
            let (_, ql) = cigar_lens(ops(&real));
            if ql != l_qseq as i64 {
                return Err(ReadError(
                    "[E::bam_tag2cigar] CIGAR and query sequence are of different length".into(),
                ));
            }
        }
        let mut out = Vec::with_capacity(rec.len());
        let cig_start = 32 + l_qname;
        out.extend_from_slice(&rec[..cig_start]);
        let rlen = cigar_lens(ops(&real)).0;
        if real_n > 0xffff {
            // bam_write1: placeholder CIGAR, data, then CG:B,I with the real CIGAR at the end.
            if rlen >= 1 << 28 {
                return Err(ReadError(format!(
                    "[E::bam_write1] Record {} with {real_n} CIGAR ops and ref length {rlen} \
                     cannot be written in BAM.  Try writing SAM or CRAM instead.",
                    String::from_utf8_lossy(rec.qname())
                )));
            }
            out.extend_from_slice(&((l_qseq as u32) << 4 | BAM_CSOFT_CLIP).to_le_bytes());
            out.extend_from_slice(&((rlen as u32) << 4 | BAM_CREF_SKIP).to_le_bytes());
            out.extend_from_slice(&rec[cig_start + 4 * n_cigar..cg_tag]);
            out.extend_from_slice(&rec[cg_end..]);
            out.extend_from_slice(b"CGBI");
            out.extend_from_slice(&(real_n as u32).to_le_bytes());
            out.extend_from_slice(&real);
            out[12..14].copy_from_slice(&2u16.to_le_bytes());
        } else {
            out.extend_from_slice(&real);
            out.extend_from_slice(&rec[cig_start + 4 * n_cigar..cg_tag]);
            out.extend_from_slice(&rec[cg_end..]);
            out[12..14].copy_from_slice(&(real_n as u16).to_le_bytes());
        }
        *rec = out;
        converted = true;
    }

    // Unconverted records have no CG CIGAR (`cg_lookup` found none above).
    let cigar = if converted {
        real_cigar(rec)
    } else {
        RealCigar(rec.cigar_bytes())
    };
    if cigar.ops().len() > 0 {
        // Recompute "bin" and check CIGAR-qlen consistency.
        let (rlen, qlen) = cigar_lens(cigar.ops());
        let r = if flag & BAM_FUNMAP != 0 || rlen == 0 {
            1
        } else {
            rlen
        };
        let bin = reg2bin(pos as i64, pos as i64 + r, 14, 5) as u16;
        if !converted && l_qseq > 0 && flag & BAM_FUNMAP == 0 && qlen != l_qseq as i64 {
            return Err(ReadError(format!(
                "[E::bam_read1] CIGAR and query sequence lengths differ for {}",
                String::from_utf8_lossy(rec.qname())
            )));
        }
        rec[10..12].copy_from_slice(&bin.to_le_bytes());
    }
    if tid >= n_targets || tid < -1 || mtid >= n_targets || mtid < -1 {
        return Err(ReadError("[E::sam_read1] Reference ID out of range".into()));
    }
    Ok(())
}

/// [`from_bam_block`] for a record [`crate::samfast`] built, which has a NUL-terminated name, no
/// `CG` tag, reference ids from the header and a CIGAR that agrees with SEQ: only the bin is
/// recomputed (htslib's, which differs from noodles' for an unmapped or unplaced record).
pub fn from_fast_block(rec: &mut [u8]) {
    let cigar = RealCigar(rec.cigar_bytes());
    if cigar.ops().len() > 0 {
        let (rlen, _) = cigar_lens(cigar.ops());
        let flag = le_u16(&rec[14..]);
        let pos = le_i32(&rec[4..]) as i64;
        let r = if flag & BAM_FUNMAP != 0 || rlen == 0 {
            1
        } else {
            rlen
        };
        let bin = reg2bin(pos, pos + r, 14, 5) as u16;
        rec[10..12].copy_from_slice(&bin.to_le_bytes());
    }
}

/// htslib's in-memory `bam1_t::l_data` for a record in written form (read name padded to a
/// multiple of 4, a long CIGAR inline instead of in `CG`): what `samtools sort -m` counts.
pub fn mem_l_data(rec: &[u8]) -> usize {
    let l_qname = rec.l_read_name();
    let extranul = (4 - l_qname % 4) % 4;
    let mut l = rec.len() - 32 + extranul;
    if let Some((_, arr)) = cg_cigar(rec) {
        let real_n = arr.len() / 4;
        l = l - 4 * rec.n_cigar() + 4 * real_n - (8 + 4 * real_n);
    }
    l
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(name: &[u8], cigar: &[u32], l_seq: usize, aux: &[u8]) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(&10i32.to_le_bytes());
        r.push(name.len() as u8);
        r.push(60);
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&(l_seq as u32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name);
        for c in cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        r.extend(std::iter::repeat_n(0x11, l_seq.div_ceil(2)));
        r.extend(std::iter::repeat_n(30, l_seq));
        r.extend_from_slice(aux);
        r
    }

    #[test]
    fn missing_nul_and_bin() {
        let mut r = rec(b"abc", &[4 << 4], 4, b"");
        from_bam_block(&mut r, 1).unwrap();
        assert_eq!(r.qname(), b"abc");
        assert_eq!(r.l_read_name(), 4);
        assert_eq!(le_u16(&r[10..]), reg2bin(10, 14, 14, 5) as u16);
    }

    #[test]
    fn cg_moves_to_end() {
        let mut aux = b"XAZhi\0CGBI".to_vec();
        aux.extend_from_slice(&3u32.to_le_bytes());
        for c in [2u32 << 4, 1 << 4 | 1, 1 << 4] {
            aux.extend_from_slice(&c.to_le_bytes());
        }
        aux.extend_from_slice(b"NMi\x01\0\0\0");
        let mut r = rec(b"q\0", &[4 << 4 | 4, 3 << 4 | 3], 4, &aux);
        from_bam_block(&mut r, 1).unwrap();
        assert_eq!(r.n_cigar(), 3);
        assert_eq!(r.aux(), b"XAZhi\0NMi\x01\0\0\0");
        assert_eq!(endpos(&r), 10 + 3);
    }

    #[test]
    fn aux_lookup() {
        let aux = b"XAZhi\0YBBc\x02\0\0\0\x01\x02ZZi\x05\0\0\0";
        assert_eq!(aux_get(aux, *b"ZZ").unwrap(), Some(18));
        assert_eq!(aux2i(&aux[18..]), 5);
        assert_eq!(aux_get(aux, *b"QQ").unwrap(), None);
        assert!(aux_get(b"XAZhi", *b"XA").is_err());
        assert_eq!(aux2z(&aux[2..]), Some(&b"hi"[..]));
    }

    #[test]
    fn b_array_size_wraps_in_32_bits() {
        // 4 * 0x40000001 wraps to 4 in htslib's skip_aux.
        let mut aux = b"XBBI".to_vec();
        aux.extend_from_slice(&0x4000_0001u32.to_le_bytes());
        aux.extend_from_slice(&[1, 2, 3, 4]);
        aux.extend_from_slice(b"XIi\x09\0\0\0");
        let i = aux_get(&aux, *b"XI").unwrap().unwrap();
        assert_eq!(aux2i(&aux[i..]), 9);
    }

    #[test]
    fn unterminated_255_char_name() {
        let name = [b'n'; 255];
        let mut r = rec(&name, &[4 << 4], 4, b"XIi\x01\0\0\0");
        from_bam_block(&mut r, 1).unwrap();
        assert_eq!(r.l_read_name(), 256);
        assert_eq!(r.qname(), &name[..]);
        assert_eq!(aux_get(r.aux(), *b"XI").unwrap(), Some(2));
        assert_eq!(mem_l_data(&r), r.len() - 32);
    }

    #[test]
    fn corrupt_aux_with_cg_like_cigar_fails() {
        // <l_seq>S looks like a CG placeholder, so bam_tag2cigar looks for CG and fails.
        let mut r = rec(b"a\0", &[4 << 4 | 4], 4, b"XXq\x01\x02\x03");
        assert!(from_bam_block(&mut r, 1).is_err());
        // Any other CIGAR: the aux data is not looked at.
        let mut r = rec(b"a\0", &[4 << 4], 4, b"XXq\x01\x02\x03");
        assert!(from_bam_block(&mut r, 1).is_ok());
    }
}
