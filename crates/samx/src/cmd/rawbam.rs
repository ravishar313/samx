//! Editing raw BAM records (the bytes `bam_write1` writes, without `block_size`) the way htslib
//! edits a `bam1_t`: field setters and the `bam_aux_*` family with htslib's placement rules.
//! Shared by `fixmate` and `markdup`.
//!
//! A record whose CIGAR has more than 65535 operations keeps it in a trailing `CG:B,I` tag in the
//! written form, while htslib holds it inline in memory and re-adds `CG` last on writing. Aux
//! edits here go to the end of the written aux data, so [`cg_last`] moves such a `CG` tag back to
//! the end before the record is written.

use samx_core::header::Header;
use samx_core::sort::Input;
use samx_core::sort::record::{RawRecord, ReadError, aux_get, cigar_lens, le_i32, real_cigar};

pub use samx_core::sort::record::{
    BAM_FMREVERSE, BAM_FMUNMAP, BAM_FPAIRED, BAM_FREVERSE, BAM_FUNMAP, CorruptAux, aux2z, endpos,
};

/// `bam_aux2i` on a tag value starting at its type byte; 0 for non-integer types and for a value
/// cut short by the end of the record (htslib's checks reject such tags before reading them).
pub fn aux2i(v: &[u8]) -> i64 {
    let need = match v.first() {
        Some(b'c' | b'C') => 2,
        Some(b's' | b'S') => 3,
        Some(b'i' | b'I') => 5,
        _ => return 0,
    };
    if v.len() < need {
        return 0;
    }
    samx_core::sort::record::aux2i(v)
}

pub const BAM_FPROPER_PAIR: u16 = 2;
pub const BAM_FREAD1: u16 = 64;
pub const BAM_FREAD2: u16 = 128;
pub const BAM_FSECONDARY: u16 = 256;
pub const BAM_FQCFAIL: u16 = 512;
pub const BAM_FDUP: u16 = 1024;
pub const BAM_FSUPPLEMENTARY: u16 = 2048;

pub const BAM_CMATCH: u32 = 0;
pub const BAM_CSOFT_CLIP: u32 = 4;
pub const BAM_CHARD_CLIP: u32 = 5;
pub const BAM_CEQUAL: u32 = 7;
pub const BAM_CDIFF: u32 = 8;

/// `BAM_CIGAR_STR`
pub const CIGAR_STR: &[u8; 16] = b"MIDNSHP=XB??????";

#[inline]
pub fn cigar_type(op: u32) -> u32 {
    (0x3C1A7u32 >> ((op & 0xf) << 1)) & 3
}

pub fn set_i32(rec: &mut [u8], at: usize, v: i32) {
    rec[at..at + 4].copy_from_slice(&v.to_le_bytes());
}

pub fn set_tid(rec: &mut [u8], v: i32) {
    set_i32(rec, 0, v)
}
pub fn set_pos(rec: &mut [u8], v: i32) {
    set_i32(rec, 4, v)
}
pub fn set_mtid(rec: &mut [u8], v: i32) {
    set_i32(rec, 20, v)
}
pub fn set_mpos(rec: &mut [u8], v: i32) {
    set_i32(rec, 24, v)
}
pub fn isize(rec: &[u8]) -> i32 {
    le_i32(&rec[28..])
}
pub fn set_isize(rec: &mut [u8], v: i32) {
    set_i32(rec, 28, v)
}
pub fn mapq(rec: &[u8]) -> u8 {
    rec[9]
}
pub fn set_mapq(rec: &mut [u8], v: u8) {
    rec[9] = v
}
pub fn set_flag(rec: &mut [u8], f: u16) {
    rec[14..16].copy_from_slice(&f.to_le_bytes());
}
pub fn or_flag(rec: &mut [u8], f: u16) {
    let v = rec.flag() | f;
    set_flag(rec, v)
}
pub fn clear_flag(rec: &mut [u8], f: u16) {
    let v = rec.flag() & !f;
    set_flag(rec, v)
}

/// Offset of the CIGAR in the record.
pub fn cigar_off(rec: &[u8]) -> usize {
    32 + rec.l_read_name()
}

/// Offset of the sequence.
pub fn seq_off(rec: &[u8]) -> usize {
    cigar_off(rec) + 4 * rec.n_cigar()
}

/// Offset of the aux data (clamped to the record length).
pub fn aux_off(rec: &[u8]) -> usize {
    rec.len() - rec.aux().len()
}

/// The quality bytes (`bam_get_qual`).
pub fn quals(rec: &[u8]) -> &[u8] {
    let l = rec.l_seq();
    let s = seq_off(rec) + l.div_ceil(2);
    &rec[s.min(rec.len())..(s + l).min(rec.len())]
}

/// `bam_seqi`
pub fn seqi(rec: &[u8], i: usize) -> u8 {
    let b = rec[seq_off(rec) + i / 2];
    if i & 1 == 0 { b >> 4 } else { b & 0xf }
}

/// CIGAR operations as htslib holds them in memory (the `CG` tag's for long CIGARs).
pub fn cigar_ops(rec: &[u8]) -> Vec<u32> {
    real_cigar(rec).ops().collect()
}

/// Replace the record's CIGAR with `ops`, moving the following data.
///
/// Handles the SAMv1 §4.2.2 `CG:B,I` long-CIGAR encoding: removes any existing `CG` tag, and when
/// `ops.len() > 65535` stores the 2-op `<l_seq>S<rlen>N` inline placeholder plus a trailing
/// `CG:B,I` tag.
pub fn set_cigar(rec: &mut Vec<u8>, ops: &[u32]) {
    // Strip only a long-CIGAR backing tag (`CG:B,I` or `CG:B,i`) using a non-logging lookup so a
    // stray non-array `CG` tag is preserved and aux warnings are not emitted from a setter.
    let aoff = aux_off(rec);
    if let Ok(Some(rel)) = aux_get(&rec[aoff..], *b"CG") {
        let s = aoff + rel;
        if s >= 2
            && rec.get(s) == Some(&b'B')
            && matches!(rec.get(s + 1), Some(b'I' | b'i'))
            && let Some(e) = skip_aux(rec, s)
        {
            rec.drain(s - 2..e);
        }
    }
    let s = cigar_off(rec);
    let e = s + 4 * rec.n_cigar();
    if ops.len() > 0xffff {
        let l_qseq = rec.l_seq() as u32;
        let rlen = cigar_lens(ops.iter().copied()).0 as u32;
        let mut placeholder = [0u8; 8];
        placeholder[..4].copy_from_slice(&((l_qseq << 4) | 4).to_le_bytes());
        placeholder[4..8].copy_from_slice(&((rlen << 4) | 3).to_le_bytes());
        rec.splice(s..e, placeholder);
        rec[12..14].copy_from_slice(&2u16.to_le_bytes());
        rec.extend_from_slice(b"CGBI");
        rec.extend_from_slice(&(ops.len() as u32).to_le_bytes());
        for o in ops {
            rec.extend_from_slice(&o.to_le_bytes());
        }
    } else {
        let mut bytes = Vec::with_capacity(ops.len() * 4);
        for o in ops {
            bytes.extend_from_slice(&o.to_le_bytes());
        }
        rec.splice(s..e, bytes);
        rec[12..14].copy_from_slice(&(ops.len() as u16).to_le_bytes());
    }
}

/// `bam_cigar2rlen` of the in-memory CIGAR.
pub fn ref_len(rec: &[u8]) -> i64 {
    cigar_lens(real_cigar(rec).ops()).0
}

/// `bam_format_cigar` / the MC value: `*` for no CIGAR.
pub fn cigar_string(ops: &[u32]) -> Vec<u8> {
    if ops.is_empty() {
        return b"*".to_vec();
    }
    let mut s = Vec::with_capacity(ops.len() * 4);
    for &c in ops {
        s.extend_from_slice((c >> 4).to_string().as_bytes());
        s.push(CIGAR_STR[(c & 0xf) as usize]);
    }
    s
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

/// htslib `skip_aux` on the record: `s` is the absolute offset of a type byte; returns the
/// offset after the value, `None` for bad data.
#[inline]
pub fn skip_aux(rec: &[u8], s: usize) -> Option<usize> {
    let end = rec.len();
    if s >= end {
        return Some(end);
    }
    let size = aux_type2size(rec[s]);
    let s = s + 1;
    match size {
        0x5a | 0x48 => Some(match rec[s..].iter().position(|&b| b == 0) {
            Some(i) => s + i + 1,
            None => end,
        }),
        0x42 => {
            if end - s < 5 {
                return None;
            }
            let size = aux_type2size(rec[s]);
            let n = u32::from_le_bytes([rec[s + 1], rec[s + 2], rec[s + 3], rec[s + 4]]);
            let s = s + 5;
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

/// `bam_aux_get`: absolute offset of the tag's type byte.
pub fn get(rec: &[u8], tag: &[u8; 2]) -> Result<Option<usize>, CorruptAux> {
    let off = aux_off(rec);
    match aux_get(&rec[off..], *tag) {
        Ok(i) => Ok(i.map(|i| off + i)),
        Err(e) => {
            // htslib logs it where it finds the damage.
            let _ = std::io::Write::flush(&mut std::io::stdout());
            samx_core::hts_log::error(
                samx_core::sort::record::aux_get_fail_site(&rec[off..], *tag),
                format_args!(
                    "Corrupted aux data for read {} flag {}",
                    String::from_utf8_lossy(rec.qname()),
                    rec.flag()
                ),
            );
            Err(e)
        }
    }
}

/// [`get`] treating corrupted aux data as "absent" (what a NULL from `bam_aux_get` means to
/// callers that do not look at `errno`).
pub fn find(rec: &[u8], tag: &[u8; 2]) -> Option<usize> {
    get(rec, tag).ok().flatten()
}

/// The value bytes (type byte first) of the tag at `s` (a type-byte offset).
pub fn val(rec: &[u8], s: usize) -> &[u8] {
    &rec[s..]
}

/// `bam_aux_del` / `bam_aux_remove` on the tag whose type byte is at `s`. `Err` when the value
/// is corrupted.
pub fn del(rec: &mut Vec<u8>, s: usize) -> Result<(), CorruptAux> {
    let next = skip_aux(rec, s).ok_or(CorruptAux)?;
    rec.drain(s - 2..next);
    Ok(())
}

/// `bam_aux_append`
pub fn append(rec: &mut Vec<u8>, tag: &[u8; 2], typ: u8, data: &[u8]) {
    rec.extend_from_slice(tag);
    rec.push(typ);
    rec.extend_from_slice(data);
}

/// Why an aux update failed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UpdateError {
    /// The aux data is corrupted (`bam_aux_get` failed).
    Corrupt,
    /// The existing tag has another type.
    WrongType,
    /// The value does not fit (`bam_aux_update_int`).
    Overflow,
}

/// `bam_aux_update_str(b, tag, len, data)` where `data` has `len` bytes; a terminating NUL is
/// added when `data` does not end in one.
pub fn update_str(rec: &mut Vec<u8>, tag: &[u8; 2], data: &[u8]) -> Result<(), UpdateError> {
    let need_nul = data.last() != Some(&0);
    let mut val = data.to_vec();
    if need_nul {
        val.push(0);
    }
    match get(rec, tag) {
        Err(CorruptAux) => Err(UpdateError::Corrupt),
        Ok(Some(s)) => {
            if rec[s] != b'Z' {
                samx_core::hts_log::error(
                    "bam_aux_update_str",
                    format_args!(
                        "Called bam_aux_update_str for type '{}' instead of 'Z'",
                        rec[s] as char
                    ),
                );
                return Err(UpdateError::WrongType);
            }
            let vs = s + 1;
            let old_end = match rec[vs..].iter().position(|&b| b == 0) {
                Some(i) => vs + i + 1,
                None => rec.len(),
            };
            rec.splice(vs..old_end, val);
            Ok(())
        }
        Ok(None) => {
            append(rec, tag, b'Z', &val);
            Ok(())
        }
    }
}

/// `bam_aux_update_int`
pub fn update_int(rec: &mut Vec<u8>, tag: &[u8; 2], v: i64) -> Result<(), UpdateError> {
    if v < i32::MIN as i64 || v > u32::MAX as i64 {
        return Err(UpdateError::Overflow);
    }
    let (mut typ, mut sz) = if v < i16::MIN as i64 {
        (b'i', 4)
    } else if v < i8::MIN as i64 {
        (b's', 2)
    } else if v < 0 {
        (b'c', 1)
    } else if v < u8::MAX as i64 {
        (b'C', 1)
    } else if v < u16::MAX as i64 {
        (b'S', 2)
    } else {
        (b'I', 4)
    };
    match get(rec, tag) {
        Err(CorruptAux) => Err(UpdateError::Corrupt),
        Ok(None) => {
            let bytes = v.to_le_bytes();
            append(rec, tag, typ, &bytes[..sz]);
            Ok(())
        }
        Ok(Some(s)) => {
            let old_sz = match rec[s] {
                b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' => 4,
                _ => return Err(UpdateError::WrongType),
            };
            if old_sz < sz {
                rec.splice(
                    s + 1 + old_sz..s + 1 + old_sz,
                    std::iter::repeat_n(0, sz - old_sz),
                );
            } else {
                sz = old_sz;
                typ = if v < 0 { b"\0cs\0i" } else { b"\0CS\0I" }[old_sz];
            }
            rec[s] = typ;
            let bytes = v.to_le_bytes();
            rec[s + 1..s + 1 + sz].copy_from_slice(&bytes[..sz]);
            Ok(())
        }
    }
}

/// Move a long-CIGAR `CG:B,I` tag (see the module docs) back to the end of the aux data.
pub fn cg_last(rec: &mut Vec<u8>) {
    if rec.n_cigar() != 2 || real_cigar(rec).ops().len() <= 0xffff {
        return;
    }
    let Some(s) = find(rec, b"CG") else { return };
    let Some(e) = skip_aux(rec, s) else { return };
    if e == rec.len() {
        return;
    }
    let tag: Vec<u8> = rec.drain(s - 2..e).collect();
    rec.extend_from_slice(&tag);
}

/// Every aux tag in order: `(tag start, type-byte offset, end)`. Stops at corrupted data
/// (returning what came before, and `false`).
pub fn tags(rec: &[u8]) -> (Vec<(usize, usize, usize)>, bool) {
    let mut out = Vec::new();
    let mut s = aux_off(rec);
    while rec.len().saturating_sub(s) > 2 {
        match skip_aux(rec, s + 2) {
            Some(e) => {
                out.push((s, s + 2, e));
                s = e;
            }
            None => return (out, false),
        }
    }
    (out, true)
}

/// `bam_is_rev`
pub fn is_rev(rec: &[u8]) -> bool {
    rec.flag() & BAM_FREVERSE != 0
}

/// `bam_is_mrev`
pub fn is_mrev(rec: &[u8]) -> bool {
    rec.flag() & BAM_FMREVERSE != 0
}

/// Quality sum of bases with quality >= 15 (`calc_mate_score` / `calc_score`).
pub fn quality_score(rec: &[u8]) -> i64 {
    quals(rec)
        .iter()
        .filter(|&&q| q >= 15)
        .map(|&q| q as i64)
        .sum()
}

/// Where `fixmate` and `markdup` read records from: a file ([`Input`]) or, for the fuzz targets,
/// records already in memory ([`MemRecords`]).
pub trait Records {
    /// Call `f` with every record in written form; `f`'s error is `Err(Ok(e))`, a read failure
    /// `Err(Err(_))` (as [`Input::for_each`]).
    fn each<E, F>(&mut self, header: &Header, f: F) -> Result<(), Result<E, ReadError>>
    where
        F: FnMut(&mut Vec<u8>) -> Result<(), E>;
}

impl Records for Input {
    fn each<E, F>(&mut self, header: &Header, f: F) -> Result<(), Result<E, ReadError>>
    where
        F: FnMut(&mut Vec<u8>) -> Result<(), E>,
    {
        self.for_each(header, f)
    }
}

/// Records held in memory (already validated).
pub struct MemRecords(pub Vec<Vec<u8>>);

impl Records for MemRecords {
    fn each<E, F>(&mut self, _header: &Header, mut f: F) -> Result<(), Result<E, ReadError>>
    where
        F: FnMut(&mut Vec<u8>) -> Result<(), E>,
    {
        for mut r in self.0.drain(..) {
            f(&mut r).map_err(Ok)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(aux: &[u8]) -> Vec<u8> {
        let mut r = vec![0u8; 32];
        r[8] = 2;
        r.extend_from_slice(b"q\0");
        r.extend_from_slice(aux);
        r
    }

    #[test]
    fn update_int_sizes() {
        let mut r = rec(b"XAZab\0");
        update_int(&mut r, b"ms", 300).unwrap();
        assert_eq!(&r[34..], b"XAZab\0msS\x2c\x01");
        update_int(&mut r, b"ms", 5).unwrap();
        assert_eq!(&r[40..], b"msS\x05\0");
        update_int(&mut r, b"ms", 70000).unwrap();
        assert_eq!(&r[40..], b"msI\x70\x11\x01\0");
        update_int(&mut r, b"ms", -1).unwrap();
        assert_eq!(&r[40..], b"msi\xff\xff\xff\xff");
        assert_eq!(update_int(&mut r, b"XA", 1), Err(UpdateError::WrongType));
    }

    #[test]
    fn update_str_in_place() {
        let mut r = rec(b"doZab\0NMC\x01");
        update_str(&mut r, b"do", b"xyz").unwrap();
        assert_eq!(&r[34..], b"doZxyz\0NMC\x01");
        update_str(&mut r, b"dt", b"SQ\0").unwrap();
        assert_eq!(&r[34..], b"doZxyz\0NMC\x01dtZSQ\0");
        let s = find(&r, b"do").unwrap();
        del(&mut r, s).unwrap();
        assert_eq!(&r[34..], b"NMC\x01dtZSQ\0");
    }

    #[test]
    fn cigar_strings() {
        assert_eq!(cigar_string(&[]), b"*");
        assert_eq!(cigar_string(&[10 << 4, 5 << 4 | 4]), b"10M5S");
    }
}
