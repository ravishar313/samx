//! SAM text straight from a raw BAM record: htslib `sam_format1_append` and `sam_format_aux1`,
//! without decoding the record first.

use std::io;

use crate::sort::record::{RawRecord, le_i32, le_u32};

/// `seq_nt16_str`
const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// `BAM_CIGAR_STR` followed by htslib's `??????` for op codes 10-15.
const CIGAR_CHARS: &[u8; 16] = b"MIDNSHP=XB??????";

/// The two bases of every sequence byte, as text.
static NT16_PAIRS: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [NT16[i >> 4], NT16[i & 15]];
        i += 1;
    }
    t
};

/// One- and two-digit values (most tag values, MAPQ, CIGAR lengths) inline; longer ones call
/// [`push_u64_long`].
#[inline(always)]
pub(crate) fn push_u64(out: &mut Vec<u8>, v: u64) {
    if v < 10 {
        out.push(b'0' + v as u8);
    } else if v < 100 {
        out.extend_from_slice(&DIGIT_PAIRS[v as usize]);
    } else {
        push_u64_long(out, v);
    }
}

#[inline(never)]
fn push_u64_long(out: &mut Vec<u8>, mut v: u64) {
    // Digits are written straight into the spare capacity, last pair first (no temporary
    // buffer, no `memcpy` call per number).
    let n = v.ilog10() as usize + 1;
    out.reserve(n);
    let len = out.len();
    let digits = &mut out.spare_capacity_mut()[..n];
    let mut i = n;
    while v >= 100 {
        let d = DIGIT_PAIRS[(v % 100) as usize];
        v /= 100;
        i -= 2;
        digits[i].write(d[0]);
        digits[i + 1].write(d[1]);
    }
    if v >= 10 {
        let d = DIGIT_PAIRS[v as usize];
        digits[0].write(d[0]);
        digits[1].write(d[1]);
    } else {
        digits[0].write(b'0' + v as u8);
    }
    // SAFETY: the loop above wrote all `n` bytes after `len` (pairs down to index 2 or 1, then
    // the leading one or two digits), and `reserve(n)` made room for them.
    unsafe { out.set_len(len + n) };
}

/// "00" to "99".
static DIGIT_PAIRS: [[u8; 2]; 100] = {
    let mut t = [[0u8; 2]; 100];
    let mut i = 0;
    while i < 100 {
        t[i] = [b'0' + (i / 10) as u8, b'0' + (i % 10) as u8];
        i += 1;
    }
    t
};

#[inline]
pub(crate) fn push_i64(out: &mut Vec<u8>, v: i64) {
    if v < 0 {
        out.push(b'-');
    }
    push_u64(out, v.unsigned_abs());
}

/// Append the record's sequence as text (`seq_nt16_str` per base).
pub fn push_seq(rec: &[u8], out: &mut Vec<u8>) {
    let l_seq = rec.l_seq();
    let seq_at = 32 + rec.l_read_name() + 4 * rec.n_cigar();
    let seq = &rec[seq_at..seq_at + l_seq.div_ceil(2)];
    let start = out.len();
    out.resize(start + l_seq, 0);
    unpack_seq(seq, &mut out[start..]);
}

/// The bases of the packed sequence `seq` as text into `out` (`out.len()` bases, two per byte
/// of `seq`, high nibble first).
pub fn unpack_seq(seq: &[u8], out: &mut [u8]) {
    let done = unpack_seq_wide(seq, out);
    let last_byte = out.len() / 2;
    let (pairs, rest) = out[2 * done..].as_chunks_mut::<2>();
    for (d, &b) in pairs.iter_mut().zip(&seq[done..]) {
        *d = NT16_PAIRS[b as usize];
    }
    if let [last] = rest {
        *last = NT16[(seq[last_byte] >> 4) as usize];
    }
}

/// [`unpack_seq`] sixteen packed bytes (32 bases) at a time: both nibbles of every byte go
/// through one table lookup, and the two results are stored interleaved. Returns the packed
/// bytes done.
#[cfg(target_arch = "aarch64")]
fn unpack_seq_wide(seq: &[u8], out: &mut [u8]) -> usize {
    use std::arch::aarch64::{
        uint8x16x2_t, vandq_u8, vdupq_n_u8, vld1q_u8, vqtbl1q_u8, vshrq_n_u8, vst2q_u8,
    };
    let blocks = (out.len() / 32).min(seq.len() / 16);
    // SAFETY: NEON is part of every aarch64 target samx builds for. Block `i` reads
    // `seq[16 * i..16 * i + 16]` and writes `out[32 * i..32 * i + 32]`, both in bounds by the
    // `blocks` limit above.
    unsafe {
        let table = vld1q_u8(NT16.as_ptr());
        let low = vdupq_n_u8(0x0f);
        for i in 0..blocks {
            let b = vld1q_u8(seq.as_ptr().add(16 * i));
            let hi = vqtbl1q_u8(table, vshrq_n_u8::<4>(b));
            let lo = vqtbl1q_u8(table, vandq_u8(b, low));
            vst2q_u8(out.as_mut_ptr().add(32 * i), uint8x16x2_t(hi, lo));
        }
    }
    blocks * 16
}

#[cfg(not(target_arch = "aarch64"))]
fn unpack_seq_wide(_seq: &[u8], _out: &mut [u8]) -> usize {
    0
}

/// Corrupted aux data (`sam_format1` fails with `EINVAL` after logging).
fn bad_aux(rec: &[u8]) -> io::Error {
    eprintln!(
        "[E::sam_format1_append] Corrupted aux data for read {} flag {}",
        String::from_utf8_lossy(rec.qname()),
        rec.flag()
    );
    crate::hts_log::os_error(22)
}

/// Append one SAM line (with `\n`) for the raw record `rec` (the bytes after `block_size`, as
/// `from_bam_block` leaves them). `names` are the reference names by id.
pub fn format_record<N: AsRef<[u8]>>(names: &[N], rec: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
    let l_read_name = rec.l_read_name();
    // `l_qname - 1 - l_extranul` bytes: htslib's `l_extranul` is only its own alignment
    // padding, so this is the stored name without its last byte (NULs before it are printed).
    out.extend_from_slice(&rec[32..32 + l_read_name.saturating_sub(1)]);
    out.push(b'\t');
    push_u64(out, u64::from(rec.flag()));
    out.push(b'\t');
    let tid = rec.tid();
    let ref_name = |id: i32| -> io::Result<&[u8]> {
        names
            .get(id as usize)
            .map(AsRef::as_ref)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "reference id out of range"))
    };
    if tid >= 0 {
        out.extend_from_slice(ref_name(tid)?);
    } else {
        out.push(b'*');
    }
    out.push(b'\t');
    push_i64(out, i64::from(rec.pos()) + 1);
    out.push(b'\t');
    push_u64(out, u64::from(rec[9]));
    out.push(b'\t');
    let n_cigar = rec.n_cigar();
    let (cigar, aux) = super::mem_view(rec);
    if !cigar.is_empty() {
        for c in cigar.as_chunks::<4>().0 {
            let c = u32::from_le_bytes(*c);
            push_u64(out, u64::from(c >> 4));
            out.push(CIGAR_CHARS[(c & 0xf) as usize]);
        }
    } else {
        out.push(b'*');
    }
    out.push(b'\t');
    let mtid = rec.mtid();
    if mtid < 0 {
        out.push(b'*');
    } else if mtid == tid {
        out.push(b'=');
    } else {
        out.extend_from_slice(ref_name(mtid)?);
    }
    out.push(b'\t');
    push_i64(out, i64::from(rec.mpos()) + 1);
    out.push(b'\t');
    push_i64(out, i64::from(le_i32(&rec[28..])));
    out.push(b'\t');
    let l_seq = rec.l_seq();
    let seq_at = 32 + l_read_name + 4 * n_cigar;
    let qual_at = seq_at + l_seq.div_ceil(2);
    if l_seq > 0 {
        out.reserve(2 * l_seq + 2);
        push_seq(rec, out);
        out.push(b'\t');
        let qual = &rec[qual_at..qual_at + l_seq];
        if qual[0] == 0xff {
            out.push(b'*');
        } else {
            out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
        }
    } else {
        out.extend_from_slice(b"*\t*");
    }
    let mut s = 0;
    while aux.len() - s >= 4 {
        out.push(b'\t');
        s = format_aux1(aux, s, out).ok_or_else(|| bad_aux(rec))?;
    }
    out.push(b'\n');
    Ok(())
}

/// Whether [`format_record`] formats `rec` without an error, given `n_names` reference names:
/// the reference ids it prints are in range and every aux field is well formed. Its checks are
/// [`format_record`]'s and [`format_aux1`]'s, in their order, without the output.
pub fn raw_ok(n_names: usize, rec: &[u8]) -> bool {
    let tid = rec.tid();
    if tid >= 0 && tid as usize >= n_names {
        return false;
    }
    let mtid = rec.mtid();
    if mtid >= 0 && mtid != tid && mtid as usize >= n_names {
        return false;
    }
    let (_, aux) = super::mem_view(rec);
    let end = aux.len();
    let mut s = 0;
    while end - s >= 4 {
        let mut p = s + 3;
        let fixed = match aux[s + 2] {
            b'C' | b'c' | b'A' => 1,
            b'S' | b's' => 2,
            b'I' | b'i' | b'f' => 4,
            b'd' => 8,
            b'Z' | b'H' => {
                let Some(z) = aux[p..].iter().position(|&b| b == 0) else {
                    return false;
                };
                s = p + z + 1;
                continue;
            }
            b'B' => {
                let size = match aux[p] {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    // `B:A` has a size but no formatter; anything else has no size.
                    _ => return false,
                };
                p += 1;
                if end - p < 4 {
                    return false;
                }
                let n = le_u32(&aux[p..]) as usize;
                p += 4;
                if (end - p) / size < n {
                    return false;
                }
                s = p + n * size;
                continue;
            }
            _ => return false,
        };
        // One-byte values are read unchecked by `format_aux1` (the loop test leaves a byte).
        if fixed > 1 && end - p < fixed {
            return false;
        }
        s = p + fixed;
    }
    true
}

/// `sam_format_aux1` for the field at `aux[s..]` (tag, type, value); returns the index after it
/// (`None` for corrupted data). `aux` must hold at least 4 bytes from `s` (htslib's loop test).
pub fn format_aux1(aux: &[u8], s: usize, out: &mut Vec<u8>) -> Option<usize> {
    let end = aux.len();
    out.extend_from_slice(&aux[s..s + 2]);
    out.push(b':');
    let ty = aux[s + 2];
    let mut p = s + 3;
    let need = |p: usize, n: usize| (end - p >= n).then_some(());
    match ty {
        b'C' => {
            out.extend_from_slice(b"i:");
            push_u64(out, u64::from(aux[p]));
            p += 1;
        }
        b'c' => {
            out.extend_from_slice(b"i:");
            push_i64(out, i64::from(aux[p] as i8));
            p += 1;
        }
        b'S' | b's' => {
            need(p, 2)?;
            let v = u16::from_le_bytes([aux[p], aux[p + 1]]);
            out.extend_from_slice(b"i:");
            if ty == b'S' {
                push_u64(out, u64::from(v));
            } else {
                push_i64(out, i64::from(v as i16));
            }
            p += 2;
        }
        b'I' | b'i' => {
            need(p, 4)?;
            let v = le_u32(&aux[p..]);
            out.extend_from_slice(b"i:");
            if ty == b'I' {
                push_u64(out, u64::from(v));
            } else {
                push_i64(out, i64::from(v as i32));
            }
            p += 4;
        }
        b'A' => {
            out.extend_from_slice(b"A:");
            out.push(aux[p]);
            p += 1;
        }
        b'f' => {
            need(p, 4)?;
            out.extend_from_slice(b"f:");
            crate::format::format_g(f64::from(f32::from_bits(le_u32(&aux[p..]))), out);
            p += 4;
        }
        b'd' => {
            need(p, 8)?;
            let mut b = [0u8; 8];
            b.copy_from_slice(&aux[p..p + 8]);
            out.extend_from_slice(b"d:");
            crate::format::format_g(f64::from_le_bytes(b), out);
            p += 8;
        }
        b'Z' | b'H' => {
            out.push(ty);
            out.push(b':');
            let z = aux[p..].iter().position(|&b| b == 0)?;
            out.extend_from_slice(&aux[p..p + z]);
            p += z + 1;
        }
        b'B' => {
            let sub = aux[p];
            p += 1;
            let size = match sub {
                b'A' | b'c' | b'C' => 1,
                b's' | b'S' => 2,
                b'i' | b'I' | b'f' => 4,
                _ => 0,
            };
            if size == 0 || end - p < 4 {
                return None;
            }
            let n = le_u32(&aux[p..]) as usize;
            p += 4;
            if (end - p) / size < n {
                return None;
            }
            out.extend_from_slice(b"B:");
            out.push(sub);
            let vals = &aux[p..p + n * size];
            match sub {
                b'c' => vals.iter().for_each(|&v| {
                    out.push(b',');
                    push_i64(out, i64::from(v as i8));
                }),
                b'C' => vals.iter().for_each(|&v| {
                    out.push(b',');
                    push_u64(out, u64::from(v));
                }),
                b's' => vals.as_chunks::<2>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_i64(out, i64::from(i16::from_le_bytes(*v)));
                }),
                b'S' => vals.as_chunks::<2>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_u64(out, u64::from(u16::from_le_bytes(*v)));
                }),
                b'i' => vals.as_chunks::<4>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_i64(out, i64::from(i32::from_le_bytes(*v)));
                }),
                b'I' => vals.as_chunks::<4>().0.iter().for_each(|v| {
                    out.push(b',');
                    push_u64(out, u64::from(u32::from_le_bytes(*v)));
                }),
                b'f' => vals.as_chunks::<4>().0.iter().for_each(|v| {
                    out.push(b',');
                    crate::format::format_g(f64::from(f32::from_le_bytes(*v)), out);
                }),
                // `B:A` has a size but no formatter: corrupt.
                _ => return None,
            }
            p += n * size;
        }
        _ => return None,
    }
    Some(p)
}

#[cfg(test)]
mod tests {
    /// The NEON sequence path against the per-base table, at every length around its blocks.
    #[test]
    fn unpack_seq_matches_per_base() {
        let mut x = 0x2545_f491u32;
        for len in 0..200usize {
            let seq: Vec<u8> = (0..len.div_ceil(2))
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 17;
                    x ^= x << 5;
                    x as u8
                })
                .collect();
            let want: Vec<u8> = (0..len)
                .map(|i| super::NT16[((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf) as usize])
                .collect();
            let mut got = vec![0u8; len];
            super::unpack_seq(&seq, &mut got);
            assert_eq!(got, want, "len {len}");
        }
    }

    /// `raw_ok` agrees with `format_record` on records with every kind of aux field, whole and
    /// cut short at every length.
    #[test]
    fn raw_ok_matches_format_record() {
        let mut aux: Vec<u8> = Vec::new();
        aux.extend_from_slice(
            b"aaC\x07bbc\xf9ccS\x01\x02dds\x01\x82eeI\x01\x02\x03\x04ffi\x01\x02\x03\x84",
        );
        aux.extend_from_slice(
            b"ggAxhhf\x00\x00\x80\x3fiid\x00\x00\x00\x00\x00\x00\xf0\x3fjjZtext\x00kkH1AE3\x00",
        );
        aux.extend_from_slice(b"llBc\x02\x00\x00\x00\x01\xffmmBS\x02\x00\x00\x00\x01\x00\x02\x00");
        aux.extend_from_slice(
            b"nnBf\x01\x00\x00\x00\x00\x00\x80\x3fooBI\x01\x00\x00\x00\x09\x00\x00\x00",
        );
        let tails: [&[u8]; 6] = [
            b"",
            b"ppBA\x01\x00\x00\x00x",
            b"qqBq\x01\x00\x00\x00x",
            b"rrQ\x01",
            b"ssBc\xff\xff\xff\x7f\x01",
            b"ttZnever ends",
        ];
        let names: [&[u8]; 2] = [b"chr1", b"chr2"];
        let mut checked = 0;
        for tail in tails {
            let mut all = aux.clone();
            all.extend_from_slice(tail);
            for cut in 0..=all.len() {
                for (tid, mtid) in [(0i32, 0i32), (1, -1), (-1, 1), (2, 0), (0, 2), (0, 1)] {
                    let mut rec = vec![0u8; 32];
                    rec[0..4].copy_from_slice(&tid.to_le_bytes());
                    rec[8] = 2;
                    rec[20..24].copy_from_slice(&mtid.to_le_bytes());
                    rec.extend_from_slice(b"r\0");
                    rec.extend_from_slice(&all[..cut]);
                    let mut out = Vec::new();
                    // `format_record` logs the corrupted ones to stderr.
                    let formatted = super::format_record(&names, &rec, &mut out).is_ok();
                    assert_eq!(
                        super::raw_ok(names.len(), &rec),
                        formatted,
                        "cut {cut} tid {tid} mtid {mtid}"
                    );
                    checked += 1;
                }
            }
        }
        assert!(checked > 1000);
    }

    #[test]
    fn push_u64_matches_display() {
        let mut values: Vec<u64> = (0..100_000).collect();
        for p in 0..20 {
            let x = 10u64.pow(p);
            values.extend([x - 1, x, x + 1, x.saturating_mul(9).saturating_add(99)]);
        }
        values.extend([u64::MAX, u64::MAX - 1, u64::from(u32::MAX)]);
        for v in values {
            let mut out = b"x".to_vec();
            super::push_u64(&mut out, v);
            assert_eq!(&out[1..], v.to_string().as_bytes(), "{v}");
        }
    }
}
