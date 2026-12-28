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
    expand_seq(seq, &mut out[start..]);
}

#[inline]
pub fn expand_seq(seq: &[u8], dest: &mut [u8]) {
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    let (seq, dest) = if dest.len() >= 32 && simd::enabled() {
        let count = dest.len() / 32 * 32;
        let (packed, seq) = seq.split_at(count / 2);
        let (blocks, dest) = dest.split_at_mut(count);
        // SAFETY: checked the CPU feature; every block has exactly 16 packed bytes.
        unsafe { simd::seq(packed, blocks) };
        (seq, dest)
    } else {
        (seq, dest)
    };
    let (pairs, rest) = dest.as_chunks_mut::<2>();
    for (d, &b) in pairs.iter_mut().zip(seq) {
        *d = NT16_PAIRS[b as usize];
    }
    if let [last] = rest {
        *last = NT16[(seq[pairs.len()] >> 4) as usize];
    }
}

#[inline]
fn push_qual(qual: &[u8], out: &mut Vec<u8>) {
    if qual.first() == Some(&0xff) {
        out.push(b'*');
        return;
    }
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    let qual = if qual.len() >= 32 && simd::enabled() {
        let (blocks, tail) = qual.split_at(qual.len() / 32 * 32);
        let start = out.len();
        out.resize(start + blocks.len(), 0);
        // SAFETY: checked the CPU feature; input and output have equal lengths.
        unsafe { simd::qual(blocks, &mut out[start..]) };
        tail
    } else {
        qual
    };
    out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
}

#[cfg(target_arch = "x86_64")]
mod simd {
    use std::arch::x86_64::*;

    #[inline]
    pub(super) fn enabled() -> bool {
        is_x86_feature_detected!("avx2")
    }

    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn seq(packed: &[u8], dest: &mut [u8]) {
        // SAFETY: the table is 16 bytes; unaligned loads and stores use full array chunks.
        unsafe {
            let table = _mm256_broadcastsi128_si256(_mm_loadu_si128(super::NT16.as_ptr().cast()));
            let mask = _mm_set1_epi8(15);
            for (src, dst) in packed
                .as_chunks::<16>()
                .0
                .iter()
                .zip(dest.as_chunks_mut::<32>().0)
            {
                let bytes = _mm_loadu_si128(src.as_ptr().cast());
                let high = _mm_and_si128(_mm_srli_epi16::<4>(bytes), mask);
                let low = _mm_and_si128(bytes, mask);
                let indices =
                    _mm256_set_m128i(_mm_unpackhi_epi8(high, low), _mm_unpacklo_epi8(high, low));
                _mm256_storeu_si256(dst.as_mut_ptr().cast(), _mm256_shuffle_epi8(table, indices));
            }
        }
    }

    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn qual(qual: &[u8], dest: &mut [u8]) {
        for (src, dst) in qual
            .as_chunks::<32>()
            .0
            .iter()
            .zip(dest.as_chunks_mut::<32>().0)
        {
            // SAFETY: each array spans a full unaligned 256-bit vector.
            unsafe {
                let bytes = _mm256_loadu_si256(src.as_ptr().cast());
                _mm256_storeu_si256(
                    dst.as_mut_ptr().cast(),
                    _mm256_add_epi8(bytes, _mm256_set1_epi8(33)),
                );
            }
        }
    }
}

#[cfg(target_arch = "aarch64")]
mod simd {
    use std::arch::aarch64::*;

    #[inline]
    pub(super) fn enabled() -> bool {
        std::arch::is_aarch64_feature_detected!("neon")
    }

    #[target_feature(enable = "neon")]
    pub(super) unsafe fn seq(packed: &[u8], dest: &mut [u8]) {
        // SAFETY: loads read 16-byte arrays; the two interleaved stores fill 32 bytes.
        unsafe {
            let table = vld1q_u8(super::NT16.as_ptr());
            for (src, dst) in packed
                .as_chunks::<16>()
                .0
                .iter()
                .zip(dest.as_chunks_mut::<32>().0)
            {
                let bytes = vld1q_u8(src.as_ptr());
                let high = vqtbl1q_u8(table, vshrq_n_u8::<4>(bytes));
                let low = vqtbl1q_u8(table, vandq_u8(bytes, vdupq_n_u8(15)));
                vst2q_u8(dst.as_mut_ptr(), uint8x16x2_t(high, low));
            }
        }
    }

    #[target_feature(enable = "neon")]
    pub(super) unsafe fn qual(qual: &[u8], dest: &mut [u8]) {
        for (src, dst) in qual
            .as_chunks::<16>()
            .0
            .iter()
            .zip(dest.as_chunks_mut::<16>().0)
        {
            // SAFETY: each array spans a full 128-bit vector.
            unsafe {
                vst1q_u8(
                    dst.as_mut_ptr(),
                    vaddq_u8(vld1q_u8(src.as_ptr()), vdupq_n_u8(33)),
                );
            }
        }
    }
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
    format_inner(names, rec, out, bad_aux)
}

/// Speculative formatting only. On failure replay with `format_record` in input order
/// so diagnostics cannot race ahead of earlier read or write errors.
pub fn try_format_record<N: AsRef<[u8]>>(
    names: &[N],
    rec: &[u8],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    format_inner(names, rec, out, |_| io::ErrorKind::InvalidData.into())
}

fn format_inner<N: AsRef<[u8]>>(
    names: &[N],
    rec: &[u8],
    out: &mut Vec<u8>,
    bad_aux: impl Fn(&[u8]) -> io::Error,
) -> io::Result<()> {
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
        push_qual(&rec[qual_at..qual_at + l_seq], out);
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

/// Fuzzing entry point for SIMD 4-bit SEQ / QUAL expansion parity against scalar (not public API).
pub fn fuzz_seq_qual(data: &[u8]) {
    if data.is_empty() {
        return;
    }
    let len = (data.len() * 2).min(4096);
    let len = if data[0] & 1 == 1 && len > 0 {
        len - 1
    } else {
        len
    };
    let packed_len = len.div_ceil(2);
    if data.len() < packed_len {
        return;
    }
    let packed = &data[..packed_len];
    let expected_seq: Vec<u8> = packed
        .iter()
        .flat_map(|&b| [NT16[usize::from(b >> 4)], NT16[usize::from(b & 15)]])
        .take(len)
        .collect();
    let mut got_seq = vec![0u8; len];
    expand_seq(packed, &mut got_seq);
    assert_eq!(got_seq, expected_seq);

    let qual = &data[..data.len().min(4096)];
    let mut got_qual = Vec::new();
    push_qual(qual, &mut got_qual);
    if qual.first() == Some(&0xff) {
        assert_eq!(got_qual, b"*");
    } else {
        assert!(
            got_qual
                .iter()
                .copied()
                .eq(qual.iter().map(|&q| q.wrapping_add(33)))
        );
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn seq_and_qual_match_scalar() {
        for len in 0..=67usize {
            let packed: Vec<_> = (0..len.div_ceil(2)).map(|i| (i * 29 + 7) as u8).collect();
            let expected: Vec<_> = packed
                .iter()
                .flat_map(|&b| {
                    [
                        super::NT16[usize::from(b >> 4)],
                        super::NT16[usize::from(b & 15)],
                    ]
                })
                .take(len)
                .collect();
            let mut out = vec![0; len];
            super::expand_seq(&packed, &mut out);
            assert_eq!(out, expected, "SEQ length {len}");

            let mut qual: Vec<_> = (0..len).map(|i| (i * 17) as u8).collect();
            out.clear();
            super::push_qual(&qual, &mut out);
            assert!(
                out.iter()
                    .copied()
                    .eq(qual.iter().map(|q| q.wrapping_add(33)))
            );
            if len > 0 {
                qual[0] = 0xff;
                out.clear();
                super::push_qual(&qual, &mut out);
                assert_eq!(out, b"*");
            }
        }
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
