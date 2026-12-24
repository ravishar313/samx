//! `view -B` (`bam_remove_B`, samtools `bam.c`), `-z` (`bam_sanitize`, shared with `fixmate`)
//! and the raw-record helpers they and `-P` need: records from the noodles path are encoded to
//! raw BAM records for these edits and decoded back.

use std::io;

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::io::Write as _;
use samx_core::header::Header;
use samx_core::sort::record::{RawRecord, real_cigar};

use crate::cmd::rawbam::{self as rb, cigar_type, or_flag};

const BAM_FUNMAP: u16 = 0x4;
const BAM_CBACK: u32 = 9;

/// Encode `rec` as a raw BAM record (no `block_size`), as `sam_parse1` would build it.
pub fn to_raw(header: &Header, rec: &RecordBuf, out: &mut Vec<u8>) -> io::Result<()> {
    out.clear();
    let mut w = noodles::bam::io::Writer::from(std::mem::take(out));
    w.write_alignment_record(header.parsed(), rec)?;
    *out = w.into_inner();
    out.drain(..4);
    Ok(())
}

/// Decode a raw BAM record (no `block_size`).
pub fn from_raw(raw: &[u8]) -> io::Result<RecordBuf> {
    let mut rec = RecordBuf::default();
    let mut src = raw;
    noodles::bam::record::codec::decoder::decode(&mut src, &mut rec)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    Ok(rec)
}

/// The CIGAR samtools holds in memory: the inline one, or the real one of a long CIGAR (inline
/// placeholder plus `CG:B,I`, which `bam_read1` moves back). With the `CG` tag's bytes when it
/// is the real one.
fn mem_cigar(rec: &[u8]) -> (Vec<u32>, Option<std::ops::Range<usize>>) {
    let co = rb::cigar_off(rec);
    let inline: Vec<u32> = rec[co..(co + 4 * rec.n_cigar()).min(rec.len())]
        .as_chunks::<4>()
        .0
        .iter()
        .map(|c| u32::from_le_bytes(*c))
        .collect();
    let real: Vec<u32> = real_cigar(rec).ops().collect();
    if real == inline {
        return (inline, None);
    }
    let tag = rb::find(rec, b"CG").and_then(|s| Some(s - 2..rb::skip_aux(rec, s)?));
    match tag {
        Some(t) => (real, Some(t)),
        None => (inline, None),
    }
}

/// `bam_write1` for a CIGAR over 65535 operations: the `<l_qseq>S<rlen>N` placeholder inline
/// and the real CIGAR in a `CG:B,I` tag at the end.
fn put_long_cigar(cigar: &[u32], l_qseq: usize, inline: &mut Vec<u8>, tag: &mut Vec<u8>) {
    let rlen = cigar
        .iter()
        .filter(|&&c| cigar_type(c & 0xf) & 2 != 0)
        .fold(0u32, |a, &c| a.wrapping_add(c >> 4));
    inline.extend_from_slice(&((l_qseq as u32) << 4 | 4).to_le_bytes());
    inline.extend_from_slice(&(rlen << 4 | 3).to_le_bytes());
    tag.extend_from_slice(b"CGBI");
    tag.extend_from_slice(&(cigar.len() as u32).to_le_bytes());
    for c in cigar {
        tag.extend_from_slice(&c.to_le_bytes());
    }
}

/// `bam_remove_B`: fold backward (`B`) CIGAR operations into the alignment, building a
/// consensus of the overlapping bases. Returns -1 (and sets UNMAP) when the `B` cannot be
/// removed. A long CIGAR (kept in `CG`) is folded too, and written back as `bam_write1` would.
pub fn remove_b(rec: &mut Vec<u8>) -> i32 {
    fold_b(rec, true)
}

/// `remove_b`; `bulk` handles the part of a query op past the stored bases at once (the
/// per-base loop is kept for the tests to compare against).
fn fold_b(rec: &mut Vec<u8>, bulk: bool) -> i32 {
    if rec.flag() & BAM_FUNMAP != 0 {
        return 0;
    }
    let co = rb::cigar_off(rec);
    let n = rec.n_cigar();
    if rec.len() < co + 4 * n {
        return 0;
    }
    let (cigar, cg) = mem_cigar(rec);
    if !cigar.iter().any(|&c| c & 0xf == BAM_CBACK) {
        return 0;
    }
    if cigar[0] & 0xf == BAM_CBACK {
        or_flag(rec, BAM_FUNMAP);
        return -1;
    }
    // No SEQ (`*`): samtools works past the record's data here (undefined behaviour; bam_read1
    // only checks the CIGAR against a sequence that is present). Left as it is.
    if rec.l_seq() == 0 {
        return 0;
    }
    // From here the record is rebuilt: a `CG` tag leaves the aux data (it is written again,
    // last, when the CIGAR is still long).
    if let Some(t) = &cg {
        rec.drain(t.clone());
    }
    let so = co + 4 * n;
    let l_seq = rec.l_seq();
    let qo = so + l_seq.div_ceil(2);
    let ao = (qo + l_seq).min(rec.len());
    // Working copies: one nibble per base (every nibble of the packed bytes, so an odd
    // length keeps its padding nibble), qualities as stored. Both are padded so that a CIGAR
    // longer than the sequence (undefined in samtools) cannot index out of range.
    let qlen: usize = cigar
        .iter()
        .filter(|&&c| cigar_type(c & 0xf) & 1 != 0)
        .map(|&c| (c >> 4) as usize)
        .sum();
    let cap = l_seq.max(qlen) + 2;
    let packed = rec.get(so..qo.min(rec.len())).unwrap_or(&[]);
    let stored_qual = rec.get(qo.min(rec.len())..ao).unwrap_or(&[]);
    // From `src` on, both hold only padding (allocated filled: a CIGAR can ask for 2^28 bases).
    let src = (2 * packed.len()).max(stored_qual.len());
    let mut seq = vec![0u8; cap.max(src)];
    for (k, &b) in packed.iter().enumerate() {
        seq[2 * k] = b >> 4;
        seq[2 * k + 1] = b & 0xf;
    }
    let mut qual = vec![0xffu8; cap.max(src)];
    qual[..stored_qual.len()].copy_from_slice(stored_qual);
    let no_qual = qual[0] == 0xff;

    let mut newc: Vec<u32> = Vec::with_capacity(n);
    let (mut i, mut j, mut end_j) = (0usize, 0usize, -1i64);
    let mut failed = false;
    for (k, &c) in cigar.iter().enumerate() {
        let op = c & 0xf;
        let len = (c >> 4) as usize;
        if op == BAM_CBACK {
            if k == cigar.len() - 1 {
                break;
            }
            if len > j {
                failed = true;
                break;
            }
            let mut t = newc.len() as isize - 1;
            let mut u = 0usize;
            while t >= 0 {
                let c1 = newc[t as usize];
                let len1 = (c1 >> 4) as usize;
                if cigar_type(c1 & 0xf) & 1 != 0 {
                    if u + len1 >= len {
                        newc[t as usize] = c1.wrapping_sub(((len - u) as u32) << 4);
                        break;
                    }
                    u += len1;
                }
                t -= 1;
            }
            if t >= 0 && newc[t as usize] >> 4 == 0 {
                t -= 1;
            }
            newc.truncate((t + 1).max(0) as usize);
            end_j = j as i64;
            j -= len;
        } else {
            newc.push(c);
            if cigar_type(op) & 1 != 0 {
                if i != j {
                    // A CIGAR longer than the sequence (a `-z` soft clip of a deletion past the
                    // reference end) can leave hundreds of millions of bases to copy from the
                    // padding. Reads run ahead of writes (j < i), so past `src` every base read
                    // is padding (0, quality 0xff); that tail is done in bulk, after the rest.
                    let head = if bulk {
                        len.min(src.saturating_sub(i))
                    } else {
                        len
                    };
                    for u in 0..head {
                        let cb = seq[i + u];
                        if ((j + u) as i64) < end_j {
                            let c0 = seq[j + u];
                            if cb != c0 {
                                if qual[j + u] < qual[i + u] {
                                    seq[j + u] = cb;
                                    qual[j + u] = qual[i + u].wrapping_sub(qual[j + u]);
                                } else {
                                    qual[j + u] = qual[j + u].wrapping_sub(qual[i + u]);
                                }
                            } else {
                                qual[j + u] = qual[j + u].max(qual[i + u]);
                            }
                        } else {
                            seq[j + u] = cb;
                            qual[j + u] = qual[i + u];
                        }
                    }
                    if head < len {
                        let (lo, hi) = (j + head, j + len);
                        let ov = (end_j.max(lo as i64) as usize).min(hi);
                        for x in lo..ov {
                            if seq[x] != 0 {
                                if qual[x] < 0xff {
                                    seq[x] = 0;
                                }
                                qual[x] = 0xff - qual[x];
                            } else {
                                qual[x] = 0xff;
                            }
                        }
                        seq[ov..hi].fill(0);
                        qual[ov..hi].fill(0xff);
                    }
                }
                i += len;
                j += len;
            }
        }
    }
    if failed {
        // samtools has already rewritten the bases and qualities in place.
        write_back_seq_qual(rec, so, qo, ao, &seq, &qual);
        or_flag(rec, BAM_FUNMAP);
        if cg.is_some() {
            let (mut inline, mut tag) = (Vec::new(), Vec::new());
            put_long_cigar(&cigar, l_seq, &mut inline, &mut tag);
            rec.extend_from_slice(&tag);
        }
        return -1;
    }
    if no_qual {
        qual[0] = 0xff;
    }
    for k in 1..newc.len() {
        if newc[k] & 0xf == newc[k - 1] & 0xf {
            newc[k] = newc[k].wrapping_add(newc[k - 1] >> 4 << 4);
            newc[k - 1] &= 0xf;
        }
    }
    newc.retain(|&c| c >> 4 != 0);

    let mut out = Vec::with_capacity(rec.len() + 4 * newc.len() + j.div_ceil(2) + j + 16);
    out.extend_from_slice(&rec[..co]);
    let mut tag = Vec::new();
    let n_inline = if newc.len() > 0xffff {
        put_long_cigar(&newc, j, &mut out, &mut tag);
        2
    } else {
        for c in &newc {
            out.extend_from_slice(&c.to_le_bytes());
        }
        newc.len()
    };
    // Sixteen bases at a time: the bulk tail packs to zero bytes without a step per base.
    let pack = |out: &mut Vec<u8>, nib: &[u8]| {
        out.extend(nib.as_chunks::<2>().0.iter().map(|&[h, l]| h << 4 | l));
    };
    let (wide, rest) = seq[..2 * j.div_ceil(2)].as_chunks::<16>();
    for w in wide {
        if u128::from_ne_bytes(*w) == 0 {
            out.extend_from_slice(&[0; 8]);
        } else {
            pack(&mut out, w);
        }
    }
    pack(&mut out, rest);
    out.extend_from_slice(&qual[..j]);
    out.extend_from_slice(&rec[ao..]);
    out.extend_from_slice(&tag);
    out[12..14].copy_from_slice(&(n_inline as u16).to_le_bytes());
    out[16..20].copy_from_slice(&(j as u32).to_le_bytes());
    *rec = out;
    0
}

fn write_back_seq_qual(rec: &mut [u8], so: usize, qo: usize, ao: usize, seq: &[u8], qual: &[u8]) {
    let qo = qo.min(rec.len());
    for (p, b) in rec[so.min(qo)..qo].iter_mut().enumerate() {
        *b = seq[2 * p] << 4 | seq[2 * p + 1];
    }
    let nq = ao - qo;
    rec[qo..ao].copy_from_slice(&qual[..nq]);
}

/// `adjust_tags` (`-x` / `--keep-tag`) on a raw record; `Err` for malformed aux data (after
/// samtools' message).
pub fn adjust_tags(
    keep: Option<&std::collections::HashSet<[u8; 2]>>,
    remove: Option<&std::collections::HashSet<[u8; 2]>>,
    rec: &mut Vec<u8>,
) -> Result<(), ()> {
    if keep.is_none() && remove.is_none() {
        return Ok(());
    }
    let start = rb::aux_off(rec);
    // Preserve SAMv1 §4.2.2 `CG:B,I` long-CIGAR backing tag (htslib unpacks it into `bam1_t`
    // before tag filtering and re-emits it on write).
    let has_long_cigar = samx_core::sort::record::has_cg_cigar(rec);
    let mut out = Vec::with_capacity(rec.len() - start);
    let mut s = start;
    while s < rec.len() {
        let Some(e) = rb::skip_aux(rec, s + 2) else {
            eprintln!(
                "[main_samview] malformed aux data for record \"{}\"",
                String::from_utf8_lossy(rec.qname())
            );
            return Err(());
        };
        let tag = [rec[s], rec.get(s + 1).copied().unwrap_or(0)];
        let is_long_cg = has_long_cigar && &tag == b"CG" && rec.get(s + 2) == Some(&b'B');
        let take = is_long_cg
            || match keep {
                Some(k) => k.contains(&tag),
                None => !remove.is_some_and(|r| r.contains(&tag)),
            };
        if take {
            out.extend_from_slice(&rec[s..e]);
        }
        s = e;
    }
    rec.truncate(start);
    rec.extend_from_slice(&out);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mapped record with `cigar`, `seq` (ACGT letters) and `qual`.
    fn rec(cigar: &[(u32, u32)], seq: &[u8], qual: &[u8]) -> Vec<u8> {
        let mut r = vec![0u8; 32];
        r[0..4].copy_from_slice(&0i32.to_le_bytes());
        r[4..8].copy_from_slice(&10i32.to_le_bytes());
        r[8] = 2;
        r[12..14].copy_from_slice(&(cigar.len() as u16).to_le_bytes());
        r[16..20].copy_from_slice(&(seq.len() as u32).to_le_bytes());
        r[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        r[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(b"r\0");
        for &(len, op) in cigar {
            r.extend_from_slice(&(len << 4 | op).to_le_bytes());
        }
        let code = |b: u8| match b {
            b'A' => 1u8,
            b'C' => 2,
            b'G' => 4,
            _ => 8,
        };
        for p in 0..seq.len().div_ceil(2) {
            let hi = code(seq[2 * p]);
            let lo = seq.get(2 * p + 1).map_or(0, |&b| code(b));
            r.push(hi << 4 | lo);
        }
        r.extend_from_slice(qual);
        r.extend_from_slice(b"XAZx\0");
        r
    }

    #[test]
    fn folds_backward_op() {
        // 4M2B3M: the last two of the first four bases overlap the first two of the next 3.
        let mut r = rec(
            &[(4, 0), (2, 9), (3, 0)],
            b"ACGTGTA",
            &[30, 30, 30, 10, 40, 20, 30],
        );
        assert_eq!(remove_b(&mut r), 0);
        assert_eq!(r.n_cigar(), 1);
        assert_eq!(rb::cigar_ops(&r), vec![5 << 4]);
        assert_eq!(r.l_seq(), 5);
        // G/G match keeps max(30,40); T/T keeps max(10,20).
        assert_eq!(rb::quals(&r), &[30, 30, 40, 20, 30]);
        assert_eq!(&r[r.len() - 5..], b"XAZx\0");
    }

    /// The bulk tail (bases past the stored sequence) gives what the per-base loop gives, on
    /// CIGARs longer and shorter than the sequence, with overlaps reaching into the padding.
    #[test]
    fn bulk_tail_matches_the_per_base_loop() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let ops = [0, 1, 2, 4, 5, 7, 8, 9, 9, 9];
        let mut tails = 0;
        for _ in 0..20_000 {
            let n_ops = 1 + next(8) as usize;
            let cigar: Vec<(u32, u32)> = (0..n_ops)
                .map(|_| {
                    let len = if next(6) == 0 { next(200) } else { next(12) };
                    (len as u32, ops[next(ops.len() as u64) as usize])
                })
                .collect();
            let l = 1 + next(24) as usize;
            let seq: Vec<u8> = (0..l).map(|_| b"ACGT"[next(4) as usize]).collect();
            let qual: Vec<u8> = (0..l)
                .map(|_| match next(5) {
                    0 => 0xff,
                    1 => 0,
                    _ => next(60) as u8,
                })
                .collect();
            let mut r = rec(&cigar, &seq, &qual);
            if next(8) == 0 {
                // Lose some of the stored qualities (and the aux) as a truncated record would.
                r.truncate(r.len() - 5 - next(l as u64 + 1) as usize);
            }
            let qlen: u32 = cigar
                .iter()
                .filter(|c| cigar_type(c.1) & 1 != 0)
                .map(|c| c.0)
                .sum();
            tails += usize::from(qlen as usize > l);
            let (mut a, mut b) = (r.clone(), r);
            assert_eq!(fold_b(&mut a, true), fold_b(&mut b, false), "{cigar:?} {l}");
            assert_eq!(a, b, "{cigar:?} {l}");
        }
        assert!(tails > 5000, "{tails}");
    }

    #[test]
    fn leading_b_is_an_error() {
        let mut r = rec(&[(1, 9), (3, 0)], b"ACG", &[1, 2, 3]);
        assert_eq!(remove_b(&mut r), -1);
        assert_ne!(r.flag() & BAM_FUNMAP, 0);
    }

    #[test]
    fn too_long_b_is_an_error() {
        let mut r = rec(&[(2, 0), (3, 9), (3, 0)], b"ACGTG", &[1, 2, 3, 4, 5]);
        assert_eq!(remove_b(&mut r), -1);
        assert_eq!(r.n_cigar(), 3);
    }

    #[test]
    fn no_seq_is_left_alone() {
        let mut r = rec(&[(3, 0), (2, 9), (3, 0)], b"", &[]);
        let before = r.clone();
        assert_eq!(remove_b(&mut r), 0);
        assert_eq!(r, before);
    }

    #[test]
    fn trailing_b_is_ignored() {
        let mut r = rec(&[(3, 0), (2, 9)], b"ACG", &[1, 2, 3]);
        assert_eq!(remove_b(&mut r), 0);
        assert_eq!(rb::cigar_ops(&r), vec![3 << 4]);
    }

    /// The long-CIGAR reads of the view_bzp fixture (samtools-written BAM: placeholder + CG).
    fn fixture_long(name: &str) -> Vec<u8> {
        use std::io::Read as _;
        let path = concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../tests/data/small/view_bzp/backs.bam"
        );
        let mut d = Vec::new();
        flate2::read::MultiGzDecoder::new(samx_core::io::open_file(path).unwrap())
            .read_to_end(&mut d)
            .unwrap();
        let le = |a: usize| i32::from_le_bytes(d[a..a + 4].try_into().unwrap()) as usize;
        let mut at = 8 + le(4);
        let nref = le(at);
        at += 4;
        for _ in 0..nref {
            at += 8 + le(at);
        }
        while at < d.len() {
            let n = le(at);
            let r = d[at + 4..at + 4 + n].to_vec();
            at += 4 + n;
            if r.qname() == name.as_bytes() {
                return r;
            }
        }
        panic!("{name} not in the fixture");
    }

    #[test]
    fn folds_b_in_a_long_cigar() {
        // Still over 65535 operations: placeholder inline, the folded CIGAR in CG, last.
        let mut r = fixture_long("lb_long");
        assert_eq!(remove_b(&mut r), 0);
        assert_eq!(r.n_cigar(), 2);
        assert_eq!(r.l_seq(), 66007);
        let real: Vec<u32> = real_cigar(&r).ops().collect();
        assert_eq!(real.len(), 65997);
        assert_eq!(*real.last().unwrap(), 11 << 4);
        assert_eq!(r.windows(4).filter(|w| w == b"CGBI").count(), 1);
        // Down to 65535 operations: inline, and no CG left.
        let mut r = fixture_long("lb_short");
        assert_eq!(remove_b(&mut r), 0);
        assert_eq!(r.n_cigar(), 65535);
        assert!(rb::find(&r, b"CG").is_none());
    }
}
