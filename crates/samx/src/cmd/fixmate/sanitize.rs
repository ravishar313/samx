//! `bam_sanitize` and `bam_sanitize_options` (samtools 1.25 `bam_mate.c`), on raw records.

use samx_core::sort::record::RawRecord;

use crate::cmd::rawbam::{self as rb, *};

pub const FIX_POS: u32 = 2;
pub const FIX_MQUAL: u32 = 4;
pub const FIX_UNMAP: u32 = 8;
pub const FIX_CIGAR: u32 = 16;
pub const FIX_AUX: u32 = 32;
pub const FIX_CIGDUP: u32 = 64;
pub const FIX_CIGARX: u32 = 128;
pub const FIX_ALL: u32 = 127;

/// `bam_sanitize_options`: `Err` holds the message `print_error("sanitize", …)` prints.
pub fn sanitize_options(s: &str) -> Result<u32, String> {
    let b = s.as_bytes();
    let mut opt = 0u32;
    let mut i = 0;
    let starts = |at: usize, kw: &[u8]| b.len() >= at + kw.len() && &b[at..at + kw.len()] == kw;
    while i < b.len() {
        while i < b.len() && b[i] == b',' {
            i += 1;
        }
        let start = i;
        while i < b.len() && b[i] != b',' {
            i += 1;
        }
        if starts(start, b"all") || b.get(start) == Some(&b'*') {
            opt = FIX_ALL;
        } else if starts(start, b"none") || starts(start, b"off") {
            opt = 0;
        } else if starts(start, b"on") {
            opt = FIX_MQUAL | FIX_UNMAP | FIX_CIGAR | FIX_AUX;
        } else if starts(start, b"pos") {
            opt |= FIX_POS;
        } else if starts(start, b"mqual") {
            opt |= FIX_MQUAL;
        } else if starts(start, b"unmap") {
            opt |= FIX_UNMAP;
        } else if starts(start, b"cigdup") {
            opt |= FIX_CIGDUP;
        } else if starts(start, b"cigarx") {
            opt |= FIX_CIGARX | FIX_CIGDUP;
        } else if starts(start, b"cigar") {
            opt |= FIX_CIGAR;
        } else if starts(start, b"aux") {
            opt |= FIX_AUX;
        } else {
            return Err(format!(
                "Unrecognised keyword {}\n",
                String::from_utf8_lossy(&b[start..i])
            ));
        }
    }
    Ok(opt)
}

/// `bam_cigar_gen` with C `int` arithmetic.
fn cigar_gen(len: i64, op: u32) -> u32 {
    ((len as i32 as u32) << 4) | op
}

/// `bam_trim`: trim the alignment to end at reference position `end`; the rest becomes soft
/// clip.
fn trim(rec: &mut Vec<u8>, end: i64) {
    let mut cigar = rb::cigar_ops(rec);
    let n = cigar.len();
    let mut pos = rec.pos() as i64;
    let (mut op, mut oplen) = (0u32, 0i64);
    let mut i = 0;
    while i < n {
        op = cigar[i] & 0xf;
        oplen = (cigar[i] >> 4) as i64;
        if cigar_type(op) & 2 == 0 {
            i += 1;
            continue;
        }
        pos += oplen;
        if pos > end {
            break;
        }
        i += 1;
    }
    if i == n {
        return;
    }
    let mut old_i = i;
    let mut new: Vec<u32> = Vec::new();
    if pos - oplen < end {
        cigar[old_i] = cigar_gen(end - (pos - oplen), op);
        old_i += 1;
        new.push(cigar_gen(pos - end, BAM_CSOFT_CLIP));
    } else if pos > end {
        or_flag(rec, BAM_FUNMAP);
        clear_flag(rec, BAM_FPROPER_PAIR);
    } else {
        new.push(cigar_gen(oplen, BAM_CSOFT_CLIP));
    }
    for &c in &cigar[i + 1..] {
        let op = c & 0xf;
        let oplen = (c >> 4) as i64;
        if op == BAM_CHARD_CLIP {
            new.push(c);
        } else if let Some(last) = new.last_mut() {
            *last = cigar_gen(((*last >> 4) as i64) + oplen, BAM_CSOFT_CLIP);
        }
    }
    let mut out = cigar[..old_i].to_vec();
    out.extend_from_slice(&new);
    if out.len() != n || out != rb::cigar_ops(rec) {
        rb::set_cigar(rec, &out);
    }
}

/// Aux tags as `bam_aux_first`/`bam_aux_next` walk them for the sanitizer: `(start, end)` of
/// each tag, the last one running to the end of the data. `Err` on corrupted data.
fn aux_spans(rec: &[u8]) -> Result<Vec<(usize, usize)>, CorruptAux> {
    let end = rec.len();
    let mut s = rb::aux_off(rec);
    let mut out = Vec::new();
    if end - s <= 2 {
        return Ok(out);
    }
    loop {
        let next = rb::skip_aux(rec, s + 2).ok_or(CorruptAux)?;
        if end - next <= 2 {
            out.push((s, end));
            return Ok(out);
        }
        out.push((s, next));
        s = next;
    }
}

/// `bam_sanitize(h, b, flags)`; `ref_lens` are the header's reference lengths. `Err` is
/// htslib's -1 (corrupted aux data).
pub fn sanitize(ref_lens: &[i64], rec: &mut Vec<u8>, flags: u32) -> Result<(), CorruptAux> {
    if flags & FIX_POS != 0 && rec.tid() < 0 {
        set_pos(rec, -1);
        if flags & FIX_UNMAP != 0 {
            or_flag(rec, BAM_FUNMAP);
        }
    }
    if flags & FIX_CIGAR != 0 && rec.flag() & BAM_FUNMAP == 0 {
        if rec.pos() < 0 && flags & FIX_UNMAP != 0 {
            or_flag(rec, BAM_FUNMAP);
        } else {
            let rlen = usize::try_from(rec.tid())
                .ok()
                .and_then(|t| ref_lens.get(t))
                .copied()
                .unwrap_or(0);
            if rec.pos() as i64 >= rlen && flags & FIX_UNMAP != 0 {
                or_flag(rec, BAM_FUNMAP);
                if flags & FIX_POS != 0 {
                    set_tid(rec, -1);
                    set_pos(rec, -1);
                }
            } else if endpos(rec) > rlen {
                trim(rec, rlen);
            }
        }
    }
    if rec.flag() & BAM_FUNMAP != 0 {
        if flags & FIX_CIGAR != 0 && rec.n_cigar() > 0 {
            rb::set_cigar(rec, &[]);
        }
        if flags & FIX_MQUAL != 0 {
            set_mapq(rec, 0);
        }
        if flags & FIX_AUX != 0 {
            let spans = aux_spans(rec)?;
            if spans
                .iter()
                .any(|&(s, _)| matches!(&rec[s..s + 2], b"NM" | b"MD" | b"CG" | b"SM"))
            {
                let start = rb::aux_off(rec);
                let mut kept = Vec::with_capacity(rec.len() - start);
                for &(s, e) in &spans {
                    if !matches!(&rec[s..s + 2], b"NM" | b"MD" | b"CG" | b"SM") {
                        kept.extend_from_slice(&rec[s..e]);
                    }
                }
                rec.truncate(start);
                rec.extend_from_slice(&kept);
            }
        }
    }
    if flags & FIX_CIGARX != 0 && rec.flag() & BAM_FUNMAP == 0 {
        let mut ops = rb::cigar_ops(rec);
        let mut changed = false;
        for c in &mut ops {
            let op = *c & 0xf;
            if op == BAM_CEQUAL || op == BAM_CDIFF {
                *c = (*c & !0xf) | BAM_CMATCH;
                changed = true;
            }
        }
        if changed {
            rb::set_cigar(rec, &ops);
        }
    }
    if flags & FIX_CIGDUP != 0 && rec.flag() & BAM_FUNMAP == 0 {
        let cigf = rb::cigar_ops(rec);
        let mut cigt: Vec<u32> = Vec::with_capacity(cigf.len());
        let mut last_op: u32 = u32::MAX;
        let mut last_len: i32 = 0;
        for &c in &cigf {
            let op = c & 0xf;
            let mut len = (c >> 4) as i32;
            if op == last_op {
                if last_len.wrapping_add(len) >= 1 << 28 {
                    let j = cigt.len();
                    cigt[j - 1] = cigar_gen(((1 << 28) - 1) as i64, op);
                    len = len.wrapping_sub((1 << 28) - 1);
                    cigt.push(cigar_gen(len as i64, op));
                } else {
                    let j = cigt.len();
                    len = last_len.wrapping_add(len);
                    cigt[j - 1] = cigar_gen(len as i64, op);
                }
            } else if len > 0 {
                cigt.push(c);
            }
            if len > 0 {
                last_op = op;
                last_len = len;
            }
        }
        if cigt.len() != cigf.len() || cigt != cigf {
            rb::set_cigar(rec, &cigt);
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options() {
        assert_eq!(sanitize_options("all"), Ok(FIX_ALL));
        assert_eq!(sanitize_options("*"), Ok(FIX_ALL));
        assert_eq!(sanitize_options("off,pos"), Ok(FIX_POS));
        assert_eq!(
            sanitize_options("on"),
            Ok(FIX_MQUAL | FIX_UNMAP | FIX_CIGAR | FIX_AUX)
        );
        assert_eq!(sanitize_options("cigarx"), Ok(FIX_CIGARX | FIX_CIGDUP));
        assert_eq!(sanitize_options("cigar,aux"), Ok(FIX_CIGAR | FIX_AUX));
        assert_eq!(sanitize_options(""), Ok(0));
        assert!(sanitize_options("pos,").is_err());
        assert!(sanitize_options("bogus").is_err());
    }
}
