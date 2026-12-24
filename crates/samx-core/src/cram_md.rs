//! htslib's automatic MD/NM generation on CRAM decode.
//!
//! `hts_open` sets `CRAM_OPT_DECODE_MD = -1` (auto) for CRAM input, so samtools adds `MD:Z` and
//! `NM:i` to every record that is placed on a reference, has a sequence and lacks them (unless the
//! record's `cF` CRAM-flags tag bit 1/2 says not to). They are appended after the stored tags, MD
//! first. noodles doesn't do this, so samx does it after decoding.

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record::data::field::Tag;
use noodles::sam::alignment::record_buf::data::field::Value;

const CF: Tag = Tag::new(b'c', b'F');

/// Fill MD/NM on `record` given its reference sequence bytes (whole reference, 0-based).
pub fn fill(record: &mut RecordBuf, reference: &[u8], header: &noodles::sam::Header) {
    // cF: htslib strips it from the output and honours bits 1 (no MD) and 2 (no NM).
    let cf = shift_remove(record, CF).map(|v| match v {
        Value::UInt8(n) => u32::from(n),
        Value::Int8(n) => n as u32,
        Value::UInt16(n) => u32::from(n),
        Value::Int16(n) => n as u32,
        Value::UInt32(n) => n,
        Value::Int32(n) => n as u32,
        _ => 0,
    });
    let cf = cf.unwrap_or(0);
    let has_md = record.data().get(&Tag::MISMATCHED_POSITIONS).is_some() || cf & 1 != 0;
    let has_nm = record.data().get(&Tag::EDIT_DISTANCE).is_some() || cf & 2 != 0;
    if has_md && has_nm {
        return;
    }
    // htslib generates MD/NM in `cram_decode_seq`, which only runs for mapped reads
    // (`!(flag & BAM_FUNMAP)`): an unmapped read placed at its mate's position gets neither.
    if record.flags().is_unmapped()
        || record.reference_sequence_id().is_none()
        || record.sequence().is_empty()
    {
        return;
    }
    let Some(start) = record.alignment_start() else {
        return;
    };
    let mut rpos = usize::from(start) - 1;
    let seq = record.sequence().as_ref();
    let mut qpos = 0usize;
    let mut md = String::with_capacity(16);
    let mut dist: u32 = 0;
    let mut nm: i64 = 0;
    let rbase = |i: usize| reference.get(i).map(|b| b.to_ascii_uppercase());
    for op in record.cigar().as_ref() {
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                // Fast path: the whole op matches the reference without reference `N`s
                // (htslib `cram_decode_seq` treats reference `N` as a mismatch even vs query `N`).
                if let (Some(q), Some(r)) =
                    (seq.get(qpos..qpos + len), reference.get(rpos..rpos + len))
                    && q.eq_ignore_ascii_case(r)
                    && !r.iter().any(|&b| b == b'N' || b == b'n')
                {
                    dist += len as u32;
                    qpos += len;
                    rpos += len;
                    continue;
                }
                for k in 0..len {
                    let q = seq.get(qpos + k).map(|b| b.to_ascii_uppercase());
                    match (q, rbase(rpos + k)) {
                        (Some(q), Some(r)) if q == r && r != b'N' => dist += 1,
                        (_, Some(r)) => {
                            push_u32(&mut md, dist);
                            md.push(r as char);
                            dist = 0;
                            nm += 1;
                        }
                        (_, None) => dist += 1,
                    }
                }
                qpos += len;
                rpos += len;
            }
            Kind::Insertion => {
                qpos += len;
                nm += len as i64;
            }
            Kind::SoftClip => qpos += len,
            Kind::Deletion => {
                push_u32(&mut md, dist);
                md.push('^');
                for k in 0..len {
                    md.push(rbase(rpos + k).unwrap_or(b'N') as char);
                }
                dist = 0;
                nm += len as i64;
                rpos += len;
            }
            Kind::Skip => rpos += len,
            Kind::HardClip | Kind::Pad | Kind::Back => {}
        }
    }
    push_u32(&mut md, dist);
    // The read group decoded from the CRAM RG data series comes last from noodles; htslib adds it
    // after the generated MD/NM. An RG naming a read group missing from the header was stored as a
    // plain aux tag (htslib warns "Missing @RG header" when writing), so it stays before MD/NM.
    let rg = match record.data().iter().last() {
        Some((Tag::READ_GROUP, Value::String(id)))
            if header
                .read_groups()
                .keys()
                .any(|k| k.as_slice() == id.as_slice()) =>
        {
            shift_remove(record, Tag::READ_GROUP)
        }
        _ => None,
    };
    if !has_md {
        record
            .data_mut()
            .insert(Tag::MISMATCHED_POSITIONS, Value::String(md.into()));
    }
    if !has_nm {
        // htslib stores NM with the smallest integer type that fits; SAM text prints `i` anyway.
        let v = if nm <= i64::from(u8::MAX) {
            Value::UInt8(nm as u8)
        } else if nm <= i64::from(u16::MAX) {
            Value::UInt16(nm as u16)
        } else {
            Value::UInt32(nm as u32)
        };
        record.data_mut().insert(Tag::EDIT_DISTANCE, v);
    }
    if let Some(rg) = rg {
        record.data_mut().insert(Tag::READ_GROUP, rg);
    }
}

/// Remove `tag` keeping the order of the other fields (noodles' `Data::remove` swaps in the last).
fn shift_remove(record: &mut RecordBuf, tag: Tag) -> Option<Value> {
    record.data_mut().shift_remove(&tag).map(|(_, v)| v)
}

/// Append the decimal digits of `n`.
fn push_u32(out: &mut String, n: u32) {
    let mut buf = [0u8; 10];
    let mut i = buf.len();
    let mut n = n;
    loop {
        i -= 1;
        buf[i] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    // SAFETY-free: the bytes are ASCII digits.
    out.extend(buf[i..].iter().map(|&b| b as char));
}
