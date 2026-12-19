//! Entry point for the `view_edits` fuzz target (not a public API).

use std::collections::HashSet;

use samx_core::header::Header;
use samx_core::sort::record::{RawRecord, from_bam_block};

use super::edits::{adjust_tags, from_raw, remove_b, to_raw};
use super::pairs::RegHash;
use crate::cmd::fixmate::sanitize::{FIX_ALL, sanitize, sanitize_options};

const HEADER: &str = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n\
@SQ\tSN:c\tLN:5\n";
const REF_LENS: [i64; 3] = [1000, 100_000, 5];

/// Input layout: `<option bits><-z argument>\t<region>\n<records>`, each record a little-endian
/// `u32` length and that many bytes of BAM record body. Records that pass `bam_read1` validation
/// go through `view -z` (`bam_sanitize`), `-B` (`bam_remove_B`), `-x` / `--keep-tag` and the
/// noodles round trip the SAM and CRAM paths use; the region goes through `-P`'s region hash.
/// Must never panic.
pub fn fuzz_records(data: &[u8]) {
    let (line, mut body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let (bits, rest) = match line {
        [b, rest @ ..] => (*b, rest),
        [] => (0, line),
    };
    let (z, region) = match rest.iter().position(|&b| b == b'\t') {
        Some(p) => (&rest[..p], &rest[p + 1..]),
        None => (rest, &rest[..0]),
    };
    let flags = match sanitize_options(&String::from_utf8_lossy(z)) {
        Ok(f) if !z.is_empty() => f,
        _ => FIX_ALL,
    };
    let region = String::from_utf8_lossy(region).into_owned();
    if let Ok((h, _)) = RegHash::build(None, std::slice::from_ref(&region)) {
        let _ = h.overlaps(b"a", 0, 100);
        let _ = h.overlaps(region.as_bytes(), -1, i64::MAX);
    }
    let set: HashSet<[u8; 2]> = [*b"RG", *b"NM", *b"MD"].into_iter().collect();
    let (keep, remove) = match bits >> 2 & 3 {
        1 => (Some(&set), None),
        2 => (None, Some(&set)),
        _ => (None, None),
    };
    let Ok(header) = Header::from_text(HEADER.as_bytes().to_vec()) else {
        return;
    };
    let mut out = Vec::new();
    let mut n = 0;
    while body.len() >= 4 && n < 256 {
        let len = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let len = len.min(body.len() - 4);
        let mut rec = body[4..4 + len].to_vec();
        body = &body[4 + len..];
        n += 1;
        if from_bam_block(&mut rec, 3).is_err() {
            continue;
        }
        if bits & 1 != 0 && sanitize(&REF_LENS, &mut rec, flags).is_err() {
            continue;
        }
        if bits & 2 != 0 {
            let _ = remove_b(&mut rec);
        }
        if adjust_tags(keep, remove, &mut rec).is_err() {
            continue;
        }
        // `-z` can soft-clip a deletion past the reference end, and `-B` then gives the record
        // hundreds of millions of bases; the round trip is the same code on a short one.
        if rec.l_seq() > 1 << 20 {
            continue;
        }
        if let Ok(buf) = from_raw(&rec) {
            let _ = to_raw(&header, &buf, &mut out);
        }
    }
}

/// Fuzz `view --output-fmt-option reuse-blocks=1` block scanner/copier on both raw bytes
/// (corrupt BGZF headers/CRCs/truncation) and synthesized multi-block BGZF streams (verifying
/// inflated output parity against sequential record validation + filtering). Must never panic.
pub fn fuzz_reuse_blocks(data: &[u8]) {
    use std::io::{self, Cursor, Write};
    use std::sync::{Arc, Mutex};

    use samx_core::bgzf_out::{BgzfWriter, RawBlockReader};

    #[derive(Clone)]
    struct SharedBuf(Arc<Mutex<Vec<u8>>>);
    impl Write for SharedBuf {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    if data.len() < 2 {
        return;
    }
    let mode = data[0];
    let param = data[1];
    let body = &data[2..];

    if mode & 1 == 0 {
        // Raw-bytes mode: fuzz RawBlockReader + Copier on arbitrary/corrupt BGZF bytes.
        let mut blocks = RawBlockReader::new(Cursor::new(body), 0);
        let w = BgzfWriter::new(Box::new(io::sink()), 1, 1);
        let mut copier = super::reuse::Copier::new(w, 3, Box::new(|_| Ok(true)), None);
        let _ = copier.copy(&mut blocks, usize::from(param));
        let (w, _) = copier.into_parts();
        let _ = w.finish();
        return;
    }

    // Valid multi-block BGZF parity mode: pack `body` into multiple small BGZF blocks so
    // records both fit within single blocks (reused) and span boundaries (rewritten), then
    // verify inflated output matches sequential `from_bam_block` + filter byte-for-byte.
    // Clamp `skip` to the first synthesized BGZF block so `Copier` (which skips within block 0)
    // and the sequential reference loop start from the exact same offset.
    let first_chunk = if body.is_empty() {
        0
    } else {
        (8 + usize::from(body[0] & 63)).min(body.len())
    };
    let skip = usize::from(param & 31).min(first_chunk);
    let keep_mask = (param >> 5) & 7;
    let keep_fn = move |rec: &[u8]| -> bool {
        if keep_mask == 0 {
            true
        } else {
            (rec.first().copied().unwrap_or(0) ^ keep_mask) & 3 != 0
        }
    };

    let in_buf = SharedBuf(Arc::new(Mutex::new(Vec::new())));
    let mut bw = BgzfWriter::new(Box::new(in_buf.clone()), 1, 1);
    let mut pos = 0usize;
    let mut chunk_idx = 0usize;
    while pos < body.len() {
        let step = 8 + usize::from(body[chunk_idx % body.len()] & 63);
        let end = (pos + step).min(body.len());
        if bw.write(&body[pos..end]).is_err() || bw.flush().is_err() {
            return;
        }
        pos = end;
        chunk_idx += 1;
    }
    if bw.finish().is_err() {
        return;
    }
    let bgzf_in = in_buf.0.lock().unwrap().clone();

    let out_buf = SharedBuf(Arc::new(Mutex::new(Vec::new())));
    let mut blocks = RawBlockReader::new(Cursor::new(bgzf_in.as_slice()), 0);
    let w = BgzfWriter::new(Box::new(out_buf.clone()), 1, 1);
    let mut copier = super::reuse::Copier::new(w, 3, Box::new(move |rec| Ok(keep_fn(rec))), None);
    let copy_res = copier.copy(&mut blocks, skip);
    let (w, _) = copier.into_parts();
    if w.finish().is_err() {
        return;
    }

    // Compute expected inflated payload sequentially.
    let mut expected = Vec::new();
    let mut rem = &body[skip..];
    let mut seq_ok = true;
    while !rem.is_empty() {
        if rem.len() < 4 {
            seq_ok = false;
            break;
        }
        let len = u32::from_le_bytes([rem[0], rem[1], rem[2], rem[3]]) as usize;
        rem = &rem[4..];
        if rem.len() < len {
            seq_ok = false;
            break;
        }
        let mut rec = rem[..len].to_vec();
        rem = &rem[len..];
        if from_bam_block(&mut rec, 3).is_err() {
            seq_ok = false;
            break;
        }
        if keep_fn(&rec) {
            expected.extend_from_slice(&(rec.len() as u32).to_le_bytes());
            expected.extend_from_slice(&rec);
        }
    }

    assert_eq!(
        copy_res.is_ok(),
        seq_ok,
        "reuse-blocks error/ok disagreed with sequential validation"
    );
    if seq_ok {
        let bgzf_out = out_buf.0.lock().unwrap().clone();
        let mut rd = RawBlockReader::new(Cursor::new(bgzf_out.as_slice()), 0);
        let mut inflated = Vec::new();
        while let Some((_, plain)) = rd.next_block().expect("valid output BGZF") {
            inflated.extend_from_slice(&plain);
        }
        assert_eq!(
            inflated, expected,
            "reuse-blocks inflated bytes diverged from sequential output"
        );
    }
}

/// Fuzz parallel BAM-to-plain-SAM formatting (`sam_par` batching + `try_format_record`)
/// against sequential `sam::format_record`: must match byte-for-byte and never panic.
pub fn fuzz_sam_par(data: &[u8]) {
    use samx_core::io::ordered_batches;
    use samx_core::raw::sam;

    const NAMES: [&[u8]; 3] = [b"a", b"b", b"c"];
    let mut recs: Vec<Vec<u8>> = Vec::new();
    let mut body = data;
    while body.len() >= 4 && recs.len() < 128 {
        let len = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let len = len.min(body.len() - 4);
        let mut rec = body[4..4 + len].to_vec();
        body = &body[4 + len..];
        if from_bam_block(&mut rec, 3).is_ok() && rec.l_seq() <= 4096 {
            recs.push(rec);
        }
    }
    if recs.is_empty() {
        return;
    }

    let mut expected = Vec::new();
    for rec in &recs {
        if sam::format_record(&NAMES, rec, &mut expected).is_err() {
            return;
        }
    }

    #[derive(Default)]
    struct Batch {
        raw: Vec<u8>,
        text: Vec<u8>,
        ends: Vec<(usize, usize)>,
    }
    let mut idx = 0usize;
    let mut got = Vec::new();
    let res = ordered_batches(
        2,
        || {
            move |batch: &mut Batch| {
                batch.text.clear();
                let mut start = 0;
                for (end, line_end) in &mut batch.ends {
                    if sam::try_format_record(&NAMES, &batch.raw[start..*end], &mut batch.text)
                        .is_err()
                    {
                        break;
                    }
                    *line_end = batch.text.len();
                    start = *end;
                }
            }
        },
        |batch| {
            batch.raw.clear();
            batch.ends.clear();
            let mut n = 0;
            while idx < recs.len() && n < 4 {
                batch.raw.extend_from_slice(&recs[idx]);
                batch.ends.push((batch.raw.len(), 0));
                idx += 1;
                n += 1;
            }
            !batch.ends.is_empty()
        },
        |batch| {
            let (mut start, mut line_start) = (0, 0);
            for &(end, mut line_end) in &batch.ends {
                let rec = &batch.raw[start..end];
                if line_end == 0 {
                    batch.text.truncate(line_start);
                    sam::format_record(&NAMES, rec, &mut batch.text)?;
                    line_end = batch.text.len();
                }
                got.extend_from_slice(&batch.text[line_start..line_end]);
                (start, line_start) = (end, line_end);
            }
            Ok(true)
        },
    );
    assert!(res.is_ok(), "ordered_batches failed: {res:?}");
    assert_eq!(
        got, expected,
        "parallel SAM formatting diverged from scalar"
    );
}
