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

/// Fuzz `view --output-fmt-option reuse-blocks=1` block scanner/copier on arbitrary BGZF bytes.
/// Must never panic.
pub fn fuzz_reuse_blocks(data: &[u8]) {
    use std::io::{self, Cursor};

    use samx_core::bgzf_out::{BgzfWriter, RawBlockReader};

    let (skip, body) = match data {
        [s, rest @ ..] => (usize::from(*s), rest),
        [] => return,
    };
    let mut blocks = RawBlockReader::new(Cursor::new(body), 0);
    let w = BgzfWriter::new(Box::new(io::sink()), 1, 1);
    let mut copier = super::reuse::Copier::new(w, 3, Box::new(|_| Ok(true)), None);
    let _ = copier.copy(&mut blocks, skip);
    let (w, _) = copier.into_parts();
    let _ = w.finish();
}
