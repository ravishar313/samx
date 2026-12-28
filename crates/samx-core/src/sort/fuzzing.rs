//! Entry point for the `sort_records` fuzz target (not a public API).

use std::io;

use super::engine::{Batch, Merger, Source, sort_blocks};
use super::order::{ByTag, Coordinate, Order, QueryName, TemplateCoordinate};
use super::output::{OutKind, RecordWriter};
use super::record::from_bam_block;
use super::{parse_mem_arg, strtol0};
use crate::header::Header;

const HEADER: &str = "@HD\tVN:1.6\n@SQ\tSN:a\tLN:1000\n@SQ\tSN:b\tLN:100000\n@SQ\tSN:c\tLN:5\n\
@RG\tID:r1\tLB:l1\n@RG\tID:r2\tLB:l0\n@RG\tID:r3\n";

/// Input layout: `<-m argument>\n<tag (2 bytes)><records>`, each record a little-endian `u32`
/// length and that many bytes of BAM record body. Records go through `bam_read1` validation,
/// every sort order (key, klib merge sort, chunked k-way merge) and the BAM and SAM writers.
/// Must never panic.
pub fn fuzz_records(data: &[u8]) {
    let (line, rest) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let _ = parse_mem_arg(&String::from_utf8_lossy(line));
    let _ = strtol0(line);
    let (tag, mut body) = match rest {
        [a, b, tail @ ..] => ([*a, *b], tail),
        _ => return,
    };
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 512 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    let Ok(header) = Header::from_text(HEADER.as_bytes().to_vec()) else {
        return;
    };
    run(&Coordinate, &recs, &header);
    run(&QueryName { natural: true }, &recs, &header);
    run(&QueryName { natural: false }, &recs, &header);
    for by_name in [false, true] {
        let o = ByTag {
            tag,
            by_name,
            natural: tag[0] & 1 == 0,
        };
        run(&o, &recs, &header);
    }
    if let Ok(o) = TemplateCoordinate::new(header.text()) {
        run(&o, &recs, &header);
    }
}

fn run<O: Order>(o: &O, recs: &[Vec<u8>], header: &Header) {
    let mut batch = Batch::new();
    for r in recs {
        if let Ok(k) = o.key(r) {
            batch.push(k, r);
        }
    }
    // Three "threads" so that inputs with 192+ records are split into chunks and merged.
    let bounds = sort_blocks(o, &mut batch, 3, 1);
    let srcs = bounds
        .iter()
        .map(|&(a, b)| Source::Mem {
            entries: &batch.entries[a..b],
            at: 0,
        })
        .collect();
    let mut bam = RecordWriter::new(Box::new(io::sink()), OutKind::Bam, 1, 1);
    let mut sam = RecordWriter::new(Box::new(io::sink()), OutKind::Sam, -1, 1);
    let _ = bam.write_header(header);
    let _ = bam.start_index(header, 0);
    let _ = Merger::new(o, &batch.arena, srcs).run(|rec| {
        let _ = bam.write_record(header, rec);
        let _ = sam.write_record(header, rec);
        Ok(())
    });
    let _ = bam.finish();
    let _ = sam.finish();
}

/// Entry point for the `merge_records` fuzz target. Layout: `<flags><seed byte>`, header text A,
/// `\0\0`, header text B, `\0\0`, then records (little-endian `u32` length and body each).
/// Exercises the header merge (RG/PG id collisions, SQ order) and `bam_translate`.
pub fn fuzz_merge(data: &[u8]) {
    let [flags, seed, rest @ ..] = data else {
        return;
    };
    let find = |s: &[u8]| s.windows(2).position(|w| w == [0, 0]);
    let Some(i) = find(rest) else { return };
    let (a, rest) = (&rest[..i], &rest[i + 2..]);
    let Some(j) = find(rest) else { return };
    let (b, mut body) = (&rest[..j], &rest[j + 2..]);
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 256 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    super::merge::fuzz_translate([a, b], *flags, i64::from(*seed), recs);
}
