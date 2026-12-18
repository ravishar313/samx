//! Ordered, speculative BAM-to-plain-SAM formatting for unmodified records.

use std::io;

use samx_core::io::{AlignmentReader, ordered_batches};
use samx_core::raw::{RawRecord as _, sam};

use super::{Ctx, write_failed};

#[derive(Default)]
struct Batch {
    raw: Vec<u8>,
    text: Vec<u8>,
    ends: Vec<(usize, usize)>,
    error: Option<io::Error>,
}

impl Batch {
    fn format(&mut self, names: &[&[u8]]) {
        self.text.clear();
        let mut start = 0;
        for (end, line_end) in &mut self.ends {
            if sam::try_format_record(names, &self.raw[start..*end], &mut self.text).is_err() {
                break;
            }
            *line_end = self.text.len();
            start = *end;
        }
    }
}

pub(super) fn eligible(ctx: &mut Ctx<'_>) -> bool {
    let settings = ctx.s;
    !settings.is_count
        && ctx.un_out.is_none()
        && !settings.remove_b
        && settings.sanitize == 0
        && settings.min_qlen <= 0
        && settings.min_mapq <= 0
        && settings.flag_on == 0
        && settings.flag_off == 0
        && settings.flag_alloff == 0
        && settings.flag_anyon == 0
        && settings.bed.is_none()
        && settings.subsam_frac <= 0.0
        && settings.rghash.is_none()
        && !settings.exclude_no_rg
        && settings.tag.is_none()
        && settings.rnhash.is_none()
        && settings.library.is_none()
        && settings.filter.is_none()
        && ctx
            .out
            .as_mut()
            .is_some_and(|writer| writer.plain_sam_mut().is_some())
}

pub(super) fn run(
    reader: &mut AlignmentReader,
    ctx: &mut Ctx<'_>,
    n_targets: i32,
    threads: usize,
) -> io::Result<()> {
    let names = &ctx.names;
    let out = ctx
        .out
        .as_mut()
        .and_then(|writer| writer.plain_sam_mut())
        .expect("plain SAM output");
    let mut record = Vec::new();
    ordered_batches(
        threads,
        || move |batch: &mut Batch| batch.format(names),
        |batch| {
            batch.raw.clear();
            batch.ends.clear();
            while batch.raw.len() < 256 * 1024 {
                match reader
                    .next_raw_bam(n_targets, &mut record)
                    .expect("BAM input")
                {
                    Ok(true) => {
                        batch.raw.extend_from_slice(&record);
                        batch.ends.push((batch.raw.len(), 0));
                    }
                    Ok(false) => return false,
                    Err(err) => {
                        batch.error = Some(err);
                        return false;
                    }
                }
            }
            true
        },
        |batch| {
            let (mut start, mut line_start) = (0, 0);
            for &(end, mut line_end) in &batch.ends {
                let rec = &batch.raw[start..end];
                ctx.last_tid = rec.tid();
                ctx.processed += 1;
                if line_end == 0 {
                    batch.text.truncate(line_start);
                    sam::format_record(names, rec, &mut batch.text).map_err(write_failed(false))?;
                    line_end = batch.text.len();
                }
                out.write_all(&batch.text[line_start..line_end])
                    .map_err(write_failed(false))?;
                ctx.count += 1;
                (start, line_start) = (end, line_end);
            }
            if let Some(err) = batch.error.take() {
                return Err(err);
            }
            Ok(true)
        },
    )
}
