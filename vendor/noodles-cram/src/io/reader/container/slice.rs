mod header;
pub mod reader;
mod records;

use std::{borrow::Cow, io, iter, sync::Arc};

use noodles_core::Position;
use noodles_fasta as fasta;
use noodles_sam as sam;

pub use self::records::Records;
use self::{
    header::read_header,
    reader::{ExternalDataReaders, Reader},
    records::{Record, record::Name},
};
use super::block::read_block_as_with_opts;
use crate::{
    calculate_normalized_sequence_digest,
    container::{
        CompressionHeader, ReferenceSequenceContext,
        block::{self, ContentType},
        slice::Header,
    },
    io::BitReader,
};

/// A container slice.
///
/// A slice contains a header, a core data block, and one or more external blocks. This is where
/// the CRAM records are stored.
pub struct Slice<'c> {
    header: Header,
    src: &'c [u8],
    // samx patch: CRAM 2.x block framing.
    legacy: bool,
    // samx patch: skip block CRC32 verification (`CRAM_OPT_IGNORE_MD5`).
    ignore_crc32: bool,
}

impl<'c> Slice<'c> {
    pub(crate) fn header(&self) -> &Header {
        &self.header
    }

    #[allow(clippy::type_complexity)]
    pub fn decode_blocks(
        &self,
    ) -> io::Result<(Cow<'c, [u8]>, Vec<(block::ContentId, Cow<'c, [u8]>)>)> {
        self.decode_blocks_except(&std::collections::HashSet::new())
    }

    /// samx patch: like [`Self::decode_blocks`], leaving the external blocks in `skip` out
    /// (not decompressed; see `reader::skip`).
    #[allow(clippy::type_complexity)]
    pub(crate) fn decode_blocks_except(
        &self,
        skip: &std::collections::HashSet<block::ContentId>,
    ) -> io::Result<(Cow<'c, [u8]>, Vec<(block::ContentId, Cow<'c, [u8]>)>)> {
        let mut src = self.src;

        let block =
            read_block_as_with_opts(&mut src, ContentType::CoreData, self.legacy, self.ignore_crc32)?;
        let core_data_src = block.decode()?;

        // samx patch: a slice header with no blocks (it needs the core block) is an error, not an
        // underflow; the count comes from the data, so the reservation is bounded.
        let external_data_block_count =
            self.header.block_count().checked_sub(1).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid slice block count")
            })?;
        let mut external_data_srcs = Vec::with_capacity(external_data_block_count.min(1024));
        for _ in 0..external_data_block_count {
            let block = read_block_as_with_opts(
                &mut src,
                ContentType::ExternalData,
                self.legacy,
                self.ignore_crc32,
            )?;
            if !skip.contains(&block.content_id) {
                external_data_srcs.push((block.content_id, block.decode()?));
            }
        }

        Ok((core_data_src, external_data_srcs))
    }

    /// Reads and returns a list of raw records in this slice.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::io;
    /// use noodles_cram::{self as cram, io::reader::Container};
    /// use noodles_fasta as fasta;
    ///
    /// let data = [];
    /// let mut reader = cram::io::Reader::new(&data[..]);
    /// let header = reader.read_header()?;
    ///
    /// let mut container = Container::default();
    ///
    /// while reader.read_container(&mut container)? != 0 {
    ///     let compression_header = container.compression_header()?;
    ///
    ///     for result in container.slices() {
    ///         let slice = result?;
    ///
    ///         let (core_data_src, external_data_srcs) = slice.decode_blocks()?;
    ///
    ///         let records = slice.records(
    ///             fasta::Repository::default(),
    ///             &header,
    ///             &compression_header,
    ///             &core_data_src,
    ///             &external_data_srcs,
    ///         )?;
    ///
    ///         // ...
    ///     }
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn records<'h: 'c, 'ch: 'c>(
        &self,
        reference_sequence_repository: fasta::Repository,
        header: &'h sam::Header,
        compression_header: &'ch CompressionHeader,
        core_data_src: &'c [u8],
        external_data_srcs: &'c [(block::ContentId, Cow<'c, [u8]>)],
    ) -> io::Result<Records<'c>> {
        self.records_with(
            Some(reference_sequence_repository),
            header,
            compression_header,
            core_data_src,
            external_data_srcs,
            reader::Skip::default(),
            false,
        )
    }

    /// samx patch: [`Self::records`] with series left unread (`skip`). Without a repository no
    /// reference sequence is fetched (minimal decoding does not resolve read bases).
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn records_with<'h: 'c, 'ch: 'c>(
        &self,
        reference_sequence_repository: Option<fasta::Repository>,
        header: &'h sam::Header,
        compression_header: &'ch CompressionHeader,
        core_data_src: &'c [u8],
        external_data_srcs: &'c [(block::ContentId, Cow<'c, [u8]>)],
        skip: reader::Skip,
        ignore_md5: bool,
    ) -> io::Result<Records<'c>> {
        let core_data_reader = BitReader::new(core_data_src);

        let mut external_data_readers = ExternalDataReaders::new();

        for (block_content_id, src) in external_data_srcs {
            external_data_readers.insert(*block_content_id, src);
        }

        let reference_sequence_context = self.header.reference_sequence_context();
        let initial_id = self.header.record_counter();

        let generate_names = !skip.names;
        let mut reader = Reader::new(
            compression_header,
            core_data_reader,
            external_data_readers,
            reference_sequence_context,
            self.header.stored_alignment_start,
            initial_id,
            skip,
        )?;

        // samx patch: like htslib, only fetch references for multi-reference slices when the
        // compression header says an external reference is required (RR).
        let reference_required = compression_header
            .preservation_map()
            .external_reference_sequence_is_required();

        let mut reference_sequences =
            if let Some(reference_sequence_repository) = &reference_sequence_repository {
                if reference_sequence_context.is_many() && reference_required {
                    ReferenceSequences::Many(Vec::new())
                } else if let Some(sequence) = get_slice_reference_sequence(
                    reference_sequence_repository,
                    header,
                    compression_header,
                    &self.header,
                    external_data_srcs,
                    ignore_md5,
                )? {
                    let n_runs = NRuns::new(&sequence, &self.header);
                    ReferenceSequences::One(sequence, n_runs)
                } else {
                    ReferenceSequences::None
                }
            } else {
                ReferenceSequences::None
            };

        let preservation_map = compression_header.preservation_map();
        let substitution_matrix = preservation_map.substitution_matrix();

        let record_count = self.header.record_count();
        // samx patch: the count comes from the file; reserve at most a bounded amount up front.
        let reserve = record_count.min(1 << 16);
        let mut records = Vec::with_capacity(reserve);

        let has_tags = preservation_map
            .tag_sets()
            .iter()
            .any(|set| !set.is_empty());

        // samx patch: records usually have several tags and features; size both from the
        // previous slice on this thread (capped by what it used) so they rarely regrow.
        let (data_hint, features_hint) = LAST_SLICE.with(|h| h.get());

        let mut data = if has_tags {
            Vec::with_capacity(reserve.max(data_hint.estimate(reserve)))
        } else {
            Vec::new()
        };

        let mut features = if matches!(reference_sequence_context, ReferenceSequenceContext::None) {
            Vec::new()
        } else {
            Vec::with_capacity(reserve.max(features_hint.estimate(reserve)))
        };

        let mut has_mates = false;

        for _ in 0..record_count {
            let mut record = reader.read_record(&mut data, &mut features)?;

            if !record.bam_flags.is_unmapped() && !record.cram_flags.sequence_is_missing() {
                record.reference_sequence_index = match &mut reference_sequences {
                    ReferenceSequences::None => None,
                    ReferenceSequences::One(..) => Some(0),
                    ReferenceSequences::Many(sequences) => {
                        let reference_sequence_id =
                            record.reference_sequence_id.ok_or_else(|| {
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    "invalid reference sequence ID",
                                )
                            })?;
                        let Some(reference_sequence_repository) = &reference_sequence_repository
                        else {
                            return Err(io::Error::other("missing reference sequence repository"));
                        };

                        let i = get_record_reference_sequence_index(
                            reference_sequence_repository,
                            header,
                            reference_sequence_id,
                            sequences,
                        )?;

                        Some(i)
                    }
                };
            }

            has_mates |= (generate_names && record.name.is_none()) || record.mate_distance.is_some();

            records.push(record);
        }

        if has_mates {
            resolve_mates(&mut records, generate_names)?;
        }

        LAST_SLICE.with(|h| {
            let (d, f) = h.get();
            h.set((
                d.update(data.len(), records.len()),
                f.update(features.len(), records.len()),
            ))
        });

        Ok(Records {
            records,
            header,
            reference_sequences,
            substitution_matrix,
            data,
            features,
        })
    }
}

/// samx patch: how many entries per record a slice's tag or feature list held.
#[derive(Clone, Copy, Default)]
struct SizeHint {
    len: usize,
    records: usize,
}

impl SizeHint {
    /// The capacity for `records` records at the last slice's ratio (plus a quarter), at most
    /// twice what the last slice used.
    fn estimate(self, records: usize) -> usize {
        if self.records == 0 {
            return 0;
        }
        let per = self.len.div_ceil(self.records);
        records
            .saturating_mul(per)
            .saturating_add(records / 4)
            .min(self.len.saturating_mul(2))
    }

    fn update(self, len: usize, records: usize) -> Self {
        if records == 0 { self } else { Self { len, records } }
    }
}

thread_local! {
    static LAST_SLICE: std::cell::Cell<(SizeHint, SizeHint)> =
        const { std::cell::Cell::new((SizeHint { len: 0, records: 0 }, SizeHint { len: 0, records: 0 })) };
}

/// Reads a slice (samx patch: of a CRAM 2.x container when `legacy`).
/// samx patch: reads a slice, honoring CRAM 2.x framing (`legacy`) and `ignore_crc32`
/// (`CRAM_OPT_IGNORE_MD5`).
pub fn read_slice_with_opts<'c>(
    src: &mut &'c [u8],
    legacy: bool,
    ignore_crc32: bool,
) -> io::Result<Slice<'c>> {
    let header = read_header(src, legacy, ignore_crc32)?;
    Ok(Slice {
        header,
        src,
        legacy,
        ignore_crc32,
    })
}

/// samx patch: `generate_names` is false when read names are not decoded (minimal decoding):
/// records keep no name instead of a generated one.
fn resolve_mates(records: &mut [Record], generate_names: bool) -> io::Result<()> {
    if generate_names && records.iter().any(|r| r.name.is_none()) {
        generate_missing_names(records);
    }

    let n = records.len();

    for i in 0..n {
        let record = &records[i];

        // samx patch: a mate line past the slice is skipped (htslib logs "Mate line out of
        // bounds" and goes on), not indexed out of bounds.
        let Some(mate_index) = next_mate_index(record, i, n) else {
            continue;
        };

        if records[mate_index].mate_distance.is_none() {
            resolve_mate_pair(records, i, mate_index);
        } else {
            resolve_mate_chain(records, i);
        }
    }

    Ok(())
}

/// samx patch: htslib's names for records stored without one (`cram_to_bam`). Each record's
/// `mate_line` is the next record of its mate chain, or for the last record of a chain its first
/// (`cram_decode_slice_xref`). A nameless record takes the stored name of its `mate_line`
/// record, else the number `record_counter + n + 1`, where `n` is its `mate_line` when that comes
/// before it and its own index otherwise (the file name prefix is added when encoding).
fn generate_missing_names(records: &mut [Record]) {
    let n = records.len();
    let mut mate_line: Vec<Option<usize>> = records
        .iter()
        .enumerate()
        .map(|(i, r)| next_mate_index(r, i, n))
        .collect();
    let mut seen = vec![false; n];
    for rec in 0..n {
        if mate_line[rec].is_none() || seen[rec] {
            continue;
        }
        let mut j = rec;
        loop {
            seen[j] = true;
            match mate_line[j] {
                None => {
                    mate_line[j] = Some(rec);
                    break;
                }
                // A malformed chain (htslib rejects the slice; noodles resolves what it can).
                Some(m) if m <= j => break,
                Some(m) => j = m,
            }
        }
    }
    let stored: Vec<bool> = records.iter().map(|r| r.name.is_some()).collect();
    for i in 0..n {
        if stored[i] {
            continue;
        }
        let m = mate_line[i];
        if let Some(m) = m.filter(|&m| stored[m]) {
            records[i].name = records[m].name.clone();
        } else {
            let k = m.filter(|&m| m < i).unwrap_or(i);
            records[i].name = Some(Name::from(records[k].id + 1));
            records[i].name_generated = true;
        }
    }
}

/// samx patch: `None` for a mate line past the `n` records of the slice (or one that overflows).
fn next_mate_index(record: &Record<'_>, i: usize, n: usize) -> Option<usize> {
    record
        .mate_distance
        .and_then(|len| i.checked_add(len)?.checked_add(1))
        .filter(|&m| m < n)
}

fn resolve_mate_pair(records: &mut [Record], i: usize, mate_index: usize) {
    let mid = i + 1;
    let (left, right) = records.split_at_mut(mid);

    let record = &mut left[i];
    let mate = &mut right[mate_index - mid];

    record.mate_distance = None;

    set_mate(record, mate);
    set_mate(mate, record);

    if mate.name.is_none() {
        mate.name = record.name.clone();
    }

    if let Some(span) = calculate_template_span([&*record, &*mate]) {
        record.template_length = span.signed(record);
        mate.template_length = span.signed(mate);
    } else {
        record.template_length = 0;
        mate.template_length = 0;
    }
}

fn resolve_mate_chain(records: &mut [Record], i: usize) {
    let n = records.len();
    let mut j = i;

    while let Some(mate_index) = next_mate_index(&records[j], j, n) {
        let mid = j + 1;
        let (left, right) = records.split_at_mut(mid);

        let record = &mut left[j];
        let mate = &mut right[mate_index - mid];
        set_mate(record, mate);

        if mate.name.is_none() {
            mate.name = record.name.clone();
        }

        j = mate_index;
    }

    let (left, right) = records.split_at_mut(j);
    let record = &mut right[0];
    let mate = &mut left[i];
    set_mate(record, mate);

    // "The TLEN field is positive for the leftmost segment of the template, negative for the
    // rightmost, and the sign for any middle segment is undefined. If segments cover the same
    // coordinates then the choice of which is leftmost and rightmost is arbitrary..."
    let segments =
        iter::successors(Some(i), |&j| next_mate_index(&records[j], j, n)).map(|j| &records[j]);
    let span = calculate_template_span(segments);

    let mut next_index = Some(i);

    while let Some(j) = next_index {
        records[j].template_length = span.map_or(0, |s| s.signed(&records[j]));
        next_index = next_mate_index(&records[j], j, n);
        records[j].mate_distance = None;
    }
}

fn set_mate(record: &mut Record, mate: &mut Record) {
    set_mate_chunk(
        &mut record.bam_flags,
        &mut record.mate_reference_sequence_id,
        &mut record.mate_alignment_start,
        mate.bam_flags,
        mate.reference_sequence_id,
        mate.alignment_start,
    );
}

fn set_mate_chunk(
    record_bam_flags: &mut sam::alignment::record::Flags,
    record_mate_reference_sequence_id: &mut Option<usize>,
    record_mate_alignment_start: &mut Option<Position>,
    mate_bam_flags: sam::alignment::record::Flags,
    mate_reference_sequence_id: Option<usize>,
    mate_alignment_start: Option<Position>,
) {
    if mate_bam_flags.is_reverse_complemented() {
        *record_bam_flags |= sam::alignment::record::Flags::MATE_REVERSE_COMPLEMENTED;
    }

    if mate_bam_flags.is_unmapped() {
        *record_bam_flags |= sam::alignment::record::Flags::MATE_UNMAPPED;
    }

    *record_mate_reference_sequence_id = mate_reference_sequence_id;
    *record_mate_alignment_start = mate_alignment_start;
}

#[derive(Clone, Copy, Debug)]
struct TemplateSpan {
    min_start: Position,
    min_start_count: usize,
    max_end: Position,
    max_end_count: usize,
    len: i32,
}

impl TemplateSpan {
    fn signed(&self, record: &Record<'_>) -> i32 {
        let is_positive = if record.alignment_start == Some(self.min_start) {
            if self.min_start_count == 1 {
                true
            } else if let Some(end) = record.alignment_end() {
                if end < self.max_end {
                    true
                } else if self.max_end_count > 1 {
                    record.bam_flags.is_first_segment()
                } else {
                    false
                }
            } else {
                false
            }
        } else {
            false
        };

        if is_positive { self.len } else { -self.len }
    }
}

// _Sequence Alignment/Map Format Specification_ (2025-08-12) § 1.4.9 "TLEN"
fn calculate_template_span<'r, 'c: 'r, I>(records: I) -> Option<TemplateSpan>
where
    I: IntoIterator<Item = &'r Record<'c>>,
{
    let mut iter = records.into_iter();

    let first_record = iter.next()?;

    if first_record.bam_flags.is_unmapped() {
        return None;
    }

    let reference_sequence_id = first_record.reference_sequence_id?;

    let mut min_start = first_record.alignment_start?;
    let mut min_start_count = 1;

    let mut max_end = first_record.alignment_end()?;
    let mut max_end_count = 1;

    for record in iter {
        if record.bam_flags.is_unmapped()
            || record.reference_sequence_id != Some(reference_sequence_id)
        {
            return None;
        }

        let start = record.alignment_start?;
        let end = record.alignment_end()?;

        if start < min_start {
            min_start = start;
            min_start_count = 1;
        } else if start == min_start {
            min_start_count += 1;
        }

        if end > max_end {
            max_end = end;
            max_end_count = 1;
        } else if end == max_end {
            max_end_count += 1;
        }
    }

    // "...the absolute value of TLEN equals the distance between the mapped end of the template
    // and the mapped start of the template, inclusively..."
    let n = usize::from(min_start).abs_diff(usize::from(max_end)) + 1;
    let len = i32::try_from(n).expect("invalid template length");

    Some(TemplateSpan {
        min_start,
        min_start_count,
        max_end,
        max_end_count,
        len,
    })
}

#[derive(Clone, Debug)]
enum ReferenceSequences<'c> {
    None,
    // samx patch: with where its window holds `N`s.
    One(ReferenceSequence<'c>, NRuns),
    Many(Vec<(usize, Arc<fasta::record::Sequence>)>),
}

/// samx patch: where a slice's reference holds `N`s (either case): the runs of them in its
/// window (the embedded reference, or the external one over the slice's alignment span). samx's
/// MD/NM generation counts a reference `N` as a mismatch; a record gets the `N`-free stretch
/// around its alignment start from this, instead of scanning its span. Not built (an empty
/// window) when the window is long for the slice's record count or holds very many runs.
#[derive(Clone, Debug, Default)]
struct NRuns {
    lo: usize,
    hi: usize,
    runs: Vec<(usize, usize)>,
}

impl NRuns {
    const MAX_RUNS: usize = 4096;

    fn new(sequence: &ReferenceSequence<'_>, slice_header: &Header) -> Self {
        let (bases, lo, hi): (&[u8], usize, usize) = match sequence {
            ReferenceSequence::Embedded { sequence, .. } => (sequence, 0, sequence.len()),
            ReferenceSequence::Portion { sequence, .. } => (sequence, 0, sequence.len()),
            ReferenceSequence::External { sequence } => {
                let ReferenceSequenceContext::Some(context) =
                    slice_header.reference_sequence_context()
                else {
                    return Self::default();
                };
                let bases: &[u8] = (**sequence).as_ref();
                let lo = context.stored_alignment_start().saturating_sub(1);
                (bases, lo, usize::from(context.alignment_end()))
            }
        };
        let hi = hi.min(bases.len());
        let lo = lo.min(hi);
        if hi - lo > slice_header.record_count().saturating_mul(512) {
            return Self::default();
        }
        const ALL_N: u64 = u64::from_ne_bytes([b'n'; 8]);
        const CASE: u64 = u64::from_ne_bytes([0x20; 8]);
        let w = &bases[lo..hi];
        let mut runs = Vec::new();
        let mut i = 0;
        while let Some(k) = memchr::memchr2(b'N', b'n', &w[i..]) {
            let start = i + k;
            let mut end = start + 1;
            while let Some(chunk) = w.get(end..end + 8)
                && u64::from_ne_bytes(chunk.try_into().expect("8 bytes")) | CASE == ALL_N
            {
                end += 8;
            }
            while w.get(end).is_some_and(|&b| b | 0x20 == b'n') {
                end += 1;
            }
            if runs.len() == Self::MAX_RUNS {
                return Self::default();
            }
            runs.push((lo + start, lo + end));
            i = end;
        }
        Self { lo, hi, runs }
    }

    /// The stretch of the window around index `at` without `N`s (empty if `at` is outside
    /// the window or on an `N`).
    fn around(&self, at: usize) -> (usize, usize) {
        if !(self.lo..self.hi).contains(&at) {
            return (0, 0);
        }
        let k = self.runs.partition_point(|r| r.1 <= at);
        let from = k.checked_sub(1).map_or(self.lo, |k| self.runs[k].1);
        match self.runs.get(k) {
            Some(r) if r.0 <= at => (0, 0),
            Some(r) => (from, r.0),
            None => (from, self.hi),
        }
    }
}

impl ReferenceSequences<'_> {
    /// samx patch: the `N`-free stretch of reference `i` around a record's alignment start, as
    /// indices into the bases `Record::slice_reference` gives (empty: unknown).
    fn n_free(&self, i: usize, alignment_start: Option<Position>) -> (usize, usize) {
        let (Self::One(sequence, n_runs), 0, Some(start)) = (self, i, alignment_start) else {
            return (0, 0);
        };
        let first = match sequence {
            ReferenceSequence::Embedded {
                reference_start, ..
            }
            | ReferenceSequence::Portion {
                reference_start, ..
            } => *reference_start,
            ReferenceSequence::External { .. } => 1,
        };
        usize::from(start)
            .checked_sub(first)
            .map_or((0, 0), |at| n_runs.around(at))
    }

    fn get(&self, i: usize) -> Option<crate::record::ReferenceSequence<'_>> {
        match self {
            Self::None => None,
            Self::One(sequence, _) => {
                if i == 0 {
                    Some(sequence.as_slice())
                } else {
                    None
                }
            }
            Self::Many(sequences) => {
                sequences
                    .get(i)
                    .map(|(_, sequence)| crate::record::ReferenceSequence::External {
                        sequence: (**sequence).as_ref(),
                    })
            }
        }
    }
}

#[derive(Clone, Debug)]
enum ReferenceSequence<'c> {
    Embedded {
        reference_start: usize,
        sequence: &'c [u8],
    },
    External {
        sequence: Arc<fasta::record::Sequence>,
    },
    /// samx patch: the slice's span of the external reference only (htslib's `cram_get_ref`
    /// partial load): records see it as they see an embedded reference.
    Portion {
        reference_start: usize,
        sequence: Vec<u8>,
    },
}

impl ReferenceSequence<'_> {
    fn as_slice(&self) -> crate::record::ReferenceSequence<'_> {
        match self {
            Self::Embedded {
                reference_start,
                sequence,
            } => crate::record::ReferenceSequence::Embedded {
                reference_start: *reference_start,
                sequence,
            },
            Self::External { sequence } => crate::record::ReferenceSequence::External {
                sequence: (**sequence).as_ref(),
            },
            Self::Portion {
                reference_start,
                sequence,
            } => crate::record::ReferenceSequence::Embedded {
                reference_start: *reference_start,
                sequence,
            },
        }
    }
}

fn get_slice_reference_sequence<'c>(
    reference_sequence_repository: &fasta::Repository,
    header: &sam::Header,
    compression_header: &CompressionHeader,
    slice_header: &Header,
    external_data_srcs: &'c [(block::ContentId, Cow<'c, [u8]>)],
    ignore_md5: bool,
) -> io::Result<Option<ReferenceSequence<'c>>> {
    let reference_sequence_context = slice_header.reference_sequence_context();

    let ReferenceSequenceContext::Some(context) = reference_sequence_context else {
        return Ok(None);
    };

    let external_reference_sequence_is_required = compression_header
        .preservation_map()
        .external_reference_sequence_is_required();

    let embedded_reference_bases_block_content_id =
        slice_header.embedded_reference_bases_block_content_id();

    // samx patch: htslib uses a slice's embedded reference whenever it has one, and the external
    // reference only otherwise (when the compression header requires it).
    if let Some(block_content_id) = embedded_reference_bases_block_content_id {
        let sequence = external_data_srcs
            .iter()
            .find(|(id, _)| *id == block_content_id)
            .map(|(_, src)| src)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "invalid block content ID")
            })?;

        Ok(Some(ReferenceSequence::Embedded {
            reference_start: context.stored_alignment_start(),
            sequence,
        }))
    } else if external_reference_sequence_is_required {
        // samx patch: htslib cannot fetch a reference range starting at 0.
        if context.stored_alignment_start() == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "unable to fetch reference for a slice starting at 0",
            ));
        }
        let reference_sequence_name = header
            .reference_sequences()
            .get_index(context.reference_sequence_id())
            .map(|(name, _)| name)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid slice reference sequence ID",
                )
            })?;

        // samx patch: only the slice's span, as htslib loads it when that is under half the
        // sequence (`Repository::get_range`); records reaching past the span fail either way.
        let range = reference_sequence_repository
            .get_range(
                reference_sequence_name,
                context.stored_alignment_start(),
                usize::from(context.alignment_end()),
            )
            .transpose()?
            .ok_or_else(|| {
                // samx patch: htslib's `cram_decode_slice` and `cram_next_slice` messages; the
                // error is the lookup's `errno`.
                let mut m = b"[E::cram_decode_slice] Unable to fetch reference ".to_vec();
                m.extend_from_slice(reference_sequence_name);
                m.extend_from_slice(
                    format!(
                        ":{}-{}",
                        context.stored_alignment_start(),
                        usize::from(context.alignment_end())
                    )
                    .as_bytes(),
                );
                crate::samx_log::log(&m);
                crate::samx_log::log(b"[E::cram_next_slice] Failure to decode slice");
                crate::samx_log::reference_error()
            })?;

        let reference = match range {
            fasta::repository::Range::Whole(sequence) => ReferenceSequence::External { sequence },
            fasta::repository::Range::Part(sequence) => ReferenceSequence::Portion {
                reference_start: context.stored_alignment_start(),
                sequence,
            },
        };

        // § 8.5 "Slice header block" (2024-09-04): "MD5sums should not be validated if the stored
        // checksum is all-zero."
        if !ignore_md5
            && let Some(expected_md5) = slice_header.reference_md5()
        {
            // samx patch: over the span within the sequence, as htslib (no panic past its end).
            let subsequence = match &reference {
                ReferenceSequence::External { sequence } => {
                    let bases: &[u8] = (**sequence).as_ref();
                    let hi = usize::from(context.alignment_end()).min(bases.len());
                    let lo = (usize::from(context.alignment_start()) - 1).min(hi);
                    &bases[lo..hi]
                }
                ReferenceSequence::Portion { sequence, .. } => &sequence[..],
                ReferenceSequence::Embedded { sequence, .. } => sequence,
            };
            validate_sequence(subsequence, expected_md5)?;
        }

        Ok(Some(reference))
    } else {
        Ok(None)
    }
}

fn get_record_reference_sequence_index(
    reference_sequence_repository: &fasta::Repository,
    header: &sam::Header,
    reference_sequence_id: usize,
    reference_sequences: &mut Vec<(usize, Arc<fasta::record::Sequence>)>,
) -> io::Result<usize> {
    if let Some((id, _)) = reference_sequences.last()
        && *id == reference_sequence_id
    {
        return Ok(reference_sequences.len() - 1);
    }

    if let Some(i) = reference_sequences
        .iter()
        .position(|(id, _)| *id == reference_sequence_id)
    {
        return Ok(i);
    }

    // samx patch: return errors instead of panicking (missing reference / bad ID).
    let reference_sequence_name = header
        .reference_sequences()
        .get_index(reference_sequence_id)
        .map(|(name, _)| name)
        .ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid reference sequence ID")
        })?;

    let sequence = reference_sequence_repository
        .get(reference_sequence_name)
        .transpose()?
        .ok_or_else(|| {
            // samx patch: `cram_decode_slice` fails without a message of its own here.
            crate::samx_log::log(b"[E::cram_next_slice] Failure to decode slice");
            crate::samx_log::reference_error()
        })?;

    let i = reference_sequences.len();
    reference_sequences.push((reference_sequence_id, sequence));

    Ok(i)
}

fn validate_sequence(sequence: &[u8], expected_checksum: &[u8; 16]) -> io::Result<()> {
    let actual_checksum = calculate_normalized_sequence_digest(sequence);

    if &actual_checksum == expected_checksum {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "reference sequence checksum mismatch: expected {expected_checksum:?}, got {actual_checksum:?}"
            ),
        ))
    }
}

#[cfg(test)]
mod tests {
    use bstr::ByteSlice;

    use super::*;
    use crate::record::Flags;

    #[test]
    fn test_resolve_mates() -> io::Result<()> {
        let mut records = vec![
            Record {
                id: 1,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(5),
                mate_distance: Some(0),
                ..Default::default()
            },
            Record {
                id: 2,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(8),
                mate_distance: Some(1),
                ..Default::default()
            },
            Record {
                id: 3,
                ..Default::default()
            },
            Record {
                id: 4,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(13),
                ..Default::default()
            },
            Record {
                id: 5,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(11),
                mate_distance: Some(0),
                ..Default::default()
            },
            Record {
                id: 6,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                cram_flags: Flags::MATE_IS_DOWNSTREAM,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(5),
                mate_distance: Some(0),
                ..Default::default()
            },
            Record {
                id: 7,
                bam_flags: sam::alignment::record::Flags::SEGMENTED,
                reference_sequence_id: Some(2),
                read_length: 4,
                alignment_start: Position::new(13),
                ..Default::default()
            },
        ];

        resolve_mates(&mut records, true)?;

        // samx patch: htslib's generated names (`record_counter + n + 1`; the last record of a
        // chain takes its first's number, the others their own).

        assert_eq!(
            records[0].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"2".as_bstr())
        );
        assert_eq!(
            records[0].mate_reference_sequence_id,
            records[1].reference_sequence_id
        );
        assert_eq!(records[0].mate_alignment_start, records[1].alignment_start);
        assert_eq!(records[0].template_length, 12);

        assert_eq!(
            records[1].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"3".as_bstr())
        );
        assert_eq!(
            records[1].mate_reference_sequence_id,
            records[3].reference_sequence_id
        );
        assert_eq!(records[1].mate_alignment_start, records[3].alignment_start);
        assert_eq!(records[1].template_length, -12);
        assert_eq!(
            records[2].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"4".as_bstr())
        );

        assert_eq!(
            records[3].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"2".as_bstr())
        );
        assert_eq!(
            records[3].mate_reference_sequence_id,
            records[0].reference_sequence_id
        );
        assert_eq!(records[3].mate_alignment_start, records[0].alignment_start);
        assert_eq!(records[3].template_length, -12);

        assert_eq!(
            records[4].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"6".as_bstr())
        );
        assert_eq!(
            records[4].mate_reference_sequence_id,
            records[5].reference_sequence_id
        );
        assert_eq!(records[4].mate_alignment_start, records[5].alignment_start);
        assert_eq!(records[4].template_length, -12);

        assert_eq!(
            records[5].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"7".as_bstr())
        );
        assert_eq!(
            records[5].mate_reference_sequence_id,
            records[6].reference_sequence_id
        );
        assert_eq!(records[5].mate_alignment_start, records[6].alignment_start);
        assert_eq!(records[5].template_length, 12);

        assert_eq!(
            records[6].name.as_ref().map(|n| n.as_ref().as_bstr()),
            Some(b"6".as_bstr())
        );
        assert_eq!(
            records[6].mate_reference_sequence_id,
            records[4].reference_sequence_id
        );
        assert_eq!(records[6].mate_alignment_start, records[4].alignment_start);
        assert_eq!(records[6].template_length, -12);

        Ok(())
    }

    #[test]
    fn test_calculate_template_span() {
        use sam::alignment::record::Flags;

        // --> -->
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // --> <--
        // This is the example given in _Sequence Alignment/Map Format Specification_ (2025-08-12)
        // § 1.4.9 "TLEN" (footnote 15).
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // <-- -->
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // <-- <--
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::REVERSE_COMPLEMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((150, -150))
        );

        // same starts, different ends
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::FIRST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::LAST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 100,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((100, -100))
        );

        // record == mate
        let record = Record {
            bam_flags: Flags::SEGMENTED | Flags::FIRST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::LAST_SEGMENT,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        assert_eq!(
            calculate_template_span([&record, &mate])
                .map(|span| (span.signed(&record), span.signed(&mate))),
            Some((50, -50))
        );

        // placed unmapped mate
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED | Flags::UNMAPPED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert!(calculate_template_span([&record, &mate]).is_none());

        // reference sequence ID mismatch
        let record = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(0),
            alignment_start: Position::new(100),
            read_length: 50,
            ..Default::default()
        };

        let mate = Record {
            bam_flags: Flags::SEGMENTED,
            reference_sequence_id: Some(1),
            alignment_start: Position::new(200),
            read_length: 50,
            ..Default::default()
        };

        assert!(calculate_template_span([&record, &mate]).is_none());

        // no alignment start position
        let record = Record::default();
        assert!(calculate_template_span([&record, &record]).is_none());

        // no segments
        assert!(calculate_template_span(iter::empty()).is_none());
    }
}
