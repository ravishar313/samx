mod records;

use std::{
    collections::{HashSet, VecDeque},
    io::{self, Read, Seek, SeekFrom},
    slice,
};

use noodles_core::region::Interval;
use noodles_sam as sam;

use self::records::Records;
use super::{Container, Reader};
use crate::{Record, crai};

/// A reader over records that intersect a given region.
///
/// This is created by calling [`Reader::query`].
pub struct Query<'r, 'h: 'r, 'i: 'r, R>
where
    R: Read + Seek,
{
    reader: &'r mut Reader<R>,

    header: &'h sam::Header,

    index: slice::Iter<'i, crai::Record>,

    reference_sequence_id: usize,
    interval: Interval,

    container: Container,
    records: VecDeque<sam::alignment::RecordBuf>,
    // samx patch: deduplicate multi-slice containers that appear multiple times in .crai.
    seen_offsets: HashSet<u64>,
}

impl<'r, 'h: 'r, 'i: 'r, R> Query<'r, 'h, 'i, R>
where
    R: Read + Seek,
{
    pub(super) fn new(
        reader: &'r mut Reader<R>,
        header: &'h sam::Header,
        index: &'i crai::Index,
        reference_sequence_id: usize,
        interval: Interval,
    ) -> Self {
        Self {
            reader,

            header,

            index: index.iter(),

            reference_sequence_id,
            interval,

            container: Container::default(),
            records: VecDeque::new(),
            seen_offsets: HashSet::new(),
        }
    }

    /// Reads a record into an alignment record buffer.
    ///
    /// If successful, 1 is returned. If 0 is returned, the stream reached EOF.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram::{self as cram, crai};
    /// use noodles_fasta as fasta;
    /// use noodles_sam as sam;
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    ///
    /// let header = reader.read_header()?;
    /// let index = crai::fs::read("sample.cram.crai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut query = reader.query(&header, &index, &region)?;
    ///
    /// let mut record = sam::alignment::RecordBuf::default();
    ///
    /// while query.read_record_buf(&mut record)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn read_record_buf(&mut self, record: &mut sam::alignment::RecordBuf) -> io::Result<usize> {
        loop {
            match self.records.pop_front() {
                Some(r) => {
                    *record = r;
                    return Ok(1);
                }
                None => {
                    if self.read_next_container().transpose()?.is_none() {
                        return Ok(0);
                    }
                }
            }
        }
    }

    /// Returns an iterator over records.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram::{self as cram, crai};
    /// use noodles_fasta as fasta;
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    ///
    /// let header = reader.read_header()?;
    /// let index = crai::fs::read("sample.cram.crai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let query = reader.query(&header, &index, &region)?;
    ///
    /// for result in query.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn records(self) -> Records<'r, 'h, 'i, R> {
        Records::new(self)
    }

    /// samx patch: pass each record that intersects the region to `f` as decoded, without
    /// converting it to a `RecordBuf`. `f` returns `Ok(false)` to stop; the result is then
    /// `Ok(false)`.
    pub fn for_each_record<F>(self, mut f: F) -> io::Result<bool>
    where
        F: FnMut(&Record<'_>) -> io::Result<bool>,
    {
        let Self {
            reader,
            header,
            index,
            reference_sequence_id: id,
            interval,
            mut container,
            ..
        } = self;

        let mut seen_offsets = HashSet::new();

        for index_record in index {
            if !index_record_intersects(index_record, id, interval) {
                continue;
            }

            if !seen_offsets.insert(index_record.offset()) {
                continue;
            }

            reader.seek(SeekFrom::Start(index_record.offset()))?;

            if reader.read_container(&mut container)? == 0 {
                break;
            }

            let mut g = |record: &Record<'_>| {
                if intersects(record, id, interval) {
                    f(record)
                } else {
                    Ok(true)
                }
            };

            if !super::records::visit_container(reader, header, &container, &mut g)? {
                return Ok(false);
            }
        }

        Ok(true)
    }

    fn read_next_container(&mut self) -> Option<io::Result<()>> {
        let index_record = self.index.next()?;

        if !index_record_intersects(index_record, self.reference_sequence_id, self.interval) {
            return Some(Ok(()));
        }

        if !self.seen_offsets.insert(index_record.offset()) {
            return Some(Ok(()));
        }

        if let Err(e) = self.reader.seek(SeekFrom::Start(index_record.offset())) {
            return Some(Err(e));
        }

        match self.reader.read_container(&mut self.container) {
            Ok(0) => return None,
            Ok(_) => {}
            Err(e) => return Some(Err(e)),
        }

        if let Err(e) = self.read_container_records() {
            self.records.clear();
            return Some(Err(e));
        }

        Some(Ok(()))
    }

    fn read_container_records(&mut self) -> io::Result<()> {
        if self.reader.minimal {
            let (header, id, interval) = (self.header, self.reference_sequence_id, self.interval);
            let records = &mut self.records;
            return super::minimal::for_each_record(header, &self.container, |record| {
                if intersects(record, id, interval) {
                    records.push_back(super::minimal::record_buf(header, record)?);
                }
                Ok(true)
            })
            .map(|_| ());
        }

        let compression_header = self.container.compression_header()?;

        for result in self.container.slices() {
            let slice = result?;

            let (core_data_src, external_data_srcs) = slice.decode_blocks()?;

            let records = slice.records_with(
                Some(self.reader.reference_sequence_repository.clone()),
                self.header,
                &compression_header,
                &core_data_src,
                &external_data_srcs,
                super::container::slice::reader::Skip::default(),
                self.reader.ignore_md5,
            )?;

            for record in &records {
                if intersects(&record, self.reference_sequence_id, self.interval) {
                    let record_buf =
                        sam::alignment::RecordBuf::try_from_alignment_record(self.header, &record)?;

                    self.records.push_back(record_buf);
                }
            }
        }

        Ok(())
    }
}

/// samx patch: public (re-exported as `record_intersects`), for threaded queries.
pub fn intersects(
    record: &Record<'_>,
    reference_sequence_id: usize,
    region_interval: Interval,
) -> bool {
    let Some(id) = record.reference_sequence_id else {
        return false;
    };

    if id != reference_sequence_id {
        return false;
    }

    if interval_is_unbounded(region_interval) {
        true
    } else {
        match (record.alignment_start, record.alignment_end()) {
            (Some(start), Some(end)) => {
                let alignment_interval = (start..=end).into();
                region_interval.intersects(alignment_interval)
            }
            _ => false,
        }
    }
}

/// samx patch: public, for threaded queries.
pub fn index_record_intersects(
    record: &crai::Record,
    reference_sequence_id: usize,
    region_interval: Interval,
) -> bool {
    let Some(id) = record.reference_sequence_id() else {
        return false;
    };

    if id != reference_sequence_id {
        return false;
    }

    if interval_is_unbounded(region_interval) {
        true
    } else {
        let Some(start) = record.alignment_start() else {
            return false;
        };

        let span = record.alignment_span();

        if span == 0 {
            return false;
        }

        // samx patch: a span past the end of the position range is no overlap, not a panic.
        let Some(end) = start.checked_add(span - 1) else {
            return false;
        };

        let alignment_interval = (start..=end).into();
        region_interval.intersects(alignment_interval)
    }
}

fn interval_is_unbounded(interval: Interval) -> bool {
    interval.start().is_none() && interval.end().is_none()
}

#[cfg(test)]
mod tests {
    use noodles_core::Position;

    use super::*;

    #[test]
    fn test_index_record_intersects() {
        let start = const { Position::new(5).unwrap() };
        let end = const { Position::new(13).unwrap() };
        let interval = Interval::from(start..=end);

        let record = crai::Record::new(Some(0), Position::new(8), 3, 0, 0, 0);
        assert!(index_record_intersects(&record, 0, interval));

        let record = crai::Record::new(Some(0), Position::new(8), 3, 0, 0, 0);
        assert!(index_record_intersects(&record, 0, Interval::from(..)));

        let record = crai::Record::new(None, None, 0, 0, 0, 0);
        assert!(!index_record_intersects(&record, 0, interval));

        let record = crai::Record::new(Some(1), None, 0, 0, 0, 0);
        assert!(!index_record_intersects(&record, 0, interval));

        let record = crai::Record::new(Some(0), None, 0, 0, 0, 0);
        assert!(!index_record_intersects(&record, 0, interval));

        let record = crai::Record::new(Some(0), None, 0, 0, 0, 0);
        assert!(!index_record_intersects(&record, 0, interval));
    }
}
