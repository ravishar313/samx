use std::{
    collections::VecDeque,
    io::{self, Read},
};

use noodles_fasta as fasta;
use noodles_sam as sam;

use super::{Container, Reader};

/// An iterator over records of a CRAM reader.
///
/// This is created by calling [`Reader::records`].
pub struct Records<'r, 'h: 'r, R>
where
    R: Read,
{
    reader: &'r mut Reader<R>,
    header: &'h sam::Header,
    container: Container,
    records: VecDeque<sam::alignment::RecordBuf>,
}

impl<'r, 'h: 'r, R> Records<'r, 'h, R>
where
    R: Read,
{
    pub(crate) fn new(reader: &'r mut Reader<R>, header: &'h sam::Header) -> Self {
        Self {
            reader,
            header,
            container: Container::default(),
            records: VecDeque::new(),
        }
    }

    fn read_container_records(&mut self) -> io::Result<usize> {
        let container_size = self.reader.read_container(&mut self.container)?;

        if container_size == 0 {
            return Ok(0);
        }

        if self.reader.minimal {
            let header = self.header;
            let records = &mut self.records;
            super::minimal::for_each_record(header, &self.container, |record| {
                records.push_back(super::minimal::record_buf(header, record)?);
                Ok(true)
            })?;
            return Ok(container_size);
        }

        let compression_header = self.container.compression_header()?;

        // samx patch: the record count is the header's word; reserve a bounded amount.
        self.records
            .reserve(self.container.header().record_count().min(1 << 16));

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
                let record_buf =
                    sam::alignment::RecordBuf::try_from_alignment_record(self.header, &record)?;

                self.records.push_back(record_buf);
            }
        }

        Ok(container_size)
    }
}

/// samx patch: pass each record of `container` to `f` as decoded, without converting it to a
/// `RecordBuf` (minimal decoding if the reader is set to it). `f` returns `Ok(false)` to stop;
/// the result is then `Ok(false)`.
#[inline]
pub(crate) fn visit_container<R, F>(
    reader: &Reader<R>,
    header: &sam::Header,
    container: &Container,
    f: &mut F,
) -> io::Result<bool>
where
    F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
{
    visit_container_with_dyn(
        header,
        container,
        &reader.reference_sequence_repository,
        reader.minimal,
        reader.ignore_md5,
        f,
    )
}

/// samx patch: [`visit_container`] without a reader (the reference repository and minimal
/// decoding given), so containers read by [`Reader::read_container`] can be decoded on other
/// threads.
#[inline]
pub fn visit_container_with<F>(
    header: &sam::Header,
    container: &Container,
    reference_sequence_repository: &fasta::Repository,
    minimal: bool,
    f: &mut F,
) -> io::Result<bool>
where
    F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
{
    visit_container_with_dyn(
        header,
        container,
        reference_sequence_repository,
        minimal,
        false,
        f,
    )
}

/// samx patch: [`visit_container_with`] with configurable `ignore_md5`.
#[inline]
pub fn visit_container_with_ignore_md5<F>(
    header: &sam::Header,
    container: &Container,
    reference_sequence_repository: &fasta::Repository,
    minimal: bool,
    ignore_md5: bool,
    f: &mut F,
) -> io::Result<bool>
where
    F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
{
    visit_container_with_dyn(
        header,
        container,
        reference_sequence_repository,
        minimal,
        ignore_md5,
        f,
    )
}

fn visit_container_with_dyn(
    header: &sam::Header,
    container: &Container,
    reference_sequence_repository: &fasta::Repository,
    minimal: bool,
    ignore_md5: bool,
    mut f: &mut dyn FnMut(&crate::Record<'_>) -> io::Result<bool>,
) -> io::Result<bool> {
    if minimal {
        return super::minimal::for_each_record(header, container, f);
    }

    let compression_header = container.compression_header()?;

    for result in container.slices() {
        let slice = result?;

        let (core_data_src, external_data_srcs) = slice.decode_blocks()?;

        let records = slice.records_with(
            Some(reference_sequence_repository.clone()),
            header,
            &compression_header,
            &core_data_src,
            &external_data_srcs,
            super::container::slice::reader::Skip::default(),
            ignore_md5,
        )?;

        if !records.for_each_consume(&mut f)? {
            return Ok(false);
        }
    }

    Ok(true)
}

/// samx patch: [`visit_container_with`] with core-only decoding (flags, reference ids, MAPQ and
/// mate fields only), so containers read by [`Reader::read_container`] can be decoded on worker
/// threads for counting commands (`flagstat`/`idxstats`).
#[inline]
pub fn visit_container_core<F>(
    header: &sam::Header,
    container: &Container,
    f: &mut F,
) -> io::Result<bool>
where
    F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
{
    super::minimal::for_each_record_with(header, container, true, f)
}

/// samx patch: [`visit_container_with`] (full decoding) with the tag values left unread where
/// that is safe (`skip::tags`): records come
/// without their stored tags (the read group from the RG series is still set).
#[inline]
pub fn visit_container_without_tags<F>(
    header: &sam::Header,
    container: &Container,
    reference_sequence_repository: &fasta::Repository,
    f: &mut F,
) -> io::Result<bool>
where
    F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
{
    visit_container_without_tags_dyn(header, container, reference_sequence_repository, false, f)
}

/// samx patch: [`visit_container_without_tags`] with configurable `ignore_md5`.
#[inline]
pub fn visit_container_without_tags_ignore_md5<F>(
    header: &sam::Header,
    container: &Container,
    reference_sequence_repository: &fasta::Repository,
    ignore_md5: bool,
    f: &mut F,
) -> io::Result<bool>
where
    F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
{
    visit_container_without_tags_dyn(
        header,
        container,
        reference_sequence_repository,
        ignore_md5,
        f,
    )
}

fn visit_container_without_tags_dyn(
    header: &sam::Header,
    container: &Container,
    reference_sequence_repository: &fasta::Repository,
    ignore_md5: bool,
    mut f: &mut dyn FnMut(&crate::Record<'_>) -> io::Result<bool>,
) -> io::Result<bool> {
    let compression_header = container.compression_header()?;
    let (skip, blocks) = super::container::slice::reader::skip::tags(&compression_header);

    for result in container.slices() {
        let slice = result?;
        let (core_data_src, external_data_srcs) = slice.decode_blocks_except(&blocks)?;
        let records = slice.records_with(
            Some(reference_sequence_repository.clone()),
            header,
            &compression_header,
            &core_data_src,
            &external_data_srcs,
            skip,
            ignore_md5,
        )?;

        if !records.for_each_consume(&mut f)? {
            return Ok(false);
        }
    }

    Ok(true)
}

impl<R> Iterator for Records<'_, '_, R>
where
    R: Read,
{
    type Item = io::Result<sam::alignment::RecordBuf>;

    fn next(&mut self) -> Option<Self::Item> {
        loop {
            if let Some(record) = self.records.pop_front() {
                return Some(Ok(record));
            }

            match self.read_container_records() {
                Ok(0) => return None,
                Ok(_) => {}
                Err(e) => return Some(Err(e)),
            }
        }
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.records.len(), None)
    }
}
