//! CRAM reader and record iterator.

mod builder;
pub(crate) mod collections;
pub(crate) mod container;
pub mod header;
mod minimal;
pub(crate) mod num;
pub(crate) mod query;
mod records;

use std::io::{self, Read, Seek, SeekFrom};
use std::sync::{
    Arc,
    atomic::{AtomicU16, Ordering},
};

use noodles_core::Region;
use noodles_fasta as fasta;
use noodles_sam as sam;

pub use self::{
    builder::Builder,
    container::Container,
    query::Query,
    query::{index_record_intersects, intersects as record_intersects},
    records::Records,
    records::{
        visit_container_core, visit_container_with, visit_container_with_ignore_md5,
        visit_container_without_tags, visit_container_without_tags_ignore_md5,
    },
};
use self::container::read_container_with_opts;
use crate::{FileDefinition, crai};

/// A CRAM reader.
///
/// The CRAM format is comprised of four main parts: 1) a file definition, 2) a file header, 3) a
/// list of containers, and 4) an end-of-file (EOF) container.
///
/// # Examples
///
/// ```no_run
/// # use std::{fs::File, io};
/// use noodles_cram as cram;
/// use noodles_fasta as fasta;
///
/// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
/// let header = reader.read_header()?;
///
/// for result in reader.records(&header) {
///     let record = result?;
///     // ...
/// }
///
/// # Ok::<_, io::Error>(())
/// ```
pub struct Reader<R> {
    inner: R,
    reference_sequence_repository: fasta::Repository,
    /// samx patch: minimal decoding (see [`Reader::set_minimal_decoding`]).
    pub(crate) minimal: bool,
    /// samx patch: skip slice reference MD5 verification (`CRAM_OPT_IGNORE_MD5`).
    pub(crate) ignore_md5: bool,
    /// samx patch: the file's version, `major << 8 | minor` (0 until the file definition is
    /// read: then 3.x framing), shared with the header reader that reads it.
    pub(crate) version: Arc<AtomicU16>,
    /// samx patch: the stream ended without an EOF container (htslib's `fd->eof == 2`).
    pub(crate) eof_absent: bool,
    /// samx patch: the last container read was an empty EOF-like one (`fd->empty_container`).
    pub(crate) empty_container: bool,
    /// samx patch: a container was read.
    pub(crate) any_container: bool,
}

impl<R> Reader<R> {
    /// Returns a reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_cram as cram;
    /// let reader = cram::io::Reader::new(io::empty());
    /// let _inner = reader.get_ref();
    /// ```
    pub fn get_ref(&self) -> &R {
        &self.inner
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_cram as cram;
    /// let mut reader = cram::io::Reader::new(io::empty());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        &mut self.inner
    }

    /// Unwraps and returns the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_cram as cram;
    /// let reader = cram::io::Reader::new(io::empty());
    /// let _inner = reader.into_inner();
    /// ```
    pub fn into_inner(self) -> R {
        self.inner
    }
}

impl<R> Reader<R>
where
    R: Read,
{
    /// Creates a CRAM reader.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram as cram;
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn new(inner: R) -> Self {
        Builder::default().build_from_reader(inner)
    }

    /// samx patch: decode only what counting needs, like htslib's `CRAM_OPT_REQUIRED_FIELDS`
    /// without QNAME/SEQ/QUAL/AUX. Records then carry flags, reference IDs, positions, CIGAR,
    /// mapping quality and mate fields only: no name, sequence, quality scores or tags (the
    /// series and blocks are skipped where the compression header allows), and no reference
    /// sequence is fetched.
    pub fn set_minimal_decoding(&mut self, minimal: bool) {
        self.minimal = minimal;
    }

    /// samx patch: skip slice reference MD5 verification (`--input-fmt-option ignore_md5=1`).
    pub fn set_ignore_md5(&mut self, ignore_md5: bool) {
        self.ignore_md5 = ignore_md5;
    }

    /// samx patch: whether slice reference MD5 verification is disabled.
    pub fn ignore_md5(&self) -> bool {
        self.ignore_md5
    }

    /// samx patch: public, for [`visit_container_with`].
    pub fn reference_sequence_repository(&self) -> &fasta::Repository {
        &self.reference_sequence_repository
    }

    /// Returns a CRAM header reader.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io::Read};
    /// use noodles_cram as cram;
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    ///
    /// let mut header_reader = reader.header_reader();
    /// header_reader.read_magic_number()?;
    /// header_reader.read_format_version()?;
    /// header_reader.read_file_id()?;
    ///
    /// let mut container_reader = header_reader.container_reader()?;
    ///
    /// let _raw_header = {
    ///     let mut raw_sam_header_reader = container_reader.raw_sam_header_reader()?;
    ///     let mut raw_header = String::new();
    ///     raw_sam_header_reader.read_to_string(&mut raw_header)?;
    ///     raw_sam_header_reader.discard_to_end()?;
    ///     raw_header
    /// };
    ///
    /// container_reader.discard_to_end()?;
    /// Ok::<_, std::io::Error>(())
    /// ```
    pub fn header_reader(&mut self) -> header::Reader<&mut R> {
        header::Reader::with_version(&mut self.inner, self.version.clone())
    }

    /// samx patch: whether the last container read hit the end of the stream without an EOF
    /// container first (htslib warns at close: "EOF marker is absent").
    pub fn eof_marker_absent(&self) -> bool {
        self.eof_absent
    }

    /// samx patch: whether any container (the EOF one included) was read.
    pub fn read_any_container(&self) -> bool {
        self.any_container
    }

    /// samx patch: the major version of the file definition read (3 before one is read).
    pub fn major_version(&self) -> u8 {
        match self.version.load(Ordering::Relaxed) >> 8 {
            0 => 3,
            n => n as u8,
        }
    }

    /// Reads the CRAM file definition.
    ///
    /// The CRAM magic number is also checked.
    ///
    /// The position of the stream is expected to be at the start.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram as cram;
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// let file_definition = reader.read_file_definition()?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn read_file_definition(&mut self) -> io::Result<FileDefinition> {
        let definition = header::read_file_definition(&mut self.inner)?;
        let v = definition.version();
        self.version.store(
            u16::from(v.major()) << 8 | u16::from(v.minor()),
            Ordering::Relaxed,
        );
        Ok(definition)
    }

    /// Reads the SAM header.
    ///
    /// The position of the stream is expected to be at the CRAM header container, i.e., directly
    /// after the file definition.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram as cram;
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// reader.read_file_definition()?;
    ///
    /// let header = reader.read_file_header()?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn read_file_header(&mut self) -> io::Result<sam::Header> {
        let major = self.major_version();
        header::read_file_header(&mut self.inner, major)
    }

    /// Reads the SAM header.
    ///
    /// This verifies the CRAM magic number, discards the file definition, and reads and parses the
    /// file header as a SAM header.
    ///
    /// The position of the stream is expected to be at the start.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram as cram;
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// let header = reader.read_header()?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        self.read_file_definition()?;
        self.read_file_header()
    }

    /// Reads a container.
    ///
    /// If successful, the container size is returned. If a container size of 0 is returned, the
    /// stream reached EOF.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram::{self as cram, io::reader::Container};
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// reader.read_header()?;
    ///
    /// let mut container = Container::default();
    ///
    /// while reader.read_container(&mut container)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn read_container(&mut self, container: &mut Container) -> io::Result<usize> {
        // samx patch: CRAM 2.x framing; CRAM 1.x records are not supported (htslib 1.25 cannot
        // write them), but a header-only 1.x file (it has no EOF container) reads as empty.
        // As `cram_read_container`, a stream that ends where a container length would start
        // ends the input: without an EOF container just before, that is htslib's `eof == 2`
        // (except in CRAM 2.0, which predates EOF containers).
        self.eof_absent = false;
        let major = self.major_version();
        let minor = self.version.load(Ordering::Relaxed) & 0xff;
        let mut len = [0; 4];
        let n = read_up_to(&mut self.inner, if major == 1 { &mut len[..1] } else { &mut len })?;
        if n < if major == 1 { 1 } else { 4 } {
            self.eof_absent = !self.empty_container && !(major == 2 && minor == 0);
            return Ok(0);
        }
        if major == 1 {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "CRAM 1.x containers are not supported",
            ));
        }
        let mut src = (&len[..]).chain(&mut self.inner);
        let n = read_container_with_opts(&mut src, container, major < 3, self.ignore_md5)?;
        // `read_container_with` gives 0 for the EOF container (htslib reads past it as an
        // empty container; samx stops there, so the end is the expected one).
        self.empty_container = n == 0;
        self.any_container = true;
        Ok(n)
    }

    /// Returns a iterator over records starting from the current stream position.
    ///
    /// The stream is expected to be at the start of a container.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram as cram;
    /// use noodles_fasta as fasta;
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// for result in reader.records(&header) {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn records<'r, 'h: 'r>(&'r mut self, header: &'h sam::Header) -> Records<'r, 'h, R> {
        Records::new(self, header)
    }

    /// samx patch: pass each record to `f` as decoded, in file order, without converting it to
    /// a `RecordBuf`. `f` returns `Ok(false)` to stop.
    pub fn for_each_record<F>(&mut self, header: &sam::Header, mut f: F) -> io::Result<()>
    where
        F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
    {
        let mut container = Container::default();

        while self.read_container(&mut container)? != 0 {
            if !records::visit_container(self, header, &container, &mut f)? {
                break;
            }
        }

        Ok(())
    }

    /// samx patch: [`Self::for_each_record`] with minimal decoding that also leaves the features
    /// (CIGAR, alignment span) and the tag set ids unread, for callers that need only flags,
    /// reference ids, MAPQ and mate reference ids. Everything else decodes as before.
    pub fn for_each_record_core<F>(&mut self, header: &sam::Header, mut f: F) -> io::Result<()>
    where
        F: FnMut(&crate::Record<'_>) -> io::Result<bool>,
    {
        let mut container = Container::default();

        while self.read_container(&mut container)? != 0 {
            if !minimal::for_each_record_with(header, &container, true, &mut f)? {
                break;
            }
        }

        Ok(())
    }
}

impl<R> Reader<R>
where
    R: Read + Seek,
{
    /// Seeks the underlying reader to the given position.
    ///
    /// Positions typically come from the associated CRAM index file.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::io::{self, SeekFrom};
    /// use noodles_cram as cram;
    /// let mut reader = cram::io::Reader::new(io::empty());
    /// reader.seek(SeekFrom::Start(0))?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        self.inner.seek(pos)
    }

    /// Returns the current position of the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_cram as cram;
    /// let mut reader = cram::io::Reader::new(io::empty());
    /// let position = reader.position()?;
    /// assert_eq!(position, 0);
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn position(&mut self) -> io::Result<u64> {
        self.inner.stream_position()
    }

    /// Returns a reader over records that intersects the given region.
    ///
    /// To query for unmapped records, use [`Self::query_unmapped`].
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
    pub fn query<'r, 'h: 'r, 'i: 'r>(
        &'r mut self,
        header: &'h sam::Header,
        index: &'i crai::Index,
        region: &Region,
    ) -> io::Result<Query<'r, 'h, 'i, R>> {
        let reference_sequence_id = header
            .reference_sequences()
            .get_index_of(region.name())
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "invalid reference sequence name",
                )
            })?;

        Ok(Query::new(
            self,
            header,
            index,
            reference_sequence_id,
            region.interval(),
        ))
    }

    /// Returns an iterator of unmapped records after querying for the unmapped region.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_cram::{self as cram, crai};
    ///
    /// let mut reader = File::open("sample.cram").map(cram::io::Reader::new)?;
    ///
    /// let header = reader.read_header()?;
    /// let index = crai::fs::read("sample.cram.crai")?;
    /// let query = reader.query_unmapped(&header, &index)?;
    ///
    /// for result in query {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn query_unmapped<'r, 'h: 'r>(
        &'r mut self,
        header: &'h sam::Header,
        index: &crai::Index,
    ) -> io::Result<impl Iterator<Item = io::Result<sam::alignment::RecordBuf>> + use<'r, 'h, R>>
    {
        let offset = index
            .iter()
            .find(|record| record.reference_sequence_id().is_none())
            .map(|record| SeekFrom::Start(record.offset()))
            .unwrap_or(SeekFrom::End(0));

        self.get_mut().seek(offset)?;

        Ok(self.records(header).filter_map(|result| match result {
            Ok(record) => {
                if record.flags().is_unmapped() {
                    Some(Ok(record))
                } else {
                    None
                }
            }
            Err(e) => Some(Err(e)),
        }))
    }
}

impl<R> sam::alignment::io::Read<R> for Reader<R>
where
    R: Read,
{
    fn read_alignment_header(&mut self) -> io::Result<sam::Header> {
        self.read_header()
    }

    fn alignment_records<'a>(
        &'a mut self,
        header: &'a sam::Header,
    ) -> Box<dyn Iterator<Item = io::Result<Box<dyn sam::alignment::Record>>> + 'a> {
        Box::new(
            self.records(header).map(|result| {
                result.map(|record| Box::new(record) as Box<dyn sam::alignment::Record>)
            }),
        )
    }
}

/// samx patch: fill `buf` as far as the stream goes; the number of bytes read.
fn read_up_to<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}
