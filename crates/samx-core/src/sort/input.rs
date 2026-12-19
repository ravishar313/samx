//! Reading `samtools sort` input as raw BAM records.
//!
//! BAM is read record by record without decoding (BGZF inflation can use worker threads, like
//! the `-@` pool). SAM, BGZF-SAM and CRAM go through [`AlignmentReader`] and are encoded to BAM
//! records.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::path::PathBuf;

use noodles::bam;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::Flags;

use super::record::{ReadError, from_bam_block, from_fast_block};
use crate::header::Header;
use crate::index::bgzf::{Reader as BgzfReader, read_full};
use crate::io::{AlignmentReader, Format, ReaderOptions, SamRecord};

type Stream = io::Chain<io::Cursor<Vec<u8>>, Box<dyn Read + Send>>;

/// `std::io::Read` over the BGZF reader (for noodles' header parser).
struct BgzfRead<'a, R: Read>(&'a mut BgzfReader<R>);

impl<R: Read> Read for BgzfRead<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.0.read(buf)
    }
}

enum Inner {
    Bam(BgzfReader<Stream>),
    Other { reader: AlignmentReader, sam: bool },
}

pub struct Input {
    inner: Inner,
    n_targets: i32,
    /// htslib recognised the format (plain text that is not SAM-like is `hts_open`ed but has no
    /// header to read).
    format_ok: bool,
    /// `--input-fmt-option filter=` ([`Input::set_filter`]).
    filter: Option<crate::filter::RecordFilter>,
}

/// Why the input could not be opened or its header read.
pub enum OpenError {
    /// `hts_open` failed.
    Open(io::Error),
    /// `sam_hdr_read` failed.
    Header,
}

/// The input and its `bgzf_check_EOF` verdict (taken before anything is read from it).
fn open_stream(path: &str) -> io::Result<(Box<dyn Read + Send>, Option<bool>)> {
    if path == "-" {
        let eof = crate::hts_log::check_eof_path(path);
        return Ok((Box::new(io::stdin()), eof));
    }
    if crate::remote::is_url(path) {
        let s = crate::io::open_stream(path)?;
        return Ok((Box::new(s), None));
    }
    let mut f = crate::io::open_file(path).map_err(crate::hts_log::from_os)?;
    if f.metadata().is_ok_and(|m| m.is_dir()) {
        return Err(crate::hts_log::from_os(crate::hts_log::os_error(21)));
    }
    let eof = crate::hts_log::check_eof(&mut f);
    Ok((Box::new(f), eof))
}

impl Input {
    /// Open `path` (`-` is stdin) and read its header. `threads` inflate BAM on worker threads.
    pub fn open(
        path: &str,
        reference: Option<PathBuf>,
        threads: usize,
    ) -> Result<(Self, Header), OpenError> {
        Self::open_with(path, reference, threads, false)
    }

    /// [`Input::open`] followed by `hts_set_opt(fp, HTS_OPT_BLOCK_SIZE, ..)` (`samtools sort`),
    /// which warns for an empty input (a format without an hFILE).
    pub fn open_set_block_size(
        path: &str,
        reference: Option<PathBuf>,
        threads: usize,
    ) -> Result<(Self, Header), OpenError> {
        Self::open_with(path, reference, threads, true)
    }

    fn open_with(
        path: &str,
        reference: Option<PathBuf>,
        threads: usize,
        set_block_size: bool,
    ) -> Result<(Self, Header), OpenError> {
        let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
        let (mut stream, eof) = open_stream(path).map_err(|e| {
            crate::hts_log::open_failed_io(path, &e);
            OpenError::Open(e)
        })?;
        // Enough to hold the first BGZF block (at most 64 KiB) for format detection.
        let mut head = vec![0u8; 0x10000 + 32];
        let n = read_full(&mut stream, &mut head).map_err(OpenError::Open)?;
        head.truncate(n);
        if n == 0 {
            if set_block_size {
                crate::hts_log::warning("hts_set_opt", "Cannot change block size for this format");
            }
            return Err(OpenError::Header);
        }
        let is_bam = head.starts_with(&[0x1f, 0x8b]) && {
            let mut probe = [0u8; 4];
            let mut r = BgzfReader::new(&head[..]);
            match r.peek_into(&mut probe) {
                Ok(n) => n == 4 && &probe == b"BAM\x01",
                // `hts_detect_format` inflates what there is of a truncated first block.
                Err(_) => gzip_peek(&head).starts_with(b"BAM\x01"),
            }
        };
        let format_ok = head.starts_with(b"CRAM")
            || head.starts_with(&[0x1f, 0x8b])
            || looks_like_sam(&head)
            || crate::fastq::detect(&head).is_some();
        let chained: Stream = io::Cursor::new(head).chain(stream);
        if is_bam {
            let workers = if threads > 1 { threads as i32 } else { 0 };
            if crate::remote::is_url(path) {
                crate::hts_log::set_opened_eof_remote();
            } else {
                crate::hts_log::set_opened_eof(eof);
            }
            let mut r = BgzfReader::with_read_thread(chained, workers);
            r.warn_if_eof_absent();
            let header = read_bam_header(&mut r).map_err(|e| {
                log_header_failure(&e);
                OpenError::Header
            })?;
            let n_targets = header.parsed().reference_sequences().len() as i32;
            return Ok((
                Self {
                    inner: Inner::Bam(r),
                    n_targets,
                    format_ok: true,
                    filter: None,
                },
                header,
            ));
        }
        let opts = ReaderOptions {
            reference,
            fai_list: None,
            threads: if threads > 1 { threads } else { 0 },
            minimal: false,
            shared_reference: false,
        };
        let buffered: Box<dyn BufRead> = Box::new(BufReader::with_capacity(1 << 16, chained));
        if crate::remote::is_url(path) {
            crate::hts_log::set_opened_eof_remote();
        }
        let mut reader = AlignmentReader::from_reader(buffered, &opts).map_err(|e| {
            crate::hts_log::reference_open_failed(path, &e);
            OpenError::Open(e)
        })?;
        reader.set_name_prefix(path);
        let sam = matches!(reader.format(), Format::Sam | Format::SamGz);
        let mut header = reader.read_header().map_err(|_| OpenError::Header)?;
        if sam && header.text().windows(2).any(|w| w == b"\r\n") {
            header
                .map_lines(|l| l.strip_suffix(b"\r").map(<[u8]>::to_vec))
                .map_err(|_| OpenError::Header)?;
        }
        let n_targets = header.parsed().reference_sequences().len() as i32;
        Ok((
            Self {
                inner: Inner::Other { reader, sam },
                n_targets,
                format_ok,
                filter: None,
            },
            header,
        ))
    }

    /// `sam_hdr_read` would have refused the input: plain text that does not look like SAM.
    pub fn is_unrecognised(&self) -> bool {
        !self.format_ok
    }

    /// `--input-fmt-option` `fastq_*` settings for a FASTQ/FASTA input (ignored by others).
    pub fn set_fastq_options<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        match &mut self.inner {
            Inner::Other { reader, .. } => reader.set_fastq_options(list),
            Inner::Bam(_) => Ok(()),
        }
    }

    /// Apply `--input-fmt-option filter=` (htslib's `sam_read1` filter) in [`Self::for_each`]:
    /// rejected records are skipped, an evaluation error is a read failure (the filter has
    /// printed why; the [`ReadError`] is empty). FASTA/FASTQ input is not filtered.
    pub fn set_filter(&mut self, filter: Option<crate::filter::RecordFilter>) {
        self.filter = filter;
    }

    /// htslib `CRAM_OPT_DECODE_MD` (`--input-fmt-option decode_md=0` turns it off): CRAM records
    /// come without generated `MD`/`NM`. Other formats are unaffected. Call before reading.
    pub fn set_decode_md(&mut self, on: bool) {
        if let Inner::Other { reader, .. } = &mut self.inner {
            reader.set_decode_md(on);
        }
    }

    /// Skip CRAM slice reference MD5 verification (`--input-fmt-option ignore_md5=1`).
    pub fn set_ignore_md5(&mut self, on: bool) {
        if let Inner::Other { reader, .. } = &mut self.inner {
            reader.set_ignore_md5(on);
        }
    }

    /// Override CRAM generated read-name prefix (`--input-fmt-option name_prefix=...`).
    pub fn set_raw_name_prefix(&mut self, prefix: &[u8]) {
        if let Inner::Other { reader, .. } = &mut self.inner {
            reader.set_raw_name_prefix(prefix);
        }
    }

    /// The input is BAM, whose records are read without log lines (failures come back as
    /// errors), so reading ahead of processing does not move any message.
    pub fn is_bam(&self) -> bool {
        matches!(self.inner, Inner::Bam(_))
    }

    /// The input is SAM text (plain or BGZF): htslib's SAM parser repairs a few inconsistencies.
    pub(super) fn is_sam_text(&self) -> bool {
        matches!(self.inner, Inner::Other { sam: true, .. })
    }

    /// Call `f` with every record in written form, in file order. `f`'s error stops reading and
    /// is returned as `Err(Ok(e))`; a read failure is `Err(Err(_))`.
    #[inline]
    pub fn for_each<E, F>(&mut self, header: &Header, mut f: F) -> Result<(), Result<E, ReadError>>
    where
        F: FnMut(&mut Vec<u8>) -> Result<(), E>,
    {
        let mut error = None;
        let result = self.for_each_dyn(header, &mut |rec| f(rec).map_err(|err| error = Some(err)));
        result.map_err(|failure| failure.map(|()| error.expect("visitor returned an error")))
    }

    fn for_each_dyn(
        &mut self,
        header: &Header,
        visit: &mut dyn FnMut(&mut Vec<u8>) -> Result<(), ()>,
    ) -> Result<(), Result<(), ReadError>> {
        let n_targets = self.n_targets;
        // `sam_read1`'s filter, on the record as htslib holds it (FASTA/FASTQ are not filtered).
        let filter = match &self.inner {
            Inner::Other { reader, .. }
                if matches!(reader.format(), Format::Fastq | Format::Fasta) =>
            {
                None
            }
            _ => self.filter.clone(),
        };
        let mut f = move |rec: &mut Vec<u8>| -> Result<(), Result<(), ReadError>> {
            if let Some(flt) = &filter {
                match flt.keep_raw(rec) {
                    Ok(true) => {}
                    Ok(false) => return Ok(()),
                    // The filter printed why.
                    Err(_) => return Err(Err(ReadError(String::new()))),
                }
            }
            visit(rec).map_err(Ok)
        };
        match &mut self.inner {
            Inner::Bam(r) => {
                let mut rec = Vec::new();
                while next_bam_record(r, n_targets, &mut rec).map_err(Err)? {
                    f(&mut rec)?;
                }
                Ok(())
            }
            Inner::Other { reader, .. }
                if matches!(reader.format(), Format::Fastq | Format::Fasta) =>
            {
                let r = reader.fastx_reader().expect("checked");
                let mut rec = Vec::new();
                while r.read(&mut rec).map_err(|e| Err(ReadError::io(&e)))? {
                    f(&mut rec)?;
                }
                Ok(())
            }
            Inner::Other { reader, .. } if reader.format() == Format::Cram => {
                // CRAM records straight to raw BAM records (`raw::cram`, as view reads them):
                // the same bytes as the RecordBuf + MD/NM + BAM encoder path below.
                let parsed = header.parsed().clone();
                let mut rec = Vec::new();
                let mut stop = None;
                let res = reader.for_each_raw_cram(&parsed, |raw| {
                    rec.clear();
                    rec.extend_from_slice(raw);
                    if let Err(e) = from_bam_block(&mut rec, n_targets) {
                        stop = Some(Err(e));
                        return Ok(false);
                    }
                    match f(&mut rec) {
                        Ok(()) => Ok(true),
                        Err(e) => {
                            stop = Some(e);
                            Ok(false)
                        }
                    }
                });
                if let Some(s) = stop {
                    return Err(s);
                }
                res.map(|_| ()).map_err(|e| Err(ReadError::io(&e)))
            }
            Inner::Other { reader, sam: true } => {
                // SAM lines through `samfast` where it can (byte for byte what the noodles path
                // below makes of them), the rest through noodles as below.
                let parsed = header.parsed().clone();
                let mut w = bam::io::Writer::from(Vec::new());
                let mut buf = Vec::new();
                let mut stop = None;
                let res = reader.for_each_sam(&parsed, |item| {
                    use noodles::sam::alignment::io::Write as _;
                    let rec: &mut Vec<u8> = match item {
                        SamRecord::Raw(raw) => {
                            from_fast_block(raw);
                            return match f(raw) {
                                Ok(()) => Ok(true),
                                Err(e) => {
                                    stop = Some(e);
                                    Ok(false)
                                }
                            };
                        }
                        SamRecord::Buf(rb) => {
                            let normalized = normalize_sam_record(rb);
                            let rb = normalized.as_ref().unwrap_or(rb);
                            w.get_mut().clear();
                            if let Err(e) = w.write_alignment_record(&parsed, rb) {
                                stop = Some(Err(ReadError::io(&e)));
                                return Ok(false);
                            }
                            buf.clear();
                            buf.extend_from_slice(&w.get_ref()[4..]);
                            &mut buf
                        }
                    };
                    if let Err(e) = from_bam_block(rec, n_targets) {
                        stop = Some(Err(e));
                        return Ok(false);
                    }
                    match f(rec) {
                        Ok(()) => Ok(true),
                        Err(e) => {
                            stop = Some(e);
                            Ok(false)
                        }
                    }
                });
                if let Some(s) = stop {
                    return Err(s);
                }
                res.map(|_| ()).map_err(|e| Err(ReadError::io(&e)))
            }
            Inner::Other { reader, sam } => {
                let sam = *sam;
                let parsed = header.parsed().clone();
                let mut w = bam::io::Writer::from(Vec::new());
                let mut rec = Vec::new();
                let mut stop = None;
                let res = reader.for_each_record(&parsed, |rb| {
                    use noodles::sam::alignment::io::Write as _;
                    let normalized;
                    let rb = if sam {
                        match normalize_sam_record(rb) {
                            Some(n) => {
                                normalized = n;
                                &normalized
                            }
                            None => rb,
                        }
                    } else {
                        rb
                    };
                    w.get_mut().clear();
                    if let Err(e) = w.write_alignment_record(&parsed, rb) {
                        stop = Some(Err(ReadError::io(&e)));
                        return Ok(false);
                    }
                    rec.clear();
                    rec.extend_from_slice(&w.get_ref()[4..]);
                    if let Err(e) = from_bam_block(&mut rec, n_targets) {
                        stop = Some(Err(e));
                        return Ok(false);
                    }
                    match f(&mut rec) {
                        Ok(()) => Ok(true),
                        Err(e) => {
                            stop = Some(e);
                            Ok(false)
                        }
                    }
                });
                if let Some(s) = stop {
                    return Err(s);
                }
                res.map_err(|e| Err(ReadError::io(&e)))
            }
        }
    }
}

/// A rough version of htslib's SAM detection: a header line or a tab-separated alignment line.
fn looks_like_sam(s: &[u8]) -> bool {
    for p in [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"] {
        if s.starts_with(p) {
            return true;
        }
    }
    let line = s.split(|&b| b == b'\n').next().unwrap_or(s);
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let num = |c: &[u8]| !c.is_empty() && c.iter().all(u8::is_ascii_digit);
    cols.len() >= 9 && num(cols[1]) && num(cols[3]) && num(cols[4])
}

/// `bam_read1` + `sam_read1_bam`: the next record in written form, `Ok(false)` at a clean EOF.
fn next_bam_record<R: Read>(
    r: &mut BgzfReader<R>,
    n_targets: i32,
    rec: &mut Vec<u8>,
) -> Result<bool, ReadError> {
    let io_err = |e: io::Error| ReadError::io(&e);
    let mut b4 = [0u8; 4];
    let got = r.read(&mut b4).map_err(io_err)?;
    if got == 0 {
        return Ok(false);
    }
    if got != 4 {
        return Err(ReadError("[E::bam_read1] Truncated BAM record".into()));
    }
    let block_len = i32::from_le_bytes(b4);
    if block_len < 32 {
        return Err(ReadError("[E::bam_read1] Corrupted BAM record".into()));
    }
    let want = block_len as usize;
    rec.clear();
    // Grow in steps so a corrupt length cannot force a huge allocation.
    let mut have = 0;
    while have < want {
        let step = (want - have).min(1 << 20);
        rec.resize(have + step, 0);
        let got = r
            .read(&mut rec[have..have + step])
            .map_err(|e| body_read_error(&e, rec, have, want))?;
        have += got;
        if got < step {
            return Err(ReadError("[E::bam_read1] Truncated BAM record".into()));
        }
    }
    from_bam_block(rec, n_targets)?;
    Ok(true)
}

/// A BGZF failure while reading a record body of `want` bytes, `have` of them read before the
/// failing read. `bam_read1` reads the body in three parts (the 32-byte core, the name, the
/// rest), so htslib's closing `bgzf_read` line counts within the part the failure hit.
#[cold]
fn body_read_error(e: &io::Error, rec: &[u8], have: usize, want: usize) -> ReadError {
    let mut err = ReadError::io(e);
    if crate::index::bgzf::BgzfError::of(e).is_none() {
        return err;
    }
    let Some(at) = err.0.rfind(" after ") else {
        return err;
    };
    let Some(done) = err.0[at + 7..]
        .split(' ')
        .next()
        .and_then(|d| d.parse::<usize>().ok())
    else {
        return err;
    };
    let total = have + done;
    let (done, want) = if total < 32 {
        (total, 32)
    } else {
        let l_qname = usize::from(rec[8]);
        if total < 32 + l_qname {
            (total - 32, l_qname)
        } else {
            (total - 32 - l_qname, want - 32 - l_qname)
        }
    };
    err.0.truncate(at);
    err.0.push_str(&format!(" after {done} of {want} bytes"));
    err
}

/// A temporary run file written by the sort (BAM).
pub struct TempReader {
    r: BgzfReader<BufReader<File>>,
    n_targets: i32,
}

impl TempReader {
    /// Open and skip the header. `threads` > 0 inflates on that many worker threads.
    pub fn open(path: &std::path::Path, n_targets: i32, threads: i32) -> io::Result<Self> {
        let f = crate::io::open_file(path)?;
        let mut r = BgzfReader::with_threads(BufReader::with_capacity(1 << 16, f), threads);
        read_bam_header(&mut r).map_err(|(e, _)| e)?;
        Ok(Self { r, n_targets })
    }

    pub fn next(&mut self, rec: &mut Vec<u8>) -> Result<bool, ReadError> {
        next_bam_record(&mut self.r, self.n_targets, rec)
    }
}

/// `bam_hdr_read` via noodles (as [`AlignmentReader::read_header`] does for BAM). A BGZF failure
/// is returned as the error of its first read (`Invalid BAM binary header`) or a later one.
fn read_bam_header<R: Read>(r: &mut BgzfReader<R>) -> Result<Header, (io::Error, bool)> {
    let mut br = bam::io::Reader::from(BgzfRead(r));
    let mut hr = br.header_reader();
    hr.read_magic_number().map_err(|e| (e, true))?;
    let mut text = Vec::new();
    let rest = (|| {
        {
            let mut raw = hr.raw_sam_header_reader()?;
            raw.read_to_end(&mut text)?;
            raw.discard_to_end()?;
        }
        let refs = hr.read_reference_sequences()?;
        Header::from_bam(text, refs)
    })();
    rest.map_err(|e| (e, false))
}

/// `decompress_peek_gz`: the first bytes a gzip inflater gets out of `head`, however it ends.
fn gzip_peek(head: &[u8]) -> Vec<u8> {
    let mut z = flate2::Decompress::new_gzip(15);
    let mut out = vec![0u8; 4];
    let _ = z.decompress(head, &mut out, flate2::FlushDecompress::None);
    out.truncate(z.total_out() as usize);
    out
}

/// What `bam_hdr_read` logs when a BGZF read fails.
fn log_header_failure((e, magic): &(io::Error, bool)) {
    if crate::index::bgzf::BgzfError::of(e).is_some() {
        eprintln!("{e}");
        crate::hts_log::error(
            "bam_hdr_read",
            if *magic {
                "Invalid BAM binary header"
            } else {
                "Error reading BGZF stream"
            },
        );
    }
}

/// htslib's SAM parser repairs a few inconsistencies on input (same as `samx view`): unknown or
/// zero positions make the read unmapped, a mapped read without CIGAR is unmapped, and a mate
/// without position has no reference.
pub fn normalize_sam_record(rec: &RecordBuf) -> Option<RecordBuf> {
    let mut changed = false;
    let mut out = rec.clone();
    if out.reference_sequence_id().is_some() && out.alignment_start().is_none() {
        *out.reference_sequence_id_mut() = None;
        changed = true;
    }
    let mut flags = out.flags();
    if out.reference_sequence_id().is_none() && !flags.is_unmapped() {
        flags |= Flags::UNMAPPED;
        changed = true;
    }
    if out.cigar().as_ref().is_empty() && !flags.is_unmapped() {
        flags |= Flags::UNMAPPED;
        changed = true;
    }
    *out.flags_mut() = flags;
    if out.mate_reference_sequence_id().is_some() && out.mate_alignment_start().is_none() {
        *out.mate_reference_sequence_id_mut() = None;
        changed = true;
    }
    changed.then_some(out)
}
