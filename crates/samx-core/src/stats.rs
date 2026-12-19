//! What `flagstat` and `idxstats` need: the few core fields of each record (reference, mate
//! reference, flag, MAPQ) from SAM / BGZF-SAM / BAM / CRAM, and the per-reference counts stored in
//! a BAI/CSI index (htslib `hts_idx_get_stat`, `hts_idx_get_n_no_coor`).
//!
//! BAM goes through the htslib-exact record reader of the indexer (`bam_read1` checks, mate and
//! reference id range), every other format through [`AlignmentReader`] (CRAM decoding only the
//! fields counting needs, like `CRAM_OPT_REQUIRED_FIELDS`).

use std::io::{self, BufRead, Read};
use std::path::PathBuf;

use crate::bamscan::BamScanner;
use crate::filter::RecordFilter;
use crate::index::bgzf::{
    self, MAX_BLOCK_SIZE, Reader as BgzfReader, inflate_block, read_raw_block,
};
use crate::index::deflate::Decompressor;
use crate::index::records::{BamRecords, ByteSource, Rec, read_bam_header};
use noodles::sam::alignment::RecordBuf;

use crate::io::{AlignmentReader, Format, ReaderOptions, open_input_send};
use crate::rawbam::RefSeq;
use crate::samline::{Need, Rec as SamRec, SamParser, text_flag};

/// `bgzf_mt_read_block` reading the first `blocks` BGZF blocks of `path` as htslib's reader
/// thread does: the error code of the first one it cannot read (`BGZF_ERR_HEADER` 2 for a short
/// or bad block header, `BGZF_ERR_IO` 4 for a short block). Inflating is not its job, and plain
/// gzip makes htslib fall back to reading unthreaded (`None`).
fn mt_read_ahead_failure(path: &str, blocks: usize) -> Option<i32> {
    const BGZF_ERR_HEADER: i32 = 2;
    const BGZF_ERR_IO: i32 = 4;
    if crate::remote::is_url(path) {
        return None;
    }
    let mut f = crate::io::open_file(path).ok()?;
    let mut hdr = [0u8; bgzf::BLOCK_HEADER_LENGTH];
    for _ in 0..blocks {
        match bgzf::read_full(&mut f, &mut hdr).ok()? {
            0 => return None,
            n if n < hdr.len() => return Some(BGZF_ERR_HEADER),
            _ => {}
        }
        match bgzf::check_header(&hdr) {
            None => return Some(BGZF_ERR_HEADER),
            Some(false) => return None,
            Some(true) => {}
        }
        let len = usize::from(u16::from_le_bytes([hdr[16], hdr[17]])) + 1;
        if len < hdr.len() {
            return Some(BGZF_ERR_HEADER);
        }
        let rest = (len - hdr.len()) as u64;
        if io::copy(&mut (&mut f).take(rest), &mut io::sink()).ok()? != rest {
            return Some(BGZF_ERR_IO);
        }
    }
    None
}

/// The fields of one record that the statistics commands use.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Core {
    pub tid: i32,
    pub mtid: i32,
    pub flag: u16,
    pub mapq: u8,
}

/// Why an input could not be opened for statistics.
#[derive(Debug)]
pub enum OpenError {
    /// The file could not be opened (or detected as an alignment format).
    Open(io::Error),
    /// The header could not be read (`sam_hdr_read` returned NULL).
    Header,
}

/// A record source with its reference dictionary.
pub struct StatReader {
    kind: Kind,
    format: Format,
    targets: Vec<(Vec<u8>, i64)>,
    /// `--input-fmt-option filter=` (htslib's `fp->filter`): the records it rejects are never
    /// seen. With one, records are decoded in full to evaluate it.
    filter: Option<RecordFilter>,
    cram_fields: CramFields,
}

/// [`ByteSource`] over the BAM scanner that keeps the header text `read_bam_header` skips (the
/// filter needs the whole header).
struct KeepText<'a> {
    inner: &'a mut BamScanner,
    text: Option<Vec<u8>>,
}

impl ByteSource for KeepText<'_> {
    fn read_bytes(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        self.inner.read_bytes(buf)
    }

    /// The only skip is the `l_text` header text.
    fn skip_bytes(&mut self, n: u64) -> io::Result<u64> {
        if self.text.is_some() {
            return self.inner.skip_bytes(n);
        }
        let mut text = Vec::new();
        // In one read as `bam_hdr_read` does, unless `l_text` is too large to trust.
        let step = if n <= 1 << 26 { n as usize } else { 1 << 16 };
        while (text.len() as u64) < n {
            let at = text.len();
            let want = step.min((n - at as u64) as usize);
            text.resize(at + want, 0);
            let got = self.inner.read_bytes(&mut text[at..])?;
            text.truncate(at + got);
            if got < want {
                break;
            }
        }
        let got = text.len() as u64;
        self.text = Some(text);
        Ok(got)
    }
}

/// A BAM header from its text and binary reference list, for the filter (`fp->bam_header`).
fn bam_header(text: Vec<u8>, targets: &[(Vec<u8>, i64)]) -> crate::header::Header {
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    let refs = || {
        targets
            .iter()
            .map(|(name, len)| {
                let len = std::num::NonZero::new((*len).max(1) as usize)
                    .unwrap_or(std::num::NonZero::<usize>::MIN);
                (name.clone().into(), Map::<ReferenceSequence>::new(len))
            })
            .collect()
    };
    crate::header::Header::from_bam(text, refs())
        .or_else(|_| crate::header::Header::from_bam(Vec::new(), refs()))
        .expect("a header without text")
}

/// What the command asks htslib to decode of CRAM records (`CRAM_OPT_REQUIRED_FIELDS`), which
/// is all an input filter sees of them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CramFields {
    /// `flagstat`: `SAM_FLAG | SAM_MAPQ | SAM_RNEXT`.
    #[default]
    FlagMapqRnext,
    /// `idxstats` (counting the records): `SAM_RNAME | SAM_FLAG`.
    RnameFlag,
}

/// The CRAM record as htslib's `cram_to_bam` builds it when only `fields` are decoded (raw
/// BAM, no `block_size`), from the core fields htslib decodes for counting: the name is `?`,
/// there is no CIGAR, sequence, quality or tag. Without `SAM_MAPQ` a mapped read gets MAPQ 40
/// (`cram_decode_seq`'s default) and an unmapped one 0; without `SAM_RNEXT` the mate fields
/// are cleared (`cram_decode_slice_xref`).
///
/// Not reproduced: htslib sets the position of every record to its container's start (the AP
/// series is not decoded) and derives the mate position and TLEN from those, so filters on
/// `pos`, `mpos`, `tlen` or `endpos` see -1 / 0 here.
fn cram_required_record(c: &Core, fields: CramFields, out: &mut Vec<u8>) {
    const BAM_FUNMAP: u16 = 4;
    let (mapq, mtid) = match fields {
        CramFields::FlagMapqRnext => (c.mapq, c.mtid),
        CramFields::RnameFlag if c.flag & BAM_FUNMAP != 0 => (0, -1),
        CramFields::RnameFlag => (40, -1),
    };
    out.clear();
    out.extend_from_slice(&c.tid.to_le_bytes());
    out.extend_from_slice(&(-1i32).to_le_bytes()); // pos
    out.push(4); // l_read_name: "?" and its NUL, padded to 4 (`bam_set1`)
    out.push(mapq);
    out.extend_from_slice(&4680u16.to_le_bytes()); // bin of an unplaced read
    out.extend_from_slice(&0u16.to_le_bytes()); // n_cigar_op
    out.extend_from_slice(&c.flag.to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes()); // l_seq
    out.extend_from_slice(&mtid.to_le_bytes());
    out.extend_from_slice(&(-1i32).to_le_bytes()); // next_pos
    out.extend_from_slice(&0i32.to_le_bytes()); // tlen
    out.extend_from_slice(b"?\0\0\0");
}

enum Kind {
    Bam {
        scanner: Box<BamScanner>,
        records: BamRecords,
    },
    Other {
        reader: Box<AlignmentReader>,
        header: Box<noodles::sam::Header>,
    },
}

/// Read the first non-empty block of a BGZF stream. `Ok(None)` when the stream does not start
/// with a BGZF block that holds `BAM\x01`; then `raw` holds every byte consumed so far (to be
/// chained in front of the rest), including partial reads before an error.
fn sniff_bam(
    input: &mut Box<dyn BufRead + Send>,
    raw: &mut Vec<u8>,
) -> io::Result<Option<(u64, Vec<u8>)>> {
    struct Tee<'a, R>(&'a mut R, &'a mut Vec<u8>);
    impl<R: Read> Read for Tee<'_, R> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.0.read(buf)?;
            self.1.extend_from_slice(&buf[..n]);
            Ok(n)
        }
    }

    let mut decomp = Decompressor::new();
    let mut block = vec![0u8; MAX_BLOCK_SIZE];
    let mut pos = 0u64;
    loop {
        let n = read_raw_block(&mut Tee(input, raw), pos, &mut block)?;
        if n == 0 {
            return Ok(None);
        }
        let mut out = vec![0u8; MAX_BLOCK_SIZE];
        let len = inflate_block(&mut decomp, &block[..n], &mut out, pos)?;
        pos += n as u64;
        if len == 0 {
            continue;
        }
        out.truncate(len);
        if out.starts_with(b"BAM\x01") {
            return Ok(Some((pos, out)));
        }
        return Ok(None);
    }
}

impl StatReader {
    /// See [`AlignmentReader::set_hts_thread_pool`].
    pub fn set_hts_thread_pool(&mut self, pool: bool) {
        match &mut self.kind {
            Kind::Other { reader, .. } => reader.set_hts_thread_pool(pool),
            Kind::Bam { scanner, .. } => scanner.set_mt(pool),
        }
    }

    /// Open `path` (`-` is stdin), detect its format and read the header. `threads` is `-@`;
    /// `minimal` decodes only the fields counting needs from CRAM. `reference` is the input
    /// reference (`--input-fmt-option reference=`): with it a CRAM header's `@SQ` lengths are
    /// sanitised as htslib does (see [`crate::io::AlignmentReader::read_header`]). `filter` is
    /// `--input-fmt-option filter=EXPR` (see [`StatReader::for_each`]).
    pub fn open(
        path: &str,
        threads: usize,
        minimal: bool,
        reference: Option<PathBuf>,
        filter: Option<&str>,
    ) -> Result<Self, OpenError> {
        Self::open_mt(path, threads, minimal, reference, false, filter)
    }

    /// [`StatReader::open`] for a command that gave htslib a thread pool before reading the
    /// header (`header_pool`), which changes the BGZF failure messages.
    pub fn open_mt(
        path: &str,
        threads: usize,
        minimal: bool,
        reference: Option<PathBuf>,
        header_pool: bool,
        filter: Option<&str>,
    ) -> Result<Self, OpenError> {
        let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
        let mut input = open_input_send(path).map_err(|e| {
            crate::hts_log::open_failed_io(path, &e);
            OpenError::Open(e)
        })?;
        // A directory opens but cannot be read: `hts_hopen` is what fails.
        match input.fill_buf() {
            Err(e) => {
                crate::hts_log::open_failed_io(path, &e);
                return Err(OpenError::Open(e));
            }
            Ok(head) => {
                if let Some(e) = crate::hts_log::cram_v4_open_failure(path, head) {
                    return Err(OpenError::Open(e));
                }
            }
        }
        // htslib's reader thread runs ahead of the header read: a block it cannot read near the
        // start ends the queue before the header's block is handed over.
        let ahead = if header_pool && path != crate::io::STDIO {
            mt_read_ahead_failure(path, 2 * threads.max(1))
        } else {
            None
        };
        Self::from_input_ref(
            input,
            threads,
            minimal,
            reference,
            header_pool,
            ahead,
            filter,
        )
        .inspect_err(|e| {
            if let OpenError::Open(e) = e {
                crate::hts_log::reference_open_failed(path, e);
            }
        })
    }

    /// Like [`StatReader::open`] on an already-open input, without a reference (also used by
    /// fuzzing).
    pub fn from_input(
        input: Box<dyn BufRead + Send>,
        threads: usize,
        minimal: bool,
    ) -> Result<Self, OpenError> {
        Self::from_input_ref(input, threads, minimal, None, false, None, None)
    }

    fn from_input_ref(
        mut input: Box<dyn BufRead + Send>,
        threads: usize,
        minimal: bool,
        reference: Option<PathBuf>,
        header_pool: bool,
        ahead_failure: Option<i32>,
        filter: Option<&str>,
    ) -> Result<Self, OpenError> {
        let opened_eof = crate::hts_log::take_opened_eof_state();
        let (eof, remote_eof) = match &opened_eof {
            Some(crate::hts_log::OpenedEof::Local(b)) => (Some(*b), None),
            Some(crate::hts_log::OpenedEof::Remote(re)) => (None, Some(re.clone())),
            None => (None, None),
        };
        let head = input.fill_buf().map_err(OpenError::Open)?;
        if head.is_empty() {
            // htslib: `sam_hdr_read` fails on an empty file or stream.
            return Err(OpenError::Header);
        }
        if head.starts_with(&[0x1f, 0x8b]) {
            let mut raw = Vec::new();
            match sniff_bam(&mut input, &mut raw) {
                Ok(Some((pos, first))) => {
                    let mut scanner = Box::new(BamScanner::new(input, pos, first, threads));
                    scanner.set_mt(header_pool);
                    scanner.set_remote_eof(remote_eof);
                    if eof == Some(false) {
                        crate::hts_log::bam_hdr_read_eof_warning();
                    }
                    if let Some(code) = ahead_failure {
                        crate::hts_log::error(
                            "bgzf_read",
                            format_args!(
                                "Read block operation failed with error {code} after 0 of 4 bytes"
                            ),
                        );
                        crate::hts_log::error("bam_hdr_read", "Invalid BAM binary header");
                        return Err(OpenError::Header);
                    }
                    let mut src = KeepText {
                        inner: &mut scanner,
                        // Without a filter the text is skipped.
                        text: filter.is_none().then(Vec::new),
                    };
                    let targets = read_bam_header(&mut src).map_err(|m| {
                        eprintln!("{m}");
                        OpenError::Header
                    })?;
                    let text = src.text.take().unwrap_or_default();
                    let mut records = BamRecords::new(targets.len());
                    records.skip_qname();
                    let targets: Vec<(Vec<u8>, i64)> =
                        targets.into_iter().map(|t| (t.name, t.len)).collect();
                    let filter =
                        filter.map(|expr| RecordFilter::new(expr, &bam_header(text, &targets)));
                    return Ok(Self {
                        kind: Kind::Bam { scanner, records },
                        format: Format::Bam,
                        targets,
                        filter,
                        cram_fields: CramFields::default(),
                    });
                }
                // BGZF SAM (or a stream that fails on its first block, which the generic
                // reader reports): hand it the stream from the start.
                Ok(None) | Err(_) => {
                    crate::hts_log::set_opened_eof_state(opened_eof);
                    let chained: Box<dyn BufRead> = Box::new(io::Cursor::new(raw).chain(input));
                    return Self::other(chained, threads, minimal, reference, filter);
                }
            }
        }
        crate::hts_log::set_opened_eof_state(opened_eof);
        Self::other(input, threads, minimal, reference, filter)
    }

    fn other(
        input: Box<dyn BufRead>,
        threads: usize,
        minimal: bool,
        reference: Option<PathBuf>,
        filter: Option<&str>,
    ) -> Result<Self, OpenError> {
        let opts = ReaderOptions {
            threads,
            minimal,
            reference,
            ..Default::default()
        };
        let reader = AlignmentReader::from_reader(input, &opts).map_err(|e| {
            if crate::index::bgzf::BgzfError::of(&e).is_some()
                || matches!(
                    e.kind(),
                    io::ErrorKind::UnexpectedEof | io::ErrorKind::InvalidData
                )
            {
                if crate::index::bgzf::BgzfError::of(&e).is_some() {
                    eprintln!("{e}");
                }
                OpenError::Header
            } else {
                OpenError::Open(e)
            }
        })?;
        Self::finish_other(reader, filter)
    }

    fn finish_other(mut reader: AlignmentReader, filter: Option<&str>) -> Result<Self, OpenError> {
        if reader.is_empty_input() {
            return Err(OpenError::Header);
        }
        let header = reader.read_header().map_err(|_| OpenError::Header)?;
        // The reader applies it to whatever decodes full records.
        let filter = filter.map(|expr| RecordFilter::new(expr, &header));
        reader.set_filter(filter.clone());
        let parsed = header.parsed().clone();
        let targets = parsed
            .reference_sequences()
            .iter()
            .map(|(n, m)| (n.to_vec(), usize::from(m.length()) as i64))
            .collect();
        Ok(Self {
            format: reader.format(),
            kind: Kind::Other {
                reader: Box::new(reader),
                header: Box::new(parsed),
            },
            targets,
            filter,
            cram_fields: CramFields::default(),
        })
    }

    /// What an input filter sees of CRAM records (the command's `CRAM_OPT_REQUIRED_FIELDS`).
    pub fn set_cram_fields(&mut self, fields: CramFields) {
        self.cram_fields = fields;
    }

    pub fn format(&self) -> Format {
        self.format
    }

    /// `(name, length)` of every reference, in header order.
    pub fn targets(&self) -> &[(Vec<u8>, i64)] {
        &self.targets
    }

    /// Visit every record; `f` returns `false` to stop early. `Err` is a read failure (htslib's
    /// `sam_read1` returning < -1); nothing about the cause is kept beyond a message.
    ///
    /// With a filter, a record it rejects is skipped and one it fails to evaluate fails the read
    /// (htslib has printed why; the message is then the stale errno text, see
    /// [`crate::filter::as_filter_error`]).
    pub fn for_each<F: FnMut(&Core) -> bool>(&mut self, mut f: F) -> Result<(), String> {
        let core_of = |rec: &Rec| Core {
            tid: rec.tid,
            mtid: rec.mtid,
            flag: rec.flag,
            mapq: rec.mapq,
        };
        match &mut self.kind {
            Kind::Bam { scanner, records } => match &self.filter {
                None => scanner.scan(records, |rec: &Rec| f(&core_of(rec))),
                Some(flt) => {
                    // The record as `bam_read1` leaves it, for the filter.
                    let n_targets = self.targets.len() as i32;
                    let mut raw = Vec::new();
                    scanner.scan_raw(records, |rec: &Rec, bytes: &[u8]| {
                        raw.clear();
                        raw.extend_from_slice(&bytes[4..]);
                        crate::sort::record::from_bam_block(&mut raw, n_targets)
                            .map_err(|e| e.0)?;
                        match flt.keep_raw(&raw) {
                            Ok(true) => Ok(f(&core_of(rec))),
                            Ok(false) => Ok(true),
                            Err(e) => Err(e.to_string()),
                        }
                    })
                }
            },
            Kind::Other { reader, header } => {
                let lineno = reader.sam_lines();
                if let Some(body) = reader.sam_body() {
                    let filter = self.filter.as_ref();
                    return sam_lines(body, header, &self.targets, lineno, filter, f);
                }
                let core = |tid, mtid, flag, mapq| Core {
                    tid,
                    mtid,
                    flag,
                    mapq,
                };
                // CRAM: the filter sees the record as htslib decodes it for the command's
                // required fields.
                let (filter, fields) = (self.filter.as_ref(), self.cram_fields);
                let mut raw = Vec::new();
                if reader
                    .for_each_cram_core(header, |tid, mtid, flag, mapq| {
                        let c = core(tid, mtid, flag, mapq);
                        if let Some(flt) = filter {
                            cram_required_record(&c, fields, &mut raw);
                            if !flt.keep_raw(&raw)? {
                                return Ok(true);
                            }
                        }
                        Ok(f(&c))
                    })
                    .map_err(|e| e.to_string())?
                    .is_some()
                {
                    return Ok(());
                }
                reader
                    .for_each_record(header, |r| {
                        let id = |v: Option<usize>| v.map_or(-1, |i| i as i32);
                        Ok(f(&Core {
                            tid: id(r.reference_sequence_id()),
                            mtid: id(r.mate_reference_sequence_id()),
                            flag: u16::from(r.flags()),
                            mapq: r.mapping_quality().map_or(255, u8::from),
                        }))
                    })
                    .map_err(|e| e.to_string())
            }
        }
    }
}

/// SAM / SAM.gz record lines: [`SamParser`] where it can prove noodles would read the line to the
/// same values, noodles (exactly as `AlignmentReader::for_each_record` reads a line) where it
/// can't. Then htslib's `sam_parse1` repairs: a reference without a position, or none at all,
/// makes the read unmapped; so does a missing CIGAR; a mate without a position has no reference;
/// and a CIGAR must agree with a non-empty SEQ (whatever the flag says).
fn sam_lines<F: FnMut(&Core) -> bool>(
    body: &mut dyn BufRead,
    header: &noodles::sam::Header,
    targets: &[(Vec<u8>, i64)],
    mut lineno: u64,
    filter: Option<&RecordFilter>,
    mut f: F,
) -> Result<(), String> {
    // The filter sees each line as `AlignmentReader::for_each_sam` hands it over.
    let mut fast = filter
        .map(|_| crate::samfast::SamFast::new(header.reference_sequences().keys().map(|n| &n[..])));
    let (mut fraw, mut frb) = (Vec::new(), RecordBuf::default());
    let refs: Vec<RefSeq> = targets
        .iter()
        .map(|(name, len)| RefSeq {
            name: name.clone(),
            len: *len,
        })
        .collect();
    let mut parser = SamParser::new(&refs);
    let mut rec = SamRec::default();
    let mut rb = RecordBuf::default();
    let need = Need::default();
    // One line (with its newline, if any); `Ok(false)` stops the scan.
    let mut one = |line: &[u8]| -> Result<bool, String> {
        lineno += 1;
        let text = line.strip_suffix(b"\n").unwrap_or(line);
        // `rb` holds this line (noodles parsed it, logging htslib's warnings once).
        let mut have_rb = false;
        if parser.parse(text, need, &mut rec).is_none() {
            have_rb = true;
            let mut r = noodles::sam::io::Reader::new(line);
            let n = r
                .read_record_buf(header, &mut rb)
                .map_err(|e| noodles::sam::samx_log::read1_failed(e, lineno).to_string())?;
            if n == 0 {
                return Ok(false);
            }
            let id = |v: Option<usize>| v.map_or(-1, |i| i as i32);
            rec.tid = id(rb.reference_sequence_id());
            rec.mtid = id(rb.mate_reference_sequence_id());
            rec.pos = rb
                .alignment_start()
                .map_or(-1, |p| usize::from(p) as i64 - 1);
            rec.mpos = rb
                .mate_alignment_start()
                .map_or(-1, |p| usize::from(p) as i64 - 1);
            // noodles keeps the 12 defined flag bits, htslib all 16.
            rec.flag = text_flag(text).unwrap_or_else(|| u16::from(rb.flags()));
            rec.mapq = rb.mapping_quality().map_or(255, u8::from);
            rec.l_qseq = rb.sequence().len();
            rec.cigar.clear();
            let mut qlen = 0usize;
            for op in rb.cigar().as_ref() {
                // htslib `parse_cigar`: an operation length must fit 28 bits.
                if op.len() >= 1 << 28 {
                    return Err("CIGAR length too long".into());
                }
                rec.cigar.push(0);
                if op.kind().consumes_read() {
                    qlen += op.len();
                }
            }
            if rec.l_qseq > 0 && !rec.cigar.is_empty() && qlen != rec.l_qseq {
                return Err("CIGAR and query sequence are of different length".into());
            }
        } else if rec.l_qseq > 0 && !rec.cigar.is_empty() && rec.qlen() != rec.l_qseq as i64 {
            return Err("CIGAR and query sequence are of different length".into());
        }
        let mut c = Core {
            tid: rec.tid,
            mtid: rec.mtid,
            flag: rec.flag,
            mapq: rec.mapq,
        };
        if c.tid >= 0 && rec.pos < 0 {
            c.tid = -1;
        }
        if c.tid < 0 || rec.cigar.is_empty() {
            c.flag |= 4;
        }
        if c.mtid >= 0 && rec.mpos < 0 {
            c.mtid = -1;
        }
        if let (Some(flt), Some(fast)) = (filter, fast.as_mut()) {
            // The line's `sam_parse1` warnings were written above: not again.
            use noodles::sam::samx_log::muted;
            let keep = if muted(|| fast.encode(text, &mut fraw)) {
                flt.keep_raw(&fraw)
            } else if have_rb {
                // The same line as noodles read it above.
                crate::io::normalize_sam_sequence(&mut rb);
                flt.keep_buf(&rb)
            } else {
                muted(|| {
                    let mut r = noodles::sam::io::Reader::new(line);
                    r.read_record_buf(header, &mut frb)
                })
                .map_err(|e| noodles::sam::samx_log::read1_failed(e, lineno).to_string())?;
                crate::io::normalize_sam_sequence(&mut frb);
                flt.keep_buf(&frb)
            };
            if !keep.map_err(|e| e.to_string())? {
                return Ok(true);
            }
        }
        Ok(f(&c))
    };
    let mut carry: Vec<u8> = Vec::new();
    loop {
        let buf = body.fill_buf().map_err(|e| e.to_string())?;
        if buf.is_empty() {
            // A last line without a newline.
            if !carry.is_empty() {
                one(&carry)?;
            }
            return Ok(());
        }
        match memchr::memchr(b'\n', buf) {
            Some(i) if carry.is_empty() => {
                let more = one(&buf[..=i])?;
                body.consume(i + 1);
                if !more {
                    return Ok(());
                }
            }
            Some(i) => {
                carry.extend_from_slice(&buf[..=i]);
                body.consume(i + 1);
                let more = one(&carry)?;
                carry.clear();
                if !more {
                    return Ok(());
                }
            }
            None => {
                carry.extend_from_slice(buf);
                let n = buf.len();
                body.consume(n);
            }
        }
    }
}

/// Per-reference `(mapped, unmapped)` counts and the unplaced-read count from a BAI/CSI/TBI file.
#[derive(Debug, Default)]
pub struct IndexStats {
    per_ref: Vec<Option<(u64, u64)>>,
    n_no_coor: u64,
}

impl IndexStats {
    /// `hts_idx_get_stat`: `(mapped, unmapped)` of reference `tid`; `(0, 0)` when the index has
    /// no counts for it (htslib returns -1 and `idxstats` prints whatever its variables held; here
    /// zeros).
    pub fn get(&self, tid: usize) -> (u64, u64) {
        self.per_ref.get(tid).copied().flatten().unwrap_or((0, 0))
    }

    /// `hts_idx_get_n_no_coor`
    pub fn n_no_coor(&self) -> u64 {
        self.n_no_coor
    }
}

/// The index file's decompressed bytes like `bgzf_open(fn, "r")` reads them: plain, BGZF or gzip.
/// Bytes up to a decompression error are kept (htslib only fails if it needs more).
fn decode_index_bytes(data: &[u8]) -> Vec<u8> {
    if !data.starts_with(&[0x1f, 0x8b]) {
        return data.to_vec();
    }
    let mut out = Vec::new();
    let mut buf = vec![0u8; 1 << 16];
    if bgzf::check_header(data) == Some(true) {
        let mut r = BgzfReader::new(io::Cursor::new(data));
        while let Ok(n) = r.read(&mut buf) {
            out.extend_from_slice(&buf[..n]);
            if n < buf.len() {
                break;
            }
        }
    } else {
        let mut r = flate2::read::MultiGzDecoder::new(data);
        while let Ok(n) = r.read(&mut buf) {
            if n == 0 {
                break;
            }
            out.extend_from_slice(&buf[..n]);
        }
    }
    out
}

struct Cursor<'a> {
    b: &'a [u8],
    p: usize,
}

impl<'a> Cursor<'a> {
    fn take(&mut self, n: usize) -> Option<&'a [u8]> {
        let end = self.p.checked_add(n)?;
        let s = self.b.get(self.p..end)?;
        self.p = end;
        Some(s)
    }
    fn u32(&mut self) -> Option<u32> {
        self.take(4)
            .map(|s| u32::from_le_bytes([s[0], s[1], s[2], s[3]]))
    }
    fn u64(&mut self) -> Option<u64> {
        self.take(8)
            .map(|s| u64::from_le_bytes(s.try_into().expect("8 bytes")))
    }
}

/// htslib `idx_read` + `idx_read_core`, keeping only what `idxstats` prints. `None` when htslib
/// would fail to load the file.
pub fn parse_index(data: &[u8]) -> Option<IndexStats> {
    let mut c = Cursor { b: data, p: 0 };
    let magic = c.take(4)?;
    let (n_ref, n_lvls, csi) = match magic {
        b"CSI\x01" => {
            let _min_shift = c.u32()?;
            let n_lvls = c.u32()?;
            let l_meta = c.u32()? as usize;
            c.take(l_meta)?;
            let n = c.u32()?;
            (n, n_lvls as i32, true)
        }
        b"TBI\x01" => {
            let head = c.take(32)?;
            let n = u32::from_le_bytes([head[0], head[1], head[2], head[3]]);
            let l_nm = u32::from_le_bytes([head[28], head[29], head[30], head[31]]);
            if l_nm > u32::MAX - 29 {
                return None;
            }
            c.take(l_nm as usize)?;
            (n, 5, false)
        }
        b"BAI\x01" => (c.u32()?, 5, false),
        _ => return None,
    };
    if n_ref > i32::MAX as u32 {
        return None;
    }
    // META_BIN(idx) = n_bins + 1, with n_bins = ((1 << (3 * n_lvls + 3)) - 1) / 7 (int arithmetic).
    let n_bins = 1i32
        .wrapping_shl((3i32.wrapping_mul(n_lvls).wrapping_add(3)) as u32)
        .wrapping_sub(1)
        / 7;
    let meta_bin = n_bins.wrapping_add(1) as u32;
    // Every reference needs at least 4 bytes: don't allocate for an absurd count.
    let mut per_ref = Vec::with_capacity((n_ref as usize).min(data.len() / 4 + 1));
    let mut seen = std::collections::HashSet::new();
    for _ in 0..n_ref {
        let n = c.u32()? as i32;
        if n < 0 {
            return None;
        }
        seen.clear();
        let mut stat = None;
        for _ in 0..n {
            let key = c.u32()?;
            if !seen.insert(key) {
                return None; // duplicate bin number
            }
            if csi {
                c.u64()?;
            }
            let n_chunk = c.u32()? as i32;
            if n_chunk < 0 {
                return None;
            }
            let chunks = c.take((n_chunk as usize).checked_mul(16)?)?;
            if key == meta_bin && n_chunk > 1 {
                let u = u64::from_le_bytes(chunks[16..24].try_into().expect("8 bytes"));
                let v = u64::from_le_bytes(chunks[24..32].try_into().expect("8 bytes"));
                stat = Some((u, v));
            }
        }
        if !csi {
            let l_n = c.u32()? as i32;
            if l_n < 0 {
                return None;
            }
            c.take((l_n as usize).checked_mul(8)?)?;
        }
        per_ref.push(stat);
    }
    // A missing or short trailing count is read as 0.
    let n_no_coor = c.u64().unwrap_or(0);
    Some(IndexStats { per_ref, n_no_coor })
}

/// Load the index at `path` (see [`parse_index`]); `None` when it can't be read or parsed.
pub fn load_index(path: &str) -> Option<IndexStats> {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    load_index_bytes(&crate::io::read_bytes(path, MAX_INDEX_BYTES).ok()?)
}

/// The index of the BAM `path` as `sam_index_load2(fp, path, explicit)` loads it, logging what
/// htslib logs (`explicit`: the `-X` file; `path##idx##index` names one too).
pub fn load_index_logged(path: &str, explicit: Option<&str>) -> Option<IndexStats> {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    let (data_path, idx_override) = match (explicit, path.split_once("##idx##")) {
        (Some(i), _) => (path.split_once("##idx##").map_or(path, |(p, _)| p), Some(i)),
        (None, Some((p, i))) => (p, Some(i)),
        (None, None) => (path, None),
    };
    if crate::remote::is_url(data_path) || idx_override.is_some_and(crate::remote::is_url) {
        let raw = crate::region::load_index_bytes(data_path, idx_override, ".bai", MAX_INDEX_BYTES)
            .ok()?;
        return load_index_bytes(&raw);
    }
    let idx = crate::hts_log::find_index_logged(path, explicit, ".bai")?;
    let stats = load_index(&idx.to_string_lossy());
    if stats.is_none() {
        crate::hts_log::idx_load_failed(&idx);
    }
    stats
}

/// Like [`load_index`] on the file's bytes (also used by fuzzing).
pub fn load_index_bytes(data: &[u8]) -> Option<IndexStats> {
    parse_index(&decode_index_bytes(data))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A one-reference BAI: a data bin and the stats bin (37450) with `(mapped, unmapped)`.
    fn bai(stat: Option<(u64, u64)>, n_no_coor: Option<u64>) -> Vec<u8> {
        let mut b = b"BAI\x01".to_vec();
        b.extend_from_slice(&1u32.to_le_bytes());
        let bins: u32 = if stat.is_some() { 2 } else { 1 };
        b.extend_from_slice(&bins.to_le_bytes());
        // bin 4681, one chunk
        b.extend_from_slice(&4681u32.to_le_bytes());
        b.extend_from_slice(&1u32.to_le_bytes());
        b.extend_from_slice(&[0u8; 16]);
        if let Some((m, u)) = stat {
            b.extend_from_slice(&37450u32.to_le_bytes());
            b.extend_from_slice(&2u32.to_le_bytes());
            b.extend_from_slice(&[0u8; 16]); // chunk 0: offsets
            b.extend_from_slice(&m.to_le_bytes());
            b.extend_from_slice(&u.to_le_bytes());
        }
        b.extend_from_slice(&0u32.to_le_bytes()); // no linear index
        if let Some(n) = n_no_coor {
            b.extend_from_slice(&n.to_le_bytes());
        }
        b
    }

    #[test]
    fn bai_stats() {
        let s = parse_index(&bai(Some((7, 3)), Some(11))).unwrap();
        assert_eq!((s.get(0), s.n_no_coor()), ((7, 3), 11));
        // a reference past the end, or without the stats bin, counts as zero
        assert_eq!(s.get(1), (0, 0));
        let s = parse_index(&bai(None, Some(5))).unwrap();
        assert_eq!((s.get(0), s.n_no_coor()), ((0, 0), 5));
        // the trailing count may be missing (read as 0) or short
        assert_eq!(
            parse_index(&bai(Some((1, 2)), None)).unwrap().n_no_coor(),
            0
        );
        let mut short = bai(Some((1, 2)), Some(9));
        short.truncate(short.len() - 3);
        assert_eq!(parse_index(&short).unwrap().n_no_coor(), 0);
    }

    #[test]
    fn bad_indexes() {
        let good = bai(Some((7, 3)), Some(11));
        assert!(parse_index(b"").is_none());
        assert!(parse_index(b"BAM\x01").is_none());
        // anything cut inside the reference data fails to load
        for cut in 4..good.len() - 8 {
            assert!(parse_index(&good[..cut]).is_none(), "cut at {cut}");
        }
        // a duplicated bin number
        let mut dup = good.clone();
        dup[8..12].copy_from_slice(&2u32.to_le_bytes());
        let first = good[12..12 + 8 + 16].to_vec();
        let mut v = dup[..12].to_vec();
        v.extend_from_slice(&first);
        v.extend_from_slice(&first);
        v.extend_from_slice(&0u32.to_le_bytes());
        assert!(parse_index(&v).is_none());
        // negative counts
        let mut neg = good.clone();
        neg[8..12].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(parse_index(&neg).is_none());
    }

    #[test]
    fn compressed_index_bytes() {
        let raw = bai(Some((4, 5)), Some(6));
        let z = crate::index::bgzf_compress(&raw).unwrap();
        let s = load_index_bytes(&z).unwrap();
        assert_eq!((s.get(0), s.n_no_coor()), ((4, 5), 6));
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
        std::io::Write::write_all(&mut gz, &raw).unwrap();
        let s = load_index_bytes(&gz.finish().unwrap()).unwrap();
        assert_eq!(s.n_no_coor(), 6);
        // damaged compressed data fails to load
        let mut bad = z.clone();
        let mid = bad.len() / 2;
        bad[mid] ^= 0xff;
        assert!(load_index_bytes(&bad).is_none());
    }

    /// A BAM with `n` records of varying length (names and sequences), over one reference.
    fn bam(n: usize) -> Vec<u8> {
        let mut b = b"BAM\x01".to_vec();
        b.extend_from_slice(&0i32.to_le_bytes()); // l_text
        b.extend_from_slice(&1i32.to_le_bytes()); // n_ref
        b.extend_from_slice(&3i32.to_le_bytes());
        b.extend_from_slice(b"r1\0");
        b.extend_from_slice(&1_000_000i32.to_le_bytes());
        for i in 0..n {
            let name = format!("read{i}");
            let l_seq = 1 + (i * 7) % 300;
            let l_name = name.len() + 1;
            let block = 32 + l_name + l_seq.div_ceil(2) + l_seq;
            b.extend_from_slice(&(block as i32).to_le_bytes());
            b.extend_from_slice(&0i32.to_le_bytes()); // tid
            b.extend_from_slice(&(i as i32).to_le_bytes()); // pos
            b.push(l_name as u8);
            b.push((i % 61) as u8); // mapq
            b.extend_from_slice(&0u16.to_le_bytes()); // bin
            b.extend_from_slice(&0u16.to_le_bytes()); // n_cigar
            b.extend_from_slice(&((i % 4096) as u16).to_le_bytes()); // flag
            b.extend_from_slice(&(l_seq as i32).to_le_bytes());
            b.extend_from_slice(&(-1i32).to_le_bytes()); // mtid
            b.extend_from_slice(&(-1i32).to_le_bytes()); // mpos
            b.extend_from_slice(&0i32.to_le_bytes()); // tlen
            b.extend_from_slice(name.as_bytes());
            b.push(0);
            b.extend(std::iter::repeat_n(0x11u8, l_seq.div_ceil(2)));
            b.extend(std::iter::repeat_n(30u8, l_seq));
        }
        b
    }

    fn collect(z: &[u8], threads: usize) -> Result<Vec<(i32, u16, u8)>, String> {
        let input: Box<dyn BufRead + Send> = Box::new(io::Cursor::new(z.to_vec()));
        let mut r = StatReader::from_input(input, threads, true).map_err(|_| "open".to_string())?;
        let mut out = Vec::new();
        r.for_each(|c| {
            out.push((c.mtid, c.flag, c.mapq));
            true
        })?;
        Ok(out)
    }

    #[test]
    fn bam_records_across_blocks_and_batches() {
        // ~1.2 MB inflated: many 64 KiB blocks, so several batches, records straddling both.
        let raw = bam(5000);
        let z = bgzf::compress(&raw).unwrap();
        let want: Vec<_> = (0..5000usize)
            .map(|i| (-1, (i % 4096) as u16, (i % 61) as u8))
            .collect();
        for threads in [0, 1, 3, 8] {
            assert_eq!(collect(&z, threads).unwrap(), want, "threads={threads}");
        }
        // Stopping early works in every mode.
        for threads in [0, 4] {
            let input: Box<dyn BufRead + Send> = Box::new(io::Cursor::new(z.clone()));
            let mut r = StatReader::from_input(input, threads, true).unwrap();
            let mut n = 0;
            r.for_each(|_| {
                n += 1;
                n < 10
            })
            .unwrap();
            assert_eq!(n, 10);
        }
    }

    #[test]
    fn bam_truncated_record_is_an_error() {
        let raw = bam(5000);
        for cut in [1, 5, 31, 100, 70_000] {
            let z = bgzf::compress(&raw[..raw.len() - cut]).unwrap();
            for threads in [0, 4] {
                // The stream is intact BGZF but ends inside a record.
                assert!(collect(&z, threads).is_err(), "cut={cut} threads={threads}");
            }
        }
    }

    /// A filter keeping everything takes the filtering paths (BAM records in `bam_read1` form,
    /// `SamFast`/noodles lines, CRAM's required-fields record) and must see the same core fields
    /// as the fast paths; one keeping a subset sees just those records.
    #[test]
    fn filtered_paths_match_fast_paths() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/small");
        let files = [
            "flagstat/mix.bam",
            "flagstat/mix.sam",
            "flagstat/mix.sam.gz",
            "flagstat/mix.cram",
            "flagstat/mix_multi.cram",
            "flagstat/mix_noref.cram",
            "head/ok.bam",
        ];
        let read = |path: &str, threads: usize, filter: Option<&str>| {
            let mut r = StatReader::open(path, threads, true, None, filter).unwrap();
            let mut out = Vec::new();
            r.for_each(|c| {
                out.push(*c);
                true
            })
            .unwrap();
            out
        };
        let mut checked = 0;
        for f in files {
            let path = root.join(f);
            if !path.exists() {
                continue;
            }
            let path = path.to_str().unwrap();
            for threads in [0, 3] {
                let want = read(path, threads, None);
                assert_eq!(read(path, threads, Some("flag>=0")), want, "{f}");
                let reverse: Vec<Core> =
                    want.iter().copied().filter(|c| c.flag & 16 != 0).collect();
                assert_eq!(read(path, threads, Some("flag.reverse")), reverse, "{f}");
                checked += want.len();
            }
        }
        assert!(checked > 1000, "only {checked} records compared");
    }

    /// Core-only CRAM decoding (features, tag sets and everything else not needed left unread)
    /// gives the core fields of the `RecordBuf` path, on CRAMs with features (substitutions,
    /// insertions, soft clips, deletions), tags, mates, multiple slices and unmapped reads.
    #[test]
    fn cram_core_only_matches_record_decoding() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/small");
        let files = [
            "flagstat/mix.cram",
            "flagstat/mix_v30.cram",
            "flagstat/mix_multi.cram",
            "flagstat/mix_embed.cram",
            "flagstat/mix_noref.cram",
            "flagstat/hdronly.cram",
            "htslib/range.cram",
            "htslib/auxf#values_java.cram",
            "samtools/test_input_1_a.cram",
            "sort/mixed.cram",
            "view_review/cram_quirks.cram",
            "view_review/count_pair.cram",
        ];
        let mut checked = 0;
        for f in files {
            let path = root.join(f);
            if !path.exists() {
                continue;
            }
            let opts = ReaderOptions {
                minimal: true,
                ..Default::default()
            };
            let open = || AlignmentReader::open(path.to_str().unwrap(), &opts).unwrap();
            let mut a = open();
            let header = a.read_header().unwrap();
            let mut want = Vec::new();
            a.for_each_record(header.parsed(), |r| {
                let id = |v: Option<usize>| v.map_or(-1, |i| i as i32);
                want.push((
                    id(r.reference_sequence_id()),
                    id(r.mate_reference_sequence_id()),
                    u16::from(r.flags()),
                    r.mapping_quality().map_or(255, u8::from),
                ));
                Ok(true)
            })
            .unwrap();
            let mut b = open();
            let header = b.read_header().unwrap();
            let mut got = Vec::new();
            let all = b
                .for_each_cram_core(header.parsed(), |t, m, fl, q| {
                    got.push((t, m, fl, q));
                    Ok(true)
                })
                .unwrap();
            assert_eq!(all, Some(true), "{f}");
            assert_eq!(got, want, "{f}");
            checked += want.len();
        }
        assert!(checked > 500, "only {checked} records compared");
    }
}
