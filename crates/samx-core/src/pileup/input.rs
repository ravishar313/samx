//! Alignment input for pileup tools: records as [`Bam`]s, pulled one at a time from several
//! files at once.
//!
//! Each input is read and decoded on its own thread (BGZF inflate, CRAM decode, SAM parsing,
//! `bam_read1`'s checks and CIGAR parsing all happen there) and handed over in batches; spent
//! records go back to that thread for reuse. An input opened with an index serves region
//! queries (`sam_itr_queryi`) one after another, as `bedcov` asks for one BED line at a time.

use std::io::{self, BufRead, BufReader, Read};
use std::path::PathBuf;
use std::sync::mpsc::{Receiver, Sender, SyncSender, channel, sync_channel};

use noodles::bam as nbam;
use noodles::csi::BinningIndex;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::Flags;

use super::bam::Bam;
use crate::filter::RecordFilter;
use crate::header::Header;
use crate::index::bgzf::{Reader as BgzfReader, read_full};
use crate::io::{AlignmentReader, Format, ReaderOptions, SamRecord};
use crate::rawbam::{self, RawBamReader};
use crate::region::{IndexedReader, Region};
use crate::sort::record::{RawRecord, from_bam_block, from_fast_block};

const BATCH: usize = 512;
const BATCH_BYTES: usize = 4 << 20;

/// Options shared by the inputs of one run.
#[derive(Clone, Debug, Default)]
pub struct InputOpts {
    /// Reference for CRAM decoding.
    pub reference: Option<PathBuf>,
    /// Extra decode threads per input (BGZF inflate, CRAM containers); 0 = none.
    pub threads: usize,
    /// Generate `MD`/`NM` when decoding CRAM (htslib's default; `mpileup` turns it off).
    pub decode_md: bool,
    /// [`ReaderOptions::shared_reference`] (`mpileup`'s inputs after the first).
    pub shared_reference: bool,
    /// `--input-fmt-option filter=EXPR` ([`input_filter`]): htslib's `fp->filter`, which
    /// `sam_read1` and `sam_itr_next` apply to every record they read, so rejected records never
    /// reach the command. Each input evaluates it against its own header (or, for
    /// [`Input::stream_all_as`], the header `sam_read1` is given).
    pub filter: Option<String>,
}

/// The expression of the last `filter=` in `--input-fmt-option` options (as `hts_opt_apply`
/// keeps the last one), for [`InputOpts::filter`].
pub fn input_filter<'a>(opts: impl IntoIterator<Item = (&'a str, &'a str)>) -> Option<String> {
    opts.into_iter()
        .filter(|(n, _)| n.eq_ignore_ascii_case("filter"))
        .last()
        .map(|(_, v)| v.to_string())
}

/// Why an input could not be opened.
#[derive(Debug)]
pub enum OpenError {
    /// `sam_open` failed (message: the OS error text).
    Open(String),
    /// `sam_hdr_read` failed.
    Header,
    /// No usable index.
    Index,
}

/// What the region iterator was set to (htslib `hts_itr_t` `tid`, `beg`, `end`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Itr {
    pub tid: i32,
    pub beg: i64,
    pub end: i64,
}

enum Cmd {
    /// Records overlapping `[beg, end)` on `tid` (`region` names it for CRAM / SAM.gz).
    Query {
        tid: i32,
        beg: i64,
        end: i64,
        region: Region,
    },
    /// Every record of the file.
    All,
    /// Every record of a SAM file, its reference names looked up in this header instead of its
    /// own (`sam_read1(fp, h, b)` with another file's header).
    AllAs(Box<Header>),
    /// `sam_read1` from where htslib's file position stands to the end of the file (an
    /// indexed BAM or BGZF SAM whose `sam_itr_queryi` gave no iterator).
    Rest,
    /// Lazily inspect which references have no indexed data (only used by `consensus` whole-file
    /// parallel mode, so region queries and non-coordinator workers pay zero index-scan cost).
    EmptyRefs(SyncSender<Option<Vec<bool>>>),
}

// `Ready` is sent once per input; boxing it would only add an allocation.
#[allow(clippy::large_enum_variant)]
enum Msg {
    Ready(Result<Ready, OpenError>),
    /// Records, with the log lines htslib writes as each is read ([`Logs`]).
    Recs(Vec<Bam>, Logs),
    End(Vec<u8>),
    Err(io::Error, Vec<u8>),
}

/// htslib's log lines from the reader thread (`samx_log::capture`), each with the index of the
/// record in its batch that they come before: the consumer prints them when it reaches that
/// record, where htslib, parsing on the consumer's thread, writes them.
type Logs = Vec<(usize, Vec<u8>)>;

/// Write log lines taken on the reader thread.
fn put_logs(lines: &[u8]) {
    use std::io::Write as _;
    if !lines.is_empty() {
        let _ = io::stderr().lock().write_all(lines);
    }
}

struct Ready {
    header: Header,
    format: Format,
    /// BAM / SAM.gz index: whether htslib's index has data for each reference (`bidx[tid]`).
    index_refs: Option<Vec<bool>>,
}

/// One open input.
pub struct Input {
    pub header: Header,
    pub format: Format,
    index_refs: Option<Vec<bool>>,
    cmd: Sender<Cmd>,
    rx: Receiver<Msg>,
    recycle: SyncSender<Vec<Bam>>,
    batch: Vec<Bam>,
    at: usize,
    /// The batch's log lines ([`Logs`]) and the next one to print.
    logs: Logs,
    log_at: usize,
    /// Log lines kept instead of written (`hold_logs`), for a caller that reads ahead.
    held: Option<Vec<u8>>,
    /// The current stream has ended (until the next query).
    done: bool,
    /// A sequential input with a filter ([`InputOpts::filter`]).
    seq_filtered: bool,
}

/// The sending side on the reader thread.
struct Out {
    tx: SyncSender<Msg>,
    recycle: Receiver<Vec<Bam>>,
    batch: Vec<Bam>,
    n: usize,
    bytes: usize,
    /// Log lines for this batch's records.
    logs: Logs,
    /// The input filter for the current stream ([`InputOpts::filter`]).
    filter: Option<RecordFilter>,
}

impl Out {
    fn slot(&mut self) -> &mut Bam {
        if self.n == self.batch.len() {
            self.batch.push(Bam::default());
        }
        &mut self.batch[self.n]
    }

    /// Keep the record just filled; `false` once the reading side has gone away.
    fn commit(&mut self) -> bool {
        if noodles::sam::samx_log::pending() {
            self.logs.push((self.n, noodles::sam::samx_log::take()));
        }
        self.bytes += self.batch[self.n].data.len();
        self.n += 1;
        (self.n < BATCH && self.bytes < BATCH_BYTES) || self.flush()
    }

    /// [`Self::commit`] for a record that passes the input filter; one it rejects is dropped
    /// (its log lines go with the next record kept). A filter that fails to evaluate fails the
    /// read, as `sam_read1` returns -2 (the filter has logged why).
    fn commit_filtered(&mut self) -> io::Result<bool> {
        if let Some(f) = &self.filter
            && !f.keep_raw(&self.batch[self.n].data)?
        {
            return Ok(true);
        }
        Ok(self.commit())
    }

    fn flush(&mut self) -> bool {
        if self.n == 0 {
            return true;
        }
        let mut full = self
            .recycle
            .try_recv()
            .unwrap_or_else(|_| Vec::with_capacity(BATCH));
        std::mem::swap(&mut full, &mut self.batch);
        full.truncate(self.n);
        self.n = 0;
        self.bytes = 0;
        let logs = std::mem::take(&mut self.logs);
        self.tx.send(Msg::Recs(full, logs)).is_ok()
    }

    /// End of one stream: what is left, then `End` or the error.
    fn finish(&mut self, r: io::Result<()>) -> bool {
        if !self.flush() {
            return false;
        }
        let logs = noodles::sam::samx_log::take();
        match r {
            Ok(()) => self.tx.send(Msg::End(logs)).is_ok(),
            Err(e) => {
                let _ = self.tx.send(Msg::Err(e, logs));
                false
            }
        }
    }
}

type Stream = Box<dyn Read + Send>;

fn open_stream(path: &str) -> io::Result<(Stream, Option<crate::hts_log::OpenedEof>)> {
    if path == "-" {
        let eof = crate::hts_log::check_eof_path(path).map(crate::hts_log::OpenedEof::Local);
        return Ok((Box::new(io::stdin()), eof));
    }
    if crate::remote::is_url(path) {
        let s = crate::io::open_stream(path)?;
        let eof = s.remote_eof().map(crate::hts_log::OpenedEof::Remote);
        return Ok((Box::new(s), eof));
    }
    let mut f = crate::io::open_file(path)?;
    if f.metadata().is_ok_and(|m| m.is_dir()) {
        return Err(crate::hts_log::os_error(21));
    }
    let eof = crate::hts_log::check_eof(&mut f).map(crate::hts_log::OpenedEof::Local);
    Ok((Box::new(f), eof))
}

fn errno_text(e: &io::Error) -> String {
    crate::sort::errno_text(e)
}

/// The input's format from its first bytes (and those bytes, to read again).
fn detect(stream: &mut Stream) -> io::Result<(Format, Vec<u8>)> {
    let mut head = vec![0u8; 0x10000 + 32];
    let n = read_full(stream, &mut head)?;
    head.truncate(n);
    if n == 0 {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "empty input"));
    }
    let fmt = if head.starts_with(b"CRAM") {
        Format::Cram
    } else if head.starts_with(&[0x1f, 0x8b]) {
        let mut probe = [0u8; 4];
        let mut r = BgzfReader::new(&head[..]);
        if matches!(r.peek_into(&mut probe), Ok(4)) && &probe == b"BAM\x01" {
            Format::Bam
        } else {
            Format::SamGz
        }
    } else {
        Format::Sam
    };
    Ok((fmt, head))
}

fn header_from_raw(text: Vec<u8>, refs: &[rawbam::RefSeq]) -> io::Result<Header> {
    use noodles::sam::header::record::value::{Map, map::ReferenceSequence};
    let seqs = refs
        .iter()
        .map(|r| {
            let len = std::num::NonZero::new(r.len.max(1) as usize)
                .unwrap_or(std::num::NonZero::<usize>::MIN);
            (r.name.clone().into(), Map::<ReferenceSequence>::new(len))
        })
        .collect();
    Header::from_text_and_refs(text, seqs)
}

/// htslib's SAM parser repairs (as `samx view` and `sort` do).
fn normalize_sam_record(rec: &RecordBuf) -> Option<RecordBuf> {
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

/// A decoded record as BAM bytes, checked like `bam_read1` (`n_targets` for the reference
/// range check of `sam_read1`; `i32::MAX` skips it).
struct Encoder {
    w: nbam::io::Writer<Vec<u8>>,
}

impl Encoder {
    fn new() -> Self {
        Encoder {
            w: nbam::io::Writer::from(Vec::new()),
        }
    }

    fn encode(
        &mut self,
        h: &noodles::sam::Header,
        rb: &RecordBuf,
        sam: bool,
        n_targets: i32,
        out: &mut Bam,
    ) -> io::Result<()> {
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
        // Positions past the BAM layout's 32 bits (htslib keeps 64-bit positions in memory):
        // encode with placeholders, then set the real values.
        let pos0 = |p: Option<noodles::core::Position>| p.map_or(-1, |p| p.get() as i64 - 1);
        let (pos, mpos) = (pos0(rb.alignment_start()), pos0(rb.mate_alignment_start()));
        let wide = pos > i64::from(i32::MAX) || mpos > i64::from(i32::MAX);
        let placeholder;
        let rb = if wide {
            let mut r = rb.clone();
            let one = noodles::core::Position::MIN;
            if pos >= 0 {
                *r.alignment_start_mut() = Some(one);
            }
            if mpos >= 0 {
                *r.mate_alignment_start_mut() = Some(one);
            }
            placeholder = r;
            &placeholder
        } else {
            rb
        };
        self.w.get_mut().clear();
        self.w.write_alignment_record(h, rb)?;
        let mut data = std::mem::take(&mut out.data);
        data.clear();
        data.extend_from_slice(&self.w.get_ref()[4..]);
        load_checked(out, data, n_targets)?;
        if wide {
            out.set_wide(pos, mpos, i64::from(rb.template_length()));
        }
        Ok(())
    }
}

fn load_checked(out: &mut Bam, mut data: Vec<u8>, n_targets: i32) -> io::Result<()> {
    from_bam_block(&mut data, n_targets)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.0))?;
    out.load(data)
}

/// What the reader thread holds between commands.
enum Src {
    /// Not yet streamed: a sequential reader.
    Seq(SeqSrc),
    /// An indexed BAM.
    BamIdx {
        reader: RawBamReader<BufReader<crate::io::ByteStream>>,
        index: Box<crate::region::BamIndex>,
        /// Virtual offset of the first record.
        first: u64,
        /// Where htslib's file position would be: just past the last record its iterators
        /// read (the cache serves records without moving `reader`).
        pos: u64,
        cache: RecCache,
    },
    /// An indexed CRAM or BGZF SAM (with its htslib file position).
    Idx(Box<IndexedReader>, Option<Box<SamGzPos>>),
}

/// [`SamGzPos::next`] at the end of the file.
const AT_EOF: u64 = u64::MAX;

/// Where htslib's file position stands in an indexed BGZF SAM, for `sam_read1` after a query
/// that gave no iterator: just past the last line an iterator read. Worked out only when asked
/// (`bedcov` with a negative BED end), by replaying the last query that read anything.
struct SamGzPos {
    path: String,
    index: Box<dyn BinningIndex>,
    /// Virtual offset of the next line `sam_read1` reads; `None` before any iterator read,
    /// when that is the first record (`sam_hdr_read` keeps its line).
    next: Option<u64>,
    /// The last query with chunks to read (`tid`, `beg`, `end`), not yet replayed.
    pending: Option<(usize, i64, i64)>,
}

impl SamGzPos {
    fn reader(&self) -> io::Result<BgzfReader<BufReader<crate::io::ByteStream>>> {
        Ok(BgzfReader::new(BufReader::new(crate::io::open_stream(
            &self.path,
        )?)))
    }

    /// Note a query (`hts_itr_query`): one whose index chunks are not empty reads lines.
    fn query(&mut self, tid: i32, beg: i64, end: i64) {
        let Ok(t) = usize::try_from(tid) else {
            return;
        };
        if end <= beg.max(0) {
            return;
        }
        let chunks = rawbam::query_chunks(self.index.as_ref(), t, beg.max(0) as u64, end as u64);
        if chunks.is_ok_and(|c| !c.is_empty()) {
            self.pending = Some((t, beg, end));
        }
    }

    /// The file position after `hts_itr_next` ran the query to its end: past the first record
    /// off the reference or at or after `end` (read, then dropped), else past the last line of
    /// the last chunk.
    fn replay(&self, header: &Header, tid: usize, beg: i64, end: i64) -> io::Result<u64> {
        let chunks = rawbam::query_chunks(self.index.as_ref(), tid, beg.max(0) as u64, end as u64)?;
        let refs = header.parsed().reference_sequences();
        let mut r = self.reader()?;
        let mut line = Vec::new();
        'chunks: for (start, stop) in chunks {
            r.seek_virtual(start)?;
            while r.tell() < stop {
                if !r.getline(&mut line)? {
                    break 'chunks;
                }
                let mut f = line.split(|&c| c == b'\t').skip(2);
                let t = f.next().and_then(|n| refs.get_index_of(n));
                let p = f
                    .next()
                    .and_then(|v| std::str::from_utf8(v).ok()?.parse::<i64>().ok());
                match (t, p) {
                    (Some(t), Some(p)) if t == tid && p - 1 < end => {}
                    _ => break 'chunks,
                }
            }
        }
        Ok(r.tell())
    }

    /// `sam_read1` to the end of the file from htslib's position.
    fn rest(&mut self, header: &Header, out: &mut Out) -> io::Result<()> {
        if let Some((tid, beg, end)) = self.pending.take() {
            self.next = Some(self.replay(header, tid, beg, end)?);
        }
        let mut r = self.reader()?;
        match self.next {
            Some(AT_EOF) => return Ok(()),
            Some(v) => r.seek_virtual(v)?,
            None => {
                // The first record: past the header lines.
                let mut line = Vec::new();
                loop {
                    let at = r.tell();
                    if !r.getline(&mut line)? || line.first() != Some(&b'@') {
                        r.seek_virtual(at)?;
                        break;
                    }
                }
            }
        }
        if r.peek()?.is_none() {
            self.next = Some(r.tell());
            return Ok(());
        }
        // The header text first, so the reader takes the rest as SAM whatever its first bytes.
        let mut text = header.text().to_vec();
        if text.last().is_some_and(|&c| c != b'\n') {
            text.push(b'\n');
        }
        let input: Box<dyn BufRead> = Box::new(BufReader::with_capacity(
            1 << 16,
            io::Cursor::new(text).chain(r),
        ));
        let mut reader = AlignmentReader::from_reader(input, &ReaderOptions::default())?;
        reader.read_header()?;
        self.next = None;
        stream_seq(SeqSrc::Other(Box::new(reader), true), header, out)?;
        // At the end of the file now: nothing more for another `sam_read1`.
        self.next = Some(AT_EOF);
        Ok(())
    }
}

// One per input, never moved in a loop.
#[allow(clippy::large_enum_variant)]
enum SeqSrc {
    Bam(RawBamReader<io::Chain<io::Cursor<Vec<u8>>, Stream>>),
    Other(Box<AlignmentReader>, bool),
}

fn open_seq(path: &str, opts: &InputOpts) -> Result<(SeqSrc, Header, Format), OpenError> {
    // `hts_open` drops an `##idx##` part.
    let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
    let (mut stream, eof) = open_stream(path).map_err(|e| {
        crate::hts_log::open_failed_io(path, &e);
        OpenError::Open(errno_text(&e))
    })?;
    let (fmt, head) = detect(&mut stream).map_err(|_| OpenError::Header)?;
    let chained = io::Cursor::new(head).chain(stream);
    if fmt == Format::Bam {
        // `bam_hdr_read`'s `bgzf_check_EOF`.
        crate::hts_log::set_opened_eof_state(eof);
        let mut r = RawBamReader::new(chained, opts.threads);
        let (text, refs) = r.read_header().map_err(|_| OpenError::Header)?;
        let header = header_from_raw(text, &refs).map_err(|_| OpenError::Header)?;
        return Ok((SeqSrc::Bam(r), header, fmt));
    }
    let ropts = ReaderOptions {
        reference: opts.reference.clone(),
        fai_list: None,
        threads: opts.threads,
        minimal: false,
        shared_reference: opts.shared_reference,
    };
    let buffered: Box<dyn BufRead> = Box::new(BufReader::with_capacity(1 << 16, chained));
    crate::hts_log::set_opened_eof_state(eof);
    let mut reader = AlignmentReader::from_reader(buffered, &ropts)
        .map_err(|e| OpenError::Open(e.to_string()))?;
    reader.set_decode_md(opts.decode_md);
    let sam = matches!(fmt, Format::Sam | Format::SamGz);
    let mut header = reader.read_header().map_err(|_| OpenError::Header)?;
    if sam && header.text().windows(2).any(|w| w == b"\r\n") {
        header
            .map_lines(|l| l.strip_suffix(b"\r").map(<[u8]>::to_vec))
            .map_err(|_| OpenError::Header)?;
    }
    Ok((SeqSrc::Other(Box::new(reader), sam), header, fmt))
}

/// For each of `n` references, whether a BAM/CSI index covers it. htslib allocates a bin table
/// for every reference the index lists, so an iterator on a listed reference keeps its bounds
/// even without data; only references past the index's count give the empty `0:0-0` iterator.
fn index_refs(index: &dyn BinningIndex, n: usize) -> Vec<bool> {
    let n_idx = index.reference_sequences().count();
    (0..n).map(|tid| tid < n_idx).collect()
}

/// An opened indexed input: the source, its header and format, and which references the index
/// covers.
type Opened = (Src, Header, Format, Option<Vec<bool>>);

/// When the data file `path` is newer than its index, htslib's `hts_idx_load3` warns (not for
/// CRAM, whose index `cram_index_load` loads).
fn warn_old_index(path: &str, index: Option<&str>, fmt: Format) {
    fn mtime(p: &std::path::Path) -> Option<i64> {
        let t = std::fs::metadata(p).ok()?.modified().ok()?;
        Some(match t.duration_since(std::time::UNIX_EPOCH) {
            Ok(d) => d.as_secs() as i64,
            Err(e) => -(e.duration().as_secs_f64().ceil() as i64),
        })
    }
    if fmt == Format::Cram {
        return;
    }
    let idx = index
        .map(PathBuf::from)
        .or_else(|| crate::region::find_index(path, ".bai"));
    if let Some(idx) = idx
        && let (Some(data), Some(i)) = (mtime(std::path::Path::new(path)), mtime(&idx))
        && i < data
    {
        eprintln!(
            "[W::hts_idx_load3] The index file is older than the data file: {}",
            idx.display()
        );
    }
}

/// The line htslib logs when the index of `path` (`index` if named) cannot be loaded:
/// `idx_find_and_load` when there is none, `hts_idx_load3` when it does not read (`strerror` of
/// the open error, `EINVAL` for an unknown magic number, else the `ENOENT` left over from the
/// search), `cram_index_load` for CRAM (nothing for an unreadable `.crai`).
fn index_error(path: &str, index: Option<&str>, fmt: Format) -> Option<String> {
    let ext = if fmt == Format::Cram { ".crai" } else { ".bai" };
    let found = index
        .map(PathBuf::from)
        .or_else(|| crate::region::find_index(path, ext));
    let Some(idx) = found else {
        let func = if fmt == Format::Cram {
            "cram_index_load"
        } else {
            "idx_find_and_load"
        };
        return Some(format!(
            "[E::{func}] Could not retrieve index file for '{path}'"
        ));
    };
    if fmt == Format::Cram {
        return crate::io::open_file(&idx).is_err().then(|| {
            format!(
                "[E::cram_index_load] Could not open index file '{}'",
                idx.display()
            )
        });
    }
    let mut magic = [0u8; 4];
    let read = crate::io::open_file(&idx).and_then(|mut f| {
        let n = read_full(&mut f, &mut magic)?;
        if n >= 2 && magic[..2] == [0x1f, 0x8b] {
            let f = crate::io::open_file(&idx)?;
            return read_full(&mut flate2::read::MultiGzDecoder::new(f), &mut magic);
        }
        Ok(n)
    });
    let why = match read {
        Err(e) => errno_text(&e),
        Ok(4) if !matches!(&magic, b"CSI\x01" | b"BAI\x01" | b"TBI\x01") => {
            "Invalid argument".to_string()
        }
        Ok(_) => "No such file or directory".to_string(),
    };
    Some(format!(
        "[E::hts_idx_load3] Could not load local index file '{}' : {why}",
        idx.display()
    ))
}

fn open_idx(
    path: &str,
    index: Option<&str>,
    opts: &InputOpts,
    log: bool,
) -> Result<Opened, OpenError> {
    let (path, index) = match path.split_once("##idx##") {
        Some((p, i)) => (p.to_string(), Some(i.to_string())),
        None => (path.to_string(), index.map(str::to_string)),
    };
    let (mut stream, _) = open_stream(&path).map_err(|e| {
        crate::hts_log::open_failed_io(&path, &e);
        OpenError::Open(errno_text(&e))
    })?;
    let (fmt, _) = detect(&mut stream).map_err(|_| OpenError::Header)?;
    drop(stream);
    if log {
        warn_old_index(&path, index.as_deref(), fmt);
    }
    let no_index = || {
        if log && let Some(line) = index_error(&path, index.as_deref(), fmt) {
            eprintln!("{line}");
        }
        OpenError::Index
    };
    if path == "-" {
        return Err(no_index());
    }
    if fmt == Format::Bam {
        let idx = Box::new(
            crate::region::load_bam_index(&path, index.as_deref()).map_err(|_| no_index())?,
        );
        let mut stream =
            crate::io::open_stream(&path).map_err(|e| OpenError::Open(errno_text(&e)))?;
        // `bam_hdr_read`'s `bgzf_check_EOF`.
        match &mut stream {
            crate::io::ByteStream::Local(f) => {
                crate::hts_log::set_opened_eof(crate::hts_log::check_eof(f));
            }
            #[cfg(feature = "remote")]
            crate::io::ByteStream::Remote(r) => {
                crate::hts_log::set_opened_eof_remote(r.remote_eof());
            }
        }
        let mut reader = RawBamReader::new(BufReader::new(stream), opts.threads);
        let (text, refs) = reader.read_header().map_err(|_| OpenError::Header)?;
        let header = header_from_raw(text, &refs).map_err(|_| OpenError::Header)?;
        let n_refs = refs.len();
        let has = index_refs(&**idx, n_refs);
        let first = reader.tell();
        return Ok((
            Src::BamIdx {
                reader,
                index: idx,
                first,
                pos: first,
                cache: RecCache::default(),
            },
            header,
            fmt,
            Some(has),
        ));
    }
    if fmt == Format::Sam {
        return Err(no_index());
    }
    let ropts = ReaderOptions {
        reference: opts.reference.clone(),
        fai_list: None,
        threads: opts.threads,
        minimal: false,
        shared_reference: opts.shared_reference,
    };
    let mut r = IndexedReader::open(&path, index.as_deref(), &ropts).map_err(|_| no_index())?;
    r.set_decode_md(opts.decode_md);
    let header = r.read_header().map_err(|_| OpenError::Header)?;
    let n_refs = header.parsed().reference_sequences().len();
    let (refs, pos) = if fmt == Format::SamGz {
        // BGZF SAM uses a BAI/CSI index like BAM.
        let ip = match &index {
            Some(i) => Some(PathBuf::from(i)),
            None => crate::region::find_index(&path, ".bai"),
        };
        match ip.and_then(|p| crate::region::read_binning_index(&p).ok()) {
            Some(i) => (
                Some(index_refs(i.as_ref(), n_refs)),
                Some(Box::new(SamGzPos {
                    path: path.clone(),
                    index: i,
                    next: None,
                    pending: None,
                })),
            ),
            None => (None, None),
        }
    } else {
        (None, None)
    };
    Ok((Src::Idx(Box::new(r), pos), header, fmt, refs))
}

/// Stream every record of a sequential source.
fn stream_seq(src: SeqSrc, header: &Header, out: &mut Out) -> io::Result<()> {
    let n_targets = header.parsed().reference_sequences().len() as i32;
    match src {
        SeqSrc::Bam(mut r) => loop {
            let slot = out.slot();
            let mut data = std::mem::take(&mut slot.data);
            if !r.read_record(&mut data)? {
                slot.data = data;
                return Ok(());
            }
            // `sam_read1` checks the reference range against the header it is given, which the
            // caller knows (mpileup passes the first input's): see [`Input::check_range`].
            load_checked(slot, data, i32::MAX)?;
            if !out.commit_filtered()? {
                return Ok(());
            }
        },
        SeqSrc::Other(mut reader, sam) => {
            let parsed = header.parsed().clone();
            let mut stopped = false;
            let raw = reader.for_each_raw_cram(&parsed, |rec| {
                let slot = out.slot();
                let mut data = std::mem::take(&mut slot.data);
                data.clear();
                data.extend_from_slice(rec);
                slot.load(data)?;
                let more = out.commit_filtered()?;
                stopped |= !more;
                Ok(more)
            })?;
            if raw.is_some() {
                return Ok(());
            }
            let mut enc = Encoder::new();
            let mut err = None;
            // SAM lines through `samfast` where it can (byte for byte what the encoder makes of
            // them, and a buffer swap instead of a copy), the rest through noodles.
            let took = sam
                && reader.for_each_sam(&parsed, |item| {
                    let slot = out.slot();
                    match item {
                        SamRecord::Raw(raw) => {
                            from_fast_block(raw);
                            let mut data = std::mem::take(&mut slot.data);
                            std::mem::swap(raw, &mut data);
                            slot.load(data)?;
                        }
                        SamRecord::Buf(rb) => {
                            if let Err(e) = enc.encode(&parsed, rb, true, n_targets, slot) {
                                err = Some(e);
                                return Ok(false);
                            }
                        }
                    }
                    out.commit_filtered()
                })?;
            if !took {
                reader.for_each_record(&parsed, |rb| {
                    if let Err(e) = enc.encode(&parsed, rb, sam, n_targets, out.slot()) {
                        err = Some(e);
                        return Ok(false);
                    }
                    out.commit_filtered()
                })?;
            }
            match err {
                Some(e) => Err(e),
                None => Ok(()),
            }
        }
    }
}

/// One record of a [`RecCache`].
#[derive(Clone, Copy)]
struct Cached {
    /// Virtual offset of the record.
    off: u64,
    /// Its bytes (after `bam_read1`'s fix-ups) in [`RecCache::data`].
    at: usize,
    len: usize,
    tid: i32,
    pos: i64,
    /// `bam_endpos`
    end: i64,
}

/// The records the last region query of an indexed BAM read, in file order and without gaps,
/// up to where the reader stands now (`end`). A query whose chunk starts at one of them (BED
/// windows inside the same linear-index window start at the same record) takes them from here
/// and goes on reading where the last query stopped: no seek back, no inflating the same BGZF
/// blocks again. Records and errors come out exactly as from reading the file.
#[derive(Default)]
struct RecCache {
    recs: Vec<Cached>,
    data: Vec<u8>,
    /// The reader's virtual offset, just past the last record (valid while `recs` is not empty).
    end: u64,
}

impl RecCache {
    /// Beyond this many bytes of records the cache starts over.
    const MAX_BYTES: usize = 8 << 20;

    fn clear(&mut self) {
        self.recs.clear();
        self.data.clear();
    }

    /// The index of the record at virtual offset `off`, if cached.
    fn find(&self, off: u64) -> Option<usize> {
        self.recs.binary_search_by_key(&off, |r| r.off).ok()
    }
}

/// `bam_endpos` of a record as `bam_read1` leaves it.
fn raw_endpos(rec: &[u8]) -> i64 {
    let r: &[u8] = rec;
    let at = 32 + r.l_read_name();
    let cigar = &rec[at..at + 4 * r.n_cigar()];
    rawbam::endpos(i64::from(r.pos()), r.flag(), cigar)
}

/// htslib `hts_itr_next` over BAM chunks: stop at another reference or at a record starting at
/// or past `end`; skip records not overlapping `[beg, end)`. Every record read is checked
/// before those tests, as htslib reads it in full first (`sam_readrec`: `sam_read1` with the
/// file's own header, `n_targets` references, so its reference range check too). `pos`
/// follows htslib's file position: past the last record read (unchanged when nothing is read).
#[allow(clippy::too_many_arguments)]
fn stream_bam_query(
    reader: &mut RawBamReader<BufReader<crate::io::ByteStream>>,
    index: &dyn BinningIndex,
    cache: &mut RecCache,
    pos: &mut u64,
    n_targets: i32,
    tid: i32,
    beg: i64,
    end: i64,
    out: &mut Out,
) -> io::Result<()> {
    if tid < 0 || end <= beg.max(0) {
        return Ok(());
    }
    let chunks = rawbam::query_chunks(index, tid as usize, beg.max(0) as u64, end as u64)?;
    // What to do with one record: `Some(stop)` ends the query, `None` goes on. The input
    // filter comes first: `sam_readrec` reads past the records it rejects before the iterator
    // looks at them.
    let take = |c: &Cached, bytes: &[u8], out: &mut Out| -> io::Result<Option<()>> {
        if let Some(f) = &out.filter
            && !f.keep_raw(bytes)?
        {
            return Ok(None);
        }
        if c.tid != tid || c.pos >= end {
            return Ok(Some(()));
        }
        if c.end > beg {
            let slot = out.slot();
            let mut data = std::mem::take(&mut slot.data);
            data.clear();
            data.extend_from_slice(bytes);
            slot.load(data)?;
            if !out.commit() {
                return Ok(Some(()));
            }
        }
        Ok(None)
    };
    let mut buf = Vec::new();
    for (s, e) in chunks {
        let mut from_file = true;
        if let Some(mut i) = cache.find(s) {
            while let Some(c) = cache.recs.get(i) {
                if c.off >= e {
                    break;
                }
                *pos = cache.recs.get(i + 1).map_or(cache.end, |n| n.off);
                if take(c, &cache.data[c.at..c.at + c.len], out)?.is_some() {
                    return Ok(());
                }
                i += 1;
            }
            // Past the cached records: the reader is just after the last one.
            from_file = i == cache.recs.len() && cache.end < e;
            if !from_file {
                continue;
            }
        } else if cache.recs.is_empty() || cache.end != s {
            cache.clear();
            if reader.tell() != s {
                reader.seek(s)?;
            }
        }
        if from_file {
            loop {
                let off = reader.tell();
                if off >= e {
                    break;
                }
                let got = reader.read_record(&mut buf);
                *pos = reader.tell();
                let r = got.and_then(|more| {
                    if more {
                        from_bam_block(&mut buf, n_targets)
                            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.0))?;
                    }
                    Ok(more)
                });
                let more = match r {
                    Ok(m) => m,
                    Err(err) => {
                        // Read again (and fail again) next time.
                        cache.clear();
                        return Err(err);
                    }
                };
                if !more {
                    cache.clear();
                    return Ok(());
                }
                let r: &[u8] = &buf;
                let c = Cached {
                    off,
                    at: 0,
                    len: buf.len(),
                    tid: r.tid(),
                    pos: i64::from(r.pos()),
                    end: raw_endpos(&buf),
                };
                // Keep the cache one gapless run ending where the reader is.
                if (!cache.recs.is_empty() && cache.end != off)
                    || cache.data.len().saturating_add(buf.len()) > RecCache::MAX_BYTES
                {
                    cache.clear();
                }
                if buf.len() <= RecCache::MAX_BYTES {
                    // Cap growth at MAX_BYTES so Vec doubling never overshoots past 8 MiB.
                    let need = cache.data.len() + buf.len();
                    if need > cache.data.capacity()
                        && cache.data.capacity().saturating_mul(2) > RecCache::MAX_BYTES
                    {
                        cache
                            .data
                            .reserve_exact(RecCache::MAX_BYTES - cache.data.len());
                    }
                    cache.recs.push(Cached {
                        at: cache.data.len(),
                        ..c
                    });
                    cache.data.extend_from_slice(&buf);
                    cache.end = reader.tell();
                }
                if take(&c, &buf, out)?.is_some() {
                    return Ok(());
                }
            }
        }
    }
    Ok(())
}

/// Every record from virtual offset `from` to the end, each `sam_read1` with the file's own
/// header (`n_targets` references): `HTS_IDX_START` (`from` = the first record), or reading on
/// from htslib's file position (bedcov does that where `sam_itr_queryi` gives no iterator).
/// `pos` ends at the end of the file.
fn stream_bam_from(
    reader: &mut RawBamReader<BufReader<crate::io::ByteStream>>,
    from: u64,
    n_targets: i32,
    pos: &mut u64,
    out: &mut Out,
) -> io::Result<()> {
    reader.seek(from)?;
    loop {
        let slot = out.slot();
        let mut data = std::mem::take(&mut slot.data);
        let more = reader.read_record(&mut data);
        *pos = reader.tell();
        if !more? {
            slot.data = data;
            return Ok(());
        }
        load_checked(slot, data, n_targets)?;
        if !out.commit_filtered()? {
            return Ok(());
        }
    }
}

fn stream_idx(
    r: &mut IndexedReader,
    header: &Header,
    region: &Region,
    out: &mut Out,
) -> io::Result<()> {
    let n_targets = header.parsed().reference_sequences().len() as i32;
    // The query evaluates the filter, as `sam_itr_next` does (on BGZF SAM every record the
    // iterator reads, not just those it returns).
    r.set_filter(out.filter.clone());
    let raw = r.query_raw(header, region, |rec| {
        let slot = out.slot();
        let mut data = std::mem::take(&mut slot.data);
        data.clear();
        data.extend_from_slice(rec);
        slot.load(data)?;
        Ok(out.commit())
    })?;
    if raw {
        return Ok(());
    }
    let parsed = header.parsed().clone();
    let mut enc = Encoder::new();
    let mut err = None;
    r.query(header, region, |rb| {
        if let Err(e) = enc.encode(&parsed, rb, true, n_targets, out.slot()) {
            err = Some(e);
            return Ok(false);
        }
        Ok(out.commit())
    })?;
    match err {
        Some(e) => Err(e),
        None => Ok(()),
    }
}

fn reader_thread(
    path: String,
    index: Option<String>,
    indexed: bool,
    log: bool,
    opts: InputOpts,
    cmds: Receiver<Cmd>,
    mut out: Out,
) {
    let opened = if indexed {
        open_idx(&path, index.as_deref(), &opts, log)
    } else {
        open_seq(&path, &opts).map(|(s, h, f)| (Src::Seq(s), h, f, None))
    };
    let (mut src, header) = match opened {
        Ok((src, header, format, index_refs)) => {
            let ready = Ready {
                header: header.clone(),
                format,
                index_refs,
            };
            if out.tx.send(Msg::Ready(Ok(ready))).is_err() {
                return;
            }
            // From here on htslib writes its lines as the consumer reads each record.
            noodles::sam::samx_log::capture();
            (Some(src), header)
        }
        Err(e) => {
            let _ = out.tx.send(Msg::Ready(Err(e)));
            return;
        }
    };
    let n_targets = header.parsed().reference_sequences().len() as i32;
    let filter = opts.filter.as_deref();
    let own_filter = filter.map(|e| RecordFilter::new(e, &header));
    while let Ok(cmd) = cmds.recv() {
        if let Cmd::EmptyRefs(reply) = cmd {
            let res = match &src {
                Some(Src::BamIdx { index, .. }) => Some(index.empty_refs(n_targets as usize)),
                Some(Src::Idx(r, _)) => Some(r.empty_refs(n_targets as usize)),
                _ => None,
            };
            let _ = reply.send(res);
            continue;
        }
        out.filter = match (&cmd, filter) {
            // `sam_read1(fp, h, b)` evaluates it against the header it is given.
            (Cmd::AllAs(h), Some(e)) => Some(RecordFilter::new(e, h)),
            _ => own_filter.clone(),
        };
        let r = match (cmd, &mut src) {
            (Cmd::All, s @ Some(Src::Seq(_))) => match s.take() {
                Some(Src::Seq(seq)) => stream_seq(seq, &header, &mut out),
                _ => Ok(()),
            },
            (Cmd::AllAs(h), s @ Some(Src::Seq(_))) => match s.take() {
                // SAM names its references in `h`; BAM and CRAM records keep their ids.
                Some(Src::Seq(seq @ SeqSrc::Other(_, true))) => stream_seq(seq, &h, &mut out),
                Some(Src::Seq(seq)) => stream_seq(seq, &header, &mut out),
                _ => Ok(()),
            },
            (
                Cmd::Query { tid, beg, end, .. },
                Some(Src::BamIdx {
                    reader,
                    index,
                    cache,
                    pos,
                    ..
                }),
            ) => stream_bam_query(
                reader, &***index, cache, pos, n_targets, tid, beg, end, &mut out,
            ),
            (
                Cmd::All,
                Some(Src::BamIdx {
                    reader,
                    first,
                    cache,
                    pos,
                    ..
                }),
            ) => {
                cache.clear();
                stream_bam_from(reader, *first, n_targets, pos, &mut out)
            }
            (
                Cmd::Rest,
                Some(Src::BamIdx {
                    reader, cache, pos, ..
                }),
            ) => {
                cache.clear();
                let from = *pos;
                stream_bam_from(reader, from, n_targets, pos, &mut out)
            }
            (Cmd::All, Some(Src::Idx(r, pos))) => {
                if let Some(p) = pos {
                    p.pending = None;
                    p.next = Some(AT_EOF);
                }
                stream_idx(r, &header, &Region::All, &mut out)
            }
            (
                Cmd::Query {
                    tid,
                    beg,
                    end,
                    region,
                },
                Some(Src::Idx(r, pos)),
            ) => {
                if let Some(p) = pos {
                    p.query(tid, beg, end);
                }
                stream_idx(r, &header, &region, &mut out)
            }
            (Cmd::Rest, Some(Src::Idx(_, Some(p)))) => p.rest(&header, &mut out),
            _ => Ok(()),
        };
        if !out.finish(r) {
            return;
        }
    }
}

/// htslib's `file:` scheme: `file://localhost/path` and `file:///path` name `/path`.
fn strip_file_url(path: &str) -> &str {
    if let Some(r) = path.strip_prefix("file://localhost/") {
        &path[path.len() - r.len() - 1..]
    } else if path.starts_with("file:///") {
        &path[7..]
    } else {
        path
    }
}

impl Input {
    /// `sam_read1_bam`'s reference range check against a header with `n_targets` references
    /// (errors as htslib's `-3`). Only sequential BAM reading does this check.
    pub fn check_range(&self, b: &Bam, n_targets: i32) -> io::Result<()> {
        if self.format == Format::Bam
            && (b.tid() >= n_targets || b.tid() < -1 || b.mtid() >= n_targets || b.mtid() < -1)
        {
            return Err(crate::hts_log::os_error(34));
        }
        Ok(())
    }

    /// Open `path` (`-` is stdin) and read its header. With `indexed`, its index is loaded too
    /// (`index` names the index file, for `-X`) and records come from [`Input::query`];
    /// otherwise from [`Input::stream_all`].
    pub fn open(
        path: &str,
        index: Option<&str>,
        indexed: bool,
        opts: &InputOpts,
    ) -> Result<Input, OpenError> {
        Self::open_with(path, index, indexed, opts, false)
    }

    /// [`Input::open`], also printing what htslib logs while loading the index (a missing or
    /// unreadable index, one older than the data file), as `mpileup` and `bedcov` show it.
    pub fn open_logged(
        path: &str,
        index: Option<&str>,
        indexed: bool,
        opts: &InputOpts,
    ) -> Result<Input, OpenError> {
        Self::open_with(path, index, indexed, opts, true)
    }

    fn open_with(
        path: &str,
        index: Option<&str>,
        indexed: bool,
        opts: &InputOpts,
        log: bool,
    ) -> Result<Input, OpenError> {
        let (tx, rx) = sync_channel::<Msg>(2);
        let (rtx, rrx) = sync_channel::<Vec<Bam>>(4);
        let (ctx, crx) = channel::<Cmd>();
        let out = Out {
            tx,
            recycle: rrx,
            batch: Vec::new(),
            n: 0,
            bytes: 0,
            logs: Vec::new(),
            filter: None,
        };
        let seq_filtered = !indexed && opts.filter.is_some();
        let (p, i, o) = (
            strip_file_url(path).to_string(),
            index.map(|x| strip_file_url(x).to_string()),
            opts.clone(),
        );
        std::thread::Builder::new()
            .name("samx-input".into())
            .spawn(move || reader_thread(p, i, indexed, log, o, crx, out))
            .map_err(|e| OpenError::Open(e.to_string()))?;
        match rx.recv() {
            Ok(Msg::Ready(Ok(r))) => Ok(Input {
                header: r.header,
                format: r.format,
                index_refs: r.index_refs,
                cmd: ctx,
                rx,
                recycle: rtx,
                batch: Vec::new(),
                at: 0,
                logs: Vec::new(),
                log_at: 0,
                held: None,
                done: true,
                seq_filtered,
            }),
            Ok(Msg::Ready(Err(e))) => Err(e),
            _ => Err(OpenError::Open("reader thread failed".into())),
        }
    }

    /// Lazily inspect, for an indexed input, whether each reference has no data in the loaded index.
    pub fn empty_refs(&mut self) -> Option<Vec<bool>> {
        self.drain();
        let (tx, rx) = sync_channel(1);
        self.cmd.send(Cmd::EmptyRefs(tx)).ok()?;
        rx.recv().ok().flatten()
    }

    /// Start streaming every record (sequential inputs).
    pub fn stream_all(&mut self) {
        self.drain();
        self.done = self.cmd.send(Cmd::All).is_err();
    }

    /// [`Self::stream_all`] read as `sam_read1(fp, h, b)` with another file's header `h`: SAM
    /// records resolve their reference names in `h` (unknown ones become unmapped, as htslib
    /// warns; any name is an error when `h` has none). BAM and CRAM records keep their ids.
    pub fn stream_all_as(&mut self, h: &Header) {
        self.drain();
        // With a filter, BAM and CRAM too: it is evaluated against `h`.
        let cmd = if matches!(self.format, Format::Sam | Format::SamGz) || self.seq_filtered {
            Cmd::AllAs(Box::new(h.clone()))
        } else {
            Cmd::All
        };
        self.done = self.cmd.send(cmd).is_err();
    }

    /// `sam_itr_queryi(idx, tid, beg, end)` and start streaming its records.
    pub fn query(&mut self, tid: i32, beg: i64, end: i64) {
        self.drain();
        // `hts_itr_query` on a reference the index covers clamps `beg` to 0 and then gives no
        // iterator when `end < beg`; the caller's `sam_itr_next` falls back to `sam_read1`,
        // which goes on reading the file from where the last query left it.
        // CRAM's iterator then reads nothing. So does any query with `end <= beg` after the
        // clamp (`reg2bins` finds no bins).
        let covered = usize::try_from(tid)
            .ok()
            .and_then(|t| self.index_refs.as_ref()?.get(t).copied())
            .unwrap_or(false);
        if end < beg.max(0) && covered && matches!(self.format, Format::Bam | Format::SamGz) {
            self.done = self.cmd.send(Cmd::Rest).is_err();
            return;
        }
        if tid >= 0 && end <= beg.max(0) {
            return;
        }
        let region = match usize::try_from(tid)
            .ok()
            .and_then(|t| self.header.parsed().reference_sequences().get_index(t))
        {
            Some((name, _)) => Region::Ref {
                name: name.to_vec(),
                start: (beg.max(0) + 1) as u64,
                end: (end < i64::MAX).then_some(end.max(0) as u64),
            },
            None => Region::Unmapped,
        };
        self.done = self
            .cmd
            .send(Cmd::Query {
                tid,
                beg,
                end,
                region,
            })
            .is_err();
    }

    /// `sam_itr_querys` for a parsed region (`.`, `*` or a reference interval): starts
    /// streaming and returns the iterator bounds htslib would report, or `None` where htslib
    /// fails to make an iterator.
    pub fn query_region(&mut self, region: &Region) -> Option<Itr> {
        let cram = self.format == Format::Cram;
        let itr = match region {
            Region::All => {
                if cram {
                    Itr {
                        tid: -3,
                        beg: 0,
                        end: 0,
                    }
                } else {
                    Itr {
                        tid: 0,
                        beg: 0,
                        end: 0,
                    }
                }
            }
            Region::Unmapped => {
                if cram {
                    Itr {
                        tid: -2,
                        beg: 0,
                        end: 0,
                    }
                } else {
                    Itr {
                        tid: 0,
                        beg: 0,
                        end: 0,
                    }
                }
            }
            Region::Ref { name, start, end } => {
                let tid = self
                    .header
                    .parsed()
                    .reference_sequences()
                    .get_index_of(name.as_slice())? as i32;
                let beg = *start as i64 - 1;
                let end = end.map_or(i64::MAX, |e| e as i64);
                if cram {
                    Itr { tid, beg, end }
                } else {
                    let has = self
                        .index_refs
                        .as_ref()
                        .is_some_and(|v| v.get(tid as usize).copied().unwrap_or(false));
                    if !has {
                        Itr {
                            tid: 0,
                            beg: 0,
                            end: 0,
                        }
                    } else {
                        let beg = beg.max(0);
                        if end < beg {
                            return None;
                        }
                        Itr { tid, beg, end }
                    }
                }
            }
        };
        self.drain();
        let cmd = match region {
            Region::All => Cmd::All,
            Region::Unmapped => Cmd::Query {
                tid: -2,
                beg: 0,
                end: 0,
                region: Region::Unmapped,
            },
            Region::Ref { .. } => Cmd::Query {
                tid: itr.tid,
                beg: itr.beg,
                end: itr.end,
                region: region.clone(),
            },
        };
        self.done = self.cmd.send(cmd).is_err();
        Some(itr)
    }

    /// Skip whatever is left of the current stream.
    fn drain(&mut self) {
        let mut b = Bam::default();
        while !self.done {
            if self.next(&mut b).is_err() {
                break;
            }
        }
        self.done = true;
    }

    /// Keep the reader's log lines (from now on, until [`Self::take_logs`]) instead of writing
    /// them as `next` reaches their record: for a caller that reads records ahead of using them
    /// and prints the lines when it uses the record they come before.
    pub fn hold_logs(&mut self) {
        self.held.get_or_insert_with(Vec::new);
    }

    /// The log lines kept since the last call (see [`Self::hold_logs`]).
    pub fn take_logs(&mut self) -> Vec<u8> {
        self.held.as_mut().map(std::mem::take).unwrap_or_default()
    }

    fn emit(&mut self, lines: &[u8]) {
        match &mut self.held {
            Some(h) => h.extend_from_slice(lines),
            None => put_logs(lines),
        }
    }

    /// The next record into `b` (its old buffers go back to the reader); `Ok(false)` at the end
    /// of the current stream.
    pub fn next(&mut self, b: &mut Bam) -> io::Result<bool> {
        loop {
            if self.done {
                return Ok(false);
            }
            if let Some(r) = self.batch.get_mut(self.at) {
                while let Some((at, lines)) = self.logs.get(self.log_at)
                    && *at == self.at
                {
                    match &mut self.held {
                        Some(h) => h.extend_from_slice(lines),
                        None => put_logs(lines),
                    }
                    self.log_at += 1;
                }
                std::mem::swap(b, r);
                self.at += 1;
                return Ok(true);
            }
            if !self.batch.is_empty() {
                let _ = self.recycle.try_send(std::mem::take(&mut self.batch));
            }
            self.at = 0;
            self.log_at = 0;
            match self.rx.recv() {
                Ok(Msg::Recs(v, logs)) => {
                    self.batch = v;
                    self.logs = logs;
                }
                Ok(Msg::Err(e, logs)) => {
                    self.emit(&logs);
                    self.done = true;
                    return Err(e);
                }
                Ok(Msg::End(logs)) => {
                    self.emit(&logs);
                    self.done = true;
                    return Ok(false);
                }
                Ok(Msg::Ready(_)) | Err(_) => {
                    self.done = true;
                    return Err(io::Error::other("worker thread failed"));
                }
            }
        }
    }
}
