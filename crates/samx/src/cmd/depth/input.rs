//! Alignment input for `depth` and `coverage`: the few fields per record those tools use, pulled
//! one record at a time from several files at once.
//!
//! BAM goes through `samx_core::rawbam` (raw records, no noodles decode). SAM, SAM.gz and CRAM
//! are decoded by samx-core's readers on a helper thread that hands records over in batches,
//! because those readers push records into a callback and the tools merge files by pulling.

use std::io::{self, BufRead, BufReader, Read};
use std::path::PathBuf;
use std::sync::mpsc::{Receiver, SyncSender, sync_channel};

use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::cigar::op::Kind;
use samx_core::filter::RecordFilter;
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, Format, ReaderOptions};
use samx_core::rawbam::{self, RawBamQuery, RawBamReader, RawRecord, RefSeq};
use samx_core::region::{self, IndexedReader, Region};

use super::cramp;
use samx_core::samline::{SamParser, text_flag};

pub use samx_core::samline::{Need, Rec};

/// Why an input could not be set up (each tool prints its own message, then exits 1).
#[derive(Debug)]
pub enum OpenError {
    /// The file can't be opened or its format/header can't be read.
    Open(String),
    /// No usable index for a region query.
    Index(String),
    /// The region doesn't parse or names an unknown reference.
    Region,
}

/// Options shared by every input of one run.
#[derive(Clone, Debug, Default)]
pub struct OpenOpts {
    pub reference: Option<PathBuf>,
    pub threads: usize,
    /// CRAM: decode only flags/positions/CIGAR/MAPQ/mate fields (htslib REQUIRED_FIELDS).
    pub minimal_cram: bool,
    pub need: Need,
    /// CRAM: report every base quality as 0xFF (htslib when QUAL is not a required field).
    pub cram_qual_ff: bool,
    /// `-@` gave htslib's inputs a thread pool (no "EOF marker is absent" warning then).
    pub hts_pool: bool,
    /// `--input-fmt-option filter=EXPR`: records it rejects are skipped as htslib's `sam_read1`
    /// and `sam_itr_next` skip them (each input evaluates it against its own header).
    pub filter: Option<String>,
    /// What the tool asks htslib to decode of CRAM records (`CRAM_OPT_REQUIRED_FIELDS`, the
    /// `SAM_*` bits of [`cram_fields`]), which is all an input filter sees of them.
    pub cram_fields: u32,
}

/// htslib's `sam_fields` bits for `CRAM_OPT_REQUIRED_FIELDS`.
pub mod cram_fields {
    pub const QNAME: u32 = 0x1;
    pub const FLAG: u32 = 0x2;
    pub const RNAME: u32 = 0x4;
    pub const POS: u32 = 0x8;
    pub const MAPQ: u32 = 0x10;
    pub const CIGAR: u32 = 0x20;
    pub const RNEXT: u32 = 0x40;
    pub const PNEXT: u32 = 0x80;
    pub const TLEN: u32 = 0x100;
    pub const SEQ: u32 = 0x200;
    pub const QUAL: u32 = 0x400;
}

/// The input filter on a decoded record as htslib holds it: on CRAM, the record `cram_to_bam`
/// builds from the required fields only ([`OpenOpts::cram_fields`]; `None` elsewhere).
struct Keep {
    filter: RecordFilter,
    cram_fields: Option<u32>,
    scratch: RecordBuf,
}

impl Keep {
    fn new(expr: Option<&str>, h: &Header, cram_fields: Option<u32>) -> Option<Keep> {
        Some(Keep {
            filter: RecordFilter::new(expr?, h),
            cram_fields,
            scratch: RecordBuf::default(),
        })
    }

    fn keep(&mut self, b: &RecordBuf) -> io::Result<bool> {
        let Some(fields) = self.cram_fields else {
            return self.filter.keep_buf(b);
        };
        cram_required(b, fields, &mut self.scratch);
        self.filter.keep_buf(&self.scratch)
    }
}

/// The CRAM record htslib's decoder gives when only `fields` (which hold `FLAG`, `RNAME`,
/// `POS` and `CIGAR`, as depth and coverage ask) are decoded, from the fully decoded `b`:
/// without `QNAME` the name is `?`; without `MAPQ` a mapped read gets 40 (`cram_decode_seq`'s
/// default) and an unmapped one 0; without `RNEXT`/`PNEXT`/`TLEN` the mate fields are cleared
/// (`cram_decode_slice_xref`); without `SEQ` or `QUAL` there are no bases, and without `QUAL`
/// the qualities are missing (0xFF); there are no tags (`SAM_AUX` is never asked for, so no
/// `MD`/`NM` either).
///
/// Not reproduced: with `RNEXT`/`PNEXT` but not `TLEN` (depth `-s`) htslib leaves the TLEN of a
/// mate stored apart from its pair 0; here it is the stored one.
fn cram_required(b: &RecordBuf, fields: u32, out: &mut RecordBuf) {
    use cram_fields as cf;
    use noodles::sam::alignment::record::MappingQuality;
    use noodles::sam::alignment::record_buf::{Data, QualityScores, Sequence};
    out.clone_from(b);
    if fields & cf::QNAME == 0 {
        *out.name_mut() = Some(b"?".into());
    }
    if fields & cf::MAPQ == 0 {
        let unmapped = b.flags().is_unmapped();
        *out.mapping_quality_mut() = MappingQuality::new(if unmapped { 0 } else { 40 });
    }
    if fields & (cf::RNEXT | cf::PNEXT | cf::TLEN) == 0 {
        *out.mate_reference_sequence_id_mut() = None;
        *out.mate_alignment_start_mut() = None;
        *out.template_length_mut() = 0;
    }
    if fields & (cf::SEQ | cf::QUAL) == 0 {
        *out.sequence_mut() = Sequence::default();
        *out.quality_scores_mut() = QualityScores::default();
    } else if fields & cf::QUAL == 0 {
        let n = out.sequence().len();
        *out.quality_scores_mut() = QualityScores::from(vec![0xffu8; n]);
    }
    *out.data_mut() = Data::default();
}

/// `sam_read1`'s filter loop on a raw record source: the next record `filter` keeps.
fn next_kept(
    filter: Option<&RecordFilter>,
    buf: &mut Vec<u8>,
    mut next: impl FnMut(&mut Vec<u8>) -> io::Result<bool>,
) -> io::Result<bool> {
    loop {
        if !next(buf)? {
            return Ok(false);
        }
        match filter {
            Some(f) if !f.keep_raw(buf)? => {}
            _ => return Ok(true),
        }
    }
}

/// Region iterator bounds, as htslib's `hts_itr_t` has them (`.` gives tid -3 and `*` -2 with
/// beg = end = 0).
#[derive(Clone, Copy, Debug)]
pub struct Itr {
    pub tid: i32,
    pub beg: i64,
    pub end: i64,
}

const POS_MAX: i64 = i64::MAX;

enum Msg {
    Ready(Result<(Vec<RefSeq>, Option<Itr>), OpenError>),
    Recs(Vec<Rec>),
    End,
    Err(io::Error),
}

type RawStream = Box<dyn Read + Send>;

enum Kind2 {
    Bam(Box<RawBamReader<RawStream>>),
    Query(Box<RawBamQuery>),
    Empty,
    /// Records decoded on a helper thread, in batches; spent batches go back for reuse.
    Chan {
        rx: Receiver<Msg>,
        batch: Vec<Rec>,
        at: usize,
        recycle: SyncSender<Vec<Rec>>,
        done: bool,
    },
}

impl Kind2 {
    fn chan(rx: Receiver<Msg>, recycle: SyncSender<Vec<Rec>>) -> Self {
        Kind2::Chan {
            rx,
            batch: Vec::new(),
            at: 0,
            recycle,
            done: false,
        }
    }
}

/// The sending side of a helper thread: fills reusable [`Rec`] slots and ships them in batches.
struct Out {
    tx: SyncSender<Msg>,
    recycle: Receiver<Vec<Rec>>,
    batch: Vec<Rec>,
    n: usize,
    bytes: usize,
}

impl cramp::Sink for Out {
    fn slot(&mut self) -> &mut Rec {
        Out::slot(self)
    }

    fn commit(&mut self) -> bool {
        Out::commit(self)
    }
}

impl Out {
    fn new(tx: SyncSender<Msg>, recycle: Receiver<Vec<Rec>>) -> Self {
        Self {
            tx,
            recycle,
            batch: Vec::new(),
            n: 0,
            bytes: 0,
        }
    }

    /// The next record to fill (keeps the buffers of a recycled record).
    fn slot(&mut self) -> &mut Rec {
        if self.n == self.batch.len() {
            self.batch.push(Rec::default());
        }
        &mut self.batch[self.n]
    }

    /// Keep the record just filled; `false` once the reading side has gone away.
    fn commit(&mut self) -> bool {
        self.bytes += rec_bytes(&self.batch[self.n]);
        self.n += 1;
        (self.n < BATCH && self.bytes < BATCH_BYTES) || self.flush()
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
        self.tx.send(Msg::Recs(full)).is_ok()
    }

    /// Ship what is left, then `End` or the error that stopped reading.
    fn finish(mut self, result: io::Result<()>) {
        if self.flush() {
            let msg = match result {
                Ok(()) => Msg::End,
                Err(e) => Msg::Err(e),
            };
            let _ = self.tx.send(msg);
        }
    }
}

type RawOpen = (RawBamReader<RawStream>, Vec<u8>, Vec<RefSeq>);

/// Open a BAM file and read its header (`threads` inflate threads).
fn open_raw(path: &str, threads: usize) -> io::Result<RawOpen> {
    let file = samx_core::io::open_stream(path)?;
    if let Some(re) = file.remote_eof() {
        samx_core::hts_log::set_opened_eof_remote(re);
    }
    let input: RawStream = Box::new(BufReader::with_capacity(1 << 16, file));
    let mut r = RawBamReader::new(input, threads);
    let (text, refs) = r.read_header()?;
    Ok((r, text, refs))
}

/// Read raw BAM records on a helper thread and convert them there. `open` runs on that thread
/// (the inflate state can't move between threads) and returns the record source.
/// htslib `sam_read1`'s ERANGE: a BAM record (read without an iterator) whose tid or mtid is
/// outside the header. samtools depth and coverage stop there without a message of their own.
#[derive(Debug)]
pub(crate) struct OutOfRange;

impl std::fmt::Display for OutOfRange {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("Numerical result out of range")
    }
}

impl std::error::Error for OutOfRange {}

/// Whether `e` is [`OutOfRange`], or a SAM record that failed to parse (htslib logged why),
/// which the tools report only through their exit status.
pub(crate) fn is_out_of_range(e: &io::Error) -> bool {
    e.get_ref().is_some_and(|x| x.is::<OutOfRange>())
        || noodles::sam::samx_log::is_reported(e)
        || samx_core::filter::as_filter_error(e).is_some()
}

fn check_range(r: RawRecord<'_>, nref: i32) -> io::Result<()> {
    let bad = |t: i32| t < -1 || t >= nref;
    if bad(r.tid()) || bad(r.mtid()) {
        return Err(io::Error::other(OutOfRange));
    }
    Ok(())
}

fn spawn_raw<M, G>(open: M, need: Need) -> Kind2
where
    M: FnOnce() -> io::Result<G> + Send + 'static,
    G: FnMut(&mut Vec<u8>) -> io::Result<bool>,
{
    let (tx, rx) = sync_channel::<Msg>(2);
    let (rtx, rrx) = sync_channel::<Vec<Rec>>(4);
    std::thread::spawn(move || {
        let mut out = Out::new(tx, rrx);
        let mut buf = Vec::new();
        let result = (|| {
            let mut next = open()?;
            while next(&mut buf)? {
                fill_raw(RawRecord(&buf), out.slot(), need)?;
                if !out.commit() {
                    break;
                }
            }
            Ok(())
        })();
        out.finish(result);
    });
    Kind2::chan(rx, rtx)
}

/// One open input: its reference list, the region iterator bounds (with `-r`) and a pull API.
pub struct Input {
    pub refs: Vec<RefSeq>,
    pub itr: Option<Itr>,
    kind: Kind2,
    buf: Vec<u8>,
    need: Need,
    /// The input filter, for the records read on this thread ([`Kind2::Bam`]; a [`Kind2::Query`]
    /// evaluates it itself).
    filter: Option<RecordFilter>,
}

pub(crate) fn refs_of(header: &Header) -> Vec<RefSeq> {
    header
        .parsed()
        .reference_sequences()
        .iter()
        .map(|(n, m)| RefSeq {
            name: n.to_vec(),
            len: usize::from(m.length()) as i64,
        })
        .collect()
}

/// Region string → iterator bounds against `header`, like `sam_itr_querys`.
fn parse_itr(s: &str, header: &Header) -> Result<(Region, Itr), OpenError> {
    let r = region::parse(s, header).map_err(|_| OpenError::Region)?;
    let itr = match &r {
        Region::All => Itr {
            tid: -3,
            beg: 0,
            end: 0,
        },
        Region::Unmapped => Itr {
            tid: -2,
            beg: 0,
            end: 0,
        },
        Region::Ref { name, start, end } => {
            let tid = header
                .parsed()
                .reference_sequences()
                .get_index_of(name.as_slice())
                .ok_or(OpenError::Region)?;
            Itr {
                tid: tid as i32,
                beg: (*start as i64) - 1,
                end: end.map_or(POS_MAX, |e| e as i64),
            }
        }
    };
    Ok((r, itr))
}

fn reader_opts(opts: &OpenOpts) -> ReaderOptions {
    ReaderOptions {
        reference: opts.reference.clone(),
        fai_list: opts
            .reference
            .as_ref()
            .map(|r| PathBuf::from(format!("{}.fai", r.display()))),
        threads: opts.threads,
        minimal: opts.minimal_cram,
        shared_reference: false,
    }
}

fn header_from_raw(text: Vec<u8>, refs: &[RefSeq]) -> io::Result<Header> {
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

impl Input {
    /// Open `path` (`-` = stdin); with `region`, query it through the index (`index` overrides
    /// the index file, for `-X`).
    pub fn open(
        path: &str,
        index: Option<&str>,
        region: Option<&str>,
        opts: &OpenOpts,
    ) -> Result<Input, OpenError> {
        let (path, index) = match path.split_once("##idx##") {
            Some((p, i)) => (p.to_string(), Some(i.to_string())),
            None => (path.to_string(), index.map(str::to_string)),
        };
        let open_err = |e: io::Error| OpenError::Open(e.to_string());
        let format = if path == "-" {
            None
        } else {
            // htslib can't detect the format of an empty file and fails to open it.
            if std::fs::metadata(&path).is_ok_and(|m| m.is_file() && m.len() == 0) {
                return Err(OpenError::Open("empty file".into()));
            }
            // Detection only: no inflate threads (they would read ahead and be thrown away).
            let detect = ReaderOptions {
                threads: 0,
                ..reader_opts(opts)
            };
            Some(
                AlignmentReader::open(&path, &detect)
                    .map_err(open_err)?
                    .format(),
            )
        };
        if format == Some(Format::Bam) {
            return Self::open_bam(&path, index.as_deref(), region, opts);
        }
        // Everything else is decoded on a helper thread.
        let (tx, rx) = sync_channel::<Msg>(2);
        let (rtx, rrx) = sync_channel::<Vec<Rec>>(4);
        let opts2 = opts.clone();
        let region2 = region.map(str::to_string);
        std::thread::spawn(move || {
            feed(
                &path,
                format,
                index.as_deref(),
                region2.as_deref(),
                &opts2,
                Out::new(tx, rrx),
            )
        });
        match rx.recv() {
            Ok(Msg::Ready(Ok((refs, itr)))) => Ok(Input {
                refs,
                itr,
                kind: Kind2::chan(rx, rtx),
                buf: Vec::new(),
                need: opts.need,
                filter: None,
            }),
            Ok(Msg::Ready(Err(e))) => Err(e),
            Ok(Msg::Err(e)) => Err(OpenError::Open(e.to_string())),
            _ => Err(OpenError::Open("reader thread failed".into())),
        }
    }

    /// A BAM stream held in memory, read like a file without `-r` (for the fuzz targets).
    pub(crate) fn from_bam_bytes(bgzf: Vec<u8>, need: Need) -> Result<Input, OpenError> {
        let mut r = RawBamReader::new(Box::new(io::Cursor::new(bgzf)) as RawStream, 0);
        let (_, refs) = r
            .read_header()
            .map_err(|e| OpenError::Open(e.to_string()))?;
        Ok(Input {
            refs,
            itr: None,
            kind: Kind2::Bam(Box::new(r)),
            buf: Vec::new(),
            need,
            filter: None,
        })
    }

    fn open_bam(
        path: &str,
        index: Option<&str>,
        region: Option<&str>,
        opts: &OpenOpts,
    ) -> Result<Input, OpenError> {
        let open_err = |e: io::Error| OpenError::Open(e.to_string());
        let (r, text, refs) = open_raw(path, 0).map_err(open_err)?;
        let (threads, need) = (opts.threads, opts.need);
        let nref = refs.len() as i32;
        let header = header_from_raw(text, &refs).map_err(open_err)?;
        let filter = opts
            .filter
            .as_deref()
            .map(|e| RecordFilter::new(e, &header));
        // With inflate threads, records are also split and converted on a helper thread (as
        // htslib's threaded reader has its own reader thread), leaving this one to the tool.
        // `checked`: read as `sam_read1` does (no iterator), so tids are range-checked.
        let whole = |r: RawBamReader<RawStream>, checked: bool| {
            if threads == 0 {
                return Kind2::Bam(Box::new(r));
            }
            drop(r);
            let p = path.to_string();
            let filter = filter.clone();
            spawn_raw(
                move || {
                    let (mut r, _, _) = open_raw(&p, threads)?;
                    Ok(move |buf: &mut Vec<u8>| {
                        next_kept(filter.as_ref(), buf, |buf| {
                            let more = r.read_record(buf)?;
                            if more && checked {
                                check_range(RawRecord(buf), nref)?;
                            }
                            Ok(more)
                        })
                    })
                },
                need,
            )
        };
        let Some(reg) = region else {
            return Ok(Input {
                refs,
                itr: None,
                kind: whole(r, true),
                buf: Vec::new(),
                need,
                filter,
            });
        };
        let idx = rawbam::load_index(path, index).map_err(|e| OpenError::Index(e.to_string()))?;
        let (reg, itr) = parse_itr(reg, &header)?;
        let kind = match reg {
            Region::Unmapped => Kind2::Empty,
            Region::All => whole(r, false),
            Region::Ref { .. } => {
                drop(r);
                let chunks = rawbam::query_chunks(
                    idx.as_ref(),
                    itr.tid as usize,
                    itr.beg as u64,
                    itr.end as u64,
                )
                .map_err(open_err)?;
                // The query evaluates the filter itself (`sam_readrec` reads through it).
                if threads == 0 {
                    let mut q = RawBamQuery::new(path, 0, chunks, itr.tid, itr.beg, itr.end)
                        .map_err(open_err)?;
                    q.set_filter(filter.clone());
                    Kind2::Query(Box::new(q))
                } else {
                    let p = path.to_string();
                    let filter = filter.clone();
                    spawn_raw(
                        move || {
                            let mut q =
                                RawBamQuery::new(&p, threads, chunks, itr.tid, itr.beg, itr.end)?;
                            q.set_filter(filter);
                            Ok(move |buf: &mut Vec<u8>| q.read_record(buf))
                        },
                        need,
                    )
                }
            }
        };
        Ok(Input {
            refs,
            itr: Some(itr),
            kind,
            buf: Vec::new(),
            need,
            filter,
        })
    }

    /// Next record into `rec`; `Ok(false)` at the end.
    pub fn next(&mut self, rec: &mut Rec) -> io::Result<bool> {
        match &mut self.kind {
            Kind2::Bam(r) => {
                let (checked, nref) = (self.itr.is_none(), self.refs.len() as i32);
                let more = next_kept(self.filter.as_ref(), &mut self.buf, |buf| {
                    let more = r.read_record(buf)?;
                    if more && checked {
                        check_range(RawRecord(buf), nref)?;
                    }
                    Ok(more)
                })?;
                if !more {
                    return Ok(false);
                }
                fill_raw(RawRecord(&self.buf), rec, self.need)?;
                Ok(true)
            }
            Kind2::Query(q) => {
                if !q.read_record(&mut self.buf)? {
                    return Ok(false);
                }
                fill_raw(RawRecord(&self.buf), rec, self.need)?;
                Ok(true)
            }
            Kind2::Empty => Ok(false),
            Kind2::Chan {
                rx,
                batch,
                at,
                recycle,
                done,
            } => loop {
                if *done {
                    return Ok(false);
                }
                if let Some(r) = batch.get_mut(*at) {
                    // The caller's previous record goes back with the batch for reuse.
                    std::mem::swap(rec, r);
                    *at += 1;
                    return Ok(true);
                }
                if !batch.is_empty() {
                    let _ = recycle.try_send(std::mem::take(batch));
                }
                *at = 0;
                match rx.recv() {
                    Ok(Msg::Recs(v)) => *batch = v,
                    Ok(Msg::End) => {
                        *done = true;
                        return Ok(false);
                    }
                    Ok(Msg::Err(e)) => {
                        *done = true;
                        return Err(e);
                    }
                    Ok(Msg::Ready(_)) | Err(_) => {
                        *done = true;
                        return Err(io::Error::other("worker thread failed"));
                    }
                }
            },
        }
    }
}

pub(crate) fn fill_raw(r: RawRecord<'_>, rec: &mut Rec, need: Need) -> io::Result<()> {
    rec.tid = r.tid();
    rec.pos = r.pos();
    rec.flag = r.flag();
    rec.mapq = r.mapq();
    rec.mtid = r.mtid();
    rec.mpos = r.mpos();
    rec.l_qseq = r.l_qseq();
    let cigar = r.cigar()?;
    rec.cigar.clear();
    rec.cigar.extend(
        cigar
            .as_chunks::<4>()
            .0
            .iter()
            .map(|w| u32::from_le_bytes(*w)),
    );
    rec.qual.clear();
    if need.qual {
        rec.qual.extend_from_slice(r.qual());
    }
    rec.qname.clear();
    if need.qname {
        rec.qname.extend_from_slice(r.qname());
    }
    Ok(())
}

fn kind_code(k: Kind) -> u32 {
    match k {
        Kind::Match => 0,
        Kind::Insertion => 1,
        Kind::Deletion => 2,
        Kind::Skip => 3,
        Kind::SoftClip => 4,
        Kind::HardClip => 5,
        Kind::Pad => 6,
        Kind::SequenceMatch => 7,
        Kind::SequenceMismatch => 8,
        Kind::Back => 9,
    }
}

/// htslib's decoders reject a mapped record whose CIGAR query length differs from SEQ
/// (`bam_read1`).
pub(crate) fn check_lengths(r: &Rec) -> io::Result<()> {
    if r.flag & 4 == 0 {
        check_sam_lengths(r)?;
    }
    Ok(())
}

/// htslib `sam_parse1` rejects a SAM record whose CIGAR query length differs from a non-empty
/// SEQ, whatever its flag says.
pub(crate) fn check_sam_lengths(r: &Rec) -> io::Result<()> {
    if r.l_qseq > 0 && !r.cigar.is_empty() && r.qlen() != r.l_qseq as i64 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CIGAR and query sequence are of different length",
        ));
    }
    Ok(())
}

pub(crate) fn from_buf(r: &RecordBuf, need: Need) -> Rec {
    let l_qseq = r.sequence().len();
    let qual = if need.qual {
        let q = r.quality_scores().as_ref();
        if q.is_empty() && l_qseq > 0 {
            vec![0xff; l_qseq]
        } else {
            q.to_vec()
        }
    } else {
        Vec::new()
    };
    Rec {
        tid: r.reference_sequence_id().map_or(-1, |t| t as i32),
        pos: r
            .alignment_start()
            .map_or(-1, |p| usize::from(p) as i64 - 1),
        flag: r.flags().bits(),
        mapq: r.mapping_quality().map_or(255, u8::from),
        mtid: r.mate_reference_sequence_id().map_or(-1, |t| t as i32),
        mpos: r
            .mate_alignment_start()
            .map_or(-1, |p| usize::from(p) as i64 - 1),
        l_qseq,
        cigar: r
            .cigar()
            .as_ref()
            .iter()
            .map(|op| ((op.len() as u32) << 4) | kind_code(op.kind()))
            .collect(),
        qual,
        qname: if need.qname {
            r.name().map_or_else(|| b"*".to_vec(), |n| n.to_vec())
        } else {
            Vec::new()
        },
    }
}

/// A decoded record in `depth`/`coverage` terms, with htslib's checks (`qual_ff`: CRAM without
/// QUAL as a required field).
pub(crate) fn convert(b: &RecordBuf, need: Need, qual_ff: bool) -> io::Result<Rec> {
    let mut rec = from_buf(b, need);
    check_lengths(&rec)?;
    if qual_ff && need.qual {
        rec.qual.clear();
        rec.qual.resize(rec.l_qseq, 0xff);
    }
    Ok(rec)
}

/// SAM / SAM.gz record lines: [`SamParser`] where it can, noodles (exactly as
/// `AlignmentReader::for_each_record` reads a line) where it can't.
fn sam_lines(
    body: &mut dyn BufRead,
    h: &Header,
    need: Need,
    mut lineno: u64,
    filter: Option<&RecordFilter>,
    out: &mut Out,
) -> io::Result<()> {
    let mut parser = SamParser::new(&refs_of(h));
    let mut line = Vec::with_capacity(1024);
    let mut rb = RecordBuf::default();
    loop {
        line.clear();
        if body.read_until(b'\n', &mut line)? == 0 {
            return Ok(());
        }
        lineno += 1;
        let text = line.strip_suffix(b"\n").unwrap_or(&line);
        let rec = out.slot();
        // With a filter, every line goes through noodles: the filter needs the whole record.
        if filter.is_some() || parser.parse(text, need, rec).is_none() {
            let mut r = noodles::sam::io::Reader::new(&line[..]);
            let n = r
                .read_record_buf(h.parsed(), &mut rb)
                .map_err(|e| noodles::sam::samx_log::read1_failed(e, lineno))?;
            if n == 0 {
                return Ok(());
            }
            *rec = from_buf(&rb, need);
            if let Some(f) = text_flag(text) {
                rec.flag = f;
            }
        }
        check_sam_lengths(rec)?;
        if let Some(f) = filter
            && !f.keep_buf(&rb)?
        {
            continue;
        }
        if !out.commit() {
            return Ok(());
        }
    }
}

const BATCH: usize = 2048;
const BATCH_BYTES: usize = 4 << 20;

fn rec_bytes(r: &Rec) -> usize {
    std::mem::size_of::<Rec>() + r.cigar.len() * 4 + r.qual.len() + r.qname.len()
}

/// `AlignmentReader::open`, except that empty input fails like in htslib (no format detected).
fn open_sequential(path: &str, ropts: &ReaderOptions) -> io::Result<AlignmentReader> {
    if path != "-" {
        return AlignmentReader::open(path, ropts);
    }
    let mut stdin = BufReader::with_capacity(1 << 16, io::stdin());
    if stdin.fill_buf()?.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "empty input"));
    }
    AlignmentReader::from_reader(Box::new(stdin), ropts)
}

fn cram_params<'a>(
    path: &'a str,
    h: &'a Header,
    opts: &'a OpenOpts,
    region: Option<(cramp::Span, &'a noodles::cram::crai::Index)>,
) -> cramp::Params<'a> {
    cramp::Params {
        path,
        header: h,
        reference: opts.reference.as_deref(),
        minimal: opts.minimal_cram,
        need: opts.need,
        qual_ff: opts.cram_qual_ff,
        workers: opts.threads,
        region,
        eof_warning: !opts.hts_pool,
    }
}

/// Helper thread: open, read the header, set up the region, then stream records in batches.
fn feed(
    path: &str,
    format: Option<Format>,
    index: Option<&str>,
    region: Option<&str>,
    opts: &OpenOpts,
    mut out: Out,
) {
    let ropts = reader_opts(opts);
    let need = opts.need;
    let open_err = |e: io::Error| OpenError::Open(e.to_string());
    let tx = out.tx.clone();
    let is_cram = std::cell::Cell::new(format == Some(Format::Cram));
    let qual_ff = opts.cram_qual_ff;
    // With a filter, records come from `samx_core`'s full decoders (`cramp` cannot evaluate it).
    let keep_for = |h: &Header| {
        Keep::new(
            opts.filter.as_deref(),
            h,
            is_cram.get().then_some(opts.cram_fields),
        )
    };
    let result: io::Result<()> = match region {
        None => {
            let setup = open_sequential(path, &ropts)
                .and_then(|mut r| r.read_header().map(|h| (r, h)))
                .map_err(open_err);
            match setup {
                Err(e) => {
                    let _ = tx.send(Msg::Ready(Err(e)));
                    return;
                }
                Ok((mut r, h)) => {
                    is_cram.set(r.format() == Format::Cram);
                    if tx.send(Msg::Ready(Ok((refs_of(&h), None)))).is_err() {
                        return;
                    }
                    let mut keep = keep_for(&h);
                    if is_cram.get()
                        && path != "-"
                        && !samx_core::remote::is_url(path)
                        && keep.is_none()
                    {
                        drop(r);
                        let result = cramp::run(cram_params(path, &h, opts, None), &mut out);
                        out.finish(result);
                        return;
                    }
                    let lineno = r.sam_lines();
                    match r.sam_body() {
                        Some(body) => sam_lines(
                            body,
                            &h,
                            need,
                            lineno,
                            keep.as_ref().map(|k| &k.filter),
                            &mut out,
                        ),
                        None => r.for_each_record(h.parsed(), |b| {
                            let rec = convert(b, need, qual_ff && is_cram.get())?;
                            if let Some(k) = &mut keep
                                && !k.keep(b)?
                            {
                                return Ok(true);
                            }
                            *out.slot() = rec;
                            Ok(out.commit())
                        }),
                    }
                }
            }
        }
        Some(reg) => {
            let setup = (|| {
                let mut r = IndexedReader::open(path, index, &ropts).map_err(|e| {
                    if e.kind() == io::ErrorKind::Unsupported {
                        OpenError::Index(e.to_string())
                    } else {
                        open_err(e)
                    }
                })?;
                let h = r.read_header().map_err(open_err)?;
                let (reg, itr) = parse_itr(reg, &h)?;
                Ok((r, h, reg, itr))
            })();
            match setup {
                Err(e) => {
                    let _ = tx.send(Msg::Ready(Err(e)));
                    return;
                }
                Ok((mut r, h, reg, itr)) => {
                    if tx.send(Msg::Ready(Ok((refs_of(&h), Some(itr))))).is_err() {
                        return;
                    }
                    let mut keep = keep_for(&h);
                    if let Some(idx) = r.cram_index()
                        && !samx_core::remote::is_url(path)
                        && !matches!(reg, Region::Unmapped)
                        && keep.is_none()
                    {
                        let span = match reg {
                            Region::Ref { .. } => Some((
                                cramp::Span {
                                    tid: itr.tid as usize,
                                    beg: itr.beg as u64,
                                    end: itr.end as u64,
                                },
                                idx,
                            )),
                            _ => None,
                        };
                        let result = cramp::run(cram_params(path, &h, opts, span), &mut out);
                        out.finish(result);
                        return;
                    }
                    if r.cram_index().is_none() {
                        // BGZF SAM: the query evaluates the filter itself (`sam_readrec` reads
                        // through it, so the records around the region are evaluated too).
                        r.set_filter(keep.take().map(|k| k.filter));
                    }
                    match reg {
                        // Unplaced reads only: depth and coverage skip every one of them.
                        Region::Unmapped => Ok(()),
                        _ => r.query(&h, &reg, |b| {
                            let rec = convert(b, need, qual_ff && is_cram.get())?;
                            if let Some(k) = &mut keep
                                && !k.keep(b)?
                            {
                                return Ok(true);
                            }
                            *out.slot() = rec;
                            Ok(out.commit())
                        }),
                    }
                }
            }
        }
    };
    out.finish(result);
}

/// samtools `read_file_list`: one name per line, trailing whitespace dropped, blank lines
/// skipped; every name must exist (or be a URL).
pub fn read_file_list(list: &str) -> Result<Vec<String>, String> {
    let data = samx_core::io::read_file(list).map_err(|e| format!("{list}: {e}"))?;
    let mut out = Vec::new();
    // fgets with a 1024-byte buffer splits longer lines; names that long are not supported.
    for line in data.split_inclusive(|&b| b == b'\n') {
        let mut l = line;
        while let Some((&last, rest)) = l.split_last() {
            if matches!(last, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
                l = rest;
            } else {
                break;
            }
        }
        if l.is_empty() {
            continue;
        }
        let name = String::from_utf8_lossy(l).into_owned();
        let is_url = name.contains("://");
        if !is_url && !samx_core::io::path_exists(&name) {
            return Err(format!(
                "The file list \"{list}\" appears broken, could not locate: {name}"
            ));
        }
        out.push(name);
    }
    Ok(out)
}

/// C `atoi` (glibc `strtol` then truncation to `int`).
pub fn atoi(s: &str) -> i32 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut v: i128 = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        v = (v * 10 + i128::from(b[i] - b'0')).min(i128::from(i64::MAX) + 1);
        i += 1;
    }
    let v = if neg { -v } else { v };
    let v = v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64;
    v as i32
}

/// htslib `bam_str2flag`: a number (`strtol` base 0) or comma-separated flag names; -1 for an
/// unknown name.
pub fn str2flag(s: &str) -> i32 {
    if let Some(v) = strtol0(s) {
        return v as i32;
    }
    if s.is_empty() {
        return 0;
    }
    // Names compare case-insensitively (htslib's STRNCMP is strncasecmp plus a length check).
    let mut flag = 0;
    for name in s.split(',') {
        flag |= match name.to_ascii_uppercase().as_str() {
            "PAIRED" => 0x1,
            "PROPER_PAIR" => 0x2,
            "UNMAP" => 0x4,
            "MUNMAP" => 0x8,
            "REVERSE" => 0x10,
            "MREVERSE" => 0x20,
            "READ1" => 0x40,
            "READ2" => 0x80,
            "SECONDARY" => 0x100,
            "QCFAIL" => 0x200,
            "DUP" => 0x400,
            "SUPPLEMENTARY" => 0x800,
            _ => return -1,
        };
    }
    flag
}

/// `strtol(s, &end, 0)` when it converts anything (wrapping to `long`).
fn strtol0(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut base = 10;
    if i + 1 < b.len()
        && b[i] == b'0'
        && (b[i + 1] | 0x20) == b'x'
        && i + 2 < b.len()
        && b[i + 2].is_ascii_hexdigit()
    {
        base = 16;
        i += 2;
    } else if i < b.len() && b[i] == b'0' {
        base = 8;
    }
    let start = i;
    let mut v: i128 = 0;
    while i < b.len() {
        let d = match b[i] {
            c @ b'0'..=b'9' => i128::from(c - b'0'),
            c @ b'a'..=b'f' => i128::from(c - b'a' + 10),
            c @ b'A'..=b'F' => i128::from(c - b'A' + 10),
            _ => break,
        };
        if d >= base {
            break;
        }
        v = (v * base + d).min(i128::from(u64::MAX) + 1);
        i += 1;
    }
    if i == start {
        return None;
    }
    let v = if neg { -v } else { v };
    Some(v.clamp(i128::from(i64::MIN), i128::from(i64::MAX)) as i64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flags_and_numbers() {
        assert_eq!(str2flag("UNMAP,DUP"), 0x404);
        assert_eq!(str2flag("0x10"), 16);
        assert_eq!(str2flag("012"), 10);
        assert_eq!(str2flag("4x"), 4);
        assert_eq!(str2flag("unmap"), 4);
        assert_eq!(str2flag("UNMAP,"), -1);
        assert_eq!(str2flag(""), 0);
        assert_eq!(atoi(" 12abc"), 12);
        assert_eq!(atoi("-3"), -3);
        assert_eq!(atoi("x"), 0);
        assert_eq!(atoi("99999999999999999999"), -1);
    }
}
