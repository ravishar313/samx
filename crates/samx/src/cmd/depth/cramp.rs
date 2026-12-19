//! CRAM decoding for `depth` and `coverage` files: the reader thread reads containers and decodes
//! them itself (no threads) or on worker threads (inflate threads, `-@` or samx's default) with
//! noodles' record visitor (minimal or full decoding, same reference repository), handing
//! records back in file order with htslib's CRAM fix-ups (`samx_core::raw::cram`). Errors come
//! out in the same order as sequential decoding would raise them: the records of every earlier
//! container first.
//!
//! Region queries pick containers like noodles' CRAM query (the `.crai` entries that intersect,
//! in index order), filter each container's records with noodles' query test, then apply the
//! same overlap test as `samx_core::region`.

use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::io::{self, BufReader, Read, Seek, SeekFrom};
use std::sync::{Arc, Mutex, mpsc};

use noodles::core::Position;
use noodles::core::region::Interval;
use noodles::cram;
use noodles::cram::io::reader::Container;
use noodles::fasta;
use noodles::sam;
use samx_core::header::Header;
use samx_core::raw::cram::CramRaw;
use samx_core::rawbam::RawRecord;

use super::input::{Need, Rec, check_lengths, fill_raw};

/// What the records of one container are filtered to.
#[derive(Clone, Copy)]
pub(crate) struct Span {
    pub tid: usize,
    /// 0-based, half-open; `end` is `i64::MAX` for an open end.
    pub beg: u64,
    pub end: u64,
}

/// Where decoded records go: [`Sink::slot`] is filled, then kept by [`Sink::commit`] (`false`
/// stops) or overwritten by the next record.
pub(crate) trait Sink {
    fn slot(&mut self) -> &mut Rec;
    fn commit(&mut self) -> bool;
}

/// A worker's records for one container.
#[derive(Default)]
struct Batch {
    recs: Vec<Rec>,
    n: usize,
}

impl Sink for Batch {
    fn slot(&mut self) -> &mut Rec {
        if self.n == self.recs.len() {
            self.recs.push(Rec::default());
        }
        &mut self.recs[self.n]
    }

    fn commit(&mut self) -> bool {
        self.n += 1;
        true
    }
}

type Reply = (Batch, Option<io::Error>);

struct Job {
    container: Container,
    reply: mpsc::SyncSender<Reply>,
}

struct Shared {
    header: sam::Header,
    repo: fasta::Repository,
    /// As `fill_cram_md` does: with a reference and full decoding, fetch each record's
    /// reference sequence (once per tid change), so a missing one fails at the same record.
    fetch_refs: bool,
    minimal: bool,
    /// htslib's name prefix for records stored without a name.
    prefix: Vec<u8>,
    need: Need,
    qual_ff: bool,
    span: Option<(Span, Interval)>,
}

/// `samx_core::region`'s overlap test (htslib `bam_endpos` semantics).
fn overlaps(r: &Rec, s: &Span) -> bool {
    if r.tid < 0 || r.tid as usize != s.tid || r.pos < 0 {
        return false;
    }
    let p = r.pos as u64;
    let rlen = if r.flag & 4 != 0 { 0 } else { r.rlen() as u64 };
    p < s.end && p + rlen.max(1) > s.beg
}

/// Decode `container` into `sink` (with htslib's CRAM fix-ups, as `samx_core::raw::cram` makes
/// them), filtered like noodles' query and `samx_core::region` for a region. `Ok(false)` when
/// the sink wants no more.
fn decode(container: &Container, sh: &Shared, sink: &mut dyn Sink) -> io::Result<bool> {
    // depth and coverage read no tags.
    let mut conv = CramRaw::new(&sh.header, sh.minimal, &sh.prefix).without_md_nm();
    let mut last_tid = None;
    cram::io::reader::visit_container_with(
        &sh.header,
        container,
        &sh.repo,
        sh.minimal,
        &mut |record| {
            if let Some((s, iv)) = &sh.span
                && !cram::io::reader::record_intersects(record, s.tid, *iv)
            {
                return Ok(true);
            }
            let raw = RawRecord(conv.encode(record)?);
            let tid = raw.tid();
            if sh.fetch_refs && tid >= 0 && last_tid != Some(tid) {
                if let Some((name, _)) = sh.header.reference_sequences().get_index(tid as usize) {
                    // One base through `get_range`: an indexed FASTA answers from its `.fai`
                    // without reading (or caching) the whole sequence, and anything it cannot
                    // answer that way (not indexed, a `.fai` claiming more than the file holds)
                    // loads the whole sequence exactly as before.
                    sh.repo.get_range(name.as_ref(), 1, 1).transpose()?;
                }
                last_tid = Some(tid);
            }
            let rec = sink.slot();
            fill_raw(raw, rec, sh.need)?;
            if let Some((s, _)) = &sh.span
                && !overlaps(rec, s)
            {
                return Ok(true);
            }
            check_lengths(rec)?;
            if sh.qual_ff && sh.need.qual {
                rec.qual.clear();
                rec.qual.resize(rec.l_qseq, 0xff);
            }
            Ok(sink.commit())
        },
    )
}

/// The reference repository samx-core's CRAM readers use (`-T`, then htslib's `M5`/`UR`
/// lookups), with a faster loader for the `-T` sequences of a FASTA with a `.fai` file. With
/// `windows` (0-based, half-open spans per reference), only those bases are read.
fn repository(
    reference: Option<&std::path::Path>,
    header: &sam::Header,
    windows: HashMap<Vec<u8>, (u64, u64)>,
) -> io::Result<fasta::Repository> {
    let fallback = samx_core::cram_repository(reference, header)?;
    let Some(p) = reference else {
        return Ok(fallback);
    };
    let Ok(reader) = fasta::io::indexed_reader::Builder::default().build_from_path(p) else {
        return Ok(fallback);
    };
    let plain = !matches!(p.extension().and_then(|e| e.to_str()), Some("gz" | "bgz"));
    let file = if plain {
        samx_core::io::open_file(p).ok()
    } else {
        None
    };
    Ok(fasta::Repository::new(FastRef {
        reader,
        file,
        served: Default::default(),
        fallback,
        windows,
    }))
}

/// noodles' `IndexedReader` repository adapter, which reads a whole sequence line by line, with a
/// fast path: when the sequence's lines are exactly as its `.fai` entry describes them (and the
/// next record or the end of the file follows), it reads the bytes in one go and drops the line
/// ends. Anything else goes to noodles, so the bases are always the ones noodles returns.
///
/// `Repository::get` calls the adapter under its write lock without looking at its cache again,
/// so workers that missed the cache together each load the sequence in turn, and the repository
/// keeps the first. A sequence already served is in the cache, so a repeat call gets an empty
/// record that the repository drops.
struct FastRef {
    reader: fasta::io::IndexedReader<fasta::io::BufReader<File>>,
    file: Option<File>,
    served: std::collections::HashSet<Vec<u8>>,
    /// samx-core's repository, for sequences the `.fai` does not list.
    fallback: fasta::Repository,
    /// Sequences of which only these bases are needed ([`read_window`]).
    windows: HashMap<Vec<u8>, (u64, u64)>,
}

impl fasta::repository::Adapter for FastRef {
    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        let region = noodles::core::Region::new(name, ..);
        let def = || fasta::record::Definition::new(region.to_string(), None);
        if self.served.contains(name) {
            return Some(Ok(fasta::Record::new(def(), Default::default())));
        }
        if !self
            .reader
            .index()
            .as_ref()
            .iter()
            .any(|r| r.name() == name)
        {
            return self
                .fallback
                .get(name)
                .map(|r| r.map(|seq| fasta::Record::new(def(), Arc::unwrap_or_clone(seq))));
        }
        let r = self.load(name, &region);
        if r.is_ok() {
            self.served.insert(name.to_vec());
        }
        Some(r)
    }

    /// The `.fai` length of a sequence of an uncompressed FASTA, so that
    /// `Repository::get_range` reads a slice's span only (as `samx_core`'s adapter does).
    fn length(&mut self, name: &[u8]) -> Option<usize> {
        self.file.as_ref()?;
        let rec = self
            .reader
            .index()
            .as_ref()
            .iter()
            .find(|r| r.name() == name)?;
        usize::try_from(rec.length()).ok()
    }

    /// Bases `start..end` of a listed sequence with regular lines, as `get` returns
    /// them; `None` (irregular lines, a short file) makes the caller load the whole sequence.
    fn get_range(&mut self, name: &[u8], start: usize, end: usize) -> Option<io::Result<Vec<u8>>> {
        let file = self.file.as_mut()?;
        let rec = self
            .reader
            .index()
            .as_ref()
            .iter()
            .find(|r| r.name() == name)?;
        read_range(
            file,
            rec.position(),
            rec.length(),
            rec.line_base_count().get(),
            rec.line_width().get(),
            (start as u64, end as u64),
        )
        .map(Ok)
    }
}

impl FastRef {
    fn load(&mut self, name: &[u8], region: &noodles::core::Region) -> io::Result<fasta::Record> {
        if let Some(file) = &mut self.file
            && let Some(&(beg, end)) = self.windows.get(name)
            && let Some(rec) = self
                .reader
                .index()
                .as_ref()
                .iter()
                .find(|r| r.name() == name)
            && let Some(seq) = read_window(
                file,
                rec.position(),
                rec.length(),
                rec.line_base_count().get(),
                rec.line_width().get(),
                (beg, end),
            )
        {
            let def = fasta::record::Definition::new(region.to_string(), None);
            return Ok(fasta::Record::new(def, seq.into()));
        }
        if let Some(file) = &mut self.file
            && let Some(rec) = self
                .reader
                .index()
                .as_ref()
                .iter()
                .find(|r| r.name() == name)
            && let Some(seq) = read_regular(
                file,
                rec.position(),
                rec.length(),
                rec.line_base_count().get(),
                rec.line_width().get(),
            )
        {
            let def = fasta::record::Definition::new(region.to_string(), None);
            return Ok(fasta::Record::new(def, seq.into()));
        }
        self.reader.query(region)
    }
}

/// The `len` bases of a sequence at `offset` with lines of `lb` bases and `lw` bytes, if the file
/// has exactly that layout: every line ends in `\n` or `\r\n` (as `lw - lb` says), no line holds
/// `\r`, `\n` or starts with `>`, and after the last line comes the end of the file or `>`.
/// `None` (including on read errors) leaves the sequence to noodles.
fn read_regular(file: &mut File, offset: u64, len: u64, lb: u64, lw: u64) -> Option<Vec<u8>> {
    let term: &[u8] = match lw.checked_sub(lb)? {
        1 => b"\n",
        2 => b"\r\n",
        _ => return None,
    };
    if len == 0 || lb == 0 {
        return None;
    }
    let lines = len.div_ceil(lb);
    let last = len - (lines - 1) * lb;
    // The bytes of every line with its end, plus one byte of what follows; a `.fai` claiming
    // more than the file holds goes to noodles.
    let body = (lines - 1).checked_mul(lw)?.checked_add(last)?;
    let span = body.checked_add(term.len() as u64 + 1)?;
    if offset.checked_add(body)? > file.metadata().ok()?.len() {
        return None;
    }
    let span = usize::try_from(span).ok()?;
    let mut buf = Vec::with_capacity(span);
    file.seek(SeekFrom::Start(offset)).ok()?;
    (&mut *file).take(span as u64).read_to_end(&mut buf).ok()?;
    let body = usize::try_from(body).ok()?;
    if buf.len() < body {
        return None;
    }
    let tail = &buf[body..];
    let tail = tail.strip_suffix(b">").unwrap_or(tail);
    if !(buf.len() == body || tail == term) {
        return None;
    }
    let (lb, lw) = (lb as usize, lw as usize);
    // Drop the line ends in place.
    let mut w = 0;
    let mut at = 0;
    while at < body {
        let n = lb.min(body - at);
        let bases = &buf[at..at + n];
        if bases.first() == Some(&b'>') || memchr::memchr2(b'\n', b'\r', bases).is_some() {
            return None;
        }
        if at + n < body && &buf[at + n..at + lw] != term {
            return None;
        }
        buf.copy_within(at..at + n, w);
        w += n;
        at += lw;
    }
    buf.truncate(w);
    Some(buf)
}

/// The line end of a sequence's layout (`lw - lb` bytes), if the layout can be read by
/// [`fill_window`]: bases exist and the file holds at least as many bytes as there are bases.
fn window_layout(file: &File, offset: u64, len: u64, lb: u64, lw: u64) -> Option<&'static [u8]> {
    let term: &[u8] = match lw.checked_sub(lb)? {
        1 => b"\n",
        2 => b"\r\n",
        _ => return None,
    };
    if len == 0 || lb == 0 {
        return None;
    }
    // The bases need at least as many bytes as there are bases.
    if offset.checked_add(len)? > file.metadata().ok()?.len() {
        return None;
    }
    Some(term)
}

/// The first `end` bases of a sequence of `len` bases (laid out as in [`read_regular`]) holding
/// only bases `beg..end`, read by the `.fai` layout as htslib reads a slice's reference span
/// (`cram_get_ref`); the bases before `beg` are zeros that are never written, so they cost no page
/// faults, and stopping at `end` halves what noodles' repository copies into its cache. Decoding
/// reads the reference only inside slice spans (the MD5 check covers exactly those, and a `.crai`
/// entry has its slice's span), and depth/coverage use no bases. An empty window gives all `len`
/// zeros. `None` (irregular lines in the window, a `.fai` claiming more than the file
/// holds, read errors) leaves the sequence to the whole-sequence loaders.
fn read_window(
    file: &mut File,
    offset: u64,
    len: u64,
    lb: u64,
    lw: u64,
    (beg, end): (u64, u64),
) -> Option<Vec<u8>> {
    let term = window_layout(file, offset, len, lb, lw)?;
    let end = end.min(len);
    let beg = beg.min(end);
    if beg == end {
        return Some(vec![0u8; usize::try_from(len).ok()?]);
    }
    let mut seq = vec![0u8; usize::try_from(end).ok()?];
    fill_window(file, offset, len, (lb, lw), term, (beg, end), 0, &mut seq)?;
    Some(seq)
}

/// Bases `beg..end` (0-based, half-open, `beg < end <= len`) of a sequence laid out as in
/// [`read_regular`], read by the `.fai` layout as [`read_window`] does but into a vector of just
/// those bases. `None` as for [`read_window`], and for a range outside the sequence.
fn read_range(
    file: &mut File,
    offset: u64,
    len: u64,
    lb: u64,
    lw: u64,
    (beg, end): (u64, u64),
) -> Option<Vec<u8>> {
    let term = window_layout(file, offset, len, lb, lw)?;
    if beg >= end || end > len {
        return None;
    }
    let mut seq = vec![0u8; usize::try_from(end - beg).ok()?];
    fill_window(
        file,
        offset,
        len,
        (lb, lw),
        term,
        (beg, end),
        usize::try_from(beg).ok()?,
        &mut seq,
    )?;
    Some(seq)
}

/// Read the lines holding bases `beg..end` (`beg < end <= len`) and write those bases to `out`,
/// where `out[0]` is base `base`. `None` if a line is not as the layout says.
#[allow(clippy::too_many_arguments)]
fn fill_window(
    file: &mut File,
    offset: u64,
    len: u64,
    (lb, lw): (u64, u64),
    term: &[u8],
    (beg, end): (u64, u64),
    base: usize,
    out: &mut [u8],
) -> Option<()> {
    let (first, last) = (beg / lb, (end - 1) / lb);
    let last_bases = lb.min(len - last * lb);
    // Lines `first..=last`, each with its line end except the last.
    let nbytes = usize::try_from((last - first).checked_mul(lw)?.checked_add(last_bases)?).ok()?;
    let mut buf = vec![0u8; nbytes];
    file.seek(SeekFrom::Start(offset.checked_add(first.checked_mul(lw)?)?))
        .ok()?;
    file.read_exact(&mut buf).ok()?;
    let (lb, lw) = (lb as usize, lw as usize);
    for (i, line) in (first..=last).zip(buf.chunks(lw)) {
        let n = if i == last { last_bases as usize } else { lb };
        let bases = &line[..n];
        if bases.first() == Some(&b'>') || memchr::memchr2(b'\n', b'\r', bases).is_some() {
            return None;
        }
        if i < last && &line[n..] != term {
            return None;
        }
        let at = (i as usize) * lb;
        let (from, to) = ((beg as usize).max(at), (end as usize).min(at + n));
        out[from - base..to - base].copy_from_slice(&bases[from - at..to - at]);
    }
    Some(())
}

/// The reference spans the containers of a region query need: every `.crai` entry of a container
/// that holds an entry intersecting the region (the whole container is decoded), merged per
/// reference into one 0-based half-open span. A reference with an entry of unknown extent gets
/// none (it is read whole).
fn ref_windows(
    index: &cram::crai::Index,
    span: &Span,
    iv: Interval,
    header: &sam::Header,
) -> HashMap<Vec<u8>, (u64, u64)> {
    let containers: std::collections::HashSet<u64> = index
        .iter()
        .filter(|e| entry_intersects(e, span.tid, iv))
        .map(|e| e.offset())
        .collect();
    let mut spans: HashMap<usize, Option<(u64, u64)>> = HashMap::new();
    for e in index.iter().filter(|e| containers.contains(&e.offset())) {
        let Some(tid) = e.reference_sequence_id() else {
            continue;
        };
        let w = e.alignment_start().and_then(|s| {
            let b = usize::from(s) as u64 - 1;
            Some((b, b.checked_add(e.alignment_span() as u64)?))
        });
        let slot = spans.entry(tid).or_insert(w);
        *slot = match (*slot, w) {
            (Some((b0, e0)), Some((b1, e1))) => Some((b0.min(b1), e0.max(e1))),
            _ => None,
        };
    }
    spans
        .into_iter()
        .filter_map(|(tid, w)| {
            let (name, _) = header.reference_sequences().get_index(tid)?;
            Some((name.to_vec(), w?))
        })
        .collect()
}

/// htslib-style region interval for noodles (`samx_core::region::interval`).
fn interval(beg: u64, end: u64) -> io::Result<Interval> {
    let start = Position::try_from(beg as usize + 1).map_err(io::Error::other)?;
    if end >= i64::MAX as u64 {
        Ok((start..).into())
    } else {
        let stop = Position::try_from(end as usize).map_err(io::Error::other)?;
        Ok((start..=stop).into())
    }
}

/// noodles' `index_record_intersects`.
fn entry_intersects(e: &cram::crai::Record, tid: usize, iv: Interval) -> bool {
    if e.reference_sequence_id() != Some(tid) {
        return false;
    }
    let Some(start) = e.alignment_start() else {
        return false;
    };
    let span = e.alignment_span();
    if span == 0 {
        return false;
    }
    let Some(end) = start.checked_add(span - 1) else {
        return false;
    };
    iv.intersects((start..=end).into())
}

pub(crate) struct Params<'a> {
    pub path: &'a str,
    pub header: &'a Header,
    pub reference: Option<&'a std::path::Path>,
    pub minimal: bool,
    pub need: Need,
    pub qual_ff: bool,
    /// Decoding threads; 0 decodes on the calling thread.
    pub workers: usize,
    /// A region: the span and the `.crai` index.
    pub region: Option<(Span, &'a cram::crai::Index)>,
    /// `hts_close`'s "EOF marker is absent" warning (htslib skips it when `-@` gave the input
    /// a thread pool).
    pub eof_warning: bool,
}

const EOF_ABSENT: &str = "[W::hts_close] EOF marker is absent. The input is probably truncated";

/// Decode `p.path` and pass every record, in file order, to `sink`.
pub(crate) fn run(p: Params<'_>, sink: &mut dyn Sink) -> io::Result<()> {
    let eof_warning = p.eof_warning;
    let span = match &p.region {
        Some((s, _)) => Some((*s, interval(s.beg, s.end)?)),
        None => None,
    };
    let shared = Arc::new(Shared {
        header: p.header.parsed().clone(),
        repo: repository(
            p.reference,
            p.header.parsed(),
            match (&p.region, &span) {
                (Some((s, idx)), Some((_, iv))) => ref_windows(idx, s, *iv, p.header.parsed()),
                _ => HashMap::new(),
            },
        )?,
        fetch_refs: p.reference.is_some() && !p.minimal,
        minimal: p.minimal,
        prefix: samx_core::raw::cram::name_prefix(p.path),
        need: p.need,
        qual_ff: p.qual_ff,
        span,
    });
    let file = BufReader::with_capacity(1 << 16, samx_core::io::open_file(p.path)?);
    let mut reader = cram::io::Reader::new(file);
    // Past the file definition and the header container, as `AlignmentReader::read_header`.
    {
        let mut hr = reader.header_reader();
        hr.read_magic_number()?;
        hr.read_format_version()?;
        hr.read_file_id()?;
        let mut cr = hr.container_reader()?;
        {
            let mut raw = cr.raw_sam_header_reader()?;
            io::copy(&mut raw, &mut io::sink())?;
        }
        cr.discard_to_end()?;
    }
    let mut entries = p.region.map(|(s, idx)| (s, idx.iter()));
    let mut seen_offsets = std::collections::HashSet::new();
    // The next container to decode (`None` at the end).
    let mut next_container = || -> io::Result<Option<Container>> {
        if let Some((s, it)) = &mut entries {
            let iv = shared.span.as_ref().map(|x| x.1).expect("region interval");
            let Some(e) = it
                .by_ref()
                .find(|e| entry_intersects(e, s.tid, iv) && seen_offsets.insert(e.offset()))
            else {
                return Ok(None);
            };
            reader.seek(SeekFrom::Start(e.offset()))?;
        }
        let mut container = Container::default();
        Ok((reader.read_container(&mut container)? != 0).then_some(container))
    };

    if p.workers == 0 {
        while let Some(c) = next_container()? {
            if !decode(&c, &shared, sink)? {
                break;
            }
        }
        if (eof_warning || !reader.read_any_container()) && reader.eof_marker_absent() {
            eprintln!("{EOF_ABSENT}");
        }
        return Ok(());
    }

    let (job_tx, job_rx) = mpsc::channel::<Job>();
    let job_rx = Arc::new(Mutex::new(job_rx));
    let workers: Vec<_> = (0..p.workers)
        .map(|_| {
            let rx = Arc::clone(&job_rx);
            let sh = Arc::clone(&shared);
            std::thread::spawn(move || {
                loop {
                    let job = match rx.lock() {
                        Ok(g) => g.recv(),
                        Err(_) => return,
                    };
                    let Ok(job) = job else { return };
                    let mut batch = Batch::default();
                    let err = decode(&job.container, &sh, &mut batch).err();
                    let _ = job.reply.send((batch, err));
                }
            })
        })
        .collect();

    let max_inflight = 2 * workers.len() + 2;
    let mut inflight: VecDeque<mpsc::Receiver<Reply>> = VecDeque::new();
    // Deliver the oldest container's records; Ok(false) once the sink wants no more.
    let mut deliver = |rx: mpsc::Receiver<Reply>| -> io::Result<bool> {
        let (batch, err) = rx
            .recv()
            .map_err(|_| io::Error::other("CRAM decoding thread failed"))?;
        for mut r in batch.recs.into_iter().take(batch.n) {
            std::mem::swap(sink.slot(), &mut r);
            if !sink.commit() {
                return Ok(false);
            }
        }
        match err {
            Some(e) => Err(e),
            None => Ok(true),
        }
    };
    // Read and hand out containers until the end, the sink stopping, or a read error; a read
    // error is reported after the records of every container before it, as sequential decoding
    // does.
    let mut read_err = None;
    let mut stopped = false;
    loop {
        let shipped = (|| -> io::Result<bool> {
            let Some(container) = next_container()? else {
                return Ok(false);
            };
            let (tx, rx) = mpsc::sync_channel(1);
            job_tx
                .send(Job {
                    container,
                    reply: tx,
                })
                .map_err(|_| io::Error::other("CRAM decoding threads stopped"))?;
            inflight.push_back(rx);
            Ok(true)
        })();
        match shipped {
            Ok(true) => {}
            Ok(false) => break,
            Err(e) => {
                read_err = Some(e);
                break;
            }
        }
        if inflight.len() >= max_inflight
            && let Some(rx) = inflight.pop_front()
        {
            match deliver(rx) {
                Ok(true) => {}
                Ok(false) => {
                    stopped = true;
                    break;
                }
                Err(e) => {
                    inflight.clear();
                    drop(job_tx);
                    for w in workers {
                        let _ = w.join();
                    }
                    return Err(e);
                }
            }
        }
    }
    let mut result = Ok(());
    if !stopped {
        while let Some(rx) = inflight.pop_front() {
            match deliver(rx) {
                Ok(true) => {}
                Ok(false) => {
                    stopped = true;
                    break;
                }
                Err(e) => {
                    result = Err(e);
                    break;
                }
            }
        }
        if result.is_ok()
            && !stopped
            && let Some(e) = read_err
        {
            result = Err(e);
        }
    }
    drop(job_tx);
    drop(inflight);
    for w in workers {
        let _ = w.join();
    }
    if (eof_warning || !reader.read_any_container()) && reader.eof_marker_absent() {
        eprintln!("{EOF_ABSENT}");
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `read_window` holds the window's bases (as the whole-sequence read gives them) and zeros
    /// elsewhere, and leaves windows with irregular lines to the whole-sequence loaders.
    #[test]
    fn window_reads_only_its_bases() {
        let dir = std::env::temp_dir().join(format!("samx-refwin-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bases: Vec<u8> = (0..23).map(|i| b"ACGT"[i % 4]).collect();
        for (sep, lw) in [("\n", 6u64), ("\r\n", 7)] {
            let mut text = String::from(">a x") + sep;
            for line in bases.chunks(5) {
                text += std::str::from_utf8(line).unwrap();
                text += sep;
            }
            text += ">b";
            text += sep;
            let p = dir.join("w.fa");
            std::fs::write(&p, &text).unwrap();
            let off = 4 + sep.len() as u64;
            let mut f = samx_core::io::open_file(&p).unwrap();
            let whole = read_regular(&mut f, off, 23, 5, lw).unwrap();
            assert_eq!(whole, bases);
            for (beg, end) in [(0, 23), (0, 1), (3, 12), (5, 10), (9, 11), (20, 40), (7, 7)] {
                let r = read_range(&mut f, off, 23, 5, lw, (beg, end));
                if beg < end && end <= 23 {
                    assert_eq!(r.as_deref(), Some(&bases[beg as usize..end as usize]));
                } else {
                    assert!(r.is_none());
                }
                let w = read_window(&mut f, off, 23, 5, lw, (beg, end)).unwrap();
                // Up to the window's end; an empty window keeps the whole length.
                let n = if beg == end { 23 } else { end.min(23) as usize };
                assert_eq!(w.len(), n);
                for (i, &b) in w.iter().enumerate() {
                    let inside = (beg..end.min(23)).contains(&(i as u64));
                    assert_eq!(
                        b,
                        if inside { bases[i] } else { 0 },
                        "{sep:?} {beg}-{end} at {i}"
                    );
                }
            }
        }
        // A short line inside the window: not the .fai layout.
        std::fs::write(dir.join("s.fa"), ">a\nACGTA\nACG\nACGTA\nAC\n").unwrap();
        let mut f = samx_core::io::open_file(dir.join("s.fa")).unwrap();
        assert!(read_window(&mut f, 3, 17, 5, 6, (4, 9)).is_none());
        assert!(read_window(&mut f, 3, 17, 5, 6, (0, 3)).is_some());
        // More bases than the file holds.
        assert!(read_window(&mut f, 3, 1000, 5, 6, (0, 3)).is_none());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// `FastRef` gives the bases noodles' own adapter gives, for regular and irregular layouts.
    #[test]
    fn fast_reference_matches_noodles() {
        use fasta::repository::Adapter;
        let fa = |name: &str, lines: &[&str], sep: &str| {
            let mut s = format!(">{name} x{sep}");
            for l in lines {
                s += l;
                s += sep;
            }
            s
        };
        let cases: Vec<(String, String)> = vec![
            (
                fa("a", &["ACGT", "ACGT", "AC"], "\n") + &fa("b", &["GGGG"], "\n"),
                "a\t10\t5\t4\t5\nb\t4\t23\t4\t5\n".into(),
            ),
            (
                fa("a", &["ACGT", "ACGT"], "\r\n") + &fa("b", &["T"], "\r\n"),
                "a\t8\t6\t4\t6\nb\t1\t24\t1\t3\n".into(),
            ),
            (">a\nACGT\nAC".into(), "a\t6\t3\t4\t5\n".into()),
            // Stale index: more bases than the .fai length.
            (
                fa("a", &["ACGT", "ACGT", "ACGT"], "\n"),
                "a\t8\t5\t4\t5\n".into(),
            ),
            // A blank line, a short middle line, a lone CR.
            (
                fa("a", &["ACGT", "", "ACGT"], "\n"),
                "a\t8\t5\t4\t5\n".into(),
            ),
            (fa("a", &["ACG", "ACGTA"], "\n"), "a\t8\t5\t4\t5\n".into()),
            (fa("a", &["AC\rT", "ACGT"], "\n"), "a\t8\t5\t4\t5\n".into()),
            // A .fai length far beyond the file (and one that overflows the layout sums).
            (
                fa("a", &["ACGT", "AC"], "\n"),
                "a\t1000000000000\t5\t4\t5\n".into(),
            ),
            (
                fa("a", &["ACGT", "AC"], "\n"),
                "a\t18446744073709551615\t5\t4\t5\n".into(),
            ),
            (
                fa("a", &["ACGT", "AC"], "\n") + "\n\n>b\nA\n",
                "a\t6\t5\t4\t5\nb\t1\t18\t1\t2\n".into(),
            ),
        ];
        let dir = std::env::temp_dir().join(format!("samx-fastref-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (i, (text, fai)) in cases.iter().enumerate() {
            let p = dir.join(format!("{i}.fa"));
            std::fs::write(&p, text).unwrap();
            std::fs::write(dir.join(format!("{i}.fa.fai")), fai).unwrap();
            let open = || {
                fasta::io::indexed_reader::Builder::default()
                    .build_from_path(&p)
                    .unwrap()
            };
            let mut fast = FastRef {
                reader: open(),
                file: Some(samx_core::io::open_file(&p).unwrap()),
                served: Default::default(),
                fallback: fasta::Repository::default(),
                windows: HashMap::new(),
            };
            // The first three are regular and take the fast path; the rest fall back.
            let rec = &fast.reader.index().as_ref()[0];
            let (off, len) = (rec.position(), rec.length());
            let (lb, lw) = (rec.line_base_count().get(), rec.line_width().get());
            let hit = read_regular(fast.file.as_mut().unwrap(), off, len, lb, lw).is_some();
            assert_eq!(hit, i < 3, "case {i}");
            let mut slow = fasta::repository::adapters::IndexedReader::new(open());
            // A name the .fai does not list goes to the fallback repository (empty here).
            assert!(fast.get(b"zz").is_none(), "case {i}");
            for name in [&b"a"[..], b"b"] {
                let listed = fast
                    .reader
                    .index()
                    .as_ref()
                    .iter()
                    .any(|r| r.name() == name);
                let Some(f) = fast.get(name) else {
                    assert!(!listed, "case {i} {name:?}");
                    continue;
                };
                let f = f.map(|r| r.sequence().as_ref().to_vec());
                let s = slow
                    .get(name)
                    .unwrap()
                    .map(|r| r.sequence().as_ref().to_vec());
                match (f, s) {
                    (Ok(f), Ok(s)) => assert_eq!(f, s, "case {i} {name:?}"),
                    (Err(_), Err(_)) => {}
                    (f, s) => panic!("case {i} {name:?}: {f:?} vs {s:?}"),
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
