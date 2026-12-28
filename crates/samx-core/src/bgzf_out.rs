//! BGZF writing with htslib's exact block layout and compressor, optionally multithreaded, with
//! on-the-fly index building (`sam_idx_init` / `bgzf_idx_push` / `sam_idx_save`).
//!
//! Block layout follows `bgzf_write` / `bgzf_flush_try`: data fills `0xff00`-byte blocks, a
//! block is flushed as soon as it is full, and callers flush early so a record does not straddle
//! blocks when it would fit in the next one. Compression is libdeflate 1.14 with htslib's level
//! map, so the bytes match samtools' output.
//!
//! Every samx writer of BGZF alignment or sequence output goes through [`BgzfWriter`] (BAM,
//! SAM.gz, FASTQ/FASTA.gz in view, sort, merge and the commands built on `sort::RecordWriter`),
//! so single-threaded output is byte-identical to samtools'. The threaded mode compresses the
//! same blocks on workers, so its bytes are the same too.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::panic::{self, AssertUnwindSafe};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use crate::index::HtsIdx;
use crate::index::IdxFormat;
use crate::index::deflate::{Compressor, crc32};
use crate::io::Output;

/// Reads BGZF blocks both raw and inflated, for [`BgzfWriter::write_raw_block`].
pub use crate::index::bgzf::RawBlockReader;

/// `BGZF_BLOCK_SIZE`
pub const BLOCK_SIZE: usize = 0xff00;
const MAX_BLOCK_SIZE: usize = 0x10000;
const HEADER: [u8; 18] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0, 0,
];
const EOF_BLOCK: &[u8; 28] = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00";

/// `out.extend_from_slice(data)` for a stored (level 0) block. A single large `memcpy` whose
/// destination lies 1-15 bytes past the source modulo 4096 runs about 15x slower on AMD Zen 4
/// (glibc's `rep movsb` path and 4K aliasing): 24 us instead of 1.5 us per 64 KiB block, a third
/// of a whole `-u` BAM write. Copies in pieces below glibc's `rep movsb` threshold dodge it.
fn copy_stored(out: &mut Vec<u8>, data: &[u8]) {
    let dst = out.as_ptr() as usize + out.len();
    let delta = dst.wrapping_sub(data.as_ptr() as usize) & 4095;
    if (1..16).contains(&delta) {
        out.reserve(data.len());
        for piece in data.chunks(1024) {
            out.extend_from_slice(piece);
        }
    } else {
        out.extend_from_slice(data);
    }
}

/// Compress one block like htslib's libdeflate `bgzf_compress`. `level` is htslib's (-1 = default).
fn compress_block(
    comp: &mut Option<(i32, Compressor)>,
    level: i32,
    data: &[u8],
    out: &mut Vec<u8>,
) -> io::Result<()> {
    out.clear();
    out.extend_from_slice(&HEADER);
    if level == 0 {
        out.push(1);
        let len = data.len() as u16;
        out.extend_from_slice(&len.to_le_bytes());
        out.extend_from_slice(&(!len).to_le_bytes());
        copy_stored(out, data);
    } else {
        const LVL_MAP: [i32; 10] = [0, 1, 2, 3, 5, 6, 7, 8, 10, 12];
        let lvl = LVL_MAP[if level > 0 { level.min(9) } else { 6 } as usize];
        if comp.as_ref().is_none_or(|(l, _)| *l != lvl) {
            *comp = Some((lvl, Compressor::new(lvl)));
        }
        let c = &mut comp.as_mut().expect("set above").1;
        out.resize(MAX_BLOCK_SIZE, 0);
        let n = c
            .deflate_compress(data, &mut out[18..MAX_BLOCK_SIZE - 8])
            .ok_or_else(|| {
                io::Error::other("[E::bgzf_compress] Call to libdeflate_deflate_compress failed")
            })?;
        out.truncate(18 + n);
    }
    out.extend_from_slice(&crc32(data).to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    let total = out.len();
    out[16..18].copy_from_slice(&((total - 1) as u16).to_le_bytes());
    Ok(())
}

/// One `hts_idx_push` waiting for its block's address.
#[derive(Clone, Copy, Debug)]
pub struct IdxEntry {
    pub tid: i32,
    pub beg: i64,
    pub end: i64,
    pub mapped: bool,
    /// Offset in the block just past the record.
    off: u32,
}

/// How the index is set up (`sam_idx_init`).
#[derive(Clone, Copy, Debug)]
pub struct IdxParams {
    pub fmt: IdxFormat,
    pub n_refs: usize,
    pub min_shift: i32,
    pub n_lvls: i32,
    /// A record ending exactly at the end of a block is indexed as ending at the start of the
    /// next block (`hts_idx_amend_last` for BAM, `bgzf_idx_flush` for any threaded output).
    /// htslib's unthreaded SAM.gz writer does not do that.
    pub amend: bool,
}

/// The index state on the writing side.
struct IdxState {
    idx: HtsIdx,
    amend: bool,
    error: Option<String>,
}

/// Address bookkeeping for written blocks (runs on whichever thread writes to the sink).
struct Sink {
    out: Output,
    caddr: u64,
    idx: Option<IdxState>,
}

impl Sink {
    fn init_index(&mut self, p: IdxParams) {
        self.idx = Some(IdxState {
            idx: HtsIdx::new(p.n_refs, p.fmt, self.caddr << 16, p.min_shift, p.n_lvls),
            amend: p.amend,
            error: None,
        });
    }

    fn put(
        &mut self,
        comp: &[u8],
        ulen: usize,
        entries: &[IdxEntry],
        init: Option<IdxParams>,
    ) -> io::Result<()> {
        if let Some(p) = init {
            self.init_index(p);
        }
        self.out.write_all(comp)?;
        let start = self.caddr;
        self.caddr += comp.len() as u64;
        if let Some(st) = self.idx.as_mut() {
            for e in entries {
                let voff = if st.amend && e.off as usize == ulen {
                    self.caddr << 16
                } else {
                    (start << 16) | e.off as u64
                };
                if st.error.is_none()
                    && let Err(m) = st.idx.push(e.tid, e.beg, e.end, voff, e.mapped)
                {
                    st.error = Some(m);
                }
            }
        }
        Ok(())
    }
}

/// Bounded buffer pool for raw and compressed BGZF block buffers.
struct BufPool {
    free: Mutex<Vec<Vec<u8>>>,
    cap: usize,
    buf_cap: usize,
}

impl BufPool {
    fn new(cap: usize, buf_cap: usize) -> Arc<Self> {
        Arc::new(Self {
            free: Mutex::new(Vec::with_capacity(cap)),
            cap,
            buf_cap,
        })
    }

    fn get(&self) -> Vec<u8> {
        self.free
            .lock()
            .ok()
            .and_then(|mut v| v.pop())
            .unwrap_or_else(|| Vec::with_capacity(self.buf_cap))
    }

    fn put(&self, mut b: Vec<u8>) {
        b.clear();
        if let Ok(mut v) = self.free.lock()
            && v.len() < self.cap
        {
            v.push(b);
        }
    }
}

enum Mode {
    Single {
        comp: Option<(i32, Compressor)>,
        cbuf: Vec<u8>,
        sink: Sink,
    },
    Multi {
        jobs: Option<mpsc::Sender<Job>>,
        /// Workers' queue: when in-flight blocks hit the cap, the calling thread compresses a
        /// queued block itself instead of sleeping until a worker finishes one.
        job_rx: Arc<Mutex<mpsc::Receiver<Job>>>,
        own_comp: Option<(i32, Compressor)>,
        done: mpsc::Receiver<Done>,
        workers: Vec<thread::JoinHandle<()>>,
        raw_pool: Arc<BufPool>,
        comp_pool: Arc<BufPool>,
        sink: Sink,
        held: BTreeMap<u64, Done>,
        next_seq: u64,
        max_in_flight: usize,
        failed: Option<io::Error>,
    },
}

struct Job {
    seq: u64,
    /// The block's content, or the whole compressed block when `pre` is set.
    data: Vec<u8>,
    entries: Vec<IdxEntry>,
    init: Option<IdxParams>,
    /// `data` is an already compressed block with this many uncompressed bytes.
    pre: Option<usize>,
}

struct Done {
    seq: u64,
    comp: io::Result<Vec<u8>>,
    ulen: usize,
    entries: Vec<IdxEntry>,
    init: Option<IdxParams>,
}

/// What [`BgzfWriter::finish`] hands back.
pub struct Finished {
    /// The built index: (`HtsIdx` after `hts_idx_finish`, or the push error message).
    pub index: Option<Result<HtsIdx, String>>,
}

pub struct BgzfWriter {
    level: i32,
    block: Vec<u8>,
    entries: Vec<IdxEntry>,
    init: Option<IdxParams>,
    /// While a block is being passed on as it is ([`Self::write_raw_block`]): the offset
    /// [`Self::push_index`] records instead of the (empty) current block's length.
    raw_off: Option<u32>,
    seq: u64,
    mode: Mode,
}

impl BgzfWriter {
    /// `threads` > 1 compresses on `threads` worker threads (`1` = single-threaded). Completed
    /// blocks are written in order on the caller's thread, so no separate writer thread is
    /// spawned.
    pub fn new(out: Output, level: i32, threads: usize) -> Self {
        Self::with_extra_threads(out, level, if threads > 1 { threads } else { 0 })
    }

    /// Compress on `extra_threads` additional worker threads (`0` = single-threaded). Completed
    /// blocks are written in order on the caller's thread, so no separate writer thread is
    /// spawned.
    pub fn with_extra_threads(out: Output, level: i32, extra_threads: usize) -> Self {
        let sink = Sink {
            out,
            caddr: 0,
            idx: None,
        };
        let mode = if extra_threads > 0 {
            let max_in_flight = (extra_threads * 4).max(4);
            let (jtx, jrx) = mpsc::channel::<Job>();
            let jrx = Arc::new(Mutex::new(jrx));
            let (dtx, drx) = mpsc::channel::<Done>();
            let raw_pool = BufPool::new(max_in_flight, BLOCK_SIZE);
            let comp_pool = BufPool::new(max_in_flight, MAX_BLOCK_SIZE);
            let workers: Vec<_> = (0..extra_threads)
                .filter_map(|i| {
                    let jrx = Arc::clone(&jrx);
                    let dtx = dtx.clone();
                    let raw_pool = Arc::clone(&raw_pool);
                    let comp_pool = Arc::clone(&comp_pool);
                    thread::Builder::new()
                        .name(format!("bgzf-deflate-{i}"))
                        .spawn(move || {
                            let mut comp = None;
                            loop {
                                let job = match jrx.lock() {
                                    Ok(g) => g.recv(),
                                    Err(_) => return,
                                };
                                let Ok(job) = job else { return };
                                let (res, ulen) = match job.pre {
                                    Some(ulen) => (Ok(job.data), ulen),
                                    None => {
                                        let ulen = job.data.len();
                                        let mut out = comp_pool.get();
                                        let outcome = panic::catch_unwind(AssertUnwindSafe(|| {
                                            if ulen == 0 {
                                                out.clear();
                                                Ok(out)
                                            } else {
                                                compress_block(
                                                    &mut comp, level, &job.data, &mut out,
                                                )
                                                .map(|()| out)
                                            }
                                        }));
                                        raw_pool.put(job.data);
                                        match outcome {
                                            Ok(res) => (res, ulen),
                                            Err(payload) => {
                                                let _ = dtx.send(Done {
                                                    seq: job.seq,
                                                    comp: Err(io::Error::other(
                                                        "BGZF compression thread panicked",
                                                    )),
                                                    ulen,
                                                    entries: job.entries,
                                                    init: job.init,
                                                });
                                                panic::resume_unwind(payload);
                                            }
                                        }
                                    }
                                };
                                if dtx
                                    .send(Done {
                                        seq: job.seq,
                                        comp: res,
                                        ulen,
                                        entries: job.entries,
                                        init: job.init,
                                    })
                                    .is_err()
                                {
                                    return;
                                }
                            }
                        })
                        .ok()
                })
                .collect();
            drop(dtx);
            if workers.is_empty() {
                Mode::Single {
                    comp: None,
                    cbuf: Vec::with_capacity(MAX_BLOCK_SIZE),
                    sink,
                }
            } else {
                Mode::Multi {
                    jobs: Some(jtx),
                    job_rx: jrx,
                    own_comp: None,
                    done: drx,
                    workers,
                    raw_pool,
                    comp_pool,
                    sink,
                    held: BTreeMap::new(),
                    next_seq: 0,
                    max_in_flight,
                    failed: None,
                }
            }
        } else {
            Mode::Single {
                comp: None,
                cbuf: Vec::with_capacity(MAX_BLOCK_SIZE),
                sink,
            }
        };
        Self {
            level,
            block: Vec::with_capacity(BLOCK_SIZE),
            entries: Vec::new(),
            init: None,
            raw_off: None,
            seq: 0,
            mode,
        }
    }

    fn flush_held(
        held: &mut BTreeMap<u64, Done>,
        next_seq: &mut u64,
        sink: &mut Sink,
        comp_pool: &BufPool,
        failed: &mut Option<io::Error>,
    ) {
        while let Some(d) = held.remove(next_seq) {
            *next_seq += 1;
            if failed.is_some() {
                if let Ok(c) = d.comp {
                    comp_pool.put(c);
                }
                continue;
            }
            match d.comp {
                Ok(c) => {
                    let r = sink.put(&c, d.ulen, &d.entries, d.init);
                    comp_pool.put(c);
                    if let Err(e) = r {
                        *failed = Some(e);
                    }
                }
                Err(e) => *failed = Some(e),
            }
        }
    }

    fn submit_job(&mut self, job: Job) -> io::Result<()> {
        let level = self.level;
        let Mode::Multi {
            jobs,
            job_rx,
            own_comp,
            done,
            raw_pool,
            comp_pool,
            sink,
            held,
            next_seq,
            max_in_flight,
            failed,
            ..
        } = &mut self.mode
        else {
            unreachable!("submit_job called in Single mode");
        };
        while let Ok(d) = done.try_recv() {
            held.insert(d.seq, d);
            Self::flush_held(held, next_seq, sink, comp_pool, failed);
        }
        while (self.seq - *next_seq) as usize >= *max_in_flight {
            if let Ok(d) = done.try_recv() {
                held.insert(d.seq, d);
                Self::flush_held(held, next_seq, sink, comp_pool, failed);
                continue;
            }
            // Help compress a queued block on the calling thread instead of sleeping while
            // workers are busy (an idle worker holds the lock, so try_lock fails when empty).
            if let Some(help) = job_rx.try_lock().ok().and_then(|g| g.try_recv().ok()) {
                let (res, ulen) = match help.pre {
                    Some(ulen) => (Ok(help.data), ulen),
                    None => {
                        let ulen = help.data.len();
                        let mut out = comp_pool.get();
                        let res = if ulen == 0 {
                            out.clear();
                            Ok(out)
                        } else {
                            compress_block(own_comp, level, &help.data, &mut out).map(|()| out)
                        };
                        raw_pool.put(help.data);
                        (res, ulen)
                    }
                };
                held.insert(
                    help.seq,
                    Done {
                        seq: help.seq,
                        comp: res,
                        ulen,
                        entries: help.entries,
                        init: help.init,
                    },
                );
                Self::flush_held(held, next_seq, sink, comp_pool, failed);
                continue;
            }
            let Ok(d) = done.recv() else {
                return Err(match failed {
                    Some(e) => clone_io_error(e),
                    None => io::Error::other("BGZF compression threads stopped"),
                });
            };
            held.insert(d.seq, d);
            Self::flush_held(held, next_seq, sink, comp_pool, failed);
        }
        if let Some(e) = failed.as_ref() {
            return Err(clone_io_error(e));
        }
        let sent = jobs.as_ref().is_some_and(|j| j.send(job).is_ok());
        if !sent {
            return Err(io::Error::other("BGZF compression threads stopped"));
        }
        self.seq += 1;
        Ok(())
    }

    /// Send the current block (possibly empty but carrying index entries) to be written.
    fn emit(&mut self) -> io::Result<()> {
        let entries = std::mem::take(&mut self.entries);
        let init = self.init.take();
        match &mut self.mode {
            Mode::Single { comp, cbuf, sink } => {
                if self.block.is_empty() {
                    cbuf.clear();
                } else {
                    compress_block(comp, self.level, &self.block, cbuf)?;
                }
                sink.put(cbuf, self.block.len(), &entries, init)?;
                self.block.clear();
                Ok(())
            }
            Mode::Multi { raw_pool, .. } => {
                let data = std::mem::replace(&mut self.block, raw_pool.get());
                let job = Job {
                    seq: self.seq,
                    data,
                    entries,
                    init,
                    pre: None,
                };
                self.submit_job(job)
            }
        }
    }

    /// `bgzf_write`
    pub fn write(&mut self, mut data: &[u8]) -> io::Result<()> {
        while !data.is_empty() {
            let take = (BLOCK_SIZE - self.block.len()).min(data.len());
            self.block.extend_from_slice(&data[..take]);
            data = &data[take..];
            if self.block.len() == BLOCK_SIZE {
                self.emit()?;
            }
        }
        Ok(())
    }

    /// `bgzf_flush_try`: flush first if `size` more bytes would overflow the block.
    #[inline]
    pub fn flush_try(&mut self, size: usize) -> io::Result<()> {
        if self.block.len() + size > BLOCK_SIZE {
            self.flush()?;
        }
        Ok(())
    }

    /// `bgzf_flush`
    pub fn flush(&mut self) -> io::Result<()> {
        if !self.block.is_empty() {
            self.emit()?;
        }
        Ok(())
    }

    /// `sam_idx_init`, called after the header has been written and flushed.
    pub fn start_index(&mut self, p: IdxParams) {
        self.init = Some(p);
    }

    /// `bgzf_idx_push` for the record just written.
    #[inline]
    pub fn push_index(&mut self, tid: i32, beg: i64, end: i64, mapped: bool) {
        self.entries.push(IdxEntry {
            tid,
            beg,
            end,
            mapped,
            off: self.raw_off.unwrap_or(self.block.len() as u32),
        });
    }

    /// Before the [`Self::push_index`] calls for the records of a block that follows as
    /// [`Self::write_raw_block`]: `off` is the offset in that block just past the record. The
    /// pending block must have been flushed first ([`Self::flush`]), so the entries are not
    /// attached to it. [`Self::write_raw_block`] clears it.
    pub fn set_raw_offset(&mut self, off: usize) {
        self.raw_off = Some(off as u32);
    }

    /// Write `raw_block`, a whole compressed BGZF block (header and footer included) holding
    /// `ulen` uncompressed bytes, as it is: no recompression, same order and (threaded or not)
    /// same address bookkeeping as a block this writer compressed. Any pending data is flushed
    /// first, so the block is not merged with it. Index entries pushed since the last flush
    /// (see [`Self::set_raw_offset`]) belong to this block.
    pub fn write_raw_block(&mut self, raw_block: Vec<u8>, ulen: usize) -> io::Result<()> {
        self.flush()?;
        self.raw_off = None;
        let entries = std::mem::take(&mut self.entries);
        let init = self.init.take();
        match &mut self.mode {
            Mode::Single { sink, .. } => sink.put(&raw_block, ulen, &entries, init),
            Mode::Multi { .. } => {
                let job = Job {
                    seq: self.seq,
                    data: raw_block,
                    entries,
                    init,
                    pre: Some(ulen),
                };
                self.submit_job(job)
            }
        }
    }

    /// Flush, finish the index (`sam_idx_save`), write the EOF block and flush the sink.
    pub fn finish(mut self) -> io::Result<Finished> {
        self.flush()?;
        if !self.entries.is_empty() || self.init.is_some() {
            self.emit()?;
        }
        let mut sink = match self.mode {
            Mode::Single { sink, .. } => sink,
            Mode::Multi {
                mut jobs,
                done,
                workers,
                comp_pool,
                mut sink,
                mut held,
                mut next_seq,
                mut failed,
                ..
            } => {
                jobs.take();
                for d in done {
                    held.insert(d.seq, d);
                    Self::flush_held(&mut held, &mut next_seq, &mut sink, &comp_pool, &mut failed);
                }
                for w in workers {
                    let _ = w.join();
                }
                if let Some(e) = failed {
                    return Err(e);
                }
                sink
            }
        };
        let index = sink.idx.take().map(|mut st| match st.error.take() {
            Some(e) => Err(e),
            None => {
                st.idx.finish(sink.caddr << 16);
                Ok(st.idx)
            }
        });
        sink.out.write_all(EOF_BLOCK)?;
        sink.out.flush()?;
        Ok(Finished { index })
    }
}

fn clone_io_error(e: &io::Error) -> io::Error {
    match e.raw_os_error() {
        Some(code) => io::Error::from_raw_os_error(code),
        None => io::Error::new(e.kind(), e.to_string()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Shared(Arc<Mutex<Vec<u8>>>);
    impl Write for Shared {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(b);
            Ok(b.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    fn run(threads: usize, level: i32) -> Vec<u8> {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), level, threads);
        let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 251) as u8).collect();
        for chunk in data.chunks(777) {
            w.flush_try(chunk.len()).unwrap();
            w.write(chunk).unwrap();
        }
        w.finish().unwrap();
        let out = buf.lock().unwrap().clone();
        assert_eq!(crate::index::bgzf_decompress(&out).unwrap(), data);
        out
    }

    #[test]
    fn with_extra_threads_spawns_exact_worker_count_and_matches_single_thread() {
        let baseline = run(1, -1);
        for extra in [0usize, 1, 2, 4] {
            let buf = Arc::new(Mutex::new(Vec::new()));
            let mut w =
                BgzfWriter::with_extra_threads(Box::new(Shared(Arc::clone(&buf))), -1, extra);
            match &w.mode {
                Mode::Single { .. } => assert_eq!(extra, 0),
                Mode::Multi { workers, .. } => assert_eq!(workers.len(), extra),
            }
            let data: Vec<u8> = (0..300_000u32).map(|i| (i * 7 % 251) as u8).collect();
            for chunk in data.chunks(777) {
                w.flush_try(chunk.len()).unwrap();
                w.write(chunk).unwrap();
            }
            w.finish().unwrap();
            assert_eq!(*buf.lock().unwrap(), baseline);
        }
    }

    #[test]
    fn write_error_stays_sticky_through_finish() {
        const FAKE_ERRNO: i32 = 28; // ENOSPC on Unix & Windows
        struct FailAfter(usize);
        impl Write for FailAfter {
            fn write(&mut self, b: &[u8]) -> io::Result<usize> {
                if self.0 == 0 {
                    return Err(io::Error::from_raw_os_error(FAKE_ERRNO));
                }
                let n = b.len().min(self.0);
                self.0 -= n;
                Ok(n)
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }

        let mut w = BgzfWriter::with_extra_threads(Box::new(FailAfter(32)), -1, 2);
        let chunk = vec![b'A'; BLOCK_SIZE];
        let mut saw_errno = None;
        for _ in 0..32 {
            if let Err(e) = w.write(&chunk) {
                saw_errno = e.raw_os_error();
            }
        }
        assert_eq!(
            saw_errno,
            Some(FAKE_ERRNO),
            "write error must preserve raw_os_error"
        );
        let fin_err = w
            .finish()
            .err()
            .expect("finish() must stay Err after an earlier write error");
        assert_eq!(
            fin_err.raw_os_error(),
            Some(FAKE_ERRNO),
            "finish() error must preserve raw_os_error"
        );
    }

    #[test]
    fn threads_give_identical_bytes() {
        for level in [-1, 0, 1, 9] {
            let one = run(1, level);
            assert_eq!(run(3, level), one, "level {level}");
        }
    }

    #[test]
    fn stored_copy_at_every_page_offset() {
        let src: Vec<u8> = (0..BLOCK_SIZE + 4096)
            .map(|i| (i * 31 + i / 257) as u8)
            .collect();
        let mut out = Vec::with_capacity(MAX_BLOCK_SIZE);
        for skip in 0..4096 {
            let data = &src[skip..skip + 3000 + skip % 7];
            out.clear();
            out.extend_from_slice(b"hdr");
            copy_stored(&mut out, data);
            assert_eq!(&out[..3], b"hdr");
            assert_eq!(&out[3..], data, "skip {skip}");
        }
    }

    /// 100-byte "records" whose index entries are `(0, i * 100, i * 100 + 100)`.
    fn rec(i: usize) -> Vec<u8> {
        (0..100).map(|k| ((i * 31 + k * 7) % 253) as u8).collect()
    }

    const N_RECS: usize = 5000;
    const PARAMS: IdxParams = IdxParams {
        fmt: IdxFormat::Bai,
        n_refs: 1,
        min_shift: 14,
        n_lvls: 5,
        amend: true,
    };

    fn write_rec(w: &mut BgzfWriter, i: usize) {
        w.flush_try(100).unwrap();
        w.write(&rec(i)).unwrap();
        w.push_index(0, (i * 100) as i64, (i * 100 + 100) as i64, true);
    }

    fn finish(w: BgzfWriter, buf: &Arc<Mutex<Vec<u8>>>) -> (Vec<u8>, Vec<u8>) {
        let idx = w.finish().unwrap().index.unwrap().unwrap().serialize();
        let out = buf.lock().unwrap().clone();
        (out, idx)
    }

    /// Records written the usual way, with an index: the stream and the index to compare with.
    fn plain_with_index(threads: usize) -> (Vec<u8>, Vec<u8>) {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), -1, threads);
        w.write(b"header-----").unwrap();
        w.flush().unwrap();
        w.start_index(PARAMS);
        for i in 0..N_RECS {
            write_rec(&mut w, i);
        }
        finish(w, &buf)
    }

    /// The same, but every other block of `plain` is copied as it is (with its index entries)
    /// and the others are written again.
    fn reusing(plain: &[u8], threads: usize) -> (Vec<u8>, Vec<u8>) {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), -1, threads);
        let mut blocks = RawBlockReader::new(plain, 0);
        let (_, head) = blocks.next_block().unwrap().unwrap();
        assert_eq!(head, b"header-----");
        w.write(&head).unwrap();
        w.flush().unwrap();
        w.start_index(PARAMS);
        let (mut next, mut n_blocks, mut reused) = (0, 0, 0);
        while let Some((raw, data)) = blocks.next_block().unwrap() {
            assert_eq!(data.len() % 100, 0);
            let n = data.len() / 100;
            if n_blocks % 2 == 0 {
                w.flush().unwrap();
                for k in 0..n {
                    w.set_raw_offset((k + 1) * 100);
                    let i = next + k;
                    w.push_index(0, (i * 100) as i64, (i * 100 + 100) as i64, true);
                }
                w.write_raw_block(raw, data.len()).unwrap();
                reused += 1;
            } else {
                for k in 0..n {
                    assert_eq!(data[k * 100..k * 100 + 100], rec(next + k)[..]);
                    write_rec(&mut w, next + k);
                }
            }
            next += n;
            n_blocks += 1;
        }
        assert_eq!(next, N_RECS);
        assert!(reused >= 3, "{reused} reused blocks");
        finish(w, &buf)
    }

    #[test]
    fn raw_blocks_keep_bytes_and_index() {
        for threads in [1, 3] {
            let (plain, plain_idx) = plain_with_index(threads);
            let (out, idx) = reusing(&plain, threads);
            assert_eq!(out, plain, "threads {threads}");
            assert_eq!(idx, plain_idx, "threads {threads}");
        }
    }

    #[test]
    fn raw_block_reader_threads_match_single() {
        let (plain, _) = plain_with_index(1);
        let mut one = RawBlockReader::new(&plain[..], 0);
        let mut many = RawBlockReader::with_threads(std::io::Cursor::new(plain.clone()), 0, 4);
        let mut n = 0;
        while let Some(a) = one.next_block().unwrap() {
            assert_eq!(many.next_block().unwrap(), Some(a));
            n += 1;
        }
        assert!(n > 5);
        assert!(many.next_block().unwrap().is_none());
        // A cut stream fails after the blocks before the cut, in both.
        let cut = plain[..plain.len() / 2].to_vec();
        let first = |threads: usize| {
            let mut r = RawBlockReader::with_threads(std::io::Cursor::new(cut.clone()), 0, threads);
            let mut ok = 0;
            loop {
                match r.next_block() {
                    Ok(Some(_)) => ok += 1,
                    Ok(None) => return (ok, None),
                    Err(e) => return (ok, Some(e.to_string())),
                }
            }
        };
        let (ok, err) = first(1);
        assert!(ok > 0);
        assert_eq!(first(4), (ok, err));
    }
}
