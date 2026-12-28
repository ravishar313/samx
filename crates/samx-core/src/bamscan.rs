//! Raw BAM scanning for the statistics commands: BGZF blocks are read by one thread, inflated by
//! `-@` worker threads in whole batches, and the records are parsed in place from the inflated
//! bytes (no per-record copy, no `RecordBuf`). Batches are consumed strictly in file order.
//!
//! Errors are all-or-nothing for these commands (samtools prints nothing when reading fails), so
//! the scanner only reports that the stream failed, with htslib-style text for the first error.

use std::io::{self, Read};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use crate::index::bgzf::{BgzfError, MAX_BLOCK_SIZE, inflate_block, read_raw_block};
use crate::index::deflate::Decompressor;
use crate::index::records::{BamRecords, ByteSource, Rec};

/// Blocks per batch (about 1 MB inflated).
const BATCH_BLOCKS: usize = 16;
const BATCH_BYTES: usize = BATCH_BLOCKS * MAX_BLOCK_SIZE;

/// Recycled buffers, so batches don't allocate and zero a megabyte each.
#[derive(Default)]
struct Pool(Mutex<Vec<Vec<u8>>>);

impl Pool {
    fn get(&self) -> Vec<u8> {
        self.0
            .lock()
            .ok()
            .and_then(|mut v| v.pop())
            .unwrap_or_else(|| vec![0u8; BATCH_BYTES])
    }

    fn put(&self, v: Vec<u8>) {
        if let Ok(mut p) = self.0.lock()
            && p.len() < 256
        {
            p.push(v);
        }
    }
}

/// Inflated bytes `buf[..len]` of up to [`BATCH_BLOCKS`] consecutive blocks.
struct Batch {
    buf: Vec<u8>,
    len: usize,
    /// Whether the last BGZF block in this batch inflated to 0 bytes (an EOF marker).
    last_empty: bool,
}

type Done = io::Result<Batch>;

struct Job {
    raw: Vec<u8>,
    lens: Vec<usize>,
    start: u64,
    reply: mpsc::SyncSender<Done>,
}

enum Msg {
    Batch(mpsc::Receiver<Done>),
    Err(io::Error),
}

/// Inflate the blocks of `raw` (lengths `lens`, the first at compressed offset `start`) into one
/// batch.
fn inflate_batch(
    decomp: &mut Decompressor,
    raw: &[u8],
    lens: &[usize],
    start: u64,
    mut out: Vec<u8>,
) -> Done {
    let (mut off, mut total) = (0usize, 0usize);
    let mut address = start;
    let mut last_empty = false;
    for &l in lens {
        let n = inflate_block(
            decomp,
            &raw[off..off + l],
            &mut out[total..total + MAX_BLOCK_SIZE],
            address,
        )?;
        last_empty = n == 0;
        total += n;
        off += l;
        address += l as u64;
    }
    Ok(Batch {
        buf: out,
        len: total,
        last_empty,
    })
}

type JobQueue = Arc<Mutex<mpsc::Receiver<Job>>>;

fn run_job(decomp: &mut Decompressor, job: Job, raw_pool: &Pool, out_pool: &Pool) {
    let res = inflate_batch(decomp, &job.raw, &job.lens, job.start, out_pool.get());
    raw_pool.put(job.raw);
    let _ = job.reply.send(res);
}

fn worker(jobs: &JobQueue, raw_pool: &Pool, out_pool: &Pool) {
    let mut decomp = Decompressor::new();
    loop {
        let job = match jobs.lock() {
            Ok(g) => g.recv(),
            Err(_) => return,
        };
        let Ok(job) = job else { return };
        run_job(&mut decomp, job, raw_pool, out_pool);
    }
}

/// Wait for a batch's result, inflating queued batches on this thread meanwhile. A worker
/// waiting for work holds the queue's lock, so a failed `try_lock` means nothing is queued.
fn recv_helping(
    reply: &mpsc::Receiver<Done>,
    jobs: &JobQueue,
    decomp: &mut Decompressor,
    raw_pool: &Pool,
    out_pool: &Pool,
) -> Result<Done, mpsc::RecvError> {
    loop {
        match reply.try_recv() {
            Ok(done) => return Ok(done),
            Err(mpsc::TryRecvError::Disconnected) => return Err(mpsc::RecvError),
            Err(mpsc::TryRecvError::Empty) => {}
        }
        let job = match jobs.try_lock() {
            Ok(g) => g.try_recv().ok(),
            Err(_) => None,
        };
        match job {
            Some(job) => run_job(decomp, job, raw_pool, out_pool),
            None => return reply.recv(),
        }
    }
}

/// Reads raw blocks in order and queues them; the receiver of every batch's result goes to the
/// consumer in the same order.
fn reader(
    mut inner: Box<dyn Read + Send>,
    mut pos: u64,
    jobs: &mpsc::Sender<Job>,
    ordered: &mpsc::SyncSender<Msg>,
    raw_pool: &Pool,
) {
    loop {
        let mut raw = raw_pool.get();
        let mut lens = Vec::with_capacity(BATCH_BLOCKS);
        let start = pos;
        let mut off = 0;
        let mut ended = false;
        let mut error = None;
        while lens.len() < BATCH_BLOCKS {
            match read_raw_block(&mut inner, pos, &mut raw[off..off + MAX_BLOCK_SIZE]) {
                Ok(0) => {
                    ended = true;
                    break;
                }
                Ok(n) => {
                    lens.push(n);
                    off += n;
                    pos += n as u64;
                }
                Err(e) => {
                    error = Some(e);
                    break;
                }
            }
        }
        if !lens.is_empty() {
            let (tx, rx) = mpsc::sync_channel(1);
            if jobs
                .send(Job {
                    raw,
                    lens,
                    start,
                    reply: tx,
                })
                .is_err()
                || ordered.send(Msg::Batch(rx)).is_err()
            {
                return;
            }
        }
        if let Some(e) = error {
            let _ = ordered.send(Msg::Err(e));
            return;
        }
        if ended {
            return;
        }
    }
}

enum Source {
    /// Not started: nothing is read or spawned until the first batch beyond the first block is
    /// needed (so a command that stops after the header costs nothing).
    Pending {
        inner: Box<dyn Read + Send>,
        pos: u64,
        threads: usize,
    },
    Done,
    Inline {
        inner: Box<dyn Read + Send>,
        pos: u64,
        decomp: Box<Decompressor>,
        raw: Vec<u8>,
    },
    Threaded {
        ordered: mpsc::Receiver<Msg>,
        /// The workers' queue: the consumer inflates a queued batch itself instead of sleeping
        /// until its own is ready.
        jobs: JobQueue,
        raw_pool: Arc<Pool>,
        decomp: Box<Decompressor>,
    },
}

/// A BAM stream after its first block: header and record access over inflated batches.
pub struct BamScanner {
    src: Source,
    /// Batch being consumed and the read offset in it.
    cur: Option<Batch>,
    off: usize,
    out_pool: Arc<Pool>,
    /// Blocks are inflated by a thread pool (`-@`): htslib logs failures differently.
    mt: bool,
    /// Whether the most recently inflated BGZF block was empty (an EOF marker).
    last_block_empty: bool,
    /// Remote stream EOF verifier (checked when reaching physical end-of-stream).
    remote_eof: Option<crate::hts_log::RemoteEof>,
    /// Whether the remote EOF check has already run.
    remote_eof_checked: bool,
}

impl BamScanner {
    /// `inner` is positioned after the first block, `pos` compressed bytes into the file, and
    /// `first` is that block inflated. `threads` is `-@` (0 inflates on the calling thread).
    pub fn new(inner: Box<dyn Read + Send>, pos: u64, mut first: Vec<u8>, threads: usize) -> Self {
        let len = first.len();
        // Buffers recycle into the pool, which hands them out at full batch size.
        first.resize(BATCH_BYTES, 0);
        Self {
            src: Source::Pending {
                inner,
                pos,
                threads,
            },
            cur: Some(Batch {
                buf: first,
                len,
                last_empty: len == 0,
            }),
            off: 0,
            out_pool: Arc::new(Pool::default()),
            mt: false,
            last_block_empty: len == 0,
            remote_eof: None,
            remote_eof_checked: false,
        }
    }

    /// Whether htslib has a thread pool on this input: its BGZF failure messages differ.
    pub fn set_mt(&mut self, mt: bool) {
        self.mt = mt;
    }

    /// Attach a remote EOF verifier checked when this scanner reaches physical end-of-stream.
    pub fn set_remote_eof(&mut self, remote_eof: Option<crate::hts_log::RemoteEof>) {
        self.remote_eof = remote_eof;
    }

    fn finish_eof(&mut self) -> io::Result<()> {
        self.src = Source::Done;
        if !self.remote_eof_checked
            && !self.last_block_empty
            && let Some(re) = self.remote_eof.as_ref()
        {
            self.remote_eof_checked = true;
            crate::hts_log::check_remote_missing_eof(re, false)?;
        }
        Ok(())
    }

    /// Spawn the reader and workers (or set up inline inflation).
    fn start(&mut self) {
        if !matches!(self.src, Source::Pending { .. }) {
            return;
        }
        let Source::Pending {
            inner,
            pos,
            threads,
        } = std::mem::replace(&mut self.src, Source::Done)
        else {
            return;
        };
        self.src = if threads == 0 {
            Source::Inline {
                inner,
                pos,
                decomp: Box::new(Decompressor::new()),
                raw: vec![0u8; MAX_BLOCK_SIZE],
            }
        } else {
            let threads = threads.min(64);
            let raw_pool = Arc::new(Pool::default());
            let (jtx, jrx) = mpsc::channel::<Job>();
            let jobs: JobQueue = Arc::new(Mutex::new(jrx));
            for i in 0..threads {
                let jobs = Arc::clone(&jobs);
                let (rp, op) = (Arc::clone(&raw_pool), Arc::clone(&self.out_pool));
                let _ = thread::Builder::new()
                    .name(format!("bam-inflate-{i}"))
                    .spawn(move || worker(&jobs, &rp, &op));
            }
            let (otx, orx) = mpsc::sync_channel::<Msg>(threads * 2);
            let _ = thread::Builder::new().name("bam-read".into()).spawn({
                let raw_pool = Arc::clone(&raw_pool);
                move || reader(inner, pos, &jtx, &otx, &raw_pool)
            });
            Source::Threaded {
                ordered: orx,
                jobs,
                raw_pool,
                decomp: Box::new(Decompressor::new()),
            }
        };
    }

    /// The next inflated batch, `None` at EOF.
    fn next_batch(&mut self) -> io::Result<Option<Batch>> {
        self.start();
        let res = match &mut self.src {
            Source::Pending { .. } | Source::Done => return Ok(None),
            Source::Threaded {
                ordered,
                jobs,
                raw_pool,
                decomp,
            } => match ordered.recv() {
                Ok(Msg::Batch(r)) => match recv_helping(&r, jobs, decomp, raw_pool, &self.out_pool)
                {
                    Ok(done) => done.map(Some),
                    Err(_) => Err(io::Error::other("BGZF worker thread failed")),
                },
                Ok(Msg::Err(e)) => Err(e),
                Err(_) => Ok(None),
            },
            Source::Inline {
                inner,
                pos,
                decomp,
                raw,
            } => {
                let mut out = self.out_pool.get();
                let mut total = 0;
                let mut blocks = 0;
                let mut last_empty = false;
                while blocks < BATCH_BLOCKS {
                    let n = read_raw_block(inner, *pos, &mut raw[..])?;
                    if n == 0 {
                        break;
                    }
                    let c = inflate_block(
                        decomp,
                        &raw[..n],
                        &mut out[total..total + MAX_BLOCK_SIZE],
                        *pos,
                    )?;
                    last_empty = c == 0;
                    *pos += n as u64;
                    total += c;
                    blocks += 1;
                }
                if blocks == 0 {
                    self.out_pool.put(out);
                    Ok(None)
                } else {
                    Ok(Some(Batch {
                        buf: out,
                        len: total,
                        last_empty,
                    }))
                }
            }
        }?;
        match res {
            Some(batch) => {
                self.last_block_empty = batch.last_empty;
                Ok(Some(batch))
            }
            None => {
                self.finish_eof()?;
                Ok(None)
            }
        }
    }

    /// Make sure unread bytes are available in `cur`; `false` at EOF.
    fn fill(&mut self) -> io::Result<bool> {
        loop {
            if let Some(b) = &self.cur {
                if self.off < b.len {
                    return Ok(true);
                }
                if let Some(b) = self.cur.take() {
                    self.out_pool.put(b.buf);
                }
                self.off = 0;
            }
            match self.next_batch()? {
                Some(b) => self.cur = Some(b),
                None => return Ok(false),
            }
        }
    }

    /// Visit every record in file order; `f` returns `false` to stop. `Err` is a read or format
    /// failure (some record before it may already have been visited).
    pub fn scan<F: FnMut(&Rec) -> bool>(
        &mut self,
        records: &BamRecords,
        mut f: F,
    ) -> Result<(), String> {
        self.scan_raw(records, |rec, _| Ok(f(rec)))
    }

    /// [`Self::scan`] that also hands `f` each record's bytes as stored (`block_size`
    /// included); `f` may fail the scan with a message.
    pub fn scan_raw<F: FnMut(&Rec, &[u8]) -> Result<bool, String>>(
        &mut self,
        records: &BamRecords,
        mut f: F,
    ) -> Result<(), String> {
        let mut rec = Rec::default();
        let mut carry: Vec<u8> = Vec::new();
        loop {
            let mt = self.mt;
            let filled = self.fill().map_err(|e| {
                let (done, want) = bam_read1_call(&carry);
                BgzfError::seal(e, mt, done, want).to_string()
            })?;
            if !filled {
                return if carry.is_empty() {
                    Ok(())
                } else {
                    Err("[E::bam_read1] Truncated BAM record".into())
                };
            }
            let Some(batch) = self.cur.take() else {
                continue;
            };
            let data = &batch.buf[self.off..batch.len];
            let mut at = 0;
            // Finish a record that started in an earlier batch.
            while !carry.is_empty() && at < data.len() {
                let total = if carry.len() < 4 {
                    4
                } else {
                    let block_len = i32::from_le_bytes([carry[0], carry[1], carry[2], carry[3]]);
                    if block_len < 32 {
                        return Err("[E::bam_read1] Corrupted BAM record".into());
                    }
                    4 + block_len as usize
                };
                let take = (total - carry.len()).min(data.len() - at);
                carry.extend_from_slice(&data[at..at + take]);
                at += take;
                if carry.len() >= 4 && records.parse_slice(&carry, &mut rec)?.is_some() {
                    let more = f(&rec, &carry)?;
                    carry.clear();
                    if !more {
                        return Ok(());
                    }
                }
            }
            if carry.is_empty() {
                loop {
                    match records.parse_slice(&data[at..], &mut rec)? {
                        Some(n) => {
                            let more = f(&rec, &data[at..at + n])?;
                            at += n;
                            if !more {
                                return Ok(());
                            }
                        }
                        None => {
                            carry.extend_from_slice(&data[at..]);
                            break;
                        }
                    }
                }
            }
            self.off = batch.len;
            self.cur = Some(batch);
        }
    }
}

/// The `bgzf_read` call of `bam_read1` that a record cut off after `carry` bytes (its 4-byte
/// length included) was in the middle of: how many of its bytes had arrived, and how many it
/// asked for (the length word, the 32 core bytes, the name, then the rest).
fn bam_read1_call(carry: &[u8]) -> (usize, usize) {
    let n = carry.len();
    if n < 4 {
        return (n, 4);
    }
    if n < 36 {
        return (n - 4, 32);
    }
    let block_len = i32::from_le_bytes([carry[0], carry[1], carry[2], carry[3]]).max(0) as usize;
    let l_qname = carry[12] as usize;
    if n < 36 + l_qname {
        return (n - 36, l_qname);
    }
    (n - 36 - l_qname, block_len.saturating_sub(32 + l_qname))
}

impl ByteSource for BamScanner {
    fn read_bytes(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut done = 0;
        let (mt, want) = (self.mt, buf.len());
        while done < buf.len() {
            if !self
                .fill()
                .map_err(|e| BgzfError::seal(e, mt, done, want))?
            {
                break;
            }
            let Some(b) = &self.cur else { break };
            let n = (buf.len() - done).min(b.len - self.off);
            buf[done..done + n].copy_from_slice(&b.buf[self.off..self.off + n]);
            self.off += n;
            done += n;
        }
        Ok(done)
    }

    fn skip_bytes(&mut self, mut n: u64) -> io::Result<u64> {
        let mut done = 0;
        let (mt, want) = (self.mt, n as usize);
        while n > 0 {
            if !self
                .fill()
                .map_err(|e| BgzfError::seal(e, mt, done as usize, want))?
            {
                break;
            }
            let Some(b) = &self.cur else { break };
            let k = n.min((b.len - self.off) as u64) as usize;
            self.off += k;
            n -= k as u64;
            done += k as u64;
        }
        Ok(done)
    }
}
