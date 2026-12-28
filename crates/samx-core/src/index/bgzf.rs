//! BGZF reading and writing with htslib's exact semantics.
//!
//! * [`Reader`] reports `bgzf_tell` virtual offsets the way htslib does: when a read ends exactly
//!   at the end of a block the offset moves to the start of the next block, empty blocks are
//!   skipped, and reaching EOF leaves the offset where the last data ended. Index chunk
//!   boundaries are these offsets, so they must match.
//! * [`compress`] writes BGZF the way `bgzf_write` + `bgzf_close` do in a single thread with
//!   htslib's default level (6, which htslib maps to libdeflate level 7).

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::io::{self, BufRead, Read, Seek, SeekFrom};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use super::deflate::{Compressor, Decompressor, crc32};

pub const BLOCK_HEADER_LENGTH: usize = 18;
const BLOCK_FOOTER_LENGTH: usize = 8;
/// `BGZF_MAX_BLOCK_SIZE`
pub(crate) const MAX_BLOCK_SIZE: usize = 0x10000;
/// `BGZF_BLOCK_SIZE`: uncompressed bytes per written block.
const BLOCK_SIZE: usize = 0xff00;
/// Upper bound on inflate threads; more only costs memory.
const MAX_THREADS: i32 = 64;
const MAGIC: &[u8; 16] = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00";
pub const EOF_BLOCK: &[u8; 28] = b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00";

/// htslib `check_header`: `Some(true)` for a BGZF block header, `Some(false)` for plain gzip,
/// `None` when not gzip at all.
pub fn check_header(h: &[u8]) -> Option<bool> {
    if h.len() < 3 || h[0] != 31 || h[1] != 139 || h[2] != 8 {
        return None;
    }
    Some(
        h.len() >= BLOCK_HEADER_LENGTH
            && h[3] & 4 != 0
            && u16::from_le_bytes([h[10], h[11]]) == 6
            && h[12] == b'B'
            && h[13] == b'C'
            && u16::from_le_bytes([h[14], h[15]]) == 2,
    )
}

fn bgzf_err(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// `BGZF_ERR_*` flags of htslib's `bgzf.h`.
pub mod errcode {
    pub const ZLIB: u32 = 1;
    pub const HEADER: u32 = 2;
    pub const IO: u32 = 4;
    pub const CRC: u32 = 32;
}

/// A BGZF failure as htslib logs it. `bgzf_read_block` and `bgzf_uncompress` print the first
/// lines; `bgzf_read` (the caller's read) then closes with `Read block operation failed with
/// error N after X of Y bytes`, N being the handle's accumulated error flags. With a thread pool
/// (`-@`) the lines differ: decoding runs in the pool, whose failures surface as `BGZF decode
/// jobs returned error` (a failure of the block reader itself, truncation or a bad header, is
/// silent and leaves only the IO flag).
#[derive(Debug, Clone)]
pub struct BgzfError {
    st: Vec<String>,
    mt: Vec<String>,
    st_code: u32,
    mt_code: u32,
    sealed: Option<String>,
}

impl BgzfError {
    fn wrap(st: Vec<String>, mt: Vec<String>, st_code: u32, mt_code: u32) -> io::Error {
        io::Error::new(
            io::ErrorKind::InvalidData,
            Self {
                st,
                mt,
                st_code,
                mt_code,
                sealed: None,
            },
        )
    }

    /// The error of `e`, if it is one made here.
    pub fn of(e: &io::Error) -> Option<&BgzfError> {
        e.get_ref().and_then(|i| i.downcast_ref::<BgzfError>())
    }

    /// `e` with the closing `bgzf_read` line for a read of `want` bytes that got `done`
    /// (a no-op for other errors and for one already sealed).
    pub fn seal(e: io::Error, mt: bool, done: usize, want: usize) -> io::Error {
        let Some(b) = Self::of(&e) else { return e };
        if b.sealed.is_some() {
            return e;
        }
        let (lines, code) = if mt {
            (&b.mt, b.mt_code)
        } else {
            (&b.st, b.st_code)
        };
        let mut text = lines.join("\n");
        if !text.is_empty() {
            text.push('\n');
        }
        text.push_str(&format!(
            "[E::bgzf_read] Read block operation failed with error {code} after {done} of {want} bytes"
        ));
        io::Error::new(
            io::ErrorKind::InvalidData,
            Self {
                st: Vec::new(),
                mt: Vec::new(),
                st_code: code,
                mt_code: code,
                sealed: Some(text),
            },
        )
    }
}

impl std::fmt::Display for BgzfError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.sealed {
            Some(t) => f.write_str(t),
            None => f.write_str(&self.st.join("\n")),
        }
    }
}

impl std::error::Error for BgzfError {}

/// Read until `buf` is full or EOF; returns the count.
pub fn read_full<R: Read>(r: &mut R, buf: &mut [u8]) -> io::Result<usize> {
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

/// Read one raw BGZF block that starts at compressed offset `address` into `out`; returns its
/// length, or 0 at a clean EOF. Errors match `bgzf_read_block`.
pub(crate) fn read_raw_block<R: Read>(
    r: &mut R,
    address: u64,
    out: &mut [u8],
) -> io::Result<usize> {
    let mut header = [0u8; BLOCK_HEADER_LENGTH];
    let count = read_full(r, &mut header)?;
    if count == 0 {
        return Ok(0);
    }
    if count != BLOCK_HEADER_LENGTH || check_header(&header) != Some(true) {
        let what = if count == BLOCK_HEADER_LENGTH && check_header(&header).is_none() {
            "Invalid"
        } else if count == BLOCK_HEADER_LENGTH {
            "Non-BGZF (plain gzip)"
        } else {
            "Failed to read"
        };
        let line = format!("[E::bgzf_read_block] {what} BGZF header at offset {address}");
        return Err(BgzfError::wrap(
            vec![line],
            Vec::new(),
            errcode::HEADER,
            errcode::IO,
        ));
    }
    let block_length = u16::from_le_bytes([header[16], header[17]]) as usize + 1;
    if block_length < BLOCK_HEADER_LENGTH {
        return Err(BgzfError::wrap(
            vec![format!(
                "[E::bgzf_read_block] Invalid BGZF block length at offset {address}"
            )],
            Vec::new(),
            errcode::HEADER,
            errcode::IO,
        ));
    }
    out[..BLOCK_HEADER_LENGTH].copy_from_slice(&header);
    let remaining = block_length - BLOCK_HEADER_LENGTH;
    let got = read_full(r, &mut out[BLOCK_HEADER_LENGTH..block_length])?;
    if got != remaining {
        return Err(BgzfError::wrap(
            vec![format!(
                "[E::bgzf_read_block] Failed to read BGZF block data at offset \
                 {address} expected {remaining} bytes; hread returned {got}"
            )],
            Vec::new(),
            errcode::IO,
            errcode::IO,
        ));
    }
    Ok(block_length)
}

/// Inflate a whole raw block (header included) into `out` and check its CRC; returns the
/// uncompressed length.
pub(crate) fn inflate_block(
    decomp: &mut Decompressor,
    block: &[u8],
    out: &mut [u8],
    address: u64,
) -> io::Result<usize> {
    // As in htslib the CRC is read 8 bytes before the end even for a (bogus) block shorter than
    // header + footer; `read_raw_block` guarantees at least the 18 header bytes.
    let n = block.len();
    let expected_crc = u32::from_le_bytes([block[n - 8], block[n - 7], block[n - 6], block[n - 5]]);
    let count = match decomp.deflate_decompress(&block[BLOCK_HEADER_LENGTH..n], out) {
        Ok(count) => count,
        Err(code) => {
            let line = format!("[E::bgzf_uncompress] Inflate operation failed: {code}");
            return Err(BgzfError::wrap(
                vec![line.clone()],
                vec![
                    line,
                    format!(
                        "[E::bgzf_read_block] BGZF decode jobs returned error 1 for block offset {address}"
                    ),
                ],
                errcode::ZLIB,
                errcode::ZLIB,
            ));
        }
    };
    if crc32(&out[..count]) != expected_crc {
        let line = "[E::bgzf_uncompress] CRC32 checksum mismatch".to_string();
        return Err(BgzfError::wrap(
            vec![line.clone()],
            vec![
                line,
                format!(
                    "[E::bgzf_read_block] BGZF decode jobs returned error 1 for block offset {address}"
                ),
            ],
            errcode::ZLIB | errcode::CRC,
            errcode::ZLIB,
        ));
    }
    Ok(count)
}

/// A block-sized buffer (compressed or inflated), recycled through [`Pool`].
type Buf = Box<[u8; MAX_BLOCK_SIZE]>;

fn new_buf() -> Buf {
    // `vec!` of zeros is a calloc: the pages are zeroed lazily, not written here.
    vec![0u8; MAX_BLOCK_SIZE]
        .into_boxed_slice()
        .try_into()
        .expect("MAX_BLOCK_SIZE bytes")
}

/// Buffers shared by the reading thread and the inflate workers, so the threaded reader neither
/// allocates nor copies whole blocks: compressed blocks are read straight into a pooled buffer,
/// and an inflated block is swapped into the reader rather than copied. The free list is capped
/// so bursts of read-ahead never leave unbounded idle 64 KiB buffers allocated.
#[derive(Clone)]
struct Pool {
    free: Arc<Mutex<Vec<Buf>>>,
    max: usize,
}

impl Pool {
    fn new(max: usize) -> Self {
        Self {
            free: Arc::new(Mutex::new(Vec::new())),
            max,
        }
    }

    fn get(&self) -> Buf {
        self.free
            .lock()
            .ok()
            .and_then(|mut v| v.pop())
            .unwrap_or_else(new_buf)
    }

    fn put(&self, b: Buf) {
        if let Ok(mut v) = self.free.lock()
            && v.len() < self.max
        {
            v.push(b);
        }
    }
}

/// One decoded block, or how the stream ended, in file order.
enum Item {
    /// `data[..len]` is the block's content.
    Block {
        start: u64,
        end: u64,
        data: Buf,
        len: usize,
    },
    Eof,
    Err(io::Error),
}

/// Raw blocks (address, buffer, length) and where to send them inflated.
type Job = (Vec<(u64, Buf, usize)>, mpsc::Sender<Vec<Item>>);

/// Blocks per job handed to a worker.
const BATCH_BLOCKS: usize = 16;

/// What the read-ahead thread sends, in file order: a batch being inflated, then how the raw
/// stream ended.
enum Ordered {
    Batch(mpsc::Receiver<Vec<Item>>),
    Tail(Item),
}

/// Parallel inflation for `-@`: raw blocks are read in order and handed in batches to worker
/// threads; decoded batches are consumed strictly in file order, so offsets and the first error
/// reported are the same as on the single-threaded path. The raw blocks are read either by the
/// caller's thread ([`Self::next_item`] is given the stream) or, as htslib does, by a read-ahead
/// thread that owns the stream ([`Self::spawn_reader`]).
struct Pipeline<R> {
    jobs: Option<mpsc::Sender<Job>>,
    workers: Vec<thread::JoinHandle<()>>,
    inflight: VecDeque<mpsc::Receiver<Vec<Item>>>,
    ready: VecDeque<Item>,
    /// How the raw stream ended (EOF or a read error), delivered after every pending batch.
    tail: Option<Item>,
    raw_done: bool,
    raw_pos: u64,
    max_inflight: usize,
    pool: Pool,
    /// Read-ahead mode: batches in file order from the read-ahead thread, which returns the
    /// stream when it stops.
    ordered: Option<mpsc::Receiver<Ordered>>,
    reader: Option<thread::JoinHandle<R>>,
    /// The workers' job queue and a decompressor for the consuming thread, which inflates
    /// queued batches itself while the batch it needs is not ready ([`recv_helping`]).
    job_rx: Arc<Mutex<mpsc::Receiver<Job>>>,
    decomp: Decompressor,
}

impl<R: Read> Pipeline<R> {
    fn new(threads: usize) -> Option<Self> {
        let (tx, rx) = mpsc::channel::<Job>();
        let rx = Arc::new(Mutex::new(rx));
        let max_pooled = ((threads * 2 + 2) * BATCH_BLOCKS).min(64);
        let pool = Pool::new(max_pooled);
        let workers: Vec<_> = (0..threads)
            .filter_map(|i| {
                let rx = Arc::clone(&rx);
                let pool = pool.clone();
                thread::Builder::new()
                    .name(format!("bgzf-inflate-{i}"))
                    .spawn(move || worker(&rx, &pool))
                    .ok()
            })
            .collect();
        if workers.is_empty() {
            return None;
        }
        let max_inflight = (workers.len() * 2).min(32);
        Some(Self {
            jobs: Some(tx),
            workers,
            inflight: VecDeque::new(),
            ready: VecDeque::new(),
            tail: None,
            raw_done: false,
            raw_pos: 0,
            max_inflight,
            pool,
            ordered: None,
            reader: None,
            job_rx: rx,
            decomp: Decompressor::new(),
        })
    }

    /// Hand `inner` (positioned at compressed offset `raw_pos`) to a read-ahead thread. `Err`
    /// gives the stream back when the thread cannot be started.
    fn spawn_reader(&mut self, inner: R, raw_pos: u64) -> Result<(), R>
    where
        R: Send + 'static,
    {
        let Some(jobs) = self.jobs.clone() else {
            return Err(inner);
        };
        let pool = self.pool.clone();
        let (otx, orx) = mpsc::sync_channel::<Ordered>(self.max_inflight);
        // The stream goes through a slot so it can be taken back if the spawn fails.
        let slot = Arc::new(Mutex::new(Some(inner)));
        let thread_slot = Arc::clone(&slot);
        let spawned = thread::Builder::new()
            .name("bgzf-read".into())
            .spawn(move || {
                let mut inner = thread_slot
                    .lock()
                    .ok()
                    .and_then(|mut s| s.take())
                    .expect("stream handed to the read-ahead thread");
                read_ahead(&mut inner, raw_pos, &jobs, &otx, &pool);
                inner
            });
        match spawned {
            Ok(handle) => {
                self.jobs = None; // the read-ahead thread holds the job queue now
                self.ordered = Some(orx);
                self.reader = Some(handle);
                Ok(())
            }
            Err(_) => Err(slot
                .lock()
                .ok()
                .and_then(|mut s| s.take())
                .expect("stream not taken by a thread that never started")),
        }
    }

    /// Before a seek throws the read-ahead away: keep the blocks already inflated, which the
    /// next region most likely reads.
    fn harvest(&mut self, cache: &mut BlockCache) {
        fn keep(cache: &mut BlockCache, items: impl IntoIterator<Item = Item>) -> bool {
            for item in items {
                match item {
                    Item::Block {
                        start,
                        end,
                        data,
                        len,
                    } => {
                        if len > 0 {
                            cache.put((start, len, end), data);
                        }
                    }
                    _ => return false,
                }
            }
            true
        }
        if !keep(cache, self.ready.drain(..)) {
            return;
        }
        // Batches no worker has started are dropped (an idle worker holds the lock: then the
        // queue is empty). The workers finish the ones they have started before they exit, so
        // waiting for those costs nothing more.
        while let Ok(q) = self.job_rx.try_lock() {
            if q.try_recv().is_err() {
                break;
            }
        }
        let wait = self.ordered.is_none();
        while let Some(rx) = self.inflight.pop_front() {
            let got = if wait {
                rx.recv().ok()
            } else {
                rx.try_recv().ok()
            };
            if let Some(items) = got
                && !keep(cache, items)
            {
                return;
            }
        }
        if let Some(ordered) = &self.ordered {
            while let Ok(Ordered::Batch(rx)) = ordered.try_recv() {
                match rx.try_recv() {
                    Ok(items) => {
                        if !keep(cache, items) {
                            return;
                        }
                    }
                    Err(_) => return,
                }
            }
        }
    }

    /// Stop the read-ahead thread (if any) and take its stream back.
    fn stop_reader(&mut self) -> Option<R> {
        self.ordered = None; // its next send fails, so it stops
        self.reader.take().and_then(|h| h.join().ok())
    }

    fn submit(&mut self, inner: &mut R) {
        let mut blocks = Vec::with_capacity(BATCH_BLOCKS);
        while blocks.len() < BATCH_BLOCKS {
            let mut buf = self.pool.get();
            match read_raw_block(inner, self.raw_pos, &mut buf[..]) {
                Ok(0) => {
                    self.pool.put(buf);
                    self.raw_done = true;
                    self.tail = Some(Item::Eof);
                    break;
                }
                Ok(n) => {
                    blocks.push((self.raw_pos, buf, n));
                    self.raw_pos += n as u64;
                }
                Err(e) => {
                    self.pool.put(buf);
                    self.raw_done = true;
                    self.tail = Some(Item::Err(e));
                    break;
                }
            }
        }
        if blocks.is_empty() {
            return;
        }
        let (tx, rx) = mpsc::channel();
        let sent = self
            .jobs
            .as_ref()
            .is_some_and(|j| j.send((blocks, tx)).is_ok());
        if sent {
            self.inflight.push_back(rx);
        } else {
            self.raw_done = true;
            self.tail = Some(Item::Err(io::Error::other("BGZF worker threads stopped")));
        }
    }

    /// The next block or end of stream; `inner` is the stream unless a read-ahead thread owns it.
    fn next_item(&mut self, inner: Option<&mut R>) -> Item {
        if let Some(ordered) = &self.ordered {
            loop {
                if let Some(item) = self.ready.pop_front() {
                    return item;
                }
                if self.raw_done {
                    return self.tail.take().unwrap_or(Item::Eof);
                }
                match ordered.recv() {
                    Ok(Ordered::Batch(rx)) => {
                        match recv_helping(&rx, &self.job_rx, &mut self.decomp, &self.pool) {
                            Ok(items) => self.ready.extend(items),
                            Err(_) => {
                                return Item::Err(io::Error::other("BGZF worker thread failed"));
                            }
                        }
                    }
                    Ok(Ordered::Tail(item)) => {
                        self.raw_done = true;
                        self.tail = Some(item);
                    }
                    Err(_) => {
                        self.raw_done = true;
                        self.tail = Some(Item::Err(io::Error::other("BGZF read thread failed")));
                    }
                }
            }
        }
        let Some(inner) = inner else {
            return Item::Err(io::Error::other("BGZF stream unavailable"));
        };
        loop {
            if let Some(item) = self.ready.pop_front() {
                return item;
            }
            while !self.raw_done && self.inflight.len() < self.max_inflight {
                self.submit(inner);
            }
            if let Some(rx) = self.inflight.pop_front() {
                match recv_helping(&rx, &self.job_rx, &mut self.decomp, &self.pool) {
                    Ok(items) => self.ready.extend(items),
                    Err(_) => return Item::Err(io::Error::other("BGZF worker thread failed")),
                }
                continue;
            }
            return self.tail.take().unwrap_or(Item::Eof);
        }
    }
}

fn worker(rx: &Mutex<mpsc::Receiver<Job>>, pool: &Pool) {
    let mut decomp = Decompressor::new();
    loop {
        let job = match rx.lock() {
            Ok(guard) => guard.recv(),
            Err(_) => return,
        };
        let Ok(job) = job else { return };
        run_job(&mut decomp, job, pool);
    }
}

/// Inflate one batch and send it to whoever waits for it.
fn run_job(decomp: &mut Decompressor, (blocks, reply): Job, pool: &Pool) {
    let mut items = Vec::with_capacity(blocks.len());
    let mut blocks = blocks.into_iter();
    for (start, raw, n) in blocks.by_ref() {
        let mut data = pool.get();
        let r = inflate_block(decomp, &raw[..n], &mut data[..], start);
        pool.put(raw);
        match r {
            Ok(len) => {
                let end = start + n as u64;
                items.push(Item::Block {
                    start,
                    end,
                    data,
                    len,
                });
            }
            Err(e) => {
                pool.put(data);
                items.push(Item::Err(e));
                break;
            }
        }
    }
    for (_, raw, _) in blocks {
        pool.put(raw);
    }
    let _ = reply.send(items);
}

/// Wait for a batch. While it is not ready and every worker is busy, the calling thread inflates
/// queued batches itself instead of sleeping. An idle worker holds the queue's lock while it
/// waits, so a failed `try_lock` means there is nothing to take.
fn recv_helping(
    rx: &mpsc::Receiver<Vec<Item>>,
    jobs: &Mutex<mpsc::Receiver<Job>>,
    decomp: &mut Decompressor,
    pool: &Pool,
) -> Result<Vec<Item>, mpsc::RecvError> {
    loop {
        match rx.try_recv() {
            Ok(items) => return Ok(items),
            Err(mpsc::TryRecvError::Disconnected) => return Err(mpsc::RecvError),
            Err(mpsc::TryRecvError::Empty) => {}
        }
        let job = jobs.try_lock().ok().and_then(|q| q.try_recv().ok());
        match job {
            Some(job) => run_job(decomp, job, pool),
            None => return rx.recv(),
        }
    }
}

/// The read-ahead thread: raw blocks from `inner` in batches to the workers, each batch's reply
/// channel (then how the stream ended) to the consumer in file order. Stops when the consumer
/// goes away.
fn read_ahead<R: Read>(
    inner: &mut R,
    mut pos: u64,
    jobs: &mpsc::Sender<Job>,
    ordered: &mpsc::SyncSender<Ordered>,
    pool: &Pool,
) {
    loop {
        let mut blocks = Vec::with_capacity(BATCH_BLOCKS);
        let mut tail = None;
        while blocks.len() < BATCH_BLOCKS {
            let mut buf = pool.get();
            match read_raw_block(inner, pos, &mut buf[..]) {
                Ok(0) => {
                    pool.put(buf);
                    tail = Some(Item::Eof);
                    break;
                }
                Ok(n) => {
                    blocks.push((pos, buf, n));
                    pos += n as u64;
                }
                Err(e) => {
                    pool.put(buf);
                    tail = Some(Item::Err(e));
                    break;
                }
            }
        }
        if !blocks.is_empty() {
            let (tx, rx) = mpsc::channel();
            if jobs.send((blocks, tx)).is_err() {
                let stopped = io::Error::other("BGZF worker threads stopped");
                let _ = ordered.send(Ordered::Tail(Item::Err(stopped)));
                return;
            }
            if ordered.send(Ordered::Batch(rx)).is_err() {
                return;
            }
        }
        if let Some(tail) = tail {
            let _ = ordered.send(Ordered::Tail(tail));
            return;
        }
    }
}

impl<R> Drop for Pipeline<R> {
    fn drop(&mut self) {
        self.ordered = None;
        if self.reader.take().is_some() {
            // The read-ahead thread stops at its next send (then the workers, once it drops the
            // job queue). It may be blocked reading a pipe, so it and the workers are detached
            // rather than joined.
            self.workers.clear();
            return;
        }
        self.jobs = None; // the workers exit once the queue is empty
        self.inflight.clear();
        // Nobody waits for the queued batches: drop them rather than have the workers inflate
        // them before they exit. (An idle worker holds the lock: then the queue is empty.)
        while let Ok(q) = self.job_rx.try_lock() {
            if q.try_recv().is_err() {
                break;
            }
        }
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
    }
}

/// Inflated blocks a seeking reader keeps (24 MiB max per reader).
const CACHE_BLOCKS: usize = 384;

/// Inflated blocks by address, kept across seeks. Region queries seek back to the index's
/// 16 kb granularity, so neighbouring regions read mostly the same blocks; without this each
/// region inflates them again. The oldest block goes first.
struct BlockCache {
    /// Address to (data, length, end address, stamp).
    map: HashMap<u64, (Buf, usize, u64, u64)>,
    /// Insertion order as (address, stamp); entries whose stamp no longer matches are stale.
    order: VecDeque<(u64, u64)>,
    stamp: u64,
    /// Buffers of evicted blocks, for reuse.
    spare: Vec<Buf>,
}

impl BlockCache {
    fn new() -> Self {
        Self {
            map: HashMap::new(),
            order: VecDeque::new(),
            stamp: 0,
            spare: Vec::new(),
        }
    }

    fn keep_spare(&mut self, b: Buf) {
        if self.spare.len() < 4 {
            self.spare.push(b);
        }
    }

    fn fresh(&mut self) -> Buf {
        self.spare.pop().unwrap_or_else(new_buf)
    }

    fn put(&mut self, (addr, len, end): (u64, usize, u64), data: Buf) {
        self.stamp += 1;
        if let Some(old) = self.map.insert(addr, (data, len, end, self.stamp)) {
            self.keep_spare(old.0);
        }
        self.order.push_back((addr, self.stamp));
        while self.map.len() > CACHE_BLOCKS {
            let Some((a, s)) = self.order.pop_front() else {
                break;
            };
            if self.map.get(&a).is_some_and(|e| e.3 == s)
                && let Some(e) = self.map.remove(&a)
            {
                self.keep_spare(e.0);
            }
        }
        if self.order.len() > CACHE_BLOCKS * 8 {
            let map = &self.map;
            self.order
                .retain(|(a, s)| map.get(a).is_some_and(|e| e.3 == *s));
        }
    }

    fn take(&mut self, addr: u64) -> Option<(Buf, usize, u64)> {
        self.map.remove(&addr).map(|e| (e.0, e.1, e.2))
    }
}

/// A seek whose stream has not been moved yet: blocks come from the cache until one is missing.
struct Lazy<R> {
    threads: Option<usize>,
    seek: fn(&mut R, u64) -> io::Result<()>,
}

/// One block (or the end of the stream) as [`RawBlockReader`] delivers it.
enum RawItem {
    /// The raw compressed block and its inflated content.
    Block(Vec<u8>, Vec<u8>),
    /// A block with no content (an EOF marker); skipped.
    Empty,
    Eof,
    Err(io::Error),
}

/// Work for an inflate thread of [`RawBlockReader`]: one raw block, or how the stream ended.
struct RawJob {
    seq: u64,
    address: u64,
    raw: Vec<u8>,
    end: Option<RawItem>,
}

struct RawDone {
    seq: u64,
    item: RawItem,
}

enum RawMode<R> {
    Sync {
        inner: R,
        address: u64,
        decomp: Decompressor,
    },
    Par {
        results: mpsc::Receiver<RawDone>,
        held: BTreeMap<u64, RawItem>,
        next: u64,
    },
}

/// Sequential BGZF block reader that hands out each block both as stored (header and footer
/// included, ready to be copied to another BGZF stream) and inflated. Headers, lengths and CRC32
/// are checked as [`Reader`] does, with the same errors; empty blocks are skipped. With threads,
/// a thread reads the raw blocks and a pool inflates them, and blocks come back in file order.
pub struct RawBlockReader<R> {
    mode: RawMode<R>,
    done: bool,
}

impl<R: Read> RawBlockReader<R> {
    /// Read the blocks of `inner`, positioned at compressed offset `address`, on this thread.
    pub fn new(inner: R, address: u64) -> Self {
        Self {
            mode: RawMode::Sync {
                inner,
                address,
                decomp: Decompressor::new(),
            },
            done: false,
        }
    }

    /// The next non-empty block as `(raw, inflated)`; `None` at the end of the stream (and after
    /// an error was returned).
    pub fn next_block(&mut self) -> io::Result<Option<(Vec<u8>, Vec<u8>)>> {
        if self.done {
            return Ok(None);
        }
        let r = match &mut self.mode {
            RawMode::Sync {
                inner,
                address,
                decomp,
            } => Self::next_sync(inner, address, decomp),
            RawMode::Par {
                results,
                held,
                next,
            } => loop {
                if let Some(item) = held.remove(&*next) {
                    *next += 1;
                    match item {
                        RawItem::Empty => continue,
                        RawItem::Block(raw, data) => break Ok(Some((raw, data))),
                        RawItem::Eof => break Ok(None),
                        RawItem::Err(e) => break Err(e),
                    }
                }
                match results.recv() {
                    Ok(d) => {
                        held.insert(d.seq, d.item);
                    }
                    Err(_) => break Err(io::Error::other("BGZF read threads stopped")),
                }
            },
        };
        if !matches!(r, Ok(Some(_))) {
            self.done = true;
        }
        r
    }

    fn next_sync(
        inner: &mut R,
        address: &mut u64,
        decomp: &mut Decompressor,
    ) -> io::Result<Option<(Vec<u8>, Vec<u8>)>> {
        loop {
            let mut raw = vec![0u8; MAX_BLOCK_SIZE];
            let n = read_raw_block(inner, *address, &mut raw)?;
            if n == 0 {
                return Ok(None);
            }
            raw.truncate(n);
            let mut data = vec![0u8; MAX_BLOCK_SIZE];
            let len = inflate_block(decomp, &raw, &mut data, *address)?;
            *address += n as u64;
            if len == 0 {
                continue;
            }
            data.truncate(len);
            return Ok(Some((raw, data)));
        }
    }
}

impl<R: Read + Send + 'static> RawBlockReader<R> {
    /// [`Self::new`] with a reading thread and `threads` inflate threads (one or none: the same
    /// as `new`). The blocks and the first error are those of the single-threaded reader.
    pub fn with_threads(inner: R, address: u64, threads: usize) -> Self {
        let threads = threads.min(MAX_THREADS as usize);
        if threads < 2 {
            return Self::new(inner, address);
        }
        let (jtx, jrx) = mpsc::sync_channel::<RawJob>(threads * 4);
        let jrx = Arc::new(Mutex::new(jrx));
        let (dtx, drx) = mpsc::sync_channel::<RawDone>(threads * 4);
        let mut started = 0;
        for i in 0..threads {
            let jrx = Arc::clone(&jrx);
            let dtx = dtx.clone();
            let spawned = thread::Builder::new()
                .name(format!("bgzf-rawinflate-{i}"))
                .spawn(move || {
                    let mut decomp = Decompressor::new();
                    loop {
                        let job = match jrx.lock() {
                            Ok(g) => g.recv(),
                            Err(_) => return,
                        };
                        let Ok(job) = job else { return };
                        let item = match job.end {
                            Some(end) => end,
                            None => {
                                let mut data = vec![0u8; MAX_BLOCK_SIZE];
                                let r =
                                    inflate_block(&mut decomp, &job.raw, &mut data, job.address);
                                match r {
                                    Ok(0) => RawItem::Empty,
                                    Ok(len) => {
                                        data.truncate(len);
                                        RawItem::Block(job.raw, data)
                                    }
                                    Err(e) => RawItem::Err(e),
                                }
                            }
                        };
                        if dtx.send(RawDone { seq: job.seq, item }).is_err() {
                            return;
                        }
                    }
                });
            if spawned.is_ok() {
                started += 1;
            }
        }
        drop(dtx);
        // The stream goes through a slot so it can be taken back if the reader cannot start.
        let slot = Arc::new(Mutex::new(Some(inner)));
        let thread_slot = Arc::clone(&slot);
        let reader = if started > 0 {
            thread::Builder::new()
                .name("bgzf-rawread".into())
                .spawn(move || {
                    let inner = thread_slot
                        .lock()
                        .ok()
                        .and_then(|mut s| s.take())
                        .expect("stream handed to the reading thread");
                    raw_read_loop(inner, address, &jtx);
                })
                .ok()
        } else {
            None
        };
        if reader.is_none() {
            // `jtx` went with the closure, so any workers stop; read on this thread.
            let inner = slot
                .lock()
                .ok()
                .and_then(|mut s| s.take())
                .expect("stream not taken by a thread that never started");
            return Self::new(inner, address);
        }
        Self {
            mode: RawMode::Par {
                results: drx,
                held: BTreeMap::new(),
                next: 0,
            },
            done: false,
        }
    }
}

/// The reading thread of [`RawBlockReader::with_threads`]: raw blocks, then how the stream ended,
/// in order to the inflate threads. Stops when they are gone.
fn raw_read_loop<R: Read>(mut inner: R, mut address: u64, jobs: &mpsc::SyncSender<RawJob>) {
    let mut seq = 0u64;
    loop {
        let mut raw = vec![0u8; MAX_BLOCK_SIZE];
        let (end, n) = match read_raw_block(&mut inner, address, &mut raw) {
            Ok(0) => (Some(RawItem::Eof), 0),
            Ok(n) => (None, n),
            Err(e) => (Some(RawItem::Err(e)), 0),
        };
        raw.truncate(n);
        let last = end.is_some();
        let job = RawJob {
            seq,
            address,
            raw,
            end,
        };
        if jobs.send(job).is_err() || last {
            return;
        }
        seq += 1;
        address += n as u64;
    }
}

/// A BGZF reader with htslib's virtual-offset bookkeeping.
pub struct Reader<R> {
    /// The stream; `None` while a read-ahead thread owns it.
    inner: Option<R>,
    /// Compressed bytes consumed from `inner` (`htell`).
    htell: u64,
    block_address: u64,
    block_offset: usize,
    block_length: usize,
    data: Box<[u8; MAX_BLOCK_SIZE]>,
    cblock: Box<[u8; MAX_BLOCK_SIZE]>,
    decomp: Decompressor,
    /// Whether the most recently read block was empty (an EOF marker).
    pub last_block_eof: bool,
    /// Uncompressed bytes consumed so far.
    upos: u64,
    pipeline: Option<Pipeline<R>>,
    /// `bgzf_check_EOF` of the file this was opened from (`Some(false)`: no EOF block).
    eof: Option<bool>,
    /// Remote stream EOF verifier (checked when reaching physical end-of-stream).
    remote_eof: Option<crate::hts_log::RemoteEof>,
    /// Whether the remote EOF check has already run at physical end-of-stream.
    remote_eof_checked: bool,
    /// The block `data` holds (address, length, end address), wherever the read position is.
    held: Option<(u64, usize, u64)>,
    /// Inflated blocks kept across seeks, from the second seek on (one seek is a single region
    /// query, which reads on and never comes back).
    cache: Option<BlockCache>,
    seeks: u32,
    lazy: Option<Lazy<R>>,
}

impl<R: Read> Reader<R> {
    pub fn new(inner: R) -> Self {
        let (eof, remote_eof) = match crate::hts_log::take_opened_eof_state() {
            Some(crate::hts_log::OpenedEof::Local(b)) => (Some(b), None),
            Some(crate::hts_log::OpenedEof::Remote(re)) => (None, Some(re)),
            None => (None, None),
        };
        Self {
            inner: Some(inner),
            htell: 0,
            block_address: 0,
            block_offset: 0,
            block_length: 0,
            data: Box::new([0; MAX_BLOCK_SIZE]),
            cblock: Box::new([0; MAX_BLOCK_SIZE]),
            decomp: Decompressor::new(),
            last_block_eof: false,
            upos: 0,
            pipeline: None,
            eof,
            remote_eof,
            remote_eof_checked: false,
            held: None,
            cache: None,
            seeks: 0,
            lazy: None,
        }
    }

    /// Explicitly set the local or remote EOF state on this reader.
    pub fn set_opened_eof(&mut self, state: Option<crate::hts_log::OpenedEof>) {
        match state {
            Some(crate::hts_log::OpenedEof::Local(b)) => {
                self.eof = Some(b);
                self.remote_eof = None;
            }
            Some(crate::hts_log::OpenedEof::Remote(re)) => {
                self.eof = None;
                self.remote_eof = Some(re);
            }
            None => {}
        }
    }

    /// `bam_hdr_read`'s EOF check: warn when the file this was opened from has no EOF block.
    pub fn warn_if_eof_absent(&self) {
        if self.eof == Some(false) {
            crate::hts_log::bam_hdr_read_eof_warning();
        }
    }

    /// The `bgzf_check_EOF` verdict taken when the file was opened.
    pub fn eof_marker(&self) -> Option<bool> {
        self.eof
    }

    /// Like [`Reader::new`], inflating blocks on `threads` worker threads (`-@`). Offsets and
    /// errors are identical to the single-threaded reader.
    pub fn with_threads(inner: R, threads: i32) -> Self {
        let mut r = Self::new(inner);
        if threads > 0 {
            r.pipeline = Pipeline::new(threads.min(MAX_THREADS) as usize);
        }
        r
    }

    /// Like [`Reader::with_threads`], with the compressed blocks read by a read-ahead thread
    /// (htslib's `bgzf_mt` reader) instead of the caller's thread. Offsets and errors are
    /// identical to the single-threaded reader.
    pub fn with_read_thread(inner: R, threads: i32) -> Self
    where
        R: Send + 'static,
    {
        let mut r = Self::with_threads(inner, threads);
        if let Some(p) = r.pipeline.as_mut()
            && let Some(inner) = r.inner.take()
            && let Err(inner) = p.spawn_reader(inner, 0)
        {
            r.inner = Some(inner);
        }
        r
    }

    /// Uncompressed bytes consumed so far.
    pub fn upos(&self) -> u64 {
        self.upos
    }

    /// The unread rest of the current block (empty when it is used up; [`Self::peek`] loads the
    /// next one).
    pub fn block_rest(&self) -> &[u8] {
        &self.data[self.block_offset..self.block_length]
    }

    /// Consume `n` bytes of [`Self::block_rest`] (at most what is left), moving the offsets as a
    /// read of those bytes would.
    pub fn consume_block(&mut self, n: usize) {
        self.consume_in_block(n);
    }

    /// Copy the start of the unread data of the current (or next) block into `buf` without
    /// consuming it.
    pub fn peek_into(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.peek()?.is_none() {
            return Ok(0);
        }
        let avail = &self.data[self.block_offset..self.block_length];
        let n = avail.len().min(buf.len());
        buf[..n].copy_from_slice(&avail[..n]);
        Ok(n)
    }

    /// `bgzf_tell`
    pub fn tell(&self) -> u64 {
        (self.block_address << 16) | (self.block_offset as u64 & 0xffff)
    }

    /// `bgzf_read_block`: load the next non-empty block; at EOF `block_length` becomes 0 and the
    /// address is left alone.
    fn read_block(&mut self) -> io::Result<()> {
        if self.lazy.is_some() && self.read_cached()? {
            return Ok(());
        }
        if let Some(pipe) = self.pipeline.as_mut() {
            loop {
                match pipe.next_item(self.inner.as_mut()) {
                    Item::Eof => {
                        self.block_offset = 0;
                        self.block_length = 0;
                        if !self.remote_eof_checked
                            && self.htell > 0
                            && !self.last_block_eof
                            && let Some(re) = self.remote_eof.as_ref()
                        {
                            self.remote_eof_checked = true;
                            crate::hts_log::check_remote_missing_eof(re, false)?;
                        }
                        return Ok(());
                    }
                    Item::Err(e) => return Err(e),
                    Item::Block {
                        start,
                        end,
                        data,
                        len,
                    } => {
                        self.htell = end;
                        self.last_block_eof = len == 0;
                        if len == 0 {
                            pipe.pool.put(data);
                        } else {
                            let old = std::mem::replace(&mut self.data, data);
                            let was = self.held.replace((start, len, end));
                            match (self.cache.as_mut(), was) {
                                (Some(c), Some(h)) => {
                                    c.put(h, old);
                                    while let Some(b) = c.spare.pop() {
                                        pipe.pool.put(b);
                                    }
                                }
                                _ => pipe.pool.put(old),
                            }
                            self.block_offset = 0;
                            self.block_address = start;
                            self.block_length = len;
                            return Ok(());
                        }
                    }
                }
            }
        }
        loop {
            let block_address = self.htell;
            let inner = self
                .inner
                .as_mut()
                .ok_or_else(|| io::Error::other("BGZF stream unavailable"))?;
            let block_length = read_raw_block(inner, block_address, &mut self.cblock[..])?;
            if block_length == 0 {
                self.block_offset = 0;
                self.block_length = 0;
                if !self.remote_eof_checked
                    && self.htell > 0
                    && !self.last_block_eof
                    && let Some(re) = self.remote_eof.as_ref()
                {
                    self.remote_eof_checked = true;
                    crate::hts_log::check_remote_missing_eof(re, false)?;
                }
                return Ok(());
            }
            self.htell += block_length as u64;
            self.retire();
            let count = inflate_block(
                &mut self.decomp,
                &self.cblock[..block_length],
                &mut self.data[..],
                block_address,
            )?;
            self.last_block_eof = count == 0;
            if count != 0 {
                self.held = Some((block_address, count, self.htell));
                self.block_offset = 0;
                self.block_address = block_address;
                self.block_length = count;
                return Ok(());
            }
            // an empty block: try the next one
        }
    }

    /// `data` is about to be overwritten: move the block it holds into the cache.
    fn retire(&mut self) {
        if let Some(h) = self.held.take()
            && let Some(c) = self.cache.as_mut()
        {
            let fresh = c.fresh();
            c.put(h, std::mem::replace(&mut self.data, fresh));
        }
    }

    /// After a seek: load the block at `htell` from the cache (`true`). When it is not there
    /// the stream is moved to `htell` and reading goes on from the file (`false`).
    fn read_cached(&mut self) -> io::Result<bool> {
        let at = self.htell;
        let mut hit = self.held.filter(|h| h.0 == at);
        if hit.is_none()
            && let Some(c) = self.cache.as_mut()
            && let Some((buf, len, end)) = c.take(at)
        {
            let old = std::mem::replace(&mut self.data, buf);
            match self.held.take() {
                Some(h) => c.put(h, old),
                None => c.keep_spare(old),
            }
            hit = Some((at, len, end));
        }
        if let Some((_, len, end)) = hit {
            self.held = hit;
            self.block_address = at;
            self.block_offset = 0;
            self.block_length = len;
            self.htell = end;
            self.last_block_eof = false;
            return Ok(true);
        }
        let Some(lazy) = self.lazy.take() else {
            return Ok(false);
        };
        let inner = self
            .inner
            .as_mut()
            .ok_or_else(|| io::Error::other("BGZF stream unavailable"))?;
        (lazy.seek)(inner, at)?;
        if let Some(n) = lazy.threads {
            self.pipeline = Pipeline::new(n);
            if let Some(p) = self.pipeline.as_mut() {
                p.raw_pos = at;
            }
        }
        Ok(false)
    }

    /// `bgzf_read`: fill `buf` as far as possible; a short count means EOF.
    pub fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut done = 0;
        while done < buf.len() {
            let mut available = self.block_length - self.block_offset;
            if available == 0 {
                let mt = crate::hts_log::pool();
                self.read_block()
                    .map_err(|e| BgzfError::seal(e, mt, done, buf.len()))?;
                available = self.block_length - self.block_offset;
                if available == 0 {
                    break; // EOF
                }
            }
            let n = (buf.len() - done).min(available);
            buf[done..done + n]
                .copy_from_slice(&self.data[self.block_offset..self.block_offset + n]);
            self.block_offset += n;
            self.upos += n as u64;
            done += n;
            if self.block_offset == self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            }
        }
        Ok(done)
    }

    /// Skip `n` bytes like a `bgzf_read` into a scratch buffer; returns how many were skipped.
    pub fn skip(&mut self, mut n: u64) -> io::Result<u64> {
        let mut scratch = [0u8; 4096];
        let mut done = 0;
        while n > 0 {
            let want = n.min(scratch.len() as u64) as usize;
            let got = self.read(&mut scratch[..want])?;
            done += got as u64;
            if got < want {
                break;
            }
            n -= got as u64;
        }
        Ok(done)
    }

    /// `bgzf_peek`: next byte without consuming it, `None` at EOF.
    pub fn peek(&mut self) -> io::Result<Option<u8>> {
        if self.block_offset >= self.block_length {
            self.read_block()?;
            if self.block_length == 0 {
                return Ok(None);
            }
        }
        Ok(Some(self.data[self.block_offset]))
    }

    /// `bgzf_getline` with `\n`: the line (without `\n`, and without a trailing `\r`) is put in
    /// `line`. Returns `false` at EOF with nothing read.
    pub fn getline(&mut self, line: &mut Vec<u8>) -> io::Result<bool> {
        line.clear();
        let mut any = false;
        loop {
            if self.block_offset >= self.block_length {
                self.read_block()?;
                if self.block_length == 0 {
                    break;
                }
            }
            any = true;
            let avail = &self.data[self.block_offset..self.block_length];
            let (take, found) = match avail.iter().position(|&b| b == b'\n') {
                Some(i) => (i, true),
                None => (avail.len(), false),
            };
            line.extend_from_slice(&avail[..take]);
            self.block_offset += take + usize::from(found);
            self.upos += (take + usize::from(found)) as u64;
            if self.block_offset >= self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            }
            if found {
                break;
            }
        }
        if line.last() == Some(&b'\r') {
            line.pop();
        }
        Ok(any)
    }
}

impl<R: Read> Reader<R> {
    /// Advance past `n` bytes of the current block (`BufRead::consume`), moving to the next
    /// block's address at the block end exactly like [`Reader::read`].
    fn consume_in_block(&mut self, n: usize) {
        let n = n.min(self.block_length - self.block_offset);
        self.block_offset += n;
        self.upos += n as u64;
        if self.block_length != 0 && self.block_offset == self.block_length {
            self.block_address = self.htell;
            self.block_offset = 0;
            self.block_length = 0;
        }
    }
}

impl<R: Read> Read for Reader<R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        Reader::read(self, buf)
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        // Fast path: the whole request is inside the current block.
        let avail = self.block_length - self.block_offset;
        if buf.len() <= avail {
            buf.copy_from_slice(&self.data[self.block_offset..self.block_offset + buf.len()]);
            self.consume_in_block(buf.len());
            return Ok(());
        }
        if Reader::read(self, buf)? == buf.len() {
            Ok(())
        } else {
            Err(io::Error::from(io::ErrorKind::UnexpectedEof))
        }
    }
}

impl<R: Read> BufRead for Reader<R> {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        if self.block_offset >= self.block_length {
            self.read_block()?;
        }
        Ok(&self.data[self.block_offset..self.block_length])
    }

    fn consume(&mut self, n: usize) {
        self.consume_in_block(n);
    }
}

impl<R: Read + Seek> Reader<R> {
    /// `bgzf_seek` to a virtual offset (compressed block address << 16 | offset in block).
    /// A multithreaded reader restarts its read-ahead from the new address.
    pub fn seek_virtual(&mut self, voffset: u64) -> io::Result<()> {
        let address = voffset >> 16;
        let offset = (voffset & 0xffff) as usize;
        let threads = match self.lazy.take() {
            Some(l) => l.threads,
            None => self.pipeline.as_ref().map(|p| p.workers.len()),
        };
        self.seeks = self.seeks.saturating_add(1);
        if self.seeks >= 2 && self.cache.is_none() {
            self.cache = Some(BlockCache::new());
        }
        if let Some(mut p) = self.pipeline.take() {
            if let Some(c) = self.cache.as_mut() {
                p.harvest(c);
            }
            if let Some(inner) = p.stop_reader() {
                self.inner = Some(inner);
            }
        }
        self.htell = address;
        self.block_address = address;
        self.block_offset = 0;
        self.block_length = 0;
        if self.cache.is_some() {
            // The stream moves when a block is not in the cache (`read_cached`).
            self.lazy = Some(Lazy {
                threads,
                seek: |r, a| r.seek(SeekFrom::Start(a)).map(drop),
            });
        } else {
            // Reads after a seek come from this thread again.
            self.inner
                .as_mut()
                .ok_or_else(|| io::Error::other("BGZF stream unavailable"))?
                .seek(SeekFrom::Start(address))?;
            if let Some(n) = threads {
                self.pipeline = Pipeline::new(n);
                if let Some(p) = self.pipeline.as_mut() {
                    p.raw_pos = address;
                }
            }
        }
        if offset > 0 {
            self.read_block()?;
            if offset > self.block_length {
                return Err(bgzf_err(format!(
                    "[E::bgzf_seek] offset {offset} is past the end of the block at {address}"
                )));
            }
            if offset == self.block_length {
                self.block_address = self.htell;
                self.block_offset = 0;
                self.block_length = 0;
            } else {
                self.block_offset = offset;
            }
        }
        Ok(())
    }
}

/// BGZF-compress `data` as htslib's `bgzf_open(fn, "w")`, `bgzf_write`, `bgzf_close` do:
/// 0xff00-byte blocks at libdeflate level 7, then the EOF marker block.
pub fn compress(data: &[u8]) -> io::Result<Vec<u8>> {
    let mut out = Vec::with_capacity(data.len() / 2 + 64);
    let mut comp = Compressor::new(7);
    let mut block = vec![0u8; MAX_BLOCK_SIZE];
    for chunk in data.chunks(BLOCK_SIZE) {
        let avail = MAX_BLOCK_SIZE - BLOCK_HEADER_LENGTH - BLOCK_FOOTER_LENGTH;
        let Some(clen) = comp.deflate_compress(
            chunk,
            &mut block[BLOCK_HEADER_LENGTH..BLOCK_HEADER_LENGTH + avail],
        ) else {
            return Err(io::Error::other(
                "[E::bgzf_compress] Call to libdeflate_deflate_compress failed",
            ));
        };
        let dlen = clen + BLOCK_HEADER_LENGTH + BLOCK_FOOTER_LENGTH;
        block[..16].copy_from_slice(MAGIC);
        block[16..18].copy_from_slice(&((dlen - 1) as u16).to_le_bytes());
        block[dlen - 8..dlen - 4].copy_from_slice(&crc32(chunk).to_le_bytes());
        block[dlen - 4..dlen].copy_from_slice(&(chunk.len() as u32).to_le_bytes());
        out.extend_from_slice(&block[..dlen]);
    }
    out.extend_from_slice(EOF_BLOCK);
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roundtrip_and_tell() {
        let data: Vec<u8> = (0..200_000u32).map(|i| (i % 251) as u8).collect();
        let z = compress(&data).unwrap();
        assert!(z.ends_with(EOF_BLOCK));
        let mut r = Reader::new(&z[..]);
        let mut buf = vec![0u8; BLOCK_SIZE];
        assert_eq!(r.read(&mut buf).unwrap(), BLOCK_SIZE);
        // A read ending at a block end moves to the next block's start.
        let first_len = u16::from_le_bytes([z[16], z[17]]) as u64 + 1;
        assert_eq!(r.tell(), first_len << 16);
        let mut rest = Vec::new();
        let mut tmp = [0u8; 1000];
        loop {
            let n = r.read(&mut tmp).unwrap();
            rest.extend_from_slice(&tmp[..n]);
            if n < tmp.len() {
                break;
            }
        }
        assert_eq!(buf.len() + rest.len(), data.len());
        // At EOF the offset stays at the EOF marker block.
        assert_eq!(r.tell(), ((z.len() - EOF_BLOCK.len()) as u64) << 16);
    }

    /// Read everything in uneven pieces, recording each `tell()` and the final result.
    fn trace(z: &[u8], threads: i32) -> (Vec<u64>, Vec<u8>, Result<(), String>) {
        trace_with(z, threads, false)
    }

    /// [`trace`], with the compressed blocks read by a read-ahead thread when `read_thread`.
    fn trace_with(
        z: &[u8],
        threads: i32,
        read_thread: bool,
    ) -> (Vec<u64>, Vec<u8>, Result<(), String>) {
        let c = io::Cursor::new(z.to_vec());
        let mut r = if read_thread {
            Reader::with_read_thread(c, threads)
        } else {
            Reader::with_threads(c, threads)
        };
        let mut tells = Vec::new();
        let mut out = Vec::new();
        let mut buf = vec![0u8; 70_000];
        let mut step = 1usize;
        loop {
            step = (step * 7919 + 13) % buf.len() + 1;
            match r.read(&mut buf[..step]) {
                Ok(n) => {
                    out.extend_from_slice(&buf[..n]);
                    tells.push(r.tell());
                    if n < step {
                        return (tells, out, Ok(()));
                    }
                }
                Err(e) => return (tells, out, Err(e.to_string())),
            }
        }
    }

    #[test]
    fn threaded_reader_matches_serial() {
        let data: Vec<u8> = (0..3_000_000u32)
            .map(|i| (i.wrapping_mul(2_654_435_761) >> 27) as u8)
            .collect();
        let z = compress(&data).unwrap();
        let serial = trace(&z, 0);
        assert_eq!(serial.1, data);
        assert_eq!(serial.2, Ok(()));
        for threads in [1, 3, 8] {
            assert_eq!(trace(&z, threads), serial, "threads={threads}");
            assert_eq!(
                trace_with(&z, threads, true),
                serial,
                "read thread, threads={threads}"
            );
        }
        assert_eq!(
            trace_with(&z, 0, true),
            serial,
            "read thread without workers"
        );
        // Damage: a corrupt block in the middle, a truncated block, trailing garbage.
        let second = u16::from_le_bytes([z[16], z[17]]) as usize + 1;
        let mut corrupt = z.clone();
        corrupt[second * 20 + 40] ^= 0x55;
        let mut garbage = z[..z.len() - EOF_BLOCK.len()].to_vec();
        garbage.extend_from_slice(b"not bgzf at all, but long enough");
        for bad in [corrupt, z[..z.len() / 2].to_vec(), garbage] {
            let serial = trace(&bad, 0);
            assert!(serial.2.is_err());
            for threads in [1, 4] {
                assert_eq!(trace(&bad, threads), serial, "threads={threads}");
                assert_eq!(
                    trace_with(&bad, threads, true),
                    serial,
                    "read thread, threads={threads}"
                );
            }
        }
    }

    #[test]
    fn read_thread_seek_matches_serial() {
        let data: Vec<u8> = (0..1_000_000u32).map(|i| (i % 253) as u8).collect();
        let z = compress(&data).unwrap();
        let read_from = |r: &mut Reader<io::Cursor<Vec<u8>>>, n: usize| {
            let mut buf = vec![0u8; n];
            let got = r.read(&mut buf).unwrap();
            buf.truncate(got);
            (buf, r.tell())
        };
        let mut serial = Reader::new(io::Cursor::new(z.clone()));
        let mut ahead = Reader::with_read_thread(io::Cursor::new(z.clone()), 3);
        assert_eq!(
            read_from(&mut ahead, 300_000),
            read_from(&mut serial, 300_000)
        );
        // Back to a virtual offset inside the second block, then read on.
        let second = u16::from_le_bytes([z[16], z[17]]) as u64 + 1;
        let voffset = (second << 16) | 1234;
        serial.seek_virtual(voffset).unwrap();
        ahead.seek_virtual(voffset).unwrap();
        assert_eq!(
            read_from(&mut ahead, 500_000),
            read_from(&mut serial, 500_000)
        );
    }

    #[test]
    fn lines() {
        let z = compress(b"@HD\tVN:1.6\r\nabc\nlast").unwrap();
        let mut r = Reader::new(&z[..]);
        let mut l = Vec::new();
        assert_eq!(r.peek().unwrap(), Some(b'@'));
        assert!(r.getline(&mut l).unwrap());
        assert_eq!(l, b"@HD\tVN:1.6");
        assert!(r.getline(&mut l).unwrap());
        assert_eq!(l, b"abc");
        assert_eq!(r.tell(), 16);
        assert!(r.getline(&mut l).unwrap());
        assert_eq!(l, b"last");
        assert!(!r.getline(&mut l).unwrap());
    }

    #[test]
    fn seek_virtual_to_block_end_at_eof() {
        let z = compress(b"0123456789").unwrap();
        for threads in [0, 2] {
            let mut r = Reader::with_threads(io::Cursor::new(z.clone()), threads);
            // Virtual offset pointing exactly at the end of the sole non-empty block.
            r.seek_virtual(10).unwrap();
            assert!(r.fill_buf().unwrap().is_empty());
            let mut buf = [0u8; 4];
            assert_eq!(r.read(&mut buf).unwrap(), 0);
            assert!(r.block_rest().is_empty());
            assert!(r.peek().unwrap().is_none());
        }
    }
}
