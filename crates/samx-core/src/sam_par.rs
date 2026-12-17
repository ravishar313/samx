//! Plain SAM output with the text formatted on worker threads.
//!
//! Formatting a record costs the writing thread more than reading it does, so `view` to SAM is
//! bound by one thread however many inflate the input. Here the calling thread only copies raw
//! records into batches; workers format each batch ([`crate::raw::sam::format_record`]) and a
//! writer thread writes the text in order. The bytes are those of the single-threaded writer.
//!
//! Workers must not fail where the single-threaded writer would stop with an error at a
//! record: the caller checks each record first ([`crate::raw::sam::raw_ok`]) and formats the
//! ones that would fail itself.

use std::collections::BTreeMap;
use std::io::{self, Write};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use crate::io::Output;

/// Raw bytes per batch: a few hundred records, about a millisecond of formatting.
const BATCH: usize = 128 << 10;
const RAW: u8 = 0;
const TEXT: u8 = 1;

struct Job {
    seq: u64,
    /// Items: tag (`RAW` or `TEXT`), length (u32 LE), bytes.
    data: Vec<u8>,
}

struct Done {
    seq: u64,
    text: Vec<u8>,
    ok: bool,
}

/// Recycled batch and text buffers.
struct Pool {
    free: Mutex<Vec<Vec<u8>>>,
    cap: usize,
}

impl Pool {
    fn get(&self) -> Vec<u8> {
        self.free
            .lock()
            .ok()
            .and_then(|mut v| v.pop())
            .unwrap_or_default()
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

/// The first write error, kept so every later call can report it again.
#[derive(Default)]
struct Failure {
    set: AtomicBool,
    what: Mutex<Option<(io::ErrorKind, Option<i32>, String)>>,
}

impl Failure {
    fn record(&self, e: &io::Error) {
        if let Ok(mut w) = self.what.lock()
            && w.is_none()
        {
            *w = Some((e.kind(), e.raw_os_error(), e.to_string()));
        }
        self.set.store(true, Ordering::Release);
    }

    fn check(&self) -> io::Result<()> {
        if !self.set.load(Ordering::Acquire) {
            return Ok(());
        }
        Err(match self.what.lock().ok().and_then(|w| w.clone()) {
            Some((_, Some(code), _)) => io::Error::from_raw_os_error(code),
            Some((kind, None, msg)) => io::Error::new(kind, msg),
            None => io::Error::other("SAM output threads stopped"),
        })
    }
}

/// Format the items of one batch. `false` when a record fails to format (its text is dropped,
/// as the single-threaded writer drops it).
fn format_items(names: &[Vec<u8>], data: &[u8], text: &mut Vec<u8>) -> bool {
    let mut p = 0;
    while p + 5 <= data.len() {
        let tag = data[p];
        let n = u32::from_le_bytes([data[p + 1], data[p + 2], data[p + 3], data[p + 4]]) as usize;
        let item = &data[p + 5..p + 5 + n];
        p += 5 + n;
        if tag == TEXT {
            text.extend_from_slice(item);
        } else {
            let at = text.len();
            if crate::raw::sam::format_record(names, item, text).is_err() {
                text.truncate(at);
                return false;
            }
        }
    }
    true
}

fn run_job(names: &[Vec<u8>], job: Job, pool: &Pool, done: &mpsc::SyncSender<Done>) -> bool {
    let mut text = pool.get();
    text.reserve(job.data.len() + job.data.len() / 2);
    let ok = format_items(names, &job.data, &mut text);
    let seq = job.seq;
    pool.put(job.data);
    done.send(Done { seq, text, ok }).is_ok()
}

pub(crate) struct ParSam {
    names: Arc<Vec<Vec<u8>>>,
    batch: Vec<u8>,
    seq: u64,
    jobs: Option<mpsc::SyncSender<Job>>,
    done: Option<mpsc::SyncSender<Done>>,
    workers: Vec<thread::JoinHandle<()>>,
    writer: Option<thread::JoinHandle<io::Result<()>>>,
    pool: Arc<Pool>,
    failure: Arc<Failure>,
}

impl ParSam {
    /// Format on `threads` workers, writing to `out`. `Err` gives `out` back when the threads
    /// cannot be started.
    pub(crate) fn new(out: Output, threads: usize, names: &[&[u8]]) -> Result<Self, Output> {
        let names: Arc<Vec<Vec<u8>>> = Arc::new(names.iter().map(|n| n.to_vec()).collect());
        let pool = Arc::new(Pool {
            free: Mutex::new(Vec::new()),
            cap: threads * 8 + 4,
        });
        let failure = Arc::new(Failure::default());
        let (jtx, jrx) = mpsc::sync_channel::<Job>(threads * 2);
        let jrx = Arc::new(Mutex::new(jrx));
        let (dtx, drx) = mpsc::sync_channel::<Done>(threads * 4);

        // The stream goes through a slot so it can be taken back if the spawn fails.
        let slot = Arc::new(Mutex::new(Some(out)));
        let thread_slot = Arc::clone(&slot);
        let writer_pool = Arc::clone(&pool);
        let writer_failure = Arc::clone(&failure);
        let writer = thread::Builder::new()
            .name("sam-writer".into())
            .spawn(move || {
                let mut out = thread_slot
                    .lock()
                    .ok()
                    .and_then(|mut s| s.take())
                    .expect("stream handed to the writer thread");
                let mut next = 0u64;
                let mut held: BTreeMap<u64, Done> = BTreeMap::new();
                let mut result = Ok(());
                for d in drx {
                    held.insert(d.seq, d);
                    while let Some(d) = held.remove(&next) {
                        next += 1;
                        if result.is_ok() {
                            result = out.write_all(&d.text);
                            if result.is_ok() && !d.ok {
                                result = Err(io::Error::other("failed to format a SAM record"));
                            }
                            if let Err(e) = &result {
                                writer_failure.record(e);
                            }
                        }
                        writer_pool.put(d.text);
                    }
                }
                if result.is_ok() && !held.is_empty() {
                    result = Err(io::Error::other("SAM formatting thread failed"));
                }
                let flushed = out.flush();
                result.and(flushed)
            });
        let Ok(writer) = writer else {
            return Err(slot
                .lock()
                .ok()
                .and_then(|mut s| s.take())
                .expect("stream not taken by a thread that never started"));
        };
        let workers: Vec<_> = (0..threads)
            .filter_map(|i| {
                let jrx = Arc::clone(&jrx);
                let dtx = dtx.clone();
                let pool = Arc::clone(&pool);
                let names = Arc::clone(&names);
                thread::Builder::new()
                    .name(format!("sam-format-{i}"))
                    .spawn(move || {
                        loop {
                            let job = match jrx.lock() {
                                Ok(g) => g.recv(),
                                Err(_) => return,
                            };
                            let Ok(job) = job else { return };
                            if !run_job(&names, job, &pool, &dtx) {
                                return;
                            }
                        }
                    })
                    .ok()
            })
            .collect();
        // With no worker the calling thread formats every batch itself (the queue stays full).
        Ok(Self {
            names,
            batch: Vec::with_capacity(BATCH + (64 << 10)),
            seq: 0,
            jobs: Some(jtx),
            done: Some(dtx),
            workers,
            writer: Some(writer),
            pool,
            failure,
        })
    }

    fn push(&mut self, tag: u8, bytes: &[u8]) -> io::Result<()> {
        // An item's length is a u32: split text that long (records never are).
        for piece in bytes.chunks(u32::MAX as usize) {
            self.batch.push(tag);
            self.batch
                .extend_from_slice(&(piece.len() as u32).to_le_bytes());
            self.batch.extend_from_slice(piece);
        }
        if self.batch.len() >= BATCH {
            self.emit()?;
        }
        Ok(())
    }

    /// A raw record that [`crate::raw::sam::raw_ok`] accepted.
    #[inline]
    pub(crate) fn put_raw(&mut self, rec: &[u8]) -> io::Result<()> {
        self.push(RAW, rec)
    }

    /// Text to write as it is, in order with the records.
    pub(crate) fn put_text(&mut self, text: &[u8]) -> io::Result<()> {
        self.push(TEXT, text)
    }

    fn emit(&mut self) -> io::Result<()> {
        self.failure.check()?;
        if self.batch.is_empty() {
            return Ok(());
        }
        let mut fresh = self.pool.get();
        fresh.reserve(BATCH + (64 << 10));
        let job = Job {
            seq: self.seq,
            data: std::mem::replace(&mut self.batch, fresh),
        };
        self.seq += 1;
        let (Some(jobs), Some(done)) = (self.jobs.as_ref(), self.done.as_ref()) else {
            return Err(io::Error::other("SAM output threads stopped"));
        };
        let job = if self.workers.is_empty() {
            Some(job)
        } else {
            match jobs.try_send(job) {
                Ok(()) => None,
                // Every worker is busy and the queue is full: format this batch here.
                Err(mpsc::TrySendError::Full(job)) => Some(job),
                Err(mpsc::TrySendError::Disconnected(_)) => {
                    return Err(io::Error::other("SAM output threads stopped"));
                }
            }
        };
        if let Some(job) = job
            && !run_job(&self.names, job, &self.pool, done)
        {
            self.failure.check()?;
            return Err(io::Error::other("SAM output threads stopped"));
        }
        Ok(())
    }

    fn close(&mut self) -> io::Result<()> {
        let emitted = self.emit();
        self.jobs = None;
        for w in self.workers.drain(..) {
            let _ = w.join();
        }
        // The writer thread ends when every sender of formatted text is gone.
        self.done = None;
        let written = match self.writer.take().map(thread::JoinHandle::join) {
            Some(Ok(r)) => r,
            Some(Err(_)) => Err(io::Error::other("SAM writer thread failed")),
            None => Ok(()),
        };
        // The stream's own error first: it is what the single-threaded writer reports.
        match (written, emitted) {
            (Err(e), _) => {
                // Rebuilt from the recorded failure when there is one (same kind and code).
                self.failure.check()?;
                Err(e)
            }
            (Ok(()), r) => r,
        }
    }

    /// Write what is left and flush the stream.
    pub(crate) fn finish(mut self) -> io::Result<()> {
        self.close()
    }
}

impl Drop for ParSam {
    fn drop(&mut self) {
        if self.writer.is_some() {
            let _ = self.close();
        }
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

    /// A minimal raw record: name, flag, position and a `Z` tag.
    fn rec(i: u32) -> Vec<u8> {
        let name = format!("read{i}\0");
        let mut r = vec![0u8; 32];
        r[0..4].copy_from_slice(&0i32.to_le_bytes());
        r[4..8].copy_from_slice(&(i as i32).to_le_bytes());
        r[8] = name.len() as u8;
        r[9] = (i % 60) as u8;
        r[14..16].copy_from_slice(&((i % 4096) as u16).to_le_bytes());
        r[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        r[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.extend_from_slice(b"XYZ");
        r.extend_from_slice(format!("tag{i}\0").as_bytes());
        r
    }

    #[test]
    fn matches_serial_formatting() {
        let names: [&[u8]; 1] = [b"chr1"];
        for threads in [0usize, 1, 3] {
            let buf = Arc::new(Mutex::new(Vec::new()));
            let Ok(mut p) = ParSam::new(Box::new(Shared(Arc::clone(&buf))), threads, &names) else {
                panic!("threads start");
            };
            let mut want = Vec::new();
            p.put_text(b"@HD\tVN:1.6\n").unwrap();
            want.extend_from_slice(b"@HD\tVN:1.6\n");
            for i in 0..20_000u32 {
                let r = rec(i);
                assert!(crate::raw::sam::raw_ok(names.len(), &r));
                p.put_raw(&r).unwrap();
                crate::raw::sam::format_record(&names, &r, &mut want).unwrap();
                if i % 777 == 0 {
                    p.put_text(b"literal\n").unwrap();
                    want.extend_from_slice(b"literal\n");
                }
            }
            p.finish().unwrap();
            assert!(*buf.lock().unwrap() == want, "threads {threads}");
        }
    }

    #[test]
    fn write_error_is_reported() {
        struct Broken;
        impl Write for Broken {
            fn write(&mut self, _: &[u8]) -> io::Result<usize> {
                Err(io::Error::from_raw_os_error(32))
            }
            fn flush(&mut self) -> io::Result<()> {
                Ok(())
            }
        }
        let names: [&[u8]; 1] = [b"chr1"];
        let Ok(mut p) = ParSam::new(Box::new(Broken), 2, &names) else {
            panic!("threads start");
        };
        let mut failed = None;
        for i in 0..200_000u32 {
            if let Err(e) = p.put_raw(&rec(i)) {
                failed = Some(e);
                break;
            }
        }
        let e = failed.or_else(|| p.finish().err()).expect("an error");
        assert_eq!(e.raw_os_error(), Some(32));
    }
}
