//! `bamshuf`'s temporary files: records are hashed by read name into `-n` buckets
//! (`PREFIX.NNNN.bam`), then each bucket is sorted (`ks_introsort` on hash, name, READ1/READ2)
//! and appended to the output.
//!
//! samx creates the temporary files exactly as samtools does (same names, same `O_EXCL` retry,
//! held open), but keeps the bucket contents in memory up to a budget and only spills them to the
//! files (as BAM, like samtools) beyond it. Whenever samtools would stop with an error and leave
//! its temporary files behind, samx writes them out first, with the same records, so the files
//! left are the same.

use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc;

use samx_core::header::Header;
use samx_core::sort::record::RawRecord;
use samx_core::sort::{Input, OutKind, RecordWriter, errno_text};

use super::ksort::{hash_x31_wang, introsort};
use super::out::Out;

/// Bucket bytes kept in memory before spilling to the temporary files.
pub const MEM_BUDGET: usize = 16 << 20;

/// Bytes in front of each record in a bucket: its length and its name hash.
const FRAME: usize = 8;

/// One temporary file and the records bound for it, in arrival order.
pub struct Bucket {
    pub name: String,
    file: Option<File>,
    writer: Option<Box<RecordWriter>>,
    /// Records not yet in the file: `u32` length, `u32` name hash, record.
    mem: Vec<u8>,
}

/// `elem_t`: name hash, `flag >> 6 & 3`, and where the framed record starts.
#[derive(Clone, Copy)]
struct Elem {
    key: u32,
    rf: u8,
    off: usize,
}

/// A bucket read back and sorted (records in arrival order plus the sorted order).
struct Prepared {
    name: String,
    arena: Vec<u8>,
    order: Vec<Elem>,
}

enum Leftover {
    Raw(Bucket),
    Loaded { name: String, arena: Vec<u8> },
}

pub struct Bins<'h> {
    buckets: Vec<Bucket>,
    n: u32,
    mem_total: usize,
    budget: usize,
    header: &'h Header,
    /// Threads for spilling and for preparing buckets ahead of the writer (0 = none).
    workers: usize,
}

fn le_u32(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

fn frames(arena: &[u8]) -> impl Iterator<Item = (usize, u32, &[u8])> {
    let mut off = 0;
    std::iter::from_fn(move || {
        if off + FRAME > arena.len() {
            return None;
        }
        let len = le_u32(&arena[off..]) as usize;
        let key = le_u32(&arena[off + 4..]);
        let at = off;
        off += FRAME + len;
        Some((at, key, &arena[at + FRAME..at + FRAME + len]))
    })
}

fn push_frame(arena: &mut Vec<u8>, key: u32, rec: &[u8]) {
    arena.extend_from_slice(&(rec.len() as u32).to_le_bytes());
    arena.extend_from_slice(&key.to_le_bytes());
    arena.extend_from_slice(rec);
}

fn temp_writer(file: File, header: &Header) -> io::Result<Box<RecordWriter>> {
    // `sam_open(fnt[i], "wxb1")`: BAM, compression level 1.
    let mut w = RecordWriter::new(
        Box::new(BufWriter::with_capacity(1 << 16, file)),
        OutKind::Bam,
        1,
        1,
    );
    w.write_header(header)?;
    Ok(Box::new(w))
}

fn write_fail(name: &str, e: &io::Error) -> String {
    format!(
        "samtools collate: Couldn't write to intermediate file \"{name}\": {}",
        errno_text(e)
    )
}

/// Move a bucket's in-memory records into its file.
fn spill_one(b: &mut Bucket, header: &Header) -> Result<(), String> {
    if b.mem.is_empty() {
        return Ok(());
    }
    if b.writer.is_none() {
        let Some(f) = b.file.take() else {
            return Err(format!(
                "samtools collate: lost intermediate file \"{}\"",
                b.name
            ));
        };
        b.writer = Some(temp_writer(f, header).map_err(|e| write_fail(&b.name, &e))?);
    }
    let w = b.writer.as_mut().expect("writer just set");
    for (_, _, rec) in frames(&b.mem) {
        w.write_record(header, rec)
            .map_err(|e| write_fail(&b.name, &e))?;
    }
    // Give the memory back: a bucket's buffer would otherwise keep its largest size for the
    // rest of the run, in every one of the buckets.
    b.mem = Vec::new();
    Ok(())
}

/// Leave the file as samtools would on failure: header plus every record bound for it.
fn materialize(l: Leftover, header: &Header) {
    match l {
        Leftover::Raw(mut b) => {
            let w = match b.writer.take() {
                Some(w) => Some(w),
                None => b.file.take().and_then(|f| temp_writer(f, header).ok()),
            };
            if let Some(mut w) = w {
                for (_, _, rec) in frames(&b.mem) {
                    if w.write_record(header, rec).is_err() {
                        break;
                    }
                }
                let _ = w.finish();
            }
        }
        Leftover::Loaded { name, arena } => {
            if let Ok(f) = samx_core::io::create_file(&name)
                && let Ok(mut w) = temp_writer(f, header)
            {
                for (_, _, rec) in frames(&arena) {
                    if w.write_record(header, rec).is_err() {
                        break;
                    }
                }
                let _ = w.finish();
            }
        }
    }
}

/// Read a bucket back (file part, then memory part), delete its file and sort it.
fn prepare(mut b: Bucket, header: &Header) -> Result<Prepared, String> {
    let mut arena = Vec::new();
    if let Some(w) = b.writer.take() {
        w.finish()
            .map_err(|_| format!("Error on closing '{}'", b.name))?;
        let (mut input, _) = Input::open(&b.name, None, 1)
            .map_err(|_| format!("samtools collate: Couldn't open \"{}\"", b.name))?;
        input
            .for_each(header, |rec| -> Result<(), ()> {
                push_frame(&mut arena, hash_x31_wang(rec.qname()), rec);
                Ok(())
            })
            .map_err(|_| format!("Error reading '{}'", b.name))?;
        arena.extend_from_slice(&b.mem);
    } else {
        arena = std::mem::take(&mut b.mem);
    }
    drop(b.file.take());
    let _ = std::fs::remove_file(&b.name);
    let order = sort_arena(&arena);
    Ok(Prepared {
        name: b.name,
        arena,
        order,
    })
}

/// `ks_introsort(bamshuf, …)` with `elem_lt`.
fn sort_arena(arena: &[u8]) -> Vec<Elem> {
    let mut elems: Vec<Elem> = frames(arena)
        .map(|(off, key, rec)| Elem {
            key,
            rf: ((rec.flag() >> 6) & 3) as u8,
            off,
        })
        .collect();
    let qname = |off: usize| -> &[u8] { arena[off + FRAME..].qname() };
    introsort(&mut elems, &mut |x: &Elem, y: &Elem| {
        if x.key != y.key {
            return x.key < y.key;
        }
        match qname(x.off).cmp(qname(y.off)) {
            std::cmp::Ordering::Less => true,
            std::cmp::Ordering::Equal => x.rf < y.rf,
            std::cmp::Ordering::Greater => false,
        }
    });
    elems
}

impl<'h> Bins<'h> {
    pub fn new(n: u32, header: &'h Header, budget: usize, workers: usize) -> Self {
        Self {
            buckets: Vec::with_capacity(n as usize),
            n,
            mem_total: 0,
            budget,
            header,
            workers,
        }
    }

    /// Create the `n` temporary files `PREFIX.%04d.bam`, skipping names that exist. On error the
    /// files created so far stay listed (see [`Bins::abandon`]).
    pub fn create_files(&mut self, prefix: &str) -> Result<(), String> {
        let mut counter = 0u64;
        for _ in 0..self.n {
            let (name, file) = loop {
                let full = format!("{prefix}.{counter:04}.bam");
                counter += 1;
                // hts_open drops a `##idx##…` part. With one in the prefix every name opens the
                // same file and samtools retries forever on EEXIST; samx stops instead.
                let (name, fixed) = match full.split_once("##idx##") {
                    Some((f, _)) => (f.to_string(), true),
                    None => (full, false),
                };
                match OpenOptions::new().write(true).create_new(true).open(&name) {
                    Ok(f) => break (name, f),
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists && !fixed => continue,
                    Err(e) => {
                        samx_core::hts_log::open_failed_io(&name, &e);
                        return Err(format!(
                            "samtools collate: Cannot open intermediate file \"{name}\": {}",
                            errno_text(&e)
                        ));
                    }
                }
            };
            self.buckets.push(Bucket {
                name,
                file: Some(file),
                writer: None,
                mem: Vec::new(),
            });
        }
        Ok(())
    }

    /// `write_to_bin_file`
    pub fn push(&mut self, rec: &[u8]) -> Result<(), String> {
        let key = hash_x31_wang(rec.qname());
        let x = (key % self.n) as usize;
        if rec.l_read_name() > 255 {
            eprintln!(
                "[E::bam_write1] QNAME \"{}\" is longer than 254 characters",
                String::from_utf8_lossy(rec.qname())
            );
            return Err(format!(
                "samtools collate: Couldn't write to intermediate file \"{}\": Value too large for \
                 defined data type",
                self.buckets[x].name
            ));
        }
        push_frame(&mut self.buckets[x].mem, key, rec);
        self.mem_total += FRAME + rec.len();
        if self.mem_total > self.budget {
            self.spill()?;
        }
        Ok(())
    }

    fn spill(&mut self) -> Result<(), String> {
        let header = self.header;
        self.mem_total = 0;
        if self.workers <= 1 {
            for b in &mut self.buckets {
                spill_one(b, header)?;
            }
            return Ok(());
        }
        let per = self.buckets.len().div_ceil(self.workers).max(1);
        std::thread::scope(|s| {
            let jobs: Vec<_> = self
                .buckets
                .chunks_mut(per)
                .map(|chunk| {
                    s.spawn(move || -> Result<(), String> {
                        for b in chunk {
                            spill_one(b, header)?;
                        }
                        Ok(())
                    })
                })
                .collect();
            let mut res = Ok(());
            for j in jobs {
                let r = j
                    .join()
                    .unwrap_or_else(|_| Err("samtools collate: spill thread failed".into()));
                if res.is_ok() {
                    res = r;
                }
            }
            res
        })
    }

    /// Stop with an error: leave every temporary file as samtools would (header and the records
    /// bound for it so far).
    pub fn abandon(&mut self) {
        let header = self.header;
        for b in self.buckets.drain(..) {
            materialize(Leftover::Raw(b), header);
        }
    }

    /// The merge loop: each bucket in turn is read back, deleted, sorted and written to `out`.
    /// On failure the remaining temporary files are left behind.
    pub fn write_sorted(&mut self, out: &mut Out<'_>) -> Result<(), String> {
        let header = self.header;
        let buckets = std::mem::take(&mut self.buckets);
        let write = |p: &Prepared, out: &mut Out<'_>| -> Result<(), String> {
            for e in &p.order {
                let len = le_u32(&p.arena[e.off..]) as usize;
                let rec = &p.arena[e.off + FRAME..e.off + FRAME + len];
                out.write_record(header, rec).map_err(|e| {
                    format!(
                        "samtools collate: Error writing to output: {}",
                        errno_text(&e)
                    )
                })?;
            }
            // Threaded SAM formatting reports a bad record late: settle each bucket before the
            // next one is taken, so the files left behind do not depend on the threads.
            out.sync().map_err(|e| {
                format!(
                    "samtools collate: Error writing to output: {}",
                    errno_text(&e)
                )
            })
        };
        if self.workers == 0 {
            let mut it = buckets.into_iter();
            while let Some(b) = it.next() {
                let res = prepare(b, header).and_then(|p| write(&p, out));
                if let Err(m) = res {
                    for b in it {
                        materialize(Leftover::Raw(b), header);
                    }
                    return Err(m);
                }
            }
            return Ok(());
        }
        // A helper thread reads back and sorts the next buckets while this one is written.
        let stop = AtomicBool::new(false);
        std::thread::scope(|s| {
            let (tx, rx) = mpsc::sync_channel::<Result<Prepared, String>>(1);
            let stop = &stop;
            let helper = s.spawn(move || -> Vec<Leftover> {
                let mut it = buckets.into_iter();
                while let Some(b) = it.next() {
                    if stop.load(Ordering::Relaxed) {
                        return std::iter::once(b).chain(it).map(Leftover::Raw).collect();
                    }
                    let failed = {
                        let r = prepare(b, header);
                        let failed = r.is_err();
                        if let Err(mpsc::SendError(r)) = tx.send(r) {
                            let mut left: Vec<Leftover> = Vec::new();
                            if let Ok(p) = r {
                                left.push(Leftover::Loaded {
                                    name: p.name,
                                    arena: p.arena,
                                });
                            }
                            left.extend(it.map(Leftover::Raw));
                            return left;
                        }
                        failed
                    };
                    if failed {
                        return it.map(Leftover::Raw).collect();
                    }
                }
                Vec::new()
            });
            let mut res: Result<(), String> = Ok(());
            for r in rx.iter() {
                match r.and_then(|p| write(&p, out)) {
                    Ok(()) => {}
                    Err(m) => {
                        res = Err(m);
                        break;
                    }
                }
            }
            if res.is_err() {
                stop.store(true, Ordering::Relaxed);
                let mut left: Vec<Leftover> = Vec::new();
                for p in rx.iter().flatten() {
                    left.push(Leftover::Loaded {
                        name: p.name,
                        arena: p.arena,
                    });
                }
                let rest = helper.join().unwrap_or_default();
                for l in left.into_iter().chain(rest) {
                    materialize(l, header);
                }
            } else if helper.join().is_err() {
                res = Err("samtools collate: worker thread failed".into());
            }
            res
        })
    }
}
