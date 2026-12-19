//! CRAM records as raw BAM records: noodles-cram decodes each record, `encode_bam` (vendored
//! patch) writes its BAM bytes, and htslib's CRAM decode fix-ups are applied to the bytes: `cF`
//! is dropped, and `MD`/`NM` are generated from the reference the slice decodes against (an
//! embedded reference, else the external one; none for a slice without a reference), as
//! htslib's `cram_decode_seq` does.

use std::collections::BTreeMap;
use std::io::{self, Read};
use std::panic::{self, AssertUnwindSafe};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, mpsc};

use noodles::cram;
use noodles::cram::record::bam::BamScratch;
use noodles::{fasta, sam};

use crate::sort::record::{RawRecord, aux2i};

const BAM_FPAIRED: u16 = 1;
const BAM_FUNMAP: u16 = 4;

/// htslib's `fd->prefix` for an input path: the name after the last `/` (`-` for stdin). Names
/// generated for records stored without one are `<prefix>:<number>`.
pub fn name_prefix(path: &str) -> Vec<u8> {
    let base = path
        .rfind(|c: char| c.is_ascii() && crate::io::is_path_sep(c as u8))
        .map_or(path, |i| &path[i + 1..]);
    // `cram_to_bam` truncates the prefix so a name fits BAM_MAX_QNAME_LEN (254).
    base.as_bytes()[..base.len().min(254 - 21)].to_vec()
}

/// Converts CRAM records to raw BAM records (see the module docs).
pub struct CramRaw<'a> {
    // Kept for the API: callers tie a converter to the header it was made for.
    header: std::marker::PhantomData<&'a sam::Header>,
    n_targets: usize,
    core_only: bool,
    md_nm: bool,
    scratch: BamScratch,
    md: Vec<u8>,
    tail: Vec<u8>,
    rec: Vec<u8>,
}

impl<'a> CramRaw<'a> {
    /// `core_only` leaves out names, sequences, qualities and tags (minimal decoding);
    /// `prefix` is the input's [`name_prefix`].
    pub fn new(header: &'a sam::Header, core_only: bool, prefix: &[u8]) -> Self {
        let mut scratch = BamScratch::default();
        scratch.name_prefix = prefix.to_vec();
        Self {
            header: std::marker::PhantomData,
            n_targets: header.reference_sequences().len(),
            core_only,
            md_nm: true,
            scratch,
            md: Vec::new(),
            tail: Vec::new(),
            rec: Vec::new(),
        }
    }

    /// Leaves out MD/NM generation: htslib `CRAM_OPT_DECODE_MD = 0` (`--input-fmt-option
    /// decode_md=0`; `samtools mpileup` and `fastq` set it). As in htslib's `cram_decode_aux`,
    /// `cF` is still dropped. (htslib would still fill in `MD*`/`NM*` placeholder tags, which
    /// htslib 1.25 never writes.)
    pub fn without_md_nm(mut self) -> Self {
        self.md_nm = false;
        self
    }

    /// The raw BAM record for `record`.
    pub fn encode(&mut self, record: &cram::Record<'_>) -> io::Result<&[u8]> {
        record.encode_bam(&mut self.rec, &mut self.scratch, self.core_only)?;
        let reference = record
            .slice_reference()
            .map(|(r, start)| (r, start, record.slice_reference_n_free()));
        self.fixup(reference, record.series_read_group().is_some())?;
        Ok(&self.rec)
    }

    fn fixup(&mut self, reference: Option<SliceRef<'_>>, series_rg: bool) -> io::Result<()> {
        let rec = &mut self.rec;
        let (tid, mtid) = (rec.tid(), rec.mtid());
        if tid >= self.n_targets as i32 || mtid >= self.n_targets as i32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid reference sequence ID",
            ));
        }
        let flag = rec.flag();
        // htslib decodes the mate reference of an unpaired CRAM record as `*` (it keeps
        // PNEXT/TLEN).
        if flag & BAM_FPAIRED == 0 {
            rec[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        }
        // Unmapped CRAM records decode with MAPQ 0 (the MQ series is not stored for them).
        if flag & BAM_FUNMAP != 0 && rec[9] == 255 {
            rec[9] = 0;
        }
        if self.core_only {
            return Ok(());
        }
        if !self.md_nm {
            drop_cf(rec, &self.scratch);
            return Ok(());
        }
        fill_md(
            rec,
            &self.scratch,
            reference,
            series_rg,
            &mut self.md,
            &mut self.tail,
        );
        Ok(())
    }
}

/// `cram_decode_aux`'s `cF` drop without MD/NM generation (`decode_md=0`).
fn drop_cf(rec: &mut Vec<u8>, scratch: &BamScratch) {
    let fields = &scratch.fields;
    // htslib drops a `cF:C` (one byte) tag only.
    let Some(i) = fields
        .iter()
        .position(|f| f.0 == *b"cF")
        .filter(|&i| rec[fields[i].1 + 2] == b'C')
    else {
        return;
    };
    // An overflowing CIGAR's CG tag follows the stored tags (it is not among `fields`).
    let end = match fields.get(i + 1) {
        Some(f) => f.1,
        None if scratch.cigar.len() > 0xffff => rec.len() - (8 + 4 * scratch.cigar.len()),
        None => rec.len(),
    };
    rec.drain(fields[i].1..end);
}

/// A record's slice reference: its bases, the 1-based position of `bases[0]`, and the indices
/// the reader found free of `N`.
type SliceRef<'r> = (&'r [u8], usize, std::ops::Range<usize>);

/// [`crate::cram_md::fill`] on raw bytes: drop `cF`, then add `MD`/`NM` (unless present or
/// `cF` says not to) after the stored tags, with a read group from the header moved after them.
/// `reference` is the slice's reference as `(bases, 1-based position of bases[0])`; without
/// one only `cF` is dropped.
fn fill_md(
    rec: &mut Vec<u8>,
    scratch: &BamScratch,
    reference: Option<SliceRef<'_>>,
    series_rg: bool,
    md: &mut Vec<u8>,
    tail: &mut Vec<u8>,
) {
    // An overflowing CIGAR's CG tag stays last (where `encode_bam` put it).
    tail.clear();
    if scratch.cigar.len() > 0xffff {
        let cg = rec.len() - (8 + 4 * scratch.cigar.len());
        tail.extend_from_slice(&rec[cg..]);
        rec.truncate(cg);
    }
    // The tags as `encode_bam` wrote them: no scan of the aux data needed.
    let fields = &scratch.fields;
    let len = rec.len();
    let range = |i: usize| (fields[i].1, fields.get(i + 1).map_or(len, |f| f.1));
    // htslib drops a `cF:C` (one byte) tag only.
    let cf_at = fields
        .iter()
        .position(|f| f.0 == *b"cF")
        .filter(|&i| rec[fields[i].1 + 2] == b'C');
    let cf_range = cf_at.map(range);
    let cf = cf_range.map_or(0, |(s, _)| aux2i(&rec[s + 2..]) as u32);
    let has_md = cf & 1 != 0 || fields.iter().any(|f| f.0 == *b"MD");
    let has_nm = cf & 2 != 0 || fields.iter().any(|f| f.0 == *b"NM");
    let flag = rec.flag();
    // `rpos`: the record's position as an index into `reference`.
    let at = reference.and_then(|(r, start, n_free)| {
        let rpos = i64::from(rec.pos()) - (start as i64 - 1);
        (rec.tid() >= 0 && rec.pos() >= 0 && rpos >= 0).then_some((r, rpos as usize, n_free))
    });
    let Some((reference, mut rpos, n_free)) =
        at.filter(|_| !(has_md && has_nm) && flag & BAM_FUNMAP == 0 && rec.l_seq() != 0)
    else {
        if let Some((s, e)) = cf_range {
            rec.drain(s..e);
        }
        rec.extend_from_slice(tail);
        return;
    };

    let seq = &scratch.seq[..];
    let mut qpos = 0usize;
    md.clear();
    let mut dist: u32 = 0;
    let mut nm: u64 = 0;
    let rbase = |i: usize| reference.get(i).map(|b| b.to_ascii_uppercase());
    for &w in &scratch.cigar {
        let len = (w >> 4) as usize;
        match w & 0xf {
            0 | 7 | 8 => {
                // A reference `N` is a mismatch whatever the read has (htslib's
                // `cram_decode_seq`); the reader found where the reference has none.
                let n_free = n_free.start <= rpos && rpos + len <= n_free.end;
                // Fast path: the whole op matches the reference (the common case).
                if let (Some(q), Some(r)) =
                    (seq.get(qpos..qpos + len), reference.get(rpos..rpos + len))
                    && (q == r || q.eq_ignore_ascii_case(r))
                    && (n_free || !has_ref_n(r))
                {
                    dist += len as u32;
                } else {
                    let mut k = 0;
                    while k < len {
                        // Identical bytes match; skip them a word at a time.
                        let q = seq.get(qpos + k..).unwrap_or_default();
                        let r = reference.get(rpos + k..).unwrap_or_default();
                        let n = (len - k).min(q.len()).min(r.len());
                        let same = common_prefix(&q[..n], &r[..n]);
                        let same = if !n_free && has_ref_n(&r[..same]) {
                            r[..same]
                                .iter()
                                .position(|&b| b | 0x20 == b'n')
                                .unwrap_or(same)
                        } else {
                            same
                        };
                        dist += same as u32;
                        k += same;
                        if k >= len {
                            break;
                        }
                        let q = seq.get(qpos + k).map(|b| b.to_ascii_uppercase());
                        match (q, rbase(rpos + k)) {
                            (Some(q), Some(r)) if q == r && r != b'N' => dist += 1,
                            (_, Some(r)) => {
                                push_u32(md, dist);
                                md.push(r);
                                dist = 0;
                                nm += 1;
                            }
                            (_, None) => dist += 1,
                        }
                        k += 1;
                    }
                }
                qpos += len;
                rpos += len;
            }
            1 => {
                qpos += len;
                nm += len as u64;
            }
            4 => qpos += len,
            2 => {
                push_u32(md, dist);
                md.push(b'^');
                for k in 0..len {
                    md.push(rbase(rpos + k).unwrap_or(b'N'));
                }
                dist = 0;
                nm += len as u64;
                rpos += len;
            }
            3 => rpos += len,
            _ => {}
        }
    }
    push_u32(md, dist);

    // The read group decoded from the CRAM RG data series (`encode_bam` wrote it last) goes
    // after the generated MD/NM, as htslib adds it; stored tags, an `RG` among them, stay put.
    let rg_range = fields.len().checked_sub(1).filter(|_| series_rg).map(range);
    // Keep RG's bytes after the CG tail in `tail`, drop cF and RG (the later range first),
    // then append MD, NM, RG and CG.
    let cg_len = tail.len();
    if let Some((s, e)) = rg_range {
        tail.extend_from_slice(&rec[s..e]);
    }
    let mut cut = [cf_range, rg_range];
    cut.sort_by_key(|r| std::cmp::Reverse(r.map(|(s, _)| s)));
    for (s, e) in cut.into_iter().flatten() {
        rec.drain(s..e);
    }
    if !has_md {
        rec.extend_from_slice(b"MDZ");
        rec.extend_from_slice(md);
        rec.push(0);
    }
    if !has_nm {
        // htslib stores NM with the smallest integer type that fits; SAM prints `i` anyway.
        rec.extend_from_slice(b"NM");
        if nm <= u64::from(u8::MAX) {
            rec.push(b'C');
            rec.push(nm as u8);
        } else if nm <= u64::from(u16::MAX) {
            rec.push(b'S');
            rec.extend_from_slice(&(nm as u16).to_le_bytes());
        } else {
            rec.push(b'I');
            rec.extend_from_slice(&(nm as u32).to_le_bytes());
        }
    }
    rec.extend_from_slice(&tail[cg_len..]);
    rec.extend_from_slice(&tail[..cg_len]);
}

/// A raw record as [`CramRaw::encode`] gives it, decoded into `record`.
pub(crate) fn decode_buf(
    raw: &[u8],
    record: &mut noodles::sam::alignment::RecordBuf,
) -> io::Result<()> {
    let mut src = raw;
    noodles::bam::record::codec::decoder::decode(&mut src, record)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

/// Whether reference bases `r` hold an `N` (either case), for reads outside the window the
/// reader already checked.
fn has_ref_n(r: &[u8]) -> bool {
    memchr::memchr2(b'N', b'n', r).is_some()
}

/// The length of the common prefix of `a` and `b` (equal lengths), compared 8 bytes at a time.
fn common_prefix(a: &[u8], b: &[u8]) -> usize {
    let n = a.len().min(b.len());
    let (wa, _) = a[..n].as_chunks::<8>();
    let (wb, _) = b[..n].as_chunks::<8>();
    let mut i = 0;
    for (x, y) in wa.iter().zip(wb) {
        let d = u64::from_le_bytes(*x) ^ u64::from_le_bytes(*y);
        if d != 0 {
            return i + (d.trailing_zeros() / 8) as usize;
        }
        i += 8;
    }
    while i < n && a[i] == b[i] {
        i += 1;
    }
    i
}

/// Append the decimal digits of `n`.
/// One container's records as raw BAM records (concatenated; `ends[i]` is where record `i`
/// ends), and the error that stopped decoding it, if any.
#[derive(Default)]
struct Batch {
    recs: Vec<u8>,
    ends: Vec<usize>,
    err: Option<io::Error>,
    /// Log lines of the decode, printed when the consumer reaches the container.
    log: Vec<u8>,
}

/// What the decode threads need: the header, the reference for slice decoding (`decode_repo`),
/// minimal decoding, the input's [`name_prefix`], and how many threads.
pub(crate) struct Threads<'a> {
    pub header: &'a sam::Header,
    pub decode_repo: &'a fasta::Repository,
    pub minimal: bool,
    /// Full decoding without the tags ([`crate::io::AlignmentReader::set_cram_skip_tags`]).
    pub skip_tags: bool,
    /// Generate `MD`/`NM` (htslib `CRAM_OPT_DECODE_MD`).
    pub md_nm: bool,
    /// Skip slice reference MD5 verification (htslib `CRAM_OPT_IGNORE_MD5`).
    pub ignore_md5: bool,
    pub prefix: &'a [u8],
    pub workers: usize,
}

/// [`crate::io::AlignmentReader::for_each_raw_cram`] with containers decoded on worker
/// threads.
#[allow(clippy::too_many_arguments)]
#[inline]
pub(crate) fn for_each_threaded<R, F>(
    reader: &mut cram::io::Reader<R>,
    header: &sam::Header,
    minimal: bool,
    skip_tags: bool,
    md_nm: bool,
    prefix: &[u8],
    workers: usize,
    f: F,
) -> io::Result<bool>
where
    R: Read,
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    let decode_repo = reader.reference_sequence_repository().clone();
    let ignore_md5 = reader.ignore_md5();
    let t = Threads {
        header,
        decode_repo: &decode_repo,
        minimal,
        skip_tags,
        md_nm,
        ignore_md5,
        prefix,
        workers,
    };
    for_each_threaded_with(
        &t,
        |c| reader.read_container(c).map(|n| (n != 0).then_some(())),
        &|_, _| true,
        &|_, _| true,
        f,
    )
}

/// The threaded loop. `next` reads the next container (in the order a sequential loop would
/// visit them) with a value `Q` that goes with it, or `None` at the end. A worker encodes the
/// records `pre` keeps and passes on the raw records `post` keeps. This thread passes them to
/// `f` in container order, so what `f` sees and the error returned are those of the sequential
/// loop: a container's decode error comes after its records decoded before it, and a read error
/// after every container before it. Reading runs a few containers ahead of `f`.
#[inline]
pub(crate) fn for_each_threaded_with<Q, N, P, K, F>(
    t: &Threads<'_>,
    mut next: N,
    pre: &P,
    post: &K,
    mut f: F,
) -> io::Result<bool>
where
    Q: Send,
    N: FnMut(&mut cram::io::reader::Container) -> io::Result<Option<Q>>,
    P: Fn(&Q, &cram::Record<'_>) -> bool + Sync,
    K: Fn(&Q, &[u8]) -> bool + Sync,
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    for_each_threaded_with_dyn(t, &mut next, pre, post, &mut f)
}

type NextContainer<'a, Q> =
    dyn FnMut(&mut cram::io::reader::Container) -> io::Result<Option<Q>> + 'a;

pub(crate) fn for_each_threaded_with_dyn<Q: Send>(
    t: &Threads<'_>,
    next: &mut NextContainer<'_, Q>,
    pre: &(dyn Fn(&Q, &cram::Record<'_>) -> bool + Sync),
    post: &(dyn Fn(&Q, &[u8]) -> bool + Sync),
    f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<bool> {
    let (job_tx, job_rx) = mpsc::channel::<(usize, cram::io::reader::Container, Q)>();
    let (done_tx, done_rx) = mpsc::channel();
    let job_rx = Mutex::new(job_rx);
    // Set once `f` has what it wants (or the loop failed): the containers still queued or being
    // decoded are not needed, so workers drop them (`samtools head` stops after its records).
    let stop = AtomicBool::new(false);

    std::thread::scope(|s| {
        for _ in 0..t.workers.max(1) {
            let done_tx = done_tx.clone();
            let job_rx = &job_rx;
            let stop = &stop;
            s.spawn(move || {
                let mut conv = CramRaw::new(t.header, t.minimal, t.prefix);
                let skip_tags = t.skip_tags && !t.minimal;
                if skip_tags || !t.md_nm {
                    conv = conv.without_md_nm();
                }
                // Decode messages wait for the consumer, which prints them in file order.
                cram::samx_log::capture();
                loop {
                    let job = job_rx.lock().expect("unpoisoned").recv();
                    let Ok((i, container, q)) = job else { break };
                    if stop.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut batch = Batch::default();
                    let result = panic::catch_unwind(AssertUnwindSafe(|| {
                        let mut visit = |rec: &cram::Record<'_>| {
                            if stop.load(Ordering::Relaxed) {
                                return Ok(false);
                            }
                            if pre(&q, rec) {
                                let raw = conv.encode(rec)?;
                                if post(&q, raw) {
                                    batch.recs.extend_from_slice(raw);
                                    batch.ends.push(batch.recs.len());
                                }
                            }
                            Ok(true)
                        };
                        if skip_tags {
                            cram::io::reader::visit_container_without_tags_ignore_md5(
                                t.header,
                                &container,
                                t.decode_repo,
                                t.ignore_md5,
                                &mut visit,
                            )
                        } else {
                            cram::io::reader::visit_container_with_ignore_md5(
                                t.header,
                                &container,
                                t.decode_repo,
                                t.minimal,
                                t.ignore_md5,
                                &mut visit,
                            )
                        }
                    }));
                    batch.log = cram::samx_log::take();
                    match result {
                        Ok(r) => batch.err = r.err(),
                        Err(p) => {
                            // Unblock the reading thread (it stops on this error), then let the
                            // scope re-raise the panic, as the sequential loop would panic.
                            let failed = Batch {
                                err: Some(io::Error::other("CRAM decode thread panicked")),
                                ..Batch::default()
                            };
                            let _ = done_tx.send((i, container, failed));
                            panic::resume_unwind(p);
                        }
                    }
                    if done_tx.send((i, container, batch)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(done_tx);
        let r = run_in_order(next, &job_tx, &done_rx, 2 * t.workers.max(1), f);
        stop.store(true, Ordering::Relaxed);
        // Ends the workers once the queue is drained.
        drop(job_tx);
        r
    })
}

type Job<Q> = (usize, cram::io::reader::Container, Q);

/// The reading and in-order side of [`for_each_threaded_with`]: at most `ahead` containers are
/// being decoded at once.
fn run_in_order<Q>(
    next_container: &mut NextContainer<'_, Q>,
    job_tx: &mpsc::Sender<Job<Q>>,
    done_rx: &mpsc::Receiver<(usize, cram::io::reader::Container, Batch)>,
    ahead: usize,
    f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<bool> {
    let mut spare: Vec<cram::io::reader::Container> = Vec::new();
    let mut ready = BTreeMap::new();
    let (mut sent, mut next) = (0, 0);
    let mut read_err = None;
    let mut eof = false;
    loop {
        while !eof && read_err.is_none() && sent - next < ahead {
            let mut container = spare.pop().unwrap_or_default();
            match next_container(&mut container) {
                Ok(None) => eof = true,
                Ok(Some(q)) => {
                    if job_tx.send((sent, container, q)).is_err() {
                        return Err(io::Error::other("CRAM decode thread failed"));
                    }
                    sent += 1;
                }
                Err(e) => read_err = Some(e),
            }
        }
        if next == sent {
            break;
        }
        let batch = loop {
            if let Some(b) = ready.remove(&next) {
                break b;
            }
            let Ok((i, container, b)) = done_rx.recv() else {
                return Err(io::Error::other("CRAM decode thread failed"));
            };
            spare.push(container);
            ready.insert(i, b);
        };
        next += 1;
        let Batch {
            recs,
            ends,
            err,
            log,
        } = batch;
        if !log.is_empty() {
            use std::io::Write;
            let _ = io::stderr().lock().write_all(&log);
        }
        let mut start = 0;
        for end in ends {
            if !f(&recs[start..end])? {
                return Ok(false);
            }
            start = end;
        }
        if let Some(e) = err {
            return Err(e);
        }
    }
    read_err.map_or(Ok(true), Err)
}

fn push_u32(out: &mut Vec<u8>, n: u32) {
    super::sam::push_u64(out, u64::from(n));
}

#[cfg(test)]
mod tests {
    use super::common_prefix;

    #[test]
    fn common_prefix_matches_bytewise() {
        let a = b"ACGTACGTACGTACGTACGTAC";
        for i in 0..=a.len() {
            for j in 0..a.len() {
                let mut b = a.to_vec();
                b[j] ^= 0x20;
                let n = i.min(b.len());
                let want = (0..n).find(|&k| a[k] != b[k]).unwrap_or(n);
                assert_eq!(common_prefix(&a[..n], &b[..n]), want, "{i} {j}");
            }
        }
    }
}
