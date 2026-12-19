//! `samx view --output-fmt-option reuse-blocks=1` (off by default): BAM to BAM conversion that
//! passes on the compressed BGZF blocks whose records are all kept, unchanged.
//!
//! Every input block is still inflated (its CRC32 is checked, its records are validated as
//! `bam_read1` does and run through the filters), but a block whose bytes are all complete,
//! kept, unchanged records goes to the output as it is, without compressing it again. Any other
//! block (the one holding the end of the header, one with a record that starts or ends in
//! another block, one that lost a record or has one `bam_read1` repairs) is written the usual
//! way, record by record. The decompressed output is the same as without the option; the
//! compressed bytes are not (reused blocks keep the input's compression level and boundaries,
//! and a block is never merged with the records before it).

use std::io::{self, BufReader, Read, Seek, SeekFrom};

use samx_core::bgzf_out::{BgzfWriter, RawBlockReader};
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, Format, open_output};
use samx_core::sort::OtfIndex;
use samx_core::sort::record::{RawRecord as _, from_bam_block};

use super::filter::{FilterError, Filters};
use super::opts::{Exit, OutKind, Settings, errno_text, error};

/// A BGZF block holds `header + deflate data + CRC32 + ISIZE`; shorter ones cannot be reused.
const MIN_BLOCK: usize = 18 + 8;

/// Why copying stopped: reading the input (a bad block or record, or the filter) or writing.
#[derive(Debug)]
pub(super) enum Fail {
    Read(io::Error),
    Write(io::Error),
}

fn corrupt() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "[E::bam_read1] Corrupted BAM record",
    )
}

fn truncated() -> io::Error {
    io::Error::new(
        io::ErrorKind::UnexpectedEof,
        "[E::bam_read1] Truncated BAM record",
    )
}

/// Whether a (validated) record is written: `Ok(false)` drops it.
type Keep<'a> = Box<dyn FnMut(&[u8]) -> io::Result<bool> + 'a>;

/// Copies the blocks after a BAM header, reusing the ones nothing changes in.
pub(super) struct Copier<'a> {
    w: BgzfWriter,
    n_targets: i32,
    keep: Keep<'a>,
    /// `--write-index`: the index being built (its header too).
    index: Option<(OtfIndex, &'a Header)>,
    /// The start of a record whose end is in the next block.
    carry: Vec<u8>,
    /// The record being judged.
    scratch: Vec<u8>,
    /// The current block's kept records as `bam_write1` writes them (length first).
    kept: Vec<u8>,
    /// Where the current block's complete records lie (start of the length, end).
    spans: Vec<(usize, usize)>,
    /// Blocks passed on as they were.
    #[cfg_attr(not(test), allow(dead_code))]
    pub reused: usize,
    /// Blocks written again record by record.
    #[cfg_attr(not(test), allow(dead_code))]
    pub rewritten: usize,
}

impl<'a> Copier<'a> {
    /// `w` has had the header written and flushed (and the index started, if one is wanted).
    pub(super) fn new(
        w: BgzfWriter,
        n_targets: i32,
        keep: Keep<'a>,
        index: Option<(OtfIndex, &'a Header)>,
    ) -> Self {
        Self {
            w,
            n_targets,
            keep,
            index,
            carry: Vec::new(),
            scratch: Vec::new(),
            kept: Vec::new(),
            spans: Vec::new(),
            reused: 0,
            rewritten: 0,
        }
    }

    /// The writer, to finish, and the index.
    pub(super) fn into_parts(self) -> (BgzfWriter, Option<OtfIndex>) {
        (self.w, self.index.map(|(ix, _)| ix))
    }

    /// Copy every block `blocks` has left; the first block's first `skip` bytes are not records
    /// (the end of the header).
    pub(super) fn copy<R: Read>(
        &mut self,
        blocks: &mut RawBlockReader<R>,
        mut skip: usize,
    ) -> Result<(), Fail> {
        while let Some((raw, data)) = blocks.next_block().map_err(Fail::Read)? {
            self.block(raw, &data, std::mem::take(&mut skip))?;
        }
        if self.carry.is_empty() {
            Ok(())
        } else {
            Err(Fail::Read(truncated()))
        }
    }

    /// Validate `body` as `bam_read1` does and ask the filter. A kept record goes, as it is
    /// written, to `self.kept`. Returns whether it was kept, and whether that is `body` as it was.
    fn judge(&mut self, body: &[u8]) -> Result<(bool, bool), Fail> {
        self.scratch.clear();
        self.scratch.extend_from_slice(body);
        from_bam_block(&mut self.scratch, self.n_targets)
            .map_err(|e| Fail::Read(io::Error::new(io::ErrorKind::InvalidData, e.0)))?;
        if !(self.keep)(&self.scratch).map_err(Fail::Read)? {
            return Ok((false, false));
        }
        let len = self.scratch.len() as u32;
        self.kept.extend_from_slice(&len.to_le_bytes());
        self.kept.extend_from_slice(&self.scratch);
        Ok((true, self.scratch == body))
    }

    /// Take the rest of the record `self.carry` starts from `data[pos..]`, and write it if it is
    /// complete. Returns where the next record starts (the end of `data` while it goes on).
    fn finish_carry(&mut self, data: &[u8], mut pos: usize) -> Result<usize, Fail> {
        if self.carry.len() < 4 {
            let take = (4 - self.carry.len()).min(data.len() - pos);
            self.carry.extend_from_slice(&data[pos..pos + take]);
            pos += take;
            if self.carry.len() < 4 {
                return Ok(pos);
            }
        }
        let len = i32::from_le_bytes([self.carry[0], self.carry[1], self.carry[2], self.carry[3]]);
        if len < 32 {
            return Err(Fail::Read(corrupt()));
        }
        let total = 4 + len as usize;
        let take = (total - self.carry.len()).min(data.len() - pos);
        self.carry.extend_from_slice(&data[pos..pos + take]);
        pos += take;
        if self.carry.len() == total {
            let carry = std::mem::take(&mut self.carry);
            self.kept.clear();
            let r = self.judge(&carry[4..]).and_then(|_| self.write_kept());
            self.carry = carry;
            self.carry.clear();
            r?;
        }
        Ok(pos)
    }

    /// One block: `raw` as stored, `data` inflated, the first `skip` bytes of which are not
    /// records.
    fn block(&mut self, raw: Vec<u8>, data: &[u8], skip: usize) -> Result<(), Fail> {
        let mut pos = skip.min(data.len());
        // The block must be nothing but complete records to be passed on.
        let mut clean = skip == 0 && self.carry.is_empty();
        if !self.carry.is_empty() {
            pos = self.finish_carry(data, pos)?;
        }
        self.kept.clear();
        self.spans.clear();
        let mut all_same = true;
        while pos < data.len() {
            let rest = &data[pos..];
            let total = match rest.first_chunk::<4>() {
                Some(l) => {
                    let len = i32::from_le_bytes(*l);
                    if len < 32 {
                        return Err(Fail::Read(corrupt()));
                    }
                    4 + len as usize
                }
                None => usize::MAX,
            };
            if rest.len() < total {
                self.carry.extend_from_slice(rest);
                clean = false;
                break;
            }
            let (kept, same) = self.judge(&rest[4..total])?;
            all_same &= kept && same;
            self.spans.push((pos, pos + total));
            pos += total;
        }
        // The footer's ISIZE must agree with what the block inflated to.
        let n = raw.len();
        let isize_ok = n >= MIN_BLOCK && raw[n - 4..] == (data.len() as u32).to_le_bytes();
        if clean && all_same && !self.spans.is_empty() && isize_ok {
            self.reused += 1;
            self.pass(raw, data)
        } else {
            self.rewritten += 1;
            self.write_kept()
        }
    }

    /// Write `raw`, whose `data` is all kept records, as it is.
    fn pass(&mut self, raw: Vec<u8>, data: &[u8]) -> Result<(), Fail> {
        self.kept.clear();
        if let Some((ix, header)) = self.index.as_mut() {
            // The entries belong to the block that follows, so nothing may be pending.
            self.w.flush().map_err(Fail::Write)?;
            for &(start, end) in &self.spans {
                self.w.set_raw_offset(end);
                ix.push(&mut self.w, header, &data[start + 4..end])
                    .map_err(Fail::Write)?;
            }
        }
        self.w.write_raw_block(raw, data.len()).map_err(Fail::Write)
    }

    /// Write the kept records of `self.kept` (and index them).
    fn write_kept(&mut self) -> Result<(), Fail> {
        let kept = std::mem::take(&mut self.kept);
        let mut at = 0;
        let mut res = Ok(());
        while at < kept.len() {
            let n = u32::from_le_bytes([kept[at], kept[at + 1], kept[at + 2], kept[at + 3]]);
            let end = at + 4 + n as usize;
            if let Err(e) = self.put(&kept[at + 4..end]) {
                res = Err(e);
                break;
            }
            at = end;
        }
        self.kept = kept;
        self.kept.clear();
        res
    }

    /// `bam_write1` of one record, and its index entry.
    fn put(&mut self, rec: &[u8]) -> Result<(), Fail> {
        if rec.l_read_name() > 255 {
            eprintln!(
                "[E::bam_write1] QNAME \"{}\" is longer than 254 characters",
                String::from_utf8_lossy(rec.qname())
            );
            return Err(Fail::Write(io::Error::other(
                "Value too large for defined data type",
            )));
        }
        self.w.flush_try(4 + rec.len()).map_err(Fail::Write)?;
        self.w
            .write(&(rec.len() as u32).to_le_bytes())
            .map_err(Fail::Write)?;
        self.w.write(rec).map_err(Fail::Write)?;
        if let Some((ix, header)) = self.index.as_mut() {
            ix.push(&mut self.w, header, rec).map_err(Fail::Write)?;
        }
        Ok(())
    }
}

/// `stream_view`'s messages for a failed read (the cases of the unthreaded record path).
fn read_failed(s: &Settings, e: &io::Error) -> Exit {
    if let Some(x) = samx_core::filter::as_filter_error(e) {
        let suffix = if x.0 == "ENOENT" {
            ": No such file or directory"
        } else {
            ""
        };
        error(format!("error reading file \"{}\"{suffix}", s.fn_in));
        return Exit(1);
    }
    let msg = e.to_string();
    let suffix = if msg.starts_with("[E::") {
        eprintln!("{msg}");
        if msg.starts_with("[E::bam_read1]") {
            String::new()
        } else {
            ": Invalid argument".to_string()
        }
    } else if samx_core::hts_log::is_os_error(e) {
        format!(": {}", errno_text(e))
    } else {
        String::new()
    };
    error(format!("error reading file \"{}\"{suffix}", s.fn_in));
    Exit(1)
}

/// `check_sam_write1`, then `stream_view`'s read error, both with htslib's errno.
fn write_failed(s: &Settings, e: &io::Error) -> Exit {
    let push = e
        .get_ref()
        .and_then(|x| x.downcast_ref::<samx_core::sort::IndexPushError>());
    if let Some(p) = push {
        eprintln!("{p}");
    }
    let suffix = if let Some(p) = push {
        if p.0.contains("cannot be stored in a bai index") {
            ": Numerical result out of range".to_string()
        } else {
            String::new()
        }
    } else if samx_core::hts_log::is_os_error(e) {
        format!(": {}", errno_text(e))
    } else {
        String::new()
    };
    match s.fn_out.as_deref() {
        Some(f) => error(format!("writing to \"{f}\" failed{suffix}")),
        None => error(format!("writing to standard output failed{suffix}")),
    }
    error(format!("error reading file \"{}\"{suffix}", s.fn_in));
    Exit(1)
}

/// The view run for BAM to BAM output with `reuse-blocks=1`, called with the header read and
/// edited and nothing else done. `Ok(None)`: this run is not one it handles (nothing has been
/// opened or written), so the usual path takes it. `Ok(Some(status))`: it ran, with the exit
/// status the usual path would end with.
pub(super) fn try_run(
    s: &Settings,
    header: &mut Header,
    reader: &mut AlignmentReader,
    regions: &[String],
) -> Result<Option<u8>, Exit> {
    if !s.ga.reuse_blocks {
        return Ok(None);
    }
    let spec = s.out_spec(s.fn_out.as_deref());
    let named_out = s
        .fn_out
        .as_deref()
        .is_some_and(|f| !f.is_empty() && f != "-");
    let eligible = reader.format() == Format::Bam
        && s.fn_in != samx_core::io::STDIO
        && !s.fn_in.starts_with("/dev/fd/")
        && !s.fn_in.starts_with("/proc/self/fd/")
        && matches!(spec.kind, OutKind::Bam)
        && spec.header
        && spec.level != Some(0)
        // Only the records go through, sequentially, as they are.
        && regions.is_empty()
        && !s.is_count
        && !s.is_header_only
        && s.fn_un_out.is_none()
        && s.fn_counts.is_none()
        && !s.multi_region
        && !s.fetch_pairs
        && !s.has_index_file
        && s.bed.is_none()
        && !s.unmap
        && s.add_flag == 0
        && s.remove_flag == 0
        && s.keep_tag.is_none()
        && s.remove_tag.is_none()
        && !s.remove_b
        && s.sanitize == 0
        && s.subsam_frac <= 0.0
        && !s.ga.in_opts.iter().any(|(n, _)| n == "filter")
        // `--write-index` needs a file to name the index after.
        && (named_out || !s.ga.write_index);
    if !eligible {
        return Ok(None);
    }
    // Where the records start, and a handle of its own to read from there.
    let Some(start) = reader.bam_stream().map(|r| r.tell()) else {
        return Ok(None);
    };
    let Ok(mut file) = samx_core::io::open_file(&s.fn_in) else {
        return Ok(None);
    };
    #[cfg(windows)]
    if !samx_core::io::is_disk_file(&file) {
        return Ok(None);
    }
    let seekable = file.metadata().is_ok_and(|m| m.is_file())
        && file.seek(SeekFrom::Start(start >> 16)).is_ok();
    if !seekable {
        return Ok(None);
    }
    // Stop `reader`'s background BGZF read-ahead thread now that reuse-blocks is taking over.
    if let Some(bgzf) = reader.bam_stream() {
        bgzf.stop_read_thread();
    }

    let threads = s.ga.threads().max(0) as usize;
    let threads = if threads > 0 { threads.max(2) } else { 1 };
    let path = s.fn_out.as_deref();
    let name = path.unwrap_or("-");
    // `hts_open` opens the name before `##idx##`.
    let file_name = name.split_once("##idx##").map_or(name, |(f, _)| f);
    let out = open_output(file_name).map_err(|e| {
        samx_core::hts_log::create_failed(file_name, &e);
        let shown = path.unwrap_or("standard output");
        let msg = errno_text(&e);
        if msg.starts_with("failed to open") {
            error(msg);
        } else {
            error(format!("failed to open \"{shown}\" for writing: {msg}"));
        }
        Exit(1)
    })?;
    let mut w = BgzfWriter::new(out, spec.level.map_or(-1, |n| i32::from(n.min(9))), threads);
    if !s.no_pg {
        header.add_pg(&samx_core::pg::command_line()).map_err(|_| {
            error("failed to add PG line to the header");
            Exit(1)
        })?;
    }
    let header: &Header = header;
    w.write(&header.to_bam_bytes())
        .and_then(|()| w.flush())
        .map_err(|e| {
            eprintln!("[main_samview] failed to write the SAM header: {e}");
            Exit(1)
        })?;
    // `auto_index` for a BAM output: CSI unless the name asks for BAI.
    let mut index = None;
    let mut index_name = None;
    if s.ga.write_index {
        let (iname, min_shift) = match name.split_once("##idx##") {
            Some((_, i)) => (i.to_string(), if i.ends_with(".bai") { 0 } else { 14 }),
            None => (format!("{name}.csi"), 14),
        };
        let pool = s.ga.threads_given && s.ga.nthreads > 0;
        let ix = OtfIndex::start(&mut w, header, min_shift, true, true, pool);
        index = Some((ix, header));
        index_name = Some(iname);
    }

    let filters = Filters {
        s,
        libraries: super::filter::read_group_libraries(header),
        bed_post_filter: false,
    };
    let names = samx_core::raw::ref_names(header);
    let n_targets = header.parsed().reference_sequences().len() as i32;
    let mut copier = Copier::new(
        w,
        n_targets,
        Box::new(
            |rec: &[u8]| match filters.rejects_raw(header, &names, rec) {
                Ok(rejected) => Ok(!rejected),
                Err(FilterError::Expr(m)) => Err(super::expr_io_error(m)),
            },
        ),
        index,
    );
    let mut blocks = RawBlockReader::with_threads(
        BufReader::with_capacity(1 << 16, file),
        start >> 16,
        threads,
    );
    let copied = copier.copy(&mut blocks, (start & 0xffff) as usize);
    let (w, index) = copier.into_parts();
    match copied {
        Ok(()) => {}
        Err(Fail::Read(e)) => return Err(read_failed(s, &e)),
        Err(Fail::Write(e)) => return Err(write_failed(s, &e)),
    }

    // `check_sam_close`: htslib's close fails with -1.
    let shown = path.map_or("standard output".to_string(), |f| format!("\"{f}\""));
    let failed = index.as_ref().is_some_and(OtfIndex::failed);
    let mut ret = 0;
    match w.finish() {
        Ok(fin) => {
            let built = if failed {
                Some(Err(String::new()))
            } else {
                fin.index
            };
            if let Some(built) = built {
                // A failed deferred push also fails the close (the writer thread's error).
                let deferred = built.as_ref().is_err_and(String::is_empty);
                if let Some(iname) = index_name
                    && super::save_index(&iname, built).is_err()
                {
                    ret = 1;
                }
                if deferred {
                    error(format!("error closing {shown}: -1"));
                    ret = 1;
                }
            }
        }
        Err(_) => {
            error(format!("error closing {shown}: -1"));
            ret = 1;
        }
    }
    Ok(Some(ret))
}

#[cfg(test)]
mod tests {
    use std::sync::{Arc, Mutex};

    use super::*;

    struct Shared(Arc<Mutex<Vec<u8>>>);

    impl io::Write for Shared {
        fn write(&mut self, b: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(b);
            Ok(b.len())
        }

        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    const N_RECS: usize = 5000;
    const HEADER: &[u8] = b"BAM\x01-not-a-real-header-";

    /// A valid mapped read on reference 0 at position `i`, as `bam_read1` leaves it, with the
    /// length first.
    fn record(i: usize) -> Vec<u8> {
        let name = format!("read{i}\0");
        let l_seq = 20usize;
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(&(i as i32).to_le_bytes());
        b.push(name.len() as u8);
        b.push(30);
        b.extend_from_slice(&0u16.to_le_bytes());
        b.extend_from_slice(&1u16.to_le_bytes());
        b.extend_from_slice(&0u16.to_le_bytes());
        b.extend_from_slice(&(l_seq as u32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&(-1i32).to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes());
        b.extend_from_slice(name.as_bytes());
        b.extend_from_slice(&((l_seq as u32) << 4).to_le_bytes());
        b.extend((0..l_seq / 2).map(|k| (i * 7 + k * 13) as u8));
        b.extend((0..l_seq).map(|k| ((i + k) % 41) as u8));
        from_bam_block(&mut b, 1).unwrap();
        let mut framed = (b.len() as u32).to_le_bytes().to_vec();
        framed.extend_from_slice(&b);
        framed
    }

    /// A BGZF stream of `HEADER` then the records `all`. Records are put in whole blocks while
    /// `i < whole`, and are cut at block ends after that. `header_block`: flush after the header.
    fn input(whole: usize, header_block: bool, level: i32) -> Vec<u8> {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), level, 1);
        w.write(HEADER).unwrap();
        if header_block {
            w.flush().unwrap();
        }
        for i in 0..N_RECS {
            let rec = record(i);
            if i < whole {
                w.flush_try(rec.len()).unwrap();
            }
            w.write(&rec).unwrap();
        }
        w.finish().unwrap();
        buf.lock().unwrap().clone()
    }

    fn all_records() -> Vec<u8> {
        (0..N_RECS).flat_map(record).collect()
    }

    /// Copy `input` (header first) keeping the records `keep` accepts; returns the output
    /// stream, how many blocks were reused and how many written again.
    fn copy(
        input: &[u8],
        header_block: bool,
        keep: impl FnMut(&[u8]) -> io::Result<bool>,
    ) -> Result<(Vec<u8>, usize, usize), Fail> {
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), 9, 1);
        w.write(HEADER).unwrap();
        w.flush().unwrap();
        let mut blocks = RawBlockReader::new(input, 0);
        let mut skip = HEADER.len();
        if header_block {
            let (_, head) = blocks.next_block().unwrap().unwrap();
            assert_eq!(head, HEADER);
            skip = 0;
        }
        let mut c = Copier::new(w, 1, Box::new(keep), None);
        c.copy(&mut blocks, skip)?;
        let (reused, rewritten) = (c.reused, c.rewritten);
        let (w, _) = c.into_parts();
        w.finish().unwrap();
        let out = buf.lock().unwrap().clone();
        Ok((out, reused, rewritten))
    }

    fn decoded(bgzf: &[u8]) -> Vec<u8> {
        samx_core::index::bgzf_decompress(bgzf).unwrap()
    }

    /// The raw blocks of a stream.
    fn raw_blocks(bgzf: &[u8]) -> Vec<Vec<u8>> {
        let mut r = RawBlockReader::new(bgzf, 0);
        let mut v = Vec::new();
        while let Some((raw, _)) = r.next_block().unwrap() {
            v.push(raw);
        }
        v
    }

    fn pos_of(body: &[u8]) -> i32 {
        i32::from_le_bytes([body[4], body[5], body[6], body[7]])
    }

    #[test]
    fn unfiltered_reuses_interior_blocks_verbatim() {
        let inp = input(N_RECS, true, 1);
        let (out, reused, rewritten) = copy(&inp, true, |_| Ok(true)).unwrap();
        let mut want = HEADER.to_vec();
        want.extend(all_records());
        assert_eq!(decoded(&out), want);
        let in_blocks = raw_blocks(&inp);
        let out_blocks = raw_blocks(&out);
        // Header block, the data blocks, all but the header block reused as they were.
        assert!(in_blocks.len() >= 5);
        assert_eq!(reused, in_blocks.len() - 1);
        assert_eq!(rewritten, 0);
        assert_eq!(out_blocks.len(), in_blocks.len());
        assert_eq!(out_blocks[1..], in_blocks[1..]);
    }

    #[test]
    fn filtered_rewrites_only_the_affected_block() {
        let inp = input(N_RECS, true, 1);
        let drop_pos = (N_RECS / 2) as i32;
        let (out, reused, rewritten) = copy(&inp, true, |rec| Ok(pos_of(rec) != drop_pos)).unwrap();
        let mut want = HEADER.to_vec();
        want.extend(
            (0..N_RECS)
                .filter(|&i| i as i32 != drop_pos)
                .flat_map(record),
        );
        assert_eq!(decoded(&out), want);
        let in_blocks = raw_blocks(&inp);
        assert_eq!(rewritten, 1);
        assert_eq!(reused, in_blocks.len() - 2);
        // Every block but the one that lost a record is one of the input's, in order.
        let out_blocks = raw_blocks(&out);
        assert_eq!(out_blocks.len(), in_blocks.len());
        let same = (1..in_blocks.len())
            .filter(|&k| out_blocks[k] == in_blocks[k])
            .count();
        assert_eq!(same, in_blocks.len() - 2);
    }

    #[test]
    fn everything_dropped_writes_no_records() {
        let inp = input(N_RECS, true, 1);
        let (out, reused, _) = copy(&inp, true, |_| Ok(false)).unwrap();
        assert_eq!(decoded(&out), HEADER);
        assert_eq!(reused, 0);
    }

    #[test]
    fn records_across_block_ends_are_carried() {
        // The first third in whole blocks, then records cut at block ends.
        let inp = input(N_RECS / 3, true, 1);
        let (out, reused, rewritten) = copy(&inp, true, |_| Ok(true)).unwrap();
        let mut want = HEADER.to_vec();
        want.extend(all_records());
        assert_eq!(decoded(&out), want);
        assert!(reused >= 1, "{reused} reused");
        assert!(rewritten >= 1, "{rewritten} rewritten");
        // And with one dropped from the cut part.
        let drop_pos = (N_RECS - 100) as i32;
        let (out, _, _) = copy(&inp, true, |rec| Ok(pos_of(rec) != drop_pos)).unwrap();
        let mut want = HEADER.to_vec();
        want.extend(
            (0..N_RECS)
                .filter(|&i| i as i32 != drop_pos)
                .flat_map(record),
        );
        assert_eq!(decoded(&out), want);
    }

    #[test]
    fn header_sharing_the_first_block_is_not_reused() {
        let inp = input(N_RECS, false, 1);
        let (out, reused, rewritten) = copy(&inp, false, |_| Ok(true)).unwrap();
        let mut want = HEADER.to_vec();
        want.extend(all_records());
        assert_eq!(decoded(&out), want);
        let in_blocks = raw_blocks(&inp);
        assert_eq!(rewritten, 1);
        assert_eq!(reused, in_blocks.len() - 1);
        // The header block, the rewritten first block, then the rest as it was.
        assert_eq!(raw_blocks(&out)[2..], in_blocks[1..]);
    }

    #[test]
    fn repaired_record_is_written_as_repaired() {
        // A record whose name has no NUL gets one (`bam_read1`), so its block cannot be reused.
        let mut bad = record(7);
        let l_name = bad[4 + 8] as usize;
        bad.remove(4 + 32 + l_name - 1);
        bad[4 + 8] -= 1;
        let n = (bad.len() - 4) as u32;
        bad[..4].copy_from_slice(&n.to_le_bytes());
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut w = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), 1, 1);
        w.write(HEADER).unwrap();
        w.flush().unwrap();
        for i in 0..N_RECS {
            let rec = if i == 7 { bad.clone() } else { record(i) };
            w.flush_try(rec.len()).unwrap();
            w.write(&rec).unwrap();
        }
        w.finish().unwrap();
        let inp = buf.lock().unwrap().clone();
        let (out, reused, rewritten) = copy(&inp, true, |_| Ok(true)).unwrap();
        let mut want = HEADER.to_vec();
        want.extend(all_records());
        assert_eq!(decoded(&out), want);
        assert_eq!(rewritten, 1);
        assert_eq!(reused, raw_blocks(&inp).len() - 2);
    }

    #[test]
    fn truncated_input_fails_after_the_good_blocks() {
        let inp = input(N_RECS, true, 1);
        let blocks = raw_blocks(&inp);
        let last = blocks.len() - 1;
        let (_, data) = RawBlockReader::new(&blocks[last][..], 0)
            .next_block()
            .unwrap()
            .unwrap();
        // The last block ends 3 bytes into a record.
        let buf = Arc::new(Mutex::new(Vec::new()));
        let mut t = BgzfWriter::new(Box::new(Shared(Arc::clone(&buf))), 1, 1);
        t.write(&data[..data.len() - 3]).unwrap();
        t.finish().unwrap();
        let mut cut = blocks[..last].concat();
        cut.extend_from_slice(&buf.lock().unwrap());
        let err = copy(&cut, true, |_| Ok(true)).unwrap_err();
        assert!(matches!(err, Fail::Read(_)), "{err:?}");
    }
}
