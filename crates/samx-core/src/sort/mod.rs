//! `samtools sort` (`bam_sort_core_ext` and `bam_merge_simple` in samtools 1.25 `bam_sort.c`).
//!
//! Records are read in written BAM form and collected in memory until the `-m` budget (counted
//! as samtools does: `sizeof(bam1_t)` plus the in-memory record size per read) runs out. A full
//! batch is sorted in `-@` chunks in parallel, merged and spilled to a temporary BAM file;
//! at the end the temporary files and the in-memory chunks are merged into the output. Every
//! sort is stable and every merge breaks ties by source order (files first, then in-memory
//! chunks), so the output is the same whatever `-m` and `-@` are, as with samtools.

mod engine;
#[doc(hidden)]
pub mod fuzzing;
mod header;
mod input;
mod merge;
mod merge_header;
mod names;
mod order;
mod output;
pub mod record;

use std::fs::{File, OpenOptions};
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};

pub use crate::bgzf_out::BgzfWriter;
pub use header::update_hd;
pub use input::{Input, OpenError, normalize_sam_record};
pub use merge::{MergeConfig, merge};
pub use order::strnum_cmp;
pub use output::{IndexPushError, OtfIndex, OutKind, RecordWriter};

use crate::header::Header;
use crate::index::IdxFormat;
use engine::{Batch, Merger, Source, sort_blocks};
use input::TempReader;
use order::{ByTag, Coordinate, Order, QueryName, TemplateCoordinate};
use record::{BAM1_T_SIZE, ReadError, mem_l_data};

/// `MAX_TMP_FILES`
const MAX_TMP_FILES: usize = 64;

/// The sort order (`SamOrder`, minus MinHash).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SortOrder {
    Coordinate,
    QueryName {
        natural: bool,
    },
    /// `-t TAG`: `tag` as samtools keeps it (a NUL second byte for a one-character tag).
    Tag {
        tag: [u8; 2],
        by_name: bool,
        natural: bool,
    },
    TemplateCoordinate,
}

/// Everything `bam_sort_core_ext` gets from the command line.
#[derive(Clone, Debug)]
pub struct SortConfig {
    pub input: String,
    pub reference: Option<PathBuf>,
    /// htslib `CRAM_OPT_DECODE_MD` (`--input-fmt-option decode_md`): MD/NM generated for CRAM.
    pub decode_md: bool,
    /// `--input-fmt-option filter=EXPR` (the last one): applied to the input's records only (not
    /// to the temporary runs sort reads back).
    pub filter_expr: Option<String>,
    pub order: SortOrder,
    /// `-m` per thread.
    pub max_mem: usize,
    /// `n_threads` (at least 1): samtools' `-@`, which also scales `-m`, splits the in-memory
    /// sort into blocks and makes the output writer threaded (index offsets for SAM.gz).
    pub threads: usize,
    /// Worker threads for inflating the input and temporary files and compressing output and
    /// temporary files (speed only; at least 1, `> 1` uses workers). Equal to `threads` with
    /// `-@`; samx's default thread count without it.
    pub io_threads: usize,
    pub tmp_prefix: String,
    /// Output name as given (`-` is stdout; may carry `##idx##<index>`).
    pub output: String,
    pub out_kind: OutKind,
    /// htslib compression level (-1 = default).
    pub level: i32,
    /// CRAM output's settings (`--output-fmt-option`s, the reference).
    pub cram: Option<crate::cram_write::CramOptions>,
    pub write_index: bool,
    /// `@PG` command line, `None` with `--no-PG`.
    pub pg: Option<String>,
    /// Log level allows the "merging from" note (htslib verbosity >= 2).
    pub verbose: bool,
    /// `-O vcf` (`Some(false)`) or `-O bcf` (`Some(true)`, BGZF): htslib opens the output but
    /// `sam_hdr_write` has no case for the format and fails with `EBADF`; closing the BGZF
    /// stream still writes its EOF block.
    pub variant_out: Option<bool>,
}

/// One diagnostic line: `print_error("sort", …)` style or printed as is.
#[derive(Debug)]
pub enum Diag {
    Sort(String),
    Raw(String),
}

#[derive(Debug, Default)]
pub struct SortError(pub Vec<Diag>);

impl SortError {
    fn sort(msg: impl Into<String>) -> Self {
        Self(vec![Diag::Sort(msg.into())])
    }
    /// A message printed as is (none when empty: htslib's own lines said it).
    fn raw(msg: impl Into<String>) -> Self {
        let msg = msg.into();
        if msg.is_empty() {
            return Self(Vec::new());
        }
        Self(vec![Diag::Raw(msg)])
    }
    fn then_sort(mut self, msg: impl Into<String>) -> Self {
        self.0.push(Diag::Sort(msg.into()));
        self
    }

    /// The input could not be opened (samtools' return value -2).
    pub fn open_failed(&self) -> bool {
        matches!(self.0.first(), Some(Diag::Sort(m)) if m.starts_with("can't open"))
    }
}

/// C `strerror` style text for an I/O error.
pub fn errno_text(e: &io::Error) -> String {
    crate::hts_log::errno_text(e)
}

// ---------------------------------------------------------------------------------------------
// Temporary files

/// Temporary run files; whatever is still listed is deleted on drop.
struct Temps {
    files: Vec<PathBuf>,
}

impl Drop for Temps {
    fn drop(&mut self) {
        for f in &self.files {
            let _ = std::fs::remove_file(f);
        }
    }
}

/// Create a new temporary file exclusively (`"wbx1"`), retrying with a `-NNN` suffix when the
/// name exists. Every failed `sam_open_format` logs `hts_open_format`'s line.
fn create_temp(prefix: &str, counter: usize) -> Result<(PathBuf, File), SortError> {
    const MAX_TRIES: usize = 1000;
    let mut tries = 0;
    loop {
        let name = if tries > 0 {
            format!("{prefix}.{counter:04}-{tries:03}.bam")
        } else {
            format!("{prefix}.{counter:04}.bam")
        };
        let opened = OpenOptions::new().write(true).create_new(true).open(&name);
        if let Err(e) = &opened {
            crate::hts_log::create_failed(&name, e);
        }
        match opened {
            Ok(f) => return Ok((PathBuf::from(name), f)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists && tries < MAX_TRIES => tries += 1,
            Err(e) => {
                return Err(SortError::sort(format!(
                    "failed to create \"{name}\": {}",
                    errno_text(&e)
                )));
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// The sort

struct Ctx<'a> {
    cfg: &'a SortConfig,
    header: Header,
    n_threads: usize,
    io_threads: usize,
}

/// The expression of the last `filter=` among `--input-fmt-option` settings.
pub fn filter_expr<'a>(opts: impl IntoIterator<Item = (&'a str, &'a str)>) -> Option<String> {
    opts.into_iter()
        .filter(|(n, _)| n.eq_ignore_ascii_case("filter"))
        .last()
        .map(|(_, v)| v.to_string())
}

/// Run `samtools sort` with `cfg`.
pub fn sort(cfg: &SortConfig) -> Result<(), SortError> {
    let n_threads = cfg.threads.max(1);
    let io_threads = cfg.io_threads.max(1);
    let (mut input, header) =
        match Input::open_set_block_size(&cfg.input, cfg.reference.clone(), io_threads) {
            Ok(x) => x,
            Err(OpenError::Open(e)) => {
                return Err(SortError::sort(format!(
                    "can't open \"{}\": {}",
                    cfg.input,
                    errno_text(&e)
                )));
            }
            Err(OpenError::Header) => {
                return Err(SortError::sort(format!(
                    "failed to read header from \"{}\"",
                    cfg.input
                )));
            }
        };
    input.set_decode_md(cfg.decode_md);
    input.set_filter(
        cfg.filter_expr
            .as_deref()
            .map(|e| crate::filter::RecordFilter::new(e, &header)),
    );
    let large_pos = header
        .parsed()
        .reference_sequences()
        .values()
        .any(|r| usize::from(r.length()) > i32::MAX as usize);
    if large_pos {
        return Err(SortError::sort(match cfg.out_kind {
            OutKind::Bam => "output format is not compatible with very large references",
            _ => "references longer than 2^31-1 bases are not supported by samx sort yet",
        }));
    }
    let ctx = Ctx {
        cfg,
        header,
        n_threads,
        io_threads,
    };
    match cfg.order {
        SortOrder::Coordinate => run(&Coordinate, ctx, input),
        SortOrder::QueryName { natural } => run(&QueryName { natural }, ctx, input),
        SortOrder::Tag {
            tag,
            by_name,
            natural,
        } => run(
            &ByTag {
                tag,
                by_name,
                natural,
            },
            ctx,
            input,
        ),
        SortOrder::TemplateCoordinate => {
            let Ok(o) = TemplateCoordinate::new(ctx.header.text()) else {
                return Err(SortError::default());
            };
            run(&o, ctx, input)
        }
    }
}

fn run<O: Order>(o: &O, mut ctx: Ctx<'_>, mut input: Input) -> Result<(), SortError> {
    let cfg = ctx.cfg;
    let n_threads = ctx.n_threads;
    let max_mem = cfg.max_mem.wrapping_mul(n_threads);
    // samtools mallocs the whole budget up front and gives up when that fails (e.g. -m -1).
    // Reserving without touching the pages fails in the same cases and costs nothing.
    if Vec::<u8>::new().try_reserve_exact(max_mem).is_err() {
        return Err(SortError::sort("couldn't allocate memory for bam_mem"));
    }
    let mut batch: Batch<O::Key> = Batch::new();
    let mut temps = Temps { files: Vec::new() };
    let mut n_big_files = 0usize;
    let mut fn_counter = 0usize;
    let mut mem_offset = 0usize;

    let read = input.for_each(&ctx.header, |rec| -> Result<(), SortError> {
        let need = BAM1_T_SIZE + mem_l_data(rec);
        let mem_full = mem_offset.saturating_add(need) >= max_mem;
        if !mem_full {
            mem_offset = (mem_offset + need + 7) & !7;
        }
        let key = o.key(rec).map_err(SortError::raw)?;
        batch.push(key, rec);
        if mem_full {
            spill(
                o,
                &ctx,
                &mut batch,
                &mut temps,
                &mut n_big_files,
                &mut fn_counter,
            )?;
            mem_offset = 0;
        }
        Ok(())
    });
    match read {
        Ok(()) => {}
        Err(Ok(e)) => return Err(e),
        Err(Err(ReadError(m))) => {
            return Err(SortError::raw(m).then_sort("truncated file. Aborting"));
        }
    }
    drop(input);

    // Sort the last records.
    let bounds = if batch.entries.is_empty() {
        batch.free();
        Vec::new()
    } else {
        let b = sort_blocks(o, &mut batch, n_threads, ctx.io_threads);
        batch.shrink_unused();
        b
    };

    set_sort_order(&mut ctx.header, cfg.order)?;

    let n_files = temps.files.len();
    if (n_files > 0 || bounds.len() >= 2) && cfg.verbose {
        eprintln!(
            "[bam_sort_core] merging from {} files and {} in-memory blocks...",
            n_files,
            bounds.len()
        );
    }
    write_output(o, &mut ctx, batch, &bounds, &mut temps)
}

/// Spill the batch: sort it, merge it (with older runs when there are too many) into a new
/// temporary file.
fn spill<O: Order>(
    o: &O,
    ctx: &Ctx<'_>,
    batch: &mut Batch<O::Key>,
    temps: &mut Temps,
    n_big_files: &mut usize,
    fn_counter: &mut usize,
) -> Result<(), SortError> {
    let n_threads = ctx.n_threads;
    let bounds = sort_blocks(o, batch, n_threads, ctx.io_threads);
    let n_files = temps.files.len();
    let consolidate_from = if n_files - *n_big_files >= MAX_TMP_FILES / 2 {
        *n_big_files
    } else if n_files >= MAX_TMP_FILES {
        0
    } else {
        n_files
    };
    let (name, file) = create_temp(&ctx.cfg.tmp_prefix, *fn_counter)?;
    *fn_counter += 1;
    temps.files.push(name.clone());
    let fail_create = |e: io::Error| {
        SortError::sort(format!(
            "failed to create \"{}\": {}",
            name.display(),
            errno_text(&e)
        ))
    };
    let mut w = RecordWriter::new(
        Box::new(BufWriter::with_capacity(1 << 16, file)),
        OutKind::Bam,
        1,
        ctx.io_threads,
    );
    w.write_header(&ctx.header).map_err(fail_create)?;
    let n_targets = ctx.header.parsed().reference_sequences().len() as i32;
    let mut srcs = Vec::new();
    for f in &temps.files[consolidate_from..n_files] {
        srcs.push(open_temp(f, n_targets, ctx.io_threads)?);
    }
    for &(a, b) in &bounds {
        srcs.push(Source::Mem {
            entries: &batch.entries[a..b],
            at: 0,
        });
    }
    let header = &ctx.header;
    let merger = Merger::new(o, &batch.arena, srcs);
    merger.run(|rec| {
        w.write_record(header, rec).map_err(|e| {
            SortError::sort(format!(
                "failed writing to \"{}\": {}",
                name.display(),
                errno_text(&e)
            ))
        })
    })?;
    w.finish().map_err(|e| {
        SortError::sort(format!(
            "error closing output file \"{}\": {}",
            name.display(),
            errno_text(&e)
        ))
    })?;
    if consolidate_from < n_files {
        let new = temps.files.pop().expect("just pushed");
        for f in temps.files.drain(consolidate_from..) {
            let _ = std::fs::remove_file(f);
        }
        temps.files.push(new);
        *n_big_files = consolidate_from + 1;
    }
    batch.clear();
    Ok(())
}

fn open_temp<'a, K>(
    f: &Path,
    n_targets: i32,
    n_threads: usize,
) -> Result<Source<'a, K>, SortError> {
    let reader =
        TempReader::open(f, n_targets, if n_threads > 1 { 1 } else { 0 }).map_err(|e| {
            SortError::sort(format!(
                "fail to open \"{}\": {}",
                f.display(),
                errno_text(&e)
            ))
        })?;
    Ok(Source::File {
        name: f.to_path_buf(),
        reader: Box::new(reader),
        rec: Vec::new(),
        key: None,
    })
}

/// `set_sort_order`
fn set_sort_order(header: &mut Header, order: SortOrder) -> Result<(), SortError> {
    let qn = |natural: bool| -> &'static [u8] {
        if natural {
            b"queryname:natural"
        } else {
            b"queryname:lexicographical"
        }
    };
    let (so, go, ss): (&[u8], Option<&[u8]>, Option<Vec<u8>>) = match order {
        SortOrder::Coordinate => (b"coordinate", None, None),
        SortOrder::QueryName { natural } => (b"queryname", None, Some(qn(natural).to_vec())),
        SortOrder::Tag {
            tag,
            by_name,
            natural,
        } => {
            let mut ss = b"unsorted:".to_vec();
            ss.extend_from_slice(&tag);
            ss.push(b':');
            ss.extend_from_slice(if by_name { qn(natural) } else { b"coordinate" });
            // snprintf("%c%c") with a NUL tag byte ends the C string there.
            if let Some(nul) = ss.iter().position(|&b| b == 0) {
                ss.truncate(nul);
            }
            (b"unsorted", None, Some(ss))
        }
        SortOrder::TemplateCoordinate => (
            b"unsorted",
            Some(b"query"),
            Some(b"unsorted:template-coordinate".to_vec()),
        ),
    };
    let mut tags = vec![(*b"SO", so.to_vec())];
    if let Some(g) = go {
        tags.push((*b"GO", g.to_vec()));
    }
    if let Some(s) = &ss {
        tags.push((*b"SS", s.clone()));
    }
    let mut remove = Vec::new();
    if go.is_none() {
        remove.push(*b"GO");
    }
    if ss.is_none() {
        remove.push(*b"SS");
    }
    header::update_hd(header, &tags, &remove).map_err(|_| {
        SortError::sort(format!(
            "failed to change sort order header to 'SO:{}'\n",
            String::from_utf8_lossy(so)
        ))
    })
}

/// Output file name without a `##idx##` part, and the index name `auto_index` would use.
fn output_names(out: &str) -> (&str, Option<String>) {
    match out.split_once("##idx##") {
        Some((f, i)) => (f, Some(i.to_string())),
        None => (out, None),
    }
}

fn write_output<O: Order>(
    o: &O,
    ctx: &mut Ctx<'_>,
    batch: Batch<O::Key>,
    bounds: &[(usize, usize)],
    temps: &mut Temps,
) -> Result<(), SortError> {
    let cfg = ctx.cfg;
    let n_threads = ctx.n_threads;
    let fnout = cfg.output.as_str();
    let failed_create = |e: Option<&io::Error>| -> SortError {
        match e {
            Some(e) => {
                crate::hts_log::open_failed_io(fnout, e);
                SortError::sort(format!("failed to create \"{fnout}\": {}", errno_text(e)))
            }
            None => SortError::sort(format!(
                "failed to create \"{fnout}\": No such file or directory"
            )),
        }
    };
    let (path, idx_name) = output_names(fnout);
    let out: crate::io::Output = if path == "-" {
        Box::new(BufWriter::with_capacity(1 << 16, io::stdout()))
    } else {
        match crate::io::create_file(path) {
            Ok(f) => Box::new(BufWriter::with_capacity(1 << 16, f)),
            Err(e) => return Err(failed_create(Some(&e))),
        }
    };
    if let Some(cl) = &cfg.pg {
        ctx.header.add_pg(cl).map_err(|_| {
            SortError::sort(format!(
                "failed to add PG line to the header of \"{fnout}\""
            ))
        })?;
    }
    if let Some(bgzf) = cfg.variant_out {
        let mut out = out;
        if bgzf {
            let _ = out.write_all(crate::index::bgzf::EOF_BLOCK);
        }
        let _ = out.flush();
        let merge = !temps.files.is_empty() || bounds.len() >= 2;
        return Err(SortError::sort(if merge {
            format!("failed to write header to \"{fnout}\": Bad file descriptor")
        } else {
            format!("failed to create \"{fnout}\": Bad file descriptor")
        }));
    }
    let header = &ctx.header;
    let mut w = RecordWriter::open(
        out,
        cfg.out_kind,
        cfg.level,
        ctx.io_threads,
        cfg.cram.as_ref(),
        fnout,
    );
    w.set_pool(n_threads > 1);
    w.write_header(header)
        .map_err(|e| failed_create(Some(&e)))?;

    let mut index_file = None;
    if cfg.write_index {
        // auto_index checks the whole name: `-##idx##x.csi` writes to stdout and indexes.
        if fnout == "-" || fnout.is_empty() {
            let _ = w.finish();
            return Err(failed_create(None));
        }
        let (name, min_shift) = match idx_name {
            Some(i) => {
                let ms = if i.len() >= 4 && i.ends_with(".bai") {
                    0
                } else {
                    14
                };
                (i, ms)
            }
            None if cfg.out_kind == OutKind::Cram => (format!("{path}.crai"), 14),
            None => (format!("{path}.csi"), 14),
        };
        if w.start_index_named(header, min_shift, &name).is_err() {
            let _ = w.finish();
            return Err(SortError(vec![
                Diag::Raw(format!(
                    "samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory"
                )),
                Diag::Sort(format!(
                    "failed to create \"{fnout}\": No such file or directory"
                )),
            ]));
        }
        index_file = Some(name);
    }

    let merge = !(temps.files.is_empty() && bounds.len() < 2);
    // A CRAM container htslib encodes inside a later `sam_write1`: `write_buffer` fails
    // ("failed to create") or `bam_merge_simple`'s write does ("failed writing to"), whether
    // samx's encoder threads report it at a write or at the close.
    let encode_fail = || {
        let why = crate::cram_write::ENCODE_FAILURE_ERRNO;
        SortError::sort(if merge {
            format!("failed writing to \"{fnout}\": {why}")
        } else {
            format!("failed to create \"{fnout}\": {why}")
        })
    };
    let write_fail =
        |e: io::Error| match e.get_ref().and_then(|x| x.downcast_ref::<IndexPushError>()) {
            _ if crate::cram_write::encode_failed_at_write(&e) => encode_fail(),
            Some(IndexPushError(m)) => {
                let why = if m.contains("cannot be stored in a bai index") {
                    "Numerical result out of range"
                } else {
                    "No such file or directory"
                };
                SortError::raw(m.clone()).then_sort(format!("failed to create \"{fnout}\": {why}"))
            }
            None => SortError::sort(format!("failed to create \"{fnout}\": {}", errno_text(&e))),
        };
    let written = (|| {
        if !merge {
            for e in &batch.entries {
                w.write_record(header, batch.rec(e)).map_err(write_fail)?;
            }
            return Ok(());
        }
        let n_targets = header.parsed().reference_sequences().len() as i32;
        let mut srcs = Vec::new();
        for f in &temps.files {
            srcs.push(open_temp(f, n_targets, ctx.io_threads)?);
        }
        for &(a, b) in bounds {
            srcs.push(Source::Mem {
                entries: &batch.entries[a..b],
                at: 0,
            });
        }
        let merger = Merger::new(o, &batch.arena, srcs);
        merger.run(|rec| w.write_record(header, rec).map_err(write_fail))
    })();
    drop(batch);
    if let Err(e) = written {
        // samtools still closes the output (`sam_close`): what was written so far, then the
        // EOF block.
        let _ = w.finish();
        return Err(e);
    }
    let index = w.finish().map_err(|e| {
        if crate::cram_write::encode_failed_at_write(&e) {
            return encode_fail();
        }
        SortError::sort(format!(
            "error closing output file \"{fnout}\": {}",
            errno_text(&e)
        ))
    })?;
    for f in temps.files.drain(..) {
        let _ = std::fs::remove_file(f);
    }
    if let (Some(name), Some(index)) = (index_file, index) {
        let idx = index
            .map_err(|m| SortError::raw(m).then_sort(format!("failed writing to \"{fnout}\"")))?;
        let raw = idx.serialize();
        let bytes = match idx.format() {
            IdxFormat::Bai => raw,
            IdxFormat::Csi => crate::index::bgzf_compress(&raw)
                .map_err(|e| SortError::raw(format!("samx merge: writing index failed: {e}")))?,
        };
        let written = crate::io::create_file(&name).and_then(|mut f| f.write_all(&bytes));
        if let Err(e) = written {
            return Err(SortError(vec![
                Diag::Raw(format!(
                    "[E::hts_idx_save_core] Failed to save index \"{name}\""
                )),
                Diag::Raw(format!(
                    "samx merge: writing index failed: {}",
                    errno_text(&e)
                )),
            ]));
        }
    }
    Ok(())
}

/// C `strtol(s, &end, 0)` with a 64-bit `long`: the value (clamped on overflow) and the number
/// of bytes consumed (0 when there is no number).
pub fn strtol0(s: &[u8]) -> (i64, usize) {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let neg = match s.get(i) {
        Some(b'-') => {
            i += 1;
            true
        }
        Some(b'+') => {
            i += 1;
            false
        }
        _ => false,
    };
    let digit = |c: u8, base: u32| (c as char).to_digit(base);
    let mut base = 10;
    if s.get(i) == Some(&b'0') {
        if matches!(s.get(i + 1), Some(b'x' | b'X'))
            && s.get(i + 2).and_then(|&c| digit(c, 16)).is_some()
        {
            base = 16;
            i += 2;
        } else {
            base = 8;
        }
    }
    let start = i;
    let mut v: u64 = 0;
    let mut overflow = false;
    while let Some(d) = s.get(i).and_then(|&c| digit(c, base)) {
        match v
            .checked_mul(base as u64)
            .and_then(|x| x.checked_add(d as u64))
        {
            Some(x) => v = x,
            None => overflow = true,
        }
        i += 1;
    }
    if i == start {
        return (0, 0);
    }
    let limit = if neg { 1u64 << 63 } else { i64::MAX as u64 };
    if overflow || v > limit {
        return (if neg { i64::MIN } else { i64::MAX }, i);
    }
    let val = if neg {
        (v as i64).wrapping_neg()
    } else {
        v as i64
    };
    (val, i)
}

/// `-m` as `bam_sort` reads it: `strtol(arg, &q, 0)`, then a K/M/G suffix, in a `size_t`.
pub fn parse_mem_arg(arg: &str) -> usize {
    let b = arg.as_bytes();
    let (v, used) = strtol0(b);
    let mut m = v as u64;
    match b.get(used) {
        Some(b'k' | b'K') => m <<= 10,
        Some(b'm' | b'M') => m <<= 20,
        Some(b'g' | b'G') => m <<= 30,
        _ => {}
    }
    m as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mem_args() {
        assert_eq!(parse_mem_arg("768M"), 768 << 20);
        assert_eq!(parse_mem_arg("1g"), 1 << 30);
        assert_eq!(parse_mem_arg("0x10k"), 16 << 10);
        assert_eq!(parse_mem_arg("010"), 8);
        assert_eq!(parse_mem_arg("  12K"), 12 << 10);
        assert_eq!(parse_mem_arg("abc"), 0);
        assert_eq!(parse_mem_arg("0xg"), 0);
        assert_eq!(parse_mem_arg("-1"), usize::MAX);
        assert_eq!(parse_mem_arg("99999999999999999999"), i64::MAX as usize);
        assert_eq!(strtol0(b"-9223372036854775808"), (i64::MIN, 20));
    }
}
