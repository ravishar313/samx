//! `samx view`: a port of samtools 1.25 `main_samview` (see docs/spec/view.md).

pub(crate) mod bed;
mod edits;
pub use samx_core::filter as expr;
mod filter;
pub mod fuzzing;
mod getopt;
mod opts;
mod pairs;
mod reuse;
mod sam_par;
pub(crate) mod util;

use std::io::Write;
use std::path::PathBuf;

use anyhow::Result;
use noodles::sam::alignment::RecordBuf;
use noodles::sam::alignment::record::Flags;
use samx_core::cram_write::{self, CramOptions};
use samx_core::header::{Header, line_tag};
use samx_core::io::{
    AlignmentReader, AlignmentWriter, Format, OutFormat, ReaderOptions, SamRecord, WriterOptions,
    open_output,
};
use samx_core::region::{self, IndexedReader, Region};
use samx_core::sort::record::RawRecord as _;

use filter::{FilterError, Filters};
use opts::{Exit, OutKind, OutSpec, Settings, errno_text, error, error_io};

const NO_INDEX_MSG: &str =
    "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.";

/// htslib's CRAM settings for a view output: the mode's level digit, `--output-fmt-option`s
/// (with `-T`'s `reference=`), then `hts_set_fai_filename` and `--remove-UR`. An option
/// `hts_open_format` refuses (a bad `version=`) fails the open of `file_name`.
fn cram_options(s: &Settings, file_name: &str, path: Option<&str>) -> Result<CramOptions, Exit> {
    let mut o = CramOptions::new((s.compress_level >= 0).then_some(s.compress_level.min(9)));
    let mut opts = s.ga.out_opts.clone();
    if let Some(r) = &s.ga.reference {
        opts.push(("reference".into(), r.clone()));
    }
    if let Err(m) = o.apply(&opts) {
        eprintln!("{m}");
        // `cram_set_voption` sets `EINVAL` for an unknown version; a malformed one leaves the
        // `ENOENT` from before.
        use samx_core::hts_log;
        let errno = if m.contains("Unknown version") {
            hts_log::EINVAL
        } else {
            hts_log::ENOENT
        };
        hts_log::open_failed(file_name, errno, false);
        error(format!(
            "failed to open \"{}\" for writing: {}",
            path.unwrap_or("standard output"),
            hts_log::strerror(errno)
        ));
        return Err(Exit(1));
    }
    if let Some(f) = &s.fn_fai {
        o.set_reference(f);
    }
    o.remove_ur |= s.remove_ur;
    Ok(o)
}

/// `hts_open_format` of a CRAM output applies the `reference=` options (`-T` last) once the file
/// is open: `cram_load_reference` of a FASTA that cannot be opened logs `fai_path`'s attempt to
/// index it, `refs_load_fai`'s failure, and the open fails with `EINVAL`.
fn missing_out_reference(file_name: &str, path: Option<&str>, s: &Settings) -> Result<(), Exit> {
    let refs =
        s.ga.out_opts
            .iter()
            .filter(|(k, _)| k == "reference")
            .map(|(_, v)| v)
            .chain(s.ga.reference.iter());
    use samx_core::hts_log;
    for r in refs {
        let e = match samx_core::io::open_stream(r) {
            Ok(_) => continue,
            Err(e) => hts_log::errno_text(&e),
        };
        let build = || {
            hts_log::error(
                "fai_build3_core",
                format_args!("Failed to open the file {r} : {e}"),
            )
        };
        if !samx_core::remote::is_url(r) && std::path::Path::new(&format!("{r}.fai")).exists() {
            // `refs_load_fai`'s `perror` of the FASTA.
            hts_log::error_lines(&format!("{r}: {e}"));
        } else {
            // `fai_path` builds the missing index, then `refs_load_fai` tries again.
            build();
            hts_log::error(
                "fai_path",
                format_args!("Failed to build index file for reference file '{r}'"),
            );
            build();
        }
        hts_log::error(
            "refs_load_fai",
            format_args!("Failed to open reference file '{r}'"),
        );
        hts_log::open_failed(file_name, hts_log::EINVAL, false);
        error(format!(
            "failed to open \"{}\" for writing: Invalid argument",
            path.unwrap_or("standard output")
        ));
        return Err(Exit(1));
    }
    Ok(())
}

/// `auto_index`: where `--write-index` puts the `.crai` (`None`: standard output, no index).
fn crai_path(path: Option<&str>) -> Option<PathBuf> {
    let name = path.filter(|p| !p.is_empty() && *p != "-")?;
    Some(match name.split_once("##idx##") {
        Some((_, idx)) => PathBuf::from(idx),
        None => PathBuf::from(format!("{name}.crai")),
    })
}

/// `auto_index` for BAM or SAM.gz output, after its header: starts the index and returns its
/// name. `None`: no index (standard output, or FASTQ/FASTA output without an `##idx##` name, fail
/// quietly; `sam_idx_init` refusing the format prints why).
fn auto_index(
    w: &mut AlignmentWriter,
    path: Option<&str>,
    kind: OutKind,
    header: &Header,
    s: &Settings,
) -> Option<String> {
    let f = path.filter(|p| !p.is_empty() && *p != "-")?;
    let (name, min_shift) = match f.split_once("##idx##") {
        Some((_, i)) => (i.to_string(), if i.ends_with(".bai") { 0 } else { 14 }),
        // `idx_suffix`: CSI for SAM and BAM, none for FASTQ and FASTA.
        None if matches!(kind, OutKind::Fastx(..)) => return None,
        None => (format!("{f}.csi"), 14),
    };
    let pool = s.ga.threads_given && s.ga.nthreads > 0;
    if w.start_index(header, min_shift, pool).is_err() {
        // `print_error_errno` with the errno left from opening the output (`ENOENT`).
        eprintln!(
            "samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory"
        );
        return None;
    }
    Some(name)
}

/// `sam_idx_save` of a finished output's index to `name` (`Err`: the error printed). An index
/// whose deferred push failed (threaded writer) fails without errno.
fn save_index(name: &str, index: Result<samx_core::index::HtsIdx, String>) -> Result<(), ()> {
    use samx_core::index::IdxFormat;
    let idx = index.map_err(|_| error("writing index failed"))?;
    let raw = idx.serialize();
    let bytes = match idx.format() {
        IdxFormat::Bai => Ok(raw),
        IdxFormat::Csi => samx_core::index::bgzf_compress(&raw),
    };
    bytes
        .and_then(|b| samx_core::io::create_file(name).and_then(|mut f| f.write_all(&b)))
        .map_err(|e| error_io("writing index failed", &e))
}

fn make_writer(
    path: Option<&str>,
    spec: OutSpec,
    threads: i32,
    s: &Settings,
) -> Result<AlignmentWriter, Exit> {
    let name = path.unwrap_or("-");
    // Standard output gets no index: `run` stops after the header.
    let crai = if spec.kind == OutKind::Cram && s.ga.write_index {
        crai_path(path)
    } else {
        None
    };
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
    // `hts_open_format` applies the options once the file is open.
    let cram = if spec.kind == OutKind::Cram {
        Some(cram_options(s, file_name, path)?)
    } else {
        None
    };
    if spec.kind == OutKind::Cram {
        missing_out_reference(file_name, path, s)?;
    }
    let level = spec.level;
    let (format, bgzf) = match spec.kind {
        OutKind::Sam => (OutFormat::Sam, false),
        OutKind::SamGz => (OutFormat::Sam, true),
        OutKind::Bam => (OutFormat::Bam, true),
        OutKind::Fastx(kind, gz) => (OutFormat::Fastx(kind), gz),
        OutKind::Cram => {
            let opts = cram.expect("set for CRAM");
            // Encoding worker threads: `-@ N` (0: encode on the main thread).
            return Ok(AlignmentWriter::cram(
                out,
                file_name,
                opts,
                threads.max(0) as usize,
                crai,
            ));
        }
    };
    AlignmentWriter::new(
        out,
        WriterOptions {
            format,
            level,
            threads: threads.max(0) as usize,
            bgzf,
        },
    )
    .map_err(|e| {
        error(e);
        Exit(1)
    })
}

/// `hts_opt_apply` of the output options (`fastq_*` configure FASTQ/FASTA output).
fn fastq_out_opts(w: &mut AlignmentWriter, s: &Settings, path: Option<&str>) -> Result<(), Exit> {
    w.set_fastq_options(s.ga.out_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())))
        .map_err(|m| {
            eprintln!("{m}");
            // `hts_open_format` fails with the `ENOENT` left from before.
            let name = path.unwrap_or("-");
            let name = name.split_once("##idx##").map_or(name, |(f, _)| f);
            samx_core::hts_log::open_failed(name, samx_core::hts_log::ENOENT, false);
            error(format!(
                "failed to open \"{}\" for writing: No such file or directory",
                path.unwrap_or("standard output")
            ));
            Exit(1)
        })
}

/// htslib's SAM parser repairs a few inconsistencies on input: unknown/zero positions make the
/// read unmapped, a mapped read without CIGAR is unmapped, and a mate without position has no
/// reference.
fn normalize_sam_record(rec: &RecordBuf) -> Option<RecordBuf> {
    let mut changed = false;
    let mut out = rec.clone();
    if out.reference_sequence_id().is_some() && out.alignment_start().is_none() {
        *out.reference_sequence_id_mut() = None;
        changed = true;
    }
    let mut flags = out.flags();
    if out.reference_sequence_id().is_none() && !flags.is_unmapped() {
        flags |= Flags::UNMAPPED;
        changed = true;
    }
    if out.cigar().as_ref().is_empty() && !flags.is_unmapped() {
        flags |= Flags::UNMAPPED;
        changed = true;
    }
    *out.flags_mut() = flags;
    if out.mate_reference_sequence_id().is_some() && out.mate_alignment_start().is_none() {
        *out.mate_reference_sequence_id_mut() = None;
        changed = true;
    }
    changed.then_some(out)
}

/// A record write that failed (`check_sam_write1`), to the unselected-reads output when `un`.
#[derive(Debug)]
struct WriteFailed {
    un: bool,
    err: std::io::Error,
}

impl std::fmt::Display for WriteFailed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.err.fmt(f)
    }
}

impl std::error::Error for WriteFailed {}

fn write_failed(un: bool) -> impl FnOnce(std::io::Error) -> std::io::Error {
    move |err| std::io::Error::other(WriteFailed { un, err })
}

struct Ctx<'a> {
    s: &'a Settings,
    /// Unpruned input header, used for decoding CRAM/SAM records and reading indexes.
    in_header: &'a Header,
    /// Output header (after `-r`/`-R` `@RG` pruning, `-G`, `@CO`, `@PG`).
    header: &'a Header,
    /// Reference names by id, for raw records.
    names: Vec<&'a [u8]>,
    filters: Filters<'a>,
    out: Option<AlignmentWriter>,
    un_out: Option<AlignmentWriter>,
    count: u64,
    processed: u64,
    sam_input: bool,
    /// SAM input with a filter whose raw and `RecordBuf` forms can disagree (see
    /// [`sam_fast_ok`]) and nothing that needs a `RecordBuf`: every record is filtered raw.
    sam_raw: bool,
    unmap: bool,
    /// Reference lengths by id (`-z`).
    ref_lens: Vec<i64>,
    /// Scratch record for `-B` / `-z` edits.
    buf: Vec<u8>,
    /// The reference id of the last record read (htslib's `iter->curr_tid`, which a failed
    /// region query reports).
    last_tid: i32,
}

impl Ctx<'_> {
    /// `process_one_record`.
    fn process(&mut self, rec: &RecordBuf) -> std::io::Result<()> {
        self.last_tid = rec.reference_sequence_id().map_or(-1, |i| i as i32);
        if self.sam_raw {
            return self.process_buf_raw(rec);
        }
        let normalized;
        let rec = if self.sam_input {
            match normalize_sam_record(rec) {
                Some(n) => {
                    normalized = n;
                    &normalized
                }
                None => rec,
            }
        } else {
            rec
        };
        self.processed += 1;
        if self.s.sanitize != 0 && raw_path(self.s, Format::Bam, self.unmap) {
            // As BAM input does: encode once, then filter and write the raw record (decoding it
            // back for the record path costs more than the whole SAM read).
            let mut raw = std::mem::take(&mut self.buf);
            edits::to_raw(self.header, rec, &mut raw)?;
            let r = self.process_raw_edit_inner(&mut raw);
            self.buf = raw;
            return r;
        }
        let sanitized;
        let rec = if self.s.sanitize != 0 {
            let mut raw = std::mem::take(&mut self.buf);
            edits::to_raw(self.header, rec, &mut raw)?;
            if crate::cmd::fixmate::sanitize::sanitize(&self.ref_lens, &mut raw, self.s.sanitize)
                .is_err()
            {
                return Err(std::io::Error::other("corrupted aux data"));
            }
            sanitized = edits::from_raw(&raw)?;
            self.buf = raw;
            &sanitized
        } else {
            rec
        };
        let mut rejected = match self.filters.rejects_expr(self.header, rec) {
            Ok(r) => r,
            Err(FilterError::Expr(m)) => return Err(expr_io_error(m)),
        };
        let unb;
        let rec = if !rejected && self.s.remove_b {
            let mut raw = std::mem::take(&mut self.buf);
            edits::to_raw(self.header, rec, &mut raw)?;
            edits::remove_b(&mut raw);
            unb = edits::from_raw(&raw)?;
            self.buf = raw;
            &unb
        } else {
            rec
        };
        rejected = rejected || self.filters.rejects_fields(self.header, rec);
        if !rejected {
            if !self.s.is_count {
                let edited = filter::edit_selected(self.s, rec);
                let r = edited.as_ref().unwrap_or(rec);
                self.out
                    .as_mut()
                    .expect("output open when not counting")
                    .write_record(self.header, r)
                    .map_err(write_failed(false))?;
            }
            self.count += 1;
        } else if self.unmap {
            let r = filter::unmap_record(rec);
            match self.un_out.as_mut() {
                Some(w) => w
                    .write_record(self.header, &r)
                    .map_err(write_failed(true))?,
                None => self
                    .out
                    .as_mut()
                    .expect("output open when not counting")
                    .write_record(self.header, &r)
                    .map_err(write_failed(false))?,
            }
        } else if let Some(w) = self.un_out.as_mut() {
            w.write_record(self.header, rec)
                .map_err(write_failed(true))?;
        }
        Ok(())
    }
}

impl Ctx<'_> {
    /// `process_aln` on a raw record, with `-B` applied to `rec` after the expression;
    /// `Ok(true)` rejects it.
    fn rejects_raw_mut(&self, rec: &mut Vec<u8>) -> std::io::Result<bool> {
        match self.filters.rejects_raw_expr(self.header, rec) {
            Ok(true) => return Ok(true),
            Ok(false) => {}
            Err(FilterError::Expr(m)) => return Err(expr_io_error(m)),
        }
        if self.s.remove_b {
            edits::remove_b(rec);
        }
        Ok(self.filters.rejects_raw_fields(&self.names, rec))
    }

    /// [`Self::process_raw`] with `-z` / `-B`, which edit the record.
    fn process_raw_edit(&mut self, rec: &[u8]) -> std::io::Result<()> {
        self.processed += 1;
        let mut b = std::mem::take(&mut self.buf);
        b.clear();
        b.extend_from_slice(rec);
        let r = self.process_raw_edit_inner(&mut b);
        self.buf = b;
        r
    }

    fn process_raw_edit_inner(&mut self, b: &mut Vec<u8>) -> std::io::Result<()> {
        if self.s.sanitize != 0
            && crate::cmd::fixmate::sanitize::sanitize(&self.ref_lens, b, self.s.sanitize).is_err()
        {
            return Err(std::io::Error::other("corrupted aux data"));
        }
        if !self.rejects_raw_mut(b)? {
            if !self.s.is_count {
                self.out
                    .as_mut()
                    .expect("output open when not counting")
                    .write_raw(self.header, &self.names, b)?;
            }
            self.count += 1;
        } else if let Some(w) = self.un_out.as_mut() {
            w.write_raw(self.header, &self.names, b)?;
        }
        Ok(())
    }

    /// [`Self::process_raw`] for a SAM line noodles read: the record as `sam_parse1` builds it
    /// (htslib's repairs, then encoded).
    fn process_buf_raw(&mut self, rec: &RecordBuf) -> std::io::Result<()> {
        let normalized = normalize_sam_record(rec);
        let mut raw = std::mem::take(&mut self.buf);
        let r = edits::to_raw(self.header, normalized.as_ref().unwrap_or(rec), &mut raw)
            .and_then(|()| self.process_raw(&raw));
        self.buf = raw;
        r
    }

    /// [`Self::process`] for a raw BAM record (see [`raw_path`]).
    fn process_raw(&mut self, rec: &[u8]) -> std::io::Result<()> {
        self.last_tid = rec.tid();
        if self.s.remove_b || self.s.sanitize != 0 {
            return self.process_raw_edit(rec);
        }
        self.processed += 1;
        let rejected = match self.filters.rejects_raw(self.header, &self.names, rec) {
            Ok(r) => r,
            Err(FilterError::Expr(m)) => return Err(expr_io_error(m)),
        };
        if !rejected {
            if !self.s.is_count {
                self.out
                    .as_mut()
                    .expect("output open when not counting")
                    .write_raw(self.header, &self.names, rec)
                    .map_err(write_failed(false))?;
            }
            self.count += 1;
        } else if let Some(w) = self.un_out.as_mut() {
            w.write_raw(self.header, &self.names, rec)
                .map_err(write_failed(true))?;
        }
        Ok(())
    }
}

/// Whether records can stay raw (BAM input, as samtools handles them; CRAM records are encoded
/// to raw BAM records as they are decoded; SAM lines `samfast` takes, see [`raw_options`]).
fn raw_path(s: &Settings, format: Format, unmap: bool) -> bool {
    matches!(
        format,
        Format::Bam | Format::Cram | Format::Fastq | Format::Fasta
    ) && raw_options(s, unmap)
}

/// [`raw_options`] for SAM input, where a line goes raw or through noodles line by line: also no
/// filter whose raw and `RecordBuf` forms can disagree on the same record (`-d`/`-D` values read
/// a float tag's bytes as a C string, which can run into the next tag; `-l` and an expression's
/// `library` look the `RG` up as htslib holds it). Without it, lines noodles reads are encoded
/// and filtered raw too.
fn sam_fast_ok(s: &Settings, unmap: bool) -> bool {
    raw_options(s, unmap)
        && s.library.is_none()
        && s.tvhash.is_none()
        && !s.filter.as_ref().is_some_and(|f| f.mentions(b"library"))
}

/// No option needs a `RecordBuf`: every filter reads raw fields, and no option rewrites selected
/// or rejected records.
fn raw_options(s: &Settings, unmap: bool) -> bool {
    !unmap
        && s.add_flag == 0
        && s.remove_flag == 0
        && s.keep_tag.is_none()
        && s.remove_tag.is_none()
}

/// Strip `\r` from header line ends (htslib reads header lines with CRLF terminators).
fn strip_cr(header: &mut Header) -> std::io::Result<()> {
    if header.text().windows(2).any(|w| w == b"\r\n") {
        header.map_lines(|l| l.strip_suffix(b"\r").map(<[u8]>::to_vec))?;
    }
    Ok(())
}

pub fn run(argv: &[String]) -> Result<u8> {
    Ok(match run_inner(argv) {
        Ok(c) => c,
        Err(Exit(c)) => c,
    })
}

fn run_inner(argv: &[String]) -> Result<u8, Exit> {
    let mut s = opts::parse(argv)?;

    // Positional arguments: input, [index (-X)], regions...
    let pos = std::mem::take(&mut s.positional);
    s.fn_in = pos.first().cloned().unwrap_or_else(|| "-".to_string());
    let (idx_file, regions): (Option<String>, Vec<String>) = if s.has_index_file {
        if pos.len() < 2 {
            // Reported after the header is processed in samtools; the status is the same.
            (None, Vec::new())
        } else {
            (Some(pos[1].clone()), pos[2..].to_vec())
        }
    } else if pos.len() > 1 {
        (None, pos[1..].to_vec())
    } else {
        (None, Vec::new())
    };

    let total_threads = s.ga.threads().max(0) as usize;
    let main_spec = s.out_spec(s.fn_out.as_deref());
    let spec_compresses = |spec: OutSpec| {
        matches!(spec.kind, OutKind::Cram)
            || (matches!(
                spec.kind,
                OutKind::Bam | OutKind::SamGz | OutKind::Fastx(_, true)
            ) && spec.level != Some(0))
    };
    let out_compresses = !s.is_count && !s.is_header_only && spec_compresses(main_spec);
    let un_compresses = !s.is_count
        && !s.is_header_only
        && s.fn_un_out
            .as_deref()
            .is_some_and(|u| spec_compresses(s.out_spec(Some(u))));
    // Budget `-@ N` across input + output stages so total extra threads never exceed `N`.
    // BGZF inflate is much faster than deflate, so for N < 4 (including the default of 3)
    // keep inflate on the main thread and give all N workers to compression.
    let initial_in_threads = if s.is_header_only || total_threads == 0 {
        0
    } else if out_compresses || un_compresses {
        if total_threads < 4 {
            0
        } else {
            (total_threads / 4).max(1)
        }
    } else if !s.is_count
        && main_spec.kind == OutKind::Sam
        && s.fn_un_out.is_none()
        && total_threads >= 2
    {
        if total_threads == 2 {
            0
        } else {
            (total_threads / 3).max(1)
        }
    } else {
        total_threads
    };

    let mut ropts = ReaderOptions {
        reference: s.ga.reference.as_ref().map(PathBuf::from),
        fai_list: s.fn_fai.as_ref().map(PathBuf::from),
        threads: initial_in_threads,
        minimal: count_needs_core_fields_only(&s),
        shared_reference: false,
    };
    if super::htsopts::hopen_exec_format_error(&s.fn_in) {
        error(format!(
            "failed to open \"{}\" for reading: Exec format error",
            s.fn_in
        ));
        return Err(Exit(1));
    }
    let mut reader = if s.fn_in.starts_with("htsget://")
        && (!regions.is_empty() || s.is_header_only || s.fetch_pairs)
    {
        let hdr_url = region::htsget_header_url(&s.fn_in);
        AlignmentReader::open_quiet(&hdr_url, &ropts)
            .or_else(|_| AlignmentReader::open(&s.fn_in, &ropts))
    } else {
        AlignmentReader::open(&s.fn_in, &ropts)
    }
    .map_err(|e| {
        let m = errno_text(&e);
        if m.starts_with("failed to open") {
            error(m);
        } else {
            error(format!("failed to open \"{}\" for reading: {m}", s.fn_in));
        }
        Exit(1)
    })?;
    if let Err(m) =
        reader.set_fastq_options(s.ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())))
    {
        eprintln!("{m}");
        // `hts_open_format` fails with the `ENOENT` left from before.
        samx_core::hts_log::open_failed(&s.fn_in, samx_core::hts_log::ENOENT, false);
        error(format!(
            "failed to open \"{}\" for reading: No such file or directory",
            s.fn_in
        ));
        return Err(Exit(1));
    }
    reader.set_decode_md(super::htsopts::decode_md(&s.ga.in_opts));
    reader.set_ignore_md5(super::htsopts::ignore_md5(&s.ga.in_opts));
    if let Some(p) = super::htsopts::name_prefix(&s.ga.in_opts) {
        reader.set_raw_name_prefix(p.as_bytes());
    }
    reader.set_hts_thread_pool(s.ga.threads_given && s.ga.nthreads > 0);
    let (w_threads, un_w_threads, sam_par_threads) = if s.is_header_only || total_threads == 0 {
        (0, 0, 0)
    } else if out_compresses || un_compresses {
        let r_threads = match reader.format() {
            Format::Bam => initial_in_threads,
            Format::SamGz => {
                // BgzfReader already holds `initial_in_threads`; avoid spawning a second
                // SAM-parsing pool on top of it.
                reader.set_threads(0);
                ropts.threads = 0;
                initial_in_threads
            }
            Format::Cram => {
                let r = if total_threads <= 1 {
                    0
                } else if main_spec.kind == OutKind::Cram {
                    (total_threads / 3).max(1)
                } else {
                    total_threads / 2
                };
                reader.set_threads(r);
                ropts.threads = r;
                r
            }
            Format::Sam => {
                // `for_each_sam` needs >1 thread to parallelize; only split off SAM parsing
                // workers when enough budget remains for compression.
                let r = if total_threads >= 6 {
                    (total_threads / 4).max(2)
                } else {
                    0
                };
                reader.set_threads(r);
                ropts.threads = r;
                r
            }
            Format::Fastq | Format::Fasta => {
                reader.set_threads(0);
                ropts.threads = 0;
                0
            }
        };
        let rem = total_threads.saturating_sub(r_threads);
        match (out_compresses, un_compresses) {
            (true, true) => {
                let un_w = rem / 2;
                (rem - un_w, un_w, 0)
            }
            (true, false) => (rem, 0, 0),
            (false, true) => (0, rem, 0),
            (false, false) => (0, 0, 0),
        }
    } else {
        match reader.format() {
            Format::Bam => (0, 0, total_threads.saturating_sub(initial_in_threads)),
            Format::SamGz => {
                reader.set_threads(0);
                ropts.threads = 0;
                (0, 0, 0)
            }
            Format::Cram | Format::Sam | Format::Fastq | Format::Fasta => {
                reader.set_threads(total_threads);
                ropts.threads = total_threads;
                (0, 0, 0)
            }
        }
    };
    let sam_input = matches!(reader.format(), Format::Sam | Format::SamGz);
    let header_fail = || {
        eprintln!(
            "[main_samview] fail to read the header from \"{}\".",
            s.fn_in
        );
        Exit(1)
    };
    if reader.is_empty_input() {
        return Err(header_fail());
    }
    let mut header = reader.read_header().map_err(|_| header_fail())?;
    if sam_input {
        strip_cr(&mut header).map_err(|_| header_fail())?;
        // For `-H` on a headerless text stream (no records will be read below), sniff the
        // first line with htslib's `hts_detect_format2` SAM column pattern so mapped records,
        // SEQ/QUAL mismatches, >64 KiB lines, and split pipe writes all pass while non-SAM
        // text is rejected.
        if s.is_header_only && header.text().is_empty() {
            const MAX_PEEK: usize = 64 * 1024;
            let valid = if let Some(body) = reader.sam_body() {
                use std::io::{BufRead, Read};
                let mut first_line = Vec::new();
                match body
                    .take(MAX_PEEK as u64)
                    .read_until(b'\n', &mut first_line)
                {
                    Ok(0) | Err(_) => false,
                    Ok(_) => {
                        if first_line.len() < MAX_PEEK && !first_line.ends_with(b"\n") {
                            first_line.push(b'\n');
                        }
                        crate::cmd::quickcheck::detect::looks_like_sam_record(&first_line)
                    }
                }
            } else {
                false
            };
            if !valid {
                return Err(header_fail());
            }
        }
    }
    // Keep the unpruned input header for decoding (CRAM records index `@RG` lines by
    // position in the input header, so `-r`/`-R` must prune only the output header).
    let in_header = header.clone();

    // -r / -R: keep only the listed @RG lines.
    if let Some(rg) = &s.rghash {
        let r = header.retain_lines(|l| {
            if !l.starts_with(b"@RG\t") {
                return true;
            }
            match line_tag(l, b"ID") {
                Some(id) => rg.contains::<[u8]>(id),
                None => true,
            }
        });
        r.map_err(|_| Exit(1))?;
    }
    if s.remove_ur {
        header
            .map_lines(|l| {
                if !l.starts_with(b"@SQ\t")
                    || !l.split(|&b| b == b'\t').any(|f| f.starts_with(b"UR:"))
                {
                    return None;
                }
                let kept: Vec<&[u8]> = l
                    .split(|&b| b == b'\t')
                    .filter(|f| !f.starts_with(b"UR:"))
                    .collect();
                Some(kept.join(&b'\t'))
            })
            .map_err(|_| Exit(1))?;
    }

    // Subsampling seed and @CO line.
    if s.subsam_frac > 0.0 {
        if s.subsam_seed_auto {
            s.subsam_seed = util::fnv1a_hash(header.text());
        }
        let mut co = b"@CO\tSub-sampled fraction=".to_vec();
        samx_core::format::format_g(s.subsam_frac, &mut co);
        co.extend_from_slice(format!(" seed={}", s.subsam_seed).as_bytes());
        header.add_line(&co).map_err(|_| {
            error("failed to add subsample @CO header line");
            Exit(1)
        })?;
    }
    if s.subsam_seed != 0 {
        s.subsam_seed = util::glibc_first_rand(s.subsam_seed);
    }

    // `--output-fmt-option reuse-blocks=1` (opt in): BAM to BAM, passing on untouched blocks.
    if let Some(ret) = reuse::try_run(&s, &mut header, &mut reader, &regions)? {
        return Ok(ret);
    }

    let mut out = None;
    let mut un_out = None;
    // `--write-index` names of the BAM / SAM.gz outputs' indexes (`auto_index`).
    let mut out_idx: Option<String> = None;
    let mut un_idx: Option<String> = None;
    let mut count_file: Option<std::fs::File> = None;
    let mut unmap = s.unmap;
    if !s.is_count {
        let spec = s.out_spec(s.fn_out.as_deref());
        if s.compress_level == 0
            && s.out_format.is_none()
            && (opts::suffix_compressed(s.fn_out.as_deref())
                || opts::suffix_compressed(s.fn_un_out.as_deref()))
        {
            eprintln!("[view] Warning option -u ignored due to filename suffix");
        }
        let mut w = make_writer(s.fn_out.as_deref(), spec, w_threads as i32, &s)?;
        fastq_out_opts(&mut w, &s, s.fn_out.as_deref())?;
        if !s.no_pg {
            header.add_pg(&samx_core::pg::command_line()).map_err(|_| {
                error("failed to add PG line to the header");
                Exit(1)
            })?;
        }
        if spec.header {
            w.write_header(&header).map_err(|e| {
                eprintln!("[main_samview] failed to write the SAM header: {e}");
                Exit(1)
            })?;
        }
        if spec.kind == OutKind::Cram
            && s.ga.write_index
            && crai_path(s.fn_out.as_deref()).is_none()
        {
            // `auto_index` fails quietly for standard output; the output is closed.
            let _ = w.finish();
            return Err(Exit(1));
        }
        if spec.kind != OutKind::Cram && s.ga.write_index {
            match auto_index(&mut w, s.fn_out.as_deref(), spec.kind, &header, &s) {
                Some(name) => out_idx = Some(name),
                None => {
                    let _ = w.finish();
                    return Err(Exit(1));
                }
            }
        }
        out = Some(w);
        if let Some(un) = s.fn_un_out.clone() {
            let uspec = s.out_spec(Some(&un));
            let mut w = make_writer(Some(&un), uspec, un_w_threads as i32, &s)?;
            fastq_out_opts(&mut w, &s, Some(&un))?;
            if uspec.header {
                w.write_header(&header).map_err(|_| Exit(1))?;
            }
            if uspec.kind != OutKind::Cram && s.ga.write_index {
                match auto_index(&mut w, Some(&un), uspec.kind, &header, &s) {
                    Some(name) => un_idx = Some(name),
                    None => {
                        let _ = w.finish();
                        if let Some(o) = out.take() {
                            let _ = o.finish();
                        }
                        return Err(Exit(1));
                    }
                }
            }
            un_out = Some(w);
        }
    } else {
        if let Some(f) = &s.fn_out {
            match samx_core::io::create_file(f) {
                Ok(h) => count_file = Some(h),
                Err(e) => {
                    error_io(format!("can't create \"{f}\""), &e);
                    return Err(Exit(1));
                }
            }
        }
        unmap = false;
    }

    let mut ret: u8 = 0;
    let mut counts = (0u64, 0u64);

    if !s.is_header_only {
        let r = run_records(
            &s,
            &mut reader,
            &in_header,
            &header,
            sam_input,
            unmap,
            idx_file,
            &regions,
            &ropts,
            sam_par_threads,
            out.take(),
            un_out.take(),
        );
        match r {
            Ok((c, p, o, u)) => {
                counts = (c, p);
                out = o;
                un_out = u;
            }
            Err(Exit(c)) => return Err(Exit(c)),
        }
    }

    if s.is_count && ret == 0 {
        let line = format!("{}\n", counts.0);
        let res = match &mut count_file {
            Some(f) => f.write_all(line.as_bytes()),
            None => {
                let mut so = std::io::stdout().lock();
                so.write_all(line.as_bytes()).and_then(|()| so.flush())
            }
        };
        if res.is_err() {
            error("writing to standard output failed");
            ret = 1;
        }
    }
    if let Some(fc) = &s.fn_counts
        && ret == 0
    {
        let text = format!(
            "{{\n    \"records_processed\" : {},\n    \"records_filter_accepted\" : {},\n    \"records_filter_rejected\" : {}\n}}\n",
            counts.1,
            counts.0,
            counts.1 - counts.0
        );
        if let Err(e) = std::fs::write(fc, text) {
            error_io(format!("failed to open \"{fc}\""), &e);
            ret = 1;
        }
    }
    // `check_sam_close`: htslib's close fails with -1.
    let names = [
        s.fn_out
            .as_deref()
            .map_or("standard output".to_string(), |f| format!("\"{f}\"")),
        s.fn_un_out
            .as_deref()
            .map_or("file".to_string(), |f| format!("\"{f}\"")),
    ];
    // `sam_idx_save` of both outputs, then `sam_close` of both. samx's writer builds the index
    // as it closes the file, so both are closed first and their close errors reported after.
    let closed: Vec<_> = [(out, out_idx), (un_out, un_idx)]
        .into_iter()
        .map(|(w, idx)| {
            let w = w?;
            let r = w.finish_with_index();
            Some(match r {
                Ok(Some(index)) => {
                    // A failed deferred push also fails the close (the writer thread's error).
                    let deferred = index.as_ref().is_err_and(String::is_empty);
                    if let Some(name) = idx
                        && save_index(&name, index).is_err()
                    {
                        ret = 1;
                    }
                    if deferred {
                        Err(std::io::Error::other("index push failed"))
                    } else {
                        Ok(())
                    }
                }
                Ok(None) => Ok(()),
                Err(e) => Err(e),
            })
        })
        .collect();
    for (r, name) in closed.into_iter().zip(names) {
        let Some(r) = r else { continue };
        match r {
            Ok(()) => {}
            // A CRAM container that htslib encodes in the `sam_write1` of a later record: the
            // write fails (`check_sam_write1`), `stream_view` stops reading and the close
            // succeeds.
            Err(e) if cram_write::encode_failed_at_write(&e) => {
                let why = cram_write::ENCODE_FAILURE_ERRNO;
                error(format!("writing to {name} failed: {why}"));
                error(format!("error reading file \"{}\": {why}", s.fn_in));
                ret = 1;
            }
            Err(_) => {
                error(format!("error closing {name}: -1"));
                ret = 1;
            }
        }
    }
    Ok(ret)
}

type RunOut = (u64, u64, Option<AlignmentWriter>, Option<AlignmentWriter>);

#[allow(clippy::too_many_arguments)]
fn run_records(
    s: &Settings,
    reader: &mut AlignmentReader,
    in_header: &Header,
    header: &Header,
    sam_input: bool,
    unmap: bool,
    idx_file: Option<String>,
    regions: &[String],
    ropts: &ReaderOptions,
    sam_par_threads: usize,
    out: Option<AlignmentWriter>,
    un_out: Option<AlignmentWriter>,
) -> Result<RunOut, Exit> {
    if s.has_index_file && idx_file.is_none() {
        error("Incorrect number of arguments for -X option. Aborting.");
        return Err(Exit(1));
    }
    // `--input-fmt-option filter=`: `sam_read1` and `sam_itr_next` drop the records it rejects
    // before view's own filters (and counts) see them.
    let in_filter = super::htsopts::input_filter(&s.ga.in_opts, header);
    reader.set_filter(in_filter.clone());
    let need_index = idx_file.is_some() || !regions.is_empty() || s.multi_region;
    let mut indexed = None;
    if need_index {
        match IndexedReader::open_with_header(&s.fn_in, idx_file.as_deref(), ropts, Some(in_header))
        {
            Ok(mut ir) => {
                ir.set_decode_md(super::htsopts::decode_md(&s.ga.in_opts));
                ir.set_ignore_md5(super::htsopts::ignore_md5(&s.ga.in_opts));
                if let Some(p) = super::htsopts::name_prefix(&s.ga.in_opts) {
                    ir.set_raw_name_prefix(p.as_bytes());
                }
                ir.set_filter(in_filter.clone());
                indexed = Some(ir);
            }
            Err(_) => {
                // `sam_index_load2`: `hts_idx_load3`'s lines (CRAM and FASTQ log other lines or none).
                if matches!(reader.format(), Format::Sam | Format::SamGz | Format::Bam) {
                    samx_core::hts_log::idx_failure(&s.fn_in, idx_file.as_deref());
                }
                error(NO_INDEX_MSG);
                return Err(Exit(1));
            }
        }
    }

    let filters = Filters {
        s,
        libraries: filter::read_group_libraries(in_header),
        bed_post_filter: s.multi_region && !s.fetch_pairs && s.bed.is_some() && !regions.is_empty(),
    };
    let raw = raw_path(s, reader.format(), unmap);
    let n_targets = in_header.parsed().reference_sequences().len() as i32;
    let mut ctx = Ctx {
        s,
        in_header,
        header,
        names: samx_core::raw::ref_names(header),
        filters,
        out,
        un_out,
        count: 0,
        processed: 0,
        sam_input,
        sam_raw: sam_input && raw_options(s, unmap) && !sam_fast_ok(s, unmap),
        unmap,
        ref_lens: header
            .parsed()
            .reference_sequences()
            .values()
            .map(|r| usize::from(r.length()) as i64)
            .collect(),
        buf: Vec::new(),
        last_tid: 0,
    };

    let fail = |e: std::io::Error| -> Exit {
        // `check_sam_write1`, then `stream_view`'s read error, both with htslib's errno.
        if let Some(w) = e.get_ref().and_then(|x| x.downcast_ref::<WriteFailed>()) {
            // `--write-index`: `hts_idx_push` refused the record (htslib logged why).
            let push = w
                .err
                .get_ref()
                .and_then(|x| x.downcast_ref::<samx_core::sort::IndexPushError>());
            if let Some(p) = push {
                eprintln!("{p}");
            }
            let suffix = if let Some(p) = push {
                // A position past the BAI limit sets `ERANGE`; an unsorted one leaves errno 0.
                if p.0.contains("cannot be stored in a bai index") {
                    ": Numerical result out of range".to_string()
                } else {
                    String::new()
                }
            } else if samx_core::hts_log::is_os_error(&w.err) {
                format!(": {}", errno_text(&w.err))
            } else if cram_write::encode_failed_at_write(&w.err) {
                format!(": {}", cram_write::ENCODE_FAILURE_ERRNO)
            } else {
                String::new()
            };
            let name = if w.un {
                s.fn_un_out.as_deref()
            } else {
                s.fn_out.as_deref()
            };
            match name {
                Some(f) => error(format!("writing to \"{f}\" failed{suffix}")),
                None => error(format!("writing to standard output failed{suffix}")),
            }
            error(format!("error reading file \"{}\"{suffix}", s.fn_in));
            return Exit(1);
        }
        // `filter=` failed to evaluate (htslib printed why): the stale errno, if any.
        if let Some(x) = samx_core::filter::as_filter_error(&e) {
            let suffix = if x.0 == "ENOENT" {
                ": No such file or directory"
            } else {
                ""
            };
            error(format!("error reading file \"{}\"{suffix}", s.fn_in));
            return Exit(1);
        }
        // htslib logged why the record failed to parse (a SAM line).
        if noodles::sam::samx_log::is_reported(&e) {
            error(format!("error reading file \"{}\"", s.fn_in));
            return Exit(1);
        }
        // htslib's reports show `strerror(errno)` only when errno was set.
        let msg = e.to_string();
        let suffix = if msg.starts_with("[E::") {
            // A parse failure that htslib logged itself (and left EINVAL behind).
            eprintln!("{msg}");
            if msg.starts_with("[E::bam_read1]") {
                String::new()
            } else {
                ": Invalid argument".to_string()
            }
        } else if msg.starts_with("reference sequence not found") {
            ": No such file or directory".to_string()
        } else if noodles::cram::samx_log::is_logged(&e) {
            // A CRAM reference that could not be loaded: the lookup's errno.
            format!(": {msg}")
        } else {
            if samx_core::hts_log::is_os_error(&e) {
                format!(": {}", errno_text(&e))
            } else {
                String::new()
            }
        };
        error(format!("error reading file \"{}\"{suffix}", s.fn_in));
        Exit(1)
    };

    // `multi_region_view`: a region query that fails reports the iterator's `curr_tid` (the
    // last record's reference; a `filter=` failure is the read error samx can report this way,
    // the others keep `stream_view`'s message).
    let region_fail = |e: std::io::Error, tid: i32| -> Exit {
        if samx_core::filter::as_filter_error(&e).is_some() {
            error(format!("retrieval of region #{tid} failed"));
            return Exit(1);
        }
        fail(e)
    };
    let sequential = indexed.is_none() || regions.is_empty();
    if s.fetch_pairs {
        let ir = indexed.as_mut().expect("index opened for -P");
        pairs::run(&mut ctx, ir, reader.format(), regions)?;
    } else if s.multi_region {
        let mut list: Vec<Region> = Vec::new();
        for r in regions {
            match region::parse(r, in_header) {
                Ok(x) => list.push(x),
                Err(_) => eprintln!(
                    "[main_samview] region \"{r}\" specifies an invalid region or unknown reference. Continue anyway."
                ),
            }
        }
        if regions.is_empty() {
            match &s.bed {
                None => {
                    error("No regions or BED file have been provided. Aborting.");
                    return Err(Exit(1));
                }
                Some(b) => {
                    for (name, beg, end) in b.merged() {
                        list.push(Region::Ref {
                            name,
                            start: beg + 1,
                            end: Some(end),
                        });
                    }
                }
            }
        }
        if list.is_empty() {
            error("Region list is empty or could not be created. Aborting.");
            return Err(Exit(1));
        }
        let ir = indexed.as_mut().expect("index opened for -M");
        let done = raw
            && ir
                .query_multi_raw(in_header, &list, |rec| {
                    ctx.process_raw(rec)?;
                    Ok(true)
                })
                .map_err(|e| region_fail(e, ctx.last_tid))?;
        if !done {
            ir.query_multi(in_header, &list, |rec| {
                ctx.process(rec)?;
                Ok(true)
            })
            .map_err(|e| region_fail(e, ctx.last_tid))?;
        }
    } else if sequential
        && raw
        && sam_par_threads > 1
        && reader.bam_stream().is_some()
        && in_filter.is_none()
        && sam_par::eligible(&mut ctx)
    {
        sam_par::run(reader, &mut ctx, n_targets, sam_par_threads).map_err(fail)?;
    } else if sequential && raw && reader.bam_stream().is_some() {
        let mut rec = Vec::new();
        while let Some(more) = reader.next_raw_bam(n_targets, &mut rec)
            && more.map_err(fail)?
        {
            ctx.process_raw(&rec).map_err(fail)?;
        }
    } else if sequential && let Some(r) = reader.fastx_reader().filter(|_| raw) {
        let mut rec = Vec::new();
        while r.read(&mut rec).map_err(fail)? {
            ctx.process_raw(&rec).map_err(fail)?;
        }
    } else if sequential
        && raw
        && reader.format() == Format::Cram
        && reader
            .for_each_raw_cram(in_header.parsed(), |rec| {
                ctx.process_raw(rec)?;
                Ok(true)
            })
            .map_err(fail)?
            .is_some()
    {
    } else if sequential {
        // SAM lines `samfast` takes stay raw; the rest (and other formats) are `RecordBuf`s.
        let fast = raw_options(s, unmap)
            && reader
                .for_each_sam(in_header.parsed(), |rec| {
                    match rec {
                        SamRecord::Raw(r) => ctx.process_raw(r)?,
                        SamRecord::Buf(b) => ctx.process(b)?,
                    }
                    Ok(true)
                })
                .map_err(fail)?;
        if !fast {
            let parsed = in_header.parsed().clone();
            reader
                .for_each_record(&parsed, |rec| {
                    ctx.process(rec)?;
                    Ok(true)
                })
                .map_err(fail)?;
        }
    } else {
        let Some(ir) = indexed.as_mut() else {
            unreachable!("index opened for regions")
        };
        for r in regions {
            match region::parse(r, in_header) {
                // `*` on an index with no placed or unplaced reads: `sam_itr_querys` is NULL.
                Ok(Region::Unmapped) if ir.unmapped_query_fails() => eprintln!(
                    "[main_samview] region \"{r}\" specifies an invalid region or unknown reference. Continue anyway."
                ),
                Err(_) => eprintln!(
                    "[main_samview] region \"{r}\" specifies an invalid region or unknown reference. Continue anyway."
                ),
                Ok(reg) => {
                    // Each region gets a new iterator.
                    ctx.last_tid = 0;
                    let done = raw
                        && ir
                            .query_raw(in_header, &reg, |rec| {
                                ctx.process_raw(rec)?;
                                Ok(true)
                            })
                            .map_err(|e| region_fail(e, ctx.last_tid))?;
                    if !done {
                        ir.query(in_header, &reg, |rec| {
                            ctx.process(rec)?;
                            Ok(true)
                        })
                        .map_err(|e| region_fail(e, ctx.last_tid))?;
                    }
                }
            }
        }
    }
    Ok((ctx.count, ctx.processed, ctx.out, ctx.un_out))
}

/// `view -c` whose filters read only flags, positions, CIGAR, MAPQ and mate fields: CRAM input
/// can then skip names, bases, qualities and tags (samtools sets `CRAM_OPT_REQUIRED_FIELDS`
/// from the same options). Anything that writes records (`-U`) or reads names (`-N`,
/// subsampling), tags (`-d/-D/-r/-R/-l`), sequence (`-m`, `-z`) or everything (`-e`, an input
/// `filter=`) decodes in full.
fn count_needs_core_fields_only(s: &Settings) -> bool {
    s.is_count
        && s.fn_un_out.is_none()
        && s.rghash.is_none()
        && s.rnhash.is_none()
        && s.tvhash.is_none()
        && s.tag.is_none()
        && s.library.is_none()
        && s.filter.is_none()
        && !s
            .ga
            .in_opts
            .iter()
            .any(|(n, _)| n.eq_ignore_ascii_case("filter"))
        && s.min_qlen <= 0
        && s.subsam_frac <= 0.0
        && s.sanitize == 0
        && !s.fetch_pairs
}

/// The read error for a failed `-e` expression: the message is `"ENOENT"` when htslib leaves that
/// errno behind, else empty.
fn expr_io_error(m: String) -> std::io::Error {
    if m == "ENOENT" {
        samx_core::hts_log::os_error(2)
    } else {
        std::io::Error::other(String::new())
    }
}
