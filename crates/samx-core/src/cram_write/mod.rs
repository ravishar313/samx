//! CRAM 3.0/3.1 writing from raw BAM records, as htslib 1.25 writes it where that changes what
//! the file decodes to.
//!
//! What a CRAM record decodes to depends on choices the encoder makes: which `MD`/`NM` tags it
//! drops (the decoder regenerates them at the end of the tags), the reference mode of each
//! container (external reference, none, embedded, or a consensus built from the reads), and
//! therefore how records are grouped into slices and containers. Those decisions are ports of
//! htslib (`cram_put_bam_seq`, `cram_next_container`, `cram_encode_container`,
//! `cram_write_SAM_hdr`), down to the state that carries over between containers, so samx's CRAM
//! decodes to exactly what samtools' would. How the data is stored (codecs, block layout, mate
//! attachment) is samx's own.
//!
//! The main thread batches records and makes every mode decision in file order (as single-threaded
//! samtools does); encoding a container runs on worker threads, and containers are written in
//! order.

mod consensus;
mod crai;
mod encode;
mod fmt;
mod mates;
mod rans;

use std::collections::{BTreeMap, HashMap, VecDeque};
use std::io::{self, Write};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, mpsc};
use std::thread;

use self::encode::{Consensus, EncOpts, Encoded, Job, RefMode, Shared};
use crate::cram_ref::{PlainRefMeta, RefLoader};
use crate::header::{Header, line_tag};
use crate::io::Output;
use crate::sort::record::RawRecord;

pub use self::crai::{CraiError, build as build_crai};
pub use self::encode::EncodeError;

const SEQS_PER_SLICE: i32 = 10000;
const BASES_PER_SLICE: i64 = SEQS_PER_SLICE as i64 * 500;
const CRAM_DEFAULT_LEVEL: i32 = 5;
const REF_CACHE_MAX_BYTES: usize = 256 << 20;

/// htslib's log lines (`[W::func] message`) in the order a single-threaded samtools prints
/// them: a line logged while containers are still encoding on worker threads waits until those
/// containers' own warnings are out. `None` marks a container in flight; the queue is empty or
/// starts with one.
#[derive(Default)]
struct Logq {
    items: VecDeque<Option<String>>,
}

impl Logq {
    fn log(&mut self, level: char, func: &str, msg: &str) {
        self.line(format!("[{level}::{func}] {msg}"));
    }

    fn line(&mut self, l: String) {
        if self.items.is_empty() {
            eprintln!("{l}");
        } else {
            self.items.push_back(Some(l));
        }
    }

    /// A container was handed to a worker.
    fn wait(&mut self) {
        self.items.push_back(None);
    }

    /// The oldest container is done (or was encoded inline): its lines, then those that waited.
    fn done(&mut self, lines: &[String]) {
        if let Some(None) = self.items.front() {
            self.items.pop_front();
        }
        for l in lines {
            eprintln!("{l}");
        }
        while let Some(Some(_)) = self.items.front() {
            if let Some(Some(l)) = self.items.pop_front() {
                eprintln!("{l}");
            }
        }
    }

    /// Give up on ordering (an error ended the stream): print what is queued.
    fn flush(&mut self) {
        for l in self.items.drain(..).flatten() {
            eprintln!("{l}");
        }
    }
}

/// CRAM settings: htslib's `cram_fd` fields that `--output-fmt-option` and the mode string set.
#[derive(Clone, Debug)]
pub struct CramOptions {
    pub major: u8,
    pub minor: u8,
    pub level: i32,
    pub seqs_per_slice: i32,
    pub bases_per_slice: i64,
    pub slices_per_container: i32,
    pub embed_ref: i32,
    pub no_ref: bool,
    pub ap_delta: bool,
    pub ignore_md5: bool,
    pub use_bzip2: bool,
    pub use_rans: bool,
    pub use_tok: bool,
    pub use_fqz: bool,
    pub use_arith: bool,
    pub use_lzma: bool,
    pub multi_seq: i32,
    pub store_md: bool,
    pub store_nm: bool,
    pub remove_ur: bool,
    pub lossy_names: i32,
    /// The reference FASTA (`ref_fn`).
    pub reference: Option<String>,
}

impl CramOptions {
    /// `cram_dopen` defaults; `level_digit` is a digit from the mode string (`wc1`).
    pub fn new(level_digit: Option<i32>) -> Self {
        Self {
            major: 3,
            minor: 1,
            level: level_digit.unwrap_or(CRAM_DEFAULT_LEVEL),
            seqs_per_slice: SEQS_PER_SLICE,
            bases_per_slice: BASES_PER_SLICE,
            slices_per_container: 1,
            embed_ref: -1,
            no_ref: false,
            ap_delta: false,
            ignore_md5: false,
            use_bzip2: false,
            use_rans: true,
            use_tok: true,
            use_fqz: false,
            use_arith: false,
            use_lzma: false,
            multi_seq: -1,
            store_md: false,
            store_nm: false,
            remove_ur: false,
            lossy_names: 0,
            reference: None,
        }
    }

    /// `hts_opt_apply` for the options `hts_opt_add` accepted (lower-case names), in order.
    /// `Err` carries htslib's messages; samtools then fails to open the output.
    pub fn apply(&mut self, opts: &[(String, String)]) -> Result<(), String> {
        for (name, val) in opts {
            self.set(name, val)?;
        }
        Ok(())
    }

    fn set(&mut self, name: &str, val: &str) -> Result<(), String> {
        let int = || -> i64 { val.trim().parse::<i64>().unwrap_or(0) };
        let flag = || int() != 0;
        match name {
            "seqs_per_slice" => {
                self.seqs_per_slice = int() as i32;
                if self.bases_per_slice == BASES_PER_SLICE {
                    self.bases_per_slice = i64::from(self.seqs_per_slice) * 500;
                }
            }
            "bases_per_slice" => self.bases_per_slice = int(),
            "slices_per_container" => self.slices_per_container = int() as i32,
            "embed_ref" => self.embed_ref = int() as i32,
            "no_ref" => self.no_ref = flag(),
            "pos_delta" => self.ap_delta = flag(),
            "ignore_md5" => self.ignore_md5 = flag(),
            "lossy_names" => self.lossy_names = int() as i32,
            "use_bzip2" => self.use_bzip2 = flag(),
            "use_rans" => self.use_rans = flag(),
            "use_tok" => self.use_tok = flag(),
            "use_fqz" => self.use_fqz = flag(),
            "use_arith" => self.use_arith = flag(),
            "use_lzma" => self.use_lzma = flag(),
            "multi_seq_per_slice" => self.multi_seq = int() as i32,
            "store_md" => self.store_md = flag(),
            "store_nm" => self.store_nm = flag(),
            "remove_ur" => self.remove_ur = flag(),
            "level" => self.level = int() as i32,
            "reference" => self.set_reference(val),
            "version" => self.set_version(val)?,
            "fast" => {
                if self.level == CRAM_DEFAULT_LEVEL {
                    self.level = 1;
                }
                self.use_tok = false;
                self.seqs_per_slice = 10000;
                self.profile_bases();
            }
            "normal" => self.profile_bases(),
            "small" => {
                if self.level == CRAM_DEFAULT_LEVEL {
                    self.level = 6;
                }
                self.use_bzip2 = true;
                self.use_fqz = true;
                self.seqs_per_slice = 25000;
                self.profile_bases();
            }
            "archive" => {
                if self.level == CRAM_DEFAULT_LEVEL {
                    self.level = 7;
                }
                self.use_bzip2 = true;
                self.use_fqz = true;
                self.use_arith = true;
                if self.level > 7 {
                    self.use_lzma = true;
                }
                self.seqs_per_slice = 100000;
                self.profile_bases();
            }
            // Reading, threading and FASTQ options: no effect on what is written.
            _ => {}
        }
        Ok(())
    }

    fn profile_bases(&mut self) {
        if self.bases_per_slice == BASES_PER_SLICE {
            self.bases_per_slice = i64::from(self.seqs_per_slice) * 500;
        }
    }

    /// `CRAM_OPT_REFERENCE` / `hts_set_fai_filename`: `path` is the FASTA or its `.fai`.
    pub fn set_reference(&mut self, path: &str) {
        let fasta = path.split_once("##idx##").map_or(path, |(f, _)| f);
        let fasta = fasta.strip_suffix(".fai").unwrap_or(fasta);
        self.reference = Some(fasta.to_string());
    }

    /// `CRAM_OPT_VERSION`: `sscanf("%d.%d")`.
    fn set_version(&mut self, s: &str) -> Result<(), String> {
        fn int(s: &str) -> Option<(i64, &str)> {
            let t = s.trim_start();
            let (sign, d) = match t.as_bytes().first() {
                Some(b'-') => (-1, &t[1..]),
                Some(b'+') => (1, &t[1..]),
                _ => (1, t),
            };
            let n = d.bytes().take_while(u8::is_ascii_digit).count();
            if n == 0 {
                return None;
            }
            Some((sign * d[..n].parse::<i64>().unwrap_or(i64::MAX), &d[n..]))
        }
        let parsed = int(s).and_then(|(major, rest)| {
            let rest = rest.strip_prefix('.')?;
            int(rest).map(|(minor, _)| (major, minor))
        });
        let Some((major, minor)) = parsed else {
            return Err(format!(
                "[E::cram_set_voption] Malformed version string {s}"
            ));
        };
        match (major, minor) {
            (1, 0) | (2, 0) | (2, 1) | (3, 0) | (3, 1) => {
                self.major = major as u8;
                self.minor = minor as u8;
                self.use_rans = major >= 3;
                self.use_tok = major == 3 && minor >= 1;
                Ok(())
            }
            _ => Err(
                "[E::cram_set_voption] Unknown version string; use 1.0, 2.0, 2.1, 3.0 or 3.1"
                    .into(),
            ),
        }
    }

    fn enc_opts(&self) -> EncOpts {
        EncOpts {
            major: self.major,
            minor: self.minor,
            level: self.level,
            use_bzip2: self.use_bzip2,
            use_lzma: self.use_lzma,
            use_rans: self.use_rans,
            use_tok: self.use_tok,
            use_fqz: self.use_fqz,
            use_arith: self.use_arith,
            store_md: self.store_md,
            store_nm: self.store_nm,
            ap_delta: self.ap_delta,
            lossy_names: self.lossy_names,
        }
    }
}

/// `cram_fd` state that carries from one container to the next.
struct FdState {
    multi_seq: i32,
    multi_seq_user: i32,
    last_slice: usize,
    unsorted: bool,
    last_ri_count: usize,
    no_ref: bool,
    embed_ref: i32,
    no_ref_counter: i32,
    record_counter: i64,
}

/// The container being filled (`fd->ctr`).
struct Batch {
    data: Vec<u8>,
    ends: Vec<usize>,
    /// Records in each finished slice.
    slices: Vec<usize>,
    has_slice: bool,
    curr_rec: usize,
    slice_rec: usize,
    s_num_bases: i64,
    /// Not reset per slice, as in htslib.
    s_aux_bytes: i64,
    curr_ref: i32,
    multi_seq: bool,
    no_ref: bool,
    embed_ref: i32,
    record_counter: i64,
    refs_used: Option<Vec<u32>>,
}

impl Batch {
    fn new(st: &FdState) -> Self {
        Self {
            data: Vec::new(),
            ends: Vec::new(),
            slices: Vec::new(),
            has_slice: false,
            curr_rec: 0,
            slice_rec: 0,
            s_num_bases: 0,
            s_aux_bytes: 0,
            curr_ref: -2,
            multi_seq: false,
            no_ref: st.no_ref,
            embed_ref: st.embed_ref,
            record_counter: st.record_counter,
            refs_used: None,
        }
    }

    fn rec(&self, i: usize) -> &[u8] {
        let s = if i == 0 { 0 } else { self.ends[i - 1] };
        &self.data[s..self.ends[i]]
    }

    /// `cram_update_curr_slice`
    fn close_slice(&mut self) {
        if self.has_slice {
            self.slices.push(self.curr_rec);
            self.has_slice = false;
        }
    }
}

/// One `.crai` line.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CraiEntry {
    pub ref_id: i32,
    pub start: i64,
    pub span: i64,
    pub container: u64,
    pub landmark: i64,
    pub size: i64,
}

impl CraiEntry {
    /// The line as htslib writes it.
    pub fn line(&self) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\n",
            self.ref_id, self.start, self.span, self.container, self.landmark, self.size
        )
    }
}

type Done = (u64, Result<Encoded, EncodeError>);

struct Pool {
    jobs: Option<mpsc::SyncSender<(u64, Job)>>,
    done: mpsc::Receiver<Done>,
    workers: Vec<thread::JoinHandle<()>>,
    in_flight: usize,
    limit: usize,
}

pub struct CramWriter {
    out: Output,
    file_id: Vec<u8>,
    opts: CramOptions,
    st: FdState,
    c: Option<Batch>,
    shared: Option<Arc<Shared>>,
    loader: Option<RefLoader>,
    cache: HashMap<i32, Arc<Vec<u8>>>,
    names: Vec<Vec<u8>>,
    lens: Vec<i64>,
    m5: Vec<Option<String>>,
    validated: Vec<bool>,
    /// Bytes written so far.
    pos: u64,
    index: Option<Vec<CraiEntry>>,
    /// An index failure stopped the output.
    failed: bool,
    threads: usize,
    pool: Option<Pool>,
    next_seq: u64,
    write_seq: u64,
    /// The first container `finish` flushed (the ones before were flushed by record writes).
    close_seq: Option<u64>,
    /// A container flushed by a record write failed to encode ([`EncodeFailedAtWrite`]).
    write_failed: bool,
    pending: BTreeMap<u64, Result<Encoded, EncodeError>>,
    lg: Logq,
}

fn io_err(m: impl Into<String>) -> io::Error {
    io::Error::other(m.into())
}

/// A container failed to encode that single-threaded htslib encodes inside `sam_write1` (the
/// record that starts the next container), so samtools reports a failed write, not a failed
/// close, even when samx's encoder threads report it later.
#[derive(Debug)]
pub struct EncodeFailedAtWrite;

impl std::fmt::Display for EncodeFailedAtWrite {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("CRAM encoding failed")
    }
}

impl std::error::Error for EncodeFailedAtWrite {}

/// The `errno` samtools reports with a failed CRAM encode (`print_error_errno` after
/// `cram_encode_container` fails): nothing in the encoder sets it, so it is the ENOENT an earlier
/// lookup left behind (seen in `view` and `sort` alike).
pub const ENCODE_FAILURE_ERRNO: &str = "No such file or directory";

/// Whether `e` is (or wraps, through `io::Error`s and error sources) an
/// [`EncodeFailedAtWrite`].
pub fn encode_failed_at_write(e: &io::Error) -> bool {
    let mut cur: Option<&(dyn std::error::Error + 'static)> =
        e.get_ref().map(|x| x as &(dyn std::error::Error + 'static));
    while let Some(x) = cur {
        if x.is::<EncodeFailedAtWrite>() {
            return true;
        }
        cur = match x.downcast_ref::<io::Error>() {
            Some(i) => i.get_ref().map(|y| y as &(dyn std::error::Error + 'static)),
            None => x.source(),
        };
    }
    false
}

impl CramWriter {
    /// `file_name` is the name samtools opened (htslib keeps its first 20 bytes as the file id).
    /// `threads` > 0 encodes containers on that many worker threads (0: on the caller's).
    pub fn new(out: Output, file_name: &str, opts: CramOptions, threads: usize) -> Self {
        let st = FdState {
            multi_seq: opts.multi_seq,
            multi_seq_user: opts.multi_seq,
            last_slice: 0,
            unsorted: false,
            last_ri_count: 0,
            no_ref: opts.no_ref,
            embed_ref: opts.embed_ref,
            no_ref_counter: 0,
            record_counter: 0,
        };
        Self {
            out,
            file_id: file_name.as_bytes().to_vec(),
            opts,
            st,
            c: None,
            shared: None,
            loader: None,
            cache: HashMap::new(),
            names: Vec::new(),
            lens: Vec::new(),
            m5: Vec::new(),
            validated: Vec::new(),
            pos: 0,
            index: None,
            threads,
            pool: None,
            next_seq: 0,
            write_seq: 0,
            close_seq: None,
            write_failed: false,
            pending: BTreeMap::new(),
            lg: Logq::default(),
            failed: false,
        }
    }

    /// Collect `.crai` entries as containers are written.
    pub fn enable_index(&mut self) {
        self.index = Some(Vec::new());
    }

    fn emit(&mut self, b: &[u8]) -> io::Result<()> {
        self.out.write_all(b)?;
        self.pos += b.len() as u64;
        Ok(())
    }

    /// `cram_write_SAM_hdr`: the file definition and the header container, with `@SQ` `M5`
    /// (and `UR`, when a reference was given) filled in.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        let parsed = header.parsed();
        self.names = parsed
            .reference_sequences()
            .keys()
            .map(|n| n.to_vec())
            .collect();
        self.lens = parsed
            .reference_sequences()
            .values()
            .map(|m| usize::from(m.length()) as i64)
            .collect();
        // htslib parses the header once more for CRAM output (`sam_hrecs_update_hashes`).
        let mut seen: std::collections::HashSet<&[u8]> = Default::default();
        for l in header.text().split(|&c| c == b'\n') {
            if let Some(id) = l
                .starts_with(b"@RG\t")
                .then(|| line_tag(l, b"ID"))
                .flatten()
                && !seen.insert(id)
            {
                let id = String::from_utf8_lossy(id).into_owned();
                self.lg.log(
                    'W',
                    "sam_hrecs_update_hashes",
                    &format!("Duplicate entry \"{id}\" in sam header"),
                );
            }
        }
        let reference = self.opts.reference.clone().map(PathBuf::from);
        self.loader = Some(
            RefLoader::new(reference.as_deref(), header.text()).map_err(|e| {
                io_err(format!(
                    "failed to open reference \"{}\": {e}",
                    self.opts.reference.as_deref().unwrap_or("")
                ))
            })?,
        );
        // `sanitise_SQ_lines` once `-T`'s index is loaded: @SQ lengths the FASTA contradicts.
        // htslib then takes the FASTA's length (`hrecs->ref[i].len`), which bounds an
        // embed_ref=2 consensus.
        if let Some(loader) = &self.loader {
            for (name, ln) in self.names.iter().zip(self.lens.iter_mut()) {
                if let Some(len) = loader.primary_length(name)
                    && len != 0
                    && len as i64 != *ln
                {
                    let shown = String::from_utf8_lossy(name).into_owned();
                    self.lg.log(
                        'W',
                        "sanitise_SQ_lines",
                        &format!("Header @SQ length mismatch for ref {shown}, {ln} vs {len}"),
                    );
                    *ln = len as i64;
                }
            }
        }

        // Header lines, edited in place.
        let mut lines: Vec<Vec<u8>> = header
            .text()
            .split_inclusive(|&c| c == b'\n')
            .map(|l| l.strip_suffix(b"\n").unwrap_or(l).to_vec())
            .collect();
        // The first `@SQ` line of each name.
        let mut sq_line: HashMap<&[u8], usize> = HashMap::new();
        for (li, l) in lines.iter().enumerate() {
            if l.starts_with(b"@SQ\t")
                && let Some(n) = line_tag(l, b"SN")
            {
                sq_line.entry(n).or_insert(li);
            }
        }
        let sq_of: Vec<Option<usize>> = self
            .names
            .iter()
            .map(|n| sq_line.get(n.as_slice()).copied())
            .collect();
        drop(sq_line);
        self.validated.resize(self.names.len(), false);
        if !self.st.no_ref && self.st.embed_ref <= 1 {
            // In htslib's order: name by name, a missing `@SQ` line is an error, and one
            // without `M5` loads the reference (whose failure stops here).
            let n = sq_of
                .iter()
                .position(Option::is_none)
                .unwrap_or(sq_of.len());
            let want: Vec<usize> = (0..n)
                .filter(|&i| sq_of[i].is_some_and(|li| line_tag(&lines[li], b"M5").is_none()))
                .collect();
            let (md5s, failed) = self.header_md5s(&want)?;
            for (&i, hex) in want.iter().zip(&md5s) {
                self.validated[i] = true;
                set_tag(
                    &mut lines[sq_of[i].expect("in want")],
                    b"M5",
                    hex.as_bytes(),
                );
            }
            let end = match failed {
                Some(_) if self.st.embed_ref != -1 => {
                    return Err(io_err("failed to write the CRAM header"));
                }
                Some(k) => {
                    let f = "cram_write_SAM_hdr";
                    self.lg
                        .log('W', f, "No M5 tags present and could not find reference");
                    self.lg.log('W', f, "Enabling embed_ref=2 option");
                    self.lg.log(
                        'W',
                        f,
                        "NOTE: the CRAM file will be bigger than using an external reference",
                    );
                    self.st.embed_ref = 2;
                    want[k]
                }
                None if n < sq_of.len() => {
                    return Err(io_err("[main_samview] failed to write the SAM header"));
                }
                None => n,
            };
            if let Some(ur) = self.opts.reference.as_deref().map(full_path) {
                for li in sq_of[..end].iter().flatten() {
                    set_tag(&mut lines[*li], b"UR", ur.as_bytes());
                }
            }
        }
        if self.opts.remove_ur {
            for l in lines.iter_mut().filter(|l| l.starts_with(b"@SQ\t")) {
                remove_tag(l, b"UR");
            }
        }
        // "1.0 requires an UNKNOWN read-group": after the last @RG line, else at the end.
        let mut unknown_rg = None;
        if self.opts.major == 1
            && !lines
                .iter()
                .any(|l| l.starts_with(b"@RG\t") && line_tag(l, b"ID") == Some(&b"UNKNOWN"[..]))
        {
            unknown_rg = Some(
                lines
                    .iter()
                    .rposition(|l| l.starts_with(b"@RG\t"))
                    .map_or(lines.len(), |i| i + 1),
            );
        }
        let mut text = Vec::with_capacity(header.text().len() + 64 * self.names.len());
        for (li, l) in lines.iter().enumerate() {
            if unknown_rg == Some(li) {
                text.extend_from_slice(b"@RG\tID:UNKNOWN\tSM:UNKNOWN\n");
            }
            text.extend_from_slice(l);
            text.push(b'\n');
        }
        if unknown_rg == Some(lines.len()) {
            text.extend_from_slice(b"@RG\tID:UNKNOWN\tSM:UNKNOWN\n");
        }
        self.m5 = sq_of
            .iter()
            .map(|li| {
                li.and_then(|li| line_tag(&lines[li], b"M5"))
                    .map(|v| String::from_utf8_lossy(v).into_owned())
            })
            .collect();
        let mut rg = HashMap::new();
        for l in lines.iter().filter(|l| l.starts_with(b"@RG\t")) {
            if let Some(id) = line_tag(l, b"ID") {
                let n = rg.len() as i32;
                rg.entry(id.to_vec()).or_insert(n);
            }
        }
        self.shared = Some(Arc::new(Shared {
            opts: self.opts.enc_opts(),
            rg,
        }));

        let def = fmt::file_definition(self.opts.major, self.opts.minor, &self.file_id);
        self.emit(&def)?;
        match self.opts.major {
            // CRAM 1: an `int32` length and the text, no container.
            1 => {
                self.emit(&(text.len() as i32).to_le_bytes())?;
                self.emit(&text)?;
            }
            2 => self.emit(&fmt::header_container_v2(&text))?,
            _ => self.emit(&fmt::header_container(&text, self.opts.level))?,
        }
        Ok(())
    }

    /// `cram_get_ref`: reference `id`, uppercase, or `None` (with htslib's warnings).
    fn get_ref(&mut self, id: i32) -> Option<Arc<Vec<u8>>> {
        if id < 0 {
            return None;
        }
        if let Some(s) = self.cache.get(&id) {
            return Some(s.clone());
        }
        let need = self.lens.get(id as usize).copied().unwrap_or(0).max(0) as usize;
        let mut cached_bytes: usize = self.cache.values().map(|v| v.len()).sum();
        if cached_bytes.saturating_add(need) > REF_CACHE_MAX_BYTES {
            self.cache.retain(|_, v| Arc::strong_count(v) > 1);
        }
        let mut seq = Vec::new();
        if !self.load_ref(id as usize, &mut seq) {
            return None;
        }
        seq.make_ascii_uppercase();
        cached_bytes = self.cache.values().map(|v| v.len()).sum();
        if cached_bytes.saturating_add(seq.len()) > REF_CACHE_MAX_BYTES {
            self.cache.retain(|_, v| Arc::strong_count(v) > 1);
        }
        let seq = Arc::new(seq);
        self.cache.insert(id, seq.clone());
        Some(seq)
    }

    fn warn_if_missing_from_primary(&mut self, name: &[u8], shown: &str) {
        if self.opts.reference.is_some()
            && self.loader.as_ref().is_some_and(|l| !l.in_primary(name))
        {
            self.lg.log(
                'W',
                "cram_get_ref",
                &format!("Reference file given, but ref '{shown}' not present"),
            );
        }
    }

    fn log_ref_failed(&mut self, name: &[u8], shown: &str) {
        // The `UR` fallback's own errors (`refs_load_fai` opening the FASTA).
        let ur = self.loader.as_ref().and_then(|l| l.ur(name));
        match ur {
            Some(Err(())) => self.lg.log(
                'E',
                "cram_populate_ref",
                "UR tags pointing to remote files are not supported",
            ),
            Some(Ok(path)) => {
                if let Err(e) = probe_open(&path) {
                    self.lg.log(
                        'E',
                        "fai_build3_core",
                        &format!("Failed to open the file {path} : {}", strerror(&e)),
                    );
                    self.lg.log(
                        'E',
                        "refs_load_fai",
                        &format!("Failed to open reference file '{path}'"),
                    );
                }
            }
            None => {}
        }
        self.lg.log(
            'W',
            "cram_get_ref",
            &format!("Failed to populate reference \"{shown}\""),
        );
        self.lg.log(
            'W',
            "cram_get_ref",
            "See https://www.htslib.org/doc/reference_seqs.html for further suggestions",
        );
    }

    /// Reference `i` as stored, into `seq`, with `cram_get_ref`'s warnings;
    /// `false` when it is not found.
    fn load_ref(&mut self, i: usize, seq: &mut Vec<u8>) -> bool {
        let Some(name) = self.names.get(i).cloned() else {
            return false;
        };
        if self.loader.is_none() {
            return false;
        }
        let shown = String::from_utf8_lossy(&name).into_owned();
        self.warn_if_missing_from_primary(&name, &shown);
        let Some(loader) = self.loader.as_mut() else {
            return false;
        };
        match loader.load_into(&name, seq) {
            Some(Ok(())) => true,
            _ => {
                self.log_ref_failed(&name, &shown);
                false
            }
        }
    }

    /// Stream reference `i` into an incremental MD5 without allocating the sequence buffer.
    fn stream_ref_md5(&mut self, i: usize) -> Option<String> {
        let name = self.names.get(i).cloned()?;
        self.loader.as_ref()?;
        let shown = String::from_utf8_lossy(&name).into_owned();
        self.warn_if_missing_from_primary(&name, &shown);
        let loader = self.loader.as_mut()?;
        match loader.md5_of(&name) {
            Some(Ok(hex)) => Some(hex),
            _ => {
                self.log_ref_failed(&name, &shown);
                None
            }
        }
    }

    /// Stream MD5s for a contiguous run of references in an uncompressed `-T` FASTA.
    /// Stops at the earliest failure so warning order matches single-threaded htslib.
    fn parallel_plain_md5s(
        &self,
        path: &Path,
        run: &[PlainRefMeta],
    ) -> io::Result<(Vec<String>, Option<usize>)> {
        if self.threads == 0 || run.len() <= 1 {
            let mut file = crate::io::open_file(path)?;
            let mut buf = [0u8; 1 << 16];
            let mut out = Vec::with_capacity(run.len());
            for (idx, &meta) in run.iter().enumerate() {
                match crate::cram_ref::stream_plain_md5(&mut file, meta, &mut buf) {
                    Ok(hex) => out.push(hex),
                    Err(_) => return Ok((out, Some(idx))),
                }
            }
            return Ok((out, None));
        }
        let workers = self.threads.min(run.len());
        let next = AtomicUsize::new(0);
        let first_err = AtomicUsize::new(usize::MAX);
        let (res_tx, res_rx) = mpsc::channel::<Option<(usize, Result<String, ()>)>>();
        let mut slots: Vec<Option<Result<String, ()>>> = vec![None; run.len()];
        let mut worker_failed = false;
        thread::scope(|s| {
            for _ in 0..workers {
                let next = &next;
                let first_err = &first_err;
                let res_tx = res_tx.clone();
                s.spawn(move || {
                    struct PanicGuard {
                        done: bool,
                        tx: mpsc::Sender<Option<(usize, Result<String, ()>)>>,
                    }
                    impl Drop for PanicGuard {
                        fn drop(&mut self) {
                            if !self.done {
                                let _ = self.tx.send(None);
                            }
                        }
                    }
                    let mut guard = PanicGuard {
                        done: false,
                        tx: res_tx,
                    };
                    let Ok(mut file) = crate::io::open_file(path) else {
                        return;
                    };
                    let mut buf = [0u8; 1 << 16];
                    loop {
                        let idx = next.fetch_add(1, Ordering::Relaxed);
                        if idx >= run.len() || idx >= first_err.load(Ordering::Relaxed) {
                            guard.done = true;
                            break;
                        }
                        let res = crate::cram_ref::stream_plain_md5(&mut file, run[idx], &mut buf)
                            .map_err(|_| ());
                        if res.is_err() {
                            first_err.fetch_min(idx, Ordering::Relaxed);
                        }
                        if guard.tx.send(Some((idx, res))).is_err() {
                            guard.done = true;
                            break;
                        }
                    }
                });
            }
            drop(res_tx);
            for msg in res_rx {
                match msg {
                    Some((idx, res)) => slots[idx] = Some(res),
                    None => worker_failed = true,
                }
            }
        });
        if worker_failed {
            return Err(io_err("CRAM M5 worker failed"));
        }
        let mut out = Vec::with_capacity(run.len());
        for (idx, slot) in slots.into_iter().enumerate() {
            match slot {
                Some(Ok(hex)) => out.push(hex),
                Some(Err(())) => return Ok((out, Some(idx))),
                None => return Err(io_err("CRAM M5 worker failed")),
            }
        }
        Ok((out, None))
    }

    /// The `M5` of each reference in `want`, in order: streamed in 64 KiB chunks (on workers
    /// when `self.threads > 0` for plain `-T` FASTAs, preserving exact htslib warning order).
    /// Stops at the first reference that fails to load and returns its position in `want` too.
    fn header_md5s(&mut self, want: &[usize]) -> io::Result<(Vec<String>, Option<usize>)> {
        let mut out = Vec::with_capacity(want.len());
        if self.threads == 0 {
            for (k, &i) in want.iter().enumerate() {
                match self.stream_ref_md5(i) {
                    Some(hex) => out.push(hex),
                    None => return Ok((out, Some(k))),
                }
            }
            return Ok((out, None));
        }
        let primary_path = self
            .loader
            .as_ref()
            .and_then(|l| l.primary_path())
            .filter(|p| !p.to_str().is_some_and(crate::remote::is_url))
            .map(Path::to_path_buf);
        let mut k = 0;
        while k < want.len() {
            let run_start = k;
            let mut run = Vec::new();
            if let Some(loader) = &self.loader
                && primary_path.is_some()
            {
                while k < want.len() {
                    let name = &self.names[want[k]];
                    match loader.primary_plain_meta(name) {
                        Some(Ok(meta)) => {
                            run.push(meta);
                            k += 1;
                        }
                        _ => break,
                    }
                }
            }
            if !run.is_empty() {
                let path = primary_path.as_deref().expect("checked above");
                match self.parallel_plain_md5s(path, &run) {
                    Ok((hexes, None)) => out.extend(hexes),
                    Ok((hexes, Some(bad))) => {
                        out.extend(hexes);
                        let fail_k = run_start + bad;
                        let name = self.names[want[fail_k]].clone();
                        let shown = String::from_utf8_lossy(&name).into_owned();
                        self.log_ref_failed(&name, &shown);
                        return Ok((out, Some(fail_k)));
                    }
                    Err(e) => return Err(e),
                }
            }
            if k < want.len() {
                match self.stream_ref_md5(want[k]) {
                    Some(hex) => out.push(hex),
                    None => return Ok((out, Some(k))),
                }
                k += 1;
            }
        }
        Ok((out, None))
    }

    /// `validate_md5`
    fn validate_md5(&mut self, id: i32, seq: &[u8]) -> io::Result<()> {
        if self.opts.ignore_md5 || id < 0 || id as usize >= self.names.len() {
            return Ok(());
        }
        let i = id as usize;
        if self.validated[i] {
            return Ok(());
        }
        let Some(m5) = &self.m5[i] else {
            return Ok(());
        };
        if *m5 != md5_hex(seq) {
            let name = String::from_utf8_lossy(&self.names[i]).into_owned();
            self.log_err(
                "validate_md5",
                &format!("SQ header M5 tag discrepancy for reference '{name}'"),
            );
            self.lg.log(
                'E',
                "validate_md5",
                "Please use the correct reference, or consider using embed_ref=2",
            );
            return Err(io_err("CRAM reference MD5 mismatch"));
        }
        self.validated[i] = true;
        Ok(())
    }

    /// `cram_put_bam_seq`: `rec` is a BAM record without its `block_size`.
    pub fn write_record(&mut self, rec: &[u8]) -> io::Result<()> {
        if self.failed {
            return Err(io_err("CRAM output failed"));
        }
        let tid = rec.tid();
        if tid < -1 || tid >= self.names.len() as i32 {
            self.log_err(
                "cram_put_bam_seq",
                &format!("Reference id {tid} is outside the header range"),
            );
            return Err(io_err("invalid reference id"));
        }
        if self.c.is_none() {
            self.c = Some(Batch::new(&self.st));
        }
        let max_rec = self.opts.seqs_per_slice.max(1) as usize;
        let max_slice = self.opts.slices_per_container.max(1) as usize;
        let bases_per_slice = self.opts.bases_per_slice;
        let (event, embed_ref) = {
            let c = self.c.as_ref().expect("set above");
            (
                !c.has_slice
                    || c.curr_rec == max_rec
                    || (tid != c.curr_ref && c.curr_ref >= -1)
                    || c.s_num_bases + c.s_aux_bytes >= bases_per_slice,
                c.embed_ref,
            )
        };
        if event {
            let (multi, curr_ref, slice_rec, curr_rec, new_container) = {
                let c = self.c.as_ref().expect("set above");
                let mut multi = self.st.multi_seq == 1;
                let curr_ref = if c.has_slice { c.curr_ref } else { tid };
                let quarter = (max_rec + 8) / 4;
                if self.st.multi_seq == -1
                    && c.curr_rec + 8 < quarter
                    && self.st.last_slice != 0
                    && self.st.last_slice + 8 < quarter
                    && embed_ref <= 0
                {
                    multi = true;
                } else if self.st.multi_seq == 1
                    && self.st.last_ri_count <= max_slice
                    && self.st.multi_seq_user != 1
                {
                    multi = false;
                }
                let new_container = c.curr_rec == max_rec
                    || self.st.multi_seq != 1
                    || !c.has_slice
                    || c.s_num_bases + c.s_aux_bytes >= bases_per_slice;
                (multi, curr_ref, c.slice_rec, c.curr_rec, new_container)
            };
            if new_container {
                self.next_container(tid, max_slice)?;
            }
            if !multi && self.st.multi_seq == 1 && self.st.multi_seq_user == -1 {
                self.st.multi_seq = -1;
            } else if multi {
                self.st.multi_seq = 1;
                let c = self.c.as_mut().expect("container");
                c.multi_seq = true;
                if self.st.embed_ref > 0 && c.curr_rec == 0 && c.slices.is_empty() {
                    self.lg.log(
                        'W',
                        "cram_put_bam_seq",
                        "Changing from embed_ref to no_ref mode",
                    );
                    c.embed_ref = 0;
                    self.st.embed_ref = 0;
                    c.no_ref = true;
                    self.st.no_ref = true;
                }
                if c.refs_used.is_none() {
                    c.refs_used = Some(vec![0; self.names.len()]);
                }
            }
            self.st.last_slice = curr_rec - slice_rec;
            let c = self.c.as_mut().expect("container");
            c.slice_rec = c.curr_rec;
            if tid >= 0
                && curr_ref >= 0
                && tid != curr_ref
                && embed_ref <= 0
                && !self.st.unsorted
                && multi
            {
                match &c.refs_used {
                    None => c.refs_used = Some(vec![0; self.names.len()]),
                    Some(u) if u[tid as usize] != 0 => {
                        self.st.unsorted = true;
                        self.st.multi_seq = 1;
                    }
                    Some(_) => {}
                }
            }
            c.curr_ref = tid;
            if tid >= 0
                && let Some(u) = &mut c.refs_used
            {
                u[tid as usize] += 1;
            }
        }
        let l_seq = rec.l_seq() as i64;
        let bases = if l_seq != 0 {
            l_seq
        } else {
            let qlen: i64 = crate::sort::record::real_cigar(rec)
                .ops()
                .filter(|&op| (0x3C1A7u32 >> ((op & 0xf) << 1)) & 1 != 0)
                .map(|op| i64::from(op >> 4))
                .sum();
            if qlen > 100_000_000 {
                let name = String::from_utf8_lossy(rec.qname()).into_owned();
                self.log_err(
                    "cram_put_bam_seq",
                    &format!("CIGAR query length {qlen} for read \"{name}\" is too long"),
                );
                return Err(io_err("CIGAR query length too long"));
            }
            qlen
        };
        let c = self.c.as_mut().expect("container");
        c.s_num_bases += bases;
        c.data.extend_from_slice(rec);
        c.ends.push(c.data.len());
        c.curr_rec += 1;
        c.s_aux_bytes += rec.aux().len() as i64;
        self.st.record_counter += 1;
        Ok(())
    }

    /// `cram_next_container`: close the slice, flush the container when it is full or the
    /// reference changes, and start a new slice.
    fn next_container(&mut self, tid: i32, max_slice: usize) -> io::Result<()> {
        let c = self.c.as_mut().expect("container");
        if c.curr_ref == -2 {
            c.curr_ref = tid;
        }
        c.close_slice();
        if c.slices.len() == max_slice || (tid != c.curr_ref && !c.multi_seq) {
            let full = self.c.take().expect("container");
            self.flush(full)?;
            let mut c = Batch::new(&self.st);
            c.curr_ref = tid;
            self.c = Some(c);
        }
        let c = self.c.as_mut().expect("container");
        c.has_slice = true;
        c.curr_rec = 0;
        c.s_num_bases = 0;
        Ok(())
    }

    /// The head of `cram_encode_container`: the container's reference mode (updating the state
    /// later containers start from), then hand it to the encoder.
    fn flush(&mut self, mut c: Batch) -> io::Result<()> {
        c.close_slice();
        if c.ends.is_empty() {
            return Ok(());
        }
        if self.opts.major == 1 {
            // htslib 1.25's `cram_encode_container` cannot encode CRAM 1: the record that
            // starts a second container fails to write (the failed one is dropped), and records
            // still in the first fail at close. Only the header is written.
            return Err(io_err("CRAM 1.0 containers cannot be encoded"));
        }
        let first_tid = c.rec(0).tid();
        let mut failed_embed = self.st.no_ref_counter >= 5;
        if !failed_embed && c.embed_ref == -2 {
            self.lg.log(
                'W',
                "cram_encode_container",
                &format!(
                    "Retrying embed_ref=2 mode for #{}/5",
                    self.st.no_ref_counter
                ),
            );
            self.st.no_ref = false;
            c.no_ref = false;
            self.st.embed_ref = 2;
            c.embed_ref = 2;
        } else if failed_embed && c.embed_ref == -2 {
            self.lg.log(
                'W',
                "cram_encode_container",
                "Keeping non-ref mode from now on",
            );
            self.st.embed_ref = 0;
            c.embed_ref = 0;
        }
        let mut refs: Vec<(i32, Arc<Vec<u8>>)> = Vec::new();
        let mut cons: Vec<Consensus> = Vec::new();
        let mode = 'restart: loop {
            refs.clear();
            cons.clear();
            let mut embed_ref = c.embed_ref;
            let mut no_ref = c.no_ref;
            let mut auto_ref = false;
            if !no_ref {
                if embed_ref <= 1 {
                    let seq = self.get_ref(first_tid);
                    match seq {
                        None if first_tid >= 0 => {
                            let f = "cram_encode_container";
                            if c.multi_seq {
                                // `!c->pos_sorted`: multi-reference containers are unsorted.
                                self.lg.log(
                                    'W',
                                    f,
                                    &format!("Failed to load reference #{first_tid}"),
                                );
                                self.lg.log('W', f, "Switching to non-ref mode");
                                c.embed_ref = 0;
                                self.st.embed_ref = 0;
                                c.no_ref = true;
                                self.st.no_ref = true;
                                continue 'restart;
                            }
                            if embed_ref == 0 {
                                self.log_err(f, &format!("Failed to load reference #{first_tid}"));
                                return Err(io_err("failed to load reference"));
                            }
                            self.lg
                                .log('W', f, &format!("Failed to load reference #{first_tid}"));
                            self.lg.log(
                                'W',
                                f,
                                "Enabling embed_ref=2 mode to auto-generate reference",
                            );
                            if embed_ref <= 0 {
                                self.lg.log(
                                    'W',
                                    f,
                                    "NOTE: the CRAM file will be bigger than using an external reference",
                                );
                            }
                            embed_ref = 2;
                            c.embed_ref = 2;
                            self.st.embed_ref = 2;
                            auto_ref = true;
                        }
                        Some(seq) => {
                            // htslib checks `c->ref_seq_id`: the first slice's reference, -2
                            // for multi-reference containers.
                            if !c.multi_seq {
                                self.validate_md5(first_tid, &seq)?;
                            }
                            refs.push((first_tid, seq));
                        }
                        None => {}
                    }
                } else {
                    auto_ref = true;
                }
                if auto_ref && first_tid < 0 {
                    embed_ref = 0;
                    no_ref = true;
                    c.no_ref = true;
                }
            }
            if !no_ref && let Some(used) = c.refs_used.clone() {
                for (i, &n) in used.iter().enumerate() {
                    if n == 0 {
                        continue;
                    }
                    match self.get_ref(i as i32) {
                        Some(seq) => {
                            self.validate_md5(i as i32, &seq)?;
                            if !refs.iter().any(|(t, _)| *t == i as i32) {
                                refs.push((i as i32, seq));
                            }
                        }
                        None => {
                            self.lg.log(
                                'W',
                                "cram_encode_container",
                                "Failed to find reference, switching to non-ref mode",
                            );
                            no_ref = true;
                            c.no_ref = true;
                        }
                    }
                }
            }
            if embed_ref == 2 {
                // A consensus per slice. htslib tries this even when a reference used by a
                // multi-reference container just switched it to `no_ref` (its local `embed_ref`
                // is still 2); a failure then still counts and retries later.
                let ln = self
                    .lens
                    .get(first_tid.max(0) as usize)
                    .copied()
                    .unwrap_or(0);
                let mut r = 0;
                let mut ok = true;
                for (sn, &n) in c.slices.iter().enumerate() {
                    let recs: Vec<&[u8]> = (r..r + n).map(|i| c.rec(i)).collect();
                    r += n;
                    let got = if first_tid < 0 {
                        Err(consensus::Fail::Other)
                    } else {
                        consensus::generate(&recs, ln)
                    };
                    match got {
                        Ok(k) => {
                            cons.push(k);
                            self.st.no_ref_counter -= i32::from(self.st.no_ref_counter > 0);
                        }
                        Err(e) => {
                            if e == consensus::Fail::Unsorted {
                                self.lg.log(
                                    'E',
                                    "cram_generate_reference",
                                    "Cannot build reference with unsorted data",
                                );
                            }
                            let f = "cram_encode_container";
                            let m = "Failed to build reference, switching to non-ref mode";
                            if sn > 0 {
                                self.log_err(f, m);
                                return Err(io_err("failed to build reference"));
                            }
                            self.lg.log('W', f, m);
                            c.embed_ref = -2;
                            self.st.embed_ref = -2;
                            c.no_ref = true;
                            self.st.no_ref = true;
                            self.st.no_ref_counter += 1;
                            failed_embed = true;
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue 'restart;
                }
                if no_ref {
                    cons.clear();
                    break RefMode::NoRef;
                }
                break RefMode::Consensus;
            }
            if no_ref {
                break RefMode::NoRef;
            }
            break if embed_ref > 0 {
                RefMode::Embed
            } else {
                RefMode::Ref
            };
        };
        let _ = failed_embed;

        // `fd->last_RI_count`: distinct reference ids in the container.
        let mut ids: Vec<i32> = (0..c.ends.len()).map(|i| c.rec(i).tid()).collect();
        ids.sort_unstable();
        ids.dedup();
        self.st.last_ri_count = ids.len();

        // Keep only the references this container used (and drop the rest when many or large).
        let cache_bytes: usize = self.cache.values().map(|v| v.len()).sum();
        if self.cache.len() > 2 || cache_bytes > REF_CACHE_MAX_BYTES {
            self.cache.retain(|t, _| refs.iter().any(|(r, _)| r == t));
        }

        let job = Job {
            data: c.data,
            ends: c.ends,
            slices: c.slices,
            record_counter: c.record_counter,
            multi: c.multi_seq,
            mode,
            refs,
            cons,
        };
        self.dispatch(job)
    }

    /// An error ends the stream: first the warnings of the containers still encoding, as htslib
    /// would have printed them before reaching this point.
    fn log_err(&mut self, func: &str, msg: &str) {
        if self.pool.is_some() {
            let _ = self.drain(true);
        }
        self.lg.flush();
        self.lg.log('E', func, msg);
    }

    fn shared(&self) -> Arc<Shared> {
        self.shared.clone().expect("write_header first")
    }

    fn dispatch(&mut self, job: Job) -> io::Result<()> {
        if self.threads == 0 {
            let r = encode::encode(&self.shared(), &job);
            self.next_seq += 1;
            self.write_seq = self.next_seq;
            return self.write_encoded(r);
        }
        if self.pool.is_none() {
            let (jtx, jrx) = mpsc::sync_channel::<(u64, Job)>(self.threads * 2);
            let (dtx, drx) = mpsc::channel::<Done>();
            let jrx = Arc::new(Mutex::new(jrx));
            let workers = (0..self.threads)
                .map(|_| {
                    let jrx = jrx.clone();
                    let dtx = dtx.clone();
                    let sh = self.shared();
                    thread::spawn(move || {
                        loop {
                            let msg = jrx.lock().map_or(None, |r| r.recv().ok());
                            let Some((seq, job)) = msg else { break };
                            if dtx.send((seq, encode::encode(&sh, &job))).is_err() {
                                break;
                            }
                        }
                    })
                })
                .collect();
            self.pool = Some(Pool {
                jobs: Some(jtx),
                done: drx,
                workers,
                in_flight: 0,
                limit: self.threads * 2,
            });
        }
        let seq = self.next_seq;
        self.next_seq += 1;
        self.lg.wait();
        {
            let pool = self.pool.as_mut().expect("set above");
            pool.jobs
                .as_ref()
                .expect("open")
                .send((seq, job))
                .map_err(|_| io_err("CRAM encoder thread failed"))?;
            pool.in_flight += 1;
        }
        self.drain(false)
    }

    /// Write finished containers in order; with `all`, wait for every one.
    fn drain(&mut self, all: bool) -> io::Result<()> {
        loop {
            let (got, block) = {
                let pool = self.pool.as_mut().expect("pool");
                let block = all && pool.in_flight > 0 || pool.in_flight >= pool.limit;
                let got = if block {
                    pool.done.recv().ok()
                } else {
                    pool.done.try_recv().ok()
                };
                if got.is_some() {
                    pool.in_flight -= 1;
                }
                (got, block)
            };
            let got_some = got.is_some();
            match got {
                Some((seq, r)) => {
                    self.pending.insert(seq, r);
                }
                None if block => return Err(io_err("CRAM encoder thread failed")),
                None => {}
            }
            while let Some(r) = self.pending.remove(&self.write_seq) {
                self.write_seq += 1;
                self.write_encoded(r)?;
            }
            let pool = self.pool.as_ref().expect("pool");
            if !got_some && !(all && pool.in_flight > 0) {
                return Ok(());
            }
        }
    }

    fn write_encoded(&mut self, r: Result<Encoded, EncodeError>) -> io::Result<()> {
        let e = match r {
            Ok(e) => e,
            Err(e) => {
                self.lg.done(&[e.to_string()]);
                self.lg.flush();
                // `write_seq` has moved past the container that failed.
                let seq = self.write_seq.wrapping_sub(1);
                if self.close_seq.is_none_or(|c| seq < c) {
                    self.write_failed = true;
                    return Err(io::Error::other(EncodeFailedAtWrite));
                }
                return Err(io_err("CRAM encoding failed"));
            }
        };
        self.lg.done(&e.warnings);
        let cpos = self.pos;
        if let Some(index) = &mut self.index {
            // The container header's length: the slices end the container.
            let hdr = e.bytes.len() - e.slices.last().map_or(0, |s| s.landmark + s.size);
            for s in &e.slices {
                if let (-2, Some(done)) = (s.ref_id, s.unsorted) {
                    // htslib indexes each slice after writing it and stops there, with the
                    // references before the unsorted record indexed.
                    for &(r, start, end) in &s.per_ref[..done] {
                        index.push(CraiEntry {
                            ref_id: r,
                            start,
                            span: end - start + 1,
                            container: cpos,
                            landmark: s.landmark as i64,
                            size: s.size as i64,
                        });
                    }
                    let end = hdr + s.landmark + s.size;
                    self.out.write_all(&e.bytes[..end])?;
                    self.pos += end as u64;
                    self.lg.log(
                        'E',
                        "cram_index_build_multiref",
                        "CRAM file is not sorted by chromosome / position",
                    );
                    self.failed = true;
                    return Err(io_err("CRAM index failed"));
                }
                if s.ref_id == -2 {
                    for &(r, start, end) in &s.per_ref {
                        index.push(CraiEntry {
                            ref_id: r,
                            start,
                            span: end - start + 1,
                            container: cpos,
                            landmark: s.landmark as i64,
                            size: s.size as i64,
                        });
                    }
                } else {
                    index.push(CraiEntry {
                        ref_id: s.ref_id,
                        start: s.start,
                        span: s.span,
                        container: cpos,
                        landmark: s.landmark as i64,
                        size: s.size as i64,
                    });
                }
            }
        }
        self.emit(&e.bytes)
    }

    /// `cram_flush`: encode and write the container being filled, so the next record starts a
    /// new one.
    pub fn flush_container(&mut self) -> io::Result<()> {
        if self.failed {
            return Err(io_err("CRAM output failed"));
        }
        if let Some(c) = self.c.take() {
            self.flush(c)?;
        }
        if self.pool.is_some() {
            self.drain(true)?;
        }
        Ok(())
    }

    /// Write `bytes`, whole containers taken from another CRAM file of this version, after the
    /// container being filled (`samtools cat` copies containers so: `cram_write_container` +
    /// `cram_write_block`). They are not indexed.
    pub fn write_raw_container(&mut self, bytes: &[u8]) -> io::Result<()> {
        self.flush_container()?;
        self.emit(bytes)
    }

    /// Flush the last container and write the EOF container. Returns the `.crai` entries when
    /// indexing was enabled.
    pub fn finish(self) -> io::Result<Option<Vec<CraiEntry>>> {
        let (r, index) = self.finish_with_index();
        r.map(|()| index)
    }

    /// [`Self::finish`], with the `.crai` entries written so far even when it fails (htslib
    /// closes the index file whatever happens).
    pub fn finish_with_index(mut self) -> (io::Result<()>, Option<Vec<CraiEntry>>) {
        let r = self.finish_inner();
        self.stop_pool();
        (r, self.index.take())
    }

    /// Close the job queue and wait for the encoder threads, so none outlives the writer (the
    /// containers still queued are dropped).
    fn stop_pool(&mut self) {
        if let Some(mut pool) = self.pool.take() {
            pool.jobs = None;
            drop(pool.done);
            for w in pool.workers.drain(..) {
                let _ = w.join();
            }
        }
    }

    fn finish_inner(&mut self) -> io::Result<()> {
        if self.shared.is_none() {
            return Ok(());
        }
        if self.failed {
            return Err(io_err("CRAM output failed"));
        }
        self.close_seq = Some(self.next_seq);
        // After a write whose container failed to encode, htslib has dropped the container
        // being filled and `cram_close` only writes the EOF container.
        let r = if self.write_failed {
            self.c = None;
            Ok(())
        } else {
            self.flush_rest()
        };
        match r {
            Ok(()) => {}
            Err(e) if self.write_failed => {
                self.write_eof()?;
                return Err(e);
            }
            Err(e) => return Err(e),
        }
        self.write_eof()
    }

    fn flush_rest(&mut self) -> io::Result<()> {
        if let Some(c) = self.c.take() {
            self.flush(c)?;
        }
        if self.pool.is_some() {
            self.drain(true)?;
        }
        Ok(())
    }

    fn write_eof(&mut self) -> io::Result<()> {
        match self.opts.major {
            1 => {}
            2 => self.emit(&fmt::EOF_V2)?,
            _ => self.emit(&fmt::EOF_V3)?,
        }
        self.out.flush()
    }
}

/// A writer dropped without [`CramWriter::finish`] (an error stopped the output) still waits for
/// its encoder threads.
impl Drop for CramWriter {
    fn drop(&mut self) {
        self.stop_pool();
        self.lg.flush();
    }
}

/// `bgzf_open` of a reference: open it and read a byte (a directory opens, then fails).
fn probe_open(path: &str) -> io::Result<()> {
    use std::io::Read;
    let mut f = crate::io::open_file(path)?;
    let mut b = [0u8; 1];
    f.read(&mut b).map(|_| ())
}

/// C's `strerror` text for an OS error (Rust appends " (os error N)").
fn strerror(e: &io::Error) -> String {
    crate::hts_log::errno_text(e)
}

/// `full_path`: absolute paths as they are, others after the working directory.
fn full_path(p: &str) -> String {
    if std::path::Path::new(p).is_absolute() || p.starts_with('/') || p.contains("://") {
        return p.to_string();
    }
    match std::env::current_dir() {
        Ok(d) => format!("{}/{p}", d.display()),
        Err(_) => p.to_string(),
    }
}

fn md5_hex(seq: &[u8]) -> String {
    let d = noodles::cram::md5::digest(seq);
    d.iter().map(|b| format!("{b:02x}")).collect()
}

/// `sam_hdr_update_line` for one tag: replace its value, or append it.
fn set_tag(line: &mut Vec<u8>, tag: &[u8; 2], val: &[u8]) {
    let mut out = Vec::with_capacity(line.len() + val.len() + 4);
    let mut found = false;
    for (i, f) in line.split(|&c| c == b'\t').enumerate() {
        if i > 0 {
            out.push(b'\t');
        }
        if i > 0 && !found && f.len() >= 3 && &f[..2] == tag && f[2] == b':' {
            out.extend_from_slice(&f[..3]);
            out.extend_from_slice(val);
            found = true;
        } else {
            out.extend_from_slice(f);
        }
    }
    if !found {
        out.push(b'\t');
        out.extend_from_slice(tag);
        out.push(b':');
        out.extend_from_slice(val);
    }
    *line = out;
}

fn remove_tag(line: &mut Vec<u8>, tag: &[u8; 2]) {
    let kept: Vec<&[u8]> = line
        .split(|&c| c == b'\t')
        .enumerate()
        .filter(|(i, f)| *i == 0 || !(f.len() >= 3 && &f[..2] == tag && f[2] == b':'))
        .map(|(_, f)| f)
        .collect();
    *line = kept.join(&b'\t');
}

/// Write `entries` as a `.crai` file (gzip-compressed text) at `path`.
pub fn write_crai(path: &Path, entries: &[CraiEntry]) -> io::Result<()> {
    write_crai_to(crate::io::create_file(path)?, entries)
}

/// [`write_crai`] to an open file.
pub fn write_crai_to(mut f: impl Write, entries: &[CraiEntry]) -> io::Result<()> {
    let mut text = Vec::new();
    for e in entries {
        text.extend_from_slice(e.line().as_bytes());
    }
    let z = fmt::gzip(&text, 6).ok_or_else(|| io_err("gzip failed"))?;
    f.write_all(&z)?;
    f.flush()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn options_follow_htslib() {
        let mut o = CramOptions::new(None);
        o.apply(&[("seqs_per_slice".into(), "100".into())]).unwrap();
        assert_eq!(o.bases_per_slice, 50000);
        o.apply(&[("seqs_per_slice".into(), "200".into())]).unwrap();
        // Only the default is replaced.
        assert_eq!(o.bases_per_slice, 50000);
        let mut o = CramOptions::new(None);
        o.apply(&[("version".into(), "3.0".into())]).unwrap();
        assert!(o.use_rans && !o.use_tok && o.minor == 0);
        assert!(o.apply(&[("version".into(), "3".into())]).is_err());
        assert!(o.apply(&[("version".into(), "4.0".into())]).is_err());
        // CRAM 2 turns rANS off; a later use_rans turns it back on (option order counts).
        o.apply(&[("version".into(), "2.1".into())]).unwrap();
        assert!(o.major == 2 && o.minor == 1 && !o.use_rans && !o.use_tok);
        assert!(!o.enc_opts().ge31());
        o.apply(&[("use_rans".into(), "1".into())]).unwrap();
        assert!(o.use_rans);
        let mut o = CramOptions::new(None);
        o.apply(&[("archive".into(), "1".into())]).unwrap();
        assert_eq!((o.level, o.seqs_per_slice, o.use_arith), (7, 100000, true));
        o.set_reference("ref.fa.fai");
        assert_eq!(o.reference.as_deref(), Some("ref.fa"));
    }

    #[test]
    fn header_tags() {
        let mut l = b"@SQ\tSN:a\tLN:5\tUR:x".to_vec();
        set_tag(&mut l, b"UR", b"/y");
        set_tag(&mut l, b"M5", b"abc");
        assert_eq!(l, b"@SQ\tSN:a\tLN:5\tUR:/y\tM5:abc");
        remove_tag(&mut l, b"UR");
        assert_eq!(l, b"@SQ\tSN:a\tLN:5\tM5:abc");
    }
}
