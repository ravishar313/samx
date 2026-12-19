//! `samx stats`: a port of samtools 1.25 `stats` (`stats.c`, `stats_isize.c`).
//!
//! `acc` collects (`collect_stats`), `output` prints (`output_stats`), `split` reproduces the
//! `-S` hash, `opts` parses the command line; this file drives them (`main_stats`) and reads
//! the input as raw BAM records (BAM directly, CRAM through samx-core's raw CRAM encoder, SAM
//! lines through `samfast`, or noodles and the BAM encoder for lines it leaves).

mod acc;
pub(crate) mod cfmt;
pub mod fuzzing;
mod isize;
mod opts;
mod output;
mod rec;
mod split;

use std::io::{self, IsTerminal, Write};

use anyhow::Result;
use noodles::bam;
use noodles::sam::alignment::RecordBuf;
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaiFormat;
use samx_core::filter::RecordFilter;
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, Format, ReaderOptions};
use samx_core::region::{self, IndexedReader, Region};
use samx_core::samfast;
use samx_core::sort::record::from_bam_block;

use acc::{Fatal, Info, Pairs, RefFetch, RefStats, Regions, Stats};
use rec::Rec;

/// htslib `HTS_POS_MAX`: "to the end of the reference".
const HTS_POS_MAX: i64 = ((i32::MAX as i64) << 32) | i32::MAX as i64;
const REG_INC: usize = 100;

impl RefFetch for Faidx {
    fn fetch(&mut self, name: &[u8], beg: i64, end: i64) -> Result<Vec<u8>, i64> {
        self.fetch_seq64(name, beg, end).map_err(|e| e.code())
    }
}

/// The reference as `collect` takes it.
fn fai_mut(f: &mut Option<Box<dyn RefFetch>>) -> Option<&mut dyn RefFetch> {
    match f {
        Some(b) => {
            let r: &mut dyn RefFetch = &mut **b;
            Some(r)
        }
        None => None,
    }
}

/// How the run ends early.
enum Exit {
    /// `error(fmt, …)`: the message on stderr, exit 1.
    Fatal(String),
    /// Exit with this status (the message, if any, already printed).
    Code(u8),
}

impl From<Fatal> for Exit {
    fn from(f: Fatal) -> Self {
        Exit::Fatal(f.0)
    }
}

/// Everything `collect_stats` needs for one record, for all stats objects.
struct Run {
    info: Info,
    all: Stats,
    splits: Vec<Stats>,
    hash: split::SplitHash,
    data: split::DataBuf,
    pairs: Pairs,
    fai: Option<Box<dyn RefFetch>>,
    targets: Option<String>,
}

impl Run {
    fn record(&mut self, raw: &[u8]) -> Result<(), Fatal> {
        self.record_at(raw, None)
    }

    /// `pos` overrides the record's (0-based) position and mate position: SAM positions past
    /// BAM's 32-bit fields.
    fn record_at(&mut self, raw: &[u8], pos: Option<(i64, i64)>) -> Result<(), Fatal> {
        let mut r = Rec::new(raw);
        if let Some((p, m)) = pos {
            r.pos = p;
            r.mpos = m;
        }
        if let Some(tag) = &self.info.split_tag {
            let t = tag.as_bytes();
            let key = [
                t.first().copied().unwrap_or(0),
                t.get(1).copied().unwrap_or(0),
            ];
            let Some(at) = self.data.load(&r, key) else {
                acc::fatal!("Tag '{tag}' not found in bam_line.\n");
            };
            let ty = self.data.cstr(at).first().copied().unwrap_or(0);
            if ty != b'Z' && ty != b'H' {
                acc::fatal!(
                    "Tag '{tag}' on read {} is type '{}', not 'Z' (string).\n",
                    String::from_utf8_lossy(r.qname),
                    ty as char
                );
            }
            let name = self.data.cstr(at + 1).to_vec();
            let idx = match self.hash.get(&self.data, &name) {
                Some(b) => self.hash.val(b),
                None => {
                    let mut s = Stats::new(&mut self.info)?;
                    if let Some(t) = &self.targets {
                        init_regions(&mut s, t, &self.info)?;
                    }
                    s.split_name = Some(name);
                    self.splits.push(s);
                    let idx = self.splits.len() - 1;
                    self.hash.put(&self.data, at + 1, idx);
                    idx
                }
            };
            let fai = fai_mut(&mut self.fai);
            self.splits[idx].collect(&r, &self.info, fai, &mut self.pairs)?;
        }
        let fai = fai_mut(&mut self.fai);
        self.all.collect(&r, &self.info, fai, &mut self.pairs)
    }
}

fn usage() -> Result<u8> {
    let mut o = io::stdout().lock();
    let _ = o.write_all(opts::USAGE.as_bytes());
    let _ = o.flush();
    Ok(1)
}

fn die(e: Exit) -> Result<u8> {
    let _ = io::stdout().flush();
    match e {
        Exit::Fatal(m) => {
            eprint!("{m}");
            Ok(1)
        }
        Exit::Code(c) => Ok(c),
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    match main_stats(args) {
        Ok(c) => Ok(c),
        Err(e) => die(e),
    }
}

/// htslib `bam_str2flag`: a number (`strtol` base 0) or comma-separated flag names; -1 for an
/// unknown name.
fn str2flag(s: &str) -> i32 {
    let (v, used) = cfmt::strtol0(s.as_bytes());
    if used != 0 {
        return v as i32;
    }
    let mut flag = 0;
    if s.is_empty() {
        return 0;
    }
    for name in s.split(',') {
        flag |= match name.to_ascii_uppercase().as_str() {
            "PAIRED" => 0x1,
            "PROPER_PAIR" => 0x2,
            "UNMAP" => 0x4,
            "MUNMAP" => 0x8,
            "REVERSE" => 0x10,
            "MREVERSE" => 0x20,
            "READ1" => 0x40,
            "READ2" => 0x80,
            "SECONDARY" => 0x100,
            "QCFAIL" => 0x200,
            "DUP" => 0x400,
            "SUPPLEMENTARY" => 0x800,
            _ => return -1,
        };
    }
    flag
}

fn main_stats(args: &[String]) -> Result<u8, Exit> {
    let p = opts::parse(args);
    let mut info = Info::new(p.argv.clone());
    let mut targets: Option<String> = None;
    let mut group_id: Option<String> = None;
    let mut sparse = false;
    let mut has_index_file = false;
    let mut threads: Option<i32> = None;
    let mut in_opts: Vec<(String, String)> = Vec::new();
    let mut fai: Option<Box<dyn RefFetch>> = None;
    for (c, v) in p.opts {
        let v = v.unwrap_or_default();
        let unknown = || Exit::Fatal(format!("Unknown argument: {v}\n"));
        match c {
            c if c == 'f' as u32 || c == 'F' as u32 => {
                let f = str2flag(&v);
                if f < 0 {
                    eprintln!("samtools stats: Unknown flag '{v}'");
                    return Err(Exit::Code(1));
                }
                if c == 'f' as u32 {
                    info.flag_require = f;
                } else {
                    info.flag_filter |= f;
                }
            }
            c if c == 'd' as u32 => info.flag_filter |= i32::from(rec::BAM_FDUP),
            c if c == 'X' as u32 => has_index_file = true,
            c if c == 's' as u32 => {}
            c if c == 'r' as u32 => match Faidx::load3(&v, None, None, FaiFormat::Fasta) {
                Ok(f) => fai = Some(Box::new(f)),
                Err(()) => return Err(Exit::Fatal(format!("Could not load faidx: {v}\n"))),
            },
            opts::GC_DEPTH => info.gcd_bin_size = cfmt::double_to_int(cfmt::atof(&v)),
            c if c == 'c' as u32 => match cfmt::scan3(&v) {
                Some((a, b, s)) => (info.cov_min, info.cov_max, info.cov_step) = (a, b, s),
                None => return Err(Exit::Fatal(format!("Unable to parse -c {v}\n"))),
            },
            c if c == 'l' as u32 => info.filter_readlen = cfmt::atoi(&v),
            c if c == 'i' as u32 => info.nisize = cfmt::atoi(&v),
            c if c == 'm' as u32 => info.isize_main_bulk = cfmt::atof(&v) as f32,
            c if c == 'q' as u32 => info.trim_qual = cfmt::atoi(&v),
            c if c == 't' as u32 => targets = Some(v),
            c if c == 'I' as u32 => group_id = Some(v),
            c if c == 'x' as u32 => sparse = true,
            c if c == 'S' as u32 => info.split_tag = Some(v),
            c if c == 'P' as u32 => info.split_prefix = Some(v),
            c if c == 'p' as u32 => info.remove_overlaps = true,
            c if c == 'g' as u32 => {
                info.cov_threshold = cfmt::atoi(&v);
                if info.cov_threshold < 0 || info.cov_threshold == i32::MAX {
                    return Err(Exit::Fatal(format!(
                        "Unsupported value for coverage threshold {}\n",
                        info.cov_threshold
                    )));
                }
            }
            opts::REF_STATS => info.ref_stats = true,
            opts::REF_STATS_CHUNK => {
                let mut n = cfmt::atoi(&v);
                if n <= 0 {
                    n = 1;
                }
                info.ref_chunksz = n.wrapping_mul(1024 * 1024);
            }
            opts::INPUT_FMT_OPTION => {
                if !crate::cmd::htsopts::add_fmt_option(&mut in_opts, &v) {
                    return Err(unknown());
                }
            }
            opts::REFERENCE => in_opts.push(("reference".into(), v)),
            c if c == '@' as u32 => match crate::cmd::flagstat::parse_int_value(&v) {
                Some(n) => threads = Some(n),
                None => {
                    eprintln!("Invalid threads value.");
                    return Err(unknown());
                }
            },
            opts::WRITE_INDEX => {}
            opts::VERBOSITY => {
                if let Some(n) = crate::cmd::flagstat::parse_int_value(&v) {
                    samx_core::hts_log::set_verbosity(n);
                }
                if crate::cmd::flagstat::parse_int_value(&v).is_none() {
                    eprintln!("Invalid verbosity value.");
                    return Err(unknown());
                }
            }
            _ => {
                let _ = usage();
                return Err(Exit::Code(1));
            }
        }
    }

    let argv = p.argv;
    let mut optind = p.optind;
    let bam_fname = match argv.get(optind) {
        Some(f) => {
            optind += 1;
            f.clone()
        }
        None => {
            if io::stdin().is_terminal() {
                let _ = usage();
                return Err(Exit::Code(1));
            }
            "-".to_string()
        }
    };

    let threads = threads.map_or_else(samx_core::threads::default_extra, |n| n.max(0) as usize);
    let ropts = ReaderOptions {
        reference: crate::cmd::htsopts::input_reference(&in_opts),
        fai_list: None,
        threads,
        minimal: false,
        shared_reference: false,
    };
    let header_failed = || {
        eprintln!("samtools stats: failed to read header for \"{bam_fname}\"");
        Exit::Code(1)
    };
    let mut input = match open_input(&bam_fname) {
        Ok(r) => r,
        Err(e) => {
            samx_core::hts_log::open_failed_io(&bam_fname, &e);
            eprintln!(
                "samtools stats: failed to open \"{bam_fname}\": {}",
                crate::cmd::flagstat::errno_text(&e)
            );
            return Err(Exit::Code(1));
        }
    };
    match io::BufRead::fill_buf(&mut input) {
        // htslib detects no alignment format in an empty or non-SAM text input.
        Ok(head) if !head.is_empty() && is_alignment(head) => {}
        _ => {
            samx_core::hts_log::take_opened_eof_state();
            return Err(header_failed());
        }
    }
    let reader = AlignmentReader::from_reader(input, &ropts);
    samx_core::hts_log::take_opened_eof_state();
    let mut reader = match reader {
        Ok(r) => r,
        Err(_) => return Err(header_failed()),
    };
    let decode_md = crate::cmd::htsopts::decode_md(&in_opts);
    let ignore_md5 = crate::cmd::htsopts::ignore_md5(&in_opts);
    let name_prefix = crate::cmd::htsopts::name_prefix(&in_opts);
    reader.set_decode_md(decode_md);
    reader.set_ignore_md5(ignore_md5);
    if let Some(p) = name_prefix {
        reader.set_raw_name_prefix(p.as_bytes());
    }
    let header = match reader.read_header() {
        Ok(h) => h,
        Err(_) => return Err(header_failed()),
    };
    // `--input-fmt-option filter=`: `sam_read1` and `sam_itr_next` skip what it rejects.
    let filter = crate::cmd::htsopts::input_filter(&in_opts, &header);
    reader.set_filter(filter.clone());
    let bam_idx_fname = if has_index_file {
        match argv.get(optind) {
            Some(f) => {
                optind += 1;
                Some(f.clone())
            }
            None => {
                eprintln!("No index file provided");
                return Err(Exit::Code(1));
            }
        }
    } else {
        None
    };

    info.targets = header
        .parsed()
        .reference_sequences()
        .iter()
        .map(|(n, r)| (n.to_vec(), usize::from(r.length()) as i64))
        .collect();
    info.has_fai = fai.is_some();

    let mut all = Stats::new(&mut info)?;
    if let Some(id) = &group_id {
        all.rg_hash = Some(group_ids(&header, id));
    }
    if let Some(t) = &targets {
        init_regions(&mut all, t, &info)?;
    }
    let mut run = Run {
        info,
        all,
        splits: Vec::new(),
        hash: split::SplitHash::default(),
        data: split::DataBuf::default(),
        pairs: Pairs::default(),
        fai,
        targets,
    };

    let regions_args = &argv[optind.min(argv.len())..];
    if !regions_args.is_empty() {
        let mut idx = match IndexedReader::open_with_header(
            &bam_fname,
            bam_idx_fname.as_deref(),
            &ropts,
            Some(&header),
        ) {
            Ok(mut i) => {
                i.set_decode_md(decode_md);
                i.set_ignore_md5(ignore_md5);
                if let Some(p) = name_prefix {
                    i.set_raw_name_prefix(p.as_bytes());
                }
                i.set_filter(filter.clone());
                i
            }
            Err(_) => {
                // `sam_index_load2`: `hts_idx_load3`'s lines (CRAM and FASTQ log other lines or none).
                if matches!(
                    reader.format(),
                    samx_core::io::Format::Sam
                        | samx_core::io::Format::SamGz
                        | samx_core::io::Format::Bam
                ) {
                    samx_core::hts_log::idx_failure(&bam_fname, bam_idx_fname.as_deref());
                }
                if let Some(i) = &bam_idx_fname {
                    eprintln!("Invalid index file '{i}'");
                }
                eprintln!("Random alignment retrieval only works for indexed files");
                return Err(Exit::Code(1));
            }
        };
        let mut regs: Vec<Region> = Vec::new();
        for a in regions_args {
            match region::parse(a, &header) {
                Ok(r) => regs.push(r),
                Err(_) => eprintln!(
                    "[W::hts_reglist_create] Region '{a}' specifies an unknown reference name. Continue anyway"
                ),
            }
        }
        if regs.is_empty() {
            eprintln!("Multi-region iterator could not be created");
            return Err(Exit::Code(1));
        }
        if run.targets.is_none() {
            run.all.nchunks = regions_args.len();
            replicate_regions(&mut run.all, &regs, &run.info);
        }
        query(&mut idx, &header, &regs, &mut run)?;
    } else {
        if run.info.cov_threshold > 0 && run.targets.is_none() {
            eprintln!("Coverage percentage calculation requires a list of target regions");
            return Err(Exit::Code(1));
        }
        stream(&mut reader, &header, &mut run)?;
    }

    if run.info.ref_stats {
        collect_refstats(&mut run.all, &run.info, fai_mut(&mut run.fai))?;
    }
    run.all.round_buffer_flush(-1, &run.info)?;
    let mut o = Vec::with_capacity(1 << 16);
    output::output_stats(&mut o, &mut run.all, &run.info, sparse);
    {
        let mut stdout = io::stdout().lock();
        let _ = stdout.write_all(&o);
        let _ = stdout.flush();
    }
    if let Some(tag) = run.info.split_tag.clone() {
        let _ = tag;
        let order: Vec<usize> = run.hash.values().collect();
        for i in order {
            let s = &mut run.splits[i];
            s.round_buffer_flush(-1, &run.info)?;
            let mut name = run
                .info
                .split_prefix
                .clone()
                .unwrap_or_else(|| bam_fname.clone())
                .into_bytes();
            name.push(b'_');
            name.extend_from_slice(s.split_name.as_deref().unwrap_or(b""));
            name.extend_from_slice(b".bamstat");
            let path = path_of(&name);
            o.clear();
            output::output_stats(&mut o, s, &run.info, sparse);
            if std::fs::write(&path, &o).is_err() {
                return Err(Exit::Fatal(format!(
                    "Could not open '{}' for writing.\n",
                    String::from_utf8_lossy(&name)
                )));
            }
        }
    }
    Ok(0)
}

/// `hts_open` of `path` (`-` is stdin; a `file##idx##index` name opens `file`).
fn open_input(path: &str) -> io::Result<Box<dyn io::BufRead>> {
    let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
    if path == "-" {
        return Ok(Box::new(io::BufReader::with_capacity(1 << 16, io::stdin())));
    }
    if samx_core::remote::is_url(path) {
        let s = samx_core::io::open_stream(path)?;
        if let Some(re) = s.remote_eof() {
            samx_core::hts_log::set_opened_eof_remote(re);
        }
        return Ok(Box::new(io::BufReader::with_capacity(1 << 16, s)));
    }
    let f = samx_core::io::open_file(path)?;
    if f.metadata().is_ok_and(|m| m.is_dir()) {
        return Err(samx_core::hts_log::os_error(21));
    }
    Ok(Box::new(io::BufReader::with_capacity(1 << 16, f)))
}

/// Whether htslib would read `head` as alignments: compressed (BGZF/gzip), CRAM, or SAM text
/// (a header line, or a tab-separated alignment line).
fn is_alignment(head: &[u8]) -> bool {
    if head.starts_with(&[0x1f, 0x8b]) || head.starts_with(b"CRAM") {
        return true;
    }
    for p in [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"] {
        if head.starts_with(p) {
            return true;
        }
    }
    let line = head.split(|&b| b == b'\n').next().unwrap_or(head);
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let num = |c: &[u8]| !c.is_empty() && c.iter().all(u8::is_ascii_digit);
    cols.len() >= 9 && num(cols[1]) && num(cols[3]) && num(cols[4])
}

#[cfg(unix)]
fn path_of(b: &[u8]) -> std::path::PathBuf {
    use std::os::unix::ffi::OsStrExt;
    std::ffi::OsStr::from_bytes(b).into()
}

#[cfg(not(unix))]
fn path_of(b: &[u8]) -> std::path::PathBuf {
    String::from_utf8_lossy(b).into_owned().into()
}

/// `sam_read1` failed part way: samtools returns `ret` (-2 for htslib's read errors) from
/// `main`, so the exit status is 254.
fn read_failure(what: &str) -> Exit {
    eprintln!("{what}");
    Exit::Code(254)
}

/// A record in BAM form and, when they do not fit BAM's fields, its real 0-based position and
/// mate position.
type Encoded<'a> = (&'a [u8], Option<(i64, i64)>);

/// Encode a noodles record as htslib holds it after `sam_parse1`.
struct Encoder {
    w: bam::io::Writer<Vec<u8>>,
    rec: Vec<u8>,
    n_targets: i32,
}

impl Encoder {
    fn new(header: &Header) -> Self {
        Encoder {
            w: bam::io::Writer::from(Vec::new()),
            rec: Vec::new(),
            n_targets: header.parsed().reference_sequences().len() as i32,
        }
    }

    /// The record in BAM form, and its real positions when they do not fit BAM's fields.
    fn encode(&mut self, header: &Header, rb: &RecordBuf, sam: bool) -> io::Result<Encoded<'_>> {
        use noodles::core::Position;
        use noodles::sam::alignment::io::Write as _;
        let mut normalized = if sam { normalize_sam_record(rb) } else { None };
        let start = |p: Option<Position>| p.map_or(-1, |p| usize::from(p) as i64 - 1);
        let r = normalized.as_ref().unwrap_or(rb);
        let (pos, mpos) = (start(r.alignment_start()), start(r.mate_alignment_start()));
        let big = pos > i64::from(i32::MAX) - 1 || mpos > i64::from(i32::MAX) - 1;
        if big {
            let mut n = r.clone();
            if pos >= 0 {
                *n.alignment_start_mut() = Some(Position::MIN);
            }
            if mpos >= 0 {
                *n.mate_alignment_start_mut() = Some(Position::MIN);
            }
            normalized = Some(n);
        }
        let rb = normalized.as_ref().unwrap_or(rb);
        self.w.get_mut().clear();
        self.w.write_alignment_record(header.parsed(), rb)?;
        self.rec.clear();
        self.rec.extend_from_slice(&self.w.get_ref()[4..]);
        from_bam_block(&mut self.rec, self.n_targets)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e.0))?;
        Ok((&self.rec, big.then_some((pos, mpos))))
    }
}

/// SAM record lines to raw BAM records: `samfast` where it can, otherwise exactly as
/// `AlignmentReader::for_each_record` reads a line (noodles, `normalize_sam_sequence`), then the
/// [`Encoder`], with htslib's 16-bit FLAG from the text.
struct SamLines {
    fast: samfast::SamFast,
    enc: Encoder,
    rb: RecordBuf,
    /// The last line went through `samfast`.
    fast_hit: bool,
}

impl SamLines {
    fn new(header: &Header) -> Self {
        let refs = header.parsed().reference_sequences();
        SamLines {
            fast: samfast::SamFast::new(refs.keys().map(|n| &n[..])),
            enc: Encoder::new(header),
            rb: RecordBuf::default(),
            fast_hit: false,
        }
    }

    /// `--input-fmt-option filter=` on the line just encoded into `raw`, seen as
    /// `AlignmentReader::for_each_sam` hands it over (the `samfast` record, else the noodles one).
    fn keep(&self, filter: &RecordFilter, raw: &[u8]) -> io::Result<bool> {
        if self.fast_hit {
            filter.keep_raw(raw)
        } else {
            filter.keep_buf(&self.rb)
        }
    }

    /// `line` (with its `\n`, if any) into `raw`; `Ok(None)` at the end of the records, else the
    /// real positions when they do not fit BAM's fields.
    fn encode(
        &mut self,
        header: &Header,
        line: &[u8],
        raw: &mut Vec<u8>,
    ) -> io::Result<Option<Option<(i64, i64)>>> {
        let text = line.strip_suffix(b"\n").unwrap_or(line);
        self.fast_hit = self.fast.encode(text, raw);
        if self.fast_hit {
            return Ok(Some(None));
        }
        self.encode_slow(header, line, raw)
    }

    /// The noodles path alone (the fuzz target compares the two).
    fn encode_slow(
        &mut self,
        header: &Header,
        line: &[u8],
        raw: &mut Vec<u8>,
    ) -> io::Result<Option<Option<(i64, i64)>>> {
        let text = line.strip_suffix(b"\n").unwrap_or(line);
        let mut r = noodles::sam::io::Reader::new(line);
        if r.read_record_buf(header.parsed(), &mut self.rb)? == 0 {
            return Ok(None);
        }
        samfast::normalize_sequence(&mut self.rb);
        let (rec, pos) = self.enc.encode(header, &self.rb, true)?;
        raw.clear();
        raw.extend_from_slice(rec);
        // noodles keeps only the 12 defined FLAG bits; htslib keeps all 16.
        if let Some(f) = samx_core::samline::text_flag(text) {
            let cur = u16::from_le_bytes([raw[14], raw[15]]);
            raw[14..16].copy_from_slice(&(cur | f).to_le_bytes());
        }
        Ok(Some(pos))
    }
}

/// htslib's SAM parser repairs (as `samx sort` applies them): unknown or zero positions make the
/// read unmapped, a mapped read without CIGAR is unmapped, a mate without position has no
/// reference.
fn normalize_sam_record(rec: &RecordBuf) -> Option<RecordBuf> {
    use noodles::sam::alignment::record::Flags;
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

/// Stream the whole input (`sam_read1` loop).
fn stream(reader: &mut AlignmentReader, header: &Header, run: &mut Run) -> Result<(), Exit> {
    let n_targets = header.parsed().reference_sequences().len() as i32;
    let mut fatal: Option<Fatal> = None;
    match reader.format() {
        Format::Bam => {
            let mut rec = Vec::new();
            let res = if reader.filter().is_some() {
                // `--input-fmt-option filter=`, applied as `sam_read1` does.
                loop {
                    match reader.next_raw_bam(n_targets, &mut rec).expect("BAM input") {
                        Ok(true) => run.record(&rec)?,
                        Ok(false) => break Ok(()),
                        Err(e) => break Err(e),
                    }
                }
            } else {
                let bgzf = reader.bam_stream().expect("BAM input");
                loop {
                    match samx_core::raw::next_record(bgzf, n_targets, &mut rec) {
                        Ok(true) => run.record(&rec)?,
                        Ok(false) => break Ok(()),
                        Err(e) => break Err(e),
                    }
                }
            };
            if let Err(e) = res {
                let m = e.to_string();
                if m.starts_with("[E::bgzf") {
                    samx_core::hts_log::error_lines(&m);
                }
                return Err(read_failure("Failure while decoding file"));
            }
        }
        Format::Cram => {
            let res = reader.for_each_raw_cram(header.parsed(), |raw| match run.record(raw) {
                Ok(()) => Ok(true),
                Err(f) => {
                    fatal = Some(f);
                    Ok(false)
                }
            });
            if let Some(f) = fatal {
                return Err(f.into());
            }
            if res.is_err() {
                return Err(read_failure("Failure while decoding file"));
            }
        }
        Format::Fastq | Format::Fasta => {
            let r = reader.fastx_reader().expect("FASTQ/FASTA input");
            let mut rec = Vec::new();
            loop {
                match r.read(&mut rec) {
                    Ok(true) => run.record(&rec)?,
                    Ok(false) => break,
                    Err(_) => return Err(read_failure("Failure while decoding file")),
                }
            }
        }
        Format::Sam | Format::SamGz => {
            let mut lines = SamLines::new(header);
            let mut lineno = reader.sam_lines();
            let filter = reader.filter().cloned();
            let body = reader.sam_body().expect("SAM input");
            let mut line = Vec::with_capacity(1024);
            let mut raw = Vec::with_capacity(1024);
            let failed = || read_failure("Failure while decoding file");
            loop {
                // Lines that lie whole in the reader's buffer are parsed in place; the rest
                // (and the last line without `\n`) are copied out first.
                let buf = body.fill_buf().map_err(|_| failed())?;
                if buf.is_empty() {
                    break;
                }
                lineno += 1;
                let res = match memchr::memchr(b'\n', buf) {
                    Some(i) => {
                        let res = lines.encode(header, &buf[..=i], &mut raw);
                        body.consume(i + 1);
                        res
                    }
                    None => {
                        line.clear();
                        body.read_until(b'\n', &mut line).map_err(|_| failed())?;
                        lines.encode(header, &line, &mut raw)
                    }
                };
                match res {
                    Ok(Some(pos)) => {
                        // `sam_read1`'s filter: a rejected line is skipped, a failed one fails.
                        if let Some(flt) = &filter
                            && !lines.keep(flt, &raw).map_err(|_| failed())?
                        {
                            continue;
                        }
                        run.record_at(&raw, pos)?
                    }
                    Ok(None) => break,
                    Err(e) => {
                        noodles::sam::samx_log::read1_failed(e, lineno);
                        return Err(failed());
                    }
                }
            }
        }
    }
    Ok(())
}

/// The multi-region iterator (`sam_itr_regarray`) over the region arguments.
fn query(
    idx: &mut IndexedReader,
    header: &Header,
    regs: &[Region],
    run: &mut Run,
) -> Result<(), Exit> {
    let mut fatal: Option<Fatal> = None;
    let res = idx.query_multi_raw(header, regs, |raw| match run.record(raw) {
        Ok(()) => Ok(true),
        Err(f) => {
            fatal = Some(f);
            Ok(false)
        }
    });
    if let Some(f) = fatal {
        return Err(f.into());
    }
    match res {
        Ok(true) => return Ok(()),
        Ok(false) => {}
        Err(_) => return Err(read_failure("Failure while running the iterator")),
    }
    // Indexed SAM.gz.
    let mut enc = Encoder::new(header);
    let res = idx.query_multi(header, regs, |rb| {
        let (raw, pos) = enc.encode(header, rb, true)?;
        match run.record_at(raw, pos) {
            Ok(()) => Ok(true),
            Err(f) => {
                fatal = Some(f);
                Ok(false)
            }
        }
    });
    if let Some(f) = fatal {
        return Err(f.into());
    }
    if res.is_err() {
        return Err(read_failure("Failure while running the iterator"));
    }
    Ok(())
}

/// `init_group_id`: the read groups whose ID or SM is `id`.
fn group_ids(header: &Header, id: &str) -> std::collections::HashSet<Vec<u8>> {
    let mut set = std::collections::HashSet::new();
    for line in header.text().split(|&c| c == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let Some(rest) = line.strip_prefix(b"@RG\t") else {
            continue;
        };
        let tag = |t: &[u8]| {
            rest.split(|&c| c == b'\t')
                .find(|f| f.len() >= 3 && &f[..2] == t && f[2] == b':')
                .map(|f| &f[3..])
        };
        let Some(key) = tag(b"ID") else { continue };
        if key == id.as_bytes() || tag(b"SM") == Some(id.as_bytes()) {
            set.insert(key.to_vec());
        }
    }
    set
}

/// `kfgetline`: lines without their `\n` / `\r\n`.
fn lines(data: &[u8]) -> impl Iterator<Item = &[u8]> {
    let mut rest = data;
    std::iter::from_fn(move || {
        if rest.is_empty() {
            return None;
        }
        let (line, next) = match rest.iter().position(|&c| c == b'\n') {
            Some(i) => (&rest[..i], &rest[i + 1..]),
            None => (rest, &rest[rest.len()..]),
        };
        rest = next;
        Some(line.strip_suffix(b"\r").unwrap_or(line))
    })
}

fn is_c_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// Header tid of `name` (`bam_name2id`), -1 when unknown.
fn name2tid(info: &Info, name: &[u8]) -> i32 {
    info.targets
        .iter()
        .position(|t| t.0 == name)
        .map_or(-1, |i| i as i32)
}

/// `init_regions`: the `-t` target file.
fn init_regions(s: &mut Stats, file: &str, info: &Info) -> Result<(), Fatal> {
    let data = match samx_core::io::read_file(file) {
        Ok(d) => d,
        Err(e) => acc::fatal!("{file}: {}\n", crate::cmd::flagstat::errno_text(&e)),
    };
    let names: std::collections::HashMap<&[u8], i32> = info
        .targets
        .iter()
        .enumerate()
        .map(|(i, t)| (t.0.as_slice(), i as i32))
        .collect();
    let mut regions: Option<Vec<Regions>> = None;
    let mut warned = false;
    let mut prev_tid = -1i32;
    let mut prev_pos = -1i64;
    let mut nchunks = 0usize;
    for line in lines(&data) {
        // A line with a NUL ends there for C.
        let line = &line[..line.iter().position(|&c| c == 0).unwrap_or(line.len())];
        if line.first() == Some(&b'#') {
            continue;
        }
        let i = line
            .iter()
            .position(|&c| is_c_space(c))
            .unwrap_or(line.len());
        if i >= line.len() {
            acc::fatal!(
                "Could not parse the file: {file} [{}]\n",
                String::from_utf8_lossy(line)
            );
        }
        let name = &line[..i];
        let tid = names.get(name).copied().unwrap_or(-1);
        if tid < 0 {
            if !warned {
                eprintln!(
                    "Warning: Some sequences not present in the BAM, e.g. \"{}\". This message is printed only once.",
                    String::from_utf8_lossy(name)
                );
            }
            warned = true;
            continue;
        }
        let regs = regions.get_or_insert_with(Vec::new);
        let t = tid as usize;
        if t >= regs.len() {
            regs.resize_with(t + REG_INC, Regions::default);
        }
        let rest = &line[i + 1..];
        let (beg, u1) = cfmt::strtol10(rest);
        let (end, u2) = if u1 > 0 {
            cfmt::strtol10(&rest[u1..])
        } else {
            (0, 0)
        };
        if u1 == 0 || u2 == 0 {
            acc::fatal!(
                "Could not parse the region [{}]\n",
                String::from_utf8_lossy(rest)
            );
        }
        if prev_tid == -1 || prev_tid != tid {
            prev_tid = tid;
            prev_pos = beg;
        }
        if prev_pos > beg {
            acc::fatal!(
                "The positions are not in chromosomal order ({}:{} comes after {})\n",
                String::from_utf8_lossy(name),
                beg,
                prev_pos
            );
        }
        let reg = &mut regs[t];
        reg.pos.push((beg, end));
        reg.npos += 1;
        nchunks = nchunks.max(reg.npos);
    }
    let Some(mut regs) = regions else {
        acc::fatal!("Unable to map the -t sequences to the BAM sequences.\n");
    };
    let mut target_count = s.target_count;
    for (r, reg) in regs.iter_mut().enumerate() {
        if reg.npos > 1 {
            reg.pos.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.cmp(&b.1)));
            let mut new_p = 0;
            for p in 1..reg.npos {
                if reg.pos[new_p].1 < reg.pos[p].0 {
                    new_p += 1;
                    reg.pos[new_p] = reg.pos[p];
                } else if reg.pos[new_p].1 < reg.pos[p].1 {
                    reg.pos[new_p].1 = reg.pos[p].1;
                }
            }
            reg.npos = new_p + 1;
            reg.pos.truncate(reg.npos);
        }
        for &(beg, end) in &reg.pos {
            target_count = add_target(target_count, beg, end, info.tid2len(r as i32));
        }
    }
    s.target_count = target_count;
    s.nregions = regs.len();
    s.regions = Some(regs);
    s.nchunks = nchunks;
    s.chunks = vec![(0, 0); nchunks];
    Ok(())
}

/// `target_count += …` for one region (`uint64_t` arithmetic).
fn add_target(count: u64, beg: i64, end: i64, hdr_len: i64) -> u64 {
    if end < HTS_POS_MAX {
        count.wrapping_add((end - beg + 1) as u64)
    } else if hdr_len != 0 {
        count.wrapping_add((hdr_len as u64).wrapping_sub(beg as u64).wrapping_add(1))
    } else {
        count
    }
}

/// `replicate_regions`: the region arguments as `hts_reglist_create` merges them (per reference,
/// sorted, overlapping or adjacent intervals joined).
fn replicate_regions(s: &mut Stats, regs: &[Region], info: &Info) {
    let mut by_tid: std::collections::BTreeMap<usize, Vec<(i64, i64)>> = Default::default();
    let mut n_reg = 0usize;
    let mut seen_neg = [false; 2];
    for r in regs {
        match r {
            Region::Ref { name, start, end } => {
                let tid = name2tid(info, name);
                if tid < 0 {
                    continue;
                }
                let v = by_tid.entry(tid as usize).or_default();
                if v.is_empty() {
                    n_reg += 1;
                }
                let beg0 = *start as i64 - 1;
                let end = end.map_or(HTS_POS_MAX, |e| e.min(i64::MAX as u64) as i64);
                v.push((beg0, end));
            }
            Region::All => {
                if !seen_neg[0] {
                    seen_neg[0] = true;
                    n_reg += 1;
                }
            }
            Region::Unmapped => {
                if !seen_neg[1] {
                    seen_neg[1] = true;
                    n_reg += 1;
                }
            }
        }
    }
    let max_tid = by_tid.keys().next_back().map_or(0, |t| t + 1);
    let mut out: Vec<Regions> = Vec::new();
    out.resize_with(n_reg.max(max_tid), Regions::default);
    let mut target_count = s.target_count;
    for (tid, mut v) in by_tid {
        v.sort();
        let mut merged: Vec<(i64, i64)> = Vec::with_capacity(v.len());
        for (b, e) in v {
            match merged.last_mut() {
                Some(m) if m.1 >= b => m.1 = m.1.max(e),
                _ => merged.push((b, e)),
            }
        }
        let reg = &mut out[tid];
        reg.npos = merged.len();
        reg.pos = merged.iter().map(|&(b, e)| (b + 1, e)).collect();
        for &(b, e) in &reg.pos {
            target_count = add_target(target_count, b, e, info.tid2len(tid as i32));
        }
    }
    s.target_count = target_count;
    s.nregions = out.len();
    s.regions = Some(out);
    s.chunks = vec![(0, 0); s.nchunks];
}

/// `collect_refstats`
fn collect_refstats(
    s: &mut Stats,
    info: &Info,
    mut fai: Option<&mut dyn RefFetch>,
) -> Result<(), Fatal> {
    let nref = info.targets.len();
    let mut rs = RefStats {
        refseq_total_count: nref as i32,
        ..RefStats::default()
    };
    let alltrgts = s.nregions == 0;
    if alltrgts {
        let regs: Vec<Regions> = (0..nref)
            .map(|_| Regions {
                npos: 1,
                cpos: 0,
                pos: vec![(1, HTS_POS_MAX)],
            })
            .collect();
        s.nregions = regs.len();
        s.regions = Some(regs);
    }
    let mut gcsum: f32 = 0.0;
    let mut warned = false;
    let regions = s.regions.as_ref().map_or(&[][..], |r| &r[..]);
    for (i, reg) in regions.iter().enumerate().take(s.nregions) {
        if reg.npos == 0 {
            continue;
        }
        let Some(name) = info.tid2name_opt(i as i32) else {
            continue;
        };
        let hdr_len = info.tid2len(i as i32);
        for &(beg, end0) in reg.pos.iter().take(reg.npos) {
            let mut start = beg;
            let end = if end0 == HTS_POS_MAX { hdr_len } else { end0 };
            if end < start {
                rs.refseq_name.push(None);
                rs.reflen.push(0);
                rs.refgc.push(0.0);
                rs.ref_n.push(0);
                continue;
            }
            rs.refseq_count += 1;
            let reflen = if !alltrgts {
                let mut n = name.to_vec();
                if !(beg == 1 && end0 == HTS_POS_MAX) {
                    n.extend_from_slice(format!(":{start}-{end}").as_bytes());
                }
                rs.refseq_name.push((!n.is_empty()).then_some(n));
                (end - start + 1).min(hdr_len)
            } else {
                rs.refseq_name.push(Some(name.to_vec()));
                hdr_len
            };
            rs.reflen.push(reflen);
            rs.combinedlen = rs.combinedlen.wrapping_add(reflen);
            if rs.minlen == 0 {
                rs.minlen = reflen;
            }
            if rs.minlen > reflen {
                rs.minlen = reflen;
            }
            if rs.maxlen < reflen {
                rs.maxlen = reflen;
            }
            let Some(fai) = fai.as_deref_mut() else {
                gcsum = -1.0;
                rs.refgc.push(-1.0);
                rs.ref_n.push(-1);
                continue;
            };
            start -= 1;
            let (mut gc, mut at, mut cnt_n) = (0i64, 0i64, 0i64);
            let mut rem = end - start;
            while rem > 0 {
                let tmpend = if rem > i64::from(info.ref_chunksz) {
                    i64::from(info.ref_chunksz)
                } else {
                    rem
                };
                let tmp = match fai.fetch(name, start, start + tmpend - 1) {
                    Ok(buf) => {
                        let mut bc = [0i64; 256];
                        for &c in &buf {
                            bc[c as usize] += 1;
                        }
                        gc += bc[b'G' as usize]
                            + bc[b'g' as usize]
                            + bc[b'C' as usize]
                            + bc[b'c' as usize];
                        at += bc[b'A' as usize]
                            + bc[b'a' as usize]
                            + bc[b'T' as usize]
                            + bc[b't' as usize];
                        cnt_n += bc[b'N' as usize] + bc[b'n' as usize];
                        buf.len() as i64
                    }
                    Err(-2) => {
                        if !warned {
                            eprintln!(
                                "Warning: Some sequences not present in the reference, e.g. \"{}\".                             This message is printed only once.",
                                String::from_utf8_lossy(name)
                            );
                            warned = true;
                        }
                        break;
                    }
                    Err(_) => acc::fatal!(
                        "Failed to fetch the sequence \"{}\"\n",
                        String::from_utf8_lossy(name)
                    ),
                };
                if tmp < tmpend {
                    break;
                }
                start += tmp;
                rem -= tmp;
            }
            let t = gc + at;
            let g = if t != 0 { gc as f32 / t as f32 } else { 0.0 };
            rs.refgc.push(g);
            gcsum += g;
            rs.ref_n.push(cnt_n);
        }
    }
    if rs.refseq_count != 0 {
        rs.avglen = rs.combinedlen as f32 / rs.refseq_count as f32;
        rs.avggc = if gcsum < 0.0 {
            -1.0
        } else {
            gcsum / rs.refseq_count as f32
        };
    } else {
        rs.avglen = -1.0;
        rs.avggc = -1.0;
    }
    s.rstat = Some(rs);
    Ok(())
}
