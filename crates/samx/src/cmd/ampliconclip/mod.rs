//! `samx ampliconclip`: a port of samtools 1.25 `bam_ampliconclip.c`.
//!
//! Primer locations come from a BED file ([`bed`], shared with `ampliconstats`). Each mapped,
//! non-QC-failed read on a reference with primers is matched against the primers at its 5' end
//! (or both ends) and soft- or hard-clipped there ([`clip`]); records are read raw and written
//! with the shared record writers.

pub mod bed;
pub mod clip;
pub mod fuzzing;

use std::io::{BufWriter, Write};

use anyhow::Result;
use samx_core::header::Header;
use samx_core::sort::record::{RawRecord, ReadError};
use samx_core::sort::{Input, OpenError, OutKind, errno_text};

use super::calmd::out::RecOut;
use super::htsopts::{self, Ev, Global};
use super::rawbam as rb;

const USAGE: &str = "\
Usage: samtools ampliconclip -b BED file <input.bam> -o <output.bam>

Option: 
 -b  FILE             BED file of regions (eg amplicon primers) to be removed.
 -o  FILE             output file name (default: stdout).
 -f  FILE             write stats to file name (default: stderr)
 -u                   Output uncompressed data
 --soft-clip          soft clip amplicon primers from reads (default)
 --hard-clip          hard clip amplicon primers from reads.
 --both-ends          clip on both 5' and 3' ends.
 --strand             use strand data from BED file to match read direction.
 --clipped            only output clipped reads.
 --fail               mark unclipped, mapped reads as QCFAIL.
 --filter-len INT     do not output reads INT size or shorter.
 --fail-len   INT     mark as QCFAIL reads INT size or shorter.
 --unmap-len  INT     unmap reads INT size or shorter, default 0.
 --no-excluded        do not write excluded reads (unmapped or QCFAIL).
 --rejects-file FILE  file to write filtered reads.
 --primer-counts FILE file to write read counts per bed entry (bedgraph format).
 --original           for clipped entries add an OA tag with original data.
 --keep-tag           for clipped entries keep the old NM and MD tags.
 --tolerance          match region within this number of bases, default 5.
 --no-PG              do not add an @PG line.
";

const ABOUT: &str = "
About: Soft clips read alignments where they match BED file defined regions.
Default clipping is only on the 5' end.

";

const NO_PG: u32 = 1002;
const SOFT_CLIP: u32 = 1003;
const HARD_CLIP: u32 = 1004;
const STRAND: u32 = 1005;
const CLIPPED: u32 = 1006;
const FAIL: u32 = 1007;
const BOTH_ENDS: u32 = 1008;
const FILTER_LEN: u32 = 1009;
const FAIL_LEN: u32 = 1010;
const NO_EXCLUDED: u32 = 1011;
const REJECTS_FILE: u32 = 1012;
const PRIMER_COUNTS: u32 = 1013;
const ORIGINAL: u32 = 1014;
const KEEP_TAG: u32 = 1015;
const TOLERANCE: u32 = 1016;
const UNMAP_LEN: u32 = 1017;

/// `cl_param_t`
#[derive(Clone, Debug)]
pub struct Param {
    pub use_strand: bool,
    pub write_clipped: bool,
    pub mark_fail: bool,
    pub both: bool,
    pub fail_len: i32,
    pub filter_len: i32,
    pub unmapped: bool,
    pub oa_tag: bool,
    pub del_tag: bool,
    pub tol: i32,
    pub unmap_len: i32,
    pub hard: bool,
}

impl Default for Param {
    fn default() -> Self {
        Param {
            use_strand: false,
            write_clipped: false,
            mark_fail: false,
            both: false,
            fail_len: -1,
            filter_len: -1,
            unmapped: false,
            oa_tag: false,
            del_tag: true,
            tol: 5,
            unmap_len: 0,
            hard: false,
        }
    }
}

/// The counters `bam_clip` reports.
#[derive(Default, Debug)]
pub struct Counts {
    pub l_count: i64,
    pub f_count: i64,
    pub r_count: i64,
    pub b_count: i64,
    pub n_count: i64,
    pub l_exclude: i64,
    pub filtered: i64,
    pub failed: i64,
    pub written: i64,
}

/// What happened to one record: written to the output, to the rejects, or a failure.
pub enum Dest {
    Out,
    Reject,
}

/// Why processing stopped.
pub enum Stop {
    /// A hard clip past the end of SEQ (samtools crashes; see KNOWN_DIFFERENCES #2).
    Overrun(Vec<u8>),
    /// `bam_aux_update_str` refused the `OA` tag (an `OA` of another type, or bad aux data).
    Oa,
}

/// Per-record state of `bam_clip`: the reference lookup cache and scratch buffers.
pub struct Clipper {
    pub param: Param,
    pub counts: Counts,
    last_tid: i32,
    site: Option<usize>,
    tmp: Vec<u8>,
    oa: Vec<u8>,
    ops: Vec<u32>,
    cig: Vec<u32>,
}

impl Clipper {
    pub fn new(param: Param) -> Self {
        Clipper {
            param,
            counts: Counts::default(),
            last_tid: -1,
            site: None,
            tmp: Vec::new(),
            oa: Vec::new(),
            ops: Vec::new(),
            cig: Vec::new(),
        }
    }

    fn clip_end(
        &mut self,
        b: &mut Vec<u8>,
        sites: &mut bed::List,
        is_rev: bool,
    ) -> Result<bool, Stop> {
        let pos = if is_rev {
            clip::end_pos(b)
        } else {
            i64::from(b.pos())
        };
        let longest = sites.longest;
        let p_size = clip::matching_clip_site(
            sites,
            pos,
            is_rev,
            self.param.use_strand,
            longest,
            self.param.tol,
        );
        if p_size == 0 {
            return Ok(false);
        }
        let r = if is_rev {
            clip::trim_right(
                b,
                &mut self.tmp,
                p_size as u32,
                self.param.hard,
                &mut self.ops,
                &mut self.cig,
            )
        } else {
            clip::trim_left(
                b,
                &mut self.tmp,
                p_size as u32,
                self.param.hard,
                &mut self.ops,
                &mut self.cig,
            )
        };
        if r.is_err() {
            return Err(Stop::Overrun(b.qname().to_vec()));
        }
        std::mem::swap(b, &mut self.tmp);
        Ok(true)
    }

    fn after_clip(&mut self, b: &mut Vec<u8>) -> Result<(), Stop> {
        if self.param.oa_tag {
            let mut v = std::mem::take(&mut self.oa);
            v.push(0);
            let r = rb::update_str(b, b"OA", &v);
            v.pop();
            self.oa = v;
            if r.is_err() {
                return Err(Stop::Oa);
            }
        }
        if self.param.del_tag {
            if let Some(s) = rb::find(b, b"NM") {
                let _ = rb::del(b, s);
            }
            if let Some(s) = rb::find(b, b"MD") {
                let _ = rb::del(b, s);
            }
        }
        Ok(())
    }

    /// One iteration of `bam_clip`'s loop. `ref_name` looks up a reference id's name.
    pub fn record<'n>(
        &mut self,
        b: &mut Vec<u8>,
        bed: &mut bed::Bed,
        ref_name: impl Fn(i32) -> Option<&'n [u8]>,
    ) -> Result<Dest, Stop> {
        let c = &mut self.counts;
        c.l_count += 1;
        let tid = b.tid();
        if tid != self.last_tid {
            self.site = None;
            self.last_tid = tid;
            if let Some(name) = ref_name(tid) {
                self.site = bed.find(name);
            }
        }
        let mut filter = false;
        let exclude = rb::BAM_FUNMAP | rb::BAM_FQCFAIL;
        let Some(si) = self.site.filter(|_| b.flag() & exclude == 0) else {
            self.counts.l_exclude += 1;
            if self.param.unmapped {
                filter = true;
            }
            return Ok(self.finish(filter));
        };
        if self.param.oa_tag {
            let mut oa = std::mem::take(&mut self.oa);
            clip::original_data(b, &mut oa);
            self.oa = oa;
        }
        let sites = &mut bed.refs[si].1;
        let mut been_clipped = false;
        if !self.param.both {
            let is_rev = b.flag() & rb::BAM_FREVERSE != 0;
            if self.clip_end(b, sites, is_rev)? {
                if is_rev {
                    self.counts.r_count += 1;
                } else {
                    self.counts.f_count += 1;
                }
                self.after_clip(b)?;
                been_clipped = true;
            } else {
                if self.param.mark_fail {
                    rb::or_flag(b, rb::BAM_FQCFAIL);
                }
                self.counts.n_count += 1;
            }
        } else {
            let left = self.clip_end(b, sites, false)?;
            if left {
                self.counts.f_count += 1;
                been_clipped = true;
            }
            let right = self.clip_end(b, sites, true)?;
            if right {
                self.counts.r_count += 1;
                been_clipped = true;
            }
            if left || right {
                self.after_clip(b)?;
            }
            if left && right {
                self.counts.b_count += 1;
            } else if !left && !right {
                if self.param.mark_fail {
                    rb::or_flag(b, rb::BAM_FQCFAIL);
                }
                self.counts.n_count += 1;
            }
        }
        let p = &self.param;
        if p.fail_len >= 0 || p.filter_len >= 0 || p.unmap_len >= 0 {
            let aql = clip::active_query_len(b);
            if p.fail_len >= 0 && aql <= i64::from(p.fail_len) {
                rb::or_flag(b, rb::BAM_FQCFAIL);
            }
            if p.filter_len >= 0 && aql <= i64::from(p.filter_len) {
                filter = true;
            }
            if p.unmap_len >= 0 && aql <= i64::from(p.unmap_len) {
                clip::unmap(b, &mut self.tmp, &mut self.ops);
                std::mem::swap(b, &mut self.tmp);
            }
        }
        if b.flag() & rb::BAM_FQCFAIL != 0 {
            self.counts.failed += 1;
        }
        if self.param.write_clipped && !been_clipped {
            filter = true;
        }
        rb::cg_last(b);
        Ok(self.finish(filter))
    }

    fn finish(&mut self, filter: bool) -> Dest {
        if filter {
            self.counts.filtered += 1;
            Dest::Reject
        } else {
            self.counts.written += 1;
            Dest::Out
        }
    }
}

fn usage() -> Result<u8> {
    let _ = std::io::stdout().flush();
    eprint!("{USAGE}{}{ABOUT}", htsopts::global_help("-.O..@-."));
    Ok(1)
}

/// `sam_open_mode(mode + 1, name, NULL)` on the mode letters and level digit: a recognised
/// extension replaces both (its `strcpy` ends the string before the digit).
fn apply_extension(letters: &mut &'static str, digit: &mut Option<i32>, name: &str) {
    if let Some(l) = htsopts::mode_from_extension(name) {
        *letters = l;
        *digit = None;
    }
}

/// `decode_md` from the input format options (htslib's CRAM decoder option; default on).
pub(crate) fn decode_md(ga: &Global) -> bool {
    htsopts::decode_md(&ga.in_opts)
}

fn open_out(name: &str) -> std::io::Result<samx_core::io::Output> {
    let path = name.split_once("##idx##").map_or(name, |(f, _)| f);
    Ok(if path == "-" {
        Box::new(BufWriter::with_capacity(1 << 16, std::io::stdout()))
    } else {
        Box::new(BufWriter::with_capacity(
            1 << 16,
            samx_core::io::create_file(path)?,
        ))
    })
}

/// The writer for one output; CRAM gets the `--output-fmt-option`s (`None`: they were refused,
/// after the message).
fn rec_out(
    ga: &Global,
    out: samx_core::io::Output,
    kind: OutKind,
    level: i32,
    digit: Option<i32>,
    threads: usize,
    name: &str,
) -> Option<RecOut> {
    if kind != OutKind::Cram {
        return Some(RecOut::new(out, kind, level, threads));
    }
    let opts = ga.cram_options(digit)?;
    let w = samx_core::sort::RecordWriter::open(out, kind, level, threads, Some(&opts), name);
    Some(RecOut::Rec(Box::new(w)))
}

/// `stringify_argv(argc + 1, argv - 1)`: the command line from `samtools` on.
/// `getopt_long` has permuted `argv` by then: options first, the other words after.
fn arg_list(permuted: &[String]) -> String {
    let mut cl = String::from("samx");
    if let Some(sub) = std::env::args_os().nth(1) {
        cl.push(' ');
        cl.push_str(&sub.to_string_lossy());
    }
    for a in permuted {
        cl.push(' ');
        cl.push_str(&a.replace('\t', " "));
    }
    cl
}

pub fn run(args: &[String]) -> Result<u8> {
    let long: Vec<(&str, bool, u32)> = htsopts::GLOBAL_LONG
        .iter()
        .copied()
        .chain([
            ("no-PG", false, NO_PG),
            ("soft-clip", false, SOFT_CLIP),
            ("hard-clip", false, HARD_CLIP),
            ("strand", false, STRAND),
            ("clipped", false, CLIPPED),
            ("fail", false, FAIL),
            ("both-ends", false, BOTH_ENDS),
            ("filter-len", true, FILTER_LEN),
            ("fail-len", true, FAIL_LEN),
            ("no-excluded", false, NO_EXCLUDED),
            ("rejects-file", true, REJECTS_FILE),
            ("primer-counts", true, PRIMER_COUNTS),
            ("original", false, ORIGINAL),
            ("keep-tag", false, KEEP_TAG),
            ("tolerance", true, TOLERANCE),
            ("unmap-len", true, UNMAP_LEN),
        ])
        .collect();
    let parsed = htsopts::getopt(args, "b:@:o:O:f:u", &long);
    let mut param = Param::default();
    let mut bedfile: Option<String> = None;
    let mut fnout = String::from("-");
    let mut stats_file: Option<String> = None;
    let mut primer_counts_file: Option<String> = None;
    let mut rejects_file: Option<String> = None;
    let mut uncompressed = false;
    let mut no_pg = false;
    let mut ga = Global::default();
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("ampliconclip: {m}");
                return usage();
            }
        };
        match c {
            NO_PG => no_pg = true,
            SOFT_CLIP => param.hard = false,
            HARD_CLIP => param.hard = true,
            STRAND => param.use_strand = true,
            CLIPPED => param.write_clipped = true,
            FAIL => param.mark_fail = true,
            BOTH_ENDS => param.both = true,
            FILTER_LEN => param.filter_len = htsopts::atoi(&optarg),
            FAIL_LEN => param.fail_len = htsopts::atoi(&optarg),
            NO_EXCLUDED => param.unmapped = true,
            REJECTS_FILE => rejects_file = Some(optarg),
            PRIMER_COUNTS => primer_counts_file = Some(optarg),
            ORIGINAL => param.oa_tag = true,
            KEEP_TAG => param.del_tag = false,
            TOLERANCE => param.tol = htsopts::atoi(&optarg),
            UNMAP_LEN => param.unmap_len = htsopts::atoi(&optarg),
            _ => match char::from_u32(c).unwrap_or('\0') {
                'b' => bedfile = Some(optarg),
                'o' => fnout = optarg,
                'f' => stats_file = Some(optarg),
                'u' => uncompressed = true,
                '?' => return usage(),
                _ => {
                    if !ga.apply(c, &optarg) {
                        return usage();
                    }
                }
            },
        }
    }
    let Some(bedfile) = bedfile else {
        return usage();
    };
    let Some(in_name) = parsed.positional.first().cloned() else {
        return usage();
    };
    if param.tol < 0 {
        eprintln!(
            "[ampliconclip] warning: invalid tolerance of {}, resetting tolerance to default of 5.",
            param.tol
        );
        param.tol = 5;
    }

    let (read_threads, _) = ga.io_threads(OutKind::Bam);
    let opened = if htsopts::garbage_text_input(&in_name) {
        Err(OpenError::Header)
    } else {
        Input::open(&in_name, ga.input_reference(), read_threads)
    };
    let (mut input, header) = match opened {
        Ok((mut i, h)) => {
            i.set_decode_md(decode_md(&ga));
            i.set_ignore_md5(ga.ignore_md5());
            if let Some(p) = ga.name_prefix() {
                i.set_raw_name_prefix(p.as_bytes());
            }
            i.set_filter(ga.input_filter(&h));
            (Some(i), Some(h))
        }
        Err(OpenError::Open(e)) => {
            eprintln!(
                "samtools ampliconclip: cannot open input file: {}",
                errno_text(&e)
            );
            return Ok(1);
        }
        // sam_hdr_read fails later, inside bam_clip (after the outputs are opened).
        Err(OpenError::Header) => (None, None),
    };

    // wmode = "wb" (+ "0" for -u), then each file name's extension.
    let mut letters: &'static str = "b";
    let mut digit = uncompressed.then_some(0);
    apply_extension(&mut letters, &mut digit, &fnout);
    let (kind, level) = match ga.out_kind(letters, digit) {
        Ok(k) => k,
        Err(m) => {
            eprintln!("samtools ampliconclip: {m}");
            return Ok(1);
        }
    };
    let out = match open_out(&fnout) {
        Ok(o) => o,
        Err(e) => {
            samx_core::hts_log::create_failed(&fnout, &e);
            eprintln!(
                "samtools ampliconclip: cannot open output file: {}",
                errno_text(&e)
            );
            return Ok(1);
        }
    };
    let write_threads = ga.io_threads(kind).1;
    let Some(mut w) = rec_out(&ga, out, kind, level, digit, write_threads, &fnout) else {
        return Ok(1);
    };
    if !ga.threads_given {
        w.set_pool(false);
    }
    let mut rej: Option<RecOut> = None;
    if let Some(name) = &rejects_file {
        apply_extension(&mut letters, &mut digit, name);
        let (rkind, rlevel) = match ga.out_kind(letters, digit) {
            Ok(k) => k,
            Err(m) => {
                eprintln!("samtools ampliconclip: {m}");
                let _ = w.finish();
                return Ok(1);
            }
        };
        let o = match open_out(name) {
            Ok(o) => o,
            Err(e) => {
                samx_core::hts_log::create_failed(name, &e);
                eprintln!(
                    "samtools ampliconclip: cannot open rejects file: {}",
                    errno_text(&e)
                );
                let _ = w.finish();
                return Ok(1);
            }
        };
        let Some(mut r) = rec_out(&ga, o, rkind, rlevel, digit, ga.io_threads(rkind).1, name)
        else {
            let _ = w.finish();
            return Ok(1);
        };
        if !ga.threads_given {
            r.set_pool(false);
        }
        rej = Some(r);
    }

    let cl = arg_list(&parsed.permuted);
    let mut code = bam_clip(
        input.as_mut(),
        header,
        &mut w,
        rej.as_mut(),
        &bedfile,
        param,
        &BamClipFiles {
            no_pg,
            arg_list: &cl,
            stats_file: stats_file.as_deref(),
            primer_counts_file: primer_counts_file.as_deref(),
            rejects_file: rejects_file.as_deref(),
        },
    );
    if w.finish().is_err() {
        eprintln!("[ampliconclip] error: error while closing output file (null).");
        code = 1;
    }
    if let Some(r) = rej
        && r.finish().is_err()
    {
        eprintln!(
            "[ampliconclip] error: error while closing reject file {}.",
            rejects_file.as_deref().unwrap_or("")
        );
        code = 1;
    }
    Ok(code)
}

struct BamClipFiles<'a> {
    no_pg: bool,
    arg_list: &'a str,
    stats_file: Option<&'a str>,
    primer_counts_file: Option<&'a str>,
    rejects_file: Option<&'a str>,
}

/// Write `text` to `file` (created), else to standard error. `false` when `file` cannot be
/// created: samtools warns and then segfaults writing to the NULL `FILE *`, so samx stops with an
/// error instead (KNOWN_DIFFERENCES #2).
fn write_report(file: Option<&str>, text: &[u8], what: &str) -> bool {
    if let Some(name) = file {
        return match samx_core::io::create_file(name) {
            Ok(mut f) => {
                let _ = f.write_all(text);
                true
            }
            Err(e) => {
                let _ = std::io::stdout().flush();
                eprintln!("[ampliconclip] warning: cannot write {what} to {name}.");
                eprintln!(
                    "samx ampliconclip: cannot write {what} to {name}: {}, which samtools \
                     crashes on",
                    errno_text(&e)
                );
                false
            }
        };
    }
    let _ = std::io::stdout().flush();
    let _ = std::io::stderr().write_all(text);
    true
}

/// `bam_clip`; the exit code.
fn bam_clip(
    input: Option<&mut Input>,
    header: Option<Header>,
    w: &mut RecOut,
    mut rej: Option<&mut RecOut>,
    bedfile: &str,
    param: Param,
    f: &BamClipFiles<'_>,
) -> u8 {
    let mut bed = match bed::load(bedfile, param.use_strand, true) {
        Ok(b) => b,
        Err(e) => {
            let m = e.message(bedfile);
            if !m.is_empty() {
                eprintln!("{m}");
            }
            eprintln!("[ampliconclip] error: unable to load bed file.");
            return 1;
        }
    };
    let (Some(input), Some(mut header)) = (input, header) else {
        eprintln!("[ampliconclip] error: could not read header");
        return 1;
    };
    // sam_hdr_find_tag_hd parses the header, and htslib writes a parsed header from its records
    // (the first @HD line on top), built from the reference list first: an `@SQ` length the input
    // reference sanitised is written as the list has it.
    if header.sync_ln().is_err() {
        eprintln!("[ampliconclip] error: could not read header");
        return 1;
    }
    if htsopts::hd_so(&header).as_deref() == Some(b"coordinate") {
        let so = [(*b"SO", b"unknown".to_vec())];
        if samx_core::sort::update_hd(&mut header, &so, &[]).is_err() {
            eprintln!("[ampliconclip] error: unable to change sort order to 'SO:unknown'");
            return 1;
        }
    }
    if !f.no_pg && header.add_pg(f.arg_list).is_err() {
        eprintln!("[ampliconclip] warning: unable to add @PG line to header.");
    }
    if htsopts::hd_to_top(&mut header).is_err() {
        return 1;
    }
    if w.write_header(&header).is_err() {
        eprintln!("[ampliconclip] error: could not write header.");
        return 1;
    }
    if let Some(r) = rej.as_deref_mut()
        && r.write_header(&header).is_err()
    {
        eprintln!("[ampliconclip] error: could not write header to rejects file.");
        return 1;
    }

    let names = samx_core::raw::ref_names(&header);
    let mut clipper = Clipper::new(param);
    enum Fail {
        Stop(Stop),
        Write(bool),
    }
    let res = input.for_each(&header, |b| -> Result<(), Fail> {
        let dest = clipper
            .record(b, &mut bed, |tid| {
                if tid < 0 {
                    None
                } else {
                    names.get(tid as usize).copied()
                }
            })
            .map_err(Fail::Stop)?;
        match dest {
            Dest::Out => w
                .write_record(&header, &names, b)
                .map_err(|_| Fail::Write(false)),
            Dest::Reject => match rej.as_deref_mut() {
                Some(r) => r
                    .write_record(&header, &names, b)
                    .map_err(|_| Fail::Write(true)),
                None => Ok(()),
            },
        }
    });
    match res {
        Ok(()) => {}
        Err(Ok(Fail::Stop(Stop::Overrun(name)))) => {
            eprintln!(
                "samx ampliconclip: read \"{}\" has fewer bases than its CIGAR clips, which \
                 samtools crashes on",
                String::from_utf8_lossy(&name)
            );
            return 1;
        }
        Err(Ok(Fail::Stop(Stop::Oa))) => return 1,
        Err(Ok(Fail::Write(false))) => {
            eprintln!(
                "[ampliconclip] error: could not write line {}.",
                clipper.counts.l_count
            );
            return 1;
        }
        Err(Ok(Fail::Write(true))) => {
            eprintln!(
                "[ampliconclip] error: could not write to reject file {}",
                f.rejects_file.unwrap_or("")
            );
            return 1;
        }
        Err(Err(ReadError(m))) => {
            let _ = std::io::stdout().flush();
            if !m.is_empty() {
                eprintln!("{m}");
            }
            eprintln!("[ampliconclip] error: failed to read input.");
            return 1;
        }
    }

    let c = &clipper.counts;
    let stats = format!(
        "COMMAND: {}\nTOTAL READS: {}\nTOTAL CLIPPED: {}\nFORWARD CLIPPED: {}\n\
         REVERSE CLIPPED: {}\nBOTH CLIPPED: {}\nNOT CLIPPED: {}\nEXCLUDED: {}\nFILTERED: {}\n\
         FAILED: {}\nWRITTEN: {}\n",
        f.arg_list,
        c.l_count,
        c.f_count + c.r_count,
        c.f_count,
        c.r_count,
        c.b_count,
        c.n_count,
        c.l_exclude,
        c.filtered,
        c.failed,
        c.written
    );
    if !write_report(f.stats_file, stats.as_bytes(), "stats") {
        return 1;
    }
    if f.primer_counts_file.is_some() {
        let text = primer_counts(&bed, clipper.param.use_strand);
        if !write_report(f.primer_counts_file, &text, "count summary") {
            return 1;
        }
    }
    0
}

/// The `--primer-counts` table.
pub fn primer_counts(bed: &bed::Bed, use_strand: bool) -> Vec<u8> {
    let mut o = b"#CHR\tLEFT\tRIGHT\tNAME\tSCORE\tSTRAND\tNUM_CLIPPED\n".to_vec();
    let null: &[u8] = b"(null)";
    for (name, list) in &bed.refs {
        for e in &list.bp {
            o.extend_from_slice(name);
            o.extend_from_slice(format!("\t{}\t{}\t", e.left, e.right).as_bytes());
            o.extend_from_slice(e.name.as_deref().unwrap_or(null));
            o.push(b'\t');
            o.extend_from_slice(e.score.as_deref().unwrap_or(null));
            o.push(b'\t');
            o.push(if use_strand {
                if e.rev { b'-' } else { b'+' }
            } else {
                b'.'
            });
            o.extend_from_slice(format!("\t{}\n", e.num_reads).as_bytes());
        }
    }
    o
}
