//! `samx mpileup`: the text pileup of samtools 1.25 `bam_plcmd.c`, on the shared pileup engine
//! (`samx_core::pileup`, a port of htslib's `bam_plp_*` / `bam_mplp_*`).
//!
//! Quirks kept on purpose (each matches samtools 1.25):
//! - Reference names for every input come from the first input's header (by `tid`).
//! - `--output-extra` given twice keeps the tags of the last one but the fields of both.
//! - `-r .` / `-r *` read the input but print nothing; with BAM input a region on a reference
//!   the index has no data for prints nothing either.
//! - Base modifications are parsed when a read is first printed; a bad `MM`/`ML` there fails the
//!   run.

pub mod fuzzing;
pub(crate) mod util;

use std::collections::{HashSet, VecDeque};
use std::io::{self, BufWriter, Write};
use std::rc::Rc;

use anyhow::Result;

use super::htsopts::{self, Ev, Global, atoi, code};
use super::view::bed::Bed;
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::pileup::bam::{BAM_FPAIRED, BAM_FPROPER_PAIR, BAM_FUNMAP, Bam, SEQ_NT16_TABLE};
use samx_core::pileup::baq::{self, Baq};
use samx_core::pileup::input::{Input, InputOpts, Itr, OpenError};
use samx_core::pileup::mods::{BaseMod, ModState, format_mods};
use samx_core::pileup::{Entry, Mplp, Plp, insertion_with};
use samx_core::region;
use util::{bam_str2flag, kputd, kputw};

const NO_ORPHAN: u32 = 1 << 3;
const REALN: u32 = 1 << 4;
const REDO_BAQ: u32 = 1 << 6;
const ILLUMINA13: u32 = 1 << 7;
const IGNORE_RG: u32 = 1 << 8;
const SMART_OVERLAPS: u32 = 1 << 10;
const PRINT_MAPQ_CHAR: u32 = 1 << 11;
const PRINT_QPOS: u32 = 1 << 12;
const PRINT_QNAME: u32 = 1 << 13;
const PRINT_FLAG: u32 = 1 << 14;
const PRINT_RNAME: u32 = 1 << 15;
const PRINT_POS: u32 = 1 << 16;
const PRINT_MAPQ: u32 = 1 << 17;
const PRINT_RNEXT: u32 = 1 << 19;
const PRINT_PNEXT: u32 = 1 << 20;
const PRINT_RLEN: u32 = 1 << 24;
const PRINT_ENDPOS: u32 = 1 << 25;
const PRINT_MODS: u32 = 1 << 26;
const PRINT_QPOS5: u32 = 1 << 27;
const PRINT_LAST: u32 = 1 << 28;
const STATIC_FIELDS: u32 = PRINT_QNAME
    | PRINT_FLAG
    | PRINT_RNAME
    | PRINT_POS
    | PRINT_MAPQ
    | PRINT_RNEXT
    | PRINT_PNEXT
    | PRINT_RLEN
    | PRINT_ENDPOS;

const MAX_DEPTH: i32 = 8000;

/// Bases by 4-bit code, reverse and forward strand (code 0 is a reference match).
const LC: &[u8; 16] = b",acmgrsvtwyhkdbn";
const UC: &[u8; 16] = b".ACMGRSVTWYHKDBN";

const SHORT: &str = "Af:r:l:q:Q:RC:Bd:b:o:EG:6OsxXaM";

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 0, '-')` and mpileup's own long options.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, code::REFERENCE),
    ("threads", true, '?' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("rf", true, 1),
    ("ff", true, 2),
    ("incl-flags", true, 1),
    ("excl-flags", true, 2),
    ("output", true, 3),
    ("output-QNAME", false, 5),
    ("output-qname", false, 5),
    ("illumina1.3+", false, '6' as u32),
    ("count-orphans", false, 'A' as u32),
    ("bam-list", true, 'b' as u32),
    ("no-BAQ", false, 'B' as u32),
    ("no-baq", false, 'B' as u32),
    ("adjust-MQ", true, 'C' as u32),
    ("adjust-mq", true, 'C' as u32),
    ("max-depth", true, 'd' as u32),
    ("redo-BAQ", false, 'E' as u32),
    ("redo-baq", false, 'E' as u32),
    ("fasta-ref", true, 'f' as u32),
    ("exclude-RG", true, 'G' as u32),
    ("exclude-rg", true, 'G' as u32),
    ("positions", true, 'l' as u32),
    ("region", true, 'r' as u32),
    ("ignore-RG", false, 'R' as u32),
    ("ignore-rg", false, 'R' as u32),
    ("min-MQ", true, 'q' as u32),
    ("min-mq", true, 'q' as u32),
    ("min-BQ", true, 'Q' as u32),
    ("min-bq", true, 'Q' as u32),
    ("ignore-overlaps-removal", false, 'x' as u32),
    ("disable-overlap-removal", false, 'x' as u32),
    ("output-mods", false, 'M' as u32),
    ("output-BP", false, 'O' as u32),
    ("output-bp", false, 'O' as u32),
    ("output-BP-5", false, 14),
    ("output-bp-5", false, 14),
    ("output-MQ", false, 's' as u32),
    ("output-mq", false, 's' as u32),
    ("customized-index", false, 'X' as u32),
    ("reverse-del", false, 6),
    ("output-extra", true, 7),
    ("output-sep", true, 8),
    ("output-empty", true, 9),
    ("no-output-ins", false, 10),
    ("no-output-ins-mods", false, 11),
    ("no-output-del", false, 12),
    ("no-output-ends", false, 13),
];

const USAGE: &str = "
Usage: samtools mpileup [options] in1.bam [in2.bam [...]]

Input options:
  -6, --illumina1.3+      quality is in the Illumina-1.3+ encoding
  -A, --count-orphans     do not discard anomalous read pairs
  -b, --bam-list FILE     list of input BAM filenames, one per line
  -B, --no-BAQ            disable BAQ (per-Base Alignment Quality)
  -C, --adjust-MQ INT     adjust mapping quality; recommended:50, disable:0 [0]
  -d, --max-depth INT     max per-file depth; avoids excessive memory usage [8000]
  -E, --redo-BAQ          recalculate BAQ on the fly, ignore existing BQs
  -f, --fasta-ref FILE    faidx indexed reference sequence file
  -G, --exclude-RG FILE   exclude read groups listed in FILE
  -l, --positions FILE    skip unlisted positions (chr pos) or regions (BED)
  -q, --min-MQ INT        skip alignments with mapQ smaller than INT [0]
  -Q, --min-BQ INT        skip bases with baseQ/BAQ smaller than INT [13]
  -r, --region REG        region in which pileup is generated
  -R, --ignore-RG         ignore RG tags (one BAM = one sample)
  --rf, --incl-flags STR|INT
                          required flags: only include reads with any of
                          the mask bits set []
  --ff, --excl-flags STR|INT
                          filter flags: skip reads with any of the mask bits set
                                            [UNMAP,SECONDARY,QCFAIL,DUP]
  -x, --ignore-overlaps-removal, --disable-overlap-removal
                          disable read-pair overlap detection and removal
  -X, --customized-index  use customized index files

Output options:
  -o, --output FILE        write output to FILE [standard output]
  -O, --output-BP          output base positions on reads, current orientation
      --output-BP-5        output base positions on reads, 5' to 3' orientation
  -M, --output-mods        output base modifications
  -s, --output-MQ          output mapping quality
      --output-QNAME       output read names
      --output-extra STR   output extra read fields and read tag values
      --output-sep CHAR    set the separator character for tag lists [,]
      --output-empty CHAR  set the no value character for tag lists [*]
      --no-output-ins      skip insertion sequence after +NUM
                           Use twice for complete insertion removal
      --no-output-ins-mods don't display base modifications within insertions
      --no-output-del      skip deletion sequence after -NUM
                           Use twice for complete deletion removal
      --no-output-ends     remove ^MQUAL and $ markup in sequence column
      --reverse-del        use '#' character for deletions on the reverse strand
  -a                       output all positions (including zero depth)
  -a -a (or -aa)           output absolutely all positions, including unused ref. sequences

Generic options:
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

Note that using \"samtools mpileup\" to generate BCF or VCF files has been
removed.  To output these formats, please use \"bcftools mpileup\" instead.
";

/// `mplp_conf_t`
struct Conf {
    min_mq: i32,
    flag: u32,
    min_baseq: i32,
    cap_q: i32,
    max_depth: i32,
    all: i32,
    rev_del: bool,
    rflag_require: i32,
    rflag_filter: i32,
    reg: Option<String>,
    fai_fname: Option<String>,
    output: Option<String>,
    bed: Option<Bed>,
    rg: Option<HashSet<Vec<u8>>>,
    /// `--output-extra` tags (`None`: never given).
    aux: Option<Vec<[u8; 2]>>,
    sep: u8,
    empty: u8,
    no_ins: i8,
    no_ins_mods: bool,
    no_del: i8,
    no_ends: bool,
    /// Extra decode threads over all inputs (samtools' `-@` meaning).
    extra_threads: usize,
}

fn usage_exit() -> Result<u8> {
    eprint!("{USAGE}");
    Ok(1)
}

/// `build_auxlist`: field names set flags, two-letter names become tags (a new list each time).
fn build_auxlist(conf: &mut Conf, s: &str) {
    const COLS: [(&str, Option<u32>); 13] = [
        ("QNAME", Some(PRINT_QNAME)),
        ("FLAG", Some(PRINT_FLAG)),
        ("RNAME", Some(PRINT_RNAME)),
        ("POS", Some(PRINT_POS)),
        ("MAPQ", Some(PRINT_MAPQ)),
        ("CIGAR", None),
        ("RNEXT", Some(PRINT_RNEXT)),
        ("PNEXT", Some(PRINT_PNEXT)),
        ("TLEN", None),
        ("SEQ", None),
        ("QUAL", None),
        ("RLEN", Some(PRINT_RLEN)),
        ("ENDPOS", Some(PRINT_ENDPOS)),
    ];
    // Like strtok: the string ends at a NUL.
    let s = s.split('\0').next().unwrap_or("");
    let mut list = Vec::new();
    for tag in s.split(',').filter(|t| !t.is_empty()) {
        if let Some(&(_, Some(f))) = COLS.iter().find(|(n, _)| *n == tag) {
            conf.flag |= f;
        } else if tag.len() != 2 {
            eprintln!("[build_auxlist] tag '{tag}' has more than two characters or not supported");
        } else {
            let b = tag.as_bytes();
            list.push([b[0], b[1]]);
        }
    }
    conf.aux = Some(list);
}

/// `read_file_list` (lines read with `fgets` into 1024 bytes).
fn read_file_list(path: &str) -> Option<Vec<String>> {
    let data = match samx_core::io::read_file(path) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("{path}: {}", samx_core::sort::errno_text(&e));
            return None;
        }
    };
    let mut files = Vec::new();
    let mut rest = &data[..];
    while !rest.is_empty() {
        // fgets: up to 1023 bytes or through the newline.
        let lim = rest.len().min(1023);
        let n = match rest[..lim].iter().position(|&b| b == b'\n') {
            Some(p) => p + 1,
            None => lim,
        };
        let mut line = &rest[..n];
        rest = &rest[n..];
        // A NUL ends the C string.
        if let Some(p) = line.iter().position(|&b| b == 0) {
            line = &line[..p];
        }
        while let Some((&last, init)) = line.split_last() {
            if matches!(last, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
                line = init;
            } else {
                break;
            }
        }
        if line.is_empty() {
            continue;
        }
        let name = String::from_utf8_lossy(line).into_owned();
        let is_url = {
            let k = line
                .iter()
                .position(|&b| !(b.is_ascii_alphanumeric() || matches!(b, b'+' | b'.' | b'-')))
                .unwrap_or(line.len());
            line.get(k) == Some(&b':')
        };
        if !(is_url || samx_core::io::path_exists(&name)) {
            if line.iter().all(|&b| (0x20..0x7f).contains(&b)) {
                eprintln!("The file list \"{path}\" appears broken, could not locate: {name}");
            } else {
                eprintln!(
                    "Does the file \"{path}\" really contain a list of files and do all exist?"
                );
            }
            return None;
        }
        files.push(name);
    }
    if files.is_empty() {
        eprintln!("No files read from {path}");
        return None;
    }
    Some(files)
}

/// `-G`: whitespace-separated read group names (`fscanf("%1023s")`).
fn read_rg_file(path: &str) -> Option<HashSet<Vec<u8>>> {
    let data = samx_core::io::read_file(path).ok()?;
    let mut set = HashSet::new();
    for tok in data
        .split(|b| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'))
        .filter(|t| !t.is_empty())
    {
        for chunk in tok.chunks(1023) {
            // The C string stops at a NUL.
            let c = match chunk.iter().position(|&b| b == 0) {
                Some(p) => &chunk[..p],
                None => chunk,
            };
            set.insert(c.to_vec());
        }
    }
    Some(set)
}

/// `bam_sample_t` as `bam_smpl_add` fills it: read-group keys and the distinct sample names.
#[derive(Default)]
struct Samples {
    rg: HashSet<Vec<u8>>,
    sm: HashSet<Vec<u8>>,
}

impl Samples {
    /// `add_pair`: a key already seen is ignored.
    fn add_pair(&mut self, key: &[u8], val: &[u8]) {
        if self.rg.contains(key) {
            return;
        }
        if !self.sm.contains(val) {
            self.sm.insert(val.to_vec());
        }
        self.rg.insert(key.to_vec());
    }

    /// `bam_smpl_add(sm, fn, txt)`: `@RG` matched anywhere in the header text (a C string),
    /// `ID:` and `SM:` searched from there on (on any later line too).
    fn add(&mut self, name: &str, txt: Option<&[u8]>) {
        let name = name.as_bytes();
        let Some(txt) = txt else {
            self.add_pair(name, name);
            return;
        };
        let txt = &txt[..txt.iter().position(|&c| c == 0).unwrap_or(txt.len())];
        let find = |from: usize, pat: &[u8]| -> Option<usize> {
            txt[from..]
                .windows(pat.len())
                .position(|w| w == pat)
                .map(|i| from + i)
        };
        let value = |at: usize| -> &[u8] {
            let s = &txt[at..];
            &s[..s
                .iter()
                .position(|&c| c == b'\t' || c == b'\n')
                .unwrap_or(s.len())]
        };
        let (mut p, mut n) = (0, 0);
        let mut first_sm: Option<Vec<u8>> = None;
        while let Some(at) = find(p, b"@RG") {
            p = at + 3;
            let (Some(q), Some(r)) = (find(p, b"\tID:"), find(p, b"\tSM:")) else {
                break;
            };
            let (q, r) = (q + 4, r + 4);
            let mut key = name.to_vec();
            key.push(b'/');
            key.extend_from_slice(value(q));
            self.add_pair(&key, value(r));
            if first_sm.is_none() {
                first_sm = Some(value(r).to_vec());
            }
            p = q.max(r);
            n += 1;
        }
        if n == 0 {
            self.add_pair(name, name);
        } else if n == 1
            && let Some(s) = first_sm
        {
            self.add_pair(name, &s);
        }
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    run_threads(args, samx_core::threads::default_extra())
}

/// [`run`] with `extra` decode threads instead of the default (the fuzz target uses none).
pub(crate) fn run_threads(args: &[String], extra: usize) -> Result<u8> {
    let mut conf = Conf {
        min_mq: 0,
        flag: NO_ORPHAN | REALN | SMART_OVERLAPS,
        min_baseq: 13,
        cap_q: 0,
        max_depth: MAX_DEPTH,
        all: 0,
        rev_del: false,
        rflag_require: 0,
        rflag_filter: 0x704,
        reg: None,
        fai_fname: None,
        output: None,
        bed: None,
        rg: None,
        aux: None,
        sep: b',',
        empty: b'*',
        no_ins: 0,
        no_ins_mods: false,
        no_del: 0,
        no_ends: false,
        extra_threads: extra,
    };
    let mut ga = Global::default();
    let mut fai: Option<Faidx> = None;
    let mut file_list: Option<String> = None;
    let mut use_orphan = false;
    let mut has_index_file = false;

    let parsed = htsopts::getopt(args, SHORT, LONG);
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("mpileup: {m}");
                return usage_exit();
            }
        };
        let ch = char::from_u32(c).unwrap_or('\0');
        match (c, ch) {
            (_, 'x') => conf.flag &= !SMART_OVERLAPS,
            (1, _) | (2, _) => {
                let f = bam_str2flag(&v);
                if f < 0 {
                    eprintln!("Could not parse --{} {v}", if c == 1 { "rf" } else { "ff" });
                    return Ok(1);
                }
                if c == 1 {
                    conf.rflag_require = f;
                } else {
                    conf.rflag_filter = f;
                }
            }
            (3, _) | (_, 'o') => conf.output = Some(v),
            (5, _) => conf.flag |= PRINT_QNAME,
            (6, _) => conf.rev_del = true,
            (7, _) => build_auxlist(&mut conf, &v),
            (8, _) => conf.sep = v.bytes().next().unwrap_or(0),
            (9, _) => conf.empty = v.bytes().next().unwrap_or(0),
            (10, _) => conf.no_ins = conf.no_ins.wrapping_add(1),
            (11, _) => conf.no_ins_mods = true,
            (12, _) => conf.no_del = conf.no_del.wrapping_add(1),
            (13, _) => conf.no_ends = true,
            (14, _) => conf.flag |= PRINT_QPOS5,
            (_, 'f') => {
                match Faidx::load3(&v, None, None, FaFormat::Fasta) {
                    Ok(f) => fai = Some(f),
                    Err(()) => return Ok(1),
                }
                conf.fai_fname = Some(v);
            }
            (_, 'd') => conf.max_depth = atoi(&v),
            (_, 'r') => conf.reg = Some(v),
            (_, 'l') => match Bed::read(&v) {
                Ok(b) => conf.bed = Some(b),
                Err(e) => {
                    eprintln!(
                        "samtools mpileup: Could not read file \"{v}\": {}",
                        samx_core::sort::errno_text(&e)
                    );
                    return Ok(1);
                }
            },
            (_, 'B') => conf.flag &= !REALN,
            (_, 'X') => has_index_file = true,
            (_, 'E') => conf.flag |= REDO_BAQ,
            (_, '6') => conf.flag |= ILLUMINA13,
            (_, 'R') => conf.flag |= IGNORE_RG,
            (_, 's') => conf.flag |= PRINT_MAPQ_CHAR,
            (_, 'O') => conf.flag |= PRINT_QPOS,
            (_, 'M') => conf.flag |= PRINT_MODS,
            (_, 'C') => conf.cap_q = atoi(&v),
            (_, 'q') => conf.min_mq = atoi(&v),
            (_, 'Q') => conf.min_baseq = atoi(&v),
            (_, 'b') => file_list = Some(v),
            (_, 'A') => use_orphan = true,
            (_, 'G') => match read_rg_file(&v) {
                Some(s) => conf.rg = Some(s),
                None => {
                    eprintln!("[bam_mpileup] Fail to open file {v}.");
                    return Ok(1);
                }
            },
            (_, 'a') => conf.all += 1,
            (_, '?') => return usage_exit(),
            _ => {
                if !ga.apply(c, &v) {
                    return usage_exit();
                }
            }
        }
    }
    if fai.is_none()
        && let Some(r) = &ga.reference
    {
        match Faidx::load3(r, None, None, FaFormat::Fasta) {
            Ok(f) => fai = Some(f),
            Err(()) => return Ok(1),
        }
        conf.fai_fname = Some(r.clone());
    }
    if conf.flag & REALN == 0 && conf.flag & REDO_BAQ != 0 {
        eprintln!("Error: The -B option cannot be combined with -E");
        return Ok(1);
    }
    if use_orphan {
        conf.flag &= !NO_ORPHAN;
    }
    if args.is_empty() {
        return usage_exit();
    }
    let pos = parsed.positional;
    let (files, idx): (Vec<String>, Option<Vec<String>>) = if let Some(list) = &file_list {
        if has_index_file {
            eprintln!("Error: The -b option cannot be combined with -X");
            return Ok(1);
        }
        match read_file_list(list) {
            Some(f) => (f, None),
            None => return Ok(1),
        }
    } else if has_index_file {
        if !pos.len().is_multiple_of(2) {
            eprintln!("Odd number of filenames detected! Each BAM file should have an index file");
            return Ok(1);
        }
        let n = pos.len() / 2;
        (pos[..n].to_vec(), Some(pos[n..].to_vec()))
    } else {
        (pos, None)
    };
    // CRAM decoding uses -f (or --reference), else an --input-fmt-option reference.
    let reference = conf
        .fai_fname
        .clone()
        .map(std::path::PathBuf::from)
        .or_else(|| ga.input_reference());
    let filter = samx_core::pileup::input::input_filter(
        ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
    );
    mpileup(conf, fai, &files, idx.as_deref(), reference, filter)
}

/// A whole reference sequence, shared by the reference slots.
type Seq = Rc<Vec<u8>>;

/// The reference sequences of the current and recent references (`mplp_ref_t`), by name.
struct Refs {
    fai: Option<Faidx>,
    slots: Vec<(Vec<u8>, Option<Seq>)>,
}

impl Refs {
    /// `mplp_get_ref`: the whole sequence called `name`, if the reference has it.
    fn get(&mut self, name: Option<&[u8]>) -> Option<Rc<Vec<u8>>> {
        let fai = self.fai.as_mut()?;
        let name = name?;
        if let Some(i) = self.slots.iter().position(|(n, _)| n == name) {
            let s = self.slots.remove(i);
            let r = s.1.clone();
            self.slots.insert(0, s);
            return r;
        }
        let seq = fai.fetch_seq_whole(name).map(Rc::new);
        self.slots.insert(0, (name.to_vec(), seq.clone()));
        self.slots.truncate(3);
        seq
    }
}

/// Per-read state (`pileup_cd`): base modifications, parsed when the read is first printed,
/// and whether its static `--output-*` fields have been cached.
#[derive(Default)]
struct Cd {
    mods: Option<Box<ModState>>,
    cached: bool,
}

/// Pre-formatted static per-read fields (`--output-QNAME`, `--output-extra` fields and tags)
/// indexed by pileup slot `node` and reused across all covered columns of the read.
#[derive(Default)]
struct ReadCache {
    buf: Vec<u8>,
    spans: Vec<(u32, u32)>,
}

fn tid2name(h: &Header, tid: i32) -> Option<&[u8]> {
    let t = usize::try_from(tid).ok()?;
    h.parsed()
        .reference_sequences()
        .get_index(t)
        .map(|(n, _)| n.as_ref())
}

fn tid2len(h: &Header, tid: i32) -> i64 {
    usize::try_from(tid)
        .ok()
        .and_then(|t| h.parsed().reference_sequences().get_index(t))
        .map_or(0, |(_, r)| r.length().get() as i64)
}

/// Records read ahead, over all inputs, before their BAQ runs on the worker threads (each
/// input reads `BAQ_BATCH / n`, at least `BAQ_BATCH_MIN`, so many inputs don't hold many
/// batches).
const BAQ_BATCH: usize = 2048;
const BAQ_BATCH_MIN: usize = 256;

/// What `mplp_func` hands out or prints, in input order, for records read ahead (`Reader::fill`).
enum Item {
    /// Log lines the input writes as it hands out the next record (`Input::hold_logs`).
    Log(Vec<u8>),
    /// A message `mplp_func` prints while skipping a record.
    Msg(String),
    /// A record after BAQ; `false` when a filter after the reference step drops it.
    Rec(Bam, bool),
    End,
    Err(io::Error),
}

/// One input's records read ahead for parallel BAQ.
#[derive(Default)]
struct Queue {
    items: VecDeque<Item>,
    /// A record past the filters before the reference step whose reference differs from its
    /// batch's: it starts the next batch, so each reference is fetched when `mplp_func` would.
    carry: Option<Bam>,
    /// Records to read into.
    spare: Vec<Bam>,
}

/// Inputs, filters and BAQ state for `mplp_func`.
struct Reader<'a> {
    conf: &'a Conf,
    inputs: Vec<Input>,
    h0: &'a Header,
    /// One BAQ state per thread; with more than one, BAQ runs on worker threads over batches of
    /// each input's records (`fill`), handed out in input order with the same messages.
    baqs: Vec<Baq>,
    queues: Vec<Queue>,
    realn_flag: i32,
    /// Inputs are read through region iterators (`-r`), which skip `sam_read1`'s checks.
    indexed: bool,
    /// References in the first header.
    n0: i32,
}

impl Reader<'_> {
    /// `mplp_func`: the next record of input `i` that passes the filters.
    fn read(&mut self, refs: &mut Refs, i: usize, b: &mut Bam) -> io::Result<bool> {
        if self.baqs.len() < 2 {
            self.read_one(refs, i, b)
        } else {
            self.read_queued(refs, i, b)
        }
    }

    /// [`Self::read`] from the records `fill` read ahead (kept out of line: inlined, it slows the
    /// pileup loop that calls `read`).
    #[inline(never)]
    fn read_queued(&mut self, refs: &mut Refs, i: usize, b: &mut Bam) -> io::Result<bool> {
        loop {
            let q = &mut self.queues[i];
            match q.items.pop_front() {
                Some(Item::Log(l)) => {
                    use std::io::Write as _;
                    let _ = io::stderr().lock().write_all(&l);
                }
                Some(Item::Msg(m)) => eprintln!("{m}"),
                Some(Item::Rec(mut x, keep)) => {
                    if keep {
                        std::mem::swap(b, &mut x);
                    }
                    q.spare.push(x);
                    if keep {
                        return Ok(true);
                    }
                }
                Some(Item::End) => {
                    q.items.push_front(Item::End);
                    return Ok(false);
                }
                Some(Item::Err(e)) => return Err(e),
                None => self.fill(refs, i),
            }
        }
    }

    /// `mplp_func` one record at a time, BAQ on this thread.
    #[inline(always)]
    fn read_one(&mut self, refs: &mut Refs, i: usize, b: &mut Bam) -> io::Result<bool> {
        let mut last: Option<(i32, Option<Rc<Vec<u8>>>)> = None;
        loop {
            if !self.inputs[i].next(b)? {
                return Ok(false);
            }
            if !self.pre_ref(i, b)? {
                continue;
            }
            let rf = match self.ref_step(refs, b, &mut last) {
                Ok(rf) => rf,
                Err(m) => {
                    eprintln!("{m}");
                    continue;
                }
            };
            let rf = rf.as_deref().map(Vec::as_slice);
            if finish(self.conf, self.realn_flag, &mut self.baqs[0], b, rf) {
                return Ok(true);
            }
        }
    }

    /// Read up to `BAQ_BATCH` records of input `i` on one reference through the filters before
    /// BAQ (in order, on this thread, so references are fetched and messages queued as
    /// `mplp_func` does), run BAQ and the filters after it on the worker threads, and queue the
    /// results in input order.
    #[inline(never)]
    fn fill(&mut self, refs: &mut Refs, i: usize) {
        enum P {
            Log(Vec<u8>),
            Msg(String),
            Cand,
            End,
            Err(io::Error),
        }
        let mut ps: Vec<P> = Vec::new();
        let mut cands: Vec<(Bam, bool)> = Vec::new();
        let mut rf: Option<Rc<Vec<u8>>> = None;
        let mut last: Option<(i32, Option<Rc<Vec<u8>>>)> = None;
        let batch = (BAQ_BATCH / self.inputs.len().max(1)).max(BAQ_BATCH_MIN);
        // Skipped records queue messages too: bound the items, not only the records.
        while cands.len() < batch && ps.len() < 2 * batch {
            let b = match self.queues[i].carry.take() {
                Some(b) => b,
                None => {
                    let mut b = self.queues[i].spare.pop().unwrap_or_default();
                    let got = self.inputs[i].next(&mut b);
                    let logs = self.inputs[i].take_logs();
                    if !logs.is_empty() {
                        ps.push(P::Log(logs));
                    }
                    match got {
                        Ok(true) => {}
                        Ok(false) => {
                            ps.push(P::End);
                            break;
                        }
                        Err(e) => {
                            ps.push(P::Err(e));
                            break;
                        }
                    }
                    match self.pre_ref(i, &mut b) {
                        Ok(true) => b,
                        Ok(false) => {
                            self.queues[i].spare.push(b);
                            continue;
                        }
                        Err(e) => {
                            ps.push(P::Err(e));
                            break;
                        }
                    }
                }
            };
            // A reference fetch (`refs.get`) may log: with anything queued, end the batch first,
            // so the fetch comes after what `mplp_func` printed before it.
            let fetch = last.as_ref().is_none_or(|(t, _)| *t != b.tid());
            if fetch && !ps.is_empty() {
                self.queues[i].carry = Some(b);
                break;
            }
            match self.ref_step(refs, &b, &mut last) {
                Ok(r) => {
                    rf = r;
                    cands.push((b, false));
                    ps.push(P::Cand);
                }
                Err(m) => {
                    ps.push(P::Msg(m));
                    self.queues[i].spare.push(b);
                }
            }
        }
        let r = rf.as_deref().map(Vec::as_slice);
        let (conf, flag) = (self.conf, self.realn_flag);
        samx_core::threads::chunked(&mut cands, &mut self.baqs, |chunk, baq| {
            // BAQ for the whole chunk first: reads of one shape share a SIMD kernel.
            if let Some(rs) = r
                && conf.flag & REALN != 0
            {
                baq.realn_batch(chunk.iter_mut().map(|(b, _)| (b, rs)), flag);
            }
            for (b, keep) in chunk {
                *keep = after_baq(conf, b, r);
            }
        });
        let mut cands = cands.into_iter();
        let q = &mut self.queues[i];
        for p in ps {
            q.items.push_back(match p {
                P::Log(l) => Item::Log(l),
                P::Msg(m) => Item::Msg(m),
                P::Cand => {
                    let (b, keep) = cands.next().expect("one record per candidate");
                    Item::Rec(b, keep)
                }
                P::End => Item::End,
                P::Err(e) => Item::Err(e),
            });
        }
    }

    /// `mplp_func`'s checks and filters before the reference: `Ok(false)` skips the record.
    #[inline(always)]
    fn pre_ref(&mut self, i: usize, b: &mut Bam) -> io::Result<bool> {
        let conf = self.conf;
        // `sam_read1(fp, h0, b)`: every input is read with the first input's header (SAM
        // names are looked up in it as they are parsed, see `stream_all_as`).
        if !self.indexed {
            self.inputs[i].check_range(b, self.n0)?;
        }
        let flag = i32::from(b.flag());
        if b.tid() < 0 || flag & i32::from(BAM_FUNMAP) != 0 {
            return Ok(false);
        }
        if conf.rflag_require != 0 && conf.rflag_require & flag == 0 {
            return Ok(false);
        }
        if conf.rflag_filter != 0 && conf.rflag_filter & flag != 0 {
            return Ok(false);
        }
        if let Some(bed) = &conf.bed
            && conf.all == 0
        {
            let hit =
                tid2name(self.h0, b.tid()).is_some_and(|n| bed.overlaps(n, b.pos(), b.endpos()));
            if !hit {
                return Ok(false);
            }
        }
        if let Some(rg) = &conf.rg
            && let Some(v) = b.aux_get(b"RG")
            && v[0] == b'Z'
        {
            let s = &v[1..];
            let s = &s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())];
            if rg.contains(s) {
                return Ok(false);
            }
        }
        if conf.flag & ILLUMINA13 != 0 {
            for q in b.qual_mut() {
                *q = q.saturating_sub(31);
            }
        }
        Ok(true)
    }

    /// The reference sequence for `b` (`last` caches it over one `mplp_func` call), or the
    /// message printed when `b` starts past its end and is skipped.
    #[inline(always)]
    fn ref_step(
        &self,
        refs: &mut Refs,
        b: &Bam,
        last: &mut Option<(i32, Option<Rc<Vec<u8>>>)>,
    ) -> Result<Option<Rc<Vec<u8>>>, String> {
        if refs.fai.is_none() {
            return Ok(None);
        }
        let tid = b.tid();
        let seq = match &*last {
            Some((t, s)) if *t == tid => s.clone(),
            _ => {
                let s = refs.get(tid2name(self.h0, tid));
                *last = Some((tid, s.clone()));
                s
            }
        };
        if let Some(s) = &seq
            && (s.len() as i64) <= b.pos()
        {
            return Err(format!(
                "[mplp_func] Skipping because {} is outside of {} [ref:{}]",
                b.pos(),
                s.len(),
                tid
            ));
        }
        Ok(seq)
    }
}

/// `mplp_func` after the reference: BAQ, `-C` and the MAPQ and orphan filters; `false` skips
/// the record. Depends only on the record and the reference, so it can run on any thread.
#[inline(always)]
fn finish(conf: &Conf, realn_flag: i32, baq: &mut Baq, b: &mut Bam, rf: Option<&[u8]>) -> bool {
    if let Some(r) = rf
        && conf.flag & REALN != 0
    {
        baq.realn(b, r, realn_flag);
    }
    after_baq(conf, b, rf)
}

/// [`finish`] after BAQ: `-C` and the MAPQ and orphan filters.
#[inline(always)]
fn after_baq(conf: &Conf, b: &mut Bam, rf: Option<&[u8]>) -> bool {
    if let Some(r) = rf
        && conf.cap_q > 10
    {
        let q = baq::cap_mapq(b, r, conf.cap_q);
        if q < 0 {
            return false;
        }
        if i32::from(b.mapq()) > q {
            b.set_mapq(q as u8);
        }
    }
    if i32::from(b.mapq()) < conf.min_mq {
        return false;
    }
    !(conf.flag & NO_ORPHAN != 0 && b.flag() & BAM_FPAIRED != 0 && b.flag() & BAM_FPROPER_PAIR == 0)
}

/// Output buffer and the formatting of one pileup line.
struct Out {
    w: Box<dyn Write>,
    buf: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    ins: Vec<u8>,
    mods: Vec<BaseMod>,
    /// Indices of the column's entries that pass `-Q`, for `--output-BP-5`.
    keep: Vec<u32>,
    /// Node IDs of kept entries, for cached static extra-field columns.
    keep_nodes: Vec<u32>,
    /// Pre-collected `-s` (MAPQ char) bytes for kept entries.
    mapq_chars: Vec<u8>,
    /// Pre-collected `-O` (`e.qpos`) values for kept entries.
    qpos: Vec<i32>,
}

/// `print_empty_pileup`
fn print_empty(out: &mut Vec<u8>, conf: &Conf, name: &[u8], pos: i64, n: usize, rf: Option<&[u8]>) {
    out.extend_from_slice(name);
    out.push(b'\t');
    kputw(pos + 1, out);
    out.push(b'\t');
    out.push(ref_base(rf, pos));
    let extra = extra_cols(conf);
    for _ in 0..n {
        out.extend_from_slice(b"\t0\t*\t*");
        for _ in 0..extra {
            out.extend_from_slice(b"\t*");
        }
    }
    out.push(b'\n');
}

/// Number of `--output-*` columns per input: flag columns plus tags.
fn extra_cols(conf: &Conf) -> usize {
    let mut n = 0;
    let mut f = PRINT_MAPQ_CHAR;
    while f < PRINT_LAST {
        if f != PRINT_MODS && conf.flag & f != 0 {
            n += 1;
        }
        f <<= 1;
    }
    n + conf.aux.as_ref().map_or(0, Vec::len)
}

fn ref_base(rf: Option<&[u8]>, pos: i64) -> u8 {
    match rf {
        Some(r) if pos < r.len() as i64 => r[pos as usize],
        _ => b'N',
    }
}

#[inline]
fn base_qual(e: &Entry, b: &Bam) -> i32 {
    if (e.qpos as usize) < b.l_qseq() {
        i32::from(b.qual_at(e.qpos as usize))
    } else {
        0
    }
}

/// One extra-field column (`-s`, `-O`, `--output-extra`, `--output-extra` tags): `put` for each
/// entry that passed `-Q`, `sep` between them, `*` when none did.
#[inline(always)]
fn field_col(
    buf: &mut Vec<u8>,
    keep: &[u32],
    entries: &[Entry],
    plp: &Plp<Cd>,
    sep: Option<u8>,
    mut put: impl FnMut(&Entry, &Bam, &mut Vec<u8>),
) {
    buf.push(b'\t');
    if keep.is_empty() {
        buf.push(b'*');
        return;
    }
    for (k, &j) in keep.iter().enumerate() {
        if k > 0
            && let Some(s) = sep
        {
            buf.push(s);
        }
        let e = &entries[j as usize];
        put(e, plp.bam(e.node), buf);
    }
}

/// `pileup_seq`. `Err` when base modifications cannot be parsed or an insertion is malformed.
#[allow(clippy::too_many_arguments)]
fn pileup_seq(
    seq: &mut Vec<u8>,
    e: &Entry,
    b: &Bam,
    cd: &mut Cd,
    pos: i64,
    rf: Option<&[u8]>,
    ins: &mut Vec<u8>,
    mods: &mut Vec<BaseMod>,
    conf: &Conf,
) -> Result<(), ()> {
    let no_ins_mods = conf.no_ins_mods || conf.no_ins != 0;
    let want_mods = conf.flag & PRINT_MODS != 0;
    if want_mods && cd.mods.is_none() {
        let mut m = Box::<ModState>::default();
        let r = m.parse(b);
        cd.mods = Some(m);
        r?;
    }
    let mut m = if want_mods {
        cd.mods.as_deref_mut()
    } else {
        None
    };
    let rev = b.is_rev();
    if !conf.no_ends && e.is_head {
        seq.push(b'^');
        let q = b.mapq();
        seq.push(if q > 93 { 126 } else { q + 33 });
    }
    if !e.is_del {
        let mut c = if (e.qpos as usize) < b.l_qseq() {
            b.seqi(e.qpos as usize)
        } else {
            15
        };
        if let Some(r) = rf {
            let rb = if pos < r.len() as i64 {
                SEQ_NT16_TABLE[r[pos as usize] as usize]
            } else {
                15
            };
            if c == rb {
                c = 0;
            }
        }
        seq.push(if rev { LC[c as usize] } else { UC[c as usize] });
        if let Some(m) = m.as_deref_mut() {
            mods.clear();
            if m.at_qpos(b, e.qpos as usize, mods).is_ok() && !mods.is_empty() {
                format_mods(mods, seq);
            }
        }
    } else {
        seq.push(if e.is_refskip {
            if rev { b'<' } else { b'>' }
        } else if rev && conf.rev_del {
            b'#'
        } else {
            b'*'
        });
    }
    let mut del_len = -e.indel;
    if e.indel > 0 {
        let len = {
            let hook_m = if no_ins_mods { None } else { m };
            match hook_m {
                Some(mm) => insertion_with(e, b, ins, &mut del_len, |q, out: &mut Vec<u8>| {
                    mods.clear();
                    if mm.at_qpos(b, q, mods).is_ok() && !mods.is_empty() {
                        format_mods(mods, out);
                    }
                }),
                None => insertion_with(e, b, ins, &mut del_len, |_, _| {}),
            }
        };
        let Some(len) = len else {
            eprintln!("samtools mpileup: bam_plp_insertion() failed");
            return Err(());
        };
        if conf.no_ins < 2 {
            seq.push(b'+');
            kputw(i64::from(len), seq);
        }
        if conf.no_ins == 0 {
            let mut in_mod = false;
            if rev {
                let pad = if conf.rev_del { b'#' } else { b'*' };
                for &ch in ins.iter() {
                    if ch == b'[' {
                        in_mod = true;
                    } else if ch == b']' {
                        in_mod = false;
                    }
                    seq.push(if ch != b'*' {
                        if in_mod { ch } else { ch.to_ascii_lowercase() }
                    } else {
                        pad
                    });
                }
            } else {
                for &ch in ins.iter() {
                    if ch == b'[' {
                        in_mod = true;
                    }
                    if ch == b']' {
                        in_mod = false;
                    }
                    seq.push(if in_mod { ch } else { ch.to_ascii_uppercase() });
                }
            }
        }
    }
    if del_len > 0 {
        if conf.no_del < 2 {
            kputw(-i64::from(del_len), seq);
        }
        if conf.no_del == 0 {
            for j in 1..=i64::from(del_len) {
                // C: `(int)pos + j < ref_len`
                let p = i64::from(pos as i32) + j;
                let c = match rf {
                    Some(r) if p < r.len() as i64 => r[(pos + j) as usize],
                    _ => b'N',
                };
                seq.push(if rev {
                    c.to_ascii_lowercase()
                } else {
                    c.to_ascii_uppercase()
                });
            }
        }
    }
    if !conf.no_ends && e.is_tail {
        seq.push(b'$');
    }
    Ok(())
}

/// One aux value for `--output-extra` (the `Z`/`H` string up to its NUL, integers, floats with
/// `kputd`, `A`; `*` for other types).
fn put_aux(v: &[u8], out: &mut Vec<u8>) {
    use samx_core::sort::record::{aux2f, aux2i};
    match v[0] {
        b'Z' | b'H' => {
            let s = &v[1..];
            out.extend_from_slice(&s[..s.iter().position(|&c| c == 0).unwrap_or(s.len())]);
        }
        b'I' | b'i' | b'C' | b'c' | b'S' | b's' => kputw(aux2i(v), out),
        b'd' | b'f' => kputd(aux2f(v), out),
        b'A' => out.push(v.get(1).copied().unwrap_or(0)),
        _ => out.push(b'*'),
    }
}

#[inline(always)]
fn cached_field_col(
    buf: &mut Vec<u8>,
    keep_nodes: &[u32],
    cache: &[ReadCache],
    col_idx: usize,
    sep: u8,
) {
    buf.push(b'\t');
    if keep_nodes.is_empty() {
        buf.push(b'*');
        return;
    }
    buf.reserve(keep_nodes.len() * 8);
    for (k, &node) in keep_nodes.iter().enumerate() {
        if k > 0 {
            buf.push(sep);
        }
        let c = &cache[node as usize];
        let (start, end) = c.spans[col_idx];
        buf.extend_from_slice(&c.buf[start as usize..end as usize]);
    }
}

#[cold]
#[inline(never)]
fn fill_read_cache(
    plp: &mut Plp<Cd>,
    node: u32,
    cache: &mut Vec<ReadCache>,
    conf: &Conf,
    h0: &Header,
) {
    let idx = node as usize;
    if idx >= cache.len() {
        cache.resize_with(idx + 1, ReadCache::default);
    }
    let c = &mut cache[idx];
    c.buf.clear();
    c.spans.clear();
    let (b, cd) = plp.bam_data_mut(node);
    let mut f = PRINT_QNAME;
    while f <= PRINT_ENDPOS {
        if f & STATIC_FIELDS != 0 && conf.flag & f != 0 {
            let start = c.buf.len() as u32;
            match f {
                PRINT_QNAME => c.buf.extend_from_slice(b.qname()),
                PRINT_FLAG => kputw(i64::from(b.flag()), &mut c.buf),
                PRINT_RNAME => match tid2name(h0, b.tid()) {
                    Some(nm) if b.tid() >= 0 => c.buf.extend_from_slice(nm),
                    _ => c.buf.push(b'*'),
                },
                PRINT_POS => kputw(b.pos() + 1, &mut c.buf),
                PRINT_MAPQ => kputw(i64::from(b.mapq()), &mut c.buf),
                PRINT_RNEXT => match tid2name(h0, b.mtid()) {
                    Some(nm) if b.mtid() >= 0 => c.buf.extend_from_slice(nm),
                    _ => c.buf.push(b'*'),
                },
                PRINT_PNEXT => kputw(b.mpos() + 1, &mut c.buf),
                PRINT_RLEN => kputw(b.l_qseq() as i64, &mut c.buf),
                PRINT_ENDPOS => kputw(i64::from(b.endpos() as i32), &mut c.buf),
                _ => {}
            }
            c.spans.push((start, c.buf.len() as u32));
        }
        f <<= 1;
    }
    if let Some(tags) = &conf.aux {
        for tag in tags {
            let start = c.buf.len() as u32;
            match b.aux_get(tag) {
                Some(v) => put_aux(v, &mut c.buf),
                None => c.buf.push(conf.empty),
            }
            c.spans.push((start, c.buf.len() as u32));
        }
    }
    cd.cached = true;
}

/// One sample's column: the bases (`pileup_seq`) and qualities that pass `-Q`, and their count;
/// `Err` when `pileup_seq` fails. The hot loop, kept out of line so its code generation does
/// not depend on the rest of `mpileup`.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn column_bases(
    out: &mut Out,
    plp: &mut Plp<Cd>,
    n_plp: usize,
    conf: &Conf,
    plain: bool,
    rb: u8,
    pos: i64,
    rf: Option<&[u8]>,
    mut cache: Option<&mut Vec<ReadCache>>,
    h0: &Header,
) -> Result<i64, ()> {
    let want_mapq_char = conf.flag & PRINT_MAPQ_CHAR != 0;
    let want_qpos = conf.flag & PRINT_QPOS != 0;
    let want_qpos5 = conf.flag & PRINT_QPOS5 != 0;
    let want_nodes = cache.is_some();
    let mut cnt = 0i64;
    out.seq.reserve(2 * n_plp);
    out.qual.reserve(n_plp);
    if want_mapq_char {
        out.mapq_chars.reserve(n_plp);
    }
    if want_qpos {
        out.qpos.reserve(n_plp);
    }
    if want_nodes {
        out.keep_nodes.reserve(n_plp);
    }
    if want_qpos5 {
        out.keep.reserve(n_plp);
    }
    for j in 0..n_plp {
        let e = plp.entries()[j];
        let b = plp.bam(e.node);
        let c = base_qual(&e, b);
        if c < conf.min_baseq {
            continue;
        }
        let mapq_ch = if want_mapq_char {
            (u32::from(b.mapq()) + 33).min(126) as u8
        } else {
            0
        };
        if plain && !e.is_del && e.indel == 0 && !e.is_head && !e.is_tail {
            // pileup_seq for a plain base: no markup around it.
            let mut x = if (e.qpos as usize) < b.l_qseq() {
                b.seqi(e.qpos as usize)
            } else {
                15
            };
            if x == rb {
                x = 0;
            }
            out.seq.push(if b.is_rev() {
                LC[x as usize]
            } else {
                UC[x as usize]
            });
        } else {
            let (b, cd) = plp.bam_data_mut(e.node);
            if pileup_seq(
                &mut out.seq,
                &e,
                b,
                cd,
                pos,
                rf,
                &mut out.ins,
                &mut out.mods,
                conf,
            )
            .is_err()
            {
                return Err(());
            }
        }
        out.qual
            .push(if c + 33 < 126 { (c + 33) as u8 } else { 126 });
        if want_mapq_char {
            out.mapq_chars.push(mapq_ch);
        }
        if want_qpos {
            out.qpos.push(e.qpos);
        }
        if want_qpos5 {
            out.keep.push(j as u32);
        }
        if let Some(cache_vec) = cache.as_deref_mut() {
            if !plp.data(e.node).cached {
                fill_read_cache(plp, e.node, cache_vec, conf, h0);
            }
            out.keep_nodes.push(e.node);
        }
        cnt += 1;
    }
    Ok(cnt)
}

fn mpileup(
    conf: Conf,
    fai: Option<Faidx>,
    files: &[String],
    idx: Option<&[String]>,
    reference: Option<std::path::PathBuf>,
    filter: Option<String>,
) -> Result<u8> {
    if files.is_empty() {
        eprintln!("[mpileup] no input file/data given");
        return Ok(1);
    }
    let n = files.len();
    // With BAQ (or `-C`) against a reference, the extra threads run BAQ (`Reader::fill`) and
    // each input inflates on its own reader thread; otherwise they inflate.
    let baq_workers = if fai.is_some() && (conf.flag & REALN != 0 || conf.cap_q > 10) {
        conf.extra_threads
    } else {
        0
    };
    let threads = if baq_workers > 0 {
        0
    } else {
        conf.extra_threads.saturating_sub(n.saturating_sub(1)) / n
    };
    let mut opts = InputOpts {
        reference,
        threads,
        decode_md: false,
        shared_reference: false,
        filter,
    };
    let mut inputs: Vec<Input> = Vec::with_capacity(n);
    let mut samples = Samples::default();
    let (mut tid0, mut beg0, mut end0) = (0i32, 0i64, i64::MAX);
    for (i, f) in files.iter().enumerate() {
        let index = idx.map(|v| v[i].as_str());
        // `-f` is loaded for the first CRAM only; the files after it share its reference
        // (`CRAM_OPT_SHARED_REF`), so `sanitise_SQ_lines` runs once.
        opts.shared_reference = i > 0 && inputs[0].format == samx_core::io::Format::Cram;
        let mut inp = match Input::open_logged(f, index, conf.reg.is_some(), &opts) {
            Ok(x) => x,
            Err(OpenError::Open(m)) => {
                eprintln!("[mpileup] failed to open {f}: {m}");
                return Ok(1);
            }
            Err(OpenError::Header) => {
                eprintln!("[mpileup] fail to read the header of {f}");
                return Ok(1);
            }
            Err(OpenError::Index) => {
                eprintln!("[mpileup] fail to load index for {f}");
                return Ok(1);
            }
        };
        if let Some(reg) = &conf.reg {
            let itr: Option<Itr> = region::parse(reg, &inp.header)
                .ok()
                .and_then(|r| inp.query_region(&r));
            let Some(itr) = itr else {
                eprintln!("[E::mpileup] fail to parse region '{reg}' with {f}");
                return Ok(1);
            };
            if i == 0 {
                (tid0, beg0, end0) = (itr.tid, itr.beg, itr.end);
            }
        } else if i == 0 {
            inp.stream_all();
        } else {
            inp.stream_all_as(&inputs[0].header);
        }
        samples.add(f, (conf.flag & IGNORE_RG == 0).then(|| inp.header.text()));
        inputs.push(inp);
    }
    eprintln!(
        "[mpileup] {} samples in {} input files",
        samples.sm.len(),
        n
    );
    let h0 = inputs[0].header.clone();
    let w: Box<dyn Write> = match &conf.output {
        Some(p) => match samx_core::io::create_file(p) {
            Ok(f) => Box::new(f),
            Err(e) => {
                eprintln!(
                    "[mpileup] failed to write to {p}: {}",
                    samx_core::sort::errno_text(&e)
                );
                return Ok(1);
            }
        },
        None => Box::new(io::stdout()),
    };
    let mut out = Out {
        w: Box::new(BufWriter::with_capacity(1 << 17, w)),
        buf: Vec::with_capacity(1 << 17),
        seq: Vec::new(),
        qual: Vec::new(),
        ins: Vec::new(),
        mods: Vec::new(),
        keep: Vec::new(),
        keep_nodes: Vec::new(),
        mapq_chars: Vec::new(),
        qpos: Vec::new(),
    };
    let has_static_cache = (conf.flag & STATIC_FIELDS) != 0 || conf.aux.is_some();
    let mut caches: Vec<Vec<ReadCache>> = if has_static_cache {
        (0..n).map(|_| Vec::new()).collect()
    } else {
        Vec::new()
    };
    let mut refs = Refs {
        fai,
        slots: Vec::new(),
    };
    let mut iter: Mplp<Cd> = Mplp::new(n);
    if conf.flag & SMART_OVERLAPS != 0 {
        iter.init_overlaps();
    }
    let max_depth = if conf.max_depth == 0 {
        eprintln!("[mpileup] Max depth set to maximum value ({})", i32::MAX);
        i32::MAX
    } else {
        // C `int` product (it wraps).
        if conf.max_depth.wrapping_mul(n as i32) > 1 << 20 {
            eprintln!("[mpileup] Combined max depth is above 1M. Potential memory hog!");
        }
        conf.max_depth
    };
    iter.set_maxcnt(max_depth);
    if baq_workers > 0 {
        for inp in &mut inputs {
            inp.hold_logs();
        }
    }
    let mut reader = Reader {
        conf: &conf,
        inputs,
        h0: &h0,
        baqs: (0..=baq_workers).map(|_| Baq::default()).collect(),
        queues: (0..n).map(|_| Queue::default()).collect(),
        realn_flag: if conf.flag & REDO_BAQ != 0 { 7 } else { 3 },
        indexed: conf.reg.is_some(),
        n0: h0.parsed().reference_sequences().len() as i32,
    };
    let nref = h0.parsed().reference_sequences().len() as i32;
    let has_reg = conf.reg.is_some();
    let mut last_tid: i32 = -1;
    let mut last_pos: i64 = -1;
    let mut one_seq = false;
    let mut cur_ref: Option<Rc<Vec<u8>>> = None;
    let mut ref_tid: i32 = -1;
    let plain = conf.flag & PRINT_MODS == 0;
    let extra = extra_cols(&conf);
    let flush = |out: &mut Out| -> bool {
        let ok = out.w.write_all(&out.buf).is_ok();
        out.buf.clear();
        ok
    };
    let write_fail = || {
        eprintln!("Failed to write pileup data.");
        Ok(1)
    };
    let mut tid: i32 = 0;
    loop {
        let r = iter.auto(|i, b| reader.read(&mut refs, i, b));
        let (t, pos) = match r {
            Ok(Some(p)) => p,
            Ok(None) => break,
            Err(e) => {
                if let samx_core::pileup::PlpError::Unsorted(m) = &e {
                    eprintln!("[E::bam_plp_push] {m}");
                }
                if !flush(&mut out) {
                    return write_fail();
                }
                let _ = out.w.flush();
                eprintln!("samtools mpileup: error reading from input file");
                return Ok(1);
            }
        };
        tid = t;
        one_seq = true;
        if has_reg && (pos < beg0 || pos >= end0) {
            continue;
        }
        if pos >= tid2len(&h0, tid) {
            continue;
        }
        if conf.all != 0 {
            while tid > last_tid {
                if last_tid >= 0 && !has_reg {
                    let len = tid2len(&h0, last_tid);
                    let name = tid2name(&h0, last_tid).unwrap_or_default();
                    loop {
                        last_pos += 1;
                        if last_pos >= len {
                            break;
                        }
                        if let Some(bed) = &conf.bed
                            && !bed.overlaps(name, last_pos, last_pos + 1)
                        {
                            continue;
                        }
                        let rf = refs.get(Some(name));
                        print_empty(
                            &mut out.buf,
                            &conf,
                            name,
                            last_pos,
                            n,
                            rf.as_deref().map(|v| &v[..]),
                        );
                        if out.buf.len() >= 1 << 16 && !flush(&mut out) {
                            return write_fail();
                        }
                    }
                }
                last_tid += 1;
                last_pos = -1;
                if conf.all < 2 {
                    break;
                }
            }
        }
        last_tid = tid;
        let name = tid2name(&h0, tid).unwrap_or_default();
        if conf.all != 0 {
            if ref_tid != tid {
                cur_ref = refs.get(Some(name));
                ref_tid = tid;
            }
            loop {
                last_pos += 1;
                if last_pos >= pos {
                    break;
                }
                if has_reg && last_pos < beg0 {
                    continue;
                }
                if let Some(bed) = &conf.bed
                    && !bed.overlaps(name, last_pos, last_pos + 1)
                {
                    continue;
                }
                print_empty(
                    &mut out.buf,
                    &conf,
                    name,
                    last_pos,
                    n,
                    cur_ref.as_deref().map(|v| &v[..]),
                );
                if out.buf.len() >= 1 << 16 && !flush(&mut out) {
                    return write_fail();
                }
            }
            last_pos = pos;
        }
        if let Some(bed) = &conf.bed
            && tid >= 0
            && !bed.overlaps(name, pos, pos + 1)
        {
            continue;
        }
        if ref_tid != tid {
            cur_ref = refs.get(Some(name));
            ref_tid = tid;
        }
        let rf = cur_ref.as_deref().map(|v| &v[..]);
        // The reference base as a 4-bit code (16: no reference, matches no base).
        let rb: u8 = match rf {
            Some(r) if pos < r.len() as i64 => SEQ_NT16_TABLE[r[pos as usize] as usize],
            Some(_) => 15,
            None => 16,
        };
        let buf = &mut out.buf;
        buf.extend_from_slice(name);
        buf.push(b'\t');
        kputw(pos + 1, buf);
        buf.push(b'\t');
        buf.push(ref_base(rf, pos));
        for i in 0..n {
            out.seq.clear();
            out.qual.clear();
            out.keep.clear();
            out.keep_nodes.clear();
            out.mapq_chars.clear();
            out.qpos.clear();
            let active = iter.active(i);
            let plp = &mut iter.iters[i];
            let n_plp = if active { plp.entries().len() } else { 0 };
            let cache_i = has_static_cache.then(|| &mut caches[i]);
            let cnt = match column_bases(
                &mut out, plp, n_plp, &conf, plain, rb, pos, rf, cache_i, &h0,
            ) {
                Ok(c) => c,
                Err(()) => {
                    if !flush(&mut out) {
                        return write_fail();
                    }
                    let _ = out.w.flush();
                    return Ok(1);
                }
            };
            let buf = &mut out.buf;
            buf.push(b'\t');
            kputw(cnt, buf);
            buf.push(b'\t');
            if n_plp == 0 {
                buf.extend_from_slice(b"*\t*");
                for _ in 0..extra {
                    buf.extend_from_slice(b"\t*");
                }
                continue;
            }
            if out.seq.is_empty() {
                buf.push(b'*');
            } else {
                buf.extend_from_slice(&out.seq);
            }
            buf.push(b'\t');
            if out.qual.is_empty() {
                buf.push(b'*');
            } else {
                buf.extend_from_slice(&out.qual);
            }
            if extra > 0 {
                if conf.flag & PRINT_MAPQ_CHAR != 0 {
                    buf.push(b'\t');
                    if out.mapq_chars.is_empty() {
                        buf.push(b'*');
                    } else {
                        buf.extend_from_slice(&out.mapq_chars);
                    }
                }
                if conf.flag & PRINT_QPOS != 0 {
                    buf.push(b'\t');
                    if out.qpos.is_empty() {
                        buf.push(b'*');
                    } else {
                        buf.reserve(out.qpos.len() * 4);
                        for (k, &q) in out.qpos.iter().enumerate() {
                            if k > 0 {
                                buf.push(b',');
                            }
                            kputw(i64::from(q) + 1, buf);
                        }
                    }
                }
                let mut col_idx = 0usize;
                if has_static_cache {
                    let cache_slice = caches[i].as_slice();
                    let keep_nodes = &out.keep_nodes[..];
                    let mut f = PRINT_QNAME;
                    while f <= PRINT_ENDPOS {
                        if f & STATIC_FIELDS != 0 && conf.flag & f != 0 {
                            cached_field_col(buf, keep_nodes, cache_slice, col_idx, b',');
                            col_idx += 1;
                        }
                        f <<= 1;
                    }
                }
                if conf.flag & PRINT_QPOS5 != 0 {
                    let entries = &plp.entries()[..n_plp];
                    let plp = &*plp;
                    let keep = &out.keep[..];
                    field_col(buf, keep, entries, plp, Some(b','), |e, b, buf| {
                        let p5 = if b.is_rev() {
                            b.l_qseq() as i64 - i64::from(e.qpos) + i64::from(e.is_del)
                        } else {
                            i64::from(e.qpos) + 1
                        };
                        kputw(i64::from(p5 as i32), buf);
                    });
                }
                if let Some(tags) = &conf.aux {
                    let cache_slice = caches[i].as_slice();
                    let keep_nodes = &out.keep_nodes[..];
                    for _ in tags {
                        cached_field_col(buf, keep_nodes, cache_slice, col_idx, conf.sep);
                        col_idx += 1;
                    }
                }
            }
        }
        out.buf.push(b'\n');
        if out.buf.len() >= 1 << 16 && !flush(&mut out) {
            return write_fail();
        }
    }
    let _ = tid;
    if conf.all != 0 {
        if last_tid < 0 && has_reg && conf.all > 1 {
            last_tid = tid0;
            last_pos = beg0 - 1;
        } else if last_tid < 0 && !one_seq && conf.all > 1 {
            last_tid = 0;
        }
        while last_tid >= 0 && last_tid < nref {
            let name = tid2name(&h0, last_tid).unwrap_or_default();
            let rf = refs.get(Some(name));
            let len = tid2len(&h0, last_tid);
            loop {
                last_pos += 1;
                if last_pos >= len || last_pos >= end0 {
                    break;
                }
                if let Some(bed) = &conf.bed
                    && !bed.overlaps(name, last_pos, last_pos + 1)
                {
                    continue;
                }
                print_empty(
                    &mut out.buf,
                    &conf,
                    name,
                    last_pos,
                    n,
                    rf.as_deref().map(|v| &v[..]),
                );
                if out.buf.len() >= 1 << 16 && !flush(&mut out) {
                    return write_fail();
                }
            }
            last_tid += 1;
            last_pos = -1;
            if conf.all < 2 || has_reg {
                break;
            }
        }
    }
    if !flush(&mut out) || out.w.flush().is_err() {
        return write_fail();
    }
    Ok(0)
}
