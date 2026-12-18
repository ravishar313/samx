//! `samtools view` option handling (`main_samview`'s getopt loop) and output-format selection.

use std::collections::HashSet;

use super::bed::Bed;
use super::expr;
use super::getopt::{self, Ev, code};
use super::util;
use crate::cmd::htsopts::{self, OutFmt, Written};
use samx_core::fastq::Kind as FastxKind;

/// Exit status after the diagnostic has already been printed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Exit(pub u8);

pub const PROGRAM: &str = "samtools view";

pub fn error(msg: impl std::fmt::Display) {
    eprintln!("{PROGRAM}: {msg}");
}

pub fn error_io(msg: impl std::fmt::Display, e: &std::io::Error) {
    eprintln!("{PROGRAM}: {msg}: {}", errno_text(e));
}

/// C `strerror` style text for an I/O error (Rust appends " (os error N)").
pub fn errno_text(e: &std::io::Error) -> String {
    samx_core::hts_log::errno_text(e)
}

/// Global (`sam_global_args`) options.
#[derive(Default, Debug)]
pub struct Global {
    /// `-O`: the explicit output format.
    pub out_format: Option<OutFmt>,
    /// `--output-fmt-option` / `-O fmt,opt` list, in order.
    pub out_opts: Vec<(String, String)>,
    /// `--input-fmt-option` list, in order.
    pub in_opts: Vec<(String, String)>,
    pub reference: Option<String>,
    pub nthreads: i32,
    /// `-@` was given; without it samx picks [`samx_core::threads::default_extra`].
    pub threads_given: bool,
    pub write_index: bool,
    /// `--output-fmt-option reuse-blocks=1` (samx only, off by default): copy BGZF blocks whose
    /// records are all kept straight to the output on BAM to BAM conversion.
    pub reuse_blocks: bool,
}

impl Global {
    /// Extra threads to use: `-@` as given, else the default (speed only, same output).
    pub fn threads(&self) -> i32 {
        if self.threads_given {
            self.nthreads
        } else {
            samx_core::threads::default_extra() as i32
        }
    }
}

pub struct Settings {
    pub rghash: Option<HashSet<Vec<u8>>>,
    pub rghash_discard: bool,
    pub rnhash: Option<HashSet<Vec<u8>>>,
    pub rnhash_discard: bool,
    pub tvhash: Option<HashSet<Vec<u8>>>,
    pub tag: Option<[u8; 2]>,
    pub min_mapq: i32,
    pub min_qlen: i32,
    pub flag_on: i32,
    pub flag_off: i32,
    pub flag_anyon: i32,
    pub flag_alloff: i32,
    pub remove_b: bool,
    pub subsam_seed: u32,
    pub subsam_seed_auto: bool,
    pub subsam_frac: f64,
    pub library: Option<Vec<u8>>,
    pub bed: Option<Bed>,
    pub multi_region: bool,
    pub filter: Option<expr::Filter>,
    pub remove_flag: i32,
    pub add_flag: i32,
    pub unmap: bool,
    pub remove_tag: Option<HashSet<[u8; 2]>>,
    pub keep_tag: Option<HashSet<[u8; 2]>>,
    pub fn_in: String,
    pub fn_out: Option<String>,
    pub fn_un_out: Option<String>,
    pub fn_fai: Option<String>,
    pub fn_counts: Option<String>,
    pub is_count: bool,
    pub fetch_pairs: bool,
    /// `-z` fix flags (`bam_sanitize_options`); 0 when off.
    pub sanitize: u32,
    pub exclude_no_rg: bool,
    pub remove_ur: bool,
    pub is_header: bool,
    pub is_header_only: bool,
    pub no_pg: bool,
    pub has_index_file: bool,
    pub compress_level: i32,
    /// `-b` / `-C`.
    pub out_format: Option<char>,
    pub ga: Global,
    /// Positional arguments: input, then regions (or index then regions with `-X`).
    pub positional: Vec<String>,
}

impl Settings {
    fn new() -> Self {
        Settings {
            rghash: None,
            rghash_discard: false,
            rnhash: None,
            rnhash_discard: false,
            tvhash: None,
            tag: None,
            min_mapq: 0,
            min_qlen: 0,
            flag_on: 0,
            flag_off: 0,
            flag_anyon: 0,
            flag_alloff: 0,
            remove_b: false,
            subsam_seed: 0,
            subsam_seed_auto: true,
            subsam_frac: -1.0,
            library: None,
            bed: None,
            multi_region: false,
            filter: None,
            remove_flag: 0,
            add_flag: 0,
            unmap: false,
            remove_tag: None,
            keep_tag: None,
            fn_in: "-".to_string(),
            fn_out: None,
            fn_un_out: None,
            fn_fai: None,
            fn_counts: None,
            is_count: false,
            fetch_pairs: false,
            sanitize: 0,
            exclude_no_rg: false,
            remove_ur: false,
            is_header: false,
            is_header_only: false,
            no_pg: false,
            has_index_file: false,
            compress_level: -1,
            out_format: None,
            ga: Global::default(),
            positional: Vec::new(),
        }
    }
}

const USAGE: &str = "
Usage: samtools view [options] <in.bam>|<in.sam>|<in.cram> [region ...]

Output options:
  -b, --bam                  Output BAM
  -C, --cram                 Output CRAM (requires -T)
  -1, --fast                 Use fast BAM compression (and default to --bam)
  -u, --uncompressed         Uncompressed BAM output (and default to --bam)
  -h, --with-header          Include header in SAM output
  -H, --header-only          Print SAM header only (no alignments)
      --no-header            Print SAM alignment records only [default]
  -c, --count                Print only the count of matching records
      --save-counts FILE     Write counts of passed/failed records to FILE
  -o, --output FILE          Write output to FILE [standard output]
  -U, --unoutput FILE, --output-unselected FILE
                             Output reads not selected by filters to FILE
  -p, --unmap                Set flag to UNMAP on reads not selected
                             then write to output file.
  -P, --fetch-pairs          Retrieve complete pairs even when outside of region
      --remove-ur            Remove the UR tags from SQ header lines.

Input options:
  -t, --fai-reference FILE   FILE listing reference names and lengths
  -M, --use-index            Use index and multi-region iterator for regions
      --region[s]-file FILE  Use index to include only reads overlapping FILE
  -X, --customized-index     Expect extra index file argument after <in.bam>

Filtering options (Only include in output reads that...):
  -L, --target[s]-file FILE  ...overlap (BED) regions in FILE
  -N, --qname-file [^]FILE   ...whose read name is listed in FILE (\"^\" negates)
  -r, --read-group STR       ...are in read group STR or in no read group
  -R, --read-group-file [^]FILE
                             ...are in a read group listed in FILE or in none
  -n, --exclude-no-read_group
                             ...have a read group, exclude those that have not
  -d, --tag STR1[:STR2]      ...have a tag STR1 (with associated value STR2)
  -D, --tag-file STR:FILE    ...have a tag STR whose value is listed in FILE
  -q, --min-MQ INT           ...have mapping quality >= INT
  -l, --library STR          ...are in library STR
  -m, --min-qlen INT         ...cover >= INT query bases (as measured via CIGAR)
  -e, --expr STR             ...match the filter expression STR
  -f, --require-flags FLAG   ...have all of the FLAGs present
  -F, --excl[ude]-flags FLAG ...have none of the FLAGs present
      --rf, --incl-flags, --include-flags FLAG
                             ...have some of the FLAGs present
  -G FLAG                    EXCLUDE reads with all of the FLAGs present
      --subsample FLOAT      Keep only FLOAT fraction of templates/read pairs
      --subsample-seed INT|auto
                             Seed used to influence WHICH reads are kept in
                             subsampling.  \"auto\" derives the seed from a
                             hash of the input header [auto]
  -s INT.FRAC                Same as --subsample 0.FRAC --subsample-seed INT
                             (INT may be \"auto\")

Processing options:
      --add-flags FLAG       Add FLAGs to reads
      --remove-flags FLAG    Remove FLAGs from reads
  -x, --remove-tag STR
               Comma-separated read tags to strip (repeatable) [null]
      --keep-tag STR
               Comma-separated read tags to preserve (repeatable) [null].
               Equivalent to \"-x ^STR\"
  -B, --remove-B             Collapse the backward CIGAR operation
  -z, --sanitize FLAGS       Perform sanitity checking and fixing on records.
                             FLAGS is comma separated (see manual). [off]

General options:
  -?, --help   Print long help, including note about region specification
  -S           Ignored (input format is auto-detected)
      --no-PG  Do not add a PG line
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
  -O, --output-fmt FORMAT[,OPT[=VAL]]...
               Specify output format (SAM, BAM, CRAM)
      --output-fmt-option OPT[=VAL]
               Specify a single output file format option in the form
               of OPTION or OPTION=VALUE
  -T, --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --write-index
               Automatically index the output files [off]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

";

const LONG_NOTES: &str = "Notes:

1. This command now auto-detects the input format (BAM/CRAM/SAM).
   Further control over the CRAM format can be specified by using the
   --output-fmt-option, e.g. to specify the number of sequences per slice
   and to use avoid reference based compression:

\tsamtools view -C --output-fmt-option seqs_per_slice=5000 \\
\t   --output-fmt-option no_ref -o out.cram in.bam

   Options can also be specified as a comma separated list within the
   --output-fmt value too.  For example this is equivalent to the above

\tsamtools view --output-fmt cram,seqs_per_slice=5000,no_ref \\
\t   -o out.cram in.bam

2. The file supplied with `-t' is SPACE/TAB delimited with the first
   two fields of each line consisting of the reference name and the
   corresponding sequence length. The `.fai' file generated by\x20
   `samtools faidx' is suitable for use as this file. This may be an
   empty file if reads are unaligned.

3. SAM->BAM conversion:  samtools view -bT ref.fa in.sam.gz

4. BAM->SAM conversion:  samtools view -h in.bam

5. A region should be presented in one of the following formats:
   `chr1', `chr2:1,000' and `chr3:1000-2,000'. When a region is
   specified, the input alignment file must be a sorted and indexed
   alignment (BAM/CRAM) file.

6. Option `-u' is preferred over `-b' when the output is piped to
   another samtools command.

7. Option `-M`/`--use-index` causes overlaps with `-L` BED file regions and
   command-line region arguments to be computed using the multi-region iterator
   and an index. This increases speed, omits duplicates, and outputs the reads
   as they are ordered in the input SAM/BAM/CRAM file.

8. Options `-L`/`--target[s]-file` and `--region[s]-file` may not be used
   together. `--region[s]-file FILE` is simply equivalent to `-M -L FILE`,
   so using both causes one of the specified BED files to be ignored.

";

fn usage_error() -> Exit {
    eprint!("{USAGE}");
    Exit(1)
}

fn usage_help() -> Exit {
    // Ignore write errors (e.g. `samx view -? | head`); print! would panic.
    let _ = std::io::Write::write_all(
        &mut std::io::stdout(),
        format!("{USAGE}{LONG_NOTES}").as_bytes(),
    );
    Exit(0)
}

/// Read whitespace-separated tokens (`fscanf("%1023s")`).
fn read_tokens(path: &str, set: &mut HashSet<Vec<u8>>) -> Result<(), std::io::Error> {
    let data = samx_core::io::read_file(path)?;
    for tok in data
        .split(|b| matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r'))
        .filter(|t| !t.is_empty())
    {
        for chunk in tok.chunks(1023) {
            set.insert(chunk.to_vec());
        }
    }
    Ok(())
}

/// samtools `parse_aux_list`. Returns false on a malformed list.
fn parse_aux_list(set: &mut Option<HashSet<[u8; 2]>>, arg: &str) -> bool {
    let h = set.get_or_insert_with(HashSet::new);
    let mut s = arg.as_bytes();
    while s.len() >= 2 {
        h.insert([s[0], s[1]]);
        s = &s[2..];
        if s.first() == Some(&b',') {
            s = &s[1..];
        } else if !s.is_empty() {
            break;
        }
    }
    if !s.is_empty() {
        eprintln!(
            "main_samview: Error parsing option, auxiliary tags should be exactly two characters long."
        );
        *set = None;
        return false;
    }
    true
}

/// htslib `hts_opt_add` validation for the options a view output can meet.
fn add_fmt_option(opts: &mut Vec<(String, String)>, arg: &str) -> bool {
    super::super::htsopts::add_fmt_option(opts, arg)
}

/// `--output-fmt-option` / `-O fmt,opt` item: samx's own `reuse-blocks` (also `reuse_blocks`),
/// else htslib's `hts_opt_add` validation. `reuse-blocks` is not an htslib option, so it is
/// never kept in `out_opts`.
fn add_out_fmt_option(g: &mut Global, arg: &str) -> bool {
    let (name, val) = match arg.split_once('=') {
        Some((n, v)) => (n, Some(v)),
        None => (arg, None),
    };
    let lname = name.to_ascii_lowercase().replace('-', "_");
    let cased = name == name.to_ascii_lowercase() || name == name.to_ascii_uppercase();
    if lname != "reuse_blocks" || !cased {
        return add_fmt_option(&mut g.out_opts, arg);
    }
    match val {
        None | Some("1") => g.reuse_blocks = true,
        Some("0") => g.reuse_blocks = false,
        Some(_) => {
            eprintln!("[E::hts_opt_add] Invalid value for option '{name}'");
            return false;
        }
    }
    true
}

/// htslib `hts_parse_format`: `fmt[,opt[=val]]...`.
fn parse_out_format(g: &mut Global, s: &str) -> bool {
    let (kw, rest) = match s.find(',') {
        Some(p) => (&s[..p], &s[p..]),
        None => (s, ""),
    };
    // scan_keyword keeps at most 8 characters, lower-cased.
    let kw: String = kw.chars().take(8).collect::<String>().to_ascii_lowercase();
    let fmt = match kw.as_str() {
        "sam" => OutFmt::Sam { bgzf: false },
        "sam.gz" => OutFmt::Sam { bgzf: true },
        "bam" => OutFmt::Bam,
        "cram" => OutFmt::Cram,
        "fastq" | "fq" | "fastq.gz" | "fq.gz" => OutFmt::Fastx(FastxKind::Fastq),
        "fasta" | "fa" | "fasta.gz" | "fa.gz" => OutFmt::Fastx(FastxKind::Fasta),
        _ => return false,
    };
    g.out_format = Some(fmt);
    for part in rest.split(',').filter(|p| !p.is_empty()) {
        if !add_out_fmt_option(g, part) {
            return false;
        }
    }
    true
}

fn global_post(g: &mut Global) {
    // SAM with a compression level implies bgzf-compressed SAM.
    if let Some(OutFmt::Sam { bgzf }) = &mut g.out_format
        && g.out_opts.iter().any(|(n, _)| n == "level")
    {
        *bgzf = true;
    }
}

/// Parse the command line. `Err(Exit)` means a diagnostic was printed and the process should
/// exit with that status.
pub fn parse(args: &[String]) -> Result<Settings, Exit> {
    let parsed = getopt::parse(args);
    let mut s = Settings::new();

    for ev in &parsed.events {
        let (c, arg) = match ev {
            Ev::Opt(c, a) => (*c, a.as_deref()),
            Ev::Bad { optopt, word } => {
                if *optopt == Some('?') {
                    return Err(usage_help());
                }
                if let Some(ch) = optopt {
                    error(format!("invalid option -- '{ch}'"));
                } else if let Some(w) = word {
                    error(format!("unrecognised option '{w}'"));
                }
                return Err(usage_error());
            }
        };
        let optarg = arg.unwrap_or("");
        let ch = char::from_u32(c).filter(|_| c < 256).unwrap_or('\0');
        match c {
            _ if ch == 's' => {
                let mut ret = false;
                let ob = optarg.as_bytes();
                if ob.len() >= 5 && ob[..4].eq_ignore_ascii_case(b"auto") && ob[4] == b'.' {
                    s.subsam_seed = 0;
                    s.subsam_seed_auto = true;
                    let (v, used) = util::strtod(&ob[4..]);
                    s.subsam_frac = v;
                    if 4 + used != ob.len() {
                        ret = true;
                    }
                } else {
                    let (v, used, _) = util::strtol(ob, 10);
                    s.subsam_seed = v as u32;
                    let tail = &ob[used..];
                    if tail.first() == Some(&b'.') {
                        let (f, fused) = util::strtod(tail);
                        s.subsam_frac = f;
                        if used + fused != ob.len() {
                            ret = true;
                        }
                    } else {
                        ret = true;
                    }
                    if !ret {
                        s.subsam_seed_auto = false;
                    }
                }
                if ret {
                    error(format!("Incorrect sampling argument \"{optarg}\""));
                    return Err(Exit(1));
                }
            }
            code::SUBSAMPLE => {
                let (v, used) = util::strtod(optarg.as_bytes());
                s.subsam_frac = v;
                // C: `*end || frac < 0 || frac > 1`, so NaN is accepted (and turns subsampling off).
                if used != optarg.len() || v < 0.0 || v > 1.0 {
                    error(format!("Incorrect sampling argument \"{optarg}\""));
                    return Err(Exit(0));
                }
            }
            code::SUBSAMPLE_SEED => {
                if optarg.eq_ignore_ascii_case("auto") {
                    s.subsam_seed = 0;
                    s.subsam_seed_auto = true;
                } else if let Some(v) = util::parse_long_value(optarg, 0) {
                    s.subsam_seed = v as u32;
                    s.subsam_seed_auto = false;
                } else {
                    error(format!("Incorrect seed argument \"{optarg}\""));
                    return Err(Exit(0));
                }
            }
            _ if ch == 'm' => match util::parse_int_value(optarg) {
                Some(v) => s.min_qlen = v,
                None => {
                    error(format!("Incorrect min_qlen \"{optarg}\""));
                    return Err(Exit(0));
                }
            },
            _ if ch == 'c' => s.is_count = true,
            code::SAVE_COUNTS => s.fn_counts = Some(optarg.to_string()),
            _ if ch == 'S' => {}
            _ if ch == 'b' => s.out_format = Some('b'),
            _ if ch == 'C' => s.out_format = Some('c'),
            _ if ch == 't' => s.fn_fai = Some(optarg.to_string()),
            _ if ch == 'h' => s.is_header = true,
            _ if ch == 'H' => s.is_header_only = true,
            code::NO_HEADER => {
                s.is_header = false;
                s.is_header_only = false;
            }
            _ if ch == 'o' => s.fn_out = Some(optarg.to_string()),
            _ if ch == 'U' => s.fn_un_out = Some(optarg.to_string()),
            _ if ch == 'X' => s.has_index_file = true,
            _ if ch == 'f' || ch == 'F' || ch == 'G' || c == code::RF => {
                let f = util::bam_str2flag(optarg);
                if f < 0 {
                    error(format!("Unknown flag '{optarg}'"));
                    return Err(Exit(1));
                }
                match (ch, c) {
                    ('f', _) => s.flag_on |= f,
                    ('F', _) => s.flag_off |= f,
                    ('G', _) => s.flag_alloff |= f,
                    _ => s.flag_anyon |= f,
                }
            }
            _ if ch == 'q' => match util::parse_int_value(optarg) {
                Some(v) => s.min_mapq = v,
                None => {
                    error(format!("Incorrect min_mapQ \"{optarg}\""));
                    return Err(Exit(0));
                }
            },
            _ if ch == 'u' => s.compress_level = 0,
            _ if ch == '1' => s.compress_level = 1,
            _ if ch == 'l' => s.library = Some(optarg.as_bytes().to_vec()),
            _ if ch == 'p' => s.unmap = true,
            _ if ch == 'P' => {
                s.fetch_pairs = true;
                s.multi_region = true;
            }
            _ if ch == 'z' => match crate::cmd::fixmate::sanitize::sanitize_options(optarg) {
                Ok(f) => s.sanitize = f,
                Err(m) => {
                    eprintln!("samtools sanitize: {m}");
                    return Err(Exit(1));
                }
            },
            _ if ch == 'L' || c == code::REGION_FILE => {
                if c == code::REGION_FILE {
                    s.multi_region = true;
                }
                match Bed::read(optarg) {
                    Ok(b) => s.bed = Some(b),
                    Err(e) => {
                        if e.to_string() == "bed parse error" {
                            error(format!("Could not read file \"{optarg}\""));
                        } else {
                            error_io(format!("Could not read file \"{optarg}\""), &e);
                        }
                        return Err(Exit(1));
                    }
                }
            }
            _ if ch == 'r' => {
                if s.rghash.is_none() {
                    s.rghash = Some(HashSet::new());
                } else if s.rghash_discard {
                    error(
                        "cannot mix include and exclude read-group files in the same command line",
                    );
                    return Err(Exit(1));
                }
                s.rghash_discard = false;
                s.rghash
                    .as_mut()
                    .expect("set above")
                    .insert(optarg.as_bytes().to_vec());
            }
            _ if ch == 'R' || ch == 'N' => {
                let (set, discard) = if ch == 'R' {
                    (&mut s.rghash, &mut s.rghash_discard)
                } else {
                    (&mut s.rnhash, &mut s.rnhash_discard)
                };
                let neg = optarg.starts_with('^');
                if set.is_none() {
                    *set = Some(HashSet::new());
                } else if (!*discard && neg) || (*discard && !neg) {
                    error(format!(
                        "cannot mix include and exclude read-{} files in the same command line",
                        if ch == 'R' { "group" } else { "name" }
                    ));
                    return Err(Exit(1));
                }
                *discard = neg;
                let fname = if neg { &optarg[1..] } else { optarg };
                if let Err(e) = read_tokens(fname, set.as_mut().expect("set above")) {
                    error_io(format!("failed to open \"{fname}\" for reading"), &e);
                    return Err(Exit(1));
                }
            }
            _ if ch == 'n' => s.exclude_no_rg = true,
            _ if ch == 'd' || ch == 'D' => {
                let ob = optarg.as_bytes();
                if ch == 'd' {
                    if ob.len() < 2 || (ob.len() > 2 && ob[2] != b':') {
                        error(format!("Invalid \"tag:value\" option: \"{optarg}\""));
                        return Err(Exit(1));
                    }
                } else if ob.len() < 4 || (ob[2] != b':' && ob[2] != b';') {
                    error(format!("Invalid \"tag:file\" option: \"{optarg}\""));
                    return Err(Exit(1));
                }
                if let Some(t) = s.tag {
                    if t[0] != ob[0] || t[1] != ob[1] {
                        error(format!(
                            "Different tag \"{}\" was specified before: \"{optarg}\"",
                            String::from_utf8_lossy(&t)
                        ));
                        return Err(Exit(1));
                    }
                } else {
                    s.tag = Some([ob[0], ob[1]]);
                }
                if ch == 'd' {
                    if ob.len() > 3 {
                        s.tvhash
                            .get_or_insert_with(HashSet::new)
                            .insert(ob[3..].to_vec());
                    }
                } else {
                    let set = s.tvhash.get_or_insert_with(HashSet::new);
                    let fname = &optarg[3..];
                    if let Err(e) = read_tokens(fname, set) {
                        error_io(format!("failed to open \"{fname}\" for reading"), &e);
                        return Err(Exit(1));
                    }
                }
            }
            code::HELP => return Err(usage_help()),
            _ if ch == 'B' => s.remove_b = true,
            _ if ch == 'M' => s.multi_region = true,
            code::NO_PG => s.no_pg = true,
            _ if ch == 'e' => match expr::Filter::compile(optarg) {
                Ok(f) => s.filter = Some(f),
                Err(e) => {
                    eprintln!("{e}");
                    error("Couldn't initialise filter");
                    return Err(Exit(1));
                }
            },
            code::REMOVE_FLAGS | code::ADD_FLAGS => {
                let f = util::bam_str2flag(optarg);
                if f < 0 {
                    error(format!("Unknown flag '{optarg}'"));
                    return Err(Exit(1));
                }
                if c == code::REMOVE_FLAGS {
                    s.remove_flag |= f;
                } else {
                    s.add_flag |= f;
                }
            }
            _ if ch == 'x' => {
                let ok = match optarg.strip_prefix('^') {
                    Some(rest) => parse_aux_list(&mut s.keep_tag, rest),
                    None => parse_aux_list(&mut s.remove_tag, optarg),
                };
                if !ok {
                    return Err(usage_error());
                }
            }
            code::KEEP_TAG => {
                if !parse_aux_list(&mut s.keep_tag, optarg) {
                    return Err(usage_error());
                }
            }
            code::REMOVE_UR => s.remove_ur = true,
            // Global options (parse_sam_global_opt).
            _ if ch == 'O' => {
                if !parse_out_format(&mut s.ga, optarg) {
                    return Err(usage_error());
                }
                global_post(&mut s.ga);
            }
            code::OUTPUT_FMT_OPTION => {
                if !add_out_fmt_option(&mut s.ga, optarg) {
                    return Err(usage_error());
                }
                global_post(&mut s.ga);
            }
            code::INPUT_FMT_OPTION => {
                if !add_fmt_option(&mut s.ga.in_opts, optarg) {
                    return Err(usage_error());
                }
            }
            _ if ch == 'T' => s.ga.reference = Some(optarg.to_string()),
            _ if ch == '@' => match util::parse_int_value(optarg) {
                Some(v) => {
                    s.ga.nthreads = v;
                    s.ga.threads_given = true;
                }
                None => {
                    eprintln!("Invalid threads value.");
                    return Err(usage_error());
                }
            },
            code::WRITE_INDEX => s.ga.write_index = true,
            code::VERBOSITY => {
                if let Some(n) = util::parse_int_value(optarg) {
                    samx_core::hts_log::set_verbosity(n);
                }
                if util::parse_int_value(optarg).is_none() {
                    eprintln!("Invalid verbosity value.");
                    return Err(usage_error());
                }
            }
            _ => return Err(usage_error()),
        }
    }

    if s.is_count && s.fetch_pairs {
        error("The options -P and -c cannot be combined\n");
        return Err(Exit(1));
    }
    if s.fn_fai.is_none()
        && let Some(r) = &s.ga.reference
    {
        s.fn_fai = Some(format!("{r}.fai"));
    }
    if s.is_header_only {
        s.is_header = true;
    }
    s.positional = parsed.positional;
    Ok(s)
}

/// How one output file is written.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutKind {
    Sam,
    SamGz,
    Bam,
    Cram,
    /// FASTQ or FASTA, BGZF-compressed when `true`.
    Fastx(FastxKind, bool),
}

#[derive(Clone, Copy, Debug)]
pub struct OutSpec {
    pub kind: OutKind,
    /// BGZF compression level, `None` = default.
    pub level: Option<u8>,
    /// Header is written even without `-h` (samtools' `out_mode[1] == 'b' || 'c'` or a
    /// non-SAM `-O`).
    pub header: bool,
}

/// Whether the `-u` warning applies to `path`: its extension asks for compression
/// (`z`, `fz`, `Fz`).
pub fn suffix_compressed(path: Option<&str>) -> bool {
    path.and_then(htsopts::mode_from_extension)
        .is_some_and(|m| m.ends_with('z'))
}

fn is_sam(path: Option<&str>) -> bool {
    path.is_some_and(|p| p.len() >= 4 && p.as_bytes()[p.len() - 4..].eq_ignore_ascii_case(b".sam"))
}

impl Settings {
    /// Output format for `path` (samtools' `out_mode` / `out_un_mode` logic plus the `-O`
    /// override applied by `hts_open_format`).
    pub fn out_spec(&self, path: Option<&str>) -> OutSpec {
        // out_mode: the extension's letters, then `-b`/`-C` over the first one (or BAM for
        // `-1`/`-u` without a known extension); `hts_open_format` then applies `-O`.
        let mut letters = path
            .and_then(htsopts::mode_from_extension)
            .unwrap_or("")
            .to_string();
        if let Some(of) = self.out_format {
            if letters.is_empty() {
                letters.push(of);
            } else {
                letters.replace_range(0..1, of.encode_utf8(&mut [0; 4]));
            }
        } else if self.compress_level >= 0 && letters.is_empty() && !is_sam(path) {
            letters.push('b');
        }
        let m1 = letters.chars().next();
        let kind = match htsopts::written_format(&letters, self.ga.out_format) {
            Written::Bam => OutKind::Bam,
            Written::Cram => OutKind::Cram,
            Written::Sam { bgzf: true } => OutKind::SamGz,
            Written::Sam { bgzf: false } => OutKind::Sam,
            Written::Fastx(k, z) => OutKind::Fastx(k, z),
        };
        let level_opt = self
            .ga
            .out_opts
            .iter()
            .rev()
            .find(|(n, _)| n == "level")
            .and_then(|(_, v)| v.parse::<i32>().ok());
        let level = level_opt
            .or(if self.compress_level >= 0 {
                Some(self.compress_level)
            } else {
                None
            })
            .filter(|l| *l >= 0)
            .map(|l| l.min(9) as u8);
        // `--write-index` writes the header too (`sam_hdr_write` before `auto_index`).
        let header = self.is_header
            || self.ga.write_index
            || matches!(m1, Some('b') | Some('c'))
            || matches!(self.ga.out_format, Some(f) if !matches!(f, OutFmt::Sam { .. }));
        OutSpec {
            kind,
            level,
            header,
        }
    }
}
