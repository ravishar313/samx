//! `samx fastq` / `samx fasta`: a port of samtools 1.25 `bam2fq` (`bam_fastq.c`).
//!
//! Records are read as raw BAM bytes (BAM straight from the BGZF stream, inflated on worker
//! threads; SAM and CRAM converted), grouped by read name as `bam2fq_mainloop` does (the best
//! copy of READ1, READ2 and other reads of each name) and written with htslib's FASTQ/FASTA
//! formatting ([`fmt`]). Index reads (`--i1/--i2`), `--no-sc` and every option of samtools 1.25
//! behave as there, quirks included (see the notes in [`Main`]).

mod fmt;
mod index;
mod input;
mod out;
mod rec;
mod sclip;

use std::collections::HashSet;
use std::io::{IsTerminal, Write};

use anyhow::Result;
use samx_core::header::Header;
use samx_core::sort::errno_text;
use samx_core::sort::record::{aux_get, aux2f, aux2i};

use super::htsopts::{self, Ev, Global, code};
use fmt::{AuxSel, Fmt};
use input::{InKind, RawIn, Source};
use out::{OpenCfg, Out, WriteErr};
use rec::*;

const DEFAULT_BARCODE_TAG: &[u8] = b"BC";
const DEFAULT_QUALITY_TAG: &[u8] = b"QT";

// Long-option codes (bam_fastq.c's `lopts`).
const OPT_I1: u32 = 1;
const OPT_I2: u32 = 2;
const OPT_IF: u32 = 3;
const OPT_NO_SC: u32 = 4;
const OPT_NO_SC_BKP: u32 = 5;
const OPT_SC_AUX: u32 = 6;
/// `LONGOPT('g')`
const OPT_RF: u32 = 'g' as u32 + 128;
/// `LONGOPT('U')`
const OPT_UMI_TAG: u32 = 'U' as u32 + 128;

const SHORT: &str = "0:1:2:o:f:F:G:niNOs:c:tT:v:@:d:D:U";

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, '-', '-', 0, '@')` + bam2fq's own long options.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, '?' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, code::REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("require-flags", true, 'f' as u32),
    ("excl-flags", true, 'F' as u32),
    ("exclude-flags", true, 'F' as u32),
    ("rf", true, OPT_RF),
    ("incl-flags", true, OPT_RF),
    ("include-flags", true, OPT_RF),
    ("i1", true, OPT_I1),
    ("I1", true, OPT_I1),
    ("i2", true, OPT_I2),
    ("I2", true, OPT_I2),
    ("if", true, OPT_IF),
    ("IF", true, OPT_IF),
    ("index-format", true, OPT_IF),
    ("barcode-tag", true, 'b' as u32),
    ("quality-tag", true, 'q' as u32),
    ("tag", true, 'd' as u32),
    ("tag-file", true, 'D' as u32),
    ("no-sc", false, OPT_NO_SC),
    ("no-sc-bkp", false, OPT_NO_SC_BKP),
    ("sc-aux", true, OPT_SC_AUX),
    ("UMI", false, 'U' as u32),
    ("UMI-tag", true, OPT_UMI_TAG),
];

/// `samtools fastq`.
pub fn run(args: &[String]) -> Result<u8> {
    Ok(main_bam2fq("fastq", args))
}

/// `samtools bam2fq` (an alias of `fastq`; the usage text names `bam2fq`).
pub fn run_bam2fq(args: &[String]) -> Result<u8> {
    Ok(main_bam2fq("bam2fq", args))
}

/// `samtools fasta`.
pub fn run_fasta(args: &[String]) -> Result<u8> {
    Ok(main_bam2fq("fasta", args))
}

/// `bam2fq_usage`
fn usage(command: &str) -> String {
    let fq = command.eq_ignore_ascii_case("fastq") || command.eq_ignore_ascii_case("bam2fq");
    let (kind, ext) = if fq { ("FASTQ", "fq") } else { ("FASTA", "fa") };
    let mut s = format!(
        "Usage: samtools {command} [options...] <in.bam>

Description:
Converts a SAM, BAM or CRAM to {kind} format.

Options:
  -0 FILE      write reads designated READ_OTHER to FILE
  -1 FILE      write reads designated READ1 to FILE
  -2 FILE      write reads designated READ2 to FILE
  -o FILE      write reads designated READ1 or READ2 to FILE
               note: if a singleton file is specified with -s, only
               paired reads will be written to the -1 and -2 files.
  -d, --tag TAG[:VAL]
               only include reads containing TAG, optionally with value VAL
  -D, --tag-file STR:FILE
               only include reads containing TAG, with a value listed in FILE
  -f, --require-flags INT
               only include reads with all  of the FLAGs in INT present [0]
  -F, --excl[ude]-flags INT
               only include reads with none of the FLAGs in INT present [0x900]
      --rf, --incl[ude]-flags INT
               only include reads with any  of the FLAGs in INT present [0]
  -G INT       only EXCLUDE reads with all  of the FLAGs in INT present [0]
  -n           don't append /1 and /2 to the read name
  -N           always append /1 and /2 to the read name
  --no-sc      Remove soft-clips from output
  --sc-aux TAG Tag with which to backup the removed soft-clip data [s0]
  --no-sc-bkp  Do not backup removed soft-clips as aux tags\n"
    );
    if fq {
        s.push_str("  -O           output quality in the OQ tag if present\n");
    }
    s.push_str(&format!(
        "  -s FILE      write singleton reads designated READ1 or READ2 to FILE
  -t           copy RG, BC and QT tags to the {kind} header line
  -T TAGLIST   copy arbitrary tags to the {kind} header line, '*' for all\n"
    ));
    if fq {
        s.push_str("  -v INT       default quality score if not given in file [1]\n");
    }
    s.push_str(
        "  -i           add Illumina Casava 1.8 format entry to header (eg 1:N:0:ATCACG)
  -U, --UMI     add UMI to read name
  --UMI-tag TAG-LIST
               the list of aux tags to search for UMI barcode [RX,OX]
  -c INT       compression level [0..9] to use when writing bgzf files [1]
  --i1 FILE    write first index reads to FILE
  --i2 FILE    write second index reads to FILE
  --barcode-tag TAG
               Barcode tag [BC]\n",
    );
    if fq {
        s.push_str("  --quality-tag TAG\n               Quality tag [QT]\n");
    }
    s.push_str(
        "  --index-format STR
               How to parse barcode and quality tags

      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]
      --verbosity INT
               Set level of verbosity

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.

The files will be automatically compressed if the file names have a .gz
or .bgzf extension.  The input to this program must be collated by name.
Run 'samtools collate' or 'samtools sort -n' to achieve this.

Reads are designated READ1 if FLAG READ1 is set and READ2 is not set.
Reads are designated READ2 if FLAG READ1 is not set and READ2 is set.
Otherwise reads are designated READ_OTHER (both flags set or both flags unset).
Run 'samtools flags' for more information on flag codes and meanings.

The index-format string describes how to parse the barcode and quality tags.
It is made up of 'i' or 'n' followed by a length or '*'.  For example:
   i14i8       The first 14 characters are index 1, the next 8 are index 2
   n8i14       Ignore the first 8 characters, and use the next 14 for index 1

If the tag contains a separator, then the numeric part can be replaced with
'*' to mean 'read until the separator or end of tag', for example:
   i*i*        Break the tag at the separator into index 1 and index 2
   n*i*        Ignore the left part of the tag until the separator,
               then use the second part of the tag as index 1\n",
    );
    s.push_str(&format!(
        "\nExamples:
To get just the paired reads in separate files, use:\n   \
samtools {command} -1 pair1.{ext} -2 pair2.{ext} -0 /dev/null -s /dev/null -n in.bam

To get all non-supplementary/secondary reads in a single file, redirect
the output:\n   \
samtools {command} in.bam > all_reads.{ext}\n"
    ));
    s
}

/// samtools' `print_error`: stdout (and samtools' own stdout file) is flushed first.
fn print_error(sub: &str, msg: &str) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools {sub}: {msg}");
}

fn usage_err(command: &str) -> u8 {
    let _ = std::io::stdout().flush();
    eprint!("{}", usage(command));
    1
}

/// `bam2fq_opts_t`
pub struct Opts {
    fnse: Option<String>,
    fnr: [Option<String>; 3],
    fn_input: String,
    has12: bool,
    use_oq: bool,
    copy_tags: bool,
    illumina_tag: bool,
    no_sc: bool,
    sc2aux: bool,
    flag_on: i32,
    flag_off: i32,
    flag_alloff: i32,
    flag_anyon: i32,
    ga: Global,
    fasta: bool,
    def_qual: i32,
    barcode_tag: Vec<u8>,
    quality_tag: Vec<u8>,
    index_file: [Option<String>; 2],
    index_format: Option<Vec<u8>>,
    extra_tags: Option<Vec<u8>>,
    compression_level: i32,
    filter_tag: Option<[u8; 2]>,
    filter_vals: Option<HashSet<Vec<u8>>>,
    scauxtag: Option<[u8; 2]>,
    umi: bool,
    umi_tag: Vec<u8>,
}

/// samtools' `parse_long_value(optarg, &v, 0)`: `strtol` base 0 consuming the whole string.
fn parse_long0(s: &str) -> Option<i64> {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let neg = match b.get(i) {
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
    let mut base = 10u32;
    if b.get(i) == Some(&b'0') {
        if matches!(b.get(i + 1), Some(b'x' | b'X'))
            && b.get(i + 2).is_some_and(|c| c.is_ascii_hexdigit())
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
    while let Some(d) = b.get(i).and_then(|&c| (c as char).to_digit(base)) {
        match v
            .checked_mul(base as u64)
            .and_then(|x| x.checked_add(d as u64))
        {
            Some(x) => v = x,
            None => overflow = true,
        }
        i += 1;
    }
    if i == start || i != b.len() {
        return None;
    }
    let limit = if neg { 1u64 << 63 } else { i64::MAX as u64 };
    if overflow || v > limit {
        return None;
    }
    Some(if neg {
        (v as i64).wrapping_neg()
    } else {
        v as i64
    })
}

/// `add_tag_file`: every line of `path` (without `\n` / `\r\n`) is a value.
fn read_tag_file(path: &str, vals: &mut HashSet<Vec<u8>>) -> bool {
    let data = match samx_core::io::read_file(path) {
        Ok(d) => d,
        Err(e) => {
            print_error(
                "fastq",
                &format!("failed to open \"{path}\" for reading: {}", errno_text(&e)),
            );
            return false;
        }
    };
    let mut rest = &data[..];
    while !rest.is_empty() {
        let (line, next) = match rest.iter().position(|&b| b == b'\n') {
            Some(p) => (&rest[..p], &rest[p + 1..]),
            None => (rest, &rest[rest.len()..]),
        };
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        let line = match line.iter().position(|&b| b == 0) {
            Some(p) => &line[..p],
            None => line,
        };
        vals.insert(line.to_vec());
        rest = next;
    }
    true
}

/// What parsing the command line decided.
pub enum Parsed {
    Run(Box<Opts>),
    /// Exit with this status (usage printed, or an error reported).
    Exit(u8),
}

/// `parse_opts`. With `fuzzing`, `-D` files are not read.
pub fn parse_opts(command: &str, args: &[String], fuzzing: bool) -> Parsed {
    let mut o = Opts {
        fnse: None,
        fnr: [None, None, None],
        fn_input: String::new(),
        has12: true,
        use_oq: false,
        copy_tags: false,
        illumina_tag: false,
        no_sc: false,
        sc2aux: true,
        flag_on: 0,
        flag_off: (BAM_FSECONDARY | BAM_FSUPPLEMENTARY) as i32,
        flag_alloff: 0,
        flag_anyon: 0,
        ga: Global::default(),
        fasta: command.eq_ignore_ascii_case("fasta"),
        def_qual: 1,
        barcode_tag: DEFAULT_BARCODE_TAG.to_vec(),
        quality_tag: DEFAULT_QUALITY_TAG.to_vec(),
        index_file: [None, None],
        index_format: None,
        extra_tags: None,
        compression_level: 1,
        filter_tag: None,
        filter_vals: None,
        scauxtag: None,
        umi: false,
        umi_tag: b"OX,RX".to_vec(),
    };
    let mut has12always = false;
    let parsed = htsopts::getopt(args, SHORT, LONG);
    let prg = if command.eq_ignore_ascii_case("fasta") {
        "fasta"
    } else {
        "fastq"
    };
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("{command}: {m}");
                return Parsed::Exit(usage_err(command));
            }
        };
        let flag_value = |o: &str| -> Option<i32> { parse_long0(o).map(|v| v as i32) };
        match c {
            _ if c == 'b' as u32 => o.barcode_tag = optarg.into_bytes(),
            _ if c == 'q' as u32 => o.quality_tag = optarg.into_bytes(),
            OPT_I1 => o.index_file[0] = Some(optarg),
            OPT_I2 => o.index_file[1] = Some(optarg),
            OPT_IF => o.index_format = Some(optarg.into_bytes()),
            _ if c == '0' as u32 => o.fnr[0] = Some(optarg),
            _ if c == '1' as u32 => o.fnr[1] = Some(optarg),
            _ if c == '2' as u32 => o.fnr[2] = Some(optarg),
            _ if c == 'o' as u32 => {
                o.fnr[1] = Some(optarg.clone());
                o.fnr[2] = Some(optarg);
            }
            _ if c == 'f' as u32 => match flag_value(&optarg) {
                Some(v) => o.flag_on |= v,
                None => {
                    print_error("fastq", &format!("invalid -f value \"{optarg}\""));
                    return Parsed::Exit(1);
                }
            },
            _ if c == 'F' as u32 => match flag_value(&optarg) {
                Some(v) => o.flag_off = v,
                None => {
                    print_error("fastq", &format!("invalid -F value \"{optarg}\""));
                    return Parsed::Exit(1);
                }
            },
            _ if c == 'G' as u32 => match flag_value(&optarg) {
                Some(v) => o.flag_alloff |= v,
                None => {
                    print_error("fastq", &format!("invalid -f value \"{optarg}\""));
                    return Parsed::Exit(1);
                }
            },
            OPT_RF => match flag_value(&optarg) {
                Some(v) => o.flag_anyon |= v,
                None => {
                    print_error("fastq", &format!("invalid -f value \"{optarg}\""));
                    return Parsed::Exit(1);
                }
            },
            _ if c == 'n' as u32 => o.has12 = false,
            _ if c == 'N' as u32 => has12always = true,
            _ if c == 'O' as u32 => o.use_oq = true,
            _ if c == 's' as u32 => o.fnse = Some(optarg),
            _ if c == 't' as u32 => o.copy_tags = true,
            _ if c == 'i' as u32 => o.illumina_tag = true,
            _ if c == 'U' as u32 => o.umi = true,
            OPT_UMI_TAG => o.umi_tag = optarg.into_bytes(),
            _ if c == 'c' as u32 => {
                // `char compression_level = atoi(optarg)`, then clamped.
                o.compression_level = (htsopts::atoi(&optarg) as i8 as i32).clamp(0, 9);
            }
            _ if c == 'T' as u32 => o.extra_tags = Some(optarg.into_bytes()),
            _ if c == 'v' as u32 => match htsopts::parse_int_value(&optarg) {
                Some(v) => o.def_qual = v,
                None => {
                    print_error("fastq", &format!("Invalid -v value: \"{optarg}\""));
                    return Parsed::Exit(1);
                }
            },
            _ if c == 'd' as u32 => {
                let b = optarg.as_bytes();
                if b.len() < 2 || (b.len() > 2 && b[2] != b':') {
                    print_error(
                        "fastq",
                        &format!("Invalid \"tag:value\" option: \"{optarg}\""),
                    );
                    return Parsed::Exit(1);
                }
                let tag = [b[0], b[1]];
                if o.filter_tag.is_some_and(|t| t != tag) {
                    print_error("fastq", "Different tag type specified to before");
                    return Parsed::Exit(1);
                }
                if b.len() >= 3 {
                    o.filter_vals
                        .get_or_insert_with(HashSet::new)
                        .insert(b[3..].to_vec());
                }
                o.filter_tag = Some(tag);
            }
            _ if c == 'D' as u32 => {
                let b = optarg.as_bytes();
                if b.len() < 4 || (b[2] != b':' && b[2] != b';') {
                    print_error(
                        "view",
                        &format!("Invalid \"tag:file\" option: \"{optarg}\""),
                    );
                    return Parsed::Exit(1);
                }
                let tag = [b[0], b[1]];
                if o.filter_tag.is_some_and(|t| t != tag) {
                    print_error("fastq", "Different tag type specified to before");
                    return Parsed::Exit(1);
                }
                // samtools creates the value set on the first value (`add_tag_value`): an empty
                // file leaves a filter that only needs the tag to be present.
                let mut vals = HashSet::new();
                if !fuzzing && !read_tag_file(&optarg[3..], &mut vals) {
                    return Parsed::Exit(1);
                }
                if !vals.is_empty() {
                    o.filter_vals.get_or_insert_with(HashSet::new).extend(vals);
                }
                o.filter_tag = Some(tag);
            }
            OPT_NO_SC => o.no_sc = true,
            OPT_NO_SC_BKP => o.sc2aux = false,
            OPT_SC_AUX => {
                let b = optarg.as_bytes();
                if b.len() != 2 {
                    print_error(prg, "Invalid backup tag");
                    return Parsed::Exit(1);
                }
                o.scauxtag = Some([b[0], b[1]]);
            }
            _ if c == '?' as u32 => return Parsed::Exit(usage_err(command)),
            _ => {
                if !o.ga.apply(c, &optarg) {
                    return Parsed::Exit(usage_err(command));
                }
            }
        }
    }

    if o.fnr[1].is_some() || o.fnr[2].is_some() {
        o.has12 = false;
    }
    if has12always {
        o.has12 = true;
    }

    let n_index = o
        .index_format
        .as_ref()
        .map_or(0, |f| f.iter().filter(|&&c| c == b'i').count());
    if n_index > 2 {
        let _ = std::io::stdout().flush();
        eprintln!("Invalid index format: more than 2 indexes");
        return Parsed::Exit(usage_err(command));
    }
    if o.index_file[1].is_some() && o.index_file[0].is_none() {
        let _ = std::io::stdout().flush();
        eprintln!("Index one specified, but index two not given");
        return Parsed::Exit(usage_err(command));
    }
    if o.illumina_tag && n_index == 0 {
        let _ = std::io::stdout().flush();
        eprintln!(
            "You must specify an index format (--index-format) with the Illumina Casava (-i) option"
        );
        return Parsed::Exit(usage_err(command));
    }
    if n_index == 0 && o.index_file[0].is_some() {
        let _ = std::io::stdout().flush();
        eprintln!("index_format not specified, but index file given");
        return Parsed::Exit(usage_err(command));
    }
    if o.def_qual < 0 || 93 < o.def_qual {
        let _ = std::io::stdout().flush();
        eprintln!(
            "Invalid -v default quality {}, allowed range 0 to 93",
            o.def_qual
        );
        return Parsed::Exit(usage_err(command));
    }
    let pos = &parsed.positional;
    if pos.is_empty() && !fuzzing && std::io::stdin().is_terminal() {
        let _ = write!(std::io::stdout(), "{}", usage(command));
        let _ = std::io::stdout().flush();
        return Parsed::Exit(0);
    }
    if pos.len() > 1 {
        let _ = std::io::stdout().flush();
        eprintln!("Too many arguments.");
        return Parsed::Exit(usage_err(command));
    }
    o.fn_input = pos.first().cloned().unwrap_or_else(|| "-".to_string());
    Parsed::Run(Box::new(o))
}

impl Opts {
    /// The `fastq_state` every output gets (`set_sam_opts`).
    fn fmt(&self) -> Fmt {
        let aux = match &self.extra_tags {
            Some(t) if t.first().is_none_or(|&c| c == b'*') => AuxSel::All,
            _ => {
                let mut list: Vec<u8> = Vec::new();
                if self.copy_tags {
                    list.extend_from_slice(b"RG,BC,QT");
                }
                if let Some(t) = &self.extra_tags {
                    if !list.is_empty() {
                        list.push(b',');
                    }
                    list.extend_from_slice(t);
                }
                if list.is_empty() {
                    AuxSel::Off
                } else {
                    fmt::parse_aux_list(Some(&list))
                }
            }
        };
        Fmt {
            nprefix: if self.fasta { b'>' } else { b'@' },
            rnum: self.has12,
            casava: self.illumina_tag,
            bc: fmt::tag2(&self.barcode_tag),
            umi: if self.umi {
                fmt::parse_umi_list(&self.umi_tag)
            } else {
                None
            },
            aux,
        }
    }

    /// Which aux data CRAM decoding keeps (`CRAM_OPT_REQUIRED_FIELDS` from `init_state`).
    fn cram_aux(&self) -> input::CramAux {
        let mut aux = self.use_oq
            || self.extra_tags.is_some()
            || self.index_file[0].is_some()
            || self.illumina_tag
            || self.copy_tags;
        let mut rg = false;
        if let Some(t) = self.filter_tag {
            if &t == b"RG" {
                rg = true;
            } else {
                aux = true;
            }
        }
        if aux {
            input::CramAux::All
        } else if rg {
            input::CramAux::RgOnly
        } else {
            input::CramAux::None
        }
    }
}

/// Why the main loop stopped.
#[derive(Debug)]
pub enum Fail {
    /// `sam_read1` failed (message from the reader, if any).
    Read(Option<String>),
    /// Writing or formatting failed.
    Write(Option<String>),
    /// `removesoftclips` failed.
    SoftClip,
}

/// The state of `bam2fq_mainloop` (`bam2fq_state_t` + the loop's locals).
///
/// Quirks kept from samtools: the current read name is a pointer into a record slot, so when
/// the best copy of a read moves to another slot and the freed slot is reused, the next record
/// is compared with itself (and joins the group) unless reading it had to grow the slot's
/// buffer; `best[]` is never reset between names, so stale entries keep their slots busy.
pub struct Main<'a> {
    o: &'a Opts,
    fmt: Fmt,
    outs: Vec<Out>,
    /// Output handle of READ_OTHER, READ1, READ2.
    fpr: [usize; 3],
    fpse: Option<usize>,
    fpi: [Option<usize>; 2],
    hstdout: Option<usize>,
    kind: InKind,
    slots: [Rec; 4],
    /// htslib's `m_data` per slot.
    cap: [usize; 4],
    n: usize,
    best: [Option<usize>; 3],
    score: [i32; 3],
    cur: Option<usize>,
    /// The slot holding the current name was reallocated: the name pointer is stale.
    cur_stale: bool,
    n_reads: i64,
    n_singletons: i64,
}

/// `kroundup32(x) + 32`
fn grow_cap(desired: usize) -> usize {
    desired.next_power_of_two() + 32
}

impl<'a> Main<'a> {
    pub fn new(o: &'a Opts, outs: Vec<Out>, routing: Routing, kind: InKind) -> Self {
        Self {
            o,
            fmt: o.fmt(),
            outs,
            fpr: routing.fpr,
            fpse: routing.fpse,
            fpi: routing.fpi,
            hstdout: routing.hstdout,
            kind,
            slots: Default::default(),
            cap: [0; 4],
            n: 0,
            best: [None; 3],
            score: [0; 3],
            cur: None,
            cur_stale: false,
            n_reads: 0,
            n_singletons: 0,
        }
    }

    /// Account for a record just read into slot `n` (`realloc_bam_data` growing `m_data`).
    fn slot_alloc(&mut self, n: usize) {
        let need = self.slots[n].mem_len();
        let mut cap = self.cap[n];
        if self.kind == InKind::Cram && need + 1024 < cap / 2 {
            // cram_to_bam frees an over-sized buffer before bam_set1 reallocates it.
            cap = 0;
        }
        if need > cap {
            self.cap[n] = grow_cap(need);
            if self.cur == Some(n) {
                self.cur_stale = true;
            }
        } else {
            self.cap[n] = cap;
        }
    }

    /// `filter_it_out`
    fn filter_out(&self, r: &Rec) -> bool {
        let o = self.o;
        if let Some(tag) = o.filter_tag {
            let aux = r.aux();
            let Ok(Some(s)) = aux_get(aux, tag) else {
                return true;
            };
            if let Some(vals) = &o.filter_vals {
                let v = &aux[s..];
                let text: Vec<u8> = match v[0] {
                    b'i' | b'I' | b's' | b'S' | b'c' | b'C' => aux2i(v).to_string().into_bytes(),
                    b'f' => {
                        let mut t = c_float_f(aux2f(v) as f32 as f64).into_bytes();
                        t.truncate(31);
                        t
                    }
                    b'A' => vec![v[1]],
                    b'Z' | b'H' => {
                        let z = &v[1..];
                        z[..z.iter().position(|&b| b == 0).unwrap_or(z.len())].to_vec()
                    }
                    _ => return true,
                };
                if !vals.contains(&text) {
                    return true;
                }
            }
        }
        let flag = r.flag() as i32;
        (flag & o.flag_on) != o.flag_on
            || (flag & o.flag_off) != 0
            || ((flag & o.flag_anyon) == 0 && o.flag_anyon != 0)
            || (flag & o.flag_alloff != 0 && (flag & o.flag_alloff) == o.flag_alloff)
    }

    /// One record from `sam_read1`: it goes into slot `n`.
    pub fn feed(&mut self, raw: RawIn<'_>) -> Result<(), Fail> {
        let n = self.n;
        match raw {
            RawIn::Owned(v) => self.slots[n].load(v),
            RawIn::Borrowed(b) => self.slots[n].load_from(b),
        }
        self.slot_alloc(n);
        if self.filter_out(&self.slots[n]) {
            return Ok(());
        }
        // -O: OQ replaces the qualities.
        if self.o.use_oq {
            let r = &mut self.slots[n];
            let aux = r.aux();
            if let Ok(Some(s)) = aux_get(aux, *b"OQ")
                && aux[s] == b'Z'
            {
                let z = &aux[s + 1..];
                let oq: Vec<u8> = z[..z.iter().position(|&b| b == 0).unwrap_or(z.len())].to_vec();
                for (q, &c) in r.quals_mut().iter_mut().zip(&oq) {
                    *q = c.wrapping_sub(b'!');
                }
            }
        }
        if self.o.no_sc {
            let backup = self.o.sc2aux.then(|| self.o.scauxtag.unwrap_or(*b"s0"));
            let prg = if self.o.fasta { "fasta" } else { "fastq" };
            if sclip::remove_soft_clips(prg, &mut self.slots[n], backup).is_err() {
                return Err(Fail::SoftClip);
            }
            // The record may have grown (bam_aux_append).
            self.slot_alloc(n);
            if self.slots[n].l_seq() == 0 {
                return Ok(());
            }
        }
        self.n_reads += 1;

        let new_name = match self.cur {
            None => true,
            Some(_) if self.cur_stale => true,
            Some(c) => self.slots[c].qname() != self.slots[n].qname(),
        };
        if new_name {
            if self.cur.is_some() {
                self.flush_rec()?;
            }
            self.cur = Some(n);
            self.cur_stale = false;
            self.score = [0; 3];
        }

        // Prefer a copy of the read that has base qualities.
        let r = &self.slots[n];
        let b_score = if r.first_qual_byte() != 0xff { 2 } else { 1 };
        let flag = r.flag();
        let rp = match flag & (BAM_FREAD1 | BAM_FREAD2) {
            BAM_FREAD1 => 1,
            BAM_FREAD2 => 2,
            _ => 0,
        };
        if self.score[rp] < b_score {
            self.score[rp] = b_score;
            self.best[rp] = Some(n);
            let mut used = [false; 4];
            for b in self.best.iter().flatten() {
                used[*b] = true;
            }
            self.n = used.iter().position(|&u| !u).unwrap_or(3);
        }
        Ok(())
    }

    /// End of input.
    pub fn finish(&mut self) -> Result<(), Fail> {
        if self.cur.is_some() {
            self.flush_rec()?;
        }
        Ok(())
    }

    fn write_slot(&mut self, h: usize, slot: usize) -> Result<(), Fail> {
        let fmt = &self.fmt;
        let r = &self.slots[slot];
        self.outs[h]
            .write_with(|buf| fmt.format(r, buf))
            .map_err(write_fail)
    }

    /// `flush_rec`
    fn flush_rec(&mut self) -> Result<(), Fail> {
        let [s0, s1, s2] = self.score;
        if s1 > 0 && s2 > 0 {
            let (b1, b2) = (self.best[1].unwrap_or(0), self.best[2].unwrap_or(0));
            if self.o.illumina_tag {
                // The barcode (and its quality) of READ1 go to READ2 as well.
                for tag in [&self.o.barcode_tag, &self.o.quality_tag] {
                    let t = fmt::tag2(tag);
                    let aux = self.slots[b1].aux();
                    if let Ok(Some(s)) = aux_get(aux, t) {
                        // bam_aux_update_str(b2, tag, strlen(s), s + 1)
                        let after = &aux[s + 1..];
                        let n = after
                            .iter()
                            .position(|&b| b == 0)
                            .map_or(after.len(), |p| p + 1);
                        let val = after[..n].to_vec();
                        if update_str(&mut self.slots[b2], t, &val).is_err() {
                            return Err(Fail::Write(None));
                        }
                    }
                }
                self.slot_alloc_after_edit(b2);
            }
            self.write_slot(self.fpr[1], b1)?;
            self.write_slot(self.fpr[2], b2)?;
            self.output_index(Some(b1), Some(b2))?;
        } else if s1 > 0 || s2 > 0 {
            let which = if s1 > 0 { 1 } else { 2 };
            let b = self.best[which].unwrap_or(0);
            match self.fpse {
                Some(h) => {
                    self.write_slot(h, b)?;
                    self.n_singletons += 1;
                }
                None => self.write_slot(self.fpr[which], b)?,
            }
            let (x1, x2) = if s1 > 0 {
                (Some(b), None)
            } else {
                (None, Some(b))
            };
            self.output_index(x1, x2)?;
        }
        if s0 > 0 {
            let b = self.best[0].unwrap_or(0);
            self.write_slot(self.fpr[0], b)?;
            self.output_index(Some(b), None)?;
        }
        Ok(())
    }

    /// A record was edited in place (its buffer may have grown).
    fn slot_alloc_after_edit(&mut self, n: usize) {
        let need = self.slots[n].mem_len();
        if need > self.cap[n] {
            self.cap[n] = grow_cap(need);
            if self.cur == Some(n) {
                self.cur_stale = true;
            }
        }
    }

    /// `output_index`
    fn output_index(&mut self, b1: Option<usize>, b2: Option<usize>) -> Result<(), Fail> {
        let (recs, res) = index::index_records(
            self.o,
            b1.map(|i| &self.slots[i]),
            b2.map(|i| &self.slots[i]),
            [self.fpi[0].is_some(), self.fpi[1].is_some()],
        );
        for (inum, r) in recs {
            if let Some(h) = self.fpi[inum] {
                let fmt = &self.fmt;
                self.outs[h]
                    .write_with(|buf| fmt.format(&r, buf))
                    .map_err(write_fail)?;
            }
        }
        res.map_err(|m| {
            let _ = std::io::stdout().flush();
            eprintln!("{m}");
            Fail::Write(Some("No such file or directory".to_string()))
        })
    }

    /// The failure path of `main_bam2fq`: outputs are not closed. samtools' stdout file is
    /// flushed by `print_error`; the others keep only what their `hFILE` had written.
    pub fn abandon(&mut self) {
        for (i, o) in self.outs.iter_mut().enumerate() {
            if Some(i) == self.hstdout {
                let _ = o.flush_all();
            } else {
                o.abandon();
            }
        }
    }

    /// `destroy_state`'s closing of the outputs: singleton file, r0-r2, stdout, i1/i2.
    pub fn close(&mut self) -> bool {
        let mut ok = true;
        let mut closed = vec![false; self.outs.len()];
        let mut order: Vec<(usize, String)> = Vec::new();
        if let Some(h) = self.fpse {
            order.push((
                h,
                format!(
                    "Error closing singleton file \"{}\"",
                    self.o.fnse.as_deref().unwrap_or("")
                ),
            ));
        }
        for i in 0..3 {
            if Some(self.fpr[i]) != self.hstdout {
                order.push((
                    self.fpr[i],
                    format!(
                        "Error closing r{i} file \"{}\"",
                        self.o.fnr[i].as_deref().unwrap_or("")
                    ),
                ));
            }
        }
        if let Some(h) = self.hstdout {
            order.push((h, "Error closing STDOUT".to_string()));
        }
        for i in 0..2 {
            if let Some(h) = self.fpi[i] {
                order.push((
                    h,
                    format!(
                        "Error closing i{} file \"{}\"",
                        i + 1,
                        self.o.index_file[i].as_deref().unwrap_or("")
                    ),
                ));
            }
        }
        for (h, msg) in order {
            if closed[h] {
                continue;
            }
            closed[h] = true;
            if let Err(e) = self.outs[h].close() {
                print_error("bam2fq", &format!("{msg}: {}", errno_text(&e)));
                ok = false;
            }
        }
        ok
    }

    pub fn stats(&self) {
        eprintln!(
            "[M::bam2fq_mainloop] discarded {} singletons",
            self.n_singletons
        );
        eprintln!("[M::bam2fq_mainloop] processed {} reads", self.n_reads);
    }
}

/// `bam_aux_update_str(b, tag, len(data), data)` on a [`Rec`].
fn update_str(r: &mut Rec, tag: [u8; 2], data: &[u8]) -> Result<(), ()> {
    let need_nul = data.last() != Some(&0);
    let mut val = data.to_vec();
    if need_nul {
        val.push(0);
    }
    let off = r.aux_off();
    match aux_get(&r.data[off..], tag) {
        Err(_) => Err(()),
        Ok(Some(s)) => {
            let s = off + s;
            if r.data[s] != b'Z' {
                eprintln!(
                    "[E::bam_aux_update_str] Called bam_aux_update_str for type '{}' instead of 'Z'",
                    r.data[s] as char
                );
                return Err(());
            }
            let vs = s + 1;
            let old_end = match r.data[vs..].iter().position(|&b| b == 0) {
                Some(i) => vs + i + 1,
                None => r.data.len(),
            };
            r.data.splice(vs..old_end, val);
            Ok(())
        }
        Ok(None) => {
            r.data.extend_from_slice(&tag);
            r.data.push(b'Z');
            r.data.extend_from_slice(&val);
            Ok(())
        }
    }
}

fn write_fail(e: WriteErr<fmt::BadAux>) -> Fail {
    match e {
        WriteErr::Format(_) => Fail::Write(None),
        WriteErr::Io(e) => Fail::Write(Some(errno_text(&e))),
    }
}

/// C `printf("%f", v)`.
fn c_float_f(v: f64) -> String {
    if v.is_nan() {
        return if v.is_sign_negative() { "-nan" } else { "nan" }.to_string();
    }
    if v.is_infinite() {
        return if v < 0.0 { "-inf" } else { "inf" }.to_string();
    }
    format!("{v:.6}")
}

/// Which output handle each stream writes to.
pub struct Routing {
    pub fpr: [usize; 3],
    pub fpse: Option<usize>,
    pub fpi: [Option<usize>; 2],
    pub hstdout: Option<usize>,
}

/// The output names in `init_state`'s opening order, deduplicated as there: `(name, role)`.
pub fn plan_outputs(o: &Opts) -> (Vec<(String, String)>, Routing) {
    let mut names: Vec<(String, String)> = Vec::new();
    let mut fpse = None;
    if let Some(f) = &o.fnse {
        fpse = Some(names.len());
        names.push((f.clone(), format!("Cannot open singleton file \"{f}\"")));
    }
    let mut fpr = [0usize; 3];
    let mut hstdout = None;
    for i in 0..3 {
        match &o.fnr[i] {
            Some(f) => {
                let prev = (0..i).find(|&j| o.fnr[j].as_deref() == Some(f.as_str()));
                match prev {
                    Some(j) => fpr[i] = fpr[j],
                    None => {
                        fpr[i] = names.len();
                        names.push((f.clone(), format!("Cannot open r{i} file \"{f}\"")));
                    }
                }
            }
            None => {
                let h = *hstdout.get_or_insert_with(|| {
                    names.push(("-".to_string(), "Cannot open STDOUT".to_string()));
                    names.len() - 1
                });
                fpr[i] = h;
            }
        }
    }
    let mut fpi = [None, None];
    for i in 0..2 {
        let Some(f) = &o.index_file[i] else { continue };
        if let Some(j) = (0..3).find(|&j| o.fnr[j].as_deref() == Some(f.as_str())) {
            fpi[i] = Some(fpr[j]);
        } else if let Some(j) = (0..i).find(|&j| o.index_file[j].as_deref() == Some(f.as_str())) {
            fpi[i] = fpi[j];
        } else {
            fpi[i] = Some(names.len());
            names.push((f.clone(), format!("Cannot open i{} file \"{f}\"", i + 1)));
        }
    }
    (
        names,
        Routing {
            fpr,
            fpse,
            fpi,
            hstdout,
        },
    )
}

/// `main_bam2fq`
fn main_bam2fq(command: &str, args: &[String]) -> u8 {
    let o = match parse_opts(command, args, false) {
        Parsed::Run(o) => o,
        Parsed::Exit(code) => return code,
    };
    let prg = if o.fasta { "fasta" } else { "fastq" };

    // Threads: `-@ N` gives samtools' pool to the input and every compressed output.
    let (read_threads, write_threads) = if o.ga.nthreads > 0 {
        let n = o.ga.nthreads as usize;
        (n, n.max(2))
    } else if o.ga.threads_given {
        (0, 1)
    } else {
        match samx_core::threads::default_extra() {
            0 => (0, 1),
            e => (e, e.max(2)),
        }
    };

    // init_state: the input first.
    let mut src = match Source::open(&o.fn_input, o.ga.input_reference(), read_threads) {
        Ok(s) => s,
        Err(e) => {
            print_error(
                "bam2fq",
                &format!("Cannot read file \"{}\": {}", o.fn_input, errno_text(&e)),
            );
            return 1;
        }
    };
    src.set_cram_aux(o.cram_aux());
    src.set_ignore_md5(o.ga.ignore_md5());
    if let Some(p) = o.ga.name_prefix() {
        src.set_raw_name_prefix(p.as_bytes());
    }

    let cfg = OpenCfg {
        level: o.compression_level,
        threads: write_threads,
    };
    let (names, routing) = plan_outputs(&o);
    let mut outs: Vec<Out> = Vec::with_capacity(names.len());
    for (name, err) in &names {
        match Out::open(name, &cfg) {
            Ok(x) => outs.push(x),
            Err(e) => {
                samx_core::hts_log::create_failed(name, &e);
                print_error("bam2fq", &format!("{err}: {}", errno_text(&e)));
                return 1;
            }
        }
    }
    if outs.iter().filter(|x| x.is_stdout()).count() > 1 {
        outs.iter_mut()
            .filter(|x| x.is_stdout())
            .for_each(Out::set_exact);
    }

    let header: Header = match if htsopts::garbage_text_input(&o.fn_input) {
        Err(())
    } else {
        src.read_header().map_err(|_| ())
    } {
        Ok(h) => h,
        Err(_) => {
            let _ = std::io::stdout().flush();
            eprintln!("Failed to read header for \"{}\"", o.fn_input);
            return 1;
        }
    };
    if htsopts::hd_so(&header).as_deref() == Some(b"coordinate") {
        print_error(
            prg,
            "Coordinate sorted file.  Read pairs may be out of order",
        );
    }

    src.set_filter(o.ga.input_filter(&header));
    let kind = src.kind();
    let mut m = Main::new(&o, outs, routing, kind);
    let res = src.for_each(&header, |raw| m.feed(raw));
    let res = res.and_then(|()| m.finish());
    if let Err(f) = res {
        // samtools' print_error flushes its stdout file first.
        if let Some(h) = m.hstdout {
            let _ = m.outs[h].flush_all();
        }
        match &f {
            Fail::Read(msg) => {
                if let Some(msg) = msg {
                    eprintln!("{msg}");
                }
                print_error("bam2fq", "Failed to read bam record");
            }
            Fail::SoftClip => print_error(prg, "Failed to remove softclips"),
            Fail::Write(_) => {}
        }
        let why = match &f {
            Fail::Write(Some(m)) => m.clone(),
            Fail::Read(_) => "No such file or directory".to_string(),
            _ => "Invalid argument".to_string(),
        };
        print_error("bam2fq", &format!("Error writing to FASTx files.: {why}"));
        m.stats();
        m.abandon();
        return 1;
    }
    m.stats();
    if !m.close() {
        return 1;
    }
    0
}

/// Fuzz entry point (fuzz/fuzz_targets/fastq_records.rs). Must never panic.
///
/// Input layout: a first line of space-separated `samtools fastq` arguments (output names are
/// only used to decide which streams share a file; nothing is opened), then records as in the
/// `fixmate_records` target: a little-endian `u32` length and that many bytes of BAM record body.
/// Option parsing, `-d`/`-T`/`--UMI-tag`/`--index-format` handling, `--no-sc`, the grouping loop,
/// index reads and the FASTQ/FASTA formatter all run on what is left.
pub fn fuzz(data: &[u8]) {
    let (line, mut body) = match data.iter().position(|&b| b == b'\n') {
        Some(p) => (&data[..p], &data[p + 1..]),
        None => (data, &data[..0]),
    };
    let text = String::from_utf8_lossy(line);
    let mut args: Vec<String> = text
        .split(' ')
        .filter(|a| !a.is_empty())
        .map(str::to_string)
        .take(32)
        .collect();
    let fasta = args.first().is_some_and(|a| a == "fasta");
    if fasta {
        args.remove(0);
    }
    let command = if fasta { "fasta" } else { "fastq" };
    let o = match parse_opts(command, &args, true) {
        Parsed::Run(o) => o,
        Parsed::Exit(_) => return,
    };
    let (names, routing) = plan_outputs(&o);
    let outs: Vec<Out> = names
        .iter()
        .map(|(n, _)| Out::sink(out::is_bgzf_name(n), o.compression_level))
        .collect();
    let mut recs = Vec::new();
    while body.len() >= 4 && recs.len() < 256 {
        let n = u32::from_le_bytes([body[0], body[1], body[2], body[3]]) as usize;
        let n = n.min(body.len() - 4);
        let mut rec = body[4..4 + n].to_vec();
        body = &body[4 + n..];
        if samx_core::sort::record::from_bam_block(&mut rec, 3).is_ok() {
            recs.push(rec);
        }
    }
    let mut m = Main::new(&o, outs, routing, InKind::Bam);
    let mut res = Ok(());
    for mut r in recs {
        res = m.feed(RawIn::Owned(&mut r));
        if res.is_err() {
            break;
        }
    }
    if res.is_ok() {
        let _ = m.finish();
    }
    m.close();
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_values() {
        assert_eq!(parse_long0("0x900"), Some(0x900));
        assert_eq!(parse_long0("010"), Some(8));
        assert_eq!(parse_long0(" -3"), Some(-3));
        assert_eq!(parse_long0("0x"), None);
        assert_eq!(parse_long0("08"), None);
        assert_eq!(parse_long0("12a"), None);
        assert_eq!(parse_long0(""), None);
        assert_eq!(parse_long0("99999999999999999999"), None);
    }

    #[test]
    fn floats_like_c() {
        assert_eq!(c_float_f(0.1f32 as f64), "0.100000");
        assert_eq!(c_float_f((1.0f32 / 3.0) as f64), "0.333333");
        assert_eq!(c_float_f(f64::INFINITY), "inf");
    }

    /// Inputs that crashed the `fastq_records` fuzz target.
    #[test]
    fn fuzz_regressions() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../fuzz/regressions/fastq_records");
        if let Ok(entries) = std::fs::read_dir(dir) {
            for e in entries.flatten() {
                if let Ok(data) = samx_core::io::read_file(e.path()) {
                    fuzz(&data);
                }
            }
        }
    }
}
