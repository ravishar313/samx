//! `samx consensus`: samtools 1.25 `bam_consensus.c`.
//!
//! Without `-@` (or without an index) the whole input is one pileup (`pileup_loop_serial`).
//! With `-@ N` and an index, each reference or region is cut into `-Z` sized blocks that are
//! piled up on their own and joined in order (`pileup_loop_parallel`), as samtools does; the
//! two can differ at block edges, so both are kept. samx's default extra threads never switch to
//! the block algorithm: they decode the input and call the consensus of the serial pileup's
//! columns ([`pipe`]) while the main thread walks on.

pub mod fuzzing;
pub mod model;
mod pipe;
pub mod plp;
mod tab;

use std::io::{self, BufWriter, Write};
use std::sync::{Arc, Condvar, Mutex};

use anyhow::Result;

use super::htsopts::{self, Ev, Global, atoi, code};
use super::mpileup::util::bam_str2flag;
use super::view::bed::Bed;
use super::view::util::{fnv1a_hash, strtod};
use model::{MODE_BAYES_116, MODE_MIXED, MODE_PRECISE, MODE_RECALL, MODE_SIMPLE, Model, Params};
use pipe::{Batch, Col, Pipe};
use plp::{Client, Fetch, I_REV, Item, Out, Plp, Read};
use samx_core::faidx::Faidx;
use samx_core::faidx::index::Format as FaFormat;
use samx_core::header::Header;
use samx_core::io::Format;
use samx_core::pileup::bam::Bam;
use samx_core::pileup::input::{Input, InputOpts, Itr, OpenError};
use samx_core::region::{self, Region};

const HTS_POS_MAX: i64 = i64::MAX;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Fmt {
    Fasta,
    Fastq,
    Pileup,
}

/// `consensus_opts`
struct Opts {
    reg: Option<String>,
    bed: Option<Bed>,
    fmt: Fmt,
    line_len: i32,
    all_bases: i32,
    show_del: bool,
    show_ins: bool,
    mark_ins: bool,
    incl_flags: i32,
    excl_flags: i32,
    min_mqual: i32,
    ref_fn: Option<String>,
    ref_qual: i32,
    span: i32,
    nthreads: i32,
    /// Threads that call the consensus of a serial pileup ahead of the main thread (samx's
    /// default threads; 0 with `-@`).
    workers: usize,
    model: Model,
}

const SHORT: &str = "@:qd:c:H:r:5f:C:aAl:o:m:pt:X:T:Z:";

const Q: u32 = 'q' as u32;
const M: u32 = 'm' as u32;
const H: u32 = 'h' as u32;
const R: u32 = 'r' as u32;
const P: u32 = 'p' as u32;

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', '-', 'T', '@')` and consensus' own options.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, '?' as u32),
    ("reference", true, 'T' as u32),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
    ("use-qual", false, Q),
    ("no-use-qual", false, Q + 1000),
    ("adj-qual", false, Q + 100),
    ("no-adj-qual", false, Q + 101),
    ("use-MQ", false, M + 1000),
    ("no-use-MQ", false, M + 1001),
    ("adj-MQ", false, M + 100),
    ("no-adj-MQ", false, M + 101),
    ("NM-halo", true, H + 100),
    ("SC-cost", true, H + 101),
    ("scale-MQ", true, 14),
    ("low-MQ", true, 9),
    ("high-MQ", true, 10),
    ("min-depth", true, 'd' as u32),
    ("call-fract", true, 'c' as u32),
    ("het-fract", true, 'H' as u32),
    ("region", true, R),
    ("regions-file", true, R + 1000),
    ("format", true, 'f' as u32),
    ("cutoff", true, 'C' as u32),
    ("ambig", false, 'A' as u32),
    ("line-len", true, 'l' as u32),
    ("default-qual", true, 1),
    ("het-only", false, 6),
    ("show-del", true, 7),
    ("show-ins", true, 8),
    ("mark-ins", false, 18),
    ("output", true, 'o' as u32),
    ("incl-flags", true, 11),
    ("rf", true, 11),
    ("excl-flags", true, 12),
    ("ff", true, 12),
    ("min-MQ", true, 13),
    ("min-BQ", true, 16),
    ("P-het", true, 15),
    ("P-indel", true, 17),
    ("het-scale", true, 19),
    ("mode", true, M),
    ("homopoly-fix", false, P),
    ("homopoly-score", true, P + 100),
    ("homopoly-redux", true, P + 200),
    ("qual-calibration", true, 't' as u32),
    ("config", true, 'X' as u32),
    ("ref-qual", true, 20),
    ("block-size", true, 'Z' as u32),
];

fn atof(s: &str) -> f64 {
    strtod(s.as_bytes()).0
}

/// `printf("%.1e", x)`
fn fmt_e1(x: f64) -> String {
    let s = format!("{x:.1e}");
    // Rust writes `1.0e-3`; C writes `1.0e-03`.
    match s.split_once('e') {
        Some((m, e)) => {
            let (sign, d) = match e.strip_prefix('-') {
                Some(d) => ('-', d),
                None => ('+', e),
            };
            format!("{m}e{sign}{d:0>2}")
        }
        None => s,
    }
}

fn usage(fp: &mut dyn Write) {
    let mut s = String::new();
    s += "Usage: samtools consensus [options] <in.bam>\n";
    s += "\nOptions:\n";
    s += "  -r, --region REG      Limit query to REG. Requires an index\n";
    s += "      --regions-file FILE\n                        Output regions listed in the BED FILE\n";
    s += "  -f, --format FMT      Output in format FASTA, FASTQ or PILEUP [FASTA]\n";
    s += "  -l, --line-len INT    Wrap FASTA/Q at line length INT [70]\n";
    s += "  -o, --output FILE     Output consensus to FILE\n";
    s += "  -m, --mode STR        Switch consensus mode to \"simple\"/\"bayesian\" [bayesian]\n";
    s += "  -a                    Output all bases (start/end of reference)\n";
    s += "  --rf, --incl-flags STR|INT\n";
    s += "                        Only include reads with any flag bit set [0]\n";
    s += "  --ff, --excl-flags STR|INT\n";
    s += "                        Exclude reads with any flag bit set\n";
    s += "                        [UNMAP,SECONDARY,QCFAIL,DUP]\n";
    s += "  --min-MQ INT          Exclude reads with mapping quality below INT [0]\n";
    s += "  --min-BQ INT          Exclude reads with base quality below INT [0]\n";
    s += "  --show-del yes/no     Whether to show deletion as \"*\" [no]\n";
    s += "  --show-ins yes/no     Whether to show insertions [yes]\n";
    s += "  --mark-ins            Add '+' before every inserted base/qual [off]\n";
    s += "  -A, --ambig           Enable IUPAC ambiguity codes [off]\n";
    s += "  -d, --min-depth INT   Minimum depth of INT [1]\n";
    s += "  -Z, --block-size INT  Size of chromosome block (bp) when threading [100000]\n";
    s += "      --ref-qual INT    QUAL to use for reference bases [0]\n";
    s += "\nFor simple consensus mode:\n";
    s += "  -q, --(no-)use-qual   Use quality values in calculation [off]\n";
    s += "  -c, --call-fract INT  At least INT portion of bases must agree [0.75]\n";
    s += "  -H, --het-fract INT   Minimum fraction of 2nd-most to most common base [0.15]\n";
    s += "\nFor default \"Bayesian\" consensus mode:\n";
    s += "  -C, --cutoff C        Consensus cutoff quality C [10]\n";
    s += "      --(no-)adj-qual   Modify quality with local minima [on]\n";
    s += "      --(no-)use-MQ     Use mapping quality in calculation [on]\n";
    s += "      --(no-)adj-MQ     Modify mapping quality by local NM [on]\n";
    s += "      --NM-halo INT     Size of window for NM count in --adj-MQ [50]\n";
    s += "      --scale-MQ FLOAT  Scale mapping quality by FLOAT [1.00]\n";
    s += "      --low-MQ  INT     Cap minimum mapping quality [1]\n";
    s += "      --high-MQ INT     Cap maximum mapping quality [60]\n";
    s += &format!(
        "      --P-het FLOAT     Probability of heterozygous site[{}]\n",
        fmt_e1(1e-3)
    );
    s += &format!(
        "      --P-indel FLOAT   Probability of indel sites[{}]\n",
        fmt_e1(2e-4)
    );
    s += &format!(
        "      --het-scale FLOAT Heterozygous SNP probability multiplier[{}]\n",
        fmt_e1(1.0)
    );
    s += "  -p, --homopoly-fix    Spread low-qual bases to both ends of homopolymers\n";
    s += "      --homopoly-score FLOAT\n                        Qual fraction adjustment for -p option [0.5]\n";
    s += "  -t, --qual-calibration FILE / :config (see man page)\n";
    s += "                        Load quality calibration file\n";
    s += "\n";
    s += "  -X, --config STR      Use pre-defined configuration set. STR from:\n";
    s += "                        hiseq, hifi, r10.4_sup, r10.4_dup and ultima\n";
    s += "\nGlobal options:\n";
    s += "      --input-fmt-option OPT[=VAL]\n";
    s += "               Specify a single input file format option in the form\n";
    s += "               of OPTION or OPTION=VALUE\n";
    s += "  -T, --reference FILE\n";
    s += "               Reference sequence FASTA FILE [null]\n";
    s += "  -@, --threads INT\n";
    s += "               Number of additional decompression threads to use [0]\n";
    s += "      --verbosity INT\n";
    s += "               Set level of verbosity\n";
    let _ = fp.write_all(s.as_bytes());
    let _ = fp.flush();
}

fn usage_exit(to_stdout: bool) -> Result<u8> {
    if to_stdout {
        usage(&mut io::stdout().lock());
        Ok(0)
    } else {
        usage(&mut io::stderr().lock());
        Ok(1)
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    let extra = samx_core::threads::default_extra();
    run_threads(args, extra, extra)
}

/// [`run`] with `extra` decode threads and `workers` consensus threads when `-@` is not given
/// (the fuzz target uses no decode threads).
pub(crate) fn run_threads(args: &[String], extra: usize, workers: usize) -> Result<u8> {
    let mut p = Params {
        mode: MODE_RECALL,
        use_qual: false,
        min_qual: 0,
        adj_qual: true,
        use_mqual: true,
        scale_mqual: 1.0,
        nm_adjust: true,
        nm_halo: 50,
        sc_cost: 60,
        low_mqual: 1,
        high_mqual: 60,
        min_depth: 1,
        call_fract: 0.75,
        het_fract: 0.5,
        cons_cutoff: 10,
        ambig: false,
        default_qual: 10,
        homopoly_fix: 0.0,
    };
    let mut reg: Option<String> = None;
    let mut bed: Option<Bed> = None;
    let mut fmt = Fmt::Fasta;
    let mut line_len = 70i32;
    let mut all_bases = 0i32;
    let mut show_del = false;
    let mut show_ins = true;
    let mut mark_ins = false;
    let mut incl_flags = 0i32;
    let mut excl_flags = 0x704i32;
    let mut min_mqual = 0i32;
    let mut p_het = 1e-3f64;
    let mut p_indel = 2e-4f64;
    let mut het_scale = 1.0f64;
    let mut homopoly_redux = 0.01f64;
    let mut qcal = model::set_qcal(model::QCAL_ID_FLAT);
    let mut ref_fn: Option<String> = None;
    let mut ref_qual = 0i32;
    let mut span = 500000i32;
    let mut out_path: Option<String> = None;
    let mut ga = Global::default();

    let parsed = htsopts::getopt(args, SHORT, LONG);
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                eprintln!("consensus: {m}");
                return usage_exit(false);
            }
        };
        let ch = char::from_u32(c).unwrap_or('\0');
        match c {
            _ if ch == 'a' => all_bases += 1,
            Q => p.use_qual = true,
            _ if c == Q + 1000 => p.use_qual = false,
            _ if c == M + 1000 => p.use_mqual = true,
            _ if c == M + 1001 => p.use_mqual = false,
            14 => p.scale_mqual = atof(&v),
            9 => p.low_mqual = atoi(&v),
            10 => p.high_mqual = atoi(&v),
            _ if ch == 'd' => p.min_depth = atoi(&v),
            _ if ch == 'c' => p.call_fract = atof(&v),
            _ if ch == 'H' => p.het_fract = atof(&v),
            R => {
                if bed.is_some() {
                    eprintln!("samtools consensus: option -r and --regions-file are incompatible");
                    return Ok(1);
                }
                reg = Some(v);
            }
            _ if c == R + 1000 => {
                if reg.is_some() {
                    eprintln!("samtools consensus: option -r and --regions-file are incompatible");
                    return Ok(1);
                }
                match Bed::read(&v) {
                    Ok(b) => bed = Some(b),
                    Err(e) => {
                        eprintln!(
                            "samtools consensus: Could not read file \"{v}\": {}",
                            samx_core::sort::errno_text(&e)
                        );
                        return Ok(1);
                    }
                }
            }
            _ if ch == 'C' => p.cons_cutoff = atoi(&v),
            _ if ch == 'A' => p.ambig = true,
            P => p.homopoly_fix = 0.5,
            _ if c == P + 100 => p.homopoly_fix = atof(&v),
            _ if c == P + 200 => homopoly_redux = atof(&v),
            1 => p.default_qual = atoi(&v),
            6 => {}
            7 => show_del = matches!(v.as_bytes().first(), Some(b'y' | b'Y')),
            8 => show_ins = matches!(v.as_bytes().first(), Some(b'y' | b'Y')),
            18 => mark_ins = true,
            13 => min_mqual = atoi(&v),
            16 => p.min_qual = atoi(&v),
            15 => p_het = atof(&v),
            17 => p_indel = atof(&v),
            19 => het_scale = atof(&v),
            _ if c == Q + 100 => p.adj_qual = true,
            _ if c == Q + 101 => p.adj_qual = false,
            _ if c == M + 100 => p.nm_adjust = true,
            _ if c == M + 101 => p.nm_adjust = false,
            _ if c == H + 100 => p.nm_halo = atoi(&v),
            _ if c == H + 101 => p.sc_cost = atoi(&v),
            _ if ch == 'Z' => {
                span = atoi(&v);
                if span < 2 {
                    span = 2;
                }
            }
            M => {
                let l = v.to_ascii_lowercase();
                p.mode = match l.as_str() {
                    "simple" => MODE_SIMPLE,
                    "bayesian_m" => MODE_MIXED,
                    "bayesian_p" => MODE_PRECISE,
                    "bayesian_r" | "bayesian" => MODE_RECALL,
                    "bayesian_116" => MODE_BAYES_116,
                    _ => {
                        eprintln!("Unknown mode {v}");
                        return Ok(1);
                    }
                };
            }
            _ if ch == 'l' => {
                line_len = atoi(&v);
                if line_len <= 0 {
                    line_len = i32::MAX;
                }
            }
            _ if ch == 'f' => {
                let l = v.to_ascii_lowercase();
                match l.as_str() {
                    "fasta" => fmt = Fmt::Fasta,
                    "fastq" => fmt = Fmt::Fastq,
                    "pileup" => {
                        fmt = Fmt::Pileup;
                        if span == 500000 {
                            span = 100000;
                        }
                    }
                    _ => {
                        eprintln!("Unknown format {v}");
                        return Ok(1);
                    }
                }
            }
            _ if ch == 'o' => match samx_core::io::create_file(&v) {
                Ok(_) => out_path = Some(v),
                Err(e) => {
                    eprintln!("{v}: {}", samx_core::sort::errno_text(&e));
                    return Ok(1);
                }
            },
            _ if ch == 'X' => {
                let l = v.to_ascii_lowercase();
                match l.as_str() {
                    "hifi" => {
                        qcal = model::set_qcal(model::QCAL_ID_HIFI);
                        p.mode = MODE_RECALL;
                        p.homopoly_fix = 0.3;
                        homopoly_redux = 0.01;
                        p.low_mqual = 5;
                        p.scale_mqual = 1.5;
                        het_scale = 0.37;
                    }
                    "hiseq" => {
                        p.mode = MODE_RECALL;
                        qcal = model::set_qcal(model::QCAL_ID_HISEQ);
                        homopoly_redux = 0.01;
                    }
                    "r10.4_sup" | "r10.4_dup" => {
                        qcal = model::set_qcal(if l == "r10.4_sup" {
                            model::QCAL_ID_ONT_SUP
                        } else {
                            model::QCAL_ID_ONT_DUP
                        });
                        p.mode = MODE_RECALL;
                        p.homopoly_fix = 0.3;
                        homopoly_redux = 0.01;
                        p.low_mqual = 5;
                        p.scale_mqual = 1.5;
                        het_scale = 0.37;
                    }
                    "ultima" => {
                        p.mode = MODE_RECALL;
                        qcal = model::set_qcal(model::QCAL_ID_ULTIMA);
                        p.homopoly_fix = 0.3;
                        homopoly_redux = 0.01;
                        het_scale = 0.37;
                        p.scale_mqual = 2.0;
                        p.low_mqual = 10;
                    }
                    _ => {
                        eprintln!("Unrecognised configuration name: \"{v}\"");
                        return Ok(1);
                    }
                }
            }
            11 => {
                incl_flags = bam_str2flag(&v);
                if incl_flags < 0 {
                    eprintln!("samtools consensus: could not parse --rf {v}");
                    return Ok(1);
                }
            }
            12 => {
                excl_flags = bam_str2flag(&v);
                if excl_flags < 0 {
                    eprintln!("samtools consensus: could not parse --ff {v}");
                    return Ok(1);
                }
            }
            _ if ch == 't' => {
                if model::load_qcal(&mut qcal, &v).is_none() {
                    eprintln!("samtools consensus: failed to load quality calibration '{v}'");
                    return Ok(1);
                }
            }
            _ if ch == 'T' => ref_fn = Some(v),
            20 => ref_qual = atoi(&v),
            _ if ch == '?' => return usage_exit(false),
            _ => {
                if !ga.apply(c, &v) {
                    return usage_exit(false);
                }
            }
        }
    }

    let mut recall = None;
    let mut precise = None;
    if p.mode != MODE_SIMPLE {
        if p.mode == MODE_PRECISE {
            precise = Some(model::consensus_init(
                p_het,
                p_indel,
                0.3 * het_scale,
                homopoly_redux,
                &qcal,
                MODE_PRECISE,
            ));
        }
        if p.mode == MODE_MIXED {
            precise = Some(model::consensus_init(
                p_het.powf(0.7),
                p_indel.powf(0.7),
                0.3 * het_scale,
                homopoly_redux,
                &qcal,
                MODE_PRECISE,
            ));
        }
        recall = Some(model::consensus_init(
            p_het,
            p_indel,
            het_scale,
            if p.mode == MODE_RECALL {
                homopoly_redux
            } else {
                0.01
            },
            &qcal,
            MODE_RECALL,
        ));
    }

    let pos = &parsed.positional;
    if pos.len() != 1 {
        return usage_exit(pos.is_empty());
    }
    let fname = pos[0].as_str();

    let opts = Opts {
        reg,
        bed,
        fmt,
        line_len,
        all_bases,
        show_del,
        show_ins,
        mark_ins,
        incl_flags,
        excl_flags,
        min_mqual,
        ref_fn,
        ref_qual,
        span,
        nthreads: ga.nthreads,
        workers: if ga.threads_given { 0 } else { workers },
        model: Model {
            p,
            recall,
            precise,
            et: model::ETab::new(),
            ph2err: model::ph2err_table(),
        },
    };

    let sink: Box<dyn Write> = match &out_path {
        Some(path) => match samx_core::io::create_file(path) {
            Ok(f) => Box::new(f),
            Err(e) => {
                eprintln!("{path}: {}", samx_core::sort::errno_text(&e));
                return Ok(1);
            }
        },
        None => Box::new(io::stdout().lock()),
    };
    let mut out = BufWriter::with_capacity(1 << 17, sink);

    let decode_md = !ga
        .in_opts
        .iter()
        .rev()
        .find(|(n, _)| n.eq_ignore_ascii_case("decode_md"))
        .is_some_and(|(_, v)| atoi(v) == 0);
    let in_opts = InputOpts {
        reference: ga
            .input_reference()
            .or_else(|| opts.ref_fn.as_deref().map(std::path::PathBuf::from)),
        threads: if ga.threads_given {
            usize::try_from(ga.nthreads).unwrap_or(0)
        } else {
            extra
        },
        decode_md,
        shared_reference: false,
        filter: samx_core::pileup::input::input_filter(
            ga.in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        ),
    };

    let mut ret = match consensus(&opts, fname, &in_opts, &mut out) {
        Ok(()) => 0u8,
        Err(Fail::Quiet) => return Ok(1),
        Err(Fail::Failed) => 1,
    };
    if out.flush().is_err() {
        ret = 1;
    }
    if ret != 0 {
        eprintln!("samtools consensus: failed");
    }
    Ok(ret)
}

/// How `main_consensus` ends on an error: through its `err:` label (prints "failed") or with a
/// bare `return 1`.
enum Fail {
    Failed,
    Quiet,
}

fn open_input(fname: &str, indexed: bool, o: &InputOpts) -> Result<Input, OpenError> {
    if indexed {
        Input::open_logged(fname, None, indexed, o)
    } else {
        Input::open(fname, None, indexed, o)
    }
}

fn consensus(
    o: &Opts,
    fname: &str,
    in_opts: &InputOpts,
    out: &mut dyn Write,
) -> std::result::Result<(), Fail> {
    let need_idx = o.reg.is_some() || o.bed.is_some();
    let mut block_opts = in_opts.clone();
    block_opts.threads = 0;
    if need_idx {
        let inp = open_input(fname, true, in_opts).map_err(|e| open_fail(e, fname))?;
        let rc = load_fai(o)?;
        if o.nthreads > 0 {
            return parallel(o, fname, inp, rc, &block_opts, out);
        }
        return serial(o, inp, rc, true, out);
    }
    if o.nthreads != 0 {
        match open_input(fname, true, &block_opts) {
            Ok(inp) if o.nthreads > 0 => {
                let rc = load_fai(o)?;
                return parallel(o, fname, inp, rc, &block_opts, out);
            }
            Ok(_) => {}
            Err(OpenError::Index) => {
                eprintln!("No index: multi-threading is limited to decompression only");
            }
            Err(e) => return Err(open_fail(e, fname)),
        }
    }
    let inp = open_input(fname, false, in_opts).map_err(|e| open_fail(e, fname))?;
    let rc = load_fai(o)?;
    serial(o, inp, rc, false, out)
}

fn open_fail(e: OpenError, fname: &str) -> Fail {
    match e {
        OpenError::Open(m) => {
            eprintln!("samtools consensus: Cannot open input file \"{fname}\": {m}");
        }
        OpenError::Header => eprintln!("Failed to read header for \"{fname}\""),
        OpenError::Index => {
            eprintln!("samtools consensus: Cannot load index for input file \"{fname}\"");
        }
    }
    Fail::Failed
}

fn load_fai(o: &Opts) -> std::result::Result<RefCache, Fail> {
    let fai = match &o.ref_fn {
        Some(r) => match Faidx::load3(r, None, None, FaFormat::Fasta) {
            Ok(f) => Some(f),
            Err(()) => {
                eprintln!("Failed to load fai for (null)");
                return Err(Fail::Quiet);
            }
        },
        None => None,
    };
    Ok(RefCache {
        shared: Arc::new(Mutex::new(SharedFai {
            fai,
            ref_tid: -1,
            data: None,
        })),
        ref_tid: -1,
        data: None,
    })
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

fn n_targets(h: &Header) -> i32 {
    h.parsed().reference_sequences().len() as i32
}

/// `%s` of a possibly NULL string.
fn name_or_null(n: Option<&[u8]>) -> &[u8] {
    n.unwrap_or(b"(null)")
}

/// `snprintf(buf, 1024, ...)`
fn trunc1023(mut v: Vec<u8>) -> Vec<u8> {
    v.truncate(1023);
    v
}

struct SharedFai {
    fai: Option<Faidx>,
    ref_tid: i32,
    data: Option<Arc<Vec<u8>>>,
}

/// Per-thread reference cache (`thread_data_t`'s `fai`, `ref_tid`, `ref`), sharing fetched
/// chromosomes across workers in `parallel()`.
struct RefCache {
    shared: Arc<Mutex<SharedFai>>,
    ref_tid: i32,
    data: Option<Arc<Vec<u8>>>,
}

impl RefCache {
    fn clone_handle(&self) -> Self {
        Self {
            shared: Arc::clone(&self.shared),
            ref_tid: -1,
            data: None,
        }
    }
}

/// `update_ref`: the reference length, 0 without `-T`, -1 on failure. `cref` is the context's
/// `c->ref` being set.
fn update_ref(o: &Opts, h: &Header, rc: &mut RefCache, cref: &mut bool, tid: i32) -> i64 {
    if o.ref_fn.is_none() {
        return 0;
    }
    if tid == rc.ref_tid
        && let Some(d) = &rc.data
    {
        *cref = true;
        return d.len() as i64;
    }
    rc.data = None;
    rc.ref_tid = tid;
    *cref = false;
    let Some(chr) = tid2name(h, tid) else {
        return -1;
    };
    let mut sh = rc.shared.lock().unwrap_or_else(|e| e.into_inner());
    if tid == sh.ref_tid
        && let Some(d) = &sh.data
    {
        let n = d.len() as i64;
        rc.data = Some(Arc::clone(d));
        *cref = true;
        return n;
    }
    sh.data = None;
    sh.ref_tid = tid;
    let Some(fai) = sh.fai.as_mut() else {
        return -1;
    };
    match fai.fetch(chr) {
        Ok(v) => {
            let n = v.len() as i64;
            let arc = Arc::new(v);
            sh.data = Some(Arc::clone(&arc));
            rc.data = Some(arc);
            *cref = true;
            n
        }
        Err(_) => -1,
    }
}

/// `c->ref[i]` (0 past the end: the C buffer's terminating NUL and beyond).
fn rbyte(rc: &RefCache, i: i64) -> u8 {
    rc.data
        .as_ref()
        .and_then(|d| usize::try_from(i).ok().and_then(|i| d.get(i)))
        .copied()
        .unwrap_or(0)
}

/// Output is written out once it holds this many bytes.
const OUT_CHUNK: usize = 1 << 16;

/// `fprintf("%.*s\n", n, s)`: stops at a NUL. `out` goes through `flush` whenever it holds
/// [`OUT_CHUNK`] bytes (a line can be a whole chromosome); `false` if `flush` failed.
fn put_line(out: &mut Vec<u8>, flush: &mut dyn FnMut(&mut Vec<u8>) -> bool, s: &[u8]) -> bool {
    let end = s.iter().position(|&b| b == 0).unwrap_or(s.len());
    for piece in s[..end].chunks(OUT_CHUNK) {
        out.extend_from_slice(piece);
        if out.len() >= OUT_CHUNK && !flush(out) {
            return false;
        }
    }
    out.push(b'\n');
    out.len() < OUT_CHUNK || flush(out)
}

/// A finished reference's consensus, queued by a [`Ctx`] to be formatted as it is written.
struct Dump {
    name: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

/// `dump_fastq`: `out` goes through `flush` whenever it holds [`OUT_CHUNK`] bytes, so the
/// formatted sequence never exists whole next to `seq` and `qual`. `false` if `flush` failed.
fn dump_fastq(
    o: &Opts,
    out: &mut Vec<u8>,
    flush: &mut dyn FnMut(&mut Vec<u8>) -> bool,
    name: &[u8],
    seq: &[u8],
    seq_l: usize,
    qual: &[u8],
) -> bool {
    if seq_l == 0 {
        return true;
    }
    out.push(if o.fmt == Fmt::Fastq { b'@' } else { b'>' });
    out.extend_from_slice(name);
    out.push(b'\n');
    let ll = o.line_len as usize;
    let mut i = 0usize;
    while i < seq_l {
        let n = ll.min(seq_l - i);
        if !put_line(
            out,
            flush,
            seq.get(i..(i + n).min(seq.len())).unwrap_or(&[]),
        ) {
            return false;
        }
        i = i.saturating_add(ll);
    }
    if o.fmt == Fmt::Fastq {
        out.extend_from_slice(b"+\n");
        let mut i = 0usize;
        while i < seq_l {
            let n = ll.min(seq_l - i);
            if !put_line(
                out,
                flush,
                qual.get(i..(i + n).min(qual.len())).unwrap_or(&[]),
            ) {
                return false;
            }
            i = i.saturating_add(ll);
        }
    }
    true
}

/// Write `buf` to `out` and empty it; `false` if the write failed.
fn flush_to(out: &mut dyn Write, buf: &mut Vec<u8>) -> bool {
    let ok = out.write_all(buf).is_ok();
    buf.clear();
    ok
}

/// `kputw` of an `int`
fn kputw(v: i64, out: &mut Vec<u8>) {
    super::mpileup::util::kputw(i64::from(v as i32), out);
}

/// `ctx`: the state of one pileup (the whole input, a region or a block).
struct Ctx<'a> {
    o: &'a Opts,
    h: &'a Header,
    rc: &'a mut RefCache,
    /// `c->ref` is set.
    cref: bool,
    /// `opts->nthreads` is non-zero.
    threaded: bool,
    /// Serial run with `-@`: samtools never writes `ks_pileup` then, so it is dropped.
    discard_ks: bool,
    /// What samtools `fprintf`s straight to the output.
    direct: Vec<u8>,
    /// Finished references not yet formatted into `direct` (see [`Ctx::flush_dumps`]).
    dumps: Vec<Dump>,
    ks_pileup: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    ins_start: i64,
    first_pos: i64,
    last_pos: i64,
    last_tid: i32,
    iter: Option<Itr>,
    tid: i32,
    start: i64,
    end: i64,
}

impl<'a> Ctx<'a> {
    fn new(o: &'a Opts, h: &'a Header, rc: &'a mut RefCache) -> Ctx<'a> {
        Ctx {
            o,
            h,
            rc,
            cref: false,
            threaded: o.nthreads != 0,
            discard_ks: false,
            direct: Vec::new(),
            dumps: Vec::new(),
            ks_pileup: Vec::new(),
            seq: Vec::new(),
            qual: Vec::new(),
            ins_start: -1,
            first_pos: 0,
            last_pos: -1,
            last_tid: -1,
            iter: None,
            tid: 0,
            start: 0,
            end: 0,
        }
    }

    fn update_ref(&mut self, tid: i32) -> i64 {
        update_ref(self.o, self.h, self.rc, &mut self.cref, tid)
    }

    /// `dump_fastq` of a finished reference, formatted when it is written (see
    /// [`Ctx::flush_dumps`]). `seq` and `qual` are left empty.
    fn queue_dump(&mut self, name: Vec<u8>) {
        if self.seq.is_empty() {
            return;
        }
        self.dumps.push(Dump {
            name,
            seq: std::mem::take(&mut self.seq),
            qual: std::mem::take(&mut self.qual),
        });
    }

    /// Format the queued references into `direct`, writing it out to `w` as it fills (what is
    /// left stays in `direct`). `false` if a write failed.
    fn flush_dumps(&mut self, w: &mut dyn Write) -> bool {
        let mut ok = true;
        for d in std::mem::take(&mut self.dumps) {
            ok &= dump_fastq(
                self.o,
                &mut self.direct,
                &mut |b: &mut Vec<u8>| flush_to(&mut *w, b),
                &d.name,
                &d.seq,
                d.seq.len(),
                &d.qual,
            );
        }
        ok
    }

    /// `empty_pileup2`
    fn empty_pileup2(&mut self, tid: i32, threaded: bool, start: i64, end: i64) -> i32 {
        let mut err = false;
        let mut rseq = false;
        if self.o.ref_fn.is_some() {
            err |= self.update_ref(tid) <= 0;
            if !err {
                rseq = self.cref;
            }
        }
        let name = name_or_null(tid2name(self.h, tid)).to_vec();
        let mut i = start;
        while i < end {
            let ks = if threaded {
                &mut self.ks_pileup
            } else {
                &mut self.direct
            };
            ks.extend_from_slice(&name);
            ks.push(b'\t');
            ks.extend_from_slice((i + 1).to_string().as_bytes());
            ks.extend_from_slice(b"\t0\t0\t");
            let b = if rseq { rbyte(self.rc, i) } else { b'N' };
            let ks = if threaded {
                &mut self.ks_pileup
            } else {
                &mut self.direct
            };
            ks.push(b);
            ks.extend_from_slice(b"\t0\t*\t*\n");
            i += 1;
        }
        if err { -1 } else { 0 }
    }

    fn in_iter(&self, pos: i64) -> bool {
        match &self.iter {
            Some(it) => !(it.beg >= pos || it.end < pos),
            None => true,
        }
    }

    /// Whether the column callbacks go past their first tests (and call the consensus): both
    /// return at once for an insertion column without `--show-ins` or a column outside the
    /// iterator.
    fn wants(&self, pos: i64, nth: i32) -> bool {
        (self.o.show_ins || nth == 0) && self.in_iter(pos)
    }

    /// `basic_pileup` after [`Self::wants`], given the consensus base `cb` and the column's
    /// output line (empty when it is not printed).
    fn basic_pileup(&mut self, col: &Col, cb: i32, line: &[u8]) -> i32 {
        let o = self.o;
        let (tid, pos) = (col.tid, col.pos);
        if o.all_bases != 0 {
            if tid != self.last_tid && self.last_tid >= -1 {
                if self.last_tid >= 0 {
                    let mut len = tid2len(self.h, self.last_tid);
                    if let Some(it) = self.iter {
                        len = it.end.min(len);
                    }
                    if self.empty_pileup2(self.last_tid, self.threaded, self.last_pos, len) < 0 {
                        return -1;
                    }
                }
                self.last_pos = self.iter.map_or(0, |it| it.beg);
            }
            if self.iter.is_none() && tid > self.last_tid && o.all_bases > 1 {
                loop {
                    self.last_tid += 1;
                    if self.last_tid >= tid {
                        break;
                    }
                    let len = tid2len(self.h, self.last_tid);
                    if self.empty_pileup2(self.last_tid, false, 0, len) < 0 {
                        return -1;
                    }
                }
            }
            if self.last_pos >= 0 && pos > self.last_pos + 1 {
                if self.empty_pileup2(tid, self.threaded, self.last_pos, pos - 1) < 0 {
                    return -1;
                }
            } else if self.last_pos < 0 {
                let beg = self.iter.map_or(0, |it| it.beg);
                if self.empty_pileup2(tid, self.threaded, beg, pos - 1) < 0 {
                    return -1;
                }
            }
        }

        if !o.show_del && cb == i32::from(b'*') {
            return 0;
        }
        self.ks_pileup.extend_from_slice(line);

        if !self.threaded {
            self.direct.extend_from_slice(&self.ks_pileup);
            self.ks_pileup.clear();
        } else if self.discard_ks {
            self.ks_pileup.clear();
        }
        self.last_pos = pos;
        self.last_tid = tid;
        0
    }

    /// `basic_fasta` after [`Self::wants`], given the consensus base and quality.
    fn basic_fasta(&mut self, col: &Col, cb: i32, cq: i32) -> i32 {
        let o = self.o;
        let (tid, pos, nth) = (col.tid, col.pos, col.nth);
        if self.first_pos > pos {
            self.first_pos = pos;
        }

        // next_ref:
        while tid != self.last_tid {
            if self.last_tid != -1 {
                if o.all_bases != 0 {
                    let mut n = if let Some(it) = self.iter {
                        self.last_pos = self.last_pos.max(it.beg - 1);
                        it.end
                    } else {
                        HTS_POS_MAX
                    };
                    n = n.min(tid2len(self.h, self.last_tid)) - self.last_pos;
                    if n > 0 {
                        if self.cref {
                            if self.update_ref(self.last_tid) < 0 {
                                return -1;
                            }
                            for i in 0..n {
                                let b = rbyte(self.rc, self.last_pos + i);
                                self.seq.push(b);
                                self.qual.push(o.ref_qual.wrapping_add(33) as u8);
                            }
                        } else {
                            for _ in 0..n {
                                self.seq.push(b'N');
                                self.qual.push(b'!');
                            }
                        }
                    }
                }
                let name = name_or_null(tid2name(self.h, self.last_tid)).to_vec();
                self.queue_dump(name);
            }
            if self.update_ref(tid) < 0 {
                return -1;
            }
            self.seq.clear();
            self.qual.clear();
            if self.iter.is_none() && o.all_bases > 1 {
                self.last_tid += 1;
                if self.last_tid < tid {
                    self.last_pos = 0;
                    continue;
                }
            }
            self.last_tid = tid;
            self.last_pos = match &self.iter {
                Some(it) => {
                    if o.all_bases != 0 {
                        it.beg
                    } else {
                        pos - 1
                    }
                }
                None => {
                    if o.all_bases != 0 {
                        0
                    } else {
                        pos - 1
                    }
                }
            };
        }

        if !o.show_del && cb == i32::from(b'*') {
            self.last_pos = pos;
            self.last_tid = tid;
            return 0;
        }
        if o.mark_ins && nth != 0 && cb != i32::from(b'*') {
            self.seq.push(b'_');
            self.qual.push(b'_');
        }
        if pos > self.last_pos && (self.last_pos > 0 || o.all_bases != 0) {
            if self.update_ref(tid) < 0 {
                return -1;
            }
            let n = pos - (self.last_pos + 1);
            if self.cref {
                for i in 0..n {
                    let b = rbyte(self.rc, self.last_pos + i);
                    self.seq.push(b);
                }
                let q = if o.fmt == Fmt::Fastq {
                    o.ref_qual.wrapping_add(33) as u8
                } else {
                    0
                };
                self.qual.extend(std::iter::repeat_n(q, n as usize));
            } else {
                self.seq.extend(std::iter::repeat_n(b'N', n as usize));
                let q = if o.fmt == Fmt::Fastq { b'!' } else { 0 };
                self.qual.extend(std::iter::repeat_n(q, n as usize));
            }
        }
        if (nth != 0 && o.show_ins && cb != i32::from(b'*'))
            || cb != i32::from(b'*')
            || (pos > self.last_pos && o.show_del)
        {
            if self.ins_start == -1 {
                self.ins_start = self.seq.len() as i64;
            }
            self.seq.push(cb as u8);
            self.qual.push(cq.min(93).wrapping_add(33) as u8);
        }
        self.last_pos = pos;
        self.last_tid = tid;
        0
    }
}

/// `basic_pileup`'s output line for a column with consensus `cb`, `cq` and `items` (its reads in
/// list order).
fn pileup_line(h: &Header, col: &Col, (cb, cq): (i32, i32), items: &[Item], ks: &mut Vec<u8>) {
    ks.extend_from_slice(name_or_null(tid2name(h, col.tid)));
    ks.push(b'\t');
    kputw(col.pos, ks);
    ks.push(b'\t');
    kputw(i64::from(col.nth), ks);
    ks.push(b'\t');
    kputw(i64::from(col.depth), ks);
    ks.push(b'\t');
    ks.push(cb as u8);
    ks.push(b'\t');
    kputw(i64::from(cq), ks);
    ks.push(b'\t');
    let at = ks.len();
    let d = col.depth.max(0) as usize;
    ks.resize(at + 2 * d + 2, 0);
    let (mut cp, mut qp) = (at, at + d + 1);
    for p in items {
        if cp >= at + d {
            break;
        }
        ks[cp] = if p.flags & I_REV != 0 {
            if p.base == b'*' {
                b'#'
            } else {
                p.base.to_ascii_lowercase()
            }
        } else {
            p.base
        };
        ks[qp] = p.qual.min(93) + 33;
        cp += 1;
        qp += 1;
    }
    ks[at + d] = b'\t';
    ks[at + 2 * d + 1] = b'\n';
}

/// Fast `calculate_consensus_simple` matching `model::simple` bit-for-bit without
/// maintaining the unused `freq` array or running the 4-base inner loop on canonical A/C/G/T.
#[inline]
fn simple_call(items: &[Item], o: &Params) -> (i32, i32) {
    const SEQI_W: [[i32; 4]; 16] = [
        [0, 0, 0, 0],
        [8, 0, 0, 0],
        [0, 8, 0, 0],
        [4, 4, 0, 0],
        [0, 0, 8, 0],
        [4, 0, 4, 0],
        [0, 4, 4, 0],
        [2, 2, 1, 0],
        [0, 0, 0, 8],
        [4, 0, 0, 4],
        [0, 4, 0, 4],
        [2, 2, 0, 2],
        [0, 0, 4, 8],
        [2, 0, 2, 2],
        [0, 2, 2, 2],
        [1, 1, 1, 1],
    ];
    let mut tot_depth = 0i32;
    let mut s = [0u64; 5];
    let use_qual = o.use_qual;
    let min_qual = o.min_qual;
    if !use_qual && min_qual <= 0 {
        let mut c = [0u64; 5];
        for p in items {
            match p.base4 {
                1 => c[0] += 1,
                2 => c[1] += 1,
                4 => c[2] += 1,
                8 => c[3] += 1,
                16.. => c[4] += 1,
                b => {
                    let row = &SEQI_W[usize::from(b)];
                    for k in 0..4 {
                        s[k] = s[k].wrapping_add(row[k] as u64);
                    }
                }
            }
        }
        for k in 0..5 {
            s[k] = s[k].wrapping_add(c[k].wrapping_mul(8));
        }
        tot_depth = items.len() as i32;
    } else {
        for p in items {
            let q = i32::from(p.qual);
            if q < min_qual {
                continue;
            }
            let w = if use_qual { q } else { 1 };
            match p.base4 {
                1 => s[0] = s[0].wrapping_add(8i32.wrapping_mul(w) as i64 as u64),
                2 => s[1] = s[1].wrapping_add(8i32.wrapping_mul(w) as i64 as u64),
                4 => s[2] = s[2].wrapping_add(8i32.wrapping_mul(w) as i64 as u64),
                8 => s[3] = s[3].wrapping_add(8i32.wrapping_mul(w) as i64 as u64),
                b if b < 16 => {
                    let row = &SEQI_W[usize::from(b)];
                    for k in 0..4 {
                        let qq = row[k].wrapping_mul(w);
                        if qq != 0 {
                            s[k] = s[k].wrapping_add(qq as i64 as u64);
                        }
                    }
                }
                _ => s[4] = s[4].wrapping_add(8i32.wrapping_mul(w) as i64 as u64),
            }
            tot_depth += 1;
        }
    }
    let tscore = s[0]
        .wrapping_add(s[1])
        .wrapping_add(s[2])
        .wrapping_add(s[3])
        .wrapping_add(s[4]);
    let (mut call1, mut call2) = (15usize, 15usize);
    let (mut score1, mut score2) = (0u64, 0u64);
    for (i, &sc) in s.iter().enumerate() {
        let c = 1usize << i;
        if score1 < sc {
            score2 = score1;
            call2 = call1;
            score1 = sc;
            call1 = c;
        } else if score2 < sc {
            score2 = sc;
            call2 = c;
        }
    }
    let mut used_score = score1;
    let mut used_base = call1;
    if score2 as f64 >= o.het_fract * score1 as f64 && o.ambig {
        used_base |= call2;
        used_score = used_score.wrapping_add(score2);
    }
    if tot_depth < o.min_depth || (used_score as f64) < o.call_fract * tscore as f64 {
        used_base = if call1 == 16 { 16 } else { 0 };
    }
    const HET: &[u8; 32] = b"NACMGRSVTWYHKDBN*ac?g???t???????";
    let qual = if used_base != 0 {
        model::d2i(100.0 * used_score as f64 / tscore as f64)
    } else {
        0
    };
    (i32::from(HET[used_base]), qual)
}

/// The consensus of every column of `b`, and with `-f pileup` its output lines (what a worker
/// thread does for a [`Pipe`]).
fn call_batch(o: &Opts, h: &Header, b: &mut Batch) {
    let simple = o.model.p.mode == MODE_SIMPLE;
    let mut at = 0usize;
    for col in &b.cols {
        let d = col.depth as usize;
        let items = &b.items[at..at + d];
        at += d;
        let r = if simple {
            simple_call(items, &o.model.p)
        } else {
            o.model.consensus_base(items, col.depth)
        };
        b.res.push(r);
        if o.fmt == Fmt::Pileup {
            if o.show_del || r.0 != i32::from(b'*') {
                pileup_line(h, col, r, items, &mut b.text);
            }
            b.ends.push(b.text.len());
        }
    }
}

/// Per-pileup scratch space kept across regions.
#[derive(Default)]
struct Scratch {
    plp: Plp,
    items: Vec<Item>,
    line: Vec<u8>,
    /// `nm_init`'s decoded bases.
    codes: Vec<u8>,
}

/// The `pileup_loop` callbacks of one context: `readaln2`, `nm_init`, `basic_pileup` /
/// `basic_fasta`. With a [`Pipe`], columns go to its workers for the consensus and the
/// callbacks run here, in order, as their results come back; this needs callbacks that never
/// fail or print (no `-T`), as the walk runs ahead of them.
struct Job<'c, 'a> {
    c: &'c mut Ctx<'a>,
    inp: &'c mut Input,
    /// `sam_read1` (not an iterator): BAM records get its reference range check.
    seq_read: bool,
    n_targets: i32,
    sink: Option<&'c mut dyn Write>,
    werr: bool,
    items: &'c mut Vec<Item>,
    line: &'c mut Vec<u8>,
    codes: &'c mut Vec<u8>,
    pipe: Option<&'c mut Pipe>,
}

impl Job<'_, '_> {
    /// Write the output out once it has grown.
    fn flush_sink(&mut self) {
        if let Some(s) = self.sink.as_mut() {
            if !self.c.dumps.is_empty() {
                self.werr |= !self.c.flush_dumps(&mut **s);
            }
            if self.c.direct.len() >= 1 << 16 {
                self.werr |= s.write_all(&self.c.direct).is_err();
                self.c.direct.clear();
            }
        }
    }

    /// Run the callbacks of a batch of columns back from the workers.
    fn emit(&mut self, b: &Batch) {
        let pileup = self.c.o.fmt == Fmt::Pileup;
        let mut from = 0usize;
        for (i, (col, &(cb, cq))) in b.cols.iter().zip(&b.res).enumerate() {
            let r = if pileup {
                let to = b.ends[i];
                let r = self.c.basic_pileup(col, cb, &b.text[from..to]);
                from = to;
                r
            } else {
                self.c.basic_fasta(col, cb, cq)
            };
            // Without `-T` the callbacks cannot fail.
            debug_assert!(r >= 0);
            self.flush_sink();
        }
    }

    /// Emit what the workers have finished, in order, waiting while too much is in flight;
    /// with `all`, everything sent.
    fn drain(&mut self, all: bool) {
        loop {
            let Some(pipe) = self.pipe.as_mut() else {
                return;
            };
            let wait = all || pipe.over_limit();
            let Some(b) = pipe.next_done(wait) else {
                return;
            };
            self.emit(&b);
            if let Some(pipe) = self.pipe.as_mut() {
                pipe.recycle(b);
            }
        }
    }

    /// After `pileup_loop`: the callbacks of every column it walked have run.
    fn finish(&mut self) {
        if let Some(pipe) = self.pipe.as_mut() {
            pipe.submit();
        }
        self.drain(true);
    }
}

impl Client for Job<'_, '_> {
    fn fetch(&mut self, b: &mut Bam) -> Fetch {
        let o = self.c.o;
        loop {
            match self.inp.next(b) {
                Ok(true) => {}
                Ok(false) => return Fetch::Eof,
                Err(_) => return Fetch::Err,
            }
            if self.seq_read && self.inp.check_range(b, self.n_targets).is_err() {
                return Fetch::Err;
            }
            let f = i32::from(b.flag());
            if o.incl_flags != 0 && f & o.incl_flags == 0 {
                continue;
            }
            if o.excl_flags != 0 && f & o.excl_flags != 0 {
                continue;
            }
            if i32::from(b.mapq()) < o.min_mqual {
                continue;
            }
            return Fetch::Rec;
        }
    }

    fn init(&mut self, r: &mut Read) -> Option<i32> {
        let m = &self.c.o.model;
        if m.p.mode == MODE_SIMPLE {
            return None;
        }
        Some(model::nm_init(&m.p, r, &m.ph2err, self.codes))
    }

    fn out(&mut self, pos: i64, nth: i32) -> Out<'_> {
        if !self.c.wants(pos, nth) {
            return Out::None;
        }
        if let Some(pipe) = self.pipe.as_mut() {
            return Out::Items(pipe.items());
        }
        self.items.clear();
        Out::Items(&mut *self.items)
    }

    fn column(&mut self, plp: &Plp, depth: i32, pos: i64, nth: i32, _is_insert: i32) -> i32 {
        // The walk has put the column's items where `items` said.
        if !self.c.wants(pos, nth) {
            return 0;
        }
        let col = Col {
            tid: plp.head_tid(),
            pos,
            nth,
            depth,
        };
        if let Some(pipe) = self.pipe.as_mut() {
            pipe.push(col);
            self.drain(false);
            return 0;
        }
        let o = self.c.o;
        let (cb, cq) = if o.model.p.mode == MODE_SIMPLE {
            simple_call(self.items, &o.model.p)
        } else {
            o.model.consensus_base(self.items, depth)
        };
        let r = if o.fmt == Fmt::Pileup {
            self.line.clear();
            if o.show_del || cb != i32::from(b'*') {
                pileup_line(self.c.h, &col, (cb, cq), self.items, self.line);
            }
            self.c.basic_pileup(&col, cb, self.line)
        } else {
            self.c.basic_fasta(&col, cb, cq)
        };
        self.flush_sink();
        if r < 0 { -1 } else { 0 }
    }
}

/// `bed_reglist(bed, ALL)` + `fill_reglist_tid`: `(tid, intervals)` in the bucket order of
/// samtools' BED hash (`khash` of strings, FNV-1a).
fn bed_reglist(bed: &Bed, h: &Header) -> Vec<(i32, Vec<(i64, i64)>)> {
    let regions: Vec<_> = bed.chroms().collect();
    let hashes: Vec<u32> = regions.iter().map(|(n, _)| fnv1a_hash(n)).collect();
    let mut out = Vec::new();
    for i in kh_str_order(&hashes) {
        let (name, iv) = regions[i];
        let tid = h
            .parsed()
            .reference_sequences()
            .get_index_of(name)
            .map_or(-1, |t| t as i32);
        if tid < 0 {
            eprintln!(
                "[W::fill_reglist_tid] Region '{}' specifies an unknown reference name",
                String::from_utf8_lossy(name)
            );
            continue;
        }
        out.push((tid, iv.iter().map(|&(b, e)| (b as i64, e as i64)).collect()));
    }
    out
}

/// The bucket order of keys with these hashes inserted one by one into a `khash` table
/// (insertions only: quadratic probing, 0.77 load, power-of-two growth with the in-place
/// kick-out rehash).
fn kh_str_order(hashes: &[u32]) -> Vec<usize> {
    let mut nb: u32 = 0;
    let mut size: u32 = 0;
    let mut upper: u32 = 0;
    let mut keys: Vec<Option<usize>> = Vec::new();
    let up = |n: u32| (f64::from(n) * 0.77 + 0.5) as u32;
    for (k, &hk) in hashes.iter().enumerate() {
        if size >= upper {
            // resize(nb + 1); `nb > 2 * size` (dropping deleted entries) never holds here.
            let mut nn = nb.wrapping_add(1).max(1) - 1;
            nn |= nn >> 1;
            nn |= nn >> 2;
            nn |= nn >> 4;
            nn |= nn >> 8;
            nn |= nn >> 16;
            nn = nn.wrapping_add(1).max(4);
            if size < up(nn) {
                let mut new_empty = vec![true; nn as usize];
                let mut old_live: Vec<bool> = keys.iter().map(Option::is_some).collect();
                keys.resize(nn.max(nb) as usize, None);
                let mask = nn - 1;
                for j in 0..nb {
                    if !old_live[j as usize] {
                        continue;
                    }
                    let mut key = keys[j as usize].take().expect("live key");
                    old_live[j as usize] = false;
                    loop {
                        let mut i = hashes[key] & mask;
                        let mut step = 0u32;
                        while !new_empty[i as usize] {
                            step += 1;
                            i = (i + step) & mask;
                        }
                        new_empty[i as usize] = false;
                        if i < nb && old_live[i as usize] {
                            let other = keys[i as usize].replace(key).expect("live key");
                            old_live[i as usize] = false;
                            key = other;
                        } else {
                            keys[i as usize] = Some(key);
                            break;
                        }
                    }
                }
                keys.truncate(nn as usize);
                nb = nn;
                upper = up(nb);
            }
        }
        let mask = nb - 1;
        let mut i = hk & mask;
        let mut step = 0u32;
        while keys[i as usize].is_some() {
            step += 1;
            i = (i + step) & mask;
        }
        keys[i as usize] = Some(k);
        size += 1;
    }
    keys.into_iter().flatten().collect()
}

/// `next_interval` over the region list.
struct RegIter {
    list: Vec<(i32, Vec<(i64, i64)>)>,
    reg: usize,
    ivl: usize,
}

impl RegIter {
    fn next(&mut self) -> Option<(i32, i64, i64)> {
        if self.reg >= self.list.len() {
            return None;
        }
        let (tid, iv) = &self.list[self.reg];
        let (s, e) = iv.get(self.ivl).copied().unwrap_or((0, 0));
        let tid = *tid;
        self.ivl += 1;
        if self.ivl >= iv.len() {
            self.ivl = 0;
            self.reg += 1;
        }
        Some((tid, s, e))
    }
    fn done(&self) -> bool {
        self.reg >= self.list.len()
    }
}

/// The region list of `--regions-file`, or an error as samtools fails on an empty one.
fn reglist(o: &Opts, h: &Header) -> std::result::Result<Option<RegIter>, Fail> {
    let Some(bed) = &o.bed else { return Ok(None) };
    let list = bed_reglist(bed, h);
    if list.is_empty() {
        return Err(Fail::Failed);
    }
    Ok(Some(RegIter {
        list,
        reg: 0,
        ivl: 0,
    }))
}

fn ref_region(h: &Header, tid: i32, beg: i64, end: i64) -> Region {
    Region::Ref {
        name: tid2name(h, tid).unwrap_or_default().to_vec(),
        start: (beg.max(0) + 1) as u64,
        end: (end < HTS_POS_MAX).then_some(end.max(0) as u64),
    }
}

/// `pileup_loop_serial`
fn serial(
    o: &Opts,
    mut inp: Input,
    mut rc: RefCache,
    indexed: bool,
    out: &mut dyn Write,
) -> std::result::Result<(), Fail> {
    let h = inp.header.clone();
    let h = &h;
    // Consensus workers need callbacks that cannot fail or print (see `Job`), and only run
    // for samx's default threads. `MODE_SIMPLE` without pileup formatting is cheaper inline
    // than copying column items through the channel.
    let piped = o.workers > 0
        && o.ref_fn.is_none()
        && o.nthreads == 0
        && (o.model.p.mode != MODE_SIMPLE || o.fmt == Fmt::Pileup);
    let call = |b: &mut Batch| call_batch(o, h, b);
    std::thread::scope(|s| {
        let mut pipe = piped.then(|| Pipe::start(s, o.workers, &call));
        serial_loop(o, h, &mut inp, &mut rc, indexed, out, pipe.as_mut())
    })
}

/// The body of [`serial`].
fn serial_loop(
    o: &Opts,
    h: &Header,
    inp: &mut Input,
    rc: &mut RefCache,
    indexed: bool,
    out: &mut dyn Write,
    mut pipe: Option<&mut Pipe>,
) -> std::result::Result<(), Fail> {
    let nt = n_targets(h);
    let mut sc = Scratch::default();
    let mut regs = reglist(o, h)?;
    let mut c = Ctx::new(o, h, rc);
    c.discard_ks = c.threaded;
    let mut werr = false;

    if regs.is_none() {
        if let Some(reg) = &o.reg {
            let itr = region::parse(reg, h)
                .ok()
                .and_then(|r| inp.query_region(&r));
            match itr {
                Some(it) => c.iter = Some(it),
                None => {
                    eprintln!("samtools consensus: Failed to parse region \"{reg}\"");
                    return Err(Fail::Failed);
                }
            }
        } else {
            inp.stream_all();
        }
    }

    let result = loop {
        let mut skip = false;
        if let Some(r) = regs.as_mut() {
            c.ks_pileup.clear();
            c.seq.clear();
            c.qual.clear();
            c.last_tid = -1;
            c.last_pos = -1;
            c.iter = None;
            let Some((chr, mut start, mut end)) = r.next() else {
                break Ok(());
            };
            let len = tid2len(h, chr);
            if start > end || start > len {
                eprintln!(
                    "[consensus] Warning: Invalid region \"{}:{start}-{end}\"",
                    String::from_utf8_lossy(name_or_null(tid2name(h, chr)))
                );
                skip = true;
            } else {
                start = start.max(0);
                end = end.min(len);
                match inp.query_region(&ref_region(h, chr, start, end)) {
                    Some(it) => {
                        c.iter = Some(it);
                        c.last_pos = it.beg;
                    }
                    None => {
                        eprintln!(
                            "samtools consensus: Failed to find region \"{}:{start}-{end}\"",
                            String::from_utf8_lossy(name_or_null(tid2name(h, chr)))
                        );
                        break Err(Fail::Failed);
                    }
                }
            }
        }

        if !skip {
            let r = {
                let Scratch {
                    plp,
                    items,
                    line,
                    codes,
                } = &mut sc;
                let mut job = Job {
                    c: &mut c,
                    inp: &mut *inp,
                    seq_read: !indexed,
                    n_targets: nt,
                    sink: Some(&mut *out),
                    werr: false,
                    items,
                    line,
                    codes,
                    pipe: pipe.as_deref_mut(),
                };
                let r = plp::pileup_loop(&mut job, plp);
                job.finish();
                werr |= job.werr;
                r
            };
            if r < 0 {
                break Err(Fail::Failed);
            }
            if o.fmt == Fmt::Pileup {
                if o.all_bases != 0 {
                    let tid = c.iter.map_or(c.last_tid, |it| it.tid);
                    let mut len = tid2len(h, tid);
                    let mut pos = c.last_pos;
                    if let Some(it) = c.iter {
                        len = it.end.min(len);
                        pos = it.beg.max(pos);
                    }
                    if c.empty_pileup2(tid, false, pos, len) < 0 {
                        break Err(Fail::Failed);
                    }
                }
                let mut failed = false;
                while c.iter.is_none() && o.all_bases > 1 {
                    c.last_tid += 1;
                    if c.last_tid >= nt {
                        break;
                    }
                    let len = i64::from(tid2len(h, c.last_tid) as i32);
                    if c.empty_pileup2(c.last_tid, false, 0, len) < 0 {
                        failed = true;
                        break;
                    }
                }
                if failed {
                    break Err(Fail::Failed);
                }
            } else if let Err(e) = fasta_tail(&mut c, nt) {
                break Err(e);
            }
            werr |= !c.flush_dumps(&mut *out);
            if c.direct.len() >= 1 << 16 {
                werr |= out.write_all(&c.direct).is_err();
                c.direct.clear();
            }
        }
        match &regs {
            Some(r) if !r.done() => {}
            _ => break Ok(()),
        }
    };
    werr |= !c.flush_dumps(&mut *out);
    werr |= out.write_all(&c.direct).is_err();
    c.direct.clear();
    if werr {
        return Err(Fail::Failed);
    }
    result
}

/// The FASTA/FASTQ end of `pileup_loop_serial` (`next_ref_q`).
fn fasta_tail(c: &mut Ctx, nt: i32) -> std::result::Result<(), Fail> {
    let o = c.o;
    let h = c.h;
    loop {
        if o.all_bases != 0 {
            let tid = c.iter.map_or(c.last_tid, |it| it.tid);
            let mut len = tid2len(h, tid);
            let mut pos = c.last_pos;
            if let Some(it) = c.iter {
                len = it.end.min(len);
                pos = it.beg.max(pos);
                c.last_tid = it.tid;
            }
            if pos < len {
                if c.update_ref(c.last_tid) < 0 {
                    return Err(Fail::Failed);
                }
                while pos < len {
                    pos += 1;
                    let b = if c.cref { rbyte(c.rc, pos - 1) } else { b'N' };
                    c.seq.push(b);
                    c.qual
                        .push((if c.cref { o.ref_qual } else { 0 }).wrapping_add(33) as u8);
                }
            }
        }
        if c.last_tid >= 0 {
            let tid = c.iter.map_or(c.last_tid, |it| it.tid);
            let len = i64::from(tid2len(h, tid) as i32);
            let rname = name_or_null(tid2name(h, c.last_tid));
            let name = match c.iter {
                Some(it) if it.beg > 0 || it.end < len => {
                    let mut v = rname.to_vec();
                    v.extend_from_slice(format!(":{}-{}", it.beg + 1, it.end.min(len)).as_bytes());
                    trunc1023(v)
                }
                _ => trunc1023(rname.to_vec()),
            };
            c.queue_dump(name);
        }
        if c.iter.is_none() && o.all_bases > 1 {
            c.last_tid += 1;
            if c.last_tid < nt {
                c.last_pos = 0;
                c.seq.clear();
                c.qual.clear();
                continue;
            }
        }
        return Ok(());
    }
}

/// What a block job leaves for the main thread.
struct BlockRes {
    ks_pileup: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
    ins_start: i64,
    first_pos: i64,
    last_pos: i64,
    tid: i32,
    start: i64,
    end: i64,
    /// A read stopped the block's pileup ([`plp::PILEUP_STUCK`], message printed).
    stuck: bool,
}

/// `pileup_job`: one block on a worker.
fn pileup_job(
    o: &Opts,
    h: &Header,
    inp: &mut Input,
    rc: &mut RefCache,
    sc: &mut Scratch,
    (tid, start, end): (i32, i64, i64),
) -> BlockRes {
    let mut c = Ctx::new(o, h, rc);
    c.tid = tid;
    c.start = start;
    c.end = end;
    c.first_pos = HTS_POS_MAX;
    c.iter = inp.query_region(&ref_region(h, tid, start, end));
    let mut stuck = false;
    if c.iter.is_some() {
        let Scratch {
            plp,
            items,
            line,
            codes,
        } = sc;
        let mut job = Job {
            c: &mut c,
            inp: &mut *inp,
            seq_read: false,
            n_targets: n_targets(h),
            sink: None,
            werr: false,
            items,
            line,
            codes,
            pipe: None,
        };
        // samtools ignores the result here; a stuck read is samx's own stop.
        stuck = plp::pileup_loop(&mut job, plp) == plp::PILEUP_STUCK;
    }
    if o.fmt == Fmt::Pileup && c.last_pos < c.end && o.all_bases != 0 {
        let beg = c.iter.map_or(0, |it| it.beg).max(c.last_pos);
        let _ = c.empty_pileup2(c.tid, true, beg, c.end);
    }
    BlockRes {
        ks_pileup: std::mem::take(&mut c.ks_pileup),
        seq: std::mem::take(&mut c.seq),
        qual: std::mem::take(&mut c.qual),
        ins_start: c.ins_start,
        first_pos: c.first_pos,
        last_pos: c.last_pos,
        tid: c.tid,
        start: c.start,
        end: c.end,
        stuck,
    }
}

/// `ref_or_Ns`
#[allow(clippy::too_many_arguments)]
fn ref_or_ns(
    o: &Opts,
    h: &Header,
    rc: &mut RefCache,
    tid: i32,
    seq: &mut Vec<u8>,
    qual: &mut Vec<u8>,
    pos: i64,
    nlen: i64,
) -> i32 {
    let n = nlen.max(0) as usize;
    if o.ref_fn.is_some() {
        let mut cref = false;
        if update_ref(o, h, rc, &mut cref, tid) < 0 {
            return -1;
        }
        for i in 0..n as i64 {
            seq.push(rbyte(rc, pos + i));
        }
        if o.fmt == Fmt::Fastq {
            qual.extend(std::iter::repeat_n(o.ref_qual.wrapping_add(33) as u8, n));
        }
    } else {
        seq.extend(std::iter::repeat_n(b'N', n));
        if o.fmt == Fmt::Fastq {
            qual.extend(std::iter::repeat_n(b'!', n));
        }
    }
    0
}

/// `append_cons`
#[allow(clippy::too_many_arguments)]
fn append_cons(
    o: &Opts,
    h: &Header,
    rc: &mut RefCache,
    c: &BlockRes,
    seq: &mut Vec<u8>,
    qual: &mut Vec<u8>,
    used_start: &mut i64,
    used_end: &mut i64,
) -> i32 {
    if o.all_bases != 0 || *used_start >= 0 {
        let nlen = if c.ins_start == -1 {
            c.end - c.start
        } else {
            c.first_pos - c.start - 1
        };
        if nlen != 0 {
            if ref_or_ns(o, h, rc, c.tid, seq, qual, c.start, nlen) < 0 {
                return -1;
            }
            if *used_start == -1 {
                *used_start = 0;
            }
            if o.all_bases != 0 {
                *used_end = seq.len() as i64;
            }
        }
    }
    let skip = if c.ins_start >= 0 {
        c.ins_start as usize
    } else {
        0
    };
    let ks_seq = c.seq.get(skip..).unwrap_or(&[]);
    let ks_qual = c.qual.get(skip..).unwrap_or(&[]);
    if !ks_seq.is_empty() {
        seq.extend_from_slice(ks_seq);
        qual.extend_from_slice(ks_qual);
        let nlen = c.end - c.last_pos;
        *used_end = seq.len() as i64;
        *used_start = 0;
        if nlen != 0 {
            if ref_or_ns(o, h, rc, c.tid, seq, qual, c.last_pos, nlen) < 0 {
                return -1;
            }
            if o.all_bases != 0 {
                *used_end = seq.len() as i64;
            }
        }
    }
    0
}

/// For each reference, whether `sam_itr_queryi(idx, tid, 0, HTS_POS_MAX)` is finished at once
/// (the index has no data for it). On any index-load error, returns `vec![false; n]`
/// conservatively so contigs are never silently dropped.
fn whole_finished(fname: &str, fmt: Format, n: usize) -> Vec<bool> {
    let (data_path, explicit_idx) = match fname.split_once("##idx##") {
        Some((p, i)) => (p, Some(i)),
        None => (fname, None),
    };
    match fmt {
        Format::Cram => match region::load_crai(data_path, explicit_idx) {
            Ok(idx) => {
                let mut has = vec![false; n];
                for r in &idx {
                    if let Some(t) = r.reference_sequence_id()
                        && t < n
                    {
                        has[t] = true;
                    }
                }
                has.into_iter().map(|x| !x).collect()
            }
            Err(_) => vec![false; n],
        },
        _ => match samx_core::rawbam::load_index(data_path, explicit_idx) {
            Ok(idx) => {
                let n_idx = idx.reference_sequences().count();
                (0..n)
                    .map(|t| {
                        t >= n_idx
                            || samx_core::rawbam::query_chunks(
                                idx.as_ref(),
                                t,
                                0,
                                HTS_POS_MAX as u64,
                            )
                            .map_or(true, |c| c.is_empty())
                    })
                    .collect()
            }
            Err(_) => vec![false; n],
        },
    }
}

/// One output unit of `pileup_loop_parallel`, in output order.
enum Unit {
    /// A reference without data, printed whole with `-aa`.
    Empty(i32),
    /// A reference or region: its FASTA name and its blocks (indices into the job list).
    Blocks {
        name: Vec<u8>,
        jobs: std::ops::Range<usize>,
    },
}

struct Shared {
    next: usize,
    consumed: usize,
    results: Vec<Option<BlockRes>>,
    panicked: bool,
}

/// `pileup_loop_parallel`
fn parallel(
    o: &Opts,
    fname: &str,
    inp0: Input,
    mut rc0: RefCache,
    in_opts: &InputOpts,
    out: &mut dyn Write,
) -> std::result::Result<(), Fail> {
    let h = inp0.header.clone();
    let h = &h;
    let nt = n_targets(h);
    let nthreads = o.nthreads.max(1) as usize;

    // Worker inputs and shared reference handle, opened up front as samtools does.
    let mut workers: Vec<(Input, RefCache)> = Vec::with_capacity(nthreads);
    let fmt = inp0.format;
    let mut first = Some(inp0);
    for _ in 0..nthreads {
        let inp = match first.take() {
            Some(i) => i,
            None => open_input(fname, true, in_opts).map_err(|_| Fail::Failed)?,
        };
        workers.push((inp, rc0.clone_handle()));
    }

    // The plan: units in output order and the blocks to pile up.
    let mut units: Vec<Unit> = Vec::new();
    let mut jobs: Vec<(i32, i64, i64)> = Vec::new();
    let span = i64::from(o.span);
    let mut add_blocks = |units: &mut Vec<Unit>, name: Vec<u8>, chr: i32, start: i64, end: i64| {
        let j0 = jobs.len();
        let mut sub = start;
        while sub < end {
            jobs.push((chr, sub, (sub + span).min(end)));
            sub += span;
        }
        units.push(Unit::Blocks {
            name,
            jobs: j0..jobs.len(),
        });
    };
    let region_name = |chr: i32, start: i64, end: i64| -> Vec<u8> {
        let len = tid2len(h, chr);
        let n = name_or_null(tid2name(h, chr)).to_vec();
        if start <= 0 && end >= len {
            trunc1023(n)
        } else {
            let mut v = n;
            v.extend_from_slice(format!(":{}-{end}", start + 1).as_bytes());
            trunc1023(v)
        }
    };
    if let Some(reg) = &o.reg {
        let r = region::parse(reg, h).ok();
        let Some(Region::Ref { name, start, end }) = r else {
            eprintln!("samtools consensus: Failed to parse region \"{reg}\"");
            return Err(Fail::Failed);
        };
        let chr = h
            .parsed()
            .reference_sequences()
            .get_index_of(name.as_slice())
            .map_or(-1, |t| t as i32);
        let len = tid2len(h, chr);
        let start = (start as i64 - 1).max(0);
        let end = end.map_or(HTS_POS_MAX, |e| e as i64).min(len);
        add_blocks(&mut units, region_name(chr, start, end), chr, start, end);
    } else if let Some(mut r) = reglist(o, h)? {
        while let Some((chr, start, end)) = r.next() {
            let len = tid2len(h, chr);
            if start > end || start > len {
                eprintln!(
                    "[consensus] Warning: Invalid region \"{}:{start}-{end}\"",
                    String::from_utf8_lossy(name_or_null(tid2name(h, chr)))
                );
                continue;
            }
            let (start, end) = (start.max(0), end.min(len));
            add_blocks(&mut units, region_name(chr, start, end), chr, start, end);
        }
    } else {
        let fin = whole_finished(fname, fmt, nt as usize);
        for chr in 0..nt {
            if fin[chr as usize] {
                if o.all_bases > 1 {
                    units.push(Unit::Empty(chr));
                }
                continue;
            }
            let n = trunc1023(name_or_null(tid2name(h, chr)).to_vec());
            add_blocks(&mut units, n, chr, 0, tid2len(h, chr));
        }
    }

    let shared = Mutex::new(Shared {
        next: 0,
        consumed: 0,
        results: (0..jobs.len()).map(|_| None).collect(),
        panicked: false,
    });
    let cv = Condvar::new();
    let window = 2 * nthreads;
    let jobs = &jobs;
    let mut werr = false;
    let mut failed = false;

    std::thread::scope(|s| {
        for (mut inp, mut rc) in workers.drain(..) {
            let (shared, cv) = (&shared, &cv);
            s.spawn(move || {
                struct PanicGuard<'a> {
                    shared: &'a Mutex<Shared>,
                    cv: &'a Condvar,
                    done: bool,
                }
                impl Drop for PanicGuard<'_> {
                    fn drop(&mut self) {
                        if !self.done {
                            let mut g = self.shared.lock().unwrap_or_else(|e| e.into_inner());
                            g.panicked = true;
                            g.next = g.results.len();
                            self.cv.notify_all();
                        }
                    }
                }
                let mut guard = PanicGuard {
                    shared,
                    cv,
                    done: false,
                };
                let mut sc = Scratch::default();
                loop {
                    let k = {
                        let mut g = shared.lock().unwrap_or_else(|e| e.into_inner());
                        loop {
                            if g.panicked || g.next >= jobs.len() {
                                guard.done = true;
                                return;
                            }
                            if g.next < g.consumed + window {
                                break;
                            }
                            g = cv.wait(g).unwrap_or_else(|e| e.into_inner());
                        }
                        g.next += 1;
                        g.next - 1
                    };
                    let r = pileup_job(o, h, &mut inp, &mut rc, &mut sc, jobs[k]);
                    let mut g = shared.lock().unwrap_or_else(|e| e.into_inner());
                    g.results[k] = Some(r);
                    cv.notify_all();
                }
            });
        }

        let mut buf: Vec<u8> = Vec::new();
        let take = |k: usize| -> Option<BlockRes> {
            let mut g = shared.lock().unwrap_or_else(|e| e.into_inner());
            loop {
                if let Some(r) = g.results[k].take() {
                    g.consumed = k + 1;
                    cv.notify_all();
                    return Some(r);
                }
                if g.panicked {
                    return None;
                }
                g = cv.wait(g).unwrap_or_else(|e| e.into_inner());
            }
        };
        'units: for u in &units {
            match u {
                Unit::Empty(chr) => {
                    let rlen = tid2len(h, *chr);
                    if o.fmt == Fmt::Pileup {
                        let mut c = Ctx::new(o, h, &mut rc0);
                        let r = c.empty_pileup2(*chr, false, 0, rlen);
                        buf.extend_from_slice(&c.direct);
                        if r < 0 {
                            failed = true;
                            break;
                        }
                    } else {
                        let res = BlockRes {
                            ks_pileup: Vec::new(),
                            seq: Vec::new(),
                            qual: Vec::new(),
                            ins_start: -1,
                            first_pos: 0,
                            last_pos: 0,
                            tid: *chr,
                            start: 0,
                            end: rlen,
                            stuck: false,
                        };
                        let (mut seq, mut qual) = (Vec::new(), Vec::new());
                        let (mut us, mut ue) = (-1i64, 0i64);
                        append_cons(o, h, &mut rc0, &res, &mut seq, &mut qual, &mut us, &mut ue);
                        let name = name_or_null(tid2name(h, *chr)).to_vec();
                        if !dump_fastq(
                            o,
                            &mut buf,
                            &mut |b: &mut Vec<u8>| flush_to(&mut *out, b),
                            &name,
                            &seq,
                            rlen.max(0) as usize,
                            &qual,
                        ) {
                            werr = true;
                            buf.clear();
                            break 'units;
                        }
                    }
                }
                Unit::Blocks { name, jobs: js } => {
                    let (mut seq, mut qual) = (Vec::new(), Vec::new());
                    let (mut us, mut ue) = (-1i64, 0i64);
                    for k in js.clone() {
                        let Some(r) = take(k) else {
                            failed = true;
                            break 'units;
                        };
                        if r.stuck {
                            failed = true;
                            break 'units;
                        }
                        if o.fmt == Fmt::Pileup {
                            buf.extend_from_slice(&r.ks_pileup);
                        } else {
                            append_cons(o, h, &mut rc0, &r, &mut seq, &mut qual, &mut us, &mut ue);
                        }
                        if buf.len() >= 1 << 16 {
                            if out.write_all(&buf).is_err() {
                                werr = true;
                                buf.clear();
                                break 'units;
                            }
                            buf.clear();
                        }
                    }
                    if o.fmt != Fmt::Pileup
                        && !dump_fastq(
                            o,
                            &mut buf,
                            &mut |b: &mut Vec<u8>| flush_to(&mut *out, b),
                            name,
                            &seq,
                            ue.max(0) as usize,
                            &qual,
                        )
                    {
                        werr = true;
                        buf.clear();
                        break 'units;
                    }
                }
            }
            if buf.len() >= 1 << 16 {
                if out.write_all(&buf).is_err() {
                    werr = true;
                    buf.clear();
                    break 'units;
                }
                buf.clear();
            }
        }
        if !werr && !buf.is_empty() {
            werr |= out.write_all(&buf).is_err();
        }
        // Let the workers finish (or stop early after a failure).
        let mut g = shared.lock().unwrap_or_else(|e| e.into_inner());
        g.next = jobs.len();
        g.consumed = jobs.len();
        cv.notify_all();
    });
    if failed || werr {
        return Err(Fail::Failed);
    }
    Ok(())
}
