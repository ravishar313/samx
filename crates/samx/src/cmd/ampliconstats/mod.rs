//! `samx ampliconstats`: a port of samtools 1.25 `amplicon_stats.c`.
//!
//! Reads are assigned to amplicons from the primer BED (read with `ampliconclip`'s reader) by
//! where they start and end; per-file (`F…`) and combined (`C…`) statistics are printed in
//! samtools' format, byte for byte ([`stats`]).

pub mod fuzzing;
mod khash;
pub mod stats;

use std::io::{IsTerminal, Write};

use anyhow::Result;
use samx_core::header::{Header, line_tag};
use samx_core::sort::record::{RawRecord, ReadError};
use samx_core::sort::{Input, OutKind};

use super::ampliconclip::bed;
use super::htsopts::{self, Ev, Global};
use stats::{Args, Dump, Lookup, MAX_DEPTH, Ref, Stats};

const INPUT_FMT_OPTION: u32 = htsopts::code::INPUT_FMT_OPTION;
const REFERENCE: u32 = htsopts::code::REFERENCE;
const WRITE_INDEX: u32 = htsopts::code::WRITE_INDEX;
const VERBOSITY: u32 = htsopts::code::VERBOSITY;
const BAD: u32 = '?' as u32;

/// `loptions`: `SAM_OPT_GLOBAL_OPTIONS('I', 0, '-', '-', 0, '@')` and the command's own.
const LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, 'I' as u32),
    ("input-fmt-option", true, INPUT_FMT_OPTION),
    ("output-fmt", true, BAD),
    ("output-fmt-option", true, BAD),
    ("reference", true, REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, WRITE_INDEX),
    ("verbosity", true, VERBOSITY),
    ("help", false, 'h' as u32),
    ("flag-require", true, 'f' as u32),
    ("flag-filter", true, 'F' as u32),
    ("min-depth", true, 'd' as u32),
    ("output", true, 'o' as u32),
    ("pos-margin", true, 'm' as u32),
    ("use-sample-name", false, 's' as u32),
    ("max-amplicons", true, 'a' as u32),
    ("max-amplicon-length", true, 'l' as u32),
    ("tlen-adjust", true, 't' as u32),
    ("tcoord-min-count", true, 'c' as u32),
    ("tcoord-bin", true, 'b' as u32),
    ("depth-bin", true, 'D' as u32),
    ("single-ref", false, 'S' as u32),
];

const SHORT: &str = "?hf:F:@:p:m:d:sa:l:t:o:c:b:D:S";

fn usage_text(args: &Args) -> String {
    format!(
        r#"
Usage: samtools ampliconstats [options] primers.bed *.bam > astats.txt

Options:
  -f, --required-flag STR|INT
               Only include reads with all of the FLAGs present [0x{:X}]
  -F, --filter-flag STR|INT
               Only include reads with none of the FLAGs present [0x{:X}]
  -a, --max-amplicons INT
               Change the maximum number of amplicons permitted [1000]
  -l, --max-amplicon-length INT
               Change the maximum length of an individual amplicon [1000]
  -d, --min-depth INT[,INT]...
               Minimum base depth(s) to consider position covered [{}]
  -m, --pos-margin INT
               Margin of error for matching primer positions [{}]
  -o, --output FILE
               Specify output file [stdout if unset]
  -s, --use-sample-name
               Use the sample name from the first @RG header line
  -t, --tlen-adjust INT
               Add/subtract from TLEN; use when clipping but no fixmate step
  -b, --tcoord-bin INT
               Bin template start,end positions into multiples of INT[1]
  -c, --tcoord-min-count INT
               Minimum template start,end frequency for recording [10]
  -D, --depth-bin FRACTION
               Merge FDP values within +/- FRACTION together
  -S, --single-ref
               Force single-ref (<=1.12) output format
  -I, --input-fmt FORMAT[,OPT[=VAL]]...
               Specify input format (SAM, BAM, CRAM)
      --input-fmt-option OPT[=VAL]
               Specify a single input file format option in the form
               of OPTION or OPTION=VALUE
      --reference FILE
               Reference sequence FASTA FILE [null]
  -@, --threads INT
               Number of additional threads to use [0]

See https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS
for more details.
"#,
        args.flag_require,
        args.flag_filter & 0xffff,
        args.min_depth[0],
        args.max_delta
    )
}

fn usage_err(args: &Args) {
    let _ = std::io::stdout().flush();
    eprint!("{}", usage_text(args));
}

/// argv after GNU getopt's permutation (options first), from `argv[0]` = "ampliconstats":
/// what samtools prints as its command line.
fn permuted(args: &[String]) -> Vec<String> {
    let sb = SHORT.as_bytes();
    let takes = |ch: u8| -> Option<bool> {
        let p = sb.iter().position(|&b| b == ch && ch != b':')?;
        Some(sb.get(p + 1) == Some(&b':'))
    };
    let mut tokens = Vec::new();
    let mut nonopts = Vec::new();
    let mut tail: Option<Vec<String>> = None;
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "--" {
            tail = Some(args[i..].to_vec());
            break;
        }
        if let Some(body) = a.strip_prefix("--") {
            tokens.push(a.clone());
            let name = body.split_once('=').map_or(body, |(n, _)| n);
            let has_value = body.contains('=');
            let exact = LONG.iter().find(|(n, _, _)| *n == name);
            let found = exact.or_else(|| LONG.iter().find(|(n, _, _)| n.starts_with(name)));
            if let Some(&(_, true, _)) = found
                && !has_value
                && i < args.len()
            {
                tokens.push(args[i].clone());
                i += 1;
            }
        } else if a.len() > 1 && a.starts_with('-') {
            tokens.push(a.clone());
            let b = a.as_bytes();
            let mut k = 1;
            while k < b.len() {
                match takes(b[k]) {
                    Some(true) => {
                        if k + 1 == b.len() && i < args.len() {
                            tokens.push(args[i].clone());
                            i += 1;
                        }
                        break;
                    }
                    Some(false) => k += 1,
                    None => break,
                }
            }
        } else {
            nonopts.push(a.clone());
        }
    }
    let mut argv = vec!["ampliconstats".to_string()];
    argv.extend(tokens);
    if let Some(t) = tail {
        argv.push("--".into());
        argv.extend(nonopts);
        argv.extend(t);
    } else {
        argv.extend(nonopts);
    }
    argv
}

/// `stringify_argv`: joined by spaces, tabs turned into spaces.
fn stringify(argv: &[String]) -> String {
    argv.join(" ").replace('\t', " ")
}

pub fn run(argv: &[String]) -> Result<u8> {
    let mut args = Args::default();
    let oargs = args.clone();
    let parsed = htsopts::getopt(argv, SHORT, LONG);
    let mut ga = Global::default();
    let mut use_sample_name = false;
    let mut out: Option<std::fs::File> = None;
    for ev in parsed.events {
        let (c, optarg) = match ev {
            Ev::Opt(c, a) => (c, a.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = std::io::stdout().flush();
                eprintln!("ampliconstats: {m}");
                usage_err(&oargs);
                return Ok(1);
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'f' => {
                let f = super::view::util::bam_str2flag(&optarg);
                if f < 0 {
                    eprintln!("samtools ampliconstats: Unknown flag '{optarg}'\n");
                    return Ok(1);
                }
                args.flag_require = f as u32;
            }
            'F' => {
                let f = super::view::util::bam_str2flag(&optarg);
                if args.flag_filter & 0x10000 != 0 {
                    args.flag_filter = 0;
                }
                if f < 0 {
                    eprintln!("samtools ampliconstats: Unknown flag '{optarg}'\n");
                    return Ok(1);
                }
                args.flag_filter |= f as u32;
            }
            'm' => args.max_delta = htsopts::atoi(&optarg),
            'D' => args.depth_bin = super::stats::cfmt::atof(&optarg),
            'd' => {
                let mut cp = optarg.as_bytes();
                let mut d = 0;
                loop {
                    let (n, used) = super::stats::cfmt::strtol10(cp);
                    args.min_depth[d] = n as i32;
                    d += 1;
                    if cp.get(used) != Some(&b',') || d >= MAX_DEPTH {
                        break;
                    }
                    cp = &cp[used + 1..];
                }
            }
            'a' => args.max_amp = htsopts::atoi(&optarg).wrapping_add(1),
            'l' => args.max_amp_len = htsopts::atoi(&optarg).wrapping_add(1),
            'c' => args.tcoord_min_count = htsopts::atoi(&optarg),
            'b' => {
                args.tcoord_bin = htsopts::atoi(&optarg);
                if args.tcoord_bin < 1 {
                    args.tcoord_bin = 1;
                }
            }
            't' => args.tlen_adj = htsopts::atoi(&optarg),
            's' => use_sample_name = true,
            'o' => match samx_core::io::create_file(&optarg) {
                Ok(f) => out = Some(f),
                Err(e) => {
                    eprintln!("{optarg}: {}", samx_core::sort::errno_text(&e));
                    return Ok(1);
                }
            },
            'S' => args.multi_ref = false,
            '?' => {
                usage_err(&oargs);
                return Ok(1);
            }
            'h' => {
                let _ = write!(std::io::stdout(), "{}", usage_text(&oargs));
                return Ok(0);
            }
            'I' => {
                // hts_parse_format(&ga.in): only checked; reading detects the format itself.
                let (mut f, mut o) = (None, Vec::new());
                if htsopts::parse_out_format(&mut f, &mut o, &optarg) {
                    ga.in_opts.extend(o);
                } else {
                    usage_err(&oargs);
                }
            }
            _ => {
                // parse_sam_global_opt failing prints the usage, and parsing carries on.
                if !ga.apply(c, &optarg) {
                    usage_err(&oargs);
                }
            }
        }
    }
    let pos = &parsed.positional;
    if pos.is_empty() {
        let _ = write!(std::io::stdout(), "{}", usage_text(&oargs));
        return Ok(0);
    }
    if pos.len() == 1 && std::io::stdin().is_terminal() {
        usage_err(&oargs);
        return Ok(1);
    }
    let bedfile = &pos[0];
    let bed = match bed::load(bedfile, true, false) {
        Ok(b) => b,
        Err(e) => {
            let m = e.message(bedfile);
            if !m.is_empty() {
                eprintln!("{m}");
            }
            eprintln!(
                "samtools ampliconstats: Could not read file \"{bedfile}\": No such file or directory"
            );
            return Ok(1);
        }
    };
    if bed.refs.len() > 1 && !args.multi_ref {
        eprintln!(
            "samtools ampliconstats: Single-ref mode is not permitted for BED files\n\
             containing more than one reference."
        );
        return Ok(1);
    }
    let cl = stringify(&permuted(argv));
    let files: Vec<String> = if pos.len() == 1 {
        vec!["-".into()]
    } else {
        pos[1..].to_vec()
    };
    let sink: Box<dyn Write> = match out {
        Some(f) => Box::new(std::io::BufWriter::with_capacity(1 << 16, f)),
        None => Box::new(std::io::BufWriter::with_capacity(
            1 << 16,
            std::io::stdout().lock(),
        )),
    };
    let mut run = Run {
        args,
        ga,
        use_sample_name,
        out: sink,
        buf: Vec::with_capacity(1 << 16),
    };
    let ok = run.amplicon_stats(&bed, &files, &cl);
    let flushed = run.flush().is_ok();
    // samtools returns -1 from main on any failure here: exit status 255.
    Ok(if ok.is_ok() && flushed { 0 } else { 255 })
}

struct Run {
    args: Args,
    ga: Global,
    use_sample_name: bool,
    out: Box<dyn Write>,
    buf: Vec<u8>,
}

/// `sam_hdr_find_tag_id(h, "RG", NULL, NULL, "SM")`: the first `@RG` line's `SM`.
fn sample_name(header: &Header) -> Option<Vec<u8>> {
    let line = header
        .text()
        .split(|&b| b == b'\n')
        .find(|l| l.starts_with(b"@RG\t"))?;
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    line_tag(line, b"SM").map(<[u8]>::to_vec)
}

/// The file name without its directory and a `.bam` / `.sam` / `.cram` suffix.
fn name_from_path(path: &str) -> Vec<u8> {
    let b = path.as_bytes();
    let start = b
        .iter()
        .rposition(|&c| samx_core::io::is_path_sep(c))
        .map_or(0, |p| p + 1);
    let rest = &b[start..];
    let mut end = rest.len();
    if let Some(dot) = rest.iter().rposition(|&c| c == b'.') {
        let ext = &rest[dot..];
        if ext == b".bam" || ext == b".sam" || ext == b".cram" {
            end = dot;
        }
    }
    rest[..end.min(8191)].to_vec()
}

impl Run {
    fn flush(&mut self) -> std::io::Result<()> {
        self.out.write_all(&self.buf)?;
        self.buf.clear();
        self.out.flush()
    }

    fn maybe_flush(&mut self) -> std::io::Result<()> {
        if self.buf.len() >= 1 << 16 {
            self.out.write_all(&self.buf)?;
            self.buf.clear();
        }
        Ok(())
    }

    fn open(&self, path: &str, threads: usize) -> Result<(Input, Header), ()> {
        if htsopts::garbage_text_input(path) {
            // htslib finds no header; ampliconstats exits without a word.
            return Err(());
        }
        let exec_format_error = if path == "-" {
            htsopts::stdin_exec_format_error()
        } else {
            htsopts::hopen_exec_format_error(path)
        };
        if exec_format_error {
            eprintln!(
                "samtools ampliconstats: Cannot open input file \"{path}\": Exec format error"
            );
            return Err(());
        }
        match Input::open(path, self.ga.input_reference(), threads) {
            // Text htslib does not recognise (standard input reopened mid-record after the
            // first open, say): `sam_hdr_read` fails and ampliconstats exits without a word.
            Ok((i, _)) if i.is_unrecognised() => Err(()),
            Ok((mut i, h)) => {
                i.set_decode_md(super::ampliconclip::decode_md(&self.ga));
                i.set_ignore_md5(self.ga.ignore_md5());
                if let Some(p) = self.ga.name_prefix() {
                    i.set_raw_name_prefix(p.as_bytes());
                }
                i.set_filter(self.ga.input_filter(&h));
                Ok((i, h))
            }
            Err(samx_core::sort::OpenError::Open(e)) => {
                eprintln!(
                    "samtools ampliconstats: Cannot open input file \"{path}\": {}",
                    samx_core::sort::errno_text(&e)
                );
                Err(())
            }
            Err(samx_core::sort::OpenError::Header) => Err(()),
        }
    }

    /// `amplicon_stats`
    fn amplicon_stats(&mut self, bed: &bed::Bed, files: &[String], cl: &str) -> Result<(), ()> {
        let args = self.args.clone();
        // Report the initial SS header from the BED and the first file's header.
        let (_, header) = self.open(&files[0], 1)?;
        let nref = header.parsed().reference_sequences().len();
        let names = samx_core::raw::ref_names(&header);
        let lens: Vec<i64> = header
            .parsed()
            .reference_sequences()
            .values()
            .map(|r| r.length().get() as i64)
            .collect();
        let mut refs: Vec<Ref> = (0..nref).map(|_| Ref::default()).collect();
        let o = &mut self.buf;
        o.extend_from_slice(b"# Summary statistics, used for scaling the plots.\n");
        o.extend_from_slice(b"SS\tSamtools version: 1.25\n");
        o.extend_from_slice(format!("SS\tCommand line: {cl}\n").as_bytes());
        o.extend_from_slice(format!("SS\tNumber of files:\t{}\n", files.len()).as_bytes());
        for (i, name) in names.iter().enumerate() {
            let Some(bi) = bed.find(name) else { continue };
            let (key, sites) = &bed.refs[bi];
            let r = &mut refs[i];
            r.name = key.clone();
            r.sites = Some(bi);
            r.namp = stats::count_amplicon(sites);
            r.amp = vec![stats::Amplicon::default(); sites.bp.len()];
            if args.multi_ref {
                o.extend_from_slice(b"SS\tNumber of amplicons:\t");
                o.extend_from_slice(key);
                o.extend_from_slice(format!("\t{}\n", r.namp).as_bytes());
            } else {
                o.extend_from_slice(format!("SS\tNumber of amplicons:\t{}\n", r.namp).as_bytes());
            }
            // get_ref_len: the first @SQ of that name.
            let len = names
                .iter()
                .position(|n| *n == &key[..])
                .map_or(-1, |t| lens[t]);
            r.len = len;
            if args.multi_ref {
                o.extend_from_slice(b"SS\tReference length:\t");
                o.extend_from_slice(key);
                o.extend_from_slice(format!("\t{len}\n").as_bytes());
            } else {
                o.extend_from_slice(format!("SS\tReference length:\t{len}\n").as_bytes());
            }
            let l = Stats::alloc(len, r.namp, args.max_amp, args.max_amp_len);
            let g = Stats::alloc(len, r.namp, args.max_amp, args.max_amp_len);
            match (l, g) {
                (Some(l), Some(g)) => {
                    r.lstats = Some(Box::new(l));
                    r.gstats = Some(Box::new(g));
                }
                _ => return Err(()),
            }
        }
        drop(header);
        o.extend_from_slice(b"SS\tEnd of summary\n");

        let mut offset = 0usize;
        for (i, r) in refs.iter_mut().enumerate() {
            let Some(bi) = r.sites else { continue };
            r.first_amp = offset;
            let mut namp = 0;
            stats::bed2amplicon(
                &args,
                &bed.refs[bi].1,
                &mut r.amp,
                &mut namp,
                i == 0,
                &r.name,
                offset,
                &mut self.buf,
            )?;
            r.namp = namp;
            offset += namp;
        }
        self.maybe_flush().map_err(|_| ())?;

        let threads = {
            let (t, _) = self.ga.io_threads(OutKind::Bam);
            t
        };
        let mut lookup = Lookup::default();
        for path in files {
            let (mut input, header) = self.open(path, threads)?;
            let hn = samx_core::raw::ref_names(&header);
            let hl: Vec<i64> = header
                .parsed()
                .reference_sequences()
                .values()
                .map(|r| r.length().get() as i64)
                .collect();
            let consistent = hn.len() == nref
                && refs
                    .iter()
                    .enumerate()
                    .all(|(t, r)| r.sites.is_none() || (r.name == hn[t] && r.len == hl[t]));
            if !consistent {
                eprintln!(
                    "samtools ampliconstats: SAM headers are not consistent across input files: No such file or directory"
                );
                return Err(());
            }
            let sname = self
                .use_sample_name
                .then(|| sample_name(&header))
                .flatten()
                .unwrap_or_else(|| name_from_path(path));
            for r in refs.iter_mut() {
                if r.sites.is_some()
                    && let Some(l) = r.lstats.as_deref_mut()
                {
                    l.reset();
                }
            }
            let mut last_ref = -9i32;
            let res = input.for_each(&header, |b| -> Result<(), ()> {
                let tid = b.tid();
                if tid < 0 {
                    return Ok(());
                }
                let r = &mut refs[tid as usize];
                if last_ref != tid {
                    last_ref = tid;
                    lookup.init(&args, r);
                }
                stats::accumulate(&args, r, &lookup, b);
                Ok(())
            });
            match res {
                Ok(()) => {}
                Err(Ok(())) => return Err(()),
                Err(Err(ReadError(m))) => {
                    let _ = std::io::stdout().flush();
                    if !m.is_empty() {
                        eprintln!("{m}");
                    }
                    let errno = if m.is_empty() {
                        stale_filter_errno(&self.ga.in_opts, path)
                    } else {
                        ""
                    };
                    eprintln!("samtools ampliconstats: Fail reading record{errno}");
                    return Err(());
                }
            }
            let d = Dump {
                args: &args,
                kind: b'F',
                name: &sname,
                nfile: files.len() as i32,
                nref,
            };
            stats::dump(&d, &mut refs, true, &mut self.buf)?;
            self.maybe_flush().map_err(|_| ())?;
            stats::append_stats(&mut refs);
        }
        let d = Dump {
            args: &args,
            kind: b'C',
            name: b"COMBINED",
            nfile: files.len() as i32,
            nref,
        };
        stats::dump(&d, &mut refs, false, &mut self.buf)?;
        Ok(())
    }
}

/// Whether `path` is a CRAM file (by its magic).
fn is_cram_file(path: &str) -> bool {
    use std::io::Read;
    let mut magic = [0u8; 4];
    std::fs::File::open(path)
        .and_then(|mut f| f.read_exact(&mut magic))
        .is_ok()
        && &magic == b"CRAM"
}

/// The `: strerror(errno)` a command's `print_error_errno` adds after a read that failed in the
/// `filter=` expression: htslib's stale errno is ENOENT after a SAM or BAM read, ERANGE after a
/// CRAM one. Empty without a filter.
pub(crate) fn stale_filter_errno(in_opts: &[(String, String)], path: &str) -> &'static str {
    if !in_opts
        .iter()
        .any(|(n, _)| n.eq_ignore_ascii_case("filter"))
    {
        ""
    } else if is_cram_file(path) {
        ": Numerical result out of range"
    } else {
        ": No such file or directory"
    }
}
