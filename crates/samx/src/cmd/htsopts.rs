//! Command-line plumbing shared by `fixmate` and `markdup`: GNU `getopt_long` for a given option
//! string and long-option table, samtools' global options (`sam_opts.c`), and the htslib output
//! mode rules (`sam_open_mode`, `hts_open_format`).

use std::path::PathBuf;

use samx_core::cram_write::CramOptions;
use samx_core::header::{Header, line_tag};
use samx_core::sort::{Input, OpenError, OutKind};

/// Long-option codes of `SAM_OPT_GLOBAL_OPTIONS` (`--input-fmt` is `?`, i.e. rejected).
pub mod code {
    pub const INPUT_FMT_OPTION: u32 = 129;
    pub const OUTPUT_FMT_OPTION: u32 = 131;
    pub const REFERENCE: u32 = 132;
    pub const WRITE_INDEX: u32 = 134;
    pub const VERBOSITY: u32 = 135;
}

/// `SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, 0, '@')`
pub const GLOBAL_LONG: &[(&str, bool, u32)] = &[
    ("input-fmt", true, '?' as u32),
    ("input-fmt-option", true, code::INPUT_FMT_OPTION),
    ("output-fmt", true, 'O' as u32),
    ("output-fmt-option", true, code::OUTPUT_FMT_OPTION),
    ("reference", true, code::REFERENCE),
    ("threads", true, '@' as u32),
    ("write-index", false, code::WRITE_INDEX),
    ("verbosity", true, code::VERBOSITY),
];

/// One getopt result: an option and its value, or an error with GNU getopt's message.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Ev {
    Opt(u32, Option<String>),
    Bad(String),
}

pub struct Parsed {
    pub events: Vec<Ev>,
    pub positional: Vec<String>,
    /// `argv[1..]` after glibc's permutation: the options with their values, then `--` if given,
    /// then the other words (what `stringify_argv` sees after `getopt_long`).
    pub permuted: Vec<String>,
}

/// glibc's long-option lookup (`process_long_option`): an exact match wins; otherwise a unique
/// prefix, where prefixes of options that differ only in name from the first match (same
/// argument kind and value) do not make it ambiguous. `arg` is the whole word (`--out=x`), `name`
/// the part after `--` and before `=`. The error is glibc's message without the program name.
pub fn resolve_long<'a, C: Copy + PartialEq>(
    table: &[(&'a str, bool, C)],
    arg: &str,
    name: &str,
) -> Result<(&'a str, bool, C), String> {
    if let Some(&e) = table.iter().find(|(n, _, _)| *n == name) {
        return Ok(e);
    }
    let mut found: Option<usize> = None;
    let mut set: Vec<usize> = Vec::new();
    for (i, &(n, a, c)) in table.iter().enumerate() {
        if n.starts_with(name) {
            match found {
                None => found = Some(i),
                Some(f) => {
                    if (table[f].1, table[f].2) != (a, c) {
                        if set.is_empty() {
                            set.push(f);
                        }
                        set.push(i);
                    }
                }
            }
        }
    }
    if !set.is_empty() {
        let mut m = format!("option '{arg}' is ambiguous; possibilities:");
        for i in set {
            m.push_str(&format!(" '--{}'", table[i].0));
        }
        return Err(m);
    }
    match found {
        Some(f) => Ok(table[f]),
        None => Err(format!("unrecognized option '{arg}'")),
    }
}

/// GNU `getopt_long(argc, argv, short, long)` with argument permutation. `short` uses getopt's
/// syntax (`x:` takes a value). Stops at the first error.
pub fn getopt(args: &[String], short: &str, table: &[(&str, bool, u32)]) -> Parsed {
    getopt_impl(args, short, Some(table), true)
}

/// glibc `getopt(argc, argv, short)` (or `getopt_long` with no long-option table): a word
/// starting with `--` (other than `--` itself) is a cluster of short options, so `--help` is
/// `invalid option -- '-'`. Stops at the first error.
pub fn getopt_short(args: &[String], short: &str) -> Parsed {
    getopt_impl(args, short, None, true)
}

/// [`getopt`] for callers that, like GNU getopt's own loop, carry on after an error (`?`):
/// every bad option is an [`Ev::Bad`] and parsing goes on.
pub fn getopt_all(args: &[String], short: &str, table: &[(&str, bool, u32)]) -> Parsed {
    getopt_impl(args, short, Some(table), false)
}

fn getopt_impl(
    args: &[String],
    short: &str,
    table: Option<&[(&str, bool, u32)]>,
    stop: bool,
) -> Parsed {
    let sb = short.as_bytes();
    let short_kind = |ch: char| -> Option<bool> {
        if ch == ':' || !ch.is_ascii() {
            return None;
        }
        let p = sb.iter().position(|&b| b == ch as u8)?;
        Some(sb.get(p + 1) == Some(&b':'))
    };
    let mut events = Vec::new();
    let mut positional = Vec::new();
    let mut nonopt_at: Vec<usize> = Vec::new();
    let mut dashdash: Option<usize> = None;
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        i += 1;
        if a == "--" {
            dashdash = Some(i - 1);
            positional.extend(args[i..].iter().cloned());
            break;
        }
        if let (Some(table), Some(body)) = (table, a.strip_prefix("--")) {
            let (name, value) = match body.split_once('=') {
                Some((n, v)) => (n, Some(v.to_string())),
                None => (body, None),
            };
            let (full, takes_arg, c) = match resolve_long(table, a, name) {
                Ok(e) => e,
                Err(m) => {
                    events.push(Ev::Bad(m));
                    if stop {
                        break;
                    }
                    continue;
                }
            };
            if takes_arg {
                let v = match value {
                    Some(v) => v,
                    None if i < args.len() => {
                        i += 1;
                        args[i - 1].clone()
                    }
                    None => {
                        events.push(Ev::Bad(format!("option '--{full}' requires an argument")));
                        if stop {
                            break;
                        }
                        continue;
                    }
                };
                events.push(Ev::Opt(c, Some(v)));
            } else if value.is_some() {
                events.push(Ev::Bad(format!(
                    "option '--{full}' doesn't allow an argument"
                )));
                if stop {
                    break;
                }
            } else {
                events.push(Ev::Opt(c, None));
            }
        } else if a.len() > 1 && a.starts_with('-') {
            let chars: Vec<char> = a[1..].chars().collect();
            let mut k = 0;
            let mut bad = None;
            while k < chars.len() {
                let ch = chars[k];
                k += 1;
                match short_kind(ch) {
                    Some(true) => {
                        let value = if k < chars.len() {
                            let v: String = chars[k..].iter().collect();
                            k = chars.len();
                            v
                        } else if i < args.len() {
                            i += 1;
                            args[i - 1].clone()
                        } else {
                            bad = Some(format!("option requires an argument -- '{ch}'"));
                            break;
                        };
                        events.push(Ev::Opt(ch as u32, Some(value)));
                    }
                    Some(false) => events.push(Ev::Opt(ch as u32, None)),
                    None => {
                        let m = format!("invalid option -- '{ch}'");
                        if stop {
                            bad = Some(m);
                            break;
                        }
                        events.push(Ev::Bad(m));
                    }
                }
            }
            if let Some(m) = bad {
                events.push(Ev::Bad(m));
                if stop {
                    break;
                }
            }
        } else {
            nonopt_at.push(i - 1);
            positional.push(a.clone());
        }
    }
    let end = dashdash.unwrap_or(args.len());
    let mut permuted: Vec<String> = (0..end)
        .filter(|j| !nonopt_at.contains(j))
        .map(|j| args[j].clone())
        .collect();
    if dashdash.is_some() {
        permuted.push("--".to_string());
    }
    permuted.extend(positional.iter().cloned());
    Parsed {
        events,
        positional,
        permuted,
    }
}

/// samtools' `parse_int_value`: `strtol(…, 10)` that must consume the whole string and fit an
/// `int`.
pub fn parse_int_value(s: &str) -> Option<i32> {
    let t = s.trim_start_matches([' ', '\t', '\n', '\x0b', '\x0c', '\r']);
    let (neg, digits) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    let mut v: i64 = 0;
    for b in digits.bytes() {
        v = v.checked_mul(10)?.checked_add((b - b'0') as i64)?;
    }
    i32::try_from(if neg { -v } else { v }).ok()
}

/// The input reference from `--input-fmt-option reference=` (or `--reference`, which adds that
/// option): the last one wins.
pub fn input_reference(in_opts: &[(String, String)]) -> Option<PathBuf> {
    in_opts
        .iter()
        .rev()
        .find(|(n, _)| n == "reference")
        .map(|(_, v)| PathBuf::from(v))
}

/// [`Global::input_filter`] for commands that keep their own `--input-fmt-option` list.
pub fn input_filter(
    in_opts: &[(String, String)],
    header: &Header,
) -> Option<samx_core::filter::RecordFilter> {
    samx_core::filter::RecordFilter::from_opts(
        in_opts.iter().map(|(n, v)| (n.as_str(), v.as_str())),
        header,
    )
}

/// htslib `CRAM_OPT_DECODE_MD` from `--input-fmt-option decode_md=N` (the last one wins; on
/// unless it is 0). Off, CRAM records come without generated `MD`/`NM`.
pub fn decode_md(in_opts: &[(String, String)]) -> bool {
    !in_opts
        .iter()
        .rev()
        .find(|(n, _)| n.eq_ignore_ascii_case("decode_md"))
        .is_some_and(|(_, v)| atoi(v) == 0)
}

/// htslib `CRAM_OPT_IGNORE_MD5` from `--input-fmt-option ignore_md5=N` (the last one wins; off
/// unless non-zero).
pub fn ignore_md5(in_opts: &[(String, String)]) -> bool {
    in_opts
        .iter()
        .rev()
        .find(|(n, _)| n.eq_ignore_ascii_case("ignore_md5"))
        .is_some_and(|(_, v)| atoi(v) != 0)
}

/// htslib `CRAM_OPT_PREFIX` from `--input-fmt-option name_prefix=STR` (the last one wins).
pub fn name_prefix(in_opts: &[(String, String)]) -> Option<&str> {
    in_opts
        .iter()
        .rev()
        .find(|(n, _)| n.eq_ignore_ascii_case("name_prefix"))
        .map(|(_, v)| v.as_str())
}

/// C `atoi` (glibc: `(int) strtol(s, NULL, 10)`, the `long` truncated to 32 bits).
pub fn atoi(s: &str) -> i32 {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut v: i64 = 0;
    let mut overflow = false;
    while i < b.len() && b[i].is_ascii_digit() {
        if !overflow {
            match v
                .checked_mul(10)
                .and_then(|x| x.checked_add((b[i] - b'0') as i64))
            {
                Some(x) => v = x,
                None => overflow = true,
            }
        }
        i += 1;
    }
    let l: i64 = if overflow {
        if neg { i64::MIN } else { i64::MAX }
    } else if neg {
        -v
    } else {
        v
    };
    l as i32
}

/// htslib `get_int_kmg`/`get_int`: `strtol` of the whole value (an empty one is 0), optionally
/// with a k/m/g suffix, checked against `min..=max`. Logs htslib's error lines.
fn get_int_kmg(s: &str, min: i64, max: i64, kmg: bool) -> bool {
    parse_int_kmg(s, min, max, kmg).is_some()
}

/// [`get_int_kmg`] with the value.
fn parse_int_kmg(s: &str, min: i64, max: i64, kmg: bool) -> Option<i64> {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && matches!(b[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'-' || b[i] == b'+') {
        neg = b[i] == b'-';
        i += 1;
    }
    let dstart = i;
    let mut l: i64 = 0;
    let mut over = false;
    while i < b.len() && b[i].is_ascii_digit() {
        if !over {
            match l
                .checked_mul(10)
                .and_then(|x| x.checked_add((b[i] - b'0') as i64))
            {
                Some(x) => l = x,
                None => over = true,
            }
        }
        i += 1;
    }
    // No digits: strtol consumes nothing and returns 0 (the end pointer is the string start).
    let mut end = if i == dstart { 0 } else { i };
    if over {
        l = if neg { i64::MIN } else { i64::MAX };
    } else if neg {
        l = -l;
    }
    let out_of_range = || {
        eprintln!("[E::get_int_kmg] Value of out range: expected >= {min}_val and <= {max}");
        None
    };
    if l < i32::MIN as i64 || l > i32::MAX as i64 {
        return out_of_range();
    }
    if kmg {
        match b.get(end) {
            Some(b'g' | b'G') => {
                l *= 1024 * 1024 * 1024;
                end += 1;
            }
            Some(b'm' | b'M') => {
                l *= 1024 * 1024;
                end += 1;
            }
            Some(b'k' | b'K') => {
                l *= 1024;
                end += 1;
            }
            _ => {}
        }
    }
    if end < b.len() {
        eprintln!(
            "[E::get_int_kmg] Unrecognised suffix '{}'",
            String::from_utf8_lossy(&b[end..])
        );
        return None;
    }
    if l < min || l > max {
        return out_of_range();
    }
    Some(l)
}

/// htslib `hts_opt_add` validation (values are checked, then only `level` and `reference` are
/// used). Names are matched in lower or upper case only, as htslib does.
pub fn add_fmt_option(opts: &mut Vec<(String, String)>, arg: &str) -> bool {
    let (name, mut val) = match arg.split_once('=') {
        Some((n, v)) => (n, v.to_string()),
        None => (arg, "1".to_string()),
    };
    let lname = name.to_ascii_lowercase();
    let int_range = |lo: i64, hi: i64| get_int_kmg(&val, lo, hi, false);
    let known = name == lname || name == name.to_ascii_uppercase();
    if !known {
        eprintln!("[E::hts_opt_add] Unknown option '{name}'");
        return false;
    }
    let ok = match lname.as_str() {
        "decode_md" | "no_ref" | "pos_delta" | "ignore_md5" | "use_bzip2" | "use_rans"
        | "use_lzma" | "use_tok" | "use_fqz" | "use_arith" | "store_md" | "store_nm"
        | "remove_ur" => int_range(0, 1),
        "verbosity" => int_range(0, i32::MAX as i64),
        "seqs_per_slice" => int_range(1, (i32::MAX / 512) as i64),
        "bases_per_slice" => int_range(1, i32::MAX as i64),
        "slices_per_container" => int_range(1, 512),
        "embed_ref" => int_range(-1, 2),
        "multi_seq_per_slice" => int_range(-1, 1),
        "nthreads" => int_range(0, (i32::MAX / 2) as i64),
        "level" => int_range(-1, i32::MAX as i64),
        "lossy_names" => int_range(0, i32::MAX as i64),
        // SAM_RGAUX * 2 - 1
        "required_fields" => int_range(0, (1 << 21) - 1),
        "cache_size" => get_int_kmg(&val, 0, (i32::MAX / 2) as i64, true),
        // Kept as the number, for [`apply_block_size`].
        "block_size" => match parse_int_kmg(&val, 0, i32::MAX as i64, true) {
            Some(n) => {
                val = n.to_string();
                true
            }
            None => false,
        },
        "fast" | "normal" | "small" | "archive" | "reference" | "version" | "name_prefix"
        | "filter" | "fastq_aux" | "fastq_barcode" | "fastq_rnum" | "fastq_casava"
        | "fastq_name2" | "fastq_umi" | "fastq_umi_regex" => true,
        _ => {
            eprintln!("[E::hts_opt_add] Unknown option '{name}'");
            false
        }
    };
    if ok {
        opts.push((lname, val));
    }
    ok
}

/// `hts_opt_apply`'s `block_size` options on an opened input (`hts_set_opt(..,
/// HTS_OPT_BLOCK_SIZE, ..)`): `has_hfile` is false for formats without one (an empty file).
/// `hfile_set_blksize` cannot shrink the buffer below what opening already read into it: one
/// `read` of up to the file's block size (128 KiB at most), taken here as that much of the file.
/// For a pipe that amount is not known and no warning is given.
pub fn apply_block_size(in_opts: &[(String, String)], path: &str, has_hfile: bool) {
    for (_, val) in in_opts.iter().filter(|(n, _)| n == "block_size") {
        if !has_hfile {
            samx_core::hts_log::warning("hts_set_opt", "Cannot change block size for this format");
            continue;
        }
        let Some(m) = (path != "-")
            .then(|| std::fs::metadata(path).ok())
            .flatten()
            .filter(|m| m.is_file())
        else {
            continue;
        };
        // Windows has no st_blksize; use what Linux filesystems report, where the expected
        // outputs come from.
        #[cfg(unix)]
        let blksize = std::os::unix::fs::MetadataExt::blksize(&m);
        #[cfg(not(unix))]
        let blksize = 4096;
        let cap = match blksize {
            0 => 128 * 1024,
            b => b.min(128 * 1024),
        };
        let used = m.len().min(cap);
        let size = match val.parse::<u64>().unwrap_or(0) {
            0 => 32768,
            n => n,
        };
        if size < used {
            samx_core::hts_log::warning("hts_set_opt", "Failed to change block size");
        }
    }
}

/// `-O` format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFmt {
    Sam {
        bgzf: bool,
    },
    Bam,
    Cram,
    /// `fastq`/`fq` (or `fasta`/`fa`); a `.gz` form asks for BGZF but `hts_open_format` only
    /// applies that to SAM, so it is the same format.
    Fastx(samx_core::fastq::Kind),
}

/// What `hts_open_format(fn, "w" + letters, fmt)` writes: `hts_open_format` moves `b`/`c` to
/// the end and replaces that letter by `fmt`'s, `hts_hopen` picks the format by the first of
/// `b`, `c`, `f`, `F` in the mode and BGZF by `z`, then an explicit SAM/BAM/FASTQ/FASTA `fmt`
/// overrides the format (compression stays).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Written {
    Sam { bgzf: bool },
    Bam,
    Cram,
    Fastx(samx_core::fastq::Kind, bool),
}

pub fn written_format(letters: &str, fmt: Option<OutFmt>) -> Written {
    use samx_core::fastq::Kind;
    let mut fmt_code = None;
    let mut simple = String::new();
    for c in letters.chars() {
        match c {
            'b' | 'c' => fmt_code = Some(c),
            _ => simple.push(c),
        }
    }
    let mode_c = match fmt {
        None => fmt_code,
        Some(OutFmt::Sam { bgzf }) => bgzf.then_some('z'),
        Some(OutFmt::Bam) => Some('b'),
        Some(OutFmt::Cram) => Some('c'),
        Some(OutFmt::Fastx(Kind::Fastq)) => Some('f'),
        Some(OutFmt::Fastx(Kind::Fasta)) => Some('F'),
    };
    simple.extend(mode_c);
    let z = simple.contains('z');
    let format = if simple.contains('b') {
        Written::Bam
    } else if simple.contains('c') {
        Written::Cram
    } else if simple.contains('f') {
        Written::Fastx(Kind::Fastq, z)
    } else if simple.contains('F') {
        Written::Fastx(Kind::Fasta, z)
    } else {
        Written::Sam { bgzf: z }
    };
    match fmt {
        Some(OutFmt::Sam { .. }) if format != Written::Bam && format != Written::Cram => {
            Written::Sam { bgzf: z }
        }
        Some(OutFmt::Fastx(k)) => Written::Fastx(k, z),
        _ => format,
    }
}

/// htslib `hts_parse_format`: `fmt[,opt[=val]]...`.
pub fn parse_out_format(
    fmt: &mut Option<OutFmt>,
    opts: &mut Vec<(String, String)>,
    s: &str,
) -> bool {
    let (kw, rest) = match s.find(',') {
        Some(p) => (&s[..p], &s[p..]),
        None => (s, ""),
    };
    let kw: String = kw.chars().take(8).collect::<String>().to_ascii_lowercase();
    *fmt = Some(match kw.as_str() {
        "sam" => OutFmt::Sam { bgzf: false },
        "sam.gz" => OutFmt::Sam { bgzf: true },
        "bam" => OutFmt::Bam,
        "cram" => OutFmt::Cram,
        "fastq" | "fq" | "fastq.gz" | "fq.gz" => OutFmt::Fastx(samx_core::fastq::Kind::Fastq),
        "fasta" | "fa" | "fasta.gz" | "fa.gz" => OutFmt::Fastx(samx_core::fastq::Kind::Fasta),
        _ => return false,
    });
    rest.split(',')
        .filter(|p| !p.is_empty())
        .all(|part| add_fmt_option(opts, part))
}

/// htslib `find_file_extension` + `sam_open_mode`: the mode letters for `name`'s extension
/// (`None` when the extension is not an alignment format: the mode is left alone).
pub fn mode_from_extension(name: &str) -> Option<&'static str> {
    let name = name.split_once("##idx##").map_or(name, |(f, _)| f);
    let b = name.as_bytes();
    let delim = b.len();
    let at = |i: usize| b.get(i).copied().unwrap_or(0);
    let mut ext = delim;
    while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
        ext -= 1;
    }
    if at(ext) == b'.'
        && ext > 0
        && ((delim - ext == 3 && at(ext + 1) == b'g' && at(ext + 2) == b'z')
            || (delim - ext == 4 && &b[ext + 1..] == b"bgz"))
    {
        ext -= 1;
        while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
            ext -= 1;
        }
    }
    if at(ext) != b'.' || delim - ext > 9 || delim - ext < 3 {
        return None;
    }
    match name[ext + 1..].to_ascii_lowercase().as_str() {
        "bam" => Some("b"),
        "cram" => Some("c"),
        "sam" => Some(""),
        "sam.gz" => Some("z"),
        "fastq" | "fq" => Some("f"),
        "fastq.gz" | "fq.gz" => Some("fz"),
        "fasta" | "fa" => Some("F"),
        "fasta.gz" | "fa.gz" => Some("Fz"),
        _ => None,
    }
}

/// htslib's CRAM writer settings for `hts_open(fn, "wc<digit>")` followed by `opts` (the
/// `--output-fmt-option`s and `--reference`, in the order given). `None` after printing the
/// message for a value samx cannot write.
pub fn cram_options(digit: Option<i32>, opts: &[(String, String)]) -> Option<CramOptions> {
    let mut o = CramOptions::new(digit.map(|d| d.min(9)));
    match o.apply(opts) {
        Ok(()) => Some(o),
        Err(m) => {
            eprintln!("{m}");
            None
        }
    }
}

/// samtools' global options as parsed by `parse_sam_global_opt`.
#[derive(Default)]
pub struct Global {
    pub out_fmt: Option<OutFmt>,
    pub out_opts: Vec<(String, String)>,
    pub in_opts: Vec<(String, String)>,
    pub reference: Option<String>,
    pub nthreads: i32,
    /// `-@` was given: then `-@ 0` means one thread, as in samtools; without it samx uses its
    /// default threads (samx_core::threads).
    pub threads_given: bool,
    pub write_index: bool,
}

impl Global {
    /// Handle global option `c`; `false` is `parse_sam_global_opt` failing (usage error).
    pub fn apply(&mut self, c: u32, optarg: &str) -> bool {
        let ok = match c {
            _ if c == 'O' as u32 => parse_out_format(&mut self.out_fmt, &mut self.out_opts, optarg),
            code::INPUT_FMT_OPTION => add_fmt_option(&mut self.in_opts, optarg),
            code::OUTPUT_FMT_OPTION => add_fmt_option(&mut self.out_opts, optarg),
            code::REFERENCE => {
                self.in_opts.push(("reference".into(), optarg.into()));
                self.out_opts.push(("reference".into(), optarg.into()));
                self.reference = Some(optarg.into());
                true
            }
            _ if c == '@' as u32 => match parse_int_value(optarg) {
                Some(n) => {
                    self.nthreads = n;
                    self.threads_given = true;
                    samx_core::hts_log::set_pool(n > 0);
                    true
                }
                None => {
                    eprintln!("Invalid threads value.");
                    false
                }
            },
            code::WRITE_INDEX => {
                self.write_index = true;
                true
            }
            code::VERBOSITY => match parse_int_value(optarg) {
                Some(n) => {
                    samx_core::hts_log::set_verbosity(n);
                    samx_core::faidx::index::set_verbosity(n);
                    true
                }
                None => {
                    eprintln!("Invalid verbosity value.");
                    false
                }
            },
            _ => {
                eprintln!("Unexpected global option.");
                false
            }
        };
        // SAM format with compression enabled implies SAM.bgzf
        if let Some(OutFmt::Sam { bgzf }) = &mut self.out_fmt
            && self.out_opts.iter().any(|(n, _)| n == "level")
        {
            *bgzf = true;
        }
        ok
    }

    /// The input reference (`--input-fmt-option reference=` or `--reference`, last wins).
    /// [`cram_options`] for this command's output (`digit`: the mode's level digit).
    pub fn cram_options(&self, digit: Option<i32>) -> Option<CramOptions> {
        cram_options(digit, &self.out_opts)
    }

    pub fn input_reference(&self) -> Option<PathBuf> {
        input_reference(&self.in_opts)
    }

    /// [`decode_md`] from this command's `--input-fmt-option`s.
    pub fn decode_md(&self) -> bool {
        decode_md(&self.in_opts)
    }

    /// [`ignore_md5`] from this command's `--input-fmt-option`s.
    pub fn ignore_md5(&self) -> bool {
        ignore_md5(&self.in_opts)
    }

    /// [`name_prefix`] from this command's `--input-fmt-option`s.
    pub fn name_prefix(&self) -> Option<&str> {
        name_prefix(&self.in_opts)
    }

    /// `sam_open_format(path, "r", &ga.in)` and `sam_hdr_read` for a record reader: the input
    /// reference (`reference=` / `--reference`), `decode_md`, `ignore_md5`, and `name_prefix`
    /// applied.
    pub fn open_input(&self, path: &str, threads: usize) -> Result<(Input, Header), OpenError> {
        let (mut input, header) = Input::open(path, self.input_reference(), threads)?;
        input.set_decode_md(self.decode_md());
        input.set_ignore_md5(self.ignore_md5());
        if let Some(p) = self.name_prefix() {
            input.set_raw_name_prefix(p.as_bytes());
        }
        input.set_filter(self.input_filter(&header));
        Ok((input, header))
    }

    /// `--input-fmt-option filter=EXPR` against `header` (the input's), for the reader to apply
    /// as `sam_read1` does; `None` without one.
    pub fn input_filter(&self, header: &Header) -> Option<samx_core::filter::RecordFilter> {
        input_filter(&self.in_opts, header)
    }

    /// [`Self::open_input`] for commands that fail on a header htslib cannot read (a text file
    /// that is no alignment file) instead of treating its lines as data.
    pub fn open_input_checked(
        &self,
        path: &str,
        threads: usize,
    ) -> Result<(Input, Header), OpenError> {
        if garbage_text_input(path) {
            return Err(OpenError::Header);
        }
        self.open_input(path, threads)
    }

    /// Output kind and compression level for `hts_open_format(fn, mode, &ga.out)` where `mode`
    /// is `w<letters>[<digit>]`: `letters` are the format letters (`b`, `c`, `z` or none),
    /// `digit` an optional level from the mode. `Err` names the unsupported format.
    pub fn out_kind(
        &self,
        letters: &str,
        digit: Option<i32>,
    ) -> Result<(OutKind, i32), &'static str> {
        let kind = match written_format(letters, self.out_fmt) {
            Written::Bam => OutKind::Bam,
            Written::Cram => OutKind::Cram,
            Written::Fastx(k, z) => OutKind::Fastx(k, z),
            Written::Sam { bgzf: true } => OutKind::SamGz,
            Written::Sam { bgzf: false } => OutKind::Sam,
        };
        let mut level = digit.map_or(-1, |d| d.min(9));
        if let Some((_, v)) = self.out_opts.iter().rev().find(|(n, _)| n == "level") {
            level = v.trim().parse().unwrap_or(level);
        }
        Ok((kind, level))
    }

    /// Threads for samx's BGZF reader and writer, `(read, write)`. With `-@ N` both get samtools'
    /// pool (it attaches one for any `N > 0`). Without `-@`, samx still uses a few threads
    /// ([`samx_core::threads::default_extra`]) where the result is the same as single-threaded
    /// samtools: decoding the input and compressing BAM. SAM and BGZF SAM output stay on one
    /// thread, as htslib's threaded SAM writer and index amending differ from its plain path.
    pub fn io_threads(&self, kind: OutKind) -> (usize, usize) {
        if self.nthreads > 0 {
            let n = (self.nthreads as usize).max(2);
            return (n, n);
        }
        if self.threads_given {
            return (1, 1);
        }
        // As `-@ default_extra()`, so the total stays at min(4, cores) busy threads.
        let n = match samx_core::threads::default_extra() {
            0 => 1,
            e => e.max(2),
        };
        (
            n,
            if matches!(kind, OutKind::Bam | OutKind::Cram) {
                n
            } else {
                1
            },
        )
    }
}

/// `sam_hdr_find_tag_hd(h, "SO")`: the SO value of the first `@HD` line.
pub fn hd_so(header: &Header) -> Option<Vec<u8>> {
    let line = header
        .text()
        .split(|&b| b == b'\n')
        .map(|l| l.strip_suffix(b"\r").unwrap_or(l))
        .find(|l| l.starts_with(b"@HD\t") || *l == b"@HD")?;
    line_tag(line, b"SO").map(<[u8]>::to_vec)
}

/// htslib writes a parsed header from its records, where the first `@HD` line sits at the top
/// (`sam_hrecs_global_list_add`). `fixmate` and `markdup` parse the header (looking up `SO`),
/// so their output has it there.
pub fn hd_to_top(header: &mut Header) -> std::io::Result<()> {
    let text = header.text();
    let lines: Vec<&[u8]> = text.split_inclusive(|&b| b == b'\n').collect();
    let is_hd = |l: &[u8]| {
        let l = l.strip_suffix(b"\n").unwrap_or(l);
        l.starts_with(b"@HD\t") || l == b"@HD"
    };
    match lines.iter().position(|l| is_hd(l)) {
        None | Some(0) => Ok(()),
        Some(i) => {
            let mut out = Vec::with_capacity(text.len() + 1);
            out.extend_from_slice(lines[i]);
            if !out.ends_with(b"\n") {
                out.push(b'\n');
            }
            for (j, l) in lines.iter().enumerate() {
                if j != i {
                    out.extend_from_slice(l);
                }
            }
            header.set_text(out)
        }
    }
}

/// `hts_hopen`'s format check of the input `path`: htslib detects a format it cannot open for
/// reading (an index, unknown binary data), logs `hts_hopen`'s and `hts_open_format`'s lines
/// and fails the open with `ENOEXEC`. `true` when that happened. Standard input and paths that
/// cannot be read are left to the reader.
pub fn hopen_exec_format_error(path: &str) -> bool {
    use std::io::Read;
    let path = path.split_once("##idx##").map_or(path, |(f, _)| f);
    if path == "-" {
        return false;
    }
    let Ok(f) = samx_core::io::open_file(path) else {
        return false;
    };
    let mut head = Vec::with_capacity(2048);
    if f.take(2048).read_to_end(&mut head).is_err() {
        return false;
    }
    exec_format_error(&head, path)
}

/// [`hopen_exec_format_error`] for standard input, from what is left of it (a command that
/// opens `-` again, as ampliconstats does, reads on from where the first reader stopped). It
/// only peeks at the standard input buffer: nothing is consumed.
pub fn stdin_exec_format_error() -> bool {
    use std::io::BufRead;
    let mut lock = std::io::stdin().lock();
    let head = match lock.fill_buf() {
        Ok(h) => h,
        Err(_) => return false,
    };
    exec_format_error(head, "-")
}

fn exec_format_error(head: &[u8], path: &str) -> bool {
    match super::quickcheck::detect::detect(head, path) {
        Some(fmt) if !fmt.openable() => {
            samx_core::hts_log::open_failed(path, samx_core::hts_log::ENOEXEC, true);
            true
        }
        _ => false,
    }
}

/// Whether `path` is a text (or gzip/BGZF text) file that is not an alignment file: its first
/// line is neither a `@` header line nor a SAM record (fewer than 11 tab-separated fields).
/// htslib's `sam_hdr_read` fails on such input, which the commands report in their own words.
/// BAM and CRAM (also inside BGZF), empty files and unreadable paths are not "garbage".
pub fn garbage_text_input(path: &str) -> bool {
    use std::io::Read;
    if path == "-" {
        return false;
    }
    let Ok(f) = samx_core::io::open_file(path) else {
        return false;
    };
    let mut raw = Vec::new();
    if f.take(1 << 16).read_to_end(&mut raw).is_err() || raw.is_empty() {
        return false;
    }
    let data = if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        let mut d = flate2::read::MultiGzDecoder::new(&raw[..]);
        // A truncated stream still yields its first block.
        let mut buf = [0u8; 4096];
        while out.len() < 8192 {
            match d.read(&mut buf) {
                Ok(0) | Err(_) => break,
                Ok(n) => out.extend_from_slice(&buf[..n]),
            }
        }
        out
    } else {
        raw
    };
    if data.is_empty()
        || data.starts_with(b"BAM\x01")
        || data.starts_with(b"CRAM")
        || samx_core::fastq::detect(&data).is_some()
    {
        return false;
    }
    // Binary content is another failure (not a text first line).
    let line = data.split(|&b| b == b'\n').next().unwrap_or(&[]);
    if line.is_empty() || line[0] == b'@' || line.iter().any(|&b| b == 0 || b >= 0x80) {
        return false;
    }
    line.split(|&b| b == b'\t').count() < 11
}

/// The `strerror` part of an I/O error message: Rust's ` (os error N)` suffix and the
/// `failed to open "..." for reading: ` wrapper of samx-core's open errors are dropped.
pub fn errno_str(s: &str) -> String {
    let mut t = s;
    if t.starts_with("failed to open \"") {
        for sep in ["\" for reading: ", "\" for writing: "] {
            if let Some(i) = t.find(sep) {
                t = &t[i + sep.len()..];
                break;
            }
        }
    }
    samx_core::hts_log::strip_os_error(t)
}

/// [`errno_str`] of an I/O error.
pub fn errno_text(e: &std::io::Error) -> String {
    errno_str(&e.to_string())
}

/// The errno text for a failed `hts_open` of `path`: when the file itself exists, a "No such
/// file or directory" can only have come from the reference a CRAM needed, which htslib reports
/// as `EINVAL`.
pub fn open_errno_str(path: &str, text: &str) -> String {
    let t = errno_str(text);
    if t == "No such file or directory" && path != "-" && std::path::Path::new(path).exists() {
        "Invalid argument".to_string()
    } else {
        t
    }
}

/// `sam_global_opt_help(stderr, shortopts)`
pub fn global_help(shortopts: &str) -> String {
    const ITEMS: [(&str, &str); 8] = [
        (
            "input-fmt FORMAT[,OPT[=VAL]]...\n",
            "               Specify input format (SAM, BAM, CRAM)\n",
        ),
        (
            "input-fmt-option OPT[=VAL]\n",
            "               Specify a single input file format option in the form\n               of OPTION or OPTION=VALUE\n",
        ),
        (
            "output-fmt FORMAT[,OPT[=VAL]]...\n",
            "               Specify output format (SAM, BAM, CRAM)\n",
        ),
        (
            "output-fmt-option OPT[=VAL]\n",
            "               Specify a single output file format option in the form\n               of OPTION or OPTION=VALUE\n",
        ),
        (
            "reference FILE\n",
            "               Reference sequence FASTA FILE [null]\n",
        ),
        (
            "threads INT\n",
            "               Number of additional threads to use [0]\n",
        ),
        (
            "write-index\n",
            "               Automatically index the output files [off]\n",
        ),
        ("verbosity INT\n", "               Set level of verbosity\n"),
    ];
    let mut s = String::new();
    for (c, (name, help)) in shortopts.chars().zip(ITEMS) {
        match c {
            '-' => continue,
            '.' => s.push_str("      --"),
            _ => s.push_str(&format!("  -{c}, --")),
        }
        s.push_str(name);
        s.push_str(help);
    }
    s.push_str(
        "\nSee https://www.htslib.org/doc/samtools.html#GLOBAL_COMMAND_OPTIONS\nfor more details.\n",
    );
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn p(a: &[&str], short: &str) -> Parsed {
        let long: Vec<(&str, bool, u32)> = GLOBAL_LONG
            .iter()
            .copied()
            .chain([("no-PG", false, 1)])
            .collect();
        getopt(
            &a.iter().map(|s| s.to_string()).collect::<Vec<_>>(),
            short,
            &long,
        )
    }

    #[test]
    fn options() {
        let r = p(&["in", "-rpz", "pos", "--no", "out", "-@2"], "rpcmMO:@:uz:");
        assert_eq!(r.positional, vec!["in", "out"]);
        assert_eq!(
            r.events,
            vec![
                Ev::Opt('r' as u32, None),
                Ev::Opt('p' as u32, None),
                Ev::Opt('z' as u32, Some("pos".into())),
                Ev::Opt(1, None),
                Ev::Opt('@' as u32, Some("2".into())),
            ]
        );
        assert!(matches!(p(&["-q"], "r").events[..], [Ev::Bad(_)]));
        assert!(matches!(p(&["-:"], "r:").events[..], [Ev::Bad(_)]));
    }

    #[test]
    fn atoi_like_c() {
        assert_eq!(atoi("12abc"), 12);
        assert_eq!(atoi("  -5"), -5);
        assert_eq!(atoi("x"), 0);
        assert_eq!(atoi("4294967297"), 1);
        assert_eq!(atoi("99999999999999999999"), -1);
    }
}
