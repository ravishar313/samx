//! `samx index`: a port of samtools 1.25 `bam_index` (`bam_index.c`). The index itself is built
//! by `samx_core::index`.

mod getopt;

use std::io::Write;

use anyhow::Result;
use samx_core::index::{self, BuildError, BuildOptions};

use getopt::Ev;

const BAM_LIDX_SHIFT: i32 = 14;

fn usage() -> String {
    format!(
        "Usage: samtools index -M [-bc] [-m INT] <in1.bam> <in2.bam>...\n\
         \x20  or: samtools index [-bc] [-m INT] <in.bam> [out.index]\n\
         Options:\n\
         \x20 -b, --bai            Generate BAI-format index for BAM files [default]\n\
         \x20 -c, --csi            Generate CSI-format index for BAM files\n\
         \x20 -m, --min-shift INT  Set minimum interval size for CSI indices to 2^INT [{BAM_LIDX_SHIFT}]\n\
         \x20 -M                   Interpret all filename arguments as files to be indexed\n\
         \x20 -o, --output FILE    Write index to FILE [alternative to <out.index> in args]\n\
         \x20 -@, --threads INT    Sets the number of additional threads [0]\n"
    )
}

fn error(msg: impl std::fmt::Display) {
    let _ = std::io::stdout().flush();
    eprintln!("samtools index: {msg}");
}

fn errno_text(e: &std::io::Error) -> String {
    samx_core::hts_log::errno_text(e)
}

/// samtools' `parse_int_value`: `strtol(…, 10)` that must consume the whole string and fit an
/// `int`.
fn parse_int_value(s: &str) -> Option<i32> {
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
    let v = if neg { -v } else { v };
    i32::try_from(v).ok()
}

/// Write the index (`-` is stdout, like htslib's `hopen`).
fn write_index(path: &str, bytes: &[u8]) -> std::io::Result<()> {
    if path == "-" {
        let mut out = std::io::stdout().lock();
        out.write_all(bytes)?;
        out.flush()
    } else {
        let mut f = samx_core::io::create_file(path)?;
        f.write_all(bytes)?;
        f.sync_all().or(Ok(()))
    }
}

/// `cram_index_build` for `samx index` on a CRAM file: the `.crai` (gzip text, htslib's lines)
/// at `fn_idx` or `<input>.crai`. `false` after printing samtools' messages.
fn index_cram(input: &str, fn_idx: Option<&str>) -> bool {
    use samx_core::cram_write::{CraiError, build_crai, write_crai_to};
    let out = fn_idx.map_or_else(|| format!("{input}.crai"), str::to_string);
    if samx_core::remote::is_url(&out) {
        error(format!(
            "cannot write index to remote URL \"{out}\"; specify a local output path with -o"
        ));
        return false;
    }
    let write_fail = || match fn_idx {
        Some(f) => error(format!("failed to create or write index \"{f}\"")),
        None => error("failed to create or write index"),
    };
    // htslib opens the index first (`perror` on failure); `-` is standard output.
    let file: Box<dyn Write> = match if out == "-" {
        Ok(Box::new(std::io::stdout().lock()) as Box<dyn Write>)
    } else {
        samx_core::io::create_file(&out).map(|f| Box::new(f) as Box<dyn Write>)
    } {
        Ok(f) => f,
        Err(e) => {
            eprintln!("{out}: {}", errno_text(&e));
            write_fail();
            return false;
        }
    };
    let built = if input == "-" {
        build_crai(std::io::BufReader::new(std::io::stdin().lock()))
    } else {
        match samx_core::io::open_stream(input) {
            Ok(f) => build_crai(std::io::BufReader::with_capacity(1 << 16, f)),
            Err(e) => {
                error(format!("failed to open \"{input}\": {}", errno_text(&e)));
                return false;
            }
        }
    };
    // samtools' message carries `errno`, which htslib's CRAM open leaves at ERANGE.
    const ERANGE: &str = "Numerical result out of range";
    match built {
        Ok(b) => {
            for l in &b.log {
                eprintln!("{l}");
            }
            if write_crai_to(file, &b.entries).is_err() {
                write_fail();
                return false;
            }
            true
        }
        Err((entries, e)) => {
            // What was indexed so far stays in the file, as htslib closes it.
            let _ = write_crai_to(file, &entries);
            let (lines, msg) = match e {
                CraiError::Unsorted(lines) => (lines, "failed to open"),
                CraiError::Failed(lines) => (lines, "failed to create index for"),
            };
            for l in lines {
                eprintln!("{l}");
            }
            error(format!("{msg} \"{input}\": {ERANGE}"));
            false
        }
    }
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = getopt::parse(args);
    let mut csi = false;
    let mut min_shift = BAM_LIDX_SHIFT;
    let mut multiple = false;
    // Without `-@`, a few threads (samx_core::threads): inflating only, the index is the same.
    let mut n_threads = samx_core::threads::default_extra() as i32;
    let mut threads_given = false;
    let mut fn_idx: Option<String> = None;
    for ev in parsed.events {
        match ev {
            Ev::Opt('b', _) => csi = false,
            Ev::Opt('c', _) => csi = true,
            Ev::Opt('m', v) => {
                csi = true;
                match v.as_deref().and_then(parse_int_value) {
                    Some(m) => min_shift = m,
                    None => {
                        error("invalid min_shift");
                        eprint!("{}", usage());
                        return Ok(1);
                    }
                }
            }
            Ev::Opt('M', _) => multiple = true,
            Ev::Opt('o', v) => fn_idx = v,
            Ev::Opt('@', v) => match v.as_deref().and_then(parse_int_value) {
                Some(n) => {
                    n_threads = n;
                    threads_given = true;
                }
                None => {
                    error("invalid thread count");
                    eprint!("{}", usage());
                    return Ok(1);
                }
            },
            other => {
                if let Ev::Bad(m) = other {
                    eprintln!("index: {m}");
                }
                eprint!("{}", usage());
                return Ok(1);
            }
        }
    }

    let files = parsed.positional;
    let mut n_files = files.len();
    if n_files == 0 {
        let _ = write!(std::io::stdout(), "{}", usage());
        return Ok(0);
    }
    // Handle legacy synopsis
    if n_files == 2 && fn_idx.is_none() && index::nonexistent_or_index(&files[1]) {
        n_files = 1;
        fn_idx = Some(files[1].clone());
    }
    if n_files > 1 && !multiple {
        error("use -M to enable indexing more than one alignment file");
        return Ok(1);
    }
    if fn_idx.is_some() && n_files > 1 {
        error("can't use -o with multiple input alignment files");
        return Ok(1);
    }

    let shift = if csi { min_shift } else { 0 };
    let opts = BuildOptions {
        min_shift: shift,
        threads: n_threads,
        threads_given,
    };
    for input in &files[..n_files] {
        let planned_out = fn_idx
            .clone()
            .unwrap_or_else(|| index::default_index_name(input, index::format_for(shift)));
        if samx_core::remote::is_url(&planned_out) {
            error(format!(
                "cannot write index to remote URL \"{planned_out}\"; specify a local output path with -o"
            ));
            return Ok(1);
        }
        match index::build_from_path(input, opts) {
            Ok(bytes) => {
                if write_index(&planned_out, &bytes).is_err() {
                    match &fn_idx {
                        Some(f) => error(format!("failed to create or write index \"{f}\"")),
                        None => error("failed to create or write index"),
                    }
                    return Ok(1);
                }
            }
            Err(BuildError::Open(e)) => {
                samx_core::hts_log::open_failed_io(input, &e);
                error(format!("failed to open \"{input}\": {}", errno_text(&e)));
                return Ok(1);
            }
            Err(BuildError::Unindexable) => {
                if super::htsopts::hopen_exec_format_error(input) {
                    error(format!("failed to open \"{input}\": Exec format error"));
                } else {
                    error(format!(
                        "\"{input}\" is in a format that cannot be usefully indexed"
                    ));
                }
                return Ok(1);
            }
            Err(BuildError::Cram) => {
                if !index_cram(input, fn_idx.as_deref()) {
                    return Ok(1);
                }
            }
            Err(BuildError::Failed(msgs)) => {
                for m in &msgs {
                    // htslib names the file in this one.
                    if m == "[E::sam_index_build3] SAM file not BGZF compressed" {
                        eprintln!("[E::sam_index_build3] SAM file \"{input}\" not BGZF compressed");
                    } else {
                        eprintln!("{m}");
                    }
                }
                // The errno an earlier call left behind: ERANGE for a position a BAI cannot hold.
                let why = if msgs
                    .iter()
                    .any(|m| m.contains("cannot be stored in a bai index"))
                {
                    "Numerical result out of range"
                } else {
                    "No such file or directory"
                };
                error(format!("failed to create index for \"{input}\": {why}"));
                return Ok(1);
            }
        }
    }
    Ok(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ints() {
        assert_eq!(parse_int_value("14"), Some(14));
        assert_eq!(parse_int_value(" -3"), Some(-3));
        assert_eq!(parse_int_value("+7"), Some(7));
        assert_eq!(parse_int_value("1x"), None);
        assert_eq!(parse_int_value(""), None);
        assert_eq!(parse_int_value("2147483648"), None);
        assert_eq!(parse_int_value("99999999999999999999999"), None);
    }

    fn tmpdir(tag: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("samx-index-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn fixture(name: &str) -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../tests/data/small")
            .join(name)
    }

    /// `-M` with several inputs and the default `<in>.bai` / `<in>.csi` names (the harness can't
    /// cover these: they write next to the inputs).
    #[test]
    fn multi_and_default_names() {
        let d = tmpdir("multi");
        let a = d.join("a.bam");
        let b = d.join("b b.bam");
        std::fs::copy(fixture("view/sorted.bam"), &a).unwrap();
        std::fs::copy(fixture("htslib/range.bam"), &b).unwrap();
        let s = |p: &std::path::Path| p.to_str().unwrap().to_string();
        assert_eq!(run(&[s(&a), s(&b)]).unwrap(), 1, "two inputs need -M");
        assert_eq!(run(&["-M".into(), s(&a), s(&b)]).unwrap(), 0);
        let bai_a = samx_core::io::read_file(d.join("a.bam.bai")).unwrap();
        assert!(bai_a.starts_with(b"BAI\x01"));
        assert!(d.join("b b.bam.bai").exists());
        assert_eq!(run(&["-c".into(), s(&a)]).unwrap(), 0);
        let csi = samx_core::io::read_file(d.join("a.bam.csi")).unwrap();
        assert!(csi.starts_with(b"\x1f\x8b\x08\x04"));
        // An existing index as the second argument is overwritten (legacy synopsis).
        let other = d.join("x.bai");
        std::fs::write(&other, b"BAI\x01junk").unwrap();
        assert_eq!(run(&[s(&a), s(&other)]).unwrap(), 0);
        assert_eq!(samx_core::io::read_file(&other).unwrap(), bai_a);
        // -M with -o and two inputs is an error.
        assert_eq!(
            run(&["-M".into(), "-o".into(), s(&other), s(&a), s(&b)]).unwrap(),
            1
        );
        let _ = std::fs::remove_dir_all(&d);
    }
}
