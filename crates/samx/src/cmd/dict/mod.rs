//! `samtools dict`: a sequence dictionary (`@HD` + one `@SQ` per sequence with its length and
//! MD5) from a FASTA or FASTQ file, plain or gzip-compressed (`dict.c`).

use std::io::{self, BufRead, BufReader, IsTerminal, Read, Write};

use anyhow::Result;
use md5::{Digest, Md5};

use super::htsopts::{self, Ev};

const USAGE: &str = "
About:   Create a sequence dictionary file from a fasta file
Usage:   samtools dict [options] <file.fa|file.fa.gz>

Options: -a, --assembly STR    assembly
         -A, --alias, --alternative-name
                               add AN tag by adding/removing 'chr'
         -H, --no-header       do not print @HD line
         -l, --alt FILE        add AH:* tag to alternate locus sequences
         -o, --output FILE     file to write out dict file [stdout]
         -s, --species STR     species
         -u, --uri STR         URI [file:///abs/path/to/file.fa]

";

const LONG: &[(&str, bool, u32)] = &[
    ("help", false, 'h' as u32),
    ("no-header", false, 'H' as u32),
    ("alias", false, 'A' as u32),
    ("alt", true, 'l' as u32),
    ("alternative-name", false, 'A' as u32),
    ("assembly", true, 'a' as u32),
    ("species", true, 's' as u32),
    ("uri", true, 'u' as u32),
    ("output", true, 'o' as u32),
];

#[derive(Default)]
struct Args {
    output: Option<String>,
    alt: Option<String>,
    assembly: Option<String>,
    species: Option<String>,
    uri: Option<String>,
    alias: bool,
    no_header: bool,
}

fn usage() -> u8 {
    let _ = io::stdout().flush();
    eprint!("{USAGE}");
    1
}

fn print_error(msg: impl std::fmt::Display) {
    let _ = io::stdout().flush();
    eprintln!("samtools dict: {msg}");
}

/// C `strerror` text for an I/O error.
fn errno(e: &io::Error) -> String {
    samx_core::hts_log::errno_text(e)
}

pub fn run(argv: &[String]) -> Result<u8> {
    let parsed = htsopts::getopt(argv, "?AhHa:l:s:u:o:", LONG);
    let mut a = Args::default();
    for ev in parsed.events {
        let (c, v) = match ev {
            Ev::Opt(c, v) => (c, v.unwrap_or_default()),
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("dict: {m}");
                return Ok(usage());
            }
        };
        match char::from_u32(c).unwrap_or('\0') {
            'A' => a.alias = true,
            'a' => a.assembly = Some(v),
            'l' => a.alt = Some(v),
            's' => a.species = Some(v),
            'u' => a.uri = Some(v),
            'o' => a.output = Some(v),
            'H' => a.no_header = true,
            _ => return Ok(usage()),
        }
    }
    let fname = match parsed.positional.first() {
        Some(f) => f.clone(),
        None if !io::stdin().is_terminal() => "-".to_string(),
        None => return Ok(usage()),
    };
    let alt = match &a.alt {
        Some(f) => match read_alt_file(f) {
            Ok(set) => Some(set),
            Err(e) => {
                samx_core::hts_log::open_failed_io(f, &e);
                print_error(format!("Cannot open {f}: {}", errno(&e)));
                return Ok(1);
            }
        },
        None => None,
    };
    Ok(write_dict(&fname, &a, alt.as_ref()))
}

/// `read_alt_file`: the first tab-separated field of every non-empty line not starting with `@`.
fn read_alt_file(path: &str) -> io::Result<std::collections::HashSet<Vec<u8>>> {
    let (r, gz) = open_maybe_gz(path)?;
    read_alt_reader(r, gz)
}

fn read_alt_reader<R: BufRead>(
    mut r: R,
    gz: bool,
) -> io::Result<std::collections::HashSet<Vec<u8>>> {
    let mut set = std::collections::HashSet::new();
    let mut line = Vec::new();
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        // hts_getline: the newline goes, then a `\r` before it (`\r` stays on an unterminated
        // last line of plain text, but compressed input drops it there too).
        if line.last() == Some(&b'\n') {
            line.pop();
            if line.last() == Some(&b'\r') {
                line.pop();
            }
        } else if gz && line.last() == Some(&b'\r') {
            line.pop();
        }
        if line.is_empty() || line[0] == b'@' {
            continue;
        }
        let end = line.iter().position(|&b| b == b'\t').unwrap_or(line.len());
        // A C string: the name stops at a NUL.
        let name = &line[..end];
        let name = &name[..name.iter().position(|&b| b == 0).unwrap_or(name.len())];
        set.insert(name.to_vec());
    }
    Ok(set)
}

/// A file or stdin (`-`), decompressing gzip like zlib's `gzread` (plain data passes through);
/// `true` when it was compressed.
fn open_maybe_gz(path: &str) -> io::Result<(Box<dyn BufRead>, bool)> {
    let raw: Box<dyn Read> = if path == "-" {
        Box::new(io::stdin())
    } else {
        Box::new(samx_core::io::open_stream(path)?)
    };
    open_maybe_gz_reader(BufReader::with_capacity(1 << 16, raw))
}

fn open_maybe_gz_reader<R: BufRead + 'static>(mut br: R) -> io::Result<(Box<dyn BufRead>, bool)> {
    let head = br.fill_buf()?;
    if head.starts_with(&[0x1f, 0x8b]) {
        Ok((
            Box::new(BufReader::with_capacity(
                1 << 16,
                flate2::bufread::MultiGzDecoder::new(br),
            )),
            true,
        ))
    } else {
        Ok((Box::new(br), false))
    }
}

fn hex(d: &[u8]) -> String {
    d.iter().map(|b| format!("{b:02x}")).collect()
}

fn write_dict(fname: &str, a: &Args, alt: Option<&std::collections::HashSet<Vec<u8>>>) -> u8 {
    let input = match open_maybe_gz(fname) {
        Ok((r, _)) => r,
        Err(e) => {
            print_error(format!("Cannot open {fname}: {}", errno(&e)));
            return 1;
        }
    };
    let mut out: Box<dyn Write> = match &a.output {
        Some(o) => match samx_core::io::create_file(o) {
            Ok(f) => Box::new(io::BufWriter::with_capacity(1 << 16, f)),
            Err(e) => {
                print_error(format!("Cannot open {o} for writing: {}", errno(&e)));
                return 1;
            }
        },
        None => Box::new(io::BufWriter::with_capacity(1 << 16, io::stdout().lock())),
    };
    let ur = match &a.uri {
        Some(u) => Some(u.clone()),
        None if fname != "-" => std::fs::canonicalize(fname)
            .ok()
            .map(|p| format!("file://{}", plain_path(&p.display().to_string()))),
        None => None,
    };
    let res = write_dict_io(input, &mut out, ur.as_deref(), a, alt);
    if let Err(e) = res.and_then(|()| out.flush()) {
        let shown = a.output.as_deref().unwrap_or("stdout");
        print_error(format!("Error writing to \"{shown}\": {}", errno(&e)));
        return 1;
    }
    0
}

fn is_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

#[inline]
fn update_cr_tail(chunk: &[u8], raw_len: &mut usize, trailing_crs: &mut usize) {
    *raw_len += chunk.len();
    let cr_tail = chunk.iter().rev().take_while(|&&b| b == b'\r').count();
    if cr_tail == chunk.len() {
        *trailing_crs += cr_tail;
    } else {
        *trailing_crs = cr_tail;
    }
}

#[inline]
fn filter_md5_chunk(
    chunk: &[u8],
    hasher: &mut Md5,
    md5_buf: &mut [u8; 8192],
    md5_pos: &mut usize,
    filtered_len: &mut usize,
) {
    for &b in chunk {
        if (b'!'..=b'~').contains(&b) {
            if *md5_pos == md5_buf.len() {
                hasher.update(&md5_buf[..]);
                *md5_pos = 0;
            }
            md5_buf[*md5_pos] = b.to_ascii_uppercase();
            *md5_pos += 1;
            *filtered_len += 1;
        }
    }
}

/// Streaming FASTA/FASTQ reader matching `kseq_read` (`kseq.h`), hashing filtered sequence bytes
/// directly into `Md5` without allocating a full-chromosome sequence buffer.
struct SeqStream<R> {
    r: R,
    /// Non-zero when the next record's header marker (`>` or `@`) has already been consumed.
    last_char: u8,
    name: Vec<u8>,
}

impl<R: BufRead> SeqStream<R> {
    fn new(r: R) -> Self {
        Self {
            r,
            last_char: 0,
            name: Vec::new(),
        }
    }

    fn getc(&mut self) -> io::Result<Option<u8>> {
        let buf = self.r.fill_buf()?;
        let Some(&c) = buf.first() else {
            return Ok(None);
        };
        self.r.consume(1);
        Ok(Some(c))
    }

    /// `ks_getuntil2(..., KS_SEP_SPACE)` into `self.name`.
    fn read_name(&mut self) -> io::Result<Option<u8>> {
        self.name.clear();
        let mut gotany = false;
        let mut dret = 0u8;
        loop {
            let buf = self.r.fill_buf()?;
            if buf.is_empty() {
                break;
            }
            gotany = true;
            if let Some(i) = buf.iter().position(|&b| is_space(b)) {
                self.name.extend_from_slice(&buf[..i]);
                dret = buf[i];
                self.r.consume(i + 1);
                break;
            }
            let n = buf.len();
            self.name.extend_from_slice(buf);
            self.r.consume(n);
        }
        Ok(gotany.then_some(dret))
    }

    /// Consume through the next `\n` or EOF.
    fn skip_line(&mut self) -> io::Result<()> {
        loop {
            let buf = self.r.fill_buf()?;
            if buf.is_empty() {
                return Ok(());
            }
            if let Some(i) = memchr::memchr(b'\n', buf) {
                self.r.consume(i + 1);
                return Ok(());
            }
            let n = buf.len();
            self.r.consume(n);
        }
    }

    /// `ks_getuntil2(..., KS_SEP_LINE, append=true)` over raw length and trailing `\r` count.
    fn read_line_chunks<F>(
        &mut self,
        raw_len: &mut usize,
        trailing_crs: &mut usize,
        mut on_chunk: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8]),
    {
        let mut gotany = false;
        loop {
            let buf = self.r.fill_buf()?;
            if buf.is_empty() {
                break;
            }
            gotany = true;
            let pos = memchr::memchr(b'\n', buf);
            let chunk = match pos {
                Some(i) => &buf[..i],
                None => buf,
            };
            update_cr_tail(chunk, raw_len, trailing_crs);
            on_chunk(chunk);
            let consume = match pos {
                Some(i) => i + 1,
                None => buf.len(),
            };
            self.r.consume(consume);
            if pos.is_some() {
                break;
            }
        }
        if !gotany {
            return Ok(false);
        }
        if *raw_len > 1 && *trailing_crs > 0 {
            *raw_len -= 1;
            *trailing_crs -= 1;
        }
        Ok(true)
    }

    /// Next record's `(filtered_len, md5)`, leaving `self.name` populated; `None` on EOF,
    /// truncated FASTQ quality, or read error (`kseq_read <= 0`).
    fn next_record(&mut self) -> Option<(usize, [u8; 16])> {
        if self.last_char == 0 {
            loop {
                match self.getc().ok()? {
                    None => return None,
                    Some(c @ (b'>' | b'@')) => {
                        self.last_char = c;
                        break;
                    }
                    Some(_) => {}
                }
            }
        }
        let c = self.read_name().ok()??;
        if c != b'\n' {
            self.skip_line().ok()?;
        }

        let mut hasher = Md5::new();
        let mut md5_buf = [0u8; 8192];
        let mut md5_pos = 0usize;
        let mut filtered_len = 0usize;
        let mut raw_len = 0usize;
        let mut trailing_crs = 0usize;

        let mut c;
        loop {
            c = self.getc().ok()?;
            match c {
                None | Some(b'>' | b'+' | b'@') => break,
                Some(b'\n') => {}
                Some(b) => {
                    update_cr_tail(&[b], &mut raw_len, &mut trailing_crs);
                    filter_md5_chunk(
                        &[b],
                        &mut hasher,
                        &mut md5_buf,
                        &mut md5_pos,
                        &mut filtered_len,
                    );
                    self.read_line_chunks(&mut raw_len, &mut trailing_crs, |chunk| {
                        filter_md5_chunk(
                            chunk,
                            &mut hasher,
                            &mut md5_buf,
                            &mut md5_pos,
                            &mut filtered_len,
                        );
                    })
                    .ok()?;
                }
            }
        }
        if let Some(h @ (b'>' | b'@')) = c {
            self.last_char = h;
        }
        if c == Some(b'+') {
            loop {
                match self.getc().ok()? {
                    None => return None,
                    Some(b'\n') => break,
                    Some(_) => {}
                }
            }
            let mut qual_len = 0usize;
            let mut qual_crs = 0usize;
            while self
                .read_line_chunks(&mut qual_len, &mut qual_crs, |_| {})
                .ok()?
                && qual_len < raw_len
            {}
            self.last_char = 0;
            if raw_len != qual_len {
                return None;
            }
        }
        if md5_pos > 0 {
            hasher.update(&md5_buf[..md5_pos]);
        }
        let mut digest = [0u8; 16];
        digest.copy_from_slice(&hasher.finalize());
        Some((filtered_len, digest))
    }
}

fn write_dict_io<R: BufRead, W: Write>(
    input: R,
    out: &mut W,
    ur: Option<&str>,
    a: &Args,
    alt: Option<&std::collections::HashSet<Vec<u8>>>,
) -> io::Result<()> {
    let mut seq = SeqStream::new(input);
    let mut line = Vec::with_capacity(256);
    if !a.no_header {
        out.write_all(b"@HD\tVN:1.0\tSO:unsorted\n")?;
    }
    while let Some((len, digest)) = seq.next_record() {
        let name = &seq.name[..seq
            .name
            .iter()
            .position(|&b| b == 0)
            .unwrap_or(seq.name.len())];
        line.clear();
        line.extend_from_slice(b"@SQ\tSN:");
        line.extend_from_slice(name);
        line.extend_from_slice(format!("\tLN:{}\tM5:{}", len as i32, hex(&digest)).as_bytes());
        if alt.is_some_and(|s| s.contains(name)) {
            line.extend_from_slice(b"\tAH:*");
        }
        if a.alias {
            let short = match name.strip_prefix(b"chr") {
                Some(rest) => {
                    line.extend_from_slice(b"\tAN:");
                    line.extend_from_slice(rest);
                    rest
                }
                None => {
                    line.extend_from_slice(b"\tAN:chr");
                    line.extend_from_slice(name);
                    name
                }
            };
            if short == b"M" {
                line.extend_from_slice(b",chrMT,MT");
            } else if short == b"MT" {
                line.extend_from_slice(b",chrM,M");
            }
        }
        if let Some(u) = ur {
            line.extend_from_slice(b"\tUR:");
            line.extend_from_slice(u.as_bytes());
        }
        if let Some(s) = &a.assembly {
            line.extend_from_slice(b"\tAS:");
            line.extend_from_slice(s.as_bytes());
        }
        if let Some(s) = &a.species {
            line.extend_from_slice(b"\tSP:");
            line.extend_from_slice(s.as_bytes());
        }
        line.push(b'\n');
        out.write_all(&line)?;
    }
    Ok(())
}

/// `realpath`'s form of a canonical path: Windows' `canonicalize` gives extended-length paths
/// (`\\?\C:\…`, `\\?\UNC\server\…`), which C's `_fullpath` does not.
fn plain_path(p: &str) -> String {
    if let Some(unc) = p.strip_prefix(r"\\?\UNC\") {
        format!(r"\\{unc}")
    } else {
        p.strip_prefix(r"\\?\").unwrap_or(p).to_string()
    }
}

/// Entry point for the `dict` fuzz target (not a public API).
pub mod fuzzing {
    use std::io::{self, BufRead, BufReader, Cursor, Read, Write};

    use super::{Args, open_maybe_gz_reader, read_alt_reader, write_dict_io};

    const MAX_DECOMPRESSED: u64 = 1 << 20;

    /// Fuzz `samx dict`: two option bytes, then optional alt-list + FASTA/FASTQ bytes (split on
    /// `0xfe` when `bits0 & 64 != 0`). Exercises plain, gzip, and BGZF inputs along with `-H`,
    /// `-A`, `-a`, `-s`, `-u`, and `-l`. Must never panic or OOM.
    pub fn fuzz_input(data: &[u8]) {
        let Some((&[b0, b1], rest)) = data.split_first_chunk::<2>() else {
            return;
        };
        let (alt_raw, fasta_raw) = if b0 & 64 != 0 {
            match rest.iter().position(|&b| b == 0xfe) {
                Some(p) => (Some(&rest[..p]), &rest[p + 1..]),
                None => (None, rest),
            }
        } else {
            (None, rest)
        };
        let alt = alt_raw.and_then(|raw| {
            let (r, gz) = open_maybe_gz_reader(BufReader::new(Cursor::new(raw.to_vec()))).ok()?;
            let capped = BufReader::new(r.take(1 << 16));
            read_alt_reader(capped, gz).ok()
        });
        let input_bytes = if b0 & 32 != 0 {
            match samx_core::index::bgzf_compress(fasta_raw) {
                Ok(z) => z,
                Err(_) => return,
            }
        } else if b1 & 1 != 0 {
            let mut enc = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            if enc.write_all(fasta_raw).is_err() {
                return;
            }
            match enc.finish() {
                Ok(z) => z,
                Err(_) => return,
            }
        } else {
            fasta_raw.to_vec()
        };
        let Ok((r, _)) = open_maybe_gz_reader(BufReader::new(Cursor::new(input_bytes))) else {
            return;
        };
        // Cap decompressed bytes so a synthetic gzip bomb cannot OOM the fuzzer.
        let capped: Box<dyn BufRead> =
            Box::new(BufReader::with_capacity(1 << 16, r.take(MAX_DECOMPRESSED)));
        let a = Args {
            output: None,
            alt: None,
            assembly: (b0 & 4 != 0).then(|| "GRCh38".to_string()),
            species: (b0 & 8 != 0).then(|| "Homo sapiens".to_string()),
            uri: (b0 & 16 != 0).then(|| "https://example.org/ref.fa".to_string()),
            alias: b0 & 2 != 0,
            no_header: b0 & 1 != 0,
        };
        let ur = a
            .uri
            .as_deref()
            .or_else(|| (b1 & 2 != 0).then_some("file:///tmp/ref.fa"));
        let mut sink = io::sink();
        let _ = write_dict_io(capped, &mut sink, ur, &a, alt.as_ref());
    }
}

#[cfg(test)]
mod tests {
    use std::collections::HashSet;
    use std::io::{BufReader, Cursor, Write};

    use super::*;

    fn dict_out(
        fasta: &[u8],
        ur: Option<&str>,
        a: &Args,
        alt: Option<&HashSet<Vec<u8>>>,
    ) -> String {
        let mut out = Vec::new();
        write_dict_io(BufReader::new(Cursor::new(fasta)), &mut out, ur, a, alt).unwrap();
        String::from_utf8(out).unwrap()
    }

    #[test]
    fn plain_fasta() {
        let got = dict_out(b">x\nACGT\n>y\nGG", None, &Args::default(), None);
        assert_eq!(
            got,
            "@HD\tVN:1.0\tSO:unsorted\n\
             @SQ\tSN:x\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\n\
             @SQ\tSN:y\tLN:2\tM5:86d8d92aba9ecf9bbf89f69cb3e49588\n"
        );
    }

    #[test]
    fn multiline_wrapped_fasta() {
        let fa = b">chr1 first chromosome\n\
                   ACGTACGTACGTacgtacgtNNNN\n\
                   GATTACA\n\
                   >chrM\tmito\n\
                   acgt acgt\tAC\n\
                   \n\
                   GG\n";
        let got = dict_out(fa, None, &Args::default(), None);
        assert_eq!(
            got,
            "@HD\tVN:1.0\tSO:unsorted\n\
             @SQ\tSN:chr1\tLN:31\tM5:46a91d1def151312b2ca1da08851eb8e\n\
             @SQ\tSN:chrM\tLN:12\tM5:5b0a67544a16adca6041d0d960a9febd\n"
        );
    }

    #[test]
    fn lowercase_uppercase_md5() {
        let upper = dict_out(b">s\nACGT\n", None, &Args::default(), None);
        let lower = dict_out(b">s\nacgt\n", None, &Args::default(), None);
        let mixed = dict_out(b">s\naCgT\n", None, &Args::default(), None);
        assert_eq!(upper, lower);
        assert_eq!(upper, mixed);
        assert!(upper.contains("LN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\n"));
    }

    #[test]
    fn empty_and_comment_lines() {
        let fa = b"\n  leading text ignored before first header\n\
                   >chr1 header comment\twith tabs\n\
                   \n\
                   AC\n\
                   >empty\n\
                   >chr\n\
                   AC\n";
        let got = dict_out(fa, None, &Args::default(), None);
        assert_eq!(
            got,
            "@HD\tVN:1.0\tSO:unsorted\n\
             @SQ\tSN:chr1\tLN:2\tM5:4144e097d2fa7a491cec2a7a4322f2bc\n\
             @SQ\tSN:empty\tLN:0\tM5:d41d8cd98f00b204e9800998ecf8427e\n\
             @SQ\tSN:chr\tLN:2\tM5:4144e097d2fa7a491cec2a7a4322f2bc\n"
        );
    }

    #[test]
    fn options_h_a_s_u_alias_alt() {
        let a = Args {
            no_header: true,
            alias: true,
            assembly: Some("GRCh38".to_string()),
            species: Some("Homo sapiens".to_string()),
            uri: Some("https://example.org/ref.fa".to_string()),
            ..Args::default()
        };
        let mut alt = HashSet::new();
        alt.insert(b"chr1".to_vec());
        let fa = b">chr1\nACGT\n>2\nGG\n>M\nA\n>MT\nTTTT\n";
        let got = dict_out(fa, a.uri.as_deref(), &a, Some(&alt));
        assert!(!got.contains("@HD"));
        let lines: Vec<&str> = got.lines().collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(
            lines[0],
            "@SQ\tSN:chr1\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\tAH:*\tAN:1\tUR:https://example.org/ref.fa\tAS:GRCh38\tSP:Homo sapiens"
        );
        assert_eq!(
            lines[1],
            "@SQ\tSN:2\tLN:2\tM5:86d8d92aba9ecf9bbf89f69cb3e49588\tAN:chr2\tUR:https://example.org/ref.fa\tAS:GRCh38\tSP:Homo sapiens"
        );
        assert_eq!(
            lines[2],
            "@SQ\tSN:M\tLN:1\tM5:7fc56270e7a70fa81a5935b72eacbe29\tAN:chrM,chrMT,MT\tUR:https://example.org/ref.fa\tAS:GRCh38\tSP:Homo sapiens"
        );
        assert_eq!(
            lines[3],
            "@SQ\tSN:MT\tLN:4\tM5:2f803268a6367d0943978eb5f84cc62e\tAN:chrMT,chrM,M\tUR:https://example.org/ref.fa\tAS:GRCh38\tSP:Homo sapiens"
        );
    }

    #[test]
    fn malformed_and_empty_input() {
        assert_eq!(
            dict_out(b"", None, &Args::default(), None),
            "@HD\tVN:1.0\tSO:unsorted\n"
        );
        let no_hdr = Args {
            no_header: true,
            ..Args::default()
        };
        assert_eq!(dict_out(b"", None, &no_hdr, None), "");
        assert_eq!(
            dict_out(b"plain garbage without headers\n", None, &no_hdr, None),
            ""
        );
        // Truncated FASTQ quality ends the loop without panicking.
        assert_eq!(dict_out(b"@r1\nACGT\n+\nII", None, &no_hdr, None), "");
        assert_eq!(
            run(&["/nonexistent/path/to/missing.fa".to_string()]).unwrap(),
            1
        );
    }

    #[test]
    fn gzip_file_and_cli_flags() {
        let dir = std::env::temp_dir().join(format!("samx-dict-test-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa_gz = dir.join("in.fa.gz");
        let out_dict = dir.join("out.dict");
        {
            let f = std::fs::File::create(&fa_gz).unwrap();
            let mut gz = flate2::write::GzEncoder::new(f, flate2::Compression::fast());
            gz.write_all(b">x\nACGT\n").unwrap();
            gz.finish().unwrap();
        }
        let argv: Vec<String> = vec![
            "-H".into(),
            "-a".into(),
            "asm1".into(),
            "-s".into(),
            "sp1".into(),
            "-u".into(),
            "urn:test".into(),
            "-o".into(),
            out_dict.to_string_lossy().into_owned(),
            fa_gz.to_string_lossy().into_owned(),
        ];
        assert_eq!(run(&argv).unwrap(), 0);
        let written = std::fs::read_to_string(&out_dict).unwrap();
        assert_eq!(
            written,
            "@SQ\tSN:x\tLN:4\tM5:f1f8f4bf413b16ad135722aa4591043e\tUR:urn:test\tAS:asm1\tSP:sp1\n"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
