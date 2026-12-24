//! `samx reheader`: a port of samtools 1.25 `main_reheader` (`bam_reheader.c`).
//!
//! BAM: the new header goes into fresh BGZF blocks, followed by the rest of the input's first
//! data block and then every remaining compressed block copied byte for byte (records are never
//! decoded). CRAM: a new file definition and header container, then the data containers copied
//! byte for byte, and `@SQ` lines without `M5` get it from their `UR` FASTA (`m5`); `-i`
//! rewrites the header container of the file itself.

mod cram;
pub mod fuzzing;
mod m5;
mod md5;

use std::fs::{File, OpenOptions};
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom, Write};

use anyhow::Result;
use samx_core::header::Header;
use samx_core::io::{AlignmentReader, ReaderOptions};

use super::htsopts::{self, Ev};

/// samtools' text, byte for byte (`-h` prints it on stdout).
const USAGE: &str = "\
Usage: samtools reheader [-P] in.header.sam in.bam > out.bam
   or  samtools reheader [-P] -i in.header.sam file.cram
   or  samtools reheader -c CMD in.bam
   or  samtools reheader -c CMD in.cram

Options:
    -P, --no-PG         Do not generate a @PG header line.
    -i, --in-place      Modify the CRAM file directly, if possible.
                        (Defaults to outputting to stdout.)
    -c, --command CMD   Pass the header in SAM format to external program CMD.
";

const LONG: &[(&str, bool, u32)] = &[
    ("help", false, 'h' as u32),
    ("in-place", false, 'i' as u32),
    ("no-PG", false, 'P' as u32),
    ("command", true, 'c' as u32),
];

fn error(msg: impl std::fmt::Display) {
    let _ = io::stdout().flush();
    eprintln!("samtools reheader: {msg}");
}

fn errno_text(e: &io::Error) -> String {
    samx_core::sort::errno_text(e)
}

/// The BGZF EOF marker block.
const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// One BGZF block read from `r`: `Ok(None)` at EOF. Returns the inflated data.
fn read_bgzf_block<R: Read>(r: &mut R) -> io::Result<Option<Vec<u8>>> {
    let mut h = [0u8; 18];
    let mut got = 0;
    while got < 18 {
        match r.read(&mut h[got..]) {
            Ok(0) => break,
            Ok(n) => got += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    if got == 0 {
        return Ok(None);
    }
    let bad = || io::Error::new(io::ErrorKind::InvalidData, "invalid BGZF block");
    if got < 18 || h[0] != 0x1f || h[1] != 0x8b || h[2] != 8 || h[3] & 4 == 0 {
        return Err(bad());
    }
    let xlen = u16::from_le_bytes([h[10], h[11]]) as usize;
    // The BC subfield is first in every BGZF writer; read the extra field in full.
    let mut extra = vec![0u8; xlen];
    extra[..6.min(xlen)].copy_from_slice(&h[12..12 + 6.min(xlen)]);
    if xlen > 6 {
        r.read_exact(&mut extra[6..])?;
    }
    let mut bsize = None;
    let mut i = 0;
    while i + 4 <= xlen {
        let slen = u16::from_le_bytes([extra[i + 2], extra[i + 3]]) as usize;
        if extra[i] == b'B' && extra[i + 1] == b'C' && slen == 2 && i + 6 <= xlen {
            bsize = Some(u16::from_le_bytes([extra[i + 4], extra[i + 5]]) as usize + 1);
        }
        i += 4 + slen;
    }
    let bsize = bsize.ok_or_else(bad)?;
    let rest = bsize
        .checked_sub(12 + xlen)
        .filter(|&n| n >= 8)
        .ok_or_else(bad)?;
    let mut body = vec![0u8; rest];
    r.read_exact(&mut body)?;
    let isize = u32::from_le_bytes(body[rest - 4..].try_into().expect("4 bytes")) as usize;
    // bgzf_read_block inflates into a 64 KiB buffer.
    if isize > 1 << 16 {
        return Err(bad());
    }
    let mut out = Vec::with_capacity(isize);
    flate2::read::DeflateDecoder::new(&body[..rest - 8])
        .take(isize as u64 + 1)
        .read_to_end(&mut out)?;
    if out.len() != isize {
        return Err(bad());
    }
    Ok(Some(out))
}

/// BGZF blocks of `data` (htslib `bgzf_write` + `bgzf_flush`: 0xff00-byte blocks).
fn bgzf_blocks(data: &[u8], out: &mut Vec<u8>) {
    for chunk in data.chunks(0xff00) {
        // bgzf_fdopen(fd, "w"): the default level, libdeflate 7 (zlib-style level 6).
        match samx_core::faidx::bgzf::compress_block(chunk, 6) {
            Ok(b) => out.extend_from_slice(&b),
            Err(_) => return,
        }
    }
}

/// Reads the uncompressed BAM stream block by block, keeping the unread rest of the current
/// block (`bam_hdr_read` on a BGZF reader).
struct BamIn<R> {
    r: R,
    block: Vec<u8>,
    off: usize,
}

impl<R: Read> BamIn<R> {
    fn take(&mut self, n: usize) -> io::Result<Vec<u8>> {
        let mut v = Vec::with_capacity(n.min(1 << 20));
        while v.len() < n {
            if self.off == self.block.len() {
                match read_bgzf_block(&mut self.r)? {
                    Some(b) => {
                        self.block = b;
                        self.off = 0;
                    }
                    None => return Err(io::ErrorKind::UnexpectedEof.into()),
                }
                continue;
            }
            let k = (n - v.len()).min(self.block.len() - self.off);
            v.extend_from_slice(&self.block[self.off..self.off + k]);
            self.off += k;
        }
        Ok(v)
    }

    fn i32(&mut self) -> io::Result<i32> {
        let b = self.take(4)?;
        Ok(i32::from_le_bytes([b[0], b[1], b[2], b[3]]))
    }

    /// `bam_hdr_read`: the header as htslib reads it (text, plus `@SQ` lines from the binary
    /// list when the text has none).
    fn read_header(&mut self) -> io::Result<Header> {
        let bad = || io::Error::new(io::ErrorKind::InvalidData, "invalid BAM binary header");
        if self.take(4)? != b"BAM\x01" {
            return Err(bad());
        }
        let l_text = self.i32()?;
        if l_text < 0 {
            return Err(bad());
        }
        let text = self.take(l_text as usize)?;
        let n_targets = self.i32()?;
        if n_targets < 0 {
            return Err(bad());
        }
        let mut refs = Vec::new();
        for _ in 0..n_targets {
            let l_name = self.i32()?;
            if l_name <= 0 {
                return Err(bad());
            }
            let mut name = self.take(l_name as usize)?;
            if let Some(p) = name.iter().position(|&b| b == 0) {
                name.truncate(p);
            }
            let len = self.i32()?;
            refs.push((name, len));
        }
        let mut header_text = text;
        while header_text.last() == Some(&0) {
            header_text.pop();
        }
        let has_sq =
            header_text.starts_with(b"@SQ\t") || header_text.windows(5).any(|w| w == b"\n@SQ\t");
        if !has_sq && !refs.is_empty() {
            if !header_text.is_empty() && !header_text.ends_with(b"\n") {
                header_text.push(b'\n');
            }
            for (n, l) in &refs {
                header_text.extend_from_slice(b"@SQ\tSN:");
                header_text.extend_from_slice(n);
                header_text.extend_from_slice(format!("\tLN:{l}\n").as_bytes());
            }
        }
        Header::from_text(header_text)
    }
}

/// The input as `hts_get_format` sees it.
enum Input {
    Bam(BamIn<BufReader<Box<dyn Read>>>),
    Cram(BufReader<Box<dyn Read>>),
    Other,
}

fn open_raw(path: &str) -> io::Result<Box<dyn Read>> {
    if path == "-" {
        return Ok(Box::new(io::stdin()));
    }
    if samx_core::remote::is_url(path) {
        return Ok(Box::new(samx_core::io::open_stream(path)?));
    }
    let f = samx_core::io::open_file(path)?;
    if f.metadata().is_ok_and(|m| m.is_dir()) {
        return Err(samx_core::hts_log::os_error(21));
    }
    Ok(Box::new(f))
}

fn detect(r: Box<dyn Read>) -> io::Result<Input> {
    let mut br = BufReader::with_capacity(1 << 16, r);
    let head = br.fill_buf()?;
    if head.starts_with(b"CRAM") {
        return Ok(Input::Cram(br));
    }
    if head.starts_with(&[0x1f, 0x8b]) {
        let mut b = BamIn {
            r: br,
            block: Vec::new(),
            off: 0,
        };
        // The first block decides (BAM magic, else BGZF SAM or something else).
        if let Ok(Some(blk)) = read_bgzf_block(&mut b.r) {
            if blk.starts_with(b"BAM\x01") {
                b.block = blk;
                return Ok(Input::Bam(b));
            }
            return Ok(Input::Other);
        }
        return Ok(Input::Other);
    }
    Ok(Input::Other)
}

/// The header text of a CRAM header container (raw or gzip block).
fn cram_header_text(head: &cram::Head) -> io::Result<Header> {
    let bad = || io::Error::new(io::ErrorKind::InvalidData, "cannot read the CRAM header");
    let payload: Vec<u8> = if head.major == 1 {
        head.bytes[cram::FILE_DEF_LEN..].to_vec()
    } else {
        let (_, hlen, _) = head.container()?;
        let (b, _) = cram::parse_block(&head.bytes[cram::FILE_DEF_LEN + hlen..], head.major)?;
        match b.method {
            0 => b.data.to_vec(),
            1 => {
                let mut v = Vec::with_capacity(b.uncomp.min(1 << 20));
                flate2::read::MultiGzDecoder::new(b.data).read_to_end(&mut v)?;
                v
            }
            _ => return Err(bad()),
        }
    };
    if payload.len() < 4 {
        return Err(bad());
    }
    let n = i32::from_le_bytes([payload[0], payload[1], payload[2], payload[3]]);
    if n < 0 || payload.len() < 4 + n as usize {
        return Err(bad());
    }
    let mut text = payload[4..4 + n as usize].to_vec();
    if let Some(p) = text.iter().position(|&b| b == 0) {
        text.truncate(p);
    }
    Header::from_text(text)
}

/// htslib's SAM format detection on a header stream: header lines, or an alignment line.
fn looks_like_sam(s: &[u8]) -> bool {
    // htslib's hts_detect_format: a header line, or a line of tab-separated SAM columns.
    for p in [b"@HD\t", b"@SQ\t", b"@RG\t", b"@PG\t", b"@CO\t"] {
        if s.starts_with(p) {
            return true;
        }
    }
    let line = s.split(|&b| b == b'\n').next().unwrap_or(s);
    let cols: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
    let num = |c: &[u8]| !c.is_empty() && c.iter().all(u8::is_ascii_digit);
    cols.len() >= 9 && num(cols[1]) && num(cols[3]) && num(cols[4])
}

/// The POSIX shell `system()` runs: `/bin/sh`. Windows has none of its own; there it is `sh`
/// on PATH (MSYS2, Cygwin, Git for Windows with its Unix tools on PATH), else the one Git for
/// Windows installs next to the `git` on PATH or under Program Files, which puts Git's `grep`,
/// `sed`, `awk` and the rest on its PATH. Without any, the spawn fails and samx reports it as
/// samtools reports a `system()` that cannot run.
fn shell() -> std::path::PathBuf {
    if !cfg!(windows) {
        return "/bin/sh".into();
    }
    let path = std::env::var_os("PATH").unwrap_or_default();
    let dirs: Vec<std::path::PathBuf> = std::env::split_paths(&path).collect();
    if let Some(sh) = dirs.iter().map(|d| d.join("sh.exe")).find(|p| p.is_file()) {
        return sh;
    }
    // Git for Windows: `<root>\cmd\git.exe` on PATH, the shell in `<root>\bin\sh.exe`.
    let git_roots = dirs
        .iter()
        .filter(|d| d.join("git.exe").is_file())
        .filter_map(|d| d.parent().map(std::path::Path::to_path_buf));
    let program_files = ["ProgramFiles", "ProgramW6432", "ProgramFiles(x86)"]
        .iter()
        .filter_map(std::env::var_os)
        .map(|p| std::path::PathBuf::from(p).join("Git"));
    git_roots
        .chain(program_files)
        .map(|r| r.join("bin").join("sh.exe"))
        .find(|p| p.is_file())
        .unwrap_or_else(|| "sh".into())
}

/// The temp file's path as the shell command names it. On Windows the separators become `/`
/// (a POSIX shell reads `\` as an escape) and a path with characters the shell would split or
/// expand (a space in the user name) is single-quoted.
fn shell_path(path: &std::path::Path) -> String {
    let p = path.display().to_string();
    if !cfg!(windows) {
        return p;
    }
    let p = p.replace('\\', "/");
    if p.bytes()
        .all(|b| b.is_ascii_alphanumeric() || b"/:._-+~".contains(&b))
    {
        p
    } else {
        format!("'{}'", p.replace('\'', r"'\''"))
    }
}

/// `external_reheader`: write `ih` as SAM to a temporary file, run `( CMD ) < tmp` and read the
/// header it prints. `None` after printing the reason.
fn external_reheader(ih: &Header, cmd: &str) -> Option<Header> {
    // Windows has no /tmp: its temporary directory instead.
    let default = if cfg!(windows) {
        std::env::temp_dir().display().to_string()
    } else {
        "/tmp".to_string()
    };
    let dir = std::env::var("TMPDIR").unwrap_or(default);
    let (path, mut f) = match make_temp(&dir) {
        Ok(x) => x,
        Err(e) => {
            error(format!(
                "fail to open temp file '{dir}/reheaderXXXXXX': {}",
                errno_text(&e)
            ));
            return None;
        }
    };
    let cleanup = |p: &std::path::Path| {
        if let Err(e) = std::fs::remove_file(p) {
            error(format!(
                "failed to remove the temp file '{}': {}",
                p.display(),
                errno_text(&e)
            ));
        }
    };
    if f.write_all(ih.text()).and_then(|()| f.flush()).is_err() {
        eprintln!("[external_reheader] failed to write the header to the temp file.");
        cleanup(&path);
        return None;
    }
    drop(f);
    let command = format!("( {cmd} ) < {}", shell_path(&path));
    let out = std::process::Command::new(shell())
        .arg("-c")
        .arg(&command)
        .stdin(std::process::Stdio::inherit())
        .stderr(std::process::Stdio::inherit())
        .output();
    let out = match out {
        Ok(o) => o,
        Err(e) => {
            error(format!(
                "[external_reheader] failed to run external command '{command}'.\n: {}",
                errno_text(&e)
            ));
            cleanup(&path);
            return None;
        }
    };
    let h = if out.stdout.is_empty() || !looks_like_sam(&out.stdout) {
        None
    } else {
        let opts = ReaderOptions::default();
        AlignmentReader::from_reader(Box::new(io::Cursor::new(out.stdout)), &opts)
            .and_then(|mut r| r.read_header())
            .ok()
    };
    if h.is_none() {
        eprintln!("[external_reheader] failed to read the header from the temp file.");
    }
    let h = if out.status.success() {
        h
    } else {
        error(format!(
            "Non-zero exit code returned by command '{command}'"
        ));
        None
    };
    cleanup(&path);
    h
}

/// `mkstemp("<dir>/reheaderXXXXXX")`.
fn make_temp(dir: &str) -> io::Result<(std::path::PathBuf, File)> {
    const CHARS: &[u8] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789";
    let mut seed = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0, |d| d.as_nanos() as u64)
        ^ (u64::from(std::process::id()) << 32);
    for _ in 0..100 {
        let mut name = String::from("reheader");
        for _ in 0..6 {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            name.push(CHARS[(seed % CHARS.len() as u64) as usize] as char);
        }
        let p = std::path::Path::new(dir).join(name);
        match OpenOptions::new().write(true).create_new(true).open(&p) {
            Ok(f) => return Ok((p, f)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(e) => return Err(e),
        }
    }
    Err(io::ErrorKind::AlreadyExists.into())
}

/// `samtools_add_pg_line`, plus the text rebuild htslib does when it parses a header.
fn finish_header(h: &mut Header, parsed: bool, pg: Option<&str>) -> io::Result<()> {
    if let Some(cl) = pg {
        h.add_pg(cl)?;
    }
    if parsed || pg.is_some() {
        htsopts::hd_to_top(h)?;
    }
    Ok(())
}

pub fn run(args: &[String]) -> Result<u8> {
    let parsed = htsopts::getopt(args, "hiPc:", LONG);
    let (mut no_pg, mut inplace) = (false, false);
    let mut external: Option<String> = None;
    for ev in parsed.events {
        match ev {
            Ev::Opt(c, a) => match char::from_u32(c).unwrap_or('\0') {
                'P' => no_pg = true,
                'i' => inplace = true,
                'c' => external = a,
                'h' => {
                    print!("{USAGE}");
                    return Ok(0);
                }
                _ => unreachable!("getopt returns listed options"),
            },
            Ev::Bad(m) => {
                let _ = io::stdout().flush();
                eprintln!("reheader: {m}");
                eprintln!("Invalid option '?'");
                eprint!("{USAGE}");
                return Ok(1);
            }
        }
    }
    let pos = &parsed.positional;
    let n = pos.len();
    if (n != 2 || external.is_some()) && (n != 1 || external.is_none()) {
        eprint!("{USAGE}");
        return Ok(1);
    }
    let pg_line = (!no_pg).then(samx_core::pg::command_line);
    let pg = pg_line.as_deref();

    // The new header (from a file, or from the command), and the input.
    let in_name: &str;
    let mut h: Header;
    let mut h_parsed: bool;
    let mut input: Input;
    if let Some(cmd) = &external {
        in_name = &pos[0];
        input = match open_input(in_name, inplace) {
            Ok(i) => i,
            Err(e) => {
                samx_core::hts_log::open_failed_io(in_name, &e);
                error(format!("fail to open file '{in_name}': {}", errno_text(&e)));
                return Ok(1);
            }
        };
        let ih = match &mut input {
            Input::Bam(b) => b.read_header(),
            Input::Cram(r) => cram::read_head(r).and_then(|head| {
                let hd = cram_header_text(&head);
                // Keep what was read: the in-place and copy paths start again from the head.
                *r = BufReader::new(Box::new(
                    io::Cursor::new(head.bytes)
                        .chain(std::mem::replace(r, BufReader::new(Box::new(io::empty())))),
                ) as Box<dyn Read>);
                hd
            }),
            Input::Other => Err(io::ErrorKind::InvalidData.into()),
        };
        let Ok(ih) = ih else {
            eprintln!("[external_reheader] failed to read the header for '{in_name}'.");
            eprintln!("[main_reheader] failed to read the header from '{cmd}'.");
            return Ok(1);
        };
        match external_reheader(&ih, cmd) {
            Some(x) => h = x,
            None => {
                eprintln!("[main_reheader] failed to read the header from '{cmd}'.");
                return Ok(1);
            }
        }
        h_parsed = true;
    } else {
        let hdr_name = &pos[0];
        let opts = ReaderOptions::default();
        let mut r = match AlignmentReader::open(hdr_name, &opts) {
            Ok(r) => r,
            Err(e) => {
                error(format!(
                    "fail to read the header from '{hdr_name}': {}",
                    errno_text(&e)
                ));
                return Ok(1);
            }
        };
        h_parsed = matches!(
            r.format(),
            samx_core::io::Format::Sam | samx_core::io::Format::SamGz
        );
        // Plain text that htslib does not detect as SAM has no header to read.
        let not_sam = r.format() == samx_core::io::Format::Sam
            && hdr_name != "-"
            && samx_core::io::open_stream(hdr_name)
                .and_then(|f| {
                    let mut head = Vec::with_capacity(1024);
                    f.take(1024).read_to_end(&mut head).map(|_| head)
                })
                .is_ok_and(|head| !head.is_empty() && !looks_like_sam(&head));
        let header = if not_sam {
            Err(())
        } else {
            r.read_header().map_err(|_| ())
        };
        h = match header {
            Ok(h) => h,
            Err(_) => {
                eprintln!("[main_reheader] failed to read the header for '{hdr_name}'.");
                return Ok(1);
            }
        };
        in_name = &pos[1];
        input = match open_input(in_name, inplace) {
            Ok(i) => i,
            Err(e) => {
                samx_core::hts_log::open_failed_io(in_name, &e);
                error(format!("fail to open file '{in_name}': {}", errno_text(&e)));
                return Ok(1);
            }
        };
    }

    let r = match input {
        Input::Bam(mut b) => {
            if inplace {
                error(format!("cannot reheader BAM '{in_name}' in-place"));
                -1
            } else {
                bam_reheader(&mut b, in_name, &mut h, external.is_some(), h_parsed, pg)
            }
        }
        Input::Cram(mut rd) => {
            // CRAM headers are always parsed (cram_write_SAM_hdr works on the header records).
            h_parsed = true;
            if inplace {
                cram_inplace(in_name, &mut rd, &mut h, pg)
            } else {
                cram_reheader(&mut rd, &mut h, h_parsed, pg)
            }
        }
        Input::Other => {
            error(format!("input file '{in_name}' must be BAM or CRAM"));
            -1
        }
    };
    Ok((-r) as u8)
}

fn open_input(path: &str, inplace: bool) -> io::Result<Input> {
    if inplace && samx_core::remote::is_url(path) {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            "cannot reheader remote URL in-place",
        ));
    }
    if inplace && path != "-" {
        // sam_open(fn, "r+") needs the file to be writable.
        OpenOptions::new().read(true).write(true).open(path)?;
    }
    detect(open_raw(path)?)
}

/// `bam_reheader`.
fn bam_reheader(
    b: &mut BamIn<BufReader<Box<dyn Read>>>,
    in_name: &str,
    h: &mut Header,
    skip_header: bool,
    h_parsed: bool,
    pg: Option<&str>,
) -> i32 {
    // `bam_hdr_read` checks the EOF marker first.
    if !skip_header && samx_core::hts_log::check_eof_path(in_name) == Some(false) {
        samx_core::hts_log::bam_hdr_read_eof_warning();
    }
    if !skip_header && b.read_header().is_err() {
        eprintln!("Couldn't read header");
        return -1;
    }
    if finish_header(h, h_parsed, pg).is_err() {
        return -1;
    }
    let stdout = io::stdout();
    let mut out = io::BufWriter::with_capacity(1 << 17, stdout.lock());
    let mut first = Vec::new();
    bgzf_blocks(&h.to_bam_bytes(), &mut first);
    if b.off < b.block.len() {
        bgzf_blocks(&b.block[b.off..], &mut first);
    }
    let write_fail = |e: io::Error| {
        error(format!("Error writing to output file: {}", errno_text(&e)));
        -1
    };
    if let Err(e) = out.write_all(&first) {
        return write_fail(e);
    }
    // The remaining compressed blocks, as they are.
    let mut buf = vec![0u8; 1 << 20];
    loop {
        let n = match b.r.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(_) => {
                eprintln!("[bam_reheader] Error reading input file");
                return -1;
            }
        };
        if let Err(e) = out.write_all(&buf[..n]) {
            return write_fail(e);
        }
    }
    if out.write_all(&BGZF_EOF).and_then(|()| out.flush()).is_err() {
        eprintln!("[bam_reheader] Error closing output file");
        return -1;
    }
    0
}

/// `cram_reheader`: a new file definition and header container on stdout, then the input's
/// containers as they are, then an EOF container.
fn cram_reheader(
    r: &mut BufReader<Box<dyn Read>>,
    h: &mut Header,
    h_parsed: bool,
    pg: Option<&str>,
) -> i32 {
    let head = match cram::read_head(r) {
        Ok(x) => x,
        Err(_) => return -1,
    };
    if !matches!(head.major, 2 | 3) {
        eprintln!("[cram_reheader] unsupported CRAM version {}", head.major);
        return -1;
    }
    if finish_header(h, h_parsed, pg).is_err() {
        return -1;
    }
    // `cram_write_SAM_hdr` fills in missing @SQ M5 tags from the UR references.
    if let Err(e) = m5::fill(h) {
        error(e);
        return -1;
    }
    let stdout = io::stdout();
    let mut out = io::BufWriter::with_capacity(1 << 17, stdout.lock());
    let mut ret = 0;
    if cram::new_head(head.major, head.minor, h.text())
        .and_then(|hdr| out.write_all(&hdr))
        .is_err()
    {
        ret = -1;
    }
    // Container by container: a container header that does not read ends the copy (exit 0, as
    // htslib's loop does); a block that does not read is an error. Either way the EOF container
    // is written.
    'containers: while ret == 0 {
        let Ok(Some((c, _))) = cram::read_container(r, head.major) else {
            break;
        };
        if out.write_all(&c.store(head.major)).is_err() {
            ret = -1;
            break;
        }
        for _ in 0..c.num_blocks {
            match cram::copy_block(r, head.major) {
                Ok(b) => {
                    if out.write_all(&b).is_err() {
                        ret = -1;
                        break 'containers;
                    }
                }
                Err(_) => {
                    ret = -1;
                    break 'containers;
                }
            }
        }
    }
    if out
        .write_all(&cram::eof_container(head.major))
        .and_then(|()| out.flush())
        .is_err()
    {
        ret = -1;
    }
    ret
}

/// `cram_reheader_inplace`.
fn cram_inplace(
    path: &str,
    r: &mut BufReader<Box<dyn Read>>,
    h: &mut Header,
    pg: Option<&str>,
) -> i32 {
    let head = match cram::read_head(r) {
        Ok(x) => x,
        Err(_) => return -1,
    };
    if !matches!(head.major, 2 | 3) {
        eprintln!(
            "[cram_reheader_inplace] unsupported CRAM version {}",
            head.major
        );
        return -1;
    }
    if finish_header(h, true, pg).is_err() {
        return -1;
    }
    let bytes = match cram::inplace(&head, h.text()) {
        Ok(b) => b,
        Err(cram::InplaceError::NoRoom) => return -2,
        Err(cram::InplaceError::Fail) => return -1,
    };
    if path == "-" {
        // htslib cannot seek on a pipe.
        return -1;
    }
    let res = OpenOptions::new().write(true).open(path).and_then(|mut f| {
        f.seek(SeekFrom::Start(cram::FILE_DEF_LEN as u64))?;
        f.write_all(&bytes)?;
        f.flush()
    });
    if res.is_err() { -1 } else { 0 }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn read_bgzf_block_rejects_deflate_bomb() {
        let mut enc = flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::best());
        // 200 KiB of zeros compresses well within one BGZF block while exceeding 64 KiB.
        enc.write_all(&vec![0u8; 200_000]).unwrap();
        let cdata = enc.finish().unwrap();
        let bsize = 18 + cdata.len() + 8 - 1;
        assert!(bsize <= u16::MAX as usize);

        let make_block = |isize: u32| {
            let mut block = Vec::with_capacity(bsize + 1);
            block.extend_from_slice(&[
                0x1f, 0x8b, 0x08, 0x04, // ID1, ID2, CM=8, FLG=FEXTRA
                0, 0, 0, 0, // MTIME
                0, 0xff, // XFL, OS
                6, 0, // XLEN = 6
                b'B', b'C', 2, 0, // BC subfield header
            ]);
            block.extend_from_slice(&(bsize as u16).to_le_bytes());
            block.extend_from_slice(&cdata);
            block.extend_from_slice(&0u32.to_le_bytes());
            block.extend_from_slice(&isize.to_le_bytes());
            block
        };

        for spoofed_isize in [16u32, 1 << 16] {
            let err = read_bgzf_block(&mut io::Cursor::new(make_block(spoofed_isize))).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert_eq!(err.to_string(), "invalid BGZF block");
        }
    }

    #[test]
    fn read_bgzf_block_roundtrips_valid_block() {
        let payload = b"BAM\x01hello";
        let compressed = samx_core::faidx::bgzf::compress_block(payload, 6).unwrap();
        let out = read_bgzf_block(&mut io::Cursor::new(compressed))
            .unwrap()
            .unwrap();
        assert_eq!(out, payload);
    }
}
