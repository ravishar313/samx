//! Opening alignment inputs (SAM/BAM/CRAM, auto-detected like htslib) and outputs.

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};

use noodles::sam::alignment::RecordBuf;
use noodles::{bam, cram, sam};

use crate::bgzf_out::BgzfWriter;
use crate::header::Header;
use crate::index::bgzf::Reader as BgzfReader;

/// `File::open`. On Windows a directory cannot be opened at all (access denied, or for a name
/// ending in a separator an invalid name); there it fails as reading one fails on Linux, with
/// EISDIR, so htslib's messages for a directory input follow. On Windows and macOS the Unix
/// device paths open the standard streams as Linux does (see [`unix_dev`]).
pub fn open_file<P: AsRef<Path>>(path: P) -> io::Result<File> {
    if let Some(d) = unix_dev(path.as_ref()) {
        return dev_file(d, false);
    }
    File::open(path.as_ref()).map_err(|e| dir_error(path.as_ref(), e))
}

/// `File::create`, failing with EISDIR for a directory on Windows as `open(O_WRONLY)` does on
/// Linux (see [`open_file`]).
pub fn create_file<P: AsRef<Path>>(path: P) -> io::Result<File> {
    if let Some(d) = unix_dev(path.as_ref()) {
        return dev_file(d, true);
    }
    File::create(path.as_ref()).map_err(|e| dir_error(path.as_ref(), e))
}

/// A readable, seekable byte stream backed either by a local [`File`] or a buffered HTTP/HTTPS
/// [`crate::remote::RemoteReader`].
pub enum ByteStream {
    Local(File),
    #[cfg(feature = "remote")]
    Remote(Box<crate::remote::RemoteReader>),
}

impl ByteStream {
    /// Whether this stream points to a local directory.
    pub fn is_dir(&self) -> io::Result<bool> {
        match self {
            Self::Local(f) => Ok(f.metadata()?.is_dir()),
            #[cfg(feature = "remote")]
            Self::Remote(_) => Ok(false),
        }
    }

    /// End-of-stream EOF verifier for a remote stream (`None` for local files).
    pub fn remote_eof(&self) -> Option<crate::hts_log::RemoteEof> {
        match self {
            Self::Local(_) => None,
            #[cfg(feature = "remote")]
            Self::Remote(r) => Some(r.remote_eof()),
        }
    }
}

impl Read for ByteStream {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Self::Local(f) => f.read(buf),
            #[cfg(feature = "remote")]
            Self::Remote(r) => r.read(buf),
        }
    }
}

impl Seek for ByteStream {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        match self {
            Self::Local(f) => f.seek(pos),
            #[cfg(feature = "remote")]
            Self::Remote(r) => r.seek(pos),
        }
    }
}

/// Open `path` as a local [`File`] or, when it is an `http://` or `https://` URL, as a buffered
/// remote stream.
pub fn open_stream<P: AsRef<Path>>(path: P) -> io::Result<ByteStream> {
    let path = path.as_ref();
    if let Some(url) = path.to_str().filter(|s| crate::remote::is_url(s)) {
        #[cfg(feature = "remote")]
        return Ok(ByteStream::Remote(Box::new(
            crate::remote::RemoteReader::open(url)?,
        )));
        #[cfg(not(feature = "remote"))]
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("remote URLs require the `remote` Cargo feature: {url}"),
        ));
    }
    Ok(ByteStream::Local(open_file(path)?))
}

/// Read an entire local file or `http(s)://` resource into memory, failing if it exceeds
/// `max_bytes`.
pub fn read_bytes<P: AsRef<Path>>(path: P, max_bytes: u64) -> io::Result<Vec<u8>> {
    let path = path.as_ref();
    if let Some(url) = path.to_str().filter(|s| crate::remote::is_url(s)) {
        return crate::remote::read_bytes(url, max_bytes);
    }
    let mut data = Vec::new();
    open_file(path)?
        .take(max_bytes.saturating_add(1))
        .read_to_end(&mut data)?;
    if data.len() as u64 > max_bytes {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "file exceeds maximum supported size ({max_bytes} bytes): {}",
                path.display()
            ),
        ));
    }
    Ok(data)
}

/// `std::fs::read`, failing with EISDIR for a directory on Windows (see [`open_file`]).
pub fn read_file<P: AsRef<Path>>(path: P) -> io::Result<Vec<u8>> {
    if unix_dev(path.as_ref()).is_some() {
        let mut data = Vec::new();
        open_file(path)?.read_to_end(&mut data)?;
        return Ok(data);
    }
    std::fs::read(path.as_ref()).map_err(|e| dir_error(path.as_ref(), e))
}

/// Whether `path` names something that exists (`stat` succeeds), counting the Unix device paths
/// on Windows.
pub fn path_exists<P: AsRef<Path>>(path: P) -> bool {
    unix_dev(path.as_ref()).is_some() || std::fs::metadata(path.as_ref()).is_ok()
}

/// A Unix device path that samtools users pass for the standard streams.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UnixDev {
    Stdin,
    Stdout,
    Stderr,
    Null,
}

/// On Windows, `/dev/stdin`, `/dev/stdout`, `/dev/stderr` and `/dev/null` (exactly these
/// spellings) name the standard streams and the null device, as on Linux and as MSYS2 and
/// Cygwin map them, so command lines and file lists written for samtools work unchanged.
/// On macOS the paths exist, but opening `/dev/stdin` duplicates the descriptor, sharing its
/// position, where Linux opens the file again from the start; samx gives Linux's behaviour
/// there too, so an input read twice (bedcov's header and data, a file list naming
/// `/dev/stdin` twice) works as with samtools on Linux. On Linux the kernel resolves them
/// itself, so this is `None`.
pub fn unix_dev(path: &Path) -> Option<UnixDev> {
    if !(cfg!(windows) || cfg!(target_os = "macos")) {
        return None;
    }
    match path.to_str()? {
        "/dev/stdin" => Some(UnixDev::Stdin),
        "/dev/stdout" => Some(UnixDev::Stdout),
        "/dev/stderr" => Some(UnixDev::Stderr),
        "/dev/null" => Some(UnixDev::Null),
        _ => None,
    }
}

/// Whether `f` is backed by a regular disk file (`FILE_TYPE_DISK`).
///
/// On Windows, `Metadata::is_file()` checks file attributes rather than handle type and can return
/// `true` for anonymous pipes; calling `SetFilePointerEx` on a pipe can then succeed without
/// moving the FIFO stream, so reading after `SeekFrom::End(-28)` consumes 28 bytes from the pipe.
#[cfg(windows)]
pub fn is_disk_file(f: &File) -> bool {
    use std::os::windows::io::{AsRawHandle, RawHandle};
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn GetFileType(h: RawHandle) -> u32;
    }
    const FILE_TYPE_DISK: u32 = 0x0001;
    // SAFETY: `f` is a live `File` handle for the duration of the call.
    unsafe { GetFileType(f.as_raw_handle()) == FILE_TYPE_DISK }
}

/// A new handle on a standard stream, as opening `/proc/self/fd/N` gives on Linux: for a
/// regular file a new open of that file, with its own position from the start (and for
/// writing, truncated); for a pipe or console the same stream. Or the null device.
#[cfg(windows)]
fn dev_file(d: UnixDev, write: bool) -> io::Result<File> {
    use std::os::windows::io::{AsHandle, AsRawHandle, FromRawHandle, RawHandle};
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn ReOpenFile(h: RawHandle, access: u32, share: u32, flags: u32) -> RawHandle;
    }
    const GENERIC_READ: u32 = 0x8000_0000;
    const GENERIC_WRITE: u32 = 0x4000_0000;
    const SHARE_ALL: u32 = 0x7; // FILE_SHARE_READ | FILE_SHARE_WRITE | FILE_SHARE_DELETE
    let handle = match d {
        UnixDev::Null if write => return File::create("NUL"),
        UnixDev::Null => return File::open("NUL"),
        UnixDev::Stdin => io::stdin().as_handle().try_clone_to_owned()?,
        UnixDev::Stdout => io::stdout().as_handle().try_clone_to_owned()?,
        UnixDev::Stderr => io::stderr().as_handle().try_clone_to_owned()?,
    };
    let dup = File::from(handle);
    if !is_disk_file(&dup) {
        return Ok(dup);
    }
    let access = if write { GENERIC_WRITE } else { GENERIC_READ };
    // SAFETY: `dup` is a valid open file handle for the duration of the call; the returned
    // handle, when valid, is new and owned by the `File` built from it.
    let h = unsafe { ReOpenFile(dup.as_raw_handle(), access, SHARE_ALL, 0) };
    if h.is_null() || h as isize == -1 {
        return Err(io::Error::last_os_error());
    }
    // SAFETY: `h` is a valid handle that nothing else owns.
    let f = unsafe { File::from_raw_handle(h) };
    if write {
        f.set_len(0)?;
    }
    Ok(f)
}

/// macOS: as on Windows above. A regular file behind the stream is opened again by its path
/// (`fcntl(F_GETPATH)`), so it gets its own position from the start, as `/proc/self/fd/N` gives
/// on Linux; a pipe or terminal, or a file whose path is gone, is the stream itself.
#[cfg(target_os = "macos")]
fn dev_file(d: UnixDev, write: bool) -> io::Result<File> {
    use std::ffi::{CStr, OsStr};
    use std::os::fd::{AsFd, AsRawFd};
    use std::os::raw::{c_char, c_int};
    use std::os::unix::ffi::OsStrExt;
    unsafe extern "C" {
        fn fcntl(fd: c_int, cmd: c_int, ...) -> c_int;
    }
    const F_GETPATH: c_int = 50;
    const MAXPATHLEN: usize = 1024;
    let fd = match d {
        UnixDev::Null if write => return File::create("/dev/null"),
        UnixDev::Null => return File::open("/dev/null"),
        UnixDev::Stdin => io::stdin().as_fd().try_clone_to_owned()?,
        UnixDev::Stdout => io::stdout().as_fd().try_clone_to_owned()?,
        UnixDev::Stderr => io::stderr().as_fd().try_clone_to_owned()?,
    };
    let dup = File::from(fd);
    if !dup.metadata().is_ok_and(|m| m.is_file()) {
        return Ok(dup);
    }
    let mut buf = [0 as c_char; MAXPATHLEN];
    // SAFETY: F_GETPATH writes a NUL-terminated path of at most MAXPATHLEN bytes into `buf`;
    // `dup` stays open for the call.
    if unsafe { fcntl(dup.as_raw_fd(), F_GETPATH, buf.as_mut_ptr()) } == -1 {
        return Ok(dup);
    }
    // SAFETY: on success `buf` holds a NUL-terminated string.
    let path = OsStr::from_bytes(unsafe { CStr::from_ptr(buf.as_ptr()) }.to_bytes());
    if write {
        std::fs::OpenOptions::new()
            .write(true)
            .truncate(true)
            .open(path)
    } else {
        File::open(path)
    }
}

#[cfg(not(any(windows, target_os = "macos")))]
fn dev_file(_: UnixDev, _: bool) -> io::Result<File> {
    unreachable!("unix_dev is None on Linux")
}

/// What reading a directory opened on Linux gives: every read fails with EISDIR. For a code
/// path that opens its input and only then reads, when [`open_file`] failed with EISDIR.
pub struct DirReader;

impl Read for DirReader {
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        Err(crate::hts_log::os_error(crate::hts_log::EISDIR))
    }
}

fn dir_error(path: &Path, e: io::Error) -> io::Error {
    if cfg!(windows) && e.raw_os_error().is_some() && path.is_dir() {
        crate::hts_log::os_error(crate::hts_log::EISDIR)
    } else {
        e
    }
}

/// A directory separator in a path: `/`, and on Windows also `\`. Where htslib and samtools
/// take a file's base name after the last `/`, a Windows path is split at either.
pub fn is_path_sep(b: u8) -> bool {
    b == b'/' || (cfg!(windows) && b == b'\\')
}

/// Path value samtools uses for stdin/stdout.
pub const STDIO: &str = "-";

/// Detected on-disk format of an alignment input.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Sam,
    /// BGZF-compressed SAM.
    SamGz,
    Bam,
    Cram,
    /// FASTQ (plain or compressed), read as unmapped records.
    Fastq,
    /// FASTA (plain or compressed), read as unmapped records.
    Fasta,
}

type Input = Box<dyn BufRead>;

/// Run independent SAM conversion jobs, recycling two batches per worker. `fill`
/// submits one final batch on false; `deliver` can stop further reads on false,
/// but still receives any outstanding batches in order (for reader resumption).
pub fn ordered_batches<B: Default + Send, W: FnMut(&mut B)>(
    threads: usize,
    init: impl Fn() -> W + Sync,
    mut fill: impl FnMut(&mut B) -> bool,
    mut deliver: impl FnMut(&mut B) -> io::Result<bool>,
) -> io::Result<()> {
    use std::sync::mpsc::sync_channel;

    if threads <= 1 {
        let mut batch = B::default();
        let mut work = init();
        loop {
            let more = fill(&mut batch);
            work(&mut batch);
            if !deliver(&mut batch)? || !more {
                return Ok(());
            }
        }
    }
    let workers = threads.min(16);
    std::thread::scope(|scope| {
        let mut lanes = Vec::with_capacity(workers);
        for _ in 0..workers {
            let (submit, jobs) = sync_channel::<B>(2);
            let (done, results) = sync_channel(2);
            let init = &init;
            std::thread::Builder::new().spawn_scoped(scope, move || {
                let mut work = init();
                for mut batch in jobs {
                    work(&mut batch);
                    if done.send(batch).is_err() {
                        break;
                    }
                }
            })?;
            lanes.push((submit, results));
        }
        let mut more = true;
        let mut pending = 0usize;
        for (submit, _) in lanes.iter().cycle().take(2 * workers) {
            let mut batch = B::default();
            more = fill(&mut batch);
            submit.send(batch).expect("SAM worker stopped");
            pending += 1;
            if !more {
                break;
            }
        }
        for (submit, results) in lanes.iter().cycle() {
            let mut batch = results.recv().expect("SAM worker stopped");
            if deliver(&mut batch)? && more {
                more = fill(&mut batch);
                submit.send(batch).expect("SAM worker stopped");
            } else {
                more = false;
                pending -= 1;
                if pending == 0 {
                    break;
                }
            }
        }
        Ok(())
    })
}

enum Inner {
    Sam(sam::io::Reader<Input>),
    SamGz(sam::io::Reader<BgzfReader<Input>>),
    Bam(bam::io::Reader<BgzfReader<Input>>),
    Cram(cram::io::Reader<Input>),
    Fastx(crate::fastq::Reader<Input>),
}

/// The CRAM file definition and SAM header container: the header, keeping its raw text.
pub(crate) fn read_cram_header<R: Read>(r: &mut cram::io::Reader<R>) -> io::Result<Header> {
    let mut text = Vec::new();
    let mut hr = r.header_reader();
    hr.read_magic_number()?;
    hr.read_format_version()?;
    hr.read_file_id()?;
    let mut cr = hr.container_reader()?;
    {
        let mut raw = cr.raw_sam_header_reader()?;
        raw.read_to_end(&mut text)?;
    }
    cr.discard_to_end()?;
    Header::from_text(text)
}

/// Options for opening an alignment input.
#[derive(Clone, Debug, Default)]
pub struct ReaderOptions {
    /// Reference FASTA (with `.fai`) for CRAM decoding (`-T/--reference`).
    pub reference: Option<PathBuf>,
    /// Reference name/length list (`-t`, or `<-T>.fai`): htslib builds `@SQ` lines from it when
    /// a SAM header has none (`sam_hdr_create` with `fn_aux`).
    pub fai_list: Option<PathBuf>,
    /// Extra BGZF inflate threads for BAM / SAM.gz input (`-@`); 0 = inflate on this thread.
    pub threads: usize,
    /// Decode only what counting needs (CRAM): flags, positions, CIGAR, MAPQ and mate fields,
    /// no names, bases, qualities or tags, and no reference (so no MD/NM). Like htslib's
    /// `CRAM_OPT_REQUIRED_FIELDS` for `samtools view -c`. Other formats ignore it.
    pub minimal: bool,
    /// CRAM: the reference is another input's (`CRAM_OPT_SHARED_REF`, as `mpileup` sets for every
    /// file after the first), so this input never loads `-T` itself: no `sanitise_SQ_lines`
    /// (its warnings, and the `@SQ` lengths it corrects).
    pub shared_reference: bool,
}

/// A sequential reader over SAM, BGZF-SAM, BAM or CRAM.
pub struct AlignmentReader {
    inner: Inner,
    format: Format,
    /// CRAM `@SQ` M5/UR fields for the reference lookup, set when the header is read.
    header_refs: Option<crate::cram_ref::HeaderRefs>,
    fai_list: Option<PathBuf>,
    /// CRAM minimal decoding ([`ReaderOptions::minimal`]).
    minimal: bool,
    /// Extra threads ([`ReaderOptions::threads`]): CRAM containers are decoded on this many
    /// worker threads.
    threads: usize,
    /// CRAM: htslib's name prefix for records stored without a name
    /// ([`crate::raw::cram::name_prefix`] of the input path; `-` until set).
    cram_prefix: Vec<u8>,
    /// CRAM: [`Self::for_each_raw_cram`] leaves the tags undecoded ([`Self::set_cram_skip_tags`]).
    cram_skip_tags: bool,
    /// CRAM: `hts_close`'s "EOF marker is absent" warning ([`Self::set_hts_thread_pool`]).
    eof_warning: bool,
    /// CRAM: generate `MD`/`NM` on decode (htslib `CRAM_OPT_DECODE_MD`; off with
    /// [`Self::set_decode_md`]).
    cram_md: bool,
    /// CRAM: skip slice reference MD5 validation (htslib `CRAM_OPT_IGNORE_MD5`).
    cram_ignore_md5: bool,
    /// The input held no bytes at all (htslib's format detection then fails, so
    /// `sam_hdr_read` does too).
    empty: bool,
    /// SAM: lines read so far, header lines included (htslib's `fp->lineno`, for `Parse error
    /// at line N`).
    sam_lines: u64,
    /// `--input-fmt-option filter=` ([`Self::set_filter`]).
    filter: Option<crate::filter::RecordFilter>,
    /// Remote EOF verifier for CRAM inputs.
    remote_eof: Option<crate::hts_log::RemoteEof>,
    /// Whether remote CRAM EOF was already checked (avoids a duplicate warning in `Drop`).
    remote_eof_checked: bool,
}

pub(crate) fn open_input(path: &str) -> io::Result<Input> {
    Ok(open_input_send(path)?)
}

/// Like [`open_input`], for consumers that read on another thread.
pub(crate) fn open_input_send(path: &str) -> io::Result<Box<dyn BufRead + Send>> {
    if path == STDIO {
        crate::hts_log::set_opened_eof(crate::hts_log::check_eof_path(STDIO));
        return Ok(Box::new(BufReader::with_capacity(1 << 16, io::stdin())));
    }
    if crate::remote::is_url(path) {
        let stream = open_stream(path)?;
        // Verify the trailing BGZF/CRAM EOF marker at end-of-stream (no extra open-time request).
        if let Some(re) = stream.remote_eof() {
            crate::hts_log::set_opened_eof_remote(re);
        }
        return Ok(Box::new(BufReader::with_capacity(1 << 16, stream)));
    }
    // The error keeps its errno but displays as `strerror` alone, as the commands print it
    // after their own `: `.
    let mut file = open_file(path).map_err(crate::hts_log::from_os)?;
    // `bgzf_check_EOF`, for the BAM header reader of whatever reads this input (the error of
    // a directory only shows on the first read).
    crate::hts_log::set_opened_eof(crate::hts_log::check_eof_file(&mut file));
    Ok(Box::new(BufReader::with_capacity(1 << 16, file)))
}

/// How many bytes format detection looks at (htslib's `hts_detect_format2` peek).
const PEEK: usize = 1024;

/// `input` with at least `n` bytes (or all of a shorter stream) in its first `fill_buf`.
fn peekable(mut input: Input, n: usize) -> io::Result<Input> {
    if input.fill_buf()?.len() >= n {
        return Ok(input);
    }
    let mut head = Vec::with_capacity(n);
    while head.len() < n {
        let buf = input.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let take = buf.len().min(n - head.len());
        head.extend_from_slice(&buf[..take]);
        input.consume(take);
    }
    Ok(Box::new(BufReader::with_capacity(
        1 << 16,
        io::Cursor::new(head).chain(input),
    )))
}

/// `hts_close` on a CRAM input whose last container read met the end of the stream without an
/// EOF container.
impl Drop for AlignmentReader {
    fn drop(&mut self) {
        if !self.remote_eof_checked
            && let Inner::Cram(r) = &self.inner
            && (self.eof_warning || !r.read_any_container())
            && r.eof_marker_absent()
        {
            eprintln!("[W::hts_close] EOF marker is absent. The input is probably truncated");
        }
    }
}

impl AlignmentReader {
    fn check_cram_eof(&mut self, finished: bool) -> io::Result<()> {
        if !finished || self.remote_eof_checked {
            return Ok(());
        }
        let Inner::Cram(r) = &self.inner else {
            return Ok(());
        };
        if !r.eof_marker_absent() {
            return Ok(());
        }
        if let Some(re) = self.remote_eof.clone() {
            self.remote_eof_checked = true;
            crate::hts_log::check_remote_missing_eof(&re, true)?;
        }
        Ok(())
    }

    /// Open `path` (`-` for stdin) and detect its format from magic bytes.
    /// A `file##idx##index` name opens `file` (htslib `hts_open` drops the index part).
    pub fn open(path: &str, opts: &ReaderOptions) -> io::Result<Self> {
        Self::open_inner(path, opts, true)
    }

    /// Like [`Self::open`], without emitting `[E::hts_open_format]` on failure (used for
    /// speculative probes such as `htsget://` `class=header` before falling back).
    pub fn open_quiet(path: &str, opts: &ReaderOptions) -> io::Result<Self> {
        Self::open_inner(path, opts, false)
    }

    fn open_inner(path: &str, opts: &ReaderOptions, log_open: bool) -> io::Result<Self> {
        let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
        let mut input = open_input(path).inspect_err(|e| {
            if log_open {
                crate::hts_log::open_failed_io(path, e);
            }
        })?;
        // A directory opens but cannot be read: `hts_hopen` is what fails.
        let head = input
            .fill_buf()
            .map_err(crate::hts_log::from_os)
            .inspect_err(|e| {
                if log_open {
                    crate::hts_log::open_failed_io(path, e);
                }
            })?;
        if let Some(e) = crate::hts_log::cram_v4_open_failure(path, head) {
            crate::hts_log::take_opened_eof_state();
            return Err(e);
        }
        let r = Self::from_reader(input, opts);
        // The EOF verdict of this file belongs to its reader (taken there), not to whatever
        // reader is built next.
        crate::hts_log::take_opened_eof_state();
        let mut r = r.inspect_err(|e| {
            if log_open {
                crate::hts_log::reference_open_failed(path, e);
            }
        })?;
        r.set_name_prefix(path);
        Ok(r)
    }

    /// Name CRAM records stored without a name after `path` (the file the input was opened
    /// as), as htslib does; inputs from [`Self::from_reader`] use `-`.
    pub fn set_name_prefix(&mut self, path: &str) {
        self.cram_prefix = crate::raw::cram::name_prefix(path);
    }

    /// Set a literal CRAM generated-read-name prefix (`--input-fmt-option name_prefix=...`),
    /// truncated to fit `BAM_MAX_QNAME_LEN` as htslib does.
    pub fn set_raw_name_prefix(&mut self, prefix: &[u8]) {
        self.cram_prefix = prefix[..prefix.len().min(254 - 21)].to_vec();
    }

    /// Skip slice reference MD5 verification (`--input-fmt-option ignore_md5=1`).
    pub fn set_ignore_md5(&mut self, on: bool) {
        self.cram_ignore_md5 = on;
        if let Inner::Cram(r) = &mut self.inner {
            r.set_ignore_md5(on);
        }
    }

    /// [`Self::for_each_raw_cram`] decodes CRAM records without their tags where that is safe,
    /// as htslib does when `required_fields` lacks `SAM_AUX` (`samtools fastq`/`fasta` without
    /// tag options): records then carry no stored tags and no `MD`/`NM` (the read group from the
    /// RG series is kept). Off by default; full decoding otherwise.
    pub fn set_cram_skip_tags(&mut self, on: bool) {
        self.cram_skip_tags = on;
    }

    /// Whether `-@` gave htslib a thread pool for this input: htslib's `hts_close` then warns
    /// that a CRAM's EOF marker is absent only when no container was read (unthreaded, it warns
    /// whenever the stream ended without one).
    pub fn set_hts_thread_pool(&mut self, pool: bool) {
        self.eof_warning = !pool;
    }

    /// Wrap an already-open input (used by fuzzing and tests).
    pub fn from_reader(input: Box<dyn BufRead>, opts: &ReaderOptions) -> io::Result<Self> {
        // Consume any pending open-time EOF context up front so it can never leak across formats
        // or early error returns.
        let opened_eof = crate::hts_log::take_opened_eof_state();
        // htslib peeks up to 1024 bytes (`hpeek` waits for them); a pipe may deliver less per
        // read.
        let mut input = peekable(input, PEEK)?;
        let head = input.fill_buf()?;
        let empty = head.is_empty();
        let mut header_refs = None;
        let mut remote_eof = None;
        let (inner, format) = if head.starts_with(b"CRAM") {
            let (repo, refs) = crate::cram_ref::repository(opts.reference.as_deref())?;
            header_refs = Some(refs.shared(opts.shared_reference));
            let mut r = cram::io::reader::Builder::default()
                .set_reference_sequence_repository(repo)
                .build_from_reader(input);
            r.set_minimal_decoding(opts.minimal);
            if let Some(crate::hts_log::OpenedEof::Remote(re)) = opened_eof {
                remote_eof = Some(re);
            }
            (Inner::Cram(r), Format::Cram)
        } else if crate::index::bgzf::check_header(head) == Some(false) {
            // Plain (non-BGZF) gzip: htslib reads FASTQ/FASTA through zlib.
            let gz: Input = Box::new(BufReader::with_capacity(
                1 << 16,
                flate2::bufread::MultiGzDecoder::new(input),
            ));
            let mut gz = peekable(gz, PEEK)?;
            let peek = gz.fill_buf()?;
            if peek.starts_with(b"BAM\x01") {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "BAM compressed with plain gzip (not BGZF) is not supported",
                ));
            }
            match crate::fastq::detect(peek) {
                Some(kind) => Self::fastx(gz, kind, true),
                None => (Inner::Sam(sam::io::Reader::new(gz)), Format::Sam),
            }
        } else if head.starts_with(&[0x1f, 0x8b]) {
            // htslib's BGZF reader semantics with libdeflate (much faster than inflating with
            // noodles' flate2 backend).
            let mut bgzf_reader = BgzfReader::with_threads(input, opts.threads.min(64) as i32);
            bgzf_reader.set_opened_eof(opened_eof);
            return Self::from_bgzf(bgzf_reader, opts);
        } else if let Some(kind) = crate::fastq::detect(head) {
            Self::fastx(input, kind, false)
        } else {
            (Inner::Sam(sam::io::Reader::new(input)), Format::Sam)
        };
        Ok(Self {
            inner,
            format,
            header_refs,
            fai_list: opts.fai_list.clone(),
            minimal: opts.minimal,
            threads: opts.threads,
            cram_prefix: b"-".to_vec(),
            cram_skip_tags: false,
            eof_warning: true,
            cram_md: true,
            cram_ignore_md5: false,
            filter: None,
            empty,
            sam_lines: 0,
            remote_eof,
            remote_eof_checked: false,
        })
    }

    /// Wrap an already-open BGZF stream (BAM or BGZF SAM).
    pub(crate) fn from_bgzf(
        mut bgzf_reader: BgzfReader<Input>,
        opts: &ReaderOptions,
    ) -> io::Result<Self> {
        let peek = bgzf_reader.fill_buf()?;
        let (inner, format) = if peek.starts_with(b"BAM\x01") {
            (Inner::Bam(bam::io::Reader::from(bgzf_reader)), Format::Bam)
        } else if let Some(kind) = crate::fastq::detect(peek) {
            Self::fastx(Box::new(bgzf_reader), kind, true)
        } else {
            (
                Inner::SamGz(sam::io::Reader::new(bgzf_reader)),
                Format::SamGz,
            )
        };
        Ok(Self {
            inner,
            format,
            header_refs: None,
            fai_list: opts.fai_list.clone(),
            minimal: opts.minimal,
            threads: opts.threads,
            cram_prefix: b"-".to_vec(),
            cram_skip_tags: false,
            eof_warning: true,
            cram_md: true,
            cram_ignore_md5: false,
            filter: None,
            empty: false,
            sam_lines: 0,
            remote_eof: None,
            remote_eof_checked: false,
        })
    }

    /// SAM / SAM.gz: the lines read so far, header lines included (htslib's `fp->lineno`). A
    /// caller that reads record lines itself ([`Self::sam_body`]) counts on from here and
    /// reports a failed line with [`noodles::sam::samx_log::read1_failed`].
    pub fn sam_lines(&self) -> u64 {
        self.sam_lines
    }

    /// Whether the input held no bytes at all (see [`Self::from_reader`]).
    pub fn is_empty_input(&self) -> bool {
        self.empty
    }

    fn fastx(input: Input, kind: crate::fastq::Kind, gz: bool) -> (Inner, Format) {
        let format = match kind {
            crate::fastq::Kind::Fastq => Format::Fastq,
            crate::fastq::Kind::Fasta => Format::Fasta,
        };
        (
            Inner::Fastx(crate::fastq::Reader::new(input, kind, gz)),
            format,
        )
    }

    /// Adjust the extra decode threads used for CRAM and SAM parsing (`0` = single-threaded).
    pub fn set_threads(&mut self, threads: usize) {
        self.threads = threads;
    }

    /// Do not generate MD/NM on CRAM decoding (htslib `CRAM_OPT_DECODE_MD = 0`, as `samtools
    /// fastq` sets). Call before reading records.
    pub fn disable_cram_md(&mut self) {
        self.cram_md = false;
    }

    pub fn format(&self) -> Format {
        self.format
    }

    /// The FASTQ/FASTA parser of such an input (records come out as unmapped raw BAM records,
    /// [`crate::fastq::Reader::read`]); `None` for other formats.
    pub fn fastx_reader(&mut self) -> Option<&mut crate::fastq::Reader<Input>> {
        match &mut self.inner {
            Inner::Fastx(r) => Some(r),
            _ => None,
        }
    }

    /// `hts_opt_apply` of `--input-fmt-option` settings: the `fastq_*` ones configure a
    /// FASTQ/FASTA input; other formats ignore them.
    pub fn set_fastq_options<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        match &mut self.inner {
            Inner::Fastx(r) => r.opts_mut().apply_all(list),
            _ => Ok(()),
        }
    }

    /// htslib `CRAM_OPT_DECODE_MD` off: CRAM records come without generated `MD`/`NM` tags
    /// (`samtools mpileup` sets this). Other formats are unaffected.
    pub fn set_decode_md(&mut self, on: bool) {
        self.cram_md = on;
    }

    /// Apply `--input-fmt-option filter=` as htslib's `sam_read1` does: [`Self::for_each_record`],
    /// [`Self::for_each_sam`], [`Self::for_each_raw_cram`] and [`Self::next_raw_bam`] skip the
    /// records it rejects and fail on an evaluation error. FASTA/FASTQ records are not filtered
    /// (htslib returns them before the filter), nor are records read through
    /// [`Self::bam_stream`] or [`Self::sam_body`] directly, and [`Self::for_each_cram_core`]
    /// cannot evaluate one (callers take a full-decoding path when a filter is set).
    pub fn set_filter(&mut self, filter: Option<crate::filter::RecordFilter>) {
        self.filter = filter;
    }

    /// The filter set with [`Self::set_filter`].
    pub fn filter(&self) -> Option<&crate::filter::RecordFilter> {
        self.filter.as_ref()
    }

    /// The next raw BAM record of a BAM input ([`crate::raw::next_record`] on
    /// [`Self::bam_stream`]) that passes the filter. `Ok(false)` at the end; `None` for other
    /// formats.
    pub fn next_raw_bam(&mut self, n_targets: i32, rec: &mut Vec<u8>) -> Option<io::Result<bool>> {
        let Inner::Bam(r) = &mut self.inner else {
            return None;
        };
        let r = r.get_mut();
        Some(loop {
            match crate::raw::next_record(r, n_targets, rec) {
                Ok(true) => match &self.filter {
                    Some(f) => match f.keep_raw(rec) {
                        Ok(true) => break Ok(true),
                        Ok(false) => {}
                        Err(e) => break Err(e),
                    },
                    None => break Ok(true),
                },
                other => break other,
            }
        })
    }

    /// The BGZF stream of a BAM input, positioned after the header once it has been read (for
    /// reading raw records with [`crate::raw::next_record`]). `None` for other formats.
    pub fn bam_stream(&mut self) -> Option<&mut BgzfReader<Input>> {
        match &mut self.inner {
            Inner::Bam(r) => Some(r.get_mut()),
            _ => None,
        }
    }

    /// Read the header, keeping its raw text (see [`Header`]).
    pub fn read_header(&mut self) -> io::Result<Header> {
        let mut text = Vec::new();
        match &mut self.inner {
            Inner::Sam(r) => {
                r.header_reader().read_to_end(&mut text)?;
                self.sam_lines = count_lines(&text);
                check_sam_header(&text, self.fai_list.as_deref())?;
                sam_header(text, self.fai_list.as_deref())
            }
            Inner::SamGz(r) => {
                r.header_reader().read_to_end(&mut text)?;
                self.sam_lines = count_lines(&text);
                check_sam_header(&text, self.fai_list.as_deref())?;
                sam_header(text, self.fai_list.as_deref())
            }
            Inner::Bam(r) => {
                r.get_ref().warn_if_eof_absent();
                let mut magic = true;
                let res = (|| {
                    r.header_reader().read_magic_number()?;
                    magic = false;
                    // All `l_text` bytes, NUL padding included (`bam_hdr_read`; noodles' text
                    // reader stops at the padding).
                    let inner = r.get_mut();
                    let mut l_text = [0u8; 4];
                    inner.read_exact(&mut l_text)?;
                    inner
                        .take(u64::from(u32::from_le_bytes(l_text)))
                        .read_to_end(&mut text)?;
                    let refs = r.header_reader().read_reference_sequences()?;
                    // `sam_hdr_sanitise`: its messages, and a line not starting with `@` fails.
                    if crate::hrecs::sanitise(&text).is_err() {
                        return Err(header_failed());
                    }
                    Header::from_bam(text, refs)
                })();
                if let Err(e) = &res {
                    // A BGZF failure inside `bam_hdr_read`, logged as htslib does.
                    if crate::index::bgzf::BgzfError::of(e).is_some() {
                        eprintln!("{e}");
                        crate::hts_log::error(
                            "bam_hdr_read",
                            if magic {
                                "Invalid BAM binary header"
                            } else {
                                "Error reading BGZF stream"
                            },
                        );
                    }
                }
                res
            }
            Inner::Cram(r) => {
                let mut header = read_cram_header(r)?;
                if let Some(refs) = &self.header_refs {
                    refs.set(header.parsed());
                    header = refs.sanitise(header)?;
                }
                Ok(header)
            }
            // FASTQ and FASTA have no header (`sam_hdr_read` gives an empty one).
            Inner::Fastx(_) => Header::from_text(Vec::new()),
        }
    }

    /// The core fields of every CRAM record (reference id, mate reference id, flag, MAPQ as
    /// htslib decodes them), straight from the decoded record without building a `RecordBuf`
    /// (always core-only decoding, whatever the reader's `minimal`: no names, bases,
    /// qualities, tags or CIGARs, and no reference). `f` returns `Ok(false)` to stop. `None` when the input is
    /// not CRAM, else whether every record was visited.
    #[inline]
    pub fn for_each_cram_core<F>(
        &mut self,
        header: &sam::Header,
        mut f: F,
    ) -> io::Result<Option<bool>>
    where
        F: FnMut(i32, i32, u16, u8) -> io::Result<bool>,
    {
        self.for_each_cram_core_dyn(header, &mut f)
    }

    fn for_each_cram_core_dyn(
        &mut self,
        header: &sam::Header,
        f: &mut dyn FnMut(i32, i32, u16, u8) -> io::Result<bool>,
    ) -> io::Result<Option<bool>> {
        use sam::alignment::Record as _;

        let Inner::Cram(r) = &mut self.inner else {
            return Ok(None);
        };
        let extract = |rec: &cram::Record<'_>| -> io::Result<(i32, i32, u16, u8)> {
            let id = |v: Option<io::Result<usize>>| -> io::Result<i32> {
                Ok(v.transpose()?.map_or(-1, |i| i as i32))
            };
            let flags = rec.flags()?;
            let tid = id(rec.reference_sequence_id(header))?;
            // htslib decodes the mate reference of an unpaired record as `*`.
            let mtid = if flags.is_segmented() {
                id(rec.mate_reference_sequence_id(header))?
            } else {
                -1
            };
            // ... and unmapped records with MAPQ 0 (the MQ series is not stored for them).
            let mapq = match rec.mapping_quality().transpose()? {
                Some(m) => u8::from(m),
                None if flags.is_unmapped() => 0,
                None => 255,
            };
            Ok((tid, mtid, flags.bits(), mapq))
        };
        let done = if self.threads > 0 {
            for_each_cram_core_threaded(r, header, self.threads, &extract, f)?
        } else {
            let mut done = true;
            r.for_each_record_core(header, |rec| {
                let (tid, mtid, bits, mapq) = extract(rec)?;
                let more = f(tid, mtid, bits, mapq)?;
                done &= more;
                Ok(more)
            })?;
            done
        };
        self.check_cram_eof(done)?;
        Ok(Some(done))
    }

    /// Every CRAM record in file order as a raw BAM record (see [`crate::raw::cram`]). `f`
    /// returns `Ok(false)` to stop. `None` when the input is not CRAM, else whether every
    /// record was visited.
    #[inline]
    pub fn for_each_raw_cram<F>(
        &mut self,
        header: &sam::Header,
        mut f: F,
    ) -> io::Result<Option<bool>>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        self.for_each_raw_cram_dyn(header, &mut f)
    }

    pub(crate) fn for_each_raw_cram_dyn(
        &mut self,
        header: &sam::Header,
        f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
    ) -> io::Result<Option<bool>> {
        let Inner::Cram(r) = &mut self.inner else {
            return Ok(None);
        };
        let filter = self.filter.clone();
        let mut f = move |rec: &[u8]| -> io::Result<bool> {
            match &filter {
                Some(flt) if !flt.keep_raw(rec)? => Ok(true),
                _ => f(rec),
            }
        };
        let skip_tags = self.cram_skip_tags && !self.minimal;
        let done = if self.threads > 0 {
            crate::raw::cram::for_each_threaded(
                r,
                header,
                self.minimal,
                skip_tags,
                self.cram_md,
                &self.cram_prefix,
                self.threads,
                f,
            )?
        } else {
            let mut conv = crate::raw::cram::CramRaw::new(header, self.minimal, &self.cram_prefix);
            if !self.cram_md {
                conv = conv.without_md_nm();
            }
            let mut done = true;
            if skip_tags {
                let mut conv = conv.without_md_nm();
                let repo = r.reference_sequence_repository().clone();
                let mut container = noodles::cram::io::reader::Container::default();
                let mut visit = |rec: &noodles::cram::Record<'_>| {
                    let more = f(conv.encode(rec)?)?;
                    done &= more;
                    Ok(more)
                };
                while r.read_container(&mut container)? != 0 {
                    if !noodles::cram::io::reader::visit_container_without_tags_ignore_md5(
                        header,
                        &container,
                        &repo,
                        self.cram_ignore_md5,
                        &mut visit,
                    )? {
                        break;
                    }
                }
            } else {
                r.for_each_record(header, |rec| {
                    let more = f(conv.encode(rec)?)?;
                    done &= more;
                    Ok(more)
                })?;
            }
            done
        };
        self.check_cram_eof(done)?;
        Ok(Some(done))
    }

    /// The text after the header of a SAM or SAM.gz input, for callers that parse record lines
    /// themselves (call after [`AlignmentReader::read_header`]); `None` for BAM and CRAM.
    pub fn sam_body(&mut self) -> Option<&mut dyn BufRead> {
        match &mut self.inner {
            Inner::Sam(r) => Some(r.get_mut()),
            Inner::SamGz(r) => Some(r.get_mut()),
            _ => None,
        }
    }

    /// [`Self::for_each_record`] for SAM and SAM.gz input, with each line that [`crate::samfast`]
    /// takes handed over as the raw BAM record noodles' BAM writer would make of it
    /// ([`SamRecord::Raw`]); every other line is read exactly as `for_each_record` reads it
    /// ([`SamRecord::Buf`]). `Ok(false)` (nothing read) for other formats.
    #[inline]
    pub fn for_each_sam<F>(&mut self, header: &sam::Header, mut f: F) -> io::Result<bool>
    where
        F: FnMut(SamRecord<'_>) -> io::Result<bool>,
    {
        self.for_each_sam_dyn(header, &mut f)
    }

    fn for_each_sam_dyn(
        &mut self,
        header: &sam::Header,
        f: &mut dyn FnMut(SamRecord<'_>) -> io::Result<bool>,
    ) -> io::Result<bool> {
        let body: &mut dyn BufRead = match &mut self.inner {
            Inner::Sam(r) => r.get_mut(),
            Inner::SamGz(r) => r.get_mut(),
            _ => return Ok(false),
        };
        let lineno = &mut self.sam_lines;
        let filter = self.filter.as_ref();
        let mut f = |r: SamRecord<'_>| -> io::Result<bool> {
            if let Some(flt) = filter {
                let keep = match &r {
                    SamRecord::Raw(raw) => flt.keep_raw(raw)?,
                    SamRecord::Buf(rb) => flt.keep_buf(rb)?,
                };
                if !keep {
                    return Ok(true);
                }
            }
            f(r)
        };
        if self.threads > 1 {
            use crate::samfast::{Batch, SamFast};

            let mut rb = RecordBuf::default();
            let mut record = Vec::new();
            let mut stopped = false;
            let mut unread = Vec::new();
            let mut deferred = None;
            ordered_batches(
                self.threads,
                || {
                    let mut fast =
                        SamFast::new(header.reference_sequences().keys().map(|n| &n[..]));
                    let mut scratch = Vec::new();
                    move |batch: &mut Batch| batch.encode(&mut fast, &mut scratch)
                },
                |batch| batch.fill(body),
                |batch| {
                    let (mut start, mut offset) = (0, 0);
                    for &(end, next) in &batch.ends {
                        if stopped {
                            break;
                        }
                        *lineno += 1;
                        let go = if next > offset {
                            record.clear();
                            record.extend_from_slice(&batch.raw[offset..next]);
                            f(SamRecord::Raw(&mut record))?
                        } else {
                            sam_fallback(&batch.text[start..end], header, *lineno, &mut rb, &mut f)?
                        };
                        stopped = !go;
                        (start, offset) = (end, next);
                    }
                    if stopped {
                        unread.extend_from_slice(&batch.text[start..]);
                        if batch.error.is_some() {
                            deferred = batch.error.take();
                        }
                    } else if let Some(err) = batch.error.take() {
                        return Err(err);
                    }
                    Ok(!stopped)
                },
            )?;
            if !unread.is_empty() || deferred.is_some() {
                let empty = Inner::Sam(sam::io::Reader::new(Box::new(io::empty())));
                let rest: Input = match std::mem::replace(&mut self.inner, empty) {
                    Inner::Sam(reader) => reader.into_inner(),
                    Inner::SamGz(reader) => Box::new(reader.into_inner()),
                    _ => unreachable!(),
                };
                let prefix = io::Cursor::new(unread).chain(BufReader::new(DeferredError(deferred)));
                self.inner = Inner::Sam(sam::io::Reader::new(Box::new(prefix.chain(rest))));
            }
            return Ok(true);
        }
        let mut fast =
            crate::samfast::SamFast::new(header.reference_sequences().keys().map(|n| &n[..]));
        let (mut line, mut raw, mut rb) = (Vec::new(), Vec::new(), RecordBuf::default());
        let mut one = |line: &[u8], raw: &mut Vec<u8>| -> io::Result<bool> {
            *lineno += 1;
            let text = line.strip_suffix(b"\n").unwrap_or(line);
            if fast.encode(text, raw) {
                return f(SamRecord::Raw(raw));
            }
            sam_fallback(line, header, *lineno, &mut rb, &mut f)
        };
        loop {
            let buf = body.fill_buf()?;
            if buf.is_empty() {
                break;
            }
            // Lines that lie whole in the buffer are parsed in place; the rest (and a last line
            // without `\n`) are copied out first.
            let go = match memchr::memchr(b'\n', buf) {
                Some(i) => {
                    let go = one(&buf[..=i], &mut raw)?;
                    body.consume(i + 1);
                    go
                }
                None => {
                    line.clear();
                    body.read_until(b'\n', &mut line)?;
                    one(&line, &mut raw)?
                }
            };
            if !go {
                break;
            }
        }
        Ok(true)
    }

    /// Visit every record in file order. `f` returns `Ok(false)` to stop early.
    #[inline]
    pub fn for_each_record<F>(&mut self, header: &sam::Header, mut f: F) -> io::Result<()>
    where
        F: FnMut(&RecordBuf) -> io::Result<bool>,
    {
        self.for_each_record_dyn(header, &mut f)
    }

    pub(crate) fn for_each_record_dyn(
        &mut self,
        header: &sam::Header,
        f: &mut dyn FnMut(&RecordBuf) -> io::Result<bool>,
    ) -> io::Result<()> {
        let mut record = RecordBuf::default();
        let lineno = &mut self.sam_lines;
        let filter = match self.inner {
            Inner::Fastx(_) => None,
            _ => self.filter.as_ref(),
        };
        let mut f = |r: &RecordBuf| -> io::Result<bool> {
            match filter {
                Some(flt) if !flt.keep_buf(r)? => Ok(true),
                _ => f(r),
            }
        };
        // `sam_read1_sam`: one line, with htslib's warning when it fails to parse.
        let mut sam_read1 = |n: io::Result<usize>| {
            *lineno += 1;
            n.map_err(|e| sam::samx_log::read1_failed(e, *lineno))
        };
        match &mut self.inner {
            Inner::Sam(r) => {
                while sam_read1(r.read_record_buf(header, &mut record))? != 0 {
                    normalize_sam_sequence(&mut record);
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::SamGz(r) => {
                while sam_read1(r.read_record_buf(header, &mut record))? != 0 {
                    normalize_sam_sequence(&mut record);
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Bam(r) => {
                let n_targets = header.reference_sequences().len() as i32;
                let mut raw = Vec::new();
                while crate::raw::next_record_buf(r.get_mut(), n_targets, &mut raw, &mut record)? {
                    if !f(&record)? {
                        break;
                    }
                }
            }
            Inner::Cram(r) => {
                // The raw records (htslib's decode fix-ups applied), decoded.
                let mut conv =
                    crate::raw::cram::CramRaw::new(header, self.minimal, &self.cram_prefix);
                if !self.cram_md {
                    conv = conv.without_md_nm();
                }
                let mut done = true;
                r.for_each_record(header, |rec| {
                    crate::raw::cram::decode_buf(conv.encode(rec)?, &mut record)?;
                    let more = f(&record)?;
                    done &= more;
                    Ok(more)
                })?;
                self.check_cram_eof(done)?;
            }
            Inner::Fastx(r) => {
                let mut raw = Vec::new();
                let mut framed = Vec::new();
                while r.read(&mut raw)? {
                    framed.clear();
                    framed.extend_from_slice(&(raw.len() as u32).to_le_bytes());
                    framed.extend_from_slice(&raw);
                    bam::io::Reader::from(&framed[..]).read_record_buf(header, &mut record)?;
                    if !f(&record)? {
                        break;
                    }
                }
            }
        }
        Ok(())
    }
}

/// Open an output sink (`-` for stdout). Bytes are written verbatim on every
/// platform (Rust never applies text-mode newline translation on Windows).
/// htslib stores SAM SEQ as 4-bit codes (`seq_nt16_table`), so on output every base comes back
/// as one of `=ACMGRSVTWYHKDBN`: lowercase is uppercased, `U` becomes `T`, anything else `N`.
/// A SAM header; without `@SQ` lines, they come from the `fai_list` (name and length columns),
/// appended at the end like htslib's `sam_hdr_create`. A missing list file is ignored.
fn sam_header(mut text: Vec<u8>, fai_list: Option<&Path>) -> io::Result<Header> {
    let has_sq = text.starts_with(b"@SQ\t") || text.windows(5).any(|w| w == b"\n@SQ\t");
    if let (false, Some(list)) = (has_sq, fai_list)
        && let Ok(data) = crate::io::read_file(list)
    {
        if !text.is_empty() && !text.ends_with(b"\n") {
            text.push(b'\n');
        }
        for line in data.split(|&b| b == b'\n') {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            let mut cols = line.split(|&b| b == b'\t');
            let (Some(name), Some(len)) = (cols.next(), cols.next()) else {
                continue;
            };
            if name.is_empty() {
                continue;
            }
            text.extend_from_slice(b"@SQ\tSN:");
            text.extend_from_slice(name);
            text.extend_from_slice(b"\tLN:");
            text.extend_from_slice(len);
            text.push(b'\n');
        }
    }
    Header::from_text(text)
}

/// `sam_hdr_build_from_sam_file`'s checks on a SAM header text (logged as htslib logs them).
fn check_sam_header(text: &[u8], fai_list: Option<&Path>) -> io::Result<()> {
    crate::hrecs::check_sam_file(text, fai_list).map_err(|()| header_failed())
}

/// `sam_hdr_read` failed after logging why.
fn header_failed() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, sam::samx_log::Reported)
}

/// Decode CRAM containers in parallel across `workers` threads with core-only decoding
/// (`visit_container_core`), delivering `(tid, mtid, flag, mapq)` tuples to `f` in exact file
/// order with bounded container look-ahead.
fn for_each_cram_core_threaded<R, E>(
    reader: &mut cram::io::Reader<R>,
    header: &sam::Header,
    workers: usize,
    extract: &E,
    f: &mut dyn FnMut(i32, i32, u16, u8) -> io::Result<bool>,
) -> io::Result<bool>
where
    R: Read,
    E: Fn(&cram::Record<'_>) -> io::Result<(i32, i32, u16, u8)> + Sync,
{
    use std::collections::BTreeMap;
    use std::panic::{self, AssertUnwindSafe};
    use std::sync::atomic::{AtomicBool, Ordering};
    use std::sync::{Mutex, mpsc};

    #[derive(Default)]
    struct CoreBatch {
        recs: Vec<(i32, i32, u16, u8)>,
        err: Option<io::Error>,
        log: Vec<u8>,
    }

    let (job_tx, job_rx) = mpsc::channel::<(usize, cram::io::reader::Container)>();
    let (done_tx, done_rx) = mpsc::channel::<(usize, cram::io::reader::Container, CoreBatch)>();
    let job_rx = Mutex::new(job_rx);
    let stop = AtomicBool::new(false);
    let ahead = 2 * workers.max(1);

    std::thread::scope(|s| {
        for _ in 0..workers.max(1) {
            let done_tx = done_tx.clone();
            let job_rx = &job_rx;
            let stop = &stop;
            s.spawn(move || {
                cram::samx_log::capture();
                loop {
                    let job = job_rx.lock().expect("unpoisoned").recv();
                    let Ok((i, container)) = job else { break };
                    if stop.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut batch = CoreBatch::default();
                    let result = panic::catch_unwind(AssertUnwindSafe(|| {
                        let mut visit = |rec: &cram::Record<'_>| {
                            if stop.load(Ordering::Relaxed) {
                                return Ok(false);
                            }
                            batch.recs.push(extract(rec)?);
                            Ok(true)
                        };
                        cram::io::reader::visit_container_core(header, &container, &mut visit)
                    }));
                    batch.log = cram::samx_log::take();
                    match result {
                        Ok(r) => batch.err = r.err(),
                        Err(p) => {
                            let failed = CoreBatch {
                                err: Some(io::Error::other("CRAM decode thread panicked")),
                                ..CoreBatch::default()
                            };
                            let _ = done_tx.send((i, container, failed));
                            panic::resume_unwind(p);
                        }
                    }
                    if done_tx.send((i, container, batch)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(done_tx);

        let mut spare: Vec<cram::io::reader::Container> = Vec::new();
        let mut ready = BTreeMap::new();
        let (mut sent, mut next) = (0usize, 0usize);
        let mut read_err = None;
        let mut eof = false;
        let res = loop {
            while !eof && read_err.is_none() && sent - next < ahead {
                let mut container = spare.pop().unwrap_or_default();
                match reader.read_container(&mut container) {
                    Ok(0) => eof = true,
                    Ok(_) => {
                        if job_tx.send((sent, container)).is_err() {
                            break;
                        }
                        sent += 1;
                    }
                    Err(e) => read_err = Some(e),
                }
            }
            if next == sent {
                break read_err.map_or(Ok(true), Err);
            }
            let batch = loop {
                if let Some(b) = ready.remove(&next) {
                    break b;
                }
                let Ok((i, container, b)) = done_rx.recv() else {
                    break CoreBatch {
                        err: Some(io::Error::other("CRAM decode thread failed")),
                        ..CoreBatch::default()
                    };
                };
                spare.push(container);
                ready.insert(i, b);
            };
            next += 1;
            if !batch.log.is_empty() {
                let _ = io::stderr().lock().write_all(&batch.log);
            }
            for (tid, mtid, bits, mapq) in batch.recs {
                match f(tid, mtid, bits, mapq) {
                    Ok(true) => {}
                    Ok(false) => {
                        stop.store(true, Ordering::Relaxed);
                        drop(job_tx);
                        return Ok(false);
                    }
                    Err(e) => {
                        stop.store(true, Ordering::Relaxed);
                        drop(job_tx);
                        return Err(e);
                    }
                }
            }
            if let Some(e) = batch.err {
                break Err(e);
            }
        };
        stop.store(true, Ordering::Relaxed);
        drop(job_tx);
        res
    })
}

/// The lines of a SAM header text (htslib counts each as it reads it).
fn count_lines(text: &[u8]) -> u64 {
    let n = memchr::memchr_iter(b'\n', text).count() as u64;
    n + u64::from(!text.is_empty() && !text.ends_with(b"\n"))
}

struct DeferredError(Option<io::Error>);

impl Read for DeferredError {
    fn read(&mut self, _: &mut [u8]) -> io::Result<usize> {
        self.0.take().map_or(Ok(0), Err)
    }
}

#[inline]
fn sam_fallback(
    line: &[u8],
    header: &sam::Header,
    lineno: u64,
    record: &mut RecordBuf,
    visit: &mut impl FnMut(SamRecord<'_>) -> io::Result<bool>,
) -> io::Result<bool> {
    let mut reader = sam::io::Reader::new(line);
    let n = reader
        .read_record_buf(header, record)
        .map_err(|err| sam::samx_log::read1_failed(err, lineno))?;
    if n == 0 {
        return Ok(false);
    }
    normalize_sam_sequence(record);
    visit(SamRecord::Buf(record))
}

/// A SAM record from [`AlignmentReader::for_each_sam`].
pub enum SamRecord<'a> {
    /// Raw BAM record (no `block_size`), byte for byte what noodles' BAM writer makes of the
    /// line's [`Self::Buf`] after `normalize_sam_record` (see [`crate::samfast`]); not yet in
    /// `bam_read1` form ([`crate::sort::record::from_bam_block`]).
    Raw(&'a mut Vec<u8>),
    /// The line as [`AlignmentReader::for_each_record`] reads it.
    Buf(&'a RecordBuf),
}

pub(crate) fn normalize_sam_sequence(record: &mut RecordBuf) {
    const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    fn code(b: u8) -> usize {
        match b.to_ascii_uppercase() {
            b'=' => 0,
            b'A' => 1,
            b'C' => 2,
            b'M' => 3,
            b'G' => 4,
            b'R' => 5,
            b'S' => 6,
            b'V' => 7,
            b'T' | b'U' => 8,
            b'W' => 9,
            b'Y' => 10,
            b'H' => 11,
            b'K' => 12,
            b'D' => 13,
            b'B' => 14,
            _ => 15,
        }
    }
    let seq = record.sequence_mut().as_mut();
    if seq.iter().all(|&b| NT16[code(b)] == b) {
        return;
    }
    for b in seq.iter_mut() {
        *b = NT16[code(*b)];
    }
}

/// Output sink type: `Send` so it can sit under a multithreaded BGZF writer.
pub type Output = Box<dyn Write + Send>;

pub fn open_output(path: &str) -> io::Result<Output> {
    if path == STDIO {
        Ok(Box::new(BufWriter::with_capacity(1 << 16, io::stdout())))
    } else {
        let file = create_file(path).map_err(|e| {
            let msg = format!("failed to open \"{path}\" for writing: {e}");
            // The errno stays with the error (`hts_log::errno_of`).
            match crate::hts_log::errno_of(&e) {
                Some(code) => io::Error::new(e.kind(), crate::hts_log::Errno::with_text(code, msg)),
                None => io::Error::new(e.kind(), msg),
            }
        })?;
        Ok(Box::new(BufWriter::with_capacity(1 << 16, file)))
    }
}

/// Output alignment format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum OutFormat {
    Sam,
    Bam,
    /// FASTQ or FASTA text (`fastq_format1`); compress by wrapping the output.
    Fastx(crate::fastq::Kind),
}

/// Options for [`AlignmentWriter::new`].
#[derive(Clone, Copy, Debug)]
pub struct WriterOptions {
    pub format: OutFormat,
    /// BGZF compression level 0-9. `None` = htslib's default.
    pub level: Option<u8>,
    /// Extra compression threads (`-@`). 0 = single-threaded.
    pub threads: usize,
    /// BGZF-compress SAM, FASTQ or FASTA text (`sam.gz`, `fastq.gz`); BAM is always BGZF.
    pub bgzf: bool,
}

impl Default for WriterOptions {
    fn default() -> Self {
        Self {
            format: OutFormat::Sam,
            level: None,
            threads: 0,
            bgzf: false,
        }
    }
}

/// Where SAM, FASTQ or FASTA lines go: plain, or BGZF where each line starts a new block when it
/// would not fit in the current one (`sam_write1`: `bgzf_flush_try` then `bgzf_write`).
enum TextOut {
    Plain(Output),
    Bgzf(Box<BgzfWriter>),
}

impl TextOut {
    fn put_line(&mut self, line: &[u8]) -> io::Result<()> {
        match self {
            Self::Plain(w) => w.write_all(line),
            Self::Bgzf(w) => {
                w.flush_try(line.len())?;
                w.write(line)
            }
        }
    }

    fn finish(self) -> io::Result<()> {
        match self {
            Self::Plain(mut w) => w.flush(),
            Self::Bgzf(w) => w.finish().map(|_| ()),
        }
    }
}

enum Sink {
    Sam(TextOut),
    Bam(Box<BgzfWriter>),
    Fastx(Box<Fastx>),
    Cram {
        w: Box<crate::cram_write::CramWriter>,
        crai: Option<PathBuf>,
    },
}

struct Fastx {
    out: TextOut,
    kind: crate::fastq::Kind,
    opts: crate::fastq::Opts,
}

/// Writes SAM, BAM, FASTQ/FASTA or CRAM. The header is written from its raw text, so tag order
/// and unknown lines survive exactly as samtools keeps them. BGZF output goes through
/// [`BgzfWriter`], so its bytes are samtools'.
pub struct AlignmentWriter {
    sink: Sink,
    /// Encodes `RecordBuf`s to raw BAM records (4-byte length first).
    enc: bam::io::Writer<Vec<u8>>,
    line: Vec<u8>,
    /// `--write-index` of BAM or SAM.gz output.
    index: Option<crate::sort::OtfIndex>,
}

impl AlignmentWriter {
    pub fn new(out: Output, opts: WriterOptions) -> io::Result<Self> {
        let level = opts.level.map_or(-1, |n| i32::from(n.min(9)));
        let bgzf = |out| Box::new(BgzfWriter::with_extra_threads(out, level, opts.threads));
        let text = |out| {
            if opts.bgzf {
                TextOut::Bgzf(bgzf(out))
            } else {
                TextOut::Plain(out)
            }
        };
        let sink = match opts.format {
            OutFormat::Sam => Sink::Sam(text(out)),
            OutFormat::Fastx(kind) => Sink::Fastx(Box::new(Fastx {
                out: text(out),
                kind,
                opts: crate::fastq::Opts::default(),
            })),
            OutFormat::Bam => Sink::Bam(bgzf(out)),
        };
        Ok(Self::with_sink(sink))
    }

    fn with_sink(sink: Sink) -> Self {
        Self {
            sink,
            enc: bam::io::Writer::from(Vec::new()),
            line: Vec::new(),
            index: None,
        }
    }

    /// `sam_idx_init` after the header (`auto_index`): `min_shift` 0 means BAI, otherwise CSI.
    /// `pool`: samtools' thread pool is on (`-@` > 0), which changes SAM.gz index offsets. Fails
    /// for output htslib cannot index this way (plain SAM, FASTQ/FASTA; CRAM's `.crai` is set up
    /// by [`Self::cram`]).
    #[allow(clippy::result_unit_err)]
    pub fn start_index(&mut self, header: &Header, min_shift: i32, pool: bool) -> Result<(), ()> {
        let (w, bam) = match &mut self.sink {
            Sink::Bam(w) => (w, true),
            Sink::Sam(TextOut::Bgzf(w)) => (w, false),
            _ => return Err(()),
        };
        // htslib amends the last entry of a block for BAM (`hts_idx_amend_last`) and for any
        // format with a thread pool (`bgzf_idx_flush`).
        self.index = Some(crate::sort::OtfIndex::start(
            w,
            header,
            min_shift,
            bam,
            bam || pool,
            pool,
        ));
        Ok(())
    }

    /// The index push for a record just written (raw form).
    fn push_index(&mut self, header: &Header, rec: &[u8]) -> io::Result<()> {
        let w = match &mut self.sink {
            Sink::Bam(w) | Sink::Sam(TextOut::Bgzf(w)) => w,
            _ => return Ok(()),
        };
        match self.index.as_mut() {
            Some(ix) => ix.push(w, header, rec),
            None => Ok(()),
        }
    }

    /// `hts_opt_apply` of `--output-fmt-option` settings: the `fastq_*` ones configure FASTQ or
    /// FASTA output; other formats ignore them.
    pub fn set_fastq_options<'a>(
        &mut self,
        list: impl IntoIterator<Item = (&'a str, &'a str)>,
    ) -> Result<(), String> {
        match &mut self.sink {
            Sink::Fastx(f) => f.opts.apply_all(list),
            _ => Ok(()),
        }
    }

    /// CRAM output (see [`crate::cram_write`]). `file_name` is the name the output was opened
    /// as; `crai`, when given, is where the `.crai` index goes at [`Self::finish`].
    pub fn cram(
        out: Output,
        file_name: &str,
        opts: crate::cram_write::CramOptions,
        threads: usize,
        crai: Option<PathBuf>,
    ) -> Self {
        let mut w = crate::cram_write::CramWriter::new(out, file_name, opts, threads);
        if crai.is_some() {
            w.enable_index();
        }
        Self::with_sink(Sink::Cram {
            w: Box::new(w),
            crai,
        })
    }

    /// Write the header (`sam_hdr_write`). For SAM this is the raw text; for BAM the binary
    /// header, after which `bam_hdr_write` flushes the block; FASTQ and FASTA have none.
    pub fn write_header(&mut self, header: &Header) -> io::Result<()> {
        match &mut self.sink {
            Sink::Fastx(_) => Ok(()),
            Sink::Sam(TextOut::Plain(w)) => w.write_all(&header.sam_text()),
            Sink::Sam(TextOut::Bgzf(w)) => {
                w.write(&header.sam_text())?;
                w.flush()
            }
            Sink::Bam(w) => {
                w.write(&header.to_bam_bytes())?;
                w.flush()
            }
            Sink::Cram { w, .. } => w.write_header(header),
        }
    }

    pub fn write_record(&mut self, header: &Header, record: &RecordBuf) -> io::Result<()> {
        use noodles::sam::alignment::io::Write as _;
        if let Sink::Sam(out) = &mut self.sink
            && self.index.is_none()
        {
            self.line.clear();
            crate::format::format_record(header, record, &mut self.line)?;
            return out.put_line(&self.line);
        }
        let mut enc = std::mem::replace(&mut self.enc, bam::io::Writer::from(Vec::new()));
        enc.get_mut().clear();
        let r = enc
            .write_alignment_record(header.parsed(), record)
            .and_then(|()| match &mut self.sink {
                Sink::Bam(w) => {
                    let framed = enc.get_ref();
                    w.flush_try(framed.len())?;
                    w.write(framed)
                }
                Sink::Fastx(f) => {
                    self.line.clear();
                    crate::fastq::format_record(
                        &f.opts,
                        f.kind,
                        &enc.get_ref()[4..],
                        &mut self.line,
                    )
                    .map_err(|()| io::Error::other("failed to format a FASTQ/FASTA record"))?;
                    f.out.put_line(&self.line)
                }
                Sink::Cram { w, .. } => w.write_record(&enc.get_ref()[4..]),
                Sink::Sam(out) => {
                    self.line.clear();
                    crate::format::format_record(header, record, &mut self.line)?;
                    out.put_line(&self.line)
                }
            })
            .and_then(|()| self.push_index(header, &enc.get_ref()[4..]));
        self.enc = enc;
        r
    }

    /// Direct output for complete, preformatted SAM lines without BGZF or index state.
    pub fn plain_sam_mut(&mut self) -> Option<&mut dyn Write> {
        match &mut self.sink {
            Sink::Sam(TextOut::Plain(writer)) if self.index.is_none() => Some(writer.as_mut()),
            _ => None,
        }
    }

    /// Write a raw record (see [`crate::raw`]): BAM copies the bytes (`bam_write1`), SAM formats
    /// them (`sam_format1`). `names` are the reference names by id.
    pub fn write_raw(&mut self, header: &Header, names: &[&[u8]], rec: &[u8]) -> io::Result<()> {
        self.write_raw_unindexed(names, rec)?;
        if self.index.is_some() {
            self.push_index(header, rec)?;
        }
        Ok(())
    }

    fn write_raw_unindexed(&mut self, names: &[&[u8]], rec: &[u8]) -> io::Result<()> {
        use crate::raw::RawRecord;
        match &mut self.sink {
            Sink::Sam(out) => {
                self.line.clear();
                crate::raw::sam::format_record(names, rec, &mut self.line)?;
                out.put_line(&self.line)
            }
            Sink::Bam(w) => {
                if rec.l_read_name() > 255 {
                    eprintln!(
                        "[E::bam_write1] QNAME \"{}\" is longer than 254 characters",
                        String::from_utf8_lossy(rec.qname())
                    );
                    return Err(io::Error::other("Value too large for defined data type"));
                }
                w.flush_try(4 + rec.len())?;
                w.write(&(rec.len() as u32).to_le_bytes())?;
                w.write(rec)
            }
            Sink::Fastx(f) => {
                self.line.clear();
                crate::fastq::format_record(&f.opts, f.kind, rec, &mut self.line)
                    .map_err(|()| io::Error::other("failed to format a FASTQ/FASTA record"))?;
                f.out.put_line(&self.line)
            }
            Sink::Cram { w, .. } => w.write_record(rec),
        }
    }

    /// Flush and, for BGZF output, write the EOF block.
    pub fn finish(self) -> io::Result<()> {
        self.finish_with_index().map(|_| ())
    }

    /// [`Self::finish`], returning the index [`Self::start_index`] built (`Err` holds the
    /// `hts_idx_push` error).
    /// A deferred index push failure (threaded writer, already logged) gives `Err("")`.
    pub fn finish_with_index(self) -> io::Result<Option<Result<crate::index::HtsIdx, String>>> {
        let failed = self.index.as_ref().is_some_and(|ix| ix.failed());
        let bgzf = |w: Box<BgzfWriter>| {
            w.finish().map(|f| {
                if failed {
                    Some(Err(String::new()))
                } else {
                    f.index
                }
            })
        };
        match self.sink {
            Sink::Sam(TextOut::Bgzf(w)) | Sink::Bam(w) => bgzf(w),
            Sink::Sam(out) => out.finish().map(|()| None),
            Sink::Fastx(f) => f.out.finish().map(|()| None),
            Sink::Cram { w, crai } => {
                let (r, entries) = w.finish_with_index();
                if let (Some(p), Some(e)) = (crai, entries) {
                    crate::cram_write::write_crai(&p, &e)?;
                }
                r.map(|()| None)
            }
        }
    }
}

/// Read a whole input into memory.
pub fn read_all(path: &str) -> io::Result<Vec<u8>> {
    let mut buf = Vec::new();
    open_input(path)?.read_to_end(&mut buf)?;
    Ok(buf)
}

#[cfg(test)]
mod cram_skip_tags_tests {
    use super::{AlignmentReader, ReaderOptions};

    /// Where a raw BAM record's tags start.
    fn aux_start(r: &[u8]) -> usize {
        let l_read_name = r[8] as usize;
        let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
        let l_seq = u32::from_le_bytes([r[16], r[17], r[18], r[19]]) as usize;
        32 + l_read_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq
    }

    /// Decoding CRAM without tags gives the fully decoded records without their tags (the read
    /// group from the RG series aside, which comes last in both), with and without threads.
    #[test]
    fn cram_skip_tags_matches_full_decoding_without_tags() {
        let root = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/data/small");
        let files = [
            "flagstat/mix.cram",
            "flagstat/mix_v30.cram",
            "flagstat/mix_multi.cram",
            "flagstat/mix_embed.cram",
            "flagstat/mix_noref.cram",
            "htslib/range.cram",
            "htslib/auxf#values_java.cram",
            "samtools/test_input_1_a.cram",
            "sort/mixed.cram",
            "view_review/cram_quirks.cram",
            "view_review/count_pair.cram",
        ];
        let collect = |path: &str, threads: usize, skip: bool| -> Option<Vec<Vec<u8>>> {
            let opts = ReaderOptions {
                threads,
                ..Default::default()
            };
            let mut r = AlignmentReader::open(path, &opts).ok()?;
            r.set_cram_skip_tags(skip);
            let header = r.read_header().ok()?;
            let mut out = Vec::new();
            r.for_each_raw_cram(header.parsed(), |rec| {
                out.push(rec.to_vec());
                Ok(true)
            })
            .ok()?;
            Some(out)
        };
        let (mut checked, mut tagged) = (0, 0);
        for f in files {
            let path = root.join(f);
            let path = path.to_str().unwrap();
            if !std::path::Path::new(path).exists() {
                continue;
            }
            // Inputs the full decoder rejects (e.g. a missing reference) are not compared.
            let Some(full) = collect(path, 0, false) else {
                continue;
            };
            for threads in [0, 2] {
                let skipped = collect(path, threads, true).unwrap_or_else(|| panic!("{f}"));
                assert_eq!(skipped.len(), full.len(), "{f} threads={threads}");
                for (i, (s, w)) in skipped.iter().zip(&full).enumerate() {
                    let at = aux_start(w);
                    assert_eq!(s[..at], w[..at], "{f} #{i} threads={threads}");
                    let aux = &s[at..];
                    // Only a series read group is left, the last tag of the full record too.
                    assert!(
                        aux.is_empty() || (aux.starts_with(b"RGZ") && w.ends_with(aux)),
                        "{f} #{i} threads={threads}: {aux:?}"
                    );
                    tagged += usize::from(w.len() > at && aux.is_empty());
                }
                checked += full.len();
            }
        }
        assert!(checked > 500, "only {checked} records compared");
        assert!(tagged > 100, "only {tagged} records had tags dropped");
    }
}
