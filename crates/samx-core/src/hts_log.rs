//! htslib's diagnostics for opening files, loading indexes and reading BGZF, shared by the
//! commands. Every function here prints exactly the `[E::func]` / `[W::func]` line htslib 1.25
//! prints (stderr, one line each) so the commands only have to call them in htslib's order.

use std::fmt;
use std::fs::File;
use std::io::{self, Read, Seek, SeekFrom};
use std::path::Path;

/// C `strerror` text of an I/O error (Rust's ` (os error N)` suffix dropped). On Windows an OS
/// error is a Win32 code: it shows as glibc's text for the errno Linux would have set, since the
/// expected outputs come from Linux samtools.
pub fn errno_text(e: &io::Error) -> String {
    #[cfg(windows)]
    if let Some(errno) = e.raw_os_error().and_then(win32_errno) {
        return strerror(errno);
    }
    strip_os_error(&e.to_string())
}

/// `s` (an I/O error's text, perhaps after a prefix such as `path: `) without Rust's
/// ` (os error N)` suffix; on Windows the message of a known Win32 code becomes glibc's text for
/// its errno, as in [`errno_text`].
pub fn strip_os_error(s: &str) -> String {
    match s.find(" (os error ") {
        Some(p) => {
            #[cfg(windows)]
            if let Some(code) = s[p + 11..]
                .strip_suffix(')')
                .and_then(|n| n.parse::<i32>().ok())
                && let Some(errno) = win32_errno(code)
            {
                // Rust's message for `code` ends the text; what comes before it is a prefix.
                let os = io::Error::from_raw_os_error(code).to_string();
                let os = os.find(" (os error ").map_or(&os[..], |q| &os[..q]);
                let prefix = s[..p].strip_suffix(os).unwrap_or("");
                return format!("{prefix}{}", strerror(errno));
            }
            s[..p].to_string()
        }
        None => s.to_string(),
    }
}

/// An I/O error with (Linux) errno `code`, as `io::Error::from_raw_os_error(code)` makes it on
/// Unix. On Windows a raw OS error is a Win32 code, so this is an [`Errno`] carrying the errno and
/// glibc's text instead ([`errno_of`] and [`is_os_error`] still see it).
pub fn os_error(code: i32) -> io::Error {
    #[cfg(unix)]
    {
        io::Error::from_raw_os_error(code)
    }
    #[cfg(not(unix))]
    {
        let kind = match code {
            ENOENT => io::ErrorKind::NotFound,
            13 => io::ErrorKind::PermissionDenied,
            EINVAL => io::ErrorKind::InvalidInput,
            32 => io::ErrorKind::BrokenPipe,
            _ => io::ErrorKind::Other,
        };
        io::Error::new(
            kind,
            Errno {
                code,
                text: strerror(code),
                os: true,
            },
        )
    }
}

/// Whether `e` is an OS error (it carries an errno that htslib's messages would show): a raw OS
/// error, or one made by [`os_error`] on Windows.
pub fn is_os_error(e: &io::Error) -> bool {
    e.raw_os_error().is_some()
        || e.get_ref()
            .and_then(|i| i.downcast_ref::<Errno>())
            .is_some_and(|x| x.os)
}

/// The errno Linux sets where Windows reports Win32 error `code` (the CRT's `_dosmaperr`
/// mapping, with Linux's choices where they differ); `None` for codes without one.
#[cfg(windows)]
pub fn win32_errno(code: i32) -> Option<i32> {
    Some(match code {
        // FILE_NOT_FOUND, PATH_NOT_FOUND, INVALID_DRIVE, NO_MORE_FILES, BAD_NETPATH,
        // BAD_NET_NAME, INVALID_NAME, BAD_PATHNAME, FILENAME_EXCED_RANGE
        2 | 3 | 15 | 18 | 53 | 67 | 123 | 161 | 206 => ENOENT,
        4 => 24,                     // TOO_MANY_OPEN_FILES: EMFILE
        5 | 16 | 19 | 32 | 33 => 13, // ACCESS_DENIED, CURRENT_DIRECTORY, WRITE_PROTECT, SHARING/LOCK_VIOLATION: EACCES
        6 => 9,                      // INVALID_HANDLE: EBADF
        8 | 14 => 12,                // NOT_ENOUGH_MEMORY, OUTOFMEMORY: ENOMEM
        17 => 18,                    // NOT_SAME_DEVICE: EXDEV
        80 | 183 => 17,              // FILE_EXISTS, ALREADY_EXISTS: EEXIST
        87 | 131 => EINVAL,          // INVALID_PARAMETER, NEGATIVE_SEEK
        109 | 232 => 32,             // BROKEN_PIPE, NO_DATA: EPIPE
        112 => 28,                   // DISK_FULL: ENOSPC
        145 => 39,                   // DIR_NOT_EMPTY: ENOTEMPTY
        267 => 20,                   // DIRECTORY (a file where a directory was named): ENOTDIR
        _ => return None,
    })
}

/// An OS error that keeps its `errno` but displays as `strerror` alone, so a command that prints
/// the error after `": "` gets what C's `strerror(errno)` gives.
#[derive(Debug)]
pub struct Errno {
    pub code: i32,
    text: String,
    /// Made by [`os_error`] (stands for a raw OS error on Windows).
    os: bool,
}

impl Errno {
    /// An error with errno `code` that displays as `text`.
    pub fn with_text(code: i32, text: String) -> Self {
        Self {
            code,
            text,
            os: false,
        }
    }
}

impl fmt::Display for Errno {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.text)
    }
}

impl std::error::Error for Errno {}

/// `e` as an [`Errno`]-carrying error when it is an OS error (else unchanged).
pub fn from_os(e: io::Error) -> io::Error {
    match raw_errno(&e) {
        Some(code) => io::Error::new(
            e.kind(),
            Errno {
                code,
                text: errno_text(&e),
                os: false,
            },
        ),
        None => e,
    }
}

/// The errno of a raw OS error (on Windows, of its Win32 code; codes [`win32_errno`] does not
/// know count as EINVAL, as in the CRT).
pub fn raw_errno(e: &io::Error) -> Option<i32> {
    let code = e.raw_os_error()?;
    #[cfg(windows)]
    let code = win32_errno(code).unwrap_or(EINVAL);
    Some(code)
}

/// The `errno` of an error made by [`from_os`] (or a plain OS error).
pub fn errno_of(e: &io::Error) -> Option<i32> {
    raw_errno(e).or_else(|| {
        let inner = e.get_ref()?;
        if inner.is::<ReferenceLoadFailed>() {
            return Some(EINVAL);
        }
        inner.downcast_ref::<Errno>().map(|x| x.code)
    })
}

/// `hts_open_format` of a CRAM whose `reference=` FASTA `cram_load_reference` could not load
/// (`refs_load_fai` logged why): the open fails with `EINVAL`. Shows as `strerror(EINVAL)`.
#[derive(Debug)]
pub struct ReferenceLoadFailed;

impl fmt::Display for ReferenceLoadFailed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&strerror(EINVAL))
    }
}

impl std::error::Error for ReferenceLoadFailed {}

/// The error for [`ReferenceLoadFailed`].
pub fn reference_load_failed() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, ReferenceLoadFailed)
}

/// `hts_open_format`'s failure line for an open of `path` that failed loading the CRAM
/// reference (after `refs_load_fai`'s lines); other errors log nothing here.
pub fn reference_open_failed(path: &str, e: &io::Error) {
    if e.get_ref().is_some_and(|i| i.is::<ReferenceLoadFailed>()) {
        open_failed(path, EINVAL, false);
    }
}

pub const ENOENT: i32 = 2;
pub const EISDIR: i32 = 21;
pub const EINVAL: i32 = 22;
pub const ENOEXEC: i32 = 8;

/// `strerror(code)` for a (Linux) errno.
pub fn strerror(code: i32) -> String {
    #[cfg(unix)]
    {
        strip_os_error(&io::Error::from_raw_os_error(code).to_string())
    }
    #[cfg(not(unix))]
    {
        glibc_strerror(code)
    }
}

/// glibc's `strerror` text, for platforms whose own differs.
#[cfg(not(unix))]
fn glibc_strerror(code: i32) -> String {
    const TEXT: [&str; 41] = [
        "Success",
        "Operation not permitted",
        "No such file or directory",
        "No such process",
        "Interrupted system call",
        "Input/output error",
        "No such device or address",
        "Argument list too long",
        "Exec format error",
        "Bad file descriptor",
        "No child processes",
        "Resource temporarily unavailable",
        "Cannot allocate memory",
        "Permission denied",
        "Bad address",
        "Block device required",
        "Device or resource busy",
        "File exists",
        "Invalid cross-device link",
        "No such device",
        "Not a directory",
        "Is a directory",
        "Invalid argument",
        "Too many open files in system",
        "Too many open files",
        "Inappropriate ioctl for device",
        "Text file busy",
        "File too large",
        "No space left on device",
        "Illegal seek",
        "Read-only file system",
        "Too many links",
        "Broken pipe",
        "Numerical argument out of domain",
        "Numerical result out of range",
        "Resource deadlock avoided",
        "File name too long",
        "No locks available",
        "Function not implemented",
        "Directory not empty",
        "Too many levels of symbolic links",
    ];
    match code {
        0..=40 => TEXT[code as usize].to_string(),
        74 => "Bad message".to_string(),
        75 => "Value too large for defined data type".to_string(),
        84 => "Invalid or incomplete multibyte or wide character".to_string(),
        95 => "Operation not supported".to_string(),
        _ => format!("Unknown error {code}"),
    }
}

/// `hts_log_error` / `hts_log_warning`: the message goes to stderr as `[E::func] msg`.
pub fn error(func: &str, msg: impl fmt::Display) {
    if enabled(1) {
        eprintln!("[E::{func}] {msg}");
    }
}

pub fn warning(func: &str, msg: impl fmt::Display) {
    if enabled(3) {
        eprintln!("[W::{func}] {msg}");
    }
}

/// Pre-formatted `[E::...]` lines (from an error message), printed when errors are enabled.
pub fn error_lines(lines: &str) {
    if enabled(1) {
        eprintln!("{lines}");
    }
}

/// `hts_open_format`'s failure line (`errno` 0 prints no reason). `hopen_ok`: `hopen` itself
/// succeeded and `hts_hopen` failed afterwards, which logs `[E::hts_hopen]` first (a directory,
/// an unsupported format).
pub fn open_failed(path: &str, errno: i32, hopen_ok: bool) {
    let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
    if hopen_ok {
        error("hts_hopen", format_args!("Failed to open file {path}"));
    }
    if errno != 0 {
        error(
            "hts_open_format",
            format_args!("Failed to open file \"{path}\" : {}", strerror(errno)),
        );
    } else {
        error(
            "hts_open_format",
            format_args!("Failed to open file \"{path}\""),
        );
    }
}

/// [`open_failed`] for an error `File::open` (or the first read of the file) returned: a
/// directory opens but cannot be read, so `hts_hopen` is the function that fails.
pub fn open_failed_io(path: &str, e: &io::Error) {
    let code = errno_of(e).unwrap_or(0);
    open_failed(path, code, code == EISDIR);
}

/// [`open_failed`] for an output `hopen` could not create (`e` from `File::create`): the
/// failure is `hopen`'s own, so only `hts_open_format` logs. The `##idx##` part is dropped.
pub fn create_failed(path: &str, e: &io::Error) {
    open_failed(path, errno_of(e).unwrap_or(0), false);
}

/// An open that htslib failed after logging why: the error shows as the `errno` it left
/// behind (C's `strerror`), empty for none.
#[derive(Debug)]
pub struct OpenFailed(pub i32);

impl fmt::Display for OpenFailed {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0 != 0 {
            f.write_str(&strerror(self.0))?;
        }
        Ok(())
    }
}

impl std::error::Error for OpenFailed {}

/// The [`OpenFailed`] in `e`, if any.
pub fn open_failed_of(e: &io::Error) -> Option<&OpenFailed> {
    e.get_ref().and_then(|i| i.downcast_ref::<OpenFailed>())
}

/// `hts_hopen` on a CRAM 4.0 file (`head`: its first bytes): htslib 1.25 checks the first
/// container header's CRC32 the 3.x way and fails the open (it cannot read the 4.0 files its own
/// disabled writer makes). Logs htslib's lines and gives the [`OpenFailed`] error, `errno` as
/// htslib leaves it (`ENOENT`; none once a thread pool exists); `None` for anything else.
pub fn cram_v4_open_failure(path: &str, head: &[u8]) -> Option<io::Error> {
    if !(head.starts_with(b"CRAM") && head.get(4) == Some(&4)) {
        return None;
    }
    let path = path.split_once("##idx##").map_or(path, |(p, _)| p);
    error("cram_read_container", "Container header CRC32 failure");
    let errno = if pool() { 0 } else { ENOENT };
    open_failed(path, errno, true);
    Some(io::Error::new(
        io::ErrorKind::InvalidData,
        OpenFailed(errno),
    ))
}

/// The EOF-marker state of an input the way `bgzf_check_EOF` sees it: `Some(true)` marker
/// present, `Some(false)` absent, `None` not seekable or unreadable. The position is restored.
pub fn check_eof<F: Read + Seek>(f: &mut F) -> Option<bool> {
    let start = f.stream_position().ok()?;
    let verdict = (|| {
        match f.seek(SeekFrom::End(-28)) {
            Ok(_) => {}
            // htslib: a file shorter than 28 bytes (EINVAL) simply has no EOF block.
            Err(e) if e.kind() == io::ErrorKind::InvalidInput || raw_errno(&e) == Some(EINVAL) => {
                return Some(false);
            }
            Err(_) => return None,
        }
        let mut buf = [0u8; 28];
        let mut n = 0;
        while n < 28 {
            match f.read(&mut buf[n..]) {
                Ok(0) => break,
                Ok(k) => n += k,
                Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
                Err(_) => return None,
            }
        }
        (n == 28).then(|| &buf == crate::index::bgzf::EOF_BLOCK)
    })();
    f.seek(SeekFrom::Start(start)).ok()?;
    verdict
}

/// [`check_eof`] on a `File`, skipping non-disk handles on Windows (pipes, consoles).
pub fn check_eof_file(f: &mut File) -> Option<bool> {
    #[cfg(windows)]
    if !crate::io::is_disk_file(f) {
        return None;
    }
    check_eof(f)
}

/// [`check_eof`] on a file name (`-` is standard input).
pub fn check_eof_path(path: &str) -> Option<bool> {
    if path == "-" {
        return check_eof_stdin();
    }
    check_eof_file(&mut crate::io::open_file(Path::new(path)).ok()?)
}

#[cfg(unix)]
fn check_eof_stdin() -> Option<bool> {
    use std::mem::ManuallyDrop;
    use std::os::fd::FromRawFd;
    // Standard input's descriptor, borrowed: it is restored to where it was and never closed.
    let mut f = ManuallyDrop::new(unsafe { File::from_raw_fd(0) });
    check_eof(&mut *f)
}

#[cfg(windows)]
fn check_eof_stdin() -> Option<bool> {
    use std::os::windows::io::AsHandle;
    // A duplicate of standard input's handle shares its file position (restored by
    // `check_eof`). Only a disk file is sought; a pipe or console counts as not seekable.
    let mut f = File::from(io::stdin().as_handle().try_clone_to_owned().ok()?);
    if !crate::io::is_disk_file(&f) {
        return None;
    }
    check_eof(&mut f)
}

#[cfg(not(any(unix, windows)))]
fn check_eof_stdin() -> Option<bool> {
    None
}

/// Shared state handed from a remote stream (`RemoteReader`) to a BGZF/CRAM reader so it knows
/// at physical end-of-stream whether the transport verified the total byte length.
#[derive(Clone, Debug)]
pub struct RemoteEof {
    length_verified: std::sync::Arc<std::sync::atomic::AtomicBool>,
    exempt: bool,
}

impl RemoteEof {
    pub fn new(exempt: bool) -> Self {
        Self {
            length_verified: std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false)),
            exempt,
        }
    }

    pub fn mark_length_verified(&self) {
        self.length_verified
            .store(true, std::sync::atomic::Ordering::Release);
    }

    pub fn is_length_verified(&self) -> bool {
        self.length_verified
            .load(std::sync::atomic::Ordering::Acquire)
    }

    pub fn is_exempt(&self) -> bool {
        self.exempt
    }
}

/// The EOF check context handed from an open call to the BGZF/CRAM reader built from it.
#[derive(Clone, Debug)]
pub enum OpenedEof {
    /// Local file `bgzf_check_EOF` verdict (`false`: no EOF block).
    Local(bool),
    /// Remote stream end-of-stream EOF verifier.
    Remote(RemoteEof),
}

thread_local! {
    /// The EOF context of the input opened last on this thread, handed to the BGZF/CRAM reader
    /// built from it.
    static OPENED_EOF: std::cell::RefCell<Option<OpenedEof>> = const { std::cell::RefCell::new(None) };
}

/// Whether `SAMX_ALLOW_MISSING_EOF` permits an unknown-length remote stream to end without a
/// trailing BGZF/CRAM EOF marker (downgrading the error to htslib's warning).
pub fn allow_missing_eof() -> bool {
    std::env::var("SAMX_ALLOW_MISSING_EOF")
        .ok()
        .is_some_and(|v| {
            matches!(
                v.trim().to_ascii_lowercase().as_str(),
                "1" | "true" | "yes" | "on"
            )
        })
}

/// Handle a remote stream that reached physical EOF without a trailing BGZF/CRAM EOF marker.
///
/// - Exempt streams (e.g. `htsget://` `class=header`): neither warn nor fail.
/// - Transport-verified length (`Content-Length` / `Content-Range` total): warn + exit 0,
///   matching local files and htslib (short bodies already failed in the transport layer).
/// - Unknown length (chunked HTTP or `htsget://` body concatenation): error unless
///   `SAMX_ALLOW_MISSING_EOF=1` is set (which downgrades to the warning).
pub fn check_remote_missing_eof(re: &RemoteEof, is_cram: bool) -> io::Result<()> {
    if re.is_exempt() {
        return Ok(());
    }
    if re.is_length_verified() || allow_missing_eof() {
        if is_cram {
            eprintln!("[W::hts_close] EOF marker is absent. The input is probably truncated");
        } else {
            bam_hdr_read_eof_warning();
        }
        return Ok(());
    }
    if is_cram {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "[E::cram_read] Remote CRAM stream has unknown length and no trailing EOF container (possibly truncated); set SAMX_ALLOW_MISSING_EOF=1 to allow",
        ))
    } else {
        Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "[E::bgzf_read] Remote BGZF stream has unknown length and no trailing EOF block (possibly truncated); set SAMX_ALLOW_MISSING_EOF=1 to allow",
        ))
    }
}

/// Record the local EOF verdict of the input just opened.
pub fn set_opened_eof(v: Option<bool>) {
    OPENED_EOF.with(|c| *c.borrow_mut() = v.map(OpenedEof::Local));
}

/// Record the remote EOF verifier of the input just opened.
pub fn set_opened_eof_remote(r: RemoteEof) {
    OPENED_EOF.with(|c| *c.borrow_mut() = Some(OpenedEof::Remote(r)));
}

/// Save/restore helper for the full thread-local EOF state.
pub fn set_opened_eof_state(state: Option<OpenedEof>) {
    OPENED_EOF.with(|c| *c.borrow_mut() = state);
}

/// Take the full thread-local EOF state recorded by the last open (once).
pub fn take_opened_eof_state() -> Option<OpenedEof> {
    OPENED_EOF.with(|c| c.borrow_mut().take())
}

/// The local EOF verdict recorded by the last open (once: a second call gets `None`).
pub fn take_opened_eof() -> Option<bool> {
    match take_opened_eof_state() {
        Some(OpenedEof::Local(b)) => Some(b),
        _ => None,
    }
}

/// `bam_hdr_read`'s warning when the BAM has no EOF block.
pub fn bam_hdr_read_eof_warning() {
    warning(
        "bam_hdr_read",
        "EOF marker is absent. The input is probably truncated",
    );
}

/// `hts_verbose` (`--verbosity`; 3, errors and warnings, is htslib's default). There is one
/// level for every htslib line: it lives in the SAM reader's log, which the CRAM reader's log and
/// this module read too.
pub fn set_verbosity(v: i32) {
    noodles::sam::samx_log::set_verbosity(v);
}

/// `hts_log`'s test: a negative level converts to a huge unsigned one, so it shows everything.
pub fn enabled(severity: u32) -> bool {
    noodles::sam::samx_log::level_enabled(severity)
}

/// Whether the reader already logged htslib's lines for `e` (a SAM line that failed to parse,
/// a CRAM reference that could not be loaded): the command then prints only its own message.
pub fn already_logged(e: &io::Error) -> bool {
    noodles::sam::samx_log::is_reported(e) || noodles::cram::samx_log::is_logged(e)
}

/// `hts_log_info`
pub fn info(func: &str, msg: impl fmt::Display) {
    if enabled(4) {
        eprintln!("[I::{func}] {msg}");
    }
}

/// `hts_idx_check_local`'s note, then its search: `X.csi`, `X-without-extension.csi`, and for a
/// BAM/SAM the same two with `.bai` (`second`). `None` when none exists.
pub fn idx_check_local(path: &str, second: &str) -> Option<std::path::PathBuf> {
    info(
        "hts_idx_check_local",
        format_args!("Using alignment file '{path}'"),
    );
    crate::region::find_index(path, second)
}

/// `hts_idx_load3`'s warning for an index older than its data file (whole seconds, as `st_mtime`).
pub fn warn_if_index_older(path: &str, idx: &Path) {
    fn mtime(p: &Path) -> Option<i64> {
        let t = std::fs::metadata(p).ok()?.modified().ok()?;
        Some(match t.duration_since(std::time::UNIX_EPOCH) {
            Ok(d) => d.as_secs() as i64,
            Err(e) => -(e.duration().as_secs_f64().ceil() as i64),
        })
    }
    if let (Some(data), Some(i)) = (mtime(Path::new(path)), mtime(idx))
        && i < data
    {
        warning(
            "hts_idx_load3",
            format_args!(
                "The index file is older than the data file: {}",
                idx.display()
            ),
        );
    }
}

/// `hts_idx_load3`'s failure line after `idx_read` returned NULL for `idx`. `idx_read` opens the
/// file with `bgzf_open` (its error is `errno`), reads the magic number (a BGZF failure logs its
/// own lines first), and sets `EINVAL` for an unknown magic number; any later short read leaves
/// `errno` as the search for the index left it, `ENOENT`.
pub fn idx_load_failed(idx: &Path) {
    let saved = take_opened_eof_state();
    let errno = idx_errno(idx);
    set_opened_eof_state(saved);
    error(
        "hts_idx_load3",
        format_args!(
            "Could not load local index file '{}'{}{}",
            idx.display(),
            if errno != 0 { " : " } else { "" },
            if errno != 0 {
                strerror(errno)
            } else {
                String::new()
            }
        ),
    );
}

fn idx_errno(idx: &Path) -> i32 {
    let mut f = match crate::io::open_file(idx) {
        Ok(f) => f,
        Err(e) => return errno_of(&e).unwrap_or(ENOENT),
    };
    let mut head = [0u8; 2];
    let n = match crate::index::bgzf::read_full(&mut f, &mut head) {
        Ok(n) => n,
        Err(e) => return errno_of(&e).unwrap_or(ENOENT),
    };
    let mut magic = [0u8; 4];
    let got = if n == 2 && head == [0x1f, 0x8b] {
        let Ok(f) = crate::io::open_file(idx) else {
            return ENOENT;
        };
        let mut r = crate::index::bgzf::Reader::new(std::io::BufReader::new(f));
        match r.read(&mut magic) {
            Ok(n) => n,
            Err(e) => {
                eprintln!("{e}");
                return ENOENT;
            }
        }
    } else {
        let Ok(mut f) = crate::io::open_file(idx) else {
            return ENOENT;
        };
        match crate::index::bgzf::read_full(&mut f, &mut magic) {
            Ok(n) => n,
            Err(e) => return errno_of(&e).unwrap_or(ENOENT),
        }
    };
    if got == 4 && !matches!(&magic, b"CSI\x01" | b"BAI\x01" | b"TBI\x01") {
        EINVAL
    } else {
        ENOENT
    }
}

/// `idx_find_and_load` / `hts_idx_load3` for the index of `path` (`explicit`: a `-X` file or the
/// part after `##idx##`): the index file to read, after the lines htslib logs finding it. `None`
/// when there is none (`Could not retrieve index file`).
pub fn find_index_logged(
    path: &str,
    explicit: Option<&str>,
    second: &str,
) -> Option<std::path::PathBuf> {
    let (path, explicit) = match path.split_once("##idx##") {
        Some((p, i)) => (p, Some(i)),
        None => (path, explicit),
    };
    match explicit {
        Some(i) => {
            let i = std::path::PathBuf::from(i);
            warn_if_index_older(path, &i);
            Some(i)
        }
        None => match idx_check_local(path, second) {
            Some(i) => {
                warn_if_index_older(path, &i);
                Some(i)
            }
            None => {
                error(
                    "idx_find_and_load",
                    format_args!("Could not retrieve index file for '{path}'"),
                );
                None
            }
        },
    }
}

static POOL: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

/// The command gave htslib a thread pool (`-@ N`, N > 0): BGZF failures then read differently.
pub fn set_pool(on: bool) {
    POOL.store(on, std::sync::atomic::Ordering::Relaxed);
}

/// Whether [`set_pool`] was set.
pub fn pool() -> bool {
    POOL.load(std::sync::atomic::Ordering::Relaxed)
}

/// The BGZF lines htslib logs while `idx_read` opens `idx` (a damaged gzip index), without the
/// `hts_idx_load3` line some callers do not reach.
pub fn idx_read_lines(idx: &Path) {
    let saved = take_opened_eof_state();
    let _ = idx_errno(idx);
    set_opened_eof_state(saved);
}

/// What htslib logs when the index of `path` cannot be loaded (`idx_find_and_load`): why none
/// was found, or why the one found does not read. Returns whether an index file was found.
pub fn idx_failure(path: &str, explicit: Option<&str>) -> bool {
    let second = if path.ends_with(".cram") {
        ".crai"
    } else {
        ".bai"
    };
    match find_index_logged(path, explicit, second) {
        Some(idx) => {
            idx_load_failed(&idx);
            true
        }
        None => false,
    }
}
