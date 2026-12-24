//! Reference sequences for CRAM decoding, found the way htslib does (`cram/cram_io.c`).
//!
//! A sequence comes from `-T/--reference` when that FASTA has it. Otherwise
//! (`cram_populate_ref`) the `@SQ` line's `M5` checksum is looked up in `REF_CACHE` and then in
//! the entries of `REF_PATH` (or `RAWDATA`, then `./`), and failing that its `UR` field is
//! opened as a local FASTA. Remote `http(s)://` / `URL=http(s)://` `REF_PATH` entries are
//! downloaded (when the `remote` feature is enabled), MD5-verified, and atomically cached into
//! `REF_CACHE` when configured; remote `UR`s and `ftp://` entries are skipped (htslib 1.25 has no
//! default remote `REF_PATH` either). Where htslib writes a missing
//! `.fai` next to a `UR` FASTA, samx indexes it in memory.

use std::collections::HashMap;
use std::ffi::OsString;
use std::fs::File;
use std::io;
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

use noodles::bgzf;
use noodles::fasta;
use noodles::sam;

use crate::header::Header;
use crate::io::ByteStream;
use noodles::cram::samx_log::log;

type Fasta = fasta::io::IndexedReader<fasta::io::BufReader<ByteStream>>;

#[derive(Clone, Debug, Default)]
struct Sq {
    m5: Option<String>,
    ur: Option<String>,
}

/// The `@SQ` `M5`/`UR` fields of a CRAM file's header, filled in once the header has been read
/// (the repository is created before that), and the `(name, length)` entries of `-T`'s index.
#[derive(Clone, Default)]
pub(crate) struct HeaderRefs(
    Arc<OnceLock<HashMap<Vec<u8>, Sq>>>,
    Arc<HashMap<Vec<u8>, usize>>,
    /// The reference is another input's ([`crate::io::ReaderOptions::shared_reference`]).
    bool,
);

impl HeaderRefs {
    /// Mark the reference as another input's: [`Self::sanitise`] then leaves the header alone.
    pub(crate) fn shared(mut self, shared: bool) -> Self {
        self.2 = shared;
        self
    }

    /// htslib `sanitise_SQ_lines` (run when `-T` is loaded, before the caller gets the
    /// header): an `@SQ` whose length in `-T`'s index differs from its `LN` takes the index's
    /// length, with htslib's warning. Only the reference list changes (htslib's `target_len`,
    /// which `-a`, region ends and BAM output use); the text keeps its `LN`.
    pub(crate) fn sanitise(&self, header: Header) -> io::Result<Header> {
        if self.2 {
            return Ok(header);
        }
        let mut refs = header.parsed().reference_sequences().clone();
        let mut changed = false;
        for (name, rs) in refs.iter_mut() {
            let Some(&len) = self.1.get(name.as_slice()) else {
                continue;
            };
            let Some(len) = std::num::NonZero::new(len) else {
                continue;
            };
            if len != rs.length() {
                crate::hts_log::warning(
                    "sanitise_SQ_lines",
                    format_args!(
                        "Header @SQ length mismatch for ref {}, {} vs {}",
                        String::from_utf8_lossy(name),
                        rs.length(),
                        // htslib prints the index length as an `int`.
                        len.get() as i32
                    ),
                );
                *rs.length_mut() = len;
                changed = true;
            }
        }
        if !changed {
            return Ok(header);
        }
        Header::from_text_and_refs(header.text().to_vec(), refs)
    }

    pub(crate) fn set(&self, header: &sam::Header) {
        use sam::header::record::value::map::reference_sequence::tag;
        let map = header
            .reference_sequences()
            .iter()
            .map(|(name, rs)| {
                let fields = rs.other_fields();
                let get = |t| {
                    fields
                        .get(&t)
                        .map(|v| String::from_utf8_lossy(v.as_ref()).into_owned())
                };
                let sq = Sq {
                    m5: get(tag::MD5_CHECKSUM),
                    ur: get(tag::URI),
                };
                (name.to_vec(), sq)
            })
            .collect();
        let _ = self.0.set(map);
    }
}

/// Resolve `path` into `(fasta, fai)` paths, handling `ref##idx##fai` and `ref.fai` spellings.
fn resolve_fasta_paths(path: &Path) -> (PathBuf, PathBuf) {
    let s = path.to_string_lossy();
    if let Some((f, i)) = s.split_once("##idx##") {
        (f.into(), i.into())
    } else if let Some(f) = s.strip_suffix(".fai") {
        (f.into(), path.into())
    } else {
        let mut fai = path.as_os_str().to_owned();
        fai.push(".fai");
        (path.into(), fai.into())
    }
}

/// Open `path` as an indexed FASTA (`path.fai`, or an in-memory index when there is none for a
/// local file). htslib's `ref##idx##fai` and `ref.fai` spellings and `http(s)://` URLs work too.
pub(crate) fn open_fasta(path: &Path) -> io::Result<Fasta> {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    let (fasta, fai, is_remote) = if let Some(s) = path.to_str()
        && let Some((f, i)) = s.split_once("##idx##")
        && crate::remote::is_url(f)
    {
        (PathBuf::from(f), PathBuf::from(i), true)
    } else if let Some(s) = path.to_str()
        && crate::remote::is_url(s)
    {
        let (base, query) = match s.split_once('?') {
            Some((b, q)) => (b, Some(q)),
            None => (s, None),
        };
        if let Some(stem) = base.strip_suffix(".fai") {
            let f = match query {
                Some(q) => format!("{stem}?{q}"),
                None => stem.to_string(),
            };
            (PathBuf::from(f), PathBuf::from(s), true)
        } else {
            (
                PathBuf::from(s),
                PathBuf::from(crate::remote::append_ext(s, ".fai")),
                true,
            )
        }
    } else {
        let (f, i) = resolve_fasta_paths(path);
        (f, i, false)
    };
    let index = if is_remote || fai.is_file() {
        let raw = crate::io::read_bytes(&fai, MAX_INDEX_BYTES)?;
        fasta::fai::io::Reader::new(io::Cursor::new(&raw)).read_index()?
    } else {
        fasta::fs::index(&fasta)?
    };
    let stream = crate::io::open_stream(&fasta)?;
    let is_gz = if is_remote {
        let s = fasta.to_str().unwrap_or("");
        let base = s.split_once('?').map_or(s, |(b, _)| b);
        base.ends_with(".gz") || base.ends_with(".bgz")
    } else {
        let s = fasta.to_string_lossy();
        s.ends_with(".gz") || s.ends_with(".bgz")
    };
    let reader = if is_gz {
        let gzi = if is_remote {
            PathBuf::from(crate::remote::append_ext(
                fasta.to_str().unwrap_or(""),
                ".gzi",
            ))
        } else {
            let mut g = fasta.as_os_str().to_owned();
            g.push(".gzi");
            PathBuf::from(g)
        };
        let gzi_raw = crate::io::read_bytes(&gzi, MAX_INDEX_BYTES)?;
        let gzi = bgzf::gzi::io::Reader::new(io::Cursor::new(&gzi_raw)).read_index()?;
        fasta::io::BufReader::Bgzf(bgzf::io::IndexedReader::new(stream, gzi))
    } else {
        fasta::io::BufReader::Uncompressed(io::BufReader::new(stream))
    };
    Ok(fasta::io::IndexedReader::new(reader, index))
}

/// C's `strerror` text for an OS error (Rust appends " (os error N)").
fn strerror(e: &io::Error) -> String {
    crate::hts_log::errno_text(e)
}

/// htslib's messages when `refs_load_fai(file, is_err)` cannot open the FASTA or its index
/// (`bgzf_open_ref` building a missing `.fai`, else `perror`), recording the `errno` it leaves
/// for the caller ([`noodles::cram::samx_log::set_errno`]). Other failures log nothing.
fn log_load_failure(file: &str, is_err: bool) {
    use noodles::cram::samx_log::set_errno;
    let (r_fn, fai_fn) = if let Some((f, i)) = file.split_once("##idx##") {
        (f, i.to_string())
    } else if let Some(f) = file.strip_suffix(".fai").filter(|_| file.len() > 4) {
        (f, file.to_string())
    } else {
        (file, format!("{file}.fai"))
    };
    // `bgzf_open` reads the start of the file to tell its compression (a directory opens, then
    // fails there).
    let probe = |p: &str| -> io::Result<()> {
        use std::io::Read;
        let mut b = [0u8; 1];
        crate::io::open_stream(p)?.read(&mut b).map(|_| ())
    };
    let errno = |e: &io::Error| crate::hts_log::errno_of(e).unwrap_or(0);
    let open_fn = r_fn.strip_prefix("file://").unwrap_or(r_fn);
    let default_fai = if crate::remote::is_url(open_fn) {
        crate::remote::append_ext(open_fn, ".fai")
    } else {
        format!("{open_fn}.fai")
    };
    let opened = if crate::io::open_stream(&default_fai).is_err() {
        // `fai_build` of the FASTA (whose index samx keeps in memory).
        probe(open_fn).inspect_err(|e| {
            log(format!(
                "[E::fai_build3_core] Failed to open the file {open_fn} : {}",
                strerror(e)
            )
            .as_bytes());
        })
    } else {
        probe(open_fn).inspect_err(|e| {
            log(format!("{open_fn}: {}", strerror(e)).as_bytes());
        })
    };
    if let Err(e) = opened {
        log(format!("[E::refs_load_fai] Failed to open reference file '{r_fn}'").as_bytes());
        set_errno(errno(&e));
        return;
    }
    if let Err(e) = crate::io::open_stream(&fai_fn) {
        log(format!("[E::refs_load_fai] Failed to open index file '{fai_fn}'").as_bytes());
        if is_err {
            log(format!("{fai_fn}: {}", strerror(&e)).as_bytes());
        }
        set_errno(errno(&e));
    }
}

/// The repository adapter: `-T` first, then the header-driven lookups.
struct Adapter {
    primary: Option<Fasta>,
    refs: HeaderRefs,
    ref_path: Option<OsString>,
    ref_cache: Option<OsString>,
    /// FASTAs opened from `UR` fields.
    ur_files: HashMap<String, Fasta>,
    /// In-memory cache of remote MD5 downloads so `md5_of` followed by `load` does not
    /// re-download the same reference when `REF_CACHE` is unset.
    remote_cache: std::sync::Mutex<HashMap<String, Vec<u8>>>,
    /// Log htslib's messages for references that cannot be loaded (the reader's
    /// `cram_get_ref`; the writer logs its own).
    log: bool,
}

fn has_name(reader: &Fasta, name: &[u8]) -> bool {
    reader
        .index()
        .as_ref()
        .iter()
        .any(|r| <[u8]>::eq(r.name().as_ref(), name))
}

fn query(reader: &mut Fasta, name: &[u8]) -> io::Result<fasta::Record> {
    if let Some(seq) = fetch_plain(reader, name)? {
        return Ok(fasta::Record::new(
            fasta::record::Definition::new(name, None),
            fasta::record::Sequence::from(seq),
        ));
    }
    reader.query(&noodles::core::Region::new(name, ..))
}

const MAX_INITIAL_CAP: usize = 1 << 24;

fn checked_span(len: usize, lb: usize, lw: usize) -> io::Result<usize> {
    if lb == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "FASTA index line base count is zero",
        ));
    }
    (len / lb)
        .checked_mul(lw)
        .and_then(|n| n.checked_add(len % lb))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "FASTA index span overflow"))
}

/// `fai_fetch` of a whole sequence from an uncompressed FASTA: read the indexed byte range in one
/// go and keep the `isgraph` characters, as htslib does (`None`: not an uncompressed FASTA, or
/// the name is not indexed). Uniform lines are copied a line at a time.
fn fetch_plain(reader: &mut Fasta, name: &[u8]) -> io::Result<Option<Vec<u8>>> {
    use std::io::{Read, Seek, SeekFrom};
    let Some(rec) = reader
        .index()
        .as_ref()
        .iter()
        .find(|r| <[u8]>::eq(r.name().as_ref(), name))
    else {
        return Ok(None);
    };
    let (len, offset, lb, lw) = (
        rec.length(),
        rec.position(),
        rec.line_base_count().get(),
        rec.line_width().get(),
    );
    let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
        return Ok(None);
    };
    if lw < lb {
        return Ok(None);
    }
    let len = usize::try_from(len).map_err(io::Error::other)?;
    let lb = usize::try_from(lb).map_err(io::Error::other)?;
    let lw = usize::try_from(lw).map_err(io::Error::other)?;
    let span = checked_span(len, lb, lw)?;
    r.seek(SeekFrom::Start(offset))?;
    let mut raw = Vec::with_capacity(span.min(MAX_INITIAL_CAP));
    r.by_ref().take(span as u64).read_to_end(&mut raw)?;
    // The copied bases are the FASTA's isgraph bytes, in order, exactly when every one of them
    // is isgraph and every line terminator is not. (An OR-reduction over the bases vectorises.)
    // Lines are compacted in place: a second whole-sequence buffer costs as much again in page
    // faults.
    let not_graphic = |c: u8| c.wrapping_sub(b'!') >= 94;
    let mut regular = raw.len() == span;
    if regular {
        let (mut at, mut w) = (0, 0);
        while at < raw.len() {
            let end = (at + lw).min(raw.len());
            let bases = (at + lb).min(end);
            regular &= raw[bases..end].iter().all(|&c| not_graphic(c));
            raw.copy_within(at..bases, w);
            w += bases - at;
            at = end;
        }
        raw.truncate(w);
        regular &= raw.iter().fold(0u8, |a, &c| a | u8::from(not_graphic(c))) == 0;
    }
    if !regular {
        // Irregular lines: keep every isgraph byte, reading on until `len` of them or EOF.
        r.seek(SeekFrom::Start(offset))?;
        raw.clear();
        let mut buf = [0u8; 1 << 16];
        while raw.len() < len {
            let n = r.read(&mut buf)?;
            if n == 0 {
                break;
            }
            raw.extend(buf[..n].iter().copied().filter(u8::is_ascii_graphic));
        }
    }
    raw.truncate(len);
    Ok(Some(raw))
}

/// `fai_retrieve` of bases `lo..hi` (0-based) of an indexed sequence in an uncompressed FASTA, as
/// htslib reads a slice's part of a reference: from the byte the `.fai` line layout gives for
/// `lo`, the next `hi - lo` `isgraph` characters. `None`: not an uncompressed FASTA, the name is
/// not indexed, or the file ends first (the caller then loads the whole sequence).
fn fetch_plain_range(
    reader: &mut Fasta,
    name: &[u8],
    lo: usize,
    hi: usize,
) -> io::Result<Option<Vec<u8>>> {
    use std::io::{Read, Seek, SeekFrom};
    let Some(rec) = reader
        .index()
        .as_ref()
        .iter()
        .find(|r| <[u8]>::eq(r.name().as_ref(), name))
    else {
        return Ok(None);
    };
    let (len, offset, lb, lw) = (
        rec.length(),
        rec.position(),
        rec.line_base_count().get() as usize,
        rec.line_width().get() as usize,
    );
    let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
        return Ok(None);
    };
    if lw < lb || lb == 0 || lo >= hi || hi as u64 > len {
        return Ok(None);
    }
    let at = |i: usize| -> Option<u64> {
        let line = u64::try_from(i / lb).ok()?;
        let col = u64::try_from(i % lb).ok()?;
        let lw = u64::try_from(lw).ok()?;
        offset.checked_add(line.checked_mul(lw)?.checked_add(col)?)
    };
    let overflow = || io::Error::new(io::ErrorKind::InvalidData, "FASTA index offset overflow");
    let start = at(lo).ok_or_else(overflow)?;
    let end = at(hi - 1).ok_or_else(overflow)?;
    let span = end
        .checked_sub(start)
        .and_then(|d| d.checked_add(1))
        .ok_or_else(overflow)?;
    let n = hi - lo;
    r.seek(SeekFrom::Start(start))?;
    let cap = usize::try_from(span)
        .unwrap_or(MAX_INITIAL_CAP)
        .min(MAX_INITIAL_CAP);
    let mut raw = Vec::with_capacity(cap);
    r.by_ref().take(span).read_to_end(&mut raw)?;
    raw.retain(u8::is_ascii_graphic);
    let mut buf = [0u8; 4096];
    while raw.len() < n {
        let k = r.read(&mut buf)?;
        if k == 0 {
            return Ok(None);
        }
        raw.extend(buf[..k].iter().copied().filter(u8::is_ascii_graphic));
    }
    raw.truncate(n);
    Ok(Some(raw))
}

impl fasta::repository::Adapter for Adapter {
    // Ranges come from the `-T` FASTA only; other sources load whole sequences.
    fn length(&mut self, name: &[u8]) -> Option<usize> {
        let r = self.primary.as_ref()?;
        let rec = r
            .index()
            .as_ref()
            .iter()
            .find(|r| <[u8]>::eq(r.name().as_ref(), name))?;
        usize::try_from(rec.length()).ok()
    }

    fn get_range(&mut self, name: &[u8], lo: usize, hi: usize) -> Option<io::Result<Vec<u8>>> {
        let r = self.primary.as_mut()?;
        fetch_plain_range(r, name, lo, hi).transpose()
    }

    fn get(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        // The error a failed lookup leaves is this lookup's (whichever thread made the last).
        noodles::cram::samx_log::set_errno(0);
        let found = self.find(name);
        if found.is_none() && self.log {
            let mut m = b"[W::cram_get_ref] Failed to populate reference \"".to_vec();
            m.extend_from_slice(name);
            m.push(b'"');
            log(&m);
            log(b"[W::cram_get_ref] See https://www.htslib.org/doc/reference_seqs.html for further suggestions");
        }
        found
    }
}

impl Adapter {
    /// `cram_populate_ref`: `-T`, then `M5` in `REF_CACHE`/`REF_PATH`, then `UR`.
    fn find(&mut self, name: &[u8]) -> Option<io::Result<fasta::Record>> {
        if let Some(r) = &mut self.primary
            && has_name(r, name)
        {
            return Some(query(r, name));
        }
        let sq = self.refs.0.get()?.get(name)?.clone();
        if let Some(m5) = &sq.m5
            && let Some(seq) = self.by_md5(m5)
        {
            return Some(Ok(fasta::Record::new(
                fasta::record::Definition::new(name, None),
                fasta::record::Sequence::from(seq),
            )));
        }
        let reader = self.ur_reader(&sq.ur?)?;
        if !has_name(reader, name) {
            return None;
        }
        Some(query(reader, name))
    }

    fn ur_reader(&mut self, ur: &str) -> Option<&mut Fasta> {
        // `file:` is stripped; any other URL is remote, which htslib refuses too.
        let path = match ur.strip_prefix("file:") {
            Some(p) => p.to_string(),
            None if ur.contains("://") => return None,
            None => ur.to_string(),
        };
        // A FASTA that failed to open is tried again (with htslib's messages) each time.
        if !self.ur_files.contains_key(&path) {
            match open_fasta(Path::new(&path)) {
                Ok(r) => {
                    self.ur_files.insert(path.clone(), r);
                }
                Err(_) => {
                    if self.log {
                        log_load_failure(&path, false);
                    }
                    return None;
                }
            }
        }
        self.ur_files.get_mut(&path)
    }
}

impl Adapter {
    /// `REF_CACHE`, then the entries of `REF_PATH` strictly left-to-right (local and remote):
    /// a file holding the bare sequence. Remote URL downloads are MD5-verified and atomically
    /// written into `REF_CACHE` when configured.
    fn by_md5(&self, m5: &str) -> Option<Vec<u8>> {
        if !is_valid_m5(m5) {
            return None;
        }
        let want = m5.to_ascii_lowercase();
        let candidates: [&str; 2] = [m5, &want];
        let count = if want == m5 { 1 } else { 2 };
        if let Ok(mut cache) = self.remote_cache.lock()
            && let Some(seq) = cache.remove(&want)
        {
            return Some(seq);
        }
        if let Some(cache) = self.ref_cache.as_ref().and_then(|c| c.to_str())
            && !cache.is_empty()
        {
            for &key in &candidates[..count] {
                let p = expand_path(key, cache, usize::MAX);
                if let Some(seq) = read_seq(Path::new(&p)) {
                    return Some(seq);
                }
            }
        }
        let path = match &self.ref_path {
            Some(p) => p.to_string_lossy().into_owned(),
            None => std::env::var("RAWDATA").unwrap_or_default(),
        };
        for dir in search_path(&path) {
            let tmpl = dir.strip_prefix("URL=").unwrap_or(&dir);
            if crate::remote::is_url(tmpl) {
                if let Some(seq) = self.fetch_remote_md5_from(&want, tmpl, false) {
                    return Some(seq);
                }
            } else if !dir.starts_with("URL=") && !dir.contains("://") {
                for &key in &candidates[..count] {
                    let p = expand_path(key, &dir, usize::MAX);
                    if let Some(seq) = read_seq(Path::new(&p)) {
                        return Some(seq);
                    }
                }
            }
        }
        None
    }

    /// Resolve MD5 in the same left-to-right order as [`Self::by_md5`], streaming local files
    /// without loading them whole and caching any remote fetch in memory for subsequent loads.
    fn md5_by_m5(&self, m5: &str) -> Option<String> {
        if !is_valid_m5(m5) {
            return None;
        }
        let want = m5.to_ascii_lowercase();
        let candidates: [&str; 2] = [m5, &want];
        let count = if want == m5 { 1 } else { 2 };
        if let Ok(cache) = self.remote_cache.lock()
            && cache.contains_key(&want)
        {
            return Some(want);
        }
        if let Some(cache) = self.ref_cache.as_ref().and_then(|c| c.to_str())
            && !cache.is_empty()
        {
            for &key in &candidates[..count] {
                let p = expand_path(key, cache, usize::MAX);
                if let Some(hex) = stream_bare_seq_md5(Path::new(&p)) {
                    return Some(hex);
                }
            }
        }
        let path = match &self.ref_path {
            Some(p) => p.to_string_lossy().into_owned(),
            None => std::env::var("RAWDATA").unwrap_or_default(),
        };
        for dir in search_path(&path) {
            let tmpl = dir.strip_prefix("URL=").unwrap_or(&dir);
            if crate::remote::is_url(tmpl) {
                if self.fetch_remote_md5_from(&want, tmpl, true).is_some() {
                    return Some(want);
                }
            } else if !dir.starts_with("URL=") && !dir.contains("://") {
                for &key in &candidates[..count] {
                    let p = expand_path(key, &dir, usize::MAX);
                    if let Some(hex) = stream_bare_seq_md5(Path::new(&p)) {
                        return Some(hex);
                    }
                }
            }
        }
        None
    }

    fn fetch_remote_md5_from(&self, want: &str, tmpl: &str, cache_in_mem: bool) -> Option<Vec<u8>> {
        use std::io::Write;
        use std::sync::atomic::{AtomicU64, Ordering};
        use std::time::{SystemTime, UNIX_EPOCH};
        static TMP_SEQ: AtomicU64 = AtomicU64::new(0);
        const MAX_REF_BYTES: u64 = 2 << 30;
        let url = expand_path(want, tmpl, usize::MAX);
        let mut seq = crate::remote::read_bytes(&url, MAX_REF_BYTES).ok()?;
        seq.retain(|b| !b.is_ascii_whitespace());
        seq.make_ascii_uppercase();
        let mut md5 = noodles::cram::md5::Md5::new();
        md5.update(&seq);
        if digest_hex(md5.finalize()) != want {
            return None;
        }
        let mut persisted = false;
        if let Some(cache) = self.ref_cache.as_ref().and_then(|c| c.to_str())
            && !cache.is_empty()
        {
            let dest = PathBuf::from(expand_path(want, cache, usize::MAX));
            if let Some(parent) = dest.parent()
                && !parent.as_os_str().is_empty()
            {
                let _ = std::fs::create_dir_all(parent);
            }
            let nanos = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .map_or(0, |d| d.as_nanos() as u64);
            let mut created = None;
            for attempt in 0u64..16 {
                let n = TMP_SEQ.fetch_add(1, Ordering::Relaxed);
                let nonce = nanos.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ (n << 16) ^ attempt;
                let tmp = PathBuf::from(format!(
                    "{}.tmp.{}.{:016x}",
                    dest.display(),
                    std::process::id(),
                    nonce
                ));
                match std::fs::OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(&tmp)
                {
                    Ok(f) => {
                        created = Some((tmp, f));
                        break;
                    }
                    Err(e) if e.kind() == io::ErrorKind::AlreadyExists => continue,
                    Err(_) => break,
                }
            }
            if let Some((tmp, mut f)) = created {
                let wrote = f.write_all(&seq).and_then(|()| f.sync_data()).is_ok();
                drop(f);
                if wrote && std::fs::rename(&tmp, &dest).is_ok() {
                    persisted = true;
                } else {
                    let _ = std::fs::remove_file(&tmp);
                    persisted = dest.is_file();
                }
            }
        }
        if cache_in_mem && !persisted {
            if let Ok(mut cache) = self.remote_cache.lock() {
                cache.insert(want.to_string(), seq);
            }
            return Some(Vec::new());
        }
        Some(seq)
    }
}

fn is_valid_m5(m5: &str) -> bool {
    m5.len() == 32 && m5.bytes().all(|b| b.is_ascii_hexdigit())
}

fn digest_hex(d: [u8; 16]) -> String {
    d.iter().map(|b| format!("{b:02x}")).collect()
}

/// Stream a bare checksum-cache sequence file through MD5 without loading it whole.
fn stream_bare_seq_md5(path: &Path) -> Option<String> {
    use std::io::Read;
    if !path.is_file() {
        return None;
    }
    let mut f = crate::io::open_file(path).ok()?;
    let mut md5 = noodles::cram::md5::Md5::new();
    let mut buf = [0u8; 1 << 16];
    let mut out = [0u8; 1 << 16];
    loop {
        let n = f.read(&mut buf).ok()?;
        if n == 0 {
            break;
        }
        let mut m = 0;
        for &b in &buf[..n] {
            if !b.is_ascii_whitespace() {
                out[m] = b.to_ascii_uppercase();
                m += 1;
            }
        }
        md5.update(&out[..m]);
    }
    Some(digest_hex(md5.finalize()))
}

/// A reference file found by checksum holds the bases alone; htslib upper-cases them.
fn read_seq(path: &Path) -> Option<Vec<u8>> {
    if !path.is_file() {
        return None;
    }
    let mut seq = crate::io::read_file(path).ok()?;
    seq.retain(|b| !b.is_ascii_whitespace());
    seq.make_ascii_uppercase();
    Some(seq)
}

const PATH_SEP: char = if cfg!(windows) { ';' } else { ':' };

/// `tokenise_search_path`: split on `:` (`;` on Windows) with `::` as an escaped colon, keep
/// `http:`/`https:`/`ftp:` URLs whole, skip blank entries, and end with `./`.
fn search_path(s: &str) -> Vec<String> {
    let b = s.as_bytes();
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut i = 0;
    while i < b.len() {
        if PATH_SEP == ':' && b[i] == b':' && b.get(i + 1) == Some(&b':') {
            cur.push(':');
            i += 2;
            continue;
        }
        if PATH_SEP == ':' && (i == 0 || b[i - 1] == b':') {
            let rest = &s[i..];
            let url = [
                "http:", "https:", "ftp:", "s3:", "gs:", "htsget:", "|http:", "|https:", "|ftp:",
                "|s3:", "|gs:", "|htsget:",
            ]
            .iter()
            .chain(
                [
                    "URL=http:",
                    "URL=https:",
                    "URL=ftp:",
                    "URL=s3:",
                    "URL=gs:",
                    "URL=htsget:",
                ]
                .iter(),
            )
            .any(|p| rest.starts_with(p));
            if url {
                // The scheme, `//`, then host[:port] up to the path.
                let end = rest.find("://").map_or(rest.len(), |k| k + 3);
                let host_end = rest[end..].find('/').map_or(rest.len(), |k| end + k);
                cur.push_str(&rest[..host_end]);
                i += host_end;
                continue;
            }
        }
        let c = s[i..].chars().next().unwrap_or_default();
        if c == PATH_SEP {
            if !cur.is_empty() {
                out.push(std::mem::take(&mut cur));
            }
        } else {
            cur.push(c);
        }
        i += c.len_utf8();
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out.push("./".into());
    out
}

/// `expand_path`: `%s` / `%<n>s` in `dir` take the whole / the next `n` characters of `file`,
/// and what is left of `file` is appended as `/rest`. `./` and absolute `file`s stand alone.
fn expand_path(file: &str, dir: &str, max_digits: usize) -> String {
    let mut dir = dir;
    while dir.len() > 1 && dir.ends_with('/') {
        dir = &dir[..dir.len() - 1];
    }
    if file.starts_with('/') || dir == "." {
        return file.to_string();
    }
    let mut out = String::new();
    let mut file = file;
    let mut rest = dir;
    while let Some(k) = rest.find('%') {
        let after = &rest[k + 1..];
        let digits = after.bytes().take_while(u8::is_ascii_digit).count();
        if after.as_bytes().get(digits) != Some(&b's') || digits > max_digits {
            // Not `%<n>s`: copied as is (up to and including the next character).
            let e = (k + 1 + digits + 1).min(rest.len());
            out.push_str(&rest[..e]);
            rest = &rest[e..];
            continue;
        }
        out.push_str(&rest[..k]);
        let n: usize = after[..digits].parse().unwrap_or(0);
        let take = if n > 0 { n.min(file.len()) } else { file.len() };
        out.push_str(&file[..take]);
        file = &file[take..];
        rest = &after[digits + 1..];
    }
    out.push_str(rest);
    if !file.is_empty() {
        if !out.is_empty() && !out.ends_with('/') {
            out.push('/');
        }
        out.push_str(file);
    }
    out
}

/// [`repository`] for a file whose header has been read already.
pub fn repository_for(
    reference: Option<&Path>,
    header: &sam::Header,
) -> io::Result<fasta::Repository> {
    let (repo, refs) = repository(reference)?;
    refs.set(header);
    Ok(repo)
}

/// The repository for a CRAM reader: `-T` (if given) with htslib's fallbacks. The returned
/// [`HeaderRefs`] must be [set](HeaderRefs::set) from the file's header before records are read.
pub(crate) fn repository(reference: Option<&Path>) -> io::Result<(fasta::Repository, HeaderRefs)> {
    // htslib's `cram_load_reference` failing makes the open fail with `EINVAL`.
    let primary = reference
        .map(|p| {
            open_fasta(p).map_err(|_| {
                log_load_failure(&p.to_string_lossy(), true);
                crate::hts_log::reference_load_failed()
            })
        })
        .transpose()?;
    let mut lengths = HashMap::new();
    if let Some(r) = &primary {
        for rec in r.index().as_ref() {
            let name: &[u8] = rec.name().as_ref();
            lengths
                .entry(name.to_vec())
                .or_insert(rec.length() as usize);
        }
    }
    let refs = HeaderRefs(Arc::default(), Arc::new(lengths), false);
    let adapter = Adapter {
        primary,
        refs: refs.clone(),
        ref_path: std::env::var_os("REF_PATH"),
        ref_cache: std::env::var_os("REF_CACHE"),
        ur_files: HashMap::new(),
        remote_cache: std::sync::Mutex::new(HashMap::new()),
        log: true,
    };
    Ok((fasta::Repository::new(adapter), refs))
}

/// Byte layout of a reference sequence in an uncompressed indexed FASTA.
#[derive(Clone, Copy, Debug)]
pub(crate) struct PlainRefMeta {
    pub(crate) offset: u64,
    pub(crate) len: usize,
    pub(crate) lb: usize,
    pub(crate) lw: usize,
}

/// Reference sequences for the CRAM writer (`cram_get_ref`): the same lookups as
/// [`repository`] (`-T`, then `M5` in `REF_CACHE`/`REF_PATH`, then `UR`), without the
/// repository's cache, so the writer decides what stays in memory.
pub(crate) struct RefLoader {
    adapter: Adapter,
    primary_path: Option<PathBuf>,
}

impl RefLoader {
    /// `header_text`: the SAM header being written; its `@SQ` lines give `M5` and `UR` (a BAM
    /// input's parsed header holds only names and lengths).
    pub(crate) fn new(reference: Option<&Path>, header_text: &[u8]) -> io::Result<Self> {
        let primary_path = reference.map(|p| resolve_fasta_paths(p).0);
        let primary = reference.map(open_fasta).transpose()?;
        let refs = HeaderRefs::default();
        let tag = |l: &[u8], t: &[u8; 2]| {
            crate::header::line_tag(l, t).map(|v| String::from_utf8_lossy(v).into_owned())
        };
        let map = header_text
            .split(|&c| c == b'\n')
            .filter(|l| l.starts_with(b"@SQ\t"))
            .filter_map(|l| {
                let name = crate::header::line_tag(l, b"SN")?.to_vec();
                Some((
                    name,
                    Sq {
                        m5: tag(l, b"M5"),
                        ur: tag(l, b"UR"),
                    },
                ))
            })
            .fold(HashMap::new(), |mut m, (k, v)| {
                // htslib keeps the first `@SQ` of a name.
                m.entry(k).or_insert(v);
                m
            });
        let _ = refs.0.set(map);
        Ok(Self {
            adapter: Adapter {
                primary,
                refs,
                ref_path: std::env::var_os("REF_PATH"),
                ref_cache: std::env::var_os("REF_CACHE"),
                ur_files: HashMap::new(),
                remote_cache: std::sync::Mutex::new(HashMap::new()),
                log: false,
            },
            primary_path,
        })
    }

    /// The bases of reference `name` as stored (`None`: not found anywhere).
    pub(crate) fn load(&mut self, name: &[u8]) -> Option<io::Result<Vec<u8>>> {
        use fasta::repository::Adapter as _;
        Some(
            self.adapter
                .get(name)?
                .map(|r| r.sequence().as_ref().to_vec()),
        )
    }

    /// [`Self::load`] into `seq`, streaming uncompressed `-T` FASTAs in 64 KiB chunks directly
    /// into `seq` without allocating a whole-sequence scratch buffer.
    pub(crate) fn load_into(&mut self, name: &[u8], seq: &mut Vec<u8>) -> Option<io::Result<()>> {
        if let Some(r) = &mut self.adapter.primary
            && has_name(r, name)
        {
            match fetch_plain_into(r, name, seq) {
                Ok(true) => return Some(Ok(())),
                Ok(false) => {}
                Err(e) => return Some(Err(e)),
            }
        }
        Some(self.load(name)?.map(|s| *seq = s))
    }

    /// Stream reference `name` directly into an incremental MD5 (uppercased bases, matching
    /// [`Self::load_into`] + `make_ascii_uppercase` + MD5) using only 64 KiB chunk buffers.
    pub(crate) fn md5_of(&mut self, name: &[u8]) -> Option<io::Result<String>> {
        if let Some(r) = &mut self.adapter.primary
            && has_name(r, name)
        {
            return Some(stream_fasta_md5(r, name));
        }
        let sq = self.adapter.refs.0.get()?.get(name)?.clone();
        if let Some(m5) = &sq.m5
            && let Some(hex) = self.adapter.md5_by_m5(m5)
        {
            return Some(Ok(hex));
        }
        let ur = sq.ur?;
        let reader = self.adapter.ur_reader(&ur)?;
        if !has_name(reader, name) {
            return None;
        }
        Some(stream_fasta_md5(reader, name))
    }

    /// The resolved FASTA file path for `-T`, if given.
    pub(crate) fn primary_path(&self) -> Option<&Path> {
        self.primary_path.as_deref()
    }

    /// Index layout of `name` if `-T` is an uncompressed FASTA with valid line geometry.
    pub(crate) fn primary_plain_meta(&self, name: &[u8]) -> Option<io::Result<PlainRefMeta>> {
        plain_meta(self.adapter.primary.as_ref()?, name)
    }

    /// The length `-T`'s index gives `name`.
    pub(crate) fn primary_length(&self, name: &[u8]) -> Option<u64> {
        self.adapter
            .primary
            .as_ref()?
            .index()
            .as_ref()
            .iter()
            .find(|r| <[u8]>::eq(r.name().as_ref(), name))
            .map(|r| r.length())
    }

    /// Whether `-T` has `name` (htslib then fetches it from there).
    pub(crate) fn in_primary(&self, name: &[u8]) -> bool {
        self.adapter
            .primary
            .as_ref()
            .is_some_and(|r| has_name(r, name))
    }

    /// The `@SQ` `UR` of `name` as htslib's `cram_populate_ref` falls back to it: `Ok(path)`
    /// for a local file (`file:` stripped), `Err(())` for a remote URL, `None` without a `UR`.
    pub(crate) fn ur(&self, name: &[u8]) -> Option<Result<String, ()>> {
        let ur = self.adapter.refs.0.get()?.get(name)?.ur.clone()?;
        Some(match ur.strip_prefix("file:") {
            Some(p) => Ok(p.to_string()),
            None if ur.contains("://") => Err(()),
            None => Ok(ur),
        })
    }
}

fn plain_meta(reader: &Fasta, name: &[u8]) -> Option<io::Result<PlainRefMeta>> {
    let fasta::io::BufReader::Uncompressed(_) = reader.get_ref() else {
        return None;
    };
    let rec = reader
        .index()
        .as_ref()
        .iter()
        .find(|r| <[u8]>::eq(r.name().as_ref(), name))?;
    let (len, offset, lb, lw) = (
        rec.length(),
        rec.position(),
        rec.line_base_count().get(),
        rec.line_width().get(),
    );
    if lw < lb {
        return None;
    }
    let len = match usize::try_from(len) {
        Ok(v) => v,
        Err(e) => return Some(Err(io::Error::other(e))),
    };
    let lb = match usize::try_from(lb) {
        Ok(v) => v,
        Err(e) => return Some(Err(io::Error::other(e))),
    };
    let lw = match usize::try_from(lw) {
        Ok(v) => v,
        Err(e) => return Some(Err(io::Error::other(e))),
    };
    if let Err(e) = checked_span(len, lb, lw) {
        return Some(Err(e));
    }
    Some(Ok(PlainRefMeta {
        offset,
        len,
        lb,
        lw,
    }))
}

/// Stream bases of an uncompressed FASTA entry in 64 KiB chunks (fast path for uniform lines,
/// `is_ascii_graphic` fallback otherwise), calling `on_bases` with each chunk and `on_reset`
/// if switching to the irregular fallback.
fn visit_plain_chunks<R: io::Read + io::Seek>(
    r: &mut R,
    meta: PlainRefMeta,
    buf: &mut [u8],
    mut on_event: impl FnMut(Option<&mut [u8]>),
) -> io::Result<()> {
    let span = checked_span(meta.len, meta.lb, meta.lw)?;
    r.seek(io::SeekFrom::Start(meta.offset))?;
    let mut out = [0u8; 1 << 16];
    let max_chunk = buf.len().min(out.len());
    let not_graphic = |c: u8| c.wrapping_sub(b'!') >= 94;
    let mut read_total = 0usize;
    let mut col = 0usize;
    let mut regular = true;
    while read_total < span {
        let want = (span - read_total).min(max_chunk);
        let n = r.read(&mut buf[..want])?;
        if n == 0 {
            regular = false;
            break;
        }
        read_total += n;
        let chunk = &buf[..n];
        let mut i = 0;
        let mut out_len = 0;
        let mut bad = 0u8;
        while i < chunk.len() {
            if col < meta.lb {
                let take = (meta.lb - col).min(chunk.len() - i);
                let bases = &chunk[i..i + take];
                bad |= bases.iter().fold(0u8, |a, &c| a | u8::from(not_graphic(c)));
                out[out_len..out_len + take].copy_from_slice(bases);
                out_len += take;
                i += take;
                col += take;
            } else {
                let skip = (meta.lw - col).min(chunk.len() - i);
                let end = &chunk[i..i + skip];
                bad |= end.iter().fold(0u8, |a, &c| a | u8::from(!not_graphic(c)));
                i += skip;
                col += skip;
            }
            if col == meta.lw {
                col = 0;
            }
        }
        if bad != 0 {
            regular = false;
            break;
        }
        if out_len > 0 {
            on_event(Some(&mut out[..out_len]));
        }
    }
    if !regular {
        on_event(None);
        r.seek(io::SeekFrom::Start(meta.offset))?;
        let mut total = 0usize;
        while total < meta.len {
            let n = r.read(&mut buf[..max_chunk])?;
            if n == 0 {
                break;
            }
            let rem = meta.len - total;
            let mut m = 0;
            for &b in &buf[..n] {
                if b.is_ascii_graphic() {
                    out[m] = b;
                    m += 1;
                    if m == rem {
                        break;
                    }
                }
            }
            if m > 0 {
                on_event(Some(&mut out[..m]));
                total += m;
            }
        }
    }
    Ok(())
}

/// Stream-compute the uppercase MD5 hex digest of an uncompressed FASTA entry from an
/// independent file handle (safe to call concurrently from worker threads).
pub(crate) fn stream_plain_md5(
    file: &mut File,
    meta: PlainRefMeta,
    buf: &mut [u8],
) -> io::Result<String> {
    stream_plain_md5_from(file, meta, buf)
}

fn stream_plain_md5_from<R: io::Read + io::Seek>(
    r: &mut R,
    meta: PlainRefMeta,
    buf: &mut [u8],
) -> io::Result<String> {
    let mut md5 = noodles::cram::md5::Md5::new();
    visit_plain_chunks(r, meta, buf, |ev| match ev {
        Some(bases) => {
            bases.make_ascii_uppercase();
            md5.update(bases);
        }
        None => md5 = noodles::cram::md5::Md5::new(),
    })?;
    Ok(digest_hex(md5.finalize()))
}

fn stream_fasta_md5(reader: &mut Fasta, name: &[u8]) -> io::Result<String> {
    use std::io::{Read, Seek, SeekFrom};
    if let Some(meta) = plain_meta(reader, name).transpose()? {
        let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
            unreachable!("plain_meta checked Uncompressed");
        };
        let mut buf = [0u8; 1 << 16];
        return stream_plain_md5_from(r, meta, &mut buf);
    }
    let pos = reader
        .index()
        .query(&noodles::core::Region::new(name, ..))?;
    reader.get_mut().seek(SeekFrom::Start(pos))?;
    let mut r = fasta::io::Reader::new(reader.get_mut());
    let mut sr = r.sequence_reader();
    let mut md5 = noodles::cram::md5::Md5::new();
    let mut buf = [0u8; 1 << 16];
    loop {
        let n = sr.read(&mut buf)?;
        if n == 0 {
            break;
        }
        buf[..n].make_ascii_uppercase();
        md5.update(&buf[..n]);
    }
    Ok(digest_hex(md5.finalize()))
}

/// [`fetch_plain`] streamed in 64 KiB chunks directly into `seq` (`false`: not an uncompressed
/// FASTA, or the name is not indexed).
fn fetch_plain_into(reader: &mut Fasta, name: &[u8], seq: &mut Vec<u8>) -> io::Result<bool> {
    let Some(meta) = plain_meta(reader, name).transpose()? else {
        return Ok(false);
    };
    let fasta::io::BufReader::Uncompressed(r) = reader.get_mut() else {
        return Ok(false);
    };
    seq.clear();
    seq.reserve(meta.len.min(MAX_INITIAL_CAP));
    let mut buf = [0u8; 1 << 16];
    visit_plain_chunks(r, meta, &mut buf, |ev| match ev {
        Some(bases) => {
            if seq.len() + bases.len() > seq.capacity()
                && seq.capacity() >= MAX_INITIAL_CAP
                && seq.capacity().saturating_mul(2) > meta.len
            {
                seq.reserve_exact(meta.len.saturating_sub(seq.len()));
            }
            seq.extend_from_slice(bases);
        }
        None => seq.clear(),
    })?;
    seq.truncate(meta.len);
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fetch_matches_noodles() {
        let dir = std::env::temp_dir().join(format!("samx-cram-ref-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for (name, text) in [
            (
                "lf.fa",
                &b">a desc\nACGTacgtNN\nACGTacgtNN\nACG\n>b\nTTTT\nTT\n"[..],
            ),
            ("crlf.fa", b">a\r\nACGTA\r\nCGTAC\r\nG\r\n>b\r\nNNNN\r\n"),
        ] {
            let path = dir.join(name);
            std::fs::write(&path, text).unwrap();
            for seq in [&b"a"[..], b"b"] {
                let mut r = open_fasta(&path).unwrap();
                let fast = fetch_plain(&mut r, seq).unwrap().expect("plain FASTA");
                let mut r = open_fasta(&path).unwrap();
                let slow = r.query(&noodles::core::Region::new(seq, ..)).unwrap();
                assert_eq!(fast, slow.sequence().as_ref(), "{name} {seq:?}");
                // Every range reads as the same bases as the whole sequence.
                for lo in 0..fast.len() {
                    for hi in lo + 1..=fast.len() {
                        let mut r = open_fasta(&path).unwrap();
                        let part = fetch_plain_range(&mut r, seq, lo, hi).unwrap();
                        assert_eq!(
                            part.as_deref(),
                            Some(&fast[lo..hi]),
                            "{name} {seq:?} {lo}..{hi}"
                        );
                    }
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn expands_like_htslib() {
        let m5 = "6aef897c3d6ff0c78aff06ac189178dd";
        assert_eq!(
            expand_path(m5, "/c/%2s/%2s/%s", usize::MAX),
            "/c/6a/ef/897c3d6ff0c78aff06ac189178dd"
        );
        assert_eq!(expand_path(m5, "/refs/", usize::MAX), format!("/refs/{m5}"));
        assert_eq!(expand_path(m5, ".", usize::MAX), m5);
        assert_eq!(
            expand_path(m5, "/a%x/b", usize::MAX),
            format!("/a%x/b/{m5}")
        );
        assert_eq!(
            expand_path(m5, "/a/%s.fa", usize::MAX),
            format!("/a/{m5}.fa")
        );
    }

    #[cfg(not(windows))]
    #[test]
    fn tokenises_like_htslib() {
        assert_eq!(search_path(""), vec!["./"]);
        assert_eq!(search_path(":"), vec!["./"]);
        assert_eq!(search_path("/a::b:/c"), vec!["/a:b", "/c", "./"]);
        assert_eq!(
            search_path("https://h:8/x/%s:/d"),
            vec!["https://h:8/x/%s", "/d", "./"]
        );
    }

    #[test]
    fn checked_span_rejects_overflow_and_bounds_prealloc() {
        let err = checked_span(usize::MAX, 1, 2).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(
            checked_span(10, 0, 11).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        assert_eq!(checked_span(105, 50, 51).unwrap(), 2 * 51 + 5);

        let dir = std::env::temp_dir().join(format!("samx-cram-ref-safe-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        let fa_over = dir.join("over.fa");
        std::fs::write(&fa_over, b">a\nACGT\n").unwrap();
        std::fs::write(
            dir.join("over.fa.fai"),
            b"a\t1000000000000000000\t3\t1\t20\n",
        )
        .unwrap();
        let mut r = open_fasta(&fa_over).unwrap();
        assert_eq!(
            fetch_plain(&mut r, b"a").unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );
        let mut seq = Vec::new();
        assert_eq!(
            fetch_plain_into(&mut r, b"a", &mut seq).unwrap_err().kind(),
            io::ErrorKind::InvalidData
        );

        let fa_big = dir.join("big.fa");
        std::fs::write(&fa_big, b">a\nACGT\n").unwrap();
        std::fs::write(dir.join("big.fa.fai"), b"a\t10000000000\t3\t50\t51\n").unwrap();
        let mut r = open_fasta(&fa_big).unwrap();
        assert_eq!(
            fetch_plain(&mut r, b"a").unwrap().as_deref(),
            Some(&b"ACGT"[..])
        );
        seq.clear();
        assert!(fetch_plain_into(&mut r, b"a", &mut seq).unwrap());
        assert_eq!(seq, b"ACGT");

        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn streaming_md5_matches_load_into_on_multiline_crlf_lowercase() {
        let dir = std::env::temp_dir().join(format!("samx-cram-ref-md5-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();

        type Case<'a> = (&'a str, &'a [u8], Option<&'a [u8]>);
        let cases: &[Case<'_>] = &[
            (
                "lf_mixed.fa",
                b">chr1 desc\nacgtACGTnn\nACGTacgtNN\nacg\n>chr2\ntttt\ntt\n",
                None,
            ),
            (
                "crlf_mixed.fa",
                b">chr1\r\nacgta\r\nCGTAC\r\ng\r\n>chr2\r\nnnnn\r\n",
                None,
            ),
            (
                "irregular.fa",
                b">chr1\nacgt \n\n  nnAA\n>chr2\nccGG\n",
                // Force irregular fallback via mismatching line layout in .fai.
                Some(b"chr1\t8\t6\t4\t5\nchr2\t4\t26\t4\t5\n"),
            ),
        ];

        for (name, fasta_bytes, fai_bytes) in cases {
            let fa_path = dir.join(name);
            std::fs::write(&fa_path, fasta_bytes).unwrap();
            if let Some(fai) = fai_bytes {
                std::fs::write(dir.join(format!("{name}.fai")), fai).unwrap();
            }

            let mut loader = RefLoader::new(Some(&fa_path), b"").unwrap();
            for seq_name in [&b"chr1"[..], b"chr2"] {
                let mut seq = Vec::new();
                loader.load_into(seq_name, &mut seq).unwrap().unwrap();
                seq.make_ascii_uppercase();
                let expected = digest_hex(noodles::cram::md5::digest(&seq));

                let streamed = loader.md5_of(seq_name).unwrap().unwrap();
                assert_eq!(streamed, expected, "{name} {seq_name:?} md5_of");

                let meta = loader.primary_plain_meta(seq_name).unwrap().unwrap();
                for buf_len in [7usize, 1 << 16] {
                    let mut file = crate::io::open_file(&fa_path).unwrap();
                    let mut buf = vec![0u8; buf_len];
                    let plain = stream_plain_md5(&mut file, meta, &mut buf).unwrap();
                    assert_eq!(
                        plain, expected,
                        "{name} {seq_name:?} stream_plain_md5 buf={buf_len}"
                    );
                }
            }
        }

        // Also verify UR FASTA fallback path in RefLoader::md5_of.
        let ur_fa = dir.join("ur.fa");
        std::fs::write(&ur_fa, b">ctg1\r\nacgtAC\r\nGTnn\r\n").unwrap();
        let hdr = format!("@SQ\tSN:ctg1\tLN:10\tUR:file:{}\n", ur_fa.display());
        let mut ur_loader = RefLoader::new(None, hdr.as_bytes()).unwrap();
        let mut seq = Vec::new();
        ur_loader.load_into(b"ctg1", &mut seq).unwrap().unwrap();
        seq.make_ascii_uppercase();
        let expected = digest_hex(noodles::cram::md5::digest(&seq));
        assert_eq!(ur_loader.md5_of(b"ctg1").unwrap().unwrap(), expected);

        std::fs::remove_dir_all(&dir).unwrap();
    }
}
