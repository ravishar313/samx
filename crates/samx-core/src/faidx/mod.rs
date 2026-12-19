//! FASTA/FASTQ indexing and random access, ported from htslib 1.25 `faidx.c` (plus the `.gzi`
//! parts of `bgzf.c`): `fai_build3`, `fai_load3_format`, `fai_parse_region`, `fai_fetch64`,
//! `fai_fetchqual64`, `fai_line_length`.

#![allow(clippy::result_unit_err)]

pub mod bgzf;
pub mod index;
#[cfg(test)]
mod tests;

use std::io::{self, Write};
use std::path::{Path, PathBuf};

use crate::region::parse_decimal;
use bgzf::{ByteReader, FileKind, gzi_bytes, parse_gzi};
use index::{Entry, Format, Index, POS_MAX, log_error, log_info, log_warning, read_fai};

fn strerror(e: &io::Error) -> String {
    crate::hts_log::errno_text(e)
}

/// `fai_path` for a local FASTA: the index name after `##idx##`, else `fa.fai`, building it
/// (`fai_build3`) when it, or the `.gzi` of a `.gz`/`.bgzf` file, is missing. `None` when
/// that build fails (logged) or for a remote reference (not looked up).
pub fn fai_path(fa: &str) -> Option<String> {
    const DELIM: &str = concat!("##", "idx", "##");
    if let Some((_, fai)) = fa.split_once(DELIM) {
        return Some(fai.to_string());
    }
    if fa.contains("://") && !fa.starts_with("file://") {
        if crate::remote::is_url(fa) {
            return Some(crate::remote::append_ext(fa, ".fai"));
        }
        return None;
    }
    // `hts_idx_check_local`
    let local = fa
        .strip_prefix("file://localhost")
        .filter(|s| s.starts_with('/'))
        .or_else(|| fa.strip_prefix("file://").filter(|s| s.starts_with('/')))
        .unwrap_or(fa);
    let gzi_ok = !(local.len() > 3 && local.ends_with(".gz")
        || local.len() > 5 && local.ends_with(".bgzf"))
        || Path::new(&format!("{local}.gzi")).exists();
    let fai = format!("{local}.fai");
    if std::fs::metadata(&fai).is_ok() && gzi_ok {
        return Some(fai);
    }
    if build3(fa, Some(&fai), None).is_err() {
        log_error(
            "fai_path",
            format!("Failed to build index file for reference file '{fa}'"),
        );
        return None;
    }
    Some(fai)
}

/// `fai_build3_core`: index `fn_`, writing the `.fai` (and the `.gzi` for BGZF input). The
/// default index names add `.fai` / `.gzi` to `fn_`, whatever bytes it holds.
pub fn build3(fn_: impl AsRef<Path>, fnfai: Option<&str>, fngzi: Option<&str>) -> Result<(), ()> {
    build3_named(fn_, None, fnfai, fngzi)
}

/// [`build3`] of a file whose name, as given (`name`), is not text: Windows paths hold no
/// arbitrary bytes, so messages print `name` rather than the path made from it.
pub fn build3_named(
    fn_: impl AsRef<Path>,
    name: Option<&[u8]>,
    fnfai: Option<&str>,
    fngzi: Option<&str>,
) -> Result<(), ()> {
    const F: &str = "fai_build3_core";
    let path = fn_.as_ref();
    let fn_ = path.display();
    let mut r = match ByteReader::open(path) {
        Ok(r) => r,
        Err(e) => {
            // `%s` of the name's bytes as they are.
            #[cfg(unix)]
            let shown = std::os::unix::ffi::OsStrExt::as_bytes(path.as_os_str()).to_vec();
            #[cfg(not(unix))]
            let shown = fn_.to_string().into_bytes();
            let mut m = b"Failed to open the file ".to_vec();
            m.extend_from_slice(name.unwrap_or(&shown));
            m.extend_from_slice(format!(" : {}", strerror(&e)).as_bytes());
            index::log_error_bytes(F, &m);
            return Err(());
        }
    };
    let compressed = r.kind() != FileKind::Plain;
    if r.kind() == FileKind::Bgzf {
        r.build_gzi();
    }
    let idx = match index::build_core(&mut r) {
        Ok(i) => i,
        Err(()) => {
            if r.saw_gzip() {
                log_error(
                    F,
                    "Cannot index files compressed with gzip, please use bgzip",
                );
            }
            return Err(());
        }
    };
    if r.had_error() {
        // bgzf_close() reports the earlier read error, with whatever `errno` was left from
        // before (htslib's own failed look-ups leave ENOENT; a short read sets none).
        log_error(
            F,
            format!("Error on closing {fn_} : No such file or directory"),
        );
        return Err(());
    }
    let fasta = idx.format == Some(Format::Fasta);
    let file_type = if fasta { "FASTA" } else { "FASTQ" };
    let with_suffix = |suffix: &str| {
        let mut p = path.as_os_str().to_owned();
        p.push(suffix);
        PathBuf::from(p)
    };
    let fnfai = fnfai.map_or_else(|| with_suffix(".fai"), PathBuf::from);
    let fngzi = fngzi.map_or_else(|| with_suffix(".gzi"), PathBuf::from);
    if compressed {
        // Only BGZF reaches here (gzip fails above).
        let bytes = gzi_bytes(r.built_gzi());
        if let Err(e) = write_file(&fngzi, &bytes) {
            let fngzi = fngzi.display();
            log_error(
                "bgzf_index_dump",
                format!("Error opening {fngzi} : {}", strerror(&e)),
            );
            log_error(F, format!("Failed to make bgzf index {fngzi}"));
            return Err(());
        }
    }
    drop(r);
    let mut buf = Vec::new();
    if idx.save(&mut buf, fasta).is_err() {
        return Err(());
    }
    if let Err(e) = write_file(&fnfai, &buf) {
        let fnfai = fnfai.display();
        log_error(
            F,
            format!(
                "Failed to open {file_type} index {fnfai} : {}",
                strerror(&e)
            ),
        );
        return Err(());
    }
    Ok(())
}

/// `hopen(name, "wb")` + write + close. `-` is standard output like htslib.
pub fn write_file(name: impl AsRef<Path>, data: &[u8]) -> io::Result<()> {
    let name = name.as_ref();
    if name == Path::new("-") {
        let mut o = io::stdout().lock();
        o.write_all(data)?;
        return o.flush();
    }
    let mut f = crate::io::create_file(name)?;
    f.write_all(data)?;
    f.flush()
}

/// A loaded FASTA/FASTQ with its index, ready for region retrieval.
pub struct Faidx {
    reader: ByteReader,
    pub index: Index,
}

/// Result of resolving a region string against the index.
struct Resolved {
    entry: Entry,
    beg: i64,
    end: i64,
}

/// Why a fetch produced no sequence: `htslib` reports `len == -2` for an unknown reference and
/// `-1` for any other failure.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FetchError {
    NotFound,
    Failed,
}

impl FetchError {
    /// The `hts_pos_t` length htslib reports.
    pub fn code(self) -> i64 {
        match self {
            FetchError::NotFound => -2,
            FetchError::Failed => -1,
        }
    }
}

fn open_errno_enoent(e: &io::Error) -> bool {
    // Windows reports a name it cannot hold (`>chrA.fai`) as INVALID_NAME, whose errno is ENOENT.
    e.kind() == io::ErrorKind::NotFound
        || crate::hts_log::raw_errno(e) == Some(crate::hts_log::ENOENT)
}

impl Faidx {
    /// `fai_load3_format` with `FAI_CREATE`.
    pub fn load3(
        fn_: &str,
        fnfai: Option<&str>,
        fngzi: Option<&str>,
        format: Format,
    ) -> Result<Self, ()> {
        const F: &str = "fai_load3_core";
        let file_type = if format == Format::Fasta {
            "FASTA"
        } else {
            "FASTQ"
        };
        const MAX_INDEX_BYTES: u64 = 256 << 20;
        let (fn_, explicit_fai) = match fn_.split_once("##idx##") {
            Some((f, i)) => (f, Some(i)),
            None => (fn_, None),
        };
        let fnfai = fnfai.or(explicit_fai);
        let is_remote = crate::remote::is_url(fn_);
        let fai_default = if is_remote {
            crate::remote::append_ext(fn_, ".fai")
        } else {
            format!("{fn_}.fai")
        };
        let fnfai = fnfai.unwrap_or(&fai_default);
        let gzi_default = if is_remote {
            crate::remote::append_ext(fn_, ".gzi")
        } else {
            format!("{fn_}.gzi")
        };
        let fngzi = fngzi.unwrap_or(&gzi_default);

        let mut fai_data: Option<Vec<u8>> = None;
        let mut enoent = true;
        match crate::io::read_bytes(fnfai, MAX_INDEX_BYTES) {
            Ok(d) => fai_data = Some(d),
            Err(e) => enoent = !is_remote && open_errno_enoent(&e),
        }
        let mut gzi_needed = false;
        let mut gzi_bytes_cache: Option<Vec<u8>> = None;
        if fai_data.is_some() {
            let r = match ByteReader::open(fn_) {
                Ok(r) => r,
                Err(_) => {
                    log_error(F, format!("Failed to open {file_type} file {fn_}"));
                    return Err(());
                }
            };
            if r.kind() == FileKind::Bgzf {
                match crate::io::read_bytes(fngzi, MAX_INDEX_BYTES) {
                    Ok(d) => gzi_bytes_cache = Some(d),
                    Err(e) => {
                        if is_remote || !open_errno_enoent(&e) {
                            log_error(
                                F,
                                format!(
                                    "Failed to open {file_type} index {fngzi}: {}",
                                    strerror(&e)
                                ),
                            );
                            return Err(());
                        }
                        gzi_needed = true;
                        fai_data = None;
                        enoent = true;
                    }
                }
            }
        }
        if fai_data.is_none() || gzi_needed {
            if !enoent {
                log_error(F, format!("Failed to open {file_type} index {fnfai}"));
                return Err(());
            }
            log_info(F, format!("Build {file_type} index"));
            build3(fn_, Some(fnfai), Some(fngzi))?;
            match crate::io::read_file(fnfai) {
                Ok(d) => fai_data = Some(d),
                Err(e) => {
                    log_error(
                        F,
                        format!("Failed to open {file_type} index {fnfai}: {}", strerror(&e)),
                    );
                    return Err(());
                }
            }
        }
        let data = fai_data.unwrap_or_default();
        let index = match read_fai(&data, fnfai, format) {
            Ok(i) => i,
            Err(()) => {
                log_error(F, format!("Failed to read {file_type} index {fnfai}"));
                return Err(());
            }
        };
        let mut reader = match ByteReader::open(fn_) {
            Ok(r) => r,
            Err(_) => {
                log_error(F, format!("Failed to open {file_type} file {fn_}"));
                return Err(());
            }
        };
        if reader.kind() != FileKind::Plain {
            let raw_gzi = match gzi_bytes_cache {
                Some(d) => Ok(d),
                None => crate::io::read_bytes(fngzi, MAX_INDEX_BYTES),
            };
            let loaded = raw_gzi
                .map_err(|e| {
                    log_error(
                        "bgzf_index_load",
                        format!("Error opening {fngzi} : {}", strerror(&e)),
                    );
                })
                .and_then(|d| {
                    parse_gzi(&d).map_err(|m| {
                        log_error("bgzf_index_load_hfile", format!("{m} {fngzi}"));
                    })
                });
            match loaded {
                Ok(g) => reader.set_seek_gzi(g),
                Err(()) => {
                    log_error(F, format!("Failed to load .gzi index: {fngzi}"));
                    return Err(());
                }
            }
        }
        Ok(Self { reader, index })
    }

    /// `fai_parse_region` with flags 0: returns (sequence id, beg, end), 0-based half open.
    pub fn parse_region(&self, s: &[u8]) -> Option<(usize, i64, i64)> {
        parse_region(s, &|n| self.index.id(n))
    }

    /// `fai_get_val`: resolve a region, clamping to the sequence.
    fn get_val(&self, region: &[u8]) -> Result<Resolved, FetchError> {
        let Some((id, mut beg, mut end)) = self.parse_region(region) else {
            log_warning(
                "fai_get_val",
                format!(
                    "Reference {} not found in FASTA file, returning empty sequence",
                    String::from_utf8_lossy(region)
                ),
            );
            return Err(FetchError::NotFound);
        };
        let entry = self.index.entries[id].clone();
        // C compares hts_pos_t with uint64_t: both converted to unsigned.
        if (beg as u64) >= entry.len {
            beg = entry.len as i64;
        }
        if (end as u64) >= entry.len {
            end = entry.len as i64;
        }
        if beg > end {
            beg = end;
        }
        Ok(Resolved { entry, beg, end })
    }

    /// `fai_line_length`: bases per line of the sequence in `region`, or -1.
    pub fn line_length(&self, region: &[u8]) -> i64 {
        match self.get_val(region) {
            Err(_) => -1,
            Ok(r) => {
                if r.entry.line_blen <= POS_MAX as u64 {
                    r.entry.line_blen as i64
                } else {
                    -1
                }
            }
        }
    }

    /// `fai_fetch64`.
    pub fn fetch(&mut self, region: &[u8]) -> Result<Vec<u8>, FetchError> {
        let r = self.get_val(region)?;
        self.retrieve(&r.entry, r.entry.seq_offset, r.beg, r.end)
    }

    /// `faidx_fetch_seq64`: bases `p_beg_i..=p_end_i` (0-based) of sequence `c_name`, positions
    /// adjusted as `faidx_adjust_position` does.
    pub fn fetch_seq64(
        &mut self,
        c_name: &[u8],
        mut p_beg_i: i64,
        mut p_end_i: i64,
    ) -> Result<Vec<u8>, FetchError> {
        let Some(id) = self.index.id(c_name) else {
            log_error(
                "faidx_adjust_position",
                format!(
                    "The sequence \"{}\" was not found",
                    String::from_utf8_lossy(c_name)
                ),
            );
            return Err(FetchError::NotFound);
        };
        let entry = self.index.entries[id].clone();
        let len = entry.len as i64;
        if p_end_i < p_beg_i {
            p_beg_i = p_end_i;
        }
        if p_beg_i < 0 {
            p_beg_i = 0;
        } else if entry.len <= p_beg_i as u64 {
            p_beg_i = len;
        }
        if p_end_i < 0 {
            p_end_i = 0;
        } else if entry.len <= p_end_i as u64 {
            p_end_i = len.wrapping_sub(1);
        }
        self.retrieve(&entry, entry.seq_offset, p_beg_i, p_end_i.wrapping_add(1))
    }

    /// `fai_fetchqual64`.
    pub fn fetch_qual(&mut self, region: &[u8]) -> Result<Vec<u8>, FetchError> {
        let r = self.get_val(region)?;
        self.retrieve(&r.entry, r.entry.qual_offset, r.beg, r.end)
    }

    /// `faidx_fetch_seq64(fai, name, 0, HTS_POS_MAX)`: the whole sequence called exactly `name`
    /// (no region parsing), or `None` when there is none or it cannot be read.
    pub fn fetch_seq_whole(&mut self, name: &[u8]) -> Option<Vec<u8>> {
        let entry = self.index.entries[self.index.id(name)?].clone();
        if entry.len == 0 {
            return Some(Vec::new());
        }
        self.retrieve(&entry, entry.seq_offset, 0, entry.len as i64)
            .ok()
    }

    /// `fai_retrieve`.
    fn retrieve(
        &mut self,
        val: &Entry,
        offset: u64,
        beg: i64,
        end: i64,
    ) -> Result<Vec<u8>, FetchError> {
        const F: &str = "fai_retrieve";
        let (ub, ue) = (beg as u64, end as u64);
        if ue.wrapping_sub(ub) >= u64::MAX - 2 {
            log_error(F, format!("Range {beg}..{end} too big"));
            return Err(FetchError::Failed);
        }
        if val.line_blen == 0 {
            log_error(
                F,
                format!("Invalid line length in index: {}", val.line_blen),
            );
            return Err(FetchError::Failed);
        }
        let blen = val.line_blen;
        let line_len = blen + u64::from(val.line_extra);
        let seek_to = offset
            .wrapping_add((ub / blen).wrapping_mul(line_len))
            .wrapping_add(ub % blen);
        if self.reader.useek(seek_to).is_err() {
            log_error(
                F,
                "Failed to retrieve block. (Seeking in a compressed, .gzi unindexed, file?)",
            );
            return Err(FetchError::Failed);
        }
        let total = ue.wrapping_sub(ub);
        let first_blen = blen - ub % blen;
        let fail = |short: bool| {
            log_error(
                F,
                format!(
                    "Failed to retrieve block: {}",
                    if short {
                        "unexpected end of file"
                    } else {
                        "error reading file"
                    }
                ),
            );
            Err(FetchError::Failed)
        };
        let mut tmp: Vec<u8> = Vec::new();
        let mut remaining = total;
        if remaining <= first_blen {
            if read_chunk(&mut self.reader, remaining, &mut tmp).is_none() {
                return fail(self.reader.last_error().is_none());
            }
            return Ok(tmp);
        }
        // htslib reads the first (partial) line, then whole lines while more than a line of bases
        // remains, then the rest; it keeps the first `blen` bytes of each line. Read the same
        // bytes in one go and keep the same ones, in place.
        let first_line = line_len - ub % blen;
        remaining -= first_blen;
        let middle = remaining.saturating_sub(1) / blen;
        let last = remaining - middle * blen;
        let span = middle
            .checked_mul(line_len)
            .and_then(|m| m.checked_add(first_line))
            .and_then(|m| m.checked_add(last))
            .unwrap_or(u64::MAX);
        // Most of a chromosome at once; past that the buffer grows only as data arrives.
        tmp.reserve(span.min(1 << 28) as usize);
        if read_chunk(&mut self.reader, span, &mut tmp).is_none() {
            return fail(self.reader.last_error().is_none());
        }
        let (blen, line_len) = (blen as usize, line_len as usize);
        let mut w = first_blen as usize;
        let mut r = first_line as usize;
        for _ in 0..middle {
            tmp.copy_within(r..r + blen, w);
            w += blen;
            r += line_len;
        }
        tmp.copy_within(r..r + last as usize, w);
        tmp.truncate(w + last as usize);
        Ok(tmp)
    }
}

/// Read exactly `n` bytes into `tmp`, growing it only as data arrives so a bogus length in an
/// index cannot exhaust memory.
fn read_chunk(reader: &mut ByteReader, n: u64, tmp: &mut Vec<u8>) -> Option<usize> {
    let n = usize::try_from(n).ok()?;
    tmp.clear();
    let got = reader.read_n(n, tmp);
    (got == n).then_some(got)
}

/// `hts_parse_region` with `fai_name2id` and flags 0 (thousands separators allowed).
pub fn parse_region(
    s_full: &[u8],
    name2id: &dyn Fn(&[u8]) -> Option<usize>,
) -> Option<(usize, i64, i64)> {
    // Region strings are C strings.
    let s_full = match s_full.iter().position(|&b| b == 0) {
        Some(p) => &s_full[..p],
        None => s_full,
    };
    let mut s = s_full;
    let mut quoted = 0usize;
    let colon: Option<usize>;
    if s.first() == Some(&b'{') {
        let Some(close) = s.iter().position(|&b| b == b'}') else {
            log_error(
                "hts_parse_region",
                format!("Mismatching braces in \"{}\"", String::from_utf8_lossy(s)),
            );
            return None;
        };
        colon = (s.get(close + 1) == Some(&b':')).then_some(close); // index in the shifted string
        s = &s[1..];
        quoted = 1;
    } else {
        colon = s.iter().rposition(|&b| b == b':');
    }
    let Some(colon) = colon else {
        let name = &s[..s.len().saturating_sub(quoted)];
        return name2id(name).map(|id| (id, 0, POS_MAX));
    };
    if quoted == 0
        && let Some(id) = name2id(s)
    {
        if name2id(&s[..colon]).is_some() {
            log_error(
                "hts_parse_region",
                format!(
                    "Range is ambiguous. Use {{{}}} or {{{}}}{} instead",
                    String::from_utf8_lossy(s),
                    String::from_utf8_lossy(&s[..colon]),
                    String::from_utf8_lossy(&s[colon..])
                ),
            );
            return None;
        }
        return Some((id, 0, POS_MAX));
    }
    let name = &s[..colon.saturating_sub(quoted)];
    let id = name2id(name)?;
    let coords = String::from_utf8_lossy(&s[colon + 1..]).into_owned();
    let (b, hyphen) = parse_decimal(&coords);
    let mut beg = b.wrapping_sub(1);
    let h0 = hyphen.as_bytes().first().copied();
    let mut end: i64;
    if beg < 0 {
        if beg != -1 && h0 == Some(b'-') && !coords.is_empty() {
            log_error("hts_parse_region", "Coordinates must be > 0");
            return None;
        }
        if h0.is_none_or(|c| c.is_ascii_digit() || c == b',') {
            end = if beg == -1 {
                POS_MAX
            } else {
                beg.wrapping_add(1).wrapping_neg()
            };
            beg = 0;
            return Some((id, beg, end));
        } else if beg < -1 {
            log_error(
                "hts_parse_region",
                format!("Unexpected string \"{hyphen}\" after region"),
            );
            return None;
        }
    }
    if hyphen.is_empty() {
        end = POS_MAX;
    } else if let Some(r) = hyphen.strip_prefix('-') {
        let (e, rest) = parse_decimal(r);
        if !(rest.is_empty() || rest.starts_with(',')) {
            log_error(
                "hts_parse_region",
                format!("Unexpected string \"{rest}\" after region"),
            );
            return None;
        }
        end = e;
    } else {
        log_error(
            "hts_parse_region",
            format!("Unexpected string \"{hyphen}\" after region"),
        );
        return None;
    }
    if end == 0 {
        end = POS_MAX;
    }
    if beg >= end {
        return None;
    }
    Some((id, beg, end))
}
