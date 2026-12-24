//! Regions and indexed random access (owned by the lead).
//!
//! Region strings follow htslib `hts_parse_region` (`chr`, `chr:beg-end`, `chr:beg`, `chr:beg-`,
//! commas in numbers, `{name}` for names containing `:`, `*` = unmapped, `.` = everything).

use crate::io::ByteStream;
use std::io::{self, BufReader};
#[cfg(test)]
use std::path::Path;
use std::path::PathBuf;

use noodles::csi::BinningIndex;
use noodles::sam::alignment::RecordBuf;
use noodles::{bam, bgzf, cram, csi, sam};

use crate::header::Header;
use crate::index::bgzf::Reader as BgzfReader;
use crate::io::{AlignmentReader, Format, ReaderOptions};
use crate::raw::RawRecord;

/// A parsed region. Coordinates are 1-based inclusive like the region syntax.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Region {
    /// `.`: every record.
    All,
    /// `*`: unplaced unmapped records.
    Unmapped,
    /// A reference interval; `end == None` means to the end of the reference.
    Ref {
        name: Vec<u8>,
        start: u64,
        end: Option<u64>,
    },
}

/// Why a region string could not be used.
#[derive(Debug)]
pub enum RegionError {
    /// Syntax error or unknown reference name (htslib warns and continues for these).
    Invalid(String),
}

impl std::fmt::Display for RegionError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RegionError::Invalid(s) => write!(f, "invalid region \"{s}\""),
        }
    }
}

/// htslib `HTS_POS_MAX`-style "no end".
const POS_MAX: u64 = i64::MAX as u64;

/// htslib `hts_parse_decimal` with `HTS_PARSE_THOUSANDS_SEP`: optional sign, digits with commas,
/// optional `.digits`, optional exponent or k/m/g suffix. Returns (value, rest); `rest` is the
/// original input if there were no digits.
pub fn parse_decimal(s: &str) -> (i64, &str) {
    let b = s.as_bytes();
    let mut i = 0;
    while i < b.len() && (b[i] as char).is_ascii_whitespace() {
        i += 1;
    }
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let (mut n, mut digits, mut decimals, mut e): (u64, u32, i32, i32) = (0, 0, 0, 0);
    while i < b.len() {
        if b[i].is_ascii_digit() {
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add(u64::from(b[i] - b'0'));
            i += 1;
        } else if b[i] == b',' {
            i += 1;
        } else {
            break;
        }
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            decimals += 1;
            digits += 1;
            n = n.wrapping_mul(10).wrapping_add(u64::from(b[i] - b'0'));
            i += 1;
        }
    }
    if i < b.len() {
        match b[i] {
            b'e' | b'E' => {
                i += 1;
                let mut eneg = false;
                if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
                    eneg = b[i] == b'-';
                    i += 1;
                }
                while i < b.len() && b[i].is_ascii_digit() {
                    e = e.wrapping_mul(10).wrapping_add(i32::from(b[i] - b'0'));
                    i += 1;
                }
                if eneg {
                    e = e.wrapping_neg(); // C int arithmetic wraps
                }
            }
            b'k' | b'K' => {
                e += 3;
                i += 1;
            }
            b'm' | b'M' => {
                e += 6;
                i += 1;
            }
            b'g' | b'G' => {
                e += 9;
                i += 1;
            }
            _ => {}
        }
    }
    e = e.wrapping_sub(decimals);
    while e > 0 && n != 0 {
        n = n.wrapping_mul(10);
        e -= 1;
    }
    let mut lost = 0u64;
    while e < 0 && n != 0 {
        lost = lost.wrapping_add(n % 10);
        n /= 10;
        e += 1;
    }
    if lost > 0 {
        crate::hts_log::warning(
            "hts_parse_decimal",
            format_args!("Discarding fractional part of {}", &s[..i]),
        );
    }
    // C semantics: unsigned wrap, then reinterpret as signed.
    let v = if neg {
        (n as i64).wrapping_neg()
    } else {
        n as i64
    };
    if digits == 0 { (0, s) } else { (v, &s[i..]) }
}

/// Parse a region like samtools `view` does (`sam_itr_querys` → `hts_parse_region` with
/// `HTS_PARSE_THOUSANDS_SEP`). `.` and `*` are special; names that exist whole (even with `:`) win;
/// `{name}` quoting resolves ambiguity.
pub fn parse(s: &str, header: &Header) -> Result<Region, RegionError> {
    let invalid = || RegionError::Invalid(s.to_string());
    if s == "." {
        return Ok(Region::All);
    }
    if s == "*" {
        return Ok(Region::Unmapped);
    }
    let refs = header.parsed().reference_sequences();
    let known = |name: &str| refs.contains_key(name.as_bytes());

    let (name, coords): (&str, Option<&str>) = if let Some(rest) = s.strip_prefix('{') {
        let close = rest.find('}').ok_or_else(|| {
            crate::hts_log::error(
                "hts_parse_region",
                format_args!("Mismatching braces in \"{s}\""),
            );
            invalid()
        })?;
        let name = &rest[..close];
        let after = &rest[close + 1..];
        match after.strip_prefix(':') {
            Some(c) => (name, Some(c)),
            None if after.is_empty() => (name, None),
            // htslib ignores trailing junk after `}` that isn't `:`; treat as whole name.
            None => (name, None),
        }
    } else {
        match s.rfind(':') {
            None => (s, None),
            Some(colon) => {
                if known(s) {
                    if known(&s[..colon]) {
                        crate::hts_log::error(
                            "hts_parse_region",
                            format_args!(
                                "Range is ambiguous. Use {{{s}}} or {{{}}}{} instead",
                                &s[..colon],
                                &s[colon..]
                            ),
                        );
                        return Err(invalid());
                    }
                    (s, None)
                } else {
                    (&s[..colon], Some(&s[colon + 1..]))
                }
            }
        }
    };
    if !known(name) {
        return Err(invalid());
    }
    let whole = || Region::Ref {
        name: name.as_bytes().to_vec(),
        start: 1,
        end: None,
    };
    let Some(c) = coords else { return Ok(whole()) };

    // 0-based begin, exclusive end, as in htslib.
    let (b, rest) = parse_decimal(c);
    let mut beg = b.wrapping_sub(1);
    let mut end: i64;
    if beg < 0 {
        if beg != -1 && rest.starts_with('-') && !c.is_empty() {
            crate::hts_log::error("hts_parse_region", "Coordinates must be > 0");
            return Err(invalid());
        }
        let next = rest.as_bytes().first().copied();
        if next.is_none_or(|ch| ch.is_ascii_digit() || ch == b',') {
            // chr:-100 means chr:1-100
            end = if beg == -1 {
                POS_MAX as i64
            } else {
                beg.wrapping_add(1).wrapping_neg()
            };
            beg = 0;
            return Ok(make(name, beg, end));
        } else if beg < -1 {
            unexpected(rest);
            return Err(invalid());
        }
    }
    if rest.is_empty() {
        end = POS_MAX as i64;
    } else if let Some(r) = rest.strip_prefix('-') {
        let (e, rest2) = parse_decimal(r);
        if !(rest2.is_empty() || rest2.starts_with(',')) {
            unexpected(rest2);
            return Err(invalid());
        }
        end = e;
    } else {
        unexpected(rest);
        return Err(invalid());
    }
    if end == 0 {
        end = POS_MAX as i64;
    }
    if beg >= end {
        return Err(invalid());
    }
    Ok(make(name, beg, end))
}

fn unexpected(rest: &str) {
    crate::hts_log::error(
        "hts_parse_region",
        format_args!("Unexpected string \"{rest}\" after region"),
    );
}

fn make(name: &str, beg: i64, end: i64) -> Region {
    Region::Ref {
        name: name.as_bytes().to_vec(),
        start: (beg.max(0) as u64) + 1,
        end: if end as u64 >= POS_MAX {
            None
        } else {
            Some(end as u64)
        },
    }
}

/// Reference span of a record as htslib `bam_endpos`: 0-based exclusive end; unmapped or
/// zero-length alignments count as length 1.
fn endpos(record: &RecordBuf, pos0: u64) -> u64 {
    use noodles::sam::alignment::record::cigar::op::Kind;
    let rlen: u64 = if record.flags().is_unmapped() {
        0
    } else {
        record
            .cigar()
            .as_ref()
            .iter()
            .filter(|op| {
                matches!(
                    op.kind(),
                    Kind::Match
                        | Kind::Deletion
                        | Kind::Skip
                        | Kind::SequenceMatch
                        | Kind::SequenceMismatch
                )
            })
            .map(|op| op.len() as u64)
            .sum()
    };
    pos0 + rlen.max(1)
}

fn pos0(record: &RecordBuf) -> Option<u64> {
    record.alignment_start().map(|p| usize::from(p) as u64 - 1)
}

/// htslib index lookup (`hts_idx_check_local`): `X.csi`, `X-without-ext.csi`, then `.bai` (BAM)
/// or `.crai` (CRAM) in the same two forms. `fn##idx##index` names the index explicitly.
pub fn find_index(path: &str, second: &str) -> Option<PathBuf> {
    let try_ext = |ext: &str| -> Option<PathBuf> {
        let p = PathBuf::from(format!("{path}{ext}"));
        if p.exists() {
            return Some(p);
        }
        if let Some(dot) = path.rfind('.').filter(|&i| i > 0) {
            let p = PathBuf::from(format!("{}{ext}", &path[..dot]));
            if p.exists() {
                return Some(p);
            }
        }
        None
    };
    try_ext(".csi").or_else(|| try_ext(second))
}

fn no_random_access() -> io::Error {
    io::Error::new(
        io::ErrorKind::Unsupported,
        "Random alignment retrieval only works for indexed SAM.gz, BAM or CRAM files.",
    )
}

/// Load the index bytes for `path` (explicit `index` override, else `.csi` then `second`).
/// For remote URLs, fetches directly into memory without touching the working directory.
pub fn load_index_bytes(
    path: &str,
    index: Option<&str>,
    second: &str,
    max_bytes: u64,
) -> io::Result<Vec<u8>> {
    if let Some(explicit) = index {
        return crate::io::read_bytes(explicit, max_bytes);
    }
    if crate::remote::is_url(path) {
        if path.starts_with("htsget://") {
            return Err(no_random_access());
        }
        for ext in [".csi", second] {
            let direct = crate::remote::append_ext(path, ext);
            if let Ok(raw) = crate::io::read_bytes(&direct, max_bytes) {
                return Ok(raw);
            }
            if let Some(replaced) = crate::remote::replace_ext(path, ext)
                && let Ok(raw) = crate::io::read_bytes(&replaced, max_bytes)
            {
                return Ok(raw);
            }
        }
        return Err(no_random_access());
    }
    let ip = find_index(path, second).ok_or_else(no_random_access)?;
    crate::io::read_bytes(&ip, max_bytes)
}

/// Load a CRAM `.crai` index for `path` (local or remote URL, supporting `##idx##` and explicit
/// `index`).
pub fn load_crai(path: &str, index: Option<&str>) -> io::Result<cram::crai::Index> {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    let (data_path, explicit) = match path.split_once("##idx##") {
        Some((p, i)) => (p, Some(i)),
        None => (path, index),
    };
    let raw = load_index_bytes(data_path, explicit, ".crai", MAX_INDEX_BYTES)?;
    read_crai_from_bytes(&raw)
}

/// Record reader over a BGZF file indexed by virtual offsets: BAM, or BGZF SAM (htslib indexes
/// `.sam.gz` with a BAI/CSI too).
/// `cram::crai::fs::read`, faster: the gzip text is inflated in one go and the six integer
/// columns parsed by hand. Anything the fast parser does not expect goes to noodles, so errors
/// stay the same.
const MAX_CRAI_UNCOMPRESSED: u64 = 256 << 20;

fn gunzip_crai_bounded(raw: &[u8]) -> io::Result<Vec<u8>> {
    use std::io::Read;
    let isize_ok = raw.len() >= 18
        && u64::from(u32::from_le_bytes(
            raw[raw.len() - 4..].try_into().unwrap_or([0; 4]),
        )) <= MAX_CRAI_UNCOMPRESSED;
    if isize_ok && let Some(text) = crate::index::deflate::gunzip_whole(raw) {
        if text.len() as u64 > MAX_CRAI_UNCOMPRESSED {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "uncompressed CRAI index exceeds maximum supported size",
            ));
        }
        return Ok(text);
    }
    let mut text = Vec::new();
    flate2::read::MultiGzDecoder::new(io::Cursor::new(raw))
        .take(MAX_CRAI_UNCOMPRESSED.saturating_add(1))
        .read_to_end(&mut text)?;
    if text.len() as u64 > MAX_CRAI_UNCOMPRESSED {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "uncompressed CRAI index exceeds maximum supported size",
        ));
    }
    Ok(text)
}

fn read_crai_from_bytes(raw: &[u8]) -> io::Result<cram::crai::Index> {
    let text = gunzip_crai_bounded(raw)?;
    if let Some(index) = parse_crai_text(text) {
        return Ok(index);
    }
    cram::crai::io::Reader::new(io::Cursor::new(raw)).read_index()
}

/// Whether `path` starts with the CRAM magic (`false` when it cannot be read: opening it the
/// usual way then reports the error).
fn is_cram(path: &str) -> io::Result<bool> {
    use std::io::Read;
    let mut magic = [0u8; 4];
    let Ok(mut f) = crate::io::open_stream(path) else {
        return Ok(false);
    };
    let mut got = 0;
    while got < 4 {
        match f.read(&mut magic[got..])? {
            0 => break,
            n => got += n,
        }
    }
    Ok(got == 4 && &magic == b"CRAM")
}

/// The records of an inflated `.crai`, in one pass over the bytes: lines of six tab-separated
/// unsigned decimal fields (at most 19 digits each; the first may be `-1`), an optional `\r`
/// before each line end, at most one trailing newline. `None` for anything else (noodles then
/// parses the file and reports the error). Digits are read eight bytes at a time.
fn parse_crai_text(mut text: Vec<u8>) -> Option<cram::crai::Index> {
    if text.is_empty() {
        return Some(Vec::new());
    }
    if text.last() == Some(&b'\n') {
        text.pop();
    }
    let n = text.len();
    // Eight NULs (not digits) so every 8-byte load at or before `n` is in bounds.
    text.extend_from_slice(&[0; 8]);
    let body = &text[..];
    let mut index = Vec::with_capacity(n / 24 + 1);
    let mut i = 0;
    loop {
        let mut fields = [0u64; 6];
        let mut no_tid = false;
        for (k, field) in fields.iter_mut().enumerate() {
            if k == 0 && body[i..n].starts_with(b"-1\t") {
                no_tid = true;
                i += 2;
            } else {
                let (v, digits) = crai_number(body, i)?;
                i += digits;
                *field = v;
            }
            if k < 5 {
                if i >= n || body[i] != b'\t' {
                    return None;
                }
                i += 1;
            }
        }
        if i < n && body[i] == b'\r' {
            i += 1;
        }
        let [tid, start, span, offset, landmark, slice_length] = fields;
        let tid = if no_tid {
            None
        } else {
            Some(usize::try_from(i32::try_from(tid).ok()?).ok()?)
        };
        index.push(cram::crai::Record::new(
            tid,
            noodles::core::Position::new(usize::try_from(start).ok()?),
            usize::try_from(span).ok()?,
            offset,
            landmark,
            slice_length,
        ));
        if i == n {
            return Some(index);
        }
        if body[i] != b'\n' {
            return None;
        }
        i += 1;
    }
}

/// The decimal number at `s[i..]` (1 to 19 digits, accumulated modulo 2^64) and its digit
/// count; `None` without digits or with more than 19. `s` holds at least 8 bytes past any digit
/// run, ending in a non-digit.
#[inline(always)]
fn crai_number(s: &[u8], mut i: usize) -> Option<(u64, usize)> {
    const POW10: [u64; 9] = [
        1,
        10,
        100,
        1_000,
        10_000,
        100_000,
        1_000_000,
        10_000_000,
        100_000_000,
    ];
    let at = i;
    let mut v = 0u64;
    loop {
        let (d, len) = eight_digits(s[i..i + 8].try_into().expect("8 bytes"));
        v = v.wrapping_mul(POW10[len]).wrapping_add(d);
        i += len;
        if len < 8 || i - at > 19 {
            break;
        }
    }
    let digits = i - at;
    (digits > 0 && digits <= 19).then_some((v, digits))
}

/// The leading ASCII digits of `b` (first byte first): their value and count (0 to 8).
#[inline(always)]
fn eight_digits(b: [u8; 8]) -> (u64, usize) {
    const ONES: u64 = 0x0101_0101_0101_0101;
    let x = u64::from_le_bytes(b);
    // A byte is a digit when its high nibble is 3 and adding 6 keeps it 3. A carry out of a
    // byte only reaches later bytes, past the first non-digit, so it cannot hide one.
    let hi = x & (0xf0 * ONES);
    let hi6 = x.wrapping_add(6 * ONES) & (0xf0 * ONES);
    let bad = (hi ^ (0x30 * ONES)) | (hi6 ^ (0x30 * ONES));
    // High bit of each byte that is non-zero in `bad`, without carries between bytes.
    let nz = (((bad & (0x7f * ONES)) + 0x7f * ONES) | bad) & (0x80 * ONES);
    let len = (nz.trailing_zeros() / 8) as usize;
    if len == 0 {
        return (0, 0);
    }
    // Digit values; a borrow from a non-digit byte only reaches later bytes, shifted out here,
    // which leaves the digits right-aligned behind leading zeros.
    let t = x.wrapping_sub(0x30 * ONES) << (8 * (8 - len));
    let t = t.wrapping_mul(10).wrapping_add(t >> 8);
    let mask = 0x0000_00ff_0000_00ff;
    let v = ((t & mask)
        .wrapping_mul(100 + (1_000_000 << 32))
        .wrapping_add(((t >> 16) & mask).wrapping_mul(1 + (10_000 << 32))))
        >> 32;
    (v, len)
}

/// The BGZF reader for region queries: inflating on `opts.threads` workers when threads are on
/// (each seek restarts the read-ahead at the new offset, so records and errors are unchanged).
fn bgzf_reader(path: &str, opts: &ReaderOptions) -> io::Result<BgzfReader<BufReader<ByteStream>>> {
    let f = BufReader::new(crate::io::open_stream(path)?);
    Ok(BgzfReader::with_threads(f, opts.threads.min(64) as i32))
}

enum BgzfRecords {
    /// The reader, and scratch space for raw records.
    Bam(bam::io::Reader<BgzfReader<BufReader<ByteStream>>>, Vec<u8>),
    SamGz(sam::io::Reader<BgzfReader<BufReader<ByteStream>>>),
}

impl BgzfRecords {
    fn seek(&mut self, pos: bgzf::VirtualPosition) -> io::Result<()> {
        match self {
            Self::Bam(r, _) => r.get_mut().seek_virtual(u64::from(pos)),
            Self::SamGz(r) => r.get_mut().seek_virtual(u64::from(pos)),
        }
    }

    fn virtual_position(&self) -> bgzf::VirtualPosition {
        match self {
            Self::Bam(r, _) => bgzf::VirtualPosition::from(r.get_ref().tell()),
            Self::SamGz(r) => bgzf::VirtualPosition::from(r.get_ref().tell()),
        }
    }

    fn read_record_buf(
        &mut self,
        header: &sam::Header,
        record: &mut RecordBuf,
    ) -> io::Result<usize> {
        match self {
            Self::Bam(r, raw) => {
                let n_targets = header.reference_sequences().len() as i32;
                let got = crate::raw::next_record_buf(r.get_mut(), n_targets, raw, record)?;
                // The caller only tests for 0 (EOF).
                Ok(usize::from(got))
            }
            Self::SamGz(r) => {
                let n = r.read_record_buf(header, record)?;
                if n != 0 {
                    crate::io::normalize_sam_sequence(record);
                }
                Ok(n)
            }
        }
    }
}

/// Percent-encode an htsget query parameter value (RFC 3986 unreserved characters pass through).
fn encode_htsget_param(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for b in s.bytes() {
        if b.is_ascii_alphanumeric() || matches!(b, b'-' | b'_' | b'.' | b'~') {
            out.push(b as char);
        } else {
            out.push_str(&format!("%{b:02X}"));
        }
    }
    out
}

/// Rewrite an `htsget://` URL's query parameters, dropping any existing `referenceName`, `start`,
/// `end`, or `class` keys while preserving other parameters (e.g. `format=BAM`).
fn rewrite_htsget_query(base: &str, extra: &[(&str, String)]) -> String {
    let (without_frag, frag) = match base.split_once('#') {
        Some((b, f)) => (b, Some(f)),
        None => (base, None),
    };
    let (stem, existing) = match without_frag.split_once('?') {
        Some((s, q)) => (s, Some(q)),
        None => (without_frag, None),
    };
    let mut parts: Vec<String> = Vec::new();
    if let Some(q) = existing {
        for pair in q.split('&').filter(|p| !p.is_empty()) {
            let key = pair.split_once('=').map_or(pair, |(k, _)| k);
            if !matches!(key, "referenceName" | "start" | "end" | "class") {
                parts.push(pair.to_string());
            }
        }
    }
    for (k, v) in extra {
        parts.push(format!("{k}={}", encode_htsget_param(v)));
    }
    let mut out = stem.to_string();
    if !parts.is_empty() {
        out.push('?');
        out.push_str(&parts.join("&"));
    }
    if let Some(f) = frag {
        out.push('#');
        out.push_str(f);
    }
    out
}

/// Build an `htsget://` URL requesting only the header (`class=header`).
pub fn htsget_header_url(base: &str) -> String {
    rewrite_htsget_query(base, &[("class", "header".to_string())])
}

/// Build an `htsget://` URL requesting a GA4GH 0-based half-open region (`referenceName`, `start`,
/// optional `end`).
pub fn htsget_region_url(
    base: &str,
    reference_name: &str,
    start_0: Option<u64>,
    end_0: Option<u64>,
) -> String {
    let mut extra = vec![("referenceName", reference_name.to_string())];
    if let Some(s) = start_0 {
        extra.push(("start", s.to_string()));
    }
    if let Some(e) = end_0 {
        extra.push(("end", e.to_string()));
    }
    rewrite_htsget_query(base, &extra)
}

enum Kind {
    Bam {
        reader: Box<BgzfRecords>,
        index: Box<BamIndex>,
    },
    Cram {
        reader: cram::io::Reader<ByteStream>,
        index: cram::crai::Index,
        /// htslib's name prefix for records stored without a name.
        prefix: Vec<u8>,
    },
    #[cfg_attr(not(feature = "remote"), allow(dead_code))]
    Htsget,
}

/// Indexed reader for BAM and BGZF SAM (BAI/CSI) and CRAM (CRAI).
pub struct IndexedReader {
    path: String,
    opts: ReaderOptions,
    kind: Kind,
    /// The header, when opening already read it (CRAM), for the first [`Self::read_header`].
    header: Option<Header>,
    /// CRAM: generate `MD`/`NM` on decode (htslib `CRAM_OPT_DECODE_MD`).
    cram_md: bool,
    /// CRAM: skip slice reference MD5 validation (htslib `CRAM_OPT_IGNORE_MD5`).
    cram_ignore_md5: bool,
    /// Explicit CRAM generated-read-name prefix override (`--input-fmt-option name_prefix=...`).
    cram_prefix_override: Option<Vec<u8>>,
    /// `--input-fmt-option filter=` ([`Self::set_filter`]).
    filter: Option<crate::filter::RecordFilter>,
}

/// Interval of one region on one reference, 0-based half-open.
#[derive(Clone, Copy, Debug)]
struct Span {
    tid: usize,
    beg: u64,
    end: u64,
}

impl IndexedReader {
    /// The `.crai` index of a CRAM input (for callers that decode containers themselves).
    pub fn cram_index(&self) -> Option<&cram::crai::Index> {
        match &self.kind {
            Kind::Cram { index, .. } => Some(index),
            _ => None,
        }
    }

    /// For each reference `0..n`, whether the loaded index has no data for it (O(1) per contig).
    pub fn empty_refs(&self, n: usize) -> Vec<bool> {
        match &self.kind {
            Kind::Cram { index, .. } => {
                let mut has = vec![false; n];
                for r in index {
                    if let Some(t) = r.reference_sequence_id()
                        && t < n
                    {
                        has[t] = true;
                    }
                }
                has.into_iter().map(|x| !x).collect()
            }
            Kind::Bam { index, .. } => index.empty_refs(n),
            Kind::Htsget => vec![false; n],
        }
    }

    /// Open `path` with its index (`index` overrides the default lookup, for `-X`; a
    /// `path##idx##index` name works too). Errors with htslib's message when the input has no
    /// usable index.
    pub fn open(path: &str, index: Option<&str>, opts: &ReaderOptions) -> io::Result<Self> {
        Self::open_with_header(path, index, opts, None)
    }

    /// [`Self::open`] for a caller that already read the file's header: a CRAM header is then
    /// not read (or parsed) a second time.
    pub fn open_with_header(
        path: &str,
        index: Option<&str>,
        opts: &ReaderOptions,
        known: Option<&Header>,
    ) -> io::Result<Self> {
        let (path, index) = match path.split_once("##idx##") {
            Some((p, i)) => (p, Some(i.to_string())),
            None => (path, index.map(str::to_string)),
        };
        if path.starts_with("htsget://") {
            #[cfg(not(feature = "remote"))]
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("htsget URLs require the `remote` Cargo feature: {path}"),
            ));
            #[cfg(feature = "remote")]
            return Ok(Self {
                path: path.to_string(),
                opts: opts.clone(),
                kind: Kind::Htsget,
                header: known.cloned(),
                cram_md: true,
                cram_ignore_md5: false,
                cram_prefix_override: None,
                filter: None,
            });
        }
        // The format only: CRAM by its magic (opening a CRAM reader sets up the reference).
        let format = if path != crate::io::STDIO && is_cram(path)? {
            Format::Cram
        } else {
            AlignmentReader::open(path, opts)?.format()
        };
        const MAX_INDEX_BYTES: u64 = 256 << 20;
        let mut header = None;
        let kind = match format {
            Format::Bam => {
                let raw = load_index_bytes(path, index.as_deref(), ".bai", MAX_INDEX_BYTES)?;
                let index = Box::new(parse_bam_index(&raw, MAX_INDEX_BYTES)?);
                let mut reader = bam::io::Reader::from(bgzf_reader(path, opts)?);
                reader.read_header()?;
                Kind::Bam {
                    reader: Box::new(BgzfRecords::Bam(reader, Vec::new())),
                    index,
                }
            }
            Format::SamGz => {
                let raw = load_index_bytes(path, index.as_deref(), ".bai", MAX_INDEX_BYTES)?;
                let index = Box::new(parse_bam_index(&raw, MAX_INDEX_BYTES)?);
                let mut reader = sam::io::Reader::new(bgzf_reader(path, opts)?);
                reader.read_header()?;
                Kind::Bam {
                    reader: Box::new(BgzfRecords::SamGz(reader)),
                    index,
                }
            }
            Format::Cram => {
                let raw = load_index_bytes(path, index.as_deref(), ".crai", MAX_INDEX_BYTES)?;
                let index = read_crai_from_bytes(&raw)?;
                let (repo, refs) = crate::cram_ref::repository(opts.reference.as_deref())?;
                let refs = refs.shared(opts.shared_reference);
                let stream = crate::io::open_stream(path)?;
                let mut reader = cram::io::reader::Builder::default()
                    .set_reference_sequence_repository(repo)
                    .build_from_reader(stream);
                reader.set_minimal_decoding(opts.minimal);
                // Queries seek by the index, so the header container is only read when the
                // caller has no header yet (then `read_header` hands it out).
                match known {
                    Some(h) => {
                        // The version still sets the container framing (CRAM 2.x).
                        reader.read_file_definition()?;
                        refs.set(h.parsed())
                    }
                    None => {
                        let parsed = crate::io::read_cram_header(&mut reader)?;
                        refs.set(parsed.parsed());
                        header = Some(refs.sanitise(parsed)?);
                    }
                }
                Kind::Cram {
                    reader,
                    index,
                    prefix: crate::raw::cram::name_prefix(path),
                }
            }
            Format::Sam | Format::Fastq | Format::Fasta => return Err(no_random_access()),
        };
        Ok(Self {
            path: path.to_string(),
            opts: opts.clone(),
            kind,
            header,
            cram_md: true,
            cram_ignore_md5: false,
            cram_prefix_override: None,
            filter: None,
        })
    }

    /// htslib `CRAM_OPT_DECODE_MD` off: CRAM records come without generated `MD`/`NM` tags.
    pub fn set_decode_md(&mut self, on: bool) {
        self.cram_md = on;
    }

    /// Skip CRAM slice reference MD5 validation (`--input-fmt-option ignore_md5=1`).
    pub fn set_ignore_md5(&mut self, on: bool) {
        self.cram_ignore_md5 = on;
        if let Kind::Cram { reader, .. } = &mut self.kind {
            reader.set_ignore_md5(on);
        }
    }

    /// Override CRAM generated read-name prefix (`--input-fmt-option name_prefix=...`).
    pub fn set_raw_name_prefix(&mut self, prefix: &[u8]) {
        let p = prefix[..prefix.len().min(254 - 21)].to_vec();
        if let Kind::Cram { prefix: cur, .. } = &mut self.kind {
            *cur = p.clone();
        }
        self.cram_prefix_override = Some(p);
    }

    /// Apply `--input-fmt-option filter=` to every query, as `sam_itr_next` does: rejected
    /// records are skipped, an evaluation error fails the query. On BAM and BGZF SAM the
    /// iterator's reads go through `sam_read1`'s filter loop, so every record read from the
    /// index chunks is evaluated (those before the region and the one that ends it too), and a
    /// record the filter rejects does not end the query. A CRAM decoder skips the records
    /// outside its range first; under `-M` that range spans the reference's regions, so the
    /// records between them are evaluated too.
    pub fn set_filter(&mut self, filter: Option<crate::filter::RecordFilter>) {
        self.filter = filter;
    }

    pub fn read_header(&mut self) -> io::Result<Header> {
        match self.header.take() {
            Some(h) => Ok(h),
            None => {
                if matches!(self.kind, Kind::Htsget) {
                    let hdr_url = htsget_header_url(&self.path);
                    if let Ok(mut r) = AlignmentReader::open_quiet(&hdr_url, &self.opts)
                        && let Ok(h) = r.read_header()
                    {
                        return Ok(h);
                    }
                }
                AlignmentReader::open(&self.path, &self.opts)?.read_header()
            }
        }
    }

    fn span(header: &Header, region: &Region) -> Option<Span> {
        match region {
            Region::Ref { name, start, end } => {
                let tid = header
                    .parsed()
                    .reference_sequences()
                    .get_index_of(name.as_slice())?;
                Some(Span {
                    tid,
                    beg: start - 1,
                    end: end.unwrap_or(POS_MAX),
                })
            }
            _ => None,
        }
    }

    /// Visit records overlapping `region` (one region, like `sam_itr_querys`), in file order.
    #[inline]
    pub fn query<F>(&mut self, header: &Header, region: &Region, mut f: F) -> io::Result<()>
    where
        F: FnMut(&RecordBuf) -> io::Result<bool>,
    {
        self.query_dyn(header, region, &mut f)
    }

    fn query_dyn(
        &mut self,
        header: &Header,
        region: &Region,
        f: &mut dyn FnMut(&RecordBuf) -> io::Result<bool>,
    ) -> io::Result<()> {
        let filter = self.filter.clone();
        let mut g = |r: &RecordBuf| match &filter {
            Some(flt) if !flt.keep_buf(r)? => Ok(true),
            _ => f(r),
        };
        match region {
            Region::All => self.scan(header, &mut g),
            Region::Unmapped => self.unmapped(header, &mut g).map(|_| ()),
            Region::Ref { .. } => {
                let Some(span) = Self::span(header, region) else {
                    return Ok(());
                };
                // The query evaluates the filter itself.
                self.spans(header, &[span], f).map(|_| ())
            }
        }
    }

    /// `-M` semantics (`sam_itr_regarray`): regions merged, each record visited once, in file
    /// order; `*` adds the unplaced unmapped records at the end; `.` means everything.
    #[inline]
    pub fn query_multi<F>(
        &mut self,
        header: &Header,
        regions: &[Region],
        mut f: F,
    ) -> io::Result<()>
    where
        F: FnMut(&RecordBuf) -> io::Result<bool>,
    {
        self.query_multi_dyn(header, regions, &mut f)
    }

    fn query_multi_dyn(
        &mut self,
        header: &Header,
        regions: &[Region],
        f: &mut dyn FnMut(&RecordBuf) -> io::Result<bool>,
    ) -> io::Result<()> {
        if regions.contains(&Region::All) {
            return self.query_dyn(header, &Region::All, f);
        }
        let filter = self.filter.clone();
        let mut spans: Vec<Span> = regions
            .iter()
            .filter_map(|r| Self::span(header, r))
            .collect();
        spans.sort_by_key(|s| (s.tid, s.beg, s.end));
        let mut merged: Vec<Span> = Vec::new();
        for s in spans {
            match merged.last_mut() {
                Some(m) if m.tid == s.tid && s.beg <= m.end => m.end = m.end.max(s.end),
                _ => merged.push(s),
            }
        }
        // The query evaluates the filter itself.
        if !self.spans(header, &merged, f)? {
            return Ok(());
        }
        if regions.contains(&Region::Unmapped) {
            let mut g = |r: &RecordBuf| match &filter {
                Some(flt) if !flt.keep_buf(r)? => Ok(true),
                _ => f(r),
            };
            self.unmapped(header, &mut g)?;
        }
        Ok(())
    }

    /// [`Self::query`] for BAM input with raw records (see [`crate::raw`]); `Ok(false)` when the
    /// input is not BAM (use [`Self::query`] then).
    #[inline]
    pub fn query_raw<F>(&mut self, header: &Header, region: &Region, mut f: F) -> io::Result<bool>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        self.query_raw_dyn(header, region, &mut f)
    }

    fn query_raw_dyn(
        &mut self,
        header: &Header,
        region: &Region,
        f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
    ) -> io::Result<bool> {
        if !self.is_raw() {
            return Ok(false);
        }
        let filter = self.filter.clone();
        let mut g = |r: &[u8]| match &filter {
            Some(flt) if !flt.keep_raw(r)? => Ok(true),
            _ => f(r),
        };
        match region {
            Region::All => self.scan_raw(header, &mut g).map(|_| ())?,
            Region::Unmapped => self.unmapped_raw(header, &mut g).map(|_| ())?,
            Region::Ref { .. } => {
                if let Some(span) = Self::span(header, region) {
                    // The query evaluates the filter itself.
                    self.spans_raw(header, &[span], f)?;
                }
            }
        }
        Ok(true)
    }

    /// [`Self::query_multi`] for BAM input with raw records; `Ok(false)` when not BAM.
    #[inline]
    pub fn query_multi_raw<F>(
        &mut self,
        header: &Header,
        regions: &[Region],
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        self.query_multi_raw_dyn(header, regions, &mut f)
    }

    fn query_multi_raw_dyn(
        &mut self,
        header: &Header,
        regions: &[Region],
        f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
    ) -> io::Result<bool> {
        if !self.is_raw() {
            return Ok(false);
        }
        if regions.contains(&Region::All) {
            return self.query_raw_dyn(header, &Region::All, f);
        }
        let filter = self.filter.clone();
        let merged = merge_spans(
            regions
                .iter()
                .filter_map(|r| Self::span(header, r))
                .collect(),
        );
        // The query evaluates the filter itself.
        if self.spans_raw(header, &merged, f)? && regions.contains(&Region::Unmapped) {
            let mut g = |r: &[u8]| match &filter {
                Some(flt) if !flt.keep_raw(r)? => Ok(true),
                _ => f(r),
            };
            self.unmapped_raw(header, &mut g)?;
        }
        Ok(true)
    }

    /// Whether the raw-record queries work: BAM (BAI/CSI) or CRAM input.
    fn is_raw(&self) -> bool {
        self.is_bam() || matches!(self.kind, Kind::Cram { .. })
    }

    /// Whether htslib's `sam_itr_querys(idx, h, "*")` returns NULL: `hts_itr_off` finds no
    /// reference with a metadata pseudo-bin and the index counts no unplaced reads (an index of
    /// a file without records). BAI/CSI only.
    pub fn unmapped_query_fails(&self) -> bool {
        match &self.kind {
            Kind::Bam { index, .. } => {
                index.reference_sequences().all(|r| r.metadata().is_none())
                    && index.unplaced_unmapped_record_count().unwrap_or(0) == 0
            }
            Kind::Cram { .. } | Kind::Htsget => false,
        }
    }

    fn is_bam(&self) -> bool {
        matches!(&self.kind, Kind::Bam { reader, .. } if matches!(**reader, BgzfRecords::Bam(..)))
    }

    fn bam_parts(&mut self) -> (&mut BgzfReader<BufReader<ByteStream>>, &BamIndex) {
        match &mut self.kind {
            Kind::Bam { reader, index } => match &mut **reader {
                BgzfRecords::Bam(r, _) => (r.get_mut(), &**index),
                BgzfRecords::SamGz(_) => unreachable!("checked by is_bam"),
            },
            Kind::Cram { .. } | Kind::Htsget => unreachable!("checked by is_bam"),
        }
    }

    /// Raw version of [`Self::spans`]: on BAM, htslib's chunk walk ([`walk_chunks`]) over raw
    /// records; on CRAM, [`cram_spans_raw`].
    fn spans_raw(
        &mut self,
        header: &Header,
        spans: &[Span],
        f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
    ) -> io::Result<bool> {
        let filter = self.filter.clone();
        if let Kind::Cram {
            reader,
            index,
            prefix,
        } = &mut self.kind
        {
            if self.opts.threads > 0 {
                return cram_spans_raw_threaded(
                    reader,
                    index,
                    prefix,
                    self.opts.minimal,
                    self.cram_md,
                    self.opts.threads,
                    header,
                    spans,
                    filter.as_ref(),
                    f,
                );
            }
            return cram_spans_raw(
                reader,
                index,
                prefix,
                self.opts.minimal,
                self.cram_md,
                header,
                spans,
                filter.as_ref(),
                f,
            );
        }
        let n_targets = header.parsed().reference_sequences().len() as i32;
        let (reader, index) = self.bam_parts();
        let chunks = bam_chunks(index, spans)?;
        let mut src = RawChunkSrc {
            reader,
            rec: Vec::new(),
            n_targets,
            filter: filter.as_ref(),
        };
        walk_chunks(&mut src, &chunks, spans, |s| f(&s.rec))
    }

    /// Every record from the start of the file, raw.
    fn scan_raw(
        &mut self,
        header: &Header,
        f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
    ) -> io::Result<bool> {
        let n_targets = header.parsed().reference_sequences().len() as i32;
        let mut reader = AlignmentReader::open(&self.path, &self.opts)?;
        reader.set_decode_md(self.cram_md);
        reader.set_ignore_md5(self.cram_ignore_md5);
        if let Some(p) = &self.cram_prefix_override {
            reader.set_raw_name_prefix(p);
        }
        reader.read_header()?;
        if let Some(done) = reader.for_each_raw_cram_dyn(header.parsed(), f)? {
            return Ok(done);
        }
        let stream = reader
            .bam_stream()
            .ok_or_else(|| io::Error::other("not BAM"))?;
        let mut rec = Vec::new();
        while crate::raw::next_record(stream, n_targets, &mut rec)? {
            if !f(&rec)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Unplaced unmapped records (`*`), raw.
    fn unmapped_raw(
        &mut self,
        header: &Header,
        f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
    ) -> io::Result<bool> {
        if !self.is_bam() {
            // CRAM: no index entry for the unplaced records; scan (as `unmapped` does).
            return self.scan_raw(header, &mut |r: &[u8]| {
                if r.tid() < 0 { f(r) } else { Ok(true) }
            });
        }
        let n_targets = header.parsed().reference_sequences().len() as i32;
        let (reader, index) = self.bam_parts();
        match index.last_first_record_start_position() {
            Some(pos) => {
                reader.seek_virtual(u64::from(pos))?;
                let mut rec = Vec::new();
                while crate::raw::next_record(reader, n_targets, &mut rec)? {
                    if rec.tid() < 0 && !f(&rec)? {
                        return Ok(false);
                    }
                }
                Ok(true)
            }
            None => self.scan_raw(header, &mut |r: &[u8]| {
                if r.tid() < 0 { f(r) } else { Ok(true) }
            }),
        }
    }

    /// Records overlapping any of `spans` (sorted, merged), each once, in file order.
    /// Returns false if `f` asked to stop.
    fn spans(
        &mut self,
        header: &Header,
        spans: &[Span],
        f: &mut dyn FnMut(&RecordBuf) -> io::Result<bool>,
    ) -> io::Result<bool> {
        let overlaps = |rec: &RecordBuf, tid: usize, beg: u64, end: u64| -> bool {
            rec.reference_sequence_id() == Some(tid)
                && pos0(rec).is_some_and(|p| p < end && endpos(rec, p) > beg)
        };
        let filter = self.filter.clone();
        match &mut self.kind {
            Kind::Bam { reader, index } if filter.is_some() => {
                // Which records the filter sees depends on how the iterator walks the chunks.
                let chunks = bam_chunks(index, spans)?;
                let mut src = BufChunkSrc {
                    reader,
                    header: header.parsed(),
                    record: RecordBuf::default(),
                    filter: filter.as_ref(),
                };
                walk_chunks(&mut src, &chunks, spans, |s| f(&s.record))
            }
            Kind::Bam { reader, index } => {
                // Gather chunks for every span, merge overlapping chunks, read each record once.
                let mut chunks = Vec::new();
                for s in spans {
                    // htslib clamps to the index's addressable range (`reg2bins`); a start past
                    // it finds nothing. noodles rejects such bounds instead.
                    let shift = u32::from(index.min_shift())
                        .saturating_add(3u32.saturating_mul(u32::from(index.depth())));
                    let max = if shift >= 63 { POS_MAX } else { 1u64 << shift };
                    if s.beg >= max {
                        continue;
                    }
                    let end = if s.end >= POS_MAX {
                        s.end
                    } else {
                        s.end.min(max)
                    };
                    chunks.extend(index.query(s.tid, interval(s.beg, end)?)?);
                }
                chunks.sort_by_key(|c| c.start());
                let mut merged: Vec<(bgzf::VirtualPosition, bgzf::VirtualPosition)> = Vec::new();
                for c in chunks {
                    match merged.last_mut() {
                        Some(m) if c.start() <= m.1 => m.1 = m.1.max(c.end()),
                        _ => merged.push((c.start(), c.end())),
                    }
                }
                let max_tid = spans.iter().map(|s| s.tid).max();
                let mut record = RecordBuf::default();
                for (start, end) in merged {
                    reader.seek(start)?;
                    while reader.virtual_position() < end {
                        if reader.read_record_buf(header.parsed(), &mut record)? == 0 {
                            break;
                        }
                        let (Some(tid), Some(p)) = (record.reference_sequence_id(), pos0(&record))
                        else {
                            continue;
                        };
                        // Past everything requested on the last reference: stop (htslib breaks).
                        if Some(tid) > max_tid {
                            break;
                        }
                        let hit = spans.iter().any(|s| overlaps(&record, s.tid, s.beg, s.end));
                        if hit && !f(&record)? {
                            return Ok(false);
                        }
                        let _ = p;
                    }
                }
                Ok(true)
            }
            Kind::Cram {
                reader,
                index,
                prefix,
            } => {
                let mut conv =
                    crate::raw::cram::CramRaw::new(header.parsed(), self.opts.minimal, prefix);
                if !self.cram_md {
                    conv = conv.without_md_nm();
                }
                let mut record = RecordBuf::default();
                // Per reference: one query over [min beg, max end), filtered to the spans.
                let mut i = 0;
                while i < spans.len() {
                    let tid = spans[i].tid;
                    let mut j = i;
                    while j < spans.len() && spans[j].tid == tid {
                        j += 1;
                    }
                    let group = &spans[i..j];
                    let (beg, end) = (
                        group[0].beg,
                        group.iter().map(|s| s.end).max().unwrap_or(POS_MAX),
                    );
                    let name = header
                        .parsed()
                        .reference_sequences()
                        .get_index(tid)
                        .map(|(n, _)| n.clone())
                        .ok_or_else(|| io::Error::other("bad reference id"))?;
                    let region = noodles::core::Region::new(name.to_vec(), interval(beg, end)?);
                    let query = reader.query(header.parsed(), index, &region)?;
                    // The raw records (htslib's decode fix-ups applied), decoded.
                    let mut stopped = false;
                    query.for_each_record(|rec| {
                        let raw = conv.encode(rec)?;
                        // The decoder's range is the group's: the filter sees every record in it.
                        if let Some(flt) = &filter
                            && raw.tid() >= 0
                            && raw.pos() >= 0
                            && !flt.keep_raw(raw)?
                        {
                            return Ok(true);
                        }
                        crate::raw::cram::decode_buf(raw, &mut record)?;
                        if group.iter().any(|s| overlaps(&record, s.tid, s.beg, s.end))
                            && !f(&record)?
                        {
                            stopped = true;
                            return Ok(false);
                        }
                        Ok(true)
                    })?;
                    if stopped {
                        return Ok(false);
                    }
                    i = j;
                }
                Ok(true)
            }
            Kind::Htsget => {
                for (k, s) in spans.iter().enumerate() {
                    let (name, ref_len) = header
                        .parsed()
                        .reference_sequences()
                        .get_index(s.tid)
                        .map(|(n, m)| {
                            (
                                String::from_utf8_lossy(n).into_owned(),
                                usize::from(m.length()) as u64,
                            )
                        })
                        .ok_or_else(|| io::Error::other("bad reference id"))?;
                    if s.beg >= ref_len {
                        continue;
                    }
                    let end = (s.end < POS_MAX).then_some(s.end.min(ref_len));
                    let url = htsget_region_url(&self.path, &name, Some(s.beg), end);
                    let mut r = AlignmentReader::open(&url, &self.opts)?;
                    r.set_decode_md(self.cram_md);
                    r.set_ignore_md5(self.cram_ignore_md5);
                    if let Some(p) = &self.cram_prefix_override {
                        r.set_raw_name_prefix(p);
                    }
                    let _ = r.read_header()?;
                    let mut stopped = false;
                    r.for_each_record_dyn(header.parsed(), &mut |rec| {
                        if let Some(flt) = &filter
                            && !flt.keep_buf(rec)?
                        {
                            return Ok(true);
                        }
                        if overlaps(rec, s.tid, s.beg, s.end)
                            && !spans[..k]
                                .iter()
                                .any(|p| overlaps(rec, p.tid, p.beg, p.end))
                            && !f(rec)?
                        {
                            stopped = true;
                            return Ok(false);
                        }
                        Ok(true)
                    })?;
                    if stopped {
                        return Ok(false);
                    }
                }
                Ok(true)
            }
        }
    }

    /// Unplaced unmapped records (`*`), from the last mapped record's block to EOF.
    /// Every record from the start of the file (no index).
    fn scan(
        &self,
        header: &Header,
        f: &mut dyn FnMut(&RecordBuf) -> io::Result<bool>,
    ) -> io::Result<()> {
        let mut reader = AlignmentReader::open(&self.path, &self.opts)?;
        reader.set_decode_md(self.cram_md);
        reader.set_ignore_md5(self.cram_ignore_md5);
        if let Some(p) = &self.cram_prefix_override {
            reader.set_raw_name_prefix(p);
        }
        reader.read_header()?;
        reader.for_each_record_dyn(header.parsed(), f)
    }

    fn unmapped(
        &mut self,
        header: &Header,
        f: &mut dyn FnMut(&RecordBuf) -> io::Result<bool>,
    ) -> io::Result<bool> {
        match &mut self.kind {
            Kind::Bam { reader, index } => {
                let mut record = RecordBuf::default();
                if let Some(pos) = index.last_first_record_start_position() {
                    reader.seek(pos)?;
                    while reader.read_record_buf(header.parsed(), &mut record)? != 0 {
                        if record.reference_sequence_id().is_none() && !f(&record)? {
                            return Ok(false);
                        }
                    }
                    Ok(true)
                } else {
                    let mut stop = false;
                    self.scan(header, &mut |r| {
                        if r.reference_sequence_id().is_none() && !f(r)? {
                            stop = true;
                            return Ok(false);
                        }
                        Ok(true)
                    })?;
                    Ok(!stop)
                }
            }
            Kind::Cram { .. } => {
                let mut stop = false;
                self.scan(header, &mut |r| {
                    if r.reference_sequence_id().is_none() && !f(r)? {
                        stop = true;
                        return Ok(false);
                    }
                    Ok(true)
                })?;
                Ok(!stop)
            }
            Kind::Htsget => {
                let url = htsget_region_url(&self.path, "*", None, None);
                let mut reader = AlignmentReader::open(&url, &self.opts)?;
                reader.set_decode_md(self.cram_md);
                reader.set_ignore_md5(self.cram_ignore_md5);
                if let Some(p) = &self.cram_prefix_override {
                    reader.set_raw_name_prefix(p);
                }
                let _ = reader.read_header()?;
                let mut stop = false;
                reader.for_each_record_dyn(header.parsed(), &mut |r| {
                    if r.reference_sequence_id().is_none() && !f(r)? {
                        stop = true;
                        return Ok(false);
                    }
                    Ok(true)
                })?;
                Ok(!stop)
            }
        }
    }
}

/// A BGZF record stream for [`walk_chunks`]: BAM or BGZF SAM, with the input filter.
trait ChunkSrc {
    fn seek(&mut self, off: u64) -> io::Result<()>;
    fn tell(&self) -> u64;
    /// The next record the filter keeps, as `sam_read1` loops: the records it rejects are read
    /// (and evaluated) whatever the chunk bounds, and the iterator never sees them.
    /// `(tid, pos)` of the record now held; `None` at the end of the file.
    fn next(&mut self) -> io::Result<Option<(i64, i64)>>;
    /// `bam_endpos` of the record held.
    fn endpos(&self) -> u64;
}

/// Raw BAM records ([`crate::raw::next_record`]).
struct RawChunkSrc<'a> {
    reader: &'a mut BgzfReader<BufReader<ByteStream>>,
    rec: Vec<u8>,
    n_targets: i32,
    filter: Option<&'a crate::filter::RecordFilter>,
}

impl ChunkSrc for RawChunkSrc<'_> {
    fn seek(&mut self, off: u64) -> io::Result<()> {
        self.reader.seek_virtual(off)
    }

    fn tell(&self) -> u64 {
        self.reader.tell()
    }

    fn next(&mut self) -> io::Result<Option<(i64, i64)>> {
        loop {
            if !crate::raw::next_record(self.reader, self.n_targets, &mut self.rec)? {
                return Ok(None);
            }
            match self.filter {
                Some(flt) if !flt.keep_raw(&self.rec)? => {}
                _ => return Ok(Some((i64::from(self.rec.tid()), i64::from(self.rec.pos())))),
            }
        }
    }

    fn endpos(&self) -> u64 {
        crate::raw::endpos(&self.rec) as u64
    }
}

/// Decoded BAM or BGZF SAM records ([`BgzfRecords`]).
struct BufChunkSrc<'a> {
    reader: &'a mut BgzfRecords,
    header: &'a sam::Header,
    record: RecordBuf,
    filter: Option<&'a crate::filter::RecordFilter>,
}

impl ChunkSrc for BufChunkSrc<'_> {
    fn seek(&mut self, off: u64) -> io::Result<()> {
        self.reader.seek(bgzf::VirtualPosition::from(off))
    }

    fn tell(&self) -> u64 {
        u64::from(self.reader.virtual_position())
    }

    fn next(&mut self) -> io::Result<Option<(i64, i64)>> {
        loop {
            if self.reader.read_record_buf(self.header, &mut self.record)? == 0 {
                return Ok(None);
            }
            if let Some(flt) = self.filter {
                let keep = match &*self.reader {
                    BgzfRecords::Bam(_, raw) => flt.keep_raw(raw)?,
                    BgzfRecords::SamGz(_) => flt.keep_buf(&self.record)?,
                };
                if !keep {
                    continue;
                }
            }
            let tid = self.record.reference_sequence_id().map_or(-1, |t| t as i64);
            return Ok(Some((tid, pos0(&self.record).map_or(-1, |p| p as i64))));
        }
    }

    fn endpos(&self) -> u64 {
        endpos(&self.record, pos0(&self.record).unwrap_or(0))
    }
}

/// htslib's iterator over the index `chunks` ([`bam_chunks`]) of `spans` (sorted, merged),
/// calling `hit` for each record overlapping one of them, once, in file order; `Ok(false)` when
/// `hit` asked to stop.
///
/// As `hts_itr_multi_next`: chunks in file order, each tied to its span. Once a read starts
/// past a span's end the span is done, and the rest of its chunks are skipped, even mid-chunk
/// (every record that overlaps a later span is in that span's chunks). Seeks only go forward,
/// so overlapping chunks are not read twice.
fn walk_chunks<S: ChunkSrc>(
    src: &mut S,
    chunks: &[(u64, u64, usize)],
    spans: &[Span],
    mut hit: impl FnMut(&S) -> io::Result<bool>,
) -> io::Result<bool> {
    let max_tid = spans.iter().map(|s| s.tid as i64).max();
    let (mut i, mut started, mut jump) = (0usize, false, false);
    let mut curr_off = 0u64;
    // The reference of the last read, and its first span that is not done.
    let (mut cur_tid, mut done) = (-1i64, 0usize);
    let finished = |c: &(u64, u64, usize), cur_tid: i64, done: usize| {
        spans[c.2].tid as i64 == cur_tid && c.2 < done
    };
    loop {
        if !started || jump || curr_off >= chunks[i].1 || finished(&chunks[i], cur_tid, done) {
            if started {
                i += 1;
            }
            (started, jump) = (true, false);
            while i < chunks.len()
                && (curr_off >= chunks[i].1 || finished(&chunks[i], cur_tid, done))
            {
                i += 1;
            }
            if i >= chunks.len() {
                break;
            }
            if curr_off < chunks[i].0 {
                curr_off = chunks[i].0;
                src.seek(curr_off)?;
            }
        }
        let Some((tid, pos)) = src.next()? else {
            break;
        };
        curr_off = src.tell();
        if tid < 0 || pos < 0 {
            continue;
        }
        if Some(tid) > max_tid {
            // Past every requested reference: nothing more in this chunk.
            jump = true;
            continue;
        }
        if tid != cur_tid {
            let first = spans.partition_point(|s| (s.tid as i64) < tid);
            if first == spans.len() || spans[first].tid as i64 != tid {
                continue;
            }
            (cur_tid, done) = (tid, first);
        }
        let (beg0, end0) = (pos as u64, src.endpos());
        let mut is_hit = false;
        let mut g = done;
        while g < spans.len() && spans[g].tid as i64 == tid {
            let s = &spans[g];
            if end0 > s.beg && s.end > beg0 {
                (done, is_hit) = (g, true);
                break;
            }
            if beg0 > s.end {
                done = g + 1;
            }
            if end0 < s.beg {
                break;
            }
            g += 1;
        }
        if is_hit && !hit(src)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Raw version of the CRAM branch of [`IndexedReader::spans`]: per reference, one query over
/// [min beg, max end), filtered to the spans with the same overlap test.
#[allow(clippy::too_many_arguments)]
fn cram_spans_raw(
    reader: &mut cram::io::Reader<ByteStream>,
    index: &cram::crai::Index,
    prefix: &[u8],
    minimal: bool,
    md_nm: bool,
    header: &Header,
    spans: &[Span],
    filter: Option<&crate::filter::RecordFilter>,
    f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<bool> {
    let parsed = header.parsed();
    let mut conv = crate::raw::cram::CramRaw::new(parsed, minimal, prefix);
    if !md_nm {
        conv = conv.without_md_nm();
    }
    let mut i = 0;
    while i < spans.len() {
        let tid = spans[i].tid;
        let mut j = i;
        while j < spans.len() && spans[j].tid == tid {
            j += 1;
        }
        let group = &spans[i..j];
        let (beg, end) = (
            group[0].beg,
            group.iter().map(|s| s.end).max().unwrap_or(POS_MAX),
        );
        let name = parsed
            .reference_sequences()
            .get_index(tid)
            .map(|(n, _)| n.clone())
            .ok_or_else(|| io::Error::other("bad reference id"))?;
        let region = noodles::core::Region::new(name.to_vec(), interval(beg, end)?);
        let query = reader.query(parsed, index, &region)?;
        let mut stopped = false;
        query.for_each_record(|record| {
            let rec = conv.encode(record)?;
            let (rtid, pos) = (rec.tid(), rec.pos());
            if rtid < 0 || pos < 0 {
                return Ok(true);
            }
            // The decoder's range is the group's: the filter sees every record in it.
            if let Some(flt) = filter
                && !flt.keep_raw(rec)?
            {
                return Ok(true);
            }
            let (beg0, end0) = (pos as u64, crate::raw::endpos(rec) as u64);
            let hit = span_hit(group, i64::from(rtid), beg0, end0);
            if hit && !f(rec)? {
                stopped = true;
                return Ok(false);
            }
            Ok(true)
        })?;
        if stopped {
            return Ok(false);
        }
        i = j;
    }
    Ok(true)
}

/// The spans of one reference in [`cram_spans_raw_threaded`]: `spans[lo..hi]` on `tid`, queried
/// as `interval`.
#[derive(Clone, Copy)]
struct CramGroup {
    tid: usize,
    interval: noodles::core::region::Interval,
    lo: usize,
    hi: usize,
}

/// [`cram_spans_raw`] with the containers decoded on `threads` worker threads: the same
/// containers in the same order, the same record filters, the same errors at the same point.
#[allow(clippy::too_many_arguments)]
fn cram_spans_raw_threaded(
    reader: &mut cram::io::Reader<ByteStream>,
    index: &cram::crai::Index,
    prefix: &[u8],
    minimal: bool,
    md_nm: bool,
    threads: usize,
    header: &Header,
    spans: &[Span],
    filter: Option<&crate::filter::RecordFilter>,
    f: &mut dyn FnMut(&[u8]) -> io::Result<bool>,
) -> io::Result<bool> {
    let parsed = header.parsed();
    let decode_repo = reader.reference_sequence_repository().clone();
    let ignore_md5 = reader.ignore_md5();
    let t = crate::raw::cram::Threads {
        header: parsed,
        decode_repo: &decode_repo,
        minimal,
        skip_tags: false,
        md_nm,
        ignore_md5,
        prefix,
        workers: threads,
    };
    // The group being read and the next index record to look at in it.
    let mut group: Option<CramGroup> = None;
    let mut next_span = 0;
    let mut k = 0;
    let mut seen_offsets = std::collections::HashSet::new();
    let mut next = |c: &mut cram::io::reader::Container| -> io::Result<Option<CramGroup>> {
        loop {
            let g = match group {
                Some(g) => g,
                None => {
                    if next_span >= spans.len() {
                        return Ok(None);
                    }
                    let (lo, tid) = (next_span, spans[next_span].tid);
                    let mut hi = lo;
                    while hi < spans.len() && spans[hi].tid == tid {
                        hi += 1;
                    }
                    next_span = hi;
                    let group_spans = &spans[lo..hi];
                    let (beg, end) = (
                        group_spans[0].beg,
                        group_spans.iter().map(|s| s.end).max().unwrap_or(POS_MAX),
                    );
                    parsed
                        .reference_sequences()
                        .get_index(tid)
                        .ok_or_else(|| io::Error::other("bad reference id"))?;
                    let g = CramGroup {
                        tid,
                        interval: interval(beg, end)?,
                        lo,
                        hi,
                    };
                    group = Some(g);
                    k = 0;
                    seen_offsets.clear();
                    g
                }
            };
            while let Some(index_record) = index.get(k) {
                k += 1;
                if !cram::io::reader::index_record_intersects(index_record, g.tid, g.interval) {
                    continue;
                }
                if !seen_offsets.insert(index_record.offset()) {
                    continue;
                }
                reader.seek(io::SeekFrom::Start(index_record.offset()))?;
                if reader.read_container(c)? == 0 {
                    break;
                }
                return Ok(Some(g));
            }
            // This group's query is done (end of the index or an empty container).
            group = None;
        }
    };
    let pre = |g: &CramGroup, record: &cram::Record<'_>| {
        cram::io::reader::record_intersects(record, g.tid, g.interval)
    };
    let hit = |spans: &[Span], rec: &[u8]| {
        let (rtid, pos) = (rec.tid(), rec.pos());
        if rtid < 0 || pos < 0 {
            return false;
        }
        let (beg0, end0) = (pos as u64, crate::raw::endpos(rec) as u64);
        span_hit(spans, i64::from(rtid), beg0, end0)
    };
    let Some(flt) = filter else {
        let post = |g: &CramGroup, rec: &[u8]| hit(&spans[g.lo..g.hi], rec);
        return crate::raw::cram::for_each_threaded_with_dyn(&t, &mut next, &pre, &post, f);
    };
    // The decoder's range is the group's: the filter sees every record in it (in order, on
    // this thread), then the span test.
    let post = |_: &CramGroup, rec: &[u8]| rec.tid() >= 0 && rec.pos() >= 0;
    let mut g = |rec: &[u8]| {
        if !flt.keep_raw(rec)? || !hit(spans, rec) {
            return Ok(true);
        }
        f(rec)
    };
    crate::raw::cram::for_each_threaded_with_dyn(&t, &mut next, &pre, &post, &mut g)
}

/// Whether `[beg0, end0)` on `tid` overlaps one of `spans`, which [`merge_spans`] left sorted
/// and disjoint (so ends rise with starts): a binary search, not a scan, since `view -P` asks
/// with thousands of mate positions.
fn span_hit(spans: &[Span], tid: i64, beg0: u64, end0: u64) -> bool {
    let n = spans.partition_point(|s| (s.tid as i64, s.beg) < (tid, end0));
    n > 0 && {
        let s = &spans[n - 1];
        s.tid as i64 == tid && s.end > beg0
    }
}

/// Sort and merge spans (`-M`): overlapping spans on one reference become one.
fn merge_spans(mut spans: Vec<Span>) -> Vec<Span> {
    spans.sort_by_key(|s| (s.tid, s.beg, s.end));
    let mut merged: Vec<Span> = Vec::new();
    for s in spans {
        match merged.last_mut() {
            Some(m) if m.tid == s.tid && s.beg <= m.end => m.end = m.end.max(s.end),
            _ => merged.push(s),
        }
    }
    merged
}

/// The index chunks of each of `spans` (sorted, merged) as `(start, end, span index)`, sorted by
/// start, each clamped to the span's `[min_off, max_off)` like htslib's `add_to_interval`.
fn bam_chunks(index: &BamIndex, spans: &[Span]) -> io::Result<Vec<(u64, u64, usize)>> {
    let mut chunks: Vec<(u64, u64, usize)> = Vec::new();
    for (k, s) in spans.iter().enumerate() {
        // htslib clamps to the index's addressable range (`reg2bins`); a start past it finds
        // nothing. noodles rejects such bounds instead.
        let shift = u32::from(index.min_shift())
            .saturating_add(3u32.saturating_mul(u32::from(index.depth())));
        let max = if shift >= 63 { POS_MAX } else { 1u64 << shift };
        if s.beg >= max {
            continue;
        }
        let end = if s.end >= POS_MAX {
            s.end
        } else {
            s.end.min(max)
        };
        let (min_off, max_off) = index.offsets(s.tid, s.beg, s.end);
        // noodles returns them sorted and merged, as `reg2intervals` leaves each region's.
        for c in index.query(s.tid, interval(s.beg, end)?)? {
            let (u, v) = (u64::from(c.start()), u64::from(c.end()));
            if v > min_off && u < max_off {
                chunks.push((u.max(min_off), v.min(max_off), k));
            }
        }
    }
    chunks.sort_by_key(|c| c.0);
    Ok(chunks)
}

/// 0-based half-open [beg, end) → noodles 1-based inclusive interval.
/// Load a BAI or CSI index, telling them apart by content like htslib (CSI is BGZF-compressed,
/// so it starts with the gzip magic; BAI starts with `BAI\1`), not by file name.
pub(crate) fn read_binning_index(path: &std::path::Path) -> io::Result<Box<dyn BinningIndex>> {
    Ok(match read_bam_index(path)? {
        BamIndex::Bai(i, _) => Box::new(i),
        BamIndex::Csi(i) => Box::new(i),
    })
}

/// Find and load a concrete BAI or CSI index for `path` (local or remote), or an `explicit`
/// override.
pub(crate) fn load_bam_index(path: &str, explicit: Option<&str>) -> io::Result<BamIndex> {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    let raw = load_index_bytes(path, explicit, ".bai", MAX_INDEX_BYTES)?;
    parse_bam_index(&raw, MAX_INDEX_BYTES)
}

/// Find and load a BAI or CSI index for `path` (local or remote), or an `explicit` override.
pub(crate) fn load_binning_index(
    path: &str,
    explicit: Option<&str>,
) -> io::Result<Box<dyn BinningIndex>> {
    Ok(match load_bam_index(path, explicit)? {
        BamIndex::Bai(i, _) => Box::new(i),
        BamIndex::Csi(i) => Box::new(i),
    })
}

/// [`read_binning_index`], keeping the index concrete for [`BamIndex::offsets`].
fn read_bam_index(path: &std::path::Path) -> io::Result<BamIndex> {
    const MAX_INDEX_BYTES: u64 = 256 << 20;
    let raw = crate::io::read_bytes(path, MAX_INDEX_BYTES)?;
    parse_bam_index(&raw, MAX_INDEX_BYTES)
}

fn parse_bam_index(raw: &[u8], max_index_bytes: u64) -> io::Result<BamIndex> {
    use std::io::Read;
    if raw.len() >= 2 && raw[..2] == [0x1f, 0x8b] {
        let mut dec = Vec::new();
        bgzf::io::Reader::new(io::Cursor::new(raw))
            .take(max_index_bytes + 1)
            .read_to_end(&mut dec)?;
        if dec.len() as u64 > max_index_bytes {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "decompressed CSI index exceeds maximum supported size",
            ));
        }
        validate_csi_counts(&dec)?;
        Ok(BamIndex::Csi(
            csi::io::Reader::new(io::Cursor::new(raw)).read_index()?,
        ))
    } else {
        validate_bai_counts(raw)?;
        let i = bam::bai::io::Reader::new(io::Cursor::new(raw)).read_index()?;
        let lidx = i
            .reference_sequences()
            .iter()
            .map(|r| bai_linear(r.index()))
            .collect();
        Ok(BamIndex::Bai(i, lidx))
    }
}

fn read_i32_le(buf: &[u8], off: &mut usize) -> io::Result<i32> {
    let end = off
        .checked_add(4)
        .filter(|&e| e <= buf.len())
        .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated index"))?;
    let v = i32::from_le_bytes(buf[*off..end].try_into().expect("4 bytes"));
    *off = end;
    Ok(v)
}

fn skip_exact(buf: &[u8], off: &mut usize, n: usize) -> io::Result<()> {
    let end = off
        .checked_add(n)
        .filter(|&e| e <= buf.len())
        .ok_or_else(|| io::Error::new(io::ErrorKind::UnexpectedEof, "truncated index"))?;
    *off = end;
    Ok(())
}

/// Validate CSI `(min_shift, depth)` geometry with checked arithmetic so corrupt CSI headers
/// cannot overflow `1u64 << (min_shift + 3 * depth)`, `bin_first(depth + 1)`, or `pos >> min_shift`.
fn validate_csi_geometry(min_shift: i32, depth: i32) -> io::Result<()> {
    let min_shift = u32::try_from(min_shift)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI min_shift"))?;
    let depth = u32::try_from(depth)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI depth"))?;
    let bin_bits = depth.checked_add(1).and_then(|d| d.checked_mul(3));
    let span_bits = depth.checked_mul(3).and_then(|d| d.checked_add(min_shift));
    if min_shift >= 64
        || bin_bits.is_none_or(|b| b >= usize::BITS)
        || span_bits.is_none_or(|s| s >= 63)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid CSI geometry (min_shift={min_shift}, depth={depth})"),
        ));
    }
    Ok(())
}

/// Validate CSI header and bin/chunk counts against remaining payload bytes so `noodles_csi`
/// cannot allocate gigabytes from a crafted count.
fn validate_csi_counts(buf: &[u8]) -> io::Result<()> {
    if buf.len() < 4 || &buf[..4] != b"CSI\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid CSI header",
        ));
    }
    let mut off = 4;
    let min_shift = read_i32_le(buf, &mut off)?;
    let depth = read_i32_le(buf, &mut off)?;
    validate_csi_geometry(min_shift, depth)?;
    let l_aux = usize::try_from(read_i32_le(buf, &mut off)?)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI aux length"))?;
    if l_aux > 0 {
        // `noodles_csi::read_aux` reads a 28-byte tabix header plus `l_nm` bytes of names without
        // draining trailing `l_aux` padding; reject mismatched `l_aux` so it cannot desync.
        if l_aux < 28 || l_aux > buf.len() - off {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid CSI aux length",
            ));
        }
        let mut nm_off = off + 24;
        let l_nm = usize::try_from(read_i32_le(buf, &mut nm_off)?)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI l_nm"))?;
        if l_nm.checked_add(28) != Some(l_aux) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "CSI aux length mismatch",
            ));
        }
        off += l_aux;
    }
    let n_ref = usize::try_from(read_i32_le(buf, &mut off)?)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI n_ref"))?;
    if n_ref.saturating_mul(4) > buf.len() - off {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "CSI n_ref exceeds payload",
        ));
    }
    for _ in 0..n_ref {
        let n_bin = usize::try_from(read_i32_le(buf, &mut off)?)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI n_bin"))?;
        // Each CSI bin holds bin(4) + loffset(8) + n_chunk(4) = 16 bytes minimum.
        if n_bin.saturating_mul(16) > buf.len() - off {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "CSI n_bin exceeds payload",
            ));
        }
        for _ in 0..n_bin {
            skip_exact(buf, &mut off, 12)?;
            let n_chunk = usize::try_from(read_i32_le(buf, &mut off)?)
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative CSI n_chunk"))?;
            let chunk_bytes = n_chunk.checked_mul(16).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "CSI n_chunk overflow")
            })?;
            skip_exact(buf, &mut off, chunk_bytes)?;
        }
    }
    Ok(())
}

/// Validate BAI header and bin/chunk/linear-interval counts against remaining payload bytes.
fn validate_bai_counts(buf: &[u8]) -> io::Result<()> {
    if buf.len() < 4 || &buf[..4] != b"BAI\x01" {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAI header",
        ));
    }
    let mut off = 4;
    let n_ref = usize::try_from(read_i32_le(buf, &mut off)?)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative BAI n_ref"))?;
    if n_ref.saturating_mul(8) > buf.len() - off {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "BAI n_ref exceeds payload",
        ));
    }
    for _ in 0..n_ref {
        let n_bin = usize::try_from(read_i32_le(buf, &mut off)?)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative BAI n_bin"))?;
        // Each BAI bin holds bin(4) + n_chunk(4) = 8 bytes minimum.
        if n_bin.saturating_mul(8) > buf.len() - off {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "BAI n_bin exceeds payload",
            ));
        }
        for _ in 0..n_bin {
            skip_exact(buf, &mut off, 4)?;
            let n_chunk = usize::try_from(read_i32_le(buf, &mut off)?)
                .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative BAI n_chunk"))?;
            let chunk_bytes = n_chunk.checked_mul(16).ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidData, "BAI n_chunk overflow")
            })?;
            skip_exact(buf, &mut off, chunk_bytes)?;
        }
        let n_intv = usize::try_from(read_i32_le(buf, &mut off)?)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "negative BAI n_intv"))?;
        let intv_bytes = n_intv
            .checked_mul(8)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "BAI n_intv overflow"))?;
        skip_exact(buf, &mut off, intv_bytes)?;
    }
    Ok(())
}

/// A BAI (with its linear index as htslib loads it) or CSI index.
pub(crate) enum BamIndex {
    Bai(bam::bai::Index, Vec<Vec<u64>>),
    Csi(csi::Index),
}

impl std::ops::Deref for BamIndex {
    type Target = dyn BinningIndex;
    fn deref(&self) -> &Self::Target {
        match self {
            BamIndex::Bai(i, _) => i,
            BamIndex::Csi(i) => i,
        }
    }
}

/// htslib's BAI linear index after `idx_read_core`: zero entries after the first non-zero one
/// take the next entry's value, then `update_loff` fills `-1` entries the same way.
fn bai_linear(raw: &[bgzf::VirtualPosition]) -> Vec<u64> {
    let mut l: Vec<u64> = raw.iter().map(|&v| u64::from(v)).collect();
    let k = l.iter().position(|&v| v != 0).unwrap_or(l.len());
    for j in (k + 1..l.len()).rev() {
        if l[j - 1] == 0 {
            l[j - 1] = l[j];
        }
    }
    for j in (0..l.len().saturating_sub(1)).rev() {
        if l[j] == u64::MAX {
            l[j] = l[j + 1];
        }
    }
    l
}

const fn bin_first(l: u32) -> usize {
    ((1usize << (3 * l)) - 1) / 7
}

/// `hts_bin_parent`. Bin 0 (reached when an index has depth 0 and no bin 0 for the reference)
/// wraps, as release builds always did: the `min_off` walk then climbs back to bin 0 in about 150
/// steps instead of panicking in debug builds (htslib's int version loops forever there).
const fn bin_parent(b: usize) -> usize {
    b.wrapping_sub(1) >> 3
}

impl BamIndex {
    /// For each reference `0..n`, whether the index has no chunks for it (O(1) per contig).
    pub(crate) fn empty_refs(&self, n: usize) -> Vec<bool> {
        let mut empty = vec![true; n];
        match self {
            BamIndex::Bai(i, _) => {
                for (t, r) in i.reference_sequences().iter().enumerate().take(n) {
                    if r.bins().values().any(|b| !b.chunks().is_empty()) {
                        empty[t] = false;
                    }
                }
            }
            BamIndex::Csi(i) => {
                for (t, r) in i.reference_sequences().iter().enumerate().take(n) {
                    if r.bins().values().any(|b| !b.chunks().is_empty()) {
                        empty[t] = false;
                    }
                }
            }
        }
        empty
    }

    /// `hts_itr_multi_bam`'s `min_off` and `max_off` for `[beg, end)` on `tid`: no record
    /// overlapping the region starts before `min_off` or at or after `max_off`.
    fn offsets(&self, tid: usize, beg: u64, end: u64) -> (u64, u64) {
        use csi::binning_index::ReferenceSequence as _;
        let (min_shift, n_lvls) = (u32::from(self.min_shift()), u32::from(self.depth()));
        let n_bins = bin_first(n_lvls + 1);
        let shift = min_shift.saturating_add(3u32.saturating_mul(n_lvls));
        let maxpos = if shift >= 63 { POS_MAX } else { 1u64 << shift };
        // The bins of `tid`: (exists with chunks?, first chunk start, loff) by bin number.
        let lookup = |bin: usize| -> Option<(Option<u64>, u64)> {
            let first = |b: &csi::binning_index::index::reference_sequence::Bin| {
                b.chunks().first().map(|c| u64::from(c.start()))
            };
            match self {
                BamIndex::Bai(i, lidx) => {
                    let b = i.reference_sequences().get(tid)?.bins().get(&bin)?;
                    let l = lidx.get(tid).map_or(&[][..], Vec::as_slice);
                    let loff = if bin < n_bins {
                        let lv = (0..=n_lvls)
                            .rev()
                            .find(|&lv| bin >= bin_first(lv))
                            .unwrap_or(0);
                        let bot = (bin - bin_first(lv)) << (3 * (n_lvls - lv));
                        l.get(bot).copied().unwrap_or(0)
                    } else {
                        0
                    };
                    Some((first(b), loff))
                }
                BamIndex::Csi(i) => {
                    let r = i.reference_sequences().get(tid)?;
                    let b = r.bins().get(&bin)?;
                    Some((first(b), r.index().get(&bin).map_or(0, |&v| u64::from(v))))
                }
            }
        };
        let none = (0, u64::MAX);
        let Some(meta) = (match self {
            BamIndex::Bai(i, _) => i.reference_sequences().get(tid).map(|r| r.metadata()),
            BamIndex::Csi(i) => i.reference_sequences().get(tid).map(|r| r.metadata()),
        }) else {
            return none;
        };
        // An empty span matches nothing; returning early also keeps `end - 1` below in range.
        if beg >= maxpos || end <= beg {
            return none;
        }
        let unmapped = meta.map_or(1, |m| m.unmapped_record_count());
        let rel_off = beg.checked_shr(min_shift).unwrap_or(0) as usize;

        // min_off: the lowest-level bin holding `beg`, else its left siblings, else parents.
        let mut bin = bin_first(n_lvls) + rel_off;
        let mut k = None;
        loop {
            if let Some(x) = lookup(bin) {
                k = Some(x);
                break;
            }
            let first = (bin_parent(bin) << 3) + 1;
            bin = if bin > first {
                bin - 1
            } else {
                bin_parent(bin)
            };
            if bin == 0 {
                break;
            }
        }
        if bin == 0 {
            k = lookup(0);
        }
        let mut min_off = k.map_or(0, |x| x.1);
        if let BamIndex::Bai(_, lidx) = self
            && let Some(l) = lidx.get(tid)
            && !l.is_empty()
            && rel_off < l.len()
        {
            min_off = min_off.max(l[rel_off]);
            if unmapped != 0 {
                let tmp = (0..rel_off).rev().find(|&t| l[t] < min_off);
                if let Some(t) = tmp {
                    min_off = l[t];
                }
                if let Some(x) = k
                    && (min_off < x.1 || tmp.is_none())
                {
                    min_off = x.1;
                }
            }
        } else if unmapped != 0
            && let Some(x) = k
        {
            min_off = x.1;
        }

        // max_off: the first chunk of the next existing bin to the right of `end`.
        let mut max_off = u64::MAX;
        if end <= maxpos {
            let mut bin =
                bin_first(n_lvls) + (end - 1).checked_shr(min_shift).unwrap_or(0) as usize + 1;
            if bin >= n_bins {
                bin = 0;
            }
            loop {
                while bin % 8 == 1 {
                    bin = bin_parent(bin);
                }
                if bin == 0 {
                    break;
                }
                if let Some((Some(u), _)) = lookup(bin) {
                    max_off = u;
                    break;
                }
                bin += 1;
            }
        }
        (min_off, max_off)
    }
}

pub(crate) fn interval(beg: u64, end: u64) -> io::Result<noodles::core::region::Interval> {
    use noodles::core::Position;
    let start = Position::try_from(beg as usize + 1).map_err(io::Error::other)?;
    if end >= POS_MAX {
        Ok((start..).into())
    } else {
        let stop = Position::try_from(end as usize).map_err(io::Error::other)?;
        Ok((start..=stop).into())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The multi-region BAM walk (clamped chunks, finished spans skipped) returns exactly the
    /// records a full scan finds overlapping the regions, in file order.
    #[test]
    fn multi_region_walk_matches_a_scan() {
        let mut state = 99u64;
        let mut rnd = |n: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % n.max(1)
        };
        for f in ["view_bzp/pairs.bam", "mpileup/mpileup.1.bam", "depth/a.bam"] {
            let path = format!("{}/../../tests/data/small/{f}", env!("CARGO_MANIFEST_DIR"));
            let opts = ReaderOptions::default();
            let header = AlignmentReader::open(&path, &opts)
                .unwrap()
                .read_header()
                .unwrap();
            let lens: Vec<(String, u64)> = header
                .parsed()
                .reference_sequences()
                .iter()
                .map(|(n, r)| (n.to_string(), usize::from(r.length()) as u64))
                .collect();
            let mut all = Vec::new();
            IndexedReader::open(&path, None, &opts)
                .unwrap()
                .query_raw(&header, &Region::All, |r| {
                    all.push(r.to_vec());
                    Ok(true)
                })
                .unwrap();
            for _ in 0..300 {
                let regions: Vec<Region> = (0..1 + rnd(12))
                    .map(|_| {
                        let (name, len) = &lens[rnd(lens.len() as u64) as usize];
                        let start = 1 + rnd(*len);
                        let span = [1, 1, 50, 400, 3000][rnd(5) as usize];
                        r(name, start, Some(start + span - 1))
                    })
                    .collect();
                let spans: Vec<Span> = regions
                    .iter()
                    .filter_map(|x| IndexedReader::span(&header, x))
                    .collect();
                let want: Vec<&Vec<u8>> = all
                    .iter()
                    .filter(|rec| {
                        let (tid, pos) = (rec.tid(), rec.pos());
                        tid >= 0
                            && pos >= 0
                            && spans.iter().any(|s| {
                                s.tid as i32 == tid
                                    && (pos as u64) < s.end
                                    && crate::raw::endpos(rec) as u64 > s.beg
                            })
                    })
                    .collect();
                let mut got = Vec::new();
                IndexedReader::open(&path, None, &opts)
                    .unwrap()
                    .query_multi_raw(&header, &regions, |rec| {
                        got.push(rec.to_vec());
                        Ok(true)
                    })
                    .unwrap();
                assert_eq!(got.iter().collect::<Vec<_>>(), want, "{f} {regions:?}");
            }
        }
    }

    /// [`multi_region_walk_matches_a_scan`] on a BAM with a real multi-level index (the small
    /// fixtures have one bin per reference, so the `min_off`/`max_off` clamp never bites).
    /// Runs where the large test data is (helium); skipped elsewhere.
    #[test]
    fn multi_region_clamp_matches_a_scan_large() {
        use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};
        let large = std::env::var("SAMX_LARGE_DIR")
            .ok()
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "/data/shared/samx-data/large".to_string());
        let path_buf = Path::new(&large).join("chr20_2M.bam");
        let path_cow = path_buf.to_string_lossy();
        let path = path_cow.as_ref();
        if !Path::new(path).exists() || !Path::new(&format!("{path}.bai")).exists() {
            return;
        }
        let hash = |r: &[u8]| BuildHasherDefault::<DefaultHasher>::default().hash_one(r);
        let opts = ReaderOptions::default();
        let header = AlignmentReader::open(path, &opts)
            .unwrap()
            .read_header()
            .unwrap();
        // (tid, beg, end, hash) of every placed record, in file order.
        let mut all = Vec::new();
        IndexedReader::open(path, None, &opts)
            .unwrap()
            .query_raw(&header, &Region::All, |r| {
                if r.tid() >= 0 && r.pos() >= 0 {
                    all.push((
                        r.tid(),
                        r.pos() as u64,
                        crate::raw::endpos(r) as u64,
                        hash(r),
                    ));
                }
                Ok(true)
            })
            .unwrap();
        let tid = all[0].0;
        let name = header
            .parsed()
            .reference_sequences()
            .get_index(tid as usize)
            .unwrap()
            .0;
        let name = name.to_string();
        let (lo, hi) = (all[0].1, all.iter().map(|a| a.2).max().unwrap());
        let mut state = 7u64;
        let mut rnd = |n: u64| {
            state = state
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            (state >> 33) % n.max(1)
        };
        for _ in 0..40 {
            let regions: Vec<Region> = (0..1 + rnd(60))
                .map(|_| {
                    let start = lo + 1 + rnd(hi - lo);
                    let span = [1, 1, 1, 150, 2000, 40000][rnd(6) as usize];
                    r(&name, start, Some(start + span - 1))
                })
                .collect();
            let spans: Vec<Span> = regions
                .iter()
                .filter_map(|x| IndexedReader::span(&header, x))
                .collect();
            let want: Vec<u64> = all
                .iter()
                .filter(|a| {
                    spans
                        .iter()
                        .any(|s| s.tid as i32 == a.0 && a.1 < s.end && a.2 > s.beg)
                })
                .map(|a| a.3)
                .collect();
            let mut got = Vec::new();
            IndexedReader::open(path, None, &opts)
                .unwrap()
                .query_multi_raw(&header, &regions, |rec| {
                    got.push(hash(rec));
                    Ok(true)
                })
                .unwrap();
            assert_eq!(got, want, "{regions:?}");
        }
    }

    #[test]
    fn span_hit_matches_a_scan() {
        let raw = [
            (0, 10, 20),
            (0, 20, 25),
            (0, 40, 41),
            (1, 0, 5),
            (1, 3, 9),
            (3, 100, 200),
        ];
        let spans = merge_spans(
            raw.iter()
                .map(|&(tid, beg, end)| Span { tid, beg, end })
                .collect(),
        );
        for tid in 0..5i64 {
            for beg0 in 0..60u64 {
                for len in 0..4u64 {
                    let end0 = beg0 + len;
                    let scan = spans
                        .iter()
                        .any(|s| s.tid as i64 == tid && beg0 < s.end && end0 > s.beg);
                    assert_eq!(
                        span_hit(&spans, tid, beg0, end0),
                        scan,
                        "{tid} {beg0} {end0}"
                    );
                }
            }
        }
    }

    fn hdr() -> Header {
        Header::from_text(
            b"@SQ\tSN:chr1\tLN:1000\n@SQ\tSN:chr1:100-200\tLN:10\n@SQ\tSN:c:2\tLN:10\n@SQ\tSN:c\tLN:5\n"
                .to_vec(),
        )
        .unwrap()
    }

    fn r(name: &str, start: u64, end: Option<u64>) -> Region {
        Region::Ref {
            name: name.as_bytes().to_vec(),
            start,
            end,
        }
    }

    #[test]
    fn crai_text_parses_like_noodles() {
        use std::io::Write;
        let noodles = |text: &[u8]| {
            let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
            gz.write_all(text).unwrap();
            let gz = gz.finish().unwrap();
            cram::crai::io::Reader::new(&gz[..]).read_index().ok()
        };
        let ok: &[&[u8]] = &[
            b"",
            b"0\t9996\t25884\t98990\t603\t686366\n",
            b"0\t1\t2\t3\t4\t5\n-1\t0\t1\t2\t3\t4\n",
            b"0\t1\t2\t3\t4\t5",
            b"0\t1\t2\t3\t4\t5\r\n1\t1\t2\t3\t4\t9999999999999999999\r\n",
            b"2147483647\t1\t0\t0\t0\t0\n",
        ];
        for &text in ok {
            let got = parse_crai_text(text.to_vec());
            assert!(got.is_some(), "{:?}", String::from_utf8_lossy(text));
            assert_eq!(got, noodles(text), "{:?}", String::from_utf8_lossy(text));
        }
        // A final `\r` without a newline is a line end too (as the previous parser read it).
        assert_eq!(
            parse_crai_text(b"0\t1\t2\t3\t4\t5\r".to_vec()),
            parse_crai_text(b"0\t1\t2\t3\t4\t5\n".to_vec())
        );
        // Not taken by the fast parser (noodles decides).
        let other: &[&[u8]] = &[
            b"\n",
            b"0\t1\t2\t3\t4\t5\n\n",
            b"0\t1\t2\t3\t4\n",
            b"0\t1\t2\t3\t4\t5\t6\n",
            b"0\t1\t2\t3\t4\t5\r\r\n",
            b"-2\t1\t2\t3\t4\t5\n",
            b"-1\n",
            b"+1\t1\t2\t3\t4\t5\n",
            b"0\t1 \t2\t3\t4\t5\n",
            b"2147483648\t1\t2\t3\t4\t5\n",
            b"0\t1\t2\t3\t4\t99999999999999999999\n",
            b"0\t\t2\t3\t4\t5\n",
        ];
        for &text in other {
            let got = parse_crai_text(text.to_vec());
            assert!(got.is_none(), "{:?}", String::from_utf8_lossy(text));
        }
    }

    #[test]
    fn crai_text_parser_matches_bytewise_parser() {
        // The previous one-byte-at-a-time parser, as the reference.
        /// The records of an inflated `.crai`, in one pass over the bytes: lines of six tab-separated
        /// unsigned decimal fields (at most 19 digits each; the first may be `-1`), an optional `\r`
        /// before each line end, at most one trailing newline. `None` for anything else (noodles then
        /// parses the file and reports the error).
        fn bytewise(text: &[u8]) -> Option<cram::crai::Index> {
            if text.is_empty() {
                return Some(Vec::new());
            }
            let body = text.strip_suffix(b"\n").unwrap_or(text);
            let n = body.len();
            let mut index = Vec::with_capacity(n / 24 + 1);
            let mut i = 0;
            loop {
                let mut fields = [0u64; 6];
                let mut no_tid = false;
                for (k, field) in fields.iter_mut().enumerate() {
                    if k == 0 && body[i..].starts_with(b"-1\t") {
                        no_tid = true;
                        i += 2;
                    } else {
                        let at = i;
                        let mut v = 0u64;
                        while let Some(&d) = body.get(i).filter(|d| d.is_ascii_digit()) {
                            v = v.wrapping_mul(10).wrapping_add(u64::from(d - b'0'));
                            i += 1;
                        }
                        if i == at || i - at > 19 {
                            return None;
                        }
                        *field = v;
                    }
                    if k < 5 {
                        if body.get(i) != Some(&b'\t') {
                            return None;
                        }
                        i += 1;
                    }
                }
                if body.get(i) == Some(&b'\r') {
                    i += 1;
                }
                let [tid, start, span, offset, landmark, slice_length] = fields;
                let tid = if no_tid {
                    None
                } else {
                    Some(usize::try_from(i32::try_from(tid).ok()?).ok()?)
                };
                index.push(cram::crai::Record::new(
                    tid,
                    noodles::core::Position::new(usize::try_from(start).ok()?),
                    usize::try_from(span).ok()?,
                    offset,
                    landmark,
                    slice_length,
                ));
                match body.get(i) {
                    None => return Some(index),
                    Some(b'\n') => i += 1,
                    Some(_) => return None,
                }
            }
        }

        // Random lines from a few field shapes: digit runs of 0-21 digits, separators, `-1`,
        // `\r`, stray bytes, all at every alignment.
        let mut seed = 0x9e37_79b9_7f4a_7c15u64;
        let mut next = move |n: u64| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed % n
        };
        for _ in 0..20_000 {
            let mut text = Vec::new();
            for _ in 0..=next(3) {
                for k in 0..6 {
                    match next(40) {
                        0 => text.extend_from_slice(b"-1"),
                        1 => {}
                        2 => text.push(b"/:+ x"[next(5) as usize]),
                        _ => {
                            let len = if next(4) == 0 { next(22) } else { 1 + next(12) };
                            for _ in 0..len {
                                text.push(b'0' + next(10) as u8);
                            }
                        }
                    }
                    if k < 5 {
                        text.push(if next(60) == 0 { b' ' } else { b'\t' });
                    }
                }
                match next(20) {
                    0 => text.extend_from_slice(b"\r\n"),
                    1 => text.push(b'\r'),
                    2 => {}
                    _ => text.push(b'\n'),
                }
            }
            assert_eq!(
                parse_crai_text(text.clone()),
                bytewise(&text),
                "{:?}",
                String::from_utf8_lossy(&text)
            );
        }
        for v in [0u64, 7, 12_345_678, 123_456_789, 9_999_999_999_999_999_999] {
            let line = format!("0\t{v}\t1\t2\t3\t4\n");
            assert_eq!(
                parse_crai_text(line.clone().into_bytes()),
                bytewise(line.as_bytes())
            );
        }
    }

    #[test]
    fn parses_like_htslib() {
        let h = hdr();
        assert_eq!(parse(".", &h).unwrap(), Region::All);
        assert_eq!(parse("*", &h).unwrap(), Region::Unmapped);
        assert_eq!(parse("chr1", &h).unwrap(), r("chr1", 1, None));
        assert!(parse("chr1:100-200", &h).is_err()); // ambiguous: chr1 and chr1:100-200 exist
        assert_eq!(
            parse("{chr1}:100-200", &h).unwrap(),
            r("chr1", 100, Some(200))
        );
        assert_eq!(
            parse("{chr1:100-200}", &h).unwrap(),
            r("chr1:100-200", 1, None)
        );
        assert_eq!(
            parse("{chr1}:1,000-2,000", &h).unwrap(),
            r("chr1", 1000, Some(2000))
        );
        assert_eq!(parse("{chr1}:100", &h).unwrap(), r("chr1", 100, None));
        assert_eq!(parse("{chr1}:100-", &h).unwrap(), r("chr1", 100, None));
        assert_eq!(parse("{chr1}:-100", &h).unwrap(), r("chr1", 1, Some(100)));
        assert_eq!(
            parse("{chr1}:2k-3k", &h).unwrap(),
            r("chr1", 2000, Some(3000))
        );
        // htslib accepts a 0 start when followed by "-END" (beg = -1, clamped).
        assert_eq!(parse("{chr1}:0-100", &h).unwrap(), r("chr1", 1, Some(100)));
        assert!(parse("{chr1}:200-100", &h).is_err());
        assert!(parse("{chr1}:1x", &h).is_err());
        assert!(parse("nope", &h).is_err());
        assert!(parse("c:2", &h).is_err()); // ambiguous: "c:2" and "c" both exist
        // fuzz regressions: huge numbers wrap like C instead of panicking
        let _ = parse("chr1:000000000000000000000200000000000000000000", &h);
        let _ = parse("chr1:162e062e011", &h);
        let _ = parse("chr1:1,44444444444444444444440000000000000000", &h);
        let _ = parse("chr1:\x0c\n\n0000000000000001000000000000000000", &h);
    }
}
