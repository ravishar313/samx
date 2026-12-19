//! `samtools reference -e` (`cram2ref`): the reference copied from a CRAM file's embedded
//! reference blocks.
//!
//! samtools walks the containers, slice headers and blocks itself with htslib's low-level CRAM
//! calls, decompressing only each slice's embedded reference block; this does the same on the
//! raw bytes. A block is decompressed by handing it to noodles inside a minimal one-slice
//! container, so every CRAM codec works without a second implementation of them.

use std::borrow::Cow;
use std::io::{self, BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::path::Path;

use flate2::Crc;
use noodles::cram;
use samx_core::header::Header;
use samx_core::io::ByteStream;
use samx_core::pileup::input::Itr;
use samx_core::region::{self, Region};

use super::{HTS_POS_MAX, dump_empty_region, dump_ref, tid2len};

const HTS_IDX_NOCOOR: i32 = -2;
const HTS_IDX_START: i32 = -3;

/// Block content types (`enum cram_content_type`).
const MAPPED_SLICE: u8 = 2;
const UNMAPPED_SLICE: u8 = 3;
const EXTERNAL: u8 = 4;
const CORE: u8 = 5;
/// `TOK3`, the highest block compression method.
const MAX_METHOD: u8 = 8;

pub(super) enum OpenFail {
    Open(String),
    Header,
}

enum Src {
    /// A local file or remote stream and, for a local regular file, its length (to skip blocks by
    /// seeking yet still fail on a truncated one).
    File(BufReader<ByteStream>, Option<u64>),
    Stdin(BufReader<io::Stdin>),
}

impl Read for Src {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        match self {
            Src::File(r, _) => r.read(buf),
            Src::Stdin(r) => r.read(buf),
        }
    }
}

impl BufRead for Src {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        match self {
            Src::File(r, _) => r.fill_buf(),
            Src::Stdin(r) => r.fill_buf(),
        }
    }

    fn consume(&mut self, n: usize) {
        match self {
            Src::File(r, _) => r.consume(n),
            Src::Stdin(r) => r.consume(n),
        }
    }
}

/// An open CRAM file positioned after its header container.
pub(super) struct Cram {
    src: Src,
    header: Header,
}

impl Cram {
    pub(super) fn header(&self) -> &Header {
        &self.header
    }
}

/// `sam_open` and `sam_hdr_read`. Only CRAM 3.x is read (as everywhere in samx); samtools
/// would also take CRAM 2.x, and for a SAM or BAM file it reads BGZF data as CRAM.
pub(super) fn open(fname: &str) -> Result<Cram, OpenFail> {
    let mut src = if fname == "-" {
        Src::Stdin(BufReader::with_capacity(1 << 16, io::stdin()))
    } else {
        let path = fname.split_once("##idx##").map_or(fname, |(f, _)| f);
        let path = path.strip_prefix("file://").unwrap_or(path);
        match samx_core::io::open_stream(path) {
            Ok(s) => {
                let len = match &s {
                    ByteStream::Local(f) => {
                        f.metadata().ok().filter(|m| m.is_file()).map(|m| m.len())
                    }
                    #[cfg(feature = "remote")]
                    ByteStream::Remote(_) => None,
                };
                Src::File(BufReader::with_capacity(1 << 16, s), len)
            }
            Err(e) => return Err(OpenFail::Open(samx_core::sort::errno_text(&e))),
        }
    };
    match src.fill_buf() {
        Ok(b) if b.starts_with(b"CRAM") => {}
        Ok([]) => {
            return Err(OpenFail::Open("Exec format error".into()));
        }
        _ => {
            eprintln!("samtools reference: -e needs CRAM input");
            return Err(OpenFail::Header);
        }
    }
    let header = read_header(&mut src).map_err(|_| OpenFail::Header)?;
    Ok(Cram { src, header })
}

fn read_header(src: &mut Src) -> io::Result<Header> {
    let mut reader = cram::io::Reader::new(src);
    let mut hr = reader.header_reader();
    hr.read_magic_number()?;
    let v = hr.read_format_version()?;
    if v.major() != 3 {
        eprintln!(
            "samtools reference: CRAM version {}.{} is not supported",
            v.major(),
            v.minor()
        );
        return Err(io::Error::from(io::ErrorKind::Unsupported));
    }
    hr.read_file_id()?;
    let mut text = Vec::new();
    let mut cr = hr.container_reader()?;
    {
        let mut raw = cr.raw_sam_header_reader()?;
        raw.read_to_end(&mut text)?;
    }
    cr.discard_to_end()?;
    Header::from_text(text)
}

// --- ITF8 / LTF8 -------------------------------------------------------------------------

fn byte<R: Read>(r: &mut R) -> io::Result<u8> {
    let mut b = [0u8];
    r.read_exact(&mut b)?;
    Ok(b[0])
}

/// ITF8 from a stream, the bytes read appended to `rec`.
fn itf8_rec<R: Read>(r: &mut R, rec: &mut Vec<u8>) -> io::Result<i32> {
    let b0 = byte(r)?;
    rec.push(b0);
    let extra = match b0 {
        0x00..=0x7f => return Ok(b0 as i32),
        0x80..=0xbf => 1,
        0xc0..=0xdf => 2,
        0xe0..=0xef => 3,
        _ => 4,
    };
    let mut b = [0u8; 4];
    r.read_exact(&mut b[..extra])?;
    rec.extend_from_slice(&b[..extra]);
    Ok(itf8_value(b0, &b[..extra]))
}

fn itf8_value(b0: u8, b: &[u8]) -> i32 {
    let v: u32 = match b.len() {
        0 => b0 as u32,
        1 => ((b0 as u32 & 0x3f) << 8) | b[0] as u32,
        2 => ((b0 as u32 & 0x1f) << 16) | (b[0] as u32) << 8 | b[1] as u32,
        3 => ((b0 as u32 & 0x0f) << 24) | (b[0] as u32) << 16 | (b[1] as u32) << 8 | b[2] as u32,
        _ => {
            ((b0 as u32 & 0x0f) << 28)
                | (b[0] as u32) << 20
                | (b[1] as u32) << 12
                | (b[2] as u32) << 4
                | (b[3] as u32 & 0x0f)
        }
    };
    v as i32
}

fn itf8<R: Read>(r: &mut R) -> io::Result<i32> {
    let mut rec = Vec::new();
    itf8_rec(r, &mut rec)
}

/// LTF8 from a stream, the bytes read appended to `rec`.
fn ltf8_rec<R: Read>(r: &mut R, rec: &mut Vec<u8>) -> io::Result<i64> {
    let b0 = byte(r)?;
    rec.push(b0);
    let (extra, mask): (usize, u8) = match b0 {
        0x00..=0x7f => (0, 0x7f),
        0x80..=0xbf => (1, 0x3f),
        0xc0..=0xdf => (2, 0x1f),
        0xe0..=0xef => (3, 0x0f),
        0xf0..=0xf7 => (4, 0x07),
        0xf8..=0xfb => (5, 0x03),
        0xfc..=0xfd => (6, 0x01),
        0xfe => (7, 0),
        _ => (8, 0),
    };
    let mut b = [0u8; 8];
    r.read_exact(&mut b[..extra])?;
    rec.extend_from_slice(&b[..extra]);
    let mut v = (b0 & mask) as u64;
    for &x in &b[..extra] {
        v = (v << 8) | x as u64;
    }
    Ok(v as i64)
}

/// In-memory ITF8 (`safe_itf8_get`): `None` past the end.
fn get_itf8(s: &mut &[u8]) -> Option<i32> {
    let (&b0, rest) = s.split_first()?;
    let extra = match b0 {
        0x00..=0x7f => 0,
        0x80..=0xbf => 1,
        0xc0..=0xdf => 2,
        0xe0..=0xef => 3,
        _ => 4,
    };
    let b = rest.get(..extra)?;
    let v = itf8_value(b0, b);
    *s = &rest[extra..];
    Some(v)
}

/// In-memory LTF8 (`safe_ltf8_get`).
fn get_ltf8(s: &mut &[u8]) -> Option<i64> {
    let mut rec = Vec::new();
    let mut r = *s;
    let v = ltf8_rec(&mut r, &mut rec).ok()?;
    *s = r;
    Some(v)
}

fn put_itf8(v: &mut Vec<u8>, x: i32) {
    let u = x as u32;
    if u < 0x80 {
        v.push(u as u8);
    } else if u < 0x4000 {
        v.extend_from_slice(&[0x80 | (u >> 8) as u8, u as u8]);
    } else if u < 0x20_0000 {
        v.extend_from_slice(&[0xc0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]);
    } else if u < 0x1000_0000 {
        v.extend_from_slice(&[
            0xe0 | (u >> 24) as u8,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]);
    } else {
        v.extend_from_slice(&[
            0xf0 | ((u >> 28) & 0x0f) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]);
    }
}

fn crc32(b: &[u8]) -> u32 {
    let mut c = Crc::new();
    c.update(b);
    c.sum()
}

// --- containers, blocks and slice headers --------------------------------------------------

struct ContainerHdr {
    n_landmarks: usize,
    /// The end-of-file container (`fd->empty_container`).
    empty: bool,
}

/// `cram_read_container` (CRAM 3): `None` on EOF or any error, which ends samtools' loop
/// without an error, as does a header CRC mismatch.
fn read_container(r: &mut Src) -> Option<ContainerHdr> {
    let mut rec = Vec::with_capacity(64);
    let mut len = [0u8; 4];
    r.read_exact(&mut len).ok()?;
    rec.extend_from_slice(&len);
    let ref_id = itf8_rec(r, &mut rec).ok()?;
    let start = itf8_rec(r, &mut rec).ok()?;
    let _span = itf8_rec(r, &mut rec).ok()?;
    let n_records = itf8_rec(r, &mut rec).ok()?;
    let _counter = ltf8_rec(r, &mut rec).ok()?;
    let _bases = ltf8_rec(r, &mut rec).ok()?;
    let _n_blocks = itf8_rec(r, &mut rec).ok()?;
    let n_landmarks = itf8_rec(r, &mut rec).ok()?;
    if !(0..=1_000_000).contains(&n_landmarks) {
        return None;
    }
    for _ in 0..n_landmarks {
        itf8_rec(r, &mut rec).ok()?;
    }
    let mut crc = [0u8; 4];
    r.read_exact(&mut crc).ok()?;
    if crc32(&rec) != u32::from_le_bytes(crc) {
        eprintln!("[E::cram_read_container] Container header CRC32 failure");
        return None;
    }
    Some(ContainerHdr {
        n_landmarks: n_landmarks as usize,
        empty: n_records == 0 && ref_id == -1 && start == 0x454f46,
    })
}

struct BlockHdr {
    method: u8,
    content_type: u8,
    content_id: i32,
    comp_size: usize,
    uncomp_size: i32,
}

/// The fixed part of `cram_read_block`.
fn read_block_hdr(r: &mut Src) -> io::Result<BlockHdr> {
    let bad = || io::Error::from(io::ErrorKind::InvalidData);
    let method = byte(r)?;
    if method > MAX_METHOD {
        eprintln!("[E::cram_read_block] Unknown block compression method {method}");
        return Err(bad());
    }
    let content_type = byte(r)?;
    let content_id = itf8(r)?;
    let comp_size = itf8(r)?;
    let uncomp_size = itf8(r)?;
    if (method == 0 && (uncomp_size < 0 || comp_size != uncomp_size))
        || comp_size < 0
        || uncomp_size < 0
    {
        return Err(bad());
    }
    Ok(BlockHdr {
        method,
        content_type,
        content_id,
        comp_size: comp_size as usize,
        uncomp_size,
    })
}

/// A block's data (and its CRC32, which samtools does not check here).
fn read_block_data(r: &mut Src, h: &BlockHdr) -> io::Result<Vec<u8>> {
    let mut data = Vec::new();
    let n = r.take(h.comp_size as u64).read_to_end(&mut data)?;
    if n != h.comp_size {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    let mut crc = [0u8; 4];
    r.read_exact(&mut crc)?;
    Ok(data)
}

/// Skips a block's data and CRC32 (samtools reads them; only their presence matters).
fn skip_block_data(r: &mut Src, h: &BlockHdr) -> io::Result<()> {
    if let Src::File(f, Some(len)) = r {
        let n = h.comp_size as u64 + 4;
        if f.stream_position()?.saturating_add(n) > *len {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        return f.seek_relative(n as i64);
    }
    let n = io::copy(&mut r.take(h.comp_size as u64 + 4), &mut io::sink())?;
    if n != h.comp_size as u64 + 4 {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    Ok(())
}

fn skip_block(r: &mut Src) -> io::Result<()> {
    let h = read_block_hdr(r)?;
    skip_block_data(r, &h)
}

/// `cram_uncompress_block`: the block's uncompressed data. Methods other than raw go through
/// noodles in a container of one slice holding just this block as an external block.
fn uncompress<'a>(h: &BlockHdr, data: &'a [u8]) -> io::Result<Cow<'a, [u8]>> {
    if h.method == 0 || h.uncomp_size == 0 {
        return Ok(Cow::Borrowed(data));
    }
    const ID: i32 = 1;
    let mut body = Vec::with_capacity(data.len() + 64);
    // Slice header block: unmapped, no records, two blocks (core and ours).
    let mut sh = Vec::new();
    for x in [-1, 0, 0, 0] {
        put_itf8(&mut sh, x);
    }
    sh.push(0); // record counter (LTF8 0)
    for x in [2, 1, ID, -1] {
        put_itf8(&mut sh, x);
    }
    sh.extend_from_slice(&[0u8; 16]);
    put_block(&mut body, 0, MAPPED_SLICE, 0, &sh, sh.len() as i32);
    put_block(&mut body, 0, CORE, 0, &[], 0);
    put_block(&mut body, h.method, EXTERNAL, ID, data, h.uncomp_size);

    let mut c = Vec::with_capacity(body.len() + 32);
    c.extend_from_slice(&(body.len() as i32).to_le_bytes());
    for x in [-1, 0, 0, 0] {
        put_itf8(&mut c, x);
    }
    c.extend_from_slice(&[0, 0]); // record counter, bases (LTF8 0)
    for x in [3, 1, 0] {
        put_itf8(&mut c, x); // blocks, one landmark at 0
    }
    let crc = crc32(&c);
    c.extend_from_slice(&crc.to_le_bytes());
    c.extend_from_slice(&body);

    let mut reader = cram::io::Reader::new(&c[..]);
    let mut container = cram::io::reader::Container::default();
    reader.read_container(&mut container)?;
    let slice = container
        .slices()
        .next()
        .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidData))??;
    let (_, ext) = slice.decode_blocks()?;
    let (_, d) = ext
        .into_iter()
        .next()
        .ok_or_else(|| io::Error::from(io::ErrorKind::InvalidData))?;
    Ok(Cow::Owned(d.into_owned()))
}

fn put_block(v: &mut Vec<u8>, method: u8, content_type: u8, id: i32, data: &[u8], usize: i32) {
    let start = v.len();
    v.push(method);
    v.push(content_type);
    put_itf8(v, id);
    put_itf8(v, data.len() as i32);
    put_itf8(v, usize);
    v.extend_from_slice(data);
    let crc = crc32(&v[start..]);
    v.extend_from_slice(&crc.to_le_bytes());
}

struct SliceHdr {
    ref_id: i32,
    start: i32,
    num_blocks: i32,
    embed_id: i32,
}

/// `cram_decode_slice_header` (CRAM 3).
fn decode_slice_header(h: &BlockHdr, data: &[u8]) -> Option<SliceHdr> {
    let buf = uncompress(h, data).ok()?;
    if h.content_type != MAPPED_SLICE && h.content_type != UNMAPPED_SLICE {
        return None;
    }
    let mapped = h.content_type == MAPPED_SLICE;
    let mut s: &[u8] = &buf[..(h.uncomp_size as usize).min(buf.len())];
    let (mut ref_id, mut start) = (0, 0);
    if mapped {
        ref_id = get_itf8(&mut s)?;
        start = get_itf8(&mut s)?;
        let span = get_itf8(&mut s)?;
        if start < 0 || span < 0 {
            eprintln!(
                "[E::cram_decode_slice_header] Negative values not permitted for header sequence start or span fields"
            );
            return None;
        }
    }
    let _n_records = get_itf8(&mut s)?;
    let _counter = get_ltf8(&mut s)?;
    let num_blocks = get_itf8(&mut s)?;
    let n_ids = get_itf8(&mut s)?;
    if !(1..10000).contains(&n_ids) || !(1..10000).contains(&num_blocks) {
        return None;
    }
    for _ in 0..n_ids {
        get_itf8(&mut s)?;
    }
    let embed_id = if mapped { get_itf8(&mut s)? } else { 0 };
    if s.len() < 16 {
        return None;
    }
    Some(SliceHdr {
        ref_id,
        start,
        num_blocks,
        embed_id,
    })
}

// --- the index -----------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Ent {
    start: i32,
    end: i32,
    offset: i64,
}

/// htslib's CRAM index (`fd->index`): per reference (slot `refid + 1`) the slices that are
/// not contained in an earlier one, in file order.
pub(super) struct Crai {
    slots: Vec<Vec<Ent>>,
}

/// `hts_idx_check_local(fn, HTS_FMT_CRAI)`: `fn.crai`, else `fn` with its extension replaced.
fn crai_path(fname: &str) -> Option<String> {
    if let Some((_, idx)) = fname.split_once("##idx##") {
        return Some(idx.to_string());
    }
    let a = format!("{fname}.crai");
    if Path::new(&a).exists() {
        return Some(a);
    }
    let base = fname
        .rfind(|c: char| c.is_ascii() && samx_core::io::is_path_sep(c as u8))
        .map_or(0, |i| i + 1);
    let dot = fname[base..].rfind('.').map(|i| base + i)?;
    let b = format!("{}.crai", &fname[..dot]);
    Path::new(&b).exists().then_some(b)
}

/// `cram_index_load`
pub(super) fn load_index(fname: &str, h: &Header) -> Option<Crai> {
    let missing = || {
        eprintln!("[E::cram_index_load] Could not retrieve index file for '{fname}'");
        None
    };
    if fname == "-" {
        return missing();
    }
    let given = fname;
    let (data_path, explicit) = match fname.split_once("##idx##") {
        Some((f, i)) => (f, Some(i)),
        None => (fname, None),
    };
    let recs = if samx_core::remote::is_url(data_path)
        || explicit.is_some_and(samx_core::remote::is_url)
    {
        match region::load_crai(given, None) {
            Ok(r) => r,
            Err(_) => {
                return if given.contains("##idx##") {
                    None
                } else {
                    missing()
                };
            }
        }
    } else {
        let fname = data_path.strip_prefix("file://").unwrap_or(data_path);
        let Some(path) = crai_path(fname) else {
            return if given.contains("##idx##") {
                None
            } else {
                missing()
            };
        };
        cram::crai::fs::read(&path).ok()?
    };
    if recs.is_empty() {
        return None;
    }
    let nref = h.parsed().reference_sequences().len() as i64;
    let mut slots: Vec<Vec<Ent>> = vec![Vec::new()];
    let mut cur = -1i32;
    // (start, end, refid) of the open slices; [0] is the reference's own range.
    let mut stack: Vec<(i32, i32, i32)> = vec![(i32::MIN, i32::MAX, -1)];
    for r in &recs {
        let refid = r.reference_sequence_id().map_or(-1i64, |t| t as i64);
        if refid < -1 || refid >= nref {
            eprintln!("[E::cram_index_load] Malformed index file, refid {refid}");
            return None;
        }
        let refid = refid as i32;
        let start = r.alignment_start().map_or(0, |p| p.get() as i32);
        let end = (r.alignment_span() as i32)
            .wrapping_add(start)
            .wrapping_sub(1);
        if refid != cur {
            let slot = (refid + 1) as usize;
            if slots.len() < slot + 1 {
                slots.resize(slot + 1, Vec::new());
            }
            if !slots[slot].is_empty() {
                eprintln!("[E::cram_index_load] Index is not sorted");
                return None;
            }
            cur = refid;
            stack.clear();
            stack.push((i32::MIN, i32::MAX, refid));
        }
        while let Some(&(s, e, id)) = stack.last() {
            if start >= s && end <= e && !(s == 0 && id == -1) {
                break;
            }
            stack.pop();
        }
        if stack.len() == 1 {
            slots[(refid + 1) as usize].push(Ent {
                start,
                end,
                offset: r.offset() as i64,
            });
        }
        stack.push((start, end, refid));
    }
    Some(Crai { slots })
}

impl Crai {
    /// `cram_index_query(fd, refid, pos, NULL)`: the file offset of the container to start
    /// from.
    fn query(&self, mut refid: i32, mut pos: i64) -> Option<i64> {
        match refid {
            -1 | HTS_IDX_NOCOOR => {
                refid = -1;
                pos = -1;
            }
            HTS_IDX_START => {
                let mut best: Option<i64> = None;
                for s in &self.slots {
                    if let Some(e) = s.first()
                        && best.is_none_or(|b| e.offset < b)
                    {
                        best = Some(e.offset);
                    }
                }
                return best;
            }
            r if r < 0 || (r + 1) as usize >= self.slots.len() => return None,
            _ => {}
        }
        let e = &self.slots[(refid + 1) as usize];
        if e.is_empty() {
            return None;
        }
        let n = e.len() as i64;
        let (mut i, mut j) = (0i64, n - 1);
        let mut k = j / 2;
        while k != i {
            if e[k as usize].start as i64 >= pos {
                j = k;
            } else {
                i = k;
            }
            k = (j - i) / 2 + i;
        }
        if j >= 0 && (e[j as usize].start as i64) < pos {
            i = j;
        }
        while i > 0 && e[(i - 1) as usize].end as i64 >= pos {
            i -= 1;
        }
        while i + 1 < n && (e[i as usize].end as i64) < pos {
            i += 1;
        }
        Some(e[i as usize].offset)
    }
}

/// `sam_itr_querys` on a CRAM file: the iterator bounds, after seeking to the first container
/// of the region when the index has one. `None` where htslib returns no iterator.
fn query(c: &mut Cram, idx: &Crai, reg: &str) -> Option<Itr> {
    let r = region::parse(reg, &c.header).ok()?;
    let it = match &r {
        Region::All => Itr {
            tid: HTS_IDX_START,
            beg: 0,
            end: 0,
        },
        Region::Unmapped => Itr {
            tid: HTS_IDX_NOCOOR,
            beg: 0,
            end: 0,
        },
        Region::Ref { name, start, end } => Itr {
            tid: c
                .header
                .parsed()
                .reference_sequences()
                .get_index_of(name.as_slice())? as i32,
            beg: *start as i64 - 1,
            end: end.map_or(HTS_POS_MAX, |e| e as i64),
        },
    };
    if let Some(off) = idx.query(it.tid, it.beg + 1) {
        let Src::File(f, _) = &mut c.src else {
            return None;
        };
        f.seek(SeekFrom::Start(off as u64)).ok()?;
    }
    Some(it)
}

/// `cram2ref`: 0 or -1.
pub(super) fn cram2ref(
    c: &mut Cram,
    idx: Option<&Crai>,
    reg: Option<&str>,
    out: &mut dyn Write,
    verbose: bool,
) -> i32 {
    let h = c.header.clone();
    let h = &h;
    let mut iter: Option<Itr> = None;
    if let (Some(reg), Some(idx)) = (reg, idx) {
        match query(c, idx, reg) {
            Some(it) => iter = Some(it),
            None => {
                eprintln!("samtools reference: failed to parse region '{reg}'");
                return -1;
            }
        }
    }

    let mut curr = -99i32;
    let mut buf: Vec<u8> = Vec::new();
    let mut ref_len = 0u64;
    let mut eor = false;
    'containers: while !eor {
        let Some(ch) = read_container(&mut c.src) else {
            break;
        };
        // An empty container's compression header, or a real one's: read and discarded.
        if skip_block(&mut c.src).is_err() {
            return -1;
        }
        if ch.empty {
            continue;
        }
        for _ in 0..ch.n_landmarks {
            let Ok(bh) = read_block_hdr(&mut c.src) else {
                return -1;
            };
            let Ok(data) = read_block_data(&mut c.src, &bh) else {
                return -1;
            };
            let Some(sh) = decode_slice_header(&bh, &data) else {
                return -1;
            };
            if let Some(it) = &iter
                && (it.tid != sh.ref_id || sh.start as i64 > it.end)
            {
                eor = true;
                continue 'containers;
            }
            if sh.embed_id < 0 && sh.ref_id != -1 {
                eprintln!("CRAM file has slice without embedded reference");
                return -1;
            }
            if sh.ref_id != curr {
                if curr >= 0 && !dump_ref(out, h, iter.as_mut(), curr, &buf, ref_len, verbose) {
                    return -1;
                }
                ref_len = tid2len(h, sh.ref_id) as u64;
                if ref_len > 0 {
                    buf.clear();
                    buf.resize(ref_len as usize, b'N');
                }
                curr = sh.ref_id;
            }
            for _ in 0..sh.num_blocks {
                let Ok(bh) = read_block_hdr(&mut c.src) else {
                    return -1;
                };
                if bh.content_id != sh.embed_id {
                    if skip_block_data(&mut c.src, &bh).is_err() {
                        return -1;
                    }
                    continue;
                }
                let Ok(data) = read_block_data(&mut c.src, &bh) else {
                    return -1;
                };
                let Ok(d) = uncompress(&bh, &data) else {
                    eprintln!("samtools reference: failed to decompress the embedded reference");
                    return -1;
                };
                copy_ref(&mut buf, ref_len, sh.start, bh.uncomp_size, &d);
            }
        }
    }

    if curr >= 0 {
        if !dump_ref(out, h, iter.as_mut(), curr, &buf, ref_len, verbose) {
            return -1;
        }
    } else if let Some(it) = iter.as_mut()
        && !dump_empty_region(out, h, it, verbose)
    {
        return -1;
    }
    0
}

/// The `memcpy` of an embedded reference block to 1-based `ref_start`, clipped to `ref_len`.
fn copy_ref(buf: &mut [u8], ref_len: u64, ref_start: i32, usize: i32, data: &[u8]) {
    let mut ref_end = ref_start.wrapping_add(usize);
    if ref_end < 0 || ref_end as u64 > ref_len + 1 {
        ref_end = (ref_len + 1) as i32;
    }
    if ref_end <= ref_start {
        return;
    }
    let n = (ref_end - ref_start) as usize;
    let dst = ref_start as i64 - 1;
    // A slice starting at 0 would write before the buffer in samtools; that byte is dropped.
    let skip = (-dst).max(0) as usize;
    let dst = dst.max(0) as usize;
    let n = n.min(data.len()).saturating_sub(skip);
    if n > 0 && dst + n <= buf.len() {
        buf[dst..dst + n].copy_from_slice(&data[skip..skip + n]);
    }
}
