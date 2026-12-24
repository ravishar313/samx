//! `cram_cat`: CRAM inputs concatenated into a CRAM file by copying their containers.
//!
//! The output is written by samx-core's CRAM writer in the inputs' CRAM version: its header
//! (with `M5`/`UR` as `cram_write_SAM_hdr` fills them in), then each input's containers byte for
//! byte. Two cases rewrite a container:
//! - an input with a single `@RG` line whose read group is not the first of the output header:
//!   the RG data series of each compression header is renumbered (`cram_transcode_rg`, only
//!   possible when the series is a constant: HUFFMAN with one symbol or BETA with no bits);
//! - `-r chr:beg-end` without `-f`: containers that only partly overlap the region are decoded
//!   and the records in it encoded again into new containers (`cram_filter_container`).
//!
//! `-r` (a region, or `#:A-B` container numbers) and `-p N/M` pick the containers through the
//! `.crai` index, with htslib's quirks: `-p` alone starts at the part's first container and copies
//! to the end of the file, and a part with nothing in it ends the whole run with exit 0.

use std::io::{self, BufReader, Cursor, Read, Seek, SeekFrom};

use samx_core::cram_write::{CramOptions, CramWriter};
use samx_core::header::{Header, line_tag};
use samx_core::io::{AlignmentReader, ByteStream, ReaderOptions};
use samx_core::sort::record::{RawRecord, endpos};

use super::cram::{HTS_IDX_NOCOOR, HTS_IDX_START, Index, load_index, region_span};
use super::{error, hd_to_top, merge_rg, rg_lines};

/// What `main_cat` passes to `cram_cat`.
pub struct Options {
    pub header: Option<Header>,
    pub out: String,
    pub pg: Option<String>,
    pub reg: Option<String>,
    pub part: Option<String>,
    pub fast: bool,
    /// `--output-fmt-option`s (`ga->out`).
    pub out_opts: Vec<(String, String)>,
}

/// The CRAM 3 EOF container (to end the one-container streams decoded for filtering).
const EOF_V3: [u8; 38] = [
    0x0f, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x05, 0xbd, 0xd9, 0x4f, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00,
    0x01, 0x00, 0xee, 0x63, 0x01, 0x4b,
];

/// The CRAM 2 EOF container (no CRC32s; htslib writes one for 2.0 too).
const EOF_V2: [u8; 30] = [
    0x0b, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0xff, 0x0f, 0xe0, 0x45, 0x4f, 0x46, 0x00, 0x00, 0x00,
    0x00, 0x01, 0x00, 0x00, 0x01, 0x00, 0x06, 0x06, 0x01, 0x00, 0x01, 0x00, 0x01, 0x00,
];

/// The EOF container that ends a one-container stream of CRAM version `major` (1.x has none).
fn eof_for(major: u8) -> &'static [u8] {
    match major {
        3 => &EOF_V3,
        2 => &EOF_V2,
        _ => &[],
    }
}

/// `ref_seq_start` of the EOF container ("EOF").
const EOF_START: i64 = 0x454f46;
const E_HUFFMAN: i32 = 3;
const E_BETA: i32 = 6;

enum Stream {
    File(BufReader<ByteStream>),
    /// Standard input (with what was read to detect its format): no seeking back.
    Pipe(BufReader<Box<dyn Read>>),
}

/// An input read container by container.
struct CramIn {
    name: String,
    s: Stream,
    pos: u64,
    major: u8,
    minor: u8,
    /// The file definition and header container as read.
    prefix: Vec<u8>,
    header: Header,
    /// The buffer of the last container copied, reused for the next one.
    spare: Vec<u8>,
}

/// A container as read: its bytes (header and body) and the header fields.
struct Container {
    bytes: Vec<u8>,
    hdr_len: usize,
    length: i32,
    ref_id: i32,
    start: i64,
    span: i64,
    n_records: i32,
    record_counter: i64,
    bases: i64,
    n_blocks: i32,
    landmarks: Vec<i32>,
    /// CRAM 1.x/2.x framing: no CRC32s, an ITF8 record counter.
    legacy: bool,
}

impl Container {
    fn body(&self) -> &[u8] {
        &self.bytes[self.hdr_len..]
    }

    fn is_eof(&self) -> bool {
        self.n_records == 0 && self.ref_id == -1 && self.start == EOF_START
    }
}

fn bad(msg: &str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.to_string())
}

impl CramIn {
    /// `stdin`: standard input as `main_cat` left it after detecting the first input's format.
    fn open(name: &str, stdin: Option<BufReader<Box<dyn Read>>>) -> io::Result<Self> {
        let s = if let Some(r) = stdin {
            Stream::Pipe(r)
        } else if name == "-" {
            Stream::Pipe(BufReader::with_capacity(1 << 16, Box::new(io::stdin())))
        } else {
            let path = name.split_once("##idx##").map_or(name, |(f, _)| f);
            Stream::File(BufReader::with_capacity(
                1 << 16,
                samx_core::io::open_stream(path)?,
            ))
        };
        let mut r = CramIn {
            name: name.to_string(),
            s,
            pos: 0,
            major: 0,
            minor: 0,
            prefix: Vec::new(),
            header: Header::from_text(Vec::new())?,
            spare: Vec::new(),
        };
        let mut def = [0u8; 26];
        r.read_exact(&mut def)?;
        if &def[..4] != b"CRAM" {
            return Err(bad("not a CRAM file"));
        }
        (r.major, r.minor) = (def[4], def[5]);
        // samx reads CRAM 1.x (header only), 2.x and 3.x, as samtools 1.25 does.
        if !(1..=3).contains(&r.major) {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!("CRAM version {}.{} is not supported", r.major, r.minor),
            ));
        }
        r.prefix = def.to_vec();
        if r.major == 1 {
            // CRAM 1.x: no header container, an int32 length and the text.
            let mut len = [0u8; 4];
            r.read_exact(&mut len)?;
            let n = u64::try_from(i32::from_le_bytes(len)).map_err(|_| bad("no CRAM header"))?;
            r.prefix.extend_from_slice(&len);
            let got = match &mut r.s {
                Stream::File(f) => f.take(n).read_to_end(&mut r.prefix)?,
                Stream::Pipe(s) => s.take(n).read_to_end(&mut r.prefix)?,
            };
            r.pos += got as u64;
            if got as u64 != n {
                return Err(bad("no CRAM header"));
            }
        } else {
            let hc = r.read_container()?.ok_or_else(|| bad("no CRAM header"))?;
            r.prefix.extend_from_slice(&hc.bytes);
        }
        let mut stream = r.prefix.clone();
        stream.extend_from_slice(eof_for(r.major));
        r.header =
            AlignmentReader::from_reader(Box::new(Cursor::new(stream)), &ReaderOptions::default())?
                .read_header()?;
        Ok(r)
    }

    fn read_exact(&mut self, buf: &mut [u8]) -> io::Result<()> {
        match &mut self.s {
            Stream::File(f) => f.read_exact(buf)?,
            Stream::Pipe(s) => s.read_exact(buf)?,
        }
        self.pos += buf.len() as u64;
        Ok(())
    }

    /// Up to `buf.len()` bytes; fewer only at the end of the input.
    fn read_full(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let mut n = 0;
        while n < buf.len() {
            let got = match &mut self.s {
                Stream::File(f) => f.read(&mut buf[n..])?,
                Stream::Pipe(s) => s.read(&mut buf[n..])?,
            };
            if got == 0 {
                break;
            }
            n += got;
        }
        self.pos += n as u64;
        Ok(n)
    }

    fn byte(&mut self, raw: &mut Vec<u8>) -> io::Result<u8> {
        let mut b = [0u8];
        self.read_exact(&mut b)?;
        raw.push(b[0]);
        Ok(b[0])
    }

    fn itf8(&mut self, raw: &mut Vec<u8>) -> io::Result<i32> {
        let b0 = self.byte(raw)? as u32;
        let extra = (b0 as u8).leading_ones() as usize;
        let v = match extra {
            0 => b0,
            1 => ((b0 & 0x3f) << 8) | self.byte(raw)? as u32,
            2 => {
                let b1 = self.byte(raw)? as u32;
                ((b0 & 0x1f) << 16) | (b1 << 8) | self.byte(raw)? as u32
            }
            3 => {
                let mut v = b0 & 0x0f;
                for _ in 0..3 {
                    v = (v << 8) | self.byte(raw)? as u32;
                }
                v
            }
            _ => {
                let mut v = b0 & 0x0f;
                for _ in 0..3 {
                    v = (v << 8) | self.byte(raw)? as u32;
                }
                (v << 4) | (self.byte(raw)? as u32 & 0x0f)
            }
        };
        Ok(v as i32)
    }

    fn ltf8(&mut self, raw: &mut Vec<u8>) -> io::Result<i64> {
        let b0 = self.byte(raw)?;
        let extra = b0.leading_ones() as usize;
        let mut v = u64::from(b0) & (0xffu64 >> (extra + 1));
        for _ in 0..extra {
            v = (v << 8) | u64::from(self.byte(raw)?);
        }
        Ok(v as i64)
    }

    /// `cram_read_container` and the blocks after it: `None` at the end of the input.
    fn read_container(&mut self) -> io::Result<Option<Container>> {
        if self.major == 1 {
            // CRAM 1.x data containers (an ITF8 length; samtools 1.25 cannot write them).
            let mut b = [0u8];
            return match self.read_full(&mut b)? {
                0 => Ok(None),
                _ => Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    "CRAM 1.x containers are not supported",
                )),
            };
        }
        let mut len = [0u8; 4];
        match self.read_full(&mut len)? {
            0 => return Ok(None),
            4 => {}
            // `int32_decode` fails on a short read and `cram_read_container` sets `fd->eof`.
            _ => return Ok(None),
        }
        let mut raw = std::mem::take(&mut self.spare);
        raw.clear();
        raw.extend_from_slice(&len);
        let length = i32::from_le_bytes(len);
        let ref_id = self.itf8(&mut raw)?;
        let start = i64::from(self.itf8(&mut raw)?);
        let span = i64::from(self.itf8(&mut raw)?);
        let n_records = self.itf8(&mut raw)?;
        let legacy = self.major < 3;
        let record_counter = if legacy {
            i64::from(self.itf8(&mut raw)?)
        } else {
            self.ltf8(&mut raw)?
        };
        let bases = self.ltf8(&mut raw)?;
        let n_blocks = self.itf8(&mut raw)?;
        let n_landmarks = self.itf8(&mut raw)?;
        if !(0..=1 << 20).contains(&n_landmarks) || length < 0 {
            return Err(bad("invalid CRAM container"));
        }
        let mut landmarks = Vec::with_capacity(n_landmarks as usize);
        for _ in 0..n_landmarks {
            landmarks.push(self.itf8(&mut raw)?);
        }
        if !legacy {
            let mut crc = [0u8; 4];
            self.read_exact(&mut crc)?;
            let mut check = flate2::Crc::new();
            check.update(&raw);
            if check.sum() != u32::from_le_bytes(crc) {
                return Err(bad("CRAM container header CRC32 mismatch"));
            }
            raw.extend_from_slice(&crc);
        }
        let hdr_len = raw.len();
        // The body straight after the header bytes (the length is not trusted for more than 64 MiB
        // up front).
        raw.reserve((length as usize).min(1 << 26));
        let got = match &mut self.s {
            Stream::File(f) => f.take(length as u64).read_to_end(&mut raw)?,
            Stream::Pipe(s) => s.take(length as u64).read_to_end(&mut raw)?,
        };
        self.pos += got as u64;
        if got != length as usize {
            return Err(bad("truncated CRAM container"));
        }
        Ok(Some(Container {
            bytes: raw,
            hdr_len,
            length,
            ref_id,
            start,
            span,
            n_records,
            record_counter,
            bases,
            n_blocks,
            landmarks,
            legacy,
        }))
    }

    /// `cram_seek(fd, pos, SEEK_SET)` (stdin only forwards).
    fn seek(&mut self, to: u64) -> io::Result<()> {
        match &mut self.s {
            Stream::File(f) => {
                f.seek(SeekFrom::Start(to))?;
            }
            Stream::Pipe(s) => {
                if to < self.pos {
                    return Err(bad("cannot seek backwards on stdin"));
                }
                let n = io::copy(&mut s.take(to - self.pos), &mut io::sink())?;
                if n != to - self.pos {
                    return Err(bad("seek past the end"));
                }
            }
        }
        self.pos = to;
        Ok(())
    }

    /// `sam_index_load`: the `.crai` (or the `##idx##` file named).
    fn index(&self) -> Option<Index> {
        let nref = self.header.parsed().reference_sequences().len();
        load_index(&self.name, nref)
    }

    /// The records of `c` as raw BAM records, decoded as samtools would decode this input.
    fn decode<F>(&self, c: &Container, f: F) -> io::Result<()>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        let mut stream = self.prefix.clone();
        stream.extend_from_slice(&c.bytes);
        stream.extend_from_slice(eof_for(self.major));
        let mut r =
            AlignmentReader::from_reader(Box::new(Cursor::new(stream)), &ReaderOptions::default())?;
        r.set_name_prefix(
            self.name
                .split_once("##idx##")
                .map_or(&self.name, |(f, _)| f),
        );
        let header = r.read_header()?;
        r.for_each_raw_cram(header.parsed(), f)?;
        Ok(())
    }
}

fn put_itf8(buf: &mut Vec<u8>, v: i32) {
    let u = v as u32;
    if u < 0x80 {
        buf.push(u as u8);
    } else if u < 0x4000 {
        buf.extend_from_slice(&[0x80 | (u >> 8) as u8, u as u8]);
    } else if u < 0x20_0000 {
        buf.extend_from_slice(&[0xc0 | (u >> 16) as u8, (u >> 8) as u8, u as u8]);
    } else if u < 0x1000_0000 {
        buf.extend_from_slice(&[
            0xe0 | (u >> 24) as u8,
            (u >> 16) as u8,
            (u >> 8) as u8,
            u as u8,
        ]);
    } else {
        buf.extend_from_slice(&[
            0xf0 | ((u >> 28) & 0x0f) as u8,
            (u >> 20) as u8,
            (u >> 12) as u8,
            (u >> 4) as u8,
            (u & 0x0f) as u8,
        ]);
    }
}

fn put_ltf8(buf: &mut Vec<u8>, v: i64) {
    let u = v as u64;
    let n = (1..=8).find(|&n| u < 1u64 << (7 * n)).unwrap_or(9);
    if n == 9 {
        buf.push(0xff);
        buf.extend_from_slice(&u.to_be_bytes());
        return;
    }
    let marker: u8 = !(0xffu8 >> (n - 1));
    buf.push(marker | (u >> (8 * (n - 1))) as u8);
    for i in (0..n - 1).rev() {
        buf.push((u >> (8 * i)) as u8);
    }
}

fn crc32(data: &[u8]) -> u32 {
    let mut c = flate2::Crc::new();
    c.update(data);
    c.sum()
}

/// An ITF8 at `*p` in `d`.
fn get_itf8(d: &[u8], p: &mut usize) -> Option<i32> {
    let b0 = *d.get(*p)? as u32;
    let extra = (b0 as u8).leading_ones() as usize;
    let n = extra.min(4);
    let bytes = d.get(*p + 1..*p + 1 + n)?;
    *p += 1 + n;
    let v = match n {
        0 => b0,
        1 => ((b0 & 0x3f) << 8) | bytes[0] as u32,
        2 => ((b0 & 0x1f) << 16) | (bytes[0] as u32) << 8 | bytes[1] as u32,
        3 => {
            ((b0 & 0x0f) << 24) | (bytes[0] as u32) << 16 | (bytes[1] as u32) << 8 | bytes[2] as u32
        }
        _ => {
            ((b0 & 0x0f) << 28)
                | (bytes[0] as u32) << 20
                | (bytes[1] as u32) << 12
                | (bytes[2] as u32) << 4
                | (bytes[3] as u32 & 0x0f)
        }
    };
    Some(v as i32)
}

/// The compression header block at the start of a container body:
/// `(content type, content id, uncompressed data, bytes the block takes)`. `legacy` blocks (CRAM
/// 1.x/2.x) have no CRC32.
fn read_comp_header(body: &[u8], legacy: bool) -> Option<(u8, i32, Vec<u8>, usize)> {
    let method = *body.first()?;
    let ctype = *body.get(1)?;
    let mut p = 2;
    let cid = get_itf8(body, &mut p)?;
    let csize = usize::try_from(get_itf8(body, &mut p)?).ok()?;
    let rsize = usize::try_from(get_itf8(body, &mut p)?).ok()?;
    let data = body.get(p..p.checked_add(csize)?)?;
    let total = p + csize + if legacy { 0 } else { 4 };
    if body.len() < total {
        return None;
    }
    let raw = match method {
        0 => data.to_vec(),
        1 => {
            let mut out = Vec::with_capacity(rsize.min(1 << 24));
            flate2::read::MultiGzDecoder::new(data)
                .take(rsize as u64)
                .read_to_end(&mut out)
                .ok()?;
            out
        }
        _ => return None,
    };
    (raw.len() == rsize).then_some((ctype, cid, raw, total))
}

/// The data series map of a compression header: `(start, end)` of its entries in `d`, after
/// the preservation map.
fn ds_map(d: &[u8]) -> Option<(usize, usize, usize)> {
    let mut p = 0;
    let pres = usize::try_from(get_itf8(d, &mut p)?).ok()?;
    p = p.checked_add(pres)?;
    let size_at = p;
    let size = usize::try_from(get_itf8(d, &mut p)?).ok()?;
    let end = p.checked_add(size)?;
    (end <= d.len()).then_some((size_at, p, end))
}

/// The encoding of data series `key` in a compression header: `(codec, parameters)`.
fn ds_codec<'a>(d: &'a [u8], key: &[u8; 2]) -> Option<(i32, &'a [u8])> {
    let (_, start, end) = ds_map(d)?;
    let m = &d[..end];
    let mut p = start;
    let n = get_itf8(m, &mut p)?;
    for _ in 0..n {
        let k = m.get(p..p + 2)?;
        p += 2;
        let codec = get_itf8(m, &mut p)?;
        let len = usize::try_from(get_itf8(m, &mut p)?).ok()?;
        let params = m.get(p..p.checked_add(len)?)?;
        p += len;
        if k == key {
            return Some((codec, params));
        }
    }
    None
}

/// A HUFFMAN codec's only symbol (`ncodes == 1`).
fn huffman_single(params: &[u8]) -> Option<i32> {
    let mut p = 0;
    (get_itf8(params, &mut p)? == 1).then(|| get_itf8(params, &mut p))?
}

/// `cram_transcode_rg` for one read group: the container with the RG series of its compression
/// header set to `new_rg`, or `None` where htslib cannot edit it.
fn transcode_rg(c: &Container, new_rg: i32) -> Option<Vec<u8>> {
    let body = c.body();
    let (ctype, cid, data, old_len) = read_comp_header(body, c.legacy)?;
    let (size_at, start, end) = ds_map(&data)?;
    // The data series map with the RG entry rewritten.
    let mut map = Vec::new();
    let mut p = start;
    let n = get_itf8(&data[..end], &mut p)?;
    put_itf8(&mut map, n);
    let mut done = false;
    for _ in 0..n {
        let key = data.get(p..p + 2)?;
        p += 2;
        let codec = get_itf8(&data[..end], &mut p)?;
        let len = usize::try_from(get_itf8(&data[..end], &mut p)?).ok()?;
        let params = data.get(p..p.checked_add(len)?)?;
        p += len;
        map.extend_from_slice(key);
        put_itf8(&mut map, codec);
        if key == b"RG" {
            let mut new = Vec::new();
            match codec {
                E_HUFFMAN => {
                    let mut q = 0;
                    if get_itf8(params, &mut q)? != 1 {
                        return None;
                    }
                    get_itf8(params, &mut q)?;
                    put_itf8(&mut new, 1);
                    put_itf8(&mut new, new_rg);
                    new.extend_from_slice(&params[q..]);
                }
                E_BETA => {
                    let mut q = 0;
                    get_itf8(params, &mut q)?;
                    if get_itf8(params, &mut q)? != 0 {
                        return None;
                    }
                    put_itf8(&mut new, new_rg.wrapping_neg());
                    put_itf8(&mut new, 0);
                }
                _ => return None,
            }
            put_itf8(&mut map, new.len() as i32);
            map.extend_from_slice(&new);
            done = true;
        } else {
            put_itf8(&mut map, len as i32);
            map.extend_from_slice(params);
        }
    }
    if !done || p != end {
        return None;
    }
    let mut new_data = data[..size_at].to_vec();
    put_itf8(&mut new_data, map.len() as i32);
    new_data.extend_from_slice(&map);
    new_data.extend_from_slice(&data[end..]);

    // The new block (uncompressed), then the container header around it.
    let mut block = vec![0u8, ctype];
    put_itf8(&mut block, cid);
    put_itf8(&mut block, new_data.len() as i32);
    put_itf8(&mut block, new_data.len() as i32);
    block.extend_from_slice(&new_data);
    if !c.legacy {
        let crc = crc32(&block);
        block.extend_from_slice(&crc.to_le_bytes());
    }
    let diff = block.len() as i64 - old_len as i64;
    let length = i32::try_from(i64::from(c.length) + diff).ok()?;
    let mut out = length.to_le_bytes().to_vec();
    put_itf8(&mut out, c.ref_id);
    put_itf8(&mut out, c.start as i32);
    put_itf8(&mut out, c.span as i32);
    put_itf8(&mut out, c.n_records);
    if c.legacy {
        put_itf8(&mut out, c.record_counter as i32);
    } else {
        put_ltf8(&mut out, c.record_counter);
    }
    put_ltf8(&mut out, c.bases);
    put_itf8(&mut out, c.n_blocks);
    put_itf8(&mut out, c.landmarks.len() as i32);
    for &l in &c.landmarks {
        put_itf8(&mut out, (i64::from(l) + diff) as i32);
    }
    if !c.legacy {
        let crc = crc32(&out);
        out.extend_from_slice(&crc.to_le_bytes());
    }
    out.extend_from_slice(&block);
    out.extend_from_slice(&body[old_len..]);
    Some(out)
}

/// `fd->range` after `sam_itr_querys` (`cram_seek_to_refpos`).
#[derive(Clone, Copy)]
struct Range {
    refid: i32,
    start: i64,
    end: i64,
}

/// `cram_filter_container`: copy, drop or re-encode the records of `c` that fall in `rng`.
/// Returns the reference id htslib reports back (`*ref_id`).
fn filter_container(
    input: &CramIn,
    out: &mut CramWriter,
    c: &Container,
    rng: Range,
) -> io::Result<i32> {
    let rid = if rng.refid == -2 { -1 } else { rng.refid };
    if (rid != c.ref_id || rng.start > c.start + c.span - 1) && c.ref_id != -2 {
        return Ok(c.ref_id);
    }
    if c.ref_id == -2
        && let Some((_, _, data, _)) = read_comp_header(c.body(), c.legacy)
        && let Some((E_HUFFMAN, params)) = ds_codec(&data, b"RI")
        && huffman_single(params) == Some(rid)
        && rng.start <= 1
        && rng.end >= (i64::MAX & (0xffff_ffffi64 << 32))
    {
        out.write_raw_container(&c.bytes)?;
        return Ok(rid);
    }
    let mut fixed_ref = -3;
    let mut werr: Option<io::Error> = None;
    input.decode(c, |rec| {
        let tid = rec.tid();
        if fixed_ref == -3 {
            fixed_ref = tid;
        } else if fixed_ref != tid {
            fixed_ref = -2;
        }
        if rng.refid != tid {
            if rng.refid == -2 {
                if tid > -1 {
                    return Ok(true);
                }
            } else if rng.refid > tid || rng.refid == -1 {
                return Ok(true);
            } else {
                return Ok(false);
            }
        }
        let apos = i64::from(rec.pos()) + 1;
        if endpos(rec) < rng.start {
            return Ok(true);
        }
        if apos > rng.end {
            return Ok(false);
        }
        if let Err(e) = out.write_record(rec) {
            werr = Some(e);
            return Ok(false);
        }
        Ok(true)
    })?;
    if let Some(e) = werr {
        return Err(e);
    }
    out.flush_container()?;
    Ok(fixed_ref)
}

/// C `sscanf(s, "%d/%d")` and `"#:%d-%d"`-style parsing: leading blanks, sign, digits.
fn scan_int(s: &str) -> Option<(i32, &str)> {
    let t = s.trim_start();
    let b = t.as_bytes();
    let mut i = usize::from(matches!(b.first(), Some(b'+' | b'-')));
    let digits = b[i..].iter().take_while(|c| c.is_ascii_digit()).count();
    if digits == 0 {
        return None;
    }
    i += digits;
    let v = t[..i].parse::<i64>().unwrap_or(0) as i32;
    Some((v, &t[i..]))
}

/// `sscanf(s, fmt "%d<sep>%d")`: the number of values converted (`-1` for an empty input).
fn scan_pair(s: &str, sep: char) -> (i32, i32, i32) {
    if s.trim_start().is_empty() {
        return (-1, 0, 0);
    }
    let Some((a, rest)) = scan_int(s) else {
        return (0, 0, 0);
    };
    match rest.strip_prefix(sep).and_then(scan_int) {
        Some((b, _)) => (2, a, b),
        None => (1, a, 0),
    }
}

/// How one input ends.
enum Stop {
    Done,
    /// `-p` found nothing to do: stop every input, exit 0.
    Nothing,
    /// An error (already reported): exit 1.
    Fail,
}

/// `first_stdin`: the first input when it is standard input (already read from).
pub fn run(infns: &[String], o: Options, mut first_stdin: Option<BufReader<Box<dyn Read>>>) -> u8 {
    // `cat_check_merge_hdr`
    let mut inputs: Vec<CramIn> = Vec::new();
    let mut new_h: Option<Header> = o.header.clone();
    for name in infns {
        let path = name.split_once("##idx##").map_or(name.as_str(), |(f, _)| f);
        let stdin = if inputs.is_empty() {
            first_stdin.take()
        } else {
            None
        };
        let input = match CramIn::open(path, stdin) {
            Ok(r) => r,
            Err(e)
                if e.kind() == io::ErrorKind::NotFound
                    || e.kind() == io::ErrorKind::PermissionDenied =>
            {
                error(format!("fail to open file '{name}': {e}"));
                return 1;
            }
            Err(e) if e.kind() == io::ErrorKind::Unsupported => {
                error(format!("{name}: {e}"));
                return 1;
            }
            Err(e) => {
                if is_cram(path) {
                    eprintln!(
                        "[cat_check_merge_hdr] ERROR: header reading for file '{name}' filed: {e}."
                    );
                } else {
                    error(format!("File {name} is of different format!"));
                }
                return 1;
            }
        };
        let mut input = input;
        input.name = name.clone();
        if let Some(first) = inputs.first()
            && (first.major, first.minor) != (input.major, input.minor)
        {
            eprintln!("[cat_check_merge_hdr] ERROR: input files have differing version numbers.");
            return 1;
        }
        match &mut new_h {
            None => new_h = Some(input.header.clone()),
            Some(h) => {
                if let Err(m) = merge_rg(h, &input.header) {
                    eprintln!("[cat_check_merge_hdr] ERROR: {m} from file '{name}'");
                    return 1;
                }
                let old = rg_lines(&input.header).unwrap_or_default();
                let new = rg_lines(h).unwrap_or_default();
                if old.len() > 1
                    && new.len() == old.len()
                    && old.iter().zip(&new).any(|(a, b)| a.0 != b.0)
                {
                    eprintln!(
                        "[cat_check_merge_hdr] ERROR: Same size @RG lists but differing order / contents"
                    );
                    return 1;
                }
            }
        }
        inputs.push(input);
    }
    let Some(mut new_h) = new_h else {
        return 1;
    };

    // The output: `sam_open_format(outcram, "wc1", &ga->out)`, then the inputs' version.
    let (major, minor) = (inputs[0].major, inputs[0].minor);
    let mut copts = CramOptions::new(Some(1));
    if let Err(m) = copts.apply(&o.out_opts) {
        eprintln!("{m}");
        error(format!("fail to open output file '{}'", o.out));
        return 1;
    }
    if copts
        .apply(&[("version".to_string(), format!("{major}.{minor}"))])
        .is_err()
    {
        error(format!("CRAM {major}.{minor} output is not supported"));
        return 1;
    }
    // `sam_open_format` drops an `##idx##` suffix (cat writes no index).
    let out_name = o
        .out
        .split_once("##idx##")
        .map_or(o.out.as_str(), |(f, _)| f);
    let out = match samx_core::io::open_output(out_name) {
        Ok(w) => w,
        Err(e) => {
            error(format!("fail to open output file '{}': {e}", o.out));
            return 1;
        }
    };
    let mut w = CramWriter::new(out, out_name, copts, 0);
    if hd_to_top(&mut new_h).is_err() {
        return 1;
    }
    if let Some(cl) = &o.pg
        && new_h.add_pg(cl).is_err()
    {
        return 1;
    }
    if let Err(e) = w.write_header(&new_h) {
        error(format!("Couldn't write header: {e}"));
        return 1;
    }

    let mut ret = 0;
    for input in &mut inputs {
        match cat_one(input, &new_h, &mut w, &o) {
            Stop::Done => {}
            Stop::Nothing => break,
            Stop::Fail => {
                ret = 1;
                break;
            }
        }
    }
    // `sam_close` also after an error: the EOF container ends what was written.
    match w.finish() {
        Ok(_) => ret,
        Err(_) => 1,
    }
}

fn is_cram(path: &str) -> bool {
    let mut head = [0u8; 4];
    samx_core::io::open_stream(path)
        .and_then(|mut f| f.read_exact(&mut head))
        .is_ok()
        && &head == b"CRAM"
}

/// The loop body of `cram_cat` for one input.
fn cat_one(input: &mut CramIn, new_h: &Header, w: &mut CramWriter, o: &Options) -> Stop {
    let name = input.name.clone();
    let werr = |e: io::Error| {
        error(format!("error writing the output: {e}"));
        Stop::Fail
    };
    // RG renumbering for inputs with a single @RG line.
    let old_rg = match rg_lines(&input.header) {
        Some(l) => l,
        None => {
            error(format!("fail to find @RG line in file '{name}'"));
            return Stop::Fail;
        }
    };
    let new_rg = if old_rg.len() == 1 {
        let id = &old_rg[0].0;
        let new_ids: Vec<Vec<u8>> = new_h
            .text()
            .split(|&b| b == b'\n')
            .filter(|l| l.starts_with(b"@RG\t"))
            .filter_map(|l| line_tag(l, b"ID").map(<[u8]>::to_vec))
            .collect();
        match new_ids.iter().position(|n| n == id) {
            Some(i) => i as i32,
            None => {
                error(format!(
                    "fail to find @RG line '{}' in the new header",
                    String::from_utf8_lossy(id)
                ));
                return Stop::Fail;
            }
        }
    } else {
        0
    };

    let (mut cstart, mut cend) = (0i64, 0i64);
    let mut filter_by_cnum = false;
    let mut iter: Option<(i32, i64, i64)> = None;
    let mut rng = Range {
        refid: -2,
        start: 0,
        end: 0,
    };
    let index = if o.reg.is_some() || o.part.is_some() {
        match input.index() {
            Some(ix) => Some(ix),
            None => {
                error("failed to load index");
                return Stop::Fail;
            }
        }
    } else {
        None
    };
    if let (Some(reg), Some(ix)) = (o.reg.as_deref(), index.as_ref()) {
        if let Some(cn) = reg.strip_prefix("#:") {
            // `cram_handle_cnum_region`
            let (n, a, b) = scan_pair(cn, '-');
            let (a, b) = match n {
                0 => {
                    error(format!("ERROR: Malformed region: {reg}"));
                    return Stop::Fail;
                }
                1 => (a, a),
                2 => (a, b),
                _ => return Stop::Fail,
            };
            let nc = ix.containers_between(0, 0).0;
            if i64::from(b) >= nc {
                error(format!(
                    "Too many containers.  The end range should be < {nc}"
                ));
                return Stop::Fail;
            }
            cstart = ix.num2offset(i64::from(a));
            cend = ix.num2offset(i64::from(b));
            if cstart < 0 || cend < 0 {
                return Stop::Fail;
            }
            if input.seek(cstart as u64).is_err() {
                return Stop::Fail;
            }
            filter_by_cnum = true;
        } else {
            // `cram_handle_region`
            let Some((tid, beg, mut end)) = region_span(reg, &input.header) else {
                error(format!("Unable to parse region {reg}"));
                return Stop::Fail;
            };
            if tid == HTS_IDX_NOCOOR || tid == HTS_IDX_START {
                end = 0;
            }
            let Some((s, e)) = ix.extents(tid, beg, end) else {
                error("Failed to query index");
                return Stop::Fail;
            };
            (cstart, cend) = (s, e);
            rng = match tid {
                HTS_IDX_NOCOOR => Range {
                    refid: -1,
                    start: 0,
                    end,
                },
                HTS_IDX_START => Range {
                    refid: -2,
                    start: beg + 1,
                    end,
                },
                _ => Range {
                    refid: tid,
                    start: beg + 1,
                    end,
                },
            };
            iter = Some((tid, beg, end));
            // `sam_itr_querys` seeks to the first container.
            if input.seek(cstart as u64).is_err() {
                return Stop::Fail;
            }
        }
    }
    if let (Some(part), Some(ix)) = (o.part.as_deref(), index.as_ref()) {
        // `cram_subdivide_part`
        let (n, a, b) = scan_pair(part, '/');
        if n != 2 {
            error(format!("malformed region {part}. Should be e.g. '1/10'"));
            return Stop::Fail;
        }
        let cnum1 = ix.offset2num(cstart);
        let cnum2 = ix.offset2num(cend);
        let nc = cnum2 - cnum1 + 1;
        let b = if i64::from(b) > nc { nc } else { i64::from(b) };
        // b = 0 divides by zero as in C: NaN or infinity, so "nothing to do" for any a.
        let cnum_start = ((f64::from(a) - 1.0) * nc as f64 / b as f64) as i32;
        let cnum_end = (f64::from(a) * nc as f64 / b as f64 - 1.0) as i32;
        if cnum_start < 0 || i64::from(cnum_end) >= nc {
            return Stop::Nothing;
        }
        cstart = ix.num2offset(i64::from(cnum_start) + cnum1);
        cend = ix.num2offset(i64::from(cnum_end) + cnum1);
    }
    // `cram_seek` fails for a negative offset (a container number the index lacks).
    if cstart != 0 && (cstart < 0 || input.seek(cstart as u64).is_err()) {
        return Stop::Fail;
    }

    // refid -1 ("*") after the other references.
    let itid = match iter {
        Some((HTS_IDX_NOCOOR, _, _)) => i32::MAX,
        Some((t, _, _)) => t,
        None => 0,
    };
    let mut last_ref_id = -99;
    let mut before_hdr = input.pos as i64;
    // `fd->empty_container`: the last container read was the EOF container.
    let mut empty_container = false;
    loop {
        let c = match input.read_container() {
            Ok(Some(c)) => c,
            Ok(None) => {
                // `cram_read_container` at the end of the input, then `hts_close`'s warning
                // (2.0 files need no EOF container).
                if !empty_container && (input.major, input.minor) != (2, 0) {
                    eprintln!(
                        "[W::hts_close] EOF marker is absent. The input is probably truncated"
                    );
                }
                break;
            }
            Err(e) => {
                error(format!("failed to read a container of '{name}': {e}"));
                return Stop::Fail;
            }
        };
        empty_container = c.is_eof();
        if empty_container {
            continue;
        }
        if new_rg != 0 {
            if o.reg.is_some() {
                error("Cannot specify a region while transcoding RG lines");
                return Stop::Fail;
            }
            let Some(bytes) = transcode_rg(&c, new_rg) else {
                error("Cannot change RG number\n");
                return Stop::Fail;
            };
            if let Err(e) = w.write_raw_container(&bytes) {
                return werr(e);
            }
        } else {
            if o.reg.is_some() && before_hdr > cend {
                break;
            }
            let mut filter = 0;
            if let (Some((_, beg, end)), Some(_)) = (iter, o.reg.as_ref()) {
                let refid = if c.ref_id == -1 { i32::MAX } else { c.ref_id };
                let cend_pos = c.start + c.span;
                if refid > itid || c.start > end {
                    break;
                } else if refid == -2 {
                    filter = 3;
                } else if refid < itid || cend_pos < beg {
                    filter = 2;
                } else if c.start < beg || cend_pos > end {
                    filter = if o.fast { 0 } else { 1 };
                }
            }
            if filter != 0 && last_ref_id == -1 && itid == i32::MAX {
                filter = 0;
            }
            if filter != 0 {
                match filter_container(input, w, &c, rng) {
                    Ok(r) => last_ref_id = r,
                    Err(_) => {
                        error("Couldn't filter container\n");
                        return Stop::Fail;
                    }
                }
            } else if let Err(e) = w.write_raw_container(&c.bytes) {
                return werr(e);
            }
        }
        input.spare = c.bytes;
        before_hdr = input.pos as i64;
        if filter_by_cnum && before_hdr > cend {
            break;
        }
    }
    Stop::Done
}

/// Fuzz helper: container and compression header parsing, RG renumbering and the option
/// scanners on arbitrary bytes. Must never panic.
pub fn fuzz(data: &[u8]) {
    let text = String::from_utf8_lossy(data);
    let _ = scan_pair(&text, '/');
    let _ = scan_pair(&text, '-');
    // The bytes as a container body (compression header first).
    let c = Container {
        bytes: data.to_vec(),
        hdr_len: 0,
        length: data.len() as i32,
        ref_id: 0,
        start: 1,
        span: 1,
        n_records: 1,
        record_counter: 0,
        bases: 1,
        n_blocks: 1,
        landmarks: vec![0],
        legacy: data.first().is_some_and(|b| b & 1 == 1),
    };
    let _ = transcode_rg(&c, 3);
    if let Some((_, _, d, _)) = read_comp_header(data, c.legacy) {
        let _ = ds_codec(&d, b"RI").map(|(_, p)| huffman_single(p));
    }
    // The bytes as a CRAM stream: header, containers, a decoded one.
    let pipe: Box<dyn Read> = Box::new(Cursor::new(data.to_vec()));
    if let Ok(mut r) = CramIn::open("-", Some(BufReader::new(pipe))) {
        for _ in 0..4 {
            match r.read_container() {
                Ok(Some(c)) => {
                    let _ = transcode_rg(&c, 1);
                    let _ = r.decode(&c, |_| Ok(true));
                }
                _ => break,
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(name: &str) -> String {
        format!(
            "{}/../../tests/data/small/cat/{name}",
            env!("CARGO_MANIFEST_DIR")
        )
    }

    #[test]
    fn scans_like_sscanf() {
        assert_eq!(scan_pair("1/10", '/'), (2, 1, 10));
        assert_eq!(scan_pair(" 2 / 3", '/'), (1, 2, 0));
        assert_eq!(scan_pair("2/ 3", '/'), (2, 2, 3));
        assert_eq!(scan_pair("x", '/'), (0, 0, 0));
        assert_eq!(scan_pair("", '-'), (-1, 0, 0));
        assert_eq!(scan_pair("3", '-'), (1, 3, 0));
        assert_eq!(scan_pair("-1-2", '-'), (2, -1, 2));
    }

    #[test]
    fn container_numbers_and_offsets() {
        let input = CramIn::open(&fixture("multi_nr.cram"), None).expect("open");
        let ix = input.index().expect("index");
        let offs: Vec<i64> = (0..7).map(|n| ix.num2offset(n)).collect();
        assert_eq!(offs, [279, 10330, 13700, 23752, 28750, 38803, -1]);
        assert_eq!(ix.offset2num(0), 0);
        assert_eq!(ix.offset2num(10330), 1);
        assert_eq!(ix.offset2num(10331), 2);
        assert_eq!(ix.offset2num(38804), -1);
        assert_eq!(ix.containers_between(0, 0).0, 6);
    }

    #[test]
    fn reads_containers_and_renumbers_rg() {
        let mut input = CramIn::open(&fixture("multi_er.cram"), None).expect("open");
        assert_eq!((input.major, input.minor), (3, 1));
        let c = input.read_container().expect("read").expect("container");
        assert_eq!((c.ref_id, c.n_records), (0, 100));
        let (_, _, data, _) = read_comp_header(c.body(), false).expect("compression header");
        let (codec, params) = ds_codec(&data, b"RG").expect("RG series");
        assert_eq!((codec, huffman_single(params)), (E_HUFFMAN, Some(0)));

        let bytes = transcode_rg(&c, 200).expect("renumbered");
        let reread = |bytes: &[u8]| {
            let mut stream = input.prefix.clone();
            stream.extend_from_slice(bytes);
            let src: Box<dyn Read> = Box::new(Cursor::new(stream));
            let mut r = CramIn::open("-", Some(BufReader::new(src))).expect("open");
            let t = r.read_container().expect("read").expect("container");
            (r, t)
        };
        let (_, t) = reread(&bytes);
        assert_eq!(t.bytes, bytes);
        assert_eq!(t.landmarks.len(), c.landmarks.len());
        let (_, _, data, _) = read_comp_header(t.body(), false).expect("compression header");
        let (_, params) = ds_codec(&data, b"RG").expect("RG series");
        assert_eq!(huffman_single(params), Some(200));
        // 0 again (the header has one read group): the slices are untouched, every record
        // still decodes.
        let (r, t) = reread(&transcode_rg(&c, 0).expect("renumbered"));
        let mut n = 0;
        r.decode(&t, |_| {
            n += 1;
            Ok(true)
        })
        .expect("decode");
        assert_eq!(n, 100);
    }
}
