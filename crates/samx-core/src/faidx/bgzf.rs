//! Byte-level BGZF/plain file access with the semantics `faidx` needs from htslib's `BGZF`:
//! a sequential `getc` with an uncompressed-offset counter (`bgzf_utell`), on-the-fly `.gzi`
//! construction while reading, `.gzi`-driven random access (`bgzf_useek`), and a block writer
//! that records the `.gzi` of what it writes.

use crate::io::ByteStream;
use std::io::{self, BufReader, Read, Seek, SeekFrom, Write};

use flate2::{Crc, Decompress, FlushDecompress, Status};

/// Maximum uncompressed bytes per BGZF block written by htslib (`BGZF_BLOCK_SIZE`).
pub const BLOCK_SIZE: usize = 0xff00;
/// Maximum uncompressed size of a block (`BGZF_MAX_BLOCK_SIZE`).
const MAX_BLOCK_SIZE: usize = 0x10000;
const HEADER_LEN: usize = 18;
const FOOTER_LEN: usize = 8;

/// The EOF marker block htslib appends on close.
pub const EOF_BLOCK: [u8; 28] = [
    0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0x1b, 0, 0x03, 0, 0,
    0, 0, 0, 0, 0, 0, 0,
];

/// How a file is compressed (`bgzf_compression`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FileKind {
    Plain,
    Gzip,
    Bgzf,
}

/// One `.gzi` record: compressed block start and the uncompressed offset it begins at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GziEntry {
    pub caddr: u64,
    pub uaddr: u64,
}

/// Serialise a `.gzi` (`bgzf_index_dump_hfile`): `entries[0]` is the first block (always at
/// (0, 0)) and is not written.
pub fn gzi_bytes(entries: &[GziEntry]) -> Vec<u8> {
    let n = entries.len().saturating_sub(1) as u64;
    let mut out = Vec::with_capacity(8 + 16 * n as usize);
    out.extend_from_slice(&n.to_le_bytes());
    for e in entries.iter().skip(1) {
        out.extend_from_slice(&e.caddr.to_le_bytes());
        out.extend_from_slice(&e.uaddr.to_le_bytes());
    }
    out
}

/// Parse a `.gzi` (`bgzf_index_load_hfile`). The result starts with the implicit (0, 0) entry.
pub fn parse_gzi(data: &[u8]) -> Result<Vec<GziEntry>, String> {
    let bad = || "Error reading index".to_string();
    let head: [u8; 8] = data
        .get(..8)
        .ok_or_else(bad)?
        .try_into()
        .map_err(|_| bad())?;
    let x = u64::from_le_bytes(head);
    if x >= (u64::MAX / 16 / 2) {
        return Err(bad());
    }
    let need = (x as usize)
        .checked_mul(16)
        .and_then(|n| n.checked_add(8))
        .ok_or_else(bad)?;
    if data.len() < need {
        return Err(bad());
    }
    let mut v = Vec::with_capacity(x as usize + 1);
    v.push(GziEntry { caddr: 0, uaddr: 0 });
    for i in 0..x as usize {
        let o = 8 + i * 16;
        let c = u64::from_le_bytes(data[o..o + 8].try_into().map_err(|_| bad())?);
        let u = u64::from_le_bytes(data[o + 8..o + 16].try_into().map_err(|_| bad())?);
        v.push(GziEntry { caddr: c, uaddr: u });
    }
    Ok(v)
}

fn le16(b: &[u8]) -> usize {
    usize::from(b[0]) | (usize::from(b[1]) << 8)
}

enum BlockErr {
    /// Not BGZF but a gzip member (htslib switches to gzip mode, which cannot be indexed/seeked).
    Gzip,
    /// A `bgzf_read_block` failure.
    Other(String),
    /// A `bgzf_uncompress` failure.
    Uncompress(String),
}

/// Read as many bytes as available into `buf` (`hread` semantics).
/// `read_n` reads at least this much from a plain file directly (see `read_direct`).
const DIRECT_MIN: usize = 1 << 16;

fn read_full(r: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// A readable FASTA/FASTQ file, plain or BGZF.
pub struct ByteReader {
    file: BufReader<ByteStream>,
    kind: FileKind,
    /// Current decompressed (or plain chunk) data.
    buf: Vec<u8>,
    pos: usize,
    /// Uncompressed offset of `buf[0]`.
    base: u64,
    /// Compressed offset of the next block to read (BGZF).
    next: u64,
    at_eof: bool,
    failed: bool,
    gzip_seen: bool,
    build_gzi: bool,
    gzi: Vec<GziEntry>,
    ublock: u64,
    /// `.gzi` entries used for random access.
    seek_gzi: Option<Vec<GziEntry>>,
    last_error: Option<String>,
}

impl ByteReader {
    pub fn open(path: impl AsRef<std::path::Path>) -> io::Result<Self> {
        let s = path.as_ref().to_string_lossy();
        let mut f = crate::io::open_stream(&s)?;
        if f.is_dir()? {
            return Err(io::Error::other("Is a directory"));
        }
        let mut magic = [0u8; HEADER_LEN];
        let n = read_full(&mut f, &mut magic)?;
        f.seek(SeekFrom::Start(0))?;
        let compressed = n == HEADER_LEN && magic[0] == 0x1f && magic[1] == 0x8b;
        let kind = if !compressed {
            FileKind::Plain
        } else if (magic[3] & 4) != 0 && &magic[12..16] == b"BC\x02\x00" {
            FileKind::Bgzf
        } else {
            FileKind::Gzip
        };
        Ok(Self {
            file: BufReader::with_capacity(1 << 16, f),
            kind,
            buf: Vec::new(),
            pos: 0,
            base: 0,
            next: 0,
            at_eof: false,
            failed: false,
            gzip_seen: false,
            build_gzi: false,
            gzi: Vec::new(),
            ublock: 0,
            seek_gzi: None,
            last_error: None,
        })
    }

    pub fn kind(&self) -> FileKind {
        self.kind
    }

    /// Record a `.gzi` while reading sequentially (`bgzf_index_build_init`).
    pub fn build_gzi(&mut self) {
        self.build_gzi = true;
    }

    /// The `.gzi` entries recorded so far (first entry is the block at (0, 0)).
    pub fn built_gzi(&self) -> &[GziEntry] {
        &self.gzi
    }

    /// True if the file is gzip rather than BGZF.
    pub fn saw_gzip(&self) -> bool {
        self.gzip_seen || self.kind == FileKind::Gzip
    }

    pub fn set_seek_gzi(&mut self, g: Vec<GziEntry>) {
        self.seek_gzi = Some(g);
    }

    /// True if reading hit a real error (not just EOF): `bgzf_close` then reports failure.
    pub fn had_error(&self) -> bool {
        self.failed
    }

    pub fn last_error(&self) -> Option<&str> {
        self.last_error.as_deref()
    }

    /// Uncompressed offset of the next byte (`bgzf_utell`).
    pub fn utell(&self) -> u64 {
        self.base.wrapping_add(self.pos as u64)
    }

    fn read_bgzf_block(&mut self) -> Result<Option<(Vec<u8>, u64)>, BlockErr> {
        loop {
            let start = self.next;
            let mut h = [0u8; HEADER_LEN];
            let n = read_full(&mut self.file, &mut h).map_err(|_| {
                BlockErr::Other(format!("Failed to read BGZF header at offset {start}"))
            })?;
            if n == 0 {
                return Ok(None);
            }
            if n != HEADER_LEN {
                return Err(BlockErr::Other(format!(
                    "Failed to read BGZF header at offset {start}"
                )));
            }
            if h[0] != 31 || h[1] != 139 || h[2] != 8 {
                return Err(BlockErr::Other(format!(
                    "Invalid BGZF header at offset {start}"
                )));
            }
            let is_bgzf = (h[3] & 4) != 0
                && le16(&h[10..12]) == 6
                && h[12] == b'B'
                && h[13] == b'C'
                && le16(&h[14..16]) == 2;
            if !is_bgzf {
                return Err(BlockErr::Gzip);
            }
            let block_len = le16(&h[16..18]) + 1;
            if block_len < HEADER_LEN {
                return Err(BlockErr::Other(format!(
                    "Invalid BGZF block length at offset {start}"
                )));
            }
            let mut cdata = vec![0u8; block_len - HEADER_LEN];
            let got = read_full(&mut self.file, &mut cdata).map_or(-1, |g| g as i64);
            if got != cdata.len() as i64 {
                return Err(BlockErr::Other(format!(
                    "Failed to read BGZF block data at offset {start} expected {} bytes; hread returned {got}",
                    cdata.len()
                )));
            }
            self.next = start + block_len as u64;
            // `bgzf_uncompress` (libdeflate): 1 for bad data, 3 when it does not fit a block.
            let inflate_failed =
                |code: u8| BlockErr::Uncompress(format!("Inflate operation failed: {code}"));
            if cdata.len() < FOOTER_LEN {
                return Err(inflate_failed(1));
            }
            let crc = u32::from_le_bytes([
                cdata[cdata.len() - 8],
                cdata[cdata.len() - 7],
                cdata[cdata.len() - 6],
                cdata[cdata.len() - 5],
            ]);
            let mut out = vec![0u8; MAX_BLOCK_SIZE];
            let mut d = Decompress::new(false);
            let status = d
                .decompress(
                    &cdata[..cdata.len() - FOOTER_LEN],
                    &mut out,
                    FlushDecompress::Finish,
                )
                .map_err(|_| inflate_failed(1))?;
            if status != Status::StreamEnd {
                return Err(inflate_failed(
                    if d.total_out() as usize == MAX_BLOCK_SIZE {
                        3
                    } else {
                        1
                    },
                ));
            }
            out.truncate(d.total_out() as usize);
            let mut c = Crc::new();
            c.update(&out);
            if c.sum() != crc {
                return Err(BlockErr::Uncompress("CRC32 checksum mismatch".into()));
            }
            if out.is_empty() {
                continue; // empty block (e.g. the EOF marker): skipped
            }
            return Ok(Some((out, start)));
        }
    }

    /// Load the next chunk into `buf`. Returns false at EOF or on error.
    fn refill(&mut self) -> bool {
        if self.failed || self.at_eof {
            return false;
        }
        self.base = self.base.wrapping_add(self.buf.len() as u64);
        self.buf.clear();
        self.pos = 0;
        match self.kind {
            FileKind::Plain => {
                let mut chunk = vec![0u8; 1 << 16];
                match read_full(&mut self.file, &mut chunk) {
                    Ok(0) => {
                        self.at_eof = true;
                        false
                    }
                    Ok(n) => {
                        chunk.truncate(n);
                        self.buf = chunk;
                        true
                    }
                    Err(e) => {
                        self.failed = true;
                        self.last_error = Some(e.to_string());
                        false
                    }
                }
            }
            FileKind::Gzip => {
                self.failed = true;
                false
            }
            FileKind::Bgzf => match self.read_bgzf_block() {
                Ok(None) => {
                    self.at_eof = true;
                    false
                }
                Ok(Some((data, caddr))) => {
                    if self.build_gzi {
                        self.gzi.push(GziEntry {
                            caddr,
                            uaddr: self.ublock,
                        });
                        self.ublock += data.len() as u64;
                    }
                    self.buf = data;
                    true
                }
                Err(BlockErr::Gzip) => {
                    self.gzip_seen = true;
                    self.failed = true;
                    false
                }
                Err(BlockErr::Other(m)) => self.fail_logged("bgzf_read_block", m),
                Err(BlockErr::Uncompress(m)) => self.fail_logged("bgzf_uncompress", m),
            },
        }
    }

    /// A logged read failure (`refill` then returns false).
    fn fail_logged(&mut self, func: &str, m: String) -> bool {
        super::index::log_error(func, &m);
        self.last_error = Some(m);
        self.failed = true;
        false
    }

    /// `bgzf_getc`: next byte, or `None` at EOF/error.
    #[inline]
    pub fn getc(&mut self) -> Option<u8> {
        if self.pos >= self.buf.len() && !self.refill() {
            return None;
        }
        let c = self.buf[self.pos];
        self.pos += 1;
        Some(c)
    }

    /// `bgzf_useek`: position at uncompressed offset `u`.
    pub fn useek(&mut self, u: u64) -> Result<(), String> {
        if self.kind == FileKind::Gzip {
            return Err("seek in gzip file".into());
        }
        self.failed = false;
        self.at_eof = false;
        if u >= self.base && u - self.base < self.buf.len() as u64 {
            self.pos = (u - self.base) as usize;
            return Ok(());
        }
        match self.kind {
            FileKind::Plain => {
                self.file
                    .seek(SeekFrom::Start(u))
                    .map_err(|e| e.to_string())?;
                self.buf.clear();
                self.pos = 0;
                self.base = u;
                Ok(())
            }
            FileKind::Bgzf => {
                let g = self.seek_gzi.as_ref().ok_or("no .gzi index")?;
                let (mut ilo, mut ihi) = (0usize, g.len().wrapping_sub(1));
                while ilo <= ihi && ihi != usize::MAX {
                    let i = ilo + (ihi - ilo) / 2;
                    if u < g[i].uaddr {
                        ihi = i.wrapping_sub(1);
                    } else {
                        ilo = i + 1;
                    }
                }
                let i = ilo.saturating_sub(1);
                let e = *g.get(i).ok_or("empty .gzi index")?;
                self.file
                    .seek(SeekFrom::Start(e.caddr))
                    .map_err(|e| e.to_string())?;
                self.next = e.caddr;
                self.buf.clear();
                self.pos = 0;
                self.base = e.uaddr;
                if !self.refill() {
                    return Err("Failed to retrieve block".into());
                }
                self.base = e.uaddr;
                if u > e.uaddr {
                    let offset = u - e.uaddr;
                    if offset > self.buf.len() as u64 {
                        return Err("offset outside the available data".into());
                    }
                    self.pos = offset as usize;
                }
                Ok(())
            }
            FileKind::Gzip => Err("seek in gzip file".into()),
        }
    }

    /// `bgzf_read`: read up to `n` bytes (fewer at EOF or on error).
    /// `refill`'s plain-file read, `want` bytes appended to `out` (fewer at the end of the file
    /// or on an error, which is recorded as `refill` records it).
    fn read_direct(&mut self, want: usize, out: &mut Vec<u8>) -> usize {
        if self.failed || self.at_eof {
            return 0;
        }
        self.base = self.base.wrapping_add(self.buf.len() as u64);
        self.buf.clear();
        self.pos = 0;
        let before = out.len();
        // `read_to_end` retries `Interrupted` and grows `out` only as data arrives.
        let r = (&mut self.file).take(want as u64).read_to_end(out);
        let k = out.len() - before;
        self.base = self.base.wrapping_add(k as u64);
        match r {
            Ok(_) if k < want => self.at_eof = true,
            Ok(_) => {}
            Err(e) => {
                self.failed = true;
                self.last_error = Some(e.to_string());
            }
        }
        k
    }

    pub fn read_n(&mut self, n: usize, out: &mut Vec<u8>) -> usize {
        let mut got = 0;
        while got < n {
            if self.pos >= self.buf.len() {
                // A long read from a plain file goes straight into `out`'s spare capacity: no
                // chunk buffer to zero and copy (a whole chromosome is tens of megabytes).
                if self.kind == FileKind::Plain && n - got >= DIRECT_MIN {
                    let want = n - got;
                    let k = self.read_direct(want, out);
                    got += k;
                    if k < want {
                        break;
                    }
                    continue;
                }
                if !self.refill() {
                    break;
                }
            }
            let take = (n - got).min(self.buf.len() - self.pos);
            out.extend_from_slice(&self.buf[self.pos..self.pos + take]);
            self.pos += take;
            got += take;
        }
        got
    }
}

/// Output sink: uncompressed, or BGZF with optional `.gzi` recording.
pub struct Writer {
    sink: Box<dyn Write>,
    bgzf: Option<BgzfState>,
}

struct BgzfState {
    level: u8,
    block: Vec<u8>,
    caddr: u64,
    uaddr: u64,
    gzi: Option<Vec<GziEntry>>,
}

impl Writer {
    pub fn plain(sink: Box<dyn Write>) -> Self {
        Self { sink, bgzf: None }
    }

    /// `level`: htslib's compression level digit (0 = stored blocks).
    pub fn bgzf(sink: Box<dyn Write>, level: u8, build_gzi: bool) -> Self {
        Self {
            sink,
            bgzf: Some(BgzfState {
                level,
                block: Vec::with_capacity(BLOCK_SIZE),
                caddr: 0,
                uaddr: 0,
                gzi: build_gzi.then(Vec::new),
            }),
        }
    }

    pub fn is_bgzf(&self) -> bool {
        self.bgzf.is_some()
    }

    pub fn write_all(&mut self, mut data: &[u8]) -> io::Result<()> {
        let Some(st) = self.bgzf.as_mut() else {
            return self.sink.write_all(data);
        };
        while !data.is_empty() {
            let take = (BLOCK_SIZE - st.block.len()).min(data.len());
            st.block.extend_from_slice(&data[..take]);
            data = &data[take..];
            if st.block.len() == BLOCK_SIZE {
                st.flush_block(&mut self.sink)?;
            }
        }
        Ok(())
    }

    /// `bgzf_flush`: compress any pending partial block.
    pub fn flush(&mut self) -> io::Result<()> {
        if let Some(st) = self.bgzf.as_mut()
            && !st.block.is_empty()
        {
            st.flush_block(&mut self.sink)?;
        }
        self.sink.flush()
    }

    /// The `.gzi` entries recorded so far (flush first).
    pub fn gzi(&self) -> Option<&[GziEntry]> {
        self.bgzf.as_ref().and_then(|s| s.gzi.as_deref())
    }

    /// `bgzf_close`: flush, write the EOF block for BGZF.
    pub fn close(&mut self) -> io::Result<()> {
        self.flush()?;
        if self.bgzf.is_some() {
            self.sink.write_all(&EOF_BLOCK)?;
        }
        self.sink.flush()
    }
}

impl BgzfState {
    fn flush_block(&mut self, sink: &mut Box<dyn Write>) -> io::Result<()> {
        let comp = compress_block(&self.block, self.level)?;
        if let Some(g) = self.gzi.as_mut() {
            g.push(GziEntry {
                caddr: self.caddr,
                uaddr: self.uaddr,
            });
        }
        sink.write_all(&comp)?;
        self.caddr += comp.len() as u64;
        self.uaddr += self.block.len() as u64;
        self.block.clear();
        Ok(())
    }
}

/// One BGZF block for `data` (non-empty, at most [`BLOCK_SIZE`] bytes).
pub fn compress_block(data: &[u8], level: u8) -> io::Result<Vec<u8>> {
    let mut out = vec![
        0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 0x06, 0, 0x42, 0x43, 0x02, 0, 0, 0,
    ];
    if level == 0 {
        // A single stored deflate block, as htslib does.
        out.push(1);
        let len = data.len() as u16;
        out.extend_from_slice(&len.to_le_bytes());
        out.extend_from_slice(&(!len).to_le_bytes());
        out.extend_from_slice(data);
    } else {
        // htslib's libdeflate path (`bgzf_compress`): zlib-style levels map onto libdeflate's
        // 1..12, and the same libdeflate version as the reference gives the same bytes.
        const LVL_MAP: [i32; 10] = [0, 1, 2, 3, 5, 6, 7, 8, 10, 12];
        let mut c = crate::index::deflate::Compressor::new(LVL_MAP[usize::from(level.min(9))]);
        let mut buf = vec![0u8; MAX_BLOCK_SIZE - 18 - 8];
        let n = c
            .deflate_compress(data, &mut buf)
            .ok_or_else(|| io::Error::other("Call to libdeflate_deflate_compress failed"))?;
        out.extend_from_slice(&buf[..n]);
    }
    let mut crc = Crc::new();
    crc.update(data);
    out.extend_from_slice(&crc.sum().to_le_bytes());
    out.extend_from_slice(&(data.len() as u32).to_le_bytes());
    let total = out.len();
    if total > MAX_BLOCK_SIZE {
        return Err(io::Error::other("Deflate block too large"));
    }
    out[16..18].copy_from_slice(&((total - 1) as u16).to_le_bytes());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gzi_roundtrip() {
        let e = vec![
            GziEntry { caddr: 0, uaddr: 0 },
            GziEntry {
                caddr: 100,
                uaddr: 65280,
            },
        ];
        let b = gzi_bytes(&e);
        assert_eq!(b.len(), 24);
        assert_eq!(parse_gzi(&b).unwrap(), e);
        assert!(parse_gzi(&b[..10]).is_err());
        assert!(parse_gzi(&[]).is_err());
    }

    #[test]
    fn block_roundtrip() {
        for level in [0u8, 1, 4, 9] {
            let data: Vec<u8> = (0..50000u32).map(|i| (i % 251) as u8).collect();
            let mut file = compress_block(&data, level).unwrap();
            file.extend_from_slice(&EOF_BLOCK);
            let path =
                std::env::temp_dir().join(format!("samx-bgzf-test-{level}-{}", std::process::id()));
            std::fs::write(&path, &file).unwrap();
            let mut r = ByteReader::open(path.to_str().unwrap()).unwrap();
            assert_eq!(r.kind(), FileKind::Bgzf);
            let mut got = Vec::new();
            r.read_n(1 << 20, &mut got);
            assert_eq!(got, data);
            std::fs::remove_file(&path).ok();
        }
    }
}
