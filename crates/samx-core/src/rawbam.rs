//! Undecoded BAM records for per-base tools (`depth`, `coverage`).
//!
//! The BGZF stream is read with the htslib-semantics reader (libdeflate, optional inflate
//! threads) and each record is handed out as its raw bytes after the length check htslib's
//! `bam_read1` does, so per-record cost is a copy instead of a full noodles record decode.
//! Region queries use the BAI/CSI index like htslib's `sam_itr_querys`.

use std::io::{self, BufRead, BufReader, Read, Seek};

use noodles::csi::BinningIndex;

use crate::index::bgzf::Reader as BgzfReader;

/// One `@SQ` entry from the binary BAM reference list.
#[derive(Clone, Debug)]
pub struct RefSeq {
    pub name: Vec<u8>,
    pub len: i64,
}

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

fn le_u32(b: &[u8], at: usize) -> u32 {
    u32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

/// Sequential reader of raw BAM records.
pub struct RawBamReader<R> {
    bgzf: BgzfReader<R>,
}

impl<R: Read> RawBamReader<R> {
    /// `threads` extra inflate threads (`-@`), 0 = inflate on this thread.
    pub fn new(inner: R, threads: usize) -> Self {
        Self {
            bgzf: BgzfReader::with_threads(inner, threads.min(64) as i32),
        }
    }

    fn read_exact_or(&mut self, buf: &mut [u8], what: &str) -> io::Result<()> {
        if self.bgzf.read(buf)? != buf.len() {
            return Err(bad(format!("truncated BAM {what}")));
        }
        Ok(())
    }

    /// Read exactly `len` bytes into `buf`. Large lengths grow the buffer with the data actually
    /// there, so a corrupt length field cannot allocate gigabytes before the stream runs out.
    fn read_vec(&mut self, buf: &mut Vec<u8>, len: usize, what: &str) -> io::Result<()> {
        if len <= 1 << 20 {
            buf.resize(len, 0);
            return self.read_exact_or(buf, what);
        }
        buf.clear();
        (&mut self.bgzf).take(len as u64).read_to_end(buf)?;
        if buf.len() != len {
            return Err(bad(format!("truncated BAM {what}")));
        }
        Ok(())
    }

    /// `bam_hdr_read`: the header text and the binary reference list. Like htslib it warns
    /// first when the file it was opened from has no EOF marker, and logs a BGZF failure
    /// (`Invalid BAM binary header` when the magic number could not be read).
    pub fn read_header(&mut self) -> io::Result<(Vec<u8>, Vec<RefSeq>)> {
        self.bgzf.warn_if_eof_absent();
        let mut magic_read = false;
        let res = self.read_header_fields(&mut magic_read);
        if let Err(e) = &res
            && crate::index::bgzf::BgzfError::of(e).is_some()
        {
            crate::hts_log::error_lines(&e.to_string());
            crate::hts_log::error(
                "bam_hdr_read",
                if magic_read {
                    "Error reading BGZF stream"
                } else {
                    "Invalid BAM binary header"
                },
            );
        }
        res
    }

    fn read_header_fields(&mut self, magic_read: &mut bool) -> io::Result<(Vec<u8>, Vec<RefSeq>)> {
        let mut magic = [0u8; 4];
        self.read_exact_or(&mut magic, "header")?;
        *magic_read = true;
        if &magic != b"BAM\x01" {
            return Err(bad("invalid BAM binary header"));
        }
        let mut n = [0u8; 4];
        self.read_exact_or(&mut n, "header")?;
        let l_text = i32::from_le_bytes(n);
        if l_text < 0 {
            return Err(bad("invalid BAM header length"));
        }
        let mut text = Vec::new();
        self.read_vec(&mut text, l_text as usize, "header")?;
        self.read_exact_or(&mut n, "header")?;
        let n_ref = i32::from_le_bytes(n);
        if n_ref < 0 {
            return Err(bad("invalid BAM reference count"));
        }
        let mut refs = Vec::with_capacity(n_ref.min(1 << 16) as usize);
        for _ in 0..n_ref {
            self.read_exact_or(&mut n, "header")?;
            let l_name = u32::from_le_bytes(n);
            if l_name == 0 || l_name > (1 << 24) {
                return Err(bad("invalid BAM reference name length"));
            }
            let mut name = Vec::new();
            self.read_vec(&mut name, l_name as usize, "header")?;
            if let Some(z) = name.iter().position(|&b| b == 0) {
                name.truncate(z);
            }
            self.read_exact_or(&mut n, "header")?;
            refs.push(RefSeq {
                name,
                len: i64::from(u32::from_le_bytes(n)),
            });
        }
        // htslib takes the text's LN when the binary length field overflowed (>= 2^32).
        apply_text_sq_lengths(&text, &mut refs);
        Ok((text, refs))
    }

    /// Read the next record's bytes (everything after `block_size`) into `buf`, checked like
    /// htslib `bam_read1`. `Ok(false)` at end of file.
    pub fn read_record(&mut self, buf: &mut Vec<u8>) -> io::Result<bool> {
        // Fast path: the whole record is inside the current inflated block.
        let avail = self.bgzf.fill_buf()?;
        let block_len = match avail.first_chunk::<4>().map(|n| i32::from_le_bytes(*n)) {
            Some(l) if l >= 32 && avail.len() - 4 >= l as usize => {
                let l = l as usize;
                buf.clear();
                buf.extend_from_slice(&avail[4..4 + l]);
                self.bgzf.consume(4 + l);
                l as i32
            }
            _ => {
                let mut n = [0u8; 4];
                let got = self.bgzf.read(&mut n)?;
                if got == 0 {
                    return Ok(false);
                }
                if got != 4 {
                    return Err(bad("truncated BAM record"));
                }
                let block_len = i32::from_le_bytes(n);
                if block_len < 32 {
                    return Err(bad("invalid BAM record length"));
                }
                self.read_vec(buf, block_len as usize, "record")?;
                block_len
            }
        };
        let l_qname = u64::from(buf[8]);
        let n_cigar = u64::from(u16::from_le_bytes([buf[12], buf[13]]));
        let l_qseq = le_i32(buf, 16);
        if l_qseq < 0 || l_qname < 1 {
            return Err(bad("invalid BAM record"));
        }
        let l_qseq = l_qseq as u64;
        let extranul = (4 - l_qname % 4) % 4;
        if (n_cigar << 2) + l_qname + extranul + l_qseq.div_ceil(2) + l_qseq
            > block_len as u64 - 32 + extranul
        {
            return Err(bad("invalid BAM record"));
        }
        Ok(true)
    }

    /// Virtual file offset of the next record.
    pub fn tell(&self) -> u64 {
        self.bgzf.tell()
    }
}

impl<R: Read + Seek> RawBamReader<R> {
    pub fn seek(&mut self, voffset: u64) -> io::Result<()> {
        self.bgzf.seek_virtual(voffset)
    }
}

/// Field access on a raw record (the bytes [`RawBamReader::read_record`] returns).
#[derive(Clone, Copy)]
pub struct RawRecord<'a>(pub &'a [u8]);

/// htslib `bam_cigar_type`: bit 1 = consumes query, bit 2 = consumes reference.
pub fn cigar_type(op: u32) -> u32 {
    (0x3C1A7 >> ((op & 0xf) << 1)) & 3
}

impl<'a> RawRecord<'a> {
    pub fn tid(&self) -> i32 {
        le_i32(self.0, 0)
    }
    pub fn pos(&self) -> i64 {
        i64::from(le_i32(self.0, 4))
    }
    pub fn mapq(&self) -> u8 {
        self.0[9]
    }
    fn l_qname(&self) -> usize {
        usize::from(self.0[8])
    }
    pub fn flag(&self) -> u16 {
        u16::from_le_bytes([self.0[14], self.0[15]])
    }
    fn n_cigar(&self) -> usize {
        usize::from(u16::from_le_bytes([self.0[12], self.0[13]]))
    }
    pub fn l_qseq(&self) -> usize {
        le_i32(self.0, 16) as usize
    }
    pub fn mtid(&self) -> i32 {
        le_i32(self.0, 20)
    }
    pub fn mpos(&self) -> i64 {
        i64::from(le_i32(self.0, 24))
    }
    /// Read name up to its NUL.
    pub fn qname(&self) -> &'a [u8] {
        let n = &self.0[32..32 + self.l_qname()];
        let z = n.iter().position(|&b| b == 0).unwrap_or(n.len());
        &n[..z]
    }
    fn cigar_start(&self) -> usize {
        32 + self.l_qname()
    }
    /// Stored CIGAR as little-endian u32 words.
    pub fn stored_cigar(&self) -> &'a [u8] {
        let s = self.cigar_start();
        &self.0[s..s + 4 * self.n_cigar()]
    }
    fn seq_start(&self) -> usize {
        self.cigar_start() + 4 * self.n_cigar()
    }
    /// Base qualities (0xFF-filled when the record has none, as stored).
    pub fn qual(&self) -> &'a [u8] {
        let s = self.seq_start() + self.l_qseq().div_ceil(2);
        &self.0[s..s + self.l_qseq()]
    }
    fn aux(&self) -> &'a [u8] {
        let s = self.seq_start() + self.l_qseq().div_ceil(2) + self.l_qseq();
        &self.0[s..]
    }

    /// The record's CIGAR as htslib sees it after `bam_read1`: a `<l_qseq>S` placeholder plus a
    /// `CG:B:I` tag (CIGARs over 65535 operations) gives the tag's operations. Errors where
    /// `bam_read1` fails: unreadable aux data while looking for `CG`, or a CIGAR whose query
    /// length differs from SEQ on a mapped record.
    pub fn cigar(&self) -> io::Result<&'a [u8]> {
        let stored = self.stored_cigar();
        let l_qseq = self.l_qseq() as u32;
        let placeholder = 4 | (l_qseq << 4);
        if !stored.is_empty()
            && le_u32(stored, 0) == placeholder
            && self.tid() >= 0
            && self.pos() >= 0
        {
            match find_aux(self.aux(), b"CG")? {
                Some(v) if v.len() >= 6 && v[0] == b'B' && (v[1] == b'I' || v[1] == b'i') => {
                    let n = le_u32(v, 2);
                    let words = (n as usize).saturating_mul(4);
                    if n as usize >= self.n_cigar() && n < 1 << 29 && v.len() >= 6 + words {
                        let cg = &v[6..6 + words];
                        if l_qseq != 0 && n != 0 && cigar_qlen(cg) != i64::from(l_qseq) {
                            return Err(bad("CIGAR and query sequence are of different length"));
                        }
                        return Ok(cg);
                    }
                }
                _ => {}
            }
        }
        if !stored.is_empty() && l_qseq > 0 && self.flag() & 4 == 0 {
            let ql = cigar_qlen(stored);
            if ql != i64::from(l_qseq) {
                return Err(bad(format!(
                    "CIGAR and query sequence lengths differ for {}",
                    String::from_utf8_lossy(self.qname())
                )));
            }
        }
        Ok(stored)
    }
}

/// `bam_cigar2qlen` over little-endian CIGAR words.
pub fn cigar_qlen(cigar: &[u8]) -> i64 {
    cigar
        .as_chunks::<4>()
        .0
        .iter()
        .map(|w| u32::from_le_bytes(*w))
        .filter(|&c| cigar_type(c & 0xf) & 1 != 0)
        .map(|c| i64::from(c >> 4))
        .sum()
}

/// `bam_aux_get`: the value bytes (type byte first) of `tag`, `None` if absent; an error for
/// aux data htslib can't walk.
fn find_aux<'a>(mut aux: &'a [u8], tag: &[u8; 2]) -> io::Result<Option<&'a [u8]>> {
    let corrupt = || bad("corrupt aux data");
    while aux.len() >= 3 {
        let ty = aux[2];
        let body = &aux[3..];
        let size = |n: usize| -> io::Result<usize> {
            if body.len() < n {
                Err(corrupt())
            } else {
                Ok(n)
            }
        };
        let len = match ty {
            b'A' | b'c' | b'C' => size(1)?,
            b's' | b'S' => size(2)?,
            b'i' | b'I' | b'f' => size(4)?,
            b'd' => size(8)?,
            b'Z' | b'H' => match body.iter().position(|&b| b == 0) {
                Some(z) => z + 1,
                None => return Err(corrupt()),
            },
            b'B' => {
                if body.len() < 5 {
                    return Err(corrupt());
                }
                let el = match body[0] {
                    b'c' | b'C' | b'A' => 1u64,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => return Err(corrupt()),
                };
                let n = u64::from(le_u32(body, 1));
                let total = 5 + n * el;
                if (body.len() as u64) < total {
                    return Err(corrupt());
                }
                total as usize
            }
            _ => return Err(corrupt()),
        };
        if &aux[..2] == tag {
            // value bytes start at the type byte (htslib returns a pointer to it)
            return Ok(Some(&aux[2..3 + len]));
        }
        aux = &body[len..];
    }
    Ok(None)
}

/// Open a BAM file's index the way htslib's `sam_index_load` finds it (`.csi` first, then
/// `.bai`), or `explicit` (for `-X` / `##idx##`).
pub fn load_index(path: &str, explicit: Option<&str>) -> io::Result<Box<dyn BinningIndex>> {
    if crate::remote::is_url(path) || explicit.is_some_and(crate::remote::is_url) {
        return crate::region::load_binning_index(path, explicit);
    }
    let p = match explicit {
        Some(e) => std::path::PathBuf::from(e),
        None => crate::region::find_index(path, ".bai")
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "index not found"))?,
    };
    crate::region::read_binning_index(&p)
}

/// Chunks (merged, sorted virtual offset ranges) holding records that may overlap
/// `[beg, end)` on `tid`, clamped to the index's addressable range like htslib `reg2bins`.
pub fn query_chunks(
    index: &dyn BinningIndex,
    tid: usize,
    beg: u64,
    end: u64,
) -> io::Result<Vec<(u64, u64)>> {
    const POS_MAX: u64 = i64::MAX as u64;
    let shift =
        u32::from(index.min_shift()).saturating_add(3u32.saturating_mul(u32::from(index.depth())));
    let max = if shift >= 63 { POS_MAX } else { 1u64 << shift };
    if beg >= max {
        return Ok(Vec::new());
    }
    let end = if end >= POS_MAX { end } else { end.min(max) };
    let mut chunks: Vec<(u64, u64)> = index
        .query(tid, crate::region::interval(beg, end)?)?
        .into_iter()
        .map(|c| (u64::from(c.start()), u64::from(c.end())))
        .collect();
    chunks.sort_unstable();
    let mut merged: Vec<(u64, u64)> = Vec::new();
    for c in chunks {
        match merged.last_mut() {
            Some(m) if c.0 <= m.1 => m.1 = m.1.max(c.1),
            _ => merged.push(c),
        }
    }
    Ok(merged)
}

/// `bam_endpos` on a raw record (unmapped or zero-length alignments span one base).
pub fn endpos(pos: i64, flag: u16, cigar: &[u8]) -> i64 {
    let rlen = if flag & 4 != 0 { 0 } else { cigar_rlen(cigar) };
    pos + if rlen == 0 { 1 } else { rlen }
}

/// `bam_cigar2rlen` over little-endian CIGAR words.
pub fn cigar_rlen(cigar: &[u8]) -> i64 {
    cigar
        .as_chunks::<4>()
        .0
        .iter()
        .map(|w| u32::from_le_bytes(*w))
        .filter(|&c| cigar_type(c & 0xf) & 2 != 0)
        .map(|c| i64::from(c >> 4))
        .sum()
}

/// Records of one region of an indexed BAM, in file order, with htslib `hts_itr_next`
/// semantics: reading stops at the first record on another reference or starting at or past
/// `end`; records not overlapping `[beg, end)` are skipped. With an input filter
/// ([`Self::set_filter`]) each read goes through `sam_read1`'s filter loop first.
pub struct RawBamQuery {
    reader: RawBamReader<BufReader<crate::io::ByteStream>>,
    chunks: Vec<(u64, u64)>,
    next_chunk: usize,
    chunk_end: Option<u64>,
    tid: i32,
    beg: i64,
    end: i64,
    done: bool,
    filter: Option<crate::filter::RecordFilter>,
}

impl RawBamQuery {
    pub fn new(
        path: &str,
        threads: usize,
        chunks: Vec<(u64, u64)>,
        tid: i32,
        beg: i64,
        end: i64,
    ) -> io::Result<Self> {
        let reader = RawBamReader::new(BufReader::new(crate::io::open_stream(path)?), threads);
        Ok(Self {
            reader,
            chunks,
            next_chunk: 0,
            chunk_end: None,
            tid,
            beg,
            end,
            done: false,
            filter: None,
        })
    }

    /// `--input-fmt-option filter=`: every record read is evaluated before the iterator's
    /// tests (those before the region and the one that ends it too); the ones it rejects are
    /// skipped, read on past the chunk end, and do not end the query.
    pub fn set_filter(&mut self, filter: Option<crate::filter::RecordFilter>) {
        self.filter = filter;
    }

    /// Next overlapping record into `buf`; `Ok(false)` when the region is exhausted.
    pub fn read_record(&mut self, buf: &mut Vec<u8>) -> io::Result<bool> {
        while !self.done {
            let end = match self.chunk_end {
                Some(e) if self.reader.tell() < e => e,
                _ => {
                    let Some(&(s, e)) = self.chunks.get(self.next_chunk) else {
                        self.done = true;
                        break;
                    };
                    self.next_chunk += 1;
                    if self.reader.tell() != s {
                        self.reader.seek(s)?;
                    }
                    self.chunk_end = Some(e);
                    e
                }
            };
            let _ = end;
            if !self.reader.read_record(buf)? {
                self.done = true;
                break;
            }
            if let Some(f) = &self.filter {
                let mut eof = false;
                while !f.keep_raw(buf)? {
                    if !self.reader.read_record(buf)? {
                        eof = true;
                        break;
                    }
                }
                if eof {
                    self.done = true;
                    break;
                }
            }
            let r = RawRecord(buf);
            let (tid, pos) = (r.tid(), r.pos());
            if tid != self.tid || pos >= self.end {
                self.done = true;
                break;
            }
            // A record starting in the region overlaps it (its end is past its start); the
            // caller checks its CIGAR as `cigar()` does here.
            if pos >= self.beg {
                return Ok(true);
            }
            let cigar = r.cigar()?;
            let ep = endpos(pos, r.flag(), cigar);
            if ep > self.beg && self.end > pos {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Restore `@SQ LN` values exceeding `u32::MAX` from the BAM text header (BAM spec §4.2: the
/// binary 32-bit `l_ref` overflows/truncates and the text `@SQ` holds the true 64-bit length).
fn apply_text_sq_lengths(text: &[u8], refs: &mut [RefSeq]) {
    let mut large: std::collections::HashMap<&[u8], i64> = std::collections::HashMap::new();
    for raw_line in text.split(|&b| b == b'\n') {
        let line = raw_line.strip_suffix(b"\r").unwrap_or(raw_line);
        let Some(rest) = line.strip_prefix(b"@SQ\t") else {
            continue;
        };
        let (mut sn, mut ln) = (None, None);
        for field in rest.split(|&b| b == b'\t') {
            if let Some(v) = field.strip_prefix(b"SN:") {
                sn = Some(v);
            } else if let Some(v) = field.strip_prefix(b"LN:")
                && let Ok(s) = std::str::from_utf8(v)
                && let Ok(n) = s.parse::<i64>()
            {
                ln = Some(n);
            }
        }
        if let (Some(sn), Some(ln)) = (sn, ln)
            && ln > i64::from(u32::MAX)
        {
            large.entry(sn).or_insert(ln);
        }
    }
    if large.is_empty() {
        return;
    }
    for r in refs {
        if let Some(&ln) = large.get(r.name.as_slice()) {
            r.len = ln;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn restores_64bit_sq_length_from_bam_text_header() {
        let text = b"@HD\tVN:1.6\n@SQ\tSN:chrSmall\tLN:1000\n@SQ\tSN:chrHuge\tLN:5000000000\n";
        let mut refs = vec![
            RefSeq {
                name: b"chrSmall".to_vec(),
                len: 1000,
            },
            RefSeq {
                name: b"chrHuge".to_vec(),
                len: 0,
            },
        ];
        apply_text_sq_lengths(text, &mut refs);
        assert_eq!(refs[0].len, 1000);
        assert_eq!(refs[1].len, 5_000_000_000);
    }

    #[test]
    fn query_chunks_guards_large_shift_without_panic() {
        let csi = noodles::csi::Index::builder()
            .set_min_shift(30)
            .set_depth(15)
            .build();
        // min_shift + 3 * depth = 75 >= 64: must not shift-overflow panic.
        let res = query_chunks(&csi, 0, 0, 100);
        assert!(res.is_ok() || res.is_err());
    }
}
