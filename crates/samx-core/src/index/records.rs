//! Reading the fields `samtools index` needs from BAM and BGZF-SAM records, with htslib's
//! validation (`bam_hdr_read`, `bam_read1`, `bam_tag2cigar`, `sam_parse1`).

use std::io::Read;

use noodles::sam;
use noodles::sam::alignment::record::cigar::op::Kind;
use noodles::sam::alignment::record_buf::data::field::Value;
use noodles::sam::alignment::record_buf::data::field::value::Array;

use super::bgzf::Reader;

const BAM_FUNMAP: u16 = 4;
const BAM_CSOFT_CLIP: u32 = 4;
/// `BAM_CIGAR_TYPE`: bit 1 = consumes query, bit 2 = consumes reference, per op code.
const BAM_CIGAR_TYPE: u32 = 0x3C1A7;

/// What the indexer needs from one record.
#[derive(Clone, Debug, Default)]
pub struct Rec {
    pub tid: i32,
    pub pos: i64,
    pub end: i64,
    pub flag: u16,
    pub qname: Vec<u8>,
    /// Mate reference id and mapping quality (used by `flagstat`).
    pub mtid: i32,
    pub mapq: u8,
}

impl Rec {
    pub fn is_mapped(&self) -> bool {
        self.flag & BAM_FUNMAP == 0
    }
}

/// One reference sequence from the header.
#[derive(Clone, Debug)]
pub struct Target {
    pub name: Vec<u8>,
    pub len: i64,
}

fn cigar_type(c: u32) -> u32 {
    (BAM_CIGAR_TYPE >> ((c & 0xf) << 1)) & 3
}

/// `bam_cigar2rqlens`
fn cigar_lens(cigar: impl Iterator<Item = u32>) -> (i64, i64) {
    let (mut r, mut q) = (0i64, 0i64);
    for c in cigar {
        let t = cigar_type(c);
        let l = (c >> 4) as i64;
        if t & 1 != 0 {
            q += l;
        }
        if t & 2 != 0 {
            r += l;
        }
    }
    (r, q)
}

fn le_u32(b: &[u8]) -> u32 {
    u32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

fn le_i32(b: &[u8]) -> i32 {
    i32::from_le_bytes([b[0], b[1], b[2], b[3]])
}

/// A byte stream the BAM header reader can pull from (a BGZF reader or the raw scanner).
pub trait ByteSource {
    /// Read until `buf` is full or the stream ends; returns the count.
    fn read_bytes(&mut self, buf: &mut [u8]) -> std::io::Result<usize>;
    /// Skip up to `n` bytes; returns how many were skipped.
    #[allow(dead_code)]
    fn skip_bytes(&mut self, n: u64) -> std::io::Result<u64>;
}

impl<R: Read> ByteSource for Reader<R> {
    fn read_bytes(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        self.read(buf)
    }
    fn skip_bytes(&mut self, n: u64) -> std::io::Result<u64> {
        self.skip(n)
    }
}

/// Read up to `n` bytes without trusting `n` for the allocation.
fn read_vec<S: ByteSource>(r: &mut S, n: usize) -> std::io::Result<Vec<u8>> {
    // At most 64 KiB is added per step, so a bogus `n` cannot force a huge allocation; only the
    // bytes about to be read are zeroed (header names are short).
    let mut out = Vec::new();
    while out.len() < n {
        let at = out.len();
        let want = (n - at).min(1 << 16);
        out.resize(at + want, 0);
        let got = r.read_bytes(&mut out[at..])?;
        out.truncate(at + got);
        if got < want {
            break;
        }
    }
    Ok(out)
}

fn io_msg(e: std::io::Error) -> String {
    let s = e.to_string();
    if s.starts_with("[E::") {
        s
    } else {
        format!("[E::bgzf_read] {s}")
    }
}

/// A BGZF failure inside `bam_hdr_read`: the BGZF lines, then `bam_hdr_read`'s own (`Invalid BAM
/// binary header` when the magic number could not be read, `Error reading BGZF stream` after).
fn hdr_msg(e: std::io::Error, magic: bool) -> String {
    let what = if magic {
        "Invalid BAM binary header"
    } else {
        "Error reading BGZF stream"
    };
    format!("{}\n[E::bam_hdr_read] {what}", io_msg(e))
}

/// `bam_hdr_read`: the reference dictionary (the text is skipped).
pub fn read_bam_header<S: ByteSource>(r: &mut S) -> Result<Vec<Target>, String> {
    const INVALID: &str = "[E::bam_hdr_read] Invalid BAM binary header";
    const TRUNCATED: &str = "[E::bam_hdr_read] Truncated BAM header";
    let mut b4 = [0u8; 4];
    if r.read_bytes(&mut b4).map_err(|e| hdr_msg(e, true))? != 4 || &b4 != b"BAM\x01" {
        return Err(INVALID.into());
    }
    if r.read_bytes(&mut b4).map_err(|e| hdr_msg(e, false))? != 4 {
        return Err(TRUNCATED.into());
    }
    let l_text = u32::from_le_bytes(b4) as u64;
    let large_sq = scan_large_sq_lengths(r, l_text).map_err(|e| match e {
        ScanSqErr::Truncated => TRUNCATED.to_string(),
        ScanSqErr::Io(io_err) => hdr_msg(io_err, false),
    })?;
    if r.read_bytes(&mut b4).map_err(|e| hdr_msg(e, false))? != 4 {
        return Err(TRUNCATED.into());
    }
    let n_targets = i32::from_le_bytes(b4);
    if n_targets < 0 {
        return Err(INVALID.into());
    }
    let mut targets = Vec::new();
    for _ in 0..n_targets {
        if r.read_bytes(&mut b4).map_err(|e| hdr_msg(e, false))? != 4 {
            return Err(TRUNCATED.into());
        }
        let name_len = i32::from_le_bytes(b4);
        if name_len <= 0 {
            return Err(INVALID.into());
        }
        let mut name = read_vec(r, name_len as usize).map_err(|e| hdr_msg(e, false))?;
        if name.len() != name_len as usize {
            return Err(TRUNCATED.into());
        }
        if let Some(nul) = name.iter().position(|&b| b == 0) {
            name.truncate(nul);
        }
        if r.read_bytes(&mut b4).map_err(|e| hdr_msg(e, false))? != 4 {
            return Err(TRUNCATED.into());
        }
        let mut len = u32::from_le_bytes(b4) as i64;
        if let Some(&text_ln) = large_sq.get(&name) {
            len = text_ln;
        }
        targets.push(Target { name, len });
    }
    Ok(targets)
}

enum ScanSqErr {
    Truncated,
    Io(std::io::Error),
}

/// Stream `l_text` bytes of a BAM text header in 64 KiB chunks, collecting only `@SQ` lines whose
/// `LN` exceeds `u32::MAX` (where BAM's 32-bit binary `l_ref` overflowed per BAM spec §4.2).
fn scan_large_sq_lengths<S: ByteSource>(
    r: &mut S,
    l_text: u64,
) -> Result<std::collections::HashMap<Vec<u8>, i64>, ScanSqErr> {
    let mut out = std::collections::HashMap::new();
    let mut rem = l_text;
    let mut chunk = [0u8; 64 * 1024];
    let mut line: Vec<u8> = Vec::new();
    let mut skip_line = false;
    let mut finish_line = |line: &mut Vec<u8>, skip_line: &mut bool| {
        if !*skip_line && let Some((sn, ln)) = parse_large_sq_line(line) {
            out.entry(sn).or_insert(ln);
        }
        line.clear();
        *skip_line = false;
    };
    while rem > 0 {
        let want = (rem as usize).min(chunk.len());
        let got = r.read_bytes(&mut chunk[..want]).map_err(ScanSqErr::Io)?;
        if got == 0 {
            return Err(ScanSqErr::Truncated);
        }
        rem -= got as u64;
        let mut start = 0;
        for (i, &b) in chunk[..got].iter().enumerate() {
            if b == b'\n' || b == 0 {
                if !skip_line {
                    if line.len() + (i - start) <= 64 * 1024 {
                        line.extend_from_slice(&chunk[start..i]);
                    } else {
                        skip_line = true;
                    }
                }
                finish_line(&mut line, &mut skip_line);
                start = i + 1;
            }
        }
        if start < got && !skip_line {
            let tail = &chunk[start..got];
            if line.is_empty() && tail.len() >= 4 && !tail.starts_with(b"@SQ\t") {
                skip_line = true;
            } else if line.len() + tail.len() <= 64 * 1024 {
                line.extend_from_slice(tail);
            } else {
                skip_line = true;
            }
        }
    }
    if !line.is_empty() {
        finish_line(&mut line, &mut skip_line);
    }
    Ok(out)
}

fn parse_large_sq_line(line: &[u8]) -> Option<(Vec<u8>, i64)> {
    let line = line.strip_suffix(b"\r").unwrap_or(line);
    let rest = line.strip_prefix(b"@SQ\t")?;
    let mut sn: Option<&[u8]> = None;
    let mut ln: Option<i64> = None;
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
    let (sn, ln) = (sn?, ln?);
    (ln > i64::from(u32::MAX)).then(|| (sn.to_vec(), ln))
}

/// `aux_type2size`
fn aux_type2size(t: u8) -> u32 {
    match t {
        b'A' | b'c' | b'C' => 1,
        b's' | b'S' => 2,
        b'i' | b'I' | b'f' => 4,
        b'd' => 8,
        b'Z' | b'H' | b'B' => t as u32,
        _ => 0,
    }
}

/// `skip_aux`: `s` indexes the type byte; returns the index after the value, `None` when bad.
fn skip_aux(aux: &[u8], s: usize) -> Option<usize> {
    let end = aux.len();
    if s >= end {
        return Some(end);
    }
    let size = aux_type2size(aux[s]);
    let s = s + 1;
    match size {
        0x5a | 0x48 => Some(match aux[s..].iter().position(|&b| b == 0) {
            Some(i) => s + i + 1,
            None => end,
        }),
        0x42 => {
            if end - s < 5 {
                return None;
            }
            let size = aux_type2size(aux[s]);
            let n = le_u32(&aux[s + 1..]);
            let s = s + 5;
            let bytes = size.wrapping_mul(n) as usize;
            if size == 0 || end - s < bytes {
                return None;
            }
            Some(s + bytes)
        }
        0 => None,
        size => {
            if end - s < size as usize {
                return None;
            }
            Some(s + size as usize)
        }
    }
}

/// `bam_aux_get(b, "CG")`: `Ok(Some(index of the type byte))`, `Ok(None)` when absent,
/// `Err` for corrupted aux data.
fn find_cg(aux: &[u8]) -> Result<Option<usize>, ()> {
    if aux.len() <= 2 {
        return Ok(None);
    }
    let mut s = 2usize;
    loop {
        if &aux[s - 2..s] == b"CG" {
            let e = skip_aux(aux, s).ok_or(())?;
            if (aux[s] == b'Z' || aux[s] == b'H') && aux[e - 1] != 0 {
                return Err(());
            }
            return Ok(Some(s));
        }
        let next = skip_aux(aux, s).ok_or(())?;
        if aux.len() - next <= 2 {
            return Ok(None);
        }
        s = next + 2;
    }
}

/// Reads BAM records (`bam_read1` + `sam_read1_bam`'s reference check).
pub struct BamRecords {
    n_targets: i32,
    buf: Vec<u8>,
    want_qname: bool,
}

impl BamRecords {
    pub fn new(n_targets: usize) -> Self {
        Self {
            n_targets: n_targets as i32,
            buf: Vec::new(),
            want_qname: true,
        }
    }

    /// Skip copying each record's name into [`Rec::qname`] (callers that only need the core
    /// fields).
    pub fn skip_qname(&mut self) {
        self.want_qname = false;
    }

    /// Parse the record at the start of `buf` (a stream of BAM records already in memory).
    /// `Ok(Some(n))`: one record of `n` bytes; `Ok(None)`: `buf` holds only part of the next
    /// record (or nothing); `Err`: corrupt.
    pub fn parse_slice(&self, buf: &[u8], rec: &mut Rec) -> Result<Option<usize>, String> {
        let Some(b4) = buf.first_chunk::<4>() else {
            return Ok(None);
        };
        let block_len = i32::from_le_bytes(*b4);
        if block_len < 32 {
            return Err(CORRUPT.into());
        }
        let Some(core) = buf.get(4..36) else {
            return Ok(None);
        };
        let core: &[u8; 32] = core.try_into().expect("32 bytes");
        let want = check_core(core, block_len)?;
        let end = 36 + want;
        let Some(data) = buf.get(36..end) else {
            return Ok(None);
        };
        parse_record(core, data, want, self.n_targets, self.want_qname, rec)?;
        Ok(Some(end))
    }

    /// Next record, `Ok(None)` at a clean EOF.
    pub fn next<R: Read>(&mut self, r: &mut Reader<R>, rec: &mut Rec) -> Result<bool, String> {
        // Fast path: a record that lies wholly in the current block is parsed in place (no copy).
        // The checks and messages are those of the copying path; only reads that cannot fail
        // are skipped.
        // (A failed refill is the first `bam_read1` read of 4 bytes.)
        if r.block_rest().is_empty()
            && r.peek()
                .map_err(|e| {
                    io_msg(crate::index::bgzf::BgzfError::seal(
                        e,
                        crate::hts_log::pool(),
                        0,
                        4,
                    ))
                })?
                .is_none()
        {
            return Ok(false);
        }
        let rest = r.block_rest();
        if let Some(b4) = rest.first_chunk::<4>() {
            let block_len = i32::from_le_bytes(*b4);
            if block_len < 32 {
                return Err(CORRUPT.into());
            }
            let total = 4 + block_len as usize;
            if total <= rest.len() {
                let core: &[u8; 32] = rest[4..36].try_into().expect("32 bytes");
                let want = check_core(core, block_len)?;
                parse_record(
                    core,
                    &rest[36..total],
                    want,
                    self.n_targets,
                    self.want_qname,
                    rec,
                )?;
                r.consume_block(total);
                return Ok(true);
            }
        }

        let mut b4 = [0u8; 4];
        match r.read(&mut b4).map_err(io_msg)? {
            0 => return Ok(false),
            4 => {}
            _ => return Err("[E::bam_read1] Truncated BAM record".into()),
        }
        let block_len = i32::from_le_bytes(b4);
        if block_len < 32 {
            return Err(CORRUPT.into());
        }
        let mut core = [0u8; 32];
        if r.read(&mut core).map_err(io_msg)? != 32 {
            return Err("[E::bam_read1] Truncated BAM record".into());
        }
        let want = check_core(&core, block_len)?;
        if want <= 1 << 16 {
            // Grow only: refilling the buffer is enough, zeroing it per record is not needed.
            if self.buf.len() < want {
                self.buf.resize(want, 0);
            }
            if r.read(&mut self.buf[..want]).map_err(io_msg)? != want {
                return Err(CORRUPT.into());
            }
        } else {
            self.buf = read_vec(r, want).map_err(io_msg)?;
            if self.buf.len() != want {
                return Err(CORRUPT.into());
            }
        }
        parse_record(
            &core,
            &self.buf[..want],
            want,
            self.n_targets,
            self.want_qname,
            rec,
        )?;
        Ok(true)
    }
}

const CORRUPT: &str = "[E::bam_read1] Corrupted BAM record";

/// `bam_read1`'s checks on the fixed fields before the variable-length data is read; returns
/// the data length (`block_len - 32`).
fn check_core(core: &[u8; 32], block_len: i32) -> Result<usize, String> {
    let l_qname = (le_u32(&core[8..]) & 0xff) as u64;
    let n_cigar = (le_u32(&core[12..]) & 0xffff) as u64;
    let l_qseq = le_i32(&core[16..]);
    let l_extranul = if !l_qname.is_multiple_of(4) {
        4 - l_qname % 4
    } else {
        0
    };
    let new_l_data = (block_len as u64 - 32) + l_extranul;
    if new_l_data > i32::MAX as u64 || l_qseq < 0 || l_qname < 1 {
        return Err(CORRUPT.into());
    }
    let l_qseq_u = l_qseq as u64;
    if (n_cigar << 2) + l_qname + l_extranul + ((l_qseq_u + 1) >> 1) + l_qseq_u > new_l_data {
        return Err(CORRUPT.into());
    }
    Ok(block_len as usize - 32)
}

/// The rest of `bam_read1` + `sam_read1_bam` on a record whose fixed fields passed
/// [`check_core`] and whose `want` data bytes are `data`.
fn parse_record(
    core: &[u8; 32],
    data: &[u8],
    want: usize,
    n_targets: i32,
    want_qname: bool,
    rec: &mut Rec,
) -> Result<(), String> {
    debug_assert_eq!(data.len(), want);
    let tid = le_i32(&core[0..]);
    let pos = le_i32(&core[4..]);
    let l_qname = (le_u32(&core[8..]) & 0xff) as usize;
    let x3 = le_u32(&core[12..]);
    let flag = (x3 >> 16) as u16;
    let n_cigar = (x3 & 0xffff) as usize;
    let l_qseq = le_i32(&core[16..]);
    let mtid = le_i32(&core[20..]);
    let cig = &data[l_qname..l_qname + 4 * n_cigar];
    let aux_start = l_qname + 4 * n_cigar + (l_qseq as usize).div_ceil(2) + l_qseq as usize;
    let aux = &data[aux_start..];
    let cigar_at = |i: usize| le_u32(&cig[4 * i..]);

    // bam_tag2cigar(b, 0, 0)
    let mut cg: Option<&[u8]> = None;
    if n_cigar > 0 && cigar_at(0) == BAM_CSOFT_CLIP | ((l_qseq as u32) << 4) && tid >= 0 && pos >= 0
    {
        let s = find_cg(aux).map_err(|()| {
            format!(
                "[E::bam_aux_next] Corrupted aux data for read {} flag {flag}",
                String::from_utf8_lossy(qname_of(&data[..l_qname]))
            )
        })?;
        if let Some(s) = s
            && aux[s] == b'B'
            && (aux[s + 1] == b'I' || aux[s + 1] == b'i')
        {
            let cg_len = le_u32(&aux[s + 2..]) as usize;
            if cg_len >= n_cigar && cg_len < 1 << 29 {
                let arr = &aux[s + 6..s + 6 + 4 * cg_len];
                if l_qseq != 0 {
                    let (_, ql) = cigar_lens(
                        arr.as_chunks::<4>()
                            .0
                            .iter()
                            .map(|c| u32::from_le_bytes(*c)),
                    );
                    if ql != l_qseq as i64 {
                        return Err("[E::bam_tag2cigar] CIGAR and query sequence are of \
                                    different length"
                            .into());
                    }
                }
                cg = Some(arr);
            }
        }
    }
    let (rlen, qlen) = match cg {
        Some(arr) => cigar_lens(
            arr.as_chunks::<4>()
                .0
                .iter()
                .map(|c| u32::from_le_bytes(*c)),
        ),
        None => cigar_lens((0..n_cigar).map(cigar_at)),
    };
    if n_cigar > 0 && cg.is_none() && l_qseq > 0 && flag & BAM_FUNMAP == 0 && qlen != l_qseq as i64
    {
        return Err(format!(
            "[E::bam_read1] CIGAR and query sequence lengths differ for {}",
            String::from_utf8_lossy(qname_of(&data[..l_qname]))
        ));
    }
    if tid >= n_targets || tid < -1 || mtid >= n_targets || mtid < -1 {
        return Err("[E::sam_read1] Reference ID out of range".into());
    }
    let rlen = if flag & BAM_FUNMAP != 0 || rlen == 0 {
        1
    } else {
        rlen
    };
    rec.tid = tid;
    rec.pos = pos as i64;
    rec.end = pos as i64 + rlen;
    rec.flag = flag;
    rec.mtid = mtid;
    rec.mapq = core[9];
    rec.qname.clear();
    if want_qname {
        rec.qname.extend_from_slice(qname_of(&data[..l_qname]));
    }
    Ok(())
}

fn qname_of(q: &[u8]) -> &[u8] {
    match q.iter().position(|&b| b == 0) {
        Some(i) => &q[..i],
        None => q,
    }
}

/// Parses SAM lines the way `sam_parse1` does for the fields an index needs (htslib's check and
/// log lines, then noodles builds the record).
pub struct SamRecords {
    header: sam::Header,
    record: sam::alignment::RecordBuf,
}

impl SamRecords {
    pub fn new(header: sam::Header) -> Self {
        Self {
            header,
            record: Default::default(),
        }
    }

    /// Parse one line (without its newline), `lineno` as `sam_read1_sam` reports a failure
    /// (`None`: no warning). `Err` holds the messages left to print (htslib's own are written).
    pub fn parse(&mut self, line: &[u8], lineno: Option<u64>, rec: &mut Rec) -> Result<(), String> {
        if let Err(e) =
            sam::io::reader::record_buf::parse_record_buf(line, &self.header, &mut self.record)
        {
            let e = std::io::Error::new(std::io::ErrorKind::InvalidData, e);
            noodles::sam::samx_log::parse_failed(e, lineno);
            return Err(String::new());
        }
        let r = &self.record;
        let mut tid = r.reference_sequence_id().map_or(-1, |t| t as i32);
        let pos = r
            .alignment_start()
            .map_or(-1, |p| usize::from(p) as i64 - 1);
        let mut flag = u16::from(r.flags());
        if pos < 0 && tid >= 0 {
            tid = -1;
        }
        if tid < 0 {
            flag |= BAM_FUNMAP;
        }
        let ops: Vec<u32> = r
            .cigar()
            .as_ref()
            .iter()
            .map(|op| ((op.len() as u32) << 4) | kind_code(op.kind()))
            .collect();
        if ops.is_empty() {
            flag |= BAM_FUNMAP;
        }
        let l_qseq = r.sequence().len() as i64;
        // bam_tag2cigar(b, 1, 1) (htslib's check logged its warning)
        let mut cigar = ops;
        if !cigar.is_empty()
            && cigar[0] == BAM_CSOFT_CLIP | ((l_qseq as u32) << 4)
            && tid >= 0
            && pos >= 0
            && let Some(Value::Array(arr)) = r.data().get(b"CG")
        {
            let vals: Option<Vec<u32>> = match arr {
                Array::UInt32(v) => Some(v.clone()),
                Array::Int32(v) => Some(v.iter().map(|&x| x as u32).collect()),
                _ => None,
            };
            if let Some(vals) = vals
                && vals.len() >= cigar.len()
                && vals.len() < 1 << 29
            {
                cigar = vals;
            }
        }
        let rlen = if flag & BAM_FUNMAP != 0 {
            0
        } else {
            cigar_lens(cigar.iter().copied()).0
        };
        let rlen = if rlen == 0 { 1 } else { rlen };
        rec.tid = tid;
        rec.pos = pos;
        rec.end = pos + rlen;
        rec.flag = flag;
        rec.qname.clear();
        match r.name() {
            Some(n) => rec.qname.extend_from_slice(n),
            None => rec.qname.push(b'*'),
        }
        Ok(())
    }
}

fn kind_code(k: Kind) -> u32 {
    match k {
        Kind::Match => 0,
        Kind::Insertion => 1,
        Kind::Deletion => 2,
        Kind::Skip => 3,
        Kind::SoftClip => 4,
        Kind::HardClip => 5,
        Kind::Pad => 6,
        Kind::SequenceMatch => 7,
        Kind::SequenceMismatch => 8,
        Kind::Back => 9,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aux_walk() {
        // XA:i:5, CG:B:I,1
        let mut aux = b"XAi\x05\x00\x00\x00CGBI\x01\x00\x00\x00".to_vec();
        aux.extend_from_slice(&0x10u32.to_le_bytes());
        assert_eq!(find_cg(&aux), Ok(Some(9)));
        assert_eq!(find_cg(b"XAi\x05\x00\x00\x00"), Ok(None));
        assert_eq!(find_cg(b"XAq\x05\x00\x00\x00"), Err(()));
        assert_eq!(
            cigar_lens([0x64u32 << 4, 5 << 4 | 4].into_iter()),
            (100, 105)
        );
    }
}
