//! SAM record lines straight to raw BAM records, without building a noodles `RecordBuf` and
//! encoding it again (most of the cost of reading SAM).
//!
//! Strict by design: a line is taken only when every field is in a subset where the result is
//! provably what the noodles path builds (`Reader::read_record_buf`, `normalize_sam_sequence`,
//! `normalize_sam_record`, `bam::io::Writer`), byte for byte, `bin` included. Anything else (`B`
//! arrays, `*` names, unknown references, sequence/CIGAR length mismatches, FLAG bits above
//! 0xfff, CR line ends, long CIGARs, ...) returns `false` and the caller parses that line with
//! noodles, so behaviour, errors included, is the noodles path's. The `sam_fast` fuzz target
//! compares the two on every line it takes ([`crate::io::AlignmentReader::for_each_sam`]).

use std::collections::HashMap;
use std::io::{self, BufRead};

/// A repeated raw end marks a line for noodles on the caller, never on a worker.
#[derive(Default)]
pub(crate) struct Batch {
    pub text: Vec<u8>,
    pub raw: Vec<u8>,
    pub ends: Vec<(usize, usize)>,
    pub error: Option<io::Error>,
}

impl Batch {
    pub fn fill(&mut self, body: &mut dyn BufRead) -> bool {
        const TARGET: usize = 256 * 1024;
        self.text.clear();
        while self.text.len() < TARGET {
            let buf = match body.fill_buf() {
                Ok([]) => return false,
                Ok(buf) => buf,
                Err(err) => {
                    self.error = Some(err);
                    return false;
                }
            };
            let limit = buf.len().min(TARGET - self.text.len());
            if let Some(end) = memchr::memrchr(b'\n', &buf[..limit]) {
                self.text.extend_from_slice(&buf[..=end]);
                body.consume(end + 1);
            } else {
                let start = self.text.len();
                if let Err(err) = body.read_until(b'\n', &mut self.text) {
                    self.text.truncate(start);
                    self.error = Some(err);
                    return false;
                }
            }
        }
        true
    }

    pub fn encode(&mut self, fast: &mut SamFast, scratch: &mut Vec<u8>) {
        self.raw.clear();
        self.ends.clear();
        let mut start = 0;
        for end in memchr::memchr_iter(b'\n', &self.text)
            .map(|pos| pos + 1)
            .chain(std::iter::once(self.text.len()))
        {
            if start == end {
                break;
            }
            let line = &self.text[start..end];
            if fast.encode_quiet(line.strip_suffix(b"\n").unwrap_or(line), scratch) {
                self.raw.extend_from_slice(scratch);
            }
            self.ends.push((end, self.raw.len()));
            start = end;
        }
    }
}

/// Tab-separated fields.
struct Fields<'a> {
    s: &'a [u8],
    done: bool,
}

impl<'a> Iterator for Fields<'a> {
    type Item = &'a [u8];

    #[inline(always)]
    fn next(&mut self) -> Option<&'a [u8]> {
        if self.done {
            return None;
        }
        match find_tab(self.s) {
            Some(i) => {
                let f = &self.s[..i];
                self.s = &self.s[i + 1..];
                Some(f)
            }
            None => {
                self.done = true;
                Some(self.s)
            }
        }
    }
}

impl<'a> Fields<'a> {
    /// The next field when it is expected to be `n` bytes long: taken without a search if a tab
    /// (or the end) follows those bytes. A tab inside them is then part of the field returned, so
    /// the caller must reject fields with a tab (QUAL does: tab is not in `!`..`~`).
    #[inline(always)]
    fn next_len(&mut self, n: usize) -> Option<&'a [u8]> {
        if self.done {
            return None;
        }
        match self.s.get(n) {
            Some(b'\t') => {
                let f = &self.s[..n];
                self.s = &self.s[n + 1..];
                Some(f)
            }
            None if self.s.len() == n => {
                self.done = true;
                Some(self.s)
            }
            _ => self.next(),
        }
    }
}

/// The first tab in `s`. Most fields are short: their first 32 bytes are searched 8 at a time in
/// a word (cheaper than a `memchr` call); longer ones (SEQ, QUAL) go to `memchr`.
#[inline]
fn find_tab(s: &[u8]) -> Option<usize> {
    const ONES: u64 = 0x0101_0101_0101_0101;
    let mut i = 0;
    while i < 32 {
        let Some(w) = s.get(i..i + 8) else {
            return s[i..].iter().position(|&c| c == b'\t').map(|p| p + i);
        };
        let x = u64::from_le_bytes(w.try_into().expect("8 bytes")) ^ (ONES * u64::from(b'\t'));
        // A zero byte in `x` is a tab; the lowest flagged byte is always a real one.
        let t = x.wrapping_sub(ONES) & !x & (ONES << 7);
        if t != 0 {
            return Some(i + (t.trailing_zeros() / 8) as usize);
        }
        i += 8;
    }
    memchr::memchr(b'\t', &s[i..]).map(|p| p + i)
}

/// Unsigned decimal of 1 to 10 digits, `<= max`.
#[inline]
fn uint(s: &[u8], max: u64) -> Option<u64> {
    if s.is_empty() || s.len() > 10 {
        return None;
    }
    let mut v: u64 = 0;
    for &c in s {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v * 10 + u64::from(c - b'0');
    }
    (v <= max).then_some(v)
}

/// Signed decimal in `i32` range (an optional leading `-` only).
#[inline]
fn int32(s: &[u8]) -> Option<i32> {
    let (neg, d) = match s.split_first() {
        Some((b'-', d)) => (true, d),
        _ => (false, s),
    };
    let lim = if neg { 1u64 << 31 } else { (1u64 << 31) - 1 };
    let v = uint(d, lim)? as i64;
    Some((if neg { -v } else { v }) as i32)
}

/// `-?D+(.D+)?([eE][-+]?D{1,2})?` with at most 10 mantissa digits and a magnitude exponent
/// that stays finite in `f32`: both noodles (lexical) and Rust parse it to the nearest `f32`.
fn simple_float(s: &[u8]) -> Option<f32> {
    let mut i = usize::from(s.first() == Some(&b'-'));
    let digits = |i: &mut usize| {
        let st = *i;
        while *i < s.len() && s[*i].is_ascii_digit() {
            *i += 1;
        }
        *i - st
    };
    let mut n = digits(&mut i);
    if n == 0 {
        return None;
    }
    if i < s.len() && s[i] == b'.' {
        i += 1;
        let f = digits(&mut i);
        if f == 0 {
            return None;
        }
        n += f;
    }
    if n > 10 {
        return None;
    }
    if i < s.len() && (s[i] == b'e' || s[i] == b'E') {
        i += 1;
        if i < s.len() && (s[i] == b'-' || s[i] == b'+') {
            i += 1;
        }
        let e = digits(&mut i);
        if e == 0 || e > 2 {
            return None;
        }
        let exp = &s[i - e..i];
        if s[i - e - 1] != b'-' && exp.len() == 2 && exp > b"28".as_slice() {
            return None;
        }
    }
    if i != s.len() {
        return None;
    }
    std::str::from_utf8(s).ok()?.parse::<f32>().ok()
}

fn all_in(s: &[u8], lo: u8, hi: u8) -> bool {
    s.iter()
        .fold(true, |a, &c| a & (c.wrapping_sub(lo) <= hi - lo))
}

/// QNAME characters, `[!-?A-~]`.
fn qname_ok(s: &[u8]) -> bool {
    s.iter().fold(true, |a, &c| {
        a & (c.wrapping_sub(b'!') <= b'?' - b'!' || c.wrapping_sub(b'A') <= b'~' - b'A')
    })
}

/// `seq_nt16_table` of the characters the fast path takes (letters and `=`), as
/// `normalize_sam_sequence` and the BAM writer encode them; 0xff for the rest.
const NT16: [u8; 256] = {
    let mut t = [0xffu8; 256];
    let mut c = b'A';
    while c <= b'Z' {
        t[c as usize] = 15;
        t[(c + 32) as usize] = 15;
        c += 1;
    }
    let codes: [(u8, u8); 15] = [
        (b'A', 1),
        (b'C', 2),
        (b'M', 3),
        (b'G', 4),
        (b'R', 5),
        (b'S', 6),
        (b'V', 7),
        (b'T', 8),
        (b'U', 8),
        (b'W', 9),
        (b'Y', 10),
        (b'H', 11),
        (b'K', 12),
        (b'D', 13),
        (b'B', 14),
    ];
    let mut i = 0;
    while i < codes.len() {
        t[codes[i].0 as usize] = codes[i].1;
        t[(codes[i].0 + 32) as usize] = codes[i].1;
        i += 1;
    }
    t[b'=' as usize] = 0;
    t
};

/// The packed byte of two SEQ characters, indexed by the two bytes read as a little-endian `u16`
/// (first base in the high nibble). Only meaningful when both characters pass [`seq_ok`].
static NT16_PAIRS: [u8; 65536] = {
    let mut t = [0u8; 65536];
    let mut i = 0;
    while i < 65536 {
        let (a, b) = (NT16[i & 0xff], NT16[i >> 8]);
        t[i] = (a << 4) | (b & 0xf);
        i += 1;
    }
    t
};

/// Every character is a letter or `=` (an `NT16` entry other than 0xff).
fn seq_ok(s: &[u8]) -> bool {
    s.iter().fold(true, |a, &c| {
        a & (((c | 0x20).wrapping_sub(b'a') < 26) | (c == b'='))
    })
}

fn cigar_code(c: u8) -> Option<u32> {
    Some(match c {
        b'M' => 0,
        b'I' => 1,
        b'D' => 2,
        b'N' => 3,
        b'S' => 4,
        b'H' => 5,
        b'P' => 6,
        b'=' => 7,
        b'X' => 8,
        _ => return None,
    })
}

/// htslib `hts_reg2bin(beg, end, 14, 5)`.
fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    let (mut s, mut t) = (14, ((1i64 << 15) - 1) / 7);
    for l in (1..=5).rev() {
        if beg >> s == end >> s {
            return (t + (beg >> s)) as u16;
        }
        s += 3;
        // htslib decrements `l` first.
        t -= 1 << (3 * (l - 1));
    }
    0
}

/// Writes into a buffer already long enough (see `SamFast::encode_opt`).
struct Cursor<'a> {
    b: &'a mut [u8],
    n: usize,
}

impl Cursor<'_> {
    #[inline(always)]
    fn put(&mut self, s: &[u8]) {
        self.b[self.n..self.n + s.len()].copy_from_slice(s);
        self.n += s.len();
    }

    #[inline(always)]
    fn byte(&mut self, c: u8) {
        self.b[self.n] = c;
        self.n += 1;
    }

    #[inline(always)]
    fn take(&mut self, len: usize) -> &mut [u8] {
        let s = &mut self.b[self.n..self.n + len];
        self.n += len;
        s
    }
}

pub struct SamFast {
    names: HashMap<Vec<u8>, i32>,
    /// The last reference name looked up (records mostly come sorted).
    last: (Vec<u8>, i32),
    cigar: Vec<u32>,
    tags: Vec<[u8; 2]>,
}

impl SamFast {
    /// `refs`: the header's reference names in order.
    pub fn new<'a>(refs: impl Iterator<Item = &'a [u8]>) -> Self {
        let mut names = HashMap::new();
        for (i, n) in refs.enumerate() {
            names.entry(n.to_vec()).or_insert(i as i32);
        }
        SamFast {
            names,
            last: (Vec::new(), -1),
            cigar: Vec::new(),
            tags: Vec::new(),
        }
    }

    fn tid(&mut self, name: &[u8]) -> Option<i32> {
        if name == b"*" {
            return Some(-1);
        }
        if !name.is_empty() && name == self.last.0.as_slice() {
            return Some(self.last.1);
        }
        let t = *self.names.get(name)?;
        self.last = (name.to_vec(), t);
        Some(t)
    }

    /// Encode `line` (without its `\n`) into `out` as the raw BAM record (no `block_size`);
    /// `false` means "let noodles do it" (`out` is then unspecified).
    pub fn encode(&mut self, line: &[u8], out: &mut Vec<u8>) -> bool {
        match self.encode_opt(line, out) {
            Some(warn) => {
                if warn != 0 {
                    crate::samline::warn_fixups(warn);
                }
                true
            }
            None => false,
        }
    }

    /// Like [`Self::encode`], but returns `false` when a fixup warning would be emitted so worker
    /// threads never write warnings out of line order or with the wrong thread-local verbosity.
    fn encode_quiet(&mut self, line: &[u8], out: &mut Vec<u8>) -> bool {
        self.encode_opt(line, out) == Some(0)
    }

    fn encode_opt(&mut self, line: &[u8], out: &mut Vec<u8>) -> Option<u8> {
        let mut it = Fields {
            s: line,
            done: false,
        };
        let qname = it.next()?;
        if qname.is_empty() || qname.len() > 254 || qname == b"*" || !qname_ok(qname) {
            return None;
        }
        // noodles keeps only the 12 defined FLAG bits (htslib keeps 16): higher ones go to noodles.
        let mut flag = crate::samline::sam_flag(it.next()?)?;
        if flag > 0xfff {
            return None;
        }
        let mut tid = self.tid(it.next()?)?;
        let pos = uint(it.next()?, i32::MAX as u64)? as i64 - 1;
        let mapq = uint(it.next()?, 255)? as u8;
        let cigar = it.next()?;
        let rnext = it.next()?;
        let mut mtid = if rnext == b"=" {
            if tid < 0 {
                return None;
            }
            tid
        } else {
            self.tid(rnext)?
        };
        let mpos = uint(it.next()?, i32::MAX as u64)? as i64 - 1;
        let tlen = int32(it.next()?)?;
        let seq = it.next()?;
        let qual = it.next_len(seq.len())?;
        if seq.is_empty() || qual.is_empty() {
            return None;
        }
        let l_qseq = if seq == b"*" { 0 } else { seq.len() };
        let has_qual = qual != b"*";
        if has_qual && (qual.len() != l_qseq || !all_in(qual, b'!', b'~')) {
            return None;
        }

        self.cigar.clear();
        let (mut qlen, mut rlen) = (0u64, 0i64);
        if cigar != b"*" {
            let mut len: u32 = 0;
            let mut nd = 0;
            for &c in cigar {
                if c.is_ascii_digit() {
                    nd += 1;
                    if nd > 9 {
                        return None;
                    }
                    len = len * 10 + u32::from(c - b'0');
                } else {
                    if nd == 0 || len >= 1 << 28 {
                        return None;
                    }
                    let op = cigar_code(c)?;
                    if matches!(op, 0 | 1 | 4 | 7 | 8) {
                        qlen += u64::from(len);
                    }
                    if matches!(op, 0 | 2 | 3 | 7 | 8) {
                        rlen += i64::from(len);
                    }
                    self.cigar.push((len << 4) | op);
                    len = 0;
                    nd = 0;
                }
            }
            // noodles moves a CIGAR of more than 65535 operations to a CG tag.
            if nd != 0 || self.cigar.is_empty() || self.cigar.len() > 0xffff {
                return None;
            }
            // The BAM writer (or `bam_read1`'s check, when the CIGAR has no query bases)
            // refuses a sequence whose length differs from the CIGAR's.
            if l_qseq > 0 && qlen != l_qseq as u64 {
                return None;
            }
        }

        // `normalize_sam_record` (htslib's `sam_parse1` repairs), with htslib's warnings
        // (written once the line is taken).
        let mut warn = 0u8;
        if tid >= 0 && pos < 0 {
            tid = -1;
            warn |= crate::samline::WARN_POS;
        }
        if tid < 0 {
            flag |= 0x4;
        }
        if self.cigar.is_empty() {
            if flag & 0x4 == 0 {
                warn |= crate::samline::WARN_CIGAR;
            }
            flag |= 0x4;
        }
        // htslib's `=` is the mate of the repaired RNAME.
        if mpos < 0 && (if rnext == b"=" { tid } else { mtid }) >= 0 {
            warn |= crate::samline::WARN_MPOS;
        }
        if mtid >= 0 && mpos < 0 {
            mtid = -1;
        }

        // Every field takes at most twice its text (with its tab) in BAM form: write through a
        // cursor into a buffer sized once, then cut it to what was written.
        let bound = 2 * line.len() + 40;
        if out.len() < bound {
            out.resize(bound, 0);
        }
        let mut w = Cursor {
            b: &mut out[..],
            n: 0,
        };
        let end = pos + if rlen == 0 { 1 } else { rlen };
        let mut core = [0u8; 32];
        core[0..4].copy_from_slice(&tid.to_le_bytes());
        core[4..8].copy_from_slice(&(pos as i32).to_le_bytes());
        core[8] = (qname.len() + 1) as u8;
        core[9] = mapq;
        // noodles: no position (POS 0) is bin 4680 whatever the CIGAR spans.
        let bin = if pos < 0 { 4680 } else { reg2bin(pos, end) };
        core[10..12].copy_from_slice(&bin.to_le_bytes());
        core[12..14].copy_from_slice(&(self.cigar.len() as u16).to_le_bytes());
        core[14..16].copy_from_slice(&flag.to_le_bytes());
        core[16..20].copy_from_slice(&(l_qseq as u32).to_le_bytes());
        core[20..24].copy_from_slice(&mtid.to_le_bytes());
        core[24..28].copy_from_slice(&(mpos as i32).to_le_bytes());
        core[28..32].copy_from_slice(&tlen.to_le_bytes());
        w.put(&core);
        w.put(qname);
        w.byte(0);
        for &c in &self.cigar {
            w.put(&c.to_le_bytes());
        }
        if l_qseq > 0 {
            if !seq_ok(seq) {
                return None;
            }
            let (pairs, rest) = seq.as_chunks::<2>();
            let dst = w.take(l_qseq.div_ceil(2));
            for (d, &p) in dst.iter_mut().zip(pairs) {
                *d = NT16_PAIRS[usize::from(u16::from_le_bytes(p))];
            }
            if let [a] = rest {
                dst[pairs.len()] = NT16[*a as usize] << 4;
            }
            let dst = w.take(l_qseq);
            if has_qual {
                for (d, &q) in dst.iter_mut().zip(qual) {
                    *d = q - 33;
                }
            } else {
                dst.fill(0xff);
            }
        }

        self.tags.clear();
        for f in it {
            if f.len() < 5 || f[2] != b':' || f[4] != b':' {
                return None;
            }
            if !f[0].is_ascii_alphabetic() || !f[1].is_ascii_alphanumeric() {
                return None;
            }
            let tag = [f[0], f[1]];
            // noodles refuses duplicate tags, and its BAM writer drops a `CG` field.
            if &tag == b"CG" || self.tags.contains(&tag) || self.tags.len() >= 64 {
                return None;
            }
            self.tags.push(tag);
            let v = &f[5..];
            w.put(&tag);
            match f[3] {
                b'A' => {
                    if v.len() != 1 || !all_in(v, b'!', b'~') {
                        return None;
                    }
                    w.put(&[b'A', v[0]]);
                }
                b'i' => {
                    // htslib's smallest type: c/s/i when the text starts with `-` (so `-0` is
                    // `c`), C/S/I otherwise.
                    let n = int32(v)?;
                    if v[0] != b'-' {
                        if n <= 0xff {
                            w.put(&[b'C', n as u8]);
                        } else if n <= 0xffff {
                            let b = (n as u16).to_le_bytes();
                            w.put(&[b'S', b[0], b[1]]);
                        } else {
                            let b = (n as u32).to_le_bytes();
                            w.put(&[b'I', b[0], b[1], b[2], b[3]]);
                        }
                    } else if n >= i32::from(i8::MIN) {
                        w.put(&[b'c', n as i8 as u8]);
                    } else if n >= i32::from(i16::MIN) {
                        let b = (n as i16).to_le_bytes();
                        w.put(&[b's', b[0], b[1]]);
                    } else {
                        let b = n.to_le_bytes();
                        w.put(&[b'i', b[0], b[1], b[2], b[3]]);
                    }
                }
                b'f' => {
                    let b = simple_float(v)?.to_le_bytes();
                    w.put(&[b'f', b[0], b[1], b[2], b[3]]);
                }
                b'Z' => {
                    if v.is_empty() || !all_in(v, b' ', b'~') {
                        return None;
                    }
                    w.byte(b'Z');
                    w.put(v);
                    w.byte(0);
                }
                b'H' => {
                    if v.is_empty()
                        || !v.len().is_multiple_of(2)
                        || !v
                            .iter()
                            .all(|c| c.is_ascii_digit() || (b'A'..=b'F').contains(c))
                    {
                        return None;
                    }
                    w.byte(b'H');
                    w.put(v);
                    w.byte(0);
                }
                _ => return None,
            }
        }
        let n = w.n;
        out.truncate(n);
        Some(warn)
    }
}

/// `samx_core::io::normalize_sam_sequence`: htslib stores SEQ as 4-bit codes, so lowercase is
/// uppercased, `U` becomes `T` and anything else not in `=ACMGRSVTWYHKDBN` becomes `N`.
pub fn normalize_sequence(record: &mut noodles::sam::alignment::RecordBuf) {
    const BASES: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
    let code = |b: u8| match NT16[b as usize] {
        0xff => 15,
        c => c,
    };
    let seq = record.sequence_mut().as_mut();
    if seq.iter().all(|&b| BASES[code(b) as usize] == b) {
        return;
    }
    for b in seq.iter_mut() {
        *b = BASES[code(*b) as usize];
    }
}

/// Fuzzing: [`AlignmentReader::for_each_sam`] against [`AlignmentReader::for_each_record`] on
/// the same bytes. Every [`SamRecord::Raw`] must be, byte for byte, the BAM record noodles writes
/// for that record after `normalize_sam_record`, and must print as the same SAM line; every
/// [`SamRecord::Buf`] must be noodles' record; both must stop at the same record with the same
/// error. The first byte sets the read size of the record stream (buffer-boundary splits: 1 to 64
/// bytes, or up to ~6 KB with bit 7) and, with bit 6, BGZF-compresses the input (SAM.gz).
///
/// [`AlignmentReader::for_each_sam`]: crate::io::AlignmentReader::for_each_sam
/// [`AlignmentReader::for_each_record`]: crate::io::AlignmentReader::for_each_record
/// [`SamRecord::Raw`]: crate::io::SamRecord::Raw
/// [`SamRecord::Buf`]: crate::io::SamRecord::Buf
pub fn fuzz(data: &[u8]) {
    use std::io::{self, BufRead, BufReader, Read};

    use noodles::sam::alignment::RecordBuf;
    use noodles::sam::alignment::io::Write as _;

    use crate::header::Header;
    use crate::io::{AlignmentReader, Format, ReaderOptions, SamRecord};

    const MAX: usize = 10_000;
    let Some((&k, data)) = data.split_first() else {
        return;
    };
    struct Chunked {
        data: Vec<u8>,
        at: usize,
        chunk: usize,
    }
    impl Read for Chunked {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = buf.len().min(self.chunk).min(self.data.len() - self.at);
            buf[..n].copy_from_slice(&self.data[self.at..self.at + n]);
            self.at += n;
            Ok(n)
        }
    }
    let chunk = if k & 0x80 != 0 {
        usize::from(k & 0x3f) * 97 + 1
    } else {
        usize::from(k & 0x3f) + 1
    };
    let gz;
    let data = if k & 0x40 != 0 {
        let mut w = noodles::bgzf::io::Writer::new(Vec::new());
        if io::Write::write_all(&mut w, data).is_err() {
            return;
        }
        let Ok(v) = w.finish() else {
            return;
        };
        gz = v;
        &gz[..]
    } else {
        data
    };
    // Both sides read the same chunked input (lines straddle reads): a corrupt plain-gzip stream
    // yields more or fewer bytes before its error depending on how the compressed input arrives.
    let open = || -> Option<(AlignmentReader, Header)> {
        let c = Chunked {
            data: data.to_vec(),
            at: 0,
            chunk,
        };
        let input: Box<dyn BufRead> = Box::new(BufReader::with_capacity(chunk, c));
        let mut r = AlignmentReader::from_reader(input, &ReaderOptions::default()).ok()?;
        if !matches!(r.format(), Format::Sam | Format::SamGz) {
            return None;
        }
        let h = r.read_header().ok()?;
        Some((r, h))
    };
    let (Some((mut fast, header)), Some((mut slow, _))) = (open(), open()) else {
        return;
    };
    let parsed = header.parsed();

    let mut want: Vec<RecordBuf> = Vec::new();
    let want_res = slow.for_each_record(parsed, |rb| {
        want.push(rb.clone());
        Ok(want.len() < MAX)
    });

    let names = crate::raw::ref_names(&header);
    let mut w = noodles::bam::io::Writer::from(Vec::new());
    let (mut a, mut b) = (Vec::new(), Vec::new());
    let mut i = 0;
    let got_res = fast.for_each_sam(parsed, |item| {
        let Some(exp) = want.get(i) else {
            panic!("for_each_sam read more records than for_each_record ({i})");
        };
        i += 1;
        match item {
            SamRecord::Buf(rb) => assert!(rb == exp, "record {i}: noodles fallback differs"),
            SamRecord::Raw(raw) => {
                let n = crate::sort::normalize_sam_record(exp);
                let exp = n.as_ref().unwrap_or(exp);
                w.get_mut().clear();
                w.write_alignment_record(parsed, exp)
                    .expect("samfast took a line the BAM writer refuses");
                assert_eq!(
                    &raw[..],
                    &w.get_ref()[4..],
                    "record {i}: samfast differs from noodles' BAM record"
                );
                a.clear();
                b.clear();
                let ra = crate::raw::sam::format_record(&names, raw, &mut a);
                let rb = crate::format::format_record(&header, exp, &mut b);
                assert_eq!(ra.is_ok(), rb.is_ok(), "record {i}: SAM formatting");
                assert!(a == b, "record {i}: SAM text differs");
                // `sort::Input` takes the shortcut for these records.
                let (mut full, mut fast) = (raw.clone(), raw.clone());
                crate::sort::record::from_bam_block(&mut full, names.len() as i32)
                    .expect("from_bam_block refused a samfast record");
                crate::sort::record::from_fast_block(&mut fast);
                assert!(full == fast, "record {i}: from_fast_block differs");
            }
        }
        Ok(i < MAX)
    });
    assert_eq!(i, want.len(), "for_each_sam stopped early");
    match (got_res, want_res) {
        (Ok(true), Ok(())) => {}
        (Err(g), Err(e)) => assert_eq!(g.to_string(), e.to_string(), "different errors"),
        (g, e) => panic!("for_each_sam {g:?}, for_each_record {e:?}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bins() {
        assert_eq!(reg2bin(-1, 0), 4680);
        assert_eq!(reg2bin(0, 1), 4681);
        assert_eq!(reg2bin(0, 1 << 14), 4681);
        assert_eq!(reg2bin(0, (1 << 14) + 1), 585);
    }

    #[test]
    fn tabs() {
        for n in 0..80 {
            let mut s = vec![b'x'; n];
            assert_eq!(find_tab(&s), None);
            for t in 0..n {
                s[t] = b'\t';
                if t + 1 < n {
                    s[t + 1] = b'\t';
                }
                assert_eq!(find_tab(&s), Some(t), "{n} {t}");
                s[t] = b'x';
                if t + 1 < n {
                    s[t + 1] = b'x';
                }
            }
        }
        // Bytes 0x08 and 0x0a sit next to a tab's code; only the tab counts.
        assert_eq!(find_tab(b"\x08\x0a\x89\x88\t"), Some(4));
    }

    #[test]
    fn floats() {
        assert_eq!(simple_float(b"1.5"), Some(1.5));
        assert_eq!(simple_float(b"-2e3"), Some(-2000.0));
        for bad in ["", "-", "1.", ".5", "1e", "1e29", "nan", "+1"] {
            assert_eq!(simple_float(bad.as_bytes()), None, "{bad}");
        }
    }

    #[test]
    fn line() {
        let names: [&[u8]; 1] = [b"chr1"];
        let mut p = SamFast::new(names.into_iter());
        let mut out = Vec::new();
        let l = b"r1\t99\tchr1\t5\t60\t2S3M1D2M\t=\t20\t30\tACGTACg\tIIIII#I\tNM:i:-1\tXZ:Z:a b";
        assert!(p.encode(l, &mut out));
        assert_eq!(&out[..4], &0i32.to_le_bytes());
        assert_eq!(&out[4..8], &4i32.to_le_bytes());
        assert_eq!(out[8], 3);
        assert_eq!(&out[32..35], b"r1\0");
        assert_eq!(&out[out.len() - 11..], b"NMc\xffXZZa b\0");
        // POS 0 with a CIGAR: noodles' unmapped bin.
        assert!(p.encode(b"r0\t0\tchr1\t0\t6\t30M\t*\t0\t0\t*\t*", &mut out));
        assert_eq!(&out[10..12], &4680u16.to_le_bytes());
        for bad in [
            &b"r1\t0\tchrX\t5\t60\t*\t*\t0\t0\t*\t*"[..],
            b"r1\t0\tchr1\t5\t60\t*\t*\t0\t0\t*\t*\tXB:B:c,1",
            b"r1\t0\tchr1\t5\t60\t*\t*\t0\t0\t*\t*\r",
            b"r1\t0\tchr1\t5\t60\t3M\t*\t0\t0\tAC\t*",
            b"*\t0\tchr1\t5\t60\t*\t*\t0\t0\t*\t*",
            b"r1\t0\tchr1\t5\t60\t000M\t*\t0\t0\tAC\t*",
            b"r1\t0\tchr1\t5\t60\t4D\t*\t0\t0\tACGT\t*",
            b"r1\t0\tchr1\t5\t60\t*\t*\t0\t0\t*\t*\tCG:Z:x",
        ] {
            assert!(!p.encode(bad, &mut out), "{}", String::from_utf8_lossy(bad));
        }
    }
}
