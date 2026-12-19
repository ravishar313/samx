//! htslib 1.25 `hts_detect_format2` (hts.c): what kind of file a stream is, from its first bytes
//! (decompressing gzip/BGZF and xz to look at the content), plus `format_category` and the
//! formats `hts_hopen` can open for reading.

use flate2::{Decompress, FlushDecompress, Status};

/// `enum htsExactFormat` (the members htslib detects).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Exact {
    Unknown,
    Text,
    Sam,
    Bam,
    Bai,
    Cram,
    Crai,
    Vcf,
    Bcf,
    Csi,
    Gzi,
    Tbi,
    Bed,
    Htsget,
    Empty,
    Fasta,
    Fastq,
    Fai,
    Fqi,
    Crypt4gh,
    D4,
}

/// `enum htsFormatCategory`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Category {
    Unknown,
    Sequence,
    Variant,
    Index,
    Region,
}

/// `enum htsCompression`
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Compression {
    None,
    Gzip,
    Bgzf,
    /// CRAM's own block compression.
    Custom,
    Bzip2,
    Razf,
    Xz,
    Zstd,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Format {
    pub exact: Exact,
    pub category: Category,
    pub compression: Compression,
    /// `version.major`, `version.minor` (CRAM only; -1 when unknown).
    pub major: i32,
    pub minor: i32,
}

impl Format {
    /// Whether `hts_hopen(…, "r")` sets up a reader for this format (others fail with EFTYPE,
    /// or need an htsget/crypt4gh redirection samx does not do).
    pub fn openable(&self) -> bool {
        matches!(
            self.exact,
            Exact::Bam
                | Exact::Bcf
                | Exact::Cram
                | Exact::Empty
                | Exact::Text
                | Exact::Bed
                | Exact::Fasta
                | Exact::Fastq
                | Exact::Sam
                | Exact::Vcf
        )
    }
}

/// `format_category`
fn category(f: Exact) -> Category {
    match f {
        Exact::Bam | Exact::Sam | Exact::Cram | Exact::Fastq | Exact::Fasta => Category::Sequence,
        Exact::Vcf | Exact::Bcf => Category::Variant,
        Exact::Bai
        | Exact::Crai
        | Exact::Csi
        | Exact::Fai
        | Exact::Fqi
        | Exact::Gzi
        | Exact::Tbi => Category::Index,
        Exact::Bed | Exact::D4 => Category::Region,
        _ => Category::Unknown,
    }
}

/// htslib `seq_nt16_table` (15 = not a base).
pub(crate) const NT16: [u8; 256] = {
    let mut t = [15u8; 256];
    let codes: &[(u8, u8)] = &[
        (b'=', 0),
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
        (b'N', 15),
    ];
    let mut i = 0;
    while i < codes.len() {
        let (c, v) = codes[i];
        t[c as usize] = v;
        if c != b'=' {
            t[(c + 32) as usize] = v;
        }
        i += 1;
    }
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t
};

fn is_c_space(b: u8) -> bool {
    matches!(b, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// `decompress_peek_gz`: inflate (gzip wrapper, concatenated members) as much of the first 2048
/// bytes as gives up to `cap` bytes, stopping quietly at the first error.
fn peek_gz(input: &[u8], cap: usize) -> Vec<u8> {
    let mut out = vec![0u8; cap];
    let mut produced = 0usize;
    let mut z = Decompress::new_gzip(15);
    let mut pos = 0usize;
    let mut last_in = 0usize;
    while produced < cap {
        let (in0, out0) = (z.total_in(), z.total_out());
        let r = z.decompress(&input[pos..], &mut out[produced..], FlushDecompress::Sync);
        pos += (z.total_in() - in0) as usize;
        produced += (z.total_out() - out0) as usize;
        match r {
            Ok(Status::StreamEnd) => {
                if last_in == pos {
                    break;
                }
                last_in = pos;
                z = Decompress::new_gzip(15);
            }
            Ok(Status::Ok) => {}
            Ok(Status::BufError) | Err(_) => break,
        }
    }
    out.truncate(produced);
    out
}

/// `decompress_peek_xz`: one `lzma_code(LZMA_RUN)` over the first 2048 bytes into `cap` bytes.
/// `None` is a decoder error (htslib then fails to open the file); running out of input is not.
fn peek_xz(input: &[u8], cap: usize) -> Option<Vec<u8>> {
    use std::io::Read;
    // htslib passes `lzma_easy_decoder_memusage(9)` (the 64 MiB dictionary of `xz -9` plus
    // decoder state, about 65 MiB) as the limit: a larger dictionary fails the peek.
    const MEM_LIMIT_KB: u32 = 65 * 1024;
    let mut r = lzma_rust2::XzReader::new_mem_limit(input, false, MEM_LIMIT_KB);
    let mut out = vec![0u8; cap];
    let mut n = 0;
    while n < cap {
        match r.read(&mut out[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(_) => return None,
        }
    }
    out.truncate(n);
    Some(out)
}

fn is_text_only(u: &[u8]) -> bool {
    u.iter()
        .all(|&c| c >= b' ' || c == b'\t' || c == b'\r' || c == b'\n')
}

fn is_fastaq(u: &[u8]) -> bool {
    let eol = memchr::memchr(b'\n', u);
    if !is_text_only(&u[..eol.unwrap_or(u.len())]) {
        return false;
    }
    let Some(eol) = eol else {
        return true;
    };
    let mut i = eol + 1;
    while i < u.len() && (NT16[u[i] as usize] != 15 || u[i].eq_ignore_ascii_case(&b'N')) {
        if u[i] == b'=' {
            return false;
        }
        i += 1;
    }
    i == u.len() || u[i] == b'\r' || u[i] == b'\n'
}

/// `parse_tabbed_text` with `column_len` 24: column types of the first line, or `None` for a
/// non-printable byte (C `char` is signed, so bytes >= 0x80 count as one).
fn parse_tabbed_text(u: &[u8]) -> Option<(Vec<u8>, bool)> {
    const DIGIT: u8 = 1;
    const LEADING_SIGN: u8 = 2;
    const CIGAR_OP: u8 = 4;
    const OTHER: u8 = 8;
    let mut cols = Vec::new();
    let mut start = 0usize;
    let mut seen = 0u8;
    for (s, &c) in u.iter().enumerate() {
        if (0x20..0x80).contains(&c) {
            if c.is_ascii_digit() {
                seen |= DIGIT;
            } else if (c == b'+' || c == b'-') && s == start {
                seen |= LEADING_SIGN;
            } else if b"MIDNSHP=XB".contains(&c) && s > start && u[s - 1].is_ascii_digit() {
                seen |= CIGAR_OP;
            } else {
                seen |= OTHER;
            }
        } else if c == b'\t' || c == b'\r' || c == b'\n' {
            let col = &u[start..s];
            let ty = if seen == DIGIT || seen == (LEADING_SIGN | DIGIT) {
                b'i'
            } else if seen == (DIGIT | CIGAR_OP) {
                b'C'
            } else if col.len() == 1 {
                match col[0] {
                    b'*' => b'C',
                    b'+' | b'-' | b'.' => b's',
                    _ => b'Z',
                }
            } else if col.len() >= 5 && col[2] == b':' && col[4] == b':' {
                b'O'
            } else {
                b'Z'
            };
            cols.push(ty);
            if c != b'\t' || cols.len() >= 23 {
                return Some((cols, true));
            }
            start = s + 1;
            seen = 0;
        } else {
            return None;
        }
    }
    Some((cols, false))
}

/// `colmatch`
fn colmatch(cols: &[u8], pattern: &[u8]) -> usize {
    for (i, &c) in cols.iter().enumerate() {
        let p = pattern.get(i).copied().unwrap_or(0);
        if p == b'+' {
            return i;
        }
        if !(c == p || p == b'Z') {
            return 0;
        }
    }
    cols.len()
}

/// Whether the first line of a headerless text stream (possibly truncated at the peek cap)
/// matches htslib's `hts_detect_format2` SAM column pattern (`ZiZiiCZiiZZ` + optional tags).
pub(crate) fn looks_like_sam_record(line: &[u8]) -> bool {
    let Some((cols, complete)) = parse_tabbed_text(line) else {
        return false;
    };
    !cols.is_empty()
        && colmatch(&cols, b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+") >= 9 + 2 * usize::from(complete)
}

/// `cmp_nonblank(key, u) == 0`
fn nonblank_prefix(key: &[u8], u: &[u8]) -> bool {
    let mut i = 0;
    let mut k = 0;
    while k < key.len() {
        if i >= u.len() {
            return false;
        }
        if is_c_space(u[i]) {
            i += 1;
        } else if u[i] != key[k] {
            return false;
        } else {
            i += 1;
            k += 1;
        }
    }
    true
}

/// htslib `find_file_extension`, lowercased; empty when there is none.
pub fn file_extension(fname: &str) -> Vec<u8> {
    let b = fname.as_bytes();
    let delim = fname.find("##idx##").unwrap_or(b.len());
    let at = |i: usize| b.get(i).copied().unwrap_or(0);
    let mut ext = delim;
    while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
        ext -= 1;
    }
    if at(ext) == b'.'
        && ext > 0
        && ((delim - ext == 3 && at(ext + 1) == b'g' && at(ext + 2) == b'z')
            || (delim - ext == 4
                && at(ext + 1) == b'b'
                && at(ext + 2) == b'g'
                && at(ext + 3) == b'z'))
    {
        ext -= 1;
        while ext > 0 && at(ext) != b'.' && at(ext) != b'/' {
            ext -= 1;
        }
    }
    if at(ext) != b'.' || delim - ext > 9 || delim - ext < 3 {
        return Vec::new();
    }
    b[ext + 1..delim].to_ascii_lowercase()
}

fn fmt(exact: Exact, compression: Compression) -> Format {
    Format {
        exact,
        category: category(exact),
        compression,
        major: -1,
        minor: -1,
    }
}

/// `hts_detect_format2(hfile, fname, fmt)` on `head`, the first bytes of the stream (at least
/// 2048 of them unless the stream is shorter). `None` is htslib's -1 (the open fails).
pub fn detect(head: &[u8], fname: &str) -> Option<Format> {
    let s18 = &head[..head.len().min(18)];
    let mut compression = Compression::None;
    let s: Vec<u8>;
    if s18.len() >= 2 && s18[0] == 0x1f && s18[1] == 0x8b {
        compression = Compression::Gzip;
        if s18.len() >= 18 && s18[3] & 4 != 0 {
            if &s18[12..16] == b"BC\x02\x00" {
                compression = Compression::Bgzf;
            } else if &s18[12..16] == b"RAZF" {
                compression = Compression::Razf;
            }
        }
        s = peek_gz(&head[..head.len().min(2048)], 1024);
    } else if s18.len() >= 10
        && &s18[..3] == b"BZh"
        && (&s18[4..10] == b"\x31\x41\x59\x26\x53\x59"
            || &s18[4..10] == b"\x17\x72\x45\x38\x50\x90")
    {
        // The content of a bzip2 stream can't be peeked at; the second magic is an empty one.
        if s18[4] == 0x31 {
            return Some(fmt(Exact::Unknown, Compression::Bzip2));
        }
        s = Vec::new();
        compression = Compression::Bzip2;
    } else if s18.len() >= 6 && &s18[..6] == b"\xfd7zXZ\x00" {
        compression = Compression::Xz;
        s = peek_xz(&head[..head.len().min(2048)], 1024)?;
    } else if s18.len() >= 4 && &s18[..4] == b"\x28\xb5\x2f\xfd" {
        return Some(fmt(Exact::Unknown, Compression::Zstd));
    } else {
        s = head[..head.len().min(1024)].to_vec();
    }
    let len = s.len();
    if len == 0 {
        return Some(fmt(Exact::Empty, compression));
    }
    let extension = if fname != "-" {
        file_extension(fname)
    } else {
        Vec::new()
    };

    if len >= 6 && &s[..4] == b"CRAM" && (1..=7).contains(&s[4]) && s[5] <= 7 {
        let mut f = fmt(Exact::Cram, Compression::Custom);
        f.major = i32::from(s[4]);
        f.minor = i32::from(s[5]);
        return Some(f);
    } else if len >= 4 && s[3] <= 4 {
        let found = match &s[..4] {
            b"BAM\x01" => Some(Exact::Bam),
            b"BAI\x01" => Some(Exact::Bai),
            b"BCF\x04" | b"BCF\x02" => Some(Exact::Bcf),
            b"CSI\x01" => Some(Exact::Csi),
            b"TBI\x01" => Some(Exact::Tbi),
            _ if extension == b"gzi" => Some(Exact::Gzi),
            _ => None,
        };
        if let Some(e) = found {
            return Some(fmt(e, compression));
        }
    } else if len >= 16 && &s[..16] == b"##fileformat=VCF" {
        return Some(fmt(Exact::Vcf, compression));
    } else if len >= 4
        && s[0] == b'@'
        && matches!(
            &s[..4],
            b"@HD\t" | b"@SQ\t" | b"@RG\t" | b"@PG\t" | b"@CO\t"
        )
    {
        return Some(fmt(Exact::Sam, compression));
    } else if len >= 8 && &s[..4] == b"d4\xdd\xdd" {
        return Some(fmt(Exact::D4, compression));
    } else if nonblank_prefix(b"{\"htsget\":", &s) {
        return Some(fmt(Exact::Htsget, compression));
    } else if len > 8 && &s[..8] == b"crypt4gh" {
        return Some(fmt(Exact::Crypt4gh, compression));
    } else if s[0] == b'>' && is_fastaq(&s) {
        return Some(fmt(Exact::Fasta, compression));
    } else if s[0] == b'@' && is_fastaq(&s) {
        return Some(fmt(Exact::Fastq, compression));
    } else if let Some((cols, complete)) = parse_tabbed_text(&s)
        && !cols.is_empty()
    {
        let ext = |x: &[u8]| extension.windows(x.len()).any(|w| w == x);
        if colmatch(&cols, b"ZiZiiCZiiZZOOOOOOOOOOOOOOOOOOOO+") >= 9 + 2 * usize::from(complete) {
            return Some(fmt(Exact::Sam, compression));
        } else if compression == Compression::Gzip && colmatch(&cols, b"iiiiii") == 6 {
            return Some(fmt(Exact::Crai, compression));
        } else if ext(b"fqi") && colmatch(&cols, b"Ziiiii") == 6 {
            return Some(fmt(Exact::Fqi, compression));
        } else if ext(b"fai") && colmatch(&cols, b"Ziiii") == 5 {
            return Some(fmt(Exact::Fai, compression));
        } else if colmatch(&cols, b"Zii+") >= 3 {
            return Some(fmt(Exact::Bed, compression));
        }
    }
    if is_text_only(&s) {
        return Some(fmt(Exact::Text, compression));
    }
    Some(fmt(Exact::Unknown, compression))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn d(b: &[u8], name: &str) -> (Exact, Category) {
        let f = detect(b, name).unwrap();
        (f.exact, f.category)
    }

    #[test]
    fn magic_numbers() {
        assert_eq!(
            d(b"BAI\x01\x00\x00\x00\x00", "x"),
            (Exact::Bai, Category::Index)
        );
        assert_eq!(d(b"CRAM\x03\x00abc", "x").0, Exact::Cram);
        assert_eq!(d(b"CRAM\x08\x00abc", "x").0, Exact::Unknown);
        assert_eq!(d(b"", "x").0, Exact::Empty);
        assert_eq!(d(b"\x00\x01\x02\x05", "x.gzi").0, Exact::Unknown);
        assert_eq!(d(b"\x00\x01\x02\x03", "x.gzi").0, Exact::Gzi);
        assert_eq!(d(b"\x00\x01\x02\x03", "x").0, Exact::Unknown);
        assert_eq!(d(b"##fileformat=VCFv4.2\n", "x").1, Category::Variant);
    }

    #[test]
    fn text_formats() {
        assert_eq!(d(b"@HD\tVN:1.6\n", "x").0, Exact::Sam);
        assert_eq!(d(b">c1 x\nACGTN\n", "x").0, Exact::Fasta);
        assert_eq!(d(b"@r1\nACGT\n+\nIIII\n", "x").0, Exact::Fastq);
        assert_eq!(d(b"@r1\nAC=T\n", "x").0, Exact::Text);
        assert_eq!(d(b"r\t0\tc\t1\t0\t2M\t*\t0\t0\tAC\t*\n", "x").0, Exact::Sam);
        assert_eq!(d(b"chr1\t10\t20\n", "x").0, Exact::Bed);
        assert_eq!(d(b"chr1\t10\t20\t30\t40\n", "x.fai").0, Exact::Fai);
        assert_eq!(d(b"hello world\n", "x").0, Exact::Text);
        assert_eq!(d(b" {\"htsget\": 1}", "x").0, Exact::Htsget);
        assert_eq!(d(b"caf\xc3\xa9\tx\n", "x").0, Exact::Text);
    }

    #[test]
    fn extensions() {
        assert_eq!(file_extension("a/b.SAM.gz"), b"sam.gz");
        assert_eq!(file_extension("x.fa.fai##idx##y"), b"fai");
        assert_eq!(file_extension("x.toolongext"), b"");
        assert_eq!(file_extension(".gz"), b"gz");
        assert_eq!(file_extension("a.b"), b"");
    }
}
