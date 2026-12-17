//! htslib's FASTQ/FASTA writer on raw records: `fastq_state_set` (the options `bam2fq`'s
//! `set_sam_opts` gives every output file) and `fastq_format1`.

use samx_core::raw::sam::format_aux1;
use samx_core::sort::record::aux_get;

use super::rec::{BAM_FPAIRED, BAM_FQCFAIL, BAM_FREAD1, BAM_FREAD2, BAM_FREVERSE, Rec};

/// `seq_nt16_str`
pub const NT16: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
/// The complement table `fastq_format1` uses for reverse-strand reads.
const NT16_COMP: &[u8; 16] = b"!TGKCYSBAWRDMHVN";

/// Both bases of a sequence byte, complemented and in reverse order (low nibble first).
static PAIRS_RC: [[u8; 2]; 256] = {
    let mut t = [[0u8; 2]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [NT16_COMP[i & 15], NT16_COMP[i >> 4]];
        i += 1;
    }
    t
};

/// `UMI_TAGS`
pub const UMI_TAGS: usize = 5;

/// Which aux tags go on the header line (`FASTQ_OPT_AUX`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum AuxSel {
    Off,
    All,
    /// htslib's tag codes (`tag[0]*256 + tag[1]` with `char` signed).
    Some(Vec<i32>),
}

/// The `fastq_state` of an output file.
#[derive(Clone, Debug)]
pub struct Fmt {
    /// `@` (FASTQ) or `>` (FASTA).
    pub nprefix: u8,
    pub rnum: bool,
    pub casava: bool,
    pub bc: [u8; 2],
    /// `None` when `UMI[0]` is empty.
    pub umi: Option<[[u8; 2]; UMI_TAGS]>,
    pub aux: AuxSel,
}

/// A C string's bytes (up to its NUL, or the end).
fn cstr(s: &[u8]) -> &[u8] {
    match s.iter().position(|&b| b == 0) {
        Some(i) => &s[..i],
        None => s,
    }
}

/// The first two bytes of `s` as a tag (`strncpy(x, s, 2)`: missing bytes are NUL).
pub fn tag2(s: &[u8]) -> [u8; 2] {
    [
        s.first().copied().unwrap_or(0),
        if s.first().copied().unwrap_or(0) == 0 {
            0
        } else {
            s.get(1).copied().unwrap_or(0)
        },
    ]
}

/// `FASTQ_OPT_AUX` with a tag list (`None`: every tag). Warnings go to stderr as htslib's.
pub fn parse_aux_list(list: Option<&[u8]>) -> AuxSel {
    let Some(tag) = list else {
        return AuxSel::All;
    };
    if tag == b"1" {
        return AuxSel::All;
    }
    let tlen = tag.len();
    let at = |i: usize| tag.get(i).copied().unwrap_or(0);
    let mut codes = Vec::new();
    let mut i = 0;
    while i + 3 <= tlen + 1 {
        if at(i) == b',' || at(i + 1) == b',' || !(at(i + 2) == b',' || at(i + 2) == 0) {
            let end = (i + 3).min(tlen);
            eprintln!(
                "[W::fastq_state_set] Bad tag format '{}'; skipping option",
                String::from_utf8_lossy(cstr(&tag[i.min(tlen)..end]))
            );
            break;
        }
        codes.push((at(i) as i8 as i32) * 256 + (at(i + 1) as i8 as i32));
        i += 3;
    }
    AuxSel::Some(codes)
}

/// `FASTQ_OPT_UMI` with a tag list: `None` when it leaves `UMI[0]` empty.
pub fn parse_umi_list(list: &[u8]) -> Option<[[u8; 2]; UMI_TAGS]> {
    let bc: &[u8] = if list == b"1" { b"RX" } else { list };
    let mut umi = [[0u8; 2]; UMI_TAGS];
    let at = |i: usize| bc.get(i).copied().unwrap_or(0);
    let mut p = 0;
    let mut n = 0;
    let mut err = false;
    while at(p) != 0 && n < UMI_TAGS {
        if !at(p).is_ascii_alphabetic() || !at(p + 1).is_ascii_alphanumeric() {
            err = true;
            break;
        }
        let t = [at(p), at(p + 1)];
        p += 2;
        if at(p) != 0 && at(p) != b',' {
            err = true;
            break;
        }
        if at(p) == b',' {
            p += 1;
        }
        umi[n] = t;
        n += 1;
    }
    if err {
        eprintln!(
            "[W::fastq_state_set] Bad UMI tag list '{}'",
            String::from_utf8_lossy(list)
        );
    }
    (umi[0][0] != 0).then_some(umi)
}

/// Corrupted aux data while formatting (`fastq_format1` fails).
#[derive(Debug)]
pub struct BadAux;

impl Fmt {
    /// `fastq_format1` + the newline: append the record's text to `out`.
    #[inline]
    pub fn format(&self, r: &Rec, out: &mut Vec<u8>) -> Result<(), BadAux> {
        let flag = r.flag();
        let len = r.l_seq();
        out.push(self.nprefix);
        out.extend_from_slice(r.qname());

        if let Some(umi) = &self.umi {
            self.umi_part(r, umi, out);
        }

        if self.rnum && flag & BAM_FPAIRED != 0 {
            match flag & (BAM_FREAD1 | BAM_FREAD2) {
                BAM_FREAD1 => out.extend_from_slice(b"/1"),
                BAM_FREAD2 => out.extend_from_slice(b"/2"),
                _ => {}
            }
        }

        if self.casava {
            self.casava_part(r, out);
        }

        if self.aux != AuxSel::Off {
            let aux = r.aux();
            let end = aux.len();
            let mut s = 0usize;
            while end - s >= 4 {
                let tt = (aux[s] as i32) * 256 + aux[s + 1] as i32;
                let take = match &self.aux {
                    AuxSel::Some(codes) => codes.contains(&tt),
                    _ => true,
                };
                if take {
                    out.push(b'\t');
                    s = format_aux1(aux, s, out).ok_or(BadAux)?;
                } else {
                    match skip_aux(aux, s + 2) {
                        Some(e) => s = e,
                        None => break,
                    }
                }
            }
        }

        out.reserve(2 * len + 6);
        out.push(b'\n');
        let seq = r.seq_bytes();
        if flag & BAM_FREVERSE != 0 {
            push_seq_rc(seq, len, out);
        } else {
            push_seq(seq, len, out);
        }
        if self.nprefix == b'@' {
            out.extend_from_slice(b"\n+\n");
            let qual = r.quals();
            if qual.first() == Some(&0xff) {
                out.resize(out.len() + len, b'B');
            } else if flag & BAM_FREVERSE != 0 {
                out.extend(qual.iter().rev().map(|&q| q.wrapping_add(33)));
            } else {
                out.extend(qual.iter().map(|&q| q.wrapping_add(33)));
            }
        }
        out.push(b'\n');
        Ok(())
    }

    fn umi_part(&self, r: &Rec, umi: &[[u8; 2]; UMI_TAGS], out: &mut Vec<u8>) {
        // The name is out[name_at..]; look for a trailing "#..." after the last ':'.
        let name_at = out.len() - r.qname().len();
        let l = out.len();
        let mut i = l;
        // htslib scans down to index 1 of the line ('@' is at index 0).
        while i > name_at && out[i - 1] != b':' && out[i - 1] != b'#' {
            i -= 1;
        }
        let mut plex = Vec::new();
        if i > name_at && out[i - 1] == b'#' && l - (i - 1) < 255 {
            plex.extend_from_slice(&out[i - 1..]);
            out.truncate(i - 1);
        }
        let aux = r.aux();
        let mut bc = None;
        for t in umi {
            if let Ok(Some(s)) = aux_get(aux, *t) {
                bc = Some(s);
                break;
            }
        }
        if let Some(s) = bc
            && aux[s] == b'Z'
        {
            out.push(b':');
            for &c in cstr(&aux[s + 1..]) {
                out.push(if c.is_ascii_alphabetic() {
                    c.to_ascii_uppercase()
                } else {
                    b'+'
                });
            }
        }
        out.extend_from_slice(&plex);
    }

    fn casava_part(&self, r: &Rec, out: &mut Vec<u8>) {
        let flag = r.flag();
        let rnum = if flag & BAM_FREAD1 != 0 {
            b'1'
        } else if flag & BAM_FREAD2 != 0 {
            b'2'
        } else {
            b'0'
        };
        let filtered = if flag & BAM_FQCFAIL != 0 { b'Y' } else { b'N' };
        out.extend_from_slice(&[b' ', rnum, b':', filtered, b':', b'0', b':']);
        let aux = r.aux();
        match aux_get(aux, self.bc) {
            Ok(Some(s))
                if aux[s] == b'Z' && aux.get(s + 1).is_some_and(u8::is_ascii_alphabetic) =>
            {
                for &c in cstr(&aux[s + 1..]) {
                    out.push(if c.is_ascii_alphabetic() {
                        c.to_ascii_uppercase()
                    } else {
                        b'+'
                    });
                }
            }
            Ok(Some(_)) => {
                eprintln!("[W::fastq_format1] BC tag starts with non-sequence base; using '0'");
                out.push(b'0');
            }
            // No tag: "0".
            _ => out.push(b'0'),
        }
    }
}

/// htslib `skip_aux` on an aux slice (`s` at the type byte).
pub fn skip_aux(aux: &[u8], s: usize) -> Option<usize> {
    samx_core::sort::record::skip_aux(aux, s)
}

#[inline]
fn push_seq(seq: &[u8], len: usize, out: &mut Vec<u8>) {
    let start = out.len();
    out.resize(start + len, 0);
    samx_core::raw::sam::unpack_seq(seq, &mut out[start..]);
}

/// The reverse complement sixteen packed bytes (32 bases) at a time, from the end of `seq`
/// (whole bytes only) to the start of `out`: the bytes are reversed, both nibbles go through
/// the complement table and the results are stored interleaved, low nibble first. Returns the
/// packed bytes done.
#[cfg(target_arch = "aarch64")]
fn unpack_rc_wide(seq: &[u8], out: &mut [u8]) -> usize {
    use std::arch::aarch64::{
        uint8x16x2_t, vandq_u8, vdupq_n_u8, vextq_u8, vld1q_u8, vqtbl1q_u8, vrev64q_u8, vshrq_n_u8,
        vst2q_u8,
    };
    let blocks = (out.len() / 32).min(seq.len() / 16);
    // SAFETY: NEON is part of every aarch64 target samx builds for. Block `i` reads the 16
    // bytes of `seq` ending `16 * i` before its end and writes `out[32 * i..32 * i + 32]`,
    // both in bounds by the `blocks` limit above.
    unsafe {
        let table = vld1q_u8(NT16_COMP.as_ptr());
        let low = vdupq_n_u8(0x0f);
        for i in 0..blocks {
            let b = vld1q_u8(seq.as_ptr().add(seq.len() - 16 * (i + 1)));
            let b = vrev64q_u8(b);
            let b = vextq_u8::<8>(b, b);
            let lo = vqtbl1q_u8(table, vandq_u8(b, low));
            let hi = vqtbl1q_u8(table, vshrq_n_u8::<4>(b));
            vst2q_u8(out.as_mut_ptr().add(32 * i), uint8x16x2_t(lo, hi));
        }
    }
    blocks * 16
}

#[cfg(not(target_arch = "aarch64"))]
fn unpack_rc_wide(_seq: &[u8], _out: &mut [u8]) -> usize {
    0
}

#[inline]
fn push_seq_rc(seq: &[u8], len: usize, out: &mut Vec<u8>) {
    let start = out.len();
    out.resize(start + len, 0);
    let dst = &mut out[start..];
    let mut o = 0;
    if len & 1 == 1 {
        // The last base (high nibble of the last byte) comes first.
        dst[0] = NT16_COMP[(seq[len / 2] >> 4) as usize];
        o = 1;
    }
    let full = len / 2;
    let done = unpack_rc_wide(&seq[..full], &mut dst[o..]);
    let (pairs, _) = dst[o + 2 * done..].as_chunks_mut::<2>();
    for (d, &b) in pairs.iter_mut().zip(seq[..full - done].iter().rev()) {
        *d = PAIRS_RC[b as usize];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn aux_lists() {
        assert_eq!(parse_aux_list(None), AuxSel::All);
        assert_eq!(parse_aux_list(Some(b"1")), AuxSel::All);
        let rg = (b'R' as i32) * 256 + b'G' as i32;
        let bc = (b'B' as i32) * 256 + b'C' as i32;
        assert_eq!(parse_aux_list(Some(b"RG,BC")), AuxSel::Some(vec![rg, bc]));
        assert_eq!(parse_aux_list(Some(b"RG,B")), AuxSel::Some(vec![rg]));
        assert_eq!(parse_aux_list(Some(b"RG,BCX")), AuxSel::Some(vec![rg]));
        assert_eq!(parse_aux_list(Some(b"R")), AuxSel::Some(vec![]));
        assert_eq!(parse_aux_list(Some(b"")), AuxSel::Some(vec![]));
    }

    #[test]
    fn umi_lists() {
        assert_eq!(parse_umi_list(b""), None);
        assert_eq!(parse_umi_list(b"1").unwrap()[0], *b"RX");
        let u = parse_umi_list(b"OX,RX").unwrap();
        assert_eq!((u[0], u[1], u[2]), (*b"OX", *b"RX", [0, 0]));
        let u = parse_umi_list(b"OX,R").unwrap();
        assert_eq!((u[0], u[1]), (*b"OX", [0, 0]));
        assert_eq!(parse_umi_list(b"1X"), None);
    }

    #[test]
    fn seqs() {
        // ACGTN packed: A=1 C=2 G=4 T=8 N=15
        let seq = [0x12, 0x48, 0xf0];
        let mut out = Vec::new();
        push_seq(&seq, 5, &mut out);
        assert_eq!(out, b"ACGTN");
        out.clear();
        push_seq_rc(&seq, 5, &mut out);
        assert_eq!(out, b"NACGT");
        out.clear();
        push_seq_rc(&seq, 4, &mut out);
        assert_eq!(out, b"ACGT");
    }

    /// Both directions against the per-base definition, at every length around the 32-base
    /// blocks.
    #[test]
    fn seqs_match_per_base() {
        let mut x = 0x9e37_79b9u32;
        for len in 0..200usize {
            let seq: Vec<u8> = (0..len.div_ceil(2))
                .map(|_| {
                    x ^= x << 13;
                    x ^= x >> 17;
                    x ^= x << 5;
                    x as u8
                })
                .collect();
            let base = |i: usize| ((seq[i >> 1] >> ((!i & 1) << 2)) & 0xf) as usize;
            let fwd: Vec<u8> = (0..len).map(|i| NT16[base(i)]).collect();
            let rc: Vec<u8> = (0..len).rev().map(|i| NT16_COMP[base(i)]).collect();
            let mut out = b"x".to_vec();
            push_seq(&seq, len, &mut out);
            assert_eq!(&out[1..], fwd, "len {len}");
            out.truncate(1);
            push_seq_rc(&seq, len, &mut out);
            assert_eq!(&out[1..], rc, "len {len}");
        }
    }
}
