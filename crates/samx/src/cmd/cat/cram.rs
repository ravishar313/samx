//! CRAM inputs of `cat`: the `.crai` index as htslib holds it and `-q` (`cram_query_ncont`).
//!
//! `-q` only reads the index: the number of containers and the first and last container number,
//! optionally for a region. The index is held as htslib holds it (a nested containment list per
//! reference) because container numbers are counted in that structure's order. Concatenation
//! itself (`cram_cat`) is in `cram_out.rs`.

use std::io::{self, Read};

use samx_core::header::Header;
use samx_core::io::{AlignmentReader, Format, ReaderOptions};
use samx_core::region::{self, Region};

pub(super) const HTS_IDX_NOCOOR: i32 = -2;
pub(super) const HTS_IDX_START: i32 = -3;
const HTS_IDX_NONE: i32 = -5;

/// A `.crai` entry (`cram_index`) with the entries nested in it.
#[derive(Clone, Default)]
struct Node {
    refid: i32,
    start: i32,
    end: i32,
    offset: i64,
    kids: Vec<usize>,
    next: Option<usize>,
}

pub(super) struct Index {
    nodes: Vec<Node>,
    /// `fd->index[refid + 1]`
    top: Vec<usize>,
}

/// htslib `kget_int32`/`kget_int64`: blanks, optional `-`, digits (wrapping like C).
fn get_int(s: &[u8], pos: &mut usize) -> Option<i64> {
    let mut p = *pos;
    while p < s.len() && (s[p] == b' ' || s[p] == b'\t') {
        p += 1;
    }
    let neg = p < s.len() && s[p] == b'-';
    if neg {
        p += 1;
    }
    if p >= s.len() || !s[p].is_ascii_digit() {
        return None;
    }
    let mut v: i64 = 0;
    while p < s.len() && s[p].is_ascii_digit() {
        v = v.wrapping_mul(10).wrapping_add(i64::from(s[p] - b'0'));
        p += 1;
    }
    *pos = p;
    Some(if neg { v.wrapping_neg() } else { v })
}

impl Index {
    /// `cram_index_load` on the text of a `.crai`; `nref` is the number of header references.
    pub(super) fn parse(text: &[u8], nref: usize) -> Result<Index, String> {
        let mut nodes = vec![Node {
            refid: -1,
            start: i32::MIN,
            end: i32::MAX,
            ..Node::default()
        }];
        let mut top = vec![0usize];
        let mut stack = vec![0usize];
        let mut idx = 0usize;
        let mut pos = 0usize;
        if text.is_empty() {
            return Err("empty index".into());
        }
        while pos < text.len() {
            let mut f = [0i64; 6];
            for v in &mut f {
                *v = get_int(text, &mut pos).ok_or("malformed index")?;
            }
            let (refid, start) = (f[0] as i32, f[1] as i32);
            let end = (f[2] as i32).wrapping_add(start).wrapping_sub(1);
            if refid < -1 || i64::from(refid) >= nref as i64 {
                return Err(format!("Malformed index file, refid {refid}"));
            }
            if refid != nodes[idx].refid {
                let want = (refid + 2) as usize;
                while top.len() < want {
                    nodes.push(Node::default());
                    top.push(nodes.len() - 1);
                }
                idx = top[(refid + 1) as usize];
                if !nodes[idx].kids.is_empty() {
                    return Err("Index is not sorted".into());
                }
                nodes[idx].refid = refid;
                nodes[idx].start = i32::MIN;
                nodes[idx].end = i32::MAX;
                stack.clear();
                stack.push(idx);
            }
            while !(start >= nodes[idx].start && end <= nodes[idx].end)
                || (nodes[idx].start == 0 && nodes[idx].refid == -1)
            {
                stack.pop();
                idx = *stack.last().ok_or("malformed index")?;
            }
            nodes.push(Node {
                refid,
                start,
                end,
                offset: f[3],
                ..Node::default()
            });
            let id = nodes.len() - 1;
            nodes[idx].kids.push(id);
            idx = id;
            stack.push(idx);
            while pos < text.len() && text[pos] != b'\n' {
                pos += 1;
            }
            pos += 1;
        }
        let mut index = Index { nodes, top };
        index.link();
        Ok(index)
    }

    /// Pre-order of the entries below (and including) `root`.
    fn preorder(&self, root: usize) -> Vec<usize> {
        let mut out = Vec::new();
        let mut todo = vec![root];
        while let Some(n) = todo.pop() {
            out.push(n);
            todo.extend(self.nodes[n].kids.iter().rev());
        }
        out
    }

    /// `link_index`: thread a list through the entries.
    fn link(&mut self) {
        let mut last: Option<usize> = None;
        for i in 0..self.top.len() {
            for n in self.preorder(self.top[i]) {
                if let Some(l) = last {
                    self.nodes[l].next = Some(n);
                }
                if self.nodes[n].offset != 0 {
                    last = Some(n);
                }
            }
        }
        if let Some(l) = last {
            self.nodes[l].next = None;
        }
    }

    /// `cram_num_containers_between`: `(count, first, last)`.
    pub(super) fn containers_between(&self, cstart: i64, cend: i64) -> (i64, i64, i64) {
        let sz = self.top.len();
        let (mut count, mut last_pos) = (0i64, -99i64);
        let (mut first, mut last) = (-1i64, -1i64);
        for i in 0..sz {
            let j = if i + 1 == sz { 0 } else { i + 1 };
            for n in self.preorder(self.top[j]) {
                let off = self.nodes[n].offset;
                if off != 0 {
                    if off != last_pos {
                        if off >= cstart && (cend == 0 || off <= cend) {
                            if first < 0 {
                                first = count;
                            }
                            last = count;
                        }
                        count += 1;
                    }
                    last_pos = off;
                }
            }
        }
        (last - first + 1, first, last)
    }

    /// The entries in the order htslib walks them for container numbers: reference by
    /// reference with `*` (`fd->index[0]`) last, each in pre-order; tops without entries skipped.
    fn walk(&self) -> impl Iterator<Item = usize> + '_ {
        let sz = self.top.len();
        (0..sz)
            .map(move |i| if i + 1 == sz { 0 } else { i + 1 })
            .filter(|&j| !self.nodes[self.top[j]].kids.is_empty())
            .flat_map(|j| self.preorder(self.top[j]))
    }

    /// `cram_container_num2offset`: the offset of container `num` (counting from 0), or -1.
    pub(super) fn num2offset(&self, num: i64) -> i64 {
        let (mut nc, mut last_pos) = (0i64, -9i64);
        for n in self.walk() {
            let off = self.nodes[n].offset;
            if off != 0 {
                if off != last_pos {
                    if nc == num {
                        return off;
                    }
                    nc += 1;
                }
                last_pos = off;
            }
        }
        -1
    }

    /// `cram_container_offset2num`: the number of the first container at `pos` or later, or -1.
    pub(super) fn offset2num(&self, pos: i64) -> i64 {
        let (mut nc, mut last_pos) = (0i64, -9i64);
        for n in self.walk() {
            let off = self.nodes[n].offset;
            if off != 0 {
                if off != last_pos {
                    if off >= pos {
                        return nc;
                    }
                    nc += 1;
                }
                last_pos = off;
            }
        }
        -1
    }

    /// `cram_index_query`
    fn query(&self, refid: i32, pos: i64, from: Option<usize>) -> Option<usize> {
        let mut refid = refid;
        let mut pos = pos;
        if let Some(f) = from {
            if refid == HTS_IDX_NOCOOR {
                refid = -1;
            }
            let e = self.nodes[f].next?;
            let n = &self.nodes[e];
            return (n.refid == refid && i64::from(n.start) <= pos).then_some(e);
        }
        match refid {
            -4 | HTS_IDX_NONE => return None,
            -1 | HTS_IDX_NOCOOR => {
                refid = -1;
                pos = -1;
            }
            HTS_IDX_START => {
                let mut best: Option<(i64, usize)> = None;
                for &t in &self.top {
                    if let Some(&k) = self.nodes[t].kids.first()
                        && best.is_none_or(|(o, _)| self.nodes[k].offset < o)
                    {
                        best = Some((self.nodes[k].offset, k));
                    }
                }
                return best.map(|(_, k)| k);
            }
            r if r < HTS_IDX_NONE || (r + 1) as usize >= self.top.len() => return None,
            _ => {}
        }
        let kids = &self.nodes[self.top[(refid + 1) as usize]].kids;
        if kids.is_empty() {
            return None;
        }
        let e = |k: isize| &self.nodes[kids[k as usize]];
        let nslice = kids.len() as isize;
        let (mut i, mut j) = (0isize, nslice - 1);
        let mut k = j / 2;
        while k != i {
            let n = e(k);
            if n.refid > refid {
                j = k;
            } else if n.refid < refid {
                i = k;
            } else if i64::from(n.start) >= pos {
                j = k;
            } else {
                i = k;
            }
            k = (j - i) / 2 + i;
        }
        if j >= 0 && i64::from(e(j).start) < pos && e(j).refid == refid {
            i = j;
        }
        while i > 0 && i64::from(e(i - 1).end) >= pos {
            i -= 1;
        }
        while i + 1 < nslice && (e(i).refid < refid || i64::from(e(i).end) < pos) {
            i += 1;
        }
        Some(kids[i as usize])
    }

    /// `cram_index_query_last`
    fn query_last(&self, refid: i32, end: i64) -> Option<usize> {
        let mut prev;
        let mut e = None;
        loop {
            prev = e;
            e = self.query(refid, end, prev);
            if e.is_none() {
                break;
            }
        }
        let mut e = prev?;
        loop {
            let prev = e;
            match self.nodes[e].next {
                Some(n) if self.nodes[n].offset == self.nodes[prev].offset => e = n,
                _ => return Some(prev),
            }
        }
    }

    /// `cram_index_extents`: offsets of the first and last container of a region.
    pub(super) fn extents(&self, refid: i32, start: i64, end: i64) -> Option<(i64, i64)> {
        let first = self.query(refid, start, None)?;
        let last = self.query_last(refid, end)?;
        Some((self.nodes[first].offset, self.nodes[last].offset))
    }
}

/// `hts_idx_check_local(fn, HTS_FMT_CRAI)`: `fn.crai`, then `fn` without its extension.
pub(super) fn find_crai(path: &str) -> Option<String> {
    let p = format!("{path}.crai");
    if std::path::Path::new(&p).exists() {
        return Some(p);
    }
    let dot = path.rfind('.').filter(|&i| i > 0)?;
    let p = format!("{}.crai", &path[..dot]);
    std::path::Path::new(&p).exists().then_some(p)
}

/// `cram_index_load` as `sam_index_load` calls it: the index of CRAM `name` (`file##idx##index`
/// names its index), with htslib's message when it cannot be found or opened.
pub(super) fn load_index(name: &str, nref: usize) -> Option<Index> {
    let (data_path, explicit) = match name.split_once("##idx##") {
        Some((p, i)) => (p, Some(i)),
        None => (name, None),
    };
    if samx_core::remote::is_url(data_path) || explicit.is_some_and(samx_core::remote::is_url) {
        const MAX_INDEX_BYTES: u64 = 256 << 20;
        let raw = match region::load_index_bytes(data_path, explicit, ".crai", MAX_INDEX_BYTES) {
            Ok(r) => r,
            Err(_) => {
                eprintln!("[E::cram_index_load] Could not retrieve index file for '{name}'");
                return None;
            }
        };
        const MAX_CRAI_UNCOMPRESSED: u64 = 256 << 20;
        let text = if raw.starts_with(&[0x1f, 0x8b]) {
            let mut out = Vec::new();
            flate2::read::MultiGzDecoder::new(&raw[..])
                .take(MAX_CRAI_UNCOMPRESSED.saturating_add(1))
                .read_to_end(&mut out)
                .ok()?;
            if out.len() as u64 > MAX_CRAI_UNCOMPRESSED {
                eprintln!(
                    "[E::cram_index_load] Uncompressed index exceeds size limit for '{name}'"
                );
                return None;
            }
            out
        } else {
            raw
        };
        return Index::parse(&text, nref).ok();
    }
    let path = match explicit {
        Some(i) => i.to_string(),
        None => match find_crai(name) {
            Some(p) => p,
            None => {
                eprintln!("[E::cram_index_load] Could not retrieve index file for '{name}'");
                return None;
            }
        },
    };
    if samx_core::io::open_file(&path).is_err() {
        eprintln!("[E::cram_index_load] Could not open index file '{path}'");
        return None;
    }
    let text = read_index_text(&path).ok()?;
    Index::parse(&text, nref).ok()
}

pub(super) fn read_index_text(path: &str) -> io::Result<Vec<u8>> {
    let raw = samx_core::io::read_file(path)?;
    if raw.starts_with(&[0x1f, 0x8b]) {
        let mut out = Vec::new();
        flate2::read::MultiGzDecoder::new(&raw[..]).read_to_end(&mut out)?;
        Ok(out)
    } else {
        Ok(raw)
    }
}

/// `(tid, beg, end)` of `sam_itr_querys` on a region.
pub(super) fn region_span(reg: &str, header: &Header) -> Option<(i32, i64, i64)> {
    Some(match region::parse(reg, header).ok()? {
        Region::All => (HTS_IDX_START, 0, i64::MAX),
        Region::Unmapped => (HTS_IDX_NOCOOR, 0, i64::MAX),
        Region::Ref { name, start, end } => {
            let tid = header
                .parsed()
                .reference_sequences()
                .get_index_of(&name[..])?;
            (
                tid as i32,
                start.saturating_sub(1) as i64,
                end.map_or(i64::MAX, |e| e as i64),
            )
        }
    })
}

/// `cram_query_ncont`
pub(super) fn query_ncont(infns: &[String], reg: Option<&str>) -> u8 {
    query_ncont_to(infns, reg, &mut io::stdout().lock())
}

fn query_ncont_to(infns: &[String], reg: Option<&str>, out: &mut dyn std::io::Write) -> u8 {
    for name in infns {
        let file = name.split_once("##idx##").map_or(name.as_str(), |(f, _)| f);
        let mut reader = match AlignmentReader::open(file, &ReaderOptions::default()) {
            Ok(r) if r.format() == Format::Cram => r,
            _ => {
                let _ = out.flush();
                eprintln!("samtools cat: Couldn't open file {name}");
                return 1;
            }
        };
        let Ok(header) = reader.read_header() else {
            let _ = out.flush();
            eprintln!("samtools cat: Unable to read header");
            return 1;
        };
        let nref = header.parsed().reference_sequences().len();
        let _ = out.flush();
        let Some(index) = load_index(name, nref) else {
            eprintln!("samtools cat: No index found");
            return 1;
        };
        let (mut cstart, mut cend) = (0i64, 0i64);
        if let Some(reg) = reg {
            let Some((tid, beg, end)) = region_span(reg, &header) else {
                let _ = out.flush();
                eprintln!("samtools cat: Unable to parse region");
                return 1;
            };
            let Some((s, e)) = index.extents(tid, beg, end) else {
                let _ = out.flush();
                eprintln!("samtools cat: Failed to query index");
                return 1;
            };
            (cstart, cend) = (s, e);
        }
        let (nc, first, last) = index.containers_between(cstart, cend);
        let _ = writeln!(out, "{name}\t{nc}\t{first}\t{last}");
    }
    let _ = out.flush();
    0
}

/// Fuzz helper: the `.crai` parser and queries on arbitrary text.
pub fn fuzz_index(data: &[u8]) {
    if let Ok(ix) = Index::parse(data, 4) {
        let _ = ix.containers_between(0, 0);
        for refid in [-2, -1, 0, 1, 3] {
            let _ = ix.extents(refid, 0, i64::MAX);
            let _ = ix.extents(refid, 100, 400);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// samtools 1.25's `cat -q` output on the fixtures (paths stripped).
    fn counts(args: &[&str], reg: Option<&str>) -> (u8, String) {
        let root = concat!(env!("CARGO_MANIFEST_DIR"), "/../../tests/data/small/");
        let files: Vec<String> = args.iter().map(|a| format!("{root}{a}")).collect();
        let mut out = Vec::new();
        let rc = query_ncont_to(&files, reg, &mut out);
        let text = String::from_utf8(out).unwrap().replace(root, "");
        (rc, text)
    }

    #[test]
    fn container_counts_match_samtools() {
        let m = "cat/multi.cram";
        assert_eq!(counts(&[m], None), (0, format!("{m}\t6\t0\t5\n")));
        assert_eq!(
            counts(&["merge/a.cram"], None),
            (0, "merge/a.cram\t4\t0\t3\n".into())
        );
        assert_eq!(
            counts(&[m, "merge/a.cram"], None),
            (0, format!("{m}\t6\t0\t5\nmerge/a.cram\t4\t0\t3\n"))
        );
        assert_eq!(counts(&[m], Some("chr1")), (0, format!("{m}\t2\t0\t1\n")));
        assert_eq!(
            counts(&[m], Some("chr1:100-400")),
            (0, format!("{m}\t1\t0\t0\n"))
        );
        assert_eq!(
            counts(&[m], Some("chr3:2000-2500")),
            (0, format!("{m}\t2\t4\t5\n"))
        );
        assert_eq!(counts(&[m], Some("chr2")), (0, format!("{m}\t2\t2\t3\n")));
    }

    #[test]
    fn errors_match_samtools() {
        let m = "cat/multi.cram";
        assert_eq!(counts(&["cat/nocrai.cram"], None).0, 1);
        assert_eq!(
            counts(&[m, "cat/nocrai.cram"], None),
            (1, format!("{m}\t6\t0\t5\n"))
        );
        assert_eq!(counts(&["cat/nonexistent.cram"], None).0, 1);
        assert_eq!(counts(&[m], Some("*")).0, 1);
        assert_eq!(counts(&[m], Some("nochr:1-5")).0, 1);
        assert_eq!(counts(&[m], Some("#:0-1")).0, 1);
        assert_eq!(counts(&[m, "merge/a.cram"], Some("chr4")).0, 1);
    }
}
