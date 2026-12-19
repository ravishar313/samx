//! `view -P` (`--fetch-pairs`): samtools' `multi_region_init` region hash (`bedidx.c`
//! `bed_hash_regions`, `bed_filter`, `bed_unify`, `bed_reglist`) and
//! `fetch_pairs_collect_mates`.

use std::collections::{HashMap, HashSet};
use std::io;

use samx_core::io::Format;
use samx_core::region::{IndexedReader, Region};
use samx_core::sort::record::RawRecord;

use super::Ctx;
use super::bed::Bed;
use super::edits;
use super::opts::{Exit, error};

const INT_MAX: i64 = i32::MAX as i64;

/// Region hash entry: sorted, merged intervals (0-based half-open) and whether the command-line
/// regions filtered it (`FILTERED` vs `ALL`).
#[derive(Default)]
struct Chr {
    a: Vec<(i64, i64)>,
    filtered: bool,
}

#[derive(Default)]
pub struct RegHash {
    map: HashMap<Vec<u8>, Chr>,
    order: Vec<Vec<u8>>,
}

/// `hts_parse_reg` (no header): the name before the last `:` and the interval after it, or the
/// whole string over `[0, INT_MAX)` when it does not parse.
fn parse_reg(s: &str) -> (Vec<u8>, i64, i64) {
    let whole = || (s.as_bytes().to_vec(), 0, INT_MAX);
    let Some(colon) = s.rfind(':') else {
        return whole();
    };
    let (b, rest) = samx_core::region::parse_decimal(&s[colon + 1..]);
    let beg = b.wrapping_sub(1).max(0);
    let end = if rest.is_empty() {
        i64::MAX
    } else if let Some(e) = rest.strip_prefix('-') {
        samx_core::region::parse_decimal(e).0
    } else {
        return whole();
    };
    if beg >= end || beg > INT_MAX || (end > INT_MAX && end != i64::MAX) {
        return whole();
    }
    (s.as_bytes()[..colon].to_vec(), beg, end.min(INT_MAX))
}

/// `bed_index` (sort) + `bed_unify` (merge overlapping or touching intervals).
fn unify(a: &mut Vec<(i64, i64)>) {
    a.sort_unstable();
    let mut out: Vec<(i64, i64)> = Vec::with_capacity(a.len());
    for &(b, e) in a.iter() {
        match out.last_mut() {
            Some(l) if l.1 >= b => l.1 = l.1.max(e),
            _ => out.push((b, e)),
        }
    }
    *a = out;
}

impl RegHash {
    fn insert(&mut self, name: &[u8], beg: i64, end: i64) {
        if !self.map.contains_key(name) {
            self.order.push(name.to_vec());
        }
        self.map
            .entry(name.to_vec())
            .or_default()
            .a
            .push((beg, end));
    }

    /// `multi_region_init`'s hash: the regions alone, the BED file alone, or the BED file
    /// intersected with the regions (per reference; references the regions do not touch, or
    /// that do not overlap them, keep their BED intervals unfiltered). `Ok(true)` when only
    /// filtered references are iterated.
    pub fn build(bed: Option<&Bed>, regions: &[String]) -> Result<(RegHash, bool), Exit> {
        let mut h = RegHash::default();
        if let Some(bed) = bed {
            for (name, a) in bed.chroms() {
                for &(b, e) in a {
                    h.insert(name, b as i64, e as i64);
                }
            }
        }
        let mut only_filtered = false;
        if !regions.is_empty() {
            let mut regs = RegHash::default();
            for r in regions {
                if r.len() + 1 > 1024 {
                    eprintln!("Region name '{r}' is too long (bigger than 1024).");
                    continue;
                }
                let (name, b, e) = parse_reg(r);
                regs.insert(&name, b, e);
            }
            if bed.is_none() {
                h = regs;
            } else {
                only_filtered = true;
                for name in &regs.order {
                    let q = &mut regs.map.get_mut(name).expect("listed").a;
                    unify(q);
                    let Some(p) = h.map.get_mut(name) else {
                        continue;
                    };
                    if p.a.is_empty() || q.is_empty() {
                        continue;
                    }
                    p.a.sort_unstable();
                    let mut new_a = Vec::new();
                    for &(beg, end) in q.iter() {
                        for &(pb, pe) in &p.a {
                            if pb >= end {
                                break;
                            }
                            if pe > beg && pb < end {
                                new_a.push((pb.max(beg), pe.min(end)));
                            }
                        }
                    }
                    if new_a.is_empty() {
                        p.filtered = false;
                    } else {
                        p.a = new_a;
                        p.filtered = true;
                    }
                }
            }
        } else if bed.is_none() {
            error("No regions or BED file have been provided. Aborting.");
            return Err(Exit(1));
        }
        for c in h.map.values_mut() {
            unify(&mut c.a);
        }
        Ok((h, only_filtered))
    }

    /// `bed_overlap`.
    pub fn overlaps(&self, chr: &[u8], beg: i64, end: i64) -> bool {
        let Some(c) = self.map.get(chr) else {
            return false;
        };
        // Merged intervals are disjoint and sorted, so ends increase with starts.
        let n = c.a.partition_point(|&(b, _)| b < end);
        n > 0 && c.a[n - 1].1 > beg
    }

    /// `hts_itr_regions`' warnings for the `bed_reglist` entries `names` (the header's
    /// references) lacks. htslib lists them in its hash table's order; this is the order they
    /// were added (the same for one).
    pub fn warn_unknown(&self, only_filtered: bool, names: &[&[u8]]) {
        for name in &self.order {
            if only_filtered && !self.map[name].filtered {
                continue;
            }
            if name.as_slice() == b"." || name.as_slice() == b"*" || names.contains(&&name[..]) {
                continue;
            }
            samx_core::hts_log::warning(
                "hts_itr_regions",
                format_args!(
                    "Region '{}' specifies an unknown reference name. Continue anyway",
                    String::from_utf8_lossy(name)
                ),
            );
        }
    }

    /// `bed_reglist` turned into regions for the multi-region iterator.
    pub fn regions(&self, only_filtered: bool) -> Vec<Region> {
        let mut out = Vec::new();
        for name in &self.order {
            let c = &self.map[name];
            if only_filtered && !c.filtered {
                continue;
            }
            match name.as_slice() {
                b"." => out.push(Region::All),
                b"*" => out.push(Region::Unmapped),
                _ => {
                    for &(b, e) in &c.a {
                        if e > b.max(0) {
                            out.push(Region::Ref {
                                name: name.clone(),
                                start: b.max(0) as u64 + 1,
                                end: Some(e as u64),
                            });
                        }
                    }
                }
            }
        }
        out
    }
}

/// Visit raw records of `regions` (multi-region iterator semantics).
fn visit<F>(
    ctx: &Ctx,
    ir: &mut IndexedReader,
    raw: bool,
    regions: &[Region],
    mut f: F,
) -> io::Result<()>
where
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    if raw && ir.query_multi_raw(ctx.in_header, regions, &mut f)? {
        return Ok(());
    }
    let mut buf = Vec::new();
    ir.query_multi(ctx.in_header, regions, |rec| {
        let norm;
        let rec = match ctx
            .sam_input
            .then(|| super::normalize_sam_record(rec))
            .flatten()
        {
            Some(n) => {
                norm = n;
                &norm
            }
            None => rec,
        };
        edits::to_raw(ctx.header, rec, &mut buf)?;
        f(&buf)
    })
}

/// `fetch_pairs_collect_mates`: records in the regions whose mates lie outside them, then
/// every record of the regions plus those mates.
pub(super) fn run(
    ctx: &mut Ctx,
    ir: &mut IndexedReader,
    format: Format,
    regions: &[String],
) -> Result<(), Exit> {
    let (hash, only_filtered) = RegHash::build(ctx.s.bed.as_ref(), regions)?;
    let mut list = hash.regions(only_filtered);
    if list.is_empty() {
        error("Region list is empty or could not be created. Aborting.");
        return Err(Exit(1));
    }
    hash.warn_unknown(only_filtered, &ctx.names);
    let raw = matches!(format, Format::Bam | Format::Cram);
    let fail_read = |e: io::Error| {
        if samx_core::filter::as_filter_error(&e).is_some() {
            // `filter=` failed (htslib printed why); `print_error_errno` shows the `ENOENT`
            // left from loading the index.
            error(format!(
                "error reading file \"{}\": No such file or directory",
                ctx.s.fn_in
            ));
        } else if noodles::sam::samx_log::is_reported(&e) {
            error(format!("error reading file \"{}\"", ctx.s.fn_in));
        } else if e.kind() != io::ErrorKind::Other || !e.to_string().is_empty() {
            error(format!(
                "error reading file \"{}\": {}",
                ctx.s.fn_in,
                super::opts::errno_text(&e)
            ));
        }
        Exit(1)
    };

    // Pass 1: names of the selected paired reads whose mates are outside the regions.
    let mut names: HashSet<Vec<u8>> = HashSet::new();
    let mut mates: Vec<Region> = Vec::new();
    let mut nunmap = false;
    let mut scratch = Vec::new();
    {
        let c: &Ctx = ctx;
        visit(c, ir, raw, &list, |rec| {
            if rec.flag() & 1 == 0 {
                return Ok(true);
            }
            let mtid = rec.mtid();
            let mpos = i64::from(rec.mpos());
            let mname = usize::try_from(mtid)
                .ok()
                .and_then(|t| c.names.get(t))
                .copied();
            if mtid >= 0 && hash.overlaps(mname.unwrap_or(b""), mpos, mpos) {
                return Ok(true);
            }
            scratch.clear();
            scratch.extend_from_slice(rec);
            if c.rejects_raw_mut(&mut scratch)? {
                return Ok(true);
            }
            names.insert(rec.qname().to_vec());
            if mtid < 0 {
                nunmap = true;
            } else if let Some(n) = mname
                && mpos >= 0
            {
                mates.push(Region::Ref {
                    name: n.to_vec(),
                    start: mpos as u64 + 1,
                    end: Some(mpos as u64 + 1),
                });
            }
            Ok(true)
        })
        .map_err(fail_read)?;
    }

    // Pass 2: the regions again plus the mates' positions (and the unplaced reads).
    // `_reglist_dup` looks each region's name up with sam_hdr_name2tid: "." and "*" give -1, and
    // the iterator skips them, so whole-file and unplaced regions are not read again.
    list.retain(|r| matches!(r, Region::Ref { .. }));
    list.extend(mates);
    if nunmap {
        list.push(Region::Unmapped);
    }
    let names_ref = &names;
    let hash_ref = &hash;
    let mut out_err = None;
    let mut processed = 0u64;
    let mut count = 0u64;
    let mut w = ctx.out.take();
    {
        let c: &Ctx = ctx;
        visit(c, ir, raw, &list, |rec| {
            let tid = rec.tid();
            let keep = (tid >= 0
                && hash_ref.overlaps(
                    c.names.get(tid as usize).copied().unwrap_or(b""),
                    i64::from(rec.pos()),
                    samx_core::raw::endpos(rec),
                ))
                || names_ref.contains(rec.qname());
            if !keep {
                return Ok(true);
            }
            processed += 1;
            scratch.clear();
            scratch.extend_from_slice(rec);
            if c.rejects_raw_mut(&mut scratch)? {
                return Ok(true);
            }
            if edits::adjust_tags(c.s.keep_tag.as_ref(), c.s.remove_tag.as_ref(), &mut scratch)
                .is_err()
            {
                return Err(io::Error::other(""));
            }
            if let Some(w) = w.as_mut()
                && let Err(e) = w.write_raw(c.header, &c.names, &scratch)
            {
                out_err = Some(e);
                return Err(io::Error::other(""));
            }
            count += 1;
            Ok(true)
        })
        .map_err(|e| {
            if let Some(o) = out_err.take() {
                error(format!("writing to output failed: {o}"));
                return Exit(1);
            }
            fail_read(e)
        })?;
    }
    ctx.out = w;
    ctx.processed += processed;
    ctx.count += count;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_reg_like_htslib() {
        assert_eq!(parse_reg("chr1"), (b"chr1".to_vec(), 0, INT_MAX));
        assert_eq!(parse_reg("chr1:100"), (b"chr1".to_vec(), 99, INT_MAX));
        assert_eq!(parse_reg("chr1:100-200"), (b"chr1".to_vec(), 99, 200));
        assert_eq!(parse_reg("chr1:1,000-2,000"), (b"chr1".to_vec(), 999, 2000));
        assert_eq!(parse_reg("chr1:abc"), (b"chr1:abc".to_vec(), 0, INT_MAX));
        assert_eq!(
            parse_reg("chr1:200-100"),
            (b"chr1:200-100".to_vec(), 0, INT_MAX)
        );
        assert_eq!(parse_reg("c:d:5-6"), (b"c:d".to_vec(), 4, 6));
    }

    #[test]
    fn overlap_and_unify() {
        let mut h = RegHash::default();
        h.insert(b"c", 10, 20);
        h.insert(b"c", 20, 30);
        h.insert(b"c", 50, 60);
        for c in h.map.values_mut() {
            unify(&mut c.a);
        }
        assert_eq!(h.map[&b"c".to_vec()].a, vec![(10, 30), (50, 60)]);
        assert!(h.overlaps(b"c", 29, 29));
        assert!(!h.overlaps(b"c", 30, 30));
        assert!(!h.overlaps(b"c", 10, 10));
        assert!(h.overlaps(b"c", 0, 11));
        assert!(!h.overlaps(b"c", 30, 50));
        assert!(!h.overlaps(b"d", 0, 100));
    }
}
