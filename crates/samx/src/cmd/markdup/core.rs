//! `bam_mark_duplicates` (samtools 1.25 `bam_markdup.c`) on raw BAM records.
//!
//! Reads stay in a FIFO window (`klist` in samtools) addressed by a running id; the pair and
//! single hashes map duplicate keys to ids. Links between duplicates (`--no-multi-dup` off)
//! are ids too. samtools can follow such a link to a read it has already written (its list
//! node is then recycled); samx treats a link to a written read as absent.

use std::collections::{HashMap, VecDeque};
use std::fs::File;
use std::hash::{BuildHasherDefault, Hash, Hasher};
use std::io::{self, BufReader, BufWriter, Read, Write};

use regex::bytes::Regex;
use samx_core::header::{Header, line_tag};
use samx_core::sort::RecordWriter;
use samx_core::sort::record::{RawRecord, ReadError};

use super::names::{self, CoordRegex, Coords, WARNING_MAX, do_hash, print_error};
use crate::cmd::rawbam::{self as rb, Records, *};

const O_FF: i8 = 2;
const O_RR: i8 = 3;
const O_FR: i8 = 5;
const O_RF: i8 = 7;
const R_LE: i8 = 11;
const R_RI: i8 = 13;

/// Everything `md_param_t` holds that the marking needs.
pub struct Params {
    pub remove_dups: bool,
    pub max_length: i32,
    pub do_stats: bool,
    pub supp: bool,
    pub tag: bool,
    pub opt_dist: i32,
    pub clear: bool,
    pub mode_seq: bool,
    pub include_fails: bool,
    pub check_chain: bool,
    pub stats_file: Option<String>,
    pub arg_list: String,
    pub coords: Option<CoordRegex>,
    pub barcode: Option<[u8; 2]>,
    pub bc_rgx: Option<Regex>,
    pub read_groups: bool,
    pub json: bool,
    pub dc: bool,
    pub move_umi: bool,
    pub umi_sep: u8,
    /// Temporary file prefix (`-S`).
    pub prefix: String,
    pub no_pg: bool,
    pub pg: Option<String>,
}

#[derive(Clone, Copy, Default, Debug)]
struct Key {
    this_coord: i64,
    other_coord: i64,
    this_ref: i32,
    other_ref: i32,
    barcode: i32,
    read_group: i32,
    single: i8,
    leftmost: i8,
    orientation: i8,
}

impl PartialEq for Key {
    /// `key_equal`
    fn eq(&self, b: &Self) -> bool {
        let a = self;
        if a.this_coord != b.this_coord
            || a.orientation != b.orientation
            || a.this_ref != b.this_ref
            || a.single != b.single
            || a.barcode != b.barcode
            || a.read_group != b.read_group
        {
            return false;
        }
        a.single != 0
            || (a.other_coord == b.other_coord
                && a.leftmost == b.leftmost
                && a.other_ref == b.other_ref)
    }
}

impl Eq for Key {}

impl Hash for Key {
    fn hash<H: Hasher>(&self, h: &mut H) {
        h.write_i64(self.this_coord);
        h.write_i32(self.this_ref);
        h.write_i8(self.orientation);
        h.write_i32(self.barcode);
        h.write_i32(self.read_group);
        h.write_i8(self.single);
        if self.single == 0 {
            h.write_i64(self.other_coord);
            h.write_i32(self.other_ref);
            h.write_i8(self.leftmost);
        }
    }
}

/// A small multiplicative hasher (the keys are plain integers).
#[derive(Default)]
struct FxHasher(u64);

impl Hasher for FxHasher {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.write_u64(b as u64);
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = (self.0.rotate_left(5) ^ v).wrapping_mul(0x51_7c_c1_b7_27_22_0a_95);
    }
    fn write_i64(&mut self, v: i64) {
        self.write_u64(v as u64)
    }
    fn write_i32(&mut self, v: i32) {
        self.write_u64(v as u32 as u64)
    }
    fn write_i8(&mut self, v: i8) {
        self.write_u64(v as u8 as u64)
    }
}

type Fx = BuildHasherDefault<FxHasher>;

/// One `read_queue_t`.
struct Entry {
    b: Vec<u8>,
    pair_key: Key,
    single_key: Key,
    duplicate: Option<u64>,
    original: Option<u64>,
    dc: i64,
    pos: i64,
    dup_checked: bool,
    read_group: usize,
}

#[derive(Clone, Copy, Default)]
struct Stats {
    reading: i64,
    writing: i64,
    excluded: i64,
    duplicate: i64,
    single: i64,
    pair: i64,
    single_dup: i64,
    examined: i64,
    optical: i64,
    single_optical: i64,
    np_duplicate: i64,
    np_opt_duplicate: i64,
}

struct DupInfo {
    name: Option<Vec<u8>>,
    optical: bool,
    read_group: usize,
}

/// `check_t`
struct Check {
    id: u64,
    score: i64,
    mate_score: i64,
    x: i64,
    y: i64,
    opt: bool,
    beg: usize,
    len: i64,
}

/// Which optical counter `mark_duplicates` bumps.
#[derive(Clone, Copy)]
enum OptCounter {
    Pair(usize),
    Single(usize),
}

/// A failure: the messages to print (already formatted, without the trailing newline).
pub struct Fail(pub Vec<String>);

fn fail(m: impl Into<String>) -> Fail {
    Fail(vec![m.into()])
}

/// Where written reads go: the output, or the `-S` temporary file.
enum Sink<'a> {
    Out(&'a mut RecordWriter),
    Temp(BufWriter<File>),
}

struct Md<'a> {
    p: &'a Params,
    header: &'a Header,
    queue: VecDeque<Entry>,
    base: u64,
    pair_hash: HashMap<Key, u64, Fx>,
    single_hash: HashMap<Key, u64, Fx>,
    dup_hash: HashMap<Vec<u8>, DupInfo>,
    rg_hash: HashMap<Vec<u8>, usize>,
    stats: Vec<Stats>,
    warn_bc: i64,
    warn_opt: i64,
    prev_tid: i32,
    prev_coord: i64,
    sink: Sink<'a>,
    check: Vec<Check>,
}

/// `has_mate`
fn has_mate(b: &[u8]) -> bool {
    b.flag() & BAM_FPAIRED != 0
        && b.flag() & BAM_FMUNMAP == 0
        && !(b.mtid() == -1 && b.mpos() == -1)
}

/// `unclipped_start(b, 1)`
fn unclipped_start(b: &[u8]) -> i64 {
    let mut clipped = 0i64;
    for op in rb::cigar_ops(b) {
        let o = op & 0xf;
        if o == BAM_CSOFT_CLIP || o == BAM_CHARD_CLIP {
            clipped += (op >> 4) as i64;
        } else {
            break;
        }
    }
    b.pos() as i64 - clipped + 1
}

/// `unclipped_end(b, 1)`
fn unclipped_end(b: &[u8]) -> i64 {
    let mut clipped = 0i64;
    for op in rb::cigar_ops(b).into_iter().rev() {
        let o = op & 0xf;
        if o == BAM_CSOFT_CLIP || o == BAM_CHARD_CLIP {
            clipped += (op >> 4) as i64;
        } else {
            break;
        }
    }
    endpos(b) + clipped
}

/// `get_mate_score`: `None` is samtools' -1 (no `ms` tag, or an `ms` of -1).
fn mate_score(b: &[u8]) -> Option<i64> {
    match rb::find(b, b"ms") {
        Some(s) => {
            let v = rb::aux2i(&b[s..]);
            (v != -1).then_some(v)
        }
        None => {
            print_error("error, no ms score tag. Please run samtools fixmate on file first.\n");
            None
        }
    }
}

impl<'a> Md<'a> {
    fn get(&self, id: u64) -> Option<&Entry> {
        id.checked_sub(self.base)
            .and_then(|i| self.queue.get(i as usize))
    }

    fn get_mut(&mut self, id: u64) -> Option<&mut Entry> {
        id.checked_sub(self.base)
            .and_then(|i| self.queue.get_mut(i as usize))
    }

    fn e(&self, id: u64) -> &Entry {
        self.get(id).expect("live read")
    }

    fn em(&mut self, id: u64) -> &mut Entry {
        self.get_mut(id).expect("live read")
    }

    /// A link to a read still in the window (see the module docs).
    fn live(&self, link: Option<u64>) -> Option<u64> {
        link.filter(|&id| self.get(id).is_some())
    }

    /// The barcode hash of a read (`--barcode-tag` / `--barcode-name` / `--barcode-rgx`).
    fn barcode(&mut self, b: &[u8]) -> i32 {
        let incoming = self.warn_bc;
        let mut barcode = 0i32;
        if let Some(tag) = self.p.barcode {
            if let Some(s) = rb::find(b, &tag) {
                match rb::aux2z(&b[s..]) {
                    Some(bar) => barcode = do_hash(bar) as i32,
                    None => {
                        self.warn_bc += 1;
                        if self.warn_bc <= WARNING_MAX {
                            let t =
                                String::from_utf8_lossy(&tag[..if tag[1] == 0 { 1 } else { 2 }])
                                    .into_owned();
                            print_error(&format!(
                                "warning, {t} tag wrong type. Aux tag needs to be a string type.\n"
                            ));
                        }
                    }
                }
            }
        } else if let Some(re) = &self.p.bc_rgx {
            let qname = b.qname();
            match names::barcode_span(re, qname) {
                Ok((s, e)) => barcode = do_hash(&qname[s..e]) as i32,
                Err(matched) => {
                    self.warn_bc += 1;
                    if self.warn_bc <= WARNING_MAX {
                        let q = String::from_utf8_lossy(qname);
                        if matched {
                            print_error(&format!(
                                "warning, barcode regex unable to match substring on {q}.\n"
                            ));
                        } else {
                            print_error(&format!(
                                "warning, barcode regex match error \"No match\" on {q}.\n"
                            ));
                        }
                    }
                }
            }
        }
        if self.warn_bc == WARNING_MAX && incoming != self.warn_bc {
            print_error(&format!(
                "warning, {} barcode read warnings.  New warnings will not be reported.\n",
                self.warn_bc
            ));
        }
        barcode
    }

    /// `make_pair_key`
    fn make_pair_key(&mut self, b: &[u8], rg: usize) -> Result<Key, ()> {
        let this_ref = b.tid() + 1;
        let other_ref = b.mtid() + 1;
        let mut this_coord = unclipped_start(b);
        let this_end = unclipped_end(b);
        let Some(mc) = rb::find(b, b"MC") else {
            print_error("error, no MC tag. Please run samtools fixmate on file first.\n");
            return Err(());
        };
        if b[mc] != b'Z' && b[mc] != b'H' {
            print_error(
                "error, MC tag wrong type. Please use the MC tag provided by samtools fixmate.\n",
            );
            return Err(());
        }
        let mpos = b.mpos() as i64;
        let other_end = names::unclipped_other_end(mpos, b, mc + 1);
        let mut other_coord = names::unclipped_other_start(mpos, b, mc + 1);
        let (rev, mrev) = (is_rev(b), is_mrev(b));
        let read1 = b.flag() & BAM_FREAD1 != 0;
        let leftmost: bool;
        let orientation: i8;
        if !self.p.mode_seq {
            leftmost = if this_ref != other_ref {
                this_ref < other_ref
            } else if rev == mrev {
                if !rev {
                    this_coord <= other_coord
                } else {
                    this_end <= other_end
                }
            } else if rev {
                this_end <= other_coord
            } else {
                this_coord <= other_end
            };
            if leftmost {
                if rev == mrev {
                    other_coord = other_end;
                    orientation = if !rev == read1 { O_FF } else { O_RR };
                } else if !rev {
                    orientation = O_FR;
                    other_coord = other_end;
                } else {
                    orientation = O_RF;
                    this_coord = this_end;
                }
            } else if rev == mrev {
                this_coord = this_end;
                orientation = if !rev == read1 { O_RR } else { O_FF };
            } else if !rev {
                orientation = O_RF;
                other_coord = other_end;
            } else {
                orientation = O_FR;
                this_coord = this_end;
            }
        } else {
            let diff = if this_ref != other_ref {
                (this_ref - other_ref) as i64
            } else if rev == mrev {
                if !rev {
                    this_coord - other_coord
                } else {
                    this_end - other_end
                }
            } else if rev {
                this_end - other_coord
            } else {
                this_coord - other_end
            };
            leftmost = if diff < 0 {
                true
            } else if diff > 0 {
                false
            } else if b.pos() == b.mpos() {
                read1
            } else {
                b.pos() < b.mpos()
            };
            orientation = if leftmost {
                if rev == mrev {
                    if !rev { O_FF } else { O_RR }
                } else if !rev {
                    O_FR
                } else {
                    O_RF
                }
            } else if rev == mrev {
                if !rev { O_RR } else { O_FF }
            } else if !rev {
                O_RF
            } else {
                O_FR
            };
            this_coord = if !rev {
                unclipped_start(b)
            } else {
                unclipped_end(b)
            };
            other_coord = if !mrev {
                names::unclipped_other_start(mpos, b, mc + 1)
            } else {
                names::unclipped_other_end(mpos, b, mc + 1)
            };
        }
        let barcode = self.barcode(b);
        Ok(Key {
            single: 0,
            this_ref,
            this_coord,
            other_ref,
            other_coord,
            leftmost: if leftmost { R_LE } else { R_RI },
            orientation,
            barcode,
            read_group: rg as i32,
        })
    }

    /// `make_single_key`
    fn make_single_key(&mut self, b: &[u8], rg: usize) -> Key {
        let (this_coord, orientation) = if is_rev(b) {
            (unclipped_end(b), O_RR)
        } else {
            (unclipped_start(b), O_FF)
        };
        let barcode = self.barcode(b);
        Key {
            single: 1,
            this_ref: b.tid() + 1,
            this_coord,
            orientation,
            barcode,
            read_group: rg as i32,
            ..Key::default()
        }
    }

    /// `is_optical_duplicate`
    fn is_optical(&mut self, ori: &[u8], dup: &[u8]) -> bool {
        let r = self.p.coords.as_ref();
        let Ok(o) = names::coordinates(r, ori, &mut self.warn_opt) else {
            return false;
        };
        let Ok(d) = names::coordinates(r, dup, &mut self.warn_opt) else {
            return false;
        };
        close_enough(ori, &o, dup, &d, self.p.opt_dist as i64)
    }

    /// `mark_duplicates`
    fn mark_duplicates(
        &mut self,
        ori: u64,
        dup: u64,
        read_group: usize,
        counter: OptCounter,
    ) -> Result<(), Fail> {
        let incoming = self.warn_opt;
        let ori_name = self.e(ori).b.qname().to_vec();
        or_flag(&mut self.em(dup).b, BAM_FDUP);
        if self.p.tag && rb::update_str(&mut self.em(dup).b, b"do", &ori_name).is_err() {
            return Err(fail("samtools markdup: error, unable to append 'do' tag."));
        }
        let mut optical = false;
        if self.p.opt_dist != 0 {
            let dup_name = self.e(dup).b.qname().to_vec();
            if self.is_optical(&ori_name, &dup_name) {
                let _ = rb::update_str(&mut self.em(dup).b, b"dt", b"SQ");
                optical = true;
                match counter {
                    OptCounter::Pair(g) => self.stats[g].optical += 1,
                    OptCounter::Single(g) => self.stats[g].single_optical += 1,
                }
            } else {
                let _ = rb::update_str(&mut self.em(dup).b, b"dt", b"LB");
            }
        }
        if self.warn_opt == WARNING_MAX && incoming != self.warn_opt {
            print_error(&format!(
                "warning, {} decipher read name warnings.  New warnings will not be reported.\n",
                self.warn_opt
            ));
        }
        if self.p.supp {
            let d = &self.e(dup).b;
            if rb::find(d, b"SA").is_some()
                || d.flag() & BAM_FMUNMAP != 0
                || rb::find(d, b"XA").is_some()
            {
                let qn = d.qname().to_vec();
                let name = self.p.tag.then_some(ori_name);
                self.dup_hash.entry(qn).or_insert(DupInfo {
                    name,
                    optical,
                    read_group,
                });
            }
        }
        Ok(())
    }

    /// `optical_retag`
    fn optical_retag(&mut self, id: u64, paired: bool, g: usize) -> Result<(), Fail> {
        let mut ret = Ok(());
        if rb::update_str(&mut self.em(id).b, b"dt", b"SQ").is_err() {
            ret = Err(fail("samtools markdup: error, unable to update 'dt' tag."));
        }
        if paired {
            self.stats[g].optical += 1;
        } else {
            self.stats[g].single_optical += 1;
        }
        if self.p.supp {
            let b = &self.e(id).b;
            if rb::find(b, b"SA").is_some()
                || b.flag() & BAM_FMUNMAP != 0
                || rb::find(b, b"XA").is_some()
            {
                let qn = b.qname().to_vec();
                match self.dup_hash.get_mut(&qn) {
                    Some(d) => d.optical = true,
                    None => {
                        ret = Err(fail(format!(
                            "samtools markdup: error, duplicate name {} not found in hash.",
                            String::from_utf8_lossy(&qn)
                        )));
                    }
                }
            }
        }
        ret
    }

    /// Last read of the duplicate chain starting at `id`.
    fn chain_end(&self, mut id: u64) -> u64 {
        let mut guard = self.queue.len() + 1;
        while let Some(n) = self.live(self.e(id).duplicate) {
            id = n;
            guard -= 1;
            if guard == 0 {
                break;
            }
        }
        id
    }

    /// `test_for_duplication`
    fn test_for_duplication(&mut self, id: u64) -> Result<(), Fail> {
        let rg = self.e(id).read_group;
        let b = std::mem::take(&mut self.em(id).b);
        let paired = has_mate(&b);
        let keys = if paired {
            match self.make_pair_key(&b, rg) {
                Ok(pk) => Ok((Some(pk), self.make_single_key(&b, rg))),
                Err(()) => Err(()),
            }
        } else {
            Ok((None, self.make_single_key(&b, rg)))
        };
        self.em(id).b = b;
        let (pair_key, single_key) =
            keys.map_err(|()| fail("samtools markdup: error, unable to assign pair hash key."))?;
        let chain = self.p.check_chain;
        if let Some(pair_key) = pair_key {
            self.stats[rg].pair += 1;
            self.em(id).pos = single_key.this_coord;
            match self.single_hash.get(&single_key).copied() {
                None => {
                    self.single_hash.insert(single_key, id);
                    self.em(id).single_key = single_key;
                }
                Some(pid) => {
                    if !has_mate(&self.e(pid).b) {
                        if chain {
                            self.em(id).duplicate = Some(pid);
                            self.em(pid).original = Some(id);
                        }
                        self.single_hash.insert(single_key, id);
                        self.em(id).dc += 1;
                        self.mark_duplicates(id, pid, rg, OptCounter::Single(rg))?;
                        self.stats[rg].single_dup += 1;
                    }
                }
            }
            match self.pair_hash.get(&pair_key).copied() {
                None => {
                    self.pair_hash.insert(pair_key, id);
                    self.em(id).pair_key = pair_key;
                }
                Some(pid) => {
                    let (old, new) = {
                        let (pb, nb) = (&self.e(pid).b, &self.e(id).b);
                        if pb.flag() & BAM_FQCFAIL != nb.flag() & BAM_FQCFAIL {
                            if pb.flag() & BAM_FQCFAIL != 0 {
                                (0, 1)
                            } else {
                                (1, 0)
                            }
                        } else {
                            let no_ms = || {
                                fail(
                                    "samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.",
                                )
                            };
                            let old = rb::quality_score(pb) + mate_score(pb).ok_or_else(no_ms)?;
                            let new = rb::quality_score(nb) + mate_score(nb).ok_or_else(no_ms)?;
                            (old, new)
                        }
                    };
                    let mut tie_add = 0;
                    if new == old {
                        tie_add = if self.e(id).b.qname() < self.e(pid).b.qname() {
                            1
                        } else {
                            -1
                        };
                    }
                    let dup;
                    if new + tie_add > old {
                        dup = pid;
                        let pdc = self.e(pid).dc;
                        self.em(id).dc += pdc;
                        if chain {
                            match self.live(self.e(id).duplicate) {
                                Some(_) if self.e(id).duplicate.is_some() => {
                                    let first = self.e(id).duplicate.unwrap_or(id);
                                    let end = self.chain_end(first);
                                    self.em(end).duplicate = Some(pid);
                                }
                                _ if self.e(id).duplicate.is_some() => {
                                    // The chain starts at a read already written.
                                }
                                _ => self.em(id).duplicate = Some(pid),
                            }
                            self.em(pid).original = Some(id);
                        }
                        self.pair_hash.insert(pair_key, id);
                    } else {
                        if chain {
                            if let Some(pd) = self.e(pid).duplicate {
                                if let Some(nd) = self.e(id).duplicate
                                    && self.get(pd).is_some()
                                {
                                    let end = self.chain_end(pd);
                                    self.em(end).duplicate = Some(nd);
                                }
                                self.em(id).duplicate = Some(pd);
                            }
                            self.em(pid).duplicate = Some(id);
                            self.em(id).original = Some(pid);
                        }
                        dup = id;
                        self.em(pid).dc += 1;
                    }
                    let ori = self.pair_hash[&pair_key];
                    self.mark_duplicates(ori, dup, rg, OptCounter::Pair(rg))?;
                    self.stats[rg].duplicate += 1;
                }
            }
        } else {
            self.stats[rg].single += 1;
            self.em(id).pos = single_key.this_coord;
            match self.single_hash.get(&single_key).copied() {
                None => {
                    self.single_hash.insert(single_key, id);
                    self.em(id).single_key = single_key;
                }
                Some(pid) => {
                    if has_mate(&self.e(pid).b) {
                        if chain {
                            if let Some(pd) = self.e(pid).duplicate {
                                self.em(id).duplicate = Some(pd);
                            }
                            self.em(pid).duplicate = Some(id);
                            self.em(id).original = Some(pid);
                        }
                        self.em(pid).dc += 1;
                        self.mark_duplicates(pid, id, rg, OptCounter::Single(rg))?;
                    } else {
                        let old = rb::quality_score(&self.e(pid).b);
                        let new = rb::quality_score(&self.e(id).b);
                        let dup;
                        if new > old {
                            dup = pid;
                            let pdc = self.e(pid).dc;
                            self.em(id).dc += pdc;
                            if chain {
                                self.em(id).duplicate = Some(pid);
                                self.em(pid).original = Some(id);
                            }
                            self.single_hash.insert(single_key, id);
                        } else {
                            if chain {
                                if let Some(pd) = self.e(pid).duplicate {
                                    self.em(id).duplicate = Some(pd);
                                }
                                self.em(pid).duplicate = Some(id);
                                self.em(id).original = Some(pid);
                            }
                            self.em(pid).dc += 1;
                            dup = id;
                        }
                        let ori = self.single_hash[&single_key];
                        self.mark_duplicates(ori, dup, rg, OptCounter::Single(rg))?;
                    }
                    self.stats[rg].single_dup += 1;
                }
            }
        }
        Ok(())
    }

    /// `check_chain_against_original`: `Ok` holds the coordinate failure of the original's
    /// name (0, or `get_coordinates`' 1 / -1).
    fn check_chain_against_original(&mut self, ori: u64, g: usize) -> Result<i32, Fail> {
        let ori_name = self.e(ori).b.qname().to_vec();
        let mut current = self.live(self.e(ori).duplicate);
        let mut coord: Option<Coords> = None;
        let mut coord_fail = 0;
        if self.p.opt_dist != 0 {
            match names::coordinates(self.p.coords.as_ref(), &ori_name, &mut self.warn_opt) {
                Ok(c) => coord = Some(c),
                Err(e) => coord_fail = e,
            }
        }
        self.check.clear();
        let mut guard = self.queue.len() + 1;
        while let Some(cid) = current {
            let mut c = Check {
                id: cid,
                score: 0,
                mate_score: 0,
                x: -1,
                y: -1,
                opt: false,
                beg: 0,
                len: -1,
            };
            self.em(cid).dup_checked = true;
            if self.p.tag
                && let Some(s) = rb::find(&self.e(cid).b, b"do")
            {
                let b = &self.e(cid).b;
                match rb::aux2z(&b[s..]) {
                    Some(old) => {
                        if old != ori_name.as_slice()
                            && rb::update_str(&mut self.em(cid).b, b"do", &ori_name).is_err()
                        {
                            return Err(fail(
                                "samtools markdup: error, unable to update 'do' tag.",
                            ));
                        }
                    }
                    None => {
                        return Err(fail(format!(
                            "samtools markdup: error, 'do' tag has wrong type for read {}.",
                            String::from_utf8_lossy(b.qname())
                        )));
                    }
                }
            }
            if self.p.opt_dist != 0 && coord_fail == 0 {
                let paired = has_mate(&self.e(cid).b);
                if let Some(s) = rb::find(&self.e(cid).b, b"dt")
                    && rb::aux2z(&self.e(cid).b[s..]) == Some(b"SQ")
                {
                    c.opt = true;
                }
                // optical_duplicate_partial
                let o = coord.expect("coordinates");
                let dup_name = self.e(cid).b.qname().to_vec();
                let mut is_opt = false;
                if let Ok(d) =
                    names::coordinates(self.p.coords.as_ref(), &dup_name, &mut self.warn_opt)
                {
                    is_opt = close_enough(&ori_name, &o, &dup_name, &d, self.p.opt_dist as i64);
                    c.x = d.x;
                    c.y = d.y;
                    c.beg = d.beg;
                    c.len = d.end as i64 - d.beg as i64;
                }
                if !c.opt && is_opt {
                    self.optical_retag(cid, paired, g)?;
                    c.opt = true;
                }
                c.score = rb::quality_score(&self.e(cid).b);
                if paired {
                    match mate_score(&self.e(cid).b) {
                        Some(v) => c.mate_score = v,
                        None => {
                            return Err(fail(
                                "samtools markdup: error, no ms score tag. Please run samtools fixmate on file first.",
                            ));
                        }
                    }
                }
            }
            current = self.live(self.e(cid).duplicate);
            self.check.push(c);
            guard -= 1;
            if guard == 0 {
                break;
            }
        }
        self.em(ori).dup_checked = true;
        Ok(coord_fail)
    }

    /// Name part `[beg, beg + len)` of a check entry's read name.
    fn part(&self, c: &Check) -> &[u8] {
        let q = self.e(c.id).b.qname();
        let len = c.len.max(0) as usize;
        &q[c.beg.min(q.len())..(c.beg + len).min(q.len())]
    }

    /// `check_duplicate_chain`
    fn check_duplicate_chain(&mut self, g: usize) -> Result<(), Fail> {
        let mut list = std::mem::take(&mut self.check);
        // chain_sort through glibc's (stable, merge-sort) qsort.
        list.sort_by(|a, b| {
            if a.len != b.len {
                return a.len.cmp(&b.len);
            }
            if a.len > 0 {
                let o = self.part(a).cmp(self.part(b));
                if o != std::cmp::Ordering::Equal {
                    return o;
                }
            }
            a.x.cmp(&b.x)
        });
        let res = self.chain_pass(&mut list, g);
        self.check = list;
        res
    }

    fn chain_pass(&mut self, list: &mut [Check], g: usize) -> Result<(), Fail> {
        let n = list.len();
        let dist = self.p.opt_dist as i64;
        let mut curr = 0usize;
        while curr + 1 < n {
            let mut end_name_match = curr + 1;
            while end_name_match < n {
                let (base, chk) = (&list[curr], &list[end_name_match]);
                if base.len != chk.len || (base.len > 0 && self.part(base) != self.part(chk)) {
                    break;
                }
                end_name_match += 1;
            }
            if list[curr].len < 0 {
                curr = end_name_match;
                continue;
            }
            while curr < end_name_match {
                let current_paired = has_mate(&self.e(list[curr].id).b);
                let mut count = curr + 1;
                while count < end_name_match
                    && i128::from(list[count].x) - i128::from(list[curr].x) <= i128::from(dist)
                {
                    let (cur_opt, chk_opt) = (list[curr].opt, list[count].opt);
                    if cur_opt && chk_opt {
                        count += 1;
                        continue;
                    }
                    let ydiff = (i128::from(list[curr].y) - i128::from(list[count].y)).abs();
                    if ydiff > i128::from(dist) {
                        count += 1;
                        continue;
                    }
                    let chk_paired = has_mate(&self.e(list[count].id).b);
                    let mut chk_dup = false;
                    if current_paired != chk_paired {
                        if !chk_paired {
                            chk_dup = true;
                        }
                    } else {
                        let (cb, kb) = (&self.e(list[curr].id).b, &self.e(list[count].id).b);
                        let (cur_score, mut chk_score);
                        if cb.flag() & BAM_FQCFAIL != kb.flag() & BAM_FQCFAIL {
                            if cb.flag() & BAM_FQCFAIL != 0 {
                                cur_score = 0;
                                chk_score = 1;
                            } else {
                                cur_score = 1;
                                chk_score = 0;
                            }
                        } else {
                            cur_score = list[curr].score
                                + if current_paired {
                                    list[curr].mate_score
                                } else {
                                    0
                                };
                            chk_score = list[count].score
                                + if current_paired {
                                    list[count].mate_score
                                } else {
                                    0
                                };
                        }
                        if cur_score == chk_score {
                            if kb.qname() < cb.qname() {
                                chk_score += 1;
                            } else {
                                chk_score -= 1;
                            }
                        }
                        if cur_score > chk_score {
                            chk_dup = true;
                        }
                    }
                    if chk_dup {
                        if !list[count].opt {
                            self.optical_retag(list[count].id, chk_paired, g)?;
                            list[count].opt = true;
                        }
                    } else if !list[curr].opt {
                        self.optical_retag(list[curr].id, current_paired, g)?;
                        list[curr].opt = true;
                    }
                    count += 1;
                }
                curr += 1;
            }
        }
        Ok(())
    }

    /// `find_duplicate_chains`
    fn find_duplicate_chains(&mut self, id: u64) -> Result<(), Fail> {
        let mut root = id;
        let mut guard = self.queue.len() + 1;
        while let Some(o) = self.live(self.e(root).original) {
            root = o;
            guard -= 1;
            if guard == 0 {
                break;
            }
        }
        let g = self.e(root).read_group;
        match self.check_chain_against_original(root, g) {
            Err(e) => Err(e),
            Ok(cf) if cf < 0 => Err(Fail(Vec::new())),
            Ok(cf) if cf > 0 => Ok(()),
            Ok(_) => {
                if self.p.opt_dist != 0 && !self.check.is_empty() {
                    self.check_duplicate_chain(g)
                } else {
                    Ok(())
                }
            }
        }
    }

    /// `move_umi_to_tag`
    fn move_umi_to_tag(&self, b: &mut Vec<u8>) {
        let Some(re) = &self.p.bc_rgx else { return };
        let Ok((bc_start, bc_end)) = names::barcode_span(re, b.qname()) else {
            return;
        };
        let umi = b.qname()[bc_start..bc_end].to_vec();
        if rb::update_str(b, b"RX", &umi).is_err() {
            return;
        }
        // The name as htslib holds it: NUL-padded to a multiple of 4 (`l_qname`), of which
        // `l_extranul` bytes are padding.
        let written = b.l_read_name();
        let l_extranul = (4 - written % 4) % 4;
        let l_qname = written + l_extranul;
        let mut q = b[32..32 + written].to_vec();
        q.resize(l_qname, 0);
        let (mut r_start, mut r_end) = (bc_start, bc_end);
        if r_start > 0 && q[r_start - 1] == self.p.umi_sep {
            r_start -= 1;
        } else if r_end + 1 < l_qname && q[r_end] == self.p.umi_sep {
            r_end += 1;
        }
        let delta = r_end - r_start;
        if delta == 0 {
            return;
        }
        let old_ext = l_qname - l_extranul;
        q.copy_within(r_end..old_ext, r_start);
        let new_ext = old_ext - delta;
        let new_l_qname = (new_ext + 3) & !3;
        for x in &mut q[new_ext..new_l_qname] {
            *x = 0;
        }
        let new_written = if l_qname > new_l_qname {
            new_ext
        } else {
            l_qname - (l_extranul + delta)
        };
        b.splice(32..32 + written, q[..new_written].iter().copied());
        b[8] = new_written as u8;
    }

    /// `write_single_read`
    fn write_single_read(&mut self, idx: usize) -> Result<(), Fail> {
        let dc = self.p.dc;
        let e = &mut self.queue[idx];
        if dc && e.b.flag() & BAM_FDUP == 0 {
            let _ = rb::update_int(&mut e.b, b"dc", e.dc);
        }
        let g = e.read_group;
        if self.p.move_umi {
            let mut b = std::mem::take(&mut self.queue[idx].b);
            self.move_umi_to_tag(&mut b);
            self.queue[idx].b = b;
        }
        let b = &mut self.queue[idx].b;
        rb::cg_last(b);
        match &mut self.sink {
            Sink::Temp(t) => {
                t.write_all(&(b.len() as u32).to_le_bytes())
                    .and_then(|()| t.write_all(b))
                    .map_err(|_| {
                        fail("samtools markdup: error, writing temp output failed on final write.")
                    })?;
            }
            Sink::Out(w) => {
                w.write_record(self.header, b).map_err(|_| {
                    fail("samtools markdup: error, writing output failed on final write.")
                })?;
            }
        }
        self.stats[g].writing += 1;
        Ok(())
    }

    /// `write_out_of_scope_reads` (`all` = `write_out_end_of_list`).
    fn write_out(&mut self, all: bool) -> Result<(), Fail> {
        while let Some(front) = self.queue.front() {
            if !all
                && front.pos + self.p.max_length as i64 > self.prev_coord
                && front.b.tid() == self.prev_tid
                && (self.prev_tid != -1 || self.prev_coord != -1)
            {
                break;
            }
            let id = self.base;
            if self.p.check_chain
                && !front.dup_checked
                && (front.original.is_some() || front.duplicate.is_some())
                && let Err(mut e) = self.find_duplicate_chains(id)
            {
                e.0.push("samtools markdup: error, duplicate checking failed.".into());
                return Err(e);
            }
            let front = &self.queue[0];
            if !self.p.remove_dups || front.b.flag() & BAM_FDUP == 0 {
                self.write_single_read(0)?;
            }
            if !all {
                let front = &self.queue[0];
                if front.pair_key.single == 0 {
                    let k = front.pair_key;
                    self.pair_hash.remove(&k);
                }
                if front.single_key.single == 1 {
                    let k = front.single_key;
                    self.single_hash.remove(&k);
                }
            }
            self.queue.pop_front();
            self.base += 1;
        }
        Ok(())
    }

    /// One `sam_read1` iteration of `bam_mark_duplicates`.
    fn on_read(&mut self, b: Vec<u8>) -> Result<(), Fail> {
        if b.tid() >= 0
            && (b.tid() < self.prev_tid
                || (b.tid() == self.prev_tid && (b.pos() as i64) < self.prev_coord))
        {
            return Err(fail(
                "samtools markdup: error, not in coordinate sorted order.",
            ));
        }
        self.prev_coord = b.pos() as i64;
        self.prev_tid = b.tid();
        let mut rg = 0usize;
        if self.p.read_groups
            && let Some(s) = rb::find(&b, b"RG")
            && let Some(name) = rb::aux2z(&b[s..])
            && let Some(&g) = self.rg_hash.get(name)
        {
            rg = g;
        }
        let mut b = b;
        self.stats[rg].reading += 1;
        if self.p.clear && b.flag() & BAM_FDUP != 0 {
            let f = b.flag() ^ BAM_FDUP;
            set_flag(&mut b, f);
            if let Some(s) = rb::find(&b, b"dt") {
                let _ = rb::del(&mut b, s);
            }
            if let Some(s) = rb::find(&b, b"do") {
                let _ = rb::del(&mut b, s);
            }
        }
        let exclude = BAM_FSECONDARY
            | BAM_FSUPPLEMENTARY
            | BAM_FUNMAP
            | if self.p.include_fails { 0 } else { BAM_FQCFAIL };
        let flag = b.flag();
        let pos = b.pos() as i64;
        self.queue.push_back(Entry {
            b,
            pair_key: Key {
                single: 1,
                ..Key::default()
            },
            single_key: Key::default(),
            duplicate: None,
            original: None,
            dc: 1,
            pos,
            dup_checked: false,
            read_group: rg,
        });
        let id = self.base + self.queue.len() as u64 - 1;
        if flag & exclude == 0 {
            self.stats[rg].examined += 1;
            self.test_for_duplication(id)?;
        } else {
            self.stats[rg].excluded += 1;
        }
        self.write_out(false)
    }
}

/// The tile parts match and x and y are within `dist` (shared by `is_optical_duplicate` and
/// `optical_duplicate_partial`).
fn close_enough(ori: &[u8], o: &Coords, dup: &[u8], d: &Coords, dist: i64) -> bool {
    let (ol, dl) = (o.end as i64 - o.beg as i64, d.end as i64 - d.beg as i64);
    if ol != dl {
        return false;
    }
    if ori.get(o.beg..o.end) != dup.get(d.beg..d.end) {
        return false;
    }
    (o.x - d.x).abs() <= dist && (o.y - d.y).abs() <= dist
}

/// Count `@RG` lines and their IDs (`populate_read_groups_hash`); `None` when read groups
/// cannot be used.
fn read_groups(header: &Header) -> Result<Vec<Vec<u8>>, String> {
    let mut ids = Vec::new();
    for l in header.text().split(|&b| b == b'\n') {
        let l = l.strip_suffix(b"\r").unwrap_or(l);
        if l.starts_with(b"@RG\t") || l == b"@RG" {
            match line_tag(l, b"ID") {
                // htslib keeps only the first line of a repeated ID ("Duplicate entry").
                Some(id) if ids.iter().any(|x: &Vec<u8>| x == id) => {}
                Some(id) => ids.push(id.to_vec()),
                None => {
                    return Err(format!(
                        "error, Unable to retrieve read group at position {}.Read groups will not be used\n",
                        ids.len()
                    ));
                }
            }
        }
    }
    if ids.is_empty() {
        return Err("error, no read groups found.\n".into());
    }
    Ok(ids)
}

/// `estimate_library_size`
fn estimate_library_size(paired: i64, dups: i64, optical: i64) -> u64 {
    let (paired, dups, optical) = (paired as u64, dups as u64, optical as u64);
    let non_optical_pairs = paired.wrapping_sub(optical) / 2;
    let unique_pairs = paired.wrapping_sub(dups) / 2;
    let duplicate_pairs = dups.wrapping_sub(optical) / 2;
    let cov = |x: f64, c: f64, n: f64| c / x - 1.0 + (-n / x).exp();
    if non_optical_pairs != 0
        && duplicate_pairs != 0
        && unique_pairs != 0
        && non_optical_pairs > duplicate_pairs
    {
        let mut m = 1.0f64;
        let mut big_m = 100.0f64;
        let (u, n) = (unique_pairs as f64, non_optical_pairs as f64);
        if cov(m * u, u, n) < 0.0 {
            print_error("warning, unable to calculate estimated library size.\n");
            return 0;
        }
        while cov(big_m * u, u, n) > 0.0 {
            big_m *= 10.0;
        }
        for _ in 0..40 {
            let r = (m + big_m) / 2.0;
            let v = cov(r * u, u, n);
            if v > 0.0 {
                m = r;
            } else if v < 0.0 {
                big_m = r;
            } else {
                break;
            }
        }
        (unique_pairs as f64 * (m + big_m) / 2.0) as u64
    } else {
        print_error(&format!(
            "warning, unable to calculate estimated library size. Read pairs {} should be greater than duplicate pairs {}, which should both be non zero.\n",
            non_optical_pairs as i64, duplicate_pairs as i64
        ));
        0
    }
}

fn write_stats(out: &mut Vec<u8>, title: &str, title_con: &[u8], s: &Stats) {
    let els = estimate_library_size(s.pair, s.duplicate, s.optical) as i64;
    out.extend_from_slice(title.as_bytes());
    out.extend_from_slice(title_con);
    out.push(b'\n');
    let text = format!(
        "READ: {}\nWRITTEN: {}\nEXCLUDED: {}\nEXAMINED: {}\nPAIRED: {}\nSINGLE: {}\n\
         DUPLICATE PAIR: {}\nDUPLICATE SINGLE: {}\nDUPLICATE PAIR OPTICAL: {}\n\
         DUPLICATE SINGLE OPTICAL: {}\nDUPLICATE NON PRIMARY: {}\n\
         DUPLICATE NON PRIMARY OPTICAL: {}\nDUPLICATE PRIMARY TOTAL: {}\nDUPLICATE TOTAL: {}\n\
         ESTIMATED_LIBRARY_SIZE: {}\n",
        s.reading,
        s.writing,
        s.excluded,
        s.examined,
        s.pair,
        s.single,
        s.duplicate,
        s.single_dup,
        s.optical,
        s.single_optical,
        s.np_duplicate,
        s.np_opt_duplicate,
        s.single_dup + s.duplicate,
        s.single_dup + s.duplicate + s.np_duplicate,
        els
    );
    out.extend_from_slice(text.as_bytes());
}

fn write_json_stats(out: &mut Vec<u8>, off: &str, group: Option<&[u8]>, s: &Stats, end: &str) {
    let els = estimate_library_size(s.pair, s.duplicate, s.optical) as i64;
    if let Some(g) = group {
        out.extend_from_slice(format!("{off}\"READ GROUP\": \"").as_bytes());
        out.extend_from_slice(g);
        out.extend_from_slice(b"\",\n");
    }
    let rows: [(&str, i64); 14] = [
        ("READ", s.reading),
        ("WRITTEN", s.writing),
        ("EXCLUDED", s.excluded),
        ("EXAMINED", s.examined),
        ("PAIRED", s.pair),
        ("SINGLE", s.single),
        ("DUPLICATE PAIR", s.duplicate),
        ("DUPLICATE SINGLE", s.single_dup),
        ("DUPLICATE PAIR OPTICAL", s.optical),
        ("DUPLICATE SINGLE OPTICAL", s.single_optical),
        ("DUPLICATE NON PRIMARY", s.np_duplicate),
        ("DUPLICATE NON PRIMARY OPTICAL", s.np_opt_duplicate),
        ("DUPLICATE PRIMARY TOTAL", s.single_dup + s.duplicate),
        (
            "DUPLICATE TOTAL",
            s.single_dup + s.duplicate + s.np_duplicate,
        ),
    ];
    for (k, v) in rows {
        out.extend_from_slice(format!("{off}\"{k}\": {v},\n").as_bytes());
    }
    out.extend_from_slice(format!("{off}\"ESTIMATED_LIBRARY_SIZE\": {els}").as_bytes());
    out.extend_from_slice(end.as_bytes());
}

/// `do_stats`
fn do_stats(p: &Params, rg_names: &[Vec<u8>], stats: &[Stats]) {
    let mut total = stats[0];
    if p.read_groups {
        for s in &stats[1..] {
            total.reading += s.reading;
            total.writing += s.writing;
            total.excluded += s.excluded;
            total.duplicate += s.duplicate;
            total.single += s.single;
            total.pair += s.pair;
            total.single_dup += s.single_dup;
            total.examined += s.examined;
            total.optical += s.optical;
            total.single_optical += s.single_optical;
            total.np_duplicate += s.np_duplicate;
            total.np_opt_duplicate += s.np_opt_duplicate;
        }
    }
    let mut out = Vec::new();
    let cmd = p.arg_list.as_bytes();
    if !p.json {
        write_stats(&mut out, "COMMAND: ", cmd, &total);
        out.push(b'\n');
        if p.read_groups {
            if stats[0].reading != 0 {
                write_stats(&mut out, "READ GROUP: ", b"ungrouped", &stats[0]);
                out.push(b'\n');
            }
            for (i, name) in rg_names.iter().enumerate() {
                write_stats(&mut out, "READ GROUP: ", name, &stats[i + 1]);
                out.push(b'\n');
            }
        }
    } else {
        let (s4, s8, s12) = ("    ", "        ", "            ");
        out.extend_from_slice(b"{\n");
        out.extend_from_slice(format!("{s4}\"COMMAND\": \"").as_bytes());
        out.extend_from_slice(cmd);
        out.extend_from_slice(b"\",\n");
        write_json_stats(
            &mut out,
            s4,
            None,
            &total,
            if p.read_groups { ",\n" } else { "\n" },
        );
        if p.read_groups {
            out.extend_from_slice(format!("{s4}\"READ GROUPS\": [\n").as_bytes());
            if stats[0].reading != 0 {
                out.extend_from_slice(format!("{s8}{{\n").as_bytes());
                write_json_stats(&mut out, s12, Some(b"ungrouped"), &stats[0], "\n");
                out.extend_from_slice(format!("{s8}}},\n").as_bytes());
            }
            for (i, name) in rg_names.iter().enumerate() {
                out.extend_from_slice(format!("{s8}{{\n").as_bytes());
                write_json_stats(&mut out, s12, Some(name), &stats[i + 1], "\n");
                if i + 1 < rg_names.len() {
                    out.extend_from_slice(format!("{s8}}},\n").as_bytes());
                } else {
                    out.extend_from_slice(format!("{s8}}}\n").as_bytes());
                }
            }
            out.extend_from_slice(format!("{s4}]\n").as_bytes());
        }
        out.extend_from_slice(b"}\n");
    }
    let to_file = p
        .stats_file
        .as_ref()
        .and_then(|f| match samx_core::io::create_file(f) {
            Ok(fh) => Some(fh),
            Err(_) => {
                print_error(&format!("warning, cannot write stats to {f}.\n"));
                None
            }
        });
    match to_file {
        Some(mut fh) => {
            let _ = fh.write_all(&out);
        }
        None => {
            let _ = io::stdout().flush();
            let _ = io::stderr().write_all(&out);
        }
    }
}

/// A temporary file (`tmp_file_open_write`): `<prefix>.<n>`, created exclusively.
fn open_temp(prefix: &str) -> io::Result<(String, File)> {
    let mut count = 1u32;
    loop {
        let name = format!("{prefix}.{count}");
        match std::fs::OpenOptions::new()
            .read(true)
            .write(true)
            .create_new(true)
            .open(&name)
        {
            Ok(f) => return Ok((name, f)),
            Err(e) if e.kind() == io::ErrorKind::AlreadyExists && count < 100000 => count += 1,
            Err(e) => return Err(e),
        }
    }
}

/// Removes the temporary file when dropped.
struct TempName(Option<String>);

impl Drop for TempName {
    fn drop(&mut self) {
        if let Some(n) = &self.0 {
            let _ = std::fs::remove_file(n);
        }
    }
}

/// `bam_mark_duplicates`: everything after opening the files. `write_index` holds the index
/// name to start (`auto_index`) or an error message.
pub fn mark_duplicates(
    p: &mut Params,
    input: &mut impl Records,
    header: &mut Header,
    w: &mut RecordWriter,
    index: Option<Result<(String, i32), ()>>,
) -> Result<Option<String>, Fail> {
    if crate::cmd::htsopts::hd_so(header).as_deref() == Some(b"queryname") {
        return Err(fail(
            "samtools markdup: error, queryname sorted, must be sorted by coordinate.",
        ));
    }
    crate::cmd::htsopts::hd_to_top(header)
        .map_err(|_| fail("samtools markdup: error reading header"))?;
    if let Some(cl) = &p.pg
        && header.add_pg(cl).is_err()
    {
        print_error("warning, unable to add @PG line to header.\n");
    }
    w.write_header(header)
        .map_err(|_| fail("samtools markdup: error writing header."))?;
    let mut index_name = None;
    match index {
        None => {}
        Some(Err(())) => return Err(Fail(Vec::new())),
        Some(Ok((name, min_shift))) => {
            if w.start_index_named(header, min_shift, &name).is_err() {
                return Err(fail(format!(
                    "samtools auto_index: failed to open index \"{name}\" for writing: No such file or directory"
                )));
            }
            index_name = Some(name);
        }
    }
    let mut rg_names: Vec<Vec<u8>> = Vec::new();
    if p.read_groups {
        match read_groups(header) {
            Ok(ids) => rg_names = ids,
            Err(m) => {
                print_error(&m);
                print_error("error, read groups will not be used.\n");
                p.read_groups = false;
            }
        }
    }
    if p.check_chain && !(p.tag || p.opt_dist != 0) {
        p.check_chain = false;
    }
    let mut temp_name = TempName(None);
    let sink = if p.supp {
        match open_temp(&p.prefix) {
            Ok((name, f)) => {
                temp_name.0 = Some(name);
                Sink::Temp(BufWriter::with_capacity(1 << 16, f))
            }
            Err(_) => {
                return Err(Fail(vec![
                    format!(
                        "[tmp_file] Error: unable to create tmp file {}.1.",
                        p.prefix
                    ),
                    format!(
                        "samtools markdup: error, unable to open tmp file {}.",
                        p.prefix
                    ),
                ]));
            }
        }
    } else {
        Sink::Out(w)
    };
    let p: &Params = p;
    let hdr = header.clone();
    let mut md = Md {
        p,
        header: &hdr,
        queue: VecDeque::new(),
        base: 0,
        pair_hash: HashMap::default(),
        single_hash: HashMap::default(),
        dup_hash: HashMap::new(),
        rg_hash: rg_names
            .iter()
            .enumerate()
            .map(|(i, n)| (n.clone(), i + 1))
            .collect(),
        stats: vec![Stats::default(); rg_names.len() + 1],
        warn_bc: 0,
        warn_opt: 0,
        prev_tid: 0,
        prev_coord: 0,
        sink,
        check: Vec::new(),
    };
    let read = input.each(&hdr, |rec| md.on_read(std::mem::take(rec)));
    match read {
        Ok(()) => {}
        Err(Ok(e)) => return Err(e),
        Err(Err(ReadError(m))) => {
            let mut lines: Vec<String> = [m].into_iter().filter(|m| !m.is_empty()).collect();
            lines.push("samtools markdup: error, truncated input file.".into());
            return Err(Fail(lines));
        }
    }
    md.write_out(true)?;
    let Md {
        sink,
        mut stats,
        dup_hash,
        warn_opt,
        warn_bc,
        ..
    } = md;
    if let Sink::Temp(t) = sink {
        let f = t
            .into_inner()
            .map_err(|_| fail("samtools markdup: error, unable to end tmp writing."))?;
        let name = temp_name.0.clone().unwrap_or_default();
        drop(f);
        let f = samx_core::io::open_file(&name)
            .map_err(|_| fail("samtools markdup: error, failed to read tmp file."))?;
        supplementary_pass(p, &hdr, f, w, &dup_hash, &mut stats)?;
    }
    drop(temp_name);
    if warn_opt != 0 {
        print_error(&format!(
            "warning, number of failed attempts to get coordinates from read names = {warn_opt}\n"
        ));
    }
    if warn_bc != 0 {
        print_error(&format!(
            "warning, number of failed attempts to get barcodes = {warn_bc}\n"
        ));
    }
    if p.do_stats {
        do_stats(p, &rg_names, &stats);
    }
    Ok(index_name)
}

/// `write_everything_with_supplementary_reads`
fn supplementary_pass(
    p: &Params,
    header: &Header,
    f: File,
    w: &mut RecordWriter,
    dup_hash: &HashMap<Vec<u8>, DupInfo>,
    stats: &mut [Stats],
) -> Result<(), Fail> {
    let mut r = BufReader::with_capacity(1 << 16, f);
    let mut len = [0u8; 4];
    let mut b: Vec<u8> = Vec::new();
    let read_fail = || fail("samtools markdup: error, failed to read tmp file.");
    loop {
        match r.read_exact(&mut len) {
            Ok(()) => {}
            Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
            Err(_) => return Err(read_fail()),
        }
        b.resize(u32::from_le_bytes(len) as usize, 0);
        r.read_exact(&mut b).map_err(|_| read_fail())?;
        if b.flag() & (BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FSECONDARY) != 0
            && let Some(d) = dup_hash.get(b.qname())
        {
            or_flag(&mut b, BAM_FDUP);
            stats[d.read_group].np_duplicate += 1;
            if p.tag
                && let Some(n) = &d.name
                && rb::update_str(&mut b, b"do", n).is_err()
            {
                return Err(fail(
                    "samtools markdup: error, unable to append supplementary 'do' tag.",
                ));
            }
            if p.opt_dist != 0 {
                if d.optical {
                    let _ = rb::update_str(&mut b, b"dt", b"SQ");
                    stats[d.read_group].np_opt_duplicate += 1;
                } else {
                    let _ = rb::update_str(&mut b, b"dt", b"LB");
                }
            }
        }
        if !p.remove_dups || b.flag() & BAM_FDUP == 0 {
            if p.dc
                && b.flag() & BAM_FDUP != 0
                && let Some(s) = rb::find(&b, b"dc")
            {
                let _ = rb::del(&mut b, s);
            }
            rb::cg_last(&mut b);
            w.write_record(header, &b)
                .map_err(|_| fail("samtools markdup: error, writing final output failed."))?;
        }
    }
    Ok(())
}
