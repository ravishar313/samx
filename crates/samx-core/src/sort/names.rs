//! In-memory sort of a block by read name with the name bytes beside each entry.
//!
//! `ks_mergesort` over the entries reads two records for every comparison, and the records of a
//! block lie megabytes apart, so nearly all of the sort is cache misses. Here the names are
//! copied into a compact array first (after the prefix all of them share) and the merge passes
//! stream through that array instead. The comparison is the same function on the same bytes,
//! and names too long for the array are still compared in their records.

use std::cmp::Ordering;

use super::engine::{Arena, Entry, ks_mergesort_par};
use super::order::{flag_rank, strnum_cmp};
use super::record::RawRecord;

/// Name bytes kept per entry (after the shared prefix).
const INLINE: usize = 40;
/// `NameEnt::len` of a name that does not fit.
const LONG: u8 = u8::MAX;

#[derive(Clone, Copy)]
struct NameEnt {
    name: [u8; INLINE],
    len: u8,
    rank: u16,
    idx: u32,
}

/// The number of leading bytes every name in `chunk` shares, cut back so that a natural-order
/// comparison may start there: not inside a digit run, whose value depends on all its digits.
fn shared_prefix<K>(arena: &Arena, chunk: &[Entry<K>], natural: bool) -> usize {
    let Some(e) = chunk.first() else { return 0 };
    let first = arena.get(e.page, e.off, e.len).qname();
    let mut n = first.len();
    for e in &chunk[1..] {
        if n == 0 {
            break;
        }
        let q = arena.get(e.page, e.off, e.len).qname();
        let m = n.min(q.len());
        n = (0..m).find(|&i| q[i] != first[i]).unwrap_or(m);
    }
    if natural {
        while n > 0 && first[n - 1].is_ascii_digit() {
            n -= 1;
        }
    }
    n
}

/// Sort `chunk` by name (`strnum_cmp` when `natural`, else bytewise) then flag rank, stably:
/// the result of `ks_mergesort` with that comparison, which is a consistent order.
pub(super) fn sort_by_name<K: Copy + Send + Sync>(
    arena: &Arena,
    chunk: &mut [Entry<K>],
    natural: bool,
    threads: usize,
) -> bool {
    if chunk.len() < 2 {
        return true;
    }
    if u32::try_from(chunk.len()).is_err() {
        return false;
    }
    let skip = shared_prefix(arena, chunk, natural);
    let mut ents: Vec<NameEnt> = chunk
        .iter()
        .enumerate()
        .map(|(i, e)| {
            let rec = arena.get(e.page, e.off, e.len);
            let q = &rec.qname()[skip..];
            let mut name = [0u8; INLINE];
            let len = if q.len() <= INLINE {
                name[..q.len()].copy_from_slice(q);
                q.len() as u8
            } else {
                LONG
            };
            NameEnt {
                name,
                len,
                rank: flag_rank(rec.flag()),
                idx: i as u32,
            }
        })
        .collect();
    {
        let entries: &[Entry<K>] = chunk;
        let full = |x: &NameEnt| {
            let e = &entries[x.idx as usize];
            arena.get(e.page, e.off, e.len).qname()
        };
        ks_mergesort_par(&mut ents, threads, true, |a, b| {
            let ord = if a.len != LONG && b.len != LONG {
                strnum_cmp(
                    &a.name[..a.len as usize],
                    &b.name[..b.len as usize],
                    natural,
                )
            } else {
                strnum_cmp(full(a), full(b), natural)
            };
            ord.then_with(|| a.rank.cmp(&b.rank)) == Ordering::Less
        });
    }
    let old = chunk.to_vec();
    for (slot, x) in chunk.iter_mut().zip(&ents) {
        *slot = old[x.idx as usize];
    }
    true
}

#[cfg(test)]
mod tests {
    use super::super::engine::{Batch, ks_mergesort};
    use super::super::order::{Order, QueryName};
    use super::*;

    fn bam_rec(qname: &[u8], flag: u16) -> Vec<u8> {
        let mut rec = vec![0u8; 32 + qname.len() + 1];
        rec[8] = (qname.len() + 1) as u8;
        rec[14..16].copy_from_slice(&flag.to_le_bytes());
        rec[32..32 + qname.len()].copy_from_slice(qname);
        rec
    }

    #[test]
    fn matches_mergesort_with_the_order() {
        let mut state = 0x6a09_e667_f3bc_c908u64;
        let mut rnd = move |n: usize| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state % n as u64) as usize
        };
        let flags = [0u16, 0x40, 0x80, 0x100, 0x800, 0x940, 0xc1];
        let alpha = b"00112399:/_aB\x80";
        // Shared prefixes that end in a digit, a separator, a zero run, or not at all; tails
        // short, about the inline size, and far beyond it.
        let prefixes: [&[u8]; 6] = [
            b"",
            b"HISEQ1:28:HA2RLADXX:1:12",
            b"run_007",
            b"r00",
            b"a:",
            b"0123456789012345678901234567890123456789",
        ];
        for round in 0..60 {
            let prefix = prefixes[round % prefixes.len()];
            let tail = [3, 12, 45, 80][rnd(4)];
            let n = [0, 1, 2, 3, 50, 700, 40_000][round % 7];
            for natural in [true, false] {
                let o = QueryName { natural };
                let mut batch = Batch::new();
                for _ in 0..n {
                    let mut q = prefix.to_vec();
                    for _ in 0..rnd(tail + 1) {
                        q.push(alpha[rnd(alpha.len())]);
                    }
                    // Sometimes a name that does not carry the prefix, or repeats.
                    if rnd(97) == 0 {
                        q = q[rnd(q.len() + 1)..].to_vec();
                    }
                    q.truncate(250);
                    let rec = bam_rec(&q, flags[rnd(flags.len())]);
                    batch.push(o.key(&rec).unwrap(), &rec);
                }
                let mut want = batch.entries.clone();
                ks_mergesort(&mut want, |a, b| {
                    o.cmp(batch.rec(a), &a.key, batch.rec(b), &b.key) == Ordering::Less
                });
                for threads in [1, 4] {
                    let mut got = batch.entries.clone();
                    assert!(sort_by_name(&batch.arena, &mut got, natural, threads));
                    let same = got
                        .iter()
                        .zip(&want)
                        .all(|(g, w)| (g.page, g.off, g.len) == (w.page, w.off, w.len));
                    assert!(
                        same,
                        "round={round} natural={natural} threads={threads} n={n}"
                    );
                }
            }
        }
    }
}
