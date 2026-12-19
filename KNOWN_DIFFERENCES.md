# Known differences from samtools

Only entries Ravi approved count toward the gates. Each entry: what differs, why, how the harness
handles it, approval status.

## Approved

### 1. `@PG` line identity (Ravi, 2026-12-11)
samx adds `@PG ID:samx PN:samx VN:<samx version> CL:samx …` where samtools adds
`ID:samtools PN:samtools VN:1.25 CL:samtools …`. Presenting samx output as samtools would be
misleading provenance. The harness replaces any `@PG` line added by the tool under test with a
marker, so the line's presence and position are still checked but its content is not.
Status: approved by Ravi (2026-12-11).

### 2. Where samtools crashes or hangs, samx exits with a clean error (Ravi, 2026-12-06)
For inputs on which samtools 1.25 segfaults, aborts or never terminates, samx prints an error message
and exits 1, the code samtools uses for similar bad input it does handle. Such inputs are left out of
the case suites; each is listed here with samtools' behaviour:
- `collate -o x.bam##idx##y`: samtools loops forever.
- `dict -o missing_dir/x.dict`: samtools segfaults (exit 139).
- `import` of a SAM file without a header: samtools segfaults.
- `checksum` with named tags (the default `BC,FI,QT,RT,TC`, or `-t XX,...`) on a record holding a tag
  whose name is outside `0`..`z`: samtools loops forever (`hash_aux` never steps past the tag). samx
  prints `[checksum] Illegal tag name ...` and exits 1. (`-t '*'` and `-a` skip such tags, as
  samtools does.)
- `consensus` on a read whose zero-length `D` or `N` CIGAR operation is reached inside the
  position walk (the first operation, or one right after an `S`, `I`, `P` or `H`; e.g. `0D12M`,
  `2S0N10M`): samtools never finishes (`cigar_len` steps from 0 to -1 and counts down through
  every int, a column per step). samx: `samx consensus: read "<name>" has a zero-length D CIGAR
  operation, which samtools never finishes on`, exit 1. A zero-length `D`/`N` between other
  operations (`6M0D6M`) is passed over as in samtools. Tested in
  `crates/samx/tests/consensus_stuck.rs`.
- `consensus` on a read with a CIGAR operation past `X` (`B`, codes 9-15) of non-zero length, e.g.
  `5M3B5M` or `3B10M` (also with `-r` ending before it, and with `-@`): samtools prints
  `Unhandled cigar_op 9` at every later column and never finishes. samx: `samx consensus: read
  "<name>" has CIGAR operation 9, which samtools never finishes on ("Unhandled cigar_op 9")`,
  exit 1. A zero-length one (`5M0B5M`, `0B10M`) is passed over as in samtools (one `Unhandled
  cigar_op` line where samtools prints one). Tested in `crates/samx/tests/consensus_stuck.rs`.
- `depad -u -s` or `depad -1 -s`: samtools aborts on `assert(compress_level == -1)` (exit 134).
  samx: `samx depad: -s cannot follow -u or -1 (samtools aborts on an assertion)`, exit 1.
  Tested in `crates/samx/tests/depad_s_after_u.rs`.
- `addreplacerg -r` with an escape other than `\t` and `\\` (`\n`, an unknown one, or a trailing
  `\`): samtools segfaults (`basic_unescape` returns NULL and `get_rg_id` dereferences it).
- `reheader` to CRAM where an `@SQ` line without `M5` has a `UR` FASTA that lacks its sequence:
  samtools segfaults while filling in `M5` (`cram_ref_load` passes a NULL file name to `strcmp`).
- `reheader` to CRAM with a `UR` FASTA whose `.fai` gives a line width but 0 bases per line:
  samtools dies of a division by zero (exit 136); with a negative length whose first base reads,
  it segfaults; with a negative line width and no fewer bases per line, on a sequence whose lines
  it must strip, it loops forever (or segfaults).
- `phase -k 0` and `-k 64` segfault (exit 139) at the first phase set with two or more het sites;
  `-k 31` and `-k 32` never finish there (`1<<k` overflows int and the count loops run unbounded).
  samx: for any `-k` outside 1..=30 it prints the `PS` line, then `samtools phase: Couldn't
  allocate memory for counts: Cannot allocate memory` and exits 1, as samtools itself does for
  `-k -1` and `-k 40` (those two are in the suite, `k-neg` and `k40`).
- `ampliconclip --hard-clip` on a read with fewer bases than the clip removes (a read without
  SEQ, `*`): samtools segfaults (exit 139). samx: `samx ampliconclip: read "<name>" has fewer bases than its
  CIGAR clips, which samtools crashes on`, exit 1. Soft clipping such reads works in both.
- `ampliconclip -f FILE` or `--primer-counts FILE` where FILE cannot be created: samtools prints
  `[ampliconclip] warning: cannot write stats to FILE.` (or `count summary`) and then writes to
  the NULL `FILE *` (exit 139). samx prints the same warning, then `samx ampliconclip: cannot
  write stats to FILE: <reason>, which samtools crashes on`, exit 1 (after writing the reads, as
  samtools does). Both tested in `crates/samx/tests/ampliconclip_crash.rs`.

### 3. Where samtools writes garbage or unreadable output, samx writes valid output
Some inputs make samtools read past a record or write a file it cannot read back, often with
exit 0. samx writes well-defined, readable output there instead of exiting with an
error (an extension of #2, which covers crashes and hangs). Cases so far:
- `view -B` on a record with SEQ `*` and a `B` CIGAR operation: samtools reads past the record
  (it prints bases and qualities from beyond it, or fails with "Corrupted aux data"); samx leaves
  the record unchanged.
- `view -z` with `-B` on a record with a `B` operation whose alignment runs past the reference end
  through a deletion or skip: `-z` soft-clips the overhang, deletion included, so the CIGAR asks
  for more bases than SEQ holds, and samtools' `-B` reads and writes past the record (it prints
  bases and qualities from beyond it, or segfaults when the overhang is long); samx gives the
  missing bases as `=` with quality 255.
- `cat` renumbering read groups on CRAMs without a reference: samtools writes a CRAM it cannot
  decode.
Status: approved by Ravi (2026-12-08). These inputs stay out of the suites, since samtools' output
there is no valid expectation; new cases of this kind go in this list.

### 4. `tview` interactive mode: terminal handling (Ravi, 2026-12-08)
samx draws the same screens and takes the same keys as samtools' curses tview (checked cell by
cell in `tests/interactive/tview/`), but drives the terminal with crossterm, which also runs on
Windows:
- Ctrl-C: samtools runs in cbreak mode and dies by SIGINT; samx runs in raw mode and exits 130.
  A shell sees 130 either way.
- Ctrl-Z, Ctrl-\ and Ctrl-S/Ctrl-Q: samtools gets job control, SIGQUIT and flow control from the
  terminal; samx ignores these keys.
- `-d C` with no terminal: samx prints the text view, as the pinned (no-curses) samtools does.
Status: approved by Ravi (2026-12-08).

### 5. CRAM 4.0 containers without a length field (Ravi left it to the lead, 2026-12-09)
htslib 1.25 cannot write CRAM 4.0, and cannot read the 4.0 files its own (version-check-opened)
writer makes: its 4.0 container reader skips the length field the writer stores, so every such file
fails at open with a CRC error. samx matches that (exit codes covered in `cram_read`). Only on files
built by hand with the length fields removed and the CRCs recomputed does htslib get further: it
reads the header (`view -H` and `head -n 0` exit 0, `quickcheck` exits 16) and then fails on the
first record. No tool writes that layout, so samx fails it at open (exit 1) instead of copying a
reader that half-works.
Status: decided by the lead at Ravi's request (2026-12-09).

### 6. stderr in 10 cases (Ravi, 2026-12-11)
Every case's stderr must match samtools byte for byte after normalization (data and output paths,
`COMMAND:` program name, collate's pid temp name), except the cases listed in
`tests/stderr_known.txt`, where samx cannot reproduce samtools' messages:
- samtools' thread pool decides the order or wording (calmd `threads-bytes`, consensus
  `in-edge_sam_gz-fasta-thr`, fixmate_cram `threads2`, stats `rich-cram-threads1`/`3`, view_cram
  `threads4-small-slices`): which worker reports a failure first, and how often encoders retry.
- reheader in-place "New header will not fit" sizes count samx's own `@PG` line (#1).
- Temp-file names that contain a process id, time or temp directory (reheader `command-fails`,
  markdup `supp-tmp-bad-dir`).
`verify run` reports these cases' stderr differences without failing them, and says when one of
them starts matching so it can be removed from the list.
Status: approved by Ravi (2026-12-11).

### 7. `stats` / `ampliconstats`: input and output directories on the command line (Ravi, 2026-12-13)
`samtools stats` and `samtools ampliconstats` print their own (permuted) argv ("# The command
line was:" / "SS<tab>Command line:"). samx prints the same argv, but the reference run
happens inside the container, so data paths differ. The `samstats` comparison replaces the
directory part of input paths (`…/small/` → `<in>/`) and of per-case output paths
(`…/files/` → `<out>/`) on that one line; everything else, including the program/version line, is
byte-identical. Harness-only, samx's behaviour does not differ.
Status: approved by Ravi (2026-12-13).

### 8. `stats -S`: split order after the record buffer grows (Ravi, 2026-12-13)
samtools keys its `-S` hash by pointers into the reused `bam1_t` data buffer. While that buffer
does not grow (the first record is the longest), samx reproduces the hash (FNV-1a, same buckets)
and so writes the split files in the same order with the same contents. When a later record is
longer, htslib reallocates the buffer and the hash keys point into freed memory: samtools then
reads whatever the allocator left there (undefined behaviour, glibc-dependent), which can merge or
reorder groups. samx keeps comparing the emulated buffer in place. Cases only use inputs whose
first record is the longest.
Status: approved by Ravi (2026-12-13).

### 9. `head` / `quickcheck`: htsget redirects — Retired
Previously `samx` did not implement `htsget://` redirects. `htsget://` ticket JSON parsing,
`http(s)://` and `data:` block streaming, and CLI region parameter translation are now implemented
(`v0.3.0` + unified remote I/O), verified by Rust loopback integration tests in `remote_cloud` and
`remote_unified`.
Status: retired (no longer a difference from samtools).

### 10. CRAM `required_fields`: samx decodes every field (Ravi, 2026-12-13)
htslib decodes only the CRAM data series a `required_fields` mask asks for and leaves stand-ins in
the others (for example MAPQ 40, POS 1 and SEQ `*` with `--input-fmt-option required_fields=3`),
which commands then print, count or filter on. samx accepts the option and decodes every field, so
records are the real ones. The same applies where samtools sets the mask itself: `view -c` on a
CRAM decodes only what view's own options need (just FLAG for a plain `-c`), so a
`--input-fmt-option filter=` that reads another field sees stand-ins there (`filter=[NM]>0` counts
0) and the real values in samx. Filters on fields samtools decodes (e.g. `flag`) agree. No case
covers the differing results. `flagstat` and `idxstats` instead give the filter the same partly
decoded CRAM record htslib does (name `?`, no CIGAR, bases, qualities or tags, MAPQ 40 under
`idxstats`), except positions: htslib sets every record's position to its container's start, samx
leaves it unset, so filters on `pos`, `mpos`, `tlen` or `endpos` there count differently.
`depth` and `coverage` give the filter htslib's stand-ins too (name `?`, MAPQ 40 or 0, no tags,
no bases or qualities unless an option needs them), except that `depth -s` keeps a detached
mate's stored TLEN where htslib has 0.
Status: approved by Ravi: the `required_fields` option (2026-12-12: keep decoding everything) and
the `view -c`, `flagstat`, `idxstats` and `depth -s` + `filter=` consequences (2026-12-13).

### 11. `--input-fmt-option filter=`: which records outside a region are evaluated (Ravi, 2026-12-13)
htslib evaluates the filter on every record an index iterator reads, including records next to
the region that it then drops; an expression that cannot be evaluated on one of them fails the
command, and an absent-tag lookup there changes the errno text of a later error. samx evaluates
the same records in the tested cases (BAM, BGZF SAM, CRAM, one or several regions) but differs at
the edges: CRAM `-M` evaluates every record between the first and last region of a reference
(htslib starts a new range when the index chunks are not neighbours), `mpileup`/`bedcov` BAM
regions stop at the chunk end after a rejected record (htslib reads on), and zero-length
alignments at a CRAM range edge may be included differently. The records returned never differ.
No case covers these edges. Status: approved by Ravi (2026-12-13).

### 12. `quickcheck` / `head`: `-@` on a truncated BGZF file (Ravi, 2026-12-13)
htslib's outcome depends on thread timing; samx's is deterministic. No case covers it.
Status: approved by Ravi (2026-12-13).

### 13. `cat` CRAM output: RG renumbering keeps the input's preservation map (Ravi, 2026-12-13)
When `samtools cat` renumbers the read group of a single-`@RG` CRAM input (`cram_transcode_rg`),
htslib re-encodes the compression header's preservation map from scratch: `RN` (read names stored)
becomes 1 and the `RR` ("reference required: no") entry of `no_ref` / embedded-reference
containers is dropped. Containers of `no_ref` or lossy-name inputs then no longer decode (samtools
itself fails to read its output). samx rewrites only the RG entry of the data series map and keeps
the rest of the compression header, so its output decodes to the inputs' records. Cases renumber
only inputs with an embedded reference, where both decode the same.
Status: approved by Ravi (2026-12-13).

### 14. `cat` CRAM output: CRAM 4.0 inputs (Ravi, 2026-12-13)
`cram_cat` writes the inputs' CRAM version. samx's `cat` copies CRAM 1.0, 2.0, 2.1, 3.0 and 3.1
inputs as samtools does (cases `cram-v*`), but cannot write CRAM 4.0 (experimental in htslib), so
`cat` with CRAM 4.0 inputs exits 1 with "CRAM version 4.0 is not supported". No case covers it.
Status: approved by Ravi (2026-12-13).

### 15. Remote BGZF / CRAM streams of unknown length without a trailing EOF block (Ravi, 2026-12-24)
When a remote BAM, BGZF SAM, or CRAM stream supplies a verified byte length (`Content-Length` or
`Content-Range`) and finishes intact without the 28-byte BGZF EOF marker (or CRAM EOF container),
`samx` warns and exits 0, matching local files and `samtools`. When the remote stream has unknown
length (for example, chunked HTTP transfer encoding without `Content-Length`, or an `htsget://`
body stream excluding `class=header` probes), a silent mid-stream connection drop at a block or
container boundary is indistinguishable from a missing EOF marker; `samx` therefore exits 1 with
an `UnexpectedEof` error by default to prevent silent truncation in pipelines, unless
`SAMX_ALLOW_MISSING_EOF=1` is set (which downgrades it to a warning and exit 0). Short bodies that
deliver fewer bytes than `Content-Length` / `Content-Range` promised always exit 1 with no opt-out.
Status: approved by Ravi (2026-12-24).
