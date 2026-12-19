# samx patch of noodles-cram 0.104.0

Pristine crates.io source except the changes listed here. Each is an upstream candidate; contacting
upstream (zaeleus/noodles) needs Ravi's OK. Drop this vendor copy once fixed upstream.

1. `src/record/quality_scores.rs`: `MISSING` is `0xff`, not `0`. When a CRAM record's quality
   scores aren't stored, htslib fills them with 0xFF (BAM's "missing"), and SAM output shows `*`.
   noodles filled them with 0, which prints as `!!!…`. Found by view case `cram-in-header`
   (`htslib/ce#5b_java.cram`).
2. `src/io/reader/container/slice.rs` (`get_or_insert_reference_sequence`): missing reference
   sequence / bad reference ID return `io::Error` instead of panicking. Found by fuzzing
   (`read_alignment` on the seed `samtools/test_input_1_a.cram` without `-T`). The same for the
   single-reference slice path and a missing embedded-reference block.
3. `src/io/reader/container/slice.rs`: multi-reference slices only fetch reference sequences when
   the compression header's `RR` (external reference required) flag is set, as htslib does.
   `samtools/test_input_1_a.cram` decodes without a reference in samtools but failed in noodles.
4. `Kind::Back` (noodles-sam patch) is skipped when converting a record in noodles-cram's
   `RecordBuf` writer; CRAM has no feature for it (and samx's own CRAM writer uses
   `samx-core/src/cram_write`).
5. Bounded allocations from untrusted lengths (fuzz `read_alignment` slow unit: 1.6 GB RSS from a
   1.3 KB file): container bodies grow with the bytes actually read; slice record vectors reserve
   at most 65536 up front; gzip blocks whose declared uncompressed size exceeds DEFLATE's maximum
   expansion are rejected.
6. `src/io/reader/query/records.rs`: the query iterator moves each record out instead of cloning
   it (performance only).
7. `src/codecs/rans_nx16/decode*.rs`: order-0/order-1 rANS Nx16 decoding looks symbols up in a
   frequency -> symbol table (as htslib does) instead of scanning the alphabet per symbol; a unit
   test checks the table against the scan (performance only: this scan was ~30% of CRAM 3.1
   decode time).
8. Minimal decoding, like htslib's `CRAM_OPT_REQUIRED_FIELDS` without QNAME/SEQ/QUAL/AUX
   (`samtools view -c`): `Reader::set_minimal_decoding` (`src/io/reader.rs`, `minimal.rs`,
   `records.rs`, `query.rs`). `slice/reader/skip.rs` works out from the compression header which
   series groups (names; bases; quality scores; tag values) can be skipped: a group is skipped only
   if none of its codecs reads core-block bits and none of its external blocks is shared with a
   series that is still read. Those blocks are left compressed (`Slice::decode_blocks_except`),
   the slice reader returns empty values for the skipped series, and no reference sequence is
   fetched (`Slice::records_with` without a repository). Records carry flags, reference IDs,
   positions, CIGAR, MAPQ and mate fields only. Insertion and soft-clip bases are always read
   (their lengths set the alignment span).
9. Records without `RecordBuf` (performance only): `Reader::for_each_record` and
   `Query::for_each_record` pass each decoded `Record` to a callback instead of converting it
   (`io/reader.rs`, `io/reader/records.rs` `visit_container`, `io/reader/query.rs`; minimal
   decoding's `for_each_record` callback can stop early). `Record::encode_bam`
   (`src/record/bam.rs`) writes a record's BAM bytes straight from the CRAM fields: the same
   CIGAR, sequence, qualities and tag order as `RecordBuf::try_from_alignment_record` followed by
   noodles-bam's encoder, with errors instead of panics for a missing reference or a read past
   its end. samx applies htslib's CRAM decode fix-ups to the bytes (`samx-core/src/raw/cram.rs`).
10. `src/codecs/gzip.rs`: gzip blocks are inflated with libdeflate 1.14 (`libdeflate-sys`
    =0.11.0, the version samx already links), falling back to flate2 on any failure, so accepted
    inputs and errors are unchanged (performance only: zlib-rs was ~8% of CRAM region decoding).
11. `src/codecs/rans_nx16/decode/{fast,order_0,order_1}.rs`: htslib-style decode tables. One
    entry per (context, frequency slot) holds the symbol, its frequency and the slot's offset
    from the cumulative frequency, so each symbol is one table lookup (the 256x256 frequency
    arrays were cache-unfriendly). Tables are built only when every entry fits (u16 frequency and
    offset, slot >= cumulative frequency); otherwise decoding takes the previous code path. The
    state arithmetic equals the original modulo 2^32 (performance only). Order 1 parses each
    context's frequencies straight into these tables and decodes with the state count fixed at
    compile time for 4 and 32 states. `rle.rs` decodes by index over slices instead of
    `io::Read`, with the same end-of-input error.
12. `src/codecs/name_tokenizer/decode.rs`: name digits are written without `write!` (performance
    only; a unit test checks the output against `format!`).
13. `src/codecs/rans_nx16/decode.rs`: `read_alphabet` returns `InvalidData` when a symbol run
    goes past 255 (htslib `decode_alphabet` fails there) instead of overflowing `u8` (a panic with
    overflow checks; found by the `cram_raw` fuzz target).
14. `src/io/reader.rs`, `src/io/reader/{records,query}.rs`: `visit_container_with` (decode one
    container's records given the reference repository and minimal flag, without a reader),
    `Reader::reference_sequence_repository`, `index_record_intersects` and `record_intersects`
    (query's `intersects`) are public, so samx can read containers in order and decode them on
    worker threads with the same filters (API only; decoding is unchanged).
15. `src/codecs/rans_nx16/decode/{fast,order_0,order_1,stripe}.rs`: order 0 decodes with the
    state count fixed at compile time (4 and 32); the order-0/1 loops check once per round of
    states that enough input remains and then read renormalization bytes without bounds checks
    (the checked path, with the same end-of-input error, runs otherwise); 4-way striped data is
    transposed without per-byte bounds checks when the chunk lengths are the expected ones
    (performance only; a unit test compares it with the original transpose). Order-1 context tables are filled
    one symbol run at a time (`push_context`, the same entries; a unit test compares the two).
16. `src/io/reader/num/{itf8,vlq}.rs`: `read_itf8_slice` / `read_uint7_slice` return one-byte
    values straight from the slice and fall back to `read_itf8` / `read_uint7` otherwise (same
    results and errors); used for external integer series and RLE run lengths (performance only).
17. `src/record/bam.rs`: tag values are written as BAM bytes straight from the CRAM value
    (scalars, strings, hex; arrays still go through `SamValue`), with the same type codes,
    validation and errors as `ty::encode` + `write_value` (a unit test compares the two).
18. `src/codecs/aac/model.rs`: `Model::decode` returns `InvalidData` when the decoded frequency
    lies past every symbol (corrupt data; htslib's `decodeSymbol` fails there) instead of
    indexing past the table (a panic; found by the `cram_raw` fuzz target).
19. `src/io/reader/container/slice.rs`: `records_with` sizes the tag and feature lists from the
    previous slice decoded on the same thread (its entries per record plus a quarter, at most
    twice its total) instead of one entry per record, so they rarely regrow (performance only).
20. `src/io/reader/container/slice/records.rs`, `src/io/reader/{minimal,records}.rs`:
    `Records::for_each_consume` visits a slice's records in order and drops each one right after
    its callback, instead of in a second pass over the whole slice when it is dropped (fewer cache
    misses; same records, order and early-stop behaviour). Used by `visit_container_with` and
    the minimal `for_each_record`.
21. `src/io/reader/container/slice.rs`: with minimal decoding (read names skipped), records
    without a stored name keep none instead of getting a generated one (nothing reads it; minimal
    records carry no name). `src/record/bam.rs`: `encode_bam` writes the 32 fixed-size BAM bytes
    in one step (performance only).
22. `src/codecs/rans_nx16/decode/fast.rs`: `step_unchecked` (the order-0/1 fast loops)
    renormalizes without a branch: the next two bytes are read either way and kept only when the
    state is below 2^15 (`select_unpredictable`); same states, same bytes consumed (performance
    only: the data-dependent branch mispredicted often; 2M-read CRAM 3.1 to SAM ~15% faster).
23. Core-only decoding (upstream candidate; off by default): `Reader::for_each_record_core`
    (`src/io/reader.rs`), `minimal::for_each_record_with(.., core_only, ..)` and
    `skip::minimal(.., core_only)` (`slice/reader/skip.rs`). Like minimal decoding, but the
    feature series (FN, FC, FP, DL, RS, PD, HC, IN, SC) and the tag set ids (TL) are left unread
    too, under the same safety rule (no core-block bits, no external block shared with a series
    still read); their blocks stay compressed. Records carry flags, reference ids, MAPQ and mate
    fields only (no CIGAR; the alignment span is the read length). The features are left unread only
    when the bases and quality score series they also read (BA, BS, BB, QS, QQ) are unread too. For callers that count records by flag, reference
    and MAPQ (`samtools flagstat`/`idxstats`). Every other caller decodes exactly as before.
30. `src/codecs.rs`: `codecs::samx` exposes the block encoders (rANS 4x8, rANS Nx16, adaptive
    arithmetic coding, tok3, fqzcomp, bzip2, xz) as functions over byte slices, for samx's own
    CRAM writer (`samx-core/src/cram_write`), which builds containers from raw BAM records,
    plus `rans_nx16_decode` for that writer's tests (API only; the codecs are unchanged).
31. `src/record.rs`, `src/record/bam.rs`, `src/io/reader/container/slice.rs`: a record's slice
    reference is public (`Record::slice_reference`: the embedded reference from the slice's
    stored start, or the external one), for samx's htslib-style MD/NM generation; a slice uses
    its embedded reference whenever it has one and the external one only otherwise (htslib's
    order; was external first whenever the compression header requires it).
32. `src/container/reference_sequence_context.rs`, `src/io/reader/container/slice/reader.rs`,
    `src/io/reader/container/slice.rs`: a container or slice alignment start of 0 and a span of 0
    are read, as htslib writes them for unmapped reads placed at POS 0 (was "number would be zero
    for non-zero type"); the stored start is kept for alignment-start deltas and the embedded
    reference offset, and an external reference is not fetched for such a slice (htslib fails
    to).
33. `src/io/reader/container/slice/reader.rs`, `src/io/reader/container/slice/reader/codec/byte.rs`:
    an unmapped read without bases reads no BA series, and reading zero bytes from a block the
    slice does not have succeeds, as in htslib (samtools writes neither for such reads; was
    "missing data series encoding: Bases" / "missing external block").
34. `src/io/reader/container/slice.rs`, `.../slice/records/record.rs`, `src/record.rs`,
    `src/record/bam.rs`: records stored without a name get htslib's names (`cram_to_bam`): the
    stored name of the record's mate line, else `<prefix>:<record_counter + n + 1>` (`n` the
    record's index, or for the last record of a mate chain its first's); the prefix (htslib's
    file name) is `BamScratch::name_prefix`. Was the bare `record_counter + index`, copied along
    the chain.
35. `src/record/bam.rs`: CIGAR ops from read features as htslib's `cram_decode_seq` builds them:
    adjacent features of one op merge, and an op of length 0 (an empty insertion) is dropped
    without merging its neighbours (`10M 0I 10M` decodes as `10M10M`; was `10M0I10M`).
36. `src/io/reader/container/slice.rs`, `.../slice/records/record.rs`, `src/record.rs`,
    `Cargo.toml` (adds `memchr`): when a slice sets up its reference, it finds the runs of `N`
    in the slice's window of it (the embedded reference, or the external one over the slice's
    alignment span) once, and each record carries the `N`-free stretch around its alignment
    start (`Record::slice_reference_n_free`), so samx's MD/NM generation (which counts a
    reference `N` as a mismatch, as htslib does) need not scan each read's span. Skipped for
    slices whose span is long for their record count.
37. `src/record/bam.rs`, `src/record.rs`: `encode_bam` writes the stored tags as stored and the
    read group from the RG data series after them, as htslib's decoder does (a stored `RG:Z` is
    one the header lacks: htslib keeps it as a tag); was the series read group replacing a
    stored `RG` in place, which lost it. `Record::series_read_group` tells samx's MD/NM
    placement which tag came from the series.
38. `src/container/slice/header.rs`, `src/io/reader/container/slice/header.rs`,
    `src/io/reader/container/slice.rs`, `.../slice/reader.rs`, `src/io/writer/container/slice.rs`:
    a slice header keeps its stored alignment start whatever its reference id, and alignment-start
    deltas count from it in unmapped (-1) and multi-reference (-2) slices too, as htslib's
    decoder does (`last_apos = ref_seq_start`). samtools writes a CRAM 3.0 slice of unmapped
    reads placed at a position with that position as its start and every delta 0; was read from
    0, which put the reads at POS 0.
39. `src/io/reader/records.rs`, `src/io/reader.rs`, `.../slice/reader/skip.rs`:
    `visit_container_without_tags`, full decoding with the tag values left unread where that is
    safe (`skip::tags`, the same fixpoint as minimal decoding started from the tag group alone:
    blocks a tag shares with a series still read are decoded), for callers that write no tags
    (htslib's `required_fields` without `SAM_AUX`, as `samtools fastq`/`fasta` set it). Records
    come without stored tags; the read group from the RG series is still set. Off unless called.
40. `src/io/reader/container/slice.rs`: a slice that decodes against an external reference asks
    the repository for the slice's span only (`fasta::Repository::get_range`, noodles-fasta
    SAMX_PATCH 1), as htslib's `cram_get_ref` does: the whole sequence when the span covers half
    of it or more (or it is cached), otherwise just the span (`ReferenceSequence::Portion`,
    which records index like an embedded reference). The MD5 check covers the span clamped to
    the sequence. `samx head -n 1` on chr20 no longer loads 64 MB of reference.
41. `src/io/reader.rs`, `src/io/reader/builder.rs`, `src/io/reader/header.rs`,
    `src/io/reader/header/container.rs`, `src/io/reader/header/container/header.rs`,
    `src/io/reader/container.rs`, `.../container/header.rs`, `.../container/block.rs`,
    `.../container/compression_header.rs`, `.../container/slice.rs`, `.../slice/header.rs`:
    CRAM 2.x and header-only 1.x files, as htslib 1.25 reads them. The reader and its header
    reader share the file's version (`major << 8 | minor`, set by `read_format_version`, also
    when the header is read through `header_reader`). CRAM 2.x: no CRC32 after container headers
    or blocks, ITF8 record counters in container and slice headers, an 11-byte EOF container
    (record decoding is the same as CRAM 3.0). CRAM 1.x: the header is an `int32` length and
    the text (no container); its containers are reported as unsupported (htslib 1.25 cannot
    write them), so a header-only file reads as empty. `read_container_with` / `read_slice_with`
    / `read_compression_header_with` / `read_block_as_with` take the 2.x flag; the CRAM 3-only
    `read_container` / `read_slice` / `read_compression_header` / `read_block_as` are gone.
42. `src/io/reader.rs`: as `cram_read_container`, a stream that ends where a container length
    would start (or within it) ends the input instead of failing; when the last container read
    was not the EOF container, `Reader::eof_marker_absent` is set (htslib's `fd->eof == 2`,
    which `hts_close` reports as "EOF marker is absent"), except in CRAM 2.0, which has no EOF
    container. `Reader::read_any_container` tells whether any container was read (htslib with
    a thread pool warns only then).
43. `src/record/quality_scores.rs` (`iter.rs` removed), `src/record/bam.rs`: quality scores of a
    record that does not store them as an array (CRAM 2.x without a reference writes them as
    `B`/`Q` features) as htslib's `cram_decode_seq` makes them: missing (0xFF), but each quality
    feature first fills the read with 30 (`?`) when its first score is still missing. One
    function (`quality_scores::from_features`) serves both the `Record` API and `encode_bam`.
44. Codec length checks (htslib's, instead of panics on crafted blocks):
    `src/codecs/rans_nx16/decode.rs`, `src/codecs/aac/decode.rs`: a CAT (uncompressed) block
    shorter than its stored size is `InvalidData` (checked before allocating the output); a
    longer one is cut to that size. `src/codecs/fqzcomp/decode.rs`: a record length of 0 or
    past the remaining output, a duplicate record longer than the output so far, and a
    selector past the parameter blocks are `InvalidData`; a quality symbol past the stored
    quality map decodes as 255 (htslib's `INT_MAX` entries). `src/codecs/fqzcomp/parameters.rs`:
    `read_array` is htslib's (the first run reads no copy count, as both encoders write it; the
    run table is bounded; malformed tables are errors).
45. Codec sweep (overflow and unchecked indexing on crafted blocks; htslib's checks, or htslib's
    wrapping `uint32_t` arithmetic where it relies on it):
    - rANS Nx16 (`src/codecs/rans_nx16/decode*.rs`): `state_step` wraps; frequency sums wrap (as
      htslib's `int` sums) and, after `normalise_freq_shift`, every order-0 table and every
      non-empty order-1 context must add up to exactly `1 << bits` (htslib's check; malformed
      tables used to overflow the state arithmetic); initial states below `RANS_BYTE_L` are
      errors; outputs, compressed order-1 tables and RLE contexts of `INT_MAX` bytes or more are
      errors; a bit-packed value past the stored symbols decodes as 0 (htslib's zero-filled map);
      a striped sub-stream longer than its share is cut.
    - rANS 4x8 (`src/codecs/rans_4x8/decode*.rs`): `state_step` wraps; symbol runs past 255 are
      errors; an order-1 symbol without a context decodes with an empty one (htslib's
      zero-filled tables); outputs of `INT_MAX` bytes or more are errors.
    - Arithmetic coding (`src/codecs/aac/*`): `RC_Decode`'s arithmetic wraps; outputs of
      `INT_MAX` bytes or more are errors; a striped sub-stream longer than its share is cut.
    - fqzcomp: outputs past `INT_MAX` are errors. tok3 (`src/codecs/name_tokenizer/decode*`):
      sizes of `INT_MAX - 1024` or more, and name counts past the size, are errors; at most 64Ki
      names are reserved up front.
    - `codecs::samx::decode(method, src, size)` runs one codec on one block (API only, for
      codec-level fuzzing and the `fuzz/regressions/cram_codecs` tests).
46. `src/io/reader/container.rs`: a landmark past the container body (or slice landmarks out of
    order) is `InvalidData` instead of a slice-index panic in `compression_header` / `slices`.
47. `src/io/reader/container/slice.rs` (`decode_blocks_except`): a slice header with no blocks is
    `InvalidData` instead of a subtract-with-overflow panic; the external-block reservation is
    bounded (the count comes from the data).
48. Reader sweep (header-supplied counts, indices and lengths, checked as htslib does):
    - `src/io/reader/container/slice.rs`: a mate line (`NF`) past the slice, or one that
      overflows, is skipped when resolving mates and naming reads (htslib logs "Mate line out of
      bounds" and goes on) instead of an index panic.
    - `src/io/reader/container/slice/reader/codec/integer.rs`: Golomb `b > 31` is an error;
      beta, gamma and subexp offsets wrap (htslib's int arithmetic); a subexp width past 32 bits
      is an error (htslib `u > 31 - k`).
    - `src/io/reader/container/slice/reader/codec/huffman.rs`: codes longer than 31 bits, or no
      codes, give an empty table (decoding then errors); the canonical code counter wraps.
    - `src/io/reader/container/slice/reader.rs` and `src/io/reader/records.rs`: the feature and
      record reservations are bounded (the counts come from the data).
    - `src/record/sequence.rs`: bases past the reference end, or with no reference, are `N`
      (htslib `cram_decode_seq`) instead of an index or `expect` panic; overlapping features no
      longer underflow; `iter()` yields the checked `clone_into_vec` bases (the lazy `Iter` stays
      for its tests only). `src/record.rs`: a mapped read with no alignment start, or one before
      the embedded reference, gets `N` bases instead of an unwrap/underflow panic.
    - `src/io/reader/query.rs`: a span past the position range is no overlap, not a panic.
49. `src/md5.rs` (new; `md-5` dropped): MD5 for reference checksums (`calculate_normalized_sequence_digest`,
    used by slice reference validation and the header writer), also used by samx's CRAM writer.
    Same digests, about 25% faster than `md-5` 0.11 (on par with OpenSSL's assembly): each step's
    `a + m[i] + K[i]` is kept off the dependency chain with an empty `asm!` barrier (x86, x86_64,
    aarch64; plain Rust elsewhere). Tested in samx-core `tests/md5.rs` (RFC 1321 vectors, a plain
    model, incremental splits).
50. `d` (double) aux values from the noodles-sam patch: the (unused by samx) writer sizes and
    encodes them as 8 bytes; the reader still rejects a `d` tag type (htslib cannot write one to
    CRAM: "Unsupported SAM aux type 'd'").
51. `src/io/reader/query.rs`: deduplicate `.crai` container offsets (`seen_offsets`) in `Query`
    (`for_each_record` and `read_next_container`) so multi-slice containers with multiple `.crai`
    entries are decoded once instead of emitting every record once per slice (#18).
52. `src/io/reader/header.rs`, `src/io/reader/header/container.rs`,
    `src/io/reader/header/container/block.rs`, `src/io/reader/container.rs`,
    `src/io/reader/container/header.rs`: verify the CRAM 3.x header container block CRC32 (and
    gzip trailer via `codecs::gzip::decode`) instead of skipping it; read and validate the EOF
    container body (length and compression header block CRC32) so truncated or damaged EOF
    containers are rejected (#20).
53. `src/codecs/gzip.rs`: read past `dst` in the `flate2::bufread::GzDecoder` fallback so flate2
    verifies the gzip CRC32 + ISIZE trailer and rejects corrupt or overlong deflate streams (#21).
54. `src/io/reader/records.rs`, `src/io/reader.rs`: export `visit_container_core` so callers can
    decode CRAM containers with core-only fields across worker threads (#24).
55. `src/io/reader.rs`, `builder.rs`, `records.rs`, `query.rs`, `minimal.rs`, `container.rs`,
    `container/block.rs`, `container/compression_header.rs`, `container/slice.rs`,
    `container/slice/header.rs`: `Reader::set_ignore_md5` and `visit_container_with_ignore_md5` /
    `visit_container_without_tags_ignore_md5` allow callers to skip slice reference MD5 and block
    CRC32 verification when `--input-fmt-option ignore_md5=1` (`CRAM_OPT_IGNORE_MD5`) is set,
    matching htslib `cram_io.c`. Default remains `false` (strict verification).
