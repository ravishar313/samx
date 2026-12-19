# Changelog

All notable changes to `samx` are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.3.1]

CRAM/BAM correctness, validation, thread budgeting, and parallel CRAM stats release (#37).

### Added
- **Parallel CRAM `flagstat` and `idxstats`**: added multi-threaded ordered CRAM container decoding across `-@ N` workers (~3.2× faster at `-@ 4` vs `-@ 0` with identical output) (#24).

### Fixed
- **Multi-slice CRAM region queries**: deduplicated `.crai` container offsets across `view`, `depth -r`, `coverage -r`, and threaded CRAM region readers so containers holding multiple slices of the same reference no longer duplicate records (#18).
- **Truncated first-block BAM detection (`flagstat` / `idxstats`)**: preserved consumed prefix bytes on BGZF read errors and rejected truncated first-block BAMs and empty inputs with non-zero exit status instead of all-zero counts (#19).
- **CRAM header & EOF container validation**: verified CRAM 3.x header container block CRC32, full gzip trailers, raw block sizes, and EOF container bodies (length and CRC32) so corrupted headers or footers fail cleanly (#20).
- **CRAM 2.1 deflate trailer verification**: read through to gzip stream EOF in the `flate2` fallback so corrupt CRAM 2.1 deflate blocks fail CRC32/ISIZE checks instead of returning corrupted records (#21).
- **Thread budgeting (`-@ N`)**: removed the extra dedicated BGZF writer thread, bounded `view` reader/writer pools within `-@ N`, and preserved OS error codes (`raw_os_error`) across sticky threaded write failures (#22).
- **`view -r` / `-R` on CRAM input**: kept the unpruned input header for CRAM record decoding and region queries while pruning `@RG` only from the output header (#23).
- **SAM/index compatibility polish**: rejected non-alignment text under `view -H` using htslib's SAM column sniff (accepting mapped, SEQ/QUAL-mismatched, >64 KiB, and split-pipe headerless SAM), allowed `samx index in.cram out.crai` to overwrite an existing `.crai`, accepted empty SAM `B:` arrays with trailing commas (`B:c,`, `B:f,`), and prevented `flagstat` from rejecting FASTA input (#27).

## [0.3.0]

Native remote & cloud I/O release (synchronous, zero async runtime, self-contained TLS via `rustls` + `ring` across Linux `musl`, macOS, and Windows MSVC).

### Added
- **HTTP/HTTPS remote I/O (`http://`, `https://`)**: streaming and adaptive buffered `Range` random access (`256 KiB → 1 MiB` read-ahead, `429`/`5xx` retry/backoff, `200 OK` streaming fallback) for alignments, sidecar indexes (`.bai`, `.csi`, `.crai`, `##idx##`), indexed FASTA (`-T`), and remote CRAM `REF_PATH` downloads with MD5 verification and atomic writes into `REF_CACHE` (#30).
- **Amazon S3 (`s3://`)**: virtual-hosted and path-style endpoint resolution (`AWS_ENDPOINT_URL_S3`, `AWS_ENDPOINT_URL`, `AWS_S3_FORCE_PATH_STYLE`, `AWS_REQUEST_PAYER`), AWS SigV4 `GET` signing (`AWS_*` env vars, `~/.aws/credentials`, IRSA web identity, ECS container credentials, EC2 IMDSv2, or unsigned / `AWS_NO_SIGN_REQUEST`), and automatic cross-region `x-amz-bucket-region` detection and re-signing on `301`/`400`/`403` (#31).
- **Google Cloud Storage (`gs://`)**: JSON API `alt=media` reads (`STORAGE_EMULATOR_HOST`, `GCS_ENDPOINT_URL`, `GCS_USER_PROJECT`) with OAuth2 token authentication (`GCS_OAUTH_TOKEN`, `GOOGLE_APPLICATION_CREDENTIALS` / ADC for both `service_account` RS256 JWT and `authorized_user` refresh tokens, GCE metadata server, or anonymous public buckets) (#31).
- **GA4GH htsget (`htsget://`)**: JSON ticket fetch (`HTSGET_AUTH_TOKEN`, `HTSGET_INSECURE=1` for HTTP) and sequential concatenation across `http(s)://` and `data:` blocks with per-block headers (#31).
- **End-to-end command coverage**: wired remaining core readers (`view`, `sort`, `depth`, `mpileup`, `flagstat`, `stats`, `faidx`, and CRAM `REF_PATH=s3://…` / `gs://…` / `http(s)://…`) while keeping optional `--no-default-features` offline builds supported (#30, #31).

### Fixed
- **Non-UTF-8 local paths**: preserved raw `OsStr` path bytes across stream, index, and FASTA/CRAM reference loaders on Unix instead of converting local paths with `to_string_lossy()` (#30).

## [0.2.0]

Performance, memory, binary-size, and bug-fix release.

### Added
- **Opt-in BGZF compressed-block reuse (`view`)**: `--output-fmt-option reuse-blocks[=0|1]`
  (or `reuse_blocks[=0|1]`, default off) copies complete, unchanged, non-spanning BGZF blocks
  verbatim for eligible sequential BAM-to-BAM runs on regular files (including `--write-index`).
- **PyPI wheels**: prebuilt binary wheels via `maturin` (`uvx samx` / `pip install samx`).

### Changed
- **Smaller release binaries (`-31%` to `-45%`)**: enabled `lto = "fat"`, `panic = "abort"`,
  and `strip = true` in `[profile.dist]`, trimmed unused `regex` Unicode tables, and
  de-monomorphized record visitors:
  - Windows `x64` (`msvc`): `12.13 → 6.63 MiB` (`-45.4%`)
  - macOS `arm64`: `8.58 → 5.52 MiB` (`-35.7%`)
  - macOS `x64`: `9.50 → 6.40 MiB` (`-32.6%`)
  - Linux `x64` (`gnu`): `10.39 → 7.07 MiB` (`-31.9%`)
  - Linux `arm64`: `8.87 → 6.05 MiB` (`-31.8%`)
  - Linux `x64` (`musl` static): `10.63 → 7.36 MiB` (`-30.8%`)
- **`libdeflate-sys` `1.27.1`** (up from `0.11.0` / `libdeflate 1.14`): ~`1.3×` faster
  multi-threaded BAM writes on large BAMs and ~`1.2×` faster single-threaded BAM reads on Apple
  Silicon. All outputs remain 100% byte-identical after decompression; raw compressed bytes stay
  identical to `samtools 1.25` on large BAMs at levels 0, 1, and 6, while tiny blocks and `-l 9`
  compress slightly smaller than `libdeflate 1.14`.

### Performance & Memory (vs `v0.1.0`)
- **Parallel SAM I/O & SIMD SEQ/QUAL expansion**: pooled 256 KiB newline-aligned SAM chunking
  with ordered delivery, parallel BAM-to-plain-SAM formatting, and runtime-dispatched AVX2/NEON
  4-bit SEQ/QUAL expansion (`1.32–1.43×` faster on Linux `x64`, `1.90–2.19×` on Apple Silicon
  M5 Pro, `1.25–2.16×` on Windows synthetic benchmarks).
- **Cross-read SIMD BAQ HMM** (`mpileup`, `targetcut`): AVX-512 8-lane / AVX2 4-lane / NEON
  2-lane `f64` kernels preserving exact IEEE-754 operation order (no FMA): `1.23×` faster on
  Apple Silicon (NEON), `1.72×` on Linux Zen 4 (AVX-512), and `1.90×` on Windows Xeon (AVX-512).
- **Opt-in `reuse-blocks=1` (`view`)**: `12.8–13.1×` faster (1t) and `11.3–11.8×` faster (4t)
  for unfiltered BAM copies on `chr20_2M` (`1.63–1.65×` with `-F 4`), with identical decompressed
  payloads and inline `.bai`/`.csi` indexes.
- **Peak RAM outlier fixes** (Linux `verify mem`):
  - `ampliconstats/large`: `616 → 119.2 MiB` (`-80.6%`; same `~480 MiB` reduction on macOS/Windows)
  - `coverage/2m-cram-whole`: `94.5 → 30.8 MiB` (`-67.4%`)
  - `collate/large-default-bam`: `132.0 → 60.8 MiB` (`-53.9%`)
  - `consensus/2m-bam-a-fastq-ins-del`: `319 → 192.8 MiB` (`-39.6%`)
  - `fqidx/1m-build-fai`: `302 → 217.5 MiB` (`-28.0%`)

### Fixed
- **`quickcheck`**: restore file offset after `bgzf_check_eof` and `cram_check_eof` so BAMs with
  `> 64 KiB` compressed headers no longer fail with exit code 40 (#14, #15, #16).
- **Windows pipe handling**: guard EOF seeks and `view` `reuse-blocks` seekability checks with
  `GetFileType(FILE_TYPE_DISK)` so pipe handles are not treated as regular disk files (#15, #16,
  #28).
- **Build compatibility**: fixed `noodles-cram` `Box` array iterator for Rust `<= 1.95`.

## [0.1.0]

Initial release targeting full compatibility with samtools 1.25 across Windows, macOS, and Linux.

### Added
- **All 40 samtools 1.25 subcommands**: `view`, `faidx`, `fqidx`, `dict`, `index`, `sort`,
  `flagstat`, `idxstats`, `stats`, `depth`, `coverage`, `merge`, `fixmate`, `markdup`, `import`,
  `reset`, `samples`, `cram-size`, `checksum`, `calmd` (alias `fillmd`), `reheader`,
  `addreplacerg`, `mpileup`, `bedcov`, `flags` (alias `flag`), `head`, `quickcheck`, `fastq`
  (alias `bam2fq`), `fasta`, `collate`, `cat`, `split`, `consensus`, `reference`, `depad`, `tview`,
  `phase`, `targetcut`, `ampliconclip`, and `ampliconstats`.
- **CRAM read and write support**: reads CRAM 2.0, 2.1, 3.0, and 3.1; writes CRAM 3.0 and 3.1
  across all output-producing commands; writes `.crai` indexes; resolves local references via `-T`,
  `REF_CACHE`, `REF_PATH`, and local `@SQ UR:` paths.
- **BGZF byte-for-byte parity**: BAM, SAM.gz, FASTQ.gz, and FASTA.gz outputs match samtools 1.25
  byte for byte with or without `-@` (using htslib's `0xff00` block layout and libdeflate 1.14
  compression levels; only SAM.gz on-the-fly `.csi` offsets differ under `-@`, matching samtools).
- **Cross-platform Windows, macOS, and Linux parity**:
  - Native Windows support for `/dev/stdin`, `/dev/stdout`, `/dev/stderr`, `/dev/null`, `\`/`/` path
    separators, >260-character paths, CRLF text inputs, >4 GB BAMs, and POSIX `sh` dispatch for
    `reheader -c`.
  - macOS `/dev/stdin` reopening semantics matching Linux so commands opening stdin twice work as
    expected.
  - Consistent Linux-style errno text across platforms.
- **Drop-in `samtools` CLI compatibility**:
  - Symlinking or renaming the binary to `samtools` (or `samtools.exe`) makes `--version`,
    `--version-only`, and top-level usage report `samtools 1.25` (with `samx` preserved on line 2
    and in `@PG` lines for provenance) for pipeline tools such as Nextflow / nf-core, Snakemake,
    and MultiQC.
  - `help <subcommand>` support (including `fillmd`, `flag`, and `bam2fq` aliases).
  - Clean Unix `SIGPIPE` and `BrokenPipe` handling in shell pipelines (`| head`, `| grep -q`).
- **Prebuilt release matrix (6 targets)**: Windows `x64`, macOS `arm64` & `x64`, Linux `x64` (`gnu` + static 11 MB `musl` with `mimalloc` for HPC clusters), and Linux `arm64`, plus shell/PowerShell installers and Homebrew tap formula.
- **Third-party notices**: generated `THIRD_PARTY_LICENSES.md` covering ported samtools/htslib/htscodecs
  code and all linked crates, bundled in every release archive.

### Performance & Memory
- **Matched threads**: `<= 1.0×` samtools 1.25 wall time on all 305 benchmarks (median `0.78×`, worst
  `0.994×`); median peak RSS `0.96×` samtools.
- **Default threads (`min(4, cores)`)**: `2.4×` median speedup across all 305 benchmarks (`0.42×`
  wall time) and `2.9×` median speedup on workloads >= 2 s (`0.34×` wall time), at `1.18×` median
  peak RSS.
- **Downstream ecosystem verified**: `3.75×` speedup on a 7-rule Snakemake 9.27 workflow and `4.05×`
  on an unmodified `nf-core`-style DupMark+QC pipeline via `ln -s samx samtools`, with byte-identical
  outputs verified across MultiQC v1.35, `bcftools`, `bedtools`, `deepTools`, and `pysam`.
