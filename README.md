# samx

**A fast, single-binary, drop-in replacement for `samtools 1.25` — written in Rust, running natively on Windows, macOS, and Linux.**

![samx overview](https://raw.githubusercontent.com/ravishar313/samx/main/docs/assets/samx-overview.png)

All 40 `samtools` subcommands and flags work the same way: swap `samtools` for `samx` (or symlink/rename `samx` as `samtools` / `samtools.exe`) and existing bioinformatics scripts, pipelines, and downstream tools keep working with identical outputs — faster by default and without shared-library headaches.

`v0.3.3` — compatible with `samtools 1.25` · MIT / Apache-2.0.

---

## Why `samx`?

`samtools` is foundational to modern genomics, but its 17-year-old C + POSIX codebase creates everyday friction:

1. **Faster out of the box — without changing outputs.**
   `samtools` runs single-threaded unless you remember `-@ N` on every command. `samx` automatically uses `min(4, cores)` threads when `-@` is omitted while keeping text and decompressed BGZF outputs **byte-for-byte identical** to single-threaded `samtools` (and raw compressed BGZF identical on large BAMs at levels 0, 1, and 6). Even at the exact same thread count, `samx 0.1.0` matched or beat `samtools 1.25` on **all 305 benchmarks** (median `0.78×` wall time, worst `0.995×`).
2. **First-class native Windows, macOS, and static Linux HPC binaries.**
   `samtools`, `htslib`, and most of Bioconda do not build natively for Windows, forcing Windows users into WSL, Cygwin, or Docker. `samx` ships a single self-contained native `samx.exe` (zero DLLs), native Apple Silicon & Intel macOS builds, and a **static Linux `musl` binary** (`ldd`: statically linked) that runs on any HPC cluster node regardless of glibc or `libhts` versions — including built-in TLS for `https://`, `s3://`, `gs://`, and `htsget://`.
3. **True drop-in `samtools 1.25` compatibility.**
   `samx` implements all **40/40 subcommands** and **907/907 in-scope flags**, passes **8,768/8,768** automated parity cases against `samtools 1.25` on Linux and Windows 11 (8,484/8,484 across 80 recorded suites on macOS, where `mpileup` is excluded on 48 GB machines due to one ~62 GB case), and supports `argv[0]` dispatch so `ln -s samx samtools` (or renaming `samx.exe` → `samtools.exe`) plugs straight into Snakemake, Nextflow / `nf-core`, and MultiQC.
4. **Memory-safe Rust core, heavily fuzzed.**
   Built in Rust on top of [noodles](https://github.com/zaeleus/noodles) (with `libdeflate` 1.27 for BGZF compression) and hardened with **74+ hours** (`4,462 min`) of `libFuzzer` across **51** `0.1.0` parser/codec/CLI targets, plus **5** newly added targets covering remote JSON/htsget, SIMD BAQ, parallel SAM/SEQ+QUAL, and `reuse-blocks` (**56** targets total) — returning clean errors where legacy C code can crash or hang on malformed inputs.

---

## Quick Start & Drop-In Usage

### Install

**Homebrew (macOS & Linux):**
```sh
brew install ravishar313/samx/samx
```

**PyPI (Windows, macOS & Linux — prebuilt wheels, no compiler needed):**
```sh
uvx samx --version        # run directly with uv
pip install samx          # or: uv tool install samx
```

**Prebuilt binaries & installers (GitHub Releases):**
Archives plus shell / PowerShell installers for all 6 targets are published on [GitHub Releases](https://github.com/ravishar313/samx/releases):
```sh
# macOS / Linux
curl --proto '=https' --tlsv1.2 -LsSf https://github.com/ravishar313/samx/releases/download/v0.3.3/samx-installer.sh | sh
```
```powershell
# Windows PowerShell
powershell -ExecutionPolicy Bypass -c "irm https://github.com/ravishar313/samx/releases/download/v0.3.3/samx-installer.ps1 | iex"
```
Direct archives are available for:
- `x86_64-pc-windows-msvc` (native Windows `samx.exe`, zero runtime DLLs)
- `aarch64-apple-darwin` & `x86_64-apple-darwin` (Apple Silicon & Intel macOS)
- `x86_64-unknown-linux-musl` (static Linux binary for HPC / RHEL 8 / Rocky 8 / Ubuntu 20.04+)
- `x86_64-unknown-linux-gnu` & `aarch64-unknown-linux-gnu`

**From source** (requires Rust `>= 1.91.0` and a C compiler for `libdeflate`; MSVC build tools on Windows):
```sh
cargo install --locked --path crates/samx
samx --version
```

**Bioconda & Winget (in review):** Submitted and passing CI ([Bioconda #73510](https://github.com/bioconda/bioconda-recipes/pull/73510), [Winget #508330](https://github.com/microsoft/winget-pkgs/pull/508330)).

### Drop-in `samtools` compatibility

Use `samx` directly (`samx view`, `samx sort`, `samx mpileup`, …), or drop it in on `PATH` as `samtools` so unmodified pipelines pick it up automatically:

```sh
# macOS / Linux
ln -s "$(which samx)" ~/bin/samtools

# Windows (PowerShell / cmd)
copy samx.exe samtools.exe
```

When invoked under the name `samtools` or `samtools.exe` (case-insensitive):
- `--version` reports `samtools 1.25` on line 1 and `Using samx 0.3.3 (htslib 1.25 compatible)` on line 2, while `@PG` header lines still record `samx` for honest provenance.
- `--version-only` prints `1.25+htslib-1.25`, matching `nf-core`, Snakemake, and MultiQC version parsers.
- `samx help <subcommand>` (including aliases `fillmd`, `flag`, and `bam2fq`) prints subcommand usage cleanly.
- Unix `SIGPIPE` and `BrokenPipe` are handled cleanly so shell pipelines like `| head` or `| grep -q` exit quietly without panic noise.

---

## Speed and Memory

Benchmarked on the same machine against `samtools 1.25` across **305 workloads** spanning all 40 subcommands on real GIAB HG002 (`chr20`, 300× BAM) and 1000G NA12878 (CRAM) + GRCh38 data:

- **Matched threads (`-@` equal on both):** `<= 1.0×` wall time on **305 / 305 benchmarks** (median **`0.78×`**, worst **`0.995×`**); median peak RSS **`0.96×`** `samtools`.
- **Default settings (`min(4, cores)` threads where `samtools` defaults to 1):** **`2.4×`** median speedup across all 305 benchmarks (`0.42×` wall time) and **`2.9×`** median speedup on workloads taking `>= 2 s` (`0.34×` wall time), at **`1.18×`** median peak RSS.

Representative workloads from [metrics/perf.json](metrics/perf.json) (default settings unless noted; all outputs verified against `samtools 1.25`):

| Command | Workload | `samtools 1.25` | `samx 0.1.0` | Speedup |
|---|---|---:|---:|---:|
| `coverage` | 2M-read chr20 BAM | `4.90 s` | **`0.45 s`** | **`10.9×`** |
| `fastq` | 2M-read byname BAM → `.fq.gz` | `7.14 s` | **`1.20 s`** | **`6.0×`** |
| `stats` | 2M-read CRAM | `5.96 s` | **`1.05 s`** | **`5.7×`** |
| `view` (`-@ 4` on both) | GIAB HG002 BAM region → CRAM | `9.97 s` | **`2.20 s`** | **`4.5×`** |
| `markdup` | 2M-read BAM duplicate removal + stats | `19.42 s` | **`4.58 s`** | **`4.2×`** |
| `calmd` | 2M-read BAM MD/NM tag generation | `19.20 s` | **`4.64 s`** | **`4.1×`** |
| `sort` | Coordinate sort with disk spill | `23.81 s` | **`6.32 s`** | **`3.8×`** |
| `mpileup` | 2M-read BAM with BAQ | `52.50 s` | **`16.77 s`** | **`3.1×`** |

Full per-command `0.1.0` numbers are in [metrics/scoreboard.md](metrics/scoreboard.md), [metrics/perf.json](metrics/perf.json), and [metrics/mem.json](metrics/mem.json).

`v0.2.0` builds on `0.1.0` with **31–45% smaller binaries** across all 6 targets, **1.3–2.2× faster** BAM writes, `sort`, `markdup`, and parallel SAM I/O, **1.23–1.90× faster** `mpileup` BAQ (depending on NEON vs AVX-512 width), **~12× faster** unfiltered BAM copies with opt-in `-O bam,reuse-blocks=1`, and **28–81% lower peak RAM** on the top 5 memory outliers (see [CHANGELOG.md](CHANGELOG.md)).

---

## Downstream Ecosystem Compatibility

Tested end-to-end on Linux by placing `ln -s samx samtools` on `PATH` with **zero workflow or script edits**:

### Real-world pipelines

| Workflow / Pipeline | Dataset | `samtools 1.25` | `samx 0.1.0` | Speedup | Output Verification |
|---|---|---:|---:|---:|---|
| **7-step `nf-core`-style DupMark + QC** (`fixmate \| sort → markdup → index → flagstat / idxstats / stats / coverage`) | GIAB `chr20_2M.byname.bam` | `74.74 s` | **`18.47 s`** | **`4.05×`** | `flagstat`, `idxstats`, `coverage` byte-identical; `stats` CRC32s identical |
| **`Snakemake 9.27.2`** (7-rule DAG, `--cores 4`, same pipeline) | GIAB `chr20_2M.byname.bam` | `70.68 s` | **`18.87 s`** | **`3.75×`** | `flagstat`, `idxstats`, `coverage`, `stats` byte-identical; `dedup.bam` decode-identical |
| **`bwa mem (-t 4)` → `fixmate \| sort → markdup → index (.bai/.csi) → view -C (CRAM+.crai) → flagstat`** | 200k paired reads → `chr20` | `39.56 s` | **`30.59 s`** | **`1.29×`** *(incl. `bwa`)* | `flagstat` byte-identical; `dedup.bam` decode-identical |
| **`minimap2 (-t 4)` → `sort → index → flagstat`** | 400k paired reads → `chr20` | `26.78 s` | **`21.14 s`** | **`1.27×`** *(incl. `minimap2`)* | `flagstat` byte-identical; `mm2.bam` decode-identical |

### Downstream tools & libraries reading `samx` outputs

| Tool / Library | What Was Verified | Result |
|---|---|---|
| **`pysam`** (Python `htslib`) | Sequential read of `400,943` BAM records + indexed region queries (`392,923` records) across **BAM+`.bai`**, **BAM+`.csi`**, **CRAM+`.crai`**, and `FastaFile` (`.fai`) | **100% identical** (all fields & sorted aux tags) |
| **`MultiQC v1.35`** | Parsed `samtools stats`, `flagstat`, and `idxstats` into `multiqc_general_stats.txt` and all `multiqc_samtools_*.txt` tables | **100% byte-identical** |
| **`bcftools`** (`mpileup \| call`) | Variant calling across `chr20` on `samx`-built BAM + `.bai` + `.fai` | **`9,733` variant sites byte-identical** |
| **`bedtools`** | `bamtobed` (`399,921` records) & `genomecov -bg` (`664,536` intervals) | **100% byte-identical** |
| **`deepTools`** (`bamCoverage`) | `bedGraph` coverage over `chr20:30M–32M` (`899` bins) from `samx` BAM + `.bai` | **100% byte-identical** |
| **`nf-core` & `Snakemake`** | `versions.yml` regex & `--version-only` parsing | Exact match (`1.25` / `1.25+htslib-1.25`) |

> **Note on C-linked libraries (`pysam`, `Rsamtools`):** Libraries that link `libhts` in-process do not shell out to the `samtools` CLI, so a `PATH` symlink won't speed them up directly (their file/index interoperability with `samx` is verified above; native Python bindings over `samx-core` are on the post-0.1.0 [backlog](BACKLOG.md)).

---

## What "Compatible" Means

`samtools 1.25` is the behavioral specification, quirks included. Every test case in `tests/cases/` runs `samtools 1.25` inside a pinned Docker container (`reference/`) and compares `samx` against it:

- **Text outputs:** SAM, `stats`, `mpileup`, `fastq`, `depth`, `coverage`, `flagstat`, `idxstats`, and other text outputs match **byte for byte**, along with exit codes and normalized stderr messages.
- **Binary & compressed outputs:** BAM, SAM.gz, FASTQ.gz, and FASTA.gz BGZF streams match **byte for byte after decompression** with or without `-@` (htslib's `0xff00` block layout and `libdeflate` 1.27.1; raw compressed bytes are also identical to `samtools 1.25` on large BAMs at levels 0, 1, and 6, while tiny blocks and `-l 9` compress slightly smaller than `libdeflate` 1.14). CRAM outputs match by decoded content and are cross-read back by `samtools 1.25`.
- **Coverage:** **8,768 / 8,768** cases pass across all 81 suites on Linux (with `samtools 1.25` `--cross-read` recorded as passing on 42 suites in `metrics/results/linux.json` — 15 `_xread` suites plus 27 other BAM-producing suites, while `view` and `view_core` are `not-run` in that record — and **907 / 907** in-scope flags covered) and Windows 11. On macOS (Apple Silicon & Intel), **8,484 / 8,484** cases pass across the 80 recorded suites (`mpileup` is excluded from `metrics/results/macos.json` because one case requires ~62 GB RAM on 48 GB machines). On Windows, the large test tier (12 GB BAM, 15 GB CRAM, GRCh38), pipes between `samx` processes, >4 GB BAMs, >260-character paths, CRLF text inputs, and duplicate-marking pipelines also match `samtools`.

The **14 approved deliberate differences** (`samx`'s own `@PG` line, clean errors where `samtools` crashes or hangs, unknown-length remote EOF protection, etc.; `#9` retired) are documented in [KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md).

---

## Platform Notes

### Windows
- Paths may use `\` or `/`, drive letters, spaces, non-ASCII characters, and >260 characters (no registry changes needed).
- `/dev/stdin`, `/dev/stdout`, `/dev/stderr`, and `/dev/null` work as on Linux, so command lines and file lists written for `samtools` work unchanged.
- `samx reheader -c CMD` runs `CMD` via a POSIX shell (`sh` on `PATH`, or Git for Windows' `sh` even when only `git` is on `PATH`).
- Pipe binary output (BAM, `-u`) through `cmd.exe` or PowerShell 7.4+. Windows PowerShell 5.1 re-encodes piped bytes as text and corrupts BAM; use `-o FILE` there.
- Text inputs with Windows line endings (CRLF) are read identically to Linux.

### macOS
- Native Apple Silicon (`arm64`) and Intel (`x86_64`) builds.
- `/dev/stdin` matches Linux reopening semantics: when stdin is a regular file, each open reads from the start, so commands opening stdin twice (`bedcov`, or `-b`/`-f` lists naming `/dev/stdin` twice) behave identically to Linux.
- Error messages match Linux (`No such file or directory`, etc.).

---

## Current Limitations

- **Remote I/O scope:** `http(s)://`, `s3://`, `gs://`, `htsget://` (including CLI region query translation), indexed remote BAM/SAM.gz/CRAM/FASTA slicing, and remote CRAM `REF_PATH` downloads (MD5-verified into `REF_CACHE`) are supported across alignment and reference commands. `ftp://` URLs and remote `@SQ UR:` downloads are not supported yet.
- **64-bit coordinates (`> 2^31 - 1` bp):** plain SAM streaming (`view` SAM→SAM, `depth`) handles positions above `2^31 - 1`, while BAM/CRAM encoding, indexed queries, and `samx sort` remain limited to 32-bit coordinates (BAM's binary format is 32-bit by spec).
- **`sort`:** minimiser clustering (`sort -M` / `-I` / `-K` / `-w` / `-H`) is not yet supported.
- **Deliberate differences:** see [KNOWN_DIFFERENCES.md](KNOWN_DIFFERENCES.md) for all 14 approved differences from `samtools 1.25`.

---

## Build and Verify

Standard Rust build and unit/integration tests:
```sh
cargo build --release
cargo test --workspace
```

To run the `samtools 1.25` conformance, cross-read, performance, and memory harness (requires `uv` and Docker):
```sh
docker build -t samx-reference:1.25 reference
uv run verify run                  # run all suites against committed expectations
uv run verify run --cross-read     # also verify samtools reads samx outputs
uv run verify perf view            # wall-time benchmark vs samtools
uv run verify mem                  # peak RSS comparison vs samtools
```

See [CONTRIBUTING.md](CONTRIBUTING.md) for formatting, linting, and third-party notice checks, and [SECURITY.md](SECURITY.md) for vulnerability reporting.

---

## License

Dual-licensed under **MIT OR Apache-2.0** ([LICENSE-MIT](LICENSE-MIT), [LICENSE-APACHE](LICENSE-APACHE)).

`samx` contains code ported from `samtools`, `htslib`, and `htscodecs` (MIT/Expat and Modified BSD, Genome Research Ltd.) and links Rust crates under their own licenses, including `noodles` (MIT). Full attributions are in [THIRD_PARTY_LICENSES.md](THIRD_PARTY_LICENSES.md), which is bundled in every release archive.

Test data under `tests/data/small/` comes from `samtools` and `htslib` (MIT/Expat and Modified BSD); see [tests/data/small/LICENSE.samtools](tests/data/small/LICENSE.samtools) and [tests/data/small/htslib/LICENSE.htslib](tests/data/small/htslib/LICENSE.htslib).
