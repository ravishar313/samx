# Backlog (post-0.3.0)

Planned work and open ideas beyond `v0.3.0`:

- **Remaining remote I/O**: `ftp://` support and remote `@SQ UR:` downloads (`http(s)://`, `s3://`, `gs://`, `htsget://`, and remote `REF_PATH` shipped in `v0.3.0`).
- **`sort` enhancements**: minimiser clustering (`sort -M` / `-I` / `-K` / `-w` / `-H`) and references longer than 2^31 - 1 bp in `samx sort`.
- **`samx-core` library API**: clean up internal interfaces to support Python bindings (PyO3/maturin, `pysam`-like subset).
- **Upstream `noodles-*` patches**: contribute the local `vendor/noodles-*` fixes upstream so `samx` and `samx-core` can un-vendor them and publish cleanly to `crates.io`.
- **Additional package distribution**: finish upstream `bioconda` / `winget` reviews and submit `conda-forge`.
