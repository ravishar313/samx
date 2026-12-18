//! Shared core for samx: input/output helpers, header (@PG) handling and
//! samtools-compatible conventions. Subcommand logic lives in the `samx` crate.

pub mod bamscan;
pub mod bgzf_out;
pub mod cram_md;
mod cram_ref;
pub mod cram_write;
/// The reference repository samx's CRAM readers use (`-T`, then htslib's `M5`/`UR` lookups).
pub use cram_ref::repository_for as cram_repository;
pub mod faidx;
pub mod fastq;
pub mod filter;
pub mod format;
pub mod header;
pub mod hrecs;
pub mod hts_log;
pub mod index;
pub mod io;
pub mod pg;
pub mod pileup;
pub mod raw;
pub mod rawbam;
pub mod region;
pub mod remote;
pub mod samfast;
pub mod samline;
pub mod sort;
pub mod stats;
pub mod threads;

/// Version reported in `@PG VN:` and `--version`.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");
