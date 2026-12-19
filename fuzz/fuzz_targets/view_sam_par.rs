//! Parallel SAM formatting (`sam_par`) and AVX2/NEON 4-bit SEQ/QUAL expansion vs scalar:
//! must match byte-for-byte and never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::raw::sam::fuzz_seq_qual(data);
    samx::cmd::view::fuzzing::fuzz_sam_par(data);
});
