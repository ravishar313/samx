//! Cross-read SIMD BAQ HMM vs scalar `Baq::realn`: must stay bit-for-bit identical and never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::pileup::baq::fuzz_simd_parity(data);
});
