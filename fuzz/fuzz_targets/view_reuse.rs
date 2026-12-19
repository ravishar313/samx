//! `view --output-fmt-option reuse-blocks=1` block scanner/copier: must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx::cmd::view::fuzzing::fuzz_reuse_blocks(data);
});
