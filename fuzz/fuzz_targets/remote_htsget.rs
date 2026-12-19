//! GA4GH htsget ticket JSON and `data:` URI decoder: must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::remote::fuzzing::fuzz_htsget(data);
});
