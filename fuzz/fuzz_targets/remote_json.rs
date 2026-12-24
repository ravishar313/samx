//! RFC 8259 remote JSON and HTTP `Content-Range` parsers: must never panic.
#![no_main]

use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    samx_core::remote::fuzzing::fuzz_json(data);
});
