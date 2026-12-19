use std::io;

use flate2::Compression;

#[cfg(feature = "libdeflate")]
pub fn decode(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    use libdeflater::Decompressor;

    let mut decoder = Decompressor::new();

    decoder
        .gzip_decompress(src, dst)
        .map(|_| ())
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))
}

#[cfg(not(feature = "libdeflate"))]
pub fn decode(src: &[u8], dst: &mut [u8]) -> io::Result<()> {
    use std::io::Read;

    use flate2::bufread::GzDecoder;

    // samx patch: libdeflate first (what htslib uses; several times faster than zlib-rs). Any
    // failure falls back to flate2, so the accepted inputs and errors stay the same.
    if libdeflate_gzip(src, dst) {
        return Ok(());
    }

    let mut decoder = GzDecoder::new(src);
    decoder.read_exact(dst)?;
    // samx patch: read past `dst` so flate2 consumes and verifies the gzip CRC32 + ISIZE trailer
    // and rejects trailing uncompressed data.
    let mut extra = [0u8; 1];
    if decoder.read(&mut extra)? != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "trailing data in gzip block",
        ));
    }
    Ok(())
}

/// One gzip member of exactly `dst.len()` bytes, decompressed with libdeflate.
#[cfg(not(feature = "libdeflate"))]
fn libdeflate_gzip(src: &[u8], dst: &mut [u8]) -> bool {
    use libdeflate_sys as sys;

    struct Decompressor(*mut sys::libdeflate_decompressor);

    impl Drop for Decompressor {
        fn drop(&mut self) {
            // SAFETY: allocated by libdeflate_alloc_decompressor, freed once.
            unsafe { sys::libdeflate_free_decompressor(self.0) }
        }
    }

    thread_local! {
        // SAFETY: plain allocation; null is checked before use.
        static DECOMPRESSOR: Decompressor =
            Decompressor(unsafe { sys::libdeflate_alloc_decompressor() });
    }

    DECOMPRESSOR.with(|d| {
        if d.0.is_null() {
            return false;
        }
        // SAFETY: the pointers and lengths describe live slices; libdeflate writes at most
        // `dst.len()` bytes. A null `actual_out_nbytes_ret` requires the output to fill `dst`.
        let r = unsafe {
            sys::libdeflate_gzip_decompress(
                d.0,
                src.as_ptr().cast(),
                src.len(),
                dst.as_mut_ptr().cast(),
                dst.len(),
                std::ptr::null_mut(),
            )
        };
        r == sys::libdeflate_result_LIBDEFLATE_SUCCESS
    })
}

#[cfg(feature = "libdeflate")]
pub fn encode(compression_level: Compression, src: &[u8]) -> io::Result<Vec<u8>> {
    use libdeflater::{CompressionLvl, Compressor};

    let lvl = i32::try_from(compression_level.level())
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))
        .and_then(|n| {
            CompressionLvl::new(n).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "invalid libdeflate compression level",
                )
            })
        })?;

    let mut encoder = Compressor::new(lvl);

    let max_len = encoder.gzip_compress_bound(src.len());
    let mut dst = vec![0; max_len];

    let len = encoder
        .gzip_compress(src, &mut dst)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;

    dst.resize(len, 0);

    Ok(dst)
}

#[cfg(not(feature = "libdeflate"))]
pub fn encode(compression_level: Compression, src: &[u8]) -> io::Result<Vec<u8>> {
    use std::io::Write;

    use flate2::write::GzEncoder;

    let mut encoder = GzEncoder::new(Vec::new(), compression_level);
    encoder.write_all(src)?;
    encoder.finish()
}
