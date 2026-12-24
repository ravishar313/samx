mod data_series_encodings;
mod encoding;
mod preservation_map;
mod tag_encodings;

use std::io;

use self::{
    data_series_encodings::read_data_series_encodings,
    encoding::{read_byte_array_encoding, read_byte_encoding, read_integer_encoding},
    preservation_map::read_preservation_map,
    tag_encodings::read_tag_encodings,
};
use super::read_block_as_with_opts;
use crate::container::{CompressionHeader, block::ContentType};

/// samx patch: reads a compression header, honoring CRAM 2.x framing (`legacy`) and
/// `ignore_crc32` (`CRAM_OPT_IGNORE_MD5`).
pub fn read_compression_header_with_opts(
    src: &mut &[u8],
    legacy: bool,
    ignore_crc32: bool,
) -> io::Result<CompressionHeader> {
    let block = read_block_as_with_opts(src, ContentType::CompressionHeader, legacy, ignore_crc32)?;
    let buf = block.decode()?;
    read_compression_header_inner(&mut &buf[..])
}

fn read_compression_header_inner(src: &mut &[u8]) -> io::Result<CompressionHeader> {
    let preservation_map = read_preservation_map(src)?;
    let data_series_encodings = read_data_series_encodings(src)?;
    let tag_encodings = read_tag_encodings(src)?;

    Ok(CompressionHeader::new(
        preservation_map,
        data_series_encodings,
        tag_encodings,
    ))
}
