use std::io::{self, Read};

use flate2::CrcReader;

use crate::{
    container::block::{CompressionMethod, ContentType},
    io::reader::num::{read_itf8, read_itf8_as, read_u8, read_u32_le},
};

pub(super) fn read_block<R>(reader: &mut R, legacy: bool) -> io::Result<Box<dyn Read + '_>>
where
    R: Read,
{
    // samx patch: verify the header block CRC32 (CRAM 3.x+) and full gzip CRC32/ISIZE trailer
    // instead of skipping the block CRC32.
    let mut crc_reader = CrcReader::new(reader);

    let compression_method = read_compression_method(&mut crc_reader)?;

    let content_type = read_content_type(&mut crc_reader)?;
    validate_content_type(content_type)?;

    let _content_type_id = read_itf8(&mut crc_reader)?;
    let compressed_size: usize = read_itf8_as(&mut crc_reader)?;
    let uncompressed_size: usize = read_itf8_as(&mut crc_reader)?;

    let mut data = Vec::new();
    let n = crc_reader
        .by_ref()
        .take(compressed_size as u64)
        .read_to_end(&mut data)?;
    if n != compressed_size {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }

    if !legacy {
        let actual_crc32 = crc_reader.crc().sum();
        let expected_crc32 = read_u32_le(crc_reader.into_inner())?;
        if actual_crc32 != expected_crc32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "header block checksum mismatch: expected {expected_crc32:08x}, got {actual_crc32:08x}"
                ),
            ));
        }
    }

    let decoded = if uncompressed_size == 0 {
        Vec::new()
    } else {
        match compression_method {
            CompressionMethod::None => {
                if compressed_size != uncompressed_size {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid raw header block size",
                    ));
                }
                data
            }
            CompressionMethod::Gzip => {
                if uncompressed_size > data.len().saturating_mul(1032).saturating_add(1024) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "invalid header block uncompressed size",
                    ));
                }
                let mut dst = vec![0; uncompressed_size];
                crate::codecs::gzip::decode(&data, &mut dst)?;
                dst
            }
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "invalid block compression method: expected {:?} or {:?}, got {:?}",
                        CompressionMethod::None,
                        CompressionMethod::Gzip,
                        compression_method,
                    ),
                ));
            }
        }
    };

    Ok(Box::new(io::Cursor::new(decoded)))
}

pub fn read_compression_method<R>(reader: &mut R) -> io::Result<CompressionMethod>
where
    R: Read,
{
    use crate::io::reader::container::block::compression_method;

    read_u8(reader).and_then(compression_method::decode)
}

pub fn read_content_type<R>(reader: &mut R) -> io::Result<ContentType>
where
    R: Read,
{
    use crate::io::reader::container::block::content_type;

    read_u8(reader).and_then(content_type::decode)
}

fn validate_content_type(actual: ContentType) -> io::Result<()> {
    const EXPECTED: ContentType = ContentType::FileHeader;

    if actual == EXPECTED {
        Ok(())
    } else {
        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid block content type: expected {EXPECTED:?}, got {actual:?}"),
        ))
    }
}
