pub(crate) mod block;
pub mod compression_header;
pub mod header;
pub mod slice;

use std::{
    io::{self, Read},
    iter,
};

use self::{
    block::read_block_as_with,
    header::read_header_with_eof,
};
pub use self::{
    compression_header::read_compression_header_with,
    slice::Slice,
    slice::read_slice_with,
};
use crate::container::{CompressionHeader, Header, block::ContentType};

/// A CRAM container.
#[derive(Default)]
pub struct Container {
    pub(crate) header: Header,
    pub(crate) src: Vec<u8>,
    /// samx patch: CRAM 2.x framing (no CRC32s, ITF8 record counters), from the file version.
    pub(crate) legacy: bool,
}

impl Container {
    /// Returns the header.
    pub fn header(&self) -> &Header {
        &self.header
    }

    /// Returns the compression header.
    pub fn compression_header(&self) -> io::Result<CompressionHeader> {
        let end = self
            .header
            .landmarks
            .first()
            .copied()
            .unwrap_or(self.src.len());

        // samx patch: a landmark past the container body is an error (htslib), not a panic.
        let mut src = self.src.get(..end).ok_or_else(invalid_landmark)?;

        read_compression_header_with(&mut src, self.legacy)
    }

    /// Returns the iterator over slices.
    pub fn slices(&self) -> impl Iterator<Item = io::Result<Slice<'_>>> + '_ {
        let landmarks = &self.header.landmarks;
        let mut i = 0;

        iter::from_fn(move || {
            if i < landmarks.len() {
                let start = landmarks[i];
                i += 1;
                let end = landmarks.get(i).copied().unwrap_or(self.src.len());
                // samx patch: landmarks out of order or past the body are an error, not a panic.
                Some(
                    self.src
                        .get(start..end)
                        .ok_or_else(invalid_landmark)
                        .and_then(|mut src| read_slice_with(&mut src, self.legacy)),
                )
            } else {
                None
            }
        })
    }
}

fn invalid_landmark() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "invalid container landmark")
}

/// Reads a container (samx patch: of a CRAM 2.x file when `legacy`).
pub fn read_container_with<R>(
    reader: &mut R,
    container: &mut Container,
    legacy: bool,
) -> io::Result<usize>
where
    R: Read,
{
    container.legacy = legacy;
    let (len, is_eof) = read_header_with_eof(reader, &mut container.header, legacy)?;
    // samx patch: grow with the bytes actually read, so a short file that declares a
    // huge container length can't force a huge allocation. Also read and validate the EOF
    // container body (length + compression header block CRC32) so a truncated or damaged
    // EOF container is rejected.
    container.src.clear();
    let n = reader.take(len as u64).read_to_end(&mut container.src)?;
    if n != len {
        return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
    }
    if is_eof {
        let mut src = &container.src[..];
        read_block_as_with(&mut src, ContentType::CompressionHeader, legacy)?;
        return Ok(0);
    }
    Ok(len)
}
