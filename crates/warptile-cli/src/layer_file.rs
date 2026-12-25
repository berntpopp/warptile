//! Files that keep something beside the genotypes: a header, then one block per `64 kb` window.

use std::fs::File;
use std::io::{ErrorKind, Read as _};
use std::path::Path;

use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};

use crate::store_lock::atomic_write_bytes;
use crate::store_sites::{RawBlock, SiteFile, pack_blocks};

/// Longest header accepted, so that a corrupt length cannot demand unbounded memory.
const MAX_HEADER_BYTES: u32 = 1 << 30;

/// First bytes of the file and of its blocks.
#[derive(Clone, Copy)]
pub struct Magic {
    pub file: [u8; 8],
    pub blocks: [u8; 8],
}

/// Writes a file as a whole, replacing an older one, and returns its size.
///
/// # Errors
/// Returns encoding errors and [`CoreError::Storage`] on I/O errors.
pub fn write(
    path: &Path,
    magic: Magic,
    header: &[u8],
    blocks: &[RawBlock],
) -> Result<usize, CoreError> {
    let too_long = |_| CoreError::IntegerOverflow {
        context: "layer header length",
    };
    let mut out = WireWriter::new();
    out.write_raw(&magic.file);
    out.write_u32(u32::try_from(header.len()).map_err(too_long)?);
    let mut body = WireWriter::new();
    body.write_raw(header);
    out.write_u32(body.crc32());
    out.write_raw(header);
    out.write_raw(&pack_blocks(magic.blocks, blocks)?);
    atomic_write_bytes(path, out.as_slice())?;
    Ok(out.len())
}

/// Reads the header and the directory of the blocks; `None` if there is no such file.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and checksum or decoding errors.
pub fn open(path: &Path, magic: Magic) -> Result<Option<(Vec<u8>, SiteFile)>, CoreError> {
    let io_err = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut file = match File::open(path) {
        Ok(file) => file,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(io_err(e)),
    };
    let mut read = |len: u32| {
        let mut bytes = Vec::new();
        file.by_ref()
            .take(len.into())
            .read_to_end(&mut bytes)
            .map_err(io_err)?;
        Ok::<_, CoreError>(bytes)
    };
    let start = read(16)?;
    let mut cur = WireCursor::new(&start);
    cur.expect_magic(magic.file)?;
    let (len, crc) = (cur.read_u32()?, cur.read_u32()?);
    if len > MAX_HEADER_BYTES {
        return Err(CoreError::Codec("layer: header size".to_owned()));
    }
    let header = read(len)?;
    verify_crc32(&header, crc)?;
    let offset = 16_u64.saturating_add(len.into());
    let blocks = SiteFile::section(path, file, offset, magic.blocks)?
        .ok_or_else(|| CoreError::Codec(format!("{}: the blocks are missing", path.display())))?;
    Ok(Some((header, blocks)))
}
