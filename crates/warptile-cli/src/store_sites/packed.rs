//! Writes compressed blocks and their directory.

use std::borrow::Cow;

use rayon::prelude::*;
use warptile_core::wire::WireWriter;
use warptile_core::{CoreError, WindowId};

use super::{ENTRY_LEN, HEADER_LEN, MAX_BLOCK_BYTES, to_u32};
use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;

/// Uncompressed data of one window with `count` sites.
pub struct RawBlock {
    /// Window of the sites.
    pub window: WindowId,
    /// Number of sites.
    pub count: usize,
    /// Content before compression.
    pub raw: Vec<u8>,
}

/// Compresses `blocks` and writes them after a directory, as described for [`super`].
///
/// # Errors
/// Returns [`CoreError::Codec`] for blocks that do not ascend by window or
/// [`CoreError::IntegerOverflow`] if one is too large.
pub fn pack_blocks(magic: [u8; 8], blocks: &[RawBlock]) -> Result<Vec<u8>, CoreError> {
    if !blocks.is_sorted_by(|a, b| a.window < b.window) {
        return Err(CoreError::Codec(
            "alleles.wmeta sites must be sorted by position".to_owned(),
        ));
    }
    // The reader would refuse it.
    if blocks.iter().any(|block| block.raw.len() > MAX_BLOCK_BYTES) {
        return Err(CoreError::IntegerOverflow {
            context: "size of the data of one window",
        });
    }
    let packed: Vec<PackedBlock<'_>> = blocks
        .par_iter()
        .map(pack)
        .collect::<Result<_, CoreError>>()?;
    write_file(magic, &packed)
}

/// A block as it is in the file.
pub struct PackedBlock<'a> {
    pub(super) window: WindowId,
    pub(super) count: usize,
    pub(super) raw_len: usize,
    pub(super) crc32: u32,
    pub(super) bytes: Cow<'a, [u8]>,
}

impl PackedBlock<'static> {
    pub(super) fn borrowed(&self) -> PackedBlock<'_> {
        PackedBlock {
            bytes: Cow::Borrowed(&self.bytes),
            ..*self
        }
    }
}

pub(super) fn pack(block: &RawBlock) -> Result<PackedBlock<'static>, CoreError> {
    let bytes = zstd::bulk::compress(&block.raw, ALLELES_WMETA_ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("compress alleles.wmeta: {e}")))?;
    Ok(PackedBlock {
        window: block.window,
        count: block.count,
        raw_len: block.raw.len(),
        crc32: crc32(&bytes),
        bytes: bytes.into(),
    })
}

pub(super) fn write_file(magic: [u8; 8], blocks: &[PackedBlock<'_>]) -> Result<Vec<u8>, CoreError> {
    let mut directory = WireWriter::with_capacity(blocks.len().saturating_mul(ENTRY_LEN));
    for block in blocks {
        directory.write_u16(block.window.contig.0);
        directory.write_u32(block.window.window_idx);
        directory.write_u32(to_u32(block.count)?);
        directory.write_u32(to_u32(block.raw_len)?);
        directory.write_u32(to_u32(block.bytes.len())?);
        directory.write_u32(block.crc32);
    }
    let body: usize = blocks.iter().map(|block| block.bytes.len()).sum();
    let mut out = WireWriter::with_capacity(HEADER_LEN + directory.len() + body);
    out.write_raw(&magic);
    out.write_u32(to_u32(directory.len())?);
    out.write_u32(directory.crc32());
    out.write_raw(directory.as_slice());
    for block in blocks {
        out.write_raw(&block.bytes);
    }
    Ok(out.into_bytes())
}

fn crc32(bytes: &[u8]) -> u32 {
    let mut w = WireWriter::with_capacity(bytes.len());
    w.write_raw(bytes);
    w.crc32()
}
