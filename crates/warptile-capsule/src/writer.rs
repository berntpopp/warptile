//! `.warp` v1 capsule writer.
//!
//! File layout: `64-byte header | metadata section | contig group sections (non-decreasing
//! ContigId, sequential chunk_ord per contig) | directory | 32-byte footer`. The directory
//! holds the metadata section locator followed by one [`crate::ContigDirectoryEntry`] per
//! contig chunk so readers can seek and open a single contig.

use std::collections::BTreeMap;
use std::ops::Range;

use warptile_core::{ContigId, CoreError, EnvelopeCryptor};

use crate::chunk::{self, SealedContigChunk, Sealing};
use crate::format::WarpCapsuleData;
use crate::merge;
use crate::shared_tags::SharedTags;

/// Compression level of rows that are read again during the same import.
const PASSING_ZSTD_LEVEL: i32 = 1;

/// Stateless writer producing immutable `.warp` v1 capsule bytes.
#[derive(Debug, Clone, Copy, Default)]
pub struct WarpCapsuleWriter;

impl WarpCapsuleWriter {
    /// Serializes `data` into `.warp` v1 bytes, encrypting every section and the contig directory
    /// when `cryptor` is set.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if counts/offsets exceed wire widths,
    /// [`CoreError::Codec`] on compression failure, or any [`EnvelopeCryptor`] error
    /// (e.g., [`CoreError::CryptoShredded`]).
    pub fn write(
        data: &WarpCapsuleData,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        let mut next_chunk_ord = BTreeMap::new();
        let chunks = chunk::seal_chunks_from_data(data, cryptor, false, &mut next_chunk_ord)?;
        chunk::stitch_chunks(data, chunks, cryptor, false)
    }

    /// Serializes `data` into unencrypted `.warp` v1 bytes with [`crate::MODE_FLAG_RAW_SECTIONS`]
    /// set (skipping per-section Zstd compression for outer `.blob` v2 shared-dictionary packing).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if counts/offsets exceed wire widths or
    /// [`CoreError::Codec`] if a section exceeds [`crate::MAX_SECTION_BYTES`].
    pub fn write_raw_sections(data: &WarpCapsuleData) -> Result<Vec<u8>, CoreError> {
        let mut next_chunk_ord = BTreeMap::new();
        let chunks = chunk::seal_chunks_from_data(data, None, true, &mut next_chunk_ord)?;
        chunk::stitch_chunks(data, chunks, None, true)
    }

    /// Serializes `data` using legacy contig-group v1 payloads for backward-compatibility testing
    /// and cross-version compression benchmarking.
    ///
    /// # Errors
    /// Same as [`Self::write`].
    pub fn write_legacy_v1(
        data: &WarpCapsuleData,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<u8>, CoreError> {
        let mut next_chunk_ord = BTreeMap::new();
        let chunks = chunk::seal_chunks_from_data_v1(data, cryptor, false, &mut next_chunk_ord)?;
        chunk::stitch_chunks(data, chunks, cryptor, false)
    }

    /// Serializes `data` with [`crate::MODE_FLAG_RAW_SECTIONS`] using legacy contig-group v1
    /// payloads for cross-version `.blob` v2 dictionary benchmarking.
    ///
    /// # Errors
    /// Same as [`Self::write_raw_sections`].
    pub fn write_raw_sections_legacy_v1(data: &WarpCapsuleData) -> Result<Vec<u8>, CoreError> {
        let mut next_chunk_ord = BTreeMap::new();
        let chunks = chunk::seal_chunks_from_data_v1(data, None, true, &mut next_chunk_ord)?;
        chunk::stitch_chunks(data, chunks, None, true)
    }

    /// Groups `data` by contig, encodes each group in `data.mode`, and seals it once into a
    /// [`SealedContigChunk`] without wrapping full capsule headers or footers.
    ///
    /// Advances `next_chunk_ord` for each contig emitted on success. When `raw_sections` is
    /// `true`, `cryptor` must be `None`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `raw_sections && cryptor.is_some()` or compression fails,
    /// [`CoreError::IntegerOverflow`] if a contig reaches `65_535` chunks or counts overflow wire
    /// widths, or any [`EnvelopeCryptor`] error.
    pub fn seal_chunks_from_data(
        data: &WarpCapsuleData,
        cryptor: Option<&dyn EnvelopeCryptor>,
        raw_sections: bool,
        next_chunk_ord: &mut BTreeMap<ContigId, u16>,
    ) -> Result<Vec<SealedContigChunk>, CoreError> {
        chunk::seal_chunks_from_data(data, cryptor, raw_sections, next_chunk_ord)
    }

    /// As [`Self::seal_chunks_from_data`] for the records `rows`, each with the tags in `shared`
    /// besides its own. The bytes are those for records that hold these tags themselves. A
    /// quantized capsule does not keep them. The intervals of `data` go with its first record.
    ///
    /// # Errors
    /// Those of [`Self::seal_chunks_from_data`], and [`CoreError::Codec`] if `rows` are not records of
    /// `data` or `shared` has neither one entry for each nor none at all.
    pub fn seal_chunks_with_tags(
        data: &WarpCapsuleData,
        rows: Range<usize>,
        shared: &[Option<SharedTags<'_>>],
        cryptor: Option<&dyn EnvelopeCryptor>,
        next_chunk_ord: &mut BTreeMap<ContigId, u16>,
    ) -> Result<Vec<SealedContigChunk>, CoreError> {
        let how = Sealing {
            rows: Some(rows),
            shared,
            ..Sealing::default()
        };
        chunk::seal_chunks_with(data, cryptor, how, next_chunk_ord)
    }

    /// As [`Self::seal_chunks_from_data`] without encryption, compressed fast instead of well. For
    /// rows that an import only sets aside in memory.
    ///
    /// # Errors
    /// Those of [`Self::seal_chunks_from_data`].
    pub fn seal_passing_chunks(
        data: &WarpCapsuleData,
        next_chunk_ord: &mut BTreeMap<ContigId, u16>,
    ) -> Result<Vec<SealedContigChunk>, CoreError> {
        let how = Sealing {
            zstd_level: PASSING_ZSTD_LEVEL,
            ..Sealing::default()
        };
        chunk::seal_chunks_with(data, None, how, next_chunk_ord)
    }

    /// Stitches pre-sealed [`SealedContigChunk`]s into a complete `.warp` v1 capsule using
    /// `template` for header/metadata fields (callset, subject, epoch, modality, mode, partition,
    /// header template digest, provenance) and summing record/ref-block/spanning/witness totals
    /// directly across `chunks`.
    ///
    /// Chunks are stably sorted by `(contig, chunk_ord)`, validated as contiguous `0..k` per
    /// contig, and written verbatim with zero decompression, recompression, or re-encryption.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if `raw_sections && cryptor.is_some()` or chunk ordinals are
    /// non-contiguous, [`CoreError::IntegerOverflow`] if counts/offsets/ordinals overflow wire
    /// widths, or any [`EnvelopeCryptor`] error.
    pub fn stitch_chunks(
        template: &WarpCapsuleData,
        chunks: Vec<SealedContigChunk>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        raw_sections: bool,
    ) -> Result<Vec<u8>, CoreError> {
        chunk::stitch_chunks(template, chunks, cryptor, raw_sections)
    }

    /// As [`Self::stitch_chunks`], but joins small consecutive chunks of a contig before. A capsule
    /// with a chunk for each of many windows gets much smaller by that.
    ///
    /// # Errors
    /// Those of [`Self::stitch_chunks`], and errors for damaged chunks.
    pub fn join_chunks(
        template: &WarpCapsuleData,
        mut chunks: Vec<SealedContigChunk>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        raw_sections: bool,
    ) -> Result<Vec<u8>, CoreError> {
        chunks.sort_by_key(|c| (c.contig, c.chunk_ord));
        let joined = merge::join_chunks(template, chunks, cryptor, raw_sections, false)?;
        chunk::stitch_chunks(template, joined, cryptor, raw_sections)
    }

    /// As [`Self::join_chunks`], except `chunks` were sealed as unencrypted raw sections
    /// (`cryptor = None`, `raw_sections = true`). Joined chunks are compressed and encrypted
    /// once with `(cryptor, raw_sections)` before stitching into the final `.warp` v1 capsule.
    ///
    /// # Errors
    /// Those of [`Self::join_chunks`].
    pub fn join_raw_chunks(
        template: &WarpCapsuleData,
        mut chunks: Vec<SealedContigChunk>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        raw_sections: bool,
    ) -> Result<Vec<u8>, CoreError> {
        chunks.sort_by_key(|c| (c.contig, c.chunk_ord));
        let joined = merge::join_chunks(template, chunks, cryptor, raw_sections, true)?;
        chunk::stitch_chunks(template, joined, cryptor, raw_sections)
    }

    /// As [`Self::join_raw_chunks`], except `chunks` are already in chronological order per contig
    /// and may share `chunk_ord = 0` across arbitrarily many spills (`> 65,535`, M-1).
    ///
    /// # Errors
    /// Those of [`Self::stitch_chunks`], and errors for damaged chunks.
    pub fn join_raw_chunks_in_order(
        template: &WarpCapsuleData,
        mut chunks: Vec<SealedContigChunk>,
        cryptor: Option<&dyn EnvelopeCryptor>,
        raw_sections: bool,
    ) -> Result<Vec<u8>, CoreError> {
        chunks.sort_by_key(|c| c.contig);
        let joined = merge::join_raw_chunks_in_order(template, chunks, cryptor, raw_sections)?;
        chunk::stitch_chunks(template, joined, cryptor, raw_sections)
    }
}
