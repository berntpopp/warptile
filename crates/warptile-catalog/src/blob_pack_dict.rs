//! Shared trained Zstd dictionary `.blob` pack v2 codec, encryption auto-bypass, and pack-dict
//! cache.
//!
//! Layout of a v2 dictionary-compressed `.blob` pack (little-endian):
//!
//! | Offset | Size | Field |
//! | --- | --- | --- |
//! | `0` | `8` | [`MAGIC_BLOB_PACK_V2`] (`WPBL\x02\x00\x00\x00`) |
//! | `8` | `8` | `pack_id` (`BlobPackId`) |
//! | `16` | `4` | `capsule_count` (`<= 64`) |
//! | `20` | `4` | CRC32 of the fixed `64 x 24` slot table |
//! | `24` | `1536` | fixed slot table `(callset_id: u64, offset: u64, length: u32, crc32: u32)` |
//! | `1560` | `4` | `dict_len` (`<= MAX_BLOB_DICT_BYTES`) |
//! | `1564` | `4` | `dict_crc32` (IEEE CRC32 of dictionary bytes) |
//! | `1568` | `dict_len` | shared Zstd dictionary: trained, or for large packs excerpts of its capsules |
//! | `1568 + dict_len` | ... | per-slot `[raw_len: u32 LE][zstd_dict_compressed_bytes]` |
//!
//! Because every capsule slot is compressed independently against the pack's shared dictionary,
//! random 1-capsule reads decompress only the single requested slot.

use std::collections::BTreeMap;
use std::io::Read as _;
use std::ops::Range;
use std::sync::{Arc, RwLock};

use bytes::Bytes;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _};
use rayon::prelude::*;
use warptile_capsule::format::{MODE_FLAG_ENCRYPTED, MODE_FLAG_RAW_SECTIONS};
use warptile_core::wire::{MAGIC_WARP_V1, MAGIC_WARPENC_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{BlobPackId, ByteLen, ByteOffset, CAPSULES_PER_BLOB_PACK, CoreError};

use super::{
    BLOB_DATA_START, BLOB_SLOT_ENTRY_LEN, BLOB_SLOT_TABLE_LEN, BlobPackDescriptor, BlobSlotEntry,
    SealedBlobPack,
};
use crate::frame::{len_u32, len_u64, store_err, to_usize};

/// Magic header for `.blob` v2 dictionary-compressed capsule packs.
pub const MAGIC_BLOB_PACK_V2: [u8; 8] = *b"WPBL\x02\x00\x00\x00";
/// Minimum number of capsules in a pack before dictionary training is attempted.
pub const MIN_DICT_PACK_CAPSULES: usize = 8;
/// Target Zstd dictionary size (`32 KiB`) trained per plaintext `.blob` pack.
pub const BLOB_DICT_TARGET_BYTES: usize = 32 * 1024;
/// Capsules of a pack that a thread compresses at least.
const SLOTS_PER_THREAD: usize = 8;
/// Minimum Zstd dictionary size (`1 KiB`) requested when packing smaller capsule batches.
const BLOB_DICT_MIN_BYTES: usize = 1024;
/// Fixed dictionary header length (`dict_len: u32` + `dict_crc32: u32`).
pub const BLOB_DICT_HEADER_LEN: usize = 8;
/// Hard upper bound (`1 MiB`) on a stored `.blob` pack Zstd dictionary.
pub const MAX_BLOB_DICT_BYTES: u64 = 1024 * 1024;
/// Hard upper bound (`256 MiB`) on a single decompressed `.warp` capsule payload.
pub const MAX_CAPSULE_BYTES: u64 = 256 * 1024 * 1024;

const DICT_ZSTD_LEVEL: i32 = 3;
/// Size of the capsules of a pack up to which a dictionary is trained. Training takes about ten
/// times as long as the compression and hardly runs in parallel, because it needs the cache of a
/// whole core. For larger packs, two excerpts serve nearly as well.
const MAX_TRAIN_TOTAL_BYTES: usize = 1024 * 1024;
/// Bytes of each of the two excerpts.
const EXCERPT_BYTES: usize = 64 * 1024;
/// First bytes of a trained dictionary (`ZSTD_MAGIC_DICTIONARY`). Any other is used as plain content.
const TRAINED_DICT_MAGIC: [u8; 4] = [0x37, 0xA4, 0x30, 0xEC];
const INIT_DECOMPRESS_CAP_MAX: usize = 64 * 1024;
const WARP_MODE_FLAGS_OFFSET: usize = 27;

/// Returns `true` if `bytes` is a `WARPENC1` AEAD envelope or an encrypted `.warp` v1 capsule.
///
/// High-entropy encrypted ciphertexts cannot benefit from dictionary compression and automatically
/// bypass training to avoid wasted CPU.
#[must_use]
pub fn is_encrypted_warp_capsule(bytes: &[u8]) -> bool {
    if bytes.starts_with(&MAGIC_WARPENC_V1) {
        return true;
    }
    if bytes.starts_with(&MAGIC_WARP_V1)
        && let Some(&mode_flags) = bytes.get(WARP_MODE_FLAGS_OFFSET)
    {
        return (mode_flags & MODE_FLAG_ENCRYPTED) != 0;
    }
    false
}

/// Returns `true` if `bytes` is a `.warp` v1 capsule whose sections are already individually
/// Zstd-compressed (`MODE_FLAG_RAW_SECTIONS` is clear).
///
/// Running outer `.blob` v2 Zstd dictionary training over already-Zstd payloads wastes CPU with
/// zero compression gain and automatically bypasses training.
#[must_use]
pub fn is_already_zstd_warp_capsule(bytes: &[u8]) -> bool {
    if bytes.starts_with(&MAGIC_WARP_V1)
        && let Some(&mode_flags) = bytes.get(WARP_MODE_FLAGS_OFFSET)
    {
        return (mode_flags & MODE_FLAG_RAW_SECTIONS) == 0;
    }
    false
}

/// Attempts to build a v2 dictionary-compressed `.blob` pack from plaintext raw-section capsules.
///
/// Returns `Ok(None)` when the pack has fewer than [`MIN_DICT_PACK_CAPSULES`] capsules, contains
/// any encrypted or already-Zstd-compressed `.warp` capsule, dictionary training fails, or
/// dictionary packing does not save at least 5% relative to raw payload bytes
/// (`dict_header + dict + compressed_slots < raw_total * 95 / 100`).
pub(crate) fn try_build_dict_pack(
    pack_id: BlobPackId,
    entries: &[BlobSlotEntry],
    slices: &[&[u8]],
    raw_total_bytes: usize,
    object_key: &str,
) -> Result<Option<SealedBlobPack>, CoreError> {
    if slices.len() < MIN_DICT_PACK_CAPSULES
        || raw_total_bytes == 0
        || slices
            .iter()
            .any(|s| is_encrypted_warp_capsule(s) || is_already_zstd_warp_capsule(s))
    {
        return Ok(None);
    }

    let Some(dict) = make_dict(slices, raw_total_bytes) else {
        return Ok(None);
    };
    if dict.is_empty() || u64::try_from(dict.len()).unwrap_or(u64::MAX) > MAX_BLOB_DICT_BYTES {
        return Ok(None);
    }

    // Capsules of a large file are long enough to compress them at the same time.
    let compressed: Result<Vec<Option<Vec<u8>>>, CoreError> = slices
        .par_iter()
        .with_min_len(SLOTS_PER_THREAD)
        .map_init(
            || zstd::bulk::Compressor::with_dictionary(DICT_ZSTD_LEVEL, &dict).ok(),
            |compressor, plain| {
                let raw_len = len_u32(plain.len(), "capsule raw length")?;
                let packed = compressor.as_mut().and_then(|c| c.compress(plain).ok());
                Ok(packed.map(|packed| [raw_len.to_le_bytes().as_slice(), &packed].concat()))
            },
        )
        .collect();
    let Some(compressed_slots) = compressed?.into_iter().collect::<Option<Vec<_>>>() else {
        return Ok(None);
    };
    let compressed_slots_total: usize = compressed_slots.iter().map(Vec::len).sum();

    let v2_total = u128::try_from(BLOB_DICT_HEADER_LEN)
        .unwrap_or(u128::MAX)
        .saturating_add(u128::try_from(dict.len()).unwrap_or(u128::MAX))
        .saturating_add(u128::try_from(compressed_slots_total).unwrap_or(u128::MAX));
    let savings_threshold = u128::try_from(raw_total_bytes)
        .unwrap_or(0)
        .saturating_mul(95)
        / 100;
    if v2_total >= savings_threshold {
        return Ok(None);
    }

    encode_v2_pack(
        pack_id,
        entries,
        &dict,
        &compressed_slots,
        compressed_slots_total,
        object_key,
    )
    .map(Some)
}

fn encode_v2_pack(
    pack_id: BlobPackId,
    entries: &[BlobSlotEntry],
    dict: &[u8],
    compressed_slots: &[Vec<u8>],
    compressed_slots_total: usize,
    object_key: &str,
) -> Result<SealedBlobPack, CoreError> {
    let dict_len_u32 = len_u32(dict.len(), "blob dict length")?;
    let dict_crc32 = crc32fast::hash(dict);
    let mut cursor_offset = len_u64(
        BLOB_DATA_START
            .saturating_add(BLOB_DICT_HEADER_LEN)
            .saturating_add(dict.len()),
        "blob v2 data start",
    )?;

    let mut v2_entries = Vec::with_capacity(entries.len());
    for (entry, slot_payload) in entries.iter().zip(compressed_slots.iter()) {
        let slot_len = len_u32(slot_payload.len(), "compressed slot length")?;
        v2_entries.push(BlobSlotEntry {
            callset_id: entry.callset_id,
            offset: ByteOffset(cursor_offset),
            length: ByteLen(slot_len),
            crc32: crc32fast::hash(slot_payload),
        });
        cursor_offset =
            cursor_offset
                .checked_add(u64::from(slot_len))
                .ok_or(CoreError::IntegerOverflow {
                    context: "blob v2 slot offset",
                })?;
    }

    let mut table = WireWriter::with_capacity(BLOB_SLOT_TABLE_LEN);
    for idx in 0..usize::from(CAPSULES_PER_BLOB_PACK) {
        match v2_entries.get(idx) {
            Some(e) => {
                table.write_u64(e.callset_id.0);
                table.write_u64(e.offset.0);
                table.write_u32(e.length.0);
                table.write_u32(e.crc32);
            }
            None => table.write_raw(&[0_u8; BLOB_SLOT_ENTRY_LEN]),
        }
    }

    let total_cap = BLOB_DATA_START
        .saturating_add(BLOB_DICT_HEADER_LEN)
        .saturating_add(dict.len())
        .saturating_add(compressed_slots_total);
    let mut w = WireWriter::with_capacity(total_cap);
    w.write_raw(&MAGIC_BLOB_PACK_V2);
    w.write_u64(pack_id.0);
    w.write_u32(len_u32(v2_entries.len(), "capsule count")?);
    w.write_u32(table.crc32());
    w.write_raw(table.as_slice());
    w.write_u32(dict_len_u32);
    w.write_u32(dict_crc32);
    w.write_raw(dict);
    for slot_payload in compressed_slots {
        w.write_raw(slot_payload);
    }
    let bytes = w.into_bytes();
    Ok(SealedBlobPack {
        descriptor: BlobPackDescriptor {
            pack_id,
            object_key: object_key.to_owned(),
            byte_len: len_u64(bytes.len(), "pack length")?,
            slots: v2_entries,
        },
        bytes,
    })
}

/// A dictionary for `slices`, from nothing but them: a pack without a subject must not have parts of
/// their data.
fn make_dict(slices: &[&[u8]], raw_total_bytes: usize) -> Option<Vec<u8>> {
    if raw_total_bytes <= MAX_TRAIN_TOTAL_BYTES {
        let target = (raw_total_bytes / 10).clamp(BLOB_DICT_MIN_BYTES, BLOB_DICT_TARGET_BYTES);
        return zstd::dict::from_samples(slices, target).ok();
    }
    let excerpt = |s: &&[u8]| s.get(..EXCERPT_BYTES).unwrap_or(s).to_vec();
    let of_two = [slices.first()?, slices.get(slices.len() / 2)?].map(excerpt);
    let dict = of_two.concat();
    (!dict.starts_with(&TRAINED_DICT_MAGIC)).then_some(dict)
}

/// Validates and extracts the dictionary bytes from a full v2 `.blob` pack byte buffer.
pub(crate) fn parse_dict_block(
    pack_bytes: &[u8],
    first_slot_offset: Option<u64>,
) -> Result<&[u8], CoreError> {
    let region = pack_bytes
        .get(BLOB_DATA_START..)
        .ok_or(CoreError::WireEof {
            needed: BLOB_DATA_START.saturating_add(BLOB_DICT_HEADER_LEN),
            remaining: pack_bytes.len(),
        })?;
    parse_dict_block_slice(region, first_slot_offset)
}

/// Validates and extracts the dictionary bytes from the slice beginning at [`BLOB_DATA_START`].
pub(crate) fn parse_dict_block_slice(
    dict_region: &[u8],
    first_slot_offset: Option<u64>,
) -> Result<&[u8], CoreError> {
    let mut cur = WireCursor::new(dict_region);
    let dict_len = cur.read_u32()?;
    let dict_crc32 = cur.read_u32()?;
    if u64::from(dict_len) > MAX_BLOB_DICT_BYTES {
        return Err(CoreError::Codec(format!(
            "blob pack dictionary length {dict_len} exceeds limit {MAX_BLOB_DICT_BYTES}"
        )));
    }
    if let Some(slot0_off) = first_slot_offset {
        let expected_off = len_u64(BLOB_DATA_START, "blob data start")?
            .saturating_add(len_u64(BLOB_DICT_HEADER_LEN, "dict header len")?)
            .saturating_add(u64::from(dict_len));
        if slot0_off != expected_off {
            return Err(CoreError::Codec(format!(
                "blob v2 slot 0 offset {slot0_off} mismatches dictionary end {expected_off}"
            )));
        }
    }
    let dict_usize = to_usize(u64::from(dict_len), "blob dict length")?;
    let dict_bytes = cur.read_slice(dict_usize)?;
    verify_crc32(dict_bytes, dict_crc32)?;
    Ok(dict_bytes)
}

/// Returns the byte range of the v2 dictionary block (`BLOB_DATA_START..slot0.offset`), or `None`
/// for a standard v1 pack where slot 0 begins directly at `BLOB_DATA_START`.
pub(crate) fn dict_block_range(slots: &[BlobSlotEntry]) -> Result<Option<Range<u64>>, CoreError> {
    let Some(first) = slots.first() else {
        return Ok(None);
    };
    let data_start = len_u64(BLOB_DATA_START, "blob data start")?;
    if first.offset.0 == data_start {
        return Ok(None);
    }
    let min_v2_offset = data_start.saturating_add(len_u64(BLOB_DICT_HEADER_LEN, "dict header")?);
    if first.offset.0 < min_v2_offset {
        return Err(CoreError::Codec(format!(
            "blob slot 0 offset {} lies inside dictionary header",
            first.offset.0
        )));
    }
    let dict_len = first.offset.0.saturating_sub(min_v2_offset);
    if dict_len > MAX_BLOB_DICT_BYTES {
        return Err(CoreError::Codec(format!(
            "blob dictionary length {dict_len} exceeds limit {MAX_BLOB_DICT_BYTES}"
        )));
    }
    Ok(Some(data_start..first.offset.0))
}

/// Decompresses a single v2 dictionary-compressed slot payload bounded by [`MAX_CAPSULE_BYTES`].
pub(crate) fn decompress_slot_with_dict(
    stored_slot: &[u8],
    dict: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let mut cur = WireCursor::new(stored_slot);
    let raw_len = cur.read_u32()?;
    let raw_len_u64 = u64::from(raw_len);
    if raw_len_u64 > MAX_CAPSULE_BYTES {
        return Err(CoreError::Codec(format!(
            "blob capsule declared raw length {raw_len_u64} exceeds limit {MAX_CAPSULE_BYTES}"
        )));
    }
    let expected_usize = to_usize(raw_len_u64, "blob capsule raw length")?;
    let compressed = cur.read_slice(cur.remaining())?;
    let init_cap = compressed
        .len()
        .saturating_mul(4)
        .min(INIT_DECOMPRESS_CAP_MAX)
        .min(expected_usize);
    let decoder = zstd::stream::read::Decoder::with_dictionary(compressed, dict).map_err(|e| {
        CoreError::Codec(format!("blob capsule zstd dict decoder init failed: {e}"))
    })?;
    let take_limit = raw_len_u64.min(MAX_CAPSULE_BYTES).saturating_add(1);
    let mut bounded = decoder.take(take_limit);
    let mut out = Vec::with_capacity(init_cap);
    bounded
        .read_to_end(&mut out)
        .map_err(|e| CoreError::Codec(format!("blob capsule zstd dict decompress failed: {e}")))?;
    if u64::try_from(out.len()).unwrap_or(u64::MAX) > MAX_CAPSULE_BYTES {
        return Err(CoreError::Codec(format!(
            "blob capsule decompressed payload exceeded limit {MAX_CAPSULE_BYTES}"
        )));
    }
    if out.len() != expected_usize {
        return Err(CoreError::Codec(format!(
            "blob capsule length mismatch: expected {expected_usize}, got {}",
            out.len()
        )));
    }
    Ok(out)
}

/// Thread-safe in-memory cache of verified v2 pack dictionaries keyed by [`BlobPackId`].
#[derive(Debug, Clone, Default)]
pub(crate) struct PackDictCache {
    entries: Arc<RwLock<BTreeMap<BlobPackId, Arc<[u8]>>>>,
}

impl PackDictCache {
    pub(crate) fn get(&self, pack_id: BlobPackId) -> Option<Arc<[u8]>> {
        self.entries
            .read()
            .ok()
            .and_then(|guard| guard.get(&pack_id).cloned())
    }

    pub(crate) fn remove(&self, pack_id: BlobPackId) {
        if let Ok(mut guard) = self.entries.write() {
            guard.remove(&pack_id);
        }
    }

    pub(crate) fn insert(&self, pack_id: BlobPackId, dict: Arc<[u8]>) {
        if let Ok(mut guard) = self.entries.write() {
            guard.insert(pack_id, dict);
        }
    }
}

/// Fetches a single capsule slot via `get_range`, verifies its CRC32, and transparently
/// decompresses it with the pack's shared dictionary if the pack uses `.blob` v2 format.
pub(crate) async fn fetch_verified_slot(
    store: &Arc<dyn ObjectStore>,
    dict_cache: &PackDictCache,
    key: &str,
    pack_id: BlobPackId,
    slots: &[BlobSlotEntry],
    entry: &BlobSlotEntry,
    use_cache: bool,
) -> Result<Bytes, CoreError> {
    let bytes = store
        .get_range(&Path::from(key), entry.byte_range()?)
        .await
        .map_err(|e| store_err(&e))?;
    entry.verify(&bytes)?;
    let Some(dict_range) = dict_block_range(slots)? else {
        return Ok(bytes);
    };
    let dict = if use_cache && let Some(cached) = dict_cache.get(pack_id) {
        cached
    } else {
        let slot0_offset = dict_range.end;
        let region = store
            .get_range(&Path::from(key), dict_range)
            .await
            .map_err(|e| store_err(&e))?;
        let dict_slice = parse_dict_block_slice(&region, Some(slot0_offset))?;
        let loaded: Arc<[u8]> = Arc::from(dict_slice);
        if use_cache {
            dict_cache.insert(pack_id, Arc::clone(&loaded));
        }
        loaded
    };
    let plain = decompress_slot_with_dict(&bytes, &dict)?;
    Ok(Bytes::from(plain))
}
