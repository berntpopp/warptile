//! `.blob` pack containers packing up to 64 immutable `.warp` capsules for single-IOP reads.
//!
//! Layout (little-endian):
//!
//! | Offset | Size | Field |
//! | --- | --- | --- |
//! | `0` | `8` | `MAGIC_BLOB_PACK_V1` |
//! | `8` | `8` | `pack_id` (`BlobPackId`) |
//! | `16` | `4` | `capsule_count` (`<= 64`) |
//! | `20` | `4` | CRC32 of the fixed slot table |
//! | `24` | `64 x 24` | slot table `(callset_id: u64, offset: u64, length: u32, crc32: u32)` |
//! | `1560` | ... | concatenated capsule payloads |
//!
//! Unused slot-table entries are zero-filled. Offsets are absolute within the pack object so a
//! capsule is fetched with exactly one `object_store` `get_range` once the slot table is cached.

use std::ops::Range;

use serde::{Deserialize, Serialize};
use warptile_core::wire::{MAGIC_BLOB_PACK_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    BlobPackId, ByteLen, ByteOffset, CAPSULES_PER_BLOB_PACK, CallsetId, CoreError, PackSlot,
};

use crate::frame::{len_u32, len_u64, to_usize};

pub use crate::blob_pack_manager::BlobPackManager;

/// Fixed header length preceding the slot table.
pub const BLOB_PACK_HEADER_LEN: usize = 24;
/// Serialized length of one slot-table entry.
pub const BLOB_SLOT_ENTRY_LEN: usize = 24;
/// Serialized length of the fixed 64-entry slot table.
pub const BLOB_SLOT_TABLE_LEN: usize = BLOB_SLOT_ENTRY_LEN * CAPSULES_PER_BLOB_PACK as usize;
/// Absolute byte offset of the first capsule payload.
pub const BLOB_DATA_START: usize = BLOB_PACK_HEADER_LEN + BLOB_SLOT_TABLE_LEN;

/// One slot-table entry describing a packed capsule.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct BlobSlotEntry {
    /// Immutable callset identifier stored in the slot.
    pub callset_id: CallsetId,
    /// Absolute byte offset of the capsule within the pack object.
    pub offset: ByteOffset,
    /// Capsule length in bytes.
    pub length: ByteLen,
    /// IEEE CRC32 of the capsule bytes.
    pub crc32: u32,
}

impl BlobSlotEntry {
    /// Half-open byte range of this capsule within the pack object.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if `offset + length` overflows `u64`.
    pub fn byte_range(&self) -> Result<Range<u64>, CoreError> {
        let end = self.offset.0.checked_add(u64::from(self.length.0)).ok_or(
            CoreError::IntegerOverflow {
                context: "blob slot byte range",
            },
        )?;
        Ok(self.offset.0..end)
    }

    /// Verifies `bytes` against the stored length and CRC32.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on length mismatch or [`CoreError::ChecksumMismatch`].
    pub fn verify(&self, bytes: &[u8]) -> Result<(), CoreError> {
        if len_u64(bytes.len(), "capsule length")? != u64::from(self.length.0) {
            return Err(CoreError::Codec(format!(
                "capsule for callset {} has length {}, expected {}",
                self.callset_id.0,
                bytes.len(),
                self.length.0
            )));
        }
        verify_crc32(bytes, self.crc32)
    }
}

/// Location of one capsule: `(BlobPackId, PackSlot)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct CapsuleLocation {
    /// Containing pack.
    pub pack: BlobPackId,
    /// Slot within the pack.
    pub slot: PackSlot,
}

/// Manifest directory entry for a sealed `.blob` pack.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BlobPackDescriptor {
    /// Pack identifier.
    pub pack_id: BlobPackId,
    /// Object-store key of the sealed pack.
    pub object_key: String,
    /// Total pack object length in bytes.
    pub byte_len: u64,
    /// Occupied slot entries in slot order.
    pub slots: Vec<BlobSlotEntry>,
}

impl BlobPackDescriptor {
    /// Returns the slot entry for `slot`, if occupied.
    #[must_use]
    pub fn entry(&self, slot: PackSlot) -> Option<&BlobSlotEntry> {
        self.slots.get(usize::from(slot.0))
    }

    /// Finds the slot holding `callset`.
    #[must_use]
    pub fn find_callset(&self, callset: CallsetId) -> Option<PackSlot> {
        find_in_entries(&self.slots, callset)
    }
}

fn find_in_entries(entries: &[BlobSlotEntry], callset: CallsetId) -> Option<PackSlot> {
    entries
        .iter()
        .position(|e| e.callset_id == callset)
        .and_then(|idx| u8::try_from(idx).ok())
        .map(PackSlot)
}

/// Sealed pack bytes plus their manifest descriptor.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SealedBlobPack {
    /// Directory entry (object key filled by the caller/manager).
    pub descriptor: BlobPackDescriptor,
    /// Encoded `.blob` bytes.
    pub bytes: Vec<u8>,
}

/// Incremental builder for one `.blob` pack (up to [`CAPSULES_PER_BLOB_PACK`] capsules).
#[derive(Debug, Clone)]
pub struct BlobPackBuilder {
    pack_id: BlobPackId,
    entries: Vec<BlobSlotEntry>,
    data: Vec<u8>,
}

impl BlobPackBuilder {
    /// Creates an empty builder for `pack_id`.
    #[must_use]
    pub const fn new(pack_id: BlobPackId) -> Self {
        Self {
            pack_id,
            entries: Vec::new(),
            data: Vec::new(),
        }
    }

    /// Pack identifier being built.
    #[must_use]
    pub const fn pack_id(&self) -> BlobPackId {
        self.pack_id
    }

    /// Number of capsules appended so far.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` if no capsule was appended.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Returns `true` once all 64 slots are occupied.
    #[must_use]
    pub fn is_full(&self) -> bool {
        self.entries.len() >= usize::from(CAPSULES_PER_BLOB_PACK)
    }

    /// Appends one immutable capsule, returning its slot.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the pack is full or `callset_id` is already packed, or
    /// [`CoreError::IntegerOverflow`] if the capsule exceeds `u32::MAX` bytes.
    pub fn append_capsule(
        &mut self,
        callset_id: CallsetId,
        capsule: &[u8],
    ) -> Result<PackSlot, CoreError> {
        if self.is_full() {
            return Err(CoreError::Storage(format!(
                "blob pack {} is full ({CAPSULES_PER_BLOB_PACK} capsules)",
                self.pack_id.0
            )));
        }
        if find_in_entries(&self.entries, callset_id).is_some() {
            return Err(CoreError::Storage(format!(
                "callset {} already packed in blob pack {}",
                callset_id.0, self.pack_id.0
            )));
        }
        let slot = u8::try_from(self.entries.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "blob pack slot index",
        })?;
        let offset = len_u64(
            BLOB_DATA_START.saturating_add(self.data.len()),
            "pack offset",
        )?;
        self.entries.push(BlobSlotEntry {
            callset_id,
            offset: ByteOffset(offset),
            length: ByteLen(len_u32(capsule.len(), "capsule length")?),
            crc32: crc32fast::hash(capsule),
        });
        self.data.extend_from_slice(capsule);
        Ok(PackSlot(slot))
    }

    /// Borrows an appended (not yet sealed) capsule.
    #[must_use]
    pub fn get_capsule(&self, slot: PackSlot) -> Option<&[u8]> {
        let entry = self.entries.get(usize::from(slot.0))?;
        let start = usize::try_from(entry.offset.0)
            .ok()?
            .checked_sub(BLOB_DATA_START)?;
        let end = start.checked_add(usize::try_from(entry.length.0).ok()?)?;
        self.data.get(start..end)
    }

    /// Finds the slot of `callset_id`, if appended.
    #[must_use]
    pub fn find_callset(&self, callset_id: CallsetId) -> Option<PackSlot> {
        find_in_entries(&self.entries, callset_id)
    }

    /// Seals the pack into its binary encoding.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if lengths overflow wire widths.
    pub fn finish(self, object_key: String) -> Result<SealedBlobPack, CoreError> {
        let mut table = WireWriter::with_capacity(BLOB_SLOT_TABLE_LEN);
        for idx in 0..usize::from(CAPSULES_PER_BLOB_PACK) {
            match self.entries.get(idx) {
                Some(e) => {
                    table.write_u64(e.callset_id.0);
                    table.write_u64(e.offset.0);
                    table.write_u32(e.length.0);
                    table.write_u32(e.crc32);
                }
                None => table.write_raw(&[0_u8; BLOB_SLOT_ENTRY_LEN]),
            }
        }
        let mut w = WireWriter::with_capacity(BLOB_DATA_START.saturating_add(self.data.len()));
        w.write_raw(&MAGIC_BLOB_PACK_V1);
        w.write_u64(self.pack_id.0);
        w.write_u32(len_u32(self.entries.len(), "capsule count")?);
        w.write_u32(table.crc32());
        w.write_raw(table.as_slice());
        w.write_raw(&self.data);
        let bytes = w.into_bytes();
        Ok(SealedBlobPack {
            descriptor: BlobPackDescriptor {
                pack_id: self.pack_id,
                object_key,
                byte_len: len_u64(bytes.len(), "pack length")?,
                slots: self.entries,
            },
            bytes,
        })
    }
}

/// Zero-copy reader over an encoded `.blob` pack (or just its `1560`-byte header region).
#[derive(Debug, Clone)]
pub struct BlobPackReader<'a> {
    bytes: &'a [u8],
    pack_id: BlobPackId,
    entries: Vec<BlobSlotEntry>,
}

impl<'a> BlobPackReader<'a> {
    /// Parses and verifies the header and slot table of `bytes`.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::WireEof`], [`CoreError::ChecksumMismatch`],
    /// or [`CoreError::Codec`] for out-of-order / out-of-bounds slots.
    pub fn open(bytes: &'a [u8]) -> Result<Self, CoreError> {
        let (pack_id, entries) = Self::parse_header(bytes)?;
        Ok(Self {
            bytes,
            pack_id,
            entries,
        })
    }

    /// Parses only the header + slot table (`BLOB_DATA_START` bytes suffice).
    ///
    /// # Errors
    /// Same as [`BlobPackReader::open`].
    pub fn parse_header(bytes: &[u8]) -> Result<(BlobPackId, Vec<BlobSlotEntry>), CoreError> {
        let mut cur = WireCursor::new(bytes);
        cur.expect_magic(MAGIC_BLOB_PACK_V1)?;
        let pack_id = BlobPackId(cur.read_u64()?);
        let count = to_usize(u64::from(cur.read_u32()?), "capsule count")?;
        if count > usize::from(CAPSULES_PER_BLOB_PACK) {
            return Err(CoreError::Codec(format!(
                "blob pack declares {count} capsules"
            )));
        }
        let table_crc = cur.read_u32()?;
        let table = cur.read_slice(BLOB_SLOT_TABLE_LEN)?;
        verify_crc32(table, table_crc)?;
        let mut tcur = WireCursor::new(table);
        let mut entries = Vec::with_capacity(count);
        let mut expected_offset = len_u64(BLOB_DATA_START, "pack data start")?;
        for _ in 0..count {
            let entry = BlobSlotEntry {
                callset_id: CallsetId(tcur.read_u64()?),
                offset: ByteOffset(tcur.read_u64()?),
                length: ByteLen(tcur.read_u32()?),
                crc32: tcur.read_u32()?,
            };
            if entry.offset.0 != expected_offset {
                return Err(CoreError::Codec(format!(
                    "blob slot offset {} out of order (expected {expected_offset})",
                    entry.offset.0
                )));
            }
            expected_offset = entry.byte_range()?.end;
            entries.push(entry);
        }
        Ok((pack_id, entries))
    }

    /// Pack identifier.
    #[must_use]
    pub const fn pack_id(&self) -> BlobPackId {
        self.pack_id
    }

    /// Occupied slot entries.
    #[must_use]
    pub fn entries(&self) -> &[BlobSlotEntry] {
        &self.entries
    }

    /// Returns the absolute byte range for `slot` (for object-store `GetRange`).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if the slot is unoccupied.
    pub fn range_for_slot(&self, slot: PackSlot) -> Result<Range<u64>, CoreError> {
        self.entries
            .get(usize::from(slot.0))
            .ok_or_else(|| slot_missing(self.pack_id, slot))?
            .byte_range()
    }

    /// Reads and CRC-verifies the capsule stored in `slot`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], [`CoreError::WireEof`], or [`CoreError::ChecksumMismatch`].
    pub fn read_slot(&self, slot: PackSlot) -> Result<&'a [u8], CoreError> {
        let entry = self
            .entries
            .get(usize::from(slot.0))
            .ok_or_else(|| slot_missing(self.pack_id, slot))?;
        let range = entry.byte_range()?;
        let start = to_usize(range.start, "slot start")?;
        let end = to_usize(range.end, "slot end")?;
        let bytes = self.bytes.get(start..end).ok_or(CoreError::WireEof {
            needed: end,
            remaining: self.bytes.len(),
        })?;
        entry.verify(bytes)?;
        Ok(bytes)
    }

    /// Finds the slot holding `callset`.
    #[must_use]
    pub fn find_callset(&self, callset: CallsetId) -> Option<PackSlot> {
        find_in_entries(&self.entries, callset)
    }
}

pub(crate) fn slot_missing(pack: BlobPackId, slot: PackSlot) -> CoreError {
    CoreError::NotFound(format!("blob pack {} slot {}", pack.0, slot.0))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn builder_reader_roundtrip_and_crc_detection() {
        let mut b = BlobPackBuilder::new(BlobPackId(9));
        let s0 = b.append_capsule(CallsetId(1), b"alpha").unwrap();
        let s1 = b.append_capsule(CallsetId(2), b"beta-payload").unwrap();
        assert!(b.append_capsule(CallsetId(1), b"dup").is_err());

        let sealed = b.finish("packs/9.blob".to_owned()).unwrap();
        let reader = BlobPackReader::open(&sealed.bytes).unwrap();
        assert_eq!(reader.pack_id(), BlobPackId(9));
        assert_eq!(reader.find_callset(CallsetId(2)), Some(s1));
        assert_eq!(reader.read_slot(s0).unwrap(), b"alpha");
        assert_eq!(reader.read_slot(s1).unwrap(), b"beta-payload");
        let r0 = reader.range_for_slot(s0).unwrap();
        assert_eq!(r0.end - r0.start, 5);

        let mut bad = sealed.bytes;
        let last = bad.len() - 1;
        bad[last] ^= 0x01;
        let bad_reader = BlobPackReader::open(&bad).unwrap();
        assert!(matches!(
            bad_reader.read_slot(s1),
            Err(CoreError::ChecksumMismatch { .. })
        ));
    }
}
