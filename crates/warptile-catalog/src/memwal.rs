//! Stripe-sharded durable `MemWAL` buffering fresh registrations and signed delta events.
//!
//! Entries are assigned a global log sequence number (`lsn`) and indexed by
//! [`WalShardKey`] `(WindowId, SubjectStripeId)`. Fact-bearing entries live in the shard of their
//! window and the subject's stripe; catalog-level entries (registrations, retirements, tombstones)
//! use [`CATALOG_WINDOW`]; window-global entries (allele annotations, detached column swaps) use
//! [`WINDOW_GLOBAL_STRIPE`].
//!
//! Pending entries are persisted as immutable CRC32-framed segments written with
//! `PutMode::Create`:
//!
//! `MAGIC_WAL_SEGMENT_V1 | segment_id u64 | first_lsn u64 | last_lsn u64 | count u32 |
//!  (len u32 | json entry | crc32 u32)* | crc32(all preceding bytes) u32`

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _, PutMode, PutOptions, PutPayload};
use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleUid, CallsetId, CapsuleDeltaEvent, ContigId, CoreError, FieldId, GlobalSubjectId,
    ModalitySlot, PartitionKind, PloidyException, SubjectStripeId, SuperTileId, WindowId,
};

use crate::blob_pack::CapsuleLocation;
use crate::facts::SlotKind;
use crate::frame::{MAGIC_WAL_SEGMENT_V1, json_err, len_u32, len_u64, store_err, to_usize};
use crate::model::ConsequenceSet;

/// Pseudo-window hosting catalog-level entries of a stripe.
pub const CATALOG_WINDOW: WindowId = WindowId {
    contig: ContigId(u16::MAX),
    window_idx: u32::MAX,
};
/// Pseudo-stripe hosting window-global entries (annotations, column swaps).
pub const WINDOW_GLOBAL_STRIPE: SubjectStripeId = SubjectStripeId(u32::MAX);

/// `MemWAL` shard key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WalShardKey {
    /// Window (or [`CATALOG_WINDOW`]).
    pub window: WindowId,
    /// Stripe (or [`WINDOW_GLOBAL_STRIPE`]).
    pub stripe: SubjectStripeId,
}

/// Fresh callset registration.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallsetRegistration {
    /// Callset.
    pub callset_id: CallsetId,
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Partition.
    pub partition: PartitionKind,
    /// Capsule location.
    pub location: CapsuleLocation,
    /// Callset retired by this registration (`v1 -> v2`).
    pub replaces: Option<CallsetId>,
}

/// Reason a callset stopped contributing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RetireReason {
    /// Replaced by a newer version.
    Replaced,
    /// Deleted by request.
    Deleted,
}

/// One `MemWAL` record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum WalRecord {
    /// Fresh callset registration.
    RegisterCallset(CallsetRegistration),
    /// Signed capsule delta event owned by a callset slot.
    CapsuleDelta {
        /// Owning slot.
        slot: SlotKind,
        /// Delta event (`-v1` / `+v2`).
        event: CapsuleDeltaEvent,
    },
    /// Signed explicit ploidy exception.
    PloidyDelta {
        /// Window.
        window: WindowId,
        /// Subject.
        subject: GlobalSubjectId,
        /// Modality.
        modality: ModalitySlot,
        /// Inclusive start.
        start_0based: u32,
        /// Exclusive end.
        end_0based_excl: u32,
        /// Exception.
        exception: PloidyException,
        /// Sign (`+1` / `-1`).
        sign: i8,
    },
    /// Callset retirement.
    RetireCallset {
        /// Callset.
        callset_id: CallsetId,
        /// Reason.
        reason: RetireReason,
    },
    /// Subject tombstone (deletion or crypto-shredding).
    TombstoneSubject {
        /// Subject.
        subject: GlobalSubjectId,
        /// `true` for irreversible GDPR crypto-shredding.
        shredded: bool,
    },
    /// Detached `FieldId` column swap.
    FieldSwap {
        /// Super-Tile.
        super_tile: SuperTileId,
        /// Field.
        field: FieldId,
        /// New column object key.
        object_key: String,
        /// New column version.
        version: u64,
    },
    /// Allele consequence annotation.
    AlleleAnnotation {
        /// Allele window.
        window: WindowId,
        /// Allele.
        allele_uid: AlleleUid,
        /// Consequences.
        consequences: ConsequenceSet,
    },
}

/// One sequenced `MemWAL` entry.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct WalEntry {
    /// Global log sequence number.
    pub lsn: u64,
    /// Shard.
    pub shard: WalShardKey,
    /// Record.
    pub record: WalRecord,
}

/// Manifest reference to a durable `MemWAL` segment.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct WalSegmentRef {
    /// Segment number.
    pub segment_id: u64,
    /// Object key.
    pub object_key: String,
    /// First LSN in the segment.
    pub first_lsn: u64,
    /// Last LSN in the segment.
    pub last_lsn: u64,
    /// Entry count.
    pub entry_count: u32,
    /// Stripes with entries in the segment.
    pub stripes: BTreeSet<SubjectStripeId>,
    /// Segment byte length.
    pub byte_len: u64,
}

/// Stripe-sharded in-memory WAL with durable segment persistence.
#[derive(Debug, Clone, Default)]
pub struct ShardedMemWal {
    next_lsn: u64,
    durable_lsn: u64,
    shards: BTreeMap<WalShardKey, Vec<WalEntry>>,
}

/// Snapshot-isolated read view bounded by an upper LSN.
#[derive(Debug, Clone, Copy)]
pub struct MemWalView<'a> {
    wal: &'a ShardedMemWal,
    upper_lsn: u64,
}

impl<'a> MemWalView<'a> {
    /// Upper LSN bound (inclusive).
    #[must_use]
    pub const fn upper_lsn(&self) -> u64 {
        self.upper_lsn
    }

    /// Entries of `(window, stripe)` visible in this view, in LSN order.
    pub fn entries(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
    ) -> impl Iterator<Item = &'a WalEntry> + use<'a> {
        let upper = self.upper_lsn;
        self.wal
            .shards
            .get(&WalShardKey { window, stripe })
            .map(Vec::as_slice)
            .unwrap_or_default()
            .iter()
            .filter(move |e| e.lsn <= upper)
    }

    /// Stripes with visible entries in `window`.
    #[must_use]
    pub fn stripes_in_window(&self, window: WindowId) -> BTreeSet<SubjectStripeId> {
        self.wal
            .shards
            .iter()
            .filter(|(k, v)| {
                k.window == window
                    && k.stripe != WINDOW_GLOBAL_STRIPE
                    && v.iter().any(|e| e.lsn <= self.upper_lsn)
            })
            .map(|(k, _)| k.stripe)
            .collect()
    }

    /// Windows with visible entries for `stripe` (excluding [`CATALOG_WINDOW`]).
    #[must_use]
    pub fn windows_of_stripe(&self, stripe: SubjectStripeId) -> BTreeSet<WindowId> {
        self.wal
            .shards
            .iter()
            .filter(|(k, v)| {
                k.stripe == stripe
                    && k.window != CATALOG_WINDOW
                    && v.iter().any(|e| e.lsn <= self.upper_lsn)
            })
            .map(|(k, _)| k.window)
            .collect()
    }
}

impl ShardedMemWal {
    /// Creates an empty WAL whose next LSN is `next_lsn` (`>= 1`).
    #[must_use]
    pub fn new(next_lsn: u64) -> Self {
        let next = next_lsn.max(1);
        Self {
            next_lsn: next,
            durable_lsn: next.saturating_sub(1),
            shards: BTreeMap::new(),
        }
    }

    /// Appends `record` to `shard`, returning its LSN.
    pub fn append(&mut self, shard: WalShardKey, record: WalRecord) -> u64 {
        let lsn = self.next_lsn;
        self.next_lsn = self.next_lsn.saturating_add(1);
        self.shards
            .entry(shard)
            .or_default()
            .push(WalEntry { lsn, shard, record });
        lsn
    }

    /// Last assigned LSN (`0` if none).
    #[must_use]
    pub const fn last_lsn(&self) -> u64 {
        self.next_lsn.saturating_sub(1)
    }

    /// Highest durable LSN.
    #[must_use]
    pub const fn durable_lsn(&self) -> u64 {
        self.durable_lsn
    }

    /// Snapshot-isolated view of all entries up to the current LSN.
    #[must_use]
    pub const fn view(&self) -> MemWalView<'_> {
        self.view_at(self.last_lsn())
    }

    /// Snapshot-isolated view bounded by `upper_lsn`.
    #[must_use]
    pub const fn view_at(&self, upper_lsn: u64) -> MemWalView<'_> {
        MemWalView {
            wal: self,
            upper_lsn,
        }
    }

    /// Total buffered entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.shards.values().map(Vec::len).sum()
    }

    /// Returns `true` if no entries are buffered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.shards.is_empty()
    }

    /// Entries not yet persisted, in LSN order.
    #[must_use]
    pub fn pending(&self) -> Vec<&WalEntry> {
        let mut out: Vec<&WalEntry> = self
            .shards
            .values()
            .flatten()
            .filter(|e| e.lsn > self.durable_lsn)
            .collect();
        out.sort_by_key(|e| e.lsn);
        out
    }

    /// Removes and returns all entries of `stripe` (all windows), in LSN order.
    pub fn drain_stripe(&mut self, stripe: SubjectStripeId) -> Vec<WalEntry> {
        let keys: Vec<WalShardKey> = self
            .shards
            .keys()
            .filter(|k| k.stripe == stripe)
            .copied()
            .collect();
        let mut out: Vec<WalEntry> = keys
            .iter()
            .filter_map(|k| self.shards.remove(k))
            .flatten()
            .collect();
        out.sort_by_key(|e| e.lsn);
        out
    }

    /// Restores recovered durable entries (LSNs must be unique).
    pub fn restore(&mut self, entries: impl IntoIterator<Item = WalEntry>) {
        for entry in entries {
            self.next_lsn = self.next_lsn.max(entry.lsn.saturating_add(1));
            self.durable_lsn = self.durable_lsn.max(entry.lsn);
            self.shards.entry(entry.shard).or_default().push(entry);
        }
        for list in self.shards.values_mut() {
            list.sort_by_key(|e| e.lsn);
            list.dedup_by_key(|e| e.lsn);
        }
    }

    /// Persists pending entries as segment `segment_id` (`PutMode::Create`), marking them durable.
    ///
    /// # Errors
    /// Returns encoding errors or [`CoreError::Storage`] if the upload fails or the segment exists.
    pub async fn persist_pending(
        &mut self,
        store: &Arc<dyn ObjectStore>,
        prefix: &str,
        segment_id: u64,
    ) -> Result<Option<WalSegmentRef>, CoreError> {
        let pending = self.pending();
        let (Some(first), Some(last)) = (pending.first(), pending.last()) else {
            return Ok(None);
        };
        let (first_lsn, last_lsn) = (first.lsn, last.lsn);
        let stripes = pending.iter().map(|e| e.shard.stripe).collect();
        let bytes = encode_segment(segment_id, &pending)?;
        let entry_count = len_u32(pending.len(), "WAL segment entry count")?;
        let object_key = segment_key(prefix, segment_id);
        let byte_len = len_u64(bytes.len(), "WAL segment length")?;
        store
            .put_opts(
                &Path::from(object_key.as_str()),
                PutPayload::from(bytes),
                PutOptions::from(PutMode::Create),
            )
            .await
            .map_err(|e| store_err(&e))?;
        self.durable_lsn = self.durable_lsn.max(last_lsn);
        Ok(Some(WalSegmentRef {
            segment_id,
            object_key,
            first_lsn,
            last_lsn,
            entry_count,
            stripes,
            byte_len,
        }))
    }

    /// Recovers a WAL from durable segments, skipping entries already folded into compacted state
    /// (`is_folded(entry) == true`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O failure or segment decoding errors.
    pub async fn recover(
        store: &Arc<dyn ObjectStore>,
        segments: &[WalSegmentRef],
        is_folded: impl Fn(&WalEntry) -> bool,
    ) -> Result<Self, CoreError> {
        let mut wal = Self::new(1);
        for seg in segments {
            let result = store
                .get(&Path::from(seg.object_key.as_str()))
                .await
                .map_err(|e| store_err(&e))?;
            let raw = result.bytes().await.map_err(|e| store_err(&e))?;
            let (segment_id, entries) = decode_segment(&raw)?;
            if segment_id != seg.segment_id {
                return Err(CoreError::Codec(format!(
                    "WAL segment object {} declares id {segment_id}",
                    seg.object_key
                )));
            }
            wal.next_lsn = wal.next_lsn.max(seg.last_lsn.saturating_add(1));
            wal.durable_lsn = wal.durable_lsn.max(seg.last_lsn);
            wal.restore(entries.into_iter().filter(|e| !is_folded(e)));
        }
        Ok(wal)
    }

    /// Advances the next LSN to at least `next_lsn` (used after recovery from compacted state).
    pub fn ensure_next_lsn(&mut self, next_lsn: u64) {
        if next_lsn > self.next_lsn {
            self.next_lsn = next_lsn;
            self.durable_lsn = self.durable_lsn.max(next_lsn.saturating_sub(1));
        }
    }
}

/// Object key of WAL segment `segment_id`.
#[must_use]
pub fn segment_key(prefix: &str, segment_id: u64) -> String {
    let prefix = prefix.trim_matches('/');
    if prefix.is_empty() {
        format!("wal/{segment_id:020}.wal")
    } else {
        format!("{prefix}/wal/{segment_id:020}.wal")
    }
}

/// Encodes `entries` (LSN-ordered) as a CRC32-framed segment.
///
/// # Errors
/// Returns [`CoreError::Codec`] on JSON failure or [`CoreError::IntegerOverflow`].
pub fn encode_segment(segment_id: u64, entries: &[&WalEntry]) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_raw(&MAGIC_WAL_SEGMENT_V1);
    w.write_u64(segment_id);
    w.write_u64(entries.first().map_or(0, |e| e.lsn));
    w.write_u64(entries.last().map_or(0, |e| e.lsn));
    w.write_u32(len_u32(entries.len(), "WAL segment entry count")?);
    for entry in entries {
        let json = serde_json::to_vec(entry).map_err(|e| json_err(&e))?;
        w.write_bytes_u32(&json)?;
        w.write_u32(crc32fast::hash(&json));
    }
    let crc = w.crc32();
    w.write_u32(crc);
    Ok(w.into_bytes())
}

/// Decodes and verifies a segment into `(segment_id, entries)`.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], [`CoreError::WireEof`],
/// or [`CoreError::Codec`] for malformed entries.
pub fn decode_segment(bytes: &[u8]) -> Result<(u64, Vec<WalEntry>), CoreError> {
    let body_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
        needed: 4,
        remaining: bytes.len(),
    })?;
    let body = bytes.get(..body_len).unwrap_or_default();
    let mut tail = WireCursor::new(bytes.get(body_len..).unwrap_or_default());
    verify_crc32(body, tail.read_u32()?)?;
    let mut cur = WireCursor::new(body);
    cur.expect_magic(MAGIC_WAL_SEGMENT_V1)?;
    let segment_id = cur.read_u64()?;
    let first_lsn = cur.read_u64()?;
    let last_lsn = cur.read_u64()?;
    let count = to_usize(u64::from(cur.read_u32()?), "WAL segment entry count")?;
    let mut entries = Vec::with_capacity(count.min(1 << 16));
    for _ in 0..count {
        let json = cur.read_bytes_u32()?;
        verify_crc32(json, cur.read_u32()?)?;
        let entry: WalEntry = serde_json::from_slice(json).map_err(|e| json_err(&e))?;
        if entry.lsn < first_lsn || entry.lsn > last_lsn {
            return Err(CoreError::Codec(format!(
                "WAL entry lsn {} outside segment range {first_lsn}..={last_lsn}",
                entry.lsn
            )));
        }
        entries.push(entry);
    }
    if !cur.is_eof() {
        return Err(CoreError::Codec("trailing bytes in WAL segment".to_owned()));
    }
    Ok((segment_id, entries))
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn segment_encode_decode_and_crc_detection() {
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let mut wal = ShardedMemWal::new(1);
        wal.append(
            WalShardKey {
                window: win,
                stripe: SubjectStripeId(0),
            },
            WalRecord::TombstoneSubject {
                subject: GlobalSubjectId(5),
                shredded: false,
            },
        );
        let raw = encode_segment(7, &wal.pending()).unwrap();
        let (id, entries) = decode_segment(&raw).unwrap();
        assert_eq!((id, entries.len()), (7, 1));

        let mut bad = raw;
        bad[10] ^= 0x04;
        assert!(matches!(
            decode_segment(&bad),
            Err(CoreError::ChecksumMismatch { .. })
        ));
    }
}
