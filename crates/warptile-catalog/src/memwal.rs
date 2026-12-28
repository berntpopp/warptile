//! Stripe-sharded durable `MemWAL` buffering fresh registrations and signed delta events.
//!
//! Entries are assigned a global log sequence number (`lsn`) and indexed by
//! [`WalShardKey`] `(WindowId, SubjectStripeId)` plus a secondary `stripe -> windows` index so
//! window and stripe queries execute in $O(\log S + k)$ without full-map scans.
//!
//! Segment persistence (`MAGIC_WAL_V1`, `PutMode::Create`) and crash-tail recovery are implemented
//! in the internal `memwal_segment` submodule.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, BlobPackId, CallsetId, CapsuleDeltaEvent, ConsequenceSet, ContigId, FieldId,
    GlobalSubjectId, ModalitySlot, PartitionKind, PloidyException, SexKaryotype, SubjectStripeId,
    SuperTileId, WindowId,
};

use crate::blob_pack::{BlobPackDescriptor, CapsuleLocation};
pub use crate::catalog_meta::CatalogMetaChange;
use crate::engine_slot_capsules::CapsuleAttachment;
use crate::facts::{OwnFact, PhaseFact, SlotKind};
pub use crate::memwal_segment::{decode_segment, encode_segment, fresh_segment_key};

/// Pseudo-window hosting catalog-level entries of a stripe.
pub const CATALOG_WINDOW: WindowId = WindowId {
    contig: ContigId(u16::MAX),
    window_idx: u32::MAX,
};
/// Pseudo-stripe hosting window-global entries (annotations, column swaps).
pub const WINDOW_GLOBAL_STRIPE: SubjectStripeId = SubjectStripeId(u32::MAX);

/// Approximate baseline memory overhead per `WalEntry` in RAM (`bytes`).
pub(crate) const ENTRY_BASE_BYTES: u64 = 160;

/// `MemWAL` shard key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WalShardKey {
    /// Window (or [`CATALOG_WINDOW`]).
    pub window: WindowId,
    /// Stripe (or [`WINDOW_GLOBAL_STRIPE`]).
    pub stripe: SubjectStripeId,
}

/// Fresh callset registration logged in a `.wal` segment.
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
    /// Capsule location (`None` for locus-only ingests).
    #[serde(default)]
    pub location: Option<CapsuleLocation>,
    /// Callset retired by this registration (`v1 -> v2`).
    pub replaces: Option<CallsetId>,
    /// Optional 32-byte SHA-256 of the VCF header template.
    #[serde(default)]
    pub header_template_sha256: Option<[u8; 32]>,
    /// Inline durability journal of capsule bytes when the `.blob` pack was not yet sealed.
    #[serde(default)]
    pub unsealed_capsule: Option<Vec<u8>>,
    /// See [`crate::manifest::CallsetDescriptor::ingest_rules`].
    #[serde(default)]
    pub ingest_rules: u16,
    /// Stored beside the current callset of its slot, without facts. Needs `MAGIC_WAL_V3`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub kept: bool,
}

/// Reason a callset stopped contributing.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum RetireReason {
    /// Replaced by a newer version.
    Replaced,
    /// Deleted by request.
    Deleted,
    /// Kept without contributing. Needs `MAGIC_WAL_V3`.
    SetAside,
}

/// One `MemWAL` record.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum WalRecord {
    /// Fresh callset registration.
    RegisterCallset(CallsetRegistration),
    /// A callset without a capsule got one. Needs `MAGIC_WAL_V3`.
    AttachCapsule(CapsuleAttachment),
    /// Subject sex-karyotype assignment.
    SetKaryotype {
        /// Subject.
        subject: GlobalSubjectId,
        /// Karyotype.
        karyotype: SexKaryotype,
    },
    /// Signed capsule delta event owned by a callset slot.
    CapsuleDelta {
        /// Owning slot.
        slot: SlotKind,
        /// Explicit event sign (`+1` / `-1`), preserving sign on zero-dosage fractional calls.
        #[serde(default)]
        sign: i8,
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
    /// Signed phase of calls that carry no allele.
    PhaseDelta {
        /// Window.
        window: WindowId,
        /// Phase.
        fact: PhaseFact,
        /// Sign (`+1` / `-1`).
        sign: i8,
    },
    /// Signed call on the record of an allele, see [`OwnFact`].
    OwnCallDelta {
        /// Window.
        window: WindowId,
        /// Call.
        fact: OwnFact,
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
    /// A stored callset became the current one of its slot. Needs `MAGIC_WAL_V3`.
    UseCallset {
        /// Callset.
        callset_id: CallsetId,
        /// Callset that was the current one and is kept.
        sets_aside: Option<CallsetId>,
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
        /// Column name.
        #[serde(default)]
        name: String,
        /// New column object key.
        object_key: String,
        /// New column version.
        version: u64,
        /// Object byte length.
        #[serde(default)]
        byte_len: u64,
        /// Whether `read_detached_column` returns the raw `.wtl.col` frame as-is.
        #[serde(default)]
        raw_passthrough: bool,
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
    /// A `.blob` pack reached 64 capsules and was uploaded.
    SealPack(BlobPackDescriptor),
    /// Catalog-global setting change.
    CatalogMeta(CatalogMetaChange),
}

impl WalRecord {
    pub(crate) fn estimated_bytes(&self) -> u64 {
        match self {
            Self::RegisterCallset(CallsetRegistration {
                unsealed_capsule, ..
            })
            | Self::AttachCapsule(CapsuleAttachment {
                unsealed_capsule, ..
            }) => {
                let bytes = unsealed_capsule.as_ref().map_or(0, Vec::len);
                ENTRY_BASE_BYTES.saturating_add(u64::try_from(bytes).unwrap_or(0))
            }
            Self::FieldSwap {
                name, object_key, ..
            } => ENTRY_BASE_BYTES
                .saturating_add(u64::try_from(name.len() + object_key.len()).unwrap_or(0)),
            Self::SealPack(d) => ENTRY_BASE_BYTES
                .saturating_add(u64::try_from(d.slots.len().saturating_mul(32)).unwrap_or(0)),
            _ => ENTRY_BASE_BYTES,
        }
    }

    /// Subject referenced by this record, if subject-specific.
    #[must_use]
    pub const fn subject(&self) -> Option<GlobalSubjectId> {
        match self {
            Self::RegisterCallset(r) => Some(r.subject),
            Self::AttachCapsule(a) => Some(a.subject),
            Self::SetKaryotype { subject, .. }
            | Self::PloidyDelta { subject, .. }
            | Self::TombstoneSubject { subject, .. } => Some(*subject),
            Self::PhaseDelta { fact, .. } => Some(fact.subject),
            Self::OwnCallDelta { fact, .. } => Some(fact.subject),
            Self::CapsuleDelta { event, .. } => match event {
                CapsuleDeltaEvent::AlleleCountDelta { subject, .. }
                | CapsuleDeltaEvent::CallabilityBandDelta { subject, .. }
                | CapsuleDeltaEvent::SpanningDeletionDelta { subject, .. }
                | CapsuleDeltaEvent::SubthresholdWitnessDelta { subject, .. } => Some(*subject),
            },
            Self::RetireCallset { .. }
            | Self::UseCallset { .. }
            | Self::FieldSwap { .. }
            | Self::AlleleAnnotation { .. }
            | Self::SealPack(_)
            | Self::CatalogMeta(_) => None,
        }
    }

    /// Returns `true` if GDPR shredding of `subject` must erase this record (everything about the
    /// subject except the shred marker itself).
    #[must_use]
    pub fn is_erased_by_shred(&self, subject: GlobalSubjectId) -> bool {
        !matches!(self, Self::TombstoneSubject { shredded: true, .. })
            && self.subject() == Some(subject)
    }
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

/// Stripe-sharded in-memory WAL with durable segment persistence and backpressure accounting.
#[derive(Debug, Clone, Default)]
pub struct ShardedMemWal {
    pub(crate) next_lsn: u64,
    pub(crate) durable_lsn: u64,
    pub(crate) estimated_bytes: u64,
    pub(crate) shards: BTreeMap<WalShardKey, Vec<WalEntry>>,
    pub(crate) windows_by_stripe: BTreeMap<SubjectStripeId, BTreeSet<WindowId>>,
    /// Fencing epoch stamped into the keys of persisted segments.
    pub(crate) writer_epoch: u64,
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

    /// Returns `true` if `(window, stripe)` has at least one visible entry in `O(log S)`.
    #[must_use]
    pub fn has_entries(&self, window: WindowId, stripe: SubjectStripeId) -> bool {
        self.wal
            .shards
            .get(&WalShardKey { window, stripe })
            .and_then(|v| v.first())
            .is_some_and(|first| first.lsn <= self.upper_lsn)
    }

    /// Stripes with visible entries in `window` via $O(\log S + k)$ `BTreeMap::range`.
    #[must_use]
    pub fn stripes_in_window(&self, window: WindowId) -> BTreeSet<SubjectStripeId> {
        let start = WalShardKey {
            window,
            stripe: SubjectStripeId(0),
        };
        let end = WalShardKey {
            window,
            stripe: WINDOW_GLOBAL_STRIPE,
        };
        self.wal
            .shards
            .range(start..end)
            .filter(|(_, v)| v.first().is_some_and(|e| e.lsn <= self.upper_lsn))
            .map(|(k, _)| k.stripe)
            .collect()
    }

    /// Windows with visible entries for `stripe` (excluding [`CATALOG_WINDOW`]) via $O(1)$ index.
    #[must_use]
    pub fn windows_of_stripe(&self, stripe: SubjectStripeId) -> BTreeSet<WindowId> {
        let Some(wins) = self.wal.windows_by_stripe.get(&stripe) else {
            return BTreeSet::new();
        };
        wins.iter()
            .copied()
            .filter(|&window| window != CATALOG_WINDOW && self.has_entries(window, stripe))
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
            estimated_bytes: 0,
            shards: BTreeMap::new(),
            windows_by_stripe: BTreeMap::new(),
            writer_epoch: 0,
        }
    }

    /// Drops every entry with `lsn >= first_lsn` and reuses their LSNs. Only valid for entries that
    /// were never acknowledged as durable.
    pub(crate) fn truncate_from(&mut self, first_lsn: u64) {
        self.shards.retain(|_, list| {
            list.retain(|e| e.lsn < first_lsn);
            !list.is_empty()
        });
        self.next_lsn = self.next_lsn.min(first_lsn);
        self.durable_lsn = self.durable_lsn.min(first_lsn.saturating_sub(1));
        self.recompute_indexes();
    }

    /// Appends `record` to `shard`, returning its LSN.
    pub fn append(&mut self, shard: WalShardKey, record: WalRecord) -> u64 {
        let lsn = self.next_lsn;
        self.next_lsn = self.next_lsn.saturating_add(1);
        self.estimated_bytes = self
            .estimated_bytes
            .saturating_add(record.estimated_bytes());
        if shard.window != CATALOG_WINDOW {
            self.windows_by_stripe
                .entry(shard.stripe)
                .or_default()
                .insert(shard.window);
        }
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

    /// Estimated RAM byte footprint of currently buffered WAL entries.
    #[must_use]
    pub const fn estimated_bytes(&self) -> u64 {
        self.estimated_bytes
    }

    /// Maximum entry count across any single `(WindowId, SubjectStripeId)` shard.
    #[must_use]
    pub fn max_shard_len(&self) -> usize {
        self.shards.values().map(Vec::len).max().unwrap_or(0)
    }

    /// Distinct data stripes (excluding `WINDOW_GLOBAL_STRIPE`) currently holding WAL entries.
    #[must_use]
    pub fn active_stripes(&self) -> BTreeSet<SubjectStripeId> {
        self.shards
            .keys()
            .map(|k| k.stripe)
            .filter(|&s| s != WINDOW_GLOBAL_STRIPE)
            .collect()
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
            .flat_map(|list| {
                // Each list is in LSN order, and all but its end is persisted already.
                let first = list.partition_point(|e| e.lsn <= self.durable_lsn);
                list.iter().skip(first)
            })
            .collect();
        out.sort_by_key(|e| e.lsn);
        out
    }

    /// Clears inline unsealed capsule payloads once their `.blob` pack is sealed, reclaiming RAM.
    pub fn clear_sealed_capsule_journals(&mut self, pack_id: BlobPackId) {
        for entries in self.shards.values_mut() {
            for e in entries {
                if let Some((location, capsule)) = e.record.capsule_mut()
                    && location.pack == pack_id
                    && let Some(bytes) = capsule.take()
                {
                    let len = u64::try_from(bytes.len()).unwrap_or(0);
                    self.estimated_bytes = self.estimated_bytes.saturating_sub(len);
                }
            }
        }
    }

    /// Rewrites pack references in buffered entries during CAS pack rebinding.
    pub fn rebind_pack_id(&mut self, old_pack: BlobPackId, new_pack: BlobPackId) {
        for entries in self.shards.values_mut() {
            for e in entries {
                if let Some((location, _)) = e.record.capsule_mut()
                    && location.pack == old_pack
                {
                    location.pack = new_pack;
                }
            }
        }
    }

    /// Removes and returns all entries of `stripe` (all windows), in LSN order.
    pub fn drain_stripe(&mut self, stripe: SubjectStripeId) -> Vec<WalEntry> {
        self.evict_stripe_up_to(stripe, u64::MAX)
    }

    /// Evicts entries of `stripe` with `lsn <= max_lsn` from RAM (called AFTER CAS commit).
    pub fn evict_stripe_up_to(&mut self, stripe: SubjectStripeId, max_lsn: u64) -> Vec<WalEntry> {
        let keys: Vec<WalShardKey> = self
            .shards
            .keys()
            .filter(|k| k.stripe == stripe)
            .copied()
            .collect();
        let mut drained = Vec::new();
        for key in keys {
            if let Some(list) = self.shards.remove(&key) {
                let mut keep = Vec::new();
                for entry in list {
                    if entry.lsn <= max_lsn {
                        self.estimated_bytes = self
                            .estimated_bytes
                            .saturating_sub(entry.record.estimated_bytes());
                        drained.push(entry);
                    } else {
                        keep.push(entry);
                    }
                }
                if keep.is_empty() {
                    if let Some(wins) = self.windows_by_stripe.get_mut(&stripe) {
                        wins.remove(&key.window);
                        if wins.is_empty() {
                            self.windows_by_stripe.remove(&stripe);
                        }
                    }
                } else {
                    self.shards.insert(key, keep);
                }
            }
        }
        drained.sort_by_key(|e| e.lsn);
        drained
    }

    /// Scrubs all plaintext fact/registration entries belonging to a GDPR-shredded `subject` from RAM.
    pub fn scrub_subject(&mut self, subject: GlobalSubjectId) {
        let Ok(stripe) = subject.stripe_id() else {
            return;
        };
        let keys: Vec<WalShardKey> = self
            .shards
            .keys()
            .filter(|k| k.stripe == stripe)
            .copied()
            .collect();
        for key in keys {
            if let Some(list) = self.shards.remove(&key) {
                let mut keep = Vec::with_capacity(list.len());
                for entry in list {
                    if entry.record.is_erased_by_shred(subject) {
                        self.estimated_bytes = self
                            .estimated_bytes
                            .saturating_sub(entry.record.estimated_bytes());
                    } else {
                        keep.push(entry);
                    }
                }
                if keep.is_empty() {
                    if let Some(wins) = self.windows_by_stripe.get_mut(&stripe) {
                        wins.remove(&key.window);
                        if wins.is_empty() {
                            self.windows_by_stripe.remove(&stripe);
                        }
                    }
                } else {
                    self.shards.insert(key, keep);
                }
            }
        }
    }

    pub(crate) fn recompute_indexes(&mut self) {
        self.estimated_bytes = 0;
        self.windows_by_stripe.clear();
        for (key, list) in &self.shards {
            if key.window != CATALOG_WINDOW && !list.is_empty() {
                self.windows_by_stripe
                    .entry(key.stripe)
                    .or_default()
                    .insert(key.window);
            }
            for e in list {
                self.estimated_bytes = self
                    .estimated_bytes
                    .saturating_add(e.record.estimated_bytes());
            }
        }
    }

    /// Restores recovered durable entries (LSNs must be unique), indexing once at the end.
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
        self.recompute_indexes();
    }

    /// Marks `durable_lsn` up to `lsn` after an externally staged segment write succeeds.
    pub fn mark_durable(&mut self, lsn: u64) {
        self.durable_lsn = self.durable_lsn.max(lsn);
    }

    /// Advances the next LSN to at least `next_lsn`.
    pub fn ensure_next_lsn(&mut self, next_lsn: u64) {
        if next_lsn > self.next_lsn {
            self.next_lsn = next_lsn;
            self.durable_lsn = self.durable_lsn.max(next_lsn.saturating_sub(1));
        }
    }
}
