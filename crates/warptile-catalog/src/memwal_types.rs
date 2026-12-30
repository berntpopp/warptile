//! WAL shard keys, records, entries, and segment references for [`super::ShardedMemWal`].

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, CallsetDomain, CallsetId, CapsuleDeltaEvent, ConsequenceSet, FieldId,
    GlobalSubjectId, ModalitySlot, PartitionKind, PloidyException, SexKaryotype, SubjectStripeId,
    SuperTileId, WindowId,
};

use super::ENTRY_BASE_BYTES;
use crate::blob_pack::{BlobPackDescriptor, CapsuleLocation};
use crate::catalog_meta::CatalogMetaChange;
use crate::engine_slot_capsules::CapsuleAttachment;
use crate::facts::{OwnFact, PhaseFact, SlotKind};

/// `MemWAL` shard key.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct WalShardKey {
    /// Window (or [`super::CATALOG_WINDOW`]).
    pub window: WindowId,
    /// Stripe (or [`super::WINDOW_GLOBAL_STRIPE`]).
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
    /// Variant-domain track within [`Self::modality`].
    #[serde(default)]
    pub domain: CallsetDomain,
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
