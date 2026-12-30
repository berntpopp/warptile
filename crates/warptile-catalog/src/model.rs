//! Public request/response types of the [`crate::engine::WarptileEngine`] facade.
//!
//! Functional consequence types ([`ConsequenceClass`], [`ConsequenceSet`],
//! [`CONSEQUENCE_CLASS_COUNT`]) are re-exported directly from [`warptile_core`] so every crate
//! in the workspace shares one canonical 9-class `u16` representation.

use serde::{Deserialize, Serialize};
use warptile_core::{
    AlleleUid, BlobPackId, COMMON_PLANE_THRESHOLD, CallsetDomain, CallsetId, CapsuleVariantRecord,
    ContigId, GlobalSubjectId, LocusAnSummary, LogMicroVaf, ModalitySlot, PartitionKind,
    PloidyException, PrecedenceOrder, ReferenceBlockInterval, SnapshotSeq,
    SpanningDeletionInterval, SubthresholdWitness, VariantClass,
};
pub use warptile_core::{CONSEQUENCE_CLASS_COUNT, ConsequenceClass, ConsequenceSet};
use warptile_stripe::PlaneKind;

use crate::blob_pack::CapsuleLocation;

/// Super-Tile-local allele plane selected by stripe carrier count (`k_stripe >= 512` vs `< 512`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub enum AllelePlane {
    /// `k_stripe >= 512` carriers (`WCMP` PBWT / LD-difflist / Roaring).
    Common,
    /// `k_stripe < 512` carriers (`WRAR` checkpointed v2 mini-blocks).
    Rare,
}

impl AllelePlane {
    /// Classifies a stripe-local carrier count.
    #[must_use]
    pub const fn classify(k_stripe: u32) -> Self {
        if k_stripe >= COMMON_PLANE_THRESHOLD {
            Self::Common
        } else {
            Self::Rare
        }
    }
}

impl From<PlaneKind> for AllelePlane {
    fn from(kind: PlaneKind) -> Self {
        match kind {
            PlaneKind::Common => Self::Common,
            PlaneKind::Rare => Self::Rare,
        }
    }
}

/// Plane assignment of one allele inside one compacted `.wtl` Super-Tile stripe.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlaneEntry {
    /// Selected plane.
    pub plane: AllelePlane,
    /// Distinct live germline carriers in the stripe at compaction time.
    pub k_stripe: u32,
}

/// Explicit per-subject ploidy override interval (`[start, end)`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct PloidyInterval {
    /// Contig index.
    pub contig: ContigId,
    /// Inclusive 0-based start.
    pub start_0based: u32,
    /// Exclusive 0-based end.
    pub end_0based_excl: u32,
    /// Copy-number override.
    pub exception: PloidyException,
}

/// One callset submitted for ingestion: opaque `.warp` capsule bytes plus its logical content.
#[derive(Debug, Clone, PartialEq)]
pub struct CallsetSubmission {
    /// Immutable callset identifier (must be globally unique).
    pub callset_id: CallsetId,
    /// Pseudonymized subject.
    pub subject: GlobalSubjectId,
    /// Technology slot.
    pub modality: ModalitySlot,
    /// Germline vs. somatic callset partition.
    pub partition: PartitionKind,
    /// Optional 32-byte SHA-256 of the deduplicated VCF header template.
    pub header_template_sha256: Option<[u8; 32]>,
    /// Opaque immutable `.warp` capsule bytes stored in a `.blob` pack.
    pub capsule_bytes: Vec<u8>,
    /// Variant records (single-allele capsule view).
    pub records: Vec<CapsuleVariantRecord>,
    /// Reblocked `<*>` reference intervals.
    pub ref_blocks: Vec<ReferenceBlockInterval>,
    /// Spanning deletion (`*`) intervals.
    pub spanning_deletions: Vec<SpanningDeletionInterval>,
    /// Sub-threshold alternate-read witnesses on `0/0` calls.
    pub witnesses: Vec<SubthresholdWitness>,
    /// Explicit ploidy exceptions.
    pub ploidy_exceptions: Vec<PloidyInterval>,
    /// Minimum alternate-read count required to synthesize a `SubthresholdWitness` from a `0/0`
    /// record (`1` by default for v0.2–v0.4 compatibility; `2` on `locus-bcf` unless overridden).
    pub min_witness_ad: u16,
    /// Variant-domain track within [`Self::modality`] (`CallsetDomain::All` by default).
    pub domain: CallsetDomain,
}

impl CallsetSubmission {
    /// Creates an empty submission for `(callset, subject, modality, partition)`.
    #[must_use]
    pub const fn new(
        callset_id: CallsetId,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        partition: PartitionKind,
    ) -> Self {
        Self {
            callset_id,
            subject,
            modality,
            partition,
            header_template_sha256: None,
            capsule_bytes: Vec::new(),
            records: Vec::new(),
            ref_blocks: Vec::new(),
            spanning_deletions: Vec::new(),
            witnesses: Vec::new(),
            ploidy_exceptions: Vec::new(),
            min_witness_ad: 1,
            domain: CallsetDomain::All,
        }
    }
}

/// Receipt returned by ingestion and replacement.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IngestReceipt {
    /// Ingested callset.
    pub callset_id: CallsetId,
    /// Capsule location in the `.blob` tier (`None` for locus-only ingests).
    pub location: Option<CapsuleLocation>,
    /// Pack sealed by this ingestion, if any.
    pub sealed_pack: Option<BlobPackId>,
    /// Number of `+` delta events appended to the `MemWAL`.
    pub added_events: u64,
    /// Number of `-` delta events appended to the `MemWAL` (replacement only).
    pub retracted_events: u64,
}

/// Locus query: a linear position, an optional allele, and the precedence class.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LocusQuery {
    /// Contig index.
    pub contig: ContigId,
    /// 0-based position.
    pub pos_0based: u32,
    /// Allele whose `AC` is computed (its anchor must start at `(contig, pos_0based)`).
    pub allele: Option<AlleleUid>,
    /// Variant class selecting the default modality precedence.
    pub class: VariantClass,
    /// Optional explicit precedence overriding the class default.
    pub precedence: Option<PrecedenceOrder>,
}

impl LocusQuery {
    /// Creates an `AN`-only query at `(contig, pos)` for `class`.
    #[must_use]
    pub const fn at(contig: ContigId, pos_0based: u32, class: VariantClass) -> Self {
        Self {
            contig,
            pos_0based,
            allele: None,
            class,
            precedence: None,
        }
    }

    /// Sets the allele whose allele count is computed.
    #[must_use]
    pub const fn with_allele(mut self, allele: AlleleUid) -> Self {
        self.allele = Some(allele);
        self
    }

    /// Effective modality precedence.
    #[must_use]
    pub const fn order(&self) -> PrecedenceOrder {
        match self.precedence {
            Some(p) => p,
            None => PrecedenceOrder::default_for_class(self.class),
        }
    }
}

/// Somatic-partition carrier reported separately from germline `AC`/`AN`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SomaticHit {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Log-scaled variant allele fraction.
    pub vaf: Option<LogMicroVaf>,
}

/// Pairwise cross-technology genotype concordance among callable modalities.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PairwiseConcordance {
    /// Number of `(subject, modality_a < modality_b)` pairs compared.
    pub compared_pairs: u64,
    /// Pairs agreeing on `(allele dosage, star dosage)`.
    pub concordant_pairs: u64,
    /// Subjects with at least one discordant pair (ascending).
    pub discordant_subjects: Vec<GlobalSubjectId>,
}

/// Exact locus aggregation result.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct LocusQueryResult {
    /// Contig queried.
    pub contig: ContigId,
    /// Position queried.
    pub pos_0based: u32,
    /// Allele queried.
    pub allele: Option<AlleleUid>,
    /// `AN` summary (non-star, star, total, callable subjects).
    pub an: LocusAnSummary,
    /// Germline allele count.
    pub ac: u64,
    /// Germline allele count restricted to `FILTER == PASS` calls.
    pub ac_pass: u64,
    /// Subjects with a hom-alt call.
    pub hom_alt_subjects: u64,
    /// Subjects with allele dosage `> 0`.
    pub carrier_subjects: u64,
    /// Resolved subjects excluded because their effective ploidy is `0`.
    pub zero_ploidy_subjects: u64,
    /// Subjects resolved by each `ModalitySlot` in the precedence cascade.
    pub resolved_by_modality: [u64; 8],
    /// Somatic carriers (never included in `AC`/`AN`).
    pub somatic: Vec<SomaticHit>,
    /// Cross-technology concordance.
    pub concordance: PairwiseConcordance,
}

/// One germline carrier resolved by the cascade.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct CarrierCall {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Resolving modality.
    pub modality: ModalitySlot,
    /// Allele dosage (clamped to non-star ploidy).
    pub dosage: u8,
    /// Hom-alt genotype flag.
    pub hom: bool,
    /// Phased genotype flag.
    pub phased: bool,
    /// `FILTER == PASS` flag.
    pub pass: bool,
    /// Genotype quality.
    pub gq: u8,
    /// Effective ploidy at the locus.
    pub ploidy: u8,
    /// Spanning-deletion (`*`) dosage at the locus.
    pub star_dosage: u8,
}

/// One sub-threshold witness hit.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct WitnessHit {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Witness payload.
    pub witness: SubthresholdWitness,
}

/// Lifecycle state of a registered callset.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CallsetStatus {
    /// Active and contributing to queries.
    Active,
    /// Retired by a `v1 -> v2` replacement.
    Replaced {
        /// Replacement callset.
        by: CallsetId,
    },
    /// Stored with its capsule, but not contributing: another callset of the slot is the current
    /// one, or none is.
    Kept,
    /// Deleted (retracted) by request.
    Deleted,
    /// Subject was GDPR crypto-shredded.
    Shredded,
}

impl CallsetStatus {
    /// Whether the callset is stored without contributing, and can become the current one.
    #[must_use]
    pub const fn is_set_aside(self) -> bool {
        matches!(self, Self::Kept | Self::Replaced { .. })
    }
}

/// High-level engine inventory.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct EngineSummary {
    /// Last committed snapshot sequence.
    pub committed_seq: Option<SnapshotSeq>,
    /// Active callsets.
    pub active_callsets: u64,
    /// All registered callsets (any status).
    pub total_callsets: u64,
    /// Callsets that are stored without contributing and can become the current one.
    #[serde(default)]
    pub set_aside_callsets: u64,
    /// Sealed `.blob` packs.
    pub sealed_packs: u64,
    /// Capsules buffered in the open pack.
    pub open_pack_capsules: u64,
    /// Buffered `MemWAL` entries (durable and pending).
    pub wal_entries: u64,
    /// Pending (not yet durable) `MemWAL` entries.
    pub pending_wal_entries: u64,
    /// Durable `MemWAL` segments referenced by the manifest.
    pub wal_segments: u64,
    /// Stripes with an MVCC vector.
    pub stripes: u64,
    /// Super-Tiles with compacted `.wtl` stripe state.
    pub super_tiles: u64,
    /// Tombstoned subject slots across stripes.
    pub tombstoned_subjects: u64,
    /// Crypto-shredded subjects.
    pub shredded_subjects: u64,
}
