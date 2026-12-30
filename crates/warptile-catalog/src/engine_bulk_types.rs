//! Lightweight callset metadata and capsule payload DTOs for [`super::BulkWindowIngestSession`].

use warptile_core::{CallsetDomain, CallsetId, GlobalSubjectId, ModalitySlot, PartitionKind};

use crate::model::CallsetSubmission;

/// Summary metrics returned by [`crate::WarptileEngine::ingest_bulk_and_compact`] and
/// [`super::BulkWindowIngestSession`].
#[derive(Debug, Clone, Default)]
pub struct BulkIngestReport {
    /// Committed MVCC manifest snapshot sequence number.
    pub committed_seq: u64,
    /// Number of callsets ingested in the batch.
    pub callset_count: usize,
    /// Total variant records across all submitted callsets.
    pub total_records: usize,
    /// Total reference callability blocks across all submitted callsets.
    pub total_ref_blocks: usize,
    /// Total derived window facts folded directly into `.wtl` Super-Tiles.
    pub total_added_events: u64,
    /// Number of subject stripes compacted in this transaction.
    pub compacted_stripes: usize,
    /// Wall-clock milliseconds spent sealing capsules and uploading `.blob` packs.
    pub seal_and_pack_ms: f64,
    /// Wall-clock milliseconds spent deriving window facts and building `.wtl` tiles.
    pub fact_and_compact_ms: f64,
    /// Wall-clock milliseconds spent uploading `.wtl`/`.wtl.col` objects and committing CAS.
    pub upload_and_commit_ms: f64,
}

/// Lightweight callset registration metadata for [`crate::WarptileEngine::begin_bulk_window_ingest`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BulkCallsetMeta {
    /// Immutable globally unique callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Technology/assay modality slot.
    pub modality: ModalitySlot,
    /// Germline vs. somatic partition.
    pub partition: PartitionKind,
    /// Optional 32-byte SHA-256 of the deduplicated VCF header template.
    pub header_template_sha256: Option<[u8; 32]>,
    /// Variant-domain track within [`Self::modality`].
    pub domain: CallsetDomain,
}

impl BulkCallsetMeta {
    /// Sets the variant-domain track (`All`, `SvReadDepth`, or `SvSplitRead`).
    #[must_use]
    pub const fn with_domain(mut self, domain: CallsetDomain) -> Self {
        self.domain = domain;
        self
    }
}

type MetaTuple = (
    CallsetId,
    GlobalSubjectId,
    ModalitySlot,
    PartitionKind,
    Option<[u8; 32]>,
);

impl From<MetaTuple> for BulkCallsetMeta {
    fn from((callset_id, subject, modality, partition, header_template_sha256): MetaTuple) -> Self {
        Self {
            callset_id,
            subject,
            modality,
            partition,
            header_template_sha256,
            domain: CallsetDomain::All,
        }
    }
}

impl From<&CallsetSubmission> for BulkCallsetMeta {
    fn from(s: &CallsetSubmission) -> Self {
        Self::from((
            s.callset_id,
            s.subject,
            s.modality,
            s.partition,
            s.header_template_sha256,
        ))
        .with_domain(s.domain)
    }
}

/// Sealed or cleartext `.warp` capsule payload submitted to [`super::BulkWindowIngestSession`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BulkCapsulePayload {
    /// Immutable callset identifier matching a registered [`BulkCallsetMeta`].
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier matching the registered metadata.
    pub subject: GlobalSubjectId,
    /// Raw or pre-encrypted `.warp` v1 capsule bytes.
    pub capsule_bytes: Vec<u8>,
}

impl From<(CallsetId, GlobalSubjectId, Vec<u8>)> for BulkCapsulePayload {
    fn from((callset_id, subject, capsule_bytes): (CallsetId, GlobalSubjectId, Vec<u8>)) -> Self {
        Self {
            callset_id,
            subject,
            capsule_bytes,
        }
    }
}

impl From<CallsetSubmission> for BulkCapsulePayload {
    fn from(s: CallsetSubmission) -> Self {
        Self::from((s.callset_id, s.subject, s.capsule_bytes))
    }
}
