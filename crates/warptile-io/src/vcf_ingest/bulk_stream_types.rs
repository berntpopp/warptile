//! Public configuration and output types for window-chunked streaming bulk `VCF`/`BCF` ingestion.

use std::collections::BTreeMap;

use warptile_capsule::CallsetProvenanceDiff;
use warptile_catalog::{ColumnarWindow, Fact};
use warptile_core::{
    CallsetId, GlobalSubjectId, ModalitySlot, PartitionKind, StorageProfile, SubjectStripeId,
    WindowId,
};

use crate::vcf_export::CohortVariantSite;

/// Configuration for window-chunked streaming bulk `VCF`/`BCF` ingestion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StreamingBulkConfig {
    /// Completed `64 kb` windows accumulated per [`WindowFactChunk`]. Defaults to `1` (`64 kb`).
    pub chunk_windows: usize,
    /// Emit unencrypted `.warp` capsules with `MODE_FLAG_RAW_SECTIONS` so outer `.blob` v2
    /// shared-dictionary packing avoids double compression. Automatically forced to `false`
    /// whenever an [`warptile_core::EnvelopeCryptor`] is supplied. Defaults to `true`.
    pub raw_sections_for_pack: bool,
    /// Memory for finished parts of the capsules, after which they move to a temporary file if
    /// there may be one. Defaults to 256 MB.
    pub max_held_bytes: usize,
    /// Records of all samples after which finished windows are passed on. Above four times as many,
    /// records of unfinished windows are packed, which takes time but bounds the memory for dense
    /// regions and large cohorts. Defaults to 600,000.
    pub max_open_records: usize,
    /// Memory for facts of parsed windows that wait while the consumer is busy. Windows that wait
    /// are then passed on together. The parser stops at this limit, but with one window more, so
    /// it is always one window ahead. Defaults to 0.
    pub max_waiting_bytes: usize,
    /// Storage fidelity and axis-retention profile. When [`StorageProfile::is_locus_only`] is
    /// `true` (`LocusBcf` / `LocusGt`), Axis 1 `.warp` chunk sealing and capsule stitching are
    /// skipped completely and [`StreamingBulkOutput::capsules`] is returned empty.
    pub storage_profile: StorageProfile,
    /// Emit windows of genotype-only lines as [`WindowFactChunk::columns_by_stripe_window`].
    /// Applies to germline autosomal data in profiles without capsules. Defaults to `false`.
    pub columnar: bool,
    /// Identifier for a shared list of the file's lines ([`StreamingBulkOutput::site_list`]).
    /// Capsules then hold the exact genotype of their sample at every line. In the profile
    /// `locus-bcf`, the list only tells which genotypes have reads, and `locus-gt` has none.
    /// Defaults to `None`.
    pub site_list: Option<u64>,
}

impl Default for StreamingBulkConfig {
    fn default() -> Self {
        Self {
            chunk_windows: 1,
            raw_sections_for_pack: true,
            max_held_bytes: 256 * 1024 * 1024,
            max_open_records: 600_000,
            max_waiting_bytes: 0,
            storage_profile: StorageProfile::ClinicalDual,
            columnar: false,
            site_list: None,
        }
    }
}

/// Header-derived per-sample callset metadata produced before the first data chunk.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StreamedCallsetMeta {
    /// Original `VCF` sample column name (empty for sites-only inputs).
    pub sample_name: String,
    /// Immutable callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Sequencing/assay modality slot.
    pub modality: ModalitySlot,
    /// Germline vs. somatic callset partition.
    pub partition: PartitionKind,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
}

impl StreamedCallsetMeta {
    /// Converts into the 5-tuple accepted by `WarptileEngine::begin_bulk_window_ingest`.
    #[must_use]
    pub const fn as_meta_tuple(
        &self,
    ) -> (
        CallsetId,
        GlobalSubjectId,
        ModalitySlot,
        PartitionKind,
        Option<[u8; 32]>,
    ) {
        (
            self.callset_id,
            self.subject,
            self.modality,
            self.partition,
            Some(self.header_template_sha256),
        )
    }
}

/// Finalized single-file per-human `.warp` v1 capsule payload emitted at end-of-stream.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StreamedCapsule {
    /// Original `VCF` sample column name (empty for sites-only inputs).
    pub sample_name: String,
    /// Immutable callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Serialized immutable `.warp` v1 capsule bytes.
    pub capsule_bytes: Vec<u8>,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
    /// Per-callset header provenance diff.
    pub provenance: CallsetProvenanceDiff,
}

impl StreamedCapsule {
    /// Converts into the 3-tuple accepted by `BulkWindowIngestSession::finish_with_capsules`.
    #[must_use]
    pub fn into_payload_tuple(self) -> (CallsetId, GlobalSubjectId, Vec<u8>) {
        (self.callset_id, self.subject, self.capsule_bytes)
    }
}

/// One completed batch of `64 kb` genomic windows emitted during streaming bulk ingestion.
#[derive(Debug, Clone)]
pub struct WindowFactChunk {
    /// Zero-based sequential chunk index (`0, 1, 2, ...`).
    pub chunk_index: usize,
    /// Completed genomic windows covered by this chunk (ascending).
    pub windows: Vec<WindowId>,
    /// Derived facts partitioned by `(SubjectStripeId, WindowId)` for immediate compaction.
    pub facts_by_stripe_window: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    /// Windows stored as columns instead of facts, when [`StreamingBulkConfig::columnar`] is set.
    pub columns_by_stripe_window: BTreeMap<(SubjectStripeId, WindowId), ColumnarWindow>,
    /// Number of variant records processed in this chunk across all samples.
    pub record_count: usize,
    /// Number of coalesced reference blocks emitted in this chunk across all samples.
    pub ref_block_count: usize,
    /// Populated on chunk `0` with header-derived callset metadata.
    pub callsets_meta: Option<Vec<StreamedCallsetMeta>>,
}

/// Final summary and `.warp` capsule payloads returned by
/// [`super::stream_vcf_bulk_collapsing`].
#[derive(Debug, Clone)]
pub struct StreamingBulkOutput {
    /// Header-derived metadata for every sample callset in VCF column order.
    pub callsets_meta: Vec<StreamedCallsetMeta>,
    /// Finalized single-file `.warp` v1 capsule payloads (one per sample in dual-axis modes,
    /// empty when [`StorageProfile::is_locus_only`] is `true`).
    pub capsules: Vec<StreamedCapsule>,
    /// Deduplicated cohort variant sites collected via [`warptile_core::AlleleUidHashSet`].
    pub unique_sites: Vec<CohortVariantSite>,
    /// Encoded [`crate::SiteList`] of the file, if one was asked for.
    pub site_list: Option<Vec<u8>>,
    /// Total number of [`WindowFactChunk`] callbacks emitted.
    pub chunks_emitted: usize,
    /// Total variant records across all samples and windows.
    pub total_records: usize,
    /// Total coalesced reference blocks across all samples and windows.
    pub total_ref_blocks: usize,
}
