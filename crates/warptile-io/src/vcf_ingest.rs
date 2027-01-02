//! `noodles` `VCFv4.2`–`v4.5` / `GVCF` / `BCFv2.2` ingestion into immutable `.warp` capsules
//! and [`WarptileEngine`] submissions.

mod align;
mod bcf_columns;
mod bcf_info;
mod bcf_records;
mod bulk;
mod bulk_chunks;
mod bulk_parse;
mod bulk_reads;
mod bulk_runs;
mod bulk_sparse;
mod bulk_stream;
mod bulk_stream_types;
mod cells;
mod collapse;
pub(crate) mod columns;
mod columns_calls;
mod columns_coverage;
mod columns_phase;
mod dosages;
mod fields;
mod format_fields;
mod genotype;
mod gt_planes;
pub(crate) mod held_capsules;
mod io_helpers;
mod locus_bcf;
mod multi_bulk;
mod multi_bulk_sweep;
mod normalize;
mod notes;
mod open_facts;
mod own_calls;
mod pieces;
mod pipeline;
mod record;
mod reference;
pub(crate) mod region;
mod region_bgzf;
pub(crate) mod sample_slots;
mod site;
mod site_index;
mod site_info;
pub(crate) mod source;
mod source_open;
mod spool;
mod sv;
mod sv_cluster;
pub(crate) mod swar_transpose;
mod text_cells;

pub use self::bulk_stream::{
    StreamedCallsetMeta, StreamedCapsule, StreamingBulkConfig, StreamingBulkOutput,
    WindowFactChunk, stream_vcf_bulk, stream_vcf_bulk_collapsing,
    stream_vcf_reader_bulk_collapsing,
};
pub use self::collapse::{collapse_hom_ref_blocks, collapse_hom_ref_blocks_with_min_ad};
pub use self::dosages::{
    AlleleDosages, DOSAGE_UNITS, DosageCounts, DosageField, dosage_field, read_dosages,
};
pub use self::multi_bulk::{
    DEFAULT_WAVE_FILES, PlannedFile, WaveOutput, inspect_vcf_headers, stream_vcf_wave_bulk,
    wave_file_limit,
};
pub use self::normalize::{
    NormalizedVariant, normalize_indel_with_ref, normalize_variant_on_genome,
};
pub use self::notes::{IngestNotes, SvCallMetric, SvFormatMetrics};
pub(crate) use self::record::ploidy_exception;
pub use self::reference::ReferenceGenome;
pub use self::region::{IngestRegion, separator_hint, validate_regions_against_header};
pub use self::source_open::{
    header_contigs, is_stdin_path, open_text, sample_count, sample_names, unusual_source,
};
pub use self::spool::{SpooledCallsets, spool_vcf_or_bcf_path};
pub(crate) use self::sv::compute_linear_allele_flags;
pub use self::sv::{
    DEFAULT_MAX_SPANNING_DEL_BP, SymbolicSvInput, normalize_alt_bytes, symbolic_span,
};
pub use self::sv_cluster::{
    ClusterCanonical, RawSvSite, SvClusterMap, build_sv_cluster_map, cluster_sv_sites,
    reciprocal_overlap, validate_sv_cluster_ro,
};
pub use held_capsules::HeldCapsules;

use std::collections::BTreeMap;
use std::io::{BufRead, Cursor, Read};
use std::path::Path;
use std::sync::Arc;

use noodles::bgzf;
use warptile_capsule::{
    CallsetProvenanceDiff, CapsuleDiffer, CapsuleMode, HeaderTemplateStore, WarpCapsuleData,
};
use warptile_catalog::{CallsetSubmission, IngestReceipt, WarptileEngine};
use warptile_core::{
    CallsetId, CapsuleDeltaEvent, CatalogEpochId, CoordSystemDigest, CoreError, EnvelopeCryptor,
    GlobalSubjectId, ModalitySlot, PartitionKind, StorageProfile,
};

use self::source::VariantSource;
use crate::contig::ContigRegistry;

/// Maximum permitted raw `VCF`/`BCF`/`BGZF` header byte length (`64 MiB`) preventing header OOM
/// bombs on untrusted streams.
pub const MAX_VCF_HEADER_BYTES: u64 = 64 * 1024 * 1024;

/// Configuration controlling `VCF`/`GVCF`/`BCF` ingestion into `.warp` capsules.
#[derive(Debug, Clone)]
pub struct VcfIngestOptions {
    /// Coordinate system digest (`seqcol` or `pggname`).
    pub coord_system: CoordSystemDigest,
    /// Starting [`CallsetId`] (multi-sample inputs increment sequentially per sample).
    pub base_callset_id: CallsetId,
    /// Starting [`GlobalSubjectId`] when `subject_overrides` lacks the sample name.
    pub base_subject_id: GlobalSubjectId,
    /// Optional explicit mapping from `VCF` sample name to [`GlobalSubjectId`].
    pub subject_overrides: BTreeMap<String, GlobalSubjectId>,
    /// Catalog epoch stamped into emitted capsules.
    pub catalog_epoch: CatalogEpochId,
    /// Sequencing/assay modality slot.
    pub modality: ModalitySlot,
    /// Capsule fidelity mode (`LosslessClinical` vs `QuantizedBiobank`).
    pub mode: CapsuleMode,
    /// Default partition (`GermlineDiploid` or `SomaticDisjoint`).
    pub partition: PartitionKind,
    /// Minimum depth threshold used to assign `CallabilityBand` on reference blocks.
    pub min_dp: u32,
    /// Strip site-level cohort `INFO` / vendor `FORMAT` `ext_tags` during multi-sample biobank
    /// cohort ingestion (preventing `N`-way duplication of cohort-wide `INFO` annotations across
    /// per-human `.warp` capsules while retaining all structural fields).
    pub strip_cohort_info: bool,
    /// Storage fidelity and axis-retention profile (`ClinicalDual`, `BiobankDual`, `LocusBcf`,
    /// or `LocusGt`).
    pub storage_profile: StorageProfile,
    /// Counts what could not be stored as written; clones of the options share the counters.
    pub notes: Arc<IngestNotes>,
    /// Genome to compare `REF` with and to align indels to, if given.
    pub reference: Option<Arc<ReferenceGenome>>,
    /// Optional 0-based half-open regions (`--region`) restricting ingested variants and clipping
    /// `<NON_REF>` reference blocks to region bounds.
    pub regions: Vec<IngestRegion>,
    /// Minimum alternate read depth (`AD_alt`) required to emit a hom-ref `SubthresholdWitness`.
    /// When `None`, defaults to `2` on `StorageProfile::LocusBcf` (#69) and `1` on dual-axis
    /// profiles (`clinical-dual`, `biobank-dual`).
    pub min_witness_ad: Option<u16>,
    /// Maximum symbolic `<DEL>` span in base pairs that emits inferred `Fact::Star` intervals
    /// (`DEFAULT_MAX_SPANNING_DEL_BP = 1_000_000`; `0` disables symbolic `<DEL>` `Fact::Star`
    /// expansion while preserving the `<DEL>` allele itself; `#86.2`).
    pub max_spanning_del_bp: u32,
    /// Optional deterministic reciprocal-overlap cohort SV cluster map (`--sv-cluster-ro`, `#87.2`).
    pub sv_cluster_map: Option<Arc<SvClusterMap>>,
}

impl VcfIngestOptions {
    /// Effective minimum alternate read count (`AD_alt`) required for a `SubthresholdWitness`.
    #[must_use]
    pub const fn effective_min_witness_ad(&self) -> u16 {
        match self.min_witness_ad {
            Some(v) => v,
            None => match self.storage_profile {
                StorageProfile::LocusBcf => {
                    warptile_core::SubthresholdWitness::DEFAULT_LOCUS_MIN_AD
                }
                StorageProfile::ClinicalDual
                | StorageProfile::BiobankDual
                | StorageProfile::LocusGt => 1,
            },
        }
    }
}

impl Default for VcfIngestOptions {
    fn default() -> Self {
        Self {
            coord_system: CoordSystemDigest::from_descriptor("GRCh38"),
            base_callset_id: CallsetId(1),
            base_subject_id: GlobalSubjectId(1),
            subject_overrides: BTreeMap::new(),
            catalog_epoch: CatalogEpochId(0),
            modality: ModalitySlot::HiFiWgs,
            mode: CapsuleMode::LosslessClinical,
            partition: PartitionKind::GermlineDiploid,
            min_dp: 1,
            strip_cohort_info: false,
            storage_profile: StorageProfile::ClinicalDual,
            notes: Arc::default(),
            reference: None,
            regions: Vec::new(),
            min_witness_ad: None,
            max_spanning_del_bp: DEFAULT_MAX_SPANNING_DEL_BP,
            sv_cluster_map: None,
        }
    }
}

/// Output produced for each sample column ingested from a `VCF`/`GVCF`/`BCF` stream.
#[derive(Debug, Clone, PartialEq)]
pub struct IngestedCallset {
    /// Original `VCF` sample column name (empty for sites-only inputs).
    pub sample_name: String,
    /// Complete in-memory `.warp` capsule data.
    pub data: WarpCapsuleData,
    /// Serialized immutable `.warp` v1 capsule bytes.
    pub capsule_bytes: Vec<u8>,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
    /// Per-callset header provenance diff.
    pub provenance: CallsetProvenanceDiff,
}

/// Ingests a `VCFv4.2`–`v4.5` or `GVCF` text stream into one [`IngestedCallset`] per sample.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on parse, bounded header, or
/// serialization failures.
pub fn ingest_vcf_reader<R: BufRead + Send>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader_inner(reader, options, false, header_store, contigs, cryptor)
}

/// Ingests a `VCFv4.2`–`v4.5` or `GVCF` stream while collapsing pure `0/0` (`ad_alt < 2 &&
/// vaf_bps < 300`, no somatic/heteroplasmy/methylation) calls directly into coalesced
/// [`ReferenceBlockInterval`](warptile_core::ReferenceBlockInterval)s and skipping uncallable `./.` germline calls.
///
/// # Errors
/// Propagates [`ingest_vcf_reader`] errors.
pub fn ingest_vcf_reader_collapsing<R: BufRead + Send>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader_inner(reader, options, true, header_store, contigs, cryptor)
}

fn ingest_vcf_reader_inner<R: BufRead + Send>(
    reader: R,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let source = VariantSource::from_vcf(reader)?;
    SpooledCallsets::parse(source, options, collapse_hom_ref, header_store, contigs)?
        .collect(cryptor)
}

/// Convenience wrapper ingesting a `VCF`/`GVCF` string slice.
///
/// # Errors
/// Propagates [`ingest_vcf_reader`] errors.
pub fn ingest_vcf_str(
    text: &str,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader(
        Cursor::new(text.as_bytes()),
        options,
        header_store,
        contigs,
        cryptor,
    )
}

/// Convenience wrapper ingesting a `VCF`/`GVCF` string slice while collapsing pure `0/0` calls
/// into coalesced [`ReferenceBlockInterval`](warptile_core::ReferenceBlockInterval)s.
///
/// # Errors
/// Propagates [`ingest_vcf_reader_collapsing`] errors.
pub fn ingest_vcf_str_collapsing(
    text: &str,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_vcf_reader_collapsing(
        Cursor::new(text.as_bytes()),
        options,
        header_store,
        contigs,
        cryptor,
    )
}

/// Ingests a `BCFv2.2` (`BGZF`-compressed) stream into one [`IngestedCallset`] per sample.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on `BCF` header/record parse or
/// serialization failures.
pub fn ingest_bcf_reader<R: Read + Send>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_bcf_reader_inner(reader, options, false, header_store, contigs, cryptor)
}

/// Ingests a `BCFv2.2` stream while collapsing pure `0/0` calls into coalesced
/// [`ReferenceBlockInterval`](warptile_core::ReferenceBlockInterval)s.
///
/// # Errors
/// Propagates [`ingest_bcf_reader`] errors.
pub fn ingest_bcf_reader_collapsing<R: Read + Send>(
    reader: R,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_bcf_reader_inner(reader, options, true, header_store, contigs, cryptor)
}

fn ingest_bcf_reader_inner<R: Read + Send>(
    reader: R,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    let source = VariantSource::from_bcf(bgzf::io::Reader::new(reader))?;
    SpooledCallsets::parse(source, options, collapse_hom_ref, header_store, contigs)?
        .collect(cryptor)
}

/// Detects plain `VCF`, `BGZF`-compressed `VCF` (`.vcf.gz`), or `BCFv2.2` (`.bcf`) by content and
/// ingests the file. Prefer [`spool_vcf_or_bcf_path`] for large multi-sample files.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors or propagates reader errors.
pub fn ingest_vcf_or_bcf_path(
    path: &Path,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_path_inner(path, options, false, header_store, contigs, cryptor)
}

/// Auto-detects `VCF`, `.vcf.gz`, or `.bcf` and ingests while collapsing pure `0/0` calls into
/// coalesced [`ReferenceBlockInterval`](warptile_core::ReferenceBlockInterval)s.
///
/// # Errors
/// Propagates [`ingest_vcf_or_bcf_path`] errors.
pub fn ingest_vcf_or_bcf_path_collapsing(
    path: &Path,
    options: &VcfIngestOptions,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    ingest_path_inner(path, options, true, header_store, contigs, cryptor)
}

fn ingest_path_inner(
    path: &Path,
    options: &VcfIngestOptions,
    collapse_hom_ref: bool,
    header_store: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<IngestedCallset>, CoreError> {
    spool_vcf_or_bcf_path(path, options, collapse_hom_ref, header_store, contigs)?.collect(cryptor)
}

/// Converts a [`WarpCapsuleData`] into sorted `+1` insertion [`CapsuleDeltaEvent`]s.
///
/// # Errors
/// Propagates [`CapsuleDiffer::diff_insert`] errors.
pub fn capsule_to_insert_deltas(
    data: &WarpCapsuleData,
) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
    CapsuleDiffer::diff_insert(data)
}

/// Converts two capsule versions (`v1 -> v2`) into minimal symmetric-diff [`CapsuleDeltaEvent`]s.
///
/// # Errors
/// Propagates [`CapsuleDiffer::diff_replace`] errors.
pub fn capsule_to_replace_deltas(
    v1: &WarpCapsuleData,
    v2: &WarpCapsuleData,
) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
    CapsuleDiffer::diff_replace(v1, v2)
}

/// Converts a retired [`WarpCapsuleData`] into sorted `-1` retraction [`CapsuleDeltaEvent`]s.
///
/// # Errors
/// Propagates [`CapsuleDiffer::diff_delete`] errors.
pub fn capsule_to_delete_deltas(v1: &WarpCapsuleData) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
    CapsuleDiffer::diff_delete(v1)
}

/// Converts an [`IngestedCallset`] into a [`CallsetSubmission`] by borrowing (cloning buffers).
#[must_use]
pub fn to_callset_submission(ingested: &IngestedCallset) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(
        ingested.data.callset_id,
        ingested.data.subject,
        ingested.data.modality,
        ingested.data.partition,
    );
    sub.header_template_sha256 = Some(ingested.header_template_sha256);
    sub.capsule_bytes.clone_from(&ingested.capsule_bytes);
    sub.records.clone_from(&ingested.data.records);
    sub.ref_blocks.clone_from(&ingested.data.ref_blocks);
    sub.spanning_deletions
        .clone_from(&ingested.data.spanning_deletions);
    sub.witnesses.clone_from(&ingested.data.witnesses);
    sub
}

/// Converts an owned [`IngestedCallset`] into a [`CallsetSubmission`] with zero buffer clones.
#[must_use]
pub fn into_callset_submission(ingested: IngestedCallset) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(
        ingested.data.callset_id,
        ingested.data.subject,
        ingested.data.modality,
        ingested.data.partition,
    );
    sub.header_template_sha256 = Some(ingested.header_template_sha256);
    sub.capsule_bytes = ingested.capsule_bytes;
    sub.records = ingested.data.records;
    sub.ref_blocks = ingested.data.ref_blocks;
    sub.spanning_deletions = ingested.data.spanning_deletions;
    sub.witnesses = ingested.data.witnesses;
    sub
}

/// Ingests every [`IngestedCallset`] into `engine`, returning one [`IngestReceipt`] per callset.
///
/// # Errors
/// Propagates [`WarptileEngine::ingest_callset`] errors.
pub async fn ingest_into_engine(
    engine: &mut WarptileEngine,
    ingested: &[IngestedCallset],
) -> Result<Vec<IngestReceipt>, CoreError> {
    let mut receipts = Vec::with_capacity(ingested.len());
    for callset in ingested {
        let receipt = engine
            .ingest_callset(to_callset_submission(callset))
            .await?;
        receipts.push(receipt);
    }
    Ok(receipts)
}

/// Consumes `ingested` by value and streams each callset into `engine` with zero buffer clones,
/// freeing each [`IngestedCallset`] immediately after submission.
///
/// # Errors
/// Propagates [`WarptileEngine::ingest_callset`] errors.
pub async fn ingest_owned_into_engine(
    engine: &mut WarptileEngine,
    ingested: Vec<IngestedCallset>,
) -> Result<Vec<IngestReceipt>, CoreError> {
    let mut receipts = Vec::with_capacity(ingested.len());
    for callset in ingested {
        let receipt = engine
            .ingest_callset(into_callset_submission(callset))
            .await?;
        receipts.push(receipt);
    }
    Ok(receipts)
}
