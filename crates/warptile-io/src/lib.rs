//! `noodles` `VCF`/`GVCF`/`BCF` ingest & export, `rGFA` snarl mapper, Apache Arrow projection,
//! and direct PLINK 2 `.pgen` sparse `difflist` writer.
//!
//! * [`contig`]: bidirectional [`ContigRegistry`] mapping contig names to [`warptile_core::ContigId`].
//! * [`vcf_ingest`]: `noodles::vcf` (`VCFv4.2`–`v4.5` & `GVCF`) and `noodles::bcf` (`BCFv2.2`)
//!   readers producing immutable `.warp` capsules, [`warptile_core::CapsuleDeltaEvent`]s, and
//!   [`warptile_catalog::CallsetSubmission`]s.
//! * [`vcf_export`]: lossless single-callset `VCFv4.2`–`v4.5` & `BCFv2.2` reconstruction plus
//!   cohort summary `VCFv4.5`/`BCFv2.2` export (`AC`, `AN`, `AN_NON_STAR`, `STAR_AC`, `HOM_ALT`).
//! * [`rgfa`]: `rGFA` (`S`/`L`/`P`/`W`) snarl/walk parser and `GAF` walk + novel *de novo*
//!   assembly ingestion with GA4GH VRS `sha512t24u` digests and zero node-splitting.
//! * [`arrow_export`]: Apache Arrow v60 `RecordBatch` projection with `FieldId` selection,
//!   [`warptile_stripe::AlleleAnnotationTable`] consequence predicate pushdown, and `JSON` export.
//! * [`pgen`]: direct PLINK 2 mode `0x10` sparse `difflist` `.pgen`/`.pvar`/`.psam` writer and
//!   verification reader without dense `N × M` materialization.
#![forbid(unsafe_code)]

pub mod arrow_export;
pub mod contig;
pub mod pgen;
pub mod rgfa;
pub mod vcf_export;
pub mod vcf_ingest;
pub mod vcf_tags;

pub use arrow_export::{
    ArrowColumn, ArrowProjectionConfig, FIELD_AC, FIELD_AN_NON_STAR, FIELD_CONSEQUENCE,
    FIELD_HOM_ALT, FIELD_STAR_AC, consequence_class_name, decode_uid_hex, encode_uid_hex,
    project_capsule_to_record_batch, project_carriers_to_record_batch,
    project_locus_results_to_record_batch, record_batch_to_json, record_batch_to_json_string,
};
pub use contig::{ContigRegistry, canonical_human_contig_id, classify_contig_ploidy};
pub use pgen::{
    PGEN_DIFFLIST_GROUP_SIZE, PGEN_MAGIC, PGEN_MODE_VARIABLE, PGEN_VARIANTS_PER_BLOCK,
    PgenGenotype, PgenHeader, PgenSample, PgenSiteMeta, PgenVariantRecord,
    decode_pgen_variant_dosages, decode_pgen_variant_sparse, parse_pgen_header, write_pgen,
    write_plink2_fileset, write_psam, write_pvar,
};
pub use rgfa::{
    GafWalkRecord, NOVEL_PREVIEW_MAX_BP, RgfaGraph, RgfaLink, RgfaSegment, RgfaWalk, SnarlSite,
    ingest_gaf_walks, novel_assembly_record, parse_gaf_line, parse_gaf_path,
};
pub use vcf_export::{
    AdPlMode, CohortVariantSite, VcfExportOptions, export_capsule_bcf, export_capsule_vcf,
    export_capsule_vcf_to_string, export_cohort_summary_bcf, export_cohort_summary_from_results,
    export_cohort_summary_vcf, export_cohort_summary_vcf_to_string,
};
pub use vcf_ingest::{
    IngestedCallset, VcfIngestOptions, capsule_to_delete_deltas, capsule_to_insert_deltas,
    capsule_to_replace_deltas, ingest_bcf_reader, ingest_into_engine, ingest_vcf_or_bcf_path,
    ingest_vcf_reader, ingest_vcf_str, to_callset_submission,
};
