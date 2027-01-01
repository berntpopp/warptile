//! `noodles` `VCF`/`GVCF`/`BCF` ingest & export, `rGFA` bidirected snarl mapper, Apache Arrow
//! streaming projection, and spec-exact PLINK 2 `.pgen` writer & bounded reader.
//!
//! * [`contig`]: bidirectional [`ContigRegistry`] mapping contig names (with `1 <-> chr1`,
//!   `MT <-> chrM`, `X <-> chrX`, `Y <-> chrY` aliasing) to [`warptile_core::ContigId`].
//! * [`vcf_ingest`]: bounded `noodles::vcf` (`VCFv4.2`–`v4.5` & `GVCF`) and `noodles::bcf`
//!   (`BCFv2.2`) readers producing immutable `.warp` capsules, [`warptile_core::CapsuleDeltaEvent`]s,
//!   and [`warptile_catalog::CallsetSubmission`]s.
//! * [`vcf_export`]: lossless single-callset `VCFv4.2`–`v4.5` & `BCFv2.2` reconstruction plus
//!   cohort summary `VCFv4.5`/`BCFv2.2` export (`AC`, `AN`, `AN_NON_STAR`, `STAR_AC`, `HOM_ALT`).
//! * [`rgfa`]: `rGFA` (`S`/`L`/`P`/`W`) bidirected per-contig snarl/walk parser and `-`-strand
//!   aware `GAF` walk + novel *de novo* assembly ingestion with GA4GH VRS `sha512t24u` digests and
//!   zero node-splitting.
//! * [`arrow_export`]: Apache Arrow v60 `RecordBatch` and `8,192`-row streaming projection with
//!   `FieldId` selection, [`warptile_stripe::AlleleAnnotationTable`] consequence predicate
//!   pushdown, haploid/`*` `GT` formatting, and `JSON` export.
//! * [`pgen`]: spec-exact PLINK 2 mode `0x10` (`vrtype` `{0, 4, 6, 7}`) `.pgen`/`.pvar`/`.psam`
//!   writer and OOM-hardened verification reader.
//! * [`vcz`]: spec-compliant VCF Zarr v2 (`vcz`, Czech et al. *`GigaScience`* 2025) directory store
//!   exporter with Zstd + lossless byte-shuffle + optional `BitRound` dosages and bounded reader.
#![forbid(unsafe_code)]

#[cfg(feature = "bgzf-libdeflate")]
use noodles_bgzf as _;

pub mod arrow_export;
pub mod bgen;
pub mod bgen_ingest;
pub mod bgen_stream;
mod bgen_stream_window;
mod bgen_write;
pub mod contig;
pub mod gbz;
pub mod gbz_vg;
mod gbz_vg_sds;
pub mod meth_v2;
pub mod paf_assembly;
pub mod pgen;
pub mod rgfa;
pub mod site_list;
pub mod stored_callset;
pub mod tabix_remote;
pub mod vcf_export;
mod vcf_header;
pub mod vcf_ingest;
pub mod vcf_tags;
pub mod vcz;

pub use arrow_export::{
    ArrowColumn, ArrowProjectionConfig, ArrowRecordBatchReader, CapsuleArrowBatchIter,
    CarrierArrowBatchIter, DEFAULT_ARROW_BATCH_ROWS, FIELD_AC, FIELD_AN_NON_STAR,
    FIELD_CONSEQUENCE, FIELD_HOM_ALT, FIELD_STAR_AC, LocusArrowBatchIter, ParquetCompression,
    ParquetExportOptions, build_projection_schema, consequence_class_name, decode_uid_hex,
    encode_uid_hex, export_arrow_batch, export_arrow_batches, export_carrier_arrow_batches,
    export_locus_arrow_batches, format_capsule_record_gt, format_carrier_gt,
    project_capsule_to_record_batch, project_carriers_to_record_batch,
    project_locus_results_to_record_batch, record_batch_to_json, record_batch_to_json_string,
    write_arrow_ipc_batches, write_parquet_batches,
};
pub use bgen::{
    BGEN_FLAG_ZLIB, BGEN_V12_ZLIB_FLAGS, BgenFile, BgenGenotypeProb, BgenHeader, BgenVariantRecord,
    read_bgen_v12, write_bgen_v12,
};
pub use bgen_ingest::{
    BgenCompression, BgenSample, DEFAULT_RESIDUAL_THRESHOLD, ImputedIngestOutput,
    VariantInfoSummary, bgen_to_dosage_column, ingest_bgen_file, mach_info_r2,
    parse_bgen_sample_file, write_bgen_v12_with_compression,
};
pub use bgen_stream::{
    ImputedStreamStats, StreamedImputedChunk, StreamedImputedOutput, stream_bgen_file,
};
pub use contig::{ContigRegistry, canonical_human_contig_id, classify_contig_ploidy};
pub use gbz::{
    GBZ_SECTION_GBWT, GBZ_SECTION_GRAPH, GBZ_VERSION, GbzGraph, GbzSegmentMeta, GbzTag,
    MAGIC_WARP_GBZ_V1, MAX_GBZ_DECOMPRESSED_BYTES, VG_GBZ_MAGIC_U32,
};
pub use gbz_vg::{VG_GBWT_MAGIC_U32, VG_GRAPH_MAGIC_U32, VG_META_MAGIC_U32, decode_vg_gbz};
pub use paf_assembly::{
    DEFAULT_PAF_MIN_MAPQ, PafAssemblyIngestResult, PafAssemblyOptions, ingest_paf_assembly,
    parse_flagger_qv_bed, read_fasta_contigs,
};
pub use pgen::{
    PGEN_DIFFLIST_GROUP_SIZE, PGEN_DOSAGE_MAX_U16, PGEN_DOSAGE_MISSING_U16, PGEN_DOSAGE_SCALE,
    PGEN_MAGIC, PGEN_MAX_SAMPLE_CT, PGEN_MAX_VARIANT_CT, PGEN_MODE_FIXED_DOSAGE,
    PGEN_MODE_FIXED_HARDCALL, PGEN_MODE_VARIABLE, PGEN_VARIANTS_PER_BLOCK,
    PGEN_VRTYPE_DOSAGE_DENSE, PGEN_VRTYPE_DOSAGE_PRESENT, PGEN_VRTYPE_DOSAGE_SPARSE, PgenGenotype,
    PgenHeader, PgenHetPhase, PgenIndex, PgenSample, PgenSiteMeta, PgenVariantRecord,
    decode_pgen_dosage_u16, decode_pgen_variant_dosages, decode_pgen_variant_imputed_dosages,
    decode_pgen_variant_sparse, encode_pgen_dosage_u16, encode_pgen_genotypes,
    encode_pgen_phased_genotypes, encode_pgen_planes, ingest_pgen_fileset, parse_pgen_header,
    parse_psam_or_fam, parse_pvar_or_bim, pgen_to_dosage_column, sanitize_plink_token,
    stream_pgen_fileset, write_pgen, write_pgen_dosage_0x03, write_pgen_dosage_0x10,
    write_pgen_fixed_0x02, write_plink2_fileset, write_psam, write_pvar, write_pvar_header,
    write_pvar_row,
};
pub use rgfa::{
    GafWalkRecord, MAX_RGFA_LINE_BYTES, NOVEL_PREVIEW_MAX_BP, RgfaGraph, RgfaLink, RgfaSegment,
    RgfaWalk, SnarlSite, ingest_gaf_reader, ingest_gaf_walks, novel_assembly_record,
    parse_gaf_line, parse_gaf_path,
};
pub use site_list::{
    AlleleReads, ListedSite, MAGIC_SITE_LIST_V1, SiteList, SiteListBuilder, SiteReads,
};
pub use stored_callset::{ContigCalls, ListedPositions, StoredCall, StoredCallset};
pub use tabix_remote::{
    HttpRangeSource, ObjectStoreRangeSource, RemoteBgzfBodyStream, RemoteBgzfStream,
    RemoteByteRangeSource, RemoteSliceStats, RemoteSlicedBgzf, fetch_remote_bgzf_header,
    is_remote_input_uri, open_remote_indexed_bgzf, slice_remote_indexed_bgzf,
};
pub use vcf_export::{
    AdPlMode, CallsetExport, CohortSample, CohortVariantSite, CohortVcfFormat, CohortVcfOptions,
    CohortVcfWriter, FileIndex, IndexFormat, ParallelBgzf, VcfExportOptions, call_width,
    export_capsule_bcf, export_capsule_vcf, export_capsule_vcf_bgzf, export_capsule_vcf_to_string,
    export_cohort_summary_bcf, export_cohort_summary_vcf, export_cohort_summary_vcf_to_string,
    site_batches,
};
pub use vcf_ingest::{
    AlleleDosages, DEFAULT_MAX_SPANNING_DEL_BP, DOSAGE_UNITS, DosageCounts, DosageField,
    SvClusterMap, build_sv_cluster_map, dosage_field, read_dosages, validate_sv_cluster_ro,
};
pub use vcf_ingest::{
    DEFAULT_WAVE_FILES, HeldCapsules, IngestNotes, IngestedCallset, MAX_VCF_HEADER_BYTES,
    PlannedFile, ReferenceGenome, SpooledCallsets, StreamedCallsetMeta, StreamedCapsule,
    StreamingBulkConfig, StreamingBulkOutput, SvCallMetric, SvFormatMetrics, VcfIngestOptions,
    WaveOutput, WindowFactChunk, capsule_to_delete_deltas, capsule_to_insert_deltas,
    capsule_to_replace_deltas, collapse_hom_ref_blocks, collapse_hom_ref_blocks_with_min_ad,
    ingest_bcf_reader, ingest_bcf_reader_collapsing, ingest_into_engine, ingest_owned_into_engine,
    ingest_vcf_or_bcf_path, ingest_vcf_or_bcf_path_collapsing, ingest_vcf_reader,
    ingest_vcf_reader_collapsing, ingest_vcf_str, ingest_vcf_str_collapsing, inspect_vcf_headers,
    into_callset_submission, spool_vcf_or_bcf_path, stream_vcf_bulk, stream_vcf_bulk_collapsing,
    stream_vcf_reader_bulk_collapsing, stream_vcf_wave_bulk, to_callset_submission,
    wave_file_limit,
};
pub use vcf_ingest::{
    IngestRegion, NormalizedVariant, SymbolicSvInput, header_contigs, is_stdin_path,
    normalize_alt_bytes, normalize_indel_with_ref, normalize_variant_on_genome, open_text,
    sample_count, sample_names, separator_hint, symbolic_span, unusual_source,
    validate_regions_against_header,
};
pub use vcz::{
    VCZ_COMPRESSOR_ZSTD, VCZ_FILTER_BYTE_SHUFFLE, VCZ_MAX_ALLELES, VCZ_MAX_CHUNK_BYTES,
    VCZ_MAX_META_BYTES, VCZ_MAX_PLOIDY, VCZ_MAX_SAMPLES, VCZ_MAX_STRING_WIDTH, VCZ_MAX_TOTAL_CALLS,
    VCZ_MAX_VARIANTS, VCZ_SCHEMA_VERSION, VczDataset, VczExportOptions, VczExportReport, VczRow,
    VczSite, VczStreamingWriter, VczVariantRecord, read_vcz_store, write_vcz_store,
};
