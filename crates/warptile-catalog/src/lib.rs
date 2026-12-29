//! Atomic CAS MVCC manifest with hierarchical KV partitions, `.blob` pack manager, inline/Puffin
//! MVCC deletion vectors, stripe-sharded durable `MemWAL` with bounded L0 backpressure,
//! 5%-threshold single-stripe `.wtl` compactor, lazy `SuperTileView<Bytes>` LRU cache,
//! `EnvelopeCryptor` GDPR crypto-shredding + GC, and unified [`WarptileEngine`] facade.
#![forbid(unsafe_code)]

pub mod allele_pages;
pub mod analytics;
mod analytics_allele_test;
mod analytics_ancestry;
mod analytics_batch;
mod analytics_blocks;
mod analytics_case_control;
mod analytics_clans;
mod analytics_close;
mod analytics_clump;
pub mod analytics_cna;
mod analytics_columns;
mod analytics_condition;
pub mod analytics_cosmic;
mod analytics_covariates;
mod analytics_dense;
mod analytics_depth;
mod analytics_depth_levels;
mod analytics_diagnose;
mod analytics_diagnose_hpo;
mod analytics_dosages;
mod analytics_elimination;
mod analytics_firth;
mod analytics_firth_near;
mod analytics_firth_rare;
mod analytics_folds;
mod analytics_genes;
mod analytics_group_condition;
mod analytics_group_members;
mod analytics_group_reads;
mod analytics_groups;
mod analytics_gwas;
mod analytics_heteroplasmy;
mod analytics_kernel;
mod analytics_kinship;
mod analytics_kinship_tile;
mod analytics_least;
mod analytics_linalg;
mod analytics_loco;
mod analytics_loco_memory;
mod analytics_loco_sites;
mod analytics_matmul;
mod analytics_meta;
mod analytics_meth;
mod analytics_model;
mod analytics_null;
mod analytics_orders;
mod analytics_pca;
mod analytics_pca_basis;
mod analytics_pca_project;
mod analytics_pcg;
mod analytics_planes;
pub mod analytics_pon;
mod analytics_projection;
mod analytics_prune;
mod analytics_quadratic;
mod analytics_relatives;
mod analytics_ridge;
mod analytics_ridge_combine;
mod analytics_sbat;
mod analytics_screen;
mod analytics_sex;
mod analytics_shared;
mod analytics_singles;
mod analytics_site_planes;
mod analytics_site_sums;
mod analytics_sites;
pub mod analytics_somatic;
mod analytics_spa;
mod analytics_spa_cox;
mod analytics_spa_gxe;
mod analytics_sparse;
mod analytics_staar;
mod analytics_stats;
mod analytics_subset_sums;
pub mod analytics_svqtl;
mod analytics_table;
mod analytics_tr;
mod analytics_trios;
mod analytics_upd;
pub mod beacon;
mod beacon_types;
pub mod blob_pack;
mod blob_pack_manager;
mod blob_pack_rewrite;
mod call_filter;
mod callset_page;
mod callset_stored;
mod callset_table;
mod carriers;
mod catalog_meta;
mod columns;
mod commit_guard;
mod compact_pages;
pub mod compactor;
mod conditional_put;
pub mod deletion_vectors;
pub mod disk_cache;
mod disk_cache_index;
pub mod engine;
mod engine_admin;
mod engine_batch;
mod engine_bulk;
mod engine_capsules;
mod engine_carried;
mod engine_cleanup;
mod engine_commit;
mod engine_compact;
mod engine_forget;
mod engine_gc;
mod engine_meta_catalog;
mod engine_ops;
mod engine_rebase;
mod engine_recover;
mod engine_repack;
mod engine_replay;
mod engine_rewrite;
mod engine_scrub;
mod engine_shred;
mod engine_slot_capsules;
mod engine_summary;
mod engine_versions;
mod engine_writer;
pub mod facts;
mod facts_differ;
mod facts_fold;
mod facts_own;
mod facts_phase;
mod facts_ploidy;
mod facts_runs;
mod facts_star;
pub mod frame;
mod genotype_scanner;
mod hidden_slots;
mod hmm;
pub mod hoisted_coalesce;
pub mod hoisted_range;
mod karyotype_block;
mod karyotype_table;
mod kept_facts;
pub mod kv;
mod kv_object_store;
mod local_files;
pub mod lsm_summary;
pub mod manifest;
pub mod manifest_directory;
mod manifest_manager;
pub mod memwal;
mod memwal_fast_entry;
mod memwal_segment;
pub mod meta_catalog;
pub mod model;
mod ordered;
mod pack_files;
mod pack_table;
mod packed;
mod partition_pointers;
pub mod partitions;
pub mod query;
mod query_bits;
mod query_called;
mod query_carriers;
mod query_eval;
mod query_genotypes;
mod query_overlay;
mod query_own;
mod query_people;
mod query_phase;
pub mod query_region;
mod query_resolve;
mod query_stripe;
mod query_window;
pub mod shard_staging;
mod shared_objects;
mod slot_swaps;
mod store_lease;
pub mod store_uri;
pub mod store_uri_s3;
mod store_uri_s3_wire;
mod stored_facts;
mod subject_facts;
mod tile_assembled;
mod tile_aux;
mod tile_bucket;
pub mod tile_cache;
mod tile_calls;
pub mod tile_codec;
mod tile_exchange;
mod tile_extract;
mod tile_fetch;
mod tile_pages;
pub mod tile_parts;
mod tile_range_cache;
mod tile_range_query;
mod tile_read_ahead;
mod tile_writer;
mod uncompacted_counts;
mod vector_pages;
mod window_handover;
mod window_summary;
mod window_summary_add;
mod window_summary_carry;
mod window_summary_change;
mod window_summary_extend;
mod window_summary_inputs;
mod window_summary_stripes;
mod window_summary_wire;
mod window_track;

pub use allele_pages::{
    AlleleMetadataPage, CatalogAlleleRecord, CatalogSampleRecord, MAGIC_ALLELE_PAGE_V1,
    MAGIC_SAMPLE_PAGE_V1, MAX_PAGE_BYTES, SampleMetadataPage,
};
pub use analytics::{
    PrsCohortReport, PrsWeightEntry, RohParams, RohPreset, RohReport, RohRequest, RohSegment,
    SubjectPrsScore,
};
pub use analytics_ancestry::{AncestryModel, AncestryPlace, AncestryReference, HierarchicalPlace};
pub use analytics_case_control::{
    CaseControlCounts, CaseControlTest, FirthAccuracy, GroupCounts, TraitKind,
};
pub use analytics_clump::{Clump, ClumpRule};
pub use analytics_cna::{
    CnaCallerConfig, CnaMarkerBin, CnaReport, CnaSegment, CnaState, call_cna_segments,
};
pub use analytics_cosmic::{
    COSMIC_GENOME_BUILD, COSMIC_TABLE_SHA256, COSMIC_VERSION, CosmicDecompositionReport,
    CosmicSignature, SBS6_CLASSES, SBS96_CHANNELS, SignatureExposure, builtin_cosmic_sbs96,
    decompose_sbs96_nnls, decompose_sbs96_nnls_with_metadata, parse_cosmic_sbs96_tsv,
    parse_sbs96_label, sbs96_channel_index, sbs96_channel_label, tally_sbs96_spectrum,
};
pub use analytics_covariates::{AdjustedGwas, GwasCovariates};
pub use analytics_depth::{CoverageChange, DepthFilter};
pub use analytics_depth_levels::{DepthLevelChange, DepthLevels, MAX_DEPTH_LEVELS};
pub use analytics_diagnose::{
    DiagnoseAlleleAnnotation, DiagnoseCandidate, DiagnoseParams, DiagnoseReport, DiagnoseRequest,
    InheritanceClass, PedigreeSanity, ProbandPhaseMap,
};
pub use analytics_diagnose_hpo::{
    GeneHpoMatch, HpoPrioritizer, PhenopacketQuery, normalize_hpo_id,
};
pub use analytics_dosages::{DosageSource, DosageSummary, DosageWindow};
pub use analytics_genes::{
    GeneAllele, GeneGroup, GenePlan, GeneTest, GeneTestOptions, cauchy_combination,
};
pub use analytics_group_condition::{AlleleGenotype, GenotypeCondition, GroupVerdict};
pub use analytics_group_members::AlleleTally;
pub use analytics_group_reads::{KnownReads, KnownReadsByAllele, OpenSubjects};
pub use analytics_groups::{AlleleGroupCounts, GroupCount, GroupPlan, GroupTest, OpenGenotype};
pub use analytics_gwas::{GwasPlan, GwasRegion, GwasSite, GwasSiteScore, GwasTraitResult};
pub use analytics_heteroplasmy::PairFractions;
pub use analytics_kinship::{Kinship, KinshipOptions, KinshipPair, KinshipPlan};
pub use analytics_loco::{LocoOptions, LocoPrediction};
pub use analytics_matmul::{BatchPrsOutput, BatchPrsTraitSpec, PrsOptions};
pub use analytics_meta::{
    CovEntry, GeneSummary, MAX_META_VARIANTS, MetaGeneOptions, MetaGeneResult, VariantSummary,
    meta_analyze_gene, meta_analyze_gene_checked,
};
pub use analytics_meth::{
    HaplotypeTrack, MAGIC_METH_V1, MethCatalog, MethModKind, MethQueryOptions, MethRegion,
    MethRegionSummary, MethSampleTrack, MethSite, MethTrackKey, TrackRegionStats, parse_bedmethyl,
    parse_bedmethyl_reader,
};
pub use analytics_model::GeneticModel;
pub use analytics_pca::{Pca, PcaLoadings, PcaOptions};
pub use analytics_pca_project::Projection;
pub use analytics_pon::{
    MAGIC_PON_V1, NormalSiteObservation, PanelOfNormals, PonBuildConfig, canonical_pon_allele_uid,
};
pub use analytics_prune::{PruneWindow, Pruned, Pruning};
pub use analytics_relatives::{RelatedPair, RelativesReport, relatives_memory_budget};
pub use analytics_sex::{SexEvidence, SexGenotypes};
pub use analytics_site_planes::{AllelesByWindow, SiteLimits, SitePlan, allele_window};
pub use analytics_somatic::{
    FilteredSomaticCall, SomaticCallEvidence, SomaticFilterConfig, SomaticFilterFlag, SpecimenRole,
    TmbReport, TumorNormalPair, compute_tmb, filter_somatic_calls,
};
pub use analytics_spa::DEFAULT_FIRTH_P_THRESHOLD;
pub use analytics_spa_cox::{CoxNullModel, GwasSurvivalSite, SpaCoxResult};
pub use analytics_spa_gxe::{
    GwasInteractionSite, InteractionPlan, InteractionResult, genotypic_2df_f_test, interaction_ols,
};
pub use analytics_staar::{
    AnnotationScale, StaarResult, infer_annotation_scale, normalize_annotation_track,
    normalize_annotation_track_scaled, phred_to_weight, prob_to_weight,
};
pub use analytics_svqtl::{
    BubbleOmnibusSummary, PhasedHaplotypeGraph, SvQtlAlleleInput, SvQtlHit, SvQtlReport,
    SvQtlTrait, run_dark_gene_svqtl,
};
pub use analytics_tr::{
    ClinicalRepeatThreshold, MAGIC_TR_V1, RepeatInheritance, TrAlleleCall, TrCatalog,
    TrClinicalClass, TrLocusRecord, TrLocusStats, TrOutlierHit, TrOutlierQuery, TrSampleCall,
    canonical_motif, known_pathogenic_units, match_clinical_threshold, parse_trgt_vcf,
    parse_trgt_vcf_reader, repeat_motif_digest,
};
pub use analytics_trios::{NewAllele, NewAlleles, Sources, Trio, TrioPlan};
pub use analytics_upd::{TrioSites, UpdCalls, UpdCounts, UpdKind, UpdParams, UpdSegment};
pub use beacon::{
    BeaconConfig, BeaconGranularity, BeaconHttpResponse, BeaconService, BeaconVariantQuery,
    DEFAULT_BEACON_MIN_COUNT,
};
pub use blob_pack::{
    BlobPackBuilder, BlobPackDescriptor, BlobPackManager, BlobPackReader, BlobSlotEntry,
    CapsuleLocation, SealedBlobPack, is_already_zstd_warp_capsule,
};
pub use call_filter::{CallConditions, CallFilter, RejectedCall, RejectedCalls, UndecidedCall};
pub use callset_table::{CallsetRange, CallsetTable};
pub use carriers::{Carrier, CarrierPlanes, Carriers};
pub use catalog_meta::CatalogMetaChange;
pub use columns::{CallColumn, ColumnarWindow, SharedFact};
pub use commit_guard::{CommitGuard, Guarded};
pub use compactor::{
    CompactionDecision, CompactionOptions, PlaneChange, StripeCompactionInput,
    StripeCompactionResult, StripeCompactor,
};
pub use deletion_vectors::{
    COMPACTION_TOMBSTONE_THRESHOLD, EncodedVector, INLINE_VECTOR_LIMIT, StripeMvccVector,
};
pub use disk_cache::{DiskCacheConfig, DiskCacheObjectStore, DiskCacheStats};
pub use engine::{DEFAULT_MAX_SHARD_ENTRIES, DEFAULT_MAX_WAL_BYTES, EngineConfig, WarptileEngine};
pub use engine_batch::{ChangeReceipt, DEFAULT_MANY_CHANGES, PlannedChange};
pub use engine_bulk::{
    BulkCallsetMeta, BulkCapsulePayload, BulkIngestReport, BulkWindowIngestSession,
};
pub use engine_capsules::CapsuleIndex;
pub use engine_cleanup::{CleanupReport, CleanupScope, FileCount};
pub use engine_gc::DEFAULT_GC_GRACE;
pub use engine_scrub::ShredScrubReport;
pub use engine_slot_capsules::CapsuleAttachment;
pub use engine_versions::UseReceipt;
pub use facts::{
    BandFact, CallFact, CoverFact, Fact, OwnFact, PhaseFact, PhaseKind, PloidyFact, SlotKind,
    StarFact, WindowFact, WitnessFact, allele_graph_snarl_node, allele_linear_locus,
    cut_stars_at_no_calls, deciding_records, derive_callset_facts, derive_partial_facts,
    explicit_star_origin, graph_snarl_window_pos, is_explicit_star, settle_phase, settled_phase,
    split_by_window,
};
pub use facts_ploidy::settle_ploidy;
pub use frame::MAGIC_TILE_AUX_V4;
pub use genotype_scanner::{GenotypePlanes, GenotypeScanner};
pub use hoisted_range::{
    CoalescedPlan, CountingObjectStore, DEFAULT_COALESCE_GAP_BYTES, DEFAULT_HOIST_PREFETCH_BYTES,
    FLAG_HOISTED_META, HoistedRangeReader, HoistedSectionMeta, HoistedTileMeta,
    MAGIC_HOISTED_META_V1, coalesce_ranges, encode_hoisted_tile, parse_hoisted_meta,
};
pub use kept_facts::facts_kept_by;
pub use kv::{
    CasStrategy, CatalogKvStore, InMemoryCatalogKv, KvValue, KvVersion, ObjectStoreCatalogKv,
};
pub use lsm_summary::{
    AlleleCountDelta, DEFAULT_MAX_SUMMARY_DELTAS, LsmWindowSummary, MAGIC_WSUM_DELTA_V1,
    StripeWatermark, SummaryDeltaRef, WindowSummaryDelta,
};
pub use manifest::{
    AnnotationTableRef, CallsetDescriptor, ColumnVersionRef, DetachedColumnDescriptor,
    HeaderTemplateEntry, INGEST_RULES_VERSION, MAGIC_MANIFEST_V9, ManifestCounts, ManifestManager,
    ManifestSnapshot, ModalityQcState, PartitionPointers, QueryPolicy, StripeStateRef,
    StripeVectorRecord, SuperTileDescriptor, VectorRef, WindowSummaryRef,
};
pub use manifest_directory::{
    DirectoryIoStats, DirectoryNamespace, MAGIC_MANIFEST_DIR_V1, ManifestDirectoryRoot,
    PagedCatalogDirectory, TILE_L1_STRIPE_GROUP_SHIFT, U64_L1_BUCKET_SHIFT, U64DirShard,
    WindowDirShard, stripe_l1_shard, tile_l1_shard, u64_l1_shard,
};
pub use memwal::{
    CATALOG_WINDOW, CallsetRegistration, MemWalView, RetireReason, ShardedMemWal,
    WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord, WalSegmentRef, WalShardKey,
};
pub use memwal_segment::{MAGIC_WAL_V2, MAGIC_WAL_V3};
pub use meta_catalog::{
    CATALOG_SAMPLE_META_KEY_SUBJECT, CatalogContigEntry, CatalogContigRegistry, CatalogMetaRef,
    StagedCatalogMeta,
};
pub use model::{
    AllelePlane, CONSEQUENCE_CLASS_COUNT, CallsetStatus, CallsetSubmission, CarrierCall,
    ConsequenceClass, ConsequenceSet, EngineSummary, IngestReceipt, LocusQuery, LocusQueryResult,
    PairwiseConcordance, PlaneEntry, PloidyInterval, SomaticHit, WitnessHit,
};
pub use ordered::map_in_order;
pub use pack_table::PackTable;
pub use packed::{PackLimits, read_stored};
pub use partitions::{CS_BUCKET_SHIFT, CatalogPartitions, DirtyPartitions, PACK_BUCKET_SHIFT};
pub use query::{LocusResolution, QueryContext, ResolvedSubject};
pub use query_carriers::{AlleleCarrier, CarriedAllele, CarriedCopies, CarrierRequest};
pub use query_genotypes::{CohortColumns, GenotypeCell};
pub use query_people::PersonCall;
pub use query_phase::CellPhase;
pub use query_region::{RegionSiteSummary, SiteCounts};
pub use shard_staging::{
    BatchCommitReceipt, StagedShardReceipt, commit_batch, commit_batch_with_manifest,
    random_blob_pack_id, stage_shard,
};
pub use shared_objects::{MAX_PART_BYTES, ObjectVersion, SharedObjects};
pub use store_lease::{LeaseTimes, StoreLease};
pub use store_uri::{StoreUri, StoreUriOptions};
pub use store_uri_s3::{S3ObjectStore, S3StoreConfig};
pub use stored_facts::{AlleleNumbers, FactOwner, decode_stored_facts, encode_stored_facts};
pub use tile_cache::{CachedSuperTile, DEFAULT_TILE_CACHE_CAPACITY, LruSuperTileCache};
pub use tile_codec::{EncodedStripeTile, TileAuxData};
pub use tile_pages::WindowPageId;
pub use tile_parts::TilePart;
pub use window_summary::{WindowSummary, allele_list_digest};
pub use window_summary_wire::{
    MAGIC_WINDOW_SUMMARY_V1, MAGIC_WINDOW_SUMMARY_V2, MAGIC_WINDOW_SUMMARY_V3,
    MAGIC_WINDOW_SUMMARY_V4,
};
