//! Atomic CAS MVCC manifest with hierarchical KV partitions, `.blob` pack manager, inline/Puffin
//! MVCC deletion vectors, stripe-sharded durable `MemWAL` with bounded L0 backpressure,
//! 5%-threshold single-stripe `.wtl` compactor, lazy `SuperTileView<Bytes>` LRU cache,
//! `EnvelopeCryptor` GDPR crypto-shredding + GC, and unified [`WarptileEngine`] facade.
#![forbid(unsafe_code)]

pub mod allele_pages;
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
#[doc(hidden)]
pub mod genotype_condition;
mod genotype_scanner;
mod hidden_slots;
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
pub mod migrate_v9;
pub mod model;
#[doc(hidden)]
pub mod ordered;
mod pack_files;
mod pack_table;
mod packed;
mod partition_pointers;
pub mod partitions;
pub mod query;
#[doc(hidden)]
pub mod query_bits;
mod query_called;
mod query_carriers;
#[doc(hidden)]
pub mod query_eval;
mod query_genotypes;
pub mod query_lazy;
mod query_overlay;
mod query_own;
#[doc(hidden)]
pub mod query_people;
mod query_phase;
pub mod query_region;
mod query_resolve;
#[doc(hidden)]
pub mod query_stripe;
mod query_stripe_witnesses;
#[doc(hidden)]
pub mod query_window;
pub mod shard_staging;
mod shared_objects;
mod slot_swaps;
mod store_lease;
pub mod store_uri;
pub mod store_uri_s3;
mod store_uri_s3_idle;
mod store_uri_s3_wire;
mod stored_facts;
#[doc(hidden)]
pub mod subject_facts;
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
    allele_scan_locus, cut_stars_at_no_calls, deciding_records, derive_callset_facts,
    derive_partial_facts, explicit_star_origin, graph_snarl_window_pos, is_explicit_star,
    settle_phase, settled_phase, split_by_window,
};
pub use facts_ploidy::settle_ploidy;
pub use frame::MAGIC_TILE_AUX_V4;
pub use genotype_condition::{AlleleGenotype, GenotypeCondition, GroupVerdict, MAX_DEPTH_LEVELS};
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
pub use migrate_v9::{
    MigrationContig, V9MigrationMetadata, V9MigrationPlan, V9MigrationReport, V9RollbackPlan,
    V9VerifyReport, ensure_v9_rollback_allowed, is_already_v9, migrate_engine_to_v9,
    plan_v9_migration, plan_v9_rollback, rollback_v9_to_flat,
};
pub use model::{
    AllelePlane, CONSEQUENCE_CLASS_COUNT, CallsetStatus, CallsetSubmission, CarrierCall,
    ConsequenceClass, ConsequenceSet, EngineSummary, IngestReceipt, LocusQuery, LocusQueryResult,
    PairwiseConcordance, PlaneEntry, PloidyInterval, SomaticHit, WitnessHit,
};
pub use ordered::{map_few_in_order, map_in_order};
pub use pack_table::PackTable;
pub use packed::{PackLimits, read_stored};
pub use partitions::{CS_BUCKET_SHIFT, CatalogPartitions, DirtyPartitions, PACK_BUCKET_SHIFT};
#[doc(hidden)]
pub use query::expected_copies;
pub use query::{LocusResolution, QueryContext, ResolvedSubject};
pub use query_carriers::{AlleleCarrier, CarriedAllele, CarriedCopies, CarrierRequest};
pub use query_eval::AssumeHomRef;
pub use query_genotypes::{CohortColumns, GenotypeCell};
pub use query_lazy::LazyOpenStats;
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
