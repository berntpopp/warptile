//! Locus-major `.wtl` Super-Tiles, zero-copy [`SuperTileView`], `coitrees` boundary surrogates,
//! detached columns, annotations, and register-fused L1 `ANDNOT` cascade.
//!
//! * [`bitset`] — 8-KiB [`StripeBitset`] covering all `65,536` humans of one stripe.
//! * [`cascade`] — Three-Factor Callability and register-fused zero-double-counting `ANDNOT`
//!   cascade ([`evaluate_stripe_cascade_counts`], [`evaluate_stripe_cascade`]).
//! * [`mod@bench`] — cascade-kernel micro-benchmark that repeats one synthetic stripe
//!   ([`StripeCascadeBenchUnit`], `1T` & `rayon` parallel).
//! * [`boundary`] — `coitrees`-indexed boundary-crossing surrogates with `16 B` tree nodes.
//! * [`columns`] — detached `FieldId` sub-columns, zero-copy swaps, rank cell overlays.
//! * [`annotation`] — co-partitioned [`AlleleAnnotationTable`] with canonical
//!   [`warptile_core::ConsequenceClass`] Roaring bitmaps.
//! * [`planes`], [`callability`], [`section`], [`somatic`], [`supertile`], [`supertile_view`] —
//!   the `.wtl` v1 Super-Tile format delegated to [`warptile_codec`].
#![forbid(unsafe_code)]

mod allele_directory;
pub mod annotation;
pub mod bench;
pub mod bitset;
pub mod boundary;
pub mod callability;
pub mod callability_cursor;
mod callability_wire;
pub mod cascade;
mod cascade_full;
mod cascade_kernel;
pub mod columns;
pub mod dosage_column;
mod inferred_stars;
pub mod matmul;
mod own_calls;
pub mod planes;
mod planes_wire;
mod planes_wire_dir;
mod ploidy_wire;
pub mod range_read;
mod range_read_eval;
mod range_read_prefix;
pub mod scrub;
pub mod section;
pub mod section_phase;
mod section_wire;
pub mod somatic;
pub mod supertile;
mod supertile_builder;
pub mod supertile_locus;
mod supertile_toc;
pub mod supertile_view;
mod unite;
pub mod united_view;
mod wirefmt;

pub use annotation::{
    AlleleAnnotationTable, AnnotationColumn, CONSEQUENCE_CLASS_COUNT, ConsequenceClass,
    ConsequenceSet,
};
pub use bench::{CohortTotals, StripeCascadeBenchUnit};
pub use bitset::{EMPTY_STRIPE_BITSET, FULL_STRIPE_BITSET, STRIPE_WORDS, StripeBitset};
pub use boundary::{BoundaryIndex, BoundarySurrogate, register_spanning_variant};
pub use callability::{
    BSI_TAG, BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG, BandDelta, BandInterval,
    CallabilityPlane, CallabilitySubBlock, ComplementBsiBuilder, ComplementBsiWindow,
    PlaneTransition, PolarBitmap, SUBBLOCK_BP, SUBBLOCKS_PER_WINDOW, clip_interval_to_window,
    scope_window_ranges,
};
pub use callability_cursor::{CallabilityForwardCursor, StarForwardCursor};
pub use cascade::{
    CascadeConfig, CascadeCounts, CascadeResult, ConcordanceCell, GenotypeMasks, KaryotypeMasks,
    ModalityCallabilityInputs, PloidyMasks, evaluate_stripe_cascade,
    evaluate_stripe_cascade_bitsets, evaluate_stripe_cascade_counts,
    evaluate_stripe_cascade_options, evaluate_stripe_cascade_with_concordance,
};
pub use columns::{
    ColumnKey, ColumnValue, ColumnValues, DetachedColumn, DetachedColumnKind, DetachedColumnStore,
    FIRST_CUSTOM_FIELD_ID, MAGIC_OVERLAY_V1, RankCellOverlay, cell_offset,
};
pub use dosage_column::{
    DOSAGE_MAX_Q100, DOSAGE_MISSING, DosageColumn, DosageEntry, MAGIC_DOSAGE_COL_V1, decode_ds,
    decode_gp, encode_ds, encode_gp,
};
pub use matmul::{
    TraitWeights, WsylSectionWire, decode_wsyl_section_wire, gwas_xty_wire,
    open_clean_wsyl_section_wire, score_batch_xw_section, score_batch_xw_wire,
};
pub use own_calls::OwnCalls;
pub use planes::{
    CodecWitnessEntry, CommonEncoding, CommonPlaneBlock, CommonSitePosting, CommonSiteRef,
    EncodedCommonBlock, GQ_BIN_FLOORS, LD_ANCHOR_WINDOW, PBWT_BLOCK_SITES, PlaneKind,
    PostingEncoding, RareCarrierCall, RareMiniBlock, RarePlaneCodec, RareSiteEntry, SitePlane,
    WitnessPlane, dequantize_gq, gq_to_bin, quantize_gq,
};
pub use ploidy_wire::{PloidyItem, add_own_record, read_ploidy};
pub use range_read::{
    LocusLeafPlan, PrefixParseOutcome, SECTION_SUBTOC_LEN, SECTION_SUBTOC_LEN_U32,
    SECTION_SUBTOC_TAG, SECTION_SUBTOC_VERSION, SectionDirRanges, SectionLeafBytes, SectionSubToc,
    SiteBlockKind, SiteBlockRange, TilePrefixIndex, WbsiSubblockRange, decode_wsyl_site_posting,
    eval_locus_counts_from_leaf_bytes, eval_locus_from_leaf_bytes, parse_tile_prefix,
    plan_locus_leaf_ranges, plan_rare_site_block_range, plan_section_dir_ranges,
    plan_wsyl_site_block_range, wstp_dir_required_range, wsyl_block_contains_allele,
};
pub use scrub::ScrubReport;
pub use section::{
    CompactWitness, HeteroplasmyEntry, LocusPloidyMasks, ModalitySection, PloidyExceptionEntry,
    SpanningDeletionBuilder, SpanningDeletionPlane, StarEntry, TargetedResolution, WitnessEntry,
    locus_an_summary, locus_an_summary_masked,
};
pub use section_phase::SectionPhase;
pub use somatic::{MAGIC_SOMATIC_V1, SomaticPlane};
pub use supertile::{
    AlleleSoaIndex, FLAG_HAPLOTYPES, FLAG_HETEROPLASMY, FLAG_OWN_CALLS, FLAG_PHASE,
    FLAG_SECTION_SUBTOC, FLAG_SOMATIC, FLAG_STAR_PLOIDY, FLAG_WSYL, LocusQuery, PlaneCensus,
    SectionDirEntry, SuperTile, SuperTileBuilder, SuperTileHeader, TileAllele, WTL_HEADER_LEN,
};
pub use supertile_locus::{LocusSectionSlice, PloidyEntry, SitePosting};
pub use supertile_view::SuperTileView;
pub use united_view::{SectionKey, TileView, UnitedView};
