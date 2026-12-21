//! Locus-major `.wtl` Super-Tiles, `coitrees` boundary surrogates, detached columns, annotations, and L1 cascade.
//!
//! * [`bitset`] — 8-KiB [`StripeBitset`] covering all `65,536` humans of one stripe.
//! * [`cascade`] — Three-Factor Callability and the zero-double-counting `ANDNOT` cascade.
//! * [`mod@bench`] — deterministic synthetic [`StripeCascadeBenchUnit`] for `10^9`-subject runs.
//! * [`boundary`] — `coitrees`-indexed boundary-crossing surrogates.
//! * [`columns`] — detached `FieldId` sub-columns, zero-copy swaps, rank cell overlays.
//! * [`annotation`] — co-partitioned [`AlleleAnnotationTable`] with consequence bitmaps.
//! * [`planes`], [`callability`], [`section`], [`somatic`], [`supertile`] — the `.wtl` v1
//!   Super-Tile format.
#![forbid(unsafe_code)]

pub mod annotation;
pub mod bench;
pub mod bitset;
pub mod boundary;
pub mod callability;
pub mod cascade;
pub mod columns;
pub mod planes;
pub mod section;
pub mod somatic;
pub mod supertile;
mod wirefmt;

pub use annotation::{
    AlleleAnnotationTable, AnnotationColumn, CONSEQUENCE_CLASS_COUNT, ConsequenceClass,
    ConsequenceSet,
};
pub use bench::{CohortTotals, StripeCascadeBenchUnit};
pub use bitset::{STRIPE_WORDS, StripeBitset};
pub use boundary::{BoundaryIndex, BoundarySurrogate, register_spanning_variant};
pub use callability::{
    BandDelta, BandInterval, CallabilityPlane, CallabilitySubBlock, PolarBitmap, SUBBLOCK_BP,
    SUBBLOCKS_PER_WINDOW,
};
pub use cascade::{
    CascadeConfig, CascadeResult, ConcordanceCell, GenotypeMasks, KaryotypeMasks,
    ModalityCallabilityInputs, PloidyMasks, evaluate_stripe_cascade,
};
pub use columns::{
    ColumnKey, ColumnValue, ColumnValues, DetachedColumn, DetachedColumnKind, DetachedColumnStore,
    FIRST_CUSTOM_FIELD_ID, MAGIC_OVERLAY_V1, RankCellOverlay, cell_offset,
};
pub use planes::{CommonEncoding, PBWT_BLOCK_SITES, PlaneKind, SitePlane, gq_to_bin};
pub use section::{
    HeteroplasmyEntry, ModalitySection, PloidyExceptionEntry, StarEntry, TargetedResolution,
    WitnessEntry,
};
pub use somatic::{MAGIC_SOMATIC_V1, SomaticPlane};
pub use supertile::{
    FLAG_HETEROPLASMY, FLAG_SOMATIC, LocusQuery, PlaneCensus, SuperTile, SuperTileBuilder,
    SuperTileHeader, TileAllele, WTL_HEADER_LEN,
};
