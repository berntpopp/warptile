//! Coordinate, SNV, pure-Rust FSST, PBWT/LD-difflist, rare mini-block, and Complement-BSI codecs.
//!
//! * [`snv`]: 3-byte [`AlleleSnvCodec`] site keys, [`EncodedSiteRecord`], and append-only
//!   `CatalogEpochId` LEB128 delta coordinate streams.
//! * [`fsst`]: deterministic pure-Rust FSST ([`FsstSymbolTable`]) and the FSST-backed
//!   [`IndelDictionaryCodec`] for multi-base escape alleles.
//! * [`common_plane`]: `k_stripe >= 512` postings with per-site minimum-size selection among
//!   PBWT run-length, single-hop LD-difflist, and portable Roaring encodings.
//! * [`rare_plane`]: `k_stripe < 512` offset-indexed `< 32 KiB` mini-blocks and the
//!   [`WitnessPlane`] of sub-threshold alternate-read witnesses.
//! * [`phase_plane`]: haplotype order of heterozygous calls and phased hom-ref runs.
//! * [`callability_bsi`]: `64 kb` window clipping, the Complement-Polarity `Uncallable` BSI,
//!   and the [`SpanningDeletionPlane`].
#![forbid(unsafe_code)]

pub mod bit_io;
mod bitmap_build;
pub mod callability_bsi;
pub mod common_plane;
pub mod filters;
pub mod fsst;
pub mod phase_plane;
pub mod rare_plane;
pub mod roaring;
pub mod roaring_view;
pub mod roaring_view_lut;
pub mod roaring_view_rare;
pub mod roaring_view_simd;
pub mod snv;
mod wire_ext;
pub mod wsyl;
mod wsyl_mailman;
mod wsyl_ops;
pub mod zstd_block;

pub use bitmap_build::{bitmap_from_ids, bitmap_from_u16s, bitmap_from_words, is_subset_plane};
pub use callability_bsi::spanning::{
    LocusPloidyMasks, SpanningDeletionBuilder, SpanningDeletionPlane, locus_an_summary,
    locus_an_summary_masked,
};
pub use callability_bsi::timeline::{
    COMPACT_SET_EMPTY, COMPACT_SET_ROARING, COMPACT_SET_SPARSE_U16, PlaneTransition,
    SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW,
};
pub use callability_bsi::{
    BSI_TAG, BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG, ComplementBsiBuilder,
    ComplementBsiWindow, SubBlockView, clip_interval_to_window, open_bsi_body, scope_window_ranges,
};
pub use common_plane::{
    CommonBlockWireRecord, CommonCarriersWire, CommonPlaneBlock, CommonSitePosting, CommonSiteRef,
    DecodedCommonSite, EncodedCommonBlock, HomAltWire, LD_ANCHOR_WINDOW, PostingEncoding,
    SubjectSet,
};
pub use filters::{bitround_f32, bitround_f32_slice, byte_shuffle, byte_unshuffle};
pub use fsst::indel::{IndelAllele, IndelDictionaryCodec};
pub use fsst::{
    FSST_ESCAPE, FSST_MAX_SYMBOL_LEN, FSST_MAX_SYMBOLS, FSST_SAMPLE_BUDGET, FSST_TRAIN_PASSES,
    FsstSymbolTable,
};
pub use phase_plane::{PhasePlane, PhaseRun, PhaseRunKind, PhaseSiteRef, StoredPhase};
pub use rare_plane::witness::{VAF_BPS_SCALE, WitnessEntry, WitnessPlane};
pub use rare_plane::{
    CarrierSubset, GQ_BIN_FLOORS, GQ_NIBBLE_STEP, LEGACY_GQ_BIN_BASE, MAX_RARE_MINIBLOCK_BYTES,
    RARE_CHECKPOINT_STRIDE, RareCarrierCall, RareMiniBlock, RarePlaneCodec, RareSiteEntry,
    dequantize_gq, quantize_gq,
};
pub use roaring::{
    Portable, RoaringBitmap, RoaringCursor, RoaringDeserializer, RoaringIter, RoaringSerializer,
};
pub use roaring_view::{
    EMPTY_PORTABLE_ROARING, ROARING_BITMAP_BYTES, RoaringStripeView, STRIPE_WORD_COUNT,
};
pub use roaring_view_lut::{BitSlicedProjection, DiploidSiteStats, NibbleLut};
pub use roaring_view_rare::{INLINE_RARE_CAP, InlineRareList, RareSiteBacking};
pub use roaring_view_simd::{
    harley_seal_and_popcnt, harley_seal_diploid_counts, harley_seal_diploid_dot,
    harley_seal_diploid_gram, harley_seal_popcnt,
};
pub use snv::{
    AlleleSnvCodec, DecodedAllele, EncodedSiteRecord, EpochDeltaStreamDecoder,
    EpochDeltaStreamEncoder, EscapeTag, Nucleotide, SNV_BLOCK_SPAN_BP, SNV_CANONICAL_CODES,
    SNV_OFFSET_BITS,
};
pub use wsyl::{
    WSYL_FLAG_PASS_FAIL, WSYL_MAX_SITES, WSYL_MIN_CARRIERS, WSYL_SPLIT_DICT_LIMIT,
    WSYL_SPLIT_SITES, WSYL_TAG, WSYL_VERSION, WSYL_WSTP_FLAG, WsylBlock, WsylSiteInput,
};
pub use wsyl_mailman::{WsylDecodedSite, WsylGwasBlockStats};
pub use zstd_block::{
    BLOCK_ZSTD_LEVEL, COMP_FLAG_RAW, COMP_FLAG_ZSTD, MAX_COMMON_BLOCK_RAW_BYTES,
    MAX_WBS3_SUBBLOCK_RAW_BYTES, PLANE_BLOCK_ZSTD_MAGIC, compress_flagged_zstd,
    compress_plane_block, decompress_flagged_zstd, decompress_plane_block,
    is_compressed_plane_block, zstd_decompress_exact,
};
