//! Reported-or-missing view of the quality fields of capsule rows.
//!
//! Capsule records hold plain integers, so `0` stands for both "not reported" and a reported zero.
//! Export writes the ambiguous `0` as missing. MERGE NOTE: once core records expose `gq_opt()`,
//! `dp_opt()`, `min_gq_opt()` and `min_dp_opt()`, these functions become direct calls to them.

use warptile_core::{CallabilityBand, CapsuleVariantRecord, ReferenceBlockInterval};

pub(super) fn record_gq(rec: &CapsuleVariantRecord) -> Option<u8> {
    (rec.gq > 0).then_some(rec.gq)
}

pub(super) fn record_dp(rec: &CapsuleVariantRecord) -> Option<u32> {
    (rec.dp > 0).then_some(rec.dp)
}

/// A low band with `GQ` 0 is a reported zero: a missing `GQ` is classed as high.
pub(super) fn block_gq(block: &ReferenceBlockInterval) -> Option<u8> {
    (block.min_gq > 0 || block.band == CallabilityBand::Band1Low).then_some(block.min_gq)
}

pub(super) fn block_dp(block: &ReferenceBlockInterval) -> Option<u32> {
    (block.min_dp > 0).then_some(block.min_dp)
}
