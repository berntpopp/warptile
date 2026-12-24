//! Leaf-byte single-locus cascade evaluator backing [`crate::range_read`].
//!
//! Evaluates the exact register-fused `ANDNOT` cascade from partial `GetRange` byte slices
//! (`header_prefix`, single `4 kb` `WBS2` sub-block, single Common or Rare site block, and
//! `tail`), producing bit-exact [`CascadeCounts`] and [`CascadeResult`] parity with
//! [`crate::SuperTileView`].

use croaring::{Bitmap, Portable};
use warptile_codec::{CommonPlaneBlock, RareMiniBlock};
use warptile_core::wire::WireCursor;
use warptile_core::{
    CallabilityBand, CoreError, LocalSubjectId, ModalitySlot, STRIPE_WIDTH, SubjectStripeId,
    WindowId,
};

use crate::bitset::StripeBitset;
use crate::callability::{EMPTY_PORTABLE_ROARING, eval_wbsi_subblock_into, window_offset_of};
use crate::cascade::{CascadeConfig, CascadeCounts, CascadeResult, validate_precedence};
use crate::cascade_full::evaluate_borrowed_full;
use crate::cascade_kernel::{BorrowedModalityInputs, evaluate_borrowed_counts};
use crate::inferred_stars::settle_and_borrow;
use crate::range_read::{SECTION_SUBTOC_LEN_U32, SectionSubToc, SiteBlockKind};
use crate::section::SparseSectionScratch;
use crate::section_wire::decode_wire_stars_and_ploidy;
use crate::wirefmt::{check_local_bitmap, read_count, read_window, to_usize};

/// Partial byte slices fetched via `GetRange` for one `(stripe, modality)` section.
#[derive(Debug, Clone, Copy)]
pub struct SectionLeafBytes<'a> {
    /// Parsed 32-byte `WSEC` sub-TOC of this section.
    pub subtoc: SectionSubToc,
    /// Bytes fetched from [`crate::range_read::SectionDirRanges::header_prefix`].
    pub header_prefix: &'a [u8],
    /// Bytes fetched from [`crate::range_read::LocusLeafPlan::wbsi_subblock`] (empty if `None`).
    pub wbsi_subblock: &'a [u8],
    /// Kind and bytes fetched from [`crate::range_read::LocusLeafPlan::site_block`].
    pub site_block: Option<(SiteBlockKind, &'a [u8])>,
    /// Bytes fetched from [`crate::range_read::SectionDirRanges::tail`].
    pub tail: &'a [u8],
}

fn populate_scratch_from_leaf(
    leaf: &SectionLeafBytes<'_>,
    expected_stripe: SubjectStripeId,
    expected_window: WindowId,
    allele_idx: u32,
    pos_0based: u32,
    min_band: CallabilityBand,
    out: &mut SparseSectionScratch,
) -> Result<(), CoreError> {
    let cal_rel = to_usize(
        leaf.subtoc
            .callability_off
            .checked_sub(SECTION_SUBTOC_LEN_U32)
            .ok_or_else(|| CoreError::Codec("invalid WSEC callability_off".to_owned()))?,
        "callability relative offset",
    )?;
    let meta_slice = leaf
        .header_prefix
        .get(..cal_rel)
        .ok_or(CoreError::WireEof {
            needed: cal_rel,
            remaining: leaf.header_prefix.len(),
        })?;
    let mut cur = WireCursor::new(meta_slice);
    let stripe = SubjectStripeId(cur.read_u32()?);
    if stripe != expected_stripe {
        return Err(CoreError::Codec(
            "section directory stripe mismatch".to_owned(),
        ));
    }
    let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
    *out = SparseSectionScratch {
        modality: Some(modality),
        tech_pass: true,
        ..SparseSectionScratch::default()
    };

    let scope_count = read_count(&mut cur, 8, "scope count")?;
    let mut in_scope = false;
    for _ in 0..scope_count {
        let s = cur.read_u32()?;
        let e = cur.read_u32()?;
        if pos_0based >= s && pos_0based < e {
            in_scope = true;
        }
    }
    if !in_scope {
        return Ok(());
    }

    let offset_u16 = window_offset_of(expected_window, pos_0based)?;
    let offset_u32 = u32::from(offset_u16);

    let qc_raw = cur.read_bytes_u32()?;
    if qc_raw.is_empty() {
        return Err(CoreError::Codec(
            "empty portable Roaring payload".to_owned(),
        ));
    }
    if qc_raw != EMPTY_PORTABLE_ROARING {
        let site_qc_fail = Bitmap::try_deserialize::<Portable>(qc_raw)
            .ok_or_else(|| CoreError::Codec("corrupt portable Roaring bitmap".to_owned()))?;
        if site_qc_fail.contains(offset_u32) {
            out.tech_pass = false;
            return Ok(());
        }
    }

    let targeted_count = read_count(&mut cur, 8, "targeted count")?;
    for _ in 0..targeted_count {
        let t_pos = cur.read_u32()?;
        let raw_bmp = cur.read_bytes_u32()?;
        if t_pos == pos_0based {
            let resolved = Bitmap::try_deserialize::<Portable>(raw_bmp)
                .ok_or_else(|| CoreError::Codec("corrupt targeted Roaring bitmap".to_owned()))?;
            check_local_bitmap(&resolved, "targeted resolution")?;
            let mut mask = Box::new(StripeBitset::new());
            mask.fill_from_roaring(&resolved)?;
            out.targeted_res = Some(mask);
        }
    }
    if modality.is_targeted() && out.targeted_res.is_none() {
        return Ok(());
    }

    let cal_slice = leaf
        .header_prefix
        .get(cal_rel..)
        .ok_or(CoreError::WireEof {
            needed: cal_rel + 10,
            remaining: leaf.header_prefix.len(),
        })?;
    let (scope_mask, ref_pass) = eval_callability_leaf(
        cal_slice,
        leaf.wbsi_subblock,
        expected_window,
        offset_u16,
        min_band,
    )?;
    let (_, called) = eval_callability_leaf(
        cal_slice,
        leaf.wbsi_subblock,
        expected_window,
        offset_u16,
        CallabilityBand::Band1Low,
    )?;
    out.called = Some(called);
    out.scope_mask = Some(scope_mask);
    out.ref_pass_mask = Some(ref_pass);

    if let Some((kind, site_bytes)) = leaf.site_block {
        populate_site_leaf(kind, site_bytes, allele_idx, out)?;
    }

    let mut tail_cur = WireCursor::new(leaf.tail);
    decode_wire_stars_and_ploidy(&mut tail_cur, offset_u32, (allele_idx, pos_0based), out)
}

fn eval_callability_leaf(
    cal_slice: &[u8],
    subblock_bytes: &[u8],
    expected_window: WindowId,
    offset: u16,
    min_band: CallabilityBand,
) -> Result<(Box<StripeBitset>, Box<StripeBitset>), CoreError> {
    let mut cur = WireCursor::new(cal_slice);
    let window = read_window(&mut cur)?;
    if window != expected_window {
        return Err(CoreError::Codec(
            "callability plane window mismatch".to_owned(),
        ));
    }
    let wbsi_len = cur.read_u32()?;
    let mut active_out = Box::new(StripeBitset::new());
    let mut ref_pass_out = Box::new(StripeBitset::new());
    if wbsi_len == 0 {
        return Ok((active_out, ref_pass_out));
    }
    let tag = cur.read_array::<4>()?;
    let version = crate::callability::parse_wbsi_tag(tag)?;
    let active_len =
        usize::try_from(cur.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "BSI active bitmap length",
        })?;
    let active_bytes = cur.read_slice(active_len)?;
    if active_bytes == EMPTY_PORTABLE_ROARING {
        return Ok((active_out, ref_pass_out));
    }
    let active_bm = Bitmap::try_deserialize::<Portable>(active_bytes)
        .ok_or_else(|| CoreError::Codec("invalid portable Roaring bitmap".to_owned()))?;
    if active_bm.maximum().is_some_and(|m| m >= STRIPE_WIDTH) {
        return Err(CoreError::Codec(
            "BSI bitmap subject exceeds stripe width".to_owned(),
        ));
    }
    active_out.fill_from_roaring(&active_bm)?;
    if min_band == CallabilityBand::Band0Uncallable {
        ref_pass_out.clone_from(&active_out);
        return Ok((active_out, ref_pass_out));
    }
    if !subblock_bytes.is_empty() {
        let target_idx = usize::from(offset) / 4096;
        eval_wbsi_subblock_into(
            subblock_bytes,
            version,
            target_idx,
            offset,
            min_band,
            &active_out,
            &mut ref_pass_out,
        )?;
    }
    Ok((active_out, ref_pass_out))
}

fn populate_site_leaf(
    kind: SiteBlockKind,
    site_bytes: &[u8],
    allele_idx: u32,
    out: &mut SparseSectionScratch,
) -> Result<(), CoreError> {
    let mut het = Box::new(StripeBitset::new());
    let mut hom = Box::new(StripeBitset::new());
    match kind {
        SiteBlockKind::Common => {
            let block = CommonPlaneBlock::decode_wire(site_bytes)?;
            if let Some(site) = block.site(allele_idx) {
                hom.fill_from_roaring(&site.hom_alt)?;
                let het_bm = site.carriers.andnot(&site.hom_alt);
                het.fill_from_roaring(&het_bm)?;
            }
        }
        SiteBlockKind::Rare | SiteBlockKind::RareLegacyGq => {
            if let Some(entry) = RareMiniBlock::lookup_in_wire(site_bytes, allele_idx)? {
                for rank in 0..entry.carrier_count() {
                    if let Some(&subj) = entry.carriers().get(rank) {
                        let local = LocalSubjectId(subj);
                        if entry.is_hom_alt(rank) {
                            hom.set(local);
                        } else {
                            het.set(local);
                        }
                    }
                }
            }
        }
    }
    if !het.is_empty() {
        out.het = Some(het);
    }
    if !hom.is_empty() {
        out.hom = Some(hom);
    }
    Ok(())
}

struct LeafEvalCtx<'a> {
    window: WindowId,
    expected_stripe: SubjectStripeId,
    pos_0based: u32,
    allele_idx: u32,
    min_band: CallabilityBand,
    active_mask: Option<&'a StripeBitset>,
}

fn prepare_leaf_borrowed<'a>(
    ctx: &LeafEvalCtx<'_>,
    config: &CascadeConfig,
    sections: &[SectionLeafBytes<'_>],
    scratch: &'a mut [SparseSectionScratch; 8],
) -> Result<(Box<StripeBitset>, [BorrowedModalityInputs<'a>; 8], usize), CoreError> {
    validate_precedence(config)?;
    if sections.len() > 8 {
        return Err(CoreError::Codec(
            "at most 8 modality sections per stripe".to_owned(),
        ));
    }
    let mut cohort = Box::new(config.cohort_mask.clone());
    if let Some(active) = ctx.active_mask {
        cohort.and_inplace(active);
    }
    let mut count = 0_usize;
    for sec in sections {
        if let Some(slot) = scratch.get_mut(count) {
            populate_scratch_from_leaf(
                sec,
                ctx.expected_stripe,
                ctx.window,
                ctx.allele_idx,
                ctx.pos_0based,
                ctx.min_band,
                slot,
            )?;
            count += 1;
        }
    }
    let (borrowed, b_len) = settle_and_borrow(scratch.get_mut(..count).unwrap_or_default());
    Ok((cohort, borrowed, b_len))
}

/// Evaluates scalar [`CascadeCounts`] from partial `GetRange` leaf byte slices.
///
/// # Errors
/// Returns wire, validation, or codec errors on malformed section leaf bytes.
#[allow(clippy::too_many_arguments)]
pub fn eval_locus_counts_from_leaf_bytes(
    window: WindowId,
    expected_stripe: SubjectStripeId,
    pos_0based: u32,
    allele_idx: u32,
    min_band: CallabilityBand,
    active_mask: Option<&StripeBitset>,
    config: &CascadeConfig,
    sections: &[SectionLeafBytes<'_>],
) -> Result<CascadeCounts, CoreError> {
    let ctx = LeafEvalCtx {
        window,
        expected_stripe,
        pos_0based,
        allele_idx,
        min_band,
        active_mask,
    };
    let mut scratch: [SparseSectionScratch; 8] = Default::default();
    let (cohort, borrowed, len) = prepare_leaf_borrowed(&ctx, config, sections, &mut scratch)?;
    Ok(evaluate_borrowed_counts(
        config,
        pos_0based,
        &cohort,
        borrowed.get(..len).unwrap_or_default(),
    ))
}

/// Evaluates both [`CascadeCounts`] and full [`CascadeResult`] from partial `GetRange` leaf byte
/// slices, matching [`crate::SuperTileView::query_locus_counts`] and
/// [`crate::SuperTileView::query_locus_an`].
///
/// # Errors
/// Returns wire, validation, or codec errors on malformed section leaf bytes.
#[allow(clippy::too_many_arguments)]
pub fn eval_locus_from_leaf_bytes(
    window: WindowId,
    expected_stripe: SubjectStripeId,
    pos_0based: u32,
    allele_idx: u32,
    min_band: CallabilityBand,
    active_mask: Option<&StripeBitset>,
    config: &CascadeConfig,
    sections: &[SectionLeafBytes<'_>],
) -> Result<(CascadeCounts, CascadeResult), CoreError> {
    let ctx = LeafEvalCtx {
        window,
        expected_stripe,
        pos_0based,
        allele_idx,
        min_band,
        active_mask,
    };
    let mut scratch: [SparseSectionScratch; 8] = Default::default();
    let (cohort, borrowed, len) = prepare_leaf_borrowed(&ctx, config, sections, &mut scratch)?;
    let slice = borrowed.get(..len).unwrap_or_default();
    let counts = evaluate_borrowed_counts(config, pos_0based, &cohort, slice);
    let result = evaluate_borrowed_full(config, pos_0based, &cohort, slice, false);
    Ok((counts, result))
}
