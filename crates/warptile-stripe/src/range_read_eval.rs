//! Leaf-byte single-locus cascade evaluator backing [`crate::range_read`].
//!
//! Evaluates the exact register-fused `ANDNOT` cascade from partial `GetRange` byte slices
//! (`header_prefix`, single `4 kb` `WBS2` sub-block, single Common or Rare site block, and
//! `tail`), producing bit-exact [`CascadeCounts`] and [`CascadeResult`] parity with
//! [`crate::SuperTileView`].

use warptile_codec::{CommonPlaneBlock, RareMiniBlock, RoaringStripeView, WsylBlock};
use warptile_core::wire::WireCursor;
use warptile_core::{
    CallabilityBand, CoreError, LocalSubjectId, ModalitySlot, SubjectStripeId, WindowId,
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
use crate::wirefmt::{read_count, read_window, to_usize};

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
        let site_qc_fail = RoaringStripeView::parse(qc_raw)?;
        if site_qc_fail.contains(offset_u16) {
            out.tech_pass = false;
            return Ok(());
        }
    }

    let targeted_count = read_count(&mut cur, 8, "targeted count")?;
    for _ in 0..targeted_count {
        let t_pos = cur.read_u32()?;
        let raw_bmp = cur.read_bytes_u32()?;
        if t_pos == pos_0based {
            let resolved = RoaringStripeView::parse(raw_bmp)?;
            let mut mask = Box::new(StripeBitset::new());
            resolved.fill_words(mask.words_mut());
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
    let active_view = RoaringStripeView::parse(active_bytes)?;
    active_view.fill_words(active_out.words_mut());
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

/// Evaluates the `Band1Low` called mask using the already-decoded `scope_mask` (avoiding a second
/// active-Roaring deserialization and inheriting any `own_calls.missing` clears).
fn eval_called_leaf(
    leaf: &SectionLeafBytes<'_>,
    offset: u16,
    scope_mask: &StripeBitset,
) -> Result<Box<StripeBitset>, CoreError> {
    let mut called = Box::new(StripeBitset::new());
    if scope_mask.is_empty() || leaf.wbsi_subblock.is_empty() {
        return Ok(called);
    }
    let cal_rel = to_usize(
        leaf.subtoc
            .callability_off
            .checked_sub(SECTION_SUBTOC_LEN_U32)
            .ok_or_else(|| CoreError::Codec("invalid WSEC callability_off".to_owned()))?,
        "callability relative offset",
    )?;
    let cal_slice = leaf
        .header_prefix
        .get(cal_rel..)
        .ok_or(CoreError::WireEof {
            needed: cal_rel + 10,
            remaining: leaf.header_prefix.len(),
        })?;
    let mut cur = WireCursor::new(cal_slice);
    let _window = read_window(&mut cur)?;
    if cur.read_u32()? == 0 {
        return Ok(called);
    }
    let version = crate::callability::parse_wbsi_tag(cur.read_array::<4>()?)?;
    let target_idx = usize::from(offset) / 4096;
    eval_wbsi_subblock_into(
        leaf.wbsi_subblock,
        version,
        target_idx,
        offset,
        CallabilityBand::Band1Low,
        scope_mask,
        &mut called,
    )?;
    Ok(called)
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
            let (_, sites, _) = CommonPlaneBlock::decode_sites(site_bytes)?;
            if let Some(site) = sites.into_iter().find(|s| s.site_key() == allele_idx) {
                let (carriers, hom_alt, _, _) = site.into_planes();
                if let (Some(c_words), Some(h_words)) = (carriers.words(), hom_alt.words()) {
                    for (dst, &w) in hom.words_mut().iter_mut().zip(h_words) {
                        *dst = w;
                    }
                    for (idx, (dst, &cw)) in het.words_mut().iter_mut().zip(c_words).enumerate() {
                        let hw = h_words.get(idx).copied().unwrap_or(0);
                        *dst = cw & !hw;
                    }
                } else {
                    hom.fill_from_roaring(hom_alt.bitmap())?;
                    let het_bm = carriers.bitmap().andnot(hom_alt.bitmap());
                    het.fill_from_roaring(&het_bm)?;
                }
            }
        }
        SiteBlockKind::Wsyl => {
            let block = WsylBlock::decode_wire(site_bytes)?;
            if let Ok(bit_idx) = block.site_keys().binary_search(&allele_idx)
                && let Ok(bit_u8) = u8::try_from(bit_idx)
            {
                let _ = block.fill_site_het_hom(bit_u8, het.words_mut(), hom.words_mut());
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
    let any_inferred = scratch
        .iter()
        .take(count)
        .any(|s| s.inferred_het.is_some() || s.inferred_hom.is_some());
    if any_inferred {
        let offset_u16 = window_offset_of(ctx.window, ctx.pos_0based)?;
        for (sec, slot) in sections.iter().zip(scratch.iter_mut().take(count)) {
            if slot.ref_pass_mask.is_none() {
                continue;
            }
            if ctx.min_band == CallabilityBand::Band1Low {
                slot.called.clone_from(&slot.ref_pass_mask);
            } else if let Some(scope_mask) = slot.scope_mask.as_deref() {
                slot.called = Some(eval_called_leaf(sec, offset_u16, scope_mask)?);
            }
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
    let result = evaluate_borrowed_full(config, pos_0based, &cohort, slice, false);
    Ok((result.counts(), result))
}

#[cfg(test)]
mod tests {
    use std::ops::Range;

    use warptile_codec::RoaringBitmap as Bitmap;
    use warptile_codec::SpanningDeletionBuilder;
    use warptile_core::{
        AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
        ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass, WindowId,
    };

    use super::*;
    use crate::callability::{BandInterval, CallabilityPlane};
    use crate::planes::SitePlane;
    use crate::range_read::{
        SECTION_SUBTOC_LEN, plan_locus_leaf_ranges, plan_section_dir_ranges,
        wstp_dir_required_range,
    };
    use crate::section::ModalitySection;
    use crate::supertile::{LocusQuery, SuperTileBuilder};
    use crate::supertile_view::SuperTileView;

    type TestResult = Result<(), Box<dyn std::error::Error>>;

    fn slice_range<'a>(wire: &'a [u8], r: &Range<u64>) -> Result<&'a [u8], CoreError> {
        let s =
            usize::try_from(r.start).map_err(|_| CoreError::IntegerOverflow { context: "s" })?;
        let e = usize::try_from(r.end).map_err(|_| CoreError::IntegerOverflow { context: "e" })?;
        wire.get(s..e)
            .ok_or_else(|| CoreError::Codec("test range out of bounds".to_owned()))
    }

    fn eval_wire_via_leaf(
        wire: &[u8],
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<(CascadeCounts, CascadeResult), Box<dyn std::error::Error>> {
        let view = SuperTileView::open(wire)?;
        let allele_idx = view.allele_index(&query.allele_uid).ok_or("allele")?;
        let pos = view.allele_pos(allele_idx).ok_or("pos")?;
        let mut leaves = Vec::new();
        for entry in view
            .section_directory()?
            .into_iter()
            .filter(|e| e.stripe == query.stripe)
        {
            let sec_off = u64::from(entry.file_offset);
            let subtoc_end = sec_off + u64::try_from(SECTION_SUBTOC_LEN)?;
            let subtoc = SectionSubToc::parse(slice_range(wire, &(sec_off..subtoc_end))?)?;
            let dirs = plan_section_dir_ranges(sec_off, &subtoc);
            let header_prefix = slice_range(wire, &dirs.header_prefix)?;
            let mut sites_dir = slice_range(wire, &dirs.sites_dir)?;
            if let Some(exact) = wstp_dir_required_range(sec_off, &subtoc, sites_dir)? {
                sites_dir = slice_range(wire, &exact)?;
            }
            let tail = slice_range(wire, &dirs.tail)?;
            let plan = plan_locus_leaf_ranges(
                sec_off,
                &subtoc,
                header_prefix,
                sites_dir,
                pos,
                allele_idx,
            )?;
            let wbsi_subblock = match &plan.wbsi_subblock {
                Some(r) => slice_range(wire, &r.range)?,
                None => &[],
            };
            let site_block = match &plan.site_block {
                Some(r) => Some((r.kind, slice_range(wire, &r.range)?)),
                None => None,
            };
            leaves.push(SectionLeafBytes {
                subtoc,
                header_prefix,
                wbsi_subblock,
                site_block,
                tail,
            });
        }
        let win = view.window();
        let res = eval_locus_from_leaf_bytes(
            win,
            query.stripe,
            pos,
            allele_idx,
            query.min_band,
            query.active_mask,
            config,
            &leaves,
        )?;
        let cnt = eval_locus_counts_from_leaf_bytes(
            win,
            query.stripe,
            pos,
            allele_idx,
            query.min_band,
            query.active_mask,
            config,
            &leaves,
        )?;
        assert_eq!(res.0, cnt);
        assert_eq!(res.0, res.1.counts());
        Ok(res)
    }

    #[test]
    fn leaf_and_view_match_tile_for_cross_modality_inferred_stars_across_all_bands() -> TestResult {
        use CallabilityBand::{Band0Uncallable, Band1Low, Band2Medium, Band3HighPass};
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let site_pos = 200;
        let uid = AlleleUid {
            coord_system: CoordSystemDigest([7; 24]),
            anchor_sort_key: [8; 16],
            vrs_digest: [9; 24],
        };
        let make_cal = |pairs: &[(u16, CallabilityBand)]| -> Result<CallabilityPlane, CoreError> {
            let active: Bitmap = pairs.iter().map(|&(s, _)| u32::from(s)).collect();
            let ivs: Vec<BandInterval> = pairs
                .iter()
                .map(|&(s, band)| BandInterval {
                    local: LocalSubjectId(s),
                    start_0based: site_pos,
                    end_0based_excl: site_pos + 1,
                    band,
                })
                .collect();
            CallabilityPlane::build(win, &active, &ivs)
        };
        let mut builder = SuperTileBuilder::new(SuperTileId {
            window: win,
            stripe_group: 0,
        });
        let idx = builder.add_allele(uid, site_pos)?;

        let mut sdp = SpanningDeletionBuilder::new(win);
        for s in 0..4 {
            sdp.add_offsets(LocalSubjectId(s), 180, 220, false)?;
        }
        let mut wgs = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::SrsWgs,
            make_cal(&[
                (0, Band3HighPass),
                (1, Band0Uncallable),
                (2, Band0Uncallable),
                (3, Band0Uncallable),
            ])?,
        )
        .with_spanning_deletions(sdp.build()?);
        let carriers = Bitmap::of(&[0]);
        wgs.sites.push(SitePlane::new(
            idx,
            carriers.clone(),
            Bitmap::new(),
            Bitmap::new(),
            carriers,
            vec![20],
        )?);
        builder.add_section(wgs, &AssayScope::FullGenome)?;

        // WES has empty spanning_deletions, but explicit 0/0 calls for subjects 1 & 2.
        let wes = ModalitySection::new(
            SubjectStripeId(0),
            ModalitySlot::SrsWes,
            make_cal(&[(1, Band3HighPass), (2, Band1Low)])?,
        );
        builder.add_section(wes, &AssayScope::FullGenome)?;

        let tile = builder.build()?;
        let wire = tile.encode_wire()?;
        let view = SuperTileView::open(wire.as_slice())?;
        let cfg = CascadeConfig::autosomal(
            PrecedenceOrder::default_for_class(VariantClass::Snv),
            site_pos,
        );
        for min_band in [Band0Uncallable, Band1Low, Band2Medium, Band3HighPass] {
            let q = LocusQuery {
                stripe: SubjectStripeId(0),
                allele_uid: uid,
                min_band,
                active_mask: None,
            };
            let (tile_cnt, tile_full) = (
                tile.query_locus_counts(&q, &cfg)?,
                tile.query_locus_an(&q, &cfg)?,
            );
            let (leaf_cnt, leaf_full) = eval_wire_via_leaf(&wire, &q, &cfg)?;
            assert_eq!(tile_cnt, tile_full.counts());
            assert_eq!(view.query_locus_counts(&q, &cfg)?, tile_cnt);
            assert_eq!(view.query_locus_an(&q, &cfg)?, tile_full);
            assert_eq!(leaf_cnt, tile_cnt);
            assert_eq!(leaf_full, tile_full);
            assert_eq!(tile_cnt.star_ac, 1);
        }
        Ok(())
    }
}
