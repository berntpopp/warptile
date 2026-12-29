//! Partial `GetRange` single-locus cascade bridge for [`QueryContext`].
//!
//! Decodes ONLY the single `4 kb` `WBS2`/`WBS3` callability sub-block, single Common/Rare site
//! block(s) covering `pos_0based`, and cached section tail (`WSDP` spanning deletions + ploidy
//! exceptions) to evaluate `query_locus_an` with 100% bit-exact parity against full-tile
//! [`warptile_stripe::SuperTileView`].

use std::collections::BTreeMap;
use std::ops::Range;

use bytes::Bytes;
use warptile_codec::{
    BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG, CommonPlaneBlock, ComplementBsiWindow,
    RareMiniBlock, SpanningDeletionPlane,
};
use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_core::wire::WireCursor;
use warptile_core::{
    CallabilityBand, ContigId, CoreError, ModalitySlot, SubjectStripeId, WindowId,
};
use warptile_stripe::{
    FLAG_SOMATIC, LocusSectionSlice, OwnCalls, PloidyEntry, PloidyItem, SECTION_SUBTOC_LEN_U32,
    SectionDirEntry, SectionSubToc, SiteBlockKind, SiteBlockRange, SitePosting, StripeBitset,
    WbsiSubblockRange, add_own_record, plan_locus_leaf_ranges, plan_rare_site_block_range,
    plan_wsyl_site_block_range, read_ploidy, wsyl_block_contains_allele,
};

use crate::facts::covers;
use crate::frame::to_usize;
use crate::manifest::StripeStateRef;
use crate::query::{Locus, QueryContext};
use crate::tile_range_cache::PARTIAL_FETCH_MIN_TILE_BYTES;

/// Per-modality section slices of one compacted stripe at one locus.
pub(crate) struct ColdLocusSlices {
    pub(crate) slices: Vec<(ModalitySlot, LocusSectionSlice)>,
    /// Tile index of the queried allele.
    pub(crate) target_idx: Option<u32>,
}

struct SectionLeafRequest {
    wbsi: Option<(WbsiSubblockRange, usize)>,
    site_blocks: Vec<(u32, SiteBlockKind, usize)>,
}

impl QueryContext<'_> {
    /// Attempts to read the sections of a cold `.wtl` tile without parts at one locus via coalesced `GetRange`
    /// partial reads without fetching the full `.wtl` object.
    ///
    /// Returns `Ok(None)` to signal a clean fallback to full-tile [`crate::tile_cache::LruSuperTileCache::get_or_load_view`] (cached
    /// tile, `<= 96 KiB` tile, legacy tile without `WSEC`, or somatic tile with a matching allele).
    #[expect(
        clippy::too_many_lines,
        reason = "one coalesced plan -> fetch -> decode pass over all sections"
    )]
    pub(crate) fn fetch_locus_slices_partial(
        &self,
        locus: Locus,
        stripe: SubjectStripeId,
        sref: &StripeStateRef,
    ) -> Result<Option<ColdLocusSlices>, CoreError> {
        if self.tile_cache.get_cached_view(sref).is_some()
            || sref.byte_len <= PARTIAL_FETCH_MIN_TILE_BYTES
        {
            return Ok(None);
        }
        let cached_prefix = self.tile_cache.get_or_fetch_prefix(sref)?;
        let prefix = &cached_prefix.index;
        let prefetch = &cached_prefix.initial_bytes;
        if !prefix.has_section_subtoc() {
            return Ok(None);
        }
        let target_idx = locus.allele.and_then(|u| prefix.allele_index(&u));
        if prefix.header().flags & FLAG_SOMATIC != 0 && target_idx.is_some() {
            return Ok(None);
        }
        let Some(vector) = self.vectors.get(&stripe) else {
            return Ok(Some(ColdLocusSlices {
                slices: Vec::new(),
                target_idx,
            }));
        };
        let alleles_at_locus = prefix.alleles_at_pos(locus.pos)?;
        let mut allele_indices: Vec<u32> = alleles_at_locus.iter().map(|&(idx, _)| idx).collect();
        if let Some(t_idx) = target_idx
            && !allele_indices.contains(&t_idx)
        {
            allele_indices.push(t_idx);
        }
        allele_indices.sort_unstable();
        allele_indices.dedup();

        let passing_entries: Vec<(SectionDirEntry, Bitmap)> = prefix
            .section_entries_for_stripe(stripe)?
            .into_iter()
            .filter_map(|entry| {
                let m = entry.modality;
                let site_ok = self.locus_in_scope(m, locus.contig, locus.pos);
                if !site_ok {
                    return None;
                }
                let active_bmp = vector.effective_active(m);
                (!active_bmp.is_empty()).then_some((entry, active_bmp))
            })
            .collect();
        if passing_entries.is_empty() {
            return Ok(Some(ColdLocusSlices {
                slices: Vec::new(),
                target_idx,
            }));
        }

        let dir_only: Vec<SectionDirEntry> = passing_entries.iter().map(|(e, _)| *e).collect();
        let metas =
            self.tile_cache
                .get_or_fetch_section_metas(&sref.object_key, &dir_only, prefetch)?;

        let mut unique_ranges: Vec<Range<u64>> = Vec::new();
        let mut range_dedup: BTreeMap<(u64, u64), usize> = BTreeMap::new();
        let mut requests: Vec<SectionLeafRequest> = Vec::with_capacity(passing_entries.len());

        let mut intern_range = |r: Range<u64>| -> Option<usize> {
            if r.start >= r.end {
                return None;
            }
            if let Some(&idx) = range_dedup.get(&(r.start, r.end)) {
                return Some(idx);
            }
            let idx = unique_ranges.len();
            range_dedup.insert((r.start, r.end), idx);
            unique_ranges.push(r);
            Some(idx)
        };

        for ((entry, _), meta) in passing_entries.iter().zip(metas.iter()) {
            let probe_allele = allele_indices.first().copied().unwrap_or(u32::MAX);
            let first_plan = plan_locus_leaf_ranges(
                u64::from(entry.file_offset),
                &meta.subtoc,
                &meta.header_prefix,
                &meta.wstp_dir,
                locus.pos,
                probe_allele,
            )?;
            let wbsi = first_plan.wbsi_subblock.and_then(|wb| {
                let idx = intern_range(wb.range.clone())?;
                Some((wb, idx))
            });
            let mut site_blocks: Vec<(u32, SiteBlockKind, usize)> =
                Vec::with_capacity(allele_indices.len());
            if let Some(&first_a) = allele_indices.first()
                && let Some(SiteBlockRange { kind, range }) = first_plan.site_block
                && let Some(idx) = intern_range(range)
            {
                site_blocks.push((first_a, kind, idx));
            }
            for &a_idx in allele_indices.iter().skip(1) {
                let plan = plan_locus_leaf_ranges(
                    u64::from(entry.file_offset),
                    &meta.subtoc,
                    &meta.header_prefix,
                    &meta.wstp_dir,
                    locus.pos,
                    a_idx,
                )?;
                if let Some(SiteBlockRange { kind, range }) = plan.site_block
                    && let Some(idx) = intern_range(range)
                {
                    site_blocks.push((a_idx, kind, idx));
                }
            }
            requests.push(SectionLeafRequest { wbsi, site_blocks });
        }

        let extra_slices = crate::tile_range_cache::collect_wstp_dir_slices(&dir_only, &metas);
        let mut fetched = self.tile_cache.fetch_ranges_with_cached_slices(
            &sref.object_key,
            unique_ranges,
            prefetch,
            &extra_slices,
        )?;

        // When a Common block's [first, last] allele_idx span overlaps an interleaved Rare site,
        // plan_locus_leaf_ranges returns the Common block; check whether the allele is actually
        // present there and fetch its Rare mini-block if not.
        let mut fallback_ranges: Vec<Range<u64>> = Vec::new();
        let mut fallback_slots: Vec<(usize, usize, SiteBlockKind)> = Vec::new();
        for (sec_idx, (((entry, _), meta), req)) in passing_entries
            .iter()
            .zip(metas.iter())
            .zip(requests.iter())
            .enumerate()
        {
            for (sb_idx, &(a_idx, kind, r_idx)) in req.site_blocks.iter().enumerate() {
                let missing_in_block = match kind {
                    SiteBlockKind::Common => {
                        fetched
                            .get(r_idx)
                            .map(|b| {
                                crate::tile_range_cache::common_block_contains_allele(b, a_idx)
                            })
                            .transpose()?
                            == Some(false)
                    }
                    SiteBlockKind::Wsyl => {
                        fetched
                            .get(r_idx)
                            .map(|b| wsyl_block_contains_allele(b, a_idx))
                            .transpose()?
                            == Some(false)
                    }
                    SiteBlockKind::Rare | SiteBlockKind::RareLegacyGq => false,
                };
                if missing_in_block {
                    let wsyl_fb = if kind == SiteBlockKind::Common {
                        plan_wsyl_site_block_range(
                            u64::from(entry.file_offset),
                            &meta.subtoc,
                            &meta.wstp_dir,
                            a_idx,
                        )?
                    } else {
                        None
                    };
                    if let Some(fb) = wsyl_fb {
                        fallback_ranges.push(fb.range);
                        fallback_slots.push((sec_idx, sb_idx, fb.kind));
                    } else if let Some(rare_block) = plan_rare_site_block_range(
                        u64::from(entry.file_offset),
                        &meta.subtoc,
                        &meta.wstp_dir,
                        a_idx,
                    )? {
                        fallback_ranges.push(rare_block.range);
                        fallback_slots.push((sec_idx, sb_idx, rare_block.kind));
                    }
                }
            }
        }
        if !fallback_ranges.is_empty() {
            let rare_chunks = self.tile_cache.fetch_ranges_with_cached_slices(
                &sref.object_key,
                fallback_ranges,
                prefetch,
                &extra_slices,
            )?;
            for ((sec_idx, sb_idx, kind), chunk) in fallback_slots.into_iter().zip(rare_chunks) {
                let new_r_idx = fetched.len();
                fetched.push(chunk);
                if let Some(req) = requests.get_mut(sec_idx)
                    && let Some(slot) = req.site_blocks.get_mut(sb_idx)
                {
                    slot.1 = kind;
                    slot.2 = new_r_idx;
                }
            }
        }

        let min_band = self.policy.min_ref_band.max(CallabilityBand::Band1Low);
        let mut slices = Vec::with_capacity(passing_entries.len());
        for (((entry, _), meta), req) in passing_entries
            .iter()
            .zip(metas.iter())
            .zip(requests.iter())
        {
            let band_mask = |band| match &req.wbsi {
                Some((wb, r_idx)) => decode_ref_pass_from_wbsi_leaf(
                    &meta.subtoc,
                    &meta.header_prefix,
                    wb.subblock_idx,
                    fetched.get(*r_idx).map_or(&[][..], Bytes::as_ref),
                    locus.window,
                    locus.pos,
                    band,
                ),
                None => Ok(StripeBitset::new()),
            };
            let tail =
                decode_tail_stars_and_ploidy(&meta.tail, locus.window, locus.pos, target_idx)?;
            let slice = LocusSectionSlice {
                active: StripeBitset::new(),
                ref_pass: band_mask(min_band)?,
                called: band_mask(CallabilityBand::Band1Low)?,
                star_het: tail.star_het,
                star_hom: tail.star_hom,
                inferred_het: tail.inferred_het,
                inferred_hom: tail.inferred_hom,
                ploidy: tail.ploidy,
                star_ploidy: tail.star_ploidy,
                own_calls: tail.own_calls,
                sites: decode_site_postings_from_blocks(&req.site_blocks, &fetched)?,
            };
            slices.push((entry.modality, slice));
        }
        Ok(Some(ColdLocusSlices { slices, target_idx }))
    }
}

fn decode_ref_pass_from_wbsi_leaf(
    subtoc: &SectionSubToc,
    header_prefix: &[u8],
    subblock_idx: usize,
    subblock_bytes: &[u8],
    expected_window: WindowId,
    pos_0based: u32,
    min_band: CallabilityBand,
) -> Result<StripeBitset, CoreError> {
    if subblock_bytes.is_empty() || subblock_idx >= 16 {
        return Ok(StripeBitset::new());
    }
    let cal_rel = to_usize(
        u64::from(
            subtoc
                .callability_off
                .checked_sub(SECTION_SUBTOC_LEN_U32)
                .ok_or_else(|| CoreError::Codec("invalid WSEC callability_off".to_owned()))?,
        ),
        "callability relative offset",
    )?;
    let cal_slice = header_prefix.get(cal_rel..).ok_or(CoreError::WireEof {
        needed: cal_rel.saturating_add(10),
        remaining: header_prefix.len(),
    })?;
    let mut cur = WireCursor::new(cal_slice);
    let contig = ContigId(cur.read_u16()?);
    let window_idx = cur.read_u32()?;
    let window = WindowId { contig, window_idx };
    if window != expected_window {
        return Err(CoreError::Codec(
            "callability plane window mismatch".to_owned(),
        ));
    }
    let wbsi_len = cur.read_u32()?;
    if wbsi_len == 0 {
        return Ok(StripeBitset::new());
    }
    let tag = cur.read_array::<4>()?;
    if ![BSI_V2_TAG, BSI_V3_TAG, BSI_V4_TAG, BSI_V5_TAG].contains(&tag) {
        return Err(CoreError::Codec(
            "partial fetch requires indexed (WBS2 to WBS5) callability".to_owned(),
        ));
    }
    let active_len = to_usize(cur.read_varint_u64()?, "WBS2/WBS3 active bitmap length")?;
    let active_bytes = cur.read_slice(active_len)?;
    let active_bm = Bitmap::try_deserialize::<Portable>(active_bytes)
        .ok_or_else(|| CoreError::Codec("corrupt WBS2/WBS3 active bitmap".to_owned()))?;
    if active_bm.is_empty() {
        return Ok(StripeBitset::new());
    }

    let bsi =
        ComplementBsiWindow::decode_subblock_body(tag, active_bm, subblock_idx, subblock_bytes)?;
    let offset_u64 = u64::from(pos_0based)
        .checked_sub(expected_window.start_pos_0based())
        .ok_or(CoreError::InvalidInterval {
            start: pos_0based,
            end: pos_0based.saturating_add(1),
        })?;
    let offset = u16::try_from(offset_u64).map_err(|_| CoreError::InvalidInterval {
        start: pos_0based,
        end: pos_0based.saturating_add(1),
    })?;
    let bm = bsi.callable_bitmap_at(offset, min_band, bsi.active());
    let mut out = StripeBitset::new();
    out.fill_from_roaring(&bm)?;
    Ok(out)
}

fn decode_site_postings_from_blocks(
    site_blocks: &[(u32, SiteBlockKind, usize)],
    fetched: &[Bytes],
) -> Result<Vec<(u32, SitePosting)>, CoreError> {
    let mut out = Vec::with_capacity(site_blocks.len());
    for &(allele_idx, kind, r_idx) in site_blocks {
        let Some(bytes) = fetched.get(r_idx) else {
            continue;
        };
        match kind {
            SiteBlockKind::Common => {
                let block = CommonPlaneBlock::decode_wire(bytes)?;
                if let Some(site) = block.site(allele_idx) {
                    out.push((
                        allele_idx,
                        SitePosting {
                            carriers: site.carriers.clone(),
                            hom_alt: site.hom_alt.clone(),
                            phased: site.phased.clone(),
                            pass: site.pass.clone(),
                            gq_bins: Vec::new(),
                        },
                    ));
                }
            }
            SiteBlockKind::Wsyl => {
                if let Some(posting) = warptile_stripe::decode_wsyl_site_posting(bytes, allele_idx)?
                {
                    out.push((allele_idx, posting));
                }
            }
            SiteBlockKind::Rare | SiteBlockKind::RareLegacyGq => {
                if let Some(mut entry) = RareMiniBlock::lookup_in_wire(bytes, allele_idx)? {
                    if kind == SiteBlockKind::RareLegacyGq {
                        entry = entry.into_legacy_gq();
                    }
                    let k = entry.carrier_count();
                    let mut carriers = Bitmap::new();
                    let mut hom_alt = Bitmap::new();
                    let mut phased = Bitmap::new();
                    let mut pass = Bitmap::new();
                    let mut gq_bins = Vec::with_capacity(k);
                    for rank in 0..k {
                        if let Some(call) = entry.call_at(rank) {
                            let raw = u32::from(call.subject.0);
                            carriers.add(raw);
                            if call.hom_alt {
                                hom_alt.add(raw);
                            }
                            if call.phased {
                                phased.add(raw);
                            }
                            if call.pass {
                                pass.add(raw);
                            }
                            gq_bins.push(entry.gq_nibble(rank).unwrap_or(0));
                        }
                    }
                    out.push((
                        allele_idx,
                        SitePosting {
                            carriers,
                            hom_alt,
                            phased,
                            pass,
                            gq_bins,
                        },
                    ));
                }
            }
        }
    }
    out.sort_unstable_by_key(|&(idx, _)| idx);
    Ok(out)
}

/// Locus-specific part of a section tail: explicit and inferred stars, and ploidy exceptions.
#[derive(Default)]
struct TailEvidence {
    star_het: Bitmap,
    star_hom: Bitmap,
    inferred_het: Bitmap,
    inferred_hom: Bitmap,
    ploidy: Vec<PloidyEntry>,
    star_ploidy: Vec<PloidyEntry>,
    /// Own calls of the queried allele.
    own_calls: Vec<OwnCalls>,
}

fn decode_tail_stars_and_ploidy(
    tail: &[u8],
    window: WindowId,
    pos_0based: u32,
    target_idx: Option<u32>,
) -> Result<TailEvidence, CoreError> {
    let mut cur = WireCursor::new(tail);
    let offset_u64 = u64::from(pos_0based).saturating_sub(window.start_pos_0based());
    let mut out = TailEvidence::default();

    let sdp_raw = cur.read_bytes_u32()?;
    if !sdp_raw.is_empty()
        && let Ok(off16) = u16::try_from(offset_u64)
    {
        (out.inferred_het, out.inferred_hom) =
            SpanningDeletionPlane::decode_wire(sdp_raw)?.star_at(off16);
    }

    let star_count = to_usize(u64::from(cur.read_u32()?), "star count")?;
    for _ in 0..star_count {
        let s_pos = cur.read_u32()?;
        let het_raw = cur.read_bytes_u32()?;
        let hom_raw = cur.read_bytes_u32()?;
        if s_pos == pos_0based {
            let s_het = Bitmap::try_deserialize::<Portable>(het_raw)
                .ok_or_else(|| CoreError::Codec("corrupt star_het bitmap".to_owned()))?;
            let s_hom = Bitmap::try_deserialize::<Portable>(hom_raw)
                .ok_or_else(|| CoreError::Codec("corrupt star_hom bitmap".to_owned()))?;
            out.star_het.or_inplace(&s_het);
            out.star_hom.or_inplace(&s_hom);
        }
    }

    read_ploidy(&mut cur, |item| {
        let (list, p) = match item {
            PloidyItem::All(p) => (&mut out.ploidy, p),
            PloidyItem::InferredStar(p) => (&mut out.star_ploidy, p),
            PloidyItem::OwnRecord {
                allele_idx,
                single,
                subjects,
            } => {
                if target_idx == Some(allele_idx) {
                    add_own_record(&mut out.own_calls, allele_idx, single, &subjects);
                }
                return;
            }
        };
        if covers(p.start_0based, p.end_0based_excl, pos_0based) {
            let (local, exception) = (p.local, p.exception);
            list.push(PloidyEntry { local, exception });
        }
    })?;
    Ok(out)
}
