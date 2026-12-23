//! Partial `GetRange` single-locus cascade bridge for [`QueryContext`].
//!
//! Decodes ONLY the single `4 kb` `WBS2` callability sub-block, single Common/Rare site block(s)
//! covering `pos_0based`, and cached section tail (`WSDP` spanning deletions + ploidy exceptions)
//! to evaluate `query_locus_an` with 100% bit-exact parity against full-tile
//! [`warptile_stripe::SuperTileView`].

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use bytes::Bytes;
use croaring::{Bitmap, Portable};
use warptile_codec::{CommonPlaneBlock, ComplementBsiWindow, RareMiniBlock, SpanningDeletionPlane};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    CallabilityBand, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, PloidyException,
    PrecedenceOrder, SubjectStripeId, WindowId,
};
use warptile_stripe::{
    FLAG_SOMATIC, ModalityCallabilityInputs, PloidyEntry, SECTION_SUBTOC_LEN_U32, SectionDirEntry,
    SectionSubToc, SiteBlockKind, SiteBlockRange, SitePosting, StripeBitset, WbsiSubblockRange,
    dequantize_gq, plan_locus_leaf_ranges,
};

use crate::facts::covers;
use crate::frame::{len_u32, to_usize};
use crate::manifest::StripeStateRef;
use crate::query::{Locus, LocusResolution, QueryContext};
use crate::query_cascade::{
    CascadeScratch, accumulate_stripe_cascade, clamp_and_callable_inplace,
    populate_effective_ploidy,
};
use crate::tile_range_cache::PARTIAL_FETCH_MIN_TILE_BYTES;

struct SectionLeafRequest {
    wbsi: Option<(WbsiSubblockRange, usize)>,
    site_blocks: Vec<(u32, SiteBlockKind, usize)>,
}

impl QueryContext<'_> {
    /// Attempts to resolve a cold `.wtl` stripe for `query_locus_an` via coalesced `GetRange`
    /// partial reads without fetching the full `.wtl` object.
    ///
    /// Returns `Ok(true)` if resolved via partial range fetches, or `Ok(false)` to signal a clean
    /// fallback to full-tile [`crate::tile_cache::LruSuperTileCache::get_or_load_view`] (cached
    /// tile, `<= 96 KiB` tile, legacy tile without `WSEC`, or somatic tile with a matching allele).
    #[expect(
        clippy::too_many_arguments,
        clippy::too_many_lines,
        reason = "coalesced partial-range section resolution mirroring resolve_cold_tile_stripe"
    )]
    pub(crate) fn try_resolve_cold_tile_stripe_partial(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        sref: &StripeStateRef,
        scratch: &mut CascadeScratch,
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) -> Result<bool, CoreError> {
        if self.tile_cache.get_cached_view(&sref.object_key).is_some()
            || sref.byte_len <= PARTIAL_FETCH_MIN_TILE_BYTES
        {
            return Ok(false);
        }
        let cached_prefix = self.tile_cache.get_or_fetch_prefix(sref)?;
        let prefix = &cached_prefix.index;
        let prefetch = &cached_prefix.initial_bytes;
        if !prefix.has_section_subtoc() {
            return Ok(false);
        }
        let target_idx = locus.allele.and_then(|u| prefix.allele_index(&u));
        if prefix.header().flags & FLAG_SOMATIC != 0 && target_idx.is_some() {
            return Ok(false);
        }
        let Some(vector) = self.vectors.get(&stripe) else {
            return Ok(true);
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
                let site_ok = self
                    .manifest
                    .assay_scope(m)
                    .contains_locus(locus.contig, locus.pos)
                    && self.manifest.site_passes(locus.window, m, locus.pos);
                if !site_ok {
                    return None;
                }
                let active_bmp = vector.effective_active(m);
                (!active_bmp.is_empty()).then_some((entry, active_bmp))
            })
            .collect();
        if passing_entries.is_empty() {
            return Ok(true);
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

        let mut fetched = self.tile_cache.fetch_ranges_with_prefetch(
            &sref.object_key,
            unique_ranges,
            prefetch,
        )?;

        // When a Common block's [first, last] allele_idx span overlaps an interleaved Rare site,
        // plan_locus_leaf_ranges returns the Common block; check whether the allele is actually
        // present there and fetch its Rare mini-block if not.
        let mut fallback_ranges: Vec<Range<u64>> = Vec::new();
        let mut fallback_slots: Vec<(usize, usize)> = Vec::new();
        for (sec_idx, (((entry, _), meta), req)) in passing_entries
            .iter()
            .zip(metas.iter())
            .zip(requests.iter())
            .enumerate()
        {
            for (sb_idx, &(a_idx, kind, r_idx)) in req.site_blocks.iter().enumerate() {
                if kind == SiteBlockKind::Common
                    && let Some(bytes) = fetched.get(r_idx)
                    && !crate::tile_range_cache::common_block_contains_allele(bytes, a_idx)?
                    && let Some(rare_range) =
                        crate::tile_range_cache::plan_rare_block_range_from_wstp_dir(
                            u64::from(entry.file_offset),
                            &meta.subtoc,
                            &meta.wstp_dir,
                            a_idx,
                        )?
                {
                    fallback_ranges.push(rare_range);
                    fallback_slots.push((sec_idx, sb_idx));
                }
            }
        }
        if !fallback_ranges.is_empty() {
            let rare_chunks = self.tile_cache.fetch_ranges_with_prefetch(
                &sref.object_key,
                fallback_ranges,
                prefetch,
            )?;
            for ((sec_idx, sb_idx), chunk) in fallback_slots.into_iter().zip(rare_chunks) {
                let new_r_idx = fetched.len();
                fetched.push(chunk);
                if let Some(req) = requests.get_mut(sec_idx)
                    && let Some(slot) = req.site_blocks.get_mut(sb_idx)
                {
                    slot.1 = SiteBlockKind::Rare;
                    slot.2 = new_r_idx;
                }
            }
        }

        scratch.reset_stripe();
        let cfg = self.build_cascade_config(locus, stripe, order);
        let exp_ploidy = Box::new(cfg.expected_ploidy_masks());
        let min_band = self.manifest.policy.min_ref_band;
        let bsi_min_band = if min_band == CallabilityBand::Band0Uncallable {
            CallabilityBand::Band1Low
        } else {
            min_band
        };

        for (((entry, active_bmp), meta), req) in passing_entries
            .iter()
            .zip(metas.iter())
            .zip(requests.iter())
        {
            let modality = entry.modality;
            let ref_pass = match &req.wbsi {
                Some((wb, r_idx)) => {
                    let sub_bytes = fetched.get(*r_idx).map_or(&[][..], Bytes::as_ref);
                    decode_ref_pass_from_wbs2_leaf(
                        &meta.subtoc,
                        &meta.header_prefix,
                        wb.subblock_idx,
                        sub_bytes,
                        locus.window,
                        locus.pos,
                        bsi_min_band,
                    )?
                }
                None => StripeBitset::new(),
            };
            let (star_het, star_hom, ploidy) =
                decode_tail_stars_and_ploidy(&meta.tail, locus.window, locus.pos)?;
            let sites = decode_site_postings_from_blocks(&req.site_blocks, &fetched)?;

            scratch
                .inputs
                .push(ModalityCallabilityInputs::new(modality));
            let (Some(inp), Some(slot_meta)) = (
                scratch.inputs.last_mut(),
                scratch.metas.get_mut(usize::from(modality.as_u8())),
            ) else {
                continue;
            };
            inp.assay_scope_mask.fill_from_roaring(active_bmp)?;
            if modality.is_targeted() {
                inp.is_targeted_resolution_pass = Some(inp.assay_scope_mask.clone());
            }
            inp.sample_ref_pass_mask = ref_pass;
            for (_, sp) in &sites {
                inp.sample_ref_pass_mask.or_from_roaring(&sp.carriers)?;
            }
            if !star_het.is_empty() {
                inp.star_het.fill_from_roaring(&star_het)?;
            }
            if !star_hom.is_empty() {
                inp.star_hom.fill_from_roaring(&star_hom)?;
            }
            for p in &ploidy {
                match p.exception {
                    PloidyException::ZeroCopy => inp.ploidy_zero.set(p.local),
                    PloidyException::Haploid => inp.ploidy_haploid.set(p.local),
                    PloidyException::Diploid => inp.ploidy_diploid.set(p.local),
                }
            }
            populate_effective_ploidy(
                &exp_ploidy,
                inp,
                &mut scratch.any_exc,
                &mut scratch.tmp,
                slot_meta,
            );
            scratch.raw_het.clear_all();
            scratch.raw_hom.clear_all();

            if let Some(a_idx) = target_idx
                && let Ok(pos_idx) = sites.binary_search_by_key(&a_idx, |&(idx, _)| idx)
                && let Some((_, site)) = sites.get(pos_idx)
            {
                scratch.raw_hom.fill_from_roaring(&site.hom_alt)?;
                scratch.raw_het.fill_from_roaring(&site.het())?;
                for (rank, raw_local) in site.carriers.iter().enumerate() {
                    if let Ok(local_u16) = u16::try_from(raw_local) {
                        let def_gq = site.gq_bins.get(rank).copied().map_or(0, dequantize_gq);
                        let is_hom_p = site.hom_alt.contains(raw_local);
                        slot_meta.calls.insert(
                            local_u16,
                            (
                                site.phased.contains(raw_local),
                                site.pass.contains(raw_local),
                                def_gq,
                                is_hom_p,
                            ),
                        );
                    }
                }
            }
            clamp_and_callable_inplace(
                &scratch.raw_het,
                &scratch.raw_hom,
                &mut scratch.no_star,
                &mut scratch.any_carrier,
                &mut scratch.tmp,
                inp,
                slot_meta,
            );
        }

        accumulate_stripe_cascade(locus, stripe, &cfg, scratch, out, discordant)?;
        Ok(true)
    }
}

fn decode_ref_pass_from_wbs2_leaf(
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
    let tag_start = cur.position();
    let tag = cur.read_array::<4>()?;
    if tag != *b"WBS2" {
        return Err(CoreError::Codec(
            "partial fetch requires WBS2 indexed callability".to_owned(),
        ));
    }
    let active_len = to_usize(cur.read_varint_u64()?, "WBS2 active bitmap length")?;
    let _ = cur.read_slice(active_len)?;
    let active_end = cur.position();

    let header_and_active = cal_slice
        .get(tag_start..active_end)
        .ok_or_else(|| CoreError::Codec("truncated WBS2 active header".to_owned()))?;
    let mask = 1_u16 << u32::try_from(subblock_idx).unwrap_or(0);
    let sub_len = len_u32(subblock_bytes.len(), "WBS2 subblock length")?;

    let mut mini = WireWriter::with_capacity(
        header_and_active
            .len()
            .saturating_add(6)
            .saturating_add(subblock_bytes.len()),
    );
    mini.write_raw(header_and_active);
    mini.write_u16(mask);
    mini.write_u32(sub_len);
    mini.write_raw(subblock_bytes);

    let bsi = ComplementBsiWindow::decode_wire(mini.as_slice())?;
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
            SiteBlockKind::Rare => {
                if let Some(entry) = RareMiniBlock::lookup_in_wire(bytes, allele_idx)? {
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

fn decode_tail_stars_and_ploidy(
    tail: &[u8],
    window: WindowId,
    pos_0based: u32,
) -> Result<(Bitmap, Bitmap, Vec<PloidyEntry>), CoreError> {
    let mut cur = WireCursor::new(tail);
    let offset_u64 = u64::from(pos_0based).saturating_sub(window.start_pos_0based());
    let mut star_het = Bitmap::new();
    let mut star_hom = Bitmap::new();

    let sdp_raw = cur.read_bytes_u32()?;
    if !sdp_raw.is_empty()
        && let Ok(off16) = u16::try_from(offset_u64)
    {
        let sdp = SpanningDeletionPlane::decode_wire(sdp_raw)?;
        let (s_het, s_hom) = sdp.star_at(off16);
        star_het.or_inplace(&s_het);
        star_hom.or_inplace(&s_hom);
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
            star_het.or_inplace(&s_het);
            star_hom.or_inplace(&s_hom);
        }
    }

    let ploidy_count = to_usize(u64::from(cur.read_u32()?), "ploidy exception count")?;
    let mut ploidy = Vec::new();
    for _ in 0..ploidy_count {
        let local = LocalSubjectId(cur.read_u16()?);
        let start = cur.read_u32()?;
        let end = cur.read_u32()?;
        let exception = match cur.read_u8()? {
            0 => PloidyException::ZeroCopy,
            1 => PloidyException::Haploid,
            2 => PloidyException::Diploid,
            other => {
                return Err(CoreError::Codec(format!(
                    "invalid ploidy exception {other}"
                )));
            }
        };
        if covers(start, end, pos_0based) {
            ploidy.push(PloidyEntry { local, exception });
        }
    }
    Ok((star_het, star_hom, ploidy))
}
