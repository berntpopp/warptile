//! Zero-copy `.wtl` [`SuperTileView`] plane lookup and cold-tier fact extraction for hybrid
//! `.wtl + MemWAL` folding, re-compaction, and post-compaction `v1 -> v2` callset diffing.

use std::collections::BTreeMap;

use bytes::Bytes;
use croaring::Bitmap;
use warptile_core::{
    AlleleUid, CallabilityBand, CoreError, GlobalSubjectId, LocalSubjectId, LogHeteroplasmy,
    ModalitySlot, SubjectStripeId, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, CallabilitySubBlock, SuperTile, SuperTileView, dequantize_gq,
};

use crate::facts::{
    BandFact, CallFact, CoverFact, Fact, PloidyFact, SlotKind, StarFact, WitnessFact,
};
use crate::model::{AllelePlane, PlaneEntry};
use crate::tile_codec::TileAuxData;

/// Computes the [`PlaneEntry`] (`Common` vs `Rare` and `k_stripe`) of `allele` for `stripe`
/// directly from a zero-copy `.wtl` [`SuperTileView`].
///
/// # Errors
/// Returns wire or section decoding errors.
pub fn lookup_allele_plane_in_view(
    stripe: SubjectStripeId,
    view: &SuperTileView<Bytes>,
    allele: &AlleleUid,
) -> Result<Option<PlaneEntry>, CoreError> {
    let Some(a_idx) = view.allele_index(allele) else {
        return Ok(None);
    };
    let mut carriers = Bitmap::new();
    for entry in view.section_directory()? {
        if entry.stripe != stripe {
            continue;
        }
        if let Some(section) = view.decode_section(stripe, entry.modality)?
            && let Some(site) = section.site(a_idx)
        {
            carriers.or_inplace(site.carriers());
        }
    }
    if carriers.is_empty() {
        return Ok(None);
    }
    let k = u32::try_from(carriers.cardinality()).unwrap_or(u32::MAX);
    Ok(Some(PlaneEntry {
        plane: AllelePlane::classify(k),
        k_stripe: k,
    }))
}

/// Reconstructs the canonical window-clipped fact multiset (`fact -> 1`) of `stripe` from a `.wtl`
/// [`SuperTileView`] (and optional `.wtl.col` [`TileAuxData`]).
///
/// # Errors
/// Returns wire or section decoding errors.
#[expect(
    clippy::too_many_lines,
    reason = "complete lossless inverse of build_wtl_supertile"
)]
pub fn extract_facts_from_tile_view(
    stripe: SubjectStripeId,
    view: &SuperTileView<Bytes>,
    aux: Option<&TileAuxData>,
) -> Result<BTreeMap<Fact, i64>, CoreError> {
    let window = view.window();
    let win_start = u32::try_from(window.start_pos_0based()).unwrap_or(0);
    let mut out: BTreeMap<Fact, i64> = BTreeMap::new();
    let mk_subj =
        |local_raw: u16| GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local_raw));

    for entry in view.section_directory()? {
        if entry.stripe != stripe {
            continue;
        }
        let Some(section) = view.decode_section(stripe, entry.modality)? else {
            continue;
        };
        let modality = section.modality;

        extract_bsi_band_facts(stripe, window, modality, &section.callability, &mut out);

        let mut het_map: BTreeMap<(u32, u16), LogHeteroplasmy> = BTreeMap::new();
        for h in &section.heteroplasmy {
            het_map.insert((h.allele_idx, h.local.0), h.level);
        }
        for site in &section.sites {
            let Some(tile_allele) = view.allele(site.allele_idx())? else {
                continue;
            };
            let uid = tile_allele.uid;
            let bins = site.gq_bins();
            for (rank, raw_local) in site.carriers().iter().enumerate() {
                let Ok(local_u16) = u16::try_from(raw_local) else {
                    continue;
                };
                let is_hom_plane = site.hom_alt().contains(raw_local);
                let dosage = if is_hom_plane { 2 } else { 1 };
                let default_gq = bins.get(rank).copied().map_or(0, dequantize_gq);
                let (gq, hom) = aux
                    .and_then(|a| a.get_exact_call_attr(modality, &uid, local_u16))
                    .unwrap_or((default_gq, is_hom_plane));
                let call = CallFact {
                    allele_uid: uid,
                    subject: mk_subj(local_u16),
                    modality,
                    slot: SlotKind::Germline,
                    dosage,
                    hom,
                    phased: site.phased().contains(raw_local),
                    pass: site.pass().contains(raw_local),
                    gq,
                    somatic: false,
                    somatic_vaf: None,
                    heteroplasmy: het_map.get(&(site.allele_idx(), local_u16)).copied(),
                };
                out.insert(Fact::Call(call), 1);
            }
        }

        if aux.is_none_or(|a| a.star_facts.is_empty()) && !section.spanning_deletions.is_empty() {
            extract_sdp_star_facts(
                stripe,
                win_start,
                modality,
                &section.spanning_deletions,
                &mut out,
            );
        }

        for w in &section.witnesses {
            let wf = WitnessFact {
                subject: GlobalSubjectId::from_stripe_and_local(stripe, w.local),
                modality,
                allele_uid: w.witness.allele_uid,
                contig: w.witness.contig,
                pos_0based: w.witness.pos_0based,
                ad_alt: w.witness.ad_alt,
                dp: w.witness.dp,
                vaf_bps: w.witness.vaf_bps,
            };
            out.insert(Fact::Witness(wf), 1);
        }
        for p in &section.ploidy {
            let pf = PloidyFact {
                subject: GlobalSubjectId::from_stripe_and_local(stripe, p.local),
                modality,
                start_0based: p.start_0based,
                end_0based_excl: p.end_0based_excl,
                copies: p.exception.copy_count(),
            };
            out.insert(Fact::Ploidy(pf), 1);
        }
    }

    if view.header().flags & warptile_stripe::FLAG_SOMATIC != 0 {
        let tile = SuperTile::decode_wire(view.as_bytes())?;
        for plane in tile.somatic() {
            if plane.stripe() != stripe {
                continue;
            }
            let Some(tile_allele) = tile
                .alleles()
                .get(usize::try_from(plane.allele_idx()).unwrap_or(usize::MAX))
            else {
                continue;
            };
            for &(local, vaf) in plane.entries() {
                let call = CallFact {
                    allele_uid: tile_allele.uid,
                    subject: GlobalSubjectId::from_stripe_and_local(stripe, local),
                    modality: plane.modality(),
                    slot: SlotKind::Somatic,
                    dosage: 1,
                    hom: false,
                    phased: false,
                    pass: true,
                    gq: 40,
                    somatic: true,
                    somatic_vaf: Some(vaf),
                    heteroplasmy: None,
                };
                out.insert(Fact::Call(call), 1);
            }
        }
    }

    if let Some(a) = aux {
        for c in &a.zero_dosage_calls {
            out.insert(Fact::Call(*c), 1);
        }
        for &(modality, local_raw, s, e) in &a.band0_intervals {
            out.insert(
                Fact::Band(BandFact {
                    subject: mk_subj(local_raw),
                    modality,
                    start_0based: s,
                    end_0based_excl: e,
                    band: CallabilityBand::Band0Uncallable,
                }),
                1,
            );
        }
        for s in &a.star_facts {
            out.insert(Fact::Star(*s), 1);
        }
        for c in &a.extra_somatic {
            out.insert(Fact::Call(*c), 1);
        }
    }
    Ok(out)
}

fn materialize_polar(active: &Bitmap, pb: &warptile_stripe::PolarBitmap) -> Bitmap {
    if pb.is_complement {
        active.andnot(&pb.stored)
    } else {
        pb.stored.clone()
    }
}

#[derive(Clone, Copy)]
struct BsiExtractCtx {
    stripe: SubjectStripeId,
    win_start: u32,
    modality: ModalitySlot,
    /// Bands count at the plane's covered positions only.
    partly_covered: bool,
}

impl BsiExtractCtx {
    fn band_fact(self, local: u16, start_off: u32, end_off: u32, bits: u8) -> Fact {
        let band = BandFact {
            subject: GlobalSubjectId::from_stripe_and_local(self.stripe, LocalSubjectId(local)),
            modality: self.modality,
            start_0based: self.win_start.saturating_add(start_off),
            end_0based_excl: self.win_start.saturating_add(end_off),
            band: CallabilityBand::from_bits(bits),
        };
        if self.partly_covered {
            Fact::Run(band)
        } else {
            Fact::Band(band)
        }
    }
}

/// Emits the covered positions of a partly covered plane.
fn extract_covers(
    ctx: BsiExtractCtx,
    blocks: &[CallabilitySubBlock],
    out: &mut BTreeMap<Fact, i64>,
) {
    let mut covered = Bitmap::new();
    for (block, base) in blocks.iter().zip((ctx.win_start..).step_by(4096)) {
        match &block.covered {
            Some(offsets) => covered.or_inplace(&offsets.add_offset(i64::from(base))),
            None => covered.add_range(base..base.saturating_add(warptile_stripe::SUBBLOCK_BP)),
        }
    }
    let mut open: Option<(u32, u32)> = None;
    let mut emit = |(start, end): (u32, u32)| {
        out.insert(
            Fact::Cover(CoverFact::new(ctx.stripe, ctx.modality, start, end)),
            1,
        );
    };
    for pos in covered.iter() {
        match &mut open {
            Some((_, end)) if *end == pos => *end = pos.saturating_add(1),
            _ => {
                if let Some(range) = open.replace((pos, pos.saturating_add(1))) {
                    emit(range);
                }
            }
        }
    }
    if let Some(range) = open {
        emit(range);
    }
}

fn transition_subject_band(
    ctx: BsiExtractCtx,
    pos_off: u32,
    local_u16: u16,
    new_band_bits: u8,
    runs: &mut BTreeMap<u16, (u32, u8)>,
    out: &mut BTreeMap<Fact, i64>,
) {
    if let Some(&(start_off, prev_bits)) = runs.get(&local_u16) {
        if prev_bits == new_band_bits {
            return;
        }
        runs.remove(&local_u16);
        if start_off < pos_off {
            out.insert(ctx.band_fact(local_u16, start_off, pos_off, prev_bits), 1);
        }
    }
    if new_band_bits > 0 {
        runs.insert(local_u16, (pos_off, new_band_bits));
    }
}

fn extract_bsi_band_facts(
    stripe: SubjectStripeId,
    window: WindowId,
    modality: ModalitySlot,
    plane: &CallabilityPlane,
    out: &mut BTreeMap<Fact, i64>,
) {
    let active = plane.active();
    if active.is_empty() {
        return;
    }
    let blocks = plane.blocks();
    let ctx = BsiExtractCtx {
        partly_covered: blocks.iter().any(|b| b.covered.is_some()),
        stripe,
        win_start: u32::try_from(window.start_pos_0based()).unwrap_or(0),
        modality,
    };
    if ctx.partly_covered {
        extract_covers(ctx, &blocks, out);
    }
    let mut cur_p0 = Bitmap::new();
    let mut cur_p1 = Bitmap::new();
    let mut runs: BTreeMap<u16, (u32, u8)> = BTreeMap::new();

    for (blk_idx, block) in blocks.iter().enumerate() {
        let blk_base = u32::try_from(blk_idx)
            .unwrap_or(0)
            .saturating_mul(warptile_stripe::SUBBLOCK_BP);
        let next_p0 = materialize_polar(active, &block.slice0);
        let next_p1 = materialize_polar(active, &block.slice1);
        let mut changed = cur_p0.xor(&next_p0);
        changed.or_inplace(&cur_p1.xor(&next_p1));
        cur_p0 = next_p0;
        cur_p1 = next_p1;
        for raw_local in changed.iter() {
            if let Ok(local_u16) = u16::try_from(raw_local) {
                let bits = (u8::from(cur_p1.contains(raw_local)) << 1)
                    | u8::from(cur_p0.contains(raw_local));
                transition_subject_band(ctx, blk_base, local_u16, bits, &mut runs, out);
            }
        }
        for delta in &block.deltas {
            let pos_off = blk_base.saturating_add(u32::from(delta.offset_in_block));
            cur_p0.xor_inplace(&delta.slice0_xor);
            cur_p1.xor_inplace(&delta.slice1_xor);
            let flipped = delta.slice0_xor.or(&delta.slice1_xor);
            for raw_local in flipped.iter() {
                if let Ok(local_u16) = u16::try_from(raw_local) {
                    let bits = (u8::from(cur_p1.contains(raw_local)) << 1)
                        | u8::from(cur_p0.contains(raw_local));
                    transition_subject_band(ctx, pos_off, local_u16, bits, &mut runs, out);
                }
            }
        }
    }

    let end_off = warptile_core::WINDOW_SIZE_BP;
    for (local_u16, (start_off, bits)) in runs {
        if start_off < end_off {
            out.insert(ctx.band_fact(local_u16, start_off, end_off, bits), 1);
        }
    }
}

fn extract_sdp_star_facts(
    stripe: SubjectStripeId,
    win_start: u32,
    modality: ModalitySlot,
    sdp: &warptile_stripe::SpanningDeletionPlane,
    out: &mut BTreeMap<Fact, i64>,
) {
    let dummy_uid = AlleleUid {
        coord_system: warptile_core::CoordSystemDigest([0; 24]),
        anchor_sort_key: [0; 16],
        vrs_digest: [0; 24],
    };
    let mut active_runs: BTreeMap<u16, (u32, bool)> = BTreeMap::new();
    for off in 0..=u16::MAX {
        let (het, hom) = sdp.star_at(off);
        let pos = u32::from(off);
        let keys: Vec<u16> = active_runs.keys().copied().collect();
        for local_u16 in keys {
            let cur = if hom.contains(u32::from(local_u16)) {
                Some(true)
            } else if het.contains(u32::from(local_u16)) {
                Some(false)
            } else {
                None
            };
            if let Some(&(start_off, prev_hom)) = active_runs.get(&local_u16)
                && cur != Some(prev_hom)
            {
                active_runs.remove(&local_u16);
                out.insert(
                    Fact::Star(StarFact {
                        subject: GlobalSubjectId::from_stripe_and_local(
                            stripe,
                            LocalSubjectId(local_u16),
                        ),
                        modality,
                        start_0based: win_start.saturating_add(start_off),
                        end_0based_excl: win_start.saturating_add(pos),
                        is_hom: prev_hom,
                        origin_allele: dummy_uid,
                    }),
                    1,
                );
            }
        }
        for raw in hom.iter() {
            if let Ok(l) = u16::try_from(raw) {
                active_runs.entry(l).or_insert((pos, true));
            }
        }
        for raw in het.iter() {
            if let Ok(l) = u16::try_from(raw) {
                active_runs.entry(l).or_insert((pos, false));
            }
        }
    }
    let end_off = warptile_core::WINDOW_SIZE_BP;
    for (local_u16, (start_off, is_hom)) in active_runs {
        out.insert(
            Fact::Star(StarFact {
                subject: GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local_u16)),
                modality,
                start_0based: win_start.saturating_add(start_off),
                end_0based_excl: win_start.saturating_add(end_off),
                is_hom,
                origin_allele: dummy_uid,
            }),
            1,
        );
    }
}
