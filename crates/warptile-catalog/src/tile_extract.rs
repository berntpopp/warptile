//! Zero-copy `.wtl` [`SuperTileView`] plane lookup and cold-tier fact extraction for hybrid
//! `.wtl + MemWAL` folding, re-compaction, and post-compaction `v1 -> v2` callset diffing.

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use croaring::Bitmap;
use warptile_core::{
    AlleleUid, CallabilityBand, CoreError, GlobalSubjectId, LocalSubjectId, LogHeteroplasmy,
    ModalitySlot, SubjectStripeId, WindowId,
};
use warptile_stripe::{CallabilityPlane, SuperTile, SuperTileView, dequantize_gq};

use crate::facts::{BandFact, CallFact, Fact, PloidyFact, SlotKind, StarFact, WitnessFact};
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
                    .and_then(|a| a.exact_call_attrs.get(&(modality, uid, local_u16)).copied())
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

fn extract_bsi_band_facts(
    stripe: SubjectStripeId,
    window: WindowId,
    modality: ModalitySlot,
    plane: &CallabilityPlane,
    out: &mut BTreeMap<Fact, i64>,
) {
    if plane.active().is_empty() {
        return;
    }
    let bsi = plane.bsi();
    let win_start = u32::try_from(window.start_pos_0based()).unwrap_or(0);
    let mut offsets: BTreeSet<u32> = BTreeSet::new();
    offsets.insert(0);
    offsets.insert(warptile_core::WINDOW_SIZE_BP);
    for (blk_idx, block) in plane.blocks().iter().enumerate() {
        let blk_base = u32::try_from(blk_idx)
            .unwrap_or(0)
            .saturating_mul(warptile_stripe::SUBBLOCK_BP);
        offsets.insert(blk_base);
        for d in &block.deltas {
            offsets.insert(blk_base.saturating_add(u32::from(d.offset_in_block)));
        }
    }
    let pts: Vec<u32> = offsets.into_iter().collect();
    for raw_local in plane.active().iter() {
        let Ok(local_u16) = u16::try_from(raw_local) else {
            continue;
        };
        let local = LocalSubjectId(local_u16);
        let subject = GlobalSubjectId::from_stripe_and_local(stripe, local);
        let mut run: Option<(u32, u32, CallabilityBand)> = None;
        for pair in pts.windows(2) {
            let &[s_off, e_off] = pair else {
                continue;
            };
            if s_off >= e_off {
                continue;
            }
            let Ok(off16) = u16::try_from(s_off) else {
                continue;
            };
            let band = bsi.band_of(off16, local);
            if band == CallabilityBand::Band0Uncallable {
                if let Some((rs, re, rb)) = run.take() {
                    out.insert(
                        Fact::Band(BandFact {
                            subject,
                            modality,
                            start_0based: win_start.saturating_add(rs),
                            end_0based_excl: win_start.saturating_add(re),
                            band: rb,
                        }),
                        1,
                    );
                }
            } else {
                match &mut run {
                    Some((_, re, rb)) if *rb == band && *re == s_off => *re = e_off,
                    Some((rs, re, rb)) => {
                        out.insert(
                            Fact::Band(BandFact {
                                subject,
                                modality,
                                start_0based: win_start.saturating_add(*rs),
                                end_0based_excl: win_start.saturating_add(*re),
                                band: *rb,
                            }),
                            1,
                        );
                        run = Some((s_off, e_off, band));
                    }
                    None => run = Some((s_off, e_off, band)),
                }
            }
        }
        if let Some((rs, re, rb)) = run {
            out.insert(
                Fact::Band(BandFact {
                    subject,
                    modality,
                    start_0based: win_start.saturating_add(rs),
                    end_0based_excl: win_start.saturating_add(re),
                    band: rb,
                }),
                1,
            );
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
