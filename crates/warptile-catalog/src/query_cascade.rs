//! Cold `.wtl` [`CachedSuperTile`] -> [`warptile_stripe::evaluate_stripe_cascade_bitsets`] bridge
//! and reusable heap-pinned [`CascadeScratch`] bitset workspace.

use std::collections::{BTreeMap, BTreeSet};

use bytes::Bytes;
use warptile_core::{
    CallabilityBand, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, PloidyException,
    PrecedenceOrder, SubjectStripeId,
};
use warptile_stripe::{
    CascadeConfig, ModalityCallabilityInputs, PloidyMasks, StripeBitset, SuperTileView,
    dequantize_gq, evaluate_stripe_cascade_bitsets,
};

use crate::facts::{CallFact, SlotKind, covers};
use crate::query::{Locus, LocusResolution, QueryContext, ResolvedSubject, collect_cold_somatic};
use crate::tile_codec::TileAuxData;

/// Reusable heap-pinned `8 KiB` bitset scratch buffers shared across stripes during a locus query.
pub(crate) struct CascadeScratch {
    pub(crate) inputs: Vec<ModalityCallabilityInputs>,
    pub(crate) metas: Vec<ModalityCarrierMeta>,
    pub(crate) raw_het: Box<StripeBitset>,
    pub(crate) raw_hom: Box<StripeBitset>,
    pub(crate) any_exc: Box<StripeBitset>,
    pub(crate) no_star: Box<StripeBitset>,
    pub(crate) any_carrier: Box<StripeBitset>,
    pub(crate) tmp: Box<StripeBitset>,
    resolved_nz: Box<StripeBitset>,
    seen_once: Box<StripeBitset>,
    seen_twice: Box<StripeBitset>,
}

impl CascadeScratch {
    pub(crate) fn new() -> Self {
        Self {
            inputs: Vec::with_capacity(8),
            metas: (0..8).map(|_| ModalityCarrierMeta::default()).collect(),
            raw_het: Box::new(StripeBitset::new()),
            raw_hom: Box::new(StripeBitset::new()),
            any_exc: Box::new(StripeBitset::new()),
            no_star: Box::new(StripeBitset::new()),
            any_carrier: Box::new(StripeBitset::new()),
            tmp: Box::new(StripeBitset::new()),
            resolved_nz: Box::new(StripeBitset::new()),
            seen_once: Box::new(StripeBitset::new()),
            seen_twice: Box::new(StripeBitset::new()),
        }
    }

    pub(crate) fn reset_stripe(&mut self) {
        self.inputs.clear();
        for m in &mut self.metas {
            m.calls.clear();
            m.active = false;
        }
    }
}

pub(crate) struct ModalityCarrierMeta {
    pub(crate) active: bool,
    pub(crate) calls: BTreeMap<u16, (bool, bool, u8, bool)>,
    pub(crate) eff_hap: Box<StripeBitset>,
    pub(crate) eff_dip: Box<StripeBitset>,
    pub(crate) eff_zero: Box<StripeBitset>,
    pub(crate) callable_nonzero: Box<StripeBitset>,
}

impl Default for ModalityCarrierMeta {
    fn default() -> Self {
        Self {
            active: false,
            calls: BTreeMap::new(),
            eff_hap: Box::new(StripeBitset::new()),
            eff_dip: Box::new(StripeBitset::new()),
            eff_zero: Box::new(StripeBitset::new()),
            callable_nonzero: Box::new(StripeBitset::new()),
        }
    }
}

impl QueryContext<'_> {
    #[expect(
        clippy::too_many_arguments,
        clippy::too_many_lines,
        reason = "lazy single-locus SuperTileView -> cascade bridge"
    )]
    pub(crate) fn resolve_cold_tile_stripe(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        view: &SuperTileView<Bytes>,
        aux: Option<&TileAuxData>,
        scratch: &mut CascadeScratch,
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) -> Result<(), CoreError> {
        let Some(vector) = self.vectors.get(&stripe) else {
            return Ok(());
        };
        if let Some(target_uid) = locus.allele {
            collect_cold_somatic(stripe, target_uid, view, aux, vector, &mut out.somatic)?;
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
        let alleles_at_locus = view.alleles_at_pos(locus.pos)?;
        let target_idx = locus.allele.and_then(|u| view.allele_index(&u));
        let mut allele_indices: Vec<u32> = alleles_at_locus.iter().map(|&(idx, _)| idx).collect();
        if let Some(t_idx) = target_idx
            && !allele_indices.contains(&t_idx)
        {
            allele_indices.push(t_idx);
        }

        for dir_entry in view.section_directory()? {
            if dir_entry.stripe != stripe {
                continue;
            }
            let modality = dir_entry.modality;
            let site_ok = self
                .manifest
                .assay_scope(modality)
                .contains_locus(locus.contig, locus.pos)
                && self.manifest.site_passes(locus.window, modality, locus.pos);
            if !site_ok {
                continue;
            }
            let active_bmp = vector.effective_active(modality);
            if active_bmp.is_empty() {
                continue;
            }
            let Some(warptile_stripe::LocusSectionSlice {
                ref_pass,
                star_het,
                star_hom,
                ploidy,
                sites,
                ..
            }) = view.decode_locus_section_slice(
                stripe,
                modality,
                locus.pos,
                bsi_min_band,
                &allele_indices,
            )?
            else {
                continue;
            };
            scratch
                .inputs
                .push(ModalityCallabilityInputs::new(modality));
            let (Some(inp), Some(slot_meta)) = (
                scratch.inputs.last_mut(),
                scratch.metas.get_mut(usize::from(modality.as_u8())),
            ) else {
                continue;
            };
            inp.assay_scope_mask.fill_from_roaring(&active_bmp)?;
            if modality.is_targeted() {
                inp.is_targeted_resolution_pass = Some(inp.assay_scope_mask.clone());
            }

            inp.sample_ref_pass_mask = ref_pass;
            if min_band == CallabilityBand::Band0Uncallable
                && let Some(a) = aux
            {
                for &(m, local_raw, s, e) in &a.band0_intervals {
                    if m == modality && covers(s, e, locus.pos) {
                        inp.sample_ref_pass_mask.set(LocalSubjectId(local_raw));
                    }
                }
            }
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

            if let (Some(uid), Some(a_idx)) = (locus.allele, target_idx)
                && let Ok(pos_idx) = sites.binary_search_by_key(&a_idx, |&(idx, _)| idx)
                && let Some((_, site)) = sites.get(pos_idx)
            {
                scratch.raw_hom.fill_from_roaring(&site.hom_alt)?;
                scratch.raw_het.fill_from_roaring(&site.het())?;
                for (rank, raw_local) in site.carriers.iter().enumerate() {
                    if let Ok(local_u16) = u16::try_from(raw_local) {
                        let def_gq = site.gq_bins.get(rank).copied().map_or(0, dequantize_gq);
                        let is_hom_p = site.hom_alt.contains(raw_local);
                        let (gq, orig_hom) = aux
                            .and_then(|a| a.get_exact_call_attr(modality, &uid, local_u16))
                            .unwrap_or((def_gq, is_hom_p));
                        slot_meta.calls.insert(
                            local_u16,
                            (
                                site.phased.contains(raw_local),
                                site.pass.contains(raw_local),
                                gq,
                                orig_hom,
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

        accumulate_stripe_cascade(locus, stripe, &cfg, scratch, out, discordant)
    }
}

#[expect(
    clippy::too_many_lines,
    reason = "cascade claim decoding and concordance"
)]
pub(crate) fn accumulate_stripe_cascade(
    locus: Locus,
    stripe: SubjectStripeId,
    cfg: &CascadeConfig,
    scratch: &mut CascadeScratch,
    out: &mut LocusResolution,
    discordant: &mut BTreeSet<GlobalSubjectId>,
) -> Result<(), CoreError> {
    if scratch.inputs.is_empty() {
        return Ok(());
    }
    let cascade = Box::new(evaluate_stripe_cascade_bitsets(cfg, &scratch.inputs)?);
    let mut by_slot: [Option<&ModalityCallabilityInputs>; 8] = [None; 8];
    for inp in &scratch.inputs {
        if let Some(s) = by_slot.get_mut(usize::from(inp.modality.as_u8())) {
            *s = Some(inp);
        }
    }

    for modality in cfg.precedence.0 {
        let m_idx = usize::from(modality.as_u8());
        let (Some(Some(inp)), Some(meta)) = (by_slot.get(m_idx), scratch.metas.get(m_idx)) else {
            continue;
        };
        let claimed = cascade.claimed_by(modality);
        out.zero_ploidy = out
            .zero_ploidy
            .saturating_add(claimed.and_popcnt(&meta.eff_zero));
        (*scratch.resolved_nz).clone_from(&meta.eff_hap);
        scratch.resolved_nz.or_inplace(&meta.eff_dip);
        scratch.resolved_nz.and_inplace(claimed);
        for local in scratch.resolved_nz.iter_ones() {
            let subject = GlobalSubjectId::from_stripe_and_local(stripe, local);
            let ploidy: u8 = if meta.eff_dip.contains(local) { 2 } else { 1 };
            let star: u8 = if inp.star_hom.contains(local) {
                ploidy
            } else {
                u8::from(inp.star_het.contains(local))
            };
            let call = locus.allele.and_then(|allele_uid| {
                let &(phased, pass, gq, orig_hom) = meta.calls.get(&local.0)?;
                let clamped_dosage: u8 = if inp.hom_alt_carriers.contains(local) {
                    2
                } else {
                    u8::from(inp.het_carriers.contains(local))
                };
                let cf = CallFact {
                    allele_uid,
                    subject,
                    modality,
                    slot: SlotKind::Germline,
                    dosage: if orig_hom { 2 } else { 1 },
                    hom: orig_hom,
                    phased,
                    pass,
                    gq,
                    somatic: false,
                    somatic_vaf: None,
                    heteroplasmy: None,
                };
                Some((cf, clamped_dosage))
            });
            out.resolved.push(ResolvedSubject {
                subject,
                modality,
                ploidy,
                star,
                call,
            });
        }
    }

    scratch.seen_once.clear_all();
    scratch.seen_twice.clear_all();
    for meta in &scratch.metas {
        if meta.active {
            scratch
                .seen_twice
                .or_and_inplace(&scratch.seen_once, &meta.callable_nonzero);
            scratch.seen_once.or_inplace(&meta.callable_nonzero);
        }
    }
    for local in scratch.seen_twice.iter_ones() {
        let subject = GlobalSubjectId::from_stripe_and_local(stripe, local);
        let mut states: Vec<(u8, u8)> = Vec::with_capacity(8);
        for modality in ModalitySlot::ALL {
            let m_idx = usize::from(modality.as_u8());
            let (Some(Some(inp)), Some(meta)) = (by_slot.get(m_idx), scratch.metas.get(m_idx))
            else {
                continue;
            };
            if !meta.active || !meta.callable_nonzero.contains(local) {
                continue;
            }
            let ploidy: u8 = if meta.eff_dip.contains(local) { 2 } else { 1 };
            let star: u8 = if inp.star_hom.contains(local) {
                ploidy
            } else {
                u8::from(inp.star_het.contains(local))
            };
            let dosage: u8 = if inp.hom_alt_carriers.contains(local) {
                2
            } else {
                u8::from(inp.het_carriers.contains(local))
            };
            states.push((dosage, star));
        }
        for (i, a) in states.iter().enumerate() {
            for b in states.iter().skip(i.saturating_add(1)) {
                out.concordance.compared_pairs = out.concordance.compared_pairs.saturating_add(1);
                if a == b {
                    out.concordance.concordant_pairs =
                        out.concordance.concordant_pairs.saturating_add(1);
                } else {
                    discordant.insert(subject);
                }
            }
        }
    }
    Ok(())
}

pub(crate) fn populate_effective_ploidy(
    exp: &PloidyMasks,
    inp: &ModalityCallabilityInputs,
    any_exc: &mut StripeBitset,
    tmp: &mut StripeBitset,
    meta: &mut ModalityCarrierMeta,
) {
    meta.active = true;
    any_exc.clone_from(&inp.ploidy_zero);
    any_exc.or_inplace(&inp.ploidy_haploid);
    any_exc.or_inplace(&inp.ploidy_diploid);

    (*meta.eff_zero).clone_from(&exp.zero);
    meta.eff_zero.andnot_inplace(any_exc);
    meta.eff_zero.or_inplace(&inp.ploidy_zero);

    tmp.clone_from(&inp.ploidy_haploid);
    tmp.andnot_inplace(&inp.ploidy_zero);
    (*meta.eff_hap).clone_from(&exp.haploid);
    meta.eff_hap.andnot_inplace(any_exc);
    meta.eff_hap.or_inplace(tmp);

    tmp.clone_from(&inp.ploidy_diploid);
    tmp.andnot_inplace(&inp.ploidy_zero);
    tmp.andnot_inplace(&inp.ploidy_haploid);
    (*meta.eff_dip).clone_from(&exp.diploid);
    meta.eff_dip.andnot_inplace(any_exc);
    meta.eff_dip.or_inplace(tmp);
}

pub(crate) fn clamp_and_callable_inplace(
    raw_het: &StripeBitset,
    raw_hom: &StripeBitset,
    no_star: &mut StripeBitset,
    any_carrier: &mut StripeBitset,
    tmp: &mut StripeBitset,
    inp: &mut ModalityCallabilityInputs,
    meta: &mut ModalityCarrierMeta,
) {
    no_star.clone_from(&inp.star_het);
    no_star.or_inplace(&inp.star_hom);
    no_star.not_inplace();

    inp.hom_alt_carriers.clone_from(raw_hom);
    inp.hom_alt_carriers.and_inplace(&meta.eff_dip);
    inp.hom_alt_carriers.and_inplace(no_star);

    any_carrier.clone_from(raw_het);
    any_carrier.or_inplace(raw_hom);

    inp.het_carriers.clone_from(raw_het);
    inp.het_carriers.and_inplace(&meta.eff_dip);
    inp.het_carriers.and_inplace(no_star);

    tmp.clone_from(&inp.star_het);
    tmp.andnot_inplace(&inp.star_hom);
    tmp.and_inplace(&meta.eff_dip);
    tmp.and_inplace(any_carrier);
    inp.het_carriers.or_inplace(tmp);

    tmp.clone_from(any_carrier);
    tmp.and_inplace(&meta.eff_hap);
    tmp.and_inplace(no_star);
    inp.het_carriers.or_inplace(tmp);

    meta.callable_nonzero.clear_all();
    if !inp.tech_mappability_and_site_pass
        || (inp.modality.is_targeted() && inp.is_targeted_resolution_pass.is_none())
    {
        return;
    }
    (*meta.callable_nonzero).clone_from(&inp.sample_ref_pass_mask);
    meta.callable_nonzero.or_inplace(&inp.het_carriers);
    meta.callable_nonzero.or_inplace(&inp.hom_alt_carriers);
    meta.callable_nonzero.or_inplace(&inp.star_het);
    meta.callable_nonzero.or_inplace(&inp.star_hom);
    meta.callable_nonzero.and_inplace(&inp.assay_scope_mask);
    if let Some(lp) = &inp.locus_pass_mask {
        meta.callable_nonzero.and_inplace(lp);
    }
    if let Some(rp) = &inp.is_targeted_resolution_pass {
        meta.callable_nonzero.and_inplace(rp);
    }
    tmp.clone_from(&meta.eff_hap);
    tmp.or_inplace(&meta.eff_dip);
    meta.callable_nonzero.and_inplace(tmp);
}

/// Reusable heap-pinned bitset buffers for streaming region summary across loci in one stripe.
#[derive(Default)]
pub(crate) struct RegionStripeScratch {
    pub(crate) total_claimed: Box<StripeBitset>,
    pub(crate) claimed: Box<StripeBitset>,
    pub(crate) ref_pass: Box<StripeBitset>,
    pub(crate) star_het: Box<StripeBitset>,
    pub(crate) star_hom: Box<StripeBitset>,
    pub(crate) star_any: Box<StripeBitset>,
    pub(crate) ploidy_zero: Box<StripeBitset>,
    pub(crate) ploidy_hap: Box<StripeBitset>,
    pub(crate) ploidy_dip: Box<StripeBitset>,
    pub(crate) any_exc: Box<StripeBitset>,
    pub(crate) eff_hap: Box<StripeBitset>,
    pub(crate) eff_dip: Box<StripeBitset>,
    pub(crate) c_hap: Box<StripeBitset>,
    pub(crate) c_dip: Box<StripeBitset>,
    pub(crate) resolved_nz: Box<StripeBitset>,
    pub(crate) no_star: Box<StripeBitset>,
    pub(crate) raw_hom: Box<StripeBitset>,
    pub(crate) raw_het: Box<StripeBitset>,
    pub(crate) any_carrier: Box<StripeBitset>,
    pub(crate) pass_bs: Box<StripeBitset>,
    pub(crate) clamped_hom: Box<StripeBitset>,
    pub(crate) clamped_het: Box<StripeBitset>,
    pub(crate) tmp: Box<StripeBitset>,
}

pub(crate) fn resolve_effective_ploidy(
    exp_ploidy: &PloidyMasks,
    section: &warptile_stripe::ModalitySection,
    pos: u32,
    sc: &mut RegionStripeScratch,
) -> bool {
    if section.ploidy.is_empty() {
        return false;
    }
    let mut has_exc = false;
    sc.ploidy_zero.clear_all();
    sc.ploidy_hap.clear_all();
    sc.ploidy_dip.clear_all();
    for p in &section.ploidy {
        if covers(p.start_0based, p.end_0based_excl, pos) {
            has_exc = true;
            match p.exception {
                PloidyException::ZeroCopy => sc.ploidy_zero.set(p.local),
                PloidyException::Haploid => sc.ploidy_hap.set(p.local),
                PloidyException::Diploid => sc.ploidy_dip.set(p.local),
            }
        }
    }
    if !has_exc {
        return false;
    }
    (*sc.any_exc).clone_from(&sc.ploidy_zero);
    sc.any_exc.or_inplace(&sc.ploidy_hap);
    sc.any_exc.or_inplace(&sc.ploidy_dip);
    (*sc.tmp).clone_from(&sc.ploidy_hap);
    sc.tmp.andnot_inplace(&sc.ploidy_zero);
    (*sc.eff_hap).clone_from(&exp_ploidy.haploid);
    sc.eff_hap.andnot_inplace(&sc.any_exc);
    sc.eff_hap.or_inplace(&sc.tmp);
    (*sc.tmp).clone_from(&sc.ploidy_dip);
    sc.tmp.andnot_inplace(&sc.ploidy_zero);
    sc.tmp.andnot_inplace(&sc.ploidy_hap);
    (*sc.eff_dip).clone_from(&exp_ploidy.diploid);
    sc.eff_dip.andnot_inplace(&sc.any_exc);
    sc.eff_dip.or_inplace(&sc.tmp);
    true
}

pub(crate) fn accumulate_site_counts(
    site: &warptile_stripe::SitePlane,
    exp_ploidy: &PloidyMasks,
    use_exc: bool,
    sc: &mut RegionStripeScratch,
    row: &mut crate::query_region::RegionSiteSummary,
) -> Result<(), CoreError> {
    let k = site.k_stripe();
    if k == 0 {
        return Ok(());
    }
    let (eff_hap, eff_dip): (&StripeBitset, &StripeBitset) = if use_exc {
        (&sc.eff_hap, &sc.eff_dip)
    } else {
        (&exp_ploidy.haploid, &exp_ploidy.diploid)
    };
    if k < u64::from(warptile_core::COMMON_PLANE_THRESHOLD) {
        for raw_local in site.carriers().iter() {
            let Ok(local_u16) = u16::try_from(raw_local) else {
                continue;
            };
            let local = LocalSubjectId(local_u16);
            if !sc.resolved_nz.contains(local) {
                continue;
            }
            let ploidy: u8 = if eff_dip.contains(local) { 2 } else { 1 };
            let star: u8 = if sc.star_hom.contains(local) {
                ploidy
            } else {
                u8::from(sc.star_het.contains(local))
            };
            let is_hom = site.hom_alt().contains(raw_local);
            let dosage = (if is_hom { 2_u8 } else { 1_u8 }).min(ploidy.saturating_sub(star));
            if dosage == 0 {
                continue;
            }
            row.ac = row.ac.saturating_add(u64::from(dosage));
            if site.pass().contains(raw_local) {
                row.ac_pass = row.ac_pass.saturating_add(u64::from(dosage));
            }
            row.carrier_subjects = row.carrier_subjects.saturating_add(1);
            if is_hom && dosage >= 2 {
                row.hom_alt_subjects = row.hom_alt_subjects.saturating_add(1);
            }
        }
        return Ok(());
    }

    (*sc.no_star).clone_from(&sc.star_any);
    sc.no_star.not_inplace();
    sc.raw_hom.fill_from_roaring(site.hom_alt())?;
    sc.raw_het.fill_from_roaring(&site.het())?;
    (*sc.any_carrier).clone_from(&sc.raw_het);
    sc.any_carrier.or_inplace(&sc.raw_hom);

    (*sc.clamped_hom).clone_from(&sc.raw_hom);
    sc.clamped_hom.and_inplace(eff_dip);
    sc.clamped_hom.and_inplace(&sc.no_star);
    sc.clamped_hom.and_inplace(&sc.resolved_nz);

    (*sc.clamped_het).clone_from(&sc.raw_het);
    sc.clamped_het.and_inplace(eff_dip);
    sc.clamped_het.and_inplace(&sc.no_star);
    (*sc.tmp).clone_from(&sc.star_het);
    sc.tmp.andnot_inplace(&sc.star_hom);
    sc.tmp.and_inplace(eff_dip);
    sc.tmp.and_inplace(&sc.any_carrier);
    sc.clamped_het.or_inplace(&sc.tmp);
    (*sc.tmp).clone_from(&sc.any_carrier);
    sc.tmp.and_inplace(eff_hap);
    sc.tmp.and_inplace(&sc.no_star);
    sc.clamped_het.or_inplace(&sc.tmp);
    sc.clamped_het.and_inplace(&sc.resolved_nz);

    let (n_hom, n_het) = (sc.clamped_hom.popcnt(), sc.clamped_het.popcnt());
    if n_hom == 0 && n_het == 0 {
        return Ok(());
    }
    row.ac = row
        .ac
        .saturating_add(n_het)
        .saturating_add(n_hom.saturating_mul(2));
    row.carrier_subjects = row
        .carrier_subjects
        .saturating_add(n_het)
        .saturating_add(n_hom);
    row.hom_alt_subjects = row.hom_alt_subjects.saturating_add(n_hom);
    sc.pass_bs.fill_from_roaring(site.pass())?;
    row.ac_pass = row
        .ac_pass
        .saturating_add(sc.clamped_het.and_popcnt(&sc.pass_bs))
        .saturating_add(sc.clamped_hom.and_popcnt(&sc.pass_bs).saturating_mul(2));
    Ok(())
}
