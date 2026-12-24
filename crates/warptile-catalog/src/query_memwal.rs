//! Hybrid `.wtl + MemWAL` and hot `MemWAL` stripe evaluation:
//! - Sparse shards (`< 256` live facts) short-circuit in $O(|F|)$ over only present subjects.
//! - Dense shards (`>= 256` live facts) evaluate through
//!   [`warptile_stripe::evaluate_stripe_cascade_bitsets`] sharing [`CascadeScratch`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{
    CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, PrecedenceOrder, SubjectStripeId,
    expected_ploidy,
};
use warptile_stripe::ModalityCallabilityInputs;

use crate::facts::{CallFact, Fact, SlotKind, allele_linear_locus, covers};
use crate::facts_runs::CoverIndex;
use crate::model::SomaticHit;
use crate::query::{Locus, LocusResolution, QueryContext, ResolvedSubject};
use crate::query_cascade::{
    CascadeScratch, accumulate_stripe_cascade, clamp_and_callable_inplace,
    populate_effective_ploidy,
};

/// Fact count threshold below which an uncompacted `MemWAL` shard evaluates sparsely in $O(|F|)$.
const SPARSE_MEMWAL_FACT_THRESHOLD: usize = 256;

type ModCell = (bool, Option<u8>, bool, bool, Option<CallFact>);
type ModEval = Option<(u8, u8, Option<(CallFact, u8)>)>;

impl QueryContext<'_> {
    #[expect(
        clippy::too_many_arguments,
        reason = "stripe dispatch with lazy shared scratch"
    )]
    pub(crate) fn resolve_facts_stripe(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        facts: &[Fact],
        scratch: &mut Option<CascadeScratch>,
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) -> Result<(), CoreError> {
        if facts.len() < SPARSE_MEMWAL_FACT_THRESHOLD {
            self.resolve_sparse_facts_stripe(locus, order, facts, out, discordant);
            return Ok(());
        }
        let sc = scratch.get_or_insert_with(CascadeScratch::new);
        self.resolve_dense_facts_stripe(locus, order, stripe, facts, sc, out, discordant)
    }

    #[expect(clippy::too_many_lines, reason = "sparse O(|F|) MemWAL fast-path")]
    fn resolve_sparse_facts_stripe(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        facts: &[Fact],
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) {
        let min_band = self.manifest.policy.min_ref_band;
        let contig_kind = self.manifest.contig_kind(locus.contig);
        let mut mod_ok = [false; 8];
        for m in ModalitySlot::ALL {
            if let Some(flag) = mod_ok.get_mut(usize::from(m.as_u8())) {
                *flag = self
                    .manifest
                    .assay_scope(m)
                    .contains_locus(locus.contig, locus.pos)
                    && self.manifest.site_passes(locus.window, m, locus.pos);
            }
        }

        let mut by_subj: BTreeMap<GlobalSubjectId, [ModCell; 8]> = BTreeMap::new();

        let run_cover = CoverIndex::new(facts);
        for fact in facts {
            if matches!(fact, Fact::Cover(_)) {
                continue;
            }
            if let Fact::Call(c) = fact
                && c.somatic
            {
                if Some(c.allele_uid) == locus.allele {
                    out.somatic.push(SomaticHit {
                        subject: c.subject,
                        modality: c.modality,
                        vaf: c.somatic_vaf,
                    });
                }
                continue;
            }
            if fact.slot() != SlotKind::Germline {
                continue;
            }
            let m_idx = usize::from(fact.modality().as_u8());
            if !mod_ok.get(m_idx).copied().unwrap_or(false) {
                continue;
            }
            let entry = by_subj
                .entry(fact.subject())
                .or_insert_with(|| std::array::from_fn(|_| (false, None, false, false, None)));
            let Some(cell) = entry.get_mut(m_idx) else {
                continue;
            };
            match *fact {
                Fact::Band(b) => {
                    if covers(b.start_0based, b.end_0based_excl, locus.pos)
                        && b.band.meets(min_band)
                    {
                        cell.0 = true;
                    }
                }
                Fact::Star(s) => {
                    if covers(s.start_0based, s.end_0based_excl, locus.pos) {
                        cell.0 = true;
                        if s.is_hom {
                            cell.3 = true;
                        } else {
                            cell.2 = true;
                        }
                    }
                }
                Fact::Call(c) => {
                    if !c.somatic
                        && c.dosage > 0
                        && allele_linear_locus(&c.allele_uid)
                            .is_some_and(|(ct, p, _)| ct == locus.contig && p == locus.pos)
                    {
                        cell.0 = true;
                        if Some(c.allele_uid) == locus.allele
                            && cell.4.is_none_or(|prev| c.dosage >= prev.dosage)
                        {
                            cell.4 = Some(c);
                        }
                    }
                }
                Fact::Ploidy(p) => {
                    if covers(p.start_0based, p.end_0based_excl, locus.pos) {
                        cell.1 = Some(cell.1.map_or(p.copies, |cur| cur.min(p.copies)));
                    }
                }
                Fact::Run(r) => {
                    if r.band.meets(min_band) && run_cover.run_covers(&r, locus.pos) {
                        cell.0 = true;
                    }
                }
                Fact::Witness(_) | Fact::Cover(_) => {}
            }
        }

        for (subject, cells) in by_subj {
            let base_ploidy = expected_ploidy(
                self.partitions.karyotype(subject),
                contig_kind,
                locus.pos,
                &self.manifest.par,
            );
            let eval_mod = |m: ModalitySlot| -> ModEval {
                let &(ev, p_ovr, s_het, s_hom, call_opt) = cells.get(usize::from(m.as_u8()))?;
                if !ev {
                    return None;
                }
                let ploidy = p_ovr.unwrap_or(base_ploidy);
                if ploidy == 0 {
                    return Some((0, 0, None));
                }
                let star = if s_hom {
                    ploidy
                } else {
                    u8::from(s_het).min(ploidy)
                };
                let non_star = ploidy.saturating_sub(star);
                let call = locus
                    .allele
                    .and(call_opt)
                    .map(|c| (c, c.dosage.min(non_star)));
                Some((ploidy, star, call))
            };

            for m in order.0 {
                if let Some((ploidy, star, call)) = eval_mod(m) {
                    if ploidy == 0 {
                        out.zero_ploidy = out.zero_ploidy.saturating_add(1);
                    } else {
                        out.resolved.push(ResolvedSubject {
                            subject,
                            modality: m,
                            ploidy,
                            star,
                            call,
                        });
                    }
                    break;
                }
            }

            let mut states: Vec<(u8, u8)> = Vec::with_capacity(8);
            for m in ModalitySlot::ALL {
                if let Some((ploidy, star, call)) = eval_mod(m)
                    && ploidy > 0
                {
                    let d = call.map_or(0, |(_, clamped)| clamped);
                    states.push((d, star));
                }
            }
            for (i, a) in states.iter().enumerate() {
                for b in states.iter().skip(i.saturating_add(1)) {
                    out.concordance.compared_pairs =
                        out.concordance.compared_pairs.saturating_add(1);
                    if a == b {
                        out.concordance.concordant_pairs =
                            out.concordance.concordant_pairs.saturating_add(1);
                    } else {
                        discordant.insert(subject);
                    }
                }
            }
        }
    }

    #[expect(
        clippy::too_many_arguments,
        clippy::too_many_lines,
        reason = "dense >=256-fact MemWAL -> cascade inputs"
    )]
    fn resolve_dense_facts_stripe(
        &self,
        locus: Locus,
        order: PrecedenceOrder,
        stripe: SubjectStripeId,
        facts: &[Fact],
        scratch: &mut CascadeScratch,
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) -> Result<(), CoreError> {
        for fact in facts {
            if let Fact::Call(c) = fact
                && c.somatic
                && Some(c.allele_uid) == locus.allele
            {
                out.somatic.push(SomaticHit {
                    subject: c.subject,
                    modality: c.modality,
                    vaf: c.somatic_vaf,
                });
            }
        }
        let Some(vector) = self.vectors.get(&stripe) else {
            return Ok(());
        };
        scratch.reset_stripe();
        let cfg = self.build_cascade_config(locus, stripe, order);
        let exp_ploidy = Box::new(cfg.expected_ploidy_masks());
        let min_band = self.manifest.policy.min_ref_band;

        let mut mod_inputs: Vec<Option<ModalityCallabilityInputs>> = (0..8).map(|_| None).collect();
        let mut raw_calls: Vec<BTreeMap<u16, CallFact>> = (0..8).map(|_| BTreeMap::new()).collect();

        for modality in ModalitySlot::ALL {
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
            if let Some(slot) = mod_inputs.get_mut(usize::from(modality.as_u8())) {
                let mut inp = ModalityCallabilityInputs::new(modality);
                inp.assay_scope_mask.fill_from_roaring(&active_bmp)?;
                if modality.is_targeted() {
                    inp.is_targeted_resolution_pass = Some(inp.assay_scope_mask.clone());
                }
                *slot = Some(inp);
            }
        }

        let run_cover = CoverIndex::new(facts);
        for fact in facts {
            if fact.slot() != SlotKind::Germline {
                continue;
            }
            let m_idx = usize::from(fact.modality().as_u8());
            let Some(Some(inp)) = mod_inputs.get_mut(m_idx) else {
                continue;
            };
            let local = fact.subject().local_id();
            match *fact {
                Fact::Band(b) => {
                    if covers(b.start_0based, b.end_0based_excl, locus.pos)
                        && b.band.meets(min_band)
                    {
                        inp.sample_ref_pass_mask.set(local);
                    }
                }
                Fact::Star(s) => {
                    if covers(s.start_0based, s.end_0based_excl, locus.pos) {
                        if s.is_hom {
                            inp.star_hom.set(local);
                        } else {
                            inp.star_het.set(local);
                        }
                    }
                }
                Fact::Call(c) => {
                    if !c.somatic
                        && c.dosage > 0
                        && allele_linear_locus(&c.allele_uid)
                            .is_some_and(|(ct, p, _)| ct == locus.contig && p == locus.pos)
                    {
                        inp.sample_ref_pass_mask.set(local);
                        if Some(c.allele_uid) == locus.allele
                            && let Some(cmap) = raw_calls.get_mut(m_idx)
                            && cmap
                                .get(&local.0)
                                .is_none_or(|prev| c.dosage >= prev.dosage)
                        {
                            cmap.insert(local.0, c);
                        }
                    }
                }
                Fact::Ploidy(p) => {
                    if covers(p.start_0based, p.end_0based_excl, locus.pos) {
                        match p.copies {
                            0 => inp.ploidy_zero.set(local),
                            1 => inp.ploidy_haploid.set(local),
                            _ => inp.ploidy_diploid.set(local),
                        }
                    }
                }
                Fact::Run(r) => {
                    if r.band.meets(min_band) && run_cover.run_covers(&r, locus.pos) {
                        inp.sample_ref_pass_mask.set(local);
                    }
                }
                Fact::Witness(_) | Fact::Cover(_) => {}
            }
        }

        for (m_idx, slot) in mod_inputs.into_iter().enumerate() {
            let Some(inp_val) = slot else {
                continue;
            };
            scratch.inputs.push(inp_val);
            let (Some(inp), Some(slot_meta)) =
                (scratch.inputs.last_mut(), scratch.metas.get_mut(m_idx))
            else {
                continue;
            };
            populate_effective_ploidy(
                &exp_ploidy,
                inp,
                &mut scratch.any_exc,
                &mut scratch.tmp,
                slot_meta,
            );
            scratch.raw_het.clear_all();
            scratch.raw_hom.clear_all();
            if let Some(cmap) = raw_calls.get(m_idx) {
                for (&local_u16, c) in cmap {
                    if c.hom && c.dosage >= 2 {
                        scratch.raw_hom.set(LocalSubjectId(local_u16));
                    } else if c.dosage >= 1 {
                        scratch.raw_het.set(LocalSubjectId(local_u16));
                    }
                    slot_meta
                        .calls
                        .insert(local_u16, (c.phased, c.pass, c.gq, c.hom));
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
