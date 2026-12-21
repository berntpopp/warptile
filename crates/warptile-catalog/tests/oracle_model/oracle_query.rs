//! Brute-force scalar query evaluation for [`ReferenceOracle`].
//!
//! Evaluates Three-Factor Callability, targeted resolution pass gating, multi-tech precedence
//! cascade $\pi(k)$, pairwise cross-tech concordance/discordance, `chrX`/`chrY` `PAR`/`non-PAR`
//! ploidy + `PloidyException`, `SpanningDeletion (*)` accounting, somatic partition isolation,
//! sub-threshold witnesses, and consequence annotation lookups.

use std::collections::BTreeSet;

use warptile_catalog::{
    CarrierCall, ConsequenceClass, LocusQuery, LocusQueryResult, PairwiseConcordance, SomaticHit,
    WitnessHit,
};
use warptile_core::{
    AlleleUid, AssayScope, ContigId, ContigPloidyKind, CoreError, LocusAnSummary, ModalitySlot,
    WindowId, expected_ploidy,
};

use super::oracle::{RawCall, ReferenceOracle, SubjectState, decode_linear_locus};

impl ReferenceOracle {
    fn assay_scope(&self, modality: ModalitySlot) -> &AssayScope {
        self.assay_scopes
            .get(&modality)
            .unwrap_or(&AssayScope::FullGenome)
    }

    fn contig_kind(&self, contig: ContigId) -> ContigPloidyKind {
        self.contig_kinds
            .get(&contig)
            .copied()
            .unwrap_or(ContigPloidyKind::Autosome)
    }

    fn site_passes(&self, window: WindowId, modality: ModalitySlot, pos: u32) -> bool {
        self.qc_states.get(&(window, modality)).map_or_else(
            || !modality.is_targeted(),
            |qc| {
                let mappable = !qc
                    .mappability_fail
                    .iter()
                    .any(|&(s, e)| s <= pos && pos < e);
                let resolved = !modality.is_targeted() || qc.resolution_pass.contains(&pos);
                mappable && !qc.site_fail.contains(&pos) && resolved
            },
        )
    }

    /// Evaluates Three-Factor Callability for `(subject, modality)` at `(contig, pos)`:
    /// `AssayScope ∧ TechMappabilityAndSitePass ∧ SampleEvidence`.
    fn is_callable(
        &self,
        subj: &SubjectState,
        modality: ModalitySlot,
        contig: ContigId,
        pos: u32,
    ) -> bool {
        let Some(cs) = subj.germline.get(&modality) else {
            return false;
        };
        if !self.assay_scope(modality).contains_locus(contig, pos) {
            return false;
        }
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        if !self.site_passes(window, modality, pos) {
            return false;
        }
        let has_ref_band = cs.callability_intervals.iter().any(|b| {
            b.contig == contig
                && b.start_0based <= pos
                && pos < b.end_0based_excl
                && b.band.meets(self.policy.min_ref_band)
        });
        let has_star = cs
            .spanning_deletions
            .iter()
            .any(|d| d.contig == contig && d.start_0based <= pos && pos < d.end_0based_excl);
        let has_call = cs
            .germline_calls
            .iter()
            .any(|c| c.contig == contig && c.pos_0based == pos);
        has_ref_band || has_star || has_call
    }
}

struct ModalityEval {
    ploidy: u8,
    star: u8,
    call: Option<(RawCall, u8)>,
}

struct LocusAcc {
    an: LocusAnSummary,
    ac: u64,
    ac_pass: u64,
    hom_alt_subjects: u64,
    carrier_subjects: u64,
    zero_ploidy_subjects: u64,
    resolved_by_modality: [u64; 8],
    somatic: Vec<SomaticHit>,
    carriers: Vec<CarrierCall>,
    compared_pairs: u64,
    concordant_pairs: u64,
    discordant_subjects: BTreeSet<warptile_core::GlobalSubjectId>,
}

impl ReferenceOracle {
    /// Scalar evaluation of `(ploidy, star_dosage, optional (call, clamped_dosage))`.
    /// Returns `None` when effective ploidy is `0`.
    fn eval_modality(
        &self,
        subj: &SubjectState,
        modality: ModalitySlot,
        contig: ContigId,
        pos: u32,
        allele: Option<AlleleUid>,
    ) -> Option<ModalityEval> {
        let cs = subj.germline.get(&modality)?;
        let exception = cs
            .ploidy_exceptions
            .iter()
            .filter(|p| p.contig == contig && p.start_0based <= pos && pos < p.end_0based_excl)
            .map(|p| p.exception.copy_count())
            .min();
        let ploidy = exception.unwrap_or_else(|| {
            expected_ploidy(subj.karyotype, self.contig_kind(contig), pos, &self.par)
        });
        if ploidy == 0 {
            return None;
        }
        let star = cs
            .spanning_deletions
            .iter()
            .filter(|d| d.contig == contig && d.start_0based <= pos && pos < d.end_0based_excl)
            .map(|d| if d.is_hom { ploidy } else { 1 })
            .max()
            .unwrap_or(0)
            .min(ploidy);
        let non_star = ploidy.saturating_sub(star);
        let call = allele.and_then(|target| {
            cs.germline_calls
                .iter()
                .filter(|c| c.allele_uid == target)
                .copied()
                .max_by_key(|c| c.dosage)
                .map(|c| (c, c.dosage.min(non_star)))
        });
        Some(ModalityEval { ploidy, star, call })
    }

    fn eval_subject_at_locus(
        &self,
        subject: warptile_core::GlobalSubjectId,
        subj: &SubjectState,
        query: &LocusQuery,
        order: [ModalitySlot; 8],
        acc: &mut LocusAcc,
    ) {
        let (contig, pos, allele) = (query.contig, query.pos_0based, query.allele);
        if let Some(target) = allele {
            collect_subject_somatic(subject, subj, target, &mut acc.somatic);
        }
        if let Some(win_mod) = order
            .into_iter()
            .find(|&m| self.is_callable(subj, m, contig, pos))
        {
            if let Some(ev) = self.eval_modality(subj, win_mod, contig, pos, allele) {
                acc.an.an_non_star += u64::from(ev.ploidy.saturating_sub(ev.star));
                acc.an.star_ac += u64::from(ev.star);
                acc.an.an_total_with_star += u64::from(ev.ploidy);
                acc.an.callable_subjects += 1;
                acc.resolved_by_modality[usize::from(win_mod.as_u8())] += 1;
                if let Some((c, dosage)) = ev.call {
                    acc.ac += u64::from(dosage);
                    if c.pass {
                        acc.ac_pass += u64::from(dosage);
                    }
                    if dosage > 0 {
                        acc.carrier_subjects += 1;
                        let hom = c.hom && dosage >= 2;
                        if hom {
                            acc.hom_alt_subjects += 1;
                        }
                        acc.carriers.push(CarrierCall {
                            subject,
                            modality: win_mod,
                            dosage,
                            hom,
                            phased: c.phased,
                            pass: c.pass,
                            gq: c.gq,
                            ploidy: ev.ploidy,
                            star_dosage: ev.star,
                        });
                    }
                }
            } else {
                acc.zero_ploidy_subjects += 1;
            }
        }
        let mut per_mod_states: Vec<(u8, u8)> = Vec::new();
        for m in ModalitySlot::ALL {
            if self.is_callable(subj, m, contig, pos)
                && let Some(ev) = self.eval_modality(subj, m, contig, pos, allele)
            {
                let d = ev.call.map_or(0, |(_, dosage)| dosage);
                per_mod_states.push((d, ev.star));
            }
        }
        for (i, a) in per_mod_states.iter().enumerate() {
            for b in per_mod_states.iter().skip(i + 1) {
                acc.compared_pairs += 1;
                if a == b {
                    acc.concordant_pairs += 1;
                } else {
                    acc.discordant_subjects.insert(subject);
                }
            }
        }
    }

    /// Brute-force scalar evaluation of both [`LocusQueryResult`] and deduplicated [`CarrierCall`]s.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if `query.allele` is not anchored at `(contig, pos)`.
    pub fn evaluate_locus(
        &self,
        query: &LocusQuery,
    ) -> Result<(LocusQueryResult, Vec<CarrierCall>), CoreError> {
        if let Some(allele) = &query.allele {
            let anchored = decode_linear_locus(allele)
                .is_some_and(|(c, p, _)| c == query.contig && p == query.pos_0based);
            if !anchored {
                return Err(CoreError::InvalidAllele(format!(
                    "allele is not anchored at {}:{}",
                    query.contig.0, query.pos_0based
                )));
            }
        }
        let order = query.order().0;
        let mut acc = LocusAcc {
            an: LocusAnSummary::default(),
            ac: 0,
            ac_pass: 0,
            hom_alt_subjects: 0,
            carrier_subjects: 0,
            zero_ploidy_subjects: 0,
            resolved_by_modality: [0; 8],
            somatic: Vec::new(),
            carriers: Vec::new(),
            compared_pairs: 0,
            concordant_pairs: 0,
            discordant_subjects: BTreeSet::new(),
        };
        for (&subject, subj) in &self.subjects {
            if !self.shredded.contains(&subject) {
                self.eval_subject_at_locus(subject, subj, query, order, &mut acc);
            }
        }
        acc.somatic.sort_by_key(|h| (h.subject, h.modality));
        let res = LocusQueryResult {
            contig: query.contig,
            pos_0based: query.pos_0based,
            allele: query.allele,
            an: acc.an,
            ac: acc.ac,
            ac_pass: acc.ac_pass,
            hom_alt_subjects: acc.hom_alt_subjects,
            carrier_subjects: acc.carrier_subjects,
            zero_ploidy_subjects: acc.zero_ploidy_subjects,
            resolved_by_modality: acc.resolved_by_modality,
            somatic: acc.somatic,
            concordance: PairwiseConcordance {
                compared_pairs: acc.compared_pairs,
                concordant_pairs: acc.concordant_pairs,
                discordant_subjects: acc.discordant_subjects.into_iter().collect(),
            },
        };
        Ok((res, acc.carriers))
    }

    /// Brute-force scalar witness lookup matching `query_subthreshold_witnesses`.
    #[must_use]
    pub fn query_subthreshold_witnesses(
        &self,
        contig: ContigId,
        pos_0based: u32,
        allele: Option<AlleleUid>,
    ) -> Vec<WitnessHit> {
        let (window, _) = WindowId::from_linear_pos(contig, pos_0based);
        let mut hits = Vec::new();
        for (&subject, subj) in &self.subjects {
            if self.shredded.contains(&subject) {
                continue;
            }
            for (&modality, cs) in &subj.germline {
                if !self
                    .assay_scope(modality)
                    .contains_locus(contig, pos_0based)
                    || !self.site_passes(window, modality, pos_0based)
                {
                    continue;
                }
                for &witness in &cs.witnesses {
                    if witness.contig == contig
                        && witness.pos_0based == pos_0based
                        && allele.is_none_or(|a| a == witness.allele_uid)
                    {
                        hits.push(WitnessHit {
                            subject,
                            modality,
                            witness,
                        });
                    }
                }
            }
        }
        hits.sort_by_key(|h| (h.subject, h.modality, h.witness.allele_uid));
        hits
    }

    /// Brute-force consequence lookup matching `query_alleles_by_consequence`.
    #[must_use]
    pub fn query_alleles_by_consequence(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        consequence: ConsequenceClass,
    ) -> Vec<AlleleUid> {
        if start_0based >= end_0based_excl {
            return Vec::new();
        }
        self.annotations
            .iter()
            .filter(|(w, _)| {
                w.contig == contig
                    && w.start_pos_0based() < u64::from(end_0based_excl)
                    && w.end_pos_0based() > u64::from(start_0based)
            })
            .flat_map(|(_, table)| table.iter())
            .filter(|(allele, set)| {
                set.contains(consequence)
                    && decode_linear_locus(allele).is_some_and(|(c, p, _)| {
                        c == contig && p >= start_0based && p < end_0based_excl
                    })
            })
            .map(|(allele, _)| *allele)
            .collect()
    }
}

fn collect_subject_somatic(
    subject: warptile_core::GlobalSubjectId,
    subj: &SubjectState,
    target: AlleleUid,
    out: &mut Vec<SomaticHit>,
) {
    for (&m, cs) in &subj.germline {
        for c in &cs.somatic_calls {
            if c.allele_uid == target {
                out.push(SomaticHit {
                    subject,
                    modality: m,
                    vaf: c.somatic_vaf,
                });
            }
        }
    }
    for (&m, cs) in &subj.somatic {
        for c in &cs.somatic_calls {
            if c.allele_uid == target {
                out.push(SomaticHit {
                    subject,
                    modality: m,
                    vaf: c.somatic_vaf,
                });
            }
        }
    }
}
