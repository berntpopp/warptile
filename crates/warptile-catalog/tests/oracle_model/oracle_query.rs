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
    AlleleUid, AssayScope, CallabilityBand, ContigId, ContigPloidyKind, CoreError, LocusAnSummary,
    ModalitySlot, PloidyException, WindowId, expected_ploidy,
};

use super::oracle::{
    ActiveGermlineCallset, RawCall, ReferenceOracle, SubjectState, decode_linear_locus,
};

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
    fn evidence(
        &self,
        subj: &SubjectState,
        modality: ModalitySlot,
        (contig, pos): (ContigId, u32),
        allele: Option<AlleleUid>,
    ) -> Option<Evidence> {
        let cs = subj.germline.get(&modality)?;
        // The record of the allele does not call it, whatever other records say.
        if cs.own_copies(allele, (contig, pos)) == Some(0) {
            return None;
        }
        if !self.assay_scope(modality).contains_locus(contig, pos) {
            return None;
        }
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        if !self.site_passes(window, modality, pos) {
            return None;
        }
        let has_band = |min| {
            cs.callability_intervals.iter().any(|b| {
                b.contig == contig
                    && b.start_0based <= pos
                    && pos < b.end_0based_excl
                    && b.band.meets(min)
            })
        };
        let has_call = cs
            .germline_calls
            .iter()
            .any(|c| c.contig == contig && c.pos_0based == pos);
        if has_band(self.policy.min_ref_band)
            || has_call
            || cs.explicit_stars.contains_key(&(contig, pos))
        {
            return Some(Evidence::Explicit);
        }
        // A genotype below the quality filter is still a call: no `*` may be inferred over it.
        if has_band(CallabilityBand::Band1Low) {
            return None;
        }
        // `./.` says that the genotype is unknown, not that it is `*`.
        if cs
            .no_calls
            .iter()
            .any(|&(c, start, end)| c == contig && start <= pos && pos < end)
        {
            return None;
        }
        cs.spanning_deletions
            .iter()
            .any(|d| d.contig == contig && d.start_0based <= pos && pos < d.end_0based_excl)
            .then_some(Evidence::InferredStar)
    }
}

/// How a modality knows the genotype at a locus.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Evidence {
    /// Reference band, carrier call or explicit `*`.
    Explicit,
    /// Only an upstream deletion covers the locus.
    InferredStar,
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

/// Resolved genotype of one subject at one locus.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OracleGenotype {
    pub ploidy: u8,
    pub star: u8,
    pub dosage: u8,
}

impl ReferenceOracle {
    /// Genotype of `subject` using `order`, `None` when there is no call. Ploidy `0` means that the
    /// subject has no copy of the locus.
    #[must_use]
    pub fn genotype(
        &self,
        subject: warptile_core::GlobalSubjectId,
        query: &LocusQuery,
        only: Option<ModalitySlot>,
    ) -> Option<OracleGenotype> {
        let subj = self.subjects.get(&subject)?;
        let locus = (query.contig, query.pos_0based);
        let (modality, kind) = [Evidence::Explicit, Evidence::InferredStar]
            .into_iter()
            .find_map(|kind| {
                query
                    .order()
                    .0
                    .into_iter()
                    .filter(|m| only.is_none_or(|o| o == *m))
                    .find(|&m| self.evidence(subj, m, locus, query.allele) == Some(kind))
                    .map(|m| (m, kind))
            })?;
        let eval = self.eval_modality(subj, modality, locus, query.allele, kind);
        Some(eval.map_or(
            OracleGenotype {
                ploidy: 0,
                star: 0,
                dosage: 0,
            },
            |ev| OracleGenotype {
                ploidy: ev.ploidy,
                star: ev.star,
                dosage: ev.call.map_or(0, |(_, dosage)| dosage),
            },
        ))
    }

    /// Copies of the locus expected from the karyotype alone.
    #[must_use]
    pub fn expected_copies(
        &self,
        subject: warptile_core::GlobalSubjectId,
        contig: ContigId,
        pos: u32,
    ) -> u8 {
        let karyotype = self
            .subjects
            .get(&subject)
            .map_or(warptile_core::SexKaryotype::Unknown, |s| s.karyotype);
        expected_ploidy(karyotype, self.contig_kind(contig), pos, &self.par)
    }

    /// `*` copies at a position.
    fn star_copies(
        cs: &ActiveGermlineCallset,
        (contig, pos): (ContigId, u32),
        evidence: Evidence,
    ) -> u8 {
        match evidence {
            Evidence::Explicit => cs.explicit_stars.get(&(contig, pos)).copied().unwrap_or(0),
            // Heterozygous deletions of different origin lie on different haplotypes.
            Evidence::InferredStar => cs
                .spanning_deletions
                .iter()
                .filter(|d| d.contig == contig && d.start_0based <= pos && pos < d.end_0based_excl)
                .map(|d| (d.origin_allele, d.is_hom))
                .collect::<BTreeSet<_>>()
                .into_iter()
                .map(|(_, is_hom)| if is_hom { 2 } else { 1 })
                .sum(),
        }
    }

    /// Scalar evaluation of `(ploidy, star_dosage, optional (call, clamped_dosage))`.
    /// Returns `None` when effective ploidy is `0`.
    fn eval_modality(
        &self,
        subj: &SubjectState,
        modality: ModalitySlot,
        (contig, pos): (ContigId, u32),
        allele: Option<AlleleUid>,
        evidence: Evidence,
    ) -> Option<ModalityEval> {
        let cs = subj.germline.get(&modality)?;
        // Without a record of the allele, of several genotypes at the position the most complete one
        // counts: a recorded single copy is below the usual number, two recorded copies are not.
        let called = cs
            .called_copies
            .iter()
            .filter(|c| c.0 == contig && c.1 <= pos && pos < c.2)
            .map(|c| c.3)
            .max_by_key(|e| e.map_or(2, |e| [0, 1, 3][usize::from(e.copy_count())]))
            .flatten();
        let exception = cs
            .ploidy_exceptions
            .iter()
            .filter(|p| p.contig == contig && p.start_0based <= pos && pos < p.end_0based_excl)
            .map(|p| p.exception)
            .chain(called)
            .map(PloidyException::copy_count)
            .min();
        // The karyotype only counts where no genotype tells the copies (contract rule 5).
        let single = cs.own_copies(allele, (contig, pos)) == Some(1);
        let ploidy = exception.unwrap_or_else(|| {
            if single {
                return 1;
            }
            expected_ploidy(subj.karyotype, self.contig_kind(contig), pos, &self.par)
        });
        if ploidy == 0 {
            return None;
        }
        // The single copy that the record of the allele calls.
        if single {
            let calls = cs.germline_calls.iter();
            let calls = calls.filter(|c| Some(c.allele_uid) == allele).copied();
            let call = calls.max_by_key(|c| c.dosage).map(|c| (c, c.dosage.min(1)));
            let room = 1 - call.map_or(0, |c| c.1);
            let star = Self::star_copies(cs, (contig, pos), evidence).min(room);
            return Some(ModalityEval {
                ploidy: 1,
                star,
                call,
            });
        }
        let call = allele.and_then(|target| {
            cs.germline_calls
                .iter()
                .filter(|c| c.allele_uid == target)
                .copied()
                .max_by_key(|c| c.dosage)
                .map(|c| (c, c.dosage.min(ploidy)))
        });
        // `*` of another record only has the copies that the allele leaves.
        let room = ploidy - call.map_or(0, |c| c.1);
        let star = Self::star_copies(cs, (contig, pos), evidence).min(room);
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
        let find = |kind| {
            order
                .into_iter()
                .find(|&m| self.evidence(subj, m, (contig, pos), allele) == Some(kind))
                .map(|m| (m, kind))
        };
        if let Some((win_mod, kind)) =
            find(Evidence::Explicit).or_else(|| find(Evidence::InferredStar))
        {
            if let Some(ev) = self.eval_modality(subj, win_mod, (contig, pos), allele, kind) {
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
                        let hom = dosage >= 2;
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
            if let Some(kind) = self.evidence(subj, m, (contig, pos), allele)
                && let Some(ev) = self.eval_modality(subj, m, (contig, pos), allele, kind)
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
