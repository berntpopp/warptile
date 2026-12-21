//! Exact locus query algebra over compacted stripe state, `MemWAL` deltas, and MVCC vectors.
//!
//! For a query at `(contig, pos)` in window `W` with precedence `pi` (8 modalities):
//!
//! 1. **Visibility.** Per stripe `S`, facts are `fold(compacted(W,S) + MemWAL(W,S))` with positive
//!    count, minus tombstoned subjects; germline-slot facts additionally need the subject's active
//!    bit for the fact's modality (see [`crate::stripe_state::is_fact_live`]).
//! 2. **Three-Factor Callability** of subject `s` in modality `m`:
//!    `AssayScope(m) ∋ (contig,pos)` ∧ `TechMappabilityAndSitePass(W,m,pos)` (targeted assays need an
//!    explicit resolution pass) ∧ sample evidence: a germline band covering `pos` meeting
//!    `policy.min_ref_band`, a germline non-somatic call of an allele anchored at `(contig,pos)`, or
//!    a spanning deletion covering `pos`.
//! 3. **Cascade.** Roaring bitmaps per modality: `callable[m] = evidence[m] ∧ active[m] ∖ tomb`;
//!    walking `pi`: `take[m] = callable[m] ANDNOT resolved; resolved |= take[m]`.
//! 4. **Ploidy** of a resolved `(s, m)`: the minimum copy count of `m`'s ploidy exceptions covering
//!    `pos`, else `expected_ploidy(karyotype, contig_kind, pos, PAR)`. Ploidy `0` excludes `s`.
//! 5. **Star dosage** `= min(ploidy, max over m's covering '*' intervals of (hom ? ploidy : 1))`.
//!    `AN_non_star += ploidy − star`, `star_AC += star`, `AN_total += ploidy`.
//! 6. **AC**: dosage of `m`'s germline non-somatic call of the allele, clamped to `ploidy − star`.
//! 7. **Somatic isolation**: somatic calls of the allele are reported separately, never in `AC/AN`.
//! 8. **Concordance**: for each subject callable in `>= 2` modalities, every pair `a < b` with
//!    non-zero ploidy compares `(clamped dosage, star dosage)`.

use std::collections::{BTreeMap, BTreeSet};

use croaring::Bitmap;
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, LocusAnSummary, ModalitySlot,
    SubjectStripeId, WindowId, expected_ploidy,
};

use crate::deletion_vectors::StripeMvccVector;
use crate::facts::{CallFact, Fact, SlotKind, allele_linear_locus, covers};
use crate::manifest::ManifestSnapshot;
use crate::memwal::MemWalView;
use crate::model::{
    CarrierCall, LocusQuery, LocusQueryResult, PairwiseConcordance, SomaticHit, WitnessHit,
};
use crate::stripe_state::{WindowStripeState, fold_counts, live_facts};

/// Borrowed engine state evaluated by the query algebra.
#[derive(Debug, Clone, Copy)]
pub struct QueryContext<'a> {
    /// Manifest (staged, read-your-writes).
    pub manifest: &'a ManifestSnapshot,
    /// Stripe MVCC vectors.
    pub vectors: &'a BTreeMap<SubjectStripeId, StripeMvccVector>,
    /// Compacted states.
    pub states: &'a BTreeMap<(WindowId, SubjectStripeId), WindowStripeState>,
    /// Snapshot-isolated `MemWAL` view.
    pub wal: MemWalView<'a>,
}

/// Subject resolved by the cascade.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResolvedSubject {
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Resolving modality.
    pub modality: ModalitySlot,
    /// Effective ploidy (`> 0`).
    pub ploidy: u8,
    /// Star dosage.
    pub star: u8,
    /// Clamped allele call, if any.
    pub call: Option<(CallFact, u8)>,
}

/// Full locus resolution.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct LocusResolution {
    /// Resolved subjects with non-zero ploidy (ascending subject).
    pub resolved: Vec<ResolvedSubject>,
    /// Resolved subjects excluded by zero ploidy.
    pub zero_ploidy: u64,
    /// Somatic hits.
    pub somatic: Vec<SomaticHit>,
    /// Concordance.
    pub concordance: PairwiseConcordance,
}

struct Locus {
    contig: ContigId,
    pos: u32,
    window: WindowId,
    allele: Option<AlleleUid>,
}

type SubjectLocusState = (u8, u8, Option<(CallFact, u8)>);

impl QueryContext<'_> {
    fn stripes_in_window(&self, window: WindowId) -> BTreeSet<SubjectStripeId> {
        let mut stripes = self.wal.stripes_in_window(window);
        stripes.extend(
            self.states
                .keys()
                .filter(|(w, _)| *w == window)
                .map(|(_, s)| *s),
        );
        stripes
    }

    fn live_window_facts(&self, window: WindowId, stripe: SubjectStripeId) -> Vec<Fact> {
        let base = self.states.get(&(window, stripe)).map(|s| &s.facts);
        let counts = fold_counts(base, window, self.wal.entries(window, stripe));
        live_facts(&counts, self.vectors.get(&stripe))
    }

    /// Resolves a locus query (see module docs).
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if the allele is not anchored at the queried locus.
    pub fn resolve(&self, query: &LocusQuery) -> Result<LocusResolution, CoreError> {
        if let Some(allele) = &query.allele {
            let anchored = allele_linear_locus(allele)
                .is_some_and(|(c, p, _)| c == query.contig && p == query.pos_0based);
            if !anchored {
                return Err(CoreError::InvalidAllele(format!(
                    "allele is not anchored at {}:{}",
                    query.contig.0, query.pos_0based
                )));
            }
        }
        let (window, _) = WindowId::from_linear_pos(query.contig, query.pos_0based);
        let locus = Locus {
            contig: query.contig,
            pos: query.pos_0based,
            window,
            allele: query.allele,
        };
        let mut out = LocusResolution::default();
        let mut discordant = BTreeSet::new();
        for stripe in self.stripes_in_window(window) {
            let facts = self.live_window_facts(window, stripe);
            let vector = self.vectors.get(&stripe);
            self.resolve_stripe(
                &locus,
                query,
                stripe,
                &facts,
                vector,
                &mut out,
                &mut discordant,
            );
        }
        out.resolved.sort_by_key(|r| r.subject);
        out.somatic.sort_by_key(|h| (h.subject, h.modality));
        out.concordance.discordant_subjects = discordant.into_iter().collect();
        Ok(out)
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "internal per-stripe evaluation step"
    )]
    fn resolve_stripe(
        &self,
        locus: &Locus,
        query: &LocusQuery,
        stripe: SubjectStripeId,
        facts: &[Fact],
        vector: Option<&StripeMvccVector>,
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) {
        let mut by_subject: BTreeMap<u16, Vec<&Fact>> = BTreeMap::new();
        for fact in facts {
            by_subject
                .entry(fact.subject().local_id().0)
                .or_default()
                .push(fact);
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
        let Some(vector) = vector else {
            return;
        };
        let callable = self.callable_bitmaps(locus, &by_subject, vector);
        let mut resolved = Bitmap::new();
        for modality in query.order().0 {
            let Some(plane) = callable.get(usize::from(modality.as_u8())) else {
                continue;
            };
            let take = plane.andnot(&resolved);
            resolved.or_inplace(&take);
            for raw in take.iter() {
                let Ok(local) = u16::try_from(raw) else {
                    continue;
                };
                let subject = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local));
                let sfacts = by_subject
                    .get(&local)
                    .map(Vec::as_slice)
                    .unwrap_or_default();
                let state = self.subject_state(locus, subject, modality, sfacts);
                match state {
                    Some((ploidy, star, call)) => out.resolved.push(ResolvedSubject {
                        subject,
                        modality,
                        ploidy,
                        star,
                        call,
                    }),
                    None => out.zero_ploidy = out.zero_ploidy.saturating_add(1),
                }
            }
        }
        self.concordance(locus, stripe, &callable, &by_subject, out, discordant);
    }

    fn callable_bitmaps(
        &self,
        locus: &Locus,
        by_subject: &BTreeMap<u16, Vec<&Fact>>,
        vector: &StripeMvccVector,
    ) -> [Bitmap; 8] {
        let min_band = self.manifest.policy.min_ref_band;
        let mut evidence: [Bitmap; 8] = std::array::from_fn(|_| Bitmap::new());
        for (local, sfacts) in by_subject {
            for fact in sfacts {
                if fact.slot() != SlotKind::Germline {
                    continue;
                }
                let hit = match fact {
                    Fact::Band(b) => {
                        covers(b.start_0based, b.end_0based_excl, locus.pos)
                            && b.band.meets(min_band)
                    }
                    Fact::Star(s) => covers(s.start_0based, s.end_0based_excl, locus.pos),
                    Fact::Call(c) => {
                        !c.somatic
                            && allele_linear_locus(&c.allele_uid)
                                .is_some_and(|(ct, p, _)| ct == locus.contig && p == locus.pos)
                    }
                    Fact::Witness(_) | Fact::Ploidy(_) => false,
                };
                if hit && let Some(plane) = evidence.get_mut(usize::from(fact.modality().as_u8())) {
                    plane.add(u32::from(*local));
                }
            }
        }
        std::array::from_fn(|idx| {
            let site_ok = ModalitySlot::ALL.get(idx).is_some_and(|&m| {
                self.manifest
                    .assay_scope(m)
                    .contains_locus(locus.contig, locus.pos)
                    && self.manifest.site_passes(locus.window, m, locus.pos)
            });
            match (site_ok, evidence.get(idx), ModalitySlot::ALL.get(idx)) {
                (true, Some(ev), Some(&m)) => ev.and(&vector.effective_active(m)),
                _ => Bitmap::new(),
            }
        })
    }

    /// Returns `(ploidy, star, clamped call)` or `None` when the effective ploidy is `0`.
    fn subject_state(
        &self,
        locus: &Locus,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        facts: &[&Fact],
    ) -> Option<SubjectLocusState> {
        let exception = facts
            .iter()
            .filter_map(|f| match f {
                Fact::Ploidy(p)
                    if p.modality == modality
                        && covers(p.start_0based, p.end_0based_excl, locus.pos) =>
                {
                    Some(p.copies)
                }
                _ => None,
            })
            .min();
        let ploidy = exception.unwrap_or_else(|| {
            expected_ploidy(
                self.manifest.karyotype(subject),
                self.manifest.contig_kind(locus.contig),
                locus.pos,
                &self.manifest.par,
            )
        });
        if ploidy == 0 {
            return None;
        }
        let star = facts
            .iter()
            .filter_map(|f| match f {
                Fact::Star(s)
                    if s.modality == modality
                        && covers(s.start_0based, s.end_0based_excl, locus.pos) =>
                {
                    Some(if s.is_hom { ploidy } else { 1 })
                }
                _ => None,
            })
            .max()
            .unwrap_or(0)
            .min(ploidy);
        let non_star = ploidy.saturating_sub(star);
        let call = locus.allele.and_then(|allele| {
            facts
                .iter()
                .filter_map(|f| match f {
                    Fact::Call(c)
                        if c.modality == modality
                            && c.slot == SlotKind::Germline
                            && !c.somatic
                            && c.allele_uid == allele =>
                    {
                        Some(*c)
                    }
                    _ => None,
                })
                .max_by_key(|c| c.dosage)
                .map(|c| (c, c.dosage.min(non_star)))
        });
        Some((ploidy, star, call))
    }

    fn concordance(
        &self,
        locus: &Locus,
        stripe: SubjectStripeId,
        callable: &[Bitmap; 8],
        by_subject: &BTreeMap<u16, Vec<&Fact>>,
        out: &mut LocusResolution,
        discordant: &mut BTreeSet<GlobalSubjectId>,
    ) {
        let union = callable.iter().fold(Bitmap::new(), |acc, b| acc.or(b));
        for raw in union.iter() {
            let Ok(local) = u16::try_from(raw) else {
                continue;
            };
            let subject = GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(local));
            let sfacts = by_subject
                .get(&local)
                .map(Vec::as_slice)
                .unwrap_or_default();
            let states: Vec<Option<(u8, u8)>> = ModalitySlot::ALL
                .iter()
                .zip(callable.iter())
                .filter(|(_, plane)| plane.contains(raw))
                .map(|(&m, _)| {
                    self.subject_state(locus, subject, m, sfacts)
                        .map(|(_, star, call)| (call.map_or(0, |(_, d)| d), star))
                })
                .collect();
            for (i, a) in states.iter().enumerate() {
                for b in states.iter().skip(i.saturating_add(1)) {
                    if let (Some(a), Some(b)) = (a, b) {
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
    }

    /// Aggregates a locus resolution into an exact `AC`/`AN` result.
    ///
    /// # Errors
    /// Same as [`QueryContext::resolve`].
    pub fn locus_an(&self, query: &LocusQuery) -> Result<LocusQueryResult, CoreError> {
        let res = self.resolve(query)?;
        let mut an = LocusAnSummary::default();
        let mut result = LocusQueryResult {
            contig: query.contig,
            pos_0based: query.pos_0based,
            allele: query.allele,
            an,
            ac: 0,
            ac_pass: 0,
            hom_alt_subjects: 0,
            carrier_subjects: 0,
            zero_ploidy_subjects: res.zero_ploidy,
            resolved_by_modality: [0; 8],
            somatic: res.somatic,
            concordance: res.concordance,
        };
        for r in &res.resolved {
            an.an_non_star = an
                .an_non_star
                .saturating_add(u64::from(r.ploidy.saturating_sub(r.star)));
            an.star_ac = an.star_ac.saturating_add(u64::from(r.star));
            an.an_total_with_star = an.an_total_with_star.saturating_add(u64::from(r.ploidy));
            an.callable_subjects = an.callable_subjects.saturating_add(1);
            if let Some(slot) = result
                .resolved_by_modality
                .get_mut(usize::from(r.modality.as_u8()))
            {
                *slot = slot.saturating_add(1);
            }
            if let Some((call, dosage)) = r.call {
                result.ac = result.ac.saturating_add(u64::from(dosage));
                if call.pass {
                    result.ac_pass = result.ac_pass.saturating_add(u64::from(dosage));
                }
                if dosage > 0 {
                    result.carrier_subjects = result.carrier_subjects.saturating_add(1);
                    if call.hom && dosage >= 2 {
                        result.hom_alt_subjects = result.hom_alt_subjects.saturating_add(1);
                    }
                }
            }
        }
        result.an = an;
        Ok(result)
    }

    /// Germline carriers resolved by the cascade (dosage `> 0`), ascending by subject.
    ///
    /// # Errors
    /// Same as [`QueryContext::resolve`].
    pub fn carriers(&self, query: &LocusQuery) -> Result<Vec<CarrierCall>, CoreError> {
        let res = self.resolve(query)?;
        Ok(res
            .resolved
            .iter()
            .filter_map(|r| {
                let (call, dosage) = r.call?;
                (dosage > 0).then_some(CarrierCall {
                    subject: r.subject,
                    modality: r.modality,
                    dosage,
                    hom: call.hom && dosage >= 2,
                    phased: call.phased,
                    pass: call.pass,
                    gq: call.gq,
                    ploidy: r.ploidy,
                    star_dosage: r.star,
                })
            })
            .collect())
    }

    /// Live qualifying sub-threshold witnesses at `(contig, pos)`, optionally for one allele.
    #[must_use]
    pub fn witnesses(
        &self,
        contig: ContigId,
        pos: u32,
        allele: Option<AlleleUid>,
    ) -> Vec<WitnessHit> {
        let (window, _) = WindowId::from_linear_pos(contig, pos);
        let mut hits: Vec<WitnessHit> = self
            .stripes_in_window(window)
            .into_iter()
            .flat_map(|stripe| self.live_window_facts(window, stripe))
            .filter_map(|fact| match fact {
                Fact::Witness(w)
                    if w.contig == contig
                        && w.pos_0based == pos
                        && allele.is_none_or(|a| a == w.allele_uid) =>
                {
                    Some(WitnessHit {
                        subject: w.subject,
                        modality: w.modality,
                        witness: w.witness(),
                    })
                }
                _ => None,
            })
            .collect();
        hits.sort_by_key(|h| (h.subject, h.modality, h.witness.allele_uid));
        hits
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{
        AlleleFlags, AllelePayload, CallabilityBand, CallsetId, CapsuleVariantRecord,
        ContigPloidyKind, CoordSystemDigest, GenotypeCall, LocusAnchor, PartitionKind, PhaseInfo,
        PloidyException, ReferenceBlockInterval, SexKaryotype, VariantClass,
    };

    use super::*;
    use crate::engine::{EngineConfig, WarptileEngine};
    use crate::model::{CallsetSubmission, PloidyInterval};

    fn chrx_snv(contig: ContigId, pos: u32, gt: GenotypeCall) -> (AlleleUid, CapsuleVariantRecord) {
        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
        };
        let uid = AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38-test"),
            &anchor,
            &payload,
        );
        let rec = CapsuleVariantRecord {
            allele_uid: uid,
            anchor,
            payload,
            flags: AlleleFlags::IS_SNV,
            partition: PartitionKind::GermlineDiploid,
            gt,
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq: 40,
            dp: 30,
            alt_depth: None,
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            ext_tags: Vec::new(),
        };
        (uid, rec)
    }

    #[tokio::test]
    async fn chrx_par_nonpar_hemizygous_and_zero_copy_cnv() {
        let sex_x = ContigId(23);
        let mut cfg = EngineConfig::default();
        cfg.contig_kinds.insert(sex_x, ContigPloidyKind::ChrX);
        let mut eng = WarptileEngine::init_in_memory(cfg).await.unwrap();
        let male = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(4));
        eng.register_subject_karyotype(male, SexKaryotype::XY);

        let (par_p, np_p, cnv_p) = (100_000_u32, 5_000_000_u32, 5_000_500_u32);
        let (par_uid, par_rec) =
            chrx_snv(sex_x, par_p, GenotypeCall::diploid(Some(1), Some(1), false));
        let (np_uid, np_rec) = chrx_snv(sex_x, np_p, GenotypeCall::haploid(Some(1)));

        let mut sub = CallsetSubmission::new(
            CallsetId(6),
            male,
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.records.push(par_rec);
        sub.records.push(np_rec);
        sub.ref_blocks.push(ReferenceBlockInterval {
            contig: sex_x,
            start_0based: cnv_p,
            end_0based_excl: cnv_p + 10,
            band: CallabilityBand::Band3HighPass,
            min_dp: 25,
            min_gq: 35,
        });
        sub.ploidy_exceptions.push(PloidyInterval {
            contig: sex_x,
            start_0based: cnv_p,
            end_0based_excl: cnv_p + 10,
            exception: PloidyException::ZeroCopy,
        });
        eng.ingest_callset(sub).await.unwrap();

        let par_r = eng
            .query_locus_an(&LocusQuery::at(sex_x, par_p, VariantClass::Snv).with_allele(par_uid))
            .unwrap();
        assert_eq!(
            (par_r.an.an_non_star, par_r.ac, par_r.hom_alt_subjects),
            (2, 2, 1)
        );

        let np_r = eng
            .query_locus_an(&LocusQuery::at(sex_x, np_p, VariantClass::Snv).with_allele(np_uid))
            .unwrap();
        assert_eq!(
            (np_r.an.an_non_star, np_r.ac, np_r.hom_alt_subjects),
            (1, 1, 0)
        );

        let cnv_r = eng
            .query_locus_an(&LocusQuery::at(sex_x, cnv_p, VariantClass::Snv))
            .unwrap();
        assert_eq!(
            (cnv_r.an.callable_subjects, cnv_r.zero_ploidy_subjects),
            (0, 1)
        );
    }
}
