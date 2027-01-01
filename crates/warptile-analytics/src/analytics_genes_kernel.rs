//! SKAT, SKAT-O, SPA marker calibration, phase-aware recessive compound-het collapse, calibrated
//! STAAR-O multi-annotation tests, and federated rare-variant summary export for [`GenePlan`].

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::atomic::Ordering;

use warptile_core::{AlleleUid, GlobalSubjectId};

use super::{Fitted, GeneAllele, GenePlan, GeneTest, GeneTestOptions, Marker, Usable};
use crate::analytics::u64_to_f64;
use crate::analytics_case_control::{CaseControlTest, TraitKind};
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_null::Null;
use crate::analytics_sbat::sbat;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex};
use crate::analytics_spa::{SPA_Z_CUTOFF, logistic_spa};
use crate::analytics_staar::AnnotationScale;
use crate::analytics_stats::{StudentT, chi_square_1_tail, slope_of};

/// Attaches tile-decoded phased heterozygous haplotype bits to `alleles`, assigning
/// `Some(sentinel_ps)` ONLY to subjects for which `is_contig_wide(subject)` returns `true`
/// (`#71` B2: callsets declaring explicit `PS`/`PSL`/`PID` receive `None` so distinct `PS` blocks
/// are never collapsed into confirmed cis).
pub(super) fn attach_phased_hets(
    index: &SubjectIndex,
    phased_hets: &BTreeMap<AlleleUid, Vec<(GlobalSubjectId, u8)>>,
    alleles: &mut [GeneAllele],
    sentinel_ps: u64,
    is_contig_wide: impl Fn(GlobalSubjectId) -> bool,
) {
    for allele in alleles {
        let Some(hets) = phased_hets.get(&allele.allele_uid) else {
            continue;
        };
        let mut entries = Vec::with_capacity(hets.len());
        for &(subject, hap_bit) in hets {
            if let Ok(idx) = index.subjects.binary_search(&subject)
                && let Ok(sub_idx) = u32::try_from(idx)
            {
                let ps = is_contig_wide(subject).then_some(sentinel_ps);
                entries.push((sub_idx, hap_bit, ps));
            }
        }
        entries.sort_unstable_by_key(|&(sub, _, _)| sub);
        entries.dedup_by_key(|entry| entry.0);
        allele.phased_hap = entries;
    }
}

impl GeneAllele {
    pub(crate) fn new(
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> Option<(u32, u8)>,
    ) -> Option<Self> {
        let allele_uid = site.uid?;
        let mut star = site.star.clone();
        star.sort_unstable();
        star.dedup();
        // Keep `1/*` (SNV/indel in trans with a spanning `<DEL>`) as carriers rather than erasing
        // them to missing; only non-carrier `*` calls (`0/*`, `*/*`) become missing.
        let mut carriers = site.carriers.clone();
        if carriers.is_empty() {
            return None;
        }
        carriers.sort_unstable();
        let is_carrier = |s: u32| carriers.binary_search_by_key(&s, |&(sub, _)| sub).is_ok();
        let mut absent = site.absent.clone();
        absent.sort_unstable();
        let missing = if star.is_empty() {
            site.missing.iter().filter_map(|&s| copies(s)).collect()
        } else {
            let mut both: Vec<u32> = site
                .missing
                .iter()
                .copied()
                .chain(star.iter().copied().filter(|&s| !is_carrier(s)))
                .collect();
            both.sort_unstable();
            both.dedup();
            both.into_iter().filter_map(&copies).collect()
        };
        let haploid = if star.is_empty() {
            site.haploid.clone()
        } else {
            site.haploid
                .iter()
                .copied()
                .filter(|&s| star.binary_search(&s).is_err() || is_carrier(s))
                .collect()
        };
        let mut true_haploid: Vec<u32> = carriers
            .iter()
            .filter_map(|&(s, _)| {
                let hemizygous_by_ploidy = copies(s).is_some_and(|(_, exp)| exp == 1);
                let hemizygous_by_star = star.binary_search(&s).is_ok();
                (hemizygous_by_ploidy || hemizygous_by_star).then_some(s)
            })
            .collect();
        true_haploid.sort_unstable();
        true_haploid.dedup();
        Some(Self {
            pos_0based: site.pos,
            allele_uid,
            carriers,
            missing,
            absent,
            haploid,
            true_haploid,
            phased_hap: Vec::new(),
        })
    }
}

/// Dosages of a set: the largest per subject. A subject without any copy who lacks genotypes gets
/// the expected number of copies at these.
pub(super) fn combine(fitted: &Fitted<'_>, alleles: &[&Usable<'_>]) -> Vec<(usize, f64)> {
    let mut all: Vec<(u32, u8, f64)> = Vec::new();
    for u in alleles {
        all.extend(u.allele.carriers.iter().map(|&(s, d)| (s, d, 0.0)));
        let missing = u.allele.missing.iter();
        all.extend(missing.map(|&(s, copies)| (s, 0, u.frequency * f64::from(copies))));
    }
    all.sort_unstable_by_key(|entry| entry.0);
    all.chunk_by(|a, b| a.0 == b.0)
        .filter_map(|entries| {
            let subject = entries.first()?.0;
            fitted.group(subject)?;
            let carried = entries.iter().map(|e| e.1).max().unwrap_or(0);
            let expected = entries.iter().map(|e| e.2).sum::<f64>().min(2.0);
            let dosage = if carried > 0 {
                f64::from(carried)
            } else {
                expected
            };
            Some((usize::try_from(subject).ok()?, dosage))
        })
        .collect()
}

impl GenePlan {
    #[cfg(test)]
    pub(crate) fn for_test(
        index: crate::analytics_sites::SubjectIndex,
        traits: Vec<crate::analytics_case_control::Trait>,
    ) -> Self {
        let n = traits.len();
        Self {
            index,
            modality: None,
            traits,
            constant_covariates: vec![Vec::new(); n],
            phase_mode: super::GenePhaseMode::Off,
        }
    }

    /// How many tests of an allele or a set since the last call have no result because Firth's test found
    /// no maximum.
    #[must_use]
    pub fn take_failed_fits(&self) -> u64 {
        let of_trait =
            |t: &crate::analytics_case_control::Trait| t.failed_fits.swap(0, Ordering::Relaxed);
        self.traits.iter().map(of_trait).sum()
    }

    /// Like [`Self::test_sets`], with optional per-allele functional annotation tracks and
    /// declared [`AnnotationScale`]s for `STAAR-O`.
    #[must_use]
    pub fn test_sets_with_annotations(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        sets: &[Vec<usize>],
        tracks: &[Vec<Option<f64>>],
        scales: &[AnnotationScale],
        options: &GeneTestOptions,
    ) -> (Vec<GeneTest>, Option<f64>) {
        let Some(fitted) = self.traits.get(of).and_then(|t| Fitted::new(t, alleles)) else {
            return (vec![GeneTest::default(); sets.len()], None);
        };
        let usable: Vec<Result<Usable<'_>, bool>> = alleles
            .iter()
            .map(|allele| fitted.usable(allele, options))
            .collect();
        let used: BTreeSet<usize> = sets.iter().flatten().copied().collect();
        let use_spa = fitted.uses_spa(options);
        let single: Vec<Option<Marker>> = usable
            .iter()
            .enumerate()
            .map(|(i, u)| {
                let u = u.as_ref().ok().filter(|_| used.contains(&i))?;
                if u.copies <= options.collapse_copies {
                    return None;
                }
                fitted.marker_with_firth(
                    combine(&fitted, &[u]),
                    u.frequency,
                    options.calibrate,
                    use_spa,
                    false,
                )
            })
            .collect();
        // Reuse identical member-set lists across masks / `--max-af` (`#79.2`).
        let mut seen_sets: HashMap<&[usize], usize> = HashMap::with_capacity(sets.len());
        let mut unique: Vec<(GeneTest, Option<Marker>)> = Vec::with_capacity(sets.len());
        let mut slot_of: Vec<usize> = Vec::with_capacity(sets.len());
        for set in sets {
            if let Some(&slot) = seen_sets.get(set.as_slice()) {
                slot_of.push(slot);
            } else {
                let slot = unique.len();
                unique.push(fitted.test_set(set, &usable, &single, tracks, scales, options));
                seen_sets.insert(set.as_slice(), slot);
                slot_of.push(slot);
            }
        }
        let tests: Vec<GeneTest> = slot_of
            .iter()
            .filter_map(|&slot| unique.get(slot).map(|(t, _)| *t))
            .collect();
        let is_wanted = options.sbat && fitted.of.kind == TraitKind::Quantitative;
        let burdens: Vec<&Marker> = if is_wanted {
            slot_of
                .iter()
                .filter_map(|&slot| unique.get(slot).and_then(|(_, b)| b.as_ref()))
                .collect()
        } else {
            Vec::new()
        };
        let together = if burdens.is_empty() {
            None
        } else {
            fitted
                .kernel(&burdens, &vec![1.0; burdens.len()], false)
                .and_then(|kernel| sbat(&kernel.scores, &kernel.covariance))
        };
        (tests, together)
    }
}

impl Fitted<'_> {
    /// Tests one column. `None` if it is constant or explained by the covariates.
    pub(super) fn marker(
        &self,
        entries: Vec<(usize, f64)>,
        frequency: f64,
        calibrate: bool,
        use_spa: bool,
    ) -> Option<Marker> {
        self.marker_with_firth(entries, frequency, calibrate, use_spa, true)
    }

    /// Tests one column, optionally skipping exact Firth effect escalation under SPA when
    /// `marker.effect` will be discarded (`#71`).
    pub(super) fn marker_with_firth(
        &self,
        entries: Vec<(usize, f64)>,
        frequency: f64,
        calibrate: bool,
        use_spa: bool,
        escalate_firth: bool,
    ) -> Option<Marker> {
        let null = self.null();
        let found = null.project(&entries, &self.of.rows)?;
        let (score, variance) = (found.score, found.variance()?);
        let mut out = Marker {
            frequency,
            score,
            variance,
            explained: found.explained,
            p: chi_square_1_tail(score * score / variance),
            effect: (score / variance, variance.sqrt().recip()),
            correction: 1.0,
            entries,
        };
        match self.of.kind {
            TraitKind::Quantitative => {
                // Covariates can explain the trait, so that there is nothing to test.
                let left = Some(null.squares()).filter(|left| *left > 0.0)?;
                let slope = slope_of(variance, score, left, &StudentT::new(self.freedom(1)?));
                (out.p, out.effect) = (slope.p, (slope.beta, slope.se));
            }
            TraitKind::CaseControl if use_spa => {
                self.apply_spa_calibration(null, &mut out, escalate_firth);
            }
            TraitKind::CaseControl if calibrate => {
                let effort = self.of.effort(
                    self.groups,
                    u64::try_from(out.entries.len()).unwrap_or(u64::MAX),
                );
                let Some((test, estimate)) =
                    self.of.test(null, &null.recode(&out.entries), effort, None)
                else {
                    self.of.failed_fits.fetch_add(1, Ordering::Relaxed);
                    return None;
                };
                let chi_square = estimate.z * estimate.z;
                out.p = chi_square_1_tail(chi_square);
                out.effect = (estimate.beta, estimate.se);
                if test == CaseControlTest::Firth && chi_square > 0.0 && score != 0.0 {
                    out.correction = score * score / chi_square / variance;
                }
            }
            TraitKind::CaseControl => {}
        }
        Some(out)
    }

    /// Whether this trait uses fast logistic CGF `SPA` calibration: requires explicit `--spa`
    /// so default binary `gene-test` preserves exact Firth `BETA`/`SE` (`#35 BLOCKER 5`).
    pub(super) const fn uses_spa(&self, options: &GeneTestOptions) -> bool {
        matches!(self.of.kind, TraitKind::CaseControl) && options.spa
    }

    /// Computes flip-invariant centered 4th-cumulant excess term
    /// `sum_i kappa_{4,i} ((g_i - mean_g) * sqrt(corr))^4 / disp^2` (`#51 B-H1`).
    pub(super) fn marker_excess_4(&self, marker: &Marker) -> f64 {
        let null = self.null();
        let n_active = u64_to_f64(self.groups[0].saturating_add(self.groups[1]).max(1));
        let mean_g = marker.entries.iter().map(|e| e.1).sum::<f64>() / n_active;
        let cumulant_of = |id: usize| -> Option<f64> {
            let weight = *null.weight.get(id)?;
            let precision = null.precision(id)?;
            (precision > 0.0).then(|| match self.of.kind {
                TraitKind::CaseControl => weight * 6.0_f64.mul_add(-weight, 1.0),
                TraitKind::Quantitative => self.kurtosis * precision * precision,
            })
        };
        let total = if mean_g <= 1.0 {
            let mean4 = mean_g.powi(4);
            let mut acc = self.sum_kappa4_all * mean4;
            for &(id, dosage) in &marker.entries {
                if let Some(c) = cumulant_of(id) {
                    acc += c * ((dosage - mean_g).powi(4) - mean4);
                }
            }
            acc
        } else {
            // When ALT-major (`mean_g > 1`), sum `(d_i - mean_g)^4` directly over all active
            // subjects (O(N) == O(k)) to avoid subtracting `mean_g^4` cancellation.
            let mut acc = 0.0_f64;
            for id in 0..null.weight.len() {
                if let Ok(s) = u32::try_from(id)
                    && self.group(s).is_some()
                    && let Some(c) = cumulant_of(id)
                {
                    let dosage = marker
                        .entries
                        .binary_search_by_key(&id, |&(sub, _)| sub)
                        .ok()
                        .and_then(|pos| marker.entries.get(pos))
                        .map_or(0.0, |&(_, d)| d);
                    acc += c * (dosage - mean_g).powi(4);
                }
            }
            acc
        };
        let scale4 = marker.correction * marker.correction;
        (total * scale4) / (self.dispersion * self.dispersion)
    }

    /// Applies fast `O(k)` partial-CGF logistic SPA to `marker`. On strong hits (`P_SPA < 0.01`),
    /// escalates `effect = (beta, se)` to exact Firth when `escalate_firth` is true so log-OR
    /// `BETA` never explodes while keeping SPA `p` and `correction >= 1.0` (`#35 BLOCKER 5`, `#71`).
    pub(super) fn apply_spa_calibration(
        &self,
        null: &Null,
        marker: &mut Marker,
        escalate_firth: bool,
    ) {
        let Some(spa) = logistic_spa(
            null,
            &self.of.rows,
            &marker.entries,
            marker.score,
            marker.variance,
            &marker.explained,
            SPA_Z_CUTOFF,
        ) else {
            return;
        };
        if spa.used_spa {
            marker.p = spa.p_value;
            marker.effect = (spa.estimate.beta, spa.estimate.se);
            marker.correction = spa.correction.max(1.0);
            if escalate_firth && spa.p_value < 0.01 {
                let mut effort = self.of.effort(
                    self.groups,
                    u64::try_from(marker.entries.len()).unwrap_or(u64::MAX),
                );
                effort.always_firth = true;
                if let Some((_, firth_est)) =
                    self.of
                        .test(null, &null.recode(&marker.entries), effort, None)
                {
                    marker.effect = (firth_est.beta, firth_est.se);
                }
            }
        }
    }

    /// Phase-aware recessive / compound-het biallelic carrier collapse (`#35 B-H1`, `#51 B-H5`,
    /// `#71`):
    /// - Hom-alt (`copies >= 2`) or true haploid hemizygous (`true_haploid`, excluding autosomal
    ///   `./1` half-calls) -> biallelic (`1.0`).
    /// - `>= 2` heterozygous hits: excluded as confirmed `cis` ONLY when EVERY hit shares a known
    ///   identical phase-set `Some(ps)` AND identical haplotype bit. Cross-PS or missing-PS pairs
    ///   are retained as putative compound-het (never falsely dropped as cis).
    /// - Missing genotypes in non-biallelic subjects receive the exact independent probability of
    ///   reaching a biallelic state given allele frequencies and observed het hits (`#71`).
    ///
    /// Returns `(dosage_entries, observed_biallelic_subjects)`.
    pub(super) fn combine_recessive(
        &self,
        alleles: &[&Usable<'_>],
    ) -> (Vec<(usize, f64)>, Vec<u32>) {
        // `(hom_or_hemi, het_n, first_hp, all_same_cis, p0_miss, p1_miss, has_missing)`
        type RecessiveState = (bool, u32, Option<(u8, u64)>, bool, f64, f64, bool);
        let mut by_subj: BTreeMap<u32, RecessiveState> = BTreeMap::new();
        for u in alleles {
            for &(s, d) in &u.allele.carriers {
                if self.group(s).is_none() || d == 0 {
                    continue;
                }
                let entry = by_subj
                    .entry(s)
                    .or_insert((false, 0, None, true, 1.0, 0.0, false));
                let is_true_hap = u.allele.true_haploid.binary_search(&s).is_ok();
                if d >= 2 || is_true_hap {
                    entry.0 = true;
                } else {
                    entry.1 = entry.1.saturating_add(1);
                    let phased_info = u
                        .allele
                        .phased_hap
                        .binary_search_by_key(&s, |&(sub, _, _)| sub)
                        .ok()
                        .and_then(|pos| u.allele.phased_hap.get(pos))
                        .and_then(|&(_, hap, ps)| ps.map(|id| (hap, id)));
                    match (phased_info, entry.2) {
                        (Some(hp), None) => entry.2 = Some(hp),
                        (Some(hp), Some(first)) if hp == first => {}
                        _ => entry.3 = false,
                    }
                }
            }
            let f = u.frequency.clamp(0.0, 1.0);
            for &(s, copies) in &u.allele.missing {
                if self.group(s).is_none() || copies == 0 {
                    continue;
                }
                let entry = by_subj
                    .entry(s)
                    .or_insert((false, 0, None, true, 1.0, 0.0, false));
                let (p_bi, p_het) = if copies == 1 {
                    (f, 0.0)
                } else {
                    (f * f, 2.0 * f * (1.0 - f))
                };
                let p_ref = (1.0 - p_bi - p_het).max(0.0);
                let (p0, p1) = (entry.4, entry.5);
                entry.4 = p0 * p_ref;
                entry.5 = p1 * p_ref + p0 * p_het;
                entry.6 = true;
            }
        }
        let mut entries = Vec::new();
        let mut biallelic = Vec::new();
        for (s, (hom_or_hemi, het_n, first_hp, all_same_cis, p0, p1, has_missing)) in by_subj {
            let Ok(idx) = usize::try_from(s) else {
                continue;
            };
            let confirmed_cis = het_n >= 2 && first_hp.is_some() && all_same_cis;
            let is_biallelic = hom_or_hemi || (het_n >= 2 && !confirmed_cis);
            if is_biallelic {
                entries.push((idx, 1.0));
                biallelic.push(s);
            } else if has_missing {
                let prob = if het_n >= 1 {
                    (1.0 - p0).clamp(0.0, 1.0)
                } else {
                    (1.0 - p0 - p1).clamp(0.0, 1.0)
                };
                if prob > 0.0 {
                    entries.push((idx, prob));
                }
            }
        }
        (entries, biallelic)
    }

    /// The weighted scores of the markers and their covariance, corrected if `calibrate`.
    pub(super) fn kernel(
        &self,
        markers: &[&Marker],
        weights: &[f64],
        calibrate: bool,
    ) -> Option<Kernel> {
        let scale: Vec<f64> = markers
            .iter()
            .zip(weights)
            .map(|(m, w)| w * m.correction.sqrt())
            .collect();
        let mut covariance: Vec<Vec<f64>> = markers
            .iter()
            .zip(&scale)
            .enumerate()
            .map(|(i, (a, x))| {
                let earlier = markers.iter().zip(&scale).take(i.saturating_add(1));
                earlier
                    .map(|(b, y)| -x * y * dot(&a.explained, &b.explained))
                    .collect()
            })
            .collect();
        // Only subjects with a dosage in both columns add to the product of two columns.
        let mut entries: Vec<(usize, usize, f64)> = Vec::new();
        for (column, (marker, x)) in markers.iter().zip(&scale).enumerate() {
            entries.extend(marker.entries.iter().map(|&(s, d)| (s, column, d * x)));
        }
        entries.sort_unstable_by_key(|e| (e.0, e.1));
        let mut excess = Excess::default();
        for subject in entries.chunk_by(|a, b| a.0 == b.0) {
            let id = subject.first()?.0;
            let null = self.null();
            let (weight, precision) = (*null.weight.get(id)?, null.precision(id)?);
            if calibrate {
                let a: f64 = subject.iter().map(|e| e.2 * e.2).sum();
                let b = subject.iter().map(|e| e.2).sum::<f64>().powi(2);
                let cumulant = match self.of.kind {
                    TraitKind::CaseControl => weight * 6.0_f64.mul_add(-weight, 1.0),
                    TraitKind::Quantitative => self.kurtosis * precision * precision,
                };
                excess.aa += cumulant * a * a;
                excess.ab += cumulant * a * b;
                excess.bb += cumulant * b * b;
            }
            for (i, (_, column, a)) in subject.iter().enumerate() {
                let line = covariance.get_mut(*column)?;
                for (_, other, b) in subject.iter().take(i.saturating_add(1)) {
                    *line.get_mut(*other)? += precision * a * b;
                }
            }
        }
        self.null().add_relatives(&entries, &mut covariance)?;
        let size = self.dispersion.sqrt().recip();
        let scores = markers.iter().zip(weights).map(|(m, w)| w * m.score * size);
        Some(Kernel {
            scores: scores.collect(),
            covariance,
            excess,
        })
    }

    /// The p-values of SKAT and, if wanted, SKAT-O.
    pub(super) fn skat(
        &self,
        markers: &[&Marker],
        weights: &[f64],
        options: &GeneTestOptions,
    ) -> (Option<f64>, Option<f64>) {
        if let ([marker], TraitKind::CaseControl) = (markers, self.of.kind) {
            let p = Some(marker.p);
            return (p, p.filter(|_| options.skat_o));
        }
        let Some(mut kernel) = self.kernel(markers, weights, options.calibrate) else {
            return (None, None);
        };
        let skat_pair = kernel.skat_with_mixture();
        let skat = skat_pair.as_ref().map(|&(_, p)| p);
        if !options.skat_o {
            return (skat, None);
        }
        // The sum of the scores is that of a marker with the weighted sum of the dosages, whose
        // variance SPA / Firth corrects like those of the others.
        let mut rescaled = false;
        if options.calibrate && self.of.kind == TraitKind::CaseControl {
            let mut sums: Vec<(usize, f64)> = Vec::new();
            for (marker, weight) in markers.iter().zip(weights) {
                sums.extend(marker.entries.iter().map(|&(s, d)| (s, d * weight)));
            }
            sums.sort_unstable_by_key(|entry| entry.0);
            let sums = sums.chunk_by(|a, b| a.0 == b.0);
            let sums = sums.filter_map(|own| Some((own.first()?.0, own.iter().map(|e| e.1).sum())));
            let use_spa = self.uses_spa(options);
            if let Some(sum) = self.marker_with_firth(sums.collect(), 0.0, true, use_spa, false) {
                rescaled = kernel.raise_to(sum.variance * sum.correction);
            }
        }
        let cached_zero = if rescaled { None } else { skat_pair };
        (skat, kernel.skat_o_with_zero(cached_zero))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod phase_and_dedup_tests {
    use super::*;
    use crate::analytics_genes::GenePhaseMode;
    use warptile_core::GlobalSubjectId;

    #[test]
    fn empty_contig_wide_phase_stays_off() {
        let index = SubjectIndex::new(Vec::new()).unwrap();
        let mut plan = GenePlan::for_test(index, Vec::new());
        plan.enable_contig_wide_phase_all();
        assert!(matches!(plan.phase_mode, GenePhaseMode::ContigWideAll));
        plan.enable_contig_wide_phase(BTreeSet::new());
        assert!(matches!(plan.phase_mode, GenePhaseMode::Off));
        let mut one = BTreeSet::new();
        one.insert(GlobalSubjectId(7));
        plan.enable_contig_wide_phase(one);
        assert!(matches!(
            plan.phase_mode,
            GenePhaseMode::ContigWideSubjects(_)
        ));
    }
}
