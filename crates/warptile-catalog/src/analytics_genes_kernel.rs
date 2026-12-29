//! SKAT, SKAT-O, SPA marker calibration, phase-aware recessive compound-het collapse, calibrated
//! STAAR-O multi-annotation tests, and federated rare-variant summary export for [`GenePlan`].

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{CoreError, VariantClass, WindowId};

use super::{Fitted, GeneAllele, GenePlan, GeneTest, GeneTestOptions, Marker, Usable};
use crate::analytics::u64_to_f64;
use crate::analytics_case_control::TraitKind;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_null::Null;
use crate::analytics_sbat::sbat;
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_spa::{SPA_Z_CUTOFF, logistic_spa};
use crate::analytics_staar::{AnnotationScale, evaluate_staar_with_builder};
use crate::engine::WarptileEngine;
use crate::model::LocusQuery;
use crate::query_genotypes::CohortColumns;

impl GeneAllele {
    pub(crate) fn new(
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> Option<(u32, u8)>,
    ) -> Option<Self> {
        let allele_uid = site.uid?;
        let mut star = site.star.clone();
        star.sort_unstable();
        star.dedup();
        let mut carriers: Vec<(u32, u8)> = if star.is_empty() {
            site.carriers.clone()
        } else {
            site.carriers
                .iter()
                .copied()
                .filter(|(s, _)| star.binary_search(s).is_err())
                .collect()
        };
        if carriers.is_empty() {
            return None;
        }
        carriers.sort_unstable();
        let mut absent = site.absent.clone();
        absent.sort_unstable();
        let missing = if star.is_empty() {
            site.missing.iter().filter_map(|&s| copies(s)).collect()
        } else {
            let mut both: Vec<u32> = site.missing.iter().chain(&star).copied().collect();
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
                .filter(|s| star.binary_search(s).is_err())
                .collect()
        };
        let mut true_haploid: Vec<u32> = carriers
            .iter()
            .filter_map(|&(s, _)| copies(s).filter(|&(_, exp)| exp == 1).map(|(sub, _)| sub))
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

impl WarptileEngine {
    /// Populates sparse haplotype phase on heterozygous carriers who carry `>= 2` alleles in
    /// `alleles` (avoiding dense `alleles x N` scans and respecting `plan.modality`, `#51 B-H5`).
    ///
    /// Because `.wtl` bitplanes do not carry per-variant phase-set (`PS`) identifiers, phase-set
    /// provenance is recorded as `None` here so cross-PS pairs are never falsely excluded as `cis`.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn populate_allele_phase(
        &self,
        plan: &GenePlan,
        window: WindowId,
        alleles: &mut [GeneAllele],
    ) -> Result<(), CoreError> {
        if alleles.len() < 2 {
            return Ok(());
        }
        let mut het_counts: BTreeMap<u32, u32> = BTreeMap::new();
        for allele in alleles.iter() {
            for &(subj_idx, copies) in &allele.carriers {
                if copies == 1 {
                    let count = het_counts.entry(subj_idx).or_insert(0);
                    *count = count.saturating_add(1);
                }
            }
        }
        let multi_het: Vec<(u32, warptile_core::GlobalSubjectId)> = het_counts
            .into_iter()
            .filter(|&(_, cnt)| cnt >= 2)
            .filter_map(|(subj_idx, _)| {
                let gid = *plan.index.subjects.get(usize::try_from(subj_idx).ok()?)?;
                Some((subj_idx, gid))
            })
            .collect();
        if multi_het.is_empty() {
            return Ok(());
        }
        let gids: Vec<warptile_core::GlobalSubjectId> = multi_het.iter().map(|&(_, g)| g).collect();
        let precedence = plan
            .modality
            .map(|m| warptile_core::PrecedenceOrder([m; 8]));
        let loci: Vec<LocusQuery> = alleles
            .iter()
            .map(|a| LocusQuery {
                contig: window.contig,
                pos_0based: a.pos_0based,
                allele: Some(a.allele_uid),
                class: VariantClass::Snv,
                precedence,
            })
            .collect();
        let columns = CohortColumns::new(&gids)?;
        let rows = self.scan_genotypes(&loci, &columns)?;
        for (allele, cells) in alleles.iter_mut().zip(rows) {
            let mut phased = Vec::new();
            for (&(subj_idx, _), cell) in multi_het.iter().zip(&cells) {
                if allele
                    .carriers
                    .binary_search_by_key(&subj_idx, |&(s, _)| s)
                    .ok()
                    .and_then(|p| allele.carriers.get(p))
                    .is_some_and(|&(_, c)| c == 1)
                    && cell.phase.is_phased()
                {
                    let hap = u8::from(!cell.phase.is_allele_first());
                    phased.push((subj_idx, hap, None));
                }
            }
            phased.sort_unstable_by_key(|&(s, _, _)| s);
            allele.phased_hap = phased;
        }
        Ok(())
    }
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
        }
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
                fitted.marker(
                    combine(&fitted, &[u]),
                    u.frequency,
                    options.calibrate,
                    use_spa,
                )
            })
            .collect();
        let test =
            |set: &Vec<usize>| fitted.test_set(set, &usable, &single, tracks, scales, options);
        let (tests, burdens): (Vec<_>, Vec<_>) = sets.iter().map(test).unzip();
        let is_wanted = options.sbat && fitted.of.kind == TraitKind::Quantitative;
        let burdens: Vec<&Marker> = burdens.iter().flatten().filter(|_| is_wanted).collect();
        let kernel = fitted.kernel(&burdens, &vec![1.0; burdens.len()], false);
        let together = kernel.and_then(|kernel| sbat(&kernel.scores, &kernel.covariance));
        (tests, together)
    }
}

impl Fitted<'_> {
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
    /// escalates `effect = (beta, se)` to exact Firth so log-OR `BETA` never explodes while
    /// keeping SPA `p` and `correction >= 1.0` (`#35 BLOCKER 5`).
    pub(super) fn apply_spa_calibration(&self, null: &Null, marker: &mut Marker) {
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
            if spa.p_value < 0.01 {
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

    /// Phase-aware recessive / compound-het biallelic carrier collapse (`#35 B-H1 & #51 B-H5`):
    /// - Hom-alt (`copies >= 2`) or true haploid hemizygous (`true_haploid`, excluding autosomal
    ///   `./1` half-calls) -> biallelic (`1.0`).
    /// - `>= 2` heterozygous hits: excluded as confirmed `cis` ONLY when EVERY hit shares a known
    ///   identical phase-set `Some(ps)` AND identical haplotype bit. Cross-PS or missing-PS pairs
    ///   are retained as putative compound-het (never falsely dropped as cis).
    pub(super) fn combine_recessive(&self, alleles: &[&Usable<'_>]) -> Vec<(usize, f64)> {
        type RecessiveState = (bool, u32, Option<(u8, u64)>, bool);
        let mut by_subj: BTreeMap<u32, RecessiveState> = BTreeMap::new();
        for u in alleles {
            for &(s, d) in &u.allele.carriers {
                if self.group(s).is_none() || d == 0 {
                    continue;
                }
                let entry = by_subj.entry(s).or_insert((false, 0, None, true));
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
        }
        by_subj
            .into_iter()
            .filter_map(|(s, (hom_or_hemi, het_n, first_hp, all_same_cis))| {
                let confirmed_cis = het_n >= 2 && first_hp.is_some() && all_same_cis;
                let is_biallelic = hom_or_hemi || (het_n >= 2 && !confirmed_cis);
                if is_biallelic {
                    Some((usize::try_from(s).ok()?, 1.0))
                } else {
                    None
                }
            })
            .collect()
    }

    /// Evaluates calibrated multi-annotation `STAAR-O` for `markers` with per-weight kurtosis
    /// `Excess` and binary SPA/Firth burden variance calibration (`#35 BLOCKER 6`).
    pub(super) fn staar_o(
        &self,
        markers: &[&Marker],
        marker_indices: &[Option<usize>],
        few_indices: &[usize],
        tracks: &[Vec<Option<f64>>],
        scales: &[AnnotationScale],
        options: &GeneTestOptions,
    ) -> Option<f64> {
        if markers.is_empty() {
            return None;
        }
        let freqs: Vec<f64> = markers.iter().map(|m| m.frequency).collect();
        let marker_p: Vec<f64> = markers.iter().map(|m| m.p).collect();
        let aligned_tracks: Vec<Vec<Option<f64>>> = tracks
            .iter()
            .map(|track| {
                marker_indices
                    .iter()
                    .map(|opt_idx| {
                        if let Some(idx) = opt_idx {
                            track.get(*idx).copied().flatten()
                        } else {
                            let (mut sum, mut cnt) = (0.0_f64, 0_u64);
                            for &fi in few_indices {
                                if let Some(val) = track.get(fi).copied().flatten() {
                                    sum += val;
                                    cnt = cnt.saturating_add(1);
                                }
                            }
                            (cnt > 0).then(|| sum / u64_to_f64(cnt))
                        }
                    })
                    .collect()
            })
            .collect();
        let track_refs: Vec<(&[Option<f64>], AnnotationScale)> = aligned_tracks
            .iter()
            .enumerate()
            .map(|(i, t)| {
                let scale = scales.get(i).copied().unwrap_or(AnnotationScale::Phred);
                (t.as_slice(), scale)
            })
            .collect();

        evaluate_staar_with_builder(&freqs, &marker_p, &track_refs, |w_burden, w_skat| {
            let pb = self.weighted_burden_calibrated(markers, w_burden, options);
            let ps = self
                .kernel(markers, w_skat, options.calibrate)
                .and_then(|k| k.skat());
            (pb, ps)
        })
        .p_staar_o
    }

    /// Calibrated weighted linear burden p-value (using SPA/Firth on the weighted genotype sum for
    /// case-control traits, matching SAIGE-GENE+/STAAR).
    fn weighted_burden_calibrated(
        &self,
        markers: &[&Marker],
        weights: &[f64],
        options: &GeneTestOptions,
    ) -> Option<f64> {
        let mut sums: Vec<(usize, f64)> = Vec::new();
        for (marker, &weight) in markers.iter().zip(weights) {
            if weight == 0.0 {
                continue;
            }
            sums.extend(marker.entries.iter().map(|&(s, d)| (s, d * weight)));
        }
        sums.sort_unstable_by_key(|e| e.0);
        let collapsed: Vec<(usize, f64)> = sums
            .chunk_by(|a, b| a.0 == b.0)
            .filter_map(|own| Some((own.first()?.0, own.iter().map(|e| e.1).sum())))
            .collect();
        let use_spa = self.uses_spa(options);
        self.marker(collapsed, 0.0, options.calibrate, use_spa)
            .map(|m| m.p)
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
        let skat = kernel.skat();
        if !options.skat_o {
            return (skat, None);
        }
        // The sum of the scores is that of a marker with the weighted sum of the dosages, whose
        // variance SPA / Firth corrects like those of the others.
        if options.calibrate && self.of.kind == TraitKind::CaseControl {
            let mut sums: Vec<(usize, f64)> = Vec::new();
            for (marker, weight) in markers.iter().zip(weights) {
                sums.extend(marker.entries.iter().map(|&(s, d)| (s, d * weight)));
            }
            sums.sort_unstable_by_key(|entry| entry.0);
            let sums = sums.chunk_by(|a, b| a.0 == b.0);
            let sums = sums.filter_map(|own| Some((own.first()?.0, own.iter().map(|e| e.1).sum())));
            let use_spa = self.uses_spa(options);
            if let Some(sum) = self.marker(sums.collect(), 0.0, true, use_spa) {
                kernel.raise_to(sum.variance * sum.correction);
            }
        }
        (skat, kernel.skat_o())
    }
}
