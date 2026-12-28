//! SKAT, SKAT-O, SPA marker calibration, recessive compound-het collapse, STAAR-O multi-annotation
//! tests, and federated rare-variant summary export for [`GenePlan`].

use std::collections::BTreeSet;

use super::{Fitted, GeneAllele, GenePlan, GeneTest, GeneTestOptions, Marker, Usable};
use crate::analytics::u64_to_f64;
use crate::analytics_case_control::TraitKind;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;
use crate::analytics_meta::{CovEntry, GeneSummary, VariantSummary};
use crate::analytics_null::Null;
use crate::analytics_sbat::sbat;
use crate::analytics_spa::{SPA_Z_CUTOFF, logistic_spa};
use crate::analytics_staar::{StaarInputs, evaluate_staar_o};

/// Variant metadata `(chrom, ref_allele, alt_allele)` used when exporting federated summaries.
pub type VariantLabel<'a> = (&'a str, &'a str, &'a str);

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
    /// Like [`Self::test_sets`], with optional per-allele functional annotation tracks for `STAAR-O`.
    ///
    /// `tracks[q][allele_idx]` gives the raw functional score (Phred or probability in `[0, 1]`)
    /// for allele `allele_idx` in annotation track `q`.
    #[must_use]
    pub fn test_sets_with_annotations(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        sets: &[Vec<usize>],
        tracks: &[Vec<Option<f64>>],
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
        let test = |set: &Vec<usize>| fitted.test_set(set, &usable, &single, tracks, options);
        let (tests, burdens): (Vec<_>, Vec<_>) = sets.iter().map(test).unzip();
        let is_wanted = options.sbat && fitted.of.kind == TraitKind::Quantitative;
        let burdens: Vec<&Marker> = burdens.iter().flatten().filter(|_| is_wanted).collect();
        let kernel = fitted.kernel(&burdens, &vec![1.0; burdens.len()], false);
        let together = kernel.and_then(|kernel| sbat(&kernel.scores, &kernel.covariance));
        (tests, together)
    }

    /// Exports dispersion-standardized variant scores and the sparse upper-triangular regional
    /// score covariance matrix for one `(gene, mask, trait)` set (zero individual-level data).
    ///
    /// Compatible with [`crate::meta_analyze_gene`], `MetaSTAARlite`, and `BRaVa`.
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn export_set_summary(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        set: &[usize],
        labels: &[VariantLabel<'_>],
        gene_info: (&str, &str, &str, &str),
        tracks: &[Vec<Option<f64>>],
        options: &GeneTestOptions,
    ) -> Option<GeneSummary> {
        let fitted = self.traits.get(of).and_then(|t| Fitted::new(t, alleles))?;
        let use_spa = fitted.uses_spa(options);
        let [cases, controls] = fitted.groups;
        let n_total = cases.saturating_add(controls);
        let inv_disp = fitted.dispersion.recip();

        let mut markers: Vec<Marker> = Vec::new();
        let mut variants: Vec<VariantSummary> = Vec::new();
        for &idx in set {
            let allele = *alleles.get(idx)?;
            let Ok(u) = fitted.usable(allele, options) else {
                continue;
            };
            let Some(m) = fitted.marker(
                combine(&fitted, &[&u]),
                u.frequency,
                options.calibrate,
                use_spa,
            ) else {
                continue;
            };
            let &(chrom, ref_a, alt_a) = labels.get(idx)?;
            let pos_1based = allele.pos_0based.saturating_add(1);
            let variant_id = format!("{chrom}:{pos_1based}:{ref_a}:{alt_a}");
            let missing_in = allele
                .missing
                .iter()
                .filter(|x| fitted.group(x.0).is_some())
                .count();
            let called = n_total.saturating_sub(u64::try_from(missing_in).unwrap_or(0));
            let haploid = allele
                .haploid
                .iter()
                .filter(|s| fitted.group(**s).is_some())
                .count();
            let an = called
                .saturating_mul(2)
                .saturating_sub(u64::try_from(haploid).unwrap_or(0));
            let annotations: Vec<Option<f64>> = tracks
                .iter()
                .map(|track| track.get(idx).copied().flatten())
                .collect();
            let adj_var = m.variance * m.correction * inv_disp;
            variants.push(VariantSummary {
                variant_id,
                chrom: chrom.to_owned(),
                pos_1based,
                ref_allele: ref_a.to_owned(),
                alt_allele: alt_a.to_owned(),
                n: called,
                n_cases: cases,
                n_controls: controls,
                ac: u.copies,
                an,
                score: m.score * inv_disp,
                variance: adj_var,
                annotations,
            });
            markers.push(m);
        }
        if variants.is_empty() {
            return None;
        }
        let refs: Vec<&Marker> = markers.iter().collect();
        let ones = vec![1.0_f64; refs.len()];
        let kernel = fitted.kernel(&refs, &ones, false)?;
        let mut covariance = Vec::new();
        for (i, row) in kernel.covariance.iter().enumerate() {
            for (j, &val) in row.iter().enumerate().take(i) {
                let scaled = val * inv_disp;
                if scaled.abs() > 1e-12
                    && let (Some(vi), Some(vj)) = (variants.get(j), variants.get(i))
                {
                    covariance.push(CovEntry {
                        var1: vi.variant_id.clone(),
                        var2: vj.variant_id.clone(),
                        cov: scaled,
                    });
                }
            }
        }
        let (gene, gene_id, mask, trait_name) = gene_info;
        Some(GeneSummary {
            gene: gene.to_owned(),
            gene_id: gene_id.to_owned(),
            mask: mask.to_owned(),
            trait_name: trait_name.to_owned(),
            dispersion: fitted.dispersion,
            variants,
            covariance,
        })
    }
}

impl Fitted<'_> {
    /// Whether this trait should use fast logistic CGF `SPA` calibration: explicitly requested or
    /// automatically activated for severely imbalanced binary traits (`<= 10%` cases or controls).
    pub(super) fn uses_spa(&self, options: &GeneTestOptions) -> bool {
        if self.of.kind != TraitKind::CaseControl {
            return false;
        }
        let total = self.groups[0].saturating_add(self.groups[1]);
        let imbalanced =
            total > 0 && self.groups[0].min(self.groups[1]).saturating_mul(10) <= total;
        options.spa || (options.calibrate && imbalanced)
    }

    /// Applies fast `O(k)` partial-CGF logistic SPA to `marker`, setting `p`, `effect`, and the
    /// SAIGE-GENE variance calibration factor `correction >= 1.0`.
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
            // Clamp correction >= 1.0 so light-tail shrinkage never makes SKAT anti-conservative.
            marker.correction = spa.correction.max(1.0);
        }
    }

    /// Recessive / compound-het biallelic carrier collapse (`0/1` indicator per subject):
    /// `1.0` if total carried copies across alleles `>= 2` (hom-alt or compound-het >= 2 hits) OR
    /// haploid hemizygous carrier (`dosage >= 1` on a haploid locus).
    pub(super) fn combine_recessive(&self, alleles: &[&Usable<'_>]) -> Vec<(usize, f64)> {
        let mut hits: Vec<(u32, u8, bool)> = Vec::new();
        for u in alleles {
            let mut hap = u.allele.haploid.clone();
            hap.sort_unstable();
            for &(s, d) in &u.allele.carriers {
                let is_hap = hap.binary_search(&s).is_ok();
                hits.push((s, d, is_hap));
            }
        }
        hits.sort_unstable_by_key(|e| e.0);
        hits.chunk_by(|a, b| a.0 == b.0)
            .filter_map(|entries| {
                let s = entries.first()?.0;
                self.group(s)?;
                let copies: u64 = entries.iter().map(|e| u64::from(e.1)).sum();
                let hemizygous = entries.iter().any(|e| e.2 && e.1 >= 1);
                (copies >= 2 || hemizygous).then_some((usize::try_from(s).ok()?, 1.0))
            })
            .collect()
    }

    /// Evaluates multi-annotation `STAAR-O` for `markers`.
    pub(super) fn staar_o(
        &self,
        markers: &[&Marker],
        marker_indices: &[Option<usize>],
        few_indices: &[usize],
        tracks: &[Vec<Option<f64>>],
    ) -> Option<f64> {
        if markers.is_empty() {
            return None;
        }
        let ones = vec![1.0_f64; markers.len()];
        let base = self.kernel(markers, &ones, false)?;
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
        evaluate_staar_o(&StaarInputs {
            scores: &base.scores,
            covariance: &base.covariance,
            frequencies: &freqs,
            marker_p: &marker_p,
            tracks: &aligned_tracks,
        })
        .p_staar_o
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
        self.null().add_relatives(&entries, &mut covariance);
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
