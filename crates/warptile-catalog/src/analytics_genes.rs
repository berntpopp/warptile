//! Tests of all rare alleles of a gene together: a burden test, SKAT and ACAT-V, and their
//! combination.
//!
//! - **Burden**: the largest dosage over the alleles is tested like the dosage of one allele. It has
//!   power if most alleles act in the same direction, and it gives an effect size.
//! - **SKAT** (Wu et al. 2011): the weighted sum of squared scores. It allows opposite effects.
//! - **ACAT-V** (Liu et al. 2019): combines the p-values of the alleles. It has power if few of them
//!   matter.
//!
//! Alleles with few copies are collapsed into one marker for SKAT and ACAT-V, as in SAIGE-GENE+
//! (Zhou et al. 2022), because their scores are far from normal. For case-control traits the
//! variance of each marker is that implied by Firth's test (as SPA does in Zhao et al. 2020), and the
//! null distribution of SKAT has the variance that follows from the kurtosis of the trait, as in Lee
//! et al. (2012). Without this, few cases make rejections several times too frequent. All work is in
//! proportion to the carriers.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};
use warptile_core::{AlleleUid, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId};

use crate::analytics::u64_to_f64;
use crate::analytics_case_control::{CaseControlTest, Trait, TraitKind, fit_traits};
use crate::analytics_covariates::GwasCovariates;
use crate::analytics_linalg::{MAX_INFLATION, dot, solve_lower};
use crate::analytics_null::{Null, taking_part};
use crate::analytics_quadratic::{mixture_tail, symmetric_eigenvalues};
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, expected_copies, for_each_site};
use crate::analytics_stats::{chi_square_1_tail, slope_of};
use crate::engine::WarptileEngine;
use crate::query_window::RegionRequest;

/// Settings of the gene tests.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct GeneTestOptions {
    /// Alleles with at most this many copies are collapsed into one marker for SKAT and ACAT-V.
    pub collapse_copies: u64,
    /// Markers are weighted by the Beta density with these parameters at their frequency. The
    /// default gives rarer alleles more weight; `[1, 1]` weights all alike.
    pub weights: [f64; 2],
    /// Smallest part of the subjects, for case-control traits of each group, with a genotype.
    pub min_call_rate: f64,
    /// Largest difference of that part between cases and controls.
    pub max_call_rate_difference: f64,
    /// Corrects for the distribution of traits that are far from normal, such as those with few
    /// cases.
    pub calibrate: bool,
}

impl Default for GeneTestOptions {
    fn default() -> Self {
        Self {
            collapse_copies: 10,
            weights: [1.0, 25.0],
            min_call_rate: 0.9,
            max_call_rate_difference: 1.0,
            calibrate: true,
        }
    }
}

/// Subjects, traits and covariates of gene tests.
pub struct GenePlan {
    pub(crate) index: SubjectIndex,
    modality: Option<ModalitySlot>,
    traits: Vec<Trait>,
    /// Per trait, the covariates left out because all its subjects share one value.
    pub constant_covariates: Vec<Vec<String>>,
}

/// Genotypes of an allele, to be tested with others.
#[derive(Debug, Clone)]
pub struct GeneAllele {
    /// Zero-based position.
    pub pos_0based: u32,
    /// Identifier.
    pub allele_uid: AlleleUid,
    carriers: Vec<(u32, u8)>,
    /// Subjects without a genotype and the copies of the locus they have.
    missing: Vec<(u32, u8)>,
    absent: Vec<u32>,
    haploid: Vec<u32>,
}

/// Subjects of one group and those who carry any allele of the set.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct GeneGroup {
    /// Subjects in the test.
    pub n: u64,
    /// Subjects with at least one of the alleles.
    pub carriers: u64,
}

/// Result for one set of alleles and one trait. A p-value is `None` if there is nothing to test.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct GeneTest {
    /// Alleles in the test.
    pub alleles: u64,
    /// Those among them collapsed into one marker.
    pub collapsed: u64,
    /// Alleles left out because of missing genotypes.
    pub low_call_rate: u64,
    /// Cases, or all subjects for a quantitative trait.
    pub cases: GeneGroup,
    /// Controls; empty for a quantitative trait.
    pub controls: GeneGroup,
    /// Effect of the burden, a log odds ratio for case-control traits.
    pub beta: Option<f64>,
    /// Standard error of `beta`.
    pub se: Option<f64>,
    /// Burden test.
    pub p_burden: Option<f64>,
    /// Sequence kernel association test.
    pub p_skat: Option<f64>,
    /// Aggregated Cauchy association test over the markers.
    pub p_acatv: Option<f64>,
    /// Cauchy combination of the three.
    pub p: Option<f64>,
}

/// One column of the genotype matrix, tested alone.
struct Marker {
    /// Subject and dosage, ascending.
    entries: Vec<(usize, f64)>,
    frequency: f64,
    score: f64,
    /// The part of its variance that the covariates explain is the square of this vector.
    explained: Vec<f64>,
    p: f64,
    /// Effect and standard error.
    effect: (f64, f64),
    /// Variance under which the score has the p-value of Firth's test, relative to its own.
    correction: f64,
}

/// An allele within one trait.
struct Usable<'a> {
    allele: &'a GeneAllele,
    frequency: f64,
    copies: u64,
}

impl WarptileEngine {
    /// Prepares gene tests. Arguments are those of [`Self::gwas_plan`].
    ///
    /// # Errors
    /// Same as [`Self::gwas_plan`] and [`Self::case_control_plan`].
    pub fn gene_plan(
        &self,
        kind: TraitKind,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        modality: Option<ModalitySlot>,
    ) -> Result<GenePlan, CoreError> {
        let index = SubjectIndex::live(self, modality)?;
        let (traits, constant_covariates) =
            fit_traits(kind, phenotypes, covariates, index.subjects.len())?;
        Ok(GenePlan {
            index,
            modality,
            traits,
            constant_covariates,
        })
    }

    /// Reads the genotypes of `alleles` in one window, ascending by position and allele. Alleles
    /// that nobody carries are left out.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn gene_alleles(
        &self,
        plan: &GenePlan,
        window: WindowId,
        alleles: &BTreeSet<AlleleUid>,
    ) -> Result<Vec<GeneAllele>, CoreError> {
        let mut out = Vec::new();
        if alleles.is_empty() {
            return Ok(out);
        }
        let request = RegionRequest {
            contig: window.contig,
            range: 0..u32::MAX,
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: plan.modality,
            alleles: Some(alleles),
        };
        let ctx = self.query_context();
        self.leaving_tile_cache(window, || {
            for_each_site(ctx, &plan.index, window, &request, |site| {
                let copies = |subject: u32| {
                    let id = plan.index.subjects.get(usize::try_from(subject).ok()?)?;
                    Some((subject, expected_copies(ctx, window, site.pos, *id)))
                };
                out.extend(GeneAllele::new(site, copies));
                Ok(())
            })
        })?;
        Ok(out)
    }
}

impl GeneAllele {
    fn new(site: &SiteGenotypes, copies: impl Fn(u32) -> Option<(u32, u8)>) -> Option<Self> {
        let allele_uid = site.uid.filter(|_| !site.carriers.is_empty())?;
        let mut carriers = site.carriers.clone();
        carriers.sort_unstable();
        let mut absent = site.absent.clone();
        absent.sort_unstable();
        let missing = site.missing.iter().filter_map(|&s| copies(s));
        Some(Self {
            pos_0based: site.pos,
            allele_uid,
            carriers,
            missing: missing.collect(),
            absent,
            haploid: site.haploid.clone(),
        })
    }

    /// Frequency among all subjects of the plan with a genotype.
    #[must_use]
    pub fn frequency(&self, plan: &GenePlan) -> f64 {
        let without = self.missing.len().saturating_add(self.absent.len());
        let called = plan.index.subjects.len().saturating_sub(without);
        let number = called.saturating_mul(2).saturating_sub(self.haploid.len());
        let copies: u64 = self.carriers.iter().map(|c| u64::from(c.1)).sum();
        u64_to_f64(copies) / u64_to_f64(u64::try_from(number).unwrap_or(u64::MAX)).max(1.0)
    }
}

/// Null models of one trait, kept between the sets of a gene.
pub(crate) struct Fitted<'a> {
    of: &'a Trait,
    refitted: Option<Null>,
    excluded: Vec<u32>,
    groups: [u64; 2],
    /// Residual variance, 1 for case-control traits.
    dispersion: f64,
    /// Excess kurtosis of the residuals of a quantitative trait.
    kurtosis: f64,
}

impl GenePlan {
    /// Number of traits.
    #[must_use]
    pub fn n_traits(&self) -> usize {
        self.traits.len()
    }

    /// Tests the alleles of `sets`, indices into `alleles`, with the trait at index `of`. The sets
    /// belong to one gene.
    ///
    /// Missing genotypes get the expected dosage. Subjects that have no copy of the locus at one of
    /// the alleles are left out.
    #[must_use]
    pub fn test_sets(
        &self,
        of: usize,
        alleles: &[&GeneAllele],
        sets: &[Vec<usize>],
        options: &GeneTestOptions,
    ) -> Vec<GeneTest> {
        let Some(fitted) = self.traits.get(of).and_then(|t| Fitted::new(t, alleles)) else {
            return vec![GeneTest::default(); sets.len()];
        };
        let usable: Vec<Result<Usable<'_>, bool>> = alleles
            .iter()
            .map(|allele| fitted.usable(allele, options))
            .collect();
        // Sets share alleles, and each is tested alone only once.
        let used: BTreeSet<usize> = sets.iter().flatten().copied().collect();
        let single: Vec<Option<Marker>> = usable
            .iter()
            .enumerate()
            .map(|(i, u)| {
                let u = u.as_ref().ok().filter(|_| used.contains(&i))?;
                if u.copies <= options.collapse_copies {
                    return None;
                }
                fitted.marker(combine(&fitted, &[u]), u.frequency, options.calibrate)
            })
            .collect();
        let sets = sets.iter();
        let test = |set: &Vec<usize>| fitted.test_set(set, &usable, &single, options);
        sets.map(test).collect()
    }
}

/// Dosages of a set: the largest per subject. A subject without any copy who lacks genotypes gets the
/// expected number of copies at these.
fn combine(fitted: &Fitted<'_>, alleles: &[&Usable<'_>]) -> Vec<(usize, f64)> {
    let mut all: Vec<(u32, u8, f64)> = Vec::new();
    for u in alleles {
        all.extend(u.allele.carriers.iter().map(|&(s, d)| (s, d, 0.0)));
        let missing = u.allele.missing.iter();
        all.extend(missing.map(|&(s, copies)| (s, 0, u.frequency * f64::from(copies))));
    }
    all.sort_unstable_by_key(|entry| entry.0);
    let subjects = all.chunk_by(|a, b| a.0 == b.0);
    let entries = subjects.filter_map(|entries| {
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
    });
    entries.collect()
}

impl<'a> Fitted<'a> {
    fn new(of: &'a Trait, alleles: &[&GeneAllele]) -> Option<Self> {
        let mut excluded: Vec<u32> = Vec::new();
        for allele in alleles {
            excluded.extend(allele.absent.iter().filter(|s| of.y(**s).is_some()));
        }
        excluded.sort_unstable();
        excluded.dedup();
        let refitted = if excluded.is_empty() {
            None
        } else {
            let part = taking_part(&of.y, &excluded);
            let start = &of.null.coefficients;
            Some(match of.kind {
                TraitKind::CaseControl => Null::fit(&of.y, &of.rows, start, &part)
                    .or_else(|| Null::unfitted(&of.y, &of.rows, start, &part))?,
                TraitKind::Quantitative => Null::linear(&of.y, &of.rows, of.width, &part)?,
            })
        };
        let mut out = Self {
            of,
            refitted,
            excluded,
            groups: [0; 2],
            dispersion: 1.0,
            kurtosis: 0.0,
        };
        let everyone = 0..u32::try_from(of.y.len()).ok()?;
        let mut groups = [0_u64; 2];
        for group in everyone.filter_map(|s| out.group(s)) {
            if let Some(n) = groups.get_mut(group) {
                *n = n.saturating_add(1);
            }
        }
        out.groups = groups;
        if of.kind == TraitKind::Quantitative {
            let squares = dot(&out.null().residual, &out.null().residual);
            out.dispersion = squares / out.freedom(0)?;
            let fourth: f64 = out.null().residual.iter().map(|r| r.powi(4)).sum();
            let n = u64_to_f64(out.groups.iter().sum());
            out.kurtosis = n * fourth / (squares * squares) - 3.0;
        }
        Some(out)
    }

    fn null(&self) -> &Null {
        self.refitted.as_ref().unwrap_or(&self.of.null)
    }

    /// Residual degrees of freedom with `more` predictors than the covariates.
    fn freedom(&self, more: u64) -> Option<f64> {
        let used = u64::try_from(self.of.width).ok()?.saturating_add(more);
        let left = self.groups.iter().sum::<u64>().checked_sub(used)?;
        (left > 0).then(|| u64_to_f64(left))
    }

    /// 0 for cases and all subjects of a quantitative trait, 1 for controls, `None` for subjects
    /// that do not take part.
    fn group(&self, subject: u32) -> Option<usize> {
        let y = self.of.y(subject)?;
        if self.excluded.binary_search(&subject).is_ok() {
            return None;
        }
        Some(usize::from(
            self.of.kind == TraitKind::CaseControl && y < 0.5,
        ))
    }

    /// `Err(true)` if too many genotypes are missing, `Err(false)` if nobody carries the allele.
    fn usable<'b>(
        &self,
        allele: &'b GeneAllele,
        options: &GeneTestOptions,
    ) -> Result<Usable<'b>, bool> {
        let carriers = allele.carriers.iter();
        let carriers = carriers.filter(|c| self.group(c.0).is_some());
        let copies: u64 = carriers.map(|c| u64::from(c.1)).sum();
        if copies == 0 {
            return Err(false);
        }
        let mut called = self.groups;
        for group in allele.missing.iter().filter_map(|m| self.group(m.0)) {
            if let Some(n) = called.get_mut(group) {
                *n = n.saturating_sub(1);
            }
        }
        if !options.accepts(called, self.groups) {
            return Err(true);
        }
        let haploid = allele.haploid.iter();
        let haploid = haploid.filter(|s| self.group(**s).is_some()).count();
        let haploid = u64::try_from(haploid).unwrap_or(u64::MAX);
        let number = called.iter().sum::<u64>().saturating_mul(2);
        let number = number.saturating_sub(haploid);
        Ok(Usable {
            allele,
            frequency: u64_to_f64(copies) / u64_to_f64(number.max(1)),
            copies,
        })
    }

    /// Tests one column. `None` if it is constant or explained by the covariates.
    fn marker(&self, entries: Vec<(usize, f64)>, frequency: f64, firth: bool) -> Option<Marker> {
        let null = self.null();
        let (mut score, mut total) = (0.0, 0.0);
        let mut along = vec![0.0; self.of.width];
        for &(s, dosage) in &entries {
            let weighted = null.weight.get(s)? * dosage;
            score += null.residual.get(s)? * dosage;
            total += weighted * dosage;
            for (sum, x) in along.iter_mut().zip(self.of.row(s)) {
                *sum += weighted * x;
            }
        }
        let explained = solve_lower(&null.lower, &along);
        let variance = total - dot(&explained, &explained);
        let first = explained.first().copied().unwrap_or(0.0);
        let centred = total - first * first;
        if variance.is_nan() || variance <= 1e-9 * total || variance * MAX_INFLATION < centred {
            return None;
        }
        let mut out = Marker {
            frequency,
            score,
            explained,
            p: chi_square_1_tail(score * score / variance),
            effect: (score / variance, variance.sqrt().recip()),
            correction: 1.0,
            entries,
        };
        match self.of.kind {
            TraitKind::Quantitative => {
                let left = dot(&null.residual, &null.residual);
                let slope = slope_of(variance, score, left, self.freedom(1)?);
                (out.p, out.effect) = (slope.p, (slope.beta, slope.se));
            }
            TraitKind::CaseControl if firth => {
                let effort = self.of.effort(self.groups, out.entries.len());
                let (test, estimate) = self.of.test(null, &out.entries, effort)?;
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

    fn test_set(
        &self,
        set: &[usize],
        usable: &[Result<Usable<'_>, bool>],
        single: &[Option<Marker>],
        options: &GeneTestOptions,
    ) -> GeneTest {
        let [cases, controls] = self.groups;
        let mut out = GeneTest::default();
        (out.cases.n, out.controls.n) = (cases, controls);
        let (mut all, mut few, mut markers) = (Vec::new(), Vec::new(), Vec::new());
        for &i in set {
            match usable.get(i) {
                Some(Ok(u)) => {
                    all.push(u);
                    if u.copies <= options.collapse_copies {
                        few.push(u);
                    } else {
                        markers.extend(single.get(i).and_then(Option::as_ref));
                    }
                }
                Some(Err(true)) => out.low_call_rate = out.low_call_rate.saturating_add(1),
                _ => {}
            }
        }
        out.alleles = u64::try_from(all.len()).unwrap_or(u64::MAX);
        out.collapsed = u64::try_from(few.len()).unwrap_or(u64::MAX);
        if all.is_empty() {
            return out;
        }
        let mut carriers: Vec<u32> = Vec::new();
        for u in &all {
            carriers.extend(u.allele.carriers.iter().map(|c| c.0));
        }
        carriers.sort_unstable();
        carriers.dedup();
        for group in carriers.iter().filter_map(|&s| self.group(s)) {
            let group = if group == 0 {
                &mut out.cases
            } else {
                &mut out.controls
            };
            group.carriers = group.carriers.saturating_add(1);
        }
        let frequency = |entries: &[(usize, f64)]| {
            let copies: f64 = entries.iter().map(|e| e.1).sum();
            copies / (2.0 * u64_to_f64(cases.saturating_add(controls)))
        };
        let entries = combine(self, &all);
        let f = frequency(&entries);
        let burden = self.marker(entries, f, options.calibrate);
        let collapsed = if few.is_empty() {
            None
        } else {
            let entries = combine(self, &few);
            let f = frequency(&entries);
            self.marker(entries, f, options.calibrate)
        };
        markers.extend(&collapsed);
        if let Some(burden) = &burden {
            (out.beta, out.se) = (Some(burden.effect.0), Some(burden.effect.1));
            out.p_burden = Some(burden.p);
        }
        let weights: Vec<f64> = markers
            .iter()
            .map(|m| beta_density(m.frequency.min(1.0 - m.frequency), options.weights))
            .collect();
        out.p_skat = self.skat(&markers, &weights, options.calibrate);
        let single = markers.iter().zip(&weights).map(|(m, w)| {
            let f = m.frequency;
            (m.p, w * w * f * (1.0 - f))
        });
        out.p_acatv = cauchy_combination(single);
        let three = [out.p_burden, out.p_skat, out.p_acatv];
        out.p = cauchy_combination(three.into_iter().flatten().map(|p| (p, 1.0)));
        out
    }

    fn skat(&self, markers: &[&Marker], weights: &[f64], calibrate: bool) -> Option<f64> {
        if let ([marker], TraitKind::CaseControl) = (markers, self.of.kind) {
            return Some(marker.p);
        }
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
        // Variance of the statistic beyond that of normal scores: the fourth cumulant of each
        // residual times the square of its coefficient.
        let mut excess = 0.0;
        for subject in entries.chunk_by(|a, b| a.0 == b.0) {
            let weight = *self.null().weight.get(subject.first()?.0)?;
            let coefficient: f64 = subject.iter().map(|e| e.2 * e.2).sum();
            let cumulant = match self.of.kind {
                TraitKind::CaseControl => weight * 6.0_f64.mul_add(-weight, 1.0),
                TraitKind::Quantitative => self.kurtosis,
            };
            excess += cumulant * coefficient * coefficient;
            for (i, (_, column, a)) in subject.iter().enumerate() {
                let line = covariance.get_mut(*column)?;
                for (_, other, b) in subject.iter().take(i.saturating_add(1)) {
                    *line.get_mut(*other)? += weight * a * b;
                }
            }
        }
        let scores = markers.iter().zip(weights).map(|(m, w)| w * m.score);
        let statistic = scores.map(|s| s * s).sum::<f64>() / self.dispersion;
        let eigenvalues = symmetric_eigenvalues(covariance)?;
        if !calibrate || excess <= 0.0 {
            return mixture_tail(&eigenvalues, 1.0, statistic);
        }
        // Fewer degrees of freedom at the same mean raise the variance to the right value.
        let variance = 2.0 * dot(&eigenvalues, &eigenvalues);
        let ratio = 1.0 + excess / variance;
        let eigenvalues: Vec<f64> = eigenvalues.iter().map(|l| l * ratio).collect();
        mixture_tail(&eigenvalues, ratio.recip(), statistic)
    }
}

/// Beta density at `x` up to a constant, which no test depends on.
fn beta_density(x: f64, [a, b]: [f64; 2]) -> f64 {
    x.powf(a - 1.0) * (1.0 - x).powf(b - 1.0)
}

/// Combines p-values of any dependence by the Cauchy distribution (Liu and Xie 2020). Pairs are
/// p-values and weights. `None` without a p-value that has weight.
///
/// P-values near 1 would cancel small ones. They are common for rare alleles, whose tests are
/// discrete, so that those above 0.99 count as 0.99 (truncated Cauchy, Fang et al. 2023).
#[must_use]
pub fn cauchy_combination(pairs: impl IntoIterator<Item = (f64, f64)>) -> Option<f64> {
    let (mut sum, mut total) = (0.0, 0.0);
    let mut only = None;
    for (count, (p, weight)) in pairs.into_iter().filter(|(_, w)| *w > 0.0).enumerate() {
        only = (count == 0).then_some(p);
        total += weight;
        // Near 0 the tangent is 1 / (pi p), where the subtraction from 1/2 would lose p.
        let p = p.clamp(f64::MIN_POSITIVE, 0.99);
        sum += weight / (std::f64::consts::PI * p).tan();
    }
    if only.is_some() {
        return only;
    }
    let mean = sum / total;
    if mean.is_nan() {
        return None;
    }
    let tail = mean.abs().recip().atan() / std::f64::consts::PI;
    Some(if mean > 0.0 { tail } else { 1.0 - tail })
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::cast_sign_loss,
    clippy::float_cmp
)]
#[path = "analytics_genes_tests.rs"]
mod tests;
