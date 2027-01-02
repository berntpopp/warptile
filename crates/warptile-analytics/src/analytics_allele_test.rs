//! One allele against every trait of a [`CaseControlModel`]: its counts, its dosages, and the choice
//! of the fitted covariates.

use std::borrow::Cow;

use crate::analytics::u64_to_f64;
use crate::analytics_batch::{Batch, Found};
use crate::analytics_case_control::{
    CaseControlCounts, CaseControlModel, CaseControlTest, FirthAccuracy, NullCache, Trait,
    TraitKind,
};
use crate::analytics_close::Close;
use crate::analytics_dosages::{Difference, DosageSummary, merge};
use crate::analytics_firth::Estimate;
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_null::Null;
use crate::analytics_planes::{Coded, Planes, commonest};
use crate::analytics_shared::{Fitted, by_block, project};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_spa::{SPA_Z_CUTOFF, logistic_spa, logistic_spa_shifted};
use crate::analytics_stats::{chi_square_1_tail, fisher_exact_two_sided};

/// Dosages of an allele for the subjects of a trait.
#[derive(Default)]
struct Dosage {
    common: f64,
    /// Subjects with another dosage than `common`, and the difference.
    others: Vec<(usize, f64)>,
    /// How many of `others` have a genotype. The rest, at the end, have the expected dosage.
    known: usize,
    /// Subjects whose dosage is not 0.
    carriers: u64,
}

impl Dosage {
    /// Of `n` subjects with a genotype, who have `an` alleles.
    fn summary(&self, n: u64, an: u64) -> DosageSummary {
        let (common, all) = (self.common, u64_to_f64(n));
        let (mut x, mut xx) = (all * common, all * common * common);
        for (_, more) in self.others.iter().take(self.known) {
            x += more;
            xx += more * 2.0_f64.mul_add(common, *more);
        }
        DosageSummary::new(n, an, x, xx)
    }
}

/// The same subjects often lack the next site as well if they are more than one of this many, as on chrY.
const SUBJECTS_PER_REPEATED: usize = 100;

/// A trait at a site: its counts and the fit without the subjects that lack a genotype.
struct Without<'a> {
    counts: CaseControlCounts,
    /// Those subjects, ascending.
    gone: Vec<u32>,
    /// `None` if nobody lacks one, or if the fit is not close to that of everybody.
    close: Option<Close<'a>>,
}

/// Products of a dosage with all traits that need no new fit, `None` if a list of carriers is faster.
fn project_together(
    traits: &[&Trait],
    without: &[Without<'_>],
    dosage: &Dosage,
) -> Vec<Option<Found>> {
    let can = |t: &Trait, without: &Without<'_>| {
        let is_fitted = without.gone.is_empty() || without.close.is_some();
        t.can_be_close() && t.null.fitted && is_fitted
    };
    let pairs = || traits.iter().zip(without);
    let subjects = traits.first().map_or(0, |t| t.y.len());
    let dosages = if pairs().any(|(t, without)| can(t, without)) {
        by_block(subjects, &dosage.others)
    } else {
        None
    };
    let Some(dosages) = dosages else {
        return traits.iter().map(|_| None).collect();
    };
    let fitted = pairs().filter(|(t, without)| can(t, without));
    let fitted = fitted.map(|(t, without)| Fitted {
        y: &t.y,
        null: &t.null,
        columns: &t.faster().views.columns,
        close: without.close.as_ref(),
    });
    let mut found = project(&dosages, &fitted.collect::<Vec<_>>()).into_iter();
    let out = pairs().map(|(t, without)| if can(t, without) { found.next() } else { None });
    out.collect()
}

impl CaseControlModel {
    /// The counts of each trait and its groups, without a test.
    pub(crate) fn count(&self, site: &SiteGenotypes) -> Vec<(GwasTraitResult, CaseControlCounts)> {
        let subjects = self.traits.first().map_or(0, |t| t.y.len());
        let planes = Planes::of(site, subjects);
        let count = |t: &Trait| {
            let (counts, _) = t.count(site, planes.as_ref());
            let (n, ac, an) = counts.both();
            let dosage = || t.dosage(site, planes.as_ref(), &counts, |_| 2);
            let result = GwasTraitResult {
                n,
                ac,
                an,
                dosage: site.has_dosages.then(|| dosage().summary(n, an)),
                ..GwasTraitResult::default()
            };
            (result, counts)
        };
        self.traits.iter().map(count).collect()
    }

    pub(crate) fn regress(
        &self,
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> u8,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        cache.resize(self.traits.len(), None);
        let subjects = self.traits.first().map_or(0, |t| t.y.len());
        let planes = Planes::of(site, subjects);
        let mut out = vec![None; self.traits.len()];
        let mut visit = |numbers: &[usize], batch: Option<&Batch>| {
            let first = self.traits.get(*numbers.first()?)?;
            let (first_counts, first_gone) = first.count(site, planes.as_ref());
            let dosage = first.dosage(site, planes.as_ref(), &first_counts, &copies);
            // The covariates of the batch are fitted with everybody.
            let complete = !site.absent.iter().any(|s| first.y(*s).is_some());
            let fitted: Vec<Option<&Trait>> =
                numbers.iter().map(|nth| self.traits.get(*nth)).collect();
            let traits: Vec<&Trait> = fitted.into_iter().collect::<Option<_>>()?;
            let mut first_counted = Some((first_counts, first_gone));
            let without: Vec<Without<'_>> = traits
                .iter()
                .map(|t| {
                    let (counts, mut gone) = first_counted
                        .take()
                        .unwrap_or_else(|| t.count(site, planes.as_ref()));
                    gone.sort_unstable();
                    gone.dedup();
                    let close = (!gone.is_empty()).then(|| t.close(&gone)).flatten();
                    Without {
                        counts,
                        gone,
                        close,
                    }
                })
                .collect();
            let found: Vec<Option<Found>> = if let Some(batch) = batch {
                let found = (complete && dosage.carriers > 0).then_some(batch);
                let found = found.and_then(|batch| batch.project(&dosage.others, dosage.known));
                found.into_iter().flatten().map(Some).collect()
            } else {
                project_together(&traits, &without, &dosage)
            };
            let mut found = found.into_iter();
            for ((&nth, t), without) in numbers.iter().zip(traits).zip(without) {
                let found = found.next().flatten();
                let cache = cache.get_mut(nth)?;
                let result = t.regress(
                    site,
                    without,
                    &dosage,
                    found,
                    cache,
                    (self.firth, self.firth_p_threshold),
                );
                *out.get_mut(nth)? = Some(result);
                // Every thread has a fit per trait here. That without a few subjects seldom serves again.
                let is_seldom = |(gone, _): &(Vec<u32>, _)| {
                    gone.len().saturating_mul(SUBJECTS_PER_REPEATED) < t.y.len()
                };
                if t.can_be_close() && cache.as_ref().is_some_and(is_seldom) {
                    *cache = None;
                }
            }
            Some(())
        };
        for batch in &self.batches {
            visit(&batch.traits, Some(batch));
        }
        for alike in &self.alike {
            visit(alike, None);
        }
        out.into_iter().map(Option::unwrap_or_default).unzip()
    }
}

impl Trait {
    /// Gives subjects without a genotype the expected dosage, as the difference to `common`.
    fn add_expected(
        &self,
        carriers: &mut Vec<(usize, f64)>,
        common: f64,
        site: &SiteGenotypes,
        counts: &CaseControlCounts,
        copies: impl Fn(u32) -> u8,
    ) {
        let (cases, controls) = (&counts.cases, &counts.controls);
        let more: f64 = self.differences(site).map(|d| d.more).sum();
        let frequency = (u64_to_f64(cases.ac.saturating_add(controls.ac)) + more)
            / u64_to_f64(cases.an.saturating_add(controls.an));
        let missing = site.missing.iter().filter(|s| self.y(**s).is_some());
        carriers.extend(missing.filter_map(|&s| {
            let expected = frequency * f64::from(copies(s));
            Some((usize::try_from(s).ok()?, expected - common))
        }));
    }

    /// The dosages of the subjects of this trait that are not whole copies.
    fn differences(&self, site: &SiteGenotypes) -> impl Iterator<Item = Difference> {
        let all = site.differences.iter().copied();
        all.filter(|d| self.y(d.subject).is_some())
    }

    /// Counts of subjects with and without a genotype, and the subjects for whom the covariates are
    /// fitted without.
    fn count_groups(&self, site: &SiteGenotypes) -> (CaseControlCounts, Vec<u32>) {
        let mut counts = CaseControlCounts::default();
        let (cases, controls) = (&mut counts.cases, &mut counts.controls);
        (cases.n, controls.n) = (self.cases, self.controls);
        let mut missing: Vec<u32> = Vec::new();
        for &subject in site.missing.iter().chain(&site.absent) {
            if let Some(y) = self.y(subject) {
                if self.relatives.is_none() {
                    missing.push(subject);
                }
                let group = if self.is_case(y) {
                    &mut *cases
                } else {
                    &mut *controls
                };
                group.n = group.n.saturating_sub(1);
            }
        }
        // A subject without a copy of the locus is left out but not a missing observation.
        for &subject in &site.missing {
            if let Some(y) = self.y(subject) {
                let group = if self.is_case(y) {
                    &mut *cases
                } else {
                    &mut *controls
                };
                group.missing = group.missing.saturating_add(1);
            }
        }
        (cases.an, controls.an) = (cases.n.saturating_mul(2), controls.n.saturating_mul(2));
        for &subject in &site.haploid {
            if let Some(y) = self.y(subject) {
                let group = if self.is_case(y) {
                    &mut *cases
                } else {
                    &mut *controls
                };
                group.an = group.an.saturating_sub(1);
            }
        }
        (counts, missing)
    }

    /// Counts of the allele in both groups, and the subjects for whom the covariates are fitted
    /// without.
    fn count(
        &self,
        site: &SiteGenotypes,
        planes: Option<&Planes>,
    ) -> (CaseControlCounts, Vec<u32>) {
        let (mut counts, missing) = self.count_groups(site);
        let (cases, controls) = (&mut counts.cases, &mut counts.controls);
        if let Some(planes) = planes {
            for (group, members) in [&mut *cases, &mut *controls].into_iter().zip(&self.groups) {
                let [one, two] = planes.carriers(members);
                group.ac = two.saturating_mul(2).saturating_add(one);
            }
        } else {
            for &(subject, dosage) in &site.carriers {
                if let Some(y) = self.y(subject) {
                    let group = if self.is_case(y) {
                        &mut *cases
                    } else {
                        &mut *controls
                    };
                    group.ac = group.ac.saturating_add(u64::from(dosage));
                }
            }
        }
        counts.missing_p = fisher_exact_two_sided(
            [counts.cases.missing, counts.cases.n],
            [counts.controls.missing, counts.controls.n],
        );
        (counts, missing)
    }

    /// The dosages of the subjects of this trait, which are the same for all traits with the same
    /// subjects.
    fn dosage(
        &self,
        site: &SiteGenotypes,
        planes: Option<&Planes>,
        counts: &CaseControlCounts,
        copies: impl Fn(u32) -> u8,
    ) -> Dosage {
        let mut out = Dosage::default();
        if let Some(planes) = planes {
            let [one, two] = planes.carriers(&self.everyone);
            out.carriers = one.saturating_add(two);
            let zero = counts.cases.n.saturating_add(counts.controls.n);
            out.common = commonest(zero.saturating_sub(out.carriers), one, two);
            out.others.extend(planes.others(&self.everyone, out.common));
        } else {
            for &(subject, dosage) in &site.carriers {
                if let (Some(_), Ok(s)) = (self.y(subject), usize::try_from(subject)) {
                    out.others.push((s, f64::from(dosage)));
                    out.carriers = out.carriers.saturating_add(1);
                }
            }
        }
        let more = merge(&mut out.others, self.differences(site), out.common);
        out.carriers = out.carriers.saturating_add_signed(more);
        out.known = out.others.len();
        if self.relatives.is_some() && out.carriers > 0 {
            self.add_expected(&mut out.others, out.common, site, counts, copies);
            let added = out.others.len().saturating_sub(out.known);
            let added = u64::try_from(added).unwrap_or(u64::MAX);
            out.carriers = out.carriers.saturating_add(added);
        }
        out
    }

    /// Counts and the product of the dosage with the trait, without a test.
    fn sums(
        &self,
        site: &SiteGenotypes,
        counts: &CaseControlCounts,
        dosage: &Dosage,
        found: Option<&Found>,
    ) -> GwasTraitResult {
        let gone = site.missing.iter().chain(&site.absent);
        let gone: f64 = gone.filter_map(|s| self.y(*s)).sum();
        let known = dosage.others.iter().take(dosage.known);
        let differences = found.map_or_else(
            || {
                let known = known.map(|(s, x)| self.y.get(*s).copied().unwrap_or(0.0) * x);
                known.sum()
            },
            |found| found.xty,
        );
        let (n, ac, an) = counts.both();
        GwasTraitResult {
            n,
            ac,
            an,
            dosage: site.has_dosages.then(|| dosage.summary(n, an)),
            xty: dosage.common.mul_add(self.y_sum - gone, differences),
            ..GwasTraitResult::default()
        }
    }

    /// Tests the trait. `found` are the products with the dosage if they are known.
    #[allow(clippy::too_many_lines)]
    fn regress(
        &self,
        site: &SiteGenotypes,
        without: Without<'_>,
        dosage: &Dosage,
        found: Option<Found>,
        cache: &mut Option<(Vec<u32>, Option<Null>)>,
        (firth, firth_p_threshold): (FirthAccuracy, f64),
    ) -> (GwasTraitResult, CaseControlCounts) {
        let Without {
            mut counts,
            gone: mut missing,
            close,
        } = without;
        let absent = site.absent.iter().filter(|s| self.y(**s).is_some());
        let mut result = self.sums(site, &counts, dosage, found.as_ref());
        if let Some(reason) = self.skip_reason {
            counts.skip_reason = Some(reason);
            return (result, counts);
        }
        let compared = self.kind == TraitKind::Quantitative || counts.controls.n > 0;
        if dosage.carriers == 0 || counts.cases.n == 0 || !compared {
            return (result, counts);
        }
        if self.relatives.is_some() {
            missing.extend(absent);
            missing.sort_unstable();
            missing.dedup();
        }
        let coded = Coded {
            common: dosage.common,
            others: Cow::Borrowed(&dosage.others),
        };
        let groups = [counts.cases.n, counts.controls.n];
        let use_spa = firth == FirthAccuracy::Spa && self.kind == TraitKind::CaseControl;
        let screened =
            if use_spa || firth == FirthAccuracy::Exact || self.kind == TraitKind::Quantitative {
                None
            } else {
                self.approximate(&coded, groups, &missing)
            };
        let mut finish = |test, estimate: &Estimate| {
            counts.test = test;
            result.beta = Some(estimate.beta);
            result.se = Some(estimate.se);
            result.t_stat = Some(estimate.z);
            result.p_value = Some(chi_square_1_tail(estimate.z * estimate.z));
        };
        if self.relatives.is_none()
            && let Some(screened) = screened
            && let Some(estimate) = self.settled(screened, None, &coded, None)
        {
            finish(CaseControlTest::ApproximateFirth, &estimate);
            return (result, counts);
        }
        let mut effort = self.effort(groups, dosage.carriers);
        effort.visit_all |= firth != FirthAccuracy::Fast;
        let mut projection = found.map(|found| found.projection);
        if use_spa {
            if let Some((test, estimate)) = self.regress_spa(
                &coded,
                &missing,
                close.as_ref(),
                effort,
                projection.take(),
                cache,
                firth_p_threshold,
            ) {
                finish(test, &estimate);
            } else if self.varies(&self.null, &coded) {
                counts.test = CaseControlTest::Failed;
            }
            return (result, counts);
        }
        if let Some(close) = &close
            && let Some((test, estimate)) =
                self.test_without(close, &missing, &coded, effort, projection.take())
        {
            finish(test, &estimate);
            return (result, counts);
        }
        let refit = |cache: &mut Option<(Vec<u32>, Option<Null>)>| {
            if cache.as_ref().is_none_or(|(key, _)| *key != missing) {
                *cache = Some((missing.clone(), self.null_without(&missing)));
            }
        };
        if !missing.is_empty() {
            let found = || {
                refit(cache);
                let null = cache.as_ref()?.1.as_ref().filter(|null| null.fitted)?;
                null.project(&coded.others, &self.rows)
            };
            if let Some((test, estimate)) = self.test_apart(&missing, &coded, effort, found) {
                finish(test, &estimate);
                return (result, counts);
            }
        }
        let null = if missing.is_empty() {
            Some(&self.null)
        } else {
            refit(cache);
            cache.as_ref().and_then(|(_, null)| null.as_ref())
        };
        self.finish_on_null(
            null,
            &coded,
            effort,
            projection,
            screened,
            &mut result,
            &mut counts,
        );
        (result, counts)
    }

    /// Evaluates the quantitative slope or case-control Firth test on a resolved null model.
    #[allow(clippy::too_many_arguments)]
    fn finish_on_null(
        &self,
        null: Option<&Null>,
        coded: &Coded<'_>,
        effort: crate::analytics_case_control::Effort,
        projection: Option<crate::analytics_projection::Projection>,
        screened: Option<Estimate>,
        result: &mut GwasTraitResult,
        counts: &mut CaseControlCounts,
    ) {
        if self.kind == TraitKind::Quantitative {
            if let Some(slope) = null.and_then(|null| self.slope(null, coded, projection)) {
                (result.beta, result.se) = (Some(slope.beta), Some(slope.se));
                (result.t_stat, result.p_value) = (Some(slope.t), Some(slope.p));
            }
            return;
        }
        let Some(null) = null else {
            return;
        };
        let mut apply = |test, estimate: &Estimate| {
            counts.test = test;
            result.beta = Some(estimate.beta);
            result.se = Some(estimate.se);
            result.t_stat = Some(estimate.z);
            result.p_value = Some(chi_square_1_tail(estimate.z * estimate.z));
        };
        if self.relatives.is_some()
            && let Some(screened) = screened
            && let Some(estimate) = self.settled(screened, Some(null), coded, projection.as_ref())
        {
            apply(CaseControlTest::ApproximateFirth, &estimate);
            return;
        }
        if let Some((test, estimate)) = self.test(null, coded, effort, projection) {
            apply(test, &estimate);
        } else if self.varies(null, coded) {
            counts.test = CaseControlTest::Failed;
        }
    }

    /// Whether there is something to test: the covariates do not explain the dosage.
    fn varies(&self, null: &Null, dosage: &Coded<'_>) -> bool {
        let found = null.project(&dosage.others, &self.rows);
        found.is_some_and(|found| found.variance().is_some())
    }

    /// 3-tier Score (`|Z| <= 2`) -> partial-CGF `SPA` (`P_SPA >= firth_p_threshold`) -> exact
    /// Firth (`P_SPA < firth_p_threshold`) for unbalanced binary GWAS/PheWAS (`#26`).
    #[allow(clippy::too_many_arguments)]
    fn regress_spa(
        &self,
        coded: &Coded<'_>,
        missing: &[u32],
        close: Option<&Close<'_>>,
        effort: crate::analytics_case_control::Effort,
        projection: Option<crate::analytics_projection::Projection>,
        cache: &mut Option<(Vec<u32>, Option<Null>)>,
        firth_p_threshold: f64,
    ) -> Option<(CaseControlTest, Estimate)> {
        let exact_effort = crate::analytics_case_control::Effort {
            always_firth: true,
            visit_all: effort.visit_all,
        };
        // Fast Woodbury `Close` path: evaluate `O(k)` SPA directly using `close.lower` and
        // `close.step` without allocating or IRLS-refitting `null_without(missing)` (`#79`).
        if !missing.is_empty()
            && self.relatives.is_none()
            && self.null.fitted
            && let Some(close) = close
        {
            let found = projection.or_else(|| close.project(&self.y, &coded.others))?;
            let variance = found.variance()?;
            let spa = logistic_spa_shifted(
                &self.null,
                &self.rows,
                &coded.others,
                found.score,
                variance,
                &found.explained,
                SPA_Z_CUTOFF,
                Some((&close.lower, &close.step)),
            )?;
            if !spa.used_spa {
                return Some((CaseControlTest::Score, spa.estimate));
            }
            if spa.p_value >= firth_p_threshold {
                return Some((CaseControlTest::Spa, spa.estimate));
            }
            if let Some(hit) = self.test_without(close, missing, coded, exact_effort, Some(found)) {
                return Some(hit);
            }
            if cache.as_ref().is_none_or(|(key, _)| key != missing) {
                *cache = Some((missing.to_vec(), self.null_without(missing)));
            }
            if let Some(null) = cache.as_ref().and_then(|(_, n)| n.as_ref())
                && let Some(hit) = self.test(null, coded, exact_effort, None)
            {
                return Some(hit);
            }
            // Fall back to the valid SPA estimate if exact Firth escalation did not converge (#67.3).
            return Some((CaseControlTest::Spa, spa.estimate));
        }
        let null = if missing.is_empty() {
            &self.null
        } else {
            if cache.as_ref().is_none_or(|(key, _)| key != missing) {
                *cache = Some((missing.to_vec(), self.null_without(missing)));
            }
            cache.as_ref()?.1.as_ref()?
        };
        // Unfitted null models (complete separation in covariates) must go through full Firth
        // rather than SPA on non-converged residuals (#35 Part A M2).
        if !null.fitted {
            return self.test(null, coded, effort, None);
        }
        let found = projection.or_else(|| null.project(&coded.others, &self.rows))?;
        let variance = found.variance()?;
        let spa = logistic_spa(
            null,
            &self.rows,
            &coded.others,
            found.score,
            variance,
            &found.explained,
            SPA_Z_CUTOFF,
        )?;
        if !spa.used_spa {
            return Some((CaseControlTest::Score, spa.estimate));
        }
        if spa.p_value >= firth_p_threshold {
            return Some((CaseControlTest::Spa, spa.estimate));
        }
        // Significant hit (`P_SPA < firth_p_threshold`): escalate to exact Firth for unbiased
        // BETA/SE/P, falling back to the valid SPA estimate if Firth fails to converge (#67.3).
        self.test(null, coded, exact_effort, Some(found))
            .or(Some((CaseControlTest::Spa, spa.estimate)))
    }
}

#[cfg(test)]
#[path = "analytics_allele_test_tests.rs"]
mod tests;
