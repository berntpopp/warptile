//! One allele against every trait of a [`CaseControlModel`]: its counts, its dosages, and the choice
//! of the fitted covariates.

use std::borrow::Cow;

use crate::analytics::u64_to_f64;
use crate::analytics_batch::{Batch, Found};
use crate::analytics_case_control::{
    CaseControlCounts, CaseControlModel, CaseControlTest, NullCache, Trait, TraitKind,
};
use crate::analytics_close::Close;
use crate::analytics_firth::Estimate;
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_null::Null;
use crate::analytics_planes::{Coded, Planes, commonest};
use crate::analytics_shared::{Fitted, by_block, project};
use crate::analytics_sites::SiteGenotypes;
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
            let (counts, _) = first.count(site, planes.as_ref());
            let dosage = first.dosage(site, planes.as_ref(), &counts, &copies);
            // The covariates of the batch are fitted with everybody.
            let complete = !site.absent.iter().any(|s| first.y(*s).is_some());
            let fitted: Vec<Option<&Trait>> =
                numbers.iter().map(|nth| self.traits.get(*nth)).collect();
            let traits: Vec<&Trait> = fitted.into_iter().collect::<Option<_>>()?;
            let without: Vec<Without<'_>> = traits
                .iter()
                .map(|t| {
                    let (counts, mut gone) = t.count(site, planes.as_ref());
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
                let result = t.regress(site, without, &dosage, found, cache, self.exact);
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
        let frequency = u64_to_f64(cases.ac.saturating_add(controls.ac))
            / u64_to_f64(cases.an.saturating_add(controls.an));
        let missing = site.missing.iter().filter(|s| self.y(**s).is_some());
        carriers.extend(missing.filter_map(|&s| {
            let expected = frequency * f64::from(copies(s));
            Some((usize::try_from(s).ok()?, expected - common))
        }));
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
        GwasTraitResult {
            n: counts.cases.n.saturating_add(counts.controls.n),
            ac: counts.cases.ac.saturating_add(counts.controls.ac),
            an: counts.cases.an.saturating_add(counts.controls.an),
            xty: dosage.common.mul_add(self.y_sum - gone, differences),
            ..GwasTraitResult::default()
        }
    }

    /// Tests the trait. `found` are the products with the dosage if they are known.
    fn regress(
        &self,
        site: &SiteGenotypes,
        without: Without<'_>,
        dosage: &Dosage,
        found: Option<Found>,
        cache: &mut Option<(Vec<u32>, Option<Null>)>,
        exact: bool,
    ) -> (GwasTraitResult, CaseControlCounts) {
        let Without {
            mut counts,
            gone: mut missing,
            close,
        } = without;
        let absent = site.absent.iter().filter(|s| self.y(**s).is_some());
        let mut result = self.sums(site, &counts, dosage, found.as_ref());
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
        let screened = if exact || self.kind == TraitKind::Quantitative {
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
        // Without relatives, this saves the fit of the covariates without some subjects.
        if self.relatives.is_none()
            && let Some(screened) = screened
            && let Some(estimate) = self.settled(screened, None, &coded, None)
        {
            finish(CaseControlTest::ApproximateFirth, &estimate);
            return (result, counts);
        }
        let effort = self.effort(groups, dosage.carriers);
        let mut projection = found.map(|found| found.projection);
        if let Some(close) = &close {
            let found = projection.take();
            let tested = self.test_without(close, &missing, &coded, effort, found);
            if let Some((test, estimate)) = tested {
                finish(test, &estimate);
                return (result, counts);
            }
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
        if self.kind == TraitKind::Quantitative {
            if let Some(slope) = null.and_then(|null| self.slope(null, &coded, projection)) {
                (result.beta, result.se) = (Some(slope.beta), Some(slope.se));
                (result.t_stat, result.p_value) = (Some(slope.t), Some(slope.p));
            }
            return (result, counts);
        }
        let Some(null) = null else {
            return (result, counts);
        };
        if self.relatives.is_some()
            && let Some(screened) = screened
            && let Some(estimate) = self.settled(screened, Some(null), &coded, projection.as_ref())
        {
            finish(CaseControlTest::ApproximateFirth, &estimate);
            return (result, counts);
        }
        if let Some((test, estimate)) = self.test(null, &coded, effort, projection) {
            finish(test, &estimate);
        }
        (result, counts)
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;
    use crate::analytics_covariates::GwasCovariates;
    use crate::analytics_relatives::Relatives;

    const SUBJECTS: u32 = 240;
    /// Enough for the faster tests of traits without relatives.
    const MANY: u32 = 6_400;

    /// A number between 0 and 1 without a pattern.
    fn noise(seed: u32) -> f64 {
        ((f64::from(seed) * 12.9898).sin() * 43_758.545)
            .fract()
            .abs()
    }

    fn model(kind: TraitKind, n: u32) -> CaseControlModel {
        model_with(kind, n, false)
    }

    /// `own`: whether each trait has a covariate of its own, like the prediction of `--loco`.
    fn model_with(kind: TraitKind, n: u32, own: bool) -> CaseControlModel {
        let value = |t: u32, s: u32| {
            // Families of three share a part of the trait.
            let value = noise(1_000 * t + s) + noise(7_777 + 100 * t + s / 3);
            // The last trait has other subjects.
            let is_left_out = s % 11 == 4 || (t == 4 && s.is_multiple_of(7));
            let value = match kind {
                TraitKind::Quantitative => value,
                TraitKind::CaseControl => {
                    let few: f64 = if n == SUBJECTS { 0.0 } else { 0.17 };
                    f64::from(u8::from(value > few.mul_add(f64::from(t), 1.1)))
                }
            };
            (!is_left_out).then_some(value)
        };
        let phenotypes: Vec<Vec<Option<f64>>> = (0..5)
            .map(|t| (0..n).map(|s| value(t, s)).collect())
            .collect();
        // One who often lacks a genotype has much influence on the covariates' effects.
        let age = |s: u32| {
            if n == MANY && s == 5 {
                12.0
            } else {
                noise(90_000 + s)
            }
        };
        let covariates = GwasCovariates {
            names: vec!["age".to_owned(), "sex".to_owned()],
            columns: vec![
                (0..n).map(|s| Some(age(s))).collect(),
                (0..n).map(|s| Some(f64::from(s % 2))).collect(),
            ],
        };
        let subjects = usize::try_from(n).unwrap();
        // Half of the families are known to be related.
        let families = (0..n / 6).map(|f| 3 * f);
        let pairs: Vec<(u32, u32, f64)> = families
            .flat_map(|f| [(f, f + 1, 0.25), (f + 1, f + 2, 0.125), (f, f + 2, 0.25)])
            .collect();
        let relatives = Relatives::new(&pairs, subjects).unwrap();
        let own: Vec<Vec<Option<f64>>> = (0..if own { 5 } else { 0 })
            .map(|t| (0..n).map(|s| Some(noise(40_000 * t + s))).collect())
            .collect();
        let mut model =
            CaseControlModel::new(kind, &phenotypes, Some(&covariates), &own, subjects).unwrap();
        if n == SUBJECTS {
            model.correct_for(&relatives).unwrap();
        }
        model
    }

    /// `frequency` of the allele, and whether some subjects lack a copy of the locus.
    fn site(seed: u32, frequency: f64, some_absent: bool) -> SiteGenotypes {
        let mut site = SiteGenotypes::default();
        for s in 0..SUBJECTS {
            let copies = [1, 2].map(|k| u8::from(noise(seed * 5_000 + k * 1_300 + s) < frequency));
            if some_absent && s % 23 == 5 {
                site.absent.push(s);
            } else if s % 19 == 7 {
                site.missing.push(s);
            } else if copies[0] + copies[1] > 0 {
                site.carriers.push((s, copies[0] + copies[1]));
            }
        }
        site
    }

    #[test]
    fn traits_have_the_same_results_together_as_alone() {
        for kind in [TraitKind::Quantitative, TraitKind::CaseControl] {
            let together = model(kind, SUBJECTS);
            let sizes: Vec<usize> = together.batches.iter().map(|b| b.traits.len()).collect();
            assert_eq!(sizes, [4], "the trait with other subjects is on its own");
            let mut alone = model(kind, SUBJECTS);
            alone.batches.clear();
            alone.alike = (0..alone.traits.len()).map(|nth| vec![nth]).collect();
            let (mut first_cache, mut second_cache) = (Vec::new(), Vec::new());
            let mut tested = 0;
            for (nth, frequency) in [0.0, 0.01, 0.03, 0.2, 0.5, 0.8, 0.97].iter().enumerate() {
                for some_absent in [false, true] {
                    let site = site(u32::try_from(nth).unwrap(), *frequency, some_absent);
                    let (first, first_counts) = together.regress(&site, |_| 2, &mut first_cache);
                    let (second, second_counts) = alone.regress(&site, |_| 2, &mut second_cache);
                    assert_eq!(first_counts, second_counts);
                    for (a, b) in first.iter().zip(&second) {
                        assert_eq!([a.n, a.ac, a.an], [b.n, b.ac, b.an]);
                        assert!((a.xty - b.xty).abs() < 1e-9);
                        let statistics = |r: &GwasTraitResult| [r.beta, r.se, r.t_stat, r.p_value];
                        for (a, b) in statistics(a).into_iter().zip(statistics(b)) {
                            assert_eq!(a.is_some(), b.is_some());
                            let (a, b) = (a.unwrap_or(0.0), b.unwrap_or(0.0));
                            assert!((a - b).abs() <= 1e-9 * b.abs().max(1.0), "{a} {b}");
                        }
                        tested += usize::from(a.beta.is_some());
                    }
                }
            }
            assert!(tested >= 50, "{tested}");
        }
    }

    /// A few subjects lack a genotype. Alleles are rare or common, with and without an effect.
    #[test]
    fn traits_without_relatives_share_work_and_keep_their_results() {
        for own in [false, true] {
            share_work(own);
        }
    }

    fn share_work(own: bool) {
        let together = model_with(TraitKind::CaseControl, MANY, own);
        assert_eq!(together.alike, [vec![0, 1, 2, 3], vec![4]]);
        let mut alone = model_with(TraitKind::CaseControl, MANY, own);
        alone.alike = (0..5).map(|nth| vec![nth]).collect();
        let (mut first_cache, mut second_cache) = (Vec::new(), Vec::new());
        let mut tests = [0; 2];
        for (nth, frequency) in [0.01, 0.03, 0.2, 0.5, 0.97].into_iter().enumerate() {
            for missing in [0, 2, 9, 200] {
                let seed = u32::try_from(nth).unwrap() * 4 + 3;
                let mut site = SiteGenotypes::default();
                for s in 0..MANY {
                    // The allele is more frequent in the cases of the first trait.
                    let case = together.traits[0].y(s).is_some_and(|y| y > 0.5);
                    let odds = if case { 1.25 } else { 1.0 };
                    let has = |k: u32| noise(seed * 9_000 + k * 7_300 + s) < frequency * odds;
                    let copies = u8::from(has(1)) + u8::from(has(2) && s % 5 != 0);
                    if s % 31 == 5 && s / 31 < missing {
                        let is_absent = s % 2 == 0;
                        if is_absent {
                            &mut site.absent
                        } else {
                            &mut site.missing
                        }
                        .push(s);
                    } else if copies > 0 {
                        site.carriers.push((s, copies));
                    }
                }
                site.haploid.extend((0..MANY).step_by(5));
                site.haploid
                    .retain(|s| !site.absent.contains(s) && !site.missing.contains(s));
                let first = together.regress(&site, |_| 2, &mut first_cache);
                let second = alone.regress(&site, |_| 2, &mut second_cache);
                assert_eq!(first, second);
                let mut gone: Vec<u32> = site.missing.iter().chain(&site.absent).copied().collect();
                gone.sort_unstable();
                for (t, (result, counts)) in
                    together.traits.iter().zip(first.0.iter().zip(&first.1))
                {
                    // The same with a new fit and without sharing.
                    let gone: Vec<u32> =
                        gone.iter().copied().filter(|s| t.y(*s).is_some()).collect();
                    let null = t.null_without(&gone).unwrap();
                    let others = site.carriers.iter().filter(|c| t.y(c.0).is_some());
                    let others = others.map(|c| (usize::try_from(c.0).unwrap(), f64::from(c.1)));
                    let coded = Coded {
                        common: 0.0,
                        others: others.collect(),
                    };
                    let groups = [counts.cases.n, counts.controls.n];
                    let effort = t.effort(groups, u64::try_from(coded.others.len()).unwrap());
                    let (test, exact) = t.test(&null, &coded, effort, None).unwrap();
                    assert_eq!(test, counts.test);
                    tests[usize::from(test == CaseControlTest::Firth)] += 1;
                    let [beta, se, z] = [result.beta, result.se, result.t_stat].map(Option::unwrap);
                    assert!((beta - exact.beta).abs() < 1e-6 * exact.se);
                    assert!((se / exact.se - 1.0).abs() < 1e-6);
                    assert!((z * z - exact.z * exact.z).abs() < 1e-6, "{z} {}", exact.z);
                }
            }
        }
        assert!(tests.iter().all(|n| *n >= 15), "{tests:?}");
    }

    /// One subject has a large part of the information on a covariate and lacks a genotype. The search with sums
    /// has to end where that with all subjects does.
    #[test]
    fn a_missing_subject_with_much_influence_counts() {
        let n = 20_000;
        let age = |s: u32| if s == 7 { 6.0 } else { noise(90_000 + s) };
        let covariates = GwasCovariates {
            names: vec!["age".to_owned()],
            columns: vec![(0..n).map(|s| Some(age(s))).collect()],
        };
        let case = |s: u32| f64::from(u8::from(s != 7 && noise(s) > 0.99));
        let y = [(0..n).map(|s| Some(case(s))).collect()];
        let subjects = usize::try_from(n).unwrap();
        let kind = TraitKind::CaseControl;
        let model = CaseControlModel::new(kind, &y, Some(&covariates), &[], subjects).unwrap();
        let t = &model.traits[0];
        let close = t.close(&[7]).unwrap();
        assert!(close.is_tiny());
        let has = |s: &usize| *s != 7 && noise(60_000 + u32::try_from(*s).unwrap()) < 0.3;
        let others: Vec<(usize, f64)> = (0..subjects).filter(has).map(|s| (s, 1.0)).collect();
        let effort = t.effort([t.cases, t.controls], u64::try_from(others.len()).unwrap());
        let coded = Coded {
            common: 0.0,
            others: others.into(),
        };
        let null = t.null_without(&[7]).unwrap();
        let (test, exact) = t.test(&null, &coded, effort, None).unwrap();
        assert_eq!(test, CaseControlTest::Firth);
        let quick = t.near(&coded, &[7], Some(&close)).unwrap();
        let difference = quick.z * quick.z - exact.z * exact.z;
        assert!(difference.abs() < 3e-7, "{difference}");
    }
}
