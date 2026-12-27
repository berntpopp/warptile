//! One allele against every trait of a [`CaseControlModel`]: its counts, its dosages, and the choice
//! of the fitted covariates.

use std::borrow::Cow;

use crate::analytics::u64_to_f64;
use crate::analytics_batch::{Batch, Found};
use crate::analytics_case_control::{
    CaseControlCounts, CaseControlModel, CaseControlTest, NullCache, Trait, TraitKind,
};
use crate::analytics_firth::Estimate;
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_null::Null;
use crate::analytics_planes::{Coded, Planes, commonest};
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
            let found = batch.filter(|_| complete && dosage.carriers > 0);
            let found = found.and_then(|batch| batch.project(&dosage.others, dosage.known));
            let mut found = found.into_iter().flatten();
            for &nth in numbers {
                let t = self.traits.get(nth)?;
                let counted = t.count(site, planes.as_ref());
                let result = t.regress(
                    site,
                    counted,
                    &dosage,
                    found.next(),
                    cache.get_mut(nth)?,
                    self.exact,
                );
                *out.get_mut(nth)? = Some(result);
            }
            Some(())
        };
        for batch in &self.batches {
            visit(&batch.traits, Some(batch));
        }
        for nth in 0..self.traits.len() {
            if !self.batches.iter().any(|b| b.traits.contains(&nth)) {
                visit(&[nth], None);
            }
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

    /// Tests the trait. `found` are the products with the dosage if they are known.
    fn regress(
        &self,
        site: &SiteGenotypes,
        (counts, mut missing): (CaseControlCounts, Vec<u32>),
        dosage: &Dosage,
        found: Option<Found>,
        cache: &mut Option<(Vec<u32>, Option<Null>)>,
        exact: bool,
    ) -> (GwasTraitResult, CaseControlCounts) {
        let mut counts = counts;
        let absent = site.absent.iter().filter(|s| self.y(**s).is_some());
        let gone = site.missing.iter().chain(&site.absent);
        let gone: f64 = gone.filter_map(|s| self.y(*s)).sum();
        let known = dosage.others.iter().take(dosage.known);
        let differences = found.as_ref().map_or_else(
            || {
                let known = known.map(|(s, x)| self.y.get(*s).copied().unwrap_or(0.0) * x);
                known.sum()
            },
            |found| found.xty,
        );
        let mut result = GwasTraitResult {
            n: counts.cases.n.saturating_add(counts.controls.n),
            ac: counts.cases.ac.saturating_add(counts.controls.ac),
            an: counts.cases.an.saturating_add(counts.controls.an),
            xty: dosage.common.mul_add(self.y_sum - gone, differences),
            ..GwasTraitResult::default()
        };
        let compared = self.kind == TraitKind::Quantitative || counts.controls.n > 0;
        if dosage.carriers == 0 || counts.cases.n == 0 || !compared {
            return (result, counts);
        }
        if self.relatives.is_some() {
            missing.extend(absent);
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
        let null = if missing.is_empty() {
            Some(&self.null)
        } else {
            missing.sort_unstable();
            missing.dedup();
            if cache.as_ref().is_none_or(|(key, _)| *key != missing) {
                let null = self.null_without(&missing);
                *cache = Some((missing, null));
            }
            cache.as_ref().and_then(|(_, null)| null.as_ref())
        };
        let projection = found.map(|found| found.projection);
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
        let effort = self.effort(groups, dosage.carriers);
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

    /// A number between 0 and 1 without a pattern.
    fn noise(seed: u32) -> f64 {
        ((f64::from(seed) * 12.9898).sin() * 43_758.545)
            .fract()
            .abs()
    }

    fn model(kind: TraitKind) -> CaseControlModel {
        let value = |t: u32, s: u32| {
            // Families of three share a part of the trait.
            let value = noise(1_000 * t + s) + noise(7_777 + 100 * t + s / 3);
            // The last trait has other subjects.
            let is_left_out = s % 11 == 4 || (t == 4 && s.is_multiple_of(7));
            let value = match kind {
                TraitKind::Quantitative => value,
                TraitKind::CaseControl => f64::from(u8::from(value > 1.1)),
            };
            (!is_left_out).then_some(value)
        };
        let phenotypes: Vec<Vec<Option<f64>>> = (0..5)
            .map(|t| (0..SUBJECTS).map(|s| value(t, s)).collect())
            .collect();
        let covariates = GwasCovariates {
            names: vec!["age".to_owned(), "sex".to_owned()],
            columns: vec![
                (0..SUBJECTS).map(|s| Some(noise(90_000 + s))).collect(),
                (0..SUBJECTS).map(|s| Some(f64::from(s % 2))).collect(),
            ],
        };
        let subjects = usize::try_from(SUBJECTS).unwrap();
        // Half of the families are known to be related.
        let families = (0..SUBJECTS / 6).map(|f| 3 * f);
        let pairs: Vec<(u32, u32, f64)> = families
            .flat_map(|f| [(f, f + 1, 0.25), (f + 1, f + 2, 0.125), (f, f + 2, 0.25)])
            .collect();
        let relatives = Relatives::new(&pairs, subjects).unwrap();
        let mut model =
            CaseControlModel::new(kind, &phenotypes, Some(&covariates), &[], subjects).unwrap();
        model.correct_for(&relatives).unwrap();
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
            let together = model(kind);
            let sizes: Vec<usize> = together.batches.iter().map(|b| b.traits.len()).collect();
            assert_eq!(sizes, [4], "the trait with other subjects is on its own");
            let mut alone = model(kind);
            alone.batches.clear();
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
}
