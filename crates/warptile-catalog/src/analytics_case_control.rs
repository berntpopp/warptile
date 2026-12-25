//! Case-control association of one allele: a logistic score test for every allele and a Firth
//! penalised likelihood ratio test for those with a small score p-value.
//!
//! Covariates are fitted once per trait and set of subjects with a genotype. An allele then costs
//! time in proportion to its carriers. Firth's method keeps the test calibrated when cases are few
//! or alleles rare. It fits the allele and the covariates together; subjects without the allele
//! enter by the second-order expansion of their likelihood in the covariate effects, which a rare
//! allele hardly moves.

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::analytics::u64_to_f64;
use crate::analytics_covariates::{AdjustedModel, GwasCovariates};
use crate::analytics_firth::{Estimate, Penalised};
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_linalg::{MAX_INFLATION, dot, solve_lower};
use crate::analytics_null::{Null, taking_part};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_stats::{chi_square_1_tail, fisher_exact_two_sided};

/// Score p-value below which Firth's test replaces the score test.
const FIRTH_BELOW: f64 = 0.05;
/// With more than one carrier among this many subjects, Firth's likelihood visits every subject.
const SUBJECTS_PER_CARRIER: u64 = 10;
/// With fewer cases or controls per predictor, any allele can move the covariate effects, so that
/// Firth's likelihood visits every subject and is used for every allele.
const MIN_GROUP_PER_PREDICTOR: u64 = 10;

/// How the statistics of a [`CaseControlCounts`] row were obtained.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub enum CaseControlTest {
    /// Undefined: no variation in the genotype or trait, or a genotype explained by covariates.
    #[default]
    Undefined,
    /// Score test; the effect is its one-step estimate.
    Score,
    /// Firth penalised likelihood ratio test.
    Firth,
}

/// Genotypes of one group.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct GroupCounts {
    /// Subjects with a genotype.
    pub n: u64,
    /// Allele count.
    pub ac: u64,
    /// Allele number.
    pub an: u64,
    /// Subjects without a genotype.
    pub missing: u64,
}

/// Genotypes of an allele in cases and controls.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct CaseControlCounts {
    /// Test behind the statistics.
    pub test: CaseControlTest,
    /// Subjects with the trait.
    pub cases: GroupCounts,
    /// Subjects without it.
    pub controls: GroupCounts,
    /// Fisher's exact test of missing genotypes against the trait. A small value means that cases
    /// and controls were not observed equally well, which can create or hide an association.
    pub missing_p: f64,
}

/// Logistic regressions of a case-control GWAS, ready to be applied to sites.
pub(crate) struct CaseControlModel {
    traits: Vec<Trait>,
    pub(crate) constant_covariates: Vec<Vec<String>>,
}

/// Null models for the missing genotypes of the previous site, which neighbours often share.
pub(crate) type NullCache = Vec<Option<(Vec<u32>, Option<Null>)>>;

pub(crate) struct Trait {
    pub(crate) kind: TraitKind,
    /// `NaN` for subjects that do not take part; 1 for cases and 0 for controls.
    pub(crate) y: Vec<f64>,
    /// Predictors per subject: the intercept and standardised covariates.
    pub(crate) rows: Vec<f64>,
    pub(crate) width: usize,
    cases: u64,
    controls: u64,
    pub(crate) null: Null,
}

/// How a trait is modelled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TraitKind {
    /// Logistic regression.
    CaseControl,
    /// Linear regression.
    Quantitative,
}

/// How much work an allele needs.
#[derive(Clone, Copy)]
pub(crate) struct Effort {
    pub(crate) always_firth: bool,
    pub(crate) visit_all: bool,
}

impl CaseControlModel {
    /// Fits the covariates of every trait.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on values other than 0 and 1, on a trait without cases or
    /// without controls, on unusable covariates, and if these separate cases from controls.
    pub(crate) fn new(
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        n_subjects: usize,
    ) -> Result<Self, CoreError> {
        let (traits, constant_covariates) =
            fit_traits(TraitKind::CaseControl, phenotypes, covariates, n_subjects)?;
        Ok(Self {
            traits,
            constant_covariates,
        })
    }

    pub(crate) fn n_traits(&self) -> usize {
        self.traits.len()
    }

    pub(crate) fn regress(
        &self,
        site: &SiteGenotypes,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        cache.resize(self.traits.len(), None);
        let traits = self.traits.iter().zip(cache);
        traits.map(|(t, cache)| t.regress(site, cache)).unzip()
    }
}

/// Fits the covariates of every trait. Returns the names of those that are constant, too.
///
/// # Errors
/// Same as [`CaseControlModel::new`].
pub(crate) fn fit_traits(
    kind: TraitKind,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    n_subjects: usize,
) -> Result<(Vec<Trait>, Vec<Vec<String>>), CoreError> {
    let none = GwasCovariates::default();
    let covariates = covariates.unwrap_or(&none);
    // The checks of the linear model hold for the covariates of a logistic one, too.
    let checked = AdjustedModel::new(phenotypes, covariates, n_subjects)?;
    let constant_covariates = checked.constant_covariates;
    let traits = phenotypes.iter().zip(&constant_covariates).enumerate();
    let traits = traits
        .map(|(i, (y, constant))| {
            let columns = covariates.names.iter().zip(&covariates.columns);
            let columns: Vec<&Vec<Option<f64>>> = columns
                .filter(|(name, _)| !constant.contains(name))
                .map(|(_, column)| column)
                .collect();
            Trait::new(kind, y, &covariates.columns, &columns).map_err(|problem| {
                CoreError::Codec(format!("trait column {}: {problem}", i.saturating_add(1)))
            })
        })
        .collect::<Result<_, _>>()?;
    Ok((traits, constant_covariates))
}

impl Trait {
    fn new(
        kind: TraitKind,
        y: &[Option<f64>],
        all: &[Vec<Option<f64>>],
        used: &[&Vec<Option<f64>>],
    ) -> Result<Self, String> {
        let complete = |s: usize| all.iter().all(|c| matches!(c.get(s), Some(Some(_))));
        let y: Vec<f64> = y
            .iter()
            .enumerate()
            .map(|(s, y)| y.filter(|_| complete(s)).unwrap_or(f64::NAN))
            .collect();
        let (mut cases, mut controls) = (0_u64, 0_u64);
        for &y in y.iter().filter(|y| !y.is_nan()) {
            if kind == TraitKind::Quantitative || y.to_bits() == 1.0_f64.to_bits() {
                cases = cases.saturating_add(1);
            } else if y == 0.0 {
                controls = controls.saturating_add(1);
            } else {
                return Err(format!("a case-control trait has values 0 and 1, not {y}"));
            }
        }
        if kind == TraitKind::CaseControl && (cases == 0 || controls == 0) {
            return Err(format!(
                "{cases} cases and {controls} controls have genotypes and all covariates; both \
                 groups are needed"
            ));
        }
        let n = u64_to_f64(cases.saturating_add(controls));
        let present = |column: &[Option<f64>]| -> Vec<f64> {
            let values = column.iter().zip(&y);
            let values = values.map(|(v, y)| if y.is_nan() { None } else { *v });
            values.map(|v| v.unwrap_or(0.0)).collect()
        };
        let mut columns: Vec<Vec<f64>> = Vec::with_capacity(used.len());
        for column in used {
            let mut column = present(column);
            let mean = column.iter().sum::<f64>() / n;
            let squares = column.iter().zip(&y).filter(|(_, y)| !y.is_nan());
            let squares: f64 = squares.map(|(v, _)| (v - mean) * (v - mean)).sum();
            let deviation = (squares / n).sqrt();
            for v in &mut column {
                *v = (*v - mean) / deviation;
            }
            columns.push(column);
        }
        let width = columns.len().saturating_add(1);
        let mut rows = Vec::with_capacity(y.len().saturating_mul(width));
        for s in 0..y.len() {
            rows.push(1.0);
            rows.extend(columns.iter().filter_map(|c| c.get(s)));
        }
        let everyone = taking_part(&y, &[]);
        let null = match kind {
            TraitKind::CaseControl => Null::fit(&y, &rows, &vec![0.0; width], &everyone),
            TraitKind::Quantitative => Null::linear(&y, &rows, width, &everyone),
        };
        if null.is_none() && kind == TraitKind::Quantitative {
            return Err("no subject has a genotype, a phenotype and all covariates".to_owned());
        }
        let null = null.ok_or_else(|| {
            "the covariates separate cases from controls (almost) completely, so an association \
             cannot be tested; remove the covariate that does"
                .to_owned()
        })?;
        Ok(Self {
            kind,
            y,
            rows,
            width,
            cases,
            controls,
            null,
        })
    }

    pub(crate) fn y(&self, subject: u32) -> Option<f64> {
        let y = self.y.get(usize::try_from(subject).ok()?).copied()?;
        (!y.is_nan()).then_some(y)
    }

    pub(crate) fn row(&self, subject: usize) -> &[f64] {
        let start = subject.saturating_mul(self.width);
        self.rows
            .get(start..start.saturating_add(self.width))
            .unwrap_or_default()
    }

    fn regress(
        &self,
        site: &SiteGenotypes,
        cache: &mut Option<(Vec<u32>, Option<Null>)>,
    ) -> (GwasTraitResult, CaseControlCounts) {
        let mut counts = CaseControlCounts::default();
        let (cases, controls) = (&mut counts.cases, &mut counts.controls);
        (cases.n, controls.n) = (self.cases, self.controls);
        let mut missing: Vec<u32> = Vec::new();
        for &subject in site.missing.iter().chain(&site.absent) {
            if let Some(y) = self.y(subject) {
                missing.push(subject);
                let group = if y > 0.5 { &mut *cases } else { &mut *controls };
                group.n = group.n.saturating_sub(1);
            }
        }
        // A subject without a copy of the locus is left out but not a missing observation.
        for &subject in &site.missing {
            if let Some(y) = self.y(subject) {
                let group = if y > 0.5 { &mut *cases } else { &mut *controls };
                group.missing = group.missing.saturating_add(1);
            }
        }
        (cases.an, controls.an) = (cases.n.saturating_mul(2), controls.n.saturating_mul(2));
        for &subject in &site.haploid {
            if let Some(y) = self.y(subject) {
                let group = if y > 0.5 { &mut *cases } else { &mut *controls };
                group.an = group.an.saturating_sub(1);
            }
        }
        let mut carriers: Vec<(usize, f64)> = Vec::with_capacity(site.carriers.len());
        for &(subject, dosage) in &site.carriers {
            if let (Some(y), Ok(s)) = (self.y(subject), usize::try_from(subject)) {
                let group = if y > 0.5 { &mut *cases } else { &mut *controls };
                group.ac = group.ac.saturating_add(u64::from(dosage));
                carriers.push((s, f64::from(dosage)));
            }
        }
        counts.missing_p = fisher_exact_two_sided(
            [counts.cases.missing, counts.cases.n],
            [counts.controls.missing, counts.controls.n],
        );
        let mut result = GwasTraitResult {
            n: counts.cases.n.saturating_add(counts.controls.n),
            ac: counts.cases.ac.saturating_add(counts.controls.ac),
            an: counts.cases.an.saturating_add(counts.controls.an),
            xty: u64_to_f64(counts.cases.ac),
            ..GwasTraitResult::default()
        };
        if carriers.is_empty() || counts.cases.n == 0 || counts.controls.n == 0 {
            return (result, counts);
        }
        let null = if missing.is_empty() {
            Some(&self.null)
        } else {
            missing.sort_unstable();
            missing.dedup();
            if cache.as_ref().is_none_or(|(key, _)| *key != missing) {
                let start = &self.null.coefficients;
                let taking_part = taking_part(&self.y, &missing);
                let null = Null::fit(&self.y, &self.rows, start, &taking_part)
                    .or_else(|| Null::unfitted(&self.y, &self.rows, start, &taking_part));
                *cache = Some((missing, null));
            }
            cache.as_ref().and_then(|(_, null)| null.as_ref())
        };
        let effort = self.effort([counts.cases.n, counts.controls.n], carriers.len());
        let tested = null.and_then(|null| self.test(null, &carriers, effort));
        if let Some((test, estimate)) = tested {
            counts.test = test;
            result.beta = Some(estimate.beta);
            result.se = Some(estimate.se);
            result.t_stat = Some(estimate.z);
            result.p_value = Some(chi_square_1_tail(estimate.z * estimate.z));
        }
        (result, counts)
    }

    /// Work for an allele, given the number of cases, controls and carriers.
    pub(crate) fn effort(&self, groups: [u64; 2], carriers: usize) -> Effort {
        let [cases, controls] = groups;
        let predictors = u64::try_from(self.width).unwrap_or(u64::MAX);
        let few = cases.min(controls) < MIN_GROUP_PER_PREDICTOR.saturating_mul(predictors);
        let common = u64::try_from(carriers).unwrap_or(u64::MAX);
        let common = common.saturating_mul(SUBJECTS_PER_CARRIER);
        Effort {
            always_firth: few,
            visit_all: few || common > cases.saturating_add(controls),
        }
    }

    /// Score test or Firth's test of a dosage in a case-control trait. `None` if it is constant or
    /// explained by covariates.
    pub(crate) fn test(
        &self,
        null: &Null,
        carriers: &[(usize, f64)],
        effort: Effort,
    ) -> Option<(CaseControlTest, Estimate)> {
        let effort = Effort {
            always_firth: effort.always_firth || !null.fitted,
            visit_all: effort.visit_all || !null.fitted,
        };
        let mut along = vec![0.0; self.width];
        let (mut score, mut total) = (0.0, 0.0);
        for &(s, dosage) in carriers {
            let weight = null.weight.get(s)? * dosage;
            score += null.residual.get(s)? * dosage;
            total += weight * dosage;
            for (sum, x) in along.iter_mut().zip(self.row(s)) {
                *sum += weight * x;
            }
        }
        let explained = solve_lower(&null.lower, &along);
        let variance = total - dot(&explained, &explained);
        // As for quantitative traits, a genotype that covariates explain is not tested. A constant
        // genotype is explained by the intercept.
        if variance.is_nan() || variance * MAX_INFLATION < total {
            // The intercept alone explains much of a common allele, which is no collinearity.
            let first = explained.first().copied().unwrap_or(0.0);
            let centred = total - first * first;
            if variance.is_nan() || variance <= 1e-9 * total || variance * MAX_INFLATION < centred {
                return None;
            }
        }
        let z = score / variance.sqrt();
        if !effort.always_firth && chi_square_1_tail(z * z) >= FIRTH_BELOW {
            let (beta, se) = (score / variance, variance.sqrt().recip());
            return Some((CaseControlTest::Score, Estimate { beta, se, z }));
        }
        let estimate = self
            .likelihood(null, carriers, effort.visit_all)?
            .maximise()?;
        Some((CaseControlTest::Firth, estimate))
    }

    fn likelihood(
        &self,
        null: &Null,
        carriers: &[(usize, f64)],
        visit_all: bool,
    ) -> Option<Penalised> {
        let width = self.width.saturating_add(1);
        let mut out = Penalised {
            width,
            predictors: Vec::new(),
            subjects: Vec::new(),
            rest_gradient: vec![0.0; width],
            rest_information: (1..=width).map(|len| vec![0.0; len]).collect(),
        };
        if visit_all {
            let mut dosages = vec![0.0; self.y.len()];
            for &(s, dosage) in carriers {
                *dosages.get_mut(s)? = dosage;
            }
            let subjects = null.eta.iter().zip(&self.y).zip(&dosages).enumerate();
            for (s, ((&eta, &y), &dosage)) in subjects.filter(|(_, ((eta, _), _))| !eta.is_nan()) {
                out.predictors.extend_from_slice(self.row(s));
                out.predictors.push(dosage);
                out.subjects.push((eta, y));
            }
            return Some(out);
        }
        // The other subjects are all subjects less the carriers. Their residuals cancel those of
        // the carriers because the covariates are fitted.
        let penalty = null.penalty(&self.rows);
        let rest = out.rest_gradient.iter_mut().zip(&penalty.gradient);
        for (gradient, all) in rest {
            *gradient = *all;
        }
        for (line, all) in out.rest_information.iter_mut().zip(&null.information) {
            line.copy_from_slice(all);
        }
        for &(s, dosage) in carriers {
            let row = self.row(s);
            let (weight, slope) = (
                null.weight.get(s)?,
                null.residual.get(s)? + penalty.slopes.get(s)?,
            );
            for ((line, gradient), x) in out
                .rest_information
                .iter_mut()
                .zip(&mut out.rest_gradient)
                .zip(row)
            {
                *gradient -= slope * x;
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum -= weight * x * other;
                }
            }
            out.predictors.extend_from_slice(row);
            out.predictors.push(dosage);
            out.subjects.push((*null.eta.get(s)?, *self.y.get(s)?));
        }
        Some(out)
    }
}
