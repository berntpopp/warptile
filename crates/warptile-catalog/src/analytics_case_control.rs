//! Case-control association of one allele: a logistic score test for every allele and a Firth
//! penalised likelihood ratio test for those with a small score p-value.
//!
//! Covariates are fitted once per trait and set of subjects with a genotype. An allele then costs
//! time in proportion to its carriers. Firth's method keeps the test calibrated when cases are few
//! or alleles rare. It fits the allele and the covariates together; subjects without the allele
//! enter by the second-order expansion of their likelihood in the covariate effects, which a rare
//! allele hardly moves.

use std::sync::OnceLock;

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::analytics::u64_to_f64;
use crate::analytics_covariates::{AdjustedModel, GwasCovariates};
use crate::analytics_firth::{Estimate, Penalised, logistic, softplus};
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_linalg::{
    MAX_INFLATION, cholesky, dot, inverse_from_factor, quadratic_form, solve_lower,
    solve_lower_transposed,
};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_stats::{chi_square_1_tail, fisher_exact_two_sided};

/// Score p-value below which Firth's test replaces the score test.
const FIRTH_BELOW: f64 = 0.05;
/// With more than one carrier among this many subjects, Firth's likelihood visits every subject.
const SUBJECTS_PER_CARRIER: u64 = 10;
/// With fewer cases or controls per predictor, any allele can move the covariate effects, so that
/// Firth's likelihood visits every subject and is used for every allele.
const MIN_GROUP_PER_PREDICTOR: u64 = 10;
const MAX_ITERATIONS: usize = 100;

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

struct Trait {
    /// 1 for cases, 0 for controls, `NaN` for subjects that do not take part.
    y: Vec<f64>,
    /// Predictors per subject: the intercept and standardised covariates.
    rows: Vec<f64>,
    width: usize,
    cases: u64,
    controls: u64,
    null: Null,
}

/// How much work an allele needs.
#[derive(Clone, Copy)]
struct Effort {
    always_firth: bool,
    visit_all: bool,
}

/// Fit without the allele.
#[derive(Clone)]
pub(crate) struct Null {
    coefficients: Vec<f64>,
    /// Lower rows of the information matrix, and its Cholesky factor.
    information: Vec<Vec<f64>>,
    lower: Vec<Vec<f64>>,
    /// Linear predictor, `NaN` for subjects left out.
    eta: Vec<f64>,
    /// `y - mu`, 0 for subjects left out.
    residual: Vec<f64>,
    /// `mu (1 - mu)`, 0 for subjects left out.
    weight: Vec<f64>,
    /// Whether the coefficients are at a maximum, which few cases or controls may not have.
    fitted: bool,
    /// Made when first needed.
    penalty: OnceLock<Penalty>,
}

/// First derivative of Firth's penalty for the covariates alone.
#[derive(Clone)]
struct Penalty {
    /// By the linear predictor of each subject.
    slopes: Vec<f64>,
    /// By the coefficients.
    gradient: Vec<f64>,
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
        let none = GwasCovariates::default();
        let covariates = covariates.unwrap_or(&none);
        // The checks of the linear model hold for the covariates of this one, too.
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
                Trait::new(y, &covariates.columns, &columns).map_err(|problem| {
                    CoreError::Codec(format!("trait column {}: {problem}", i.saturating_add(1)))
                })
            })
            .collect::<Result<_, _>>()?;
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

impl Trait {
    fn new(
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
            if y.to_bits() == 1.0_f64.to_bits() {
                cases = cases.saturating_add(1);
            } else if y == 0.0 {
                controls = controls.saturating_add(1);
            } else {
                return Err(format!("a case-control trait has values 0 and 1, not {y}"));
            }
        }
        if cases == 0 || controls == 0 {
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
        let null = Null::fit(&y, &rows, &vec![0.0; width], &taking_part(&y, &[])).ok_or_else(|| {
            "the covariates separate cases from controls (almost) completely, so an association \
             cannot be tested; remove the covariate that does"
                .to_owned()
        })?;
        Ok(Self {
            y,
            rows,
            width,
            cases,
            controls,
            null,
        })
    }

    fn y(&self, subject: u32) -> Option<f64> {
        let y = self.y.get(usize::try_from(subject).ok()?).copied()?;
        (!y.is_nan()).then_some(y)
    }

    fn row(&self, subject: usize) -> &[f64] {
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
        let fewest = counts.cases.n.min(counts.controls.n);
        let predictors = u64::try_from(self.width).unwrap_or(u64::MAX);
        let few = fewest < MIN_GROUP_PER_PREDICTOR.saturating_mul(predictors);
        let common = u64::try_from(carriers.len()).unwrap_or(u64::MAX);
        let effort = Effort {
            always_firth: few,
            visit_all: few || common.saturating_mul(SUBJECTS_PER_CARRIER) > result.n,
        };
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

    fn test(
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

/// Marks the subjects with a phenotype that are not in `excluded` (ascending).
fn taking_part(y: &[f64], excluded: &[u32]) -> Vec<bool> {
    let excluded = excluded.iter().filter_map(|&s| usize::try_from(s).ok());
    let mut excluded = excluded.peekable();
    let subjects = y.iter().enumerate();
    subjects
        .map(|(s, y)| excluded.next_if_eq(&s).is_none() && !y.is_nan())
        .collect()
}

impl Null {
    /// Newton's method from `start`. `None` if there is no finite maximum.
    fn fit(y: &[f64], rows: &[f64], start: &[f64], taking_part: &[bool]) -> Option<Self> {
        let width = start.len();
        let subjects = || {
            let all = rows.chunks_exact(width).zip(y).zip(taking_part);
            all.filter(|(_, part)| **part).map(|(subject, _)| subject)
        };
        let mut coefficients = start.to_vec();
        let mut previous = f64::NEG_INFINITY;
        let mut step = vec![0.0; width];
        for _ in 0..MAX_ITERATIONS {
            let mut gradient = vec![0.0; width];
            let mut information: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
            let (mut likelihood, mut weights) = (0.0, 0.0);
            for (row, &y) in subjects() {
                let eta = dot(row, &coefficients);
                let mu = logistic(eta);
                let weight = mu * (1.0 - mu);
                weights += weight;
                likelihood += y.mul_add(eta, -softplus(eta));
                let lines = information.iter_mut().zip(&mut gradient);
                for ((line, gradient), x) in lines.zip(row) {
                    *gradient += (y - mu) * x;
                    let weighted = weight * x;
                    for (sum, x) in line.iter_mut().zip(row) {
                        *sum += weighted * x;
                    }
                }
            }
            if likelihood < previous - 1e-9 * previous.abs() {
                for (coefficient, step) in coefficients.iter_mut().zip(&mut step) {
                    *step *= 0.5;
                    *coefficient -= *step;
                }
                continue;
            }
            previous = likelihood;
            let lower = cholesky(&information, 1e-8 * weights)?;
            step = solve_lower_transposed(&lower, &solve_lower(&lower, &gradient));
            if step.iter().all(|s| s.abs() < 1e-9) {
                let mut out = Self::at(coefficients, y, rows, taking_part);
                (out.information, out.lower, out.fitted) = (information, lower, true);
                return Some(out);
            }
            for (coefficient, step) in coefficients.iter_mut().zip(&step) {
                *coefficient += step;
            }
        }
        None
    }

    /// The likelihood at `start`, for subjects among whom it has no maximum.
    fn unfitted(y: &[f64], rows: &[f64], start: &[f64], taking_part: &[bool]) -> Option<Self> {
        let mut out = Self::at(start.to_vec(), y, rows, taking_part);
        out.information = (1..=start.len()).map(|len| vec![0.0; len]).collect();
        for (row, weight) in rows.chunks_exact(start.len()).zip(&out.weight) {
            for (line, x) in out.information.iter_mut().zip(row) {
                for (sum, other) in line.iter_mut().zip(row) {
                    *sum += weight * x * other;
                }
            }
        }
        out.lower = cholesky(&out.information, 1e-8 * out.weight.iter().sum::<f64>())?;
        Some(out)
    }

    /// Values per subject, without the information.
    fn at(coefficients: Vec<f64>, y: &[f64], rows: &[f64], taking_part: &[bool]) -> Self {
        let mut out = Self {
            eta: vec![f64::NAN; y.len()],
            residual: vec![0.0; y.len()],
            weight: vec![0.0; y.len()],
            fitted: false,
            penalty: OnceLock::new(),
            coefficients,
            information: Vec::new(),
            lower: Vec::new(),
        };
        let values = out.eta.iter_mut().zip(&mut out.residual);
        let values = values.zip(&mut out.weight);
        let subjects = rows.chunks_exact(out.coefficients.len()).zip(y);
        for (((row, y), part), ((eta, residual), weight)) in subjects.zip(taking_part).zip(values) {
            if !part {
                continue;
            }
            *eta = dot(row, &out.coefficients);
            let mu = logistic(*eta);
            *residual = y - mu;
            *weight = mu * (1.0 - mu);
        }
        out
    }

    fn penalty(&self, rows: &[f64]) -> &Penalty {
        self.penalty.get_or_init(|| {
            let inverse = inverse_from_factor(&self.lower);
            let mut gradient = vec![0.0; self.coefficients.len()];
            let subjects = rows.chunks_exact(self.coefficients.len()).zip(&self.eta);
            let slopes = subjects
                .zip(&self.weight)
                .map(|((row, &eta), &weight)| {
                    if eta.is_nan() {
                        return 0.0;
                    }
                    let slope = weight * quadratic_form(&inverse, row) * (0.5 - logistic(eta));
                    for (sum, x) in gradient.iter_mut().zip(row) {
                        *sum += slope * x;
                    }
                    slope
                })
                .collect();
            Penalty { slopes, gradient }
        })
    }
}
