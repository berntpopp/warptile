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

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_blocks::Block;
use crate::analytics_covariates::{AdjustedModel, GwasCovariates};
use crate::analytics_firth::{Estimate, Penalised};
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_null::{Null, taking_part};
use crate::analytics_relatives::{Relatives, RelativesReport};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_stats::{Slope, chi_square_1_tail, fisher_exact_two_sided, slope_of};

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

/// Logistic regressions of a case-control GWAS, or linear ones that account for relatives, ready to
/// be applied to sites.
pub(crate) struct CaseControlModel {
    pub(crate) traits: Vec<Trait>,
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
    /// The same as `rows` of a case-control trait.
    blocks: Vec<Block>,
    pub(crate) null: Null,
    relatives: Option<Relatives>,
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
        kind: TraitKind,
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        n_subjects: usize,
    ) -> Result<Self, CoreError> {
        let (traits, constant_covariates) = fit_traits(kind, phenotypes, covariates, n_subjects)?;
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
        copies: impl Fn(u32) -> u8,
        cache: &mut NullCache,
    ) -> (Vec<GwasTraitResult>, Vec<CaseControlCounts>) {
        cache.resize(self.traits.len(), None);
        let traits = self.traits.iter().zip(cache);
        traits
            .map(|(t, cache)| t.regress(site, &copies, cache))
            .unzip()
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
            TraitKind::CaseControl => Null::fit(&y, &rows, None, &vec![0.0; width], &everyone),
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
        let blocks = match kind {
            TraitKind::CaseControl => Block::all(&rows, width),
            TraitKind::Quantitative => Vec::new(),
        };
        Ok(Self {
            kind,
            y,
            rows,
            blocks,
            width,
            cases,
            controls,
            null,
            relatives: None,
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

    /// Gives subjects without a genotype the expected dosage.
    fn add_expected(
        &self,
        carriers: &mut Vec<(usize, f64)>,
        site: &SiteGenotypes,
        found: &GwasTraitResult,
        copies: impl Fn(u32) -> u8,
    ) {
        let frequency = u64_to_f64(found.ac) / u64_to_f64(found.an);
        let missing = site.missing.iter().filter(|s| self.y(**s).is_some());
        carriers.extend(missing.filter_map(|&s| {
            let expected = frequency * f64::from(copies(s));
            Some((usize::try_from(s).ok()?, expected))
        }));
    }

    fn is_case(&self, y: f64) -> bool {
        self.kind == TraitKind::Quantitative || y > 0.5
    }

    /// Effect of a dosage on a quantitative trait.
    fn slope(&self, null: &Null, carriers: &[(usize, f64)]) -> Option<Slope> {
        let (coded, sign) = null.recode(carriers);
        let found = null.project(&coded, &self.rows)?;
        let variance = found.variance()?;
        let subjects = null.precisions().iter().filter(|p| **p > 0.0).count();
        let freedom = usize_to_f64(subjects) - usize_to_f64(self.width) - 1.0;
        (freedom > 0.0).then(|| slope_of(variance, sign * found.score, null.squares(), freedom))
    }

    fn regress(
        &self,
        site: &SiteGenotypes,
        copies: impl Fn(u32) -> u8,
        cache: &mut Option<(Vec<u32>, Option<Null>)>,
    ) -> (GwasTraitResult, CaseControlCounts) {
        let mut counts = CaseControlCounts::default();
        let (cases, controls) = (&mut counts.cases, &mut counts.controls);
        (cases.n, controls.n) = (self.cases, self.controls);
        // Subjects for whom the covariates are fitted without.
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
        let mut carriers: Vec<(usize, f64)> = Vec::with_capacity(site.carriers.len());
        let mut products = 0.0;
        for &(subject, dosage) in &site.carriers {
            if let (Some(y), Ok(s)) = (self.y(subject), usize::try_from(subject)) {
                let group = if self.is_case(y) {
                    &mut *cases
                } else {
                    &mut *controls
                };
                group.ac = group.ac.saturating_add(u64::from(dosage));
                carriers.push((s, f64::from(dosage)));
                products += y * f64::from(dosage);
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
            xty: products,
            ..GwasTraitResult::default()
        };
        let compared = self.kind == TraitKind::Quantitative || counts.controls.n > 0;
        if carriers.is_empty() || counts.cases.n == 0 || !compared {
            return (result, counts);
        }
        if self.relatives.is_some() {
            missing.extend(site.absent.iter().filter(|s| self.y(**s).is_some()));
            self.add_expected(&mut carriers, site, &result, copies);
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
        if self.kind == TraitKind::Quantitative {
            if let Some(slope) = null.and_then(|null| self.slope(null, &carriers)) {
                (result.beta, result.se) = (Some(slope.beta), Some(slope.se));
                (result.t_stat, result.p_value) = (Some(slope.t), Some(slope.p));
            }
            return (result, counts);
        }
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

    /// Fits the trait with the covariance of relatives. The polygenic part is estimated.
    ///
    /// # Errors
    /// Returns what prevents a fit.
    pub(crate) fn correct_for(&mut self, relatives: &Relatives) -> Result<RelativesReport, String> {
        let null = self.fit_related(relatives, &taking_part(&self.y, &[]), None);
        self.null = null.ok_or_else(|| {
            "the model with relatives has no solution; there may be too few cases for the \
             covariates"
                .to_owned()
        })?;
        self.relatives = Some(relatives.clone());
        Ok(relatives.report(&self.y, &self.null))
    }

    fn fit_related(
        &self,
        relatives: &Relatives,
        taking_part: &[bool],
        polygenic: Option<f64>,
    ) -> Option<Null> {
        let (y, rows) = (&self.y, &self.rows);
        match self.kind {
            TraitKind::CaseControl => {
                relatives.logistic(y, rows, &self.null, taking_part, polygenic)
            }
            TraitKind::Quantitative => {
                relatives.linear(y, rows, self.width, taking_part, polygenic)
            }
        }
    }

    /// The covariates alone, fitted without the subjects of `excluded` (ascending).
    pub(crate) fn null_without(&self, excluded: &[u32]) -> Option<Null> {
        if self.kind == TraitKind::CaseControl
            && let Some(null) = self
                .null
                .without(&self.y, &self.rows, &self.blocks, excluded)
        {
            return Some(null);
        }
        let taking_part = taking_part(&self.y, excluded);
        if let Some(relatives) = &self.relatives {
            let polygenic = self.null.relatives.as_ref().map(|p| p.polygenic);
            return self.fit_related(relatives, &taking_part, polygenic);
        }
        let start = &self.null.coefficients;
        match self.kind {
            TraitKind::CaseControl => Null::fit(&self.y, &self.rows, None, start, &taking_part)
                .or_else(|| Null::unfitted(&self.y, &self.rows, start, &taking_part)),
            TraitKind::Quantitative => Null::linear(&self.y, &self.rows, self.width, &taking_part),
        }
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
        let (coded, sign) = null.recode(carriers);
        let found = null.project(&coded, &self.rows)?;
        let (score, variance) = (sign * found.score, found.variance()?);
        let z = score / variance.sqrt();
        if !effort.always_firth && chi_square_1_tail(z * z) >= FIRTH_BELOW {
            let (beta, se) = (score / variance, variance.sqrt().recip());
            return Some((CaseControlTest::Score, Estimate { beta, se, z }));
        }
        let mut estimate = self
            .likelihood(null, carriers, effort.visit_all)?
            .maximise()?;
        if null.relatives.is_some() {
            // The likelihood takes the polygenic effects as known. The score has the same value with
            // and without this, so that the ratio of its variances corrects the statistic.
            let known = null.project_without_relatives(&coded, &self.rows)?;
            let ratio = known.left() / variance;
            estimate.beta *= ratio;
            estimate.se *= ratio.sqrt();
            estimate.z *= ratio.sqrt();
        }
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
