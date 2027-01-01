//! Case-control association of one allele: a logistic score test for every allele and a Firth
//! penalised likelihood ratio test for those with a small score p-value.
//!
//! Covariates are fitted once per trait and set of subjects with a genotype. An allele then costs
//! time in proportion to its carriers. Firth's method keeps the test calibrated when cases are few
//! or alleles rare. It fits the allele and the covariates together; subjects without the allele
//! enter by the second-order expansion of their likelihood in the covariate effects, which a rare
//! allele hardly moves.

use std::sync::{Arc, OnceLock};

use warptile_core::CoreError;

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_batch::{Batch, alike};
use crate::analytics_covariates::{AdjustedModel, GwasCovariates};
use crate::analytics_firth::{Estimate, Penalised};
use crate::analytics_null::{Null, taking_part};
use crate::analytics_orders::{Faster, Orders, Views};
use crate::analytics_planes::{Coded, Plane, plane_of};
use crate::analytics_projection::Projection;
use crate::analytics_relatives::{Relatives, RelativesReport};
use crate::analytics_screen::Screen;
use crate::analytics_spa::DEFAULT_FIRTH_P_THRESHOLD;
use crate::analytics_stats::{Slope, StudentT, chi_square_1_tail, slope_of};

/// Score p-value below which Firth's test replaces the score test.
pub(crate) const FIRTH_BELOW: f64 = 0.05;
/// With more than one carrier among this many subjects, Firth's likelihood visits every subject.
const SUBJECTS_PER_CARRIER: u64 = 10;
/// With fewer cases or controls per predictor, any allele can move the covariate effects, so that
/// Firth's likelihood visits every subject and is used for every allele.
const MIN_GROUP_PER_PREDICTOR: u64 = 10;
/// Where Firth's test is used for every allele, [`Screen`] comes first, and the exact test follows
/// below this p-value. It is above [`FIRTH_BELOW`] by more than the error of the approximation.
const EXACT_BELOW: f64 = 0.1;
/// With fewer subjects, the exact test is fast enough and the approximation less accurate.
const MIN_SUBJECTS_TO_SCREEN: u64 = 1000;

#[path = "analytics_case_control_sep.rs"]
mod sep;
#[path = "analytics_case_control_types.rs"]
mod types;
pub(crate) use types::Effort;
pub use types::{
    CaseControlCounts, CaseControlTest, FirthAccuracy, GroupCounts, TraitKind, TraitSkipReason,
};

/// Logistic regressions of a case-control GWAS, or linear ones that account for relatives, ready to
/// be applied to sites.
pub(crate) struct CaseControlModel {
    pub(crate) traits: Vec<Trait>,
    /// Those that share the work for relatives.
    pub(crate) batches: Vec<Batch>,
    /// The other traits. Those with the same subjects share the list of dosages.
    pub(crate) alike: Vec<Vec<usize>>,
    pub(crate) constant_covariates: Vec<Vec<String>>,
    pub(crate) firth: FirthAccuracy,
    pub(crate) firth_p_threshold: f64,
}

/// Null models for the missing genotypes of the previous site, which neighbours often share.
pub(crate) type NullCache = Vec<Option<(Vec<u32>, Option<Null>)>>;

pub(crate) struct Trait {
    pub(crate) kind: TraitKind,
    /// `NaN` for subjects that do not take part; 1 for cases and 0 for controls.
    pub(crate) y: Vec<f64>,
    /// Predictors per subject: the intercept and standardised covariates.
    pub(crate) rows: Arc<Vec<f64>>,
    /// Made when first needed.
    views: Arc<OnceLock<Arc<Views>>>,
    pub(crate) width: usize,
    pub(crate) cases: u64,
    pub(crate) controls: u64,
    /// The subjects of both groups. Those with a quantitative trait are in the first.
    pub(crate) groups: [Plane; 2],
    pub(crate) everyone: Plane,
    pub(crate) y_sum: f64,
    pub(crate) null: Null,
    pub(crate) relatives: Option<Relatives>,
    /// Made when first needed; `None` inside if there is no solution.
    screen: OnceLock<Option<Screen>>,
    /// The same as `rows` of a case-control trait, made when first needed.
    faster: OnceLock<Faster>,
    /// The information close to the fit of `screen`, made when first needed.
    pub(crate) orders: OnceLock<Option<Orders>>,
    /// Explicit skip reason in multi-trait case-control batches (emits `NA` instead of aborting).
    pub(crate) skip_reason: Option<TraitSkipReason>,
    /// Whether this trait belongs to a multi-trait GWAS batch that permits skipping separated
    /// traits (`H1` / `M8`: strictly `false` for single-trait runs and `gene-test`).
    allow_skip: bool,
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
        own: &[Vec<Option<f64>>],
        n_subjects: usize,
    ) -> Result<Self, CoreError> {
        let allow_skip = kind == TraitKind::CaseControl && phenotypes.len() > 1;
        let (traits, constant_covariates) =
            fit_traits_with_skip(kind, phenotypes, covariates, own, n_subjects, allow_skip)?;
        let mut out = Self {
            traits,
            batches: Vec::new(),
            alike: Vec::new(),
            constant_covariates,
            firth: FirthAccuracy::default(),
            firth_p_threshold: DEFAULT_FIRTH_P_THRESHOLD,
        };
        out.alike = alike(&out.traits, &out.batches);
        Ok(out)
    }

    /// Fits all traits with the covariance of relatives.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a model has no solution.
    pub(crate) fn correct_for(
        &mut self,
        relatives: &Relatives,
    ) -> Result<Vec<RelativesReport>, CoreError> {
        let reports = relatives.correct(&mut self.traits)?;
        self.batches = Batch::all(&self.traits);
        self.alike = alike(&self.traits, &self.batches);
        Ok(reports)
    }

    pub(crate) fn n_traits(&self) -> usize {
        self.traits.len()
    }
}

/// Fits the covariates of every trait strictly (errors on covariate separation or zero
/// cases/controls, keeping `gene-test` safe from unfitted null models on `chrY`, `H1`).
///
/// # Errors
/// Same as [`CaseControlModel::new`].
pub(crate) fn fit_traits(
    kind: TraitKind,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    own: &[Vec<Option<f64>>],
    n_subjects: usize,
) -> Result<(Vec<Trait>, Vec<Vec<String>>), CoreError> {
    fit_traits_with_skip(kind, phenotypes, covariates, own, n_subjects, false)
}

/// Fits the covariates of every trait, optionally marking separated multi-trait case-control
/// columns with a [`TraitSkipReason`] when the caller inspects `skip_reason` (`#41`, `H1`).
fn fit_traits_with_skip(
    kind: TraitKind,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    own: &[Vec<Option<f64>>],
    n_subjects: usize,
    allow_skip: bool,
) -> Result<(Vec<Trait>, Vec<Vec<String>>), CoreError> {
    let none = GwasCovariates::default();
    let covariates = covariates.unwrap_or(&none);
    // The checks of the linear model hold for the covariates of a logistic one, too.
    let checked = AdjustedModel::new(phenotypes, covariates, n_subjects)?;
    let constant_covariates = checked.constant_covariates;
    let traits = phenotypes.iter().zip(&constant_covariates).enumerate();
    let traits = traits
        .map(|(i, (y, constant))| {
            let own = own.get(i).filter(|own| sep::varies(own, y));
            let kept_covs: Vec<(&str, &Vec<Option<f64>>)> = covariates
                .names
                .iter()
                .zip(&covariates.columns)
                .filter(|(name, _)| !constant.contains(name))
                .map(|(name, column)| (name.as_str(), column))
                .chain(own.map(|column| ("LOCO", column)))
                .collect();
            let (col_names, columns): (Vec<&str>, Vec<&Vec<Option<f64>>>) =
                kept_covs.into_iter().unzip();
            let col_num = i.saturating_add(1);
            Trait::new_with_skip(
                kind,
                y,
                &covariates.columns,
                &columns,
                &col_names,
                allow_skip,
            )
            .map_err(|problem| CoreError::Codec(format!("trait column {col_num}: {problem}")))
        })
        .collect::<Result<_, _>>()?;
    let mut traits: Vec<Trait> = traits;
    share_rows(&mut traits);
    Ok((traits, constant_covariates))
}

/// The score test, `None` if the allele needs Firth's test.
pub(crate) fn score_test(effort: Effort, score: f64, variance: f64) -> Option<Estimate> {
    let z = score / variance.sqrt();
    let is_enough = !effort.always_firth && chi_square_1_tail(z * z) >= FIRTH_BELOW;
    let (beta, se) = (score / variance, variance.sqrt().recip());
    is_enough.then_some(Estimate { beta, se, z })
}

/// Traits with the same subjects and covariates need the predictors only once.
fn share_rows(traits: &mut [Trait]) {
    for nth in 1..traits.len() {
        let (before, rest) = traits.split_at_mut(nth);
        if let Some(t) = rest.first_mut()
            && let Some(same) = before.iter().find(|other| other.rows == t.rows)
        {
            (t.rows, t.views) = (Arc::clone(&same.rows), Arc::clone(&same.views));
        }
    }
}

impl Trait {
    #[cfg(test)]
    pub(crate) fn new(
        kind: TraitKind,
        y: &[Option<f64>],
        all: &[Vec<Option<f64>>],
        used: &[&Vec<Option<f64>>],
    ) -> Result<Self, String> {
        let names = vec!["cov"; used.len()];
        Self::new_with_skip(kind, y, all, used, &names, false)
    }

    #[allow(clippy::too_many_lines)]
    fn new_with_skip(
        kind: TraitKind,
        y: &[Option<f64>],
        all: &[Vec<Option<f64>>],
        used: &[&Vec<Option<f64>>],
        used_names: &[&str],
        allow_skip: bool,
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
        let mut skip_reason = None;
        if kind == TraitKind::CaseControl && (cases == 0 || controls == 0) {
            if allow_skip {
                skip_reason = Some(TraitSkipReason::ZeroCasesOrControls);
            } else {
                return Err(format!(
                    "{cases} cases and {controls} controls have genotypes and all covariates; both \
                     groups are needed"
                ));
            }
        }
        let n = u64_to_f64(cases.saturating_add(controls)).max(1.0);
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
            if deviation > 0.0 {
                for v in &mut column {
                    *v = (*v - mean) / deviation;
                }
            } else {
                column.fill(0.0);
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
        let null = if skip_reason.is_some() {
            let mut skipped = Null::at(vec![0.0; width], &y, &rows, None, &everyone);
            skipped.weight.fill(0.0);
            skipped
        } else {
            let fitted = match kind {
                TraitKind::CaseControl => Null::fit(&y, &rows, None, &vec![0.0; width], &everyone),
                TraitKind::Quantitative => Null::linear(&y, &rows, width, &everyone),
            };
            if fitted.is_none() && kind == TraitKind::Quantitative {
                return Err("no subject has a genotype, a phenotype and all covariates".to_owned());
            }
            match fitted {
                Some(n) => n,
                None if allow_skip => {
                    skip_reason = Some(TraitSkipReason::CovariateSeparation);
                    let mut skipped = Null::at(vec![0.0; width], &y, &rows, None, &everyone);
                    skipped.weight.fill(0.0);
                    skipped
                }
                None => {
                    return Err(sep::format_separation_error(
                        &y, &columns, used_names, &everyone,
                    ));
                }
            }
        };
        let case = |y: &f64| kind == TraitKind::Quantitative || *y > 0.5;
        let groups = [
            plane_of(y.iter().map(|y| !y.is_nan() && case(y))),
            plane_of(y.iter().map(|y| !y.is_nan() && !case(y))),
        ];
        Ok(Self {
            groups,
            everyone: plane_of(y.iter().map(|y| !y.is_nan())),
            y_sum: y.iter().filter(|y| !y.is_nan()).sum(),
            kind,
            y,
            rows: Arc::new(rows),
            views: Arc::default(),
            width,
            cases,
            controls,
            null,
            relatives: None,
            screen: OnceLock::new(),
            faster: OnceLock::new(),
            orders: OnceLock::new(),
            skip_reason,
            allow_skip,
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

    pub(crate) fn is_case(&self, y: f64) -> bool {
        self.kind == TraitKind::Quantitative || y > 0.5
    }

    /// Effect of a dosage on a quantitative trait. `None` if covariates explain the trait.
    pub(crate) fn slope(
        &self,
        null: &Null,
        dosage: &Coded<'_>,
        found: Option<Projection>,
    ) -> Option<Slope> {
        let found = found.or_else(|| null.project(&dosage.others, &self.rows))?;
        let variance = found.variance()?;
        let subjects = null.precisions().iter().filter(|p| **p > 0.0).count();
        let freedom = usize_to_f64(subjects) - usize_to_f64(self.width) - 1.0;
        let (left, residuals) = (null.squares(), StudentT::new(freedom));
        (freedom > 0.0 && left > 0.0).then(|| slope_of(variance, found.score, left, &residuals))
    }

    /// Whether the traits have the same subjects and covariates.
    pub(crate) fn is_like(&self, other: &Self) -> bool {
        self.skip_reason.is_none()
            && other.skip_reason.is_none()
            && self.kind == other.kind
            && self.everyone == other.everyone
            && self.rows == other.rows
    }

    /// Fits the trait with the covariance of relatives. The polygenic part is estimated.
    ///
    /// # Errors
    /// Returns what prevents a fit.
    pub(crate) fn correct_for(&mut self, relatives: &Relatives) -> Result<RelativesReport, String> {
        if self.skip_reason.is_some() {
            return Ok(CaseControlCounts::skipped_relatives_report());
        }
        let Some(fitted) = self.fit_related(relatives, &taking_part(&self.y, &[]), None) else {
            if self.allow_skip {
                self.skip_reason = Some(TraitSkipReason::CovariateSeparation);
                self.null.weight.fill(0.0);
                return Ok(CaseControlCounts::skipped_relatives_report());
            }
            return Err(
                "the model with relatives has no solution; there may be too few cases for the \
                 covariates"
                    .to_owned(),
            );
        };
        self.null = fitted;
        (self.screen, self.faster) = (OnceLock::new(), OnceLock::new());
        self.orders = OnceLock::new();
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

    pub(crate) fn faster(&self) -> &Faster {
        self.faster.get_or_init(|| {
            let views = || Arc::new(Views::new(&self.rows, self.width));
            let views = Arc::clone(self.views.get_or_init(views));
            Faster::new(&self.null, &self.rows, views)
        })
    }

    /// The covariates alone, fitted without the subjects of `excluded` (ascending).
    pub(crate) fn null_without(&self, excluded: &[u32]) -> Option<Null> {
        if self.kind == TraitKind::CaseControl
            && let Some(null) = self
                .null
                .without(&self.y, &self.rows, self.faster(), excluded)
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
    pub(crate) fn effort(&self, groups: [u64; 2], carriers: u64) -> Effort {
        let [cases, controls] = groups;
        let predictors = u64::try_from(self.width).unwrap_or(u64::MAX);
        let few = cases.min(controls) < MIN_GROUP_PER_PREDICTOR.saturating_mul(predictors);
        let common = carriers.saturating_mul(SUBJECTS_PER_CARRIER);
        Effort {
            always_firth: few,
            visit_all: few || common > cases.saturating_add(controls),
        }
    }

    /// Score test or Firth's test of a dosage in a case-control trait. `None` if it is constant or
    /// explained by covariates. `found` are the products of `null` with the dosage if they are known.
    pub(crate) fn test(
        &self,
        null: &Null,
        dosage: &Coded<'_>,
        effort: Effort,
        found: Option<Projection>,
    ) -> Option<(CaseControlTest, Estimate)> {
        let effort = Effort {
            always_firth: effort.always_firth || !null.fitted,
            visit_all: effort.visit_all || !null.fitted || dosage.common > 0.0,
        };
        let found = if found.is_some() {
            found
        } else if null.fitted {
            null.project(&dosage.others, &self.rows)
        } else {
            // Residuals add up to 0 only at the maximum.
            null.project(&self.uncoded(dosage), &self.rows)
        }?;
        let (score, variance) = (found.score, found.variance()?);
        if let Some(estimate) = score_test(effort, score, variance) {
            return Some((CaseControlTest::Score, estimate));
        }
        // Without some subjects, their relatives have other polygenic effects.
        if effort.visit_all
            && std::ptr::eq(null, &raw const self.null)
            && let Some(mut estimate) = self.near(dosage, &[], None)
        {
            self.allow_for_relatives(&mut estimate, null, dosage, variance)?;
            return Some((CaseControlTest::Firth, estimate));
        }
        // Leaving out subjects hardly moves these.
        let mut starts: Vec<&[f64]> = Vec::with_capacity(2);
        if effort.always_firth
            && let Some(screen) = self.screen()
        {
            starts.push(&screen.step);
        }
        if null.fitted && self.null.fitted {
            starts.push(&self.null.penalty(&self.rows).step);
        } else {
            starts.push(&[]);
        }
        let mut estimate = self
            .likelihood(null, dosage, effort.visit_all)?
            .maximise(&starts)?;
        self.allow_for_relatives(&mut estimate, null, dosage, variance)?;
        Some((CaseControlTest::Firth, estimate))
    }

    /// Firth's test with fixed covariate effects, if the trait has too few cases or controls for score
    /// tests. `None` if only [`Self::test`] can tell. `gone` are the subjects to leave out.
    pub(crate) fn approximate(
        &self,
        dosage: &Coded<'_>,
        groups: [u64; 2],
        gone: &[u32],
    ) -> Option<Estimate> {
        let [cases, controls] = groups;
        let enough = cases.saturating_add(controls) >= MIN_SUBJECTS_TO_SCREEN;
        if !enough || !self.effort(groups, 0).always_firth {
            return None;
        }
        let screen = self.screen()?;
        screen.test(&screen.allele(&self.faster().views.blocks, &self.rows, dosage, gone)?)
    }

    pub(crate) fn screen(&self) -> Option<&Screen> {
        if !self.null.fitted {
            return None;
        }
        let screen = self
            .screen
            .get_or_init(|| Screen::new(&self.null, &self.y, &self.rows));
        screen.as_ref()
    }

    /// The result of [`Self::approximate`] if that is all this allele needs.
    pub(crate) fn settled(
        &self,
        mut estimate: Estimate,
        null: Option<&Null>,
        dosage: &Coded<'_>,
        found: Option<&Projection>,
    ) -> Option<Estimate> {
        if self.relatives.is_some() {
            let null = null?;
            let variance = match found {
                Some(found) => found.variance(),
                None => null.project(&dosage.others, &self.rows)?.variance(),
            };
            self.allow_for_relatives(&mut estimate, null, dosage, variance?)?;
        }
        (chi_square_1_tail(estimate.z * estimate.z) >= EXACT_BELOW).then_some(estimate)
    }

    /// The likelihood takes the polygenic effects as known. The score has the same value with and
    /// without this, so that the ratio of its variances corrects the statistic. `variance` is that
    /// with relatives.
    fn allow_for_relatives(
        &self,
        estimate: &mut Estimate,
        null: &Null,
        dosage: &Coded<'_>,
        variance: f64,
    ) -> Option<()> {
        if null.relatives.is_some() {
            let known = null.project_without_relatives(&dosage.others, &self.rows)?;
            let ratio = known.left() / variance;
            estimate.beta *= ratio;
            estimate.se *= ratio.sqrt();
            estimate.z *= ratio.sqrt();
        }
        Some(())
    }

    /// Subjects with a dosage other than 0 that are not left out of the trait. Those without a
    /// genotype are not told apart, but have no weight.
    fn uncoded(&self, dosage: &Coded<'_>) -> Vec<(usize, f64)> {
        let dosages = self.dosages(dosage).into_iter().enumerate();
        dosages.filter(|(_, x)| *x != 0.0).collect()
    }

    /// The dosage of every subject; `common` for those without a genotype.
    fn dosages(&self, dosage: &Coded<'_>) -> Vec<f64> {
        let mut out = vec![dosage.common; self.y.len()];
        for &(s, difference) in dosage.others.iter() {
            if let Some(out) = out.get_mut(s) {
                *out += difference;
            }
        }
        out
    }

    fn likelihood(&self, null: &Null, dosage: &Coded<'_>, visit_all: bool) -> Option<Penalised> {
        let width = self.width.saturating_add(1);
        let mut out = Penalised::new(width);
        if visit_all {
            let dosages = self.dosages(dosage);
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
        for &(s, dosage) in dosage.others.iter() {
            let row = self.row(s);
            let (weight, slope) = (
                null.weight.get(s)?,
                null.residual.get(s)? + penalty.slopes.get(s)?,
            );
            let subject = (*null.eta.get(s)?, *self.y.get(s)?);
            out.visit_apart(row, dosage, subject, *weight, slope);
        }
        Some(out)
    }
}
