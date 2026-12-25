//! Covariance of traits between relatives, for association tests in cohorts with families.
//!
//! A trait is the sum of covariate effects, a polygenic effect with the covariance `s K`, where `K`
//! holds twice the kinship, and independent noise. Only relatives share a part of `K`, so that it
//! falls into one block per group of them. All blocks are inverted exactly. A test of an allele then
//! needs, besides the sums over its carriers, only the pairs of carriers who are relatives.
//!
//! The polygenic variance is estimated once per trait without the alleles, by restricted maximum
//! likelihood. For case-control traits this alternates with a linearisation of the logistic model
//! (penalised quasi-likelihood, as in GMMAT, Chen et al. 2016).

use std::collections::BTreeMap;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_case_control::Trait;
use crate::analytics_genes::GenePlan;
use crate::analytics_gwas::GwasPlan;
use crate::analytics_linalg::{
    MAX_INFLATION, cholesky, dot, inverse_from_factor, solve_lower, solve_lower_transposed,
};
use crate::analytics_null::Null;

/// Larger groups of relatives would take too long to invert.
const MAX_GROUP: usize = 2_000;
/// Largest share of the polygenic effect in the variance.
const MAX_SHARE: f64 = 0.99;
const MAX_ROUNDS: usize = 100;

/// Two related subjects, as indices into the live subjects, and their kinship.
pub type RelatedPair = (u32, u32, f64);

/// Estimate for one trait in a cohort with relatives.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RelativesReport {
    /// Subjects of the trait who have a relative among them.
    pub subjects_with_relatives: usize,
    /// Subjects in the largest group of relatives.
    pub largest_group: usize,
    /// Polygenic part of the variance, for case-control traits on the scale of the liability with
    /// logistic noise.
    pub polygenic_share: f64,
}

/// Groups of relatives.
#[derive(Debug, Clone, Default)]
pub(crate) struct Relatives {
    groups: Vec<Group>,
    grouped: Vec<bool>,
}

#[derive(Debug, Clone)]
struct Group {
    members: Vec<usize>,
    /// Lower rows of twice the kinship, with a diagonal of 1.
    shared: Vec<Vec<f64>>,
}

/// Inverse covariance of the subjects of a trait, up to a factor for quantitative traits, and the
/// covariates fitted with it.
#[derive(Debug, Clone, Default)]
pub(crate) struct Precision {
    /// Per subject, 0 for those left out.
    pub(crate) diagonal: Vec<f64>,
    /// Per subject, the relatives and the entries off the diagonal.
    pub(crate) links: Vec<Vec<(usize, f64)>>,
    /// The product with the covariates, by subject.
    rows: Vec<f64>,
    /// Cholesky factor of the information on the covariates.
    lower: Vec<Vec<f64>>,
    /// Residual sum of squares by this metric.
    pub(crate) squares: f64,
    /// Polygenic variance: the share of a quantitative trait, or its size for a case-control trait.
    pub(crate) polygenic: f64,
    log_determinant: f64,
}

/// Subjects of a group, the inverse of their covariance, and the logarithm of its determinant.
type Inverse = (Vec<usize>, Vec<Vec<f64>>, f64);

/// Products of a dosage with a trait and its covariates.
pub(crate) struct Projection {
    pub(crate) score: f64,
    /// Squared length of the dosage before covariates are removed.
    pub(crate) total: f64,
    /// The part that the covariates explain is the square of this vector.
    pub(crate) explained: Vec<f64>,
}

impl Projection {
    /// Variance of the score in units of the residual variance.
    pub(crate) fn left(&self) -> f64 {
        self.total - dot(&self.explained, &self.explained)
    }

    /// The same, `None` if the covariates explain the genotype (almost) completely. A constant
    /// genotype is explained by the intercept. That the intercept explains much of a common allele is
    /// no collinearity.
    pub(crate) fn variance(&self) -> Option<f64> {
        let variance = self.left();
        let first = self.explained.first().copied().unwrap_or(0.0);
        let centred = first.mul_add(-first, self.total);
        let usable = variance > 1e-9 * self.total && variance * MAX_INFLATION >= centred;
        usable.then_some(variance)
    }
}

impl GwasPlan {
    /// Accounts for the covariance between relatives in every trait. Missing genotypes then get the
    /// expected dosage, as gene tests do.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on traits of [`WarptileEngine::gwas_plan`](crate::WarptileEngine::gwas_plan),
    /// on groups of relatives that are too large, and if a model has no solution.
    pub fn correct_for_relatives(
        &mut self,
        pairs: &[RelatedPair],
    ) -> Result<Vec<RelativesReport>, CoreError> {
        let relatives = Relatives::new(pairs, self.index.subjects.len())?;
        correct(self.traits_mut()?, &relatives)
    }
}

impl GenePlan {
    /// Accounts for the covariance between relatives in every trait.
    ///
    /// # Errors
    /// Same as [`GwasPlan::correct_for_relatives`].
    pub fn correct_for_relatives(
        &mut self,
        pairs: &[RelatedPair],
    ) -> Result<Vec<RelativesReport>, CoreError> {
        let relatives = Relatives::new(pairs, self.index.subjects.len())?;
        correct(&mut self.traits, &relatives)
    }
}

fn correct(traits: &mut [Trait], relatives: &Relatives) -> Result<Vec<RelativesReport>, CoreError> {
    let traits = traits.par_iter_mut().enumerate();
    let reports = traits.map(|(i, t)| {
        let report = t.correct_for(relatives);
        report.map_err(|e| CoreError::Codec(format!("trait column {}: {e}", i.saturating_add(1))))
    });
    reports.collect()
}

impl Relatives {
    /// Sorts related subjects into groups.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on groups that are too large.
    pub(crate) fn new(pairs: &[RelatedPair], subjects: usize) -> Result<Self, CoreError> {
        let mut neighbours: BTreeMap<usize, BTreeMap<usize, f64>> = BTreeMap::new();
        for &(a, b, kinship) in pairs {
            let index = |v: u32| usize::try_from(v).ok().filter(|v| *v < subjects);
            let (Some(a), Some(b)) = (index(a), index(b)) else {
                continue;
            };
            if a != b && kinship > 0.0 {
                let shared = (2.0 * kinship).min(1.0);
                neighbours.entry(a).or_default().insert(b, shared);
                neighbours.entry(b).or_default().insert(a, shared);
            }
        }
        let mut out = Self {
            groups: Vec::new(),
            grouped: vec![false; subjects],
        };
        for &start in neighbours.keys() {
            let mut members = Vec::new();
            let mut open = vec![start];
            while let Some(member) = open.pop() {
                let Some(seen) = out.grouped.get_mut(member).filter(|seen| !**seen) else {
                    continue;
                };
                *seen = true;
                members.push(member);
                open.extend(neighbours.get(&member).into_iter().flat_map(BTreeMap::keys));
            }
            if members.is_empty() {
                continue;
            }
            if members.len() > MAX_GROUP {
                return Err(CoreError::Codec(format!(
                    "{} subjects are linked by relatives of relatives, and at most {MAX_GROUP} are \
                     possible. Use a larger kinship as the limit for relatives, or more positions to \
                     find them",
                    members.len()
                )));
            }
            members.sort_unstable();
            let shared = members.iter().enumerate().map(|(nth, a)| {
                let own = neighbours.get(a);
                let others = members.iter().take(nth);
                let shared = |b| own.and_then(|own| own.get(b)).copied().unwrap_or(0.0);
                others.map(shared).chain([1.0]).collect()
            });
            out.groups.push(Group {
                shared: shared.collect(),
                members,
            });
        }
        Ok(out)
    }

    pub(crate) fn report(&self, y: &[f64], null: &Null) -> RelativesReport {
        let takes_part = |s: &&usize| y.get(**s).is_some_and(|y| !y.is_nan());
        let sizes = self
            .groups
            .iter()
            .map(|g| g.members.iter().filter(takes_part).count());
        let sizes: Vec<usize> = sizes.filter(|n| *n > 1).collect();
        let polygenic = null.relatives.as_ref().map_or(0.0, |p| p.polygenic);
        // The variance of the logistic distribution is pi^2 / 3.
        let noise = std::f64::consts::PI.powi(2) / 3.0;
        RelativesReport {
            subjects_with_relatives: sizes.iter().sum(),
            largest_group: sizes.iter().max().copied().unwrap_or(1),
            polygenic_share: if null.relatives.as_ref().is_some_and(|p| p.squares > 0.0) {
                polygenic
            } else {
                polygenic / (polygenic + noise)
            },
        }
    }

    /// Inverts `noise + polygenic K` for the subjects with noise. `None` if it is no covariance.
    fn precision(&self, noise: &[f64], polygenic: f64) -> Option<Precision> {
        let mut out = Precision {
            diagonal: vec![0.0; noise.len()],
            links: vec![Vec::new(); noise.len()],
            polygenic,
            ..Precision::default()
        };
        let alone = noise.iter().zip(&self.grouped).zip(&mut out.diagonal);
        for ((noise, _), diagonal) in
            alone.filter(|((noise, grouped), _)| **noise > 0.0 && !**grouped)
        {
            *diagonal = (noise + polygenic).recip();
            out.log_determinant += (noise + polygenic).ln();
        }
        let blocks: Vec<Option<Inverse>> = self
            .groups
            .par_iter()
            .map(|group| {
                let used = |s: &usize| noise.get(*s).is_some_and(|n| *n > 0.0);
                let kept: Vec<bool> = group.members.iter().map(used).collect();
                let members: Vec<usize> = group.members.iter().copied().filter(used).collect();
                let rows = group.shared.iter().zip(&kept).filter(|(_, kept)| **kept);
                let rows: Vec<Vec<f64>> = rows
                    .zip(&members)
                    .map(|((row, _), member)| {
                        let values = row.iter().zip(&kept).filter(|(_, kept)| **kept);
                        let mut row: Vec<f64> = values.map(|(v, _)| v * polygenic).collect();
                        if let (Some(own), Some(noise)) = (row.last_mut(), noise.get(*member)) {
                            *own += noise;
                        }
                        row
                    })
                    .collect();
                let lower = cholesky(&rows, 1e-9)?;
                let pivots = lower.iter().filter_map(|row| row.last());
                let log_determinant = 2.0 * pivots.map(|v| v.ln()).sum::<f64>();
                Some((members, inverse_from_factor(&lower), log_determinant))
            })
            .collect();
        for block in blocks {
            let (members, inverse, log_determinant) = block?;
            out.log_determinant += log_determinant;
            for (row, &a) in inverse.iter().zip(&members) {
                for (value, &b) in row.iter().zip(&members) {
                    if a == b {
                        *out.diagonal.get_mut(a)? = *value;
                    } else {
                        out.links.get_mut(a)?.push((b, *value));
                        out.links.get_mut(b)?.push((a, *value));
                    }
                }
            }
        }
        for links in &mut out.links {
            links.sort_unstable_by_key(|link| link.0);
        }
        Some(out)
    }

    /// No polygenic effect if none of the subjects are related, as it could not be told from noise.
    fn none_without_relatives(&self, taking_part: &[bool]) -> Option<f64> {
        let takes_part = |s: &&usize| taking_part.get(**s) == Some(&true);
        let mut groups = self.groups.iter();
        let related = groups.any(|g| g.members.iter().filter(takes_part).count() > 1);
        (!related).then_some(0.0)
    }

    /// Fits a quantitative trait for the subjects of `taking_part`. The polygenic share is estimated
    /// unless `share` gives it. `None` without subjects.
    pub(crate) fn linear(
        &self,
        y: &[f64],
        rows: &[f64],
        width: usize,
        taking_part: &[bool],
        share: Option<f64>,
    ) -> Option<Null> {
        let plain = Null::linear(y, rows, width, taking_part)?;
        let count = taking_part.iter().filter(|part| **part).count();
        let freedom = usize_to_f64(count) - usize_to_f64(width);
        let at = |share: f64| {
            let noise = taking_part
                .iter()
                .map(|part| if *part { 1.0 - share } else { 0.0 });
            let precision = self.precision(&noise.collect::<Vec<_>>(), share)?;
            precision.fit(y, rows, width)
        };
        // Up to a constant, minus twice the restricted likelihood.
        let deviance = |(p, _, _): &(Precision, Vec<f64>, Vec<f64>)| {
            p.log_determinant + p.information_determinant() + freedom * p.squares.ln()
        };
        let share = share.or_else(|| self.none_without_relatives(taking_part));
        let share = match share {
            Some(share) => share,
            None if freedom <= 0.0 => 0.0,
            None => least(MAX_SHARE, |share| at(share).as_ref().map(deviance)),
        };
        let (precision, coefficients, residual) = at(share)?;
        Some(Null {
            coefficients,
            residual,
            weight: precision.diagonal.clone(),
            relatives: Some(Box::new(precision)),
            ..plain
        })
    }

    /// Fits a case-control trait. Without a maximum of the likelihood the result is `None`.
    pub(crate) fn logistic(
        &self,
        y: &[f64],
        rows: &[f64],
        start: &Null,
        taking_part: &[bool],
        polygenic: Option<f64>,
    ) -> Option<Null> {
        let width = start.coefficients.len();
        let mut polygenic = polygenic.or_else(|| self.none_without_relatives(taking_part));
        let mut effect = vec![0.0; y.len()];
        let mut null = Null::fit(y, rows, Some(&effect), &start.coefficients, taking_part)?;
        let mut before = f64::INFINITY;
        for _ in 0..MAX_ROUNDS {
            // The trait on the scale of the linear predictor, with the variance of its noise.
            let noise: Vec<f64> = null
                .weight
                .iter()
                .zip(taking_part)
                .map(|(weight, part)| if *part { weight.recip() } else { 0.0 })
                .collect();
            let working = null.eta.iter().zip(&null.residual).zip(&noise);
            let working: Vec<f64> = working
                .map(|((eta, residual), noise)| {
                    if *noise > 0.0 {
                        eta + residual * noise
                    } else {
                        0.0
                    }
                })
                .collect();
            let at = |size: f64| self.precision(&noise, size)?.fit(&working, rows, width);
            let size_of = |share: f64| share / (1.0 - share);
            let size = polygenic.unwrap_or_else(|| {
                size_of(least(0.95, |share| {
                    let (p, _, _) = at(size_of(share))?;
                    Some(p.log_determinant + p.information_determinant() + p.squares)
                }))
            });
            let (precision, coefficients, scaled) = at(size)?;
            self.polygenic_effect(&scaled, size, &mut effect);
            // A step for the coefficients and the polygenic effects together. To fit one while the
            // other is fixed would take many more rounds.
            let next = Null::at(coefficients, y, rows, Some(&effect), taking_part);
            let moved = next.eta.iter().zip(&null.eta).filter(|(a, _)| !a.is_nan());
            let moved = moved.fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
            null = next;
            if polygenic.is_some() && moved < 1e-9 {
                // The information without relatives, at the same place.
                null = Null::fit(y, rows, Some(&effect), &null.coefficients, taking_part)?;
                let mut precision = precision;
                precision.squares = 0.0;
                null.relatives = Some(Box::new(precision));
                return Some(null);
            }
            // The search for the size has limited precision, so that it would never come to rest.
            if (size - before).abs() < 1e-6 * (1.0 + size) {
                polygenic = Some(size);
            }
            before = size;
        }
        None
    }

    /// `size K r`: the expected polygenic effect for residuals `r` in units of the covariance.
    fn polygenic_effect(&self, scaled: &[f64], size: f64, out: &mut [f64]) {
        for (out, r) in out.iter_mut().zip(scaled) {
            *out = size * r;
        }
        for group in &self.groups {
            for (row, &a) in group.shared.iter().zip(&group.members) {
                for (shared, &b) in row.iter().zip(&group.members).filter(|(_, b)| **b != a) {
                    let value = |s: usize| scaled.get(s).copied().unwrap_or(0.0);
                    let (to_a, to_b) = (size * shared * value(b), size * shared * value(a));
                    if let Some(out) = out.get_mut(a) {
                        *out += to_a;
                    }
                    if let Some(out) = out.get_mut(b) {
                        *out += to_b;
                    }
                }
            }
        }
    }
}

impl Precision {
    /// Generalised least squares. Returns also the coefficients, and the product of the inverse
    /// covariance with the residuals.
    fn fit(mut self, y: &[f64], rows: &[f64], width: usize) -> Option<(Self, Vec<f64>, Vec<f64>)> {
        let row = |s: usize| {
            let start = s.saturating_mul(width);
            rows.get(start..start.saturating_add(width))
                .unwrap_or_default()
        };
        self.rows = Vec::with_capacity(rows.len());
        let mut information: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
        let mut products = vec![0.0; width];
        let mut weighted = vec![0.0; width];
        let subjects = self.diagonal.iter().zip(&self.links).enumerate();
        for (s, (diagonal, links)) in subjects {
            for (sum, x) in weighted.iter_mut().zip(row(s)) {
                *sum = diagonal * x;
            }
            for (other, value) in links {
                for (sum, x) in weighted.iter_mut().zip(row(*other)) {
                    *sum += value * x;
                }
            }
            self.rows.extend_from_slice(&weighted);
            if *diagonal == 0.0 {
                continue;
            }
            let y = y.get(s)?;
            for ((line, product), x) in information.iter_mut().zip(&mut products).zip(&weighted) {
                *product += x * y;
                for (sum, other) in line.iter_mut().zip(row(s)) {
                    *sum += x * other;
                }
            }
        }
        let least = information.first()?.first()? * 1e-8;
        self.lower = cholesky(&information, least.max(f64::MIN_POSITIVE))?;
        let coefficients =
            solve_lower_transposed(&self.lower, &solve_lower(&self.lower, &products));
        let left: Vec<f64> = y
            .iter()
            .zip(&self.diagonal)
            .enumerate()
            .map(|(s, (y, d))| {
                if *d == 0.0 {
                    0.0
                } else {
                    y - dot(row(s), &coefficients)
                }
            })
            .collect();
        let scaled = left.iter().zip(&self.diagonal).zip(&self.links);
        let scaled: Vec<f64> = scaled
            .map(|((left_here, diagonal), links)| {
                let others = links.iter().filter_map(|(s, v)| Some(left.get(*s)? * v));
                left_here.mul_add(*diagonal, others.sum())
            })
            .collect();
        self.squares = dot(&left, &scaled);
        Some((self, coefficients, scaled))
    }

    fn information_determinant(&self) -> f64 {
        let pivots = self.lower.iter().filter_map(|row| row.last());
        2.0 * pivots.map(|v| v.ln()).sum::<f64>()
    }
}

impl Null {
    /// Products of a dosage. `carriers` are ascending, and `rows` the covariates by subject.
    pub(crate) fn project(&self, carriers: &[(usize, f64)], rows: &[f64]) -> Option<Projection> {
        let Some(precision) = &self.relatives else {
            return self.project_without_relatives(carriers, rows);
        };
        let mut along = vec![0.0; self.coefficients.len()];
        let (mut score, mut total) = (0.0, 0.0);
        for &(s, dosage) in carriers {
            score += self.residual.get(s)? * dosage;
            let mut around = 0.0;
            for (other, value) in precision.links.get(s)? {
                if let Ok(found) = carriers.binary_search_by_key(other, |c| c.0) {
                    around += value * carriers.get(found)?.1;
                }
            }
            total += dosage * precision.diagonal.get(s)?.mul_add(dosage, around);
            for (sum, x) in along.iter_mut().zip(self.row(&precision.rows, s)) {
                *sum += dosage * x;
            }
        }
        Some(Projection {
            score,
            total,
            explained: solve_lower(&precision.lower, &along),
        })
    }

    /// The same as if the polygenic effects were known.
    pub(crate) fn project_without_relatives(
        &self,
        carriers: &[(usize, f64)],
        rows: &[f64],
    ) -> Option<Projection> {
        let mut along = vec![0.0; self.coefficients.len()];
        let (mut score, mut total) = (0.0, 0.0);
        for &(s, dosage) in carriers {
            let weighted = self.weight.get(s)? * dosage;
            score += self.residual.get(s)? * dosage;
            total += weighted * dosage;
            for (sum, x) in along.iter_mut().zip(self.row(rows, s)) {
                *sum += weighted * x;
            }
        }
        Some(Projection {
            score,
            total,
            explained: solve_lower(&self.lower, &along),
        })
    }

    fn row<'a>(&self, rows: &'a [f64], subject: usize) -> &'a [f64] {
        let width = self.coefficients.len();
        let start = subject.saturating_mul(width);
        rows.get(start..start.saturating_add(width))
            .unwrap_or_default()
    }

    /// Residual sum of squares of a quantitative trait.
    pub(crate) fn squares(&self) -> f64 {
        let own = || dot(&self.residual, &self.residual);
        self.relatives.as_ref().map_or_else(own, |p| p.squares)
    }

    /// Diagonal of the inverse covariance by subject.
    pub(crate) fn precisions(&self) -> &[f64] {
        self.relatives
            .as_ref()
            .map_or(&self.weight, |p| &p.diagonal)
    }

    pub(crate) fn precision(&self, subject: usize) -> Option<f64> {
        self.precisions().get(subject).copied()
    }

    /// Adds the products of different subjects to the covariance of columns, given by its lower rows.
    /// `entries` are subject, column and value, ascending.
    pub(crate) fn add_relatives(
        &self,
        entries: &[(usize, usize, f64)],
        covariance: &mut [Vec<f64>],
    ) {
        let Some(precision) = &self.relatives else {
            return;
        };
        for own in entries.chunk_by(|a, b| a.0 == b.0) {
            let subject = own.first().map_or(0, |e| e.0);
            let links = precision.links.get(subject).into_iter().flatten();
            // Every pair counts once here and stands for both orders.
            for (other, value) in links.filter(|(other, _)| *other > subject) {
                let first = entries.partition_point(|e| e.0 < *other);
                let others = entries.iter().skip(first).take_while(|e| e.0 == *other);
                for (_, j, b) in others {
                    for (_, i, a) in own {
                        let both = if i == j { 2.0 } else { 1.0 };
                        let line = covariance.get_mut(*i.max(j));
                        if let Some(sum) = line.and_then(|line| line.get_mut(*i.min(j))) {
                            *sum += both * value * a * b;
                        }
                    }
                }
            }
        }
    }
}

/// Where `deviance` is least between 0 and `end`; points where it is `None` are not possible.
fn least(end: f64, deviance: impl Fn(f64) -> Option<f64>) -> f64 {
    const STEPS: u32 = 10;
    let value = |x: f64| deviance(x).filter(|v| !v.is_nan()).unwrap_or(f64::INFINITY);
    let grid = |i: u32| end * u64_to_f64(u64::from(i)) / f64::from(STEPS);
    let mut best = (0, f64::INFINITY);
    for i in 0..=STEPS {
        let found = value(grid(i));
        if found < best.1 {
            best = (i, found);
        }
    }
    let (mut low, mut high) = (
        grid(best.0.saturating_sub(1)),
        grid((best.0 + 1).min(STEPS)),
    );
    // Golden section search.
    let ratio = 0.5 * (5.0_f64.sqrt() - 1.0);
    let (mut a, mut b) = (high - ratio * (high - low), low + ratio * (high - low));
    let (mut at_a, mut at_b) = (value(a), value(b));
    while high - low > 1e-7 {
        if at_a <= at_b {
            (high, b, at_b) = (b, a, at_a);
            a = high - ratio * (high - low);
            at_a = value(a);
        } else {
            (low, a, at_a) = (a, b, at_b);
            b = low + ratio * (high - low);
            at_b = value(b);
        }
    }
    let middle = f64::midpoint(low, high);
    // At a border the search only comes close.
    if best.0 == 0 && best.1 <= value(middle) {
        0.0
    } else {
        middle
    }
}
