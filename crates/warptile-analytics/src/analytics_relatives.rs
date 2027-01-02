//! Covariance of traits between relatives, for association tests in cohorts with families.
//!
//! A trait is the sum of covariate effects, a polygenic effect with the covariance `s K`, where `K`
//! holds twice the kinship, and independent noise. Only relatives share a part of `K`, so that it
//! falls into one block per group of them. Small blocks are inverted exactly. A test of an allele then
//! needs, besides the sums over its carriers, only the pairs of carriers who are relatives. Large
//! groups are chains of relatives of relatives. Their inverse would have an entry for every pair, but
//! their factor is sparse, and as exact ([`crate::analytics_sparse`]).
//!
//! The polygenic variance is estimated once per trait without the alleles, by restricted maximum
//! likelihood. For case-control traits this alternates with a linearisation of the logistic model
//! (penalised quasi-likelihood, as in GMMAT, Chen et al. 2016).

use std::collections::BTreeMap;
use std::sync::Arc;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_case_control::Trait;
use crate::analytics_clans::{Clan, ClanPrecision};
use crate::analytics_genes::GenePlan;
use crate::analytics_gwas::GwasPlan;
use crate::analytics_least::least;
use crate::analytics_linalg::{
    cholesky, dot, large_inverse_from_factor, solve_lower, solve_lower_transposed,
};
use crate::analytics_loco_memory::half_of_free_memory;
use crate::analytics_null::Null;

/// Larger groups of relatives get a sparse factor instead of an inverse.
const MAX_INVERTED: usize = 128;
/// Largest share of the polygenic effect in the variance.
const MAX_SHARE: f64 = 0.99;
const MAX_ROUNDS: usize = 100;

/// Two related subjects, as indices into the live subjects, and their kinship.
pub type RelatedPair = (u32, u32, f64);

/// Estimate for one trait in a cohort with relatives.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RelativesReport {
    /// Subjects of the trait who have a relative among them.
    pub subjects_with_relatives: usize,
    /// Subjects in the largest group of relatives.
    pub largest_group: usize,
    /// Polygenic part of the variance, for case-control traits on the scale of the liability with
    /// logistic noise.
    pub polygenic_share: f64,
    /// Linear-algebra backend used for large kinship components (`"cholesky"` or `"pcg"`).
    pub backend: String,
    /// Number of deterministic SLQ probes when the matrix-free PCG backend is active.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pcg_slq_probes: Option<usize>,
}

/// Groups of relatives.
#[derive(Debug, Clone, Default)]
pub(crate) struct Relatives {
    groups: Vec<Group>,
    pub(crate) clans: Vec<Arc<Clan>>,
    grouped: Vec<bool>,
    /// Memory budget captured once when constructing `Relatives` so backend selection is stable
    /// across all LOCO contigs and traits in a run.
    memory_budget: u64,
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
    /// Per subject, 0 for those left out. Those of large groups are not known before the last step of a
    /// fit.
    pub(crate) diagonal: Vec<f64>,
    /// Per subject, the relatives and the entries off the diagonal.
    pub(crate) links: Vec<Vec<(usize, f64)>>,
    /// What replaces `links` in large groups.
    pub(crate) clans: Arc<Vec<ClanPrecision>>,
    /// The product with the covariates, by subject.
    pub(crate) rows: Vec<f64>,
    /// Cholesky factor of the information on the covariates.
    pub(crate) lower: Vec<Vec<f64>>,
    /// Residual sum of squares by this metric.
    pub(crate) squares: f64,
    /// Polygenic variance: the share of a quantitative trait, or its size for a case-control trait.
    pub(crate) polygenic: f64,
    log_determinant: f64,
}

/// Subjects of a group, the inverse of their covariance, and the logarithm of its determinant.
type Inverse = (Vec<usize>, Vec<Vec<f64>>, f64);

/// Captures half of currently available system memory once per run so all LOCO contigs share
/// an identical Cholesky-vs-PCG threshold (`#51 A-H2`).
#[must_use]
pub fn relatives_memory_budget() -> u64 {
    half_of_free_memory()
}

impl GwasPlan {
    /// Accounts for the covariance between relatives in every trait. Missing genotypes then get the
    /// expected dosage, as gene tests do.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on traits of [`crate::AnalyticsEngine::gwas_plan`],
    /// on groups of relatives that need too much memory, and if a model has no solution.
    pub fn correct_for_relatives(
        &mut self,
        pairs: &[RelatedPair],
    ) -> Result<Vec<RelativesReport>, CoreError> {
        self.correct_for_relatives_with_budget(pairs, relatives_memory_budget())
    }

    /// Like [`Self::correct_for_relatives`], using a caller-captured `memory_budget` so LOCO
    /// contigs never flip between sparse Cholesky and PCG mid-run.
    ///
    /// # Errors
    /// Same as [`Self::correct_for_relatives`].
    pub fn correct_for_relatives_with_budget(
        &mut self,
        pairs: &[RelatedPair],
        memory_budget: u64,
    ) -> Result<Vec<RelativesReport>, CoreError> {
        let mut relatives = Relatives::new(pairs, self.index.subjects.len());
        relatives.memory_budget = memory_budget;
        self.related_model_mut()?.correct_for(&relatives)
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
        self.correct_for_relatives_with_budget(pairs, relatives_memory_budget())
    }

    /// Like [`Self::correct_for_relatives`], using a caller-captured `memory_budget`.
    ///
    /// # Errors
    /// Same as [`GwasPlan::correct_for_relatives`].
    pub fn correct_for_relatives_with_budget(
        &mut self,
        pairs: &[RelatedPair],
        memory_budget: u64,
    ) -> Result<Vec<RelativesReport>, CoreError> {
        let mut relatives = Relatives::new(pairs, self.index.subjects.len());
        relatives.memory_budget = memory_budget;
        relatives.correct(&mut self.traits)
    }
}

impl Relatives {
    /// Fits `traits` with the covariance.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a model has no solution, or if the memory is not enough.
    pub(crate) fn correct(&self, traits: &mut [Trait]) -> Result<Vec<RelativesReport>, CoreError> {
        let budget = if self.memory_budget > 0 {
            self.memory_budget
        } else {
            half_of_free_memory()
        };
        Clan::fit_or_use_pcg(&self.clans, traits.len(), budget)?;
        let traits = traits.par_iter_mut().enumerate();
        let reports = traits.map(|(i, t)| {
            let report = t.correct_for(self);
            let column = i.saturating_add(1);
            report.map_err(|e| CoreError::Codec(format!("trait column {column}: {e}")))
        });
        reports.collect()
    }

    /// Sorts related subjects into groups.
    pub(crate) fn new(pairs: &[RelatedPair], subjects: usize) -> Self {
        Self::with_limit(pairs, subjects, MAX_INVERTED)
    }

    /// `inverted`: the most members of a group that gets an inverse.
    pub(crate) fn with_limit(pairs: &[RelatedPair], subjects: usize, inverted: usize) -> Self {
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
            grouped: vec![false; subjects],
            memory_budget: half_of_free_memory(),
            ..Self::default()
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
            members.sort_unstable();
            if members.len() > inverted {
                out.clans.push(Arc::new(Clan::new(members, &neighbours)));
                continue;
            }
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
        out
    }

    /// The members of each group.
    fn members(&self) -> impl Iterator<Item = &[usize]> {
        let small = self.groups.iter().map(|group| group.members.as_slice());
        small.chain(self.clans.iter().map(|clan| clan.members.as_slice()))
    }

    pub(crate) fn report(&self, y: &[f64], null: &Null) -> RelativesReport {
        let takes_part = |s: &&usize| y.get(**s).is_some_and(|y| !y.is_nan());
        let sizes = self.members().map(|g| g.iter().filter(takes_part).count());
        let sizes: Vec<usize> = sizes.filter(|n| *n > 1).collect();
        let polygenic = null.relatives.as_ref().map_or(0.0, |p| p.polygenic);
        // The variance of the logistic distribution is pi^2 / 3.
        let noise = std::f64::consts::PI.powi(2) / 3.0;
        let uses_pcg = self.clans.iter().any(|c| c.uses_pcg());
        RelativesReport {
            subjects_with_relatives: sizes.iter().sum(),
            largest_group: sizes.iter().max().copied().unwrap_or(1),
            polygenic_share: if null.relatives.as_ref().is_some_and(|p| p.squares > 0.0) {
                polygenic
            } else {
                polygenic / (polygenic + noise)
            },
            backend: if uses_pcg {
                "pcg".to_owned()
            } else {
                "cholesky".to_owned()
            },
            pcg_slq_probes: uses_pcg.then_some(crate::analytics_pcg::SLQ_PROBES),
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
        let used = |s: &usize| noise.get(*s).is_some_and(|n| *n > 0.0);
        let blocks: Vec<Option<Inverse>> = self
            .groups
            .par_iter()
            .map(|group| {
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
                Some((members, large_inverse_from_factor(&lower), log_determinant))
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
        let clans = self.clans.iter().map(|c| c.precision(noise, polygenic));
        let clans: Vec<ClanPrecision> = clans.collect::<Option<_>>()?;
        for clan in &clans {
            out.log_determinant += clan.log_determinant();
            for &s in clan.members().iter().filter(|s| used(s)) {
                *out.diagonal.get_mut(s)? = f64::NAN;
            }
        }
        out.clans = Arc::new(clans);
        Some(out)
    }

    /// No polygenic effect if none of the subjects are related, as it could not be told from noise.
    fn none_without_relatives(&self, taking_part: &[bool]) -> Option<f64> {
        let takes_part = |s: &&usize| taking_part.get(**s) == Some(&true);
        let related = self
            .members()
            .any(|g| g.iter().filter(takes_part).count() > 1);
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
        if plain.squares() <= 0.0 {
            return Some(plain);
        }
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
            None => least(MAX_SHARE, None, |share| at(share).as_ref().map(deviance)),
        };
        let (mut precision, coefficients, residual) = at(share)?;
        precision.finish()?;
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
        let mut near = None;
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
                let share = least(0.95, near, |share| {
                    let (p, _, _) = at(size_of(share))?;
                    Some(p.log_determinant + p.information_determinant() + p.squares)
                });
                // The next round moves it less.
                let moved = near.map_or(0.05, |(last, _)| (share - last).abs());
                near = Some((share, moved.max(1e-4)));
                size_of(share)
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
                precision.finish()?;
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
        for clan in &self.clans {
            clan.add_effect(size, scaled, out);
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
        let by_clans = self.product_of_clans(rows, width)?;
        self.rows = Vec::with_capacity(rows.len());
        let mut information: Vec<Vec<f64>> = (1..=width).map(|len| vec![0.0; len]).collect();
        let mut products = vec![0.0; width];
        let mut weighted = vec![0.0; width];
        let subjects = self.diagonal.iter().zip(&self.links).enumerate();
        for (s, (diagonal, links)) in subjects {
            if diagonal.is_nan() {
                let start = s.saturating_mul(width);
                weighted.copy_from_slice(by_clans.get(start..start.saturating_add(width))?);
            } else {
                for (sum, x) in weighted.iter_mut().zip(row(s)) {
                    *sum = diagonal * x;
                }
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
        let by_clans = self.product_of_clans(&left, 1)?;
        let scaled = left.iter().zip(&self.diagonal).zip(&self.links).enumerate();
        let scaled: Vec<f64> = scaled
            .map(|(s, ((left_here, diagonal), links))| {
                if diagonal.is_nan() {
                    return by_clans.get(s).copied().unwrap_or(f64::NAN);
                }
                let others = links.iter().filter_map(|(s, v)| Some(left.get(*s)? * v));
                left_here.mul_add(*diagonal, others.sum())
            })
            .collect();
        self.squares = dot(&left, &scaled);
        Some((self, coefficients, scaled))
    }

    /// The product of the inverse covariance of large groups with some columns, by subject. Empty
    /// without such groups.
    fn product_of_clans(&self, columns: &[f64], width: usize) -> Option<Vec<f64>> {
        if self.clans.is_empty() {
            return Some(Vec::new());
        }
        let mut out = vec![0.0; columns.len()];
        for clan in self.clans.iter() {
            clan.add_product(columns, width, &self.diagonal, &mut out)?;
        }
        Some(out)
    }

    /// Prepares the tests of alleles.
    fn finish(&mut self) -> Option<()> {
        let diagonal = &mut self.diagonal;
        let clans = Arc::make_mut(&mut self.clans).iter_mut();
        clans.map(|clan| clan.finish(diagonal)).collect()
    }

    fn information_determinant(&self) -> f64 {
        let pivots = self.lower.iter().filter_map(|row| row.last());
        2.0 * pivots.map(|v| v.ln()).sum::<f64>()
    }
}

impl Null {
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
    /// `entries` are subject, column and value, ascending. Returns `None` if a PCG solve fails.
    pub(crate) fn add_relatives(
        &self,
        entries: &[(usize, usize, f64)],
        covariance: &mut [Vec<f64>],
    ) -> Option<()> {
        let Some(precision) = &self.relatives else {
            return Some(());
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
        for clan in precision.clans.iter() {
            clan.add_products(entries, &precision.diagonal, covariance)?;
        }
        Some(())
    }
}
