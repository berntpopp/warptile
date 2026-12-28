//! Groups of reference people among principal components, and to which of them a person is similar.
//!
//! Each population is a normal distribution whose mean and covariance come from its reference people. The
//! covariance is drawn towards that of all populations as if [`SHARED`] people more had been seen, so
//! that a small population gets a stable shape. As both are estimates, a new person of the
//! population follows a Student t distribution, which is wider for fewer reference people. The error
//! that missing genotypes lead to widens it further.

use std::f64::consts::PI;

use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_linalg::{cholesky, solve_lower};
use crate::analytics_stats::{ln_gamma, regularized_beta};

/// How many people the covariance of all populations counts for in that of one.
const SHARED: f64 = 30.0;
/// Fewest reference people of a population.
const FEWEST: usize = 5;

/// A reference person: the wide group and the population within, and the place.
#[derive(Debug, Clone, Copy)]
pub struct AncestryReference<'a> {
    pub group: &'a str,
    pub population: &'a str,
    pub scores: &'a [f64],
}

#[derive(Debug)]
struct Population {
    group: usize,
    mean: Vec<f64>,
    /// Lower rows of the covariance of a new person.
    covariance: Vec<Vec<f64>>,
    /// Cached Cholesky factor of `covariance` for the zero-variance case.
    lower: Vec<Vec<f64>>,
    /// Sum of log diagonal entries of `lower`.
    log_det: f64,
    /// Constant terms of the log t-density (independent of `scores` and `variances`).
    log_const: f64,
    freedom: f64,
}

/// Reference populations among the first components.
#[derive(Debug)]
pub struct AncestryModel {
    /// Names of the wide groups in alphabetical order.
    pub groups: Vec<String>,
    /// Names of the populations, by group and then in alphabetical order.
    pub populations: Vec<String>,
    /// Components that are used.
    pub components: usize,
    classes: Vec<Population>,
}

/// How similar a person is to the reference groups.
#[derive(Debug, Clone, PartialEq)]
pub struct AncestryPlace {
    /// Probability of each group, if the person belongs to one of them. All groups are equally likely
    /// before, and so are the populations of a group.
    pub groups: Vec<f64>,
    /// Probability of each population, likewise.
    pub populations: Vec<f64>,
    /// For each group, the share of people of its nearest population that lie as far from its mean
    /// as this person, or farther. Near 0 for a person outside of the group.
    pub typical: Vec<f64>,
}

/// Lower rows of the sum of the products of the deviations from the mean.
fn scatter(rows: &[&[f64]], mean: &[f64]) -> Vec<Vec<f64>> {
    let mut sums: Vec<Vec<f64>> = (1..=mean.len()).map(|n| vec![0.0; n]).collect();
    for row in rows {
        let apart: Vec<f64> = row.iter().zip(mean).map(|(x, m)| x - m).collect();
        for (sums, a) in sums.iter_mut().zip(&apart) {
            for (sum, b) in sums.iter_mut().zip(&apart) {
                *sum += a * b;
            }
        }
    }
    sums
}

impl AncestryModel {
    /// Describes the populations of `people` by their first `components` scores.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if there are fewer than two populations, one with fewer than five
    /// people or in two groups, or people with too few scores or without variation.
    pub fn new(people: &[AncestryReference<'_>], components: usize) -> Result<Self, CoreError> {
        let bad = |what: &str| CoreError::Codec(format!("reference people: {what}"));
        if components == 0 || people.iter().any(|p| p.scores.len() < components) {
            return Err(bad("too few components"));
        }
        let mut names: Vec<(&str, &str)> = people.iter().map(|p| (p.group, p.population)).collect();
        names.sort_unstable();
        names.dedup();
        let mut distinct: Vec<&str> = names.iter().map(|(_, population)| *population).collect();
        distinct.sort_unstable();
        distinct.dedup();
        if names.len() < 2 || distinct.len() < names.len() {
            return Err(bad(
                "fewer than two populations, or one that is in two groups",
            ));
        }
        let mut groups: Vec<&str> = names.iter().map(|(group, _)| *group).collect();
        groups.dedup();

        let mut scatters = Vec::with_capacity(names.len());
        let mut shared: Vec<Vec<f64>> = (1..=components).map(|n| vec![0.0; n]).collect();
        for name in &names {
            let rows = people.iter().filter(|p| (p.group, p.population) == *name);
            let rows: Vec<&[f64]> = rows.filter_map(|p| p.scores.get(..components)).collect();
            if rows.len() < FEWEST {
                return Err(bad(&format!(
                    "population {} has {}, and at least {FEWEST} are needed",
                    name.1,
                    rows.len()
                )));
            }
            let count = usize_to_f64(rows.len());
            let mean = |c: usize| rows.iter().filter_map(|r| r.get(c)).sum::<f64>() / count;
            let mean: Vec<f64> = (0..components).map(mean).collect();
            let sums = scatter(&rows, &mean);
            for (all, sum) in shared.iter_mut().flatten().zip(sums.iter().flatten()) {
                *all += sum;
            }
            scatters.push((name.0, count, mean, sums));
        }
        let freedom = usize_to_f64(people.len().saturating_sub(names.len()));
        for value in shared.iter_mut().flatten() {
            *value /= freedom;
        }

        let dimensions = usize_to_f64(components);
        let mut group_counts = vec![0_usize; groups.len()];
        for &(group, _) in &names {
            if let Some(slot) = groups
                .iter()
                .position(|name| *name == group)
                .and_then(|idx| group_counts.get_mut(idx))
            {
                *slot = slot.saturating_add(1);
            }
        }
        let classes = scatters.into_iter().map(|(group, count, mean, mut sums)| {
            let freedom = count - 1.0 + SHARED;
            for (sum, all) in sums.iter_mut().flatten().zip(shared.iter().flatten()) {
                // The mean is uncertain, too.
                *sum = SHARED.mul_add(*all, *sum) / freedom * (1.0 + 1.0 / count);
            }
            let lower = cholesky(&sums, f64::MIN_POSITIVE)?;
            let log_det: f64 = lower
                .iter()
                .filter_map(|row| row.last())
                .map(|v| v.ln())
                .sum();
            let group_idx = groups.iter().position(|name| *name == group)?;
            let siblings = group_counts.get(group_idx).copied().unwrap_or(1);
            let half = f64::midpoint(freedom, dimensions);
            let log_const = ln_gamma(half)
                - ln_gamma(0.5 * freedom)
                - 0.5 * dimensions * (freedom * PI).ln()
                - usize_to_f64(siblings).ln();
            Some(Population {
                group: group_idx,
                mean,
                covariance: sums,
                lower,
                log_det,
                log_const,
                freedom,
            })
        });
        let classes: Option<Vec<Population>> = classes.collect();
        Ok(Self {
            classes: classes.ok_or_else(|| bad("a component does not vary within populations"))?,
            groups: groups.into_iter().map(ToOwned::to_owned).collect(),
            populations: names.iter().map(|(_, name)| (*name).to_owned()).collect(),
            components,
        })
    }

    /// The group of each of [`Self::populations`], as an index of [`Self::groups`].
    pub fn group_of(&self) -> impl Iterator<Item = usize> + '_ {
        self.classes.iter().map(|class| class.group)
    }

    /// Compares a person with all populations. `variances` are the squared errors of the scores. `None`
    /// without a place.
    #[must_use]
    pub fn place(&self, scores: &[f64], variances: &[f64]) -> Option<AncestryPlace> {
        let scores = scores.get(..self.components)?;
        let variances = variances.get(..self.components)?;
        if scores.iter().chain(variances).any(|v| !v.is_finite()) {
            return None;
        }
        let mut typical = vec![0.0_f64; self.groups.len()];
        let mut logs = Vec::with_capacity(self.classes.len());
        let dimensions = usize_to_f64(self.components);
        let zero_variance = variances.iter().all(|v| *v == 0.0);
        let mut apart = vec![0.0_f64; self.components];
        for class in &self.classes {
            let (lower_owned, size);
            let lower = if zero_variance {
                size = class.log_det;
                &class.lower
            } else {
                let mut covariance = class.covariance.clone();
                for (row, variance) in covariance.iter_mut().zip(variances) {
                    if let Some(diagonal) = row.last_mut() {
                        *diagonal += variance;
                    }
                }
                lower_owned = cholesky(&covariance, f64::MIN_POSITIVE)?;
                size = lower_owned
                    .iter()
                    .filter_map(|row| row.last())
                    .map(|v| v.ln())
                    .sum();
                &lower_owned
            };
            for ((dst, x), m) in apart.iter_mut().zip(scores).zip(&class.mean) {
                *dst = x - m;
            }
            let distance: f64 = solve_lower(lower, &apart).iter().map(|z| z * z).sum();
            let half = f64::midpoint(class.freedom, dimensions);
            logs.push(class.log_const - size - half * (distance / class.freedom).ln_1p());
            // The distance divided by the number of components follows an F distribution.
            let whole = class.freedom + distance;
            let share = regularized_beta(
                0.5 * class.freedom,
                0.5 * dimensions,
                class.freedom / whole,
                distance / whole,
            );
            if let Some(typical) = typical.get_mut(class.group) {
                *typical = typical.max(share);
            }
        }
        let most = logs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let mut populations: Vec<f64> = logs.iter().map(|log| (log - most).exp()).collect();
        let sum: f64 = populations.iter().sum();
        for probability in &mut populations {
            *probability /= sum;
        }
        let mut groups = vec![0.0; self.groups.len()];
        for (class, probability) in self.classes.iter().zip(&populations) {
            if let Some(group) = groups.get_mut(class.group) {
                *group += probability;
            }
        }
        Some(AncestryPlace {
            groups,
            populations,
            typical,
        })
    }
}

#[cfg(test)]
#[path = "analytics_ancestry_tests.rs"]
mod tests;
