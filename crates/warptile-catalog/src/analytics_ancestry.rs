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
    /// Leave-one-out NLL-calibrated within-group temperature (`1.0` for well-separated populations,
    /// `> 1.0` for overlapping neighbouring populations such as GBR/CEU or ITU/STU).
    hier_tau: f64,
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

/// Hierarchical two-stage ancestry placement calibrating overconfident probabilities between
/// closely neighbouring populations via per-population LOO temperature scaling, and reporting
/// variance-adjusted group separation ratio for sparse exome/array admixed guarding.
#[derive(Debug, Clone, PartialEq)]
pub struct HierarchicalPlace {
    /// Flat Stage-1 placement (identical to [`AncestryModel::place`]).
    pub flat: AncestryPlace,
    /// Calibrated two-stage population probabilities: `P(group | x) * P_hier(pop | group, x)`.
    pub populations: Vec<f64>,
    /// Within-group calibrated conditional probability `P_hier(pop | group, x)` for the best population.
    pub within_group_probability: f64,
    /// Runner-up population index in [`AncestryModel::populations`] within the same group, if any.
    pub neighbour_population: Option<usize>,
    /// Ratio of second-nearest to nearest group variance-adjusted Mahalanobis distance
    /// (`> 1.0` = well-separated; near `1.0` = equidistant / potentially admixed).
    pub separation_ratio: f64,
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
    #[expect(
        clippy::too_many_lines,
        reason = "validates references, builds shrunk Student-t populations, and calibrates LOO temperatures"
    )]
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
        let mut member_rows: Vec<Vec<&[f64]>> = Vec::with_capacity(names.len());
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
            member_rows.push(rows);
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
        let mut raw_scatters: Vec<Vec<Vec<f64>>> = Vec::with_capacity(scatters.len());
        let mut classes = Vec::with_capacity(scatters.len());
        for (group, count, mean, sums) in scatters {
            raw_scatters.push(sums.clone());
            let freedom = count - 1.0 + SHARED;
            let mut cov = sums;
            for (sum, all) in cov.iter_mut().flatten().zip(shared.iter().flatten()) {
                *sum = SHARED.mul_add(*all, *sum) / freedom * (1.0 + 1.0 / count);
            }
            let Some(lower) = cholesky(&cov, f64::MIN_POSITIVE) else {
                return Err(bad("a component does not vary within populations"));
            };
            let log_det: f64 = lower
                .iter()
                .filter_map(|row| row.last())
                .map(|v| v.ln())
                .sum();
            let Some(group_idx) = groups.iter().position(|name| *name == group) else {
                return Err(bad("unknown group"));
            };
            let siblings = group_counts.get(group_idx).copied().unwrap_or(1);
            let half = f64::midpoint(freedom, dimensions);
            let log_const = ln_gamma(half)
                - ln_gamma(0.5 * freedom)
                - 0.5 * dimensions * (freedom * PI).ln()
                - usize_to_f64(siblings).ln();
            classes.push(Population {
                group: group_idx,
                mean,
                covariance: cov,
                lower,
                log_det,
                log_const,
                freedom,
                hier_tau: 1.0,
            });
        }

        calibrate_loo_temperatures(
            &mut classes,
            &member_rows,
            &raw_scatters,
            &shared,
            &group_counts,
            components,
        );

        Ok(Self {
            classes,
            groups: groups.into_iter().map(ToOwned::to_owned).collect(),
            populations: names.iter().map(|(_, name)| (*name).to_owned()).collect(),
            components,
        })
    }

    /// The group of each of [`Self::populations`], as an index of [`Self::groups`].
    pub fn group_of(&self) -> impl Iterator<Item = usize> + '_ {
        self.classes.iter().map(|class| class.group)
    }

    /// Per-population LOO-calibrated hierarchical temperature (`1.0` = sharp, `> 1.0` = tempered).
    #[must_use]
    pub fn population_temperature(&self, pop_idx: usize) -> f64 {
        self.classes.get(pop_idx).map_or(1.0, |c| c.hier_tau)
    }

    /// Compares a person with all populations. `variances` are the squared errors of the scores. `None`
    /// without a place.
    #[must_use]
    pub fn place(&self, scores: &[f64], variances: &[f64]) -> Option<AncestryPlace> {
        self.place_with_distances(scores, variances)
            .map(|(place, _)| place)
    }

    fn place_with_distances(
        &self,
        scores: &[f64],
        variances: &[f64],
    ) -> Option<(AncestryPlace, Vec<f64>)> {
        let scores = scores.get(..self.components)?;
        let variances = variances.get(..self.components)?;
        if scores.iter().chain(variances).any(|v| !v.is_finite()) {
            return None;
        }
        let mut typical = vec![0.0_f64; self.groups.len()];
        let mut logs = Vec::with_capacity(self.classes.len());
        let mut group_min_dist = vec![f64::INFINITY; self.groups.len()];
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
            let d_sqrt = distance.max(0.0).sqrt();
            if let Some(slot) = group_min_dist.get_mut(class.group) {
                *slot = slot.min(d_sqrt);
            }
            let half = f64::midpoint(class.freedom, dimensions);
            logs.push(class.log_const - size - half * (distance / class.freedom).ln_1p());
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
        Some((
            AncestryPlace {
                groups,
                populations,
                typical,
            },
            group_min_dist,
        ))
    }

    /// Two-stage hierarchical ancestry placement applying per-population LOO-calibrated
    /// temperature scaling (so overlapping neighbours like GBR/CEU are tempered while
    /// well-separated siblings like FIN stay sharp) and variance-adjusted group separation ratio.
    #[must_use]
    pub fn place_hierarchical(
        &self,
        scores: &[f64],
        variances: &[f64],
    ) -> Option<HierarchicalPlace> {
        let (flat, mut group_min_dist) = self.place_with_distances(scores, variances)?;

        let mut cal_pops = vec![0.0_f64; self.classes.len()];
        for (g_idx, &group_prob) in flat.groups.iter().enumerate() {
            let member_indices: Vec<usize> = self
                .classes
                .iter()
                .enumerate()
                .filter_map(|(idx, c)| (c.group == g_idx).then_some(idx))
                .collect();
            // Superpopulation-level LOO-calibrated temperature `tau_g >= 1.0`:
            // continuous everywhere within group `g_idx` (zero boundary discontinuity and
            // identical calibration regardless of predicted neighbour), while keeping
            // well-separated siblings (large log-density margin, e.g. FIN) sharp > 0.99.
            let tau = member_indices
                .first()
                .and_then(|&idx| self.classes.get(idx))
                .map_or(1.0, |c| c.hier_tau)
                .max(1.0);
            let inv_tau = tau.recip();
            let max_log = member_indices
                .iter()
                .filter_map(|&idx| flat.populations.get(idx).copied())
                .filter(|&p| p > 0.0)
                .map(|p| p.ln() * inv_tau)
                .fold(f64::NEG_INFINITY, f64::max);
            if !max_log.is_finite() {
                let even = group_prob / usize_to_f64(member_indices.len().max(1));
                for idx in member_indices {
                    if let Some(slot) = cal_pops.get_mut(idx) {
                        *slot = even;
                    }
                }
                continue;
            }
            let weights: Vec<f64> = member_indices
                .iter()
                .map(|&idx| {
                    let p = flat.populations.get(idx).copied().unwrap_or(0.0);
                    if p > 0.0 {
                        (p.ln() * inv_tau - max_log).exp()
                    } else {
                        0.0
                    }
                })
                .collect();
            let sum: f64 = weights.iter().sum();
            for (idx, w) in member_indices.into_iter().zip(weights) {
                if let Some(slot) = cal_pops.get_mut(idx) {
                    *slot = if sum > 0.0 {
                        group_prob * (w / sum)
                    } else {
                        0.0
                    };
                }
            }
        }

        let (best_pop, best_pop_prob) = cal_pops
            .iter()
            .copied()
            .enumerate()
            .fold((0, f64::NEG_INFINITY), |b, n| if n.1 > b.1 { n } else { b });
        let best_group = self.classes.get(best_pop).map_or(0, |c| c.group);
        let group_prob = flat
            .groups
            .get(best_group)
            .copied()
            .unwrap_or(1.0)
            .max(1e-12);
        let within_group_probability = (best_pop_prob / group_prob).clamp(0.0, 1.0);
        let neighbour_population = self
            .classes
            .iter()
            .enumerate()
            .filter(|&(idx, c)| c.group == best_group && idx != best_pop)
            .max_by(|(ia, _), (ib, _)| {
                let pa = cal_pops.get(*ia).copied().unwrap_or(0.0);
                let pb = cal_pops.get(*ib).copied().unwrap_or(0.0);
                pa.total_cmp(&pb)
            })
            .map(|(idx, _)| idx);

        // B-H4: variance-adjusted group separation ratio accounts for sparse projection error.
        group_min_dist.sort_by(f64::total_cmp);
        let nearest_d = group_min_dist.first().copied().unwrap_or(1.0).max(1e-6);
        let second_d = group_min_dist.get(1).copied().unwrap_or(nearest_d);
        let separation_ratio = second_d / nearest_d;

        Some(HierarchicalPlace {
            flat,
            populations: cal_pops,
            within_group_probability,
            neighbour_population,
            separation_ratio,
        })
    }
}

/// Computes the exact rank-1 leave-one-out Student-t log-density for `row` against its own
/// population (downdating mean, scatter matrix, degrees of freedom, and Cholesky factor).
fn loo_own_log_density(
    row: &[f64],
    class: &Population,
    raw_scatter: &[Vec<f64>],
    shared: &[Vec<f64>],
    n_members: usize,
    siblings: usize,
    components: usize,
) -> Option<f64> {
    let n = usize_to_f64(n_members);
    let n_minus_1 = n - 1.0;
    let rank1_scale = n / n_minus_1;
    let apart: Vec<f64> = row.iter().zip(&class.mean).map(|(x, m)| x - m).collect();
    let freedom = (n_minus_1 - 1.0) + SHARED;
    let mut cov: Vec<Vec<f64>> = (1..=components).map(|k| vec![0.0; k]).collect();
    for (r, ((dst_row, s_row), sh_row)) in cov.iter_mut().zip(raw_scatter).zip(shared).enumerate() {
        let a_r = apart.get(r).copied().unwrap_or(0.0);
        for (c, ((dst, &s_val), &sh_val)) in dst_row.iter_mut().zip(s_row).zip(sh_row).enumerate() {
            let a_c = apart.get(c).copied().unwrap_or(0.0);
            let s_downdated = rank1_scale.mul_add(-(a_r * a_c), s_val);
            *dst = SHARED.mul_add(sh_val, s_downdated) / freedom * (1.0 + 1.0 / n_minus_1);
        }
    }
    let lower = cholesky(&cov, f64::MIN_POSITIVE)?;
    let log_det: f64 = lower.iter().filter_map(|r| r.last()).map(|v| v.ln()).sum();
    let loo_apart: Vec<f64> = apart.iter().map(|d| d * rank1_scale).collect();
    let dist_sq: f64 = solve_lower(&lower, &loo_apart).iter().map(|z| z * z).sum();
    let dimensions = usize_to_f64(components);
    let half = f64::midpoint(freedom, dimensions);
    let log_const = ln_gamma(half)
        - ln_gamma(0.5 * freedom)
        - 0.5 * dimensions * (freedom * PI).ln()
        - usize_to_f64(siblings).ln();
    Some(log_const - log_det - half * (dist_sq / freedom).ln_1p())
}

/// Calibrates a continuous superpopulation-level temperature `hier_tau >= 1.0` for each wide
/// group by minimizing exact rank-1 leave-one-out negative log-likelihood across all members of
/// that group.
fn calibrate_loo_temperatures(
    classes: &mut [Population],
    member_rows: &[Vec<&[f64]>],
    raw_scatters: &[Vec<Vec<f64>>],
    shared: &[Vec<f64>],
    group_counts: &[usize],
    components: usize,
) {
    let dimensions = usize_to_f64(components);
    let mut apart = vec![0.0_f64; components];
    let mut taus = vec![1.0_f64; classes.len()];

    for (g_idx, &n_sibs) in group_counts.iter().enumerate() {
        if n_sibs < 2 {
            continue;
        }
        let siblings: Vec<usize> = classes
            .iter()
            .enumerate()
            .filter_map(|(idx, c)| (c.group == g_idx).then_some(idx))
            .collect();
        let mut samples: Vec<(usize, Vec<f64>)> = Vec::new();
        for (sib_pos, &pop_idx) in siblings.iter().enumerate() {
            let Some(rows) = member_rows.get(pop_idx) else {
                continue;
            };
            let Some(raw_s) = raw_scatters.get(pop_idx) else {
                continue;
            };
            if rows.len() < 3 {
                continue;
            }
            for &row in rows {
                let mut logs = Vec::with_capacity(siblings.len());
                for &other_idx in &siblings {
                    let Some(class) = classes.get(other_idx) else {
                        continue;
                    };
                    if other_idx == pop_idx {
                        let own_l = loo_own_log_density(
                            row,
                            class,
                            raw_s,
                            shared,
                            rows.len(),
                            n_sibs,
                            components,
                        )
                        .unwrap_or(f64::NEG_INFINITY);
                        logs.push(own_l);
                    } else {
                        for ((dst, x), m) in apart.iter_mut().zip(row).zip(&class.mean) {
                            *dst = x - m;
                        }
                        let dist_sq: f64 = solve_lower(&class.lower, &apart)
                            .iter()
                            .map(|z| z * z)
                            .sum();
                        let half = f64::midpoint(class.freedom, dimensions);
                        logs.push(
                            class.log_const
                                - class.log_det
                                - half * (dist_sq / class.freedom).ln_1p(),
                        );
                    }
                }
                samples.push((sib_pos, logs));
            }
        }
        if samples.is_empty() {
            continue;
        }
        let group_nll = |tau: f64| -> f64 {
            let inv = tau.recip();
            let mut loss = 0.0_f64;
            for (own_pos, logs) in &samples {
                let max_l = logs
                    .iter()
                    .map(|l| l * inv)
                    .fold(f64::NEG_INFINITY, f64::max);
                let sum_e: f64 = logs.iter().map(|l| (l * inv - max_l).exp()).sum();
                let own_l = logs.get(*own_pos).copied().unwrap_or(0.0) * inv;
                loss -= own_l - max_l - sum_e.ln();
            }
            loss
        };
        let mut best_tau = 1.0_f64;
        let mut best_loss = group_nll(1.0);
        for step in 1..=100_u32 {
            let cand = 1.0 + f64::from(step) * 0.05;
            let loss = group_nll(cand);
            if loss + 1e-9 < best_loss {
                best_loss = loss;
                best_tau = cand;
            }
        }
        for &pop_idx in &siblings {
            if let Some(slot) = taus.get_mut(pop_idx) {
                *slot = best_tau;
            }
        }
    }
    for (class, tau) in classes.iter_mut().zip(taus) {
        class.hier_tau = tau;
    }
}

#[cfg(test)]
#[path = "analytics_ancestry_tests.rs"]
mod tests;
