//! Nearly independent alleles: of two that are close and correlated, only one is kept.
//!
//! The rule is that of `plink2 --indep-pairwise`, see `docs/spec/ld-pruning.md`. Correlations are
//! those of the numbers of copies, over the people with a genotype of both alleles, and are counted
//! from bit planes.

use std::collections::VecDeque;

use warptile_core::{AlleleUid, ContigId, CoreError};

use crate::analytics::{u64_to_f64, usize_to_f64};
use crate::analytics_blocks::vectorised;
use crate::analytics_loco_memory::{as_u64, half_of_free_memory};
use crate::analytics_site_planes::{
    AllelesByWindow, SiteLimits, SitePlan, SitePlanes, allele_window,
};
use crate::engine::WarptileEngine;
use crate::ordered::map_few_in_order;

/// Common alleles that a window of the store rarely exceeds, to estimate its memory.
pub(crate) const SITES_PER_WINDOW: usize = 1_000;

/// Which alleles are close to each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PruneWindow {
    /// At most so many bases apart.
    Bases(u32),
    /// Within so many usable sites, a window that moves by `step` of them.
    Sites {
        /// Sites of a window.
        size: usize,
        /// Sites between the starts of two windows.
        step: usize,
    },
}

/// How alleles are chosen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pruning {
    /// Which sites are looked at.
    pub limits: SiteLimits,
    /// Which pairs are looked at.
    pub window: PruneWindow,
    /// Largest squared correlation of two alleles that are both kept.
    pub max_r2: f64,
}

/// Result of [`WarptileEngine::prune`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Pruned {
    /// The alleles that are kept.
    pub kept: AllelesByWindow,
    /// Their number.
    pub count: usize,
    /// Sites within the limits.
    pub usable: usize,
}

/// An allele in the form in which correlations are counted. A genotype counts as its copies less one,
/// so that the product of two is 0 unless both are homozygous.
#[derive(Debug, Clone)]
pub(crate) struct Correlated {
    /// People with a homozygous genotype.
    homozygous: Vec<u64>,
    /// People with two copies.
    two: Vec<u64>,
    /// People without a genotype, empty if there are none.
    missing: Vec<u64>,
    /// Their number.
    without: i64,
    sums: Sums,
    /// Copies of the rarer allele, and of both.
    pub(crate) rarer: u64,
    pub(crate) copies: u64,
}

/// Sums over some people.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Sums {
    people: i64,
    /// Of the copies less one, and of the squares.
    x: i64,
    xx: i64,
}

impl Sums {
    /// `n^2` times the variance.
    const fn spread(self) -> i64 {
        self.people
            .saturating_mul(self.xx)
            .saturating_sub(self.x.saturating_mul(self.x))
    }

    /// No more than [`Self::spread`] with any `without` people fewer.
    fn least_spread(self, without: i64) -> i64 {
        let x = self.x.saturating_abs().saturating_add(without);
        let [people, xx] = [self.people, self.xx].map(|n| n.saturating_sub(without).max(0));
        people
            .saturating_mul(xx)
            .saturating_sub(x.saturating_mul(x))
    }
}

impl From<&SitePlanes> for Correlated {
    fn from(site: &SitePlanes) -> Self {
        let [het, two, missing] = site.split();
        let [ones, twos, without] = site.counts.map(i64::from);
        let people = i64::from(site.called);
        let homozygous = people.saturating_sub(ones);
        let copies = u64::try_from(people.saturating_mul(2)).unwrap_or(0);
        let alternative = ones.saturating_add(twos.saturating_mul(2));
        let alternative = u64::try_from(alternative).unwrap_or(0);
        // The last word can have bits without a person, which count as missing.
        let mut left = people.saturating_add(without);
        let words = het.iter().zip(missing).map(|(het, missing)| {
            let used = u32::try_from(left.clamp(0, 64)).unwrap_or(0);
            left = left.saturating_sub(64);
            let used = u64::MAX.checked_shr(64_u32.saturating_sub(used));
            used.unwrap_or(0) & !het & !missing
        });
        Self {
            homozygous: words.collect(),
            two: two.to_vec(),
            missing: if without == 0 {
                Vec::new()
            } else {
                missing.to_vec()
            },
            without,
            sums: Sums {
                people,
                x: twos.saturating_mul(2).saturating_sub(homozygous),
                xx: homozygous,
            },
            rarer: alternative.min(copies.saturating_sub(alternative)),
            copies,
        }
    }
}

/// People in both of two sets.
#[allow(clippy::inline_always, reason = "part of the vectorised caller")]
#[inline(always)]
fn shared(a: &[u64], b: &[u64]) -> i64 {
    let words = a.iter().zip(b);
    let sum = words.fold(0_u64, |sum, (a, b)| {
        sum.wrapping_add(u64::from((a & b).count_ones()))
    });
    i64::try_from(sum).unwrap_or(i64::MAX)
}

impl Correlated {
    pub(crate) fn bytes(&self) -> u64 {
        let words = [&self.homozygous, &self.two, &self.missing].map(Vec::len);
        as_u64(words.iter().sum::<usize>()).saturating_mul(8)
    }

    /// Sums over the people with a genotype of `other` as well.
    #[allow(clippy::inline_always, reason = "part of the vectorised caller")]
    #[inline(always)]
    fn sums_with(&self, other: &Self) -> Sums {
        if other.missing.is_empty() {
            return self.sums;
        }
        let homozygous = shared(&self.homozygous, &other.missing);
        let two = shared(&self.two, &other.missing);
        let both = shared(&self.missing, &other.missing);
        let missing = other.without.saturating_sub(both);
        Sums {
            people: self.sums.people.saturating_sub(missing),
            x: self
                .sums
                .x
                .saturating_sub(two.saturating_mul(2).saturating_sub(homozygous)),
            xx: self.sums.xx.saturating_sub(homozygous),
        }
    }

    /// Sum of the products of the copies less one.
    #[allow(clippy::inline_always, reason = "part of the vectorised caller")]
    #[inline(always)]
    fn product(&self, other: &Self) -> i64 {
        let own = self.homozygous.iter().zip(&self.two);
        let others = other.homozygous.iter().zip(&other.two);
        let (mut both, mut unlike) = (0_u64, 0_u64);
        for ((a, two_a), (b, two_b)) in own.zip(others) {
            let same = a & b;
            both = both.wrapping_add(u64::from(same.count_ones()));
            let unlike_here = same & (two_a ^ two_b);
            unlike = unlike.wrapping_add(u64::from(unlike_here.count_ones()));
        }
        let [both, unlike] = [both, unlike].map(|n| i64::try_from(n).unwrap_or(i64::MAX));
        both.saturating_sub(unlike.saturating_mul(2))
    }

    /// Whether the squared correlation with another allele is above `limit`. It is 0 if one of them does
    /// not vary.
    pub(crate) fn is_above(&self, other: &Self, limit: f64) -> bool {
        vectorised(
            #[inline(always)]
            || {
                let xy = self.product(other);
                if self.is_surely_below(other, xy, limit) {
                    return false;
                }
                let (x, y) = (self.sums_with(other), other.sums_with(self));
                let covariance = x.people.saturating_mul(xy);
                let covariance = covariance.saturating_sub(x.x.saturating_mul(y.x));
                let [covariance, x, y] =
                    [covariance, x.spread(), y.spread()].map(|v| u64_to_f64(v.unsigned_abs()));
                x * y > 0.0 && covariance * covariance / (x * y) > limit
            },
        )
    }

    /// Whether the squared correlation is below `limit` whoever of the people has no genotype. Most
    /// pairs are far below, and it takes longer to count those people than to calculate `xy`, the
    /// [product](Self::product).
    fn is_surely_below(&self, other: &Self, xy: i64, limit: f64) -> bool {
        // At most so many people have a genotype of the one allele alone.
        let (of_x, of_y) = (other.without, self.without);
        let ([x, y], people) = ([self.sums, other.sums], self.sums.people);
        let covariance = |people: i64| {
            people
                .saturating_mul(xy)
                .saturating_sub(x.x.saturating_mul(y.x))
        };
        let covariance = covariance(people)
            .saturating_abs()
            .max(covariance(people.saturating_sub(of_x)).saturating_abs())
            .saturating_add(x.x.saturating_abs().saturating_mul(of_y))
            .saturating_add(y.x.saturating_abs().saturating_mul(of_x))
            .saturating_add(of_x.saturating_mul(of_y));
        let [covariance, x, y] = [covariance, x.least_spread(of_x), y.least_spread(of_y)]
            .map(|v| u64_to_f64(u64::try_from(v).unwrap_or(0)));
        // The factor is for rounding.
        covariance * covariance < limit * x * y * (1.0 - 1e-9)
    }

    /// Whether the rarer allele of this site is rarer than that of `other`.
    fn is_rarer(&self, other: &Self) -> bool {
        let share = |a: &Self, b: &Self| u128::from(a.rarer) * u128::from(b.copies);
        share(self, other) < share(other, self)
    }
}

/// A site that has not been removed.
struct Held {
    /// Number among the usable sites of the contig.
    nth: usize,
    uid: AlleleUid,
    site: Correlated,
}

/// Applies the rule to the sites of a contig, which come in ascending order.
struct Pruner {
    window: PruneWindow,
    max_r2: f64,
    /// Positions of the sites of the window, also of those that were removed.
    positions: VecDeque<u32>,
    /// Number of the first of them.
    first: usize,
    /// Those of the window that are left.
    held: Vec<Held>,
    /// Sites from this number on have not been compared.
    new_from: usize,
    kept: Vec<AlleleUid>,
}

impl Pruner {
    const fn new(pruning: &Pruning) -> Self {
        Self {
            window: pruning.window,
            max_r2: pruning.max_r2,
            positions: VecDeque::new(),
            first: 0,
            held: Vec::new(),
            new_from: 0,
            kept: Vec::new(),
        }
    }

    fn bytes(&self) -> u64 {
        self.held.iter().map(|h| h.site.bytes()).sum()
    }

    fn push(&mut self, pos: u32, uid: AlleleUid, site: Correlated) {
        while let Some(&start) = self.positions.front() {
            let (fits, step) = match self.window {
                PruneWindow::Bases(bases) => (pos.saturating_sub(start) <= bases, 1),
                PruneWindow::Sites { size, step } => (self.positions.len() < size, step.max(1)),
            };
            if fits {
                break;
            }
            self.compare();
            self.positions.drain(..step.min(self.positions.len()));
            self.first = self.first.saturating_add(step);
            self.leave();
        }
        self.positions.push_back(pos);
        let nth = self
            .first
            .saturating_add(self.positions.len())
            .saturating_sub(1);
        self.held.push(Held { nth, uid, site });
    }

    /// Lets go of the sites before the window, which are kept.
    fn leave(&mut self) {
        let left = self.held.partition_point(|held| held.nth < self.first);
        self.kept
            .extend(self.held.drain(..left).map(|held| held.uid));
    }

    /// Compares the new sites with all of the window, from the last pair to the first. If two are
    /// correlated, the one whose rarer allele is rarer is removed, or else the later one. A removed
    /// site takes no further part, except that one which lost against a later site is still compared
    /// with those before it. This is what `plink2` does.
    fn compare(&mut self) {
        let end = self.first.saturating_add(self.positions.len());
        if self.new_from == end {
            return;
        }
        let mut removed = vec![false; self.held.len()];
        let mut without: Vec<bool> = removed.clone();
        let new_from = self.held.partition_point(|h| h.nth < self.new_from);
        for (i, held) in self.held.iter().enumerate().rev() {
            if without.get(i).copied().unwrap_or(true) {
                continue;
            }
            let from = new_from.max(i.saturating_add(1));
            let later = self.held.iter().zip(&mut without).enumerate().skip(from);
            for (j, (other, is_without)) in later.rev() {
                if *is_without || !held.site.is_above(&other.site, self.max_r2) {
                    continue;
                }
                if held.site.is_rarer(&other.site) {
                    if let Some(removed) = removed.get_mut(i) {
                        *removed = true;
                    }
                    break;
                }
                *is_without = true;
                if let Some(removed) = removed.get_mut(j) {
                    *removed = true;
                }
            }
        }
        self.new_from = end;
        let mut removed = removed.into_iter();
        self.held.retain(|_| !removed.next().unwrap_or(false));
    }

    fn finish(mut self) -> Vec<AlleleUid> {
        self.compare();
        self.kept.extend(self.held.drain(..).map(|held| held.uid));
        self.kept
    }
}

impl WarptileEngine {
    /// Chooses alleles of `plan` on autosomes of which no two that are close are correlated.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::Codec`] if a window of alleles needs
    /// more than half of the free memory.
    pub fn prune(&self, plan: &SitePlan, pruning: &Pruning) -> Result<Pruned, CoreError> {
        let people = plan.subjects().len();
        let memory = half_of_free_memory();
        // A part is for the sites that are read ahead.
        let ahead = plan.windows_ahead(memory / 4, SITES_PER_WINDOW);
        let mut out = Pruned::default();
        let mut now: Option<(ContigId, Pruner)> = None;
        let mut keep = |pruner: Pruner| {
            for uid in pruner.finish() {
                out.count = out.count.saturating_add(1);
                if let Some(window) = allele_window(&uid) {
                    out.kept.entry(window).or_default().insert(uid);
                }
            }
        };
        let mut usable = 0_usize;
        map_few_in_order(
            &self.common_windows(plan),
            ahead,
            |&window| {
                let sites = self.common_sites(plan, window, |site| {
                    let planes = SitePlanes::within(pruning.limits, site, people)?;
                    Some((site.pos, site.uid?, Correlated::from(&planes)))
                });
                Ok((window.contig, sites?))
            },
            |(contig, sites)| {
                if now.as_ref().is_none_or(|(last, _)| *last != contig) {
                    let next = Some((contig, Pruner::new(pruning)));
                    if let Some((_, before)) = std::mem::replace(&mut now, next) {
                        keep(before);
                    }
                }
                let Some((_, pruner)) = &mut now else {
                    return Ok(());
                };
                usable = usable.saturating_add(sites.len());
                for (pos, uid, site) in sites {
                    pruner.push(pos, uid, site);
                }
                let held = pruner.bytes();
                if held > memory / 2 {
                    return Err(too_long(pruner.held.len(), people, held));
                }
                Ok(())
            },
        )?;
        if let Some((_, last)) = now {
            keep(last);
        }
        out.usable = usable;
        Ok(out)
    }
}

pub(crate) fn too_long(sites: usize, people: usize, bytes: u64) -> CoreError {
    CoreError::Codec(format!(
        "the genotypes of {sites} neighbouring sites for {people} people need more than a \
         quarter of the free memory ({:.1} GB): choose a shorter window or fewer sites",
        usize_to_f64(usize::try_from(bytes).unwrap_or(usize::MAX)) / 1e9
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analytics_sites::SiteGenotypes;

    /// Sites of 200 people of which some have no genotype, and their numbers of copies.
    fn sites() -> Vec<(Correlated, Vec<Option<i64>>)> {
        let mut state = 7_u64;
        let mut below = |n: u64| {
            state = state.wrapping_mul(6_364_136_223_846_793_005);
            state = state.wrapping_add(1_442_695_040_888_963_407);
            (state >> 33) % n
        };
        let shared: Vec<u64> = (0..200).map(|_| below(3)).collect();
        let mut out = Vec::new();
        for missing in [0, 1, 5, 40, 90] {
            for own in [0, 3, 10, 30, 60, 100] {
                let copies = shared.iter().map(|&shared| {
                    let copies = if below(100) < own { below(3) } else { shared };
                    (below(100) >= missing).then_some(copies)
                });
                let copies: Vec<Option<u64>> = copies.collect();
                let with = |wanted: Option<u64>| {
                    let people = (0_u32..).zip(&copies).filter(|(_, c)| **c == wanted);
                    people.map(|(person, _)| person).collect::<Vec<u32>>()
                };
                let ones = with(Some(1)).into_iter().map(|person| (person, 1));
                let twos = with(Some(2)).into_iter().map(|person| (person, 2));
                let site = SiteGenotypes {
                    carriers: ones.chain(twos).collect(),
                    missing: with(None),
                    ..SiteGenotypes::default()
                };
                let site = Correlated::from(&SitePlanes::new(&site, 200));
                let copies = copies.iter().map(|c| c.and_then(|c| i64::try_from(c).ok()));
                out.push((site, copies.collect()));
            }
        }
        out
    }

    #[test]
    fn a_correlation_is_above_a_limit_as_by_its_definition() {
        let sites = sites();
        let mut found = [0, 0];
        for (a, copies_a) in &sites {
            for (b, copies_b) in &sites {
                let both = copies_a.iter().zip(copies_b);
                let both: Vec<(i64, i64)> = both.filter_map(|(a, b)| a.zip(*b)).collect();
                let sum = |of: fn(&(i64, i64)) -> i64| both.iter().map(of).sum::<i64>();
                let n = sum(|_| 1);
                let covariance = n * sum(|(a, b)| a * b) - sum(|(a, _)| *a) * sum(|(_, b)| *b);
                let x = n * sum(|(a, _)| a * a) - sum(|(a, _)| *a).pow(2);
                let y = n * sum(|(_, b)| b * b) - sum(|(_, b)| *b).pow(2);
                for (limit, hundredths) in [(0.0, 0), (0.1, 10), (0.2, 20), (0.5, 50), (0.9, 90)] {
                    let expected = 100 * covariance.pow(2) > hundredths * x * y;
                    assert_eq!(
                        a.is_above(b, limit),
                        expected,
                        "{covariance} {x} {y} {limit}"
                    );
                    if let Some(found) = found.get_mut(usize::from(expected)) {
                        *found += 1;
                    }
                }
            }
        }
        assert!(found.iter().all(|n| *n > 500), "{found:?}");
    }
}
