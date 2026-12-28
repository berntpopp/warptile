//! Nearly independent alleles (`plink2 --indep-pairwise`, see `docs/spec/ld-pruning.md`).

#![allow(clippy::inline_always, reason = "part of the vectorised caller")]

use std::collections::VecDeque;

use rayon::prelude::*;
use warptile_core::{AlleleUid, CoreError, WindowId};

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
/// Minimum `active_pairs * words` work to dispatch pairwise LD checks across Rayon.
const PARALLEL_WORK: usize = 32_768;

/// Which alleles are close to each other.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PruneWindow {
    /// At most so many bases apart.
    Bases(u32),
    /// Within so many usable sites, advancing by `step`.
    Sites { size: usize, step: usize },
}

/// How alleles are chosen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Pruning {
    pub limits: SiteLimits,
    pub window: PruneWindow,
    pub max_r2: f64,
}

/// Result of [`WarptileEngine::prune`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Pruned {
    pub kept: AllelesByWindow,
    pub count: usize,
    pub usable: usize,
}

/// An allele represented as bitplanes of `(homozygous, two)` and `missing` for fast `r^2`.
#[derive(Debug, Clone)]
pub(crate) struct Correlated {
    pairs: Vec<[u64; 2]>,
    missing: Vec<u64>,
    without: i64,
    sums: Sums,
    pub(crate) rarer: u64,
    pub(crate) copies: u64,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct Sums {
    people: i64,
    x: i64,
    xx: i64,
}

impl Sums {
    /// `n^2` times the variance.
    const fn spread(self) -> i64 {
        let (p, x, xx) = (self.people, self.x, self.xx);
        p.saturating_mul(xx).saturating_sub(x.saturating_mul(x))
    }

    /// No more than [`Self::spread`] with any `without` people fewer.
    fn least_spread(self, without: i64) -> i64 {
        let x = self.x.saturating_abs().saturating_add(without);
        let [p, xx] = [self.people, self.xx].map(|n| n.saturating_sub(without).max(0));
        p.saturating_mul(xx).saturating_sub(x.saturating_mul(x))
    }
}

impl From<&SitePlanes> for Correlated {
    fn from(site: &SitePlanes) -> Self {
        let [het, two, missing] = site.split();
        let [ones, twos, without] = site.counts.map(i64::from);
        let people = i64::from(site.called);
        let hom = people.saturating_sub(ones);
        let copies = u64::try_from(people.saturating_mul(2)).unwrap_or(0);
        let alt = u64::try_from(ones.saturating_add(twos.saturating_mul(2))).unwrap_or(0);
        // The last word can have bits without a person, which count as missing.
        let mut left = people.saturating_add(without);
        let pairs = het.iter().zip(two).zip(missing).map(|((h, t), m)| {
            let used = u32::try_from(left.clamp(0, 64)).unwrap_or(0);
            left = left.saturating_sub(64);
            let mask = u64::MAX.checked_shr(64 - used).unwrap_or(0);
            [mask & !h & !m, *t]
        });
        let missing = if without != 0 {
            missing.to_vec()
        } else {
            Vec::new()
        };
        let x = twos.saturating_mul(2).saturating_sub(hom);
        Self {
            pairs: pairs.collect(),
            missing,
            without,
            sums: Sums { people, x, xx: hom },
            rarer: alt.min(copies.saturating_sub(alt)),
            copies,
        }
    }
}

/// Upper bound check shared by [`Correlated::is_surely_below_marginals`] and [`Correlated::is_surely_below`].
#[inline(always)]
fn below_bound(base: i64, x: Sums, y: Sums, (of_x, of_y): (i64, i64), limit: f64) -> bool {
    let cov = base
        .saturating_add(x.x.saturating_abs().saturating_mul(of_y))
        .saturating_add(y.x.saturating_abs().saturating_mul(of_x))
        .saturating_add(of_x.saturating_mul(of_y));
    let [cov, sx, sy] = [cov, x.least_spread(of_x), y.least_spread(of_y)]
        .map(|v| u64_to_f64(u64::try_from(v).unwrap_or(0)));
    cov * cov < limit * sx * sy * (1.0 - 1e-9)
}

impl Correlated {
    pub(crate) fn bytes(&self) -> u64 {
        as_u64(self.pairs.len().saturating_mul(2) + self.missing.len()).saturating_mul(8)
    }

    /// Sums over the people with a genotype of `other` as well.
    #[inline(always)]
    fn sums_with(&self, other: &Self) -> Sums {
        if other.missing.is_empty() {
            return self.sums;
        }
        let (mut hom, mut two, mut both) = (0_u64, 0_u64, 0_u64);
        for (&[h, t], &m) in self.pairs.iter().zip(&other.missing) {
            hom = hom.wrapping_add(u64::from((h & m).count_ones()));
            two = two.wrapping_add(u64::from((t & m).count_ones()));
        }
        for (&a, &b) in self.missing.iter().zip(&other.missing) {
            both = both.wrapping_add(u64::from((a & b).count_ones()));
        }
        let [hom, two, both] = [hom, two, both].map(|n| i64::try_from(n).unwrap_or(i64::MAX));
        let (s, dx) = (self.sums, two.saturating_mul(2).saturating_sub(hom));
        Sums {
            people: s.people.saturating_sub(other.without.saturating_sub(both)),
            x: s.x.saturating_sub(dx),
            xx: s.xx.saturating_sub(hom),
        }
    }

    /// Sum of the products of the copies less one, 4-way unrolled for hardware `popcnt` throughput.
    #[inline(always)]
    fn product(&self, other: &Self) -> i64 {
        let ((ac, ar), (bc, br)) = (self.pairs.as_chunks::<4>(), other.pairs.as_chunks::<4>());
        let (mut both_acc, mut unlike_acc) = ([0_u64; 4], [0_u64; 4]);
        for (a, b) in ac.iter().zip(bc) {
            let acc = both_acc.iter_mut().zip(&mut unlike_acc);
            for ((ba, ua), (&[ha, ta], &[hb, tb])) in acc.zip(a.iter().zip(b)) {
                let m = ha & hb;
                *ba = ba.wrapping_add(u64::from(m.count_ones()));
                *ua = ua.wrapping_add(u64::from((m & (ta ^ tb)).count_ones()));
            }
        }
        let mut both = both_acc.into_iter().fold(0_u64, u64::wrapping_add);
        let mut unlike = unlike_acc.into_iter().fold(0_u64, u64::wrapping_add);
        for (&[ha, ta], &[hb, tb]) in ar.iter().zip(br) {
            let m = ha & hb;
            both = both.wrapping_add(u64::from(m.count_ones()));
            unlike = unlike.wrapping_add(u64::from((m & (ta ^ tb)).count_ones()));
        }
        let [both, unlike] = [both, unlike].map(|n| i64::try_from(n).unwrap_or(i64::MAX));
        both.saturating_sub(unlike.saturating_mul(2))
    }

    /// Exact Fréchet / rearrangement upper bound on `|cov|` from marginal counts alone.
    #[inline(always)]
    fn is_surely_below_marginals(&self, other: &Self, limit: f64) -> bool {
        let ((x, y), of) = ((self.sums, other.sums), (other.without, self.without));
        let total = x.people.saturating_add(self.without);
        let [a0, a2] = [x.xx.saturating_sub(x.x) >> 1, x.xx.saturating_add(x.x) >> 1];
        let [b0, b2] = [y.xx.saturating_sub(y.x) >> 1, y.xx.saturating_add(y.x) >> 1];
        let ov = |u: i64, v: i64| u.saturating_add(v).saturating_sub(total).max(0);
        let xy_max = (a0.min(b0) + a2.min(b2)).saturating_sub(ov(a0, b2) + ov(a2, b0));
        let xy_min = (ov(a0, b0) + ov(a2, b2)).saturating_sub(a0.min(b2) + a2.min(b0));
        let [n_lo, n_hi] = [x.people.saturating_sub(of.0).max(0), x.people.min(y.people)];
        let p = x.x.saturating_mul(y.x);
        let d = |n: i64, xy: i64| n.saturating_mul(xy).saturating_sub(p).saturating_abs();
        let base = d(n_lo, xy_min)
            .max(d(n_lo, xy_max))
            .max(d(n_hi, xy_min).max(d(n_hi, xy_max)));
        below_bound(base, x, y, of, limit)
    }

    /// Inner check meant to be called from inside a hoisted [`vectorised`] block.
    #[inline(always)]
    pub(crate) fn is_above_inner(&self, other: &Self, limit: f64) -> bool {
        if self.is_surely_below_marginals(other, limit) {
            return false;
        }
        let xy = self.product(other);
        if self.is_surely_below(other, xy, limit) {
            return false;
        }
        let (x, y) = (self.sums_with(other), other.sums_with(self));
        let cov = x
            .people
            .saturating_mul(xy)
            .saturating_sub(x.x.saturating_mul(y.x));
        let [cov, sx, sy] = [cov, x.spread(), y.spread()].map(|v| u64_to_f64(v.unsigned_abs()));
        sx * sy > 0.0 && cov * cov / (sx * sy) > limit
    }

    /// Whether the squared correlation with another allele is above `limit`.
    pub(crate) fn is_above(&self, other: &Self, limit: f64) -> bool {
        vectorised(
            #[inline(always)]
            || self.is_above_inner(other, limit),
        )
    }

    /// Whether the squared correlation is below `limit` whoever of the people has no genotype.
    fn is_surely_below(&self, other: &Self, xy: i64, limit: f64) -> bool {
        let ((x, y), of) = ((self.sums, other.sums), (other.without, self.without));
        let p = x.x.saturating_mul(y.x);
        let d = |n: i64| n.saturating_mul(xy).saturating_sub(p).saturating_abs();
        below_bound(
            d(x.people).max(d(x.people.saturating_sub(of.0))),
            x,
            y,
            of,
            limit,
        )
    }

    /// Whether the rarer allele of this site is rarer than that of `other`.
    fn is_rarer(&self, other: &Self) -> bool {
        let share = |a: &Self, b: &Self| u128::from(a.rarer) * u128::from(b.copies);
        share(self, other) < share(other, self)
    }
}

struct Held {
    nth: usize,
    uid: AlleleUid,
    site: Correlated,
}

/// Applies the rule to the sites of a contig, which come in ascending order.
struct Pruner {
    window: PruneWindow,
    max_r2: f64,
    positions: VecDeque<u32>,
    first: usize,
    held: Vec<Held>,
    new_from: usize,
    /// Per-site bit flags for [`Self::compare`]: `1` = removed, `2` = excluded (`without`).
    flags: Vec<u8>,
    active: Vec<usize>,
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
            flags: Vec::new(),
            active: Vec::new(),
            kept: Vec::new(),
        }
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
            self.compare_with(PARALLEL_WORK);
            self.positions.drain(..step.min(self.positions.len()));
            self.first = self.first.saturating_add(step);
            let left = self.held.partition_point(|h| h.nth < self.first);
            self.kept.extend(self.held.drain(..left).map(|h| h.uid));
        }
        self.positions.push_back(pos);
        let len = self.positions.len();
        let nth = self.first.saturating_add(len).saturating_sub(1);
        self.held.push(Held { nth, uid, site });
    }

    #[inline(always)]
    fn pair_above(&self, row: usize, col: usize, max_r2: f64) -> bool {
        let pair = self.held.get(row).zip(self.held.get(col));
        pair.is_some_and(|(a, b)| a.site.is_above_inner(&b.site, max_r2))
    }

    fn eval_par(&self, lo: usize, hi: usize, cols: &[usize]) -> Vec<bool> {
        let (nc, r2, total) = (cols.len(), self.max_r2, (hi - lo) * cols.len());
        let per = total.div_ceil(rayon::current_num_threads().max(1)).max(1);
        let task = |t: usize| {
            let range = t * per..((t + 1) * per).min(total);
            let check = |k| {
                let col = cols.get(k % nc).copied().unwrap_or(usize::MAX);
                self.pair_above(lo + k / nc, col, r2)
            };
            vectorised(
                #[inline(always)]
                || range.map(check).collect::<Vec<_>>(),
            )
        };
        (0..total.div_ceil(per))
            .into_par_iter()
            .flat_map_iter(task)
            .collect()
    }

    #[inline(always)]
    fn scan_row(&mut self, row: usize, cols: &[usize], hits: Option<&[bool]>) -> (bool, bool) {
        let mut killed = false;
        for (pos, &col) in cols.iter().enumerate() {
            if self.flags.get(col).copied().unwrap_or(0) & 2 != 0 {
                continue;
            }
            let hit = match hits {
                Some(b) => b.get(pos).copied().unwrap_or(false),
                None => self.pair_above(row, col, self.max_r2),
            };
            if !hit {
                continue;
            }
            let pair = self.held.get(row).zip(self.held.get(col));
            if pair.is_some_and(|(a, b)| a.site.is_rarer(&b.site)) {
                self.flags.get_mut(row).into_iter().for_each(|f| *f |= 1);
                return (true, killed);
            }
            self.flags.get_mut(col).into_iter().for_each(|f| *f |= 3);
            killed = true;
        }
        (false, killed)
    }

    fn retain_live(&self, active: &mut Vec<usize>, killed: bool) {
        if killed {
            active.retain(|&c| self.flags.get(c).copied().unwrap_or(0) & 2 == 0);
        }
    }

    fn serial_range(&mut self, range: std::ops::Range<usize>, push: bool, active: &mut Vec<usize>) {
        vectorised(
            #[inline(always)]
            || {
                for row in range.rev() {
                    if !push && active.is_empty() {
                        break;
                    }
                    let (_, killed) = self.scan_row(row, active, None);
                    self.retain_live(active, killed);
                    if push {
                        active.push(row);
                    }
                }
            },
        );
    }

    /// Compares new sites with all of the window, descending (`plink2 --indep-pairwise` rule).
    fn compare_with(&mut self, par_work: usize) {
        let end = self.first.saturating_add(self.positions.len());
        if self.new_from == end {
            return;
        }
        let len = self.held.len();
        self.flags.clear();
        self.flags.resize(len, 0);
        let mut active = std::mem::take(&mut self.active);
        active.clear();
        let new_from = self.held.partition_point(|h| h.nth < self.new_from);
        let words = self.held.first().map_or(0, |h| h.site.pairs.len());
        let chunk_pairs = rayon::current_num_threads()
            .saturating_mul(4)
            .max(64)
            .max(par_work.div_ceil(words.max(1)));
        if len.saturating_sub(new_from).saturating_mul(words) < par_work {
            self.serial_range(new_from..len, true, &mut active);
        } else {
            for row in (new_from..len).rev() {
                if active.len().saturating_mul(words) < par_work {
                    self.serial_range(row..row + 1, true, &mut active);
                    continue;
                }
                let mut killed = false;
                for chunk in active.chunks(chunk_pairs) {
                    let hits = self.eval_par(row, row + 1, chunk);
                    let (lost, any) = self.scan_row(row, chunk, Some(&hits));
                    killed |= any;
                    if lost {
                        break;
                    }
                }
                self.retain_live(&mut active, killed);
                active.push(row);
            }
        }
        let mut hi = new_from;
        while hi > 0 && !active.is_empty() {
            let cols = active.len();
            if hi.saturating_mul(cols).saturating_mul(words) < par_work {
                self.serial_range(0..hi, false, &mut active);
                break;
            }
            let rows = chunk_pairs.div_ceil(cols).clamp(1, hi);
            let (lo, hits, mut killed) = (hi - rows, self.eval_par(hi - rows, hi, &active), false);
            for off in (0..rows).rev() {
                let slice = hits.get(off * cols..(off + 1) * cols).unwrap_or_default();
                killed |= self.scan_row(lo + off, &active, Some(slice)).1;
            }
            self.retain_live(&mut active, killed);
            hi = lo;
        }
        (self.active, self.new_from) = (active, end);
        let mut flags = self.flags.iter().copied();
        self.held.retain(|_| flags.next().unwrap_or(0) & 1 == 0);
    }

    fn finish(mut self) -> Vec<AlleleUid> {
        self.compare_with(PARALLEL_WORK);
        self.kept.extend(self.held.drain(..).map(|h| h.uid));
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
        let windows = self.common_windows(plan);
        if windows.is_empty() {
            return Ok(Pruned::default());
        }
        let groups: Vec<&[WindowId]> = windows.chunk_by(|a, b| a.contig == b.contig).collect();
        let (people, memory) = (plan.subjects().len(), half_of_free_memory());
        let (full, threads) = (memory / 2, rayon::current_num_threads().max(1));
        let est = (plan.bytes_per_site() * as_u64(SITES_PER_WINDOW)).max(1);
        let conc = usize::try_from(full / est)
            .unwrap_or(usize::MAX)
            .clamp(1, groups.len().min(threads));
        let load = |&w: &WindowId| {
            self.common_sites(plan, w, |site| {
                let p = SitePlanes::within(pruning.limits, site, people)?;
                Some((site.pos, site.uid?, Correlated::from(&p)))
            })
        };
        let feed = |p: &mut Pruner, u: &mut usize, sites: Vec<(u32, AlleleUid, Correlated)>| {
            *u = u.saturating_add(sites.len());
            for (pos, uid, s) in sites {
                p.push(pos, uid, s);
            }
            p.held.iter().map(|h| h.site.bytes()).sum::<u64>()
        };
        let prune_stream = |cw: &[WindowId]| -> Result<(usize, Vec<AlleleUid>), CoreError> {
            let (mut pruner, mut usable) = (Pruner::new(pruning), 0_usize);
            let ahead = plan.windows_ahead(memory / 4, SITES_PER_WINDOW).max(1);
            map_few_in_order(cw, ahead, load, |sites| {
                let held = feed(&mut pruner, &mut usable, sites);
                (held <= full)
                    .then_some(())
                    .ok_or_else(|| too_long(pruner.held.len(), people, held))
            })?;
            Ok((usable, pruner.finish()))
        };
        let (mut out, share) = (Pruned::default(), (full / as_u64(conc)).max(1));
        let ahead = plan.windows_ahead((memory / 4) / as_u64(conc), SITES_PER_WINDOW);
        let step = (threads.div_ceil(conc) * 2).min(ahead).max(1);
        let prune_wave = |cw: &[WindowId]| -> Result<Option<(usize, Vec<AlleleUid>)>, CoreError> {
            let (mut pruner, mut usable) = (Pruner::new(pruning), 0_usize);
            for chunk in cw.chunks(step) {
                for sites in chunk.par_iter().map(load).collect::<Result<Vec<_>, _>>()? {
                    if feed(&mut pruner, &mut usable, sites) > share {
                        return Ok(None);
                    }
                }
            }
            Ok(Some((usable, pruner.finish())))
        };
        let mut record = |(usable, kept): (usize, Vec<AlleleUid>)| {
            out.usable = out.usable.saturating_add(usable);
            out.count = out.count.saturating_add(kept.len());
            for uid in kept {
                if let Some(w) = allele_window(&uid) {
                    out.kept.entry(w).or_default().insert(uid);
                }
            }
        };
        for wave in groups.chunks(conc) {
            if let &[cw] = wave {
                record(prune_stream(cw)?);
                continue;
            }
            let done: Result<Vec<_>, _> = wave.par_iter().map(|&cw| prune_wave(cw)).collect();
            for (&cw, res) in wave.iter().zip(done?) {
                record(res.map_or_else(|| prune_stream(cw), Ok)?);
            }
        }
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
#[path = "analytics_prune_tests.rs"]
mod tests;
