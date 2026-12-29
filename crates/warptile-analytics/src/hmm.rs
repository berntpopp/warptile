//! The most likely path through the states of a hidden Markov model, found while the sites are read.
//!
//! State 0 is the usual one. Only runs of the others are kept, so that the memory for a person does not
//! depend on the number of sites.

use std::sync::Arc;

/// Logarithms of the probabilities to go from one state (row) to another over some distance.
pub(crate) struct Steps<const K: usize> {
    /// Changes per base pair from each state to each other one.
    rates: [[f64; K]; K],
    total: f64,
    distance: u32,
    logs: [[f64; K]; K],
}

impl<const K: usize> Steps<K> {
    /// `rates` with zeros on the diagonal. With two states, the steps are those of the process in
    /// continuous time.
    pub(crate) fn new(rates: [[f64; K]; K]) -> Self {
        let mut out = Self {
            total: rates.iter().flatten().sum::<f64>().max(f64::MIN_POSITIVE),
            rates,
            distance: 0,
            logs: [[0.0; K]; K],
        };
        out.set(1);
        out
    }

    fn set(&mut self, distance: u32) {
        self.distance = distance;
        let changed = -(-self.total * f64::from(distance)).exp_m1();
        for (from, (logs, rates)) in self.logs.iter_mut().zip(&self.rates).enumerate() {
            let left = rates.iter().sum::<f64>() / self.total * changed;
            for (to, (log, rate)) in logs.iter_mut().zip(rates).enumerate() {
                *log = if from == to {
                    (-left).ln_1p()
                } else {
                    (rate / self.total * changed).max(f64::MIN_POSITIVE).ln()
                };
            }
        }
    }

    /// The steps over `distance`, which is usually that of the last call.
    fn over(&mut self, distance: u32) -> &[[f64; K]; K] {
        let distance = distance.max(1);
        if distance != self.distance {
            self.set(distance);
        }
        &self.logs
    }
}

/// Neighbouring sites in one state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Run<const C: usize> {
    /// Number of the first site among those of the chain, from 0 on.
    pub(crate) nth: u32,
    /// Position of the first site.
    pub(crate) first: u32,
    /// Position of the last site.
    pub(crate) last: u32,
    /// Sums of the counts of the sites.
    pub(crate) counts: [u32; C],
    /// Logarithm of how much more likely the sites are than in state 0.
    pub(crate) gain: f64,
}

/// A finished run and those before it.
struct Finished<const C: usize> {
    state: usize,
    run: Run<C>,
    before: Option<Arc<Self>>,
}

/// The most likely path that ends in a state.
#[derive(Clone)]
struct Path<const C: usize> {
    score: f64,
    run: Run<C>,
    before: Option<Arc<Finished<C>>>,
}

/// The paths of a person.
#[derive(Clone)]
pub(crate) struct Chain<const K: usize, const C: usize> {
    paths: Option<[Path<C>; K]>,
    last: u32,
    /// Number of sites.
    sites: u32,
}

/// What a site says of the states.
pub(crate) struct Evidence<'a, const K: usize, const C: usize> {
    pub(crate) pos: u32,
    /// Logarithm of the probability of the genotype in each state.
    pub(crate) logs: &'a [f64; K],
    /// What is counted for the runs with this site.
    pub(crate) counts: [u32; C],
}

impl<const K: usize, const C: usize> Chain<K, C> {
    pub(crate) const fn new() -> Self {
        Self {
            paths: None,
            last: 0,
            sites: 0,
        }
    }

    /// Whether the last site is more than `most` before `pos`.
    pub(crate) fn has_gap(&self, pos: u32, most: u32) -> bool {
        self.paths.is_some() && pos.saturating_sub(self.last) > most
    }

    /// Adds a site to the right of the last one. `start` has the logarithms of the probabilities of the
    /// states at the first site.
    pub(crate) fn add(
        &mut self,
        site: &Evidence<'_, K, C>,
        steps: &mut Steps<K>,
        start: &[f64; K],
    ) {
        let nth = self.sites;
        self.sites = nth.saturating_add(1);
        let usual = site.logs.first().copied().unwrap_or(0.0);
        let Some(paths) = &mut self.paths else {
            let pairs = start.iter().zip(site.logs);
            let mut paths = pairs.map(|(start, log)| Path {
                score: start + log,
                run: Run::of(nth, site, log - usual),
                before: None,
            });
            self.paths = Some(std::array::from_fn(|_| {
                paths.next().unwrap_or_else(|| Path::impossible(nth, site))
            }));
            self.last = site.pos;
            return;
        };
        let steps = steps.over(site.pos.saturating_sub(self.last));
        self.last = site.pos;
        // For each state, the state of the site before. Staying wins ties.
        let mut from: [usize; K] = std::array::from_fn(|to| to);
        let mut scores = [0.0; K];
        for (to, (from, best)) in from.iter_mut().zip(&mut scores).enumerate() {
            let score = |state: usize| {
                let step = steps.get(state).and_then(|row| row.get(to));
                let path = paths.get(state);
                step.zip(path)
                    .map_or(f64::NEG_INFINITY, |(step, path)| path.score + step)
            };
            *best = score(to);
            for state in 0..K {
                let other = score(state);
                if other > *best {
                    (*from, *best) = (state, other);
                }
            }
        }
        if from.iter().enumerate().any(|(to, from)| to != *from) {
            let old = paths.clone();
            for ((to, path), from) in paths.iter_mut().enumerate().zip(from) {
                if let Some(old) = old.get(from).filter(|_| to != from) {
                    path.before = old.finished(from);
                    path.run = Run::empty(nth, site.pos);
                }
            }
        }
        for ((path, score), log) in paths.iter_mut().zip(scores).zip(site.logs) {
            path.score = score + log;
            path.run.extend(site, log - usual);
        }
    }

    /// Hands the runs of all states but 0 to `each`, ascending, and starts again.
    pub(crate) fn finish(&mut self, mut each: impl FnMut(usize, &Run<C>)) {
        let Some(paths) = self.paths.take() else {
            return;
        };
        let mut best: Option<(usize, &Path<C>)> = None;
        for (state, path) in paths.iter().enumerate() {
            if best.is_none_or(|(_, best)| path.score > best.score) {
                best = Some((state, path));
            }
        }
        let last = best.and_then(|(state, path)| path.finished(state));
        let mut runs = Vec::new();
        let mut next = last.as_deref();
        while let Some(finished) = next {
            runs.push((finished.state, finished.run));
            next = finished.before.as_deref();
        }
        for (state, run) in runs.iter().rev() {
            each(*state, run);
        }
    }
}

impl<const C: usize> Path<C> {
    const fn impossible<const K: usize>(nth: u32, site: &Evidence<'_, K, C>) -> Self {
        Self {
            score: f64::NEG_INFINITY,
            run: Run::empty(nth, site.pos),
            before: None,
        }
    }

    /// The runs of the path, with the open one if `state` is not 0.
    fn finished(&self, state: usize) -> Option<Arc<Finished<C>>> {
        if state == 0 {
            return self.before.clone();
        }
        Some(Arc::new(Finished {
            state,
            run: self.run,
            before: self.before.clone(),
        }))
    }
}

impl<const C: usize> Run<C> {
    const fn empty(nth: u32, pos: u32) -> Self {
        Self {
            nth,
            first: pos,
            last: pos,
            counts: [0; C],
            gain: 0.0,
        }
    }

    fn of<const K: usize>(nth: u32, site: &Evidence<'_, K, C>, gain: f64) -> Self {
        let mut out = Self::empty(nth, site.pos);
        out.extend(site, gain);
        out
    }

    fn extend<const K: usize>(&mut self, site: &Evidence<'_, K, C>, gain: f64) {
        self.last = site.pos;
        self.gain += gain;
        for (sum, count) in self.counts.iter_mut().zip(site.counts) {
            *sum = sum.saturating_add(count);
        }
    }

    /// The gain as `10 * log10`.
    pub(crate) fn phred(&self) -> f64 {
        self.gain.max(0.0) * 10.0 / std::f64::consts::LN_10
    }
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)]
mod tests {
    use super::*;

    const RATES: [[f64; 3]; 3] = [[0.0, 0.02, 0.01], [0.05, 0.0, 0.03], [0.04, 0.02, 0.0]];

    /// The best of all paths, by trying each.
    fn best_path(positions: &[u32], logs: &[[f64; 3]], start: &[f64; 3]) -> Vec<usize> {
        let all = (0..3_usize.pow(u32::try_from(logs.len()).unwrap())).map(|code| {
            let digit = |nth: usize| code / 3_usize.pow(u32::try_from(nth).unwrap()) % 3;
            let path: Vec<usize> = (0..logs.len()).map(digit).collect();
            let mut steps = Steps::new(RATES);
            let mut score = start[path[0]] + logs[0][path[0]];
            for nth in 1..path.len() {
                let steps = steps.over(positions[nth] - positions[nth - 1]);
                score += steps[path[nth - 1]][path[nth]] + logs[nth][path[nth]];
            }
            (score, path)
        });
        all.max_by(|a, b| a.0.total_cmp(&b.0)).unwrap().1
    }

    #[test]
    fn runs_are_those_of_the_best_of_all_paths() {
        let mut seed = 1_u64;
        let mut random = || {
            seed = seed.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            f64::from((seed >> 40) as u32) / f64::from(1 << 24)
        };
        let start = [0.8_f64.ln(), 0.1_f64.ln(), 0.1_f64.ln()];
        for _ in 0..60 {
            let mut pos = 0;
            let positions: Vec<u32> = (0..8)
                .map(|_| {
                    pos += 1 + (random() * 5.0) as u32;
                    pos
                })
                .collect();
            let logs: Vec<[f64; 3]> = (0..8)
                .map(|_| std::array::from_fn(|_| (random() + 0.01).ln() * 2.0))
                .collect();
            let path = best_path(&positions, &logs, &start);
            let mut expected: Vec<(usize, u32, u32, u32, f64)> = Vec::new();
            for (nth, state) in path.iter().enumerate() {
                let gain = logs[nth][*state] - logs[nth][0];
                match expected.last_mut() {
                    Some(run) if nth > 0 && path[nth - 1] == *state => {
                        run.2 = positions[nth];
                        run.3 += 1;
                        run.4 += gain;
                    }
                    _ => expected.push((*state, positions[nth], positions[nth], 1, gain)),
                }
            }
            expected.retain(|run| run.0 != 0);
            let mut chain = Chain::<3, 1>::new();
            let mut steps = Steps::new(RATES);
            for (pos, logs) in positions.iter().zip(&logs) {
                let site = Evidence {
                    pos: *pos,
                    logs,
                    counts: [1],
                };
                chain.add(&site, &mut steps, &start);
            }
            let mut found = Vec::new();
            chain.finish(|state, run| {
                found.push((state, run.first, run.last, run.counts[0], run.gain));
            });
            assert_eq!(found.len(), expected.len());
            for (found, expected) in found.iter().zip(&expected) {
                assert_eq!(
                    (found.0, found.1, found.2, found.3),
                    (expected.0, expected.1, expected.2, expected.3)
                );
                assert!((found.4 - expected.4).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn steps_from_a_state_add_up_to_one() {
        let mut steps = Steps::new(RATES);
        for distance in [1, 10, 1_000_000] {
            for row in steps.over(distance) {
                let sum: f64 = row.iter().map(|log| log.exp()).sum();
                assert!((sum - 1.0).abs() < 1e-12);
            }
        }
    }
}
