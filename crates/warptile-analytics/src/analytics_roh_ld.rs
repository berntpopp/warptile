//! Empirical cohort linkage-disequilibrium (`r^2`) lookback composite-likelihood weighting for
//! [`crate::AnalyticsEngine::call_roh_with_summary`].
//!
//! Uses a sliding lookback of [`LD_LOOKBACK`] (`4`) preceding sites within `ld_window_bp` and
//! finite-sample bias-corrected diploid pairwise `r^2` (Weir & Hill `1 / (n - 1)` correction)
//! computed over a fixed store-wide cohort panel so weights do not depend on `--samples`.

use std::collections::VecDeque;

use super::{Class, HETEROZYGOUS, Position, RohParams, RohSegment, UNUSABLE};
use crate::analytics::u64_to_f64;
use crate::hmm::{Chain, Evidence, Run, Steps};
use rayon::prelude::*;
use warptile_core::ContigId;

const PERSONS_PER_TASK: usize = 128;
pub(super) type RohChain = Chain<2, 3>;

/// Extends ROH Viterbi chains across `positions` in parallel chunks.
pub(super) fn extend(
    chains: &mut [RohChain],
    out: &mut [Vec<RohSegment>],
    positions: &[Position],
    contig: ContigId,
    params: &RohParams,
) {
    let (begin, end) = (params.begin_per_bp, params.end_per_bp);
    let start = [end, begin].map(|rate| (rate / (begin + end)).ln());
    let rates = [[0.0, begin], [end, 0.0]];
    chains
        .par_chunks_mut(PERSONS_PER_TASK)
        .zip(out.par_chunks_mut(PERSONS_PER_TASK))
        .enumerate()
        .for_each(|(task, (chains, out))| {
            let mut steps = Steps::new(rates);
            let first = task.saturating_mul(PERSONS_PER_TASK);
            for position in positions {
                for ((chain, out), class) in chains
                    .iter_mut()
                    .zip(out.iter_mut())
                    .zip(position.classes.iter().skip(first))
                {
                    let Some(logs) = position.logs.get(usize::from(*class)) else {
                        continue;
                    };
                    if chain.has_gap(position.pos, params.max_gap_bp) {
                        chain.finish(|_, run| out.extend(segment(contig, run, params)));
                    }
                    let counts = [
                        1,
                        (*class > HETEROZYGOUS).into(),
                        (*class == HETEROZYGOUS).into(),
                    ];
                    let ev = Evidence {
                        pos: position.pos,
                        logs,
                        counts,
                    };
                    chain.add(&ev, &mut steps, &start);
                }
            }
        });
}

/// Converts a Viterbi run into a [`RohSegment`] if it meets minimum site and length thresholds.
pub(super) fn segment(contig: ContigId, run: &Run<3>, params: &RohParams) -> Option<RohSegment> {
    let end = run.last.saturating_add(1);
    let length = end.saturating_sub(run.first);
    let [sites, hom_alt, het] = run.counts.map(|n| usize::try_from(n).unwrap_or(usize::MAX));
    (sites >= params.min_sites && length >= params.min_length_bp).then(|| RohSegment {
        contig,
        start_0based: run.first,
        end_0based_excl: end,
        length_bp: length,
        site_count: sites,
        hom_alt_count: hom_alt,
        het_count: het,
        phred_quality: run.phred(),
    })
}

/// Number of preceding sites compared within `ld_window_bp` to bound LD lookback cost at `O(1)`.
pub const LD_LOOKBACK: usize = 4;

/// Maximum live subjects sampled into the store-wide LD calibration panel.
pub(super) const LD_PANEL_MAX: usize = 4_096;

/// Applies pairwise LD weights `w_i = (1 - max r^2_adj).clamp(0.05, 1.0)` to `positions`,
/// evaluating `r^2` across the fixed store-wide cohort panel (`ld_classes`).
/// Returns `(weight_sum, pairs_skipped_low_n)`.
pub(super) fn apply_ld_weights(
    positions: &mut [Position],
    history: &mut VecDeque<(u32, Vec<Class>)>,
    params: &RohParams,
) -> (f64, u64) {
    let Some(win_bp) = params.ld_window_bp.filter(|&w| w > 0) else {
        return (u64_to_f64(u64::try_from(positions.len()).unwrap_or(0)), 0);
    };
    let mut sum = 0.0_f64;
    let mut skipped_low_n = 0_u64;
    for pos in positions {
        let mut max_r2 = 0.0_f64;
        for (_, prev) in history
            .iter()
            .filter(|(p, _)| pos.pos.saturating_sub(*p) <= win_bp)
        {
            match pairwise_r2_adjusted(&pos.ld_classes, prev, params.ld_min_cohort) {
                Some(r2) => max_r2 = max_r2.max(r2),
                None => skipped_low_n = skipped_low_n.saturating_add(1),
            }
        }
        let weight = (1.0 - max_r2).clamp(0.05, 1.0);
        sum += weight;
        if weight < 1.0 {
            for pair in &mut pos.logs {
                pair[0] *= weight;
                pair[1] *= weight;
            }
        }
        if history.len() >= LD_LOOKBACK {
            history.pop_front();
        }
        history.push_back((pos.pos, std::mem::take(&mut pos.ld_classes)));
    }
    (sum, skipped_low_n)
}

/// Finite-sample bias-corrected diploid squared correlation `r^2_adj` between two sites.
///
/// Returns `None` when fewer than `min_cohort` subjects have usable diploid genotypes at both
/// sites (treated as unlinked weight `1.0`). For `n >= min_cohort`, subtracts the finite-sample
/// expectation `b = 1 / (n - 1)` and rescales `(r^2 - b) / (1 - b)`.
pub(super) fn pairwise_r2_adjusted(
    left: &[Class],
    right: &[Class],
    min_cohort: usize,
) -> Option<f64> {
    let [mut sx, mut sy, mut sxx, mut syy, mut sxy] = [0.0_f64; 5];
    let mut count = 0_u32;
    for (&ca, &cb) in left
        .iter()
        .zip(right)
        .filter(|&(&ca, &cb)| ca != UNUSABLE && cb != UNUSABLE)
    {
        let dx = f64::from(u8::from(ca != 0) + u8::from(ca > HETEROZYGOUS));
        let dy = f64::from(u8::from(cb != 0) + u8::from(cb > HETEROZYGOUS));
        count = count.saturating_add(1);
        sx += dx;
        sy += dy;
        sxx += dx * dx;
        syy += dy * dy;
        sxy += dx * dy;
    }
    if usize::try_from(count).unwrap_or(0) < min_cohort.max(2) {
        return None;
    }
    let nf = f64::from(count);
    let cov = nf.mul_add(sxy, -(sx * sy));
    let denom = nf.mul_add(sxx, -(sx * sx)) * nf.mul_add(syy, -(sy * sy));
    if denom <= 1e-12 {
        return Some(0.0);
    }
    let raw_r2 = ((cov * cov) / denom).clamp(0.0, 1.0);
    let bias = 1.0 / (nf - 1.0);
    if bias >= 1.0 {
        return Some(0.0);
    }
    Some(((raw_r2 - bias) / (1.0 - bias)).clamp(0.0, 1.0))
}
