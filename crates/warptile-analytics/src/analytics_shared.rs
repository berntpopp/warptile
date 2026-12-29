//! Score tests of one allele for several traits in one pass over the subjects.
//!
//! The dosages and the covariates are the same for all traits with the same subjects. In parts that fit the
//! first cache, both are read once for all of them.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use fearless_simd::Simd;

use crate::analytics_batch::Found;
use crate::analytics_blocks::{LANES, Lanes, add_times, lanes, times, with_vectors};
use crate::analytics_close::Close;
use crate::analytics_linalg::solve_lower;
use crate::analytics_null::Null;
use crate::analytics_orders::derivatives;
use crate::analytics_projection::Projection;
use crate::analytics_singles::{CHUNK, Columns, Singles, put};

/// The list of carriers is slower if they are more than one of this many subjects.
const SUBJECTS_PER_CARRIER: usize = 8;

/// A trait and its fit without the allele.
pub(crate) struct Fitted<'a> {
    pub(crate) y: &'a [f64],
    pub(crate) null: &'a Null,
    pub(crate) columns: &'a [Columns],
    /// The fit without the subjects that lack a genotype, if there are any.
    pub(crate) close: Option<&'a Close<'a>>,
}

/// Dosages by block, as the difference to the commonest one. `None` if there are few.
pub(crate) fn by_block(subjects: usize, others: &[(usize, f64)]) -> Option<Vec<Lanes>> {
    if others.len().saturating_mul(SUBJECTS_PER_CARRIER) < subjects {
        return None;
    }
    let mut out = vec![[0.0; LANES]; subjects.div_ceil(LANES)];
    let values = out.as_flattened_mut();
    for &(s, dosage) in others {
        *values.get_mut(s)? = dosage;
    }
    Some(out)
}

/// Sums of a trait.
struct Sums {
    xty: Lanes,
    score: Lanes,
    total: Lanes,
    first: Lanes,
    along: Vec<f64>,
}

/// Products of the dosages with every trait. The result of one does not depend on the others.
pub(crate) fn project(dosages: &[Lanes], traits: &[Fitted<'_>]) -> Vec<Found> {
    with_vectors!(simd => project_with(simd, dosages, traits))
}

#[inline(always)]
fn project_with<S: Simd>(simd: S, dosages: &[Lanes], traits: &[Fitted<'_>]) -> Vec<Found> {
    let new = |t: &Fitted<'_>| Sums {
        xty: [0.0; LANES],
        score: [0.0; LANES],
        total: [0.0; LANES],
        first: [0.0; LANES],
        along: vec![0.0; t.null.coefficients.len()],
    };
    let mut sums: Vec<Sums> = traits.iter().map(new).collect();
    for (nth, dosages) in dosages.chunks(CHUNK / LANES).enumerate() {
        for (sums, t) in sums.iter_mut().zip(traits) {
            sums.add(simd, nth, dosages, t);
        }
    }
    let mut out = Vec::with_capacity(traits.len());
    for (mut sums, t) in sums.into_iter().zip(traits) {
        // The intercept's sum is the largest. Those of the others need fewer digits.
        if let Some(first) = sums.along.first_mut() {
            *first = sums.first.iter().sum();
        }
        let lower = t.close.map_or(&t.null.lower, |close| &close.lower);
        out.push(Found {
            xty: sums.xty.iter().sum(),
            projection: Projection {
                score: sums.score.iter().sum(),
                total: sums.total.iter().sum(),
                explained: solve_lower(lower, &sums.along),
            },
        });
    }
    out
}

/// Part `nth` of the values by subject.
fn chunk(values: &[f64], nth: usize) -> impl Iterator<Item = &[f64]> {
    let values = values.chunks(CHUNK).nth(nth).unwrap_or_default();
    values.chunks(LANES)
}

impl Sums {
    #[inline(always)]
    fn add<S: Simd>(&mut self, simd: S, nth: usize, dosages: &[Lanes], t: &Fitted<'_>) {
        let Some(columns) = t.columns.get(nth) else {
            return;
        };
        let mut changes: Singles = [0.0; CHUNK];
        if let Some(close) = t.close {
            changes = columns.linear(simd, &close.step);
        }
        let mut weighted: Singles = [0.0; CHUNK];
        let values = chunk(&t.null.residual, nth).zip(chunk(&t.null.weight, nth));
        let values = chunk(t.y, nth).zip(values);
        let parts = weighted.as_chunks_mut::<LANES>().0.iter_mut();
        let parts = parts.zip(changes.as_chunks::<LANES>().0).zip(dosages);
        for (((weighted, changes), dosages), (y, (residuals, weights))) in parts.zip(values) {
            let (mut residuals, mut weights) = (lanes(residuals, 0.0), lanes(weights, 0.0));
            let mut y = lanes(y, 0.0);
            for y in &mut y {
                *y = if y.is_nan() { 0.0 } else { *y };
            }
            if t.close.is_some() {
                let values = residuals.iter_mut().zip(&mut weights);
                for (((residual, weight), y), change) in values.zip(&y).zip(changes) {
                    let change = f64::from(*change);
                    let (less, more) = derivatives(*weight, y - *residual).along(*weight, change);
                    *residual -= less;
                    *weight += more;
                }
            }
            add_times(&mut self.xty, &y, dosages);
            add_times(&mut self.score, &residuals, dosages);
            let products = times(&weights, dosages);
            add_times(&mut self.total, &products, dosages);
            for (sum, product) in self.first.iter_mut().zip(&products) {
                *sum += product;
            }
            put(weighted, &products);
        }
        columns.add_products(simd, &weighted, &mut self.along);
    }
}
