#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::needless_range_loop
)]

use super::*;
use crate::analytics_folds::Folds;
use crate::analytics_linalg::{cholesky, solve_lower, solve_lower_transposed};

const SUBJECTS: usize = 430;

/// A number between 0 and 1 without a pattern.
fn noise(seed: usize) -> f64 {
    let seed = f64::from(u32::try_from(seed).unwrap());
    ((seed * 12.9898).sin() * 43_758.545).fract().abs()
}

/// Copies by site and subject; `None` without a genotype.
fn genotypes(sites: usize) -> Vec<Vec<Option<u8>>> {
    let site = |i: usize| {
        let frequency = 0.05 + 0.9 * noise(i + 1);
        let of = |s: usize| {
            let copy = |k: usize| u8::from(noise(i * 1_009 + s * 2 + k + 50_000) < frequency);
            (!i.is_multiple_of(3) || noise(i * 311 + s) > 0.04).then(|| copy(0) + copy(1))
        };
        (0..SUBJECTS).map(of).collect()
    };
    (0..sites).map(site).collect()
}

fn ridge(gram: &[Vec<f64>], right: &[f64], shrinkage: f64) -> Vec<f64> {
    let mut rows: Vec<Vec<f64>> = gram
        .iter()
        .enumerate()
        .map(|(i, r)| r[..=i].to_vec())
        .collect();
    for row in &mut rows {
        *row.last_mut().unwrap() += shrinkage;
    }
    let lower = cholesky(&rows, 0.0).unwrap();
    solve_lower_transposed(&lower, &solve_lower(&lower, right))
}

/// Fits `y` to the columns for all but one fold at a time; predictions by shrinkage and column.
fn out_of_fold(
    columns: &[Vec<f64>],
    y: &[f64],
    fold_of: &[usize],
    shrinkage: f64,
) -> Vec<Vec<f64>> {
    let mut out = vec![vec![0.0; y.len()]; columns.len()];
    for fold in 0..5 {
        let kept: Vec<usize> = (0..y.len()).filter(|s| fold_of[*s] != fold).collect();
        let product = |a: &[f64], b: &[f64]| kept.iter().map(|&s| a[s] * b[s]).sum::<f64>();
        let gram: Vec<Vec<f64>> = columns
            .iter()
            .map(|a| columns.iter().map(|b| product(a, b)).collect())
            .collect();
        let right: Vec<f64> = columns.iter().map(|a| product(a, y)).collect();
        let effects = ridge(&gram, &right, shrinkage);
        for ((out, column), effect) in out.iter_mut().zip(columns).zip(effects) {
            for s in (0..y.len()).filter(|s| fold_of[*s] == fold) {
                out[s] = column[s] * effect;
            }
        }
    }
    out
}

fn standardise(column: &mut [f64], n: f64) -> f64 {
    let deviation = (column.iter().map(|x| x * x).sum::<f64>() / n).sqrt();
    for x in column {
        *x /= deviation;
    }
    deviation
}

#[test]
#[allow(clippy::too_many_lines, reason = "the whole reference calculation")]
fn predictions_equal_those_of_dense_matrices() {
    let taking_part: Vec<bool> = (0..SUBJECTS).map(|s| s % 17 != 3).collect();
    let members: Vec<usize> = (0..SUBJECTS).filter(|s| taking_part[*s]).collect();
    let n = f64::from(u32::try_from(members.len()).unwrap());
    let sites = [genotypes(34), genotypes(21)];
    let covariate: Vec<Option<f64>> = (0..SUBJECTS)
        .map(|s| taking_part[s].then(|| noise(s + 9)))
        .collect();
    let traits: Vec<Vec<Option<f64>>> = (0..2)
        .map(|t| {
            let value = |s: usize| {
                let sites = sites.iter().flatten().step_by(3 + t);
                let sum: f64 = sites.map(|site| f64::from(site[s].unwrap_or(1))).sum();
                sum + 9.0 * noise(s + 700 * (t + 1)) + covariate[s].unwrap_or(0.0)
            };
            let known = |s: usize| t == 0 || s % 13 != 5;
            (0..SUBJECTS).map(|s| known(s).then(|| value(s))).collect()
        })
        .collect();

    let folds = Folds::new(&taking_part).unwrap();
    let variants: Vec<Vec<Variant>> = sites
        .iter()
        .map(|sites| {
            let variant = |site: &Vec<Option<u8>>| {
                let subjects = || (0_u32..).zip(site);
                let carriers: Vec<(u32, u8)> = subjects()
                    .filter_map(|(s, x)| Some((s, (*x)?)))
                    .filter(|(_, x)| *x > 0)
                    .collect();
                let without = subjects().filter(|(_, x)| x.is_none()).map(|(s, _)| s);
                Variant::new(&folds, &carriers, without).unwrap()
            };
            sites.iter().map(variant).collect()
        })
        .collect();
    let cohort = Cohort::new(folds, &traits, std::slice::from_ref(&covariate));
    let read = |contig: usize, wanted: &Range<usize>| {
        let some: &[Variant] = &variants[contig][wanted.clone()];
        Ok(Cow::Borrowed(some))
    };
    let calculate = |plan| predict(&cohort, &[34, 21], read, plan).unwrap();
    let mut plan = Plan {
        to_file: true,
        blocks: 1,
        traits: 1,
        fits: 1,
        block_size: SITES_PER_BLOCK,
        spill_grams: false,
    };
    let from_file = calculate(plan);
    let mut spilled_plan = plan;
    spilled_plan.spill_grams = true;
    let from_spilled = calculate(spilled_plan);
    (plan.to_file, plan.blocks, plan.traits, plan.fits) = (false, 9, 2, 7);
    let found = calculate(plan);
    for (a, (b, c)) in found.iter().zip(from_file.iter().zip(&from_spilled)) {
        assert_eq!(a.explained.to_bits(), b.explained.to_bits());
        assert_eq!(a.explained.to_bits(), c.explained.to_bits());
        let bits = |p: &Predicted| -> Vec<u32> {
            let values = p.parts.iter().flatten();
            values.map(|x| x.to_bits()).collect()
        };
        assert_eq!(bits(a), bits(b));
        assert_eq!(bits(a), bits(c));
    }

    // The same with a dense matrix of everybody who takes part.
    let fold_of: Vec<usize> = (0..members.len()).map(|nth| nth % 5).collect();
    let one = vec![1.0; members.len()];
    let covariate: Vec<f64> = members.iter().map(|&s| covariate[s].unwrap()).collect();
    let mean = covariate.iter().sum::<f64>() / n;
    let centred: Vec<f64> = covariate.iter().map(|x| x - mean).collect();
    let after_covariates = |column: &mut Vec<f64>| {
        for other in [&one, &centred] {
            let along = dot(column, other) / dot(other, other);
            for (x, other) in column.iter_mut().zip(other) {
                *x -= along * other;
            }
        }
    };
    let dense = |site: &Vec<Option<u8>>| {
        let values = members.iter().map(|&s| site[s].map(f64::from));
        let called: Vec<f64> = values.clone().flatten().collect();
        let mean = called.iter().sum::<f64>() / f64::from(u32::try_from(called.len()).unwrap());
        let mut column: Vec<f64> = values.map(|x| x.unwrap_or(mean)).collect();
        after_covariates(&mut column);
        standardise(&mut column, n);
        column
    };
    for (nth, found) in found.iter().enumerate() {
        let known: Vec<bool> = members.iter().map(|&s| traits[nth][s].is_some()).collect();
        let values: Vec<f64> = members.iter().filter_map(|&s| traits[nth][s]).collect();
        let n_known = f64::from(u32::try_from(values.len()).unwrap());
        let mean = values.iter().sum::<f64>() / n_known;
        let y = members
            .iter()
            .map(|&s| traits[nth][s].map_or(0.0, |y| y - mean));
        let mut y: Vec<f64> = y.collect();
        after_covariates(&mut y);
        for (y, _) in y.iter_mut().zip(&known).filter(|(_, known)| !**known) {
            *y = 0.0;
        }
        let scale = standardise(&mut y, n_known);
        let mut predictors: Vec<(usize, Vec<f64>)> = Vec::new();
        for (contig, sites) in sites.iter().enumerate() {
            let columns: Vec<Vec<f64>> = sites.iter().map(dense).collect();
            for shrinkage in shrinkages(55) {
                let parts = out_of_fold(&columns, &y, &fold_of, shrinkage);
                let sum = |s| parts.iter().map(|part| part[s]).sum();
                let mut column: Vec<f64> = (0..members.len()).map(sum).collect();
                standardise(&mut column, n);
                predictors.push((contig, column));
            }
        }
        let columns: Vec<Vec<f64>> = predictors.iter().map(|(_, c)| c.clone()).collect();
        let fits = shrinkages(columns.len()).map(|shrinkage| {
            let parts = out_of_fold(&columns, &y, &fold_of, shrinkage);
            let mut contigs = vec![vec![0.0; members.len()]; 2];
            for ((contig, _), part) in predictors.iter().zip(&parts) {
                for (sum, x) in contigs[*contig].iter_mut().zip(part) {
                    *sum += x;
                }
            }
            let left = (0..members.len()).filter(|s| known[*s]);
            let left = left.map(|s| (y[s] - contigs[0][s] - contigs[1][s]).powi(2));
            (left.sum::<f64>(), contigs)
        });
        let best = fits.iter().min_by(|a, b| a.0.total_cmp(&b.0)).unwrap();
        assert!((found.explained - (1.0 - best.0 / dot(&y, &y))).abs() < 1e-5);
        assert!(found.explained > 0.1, "{}", found.explained);
        for (found, expected) in found.parts.iter().zip(&best.1) {
            for (s, x) in found.iter().enumerate() {
                match members.binary_search(&s) {
                    Ok(at) => assert!((f64::from(*x) - expected[at] * scale).abs() < 1e-4 * scale),
                    Err(_) => assert!(x.is_nan()),
                }
            }
        }
    }
}
