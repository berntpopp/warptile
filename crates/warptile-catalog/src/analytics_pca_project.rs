//! Places further people among the principal components of others.
//!
//! A person who was part of the calculation has pulled each component a little to the own genotypes. The
//! plain projection of somebody else lacks this pull and lies too close to 0, the more so the smaller the
//! eigenvalue is. With the person among the others, the value `t` of a component of length 1 with the
//! eigenvalue `v` would have to satisfy `t = p + t r / v`, where `p` is the projection and `r` the mean
//! square of the genotypes that the components do not explain. So `t = p / (1 - r / v)`.
//!
//! This is the value
//! that the person would have as one of the people of the calculation, so both can be compared.

use std::collections::HashMap;

use warptile_core::{AlleleUid, CoreError};

use crate::analytics::usize_to_f64;
use crate::analytics_loco_memory::as_u64;
use crate::analytics_pca::{PcaLoadings, Terms, add_to_people};
use crate::analytics_pca_basis::Wide;
use crate::analytics_site_planes::SitePlan;
use crate::analytics_subset_sums::COLUMNS;
use crate::engine::WarptileEngine;

/// Largest factor of the correction. Beyond it, the component is noise for this person.
const MOST_PULL: f64 = 10.0;

/// People placed among the components of others.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Projection {
    /// By person, in the order of [`SitePlan::subjects`], one value for each component; not a number
    /// without a genotype.
    pub scores: Vec<f64>,
    /// The part of the alleles for which each person has a genotype.
    pub called: Vec<f64>,
    /// The mean scaled genotype of each person. It is close to 0 for everybody, unless genotypes are
    /// missing where a person has two copies of `REF`, as in a VCF file of one person.
    pub means: Vec<f64>,
    /// Like the scores, the squared error that missing genotypes lead to.
    pub variances: Vec<f64>,
    /// Alleles of the loadings with a genotype of anybody.
    pub alleles: usize,
    /// Mean factor of the correction of each component.
    pub factors: Vec<f64>,
    /// Error of each component that missing genotypes lead to, as a part of the standard deviation of the
    /// people of the calculation: the root of its mean square, as expected from the number of alleles.
    pub errors: Vec<f64>,
    /// Values for which the factor would have been above 10.
    pub limited: usize,
}

impl WarptileEngine {
    /// Places the people of `plan` among the components of `loadings`, whose alleles `plan` has to have.
    /// `correct` removes the pull towards 0.
    ///
    /// # Errors
    /// Returns storage and decoding errors, and [`CoreError::Codec`] if there is too little memory.
    pub fn project_pca(
        &self,
        plan: &SitePlan,
        loadings: &PcaLoadings,
        correct: bool,
    ) -> Result<Projection, CoreError> {
        let width = loadings.eigenvalues.len();
        let people = plan.subjects().len();
        // Projections, then the sum of the squared loadings of the genotypes that a person has, then
        // the square of these genotypes, their number and their sum.
        let columns = width.saturating_mul(2).saturating_add(3);
        let blocks = columns.div_ceil(COLUMNS);
        let bytes = as_u64(columns.next_multiple_of(COLUMNS)).saturating_mul(8);
        let ahead = plan.check_memory(as_u64(people).saturating_mul(bytes))?;
        let known = loadings.alleles.iter().zip(0_usize..);
        let known: HashMap<&AlleleUid, usize> = known.collect();
        let mut sums = vec![vec![[0.0; COLUMNS]; people]; blocks];
        let mut alleles = 0_usize;
        let frequency = |uid: &AlleleUid, _: &_| {
            let nth = known.get(uid)?;
            loadings.frequencies.get(*nth).copied()
        };
        self.scaled_sites(plan, ahead, (0, 0), frequency, |sites, _| {
            let with_data = sites.iter().filter(|site| site.planes.called > 0);
            alleles = alleles.saturating_add(with_data.count());
            for (block, sums) in sums.iter_mut().enumerate() {
                let first = block.saturating_mul(COLUMNS);
                let terms = sites.iter().map(|site| {
                    let nth = known.get(&site.uid).copied().unwrap_or(0);
                    let row = loadings.values.chunks_exact(width).nth(nth);
                    let row = row.unwrap_or_default();
                    let term = |value: f64| -> Wide {
                        let of = |column: usize| match column.checked_sub(width) {
                            None => value * row.get(column).copied().unwrap_or(0.0),
                            Some(square) => match row.get(square) {
                                Some(loading) => loading * loading,
                                None if square == width => value * value,
                                None if square == width.saturating_add(1) => 1.0,
                                None => value,
                            },
                        };
                        std::array::from_fn(|c| of(first.saturating_add(c)))
                    };
                    let [none, one, two] = site.values.map(term);
                    Terms::new([none, one, two, [0.0; COLUMNS]])
                });
                add_to_people(&sites, &terms.collect::<Vec<Terms>>(), sums);
            }
        })?;
        Ok(finish_projection(&sums, loadings, people, alleles, correct))
    }
}

fn finish_projection(
    sums: &[Vec<[f64; COLUMNS]>],
    loadings: &PcaLoadings,
    people: usize,
    alleles: usize,
    correct: bool,
) -> Projection {
    let width = loadings.eigenvalues.len();
    let all = usize_to_f64(loadings.count);
    let mut out = Projection {
        alleles,
        factors: vec![0.0; width],
        errors: vec![0.0; width],
        ..Projection::default()
    };
    let mut placed = 0_usize;
    for person in 0..people {
        let row: Vec<f64> = sums
            .iter()
            .filter_map(|b| b.get(person))
            .flatten()
            .copied()
            .collect();
        let (along, rest) = row.split_at_checked(width).unwrap_or_default();
        let (weights, rest) = rest.split_at_checked(width).unwrap_or_default();
        let [square, called, sum, ..] = *rest else {
            continue;
        };
        out.called.push(called / all);
        out.means.push(sum / called);
        // As if the person had all genotypes (guard `w > 0.0` to avoid `0/0` when called).
        let along: Vec<f64> = along
            .iter()
            .zip(weights)
            .map(|(x, w)| {
                if called <= 0.0 {
                    f64::NAN
                } else if *w > 0.0 {
                    x / w
                } else {
                    0.0
                }
            })
            .collect();
        let explained: f64 = along.iter().map(|x| x * x).sum();
        let left = (square / called - explained / all).max(0.0);
        // The mean over fewer alleles has a larger variance.
        let more = left * (1.0 / called - 1.0 / all).max(0.0);
        placed = placed.saturating_add(usize::from(called > 0.0));
        for ((x, value), (sum, error)) in along
            .iter()
            .zip(&loadings.eigenvalues)
            .zip(out.factors.iter_mut().zip(&mut out.errors))
        {
            let factor = 1.0 / (1.0 - left / value);
            let factor = if !correct {
                1.0
            } else if factor > 0.0 && factor <= MOST_PULL {
                factor
            } else {
                out.limited = out.limited.saturating_add(usize::from(called > 0.0));
                MOST_PULL
            };
            let variance = factor * factor * more / value;
            if called > 0.0 {
                *sum += factor;
                *error += variance * usize_to_f64(loadings.people);
            }
            out.variances.push(variance);
            out.scores.push(factor * x / (value * all).sqrt());
        }
    }
    for sum in &mut out.factors {
        *sum /= usize_to_f64(placed.max(1));
    }
    for error in &mut out.errors {
        *error = (*error / usize_to_f64(placed.max(1))).sqrt();
    }
    out
}
