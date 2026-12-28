//! Products of a dosage with several traits of the same subjects, in a cohort with relatives.
//!
//! Traits differ in the covariance between relatives, but not in who is related. One visit of the
//! carriers and of the pairs among them therefore serves all traits, whose values are neighbours in
//! memory.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::sync::Arc;

use crate::analytics_blocks::vectorised;
use crate::analytics_case_control::Trait;
use crate::analytics_clans::ClanPrecision;
use crate::analytics_linalg::solve_lower;
use crate::analytics_projection::Projection;

/// More traits would push each other out of the processor cache.
const MOST_TRAITS: usize = 16;

/// Traits with the same subjects and covariates.
pub(crate) struct Batch {
    /// Numbers of the traits.
    pub(crate) traits: Vec<usize>,
    width: usize,
    /// Per subject, the traits, their residuals, and the diagonals of the inverse covariances.
    values: Vec<f64>,
    /// Per subject with relatives, the position of the products of its covariates in `products`.
    place: Vec<Option<usize>>,
    /// The products of the inverse covariances with the covariates, by trait.
    products: Vec<f64>,
    /// Per subject, the relatives that come later, and the position in `shared`.
    links: Vec<Vec<(usize, usize)>>,
    /// Inverse covariances between relatives, by trait.
    shared: Vec<f64>,
    /// The large groups of relatives, by trait, and the diagonals of the inverse covariances.
    clans: Vec<(Arc<Vec<ClanPrecision>>, Vec<f64>)>,
    /// The diagonal of everybody without relatives, by trait, if it is the same for all.
    alone: Option<Vec<f64>>,
    /// Covariates per subject.
    rows: Arc<Vec<f64>>,
    /// Factor of the information on the covariates, by trait.
    lower: Vec<Vec<Vec<f64>>>,
}

/// Products of one trait.
pub(crate) struct Found {
    /// With the trait itself.
    pub(crate) xty: f64,
    pub(crate) projection: Projection,
}

#[inline(always)]
fn part(values: &[f64], nth: usize, len: usize) -> Option<&[f64]> {
    let start = nth.checked_mul(len)?;
    values.get(start..start.checked_add(len)?)
}

#[inline(always)]
fn add_scaled(sums: &mut [f64], scale: f64, values: &[f64]) {
    for (sum, value) in sums.iter_mut().zip(values) {
        *sum += scale * value;
    }
}

/// Groups the traits that are in no batch by their subjects.
pub(crate) fn alike(traits: &[Trait], batches: &[Batch]) -> Vec<Vec<usize>> {
    let mut out: Vec<Vec<usize>> = Vec::new();
    for (nth, t) in traits.iter().enumerate() {
        if batches.iter().any(|b| b.traits.contains(&nth)) {
            continue;
        }
        // Expected dosages for relatives depend on more than who takes part.
        let is_like = |group: &&mut Vec<usize>| {
            let first = group.first().and_then(|first| traits.get(*first));
            first.is_some_and(|first| {
                let has_relatives = first.relatives.is_some() || t.relatives.is_some();
                !has_relatives && first.everyone == t.everyone
            })
        };
        match out.iter_mut().find(is_like) {
            Some(group) => group.push(nth),
            None => out.push(vec![nth]),
        }
    }
    out
}

impl Batch {
    /// Puts traits that can share their work together. Those that cannot are in none of the batches.
    pub(crate) fn all(traits: &[Trait]) -> Vec<Self> {
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for (nth, t) in traits.iter().enumerate() {
            if t.null.relatives.is_none() || !t.null.fitted {
                continue;
            }
            let fits = |group: &&mut Vec<usize>| {
                let first = group.first().and_then(|first| traits.get(*first));
                group.len() < MOST_TRAITS && first.is_some_and(|first| first.is_like(t))
            };
            match groups.iter_mut().find(fits) {
                Some(group) => group.push(nth),
                None => groups.push(vec![nth]),
            }
        }
        let groups = groups.into_iter().filter(|group| group.len() > 1);
        groups.filter_map(|g| Self::new(traits, g)).collect()
    }

    /// `None` if the traits differ in who is related.
    fn new(traits: &[Trait], numbers: Vec<usize>) -> Option<Self> {
        let traits: Vec<&Trait> = numbers.iter().filter_map(|n| traits.get(*n)).collect();
        let first = *traits.first()?;
        let precisions: Vec<_> = traits
            .iter()
            .map(|t| t.null.relatives.as_deref())
            .collect::<Option<_>>()?;
        let subjects = first.y.len();
        let mut out = Self {
            width: first.width,
            values: Vec::with_capacity(subjects.checked_mul(traits.len())?.checked_mul(3)?),
            place: Vec::with_capacity(subjects),
            products: Vec::new(),
            links: Vec::with_capacity(subjects),
            shared: Vec::new(),
            clans: Vec::new(),
            alone: None,
            rows: Arc::clone(&first.rows),
            lower: precisions.iter().map(|p| p.lower.clone()).collect(),
            traits: numbers,
        };
        let mut in_clan = vec![false; subjects];
        if !precisions.first()?.clans.is_empty() {
            for s in precisions
                .first()?
                .clans
                .iter()
                .flat_map(ClanPrecision::members)
            {
                *in_clan.get_mut(*s)? = true;
            }
            let clans = precisions
                .iter()
                .map(|p| (Arc::clone(&p.clans), p.diagonal.clone()));
            out.clans = clans.collect();
        }
        let mut is_same = true;
        for s in 0..subjects {
            for t in &traits {
                out.values.push(t.y(u32::try_from(s).ok()?).unwrap_or(0.0));
            }
            for t in &traits {
                out.values.push(*t.null.residual.get(s)?);
            }
            let diagonal = precisions.iter().map(|p| p.diagonal.get(s).copied());
            let diagonal: Vec<f64> = diagonal.collect::<Option<_>>()?;
            out.values.extend(&diagonal);
            let links: Vec<_> = precisions
                .iter()
                .map(|p| p.links.get(s))
                .collect::<Option<_>>()?;
            let related = *links.first()?;
            let same_relatives = |links: &&Vec<(usize, f64)>| {
                let others = links.iter().map(|link| link.0);
                others.eq(related.iter().map(|link| link.0))
            };
            if !links.iter().all(same_relatives) {
                return None;
            }
            let mut later = Vec::new();
            for (nth, (other, _)) in related.iter().enumerate().filter(|(_, link)| link.0 > s) {
                later.push((*other, out.shared.len() / links.len()));
                let values = links.iter().filter_map(|links| links.get(nth));
                out.shared.extend(values.map(|link| link.1));
            }
            out.links.push(later);
            if related.is_empty() && in_clan.get(s) == Some(&false) {
                out.place.push(None);
                if diagonal.iter().any(|d| *d > 0.0) {
                    is_same &= *out.alone.get_or_insert_with(|| diagonal.clone()) == diagonal;
                }
            } else {
                let size = out.width.checked_mul(precisions.len())?;
                out.place.push(Some(out.products.len() / size));
                for p in &precisions {
                    out.products.extend(part(&p.rows, s, out.width)?);
                }
            }
        }
        if !is_same {
            out.alone = None;
        }
        Some(out)
    }

    /// Products of each trait with the dosages of `others`. All but the first `known` of them are
    /// expected values, which do not count for `xty`.
    pub(crate) fn project(&self, others: &[(usize, f64)], known: usize) -> Option<Vec<Found>> {
        vectorised(
            #[inline(always)]
            || self.project_with(others, known),
        )
    }

    #[inline(always)]
    fn project_with(&self, others: &[(usize, f64)], known: usize) -> Option<Vec<Found>> {
        let (count, width) = (self.traits.len(), self.width);
        let mut dosages = vec![0.0; self.place.len()];
        for &(s, dosage) in others {
            *dosages.get_mut(s)? = dosage;
        }
        let empty = vec![0.0; count];
        let (mut xty, mut score, mut total) = (empty.clone(), empty.clone(), empty.clone());
        let mut around = empty;
        let size = count.checked_mul(width)?;
        let mut along = vec![0.0; size];
        let mut along_alone = vec![0.0; width];
        for (nth, &(s, dosage)) in others.iter().enumerate() {
            let values = part(&self.values, s, count.checked_mul(3)?)?;
            let (y, values) = values.split_at_checked(count)?;
            let (residuals, diagonal) = values.split_at_checked(count)?;
            if nth < known {
                add_scaled(&mut xty, dosage, y);
            }
            add_scaled(&mut score, dosage, residuals);
            add_scaled(&mut total, dosage * dosage, diagonal);
            if let Some(place) = *self.place.get(s)? {
                around.fill(0.0);
                for &(other, position) in self.links.get(s)? {
                    let other = *dosages.get(other)?;
                    if other != 0.0 {
                        add_scaled(&mut around, other, part(&self.shared, position, count)?);
                    }
                }
                // Every pair counts once here and stands for both orders.
                add_scaled(&mut total, 2.0 * dosage, &around);
                add_scaled(&mut along, dosage, part(&self.products, place, size)?);
                continue;
            }
            let row = part(&self.rows, s, width)?;
            if self.alone.is_some() {
                // Whoever is left out of the traits has a diagonal of 0.
                if diagonal.first().is_some_and(|d| *d > 0.0) {
                    add_scaled(&mut along_alone, dosage, row);
                }
            } else {
                for (along, d) in along.chunks_exact_mut(width).zip(diagonal) {
                    add_scaled(along, dosage * d, row);
                }
            }
        }
        for (along, d) in along
            .chunks_exact_mut(width)
            .zip(self.alone.iter().flatten())
        {
            add_scaled(along, *d, &along_alone);
        }
        for (total, (clans, diagonal)) in total.iter_mut().zip(&self.clans) {
            for clan in clans.iter() {
                *total += clan.around(others, &dosages, diagonal)?;
            }
        }
        let sums = xty.into_iter().zip(score).zip(total);
        let sums = sums.zip(along.chunks_exact(width).zip(&self.lower));
        Some(
            sums.map(|(((xty, score), total), (along, lower))| Found {
                xty,
                projection: Projection {
                    score,
                    total,
                    explained: solve_lower(lower, along),
                },
            })
            .collect(),
        )
    }
}
