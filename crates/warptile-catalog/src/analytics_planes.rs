//! Genotypes of a site as bit planes, for regressions on common alleles.
//!
//! Counts then need a few instructions per 64 subjects, for any number of traits, and a regression
//! visits only subjects that differ from the commonest genotype.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use std::borrow::Cow;

use crate::analytics_blocks::vectorised;
use crate::analytics_sites::{SiteGenotypes, is_rare};

/// One bit per subject.
pub(crate) type Plane = Vec<u64>;

/// Dosages less the commonest one, by subject. With an intercept among the covariates, a regression
/// gives the same effect as for the dosages, without cancellation when nearly everybody has the allele.
pub(crate) struct Coded<'a> {
    pub(crate) common: f64,
    /// Subjects with another dosage than `common`, and the difference.
    pub(crate) others: Cow<'a, [(usize, f64)]>,
}

/// The dosage that most subjects have, given the number of those with 0, 1 and 2 copies.
pub(crate) fn commonest(zero: u64, one: u64, two: u64) -> f64 {
    if zero >= one.max(two) {
        0.0
    } else if two >= one {
        2.0
    } else {
        1.0
    }
}

/// The plane of the subjects for whom `members` gives `true`.
pub(crate) fn plane_of(members: impl Iterator<Item = bool>) -> Plane {
    let mut plane = Plane::new();
    for (nth, member) in members.enumerate() {
        if nth.is_multiple_of(64) {
            plane.push(0);
        }
        if let Some(word) = plane.last_mut() {
            *word |= u64::from(member) << (nth % 64);
        }
    }
    plane
}

fn add(plane: &mut [u64], subject: u32) {
    let word = usize::try_from(subject / 64).unwrap_or(usize::MAX);
    if let Some(word) = plane.get_mut(word) {
        *word |= 1 << (subject % 64);
    }
}

/// Genotypes of all subjects at a site.
pub(crate) struct Planes<'a> {
    one: Cow<'a, [u64]>,
    two: Cow<'a, [u64]>,
    /// Subjects without a genotype or without a copy of the locus; empty if there are none.
    gone: Plane,
}

impl<'a> Planes<'a> {
    /// `None` if the allele is rare.
    pub(crate) fn of(site: &'a SiteGenotypes, subjects: usize) -> Option<Self> {
        let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
        let [one, two] = &site.planes;
        let words = subjects.div_ceil(64);
        let mut out = if one.len() == words && two.len() == words && words > 0 {
            Self {
                one: Cow::Borrowed(one),
                two: Cow::Borrowed(two),
                gone: Plane::new(),
            }
        } else if is_rare(count(site.carriers.len()), count(subjects)) {
            return None;
        } else {
            Self {
                one: Cow::Owned(vec![0; words]),
                two: Cow::Owned(vec![0; words]),
                gone: Plane::new(),
            }
        };
        if !site.carriers.is_empty() {
            let [one, two] = [out.one.to_mut(), out.two.to_mut()];
            for &(subject, dosage) in &site.carriers {
                add(if dosage == 1 { &mut *one } else { &mut *two }, subject);
            }
        }
        if !site.missing.is_empty() || !site.absent.is_empty() {
            out.gone.resize(words, 0);
        }
        for &subject in site.missing.iter().chain(&site.absent) {
            add(&mut out.gone, subject);
        }
        Some(out)
    }

    /// Subjects of `mask` with one and with two copies.
    pub(crate) fn carriers(&self, mask: &Plane) -> [u64; 2] {
        vectorised(
            #[inline(always)]
            || {
                let (mut one, mut two) = (0_u64, 0_u64);
                for ((&a, &b), &m) in self.one.iter().zip(self.two.iter()).zip(mask) {
                    one = one.wrapping_add(u64::from((a & m).count_ones()));
                    two = two.wrapping_add(u64::from((b & m).count_ones()));
                }
                [one, two]
            },
        )
    }

    /// For 64 subjects at a time, those of `mask` with a genotype other than `common`, and all with two
    /// copies and with one.
    #[inline(always)]
    pub(crate) fn words(&self, mask: &Plane, common: f64) -> impl Iterator<Item = (u64, u64, u64)> {
        let gone = self.gone.iter().copied().chain(std::iter::repeat(0));
        let words = self.one.iter().zip(self.two.iter()).zip(mask).zip(gone);
        words.map(move |(((one, two), mask), gone)| {
            let same = if common > 1.5 {
                *two
            } else if common > 0.5 {
                *one
            } else {
                !(one | two)
            };
            (mask & !gone & !same, *two, *one)
        })
    }

    /// Subjects of `mask` with a genotype other than `common`, ascending, and the difference to it.
    pub(crate) fn others(&self, mask: &Plane, common: f64) -> Vec<(usize, f64)> {
        let words = || self.words(mask, common);
        let differences = [0.0, 1.0, 2.0].map(|copies| copies - common);
        let count = |(others, ..): (u64, u64, u64)| u64::from(others.count_ones());
        let count = usize::try_from(words().map(count).sum::<u64>()).unwrap_or(0);
        let mut out = Vec::with_capacity(count);
        for ((mut left, is_two, is_one), start) in words().zip((0_usize..).step_by(64)) {
            while left != 0 {
                let bit = left.trailing_zeros();
                left &= left - 1;
                let copies = (is_one >> bit & 1) + 2 * (is_two >> bit & 1);
                let difference = differences.get(usize::try_from(copies).unwrap_or(0));
                let difference = difference.copied().unwrap_or(0.0);
                let bit = usize::try_from(bit).unwrap_or(0);
                out.push((start.saturating_add(bit), difference));
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use super::*;

    #[test]
    fn planes_hold_the_lists_of_the_site() {
        let subjects = 200_u32;
        for shift in 0..3 {
            let dosage = |s: u32| u8::try_from((s * s + shift) % 3).unwrap();
            let is_gone = |s: u32| s % 17 == 3;
            let is_member = |s: u32| !s.is_multiple_of(5);
            let mut site = SiteGenotypes::default();
            for s in 0..subjects {
                if s % 34 == 3 {
                    site.missing.push(s);
                } else if is_gone(s) {
                    site.absent.push(s);
                } else if dosage(s) > 0 {
                    site.carriers.push((s, dosage(s)));
                }
            }
            let planes = Planes::of(&site, 200).unwrap();
            let mask = plane_of((0..subjects).map(is_member));
            let present: Vec<u32> = (0..subjects)
                .filter(|&s| is_member(s) && !is_gone(s))
                .collect();
            let count = |d: u8| present.iter().filter(|&&s| dosage(s) == d).count();
            let count = |d: u8| u64::try_from(count(d)).unwrap();
            assert_eq!(planes.carriers(&mask), [count(1), count(2)]);
            for common in [0_u8, 1, 2] {
                let expected: Vec<(usize, f64)> = present
                    .iter()
                    .filter(|&&s| dosage(s) != common)
                    .map(|&s| {
                        let difference = f64::from(dosage(s)) - f64::from(common);
                        (usize::try_from(s).unwrap(), difference)
                    })
                    .collect();
                let others = planes.others(&mask, common.into());
                assert_eq!(others, expected);
            }
        }
        assert!(Planes::of(&SiteGenotypes::default(), 200).is_none());
    }

    #[test]
    fn ties_prefer_fewer_copies_only_for_zero() {
        assert_eq!(
            [commonest(5, 5, 5), commonest(1, 3, 3), commonest(1, 3, 2)],
            [0.0, 2.0, 1.0]
        );
    }
}
