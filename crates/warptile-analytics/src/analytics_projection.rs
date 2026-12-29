//! Products of the dosages of an allele with a trait and its covariates.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use crate::analytics_blocks::vectorised;
use crate::analytics_linalg::{MAX_INFLATION, dot, solve_lower};
use crate::analytics_null::Null;
use crate::analytics_relatives::Precision;

/// Products of a dosage with a trait and its covariates.
pub(crate) struct Projection {
    pub(crate) score: f64,
    /// Squared length of the dosage before covariates are removed.
    pub(crate) total: f64,
    /// The part that the covariates explain is the square of this vector.
    pub(crate) explained: Vec<f64>,
}

impl Projection {
    /// Variance of the score in units of the residual variance.
    pub(crate) fn left(&self) -> f64 {
        self.total - dot(&self.explained, &self.explained)
    }

    /// The same, `None` if the covariates explain the genotype (almost) completely. A constant
    /// genotype is explained by the intercept. That the intercept explains much of a common allele is
    /// no collinearity.
    pub(crate) fn variance(&self) -> Option<f64> {
        let variance = self.left();
        let first = self.explained.first().copied().unwrap_or(0.0);
        let centred = first.mul_add(-first, self.total);
        let usable = variance > 1e-9 * self.total && variance * MAX_INFLATION >= centred;
        usable.then_some(variance)
    }
}

impl Null {
    /// Products of a dosage. `rows` are the covariates by subject.
    pub(crate) fn project(&self, carriers: &[(usize, f64)], rows: &[f64]) -> Option<Projection> {
        vectorised(
            #[inline(always)]
            || match &self.relatives {
                Some(precision) => self.project_related(precision, carriers),
                None => self.project_without_relatives(carriers, rows),
            },
        )
    }

    #[inline(always)]
    fn project_related(
        &self,
        precision: &Precision,
        carriers: &[(usize, f64)],
    ) -> Option<Projection> {
        let mut dosages = vec![0.0; self.residual.len()];
        for &(s, dosage) in carriers {
            *dosages.get_mut(s)? = dosage;
        }
        let mut along = vec![0.0; self.coefficients.len()];
        let (mut score, mut total) = (0.0, 0.0);
        for &(s, dosage) in carriers {
            score += self.residual.get(s)? * dosage;
            // Every pair counts once here and stands for both orders.
            let links = precision.links.get(s)?;
            let later = links.get(links.partition_point(|link| link.0 < s)..)?;
            let later = later.iter();
            let around: f64 = later
                .filter_map(|(other, value)| Some(value * dosages.get(*other)?))
                .sum();
            total += dosage * precision.diagonal.get(s)?.mul_add(dosage, 2.0 * around);
            for (sum, x) in along.iter_mut().zip(self.row(&precision.rows, s)) {
                *sum += dosage * x;
            }
        }
        for clan in precision.clans.iter() {
            total += clan.around(carriers, &dosages, &precision.diagonal)?;
        }
        Some(Projection {
            score,
            total,
            explained: solve_lower(&precision.lower, &along),
        })
    }

    /// The same as if the polygenic effects were known.
    #[inline(always)]
    pub(crate) fn project_without_relatives(
        &self,
        carriers: &[(usize, f64)],
        rows: &[f64],
    ) -> Option<Projection> {
        let mut along = vec![0.0; self.coefficients.len()];
        let (mut score, mut total) = (0.0, 0.0);
        for &(s, dosage) in carriers {
            let weighted = self.weight.get(s)? * dosage;
            score += self.residual.get(s)? * dosage;
            total += weighted * dosage;
            for (sum, x) in along.iter_mut().zip(self.row(rows, s)) {
                *sum += weighted * x;
            }
        }
        Some(Projection {
            score,
            total,
            explained: solve_lower(&self.lower, &along),
        })
    }

    #[inline(always)]
    fn row<'a>(&self, rows: &'a [f64], subject: usize) -> &'a [f64] {
        let width = self.coefficients.len();
        let start = subject.saturating_mul(width);
        rows.get(start..start.saturating_add(width))
            .unwrap_or_default()
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;
    use crate::analytics_relatives::Relatives;

    /// Coding by the commonest dosage must not change a test, with and without relatives, and also
    /// for expected dosages of subjects without a genotype.
    #[test]
    fn recoded_dosages_give_the_same_test() {
        let subjects = 60_usize;
        let mut state = 7_u64;
        let mut random = move || {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            u32::try_from(state >> 40).unwrap()
        };
        let mut rows = Vec::new();
        let mut y = Vec::new();
        for _ in 0..subjects {
            let x = f64::from(random() % 1_000) / 500.0 - 1.0;
            rows.extend([1.0, x]);
            y.push(x + f64::from(random() % 1_000) / 300.0);
        }
        let everyone = vec![true; subjects];
        let pairs: Vec<_> = (0..20).map(|i| (3 * i, 3 * i + 1, 0.25)).collect();
        let related = Relatives::new(&pairs, subjects);
        let nulls = [
            Null::linear(&y, &rows, 2, &everyone).unwrap(),
            related.linear(&y, &rows, 2, &everyone, Some(0.5)).unwrap(),
        ];
        let mut recoded = 0;
        for null in nulls {
            for reference in [1, 4, 30, 95] {
                // The order of carriers does not matter.
                let mut carriers: Vec<(usize, f64)> = (0..subjects)
                    .rev()
                    .map(|s| {
                        let copies = (0..2).filter(|_| random() % 100 >= reference).count();
                        (s, f64::from(u32::try_from(copies).unwrap()))
                    })
                    .collect();
                carriers.first_mut().unwrap().1 = 0.37;
                carriers.retain(|c| c.1 > 0.0);
                let plain = null.project(&carriers, &rows).unwrap();
                let coded = null.recode(&carriers);
                recoded += usize::from(coded.common > 0.0);
                let other = null.project(&coded.others, &rows).unwrap();
                assert!((plain.score - other.score).abs() < 1e-9);
                assert!((plain.left() - other.left()).abs() < 1e-9);
            }
        }
        assert!(recoded >= 4, "{recoded}");
    }
}
