//! Products of the dosages of an allele with a trait and its covariates.

#![allow(
    clippy::inline_always,
    reason = "these functions must become a part of the vectorised caller"
)]

use warptile_codec::WsylBlock;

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

    /// Mailman-factored projection of all sites in a `WSYL` block (`O((2|S| + popcnt(D)) * (p+2))`)
    /// when `self.relatives.is_none()`. Matches [`Self::project`] to `< 1e-12`.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn project_wsyl_block(
        &self,
        block: &WsylBlock,
        subjects: &[u16],
        subject_rows: &[usize],
        rows: &[f64],
    ) -> Option<Vec<Projection>> {
        if self.relatives.is_some() || subjects.len() != subject_rows.len() {
            return None;
        }
        let width = self.coefficients.len();
        let n_cols = width.saturating_add(2); // [residual, weight, weight * cov_0..width]
        let mut y_sub = vec![0.0_f64; subjects.len().saturating_mul(n_cols)];
        let mut hom_weight_sum = vec![0.0_f64; block.site_keys().len()];

        for (i, (&local, &row_idx)) in subjects.iter().zip(subject_rows).enumerate() {
            let r = *self.residual.get(row_idx)?;
            let w = *self.weight.get(row_idx)?;
            let cov_row = self.row(rows, row_idx);
            let off = i.saturating_mul(n_cols);
            if let Some(dst) = y_sub.get_mut(off..off.saturating_add(n_cols)) {
                if let Some(slot) = dst.first_mut() {
                    *slot = r;
                }
                if let Some(slot) = dst.get_mut(1) {
                    *slot = w;
                }
                if let Some(cov_dst) = dst.get_mut(2..) {
                    for (d, &c) in cov_dst.iter_mut().zip(cov_row) {
                        *d = w * c;
                    }
                }
            }
            let s = usize::from(local);
            let u0 = block.h0_syl().get(s).copied().unwrap_or(0);
            let u1 = block.h1_syl().get(s).copied().unwrap_or(0);
            if u0 != 0 && u1 != 0 {
                let p0 = block.dict().get(usize::from(u0)).copied().unwrap_or(0);
                let p1 = block.dict().get(usize::from(u1)).copied().unwrap_or(0);
                let mut both = p0 & p1;
                while both != 0 {
                    let b = usize::try_from(both.trailing_zeros()).unwrap_or(0);
                    both &= both.wrapping_sub(1);
                    if let Some(hw) = hom_weight_sum.get_mut(b) {
                        *hw += w;
                    }
                }
            }
        }
        let stats = block.mailman_gwas_subset(subjects, &y_sub, n_cols).ok()?;
        let mut out = Vec::with_capacity(block.site_keys().len());
        for (site_i, &hw) in hom_weight_sum.iter().enumerate() {
            let off = site_i.saturating_mul(n_cols);
            let cols = stats.xty.get(off..off.saturating_add(n_cols))?;
            let score = cols.first().copied().unwrap_or(0.0);
            let x_w = cols.get(1).copied().unwrap_or(0.0);
            let along = cols.get(2..).unwrap_or_default();
            // x^2 = x + 2 * 1_{hom} for x in {0, 1, 2}.
            let total = 2.0_f64.mul_add(hw, x_w);
            out.push(Projection {
                score,
                total,
                explained: solve_lower(&self.lower, along),
            });
        }
        Some(out)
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
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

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

    #[test]
    fn project_wsyl_block_matches_dense_project_exactly() {
        use warptile_codec::{WsylBlock, WsylSiteInput};

        let subjects = 96_usize;
        let words = subjects.div_ceil(64);
        let mut h0s = Vec::new();
        let mut h1s = Vec::new();
        for site in 0..16_usize {
            let mut h0 = vec![0_u64; words];
            let mut h1 = vec![0_u64; words];
            for s in 0..subjects {
                if (s * 7 + site * 3) % 5 == 0 {
                    h0[s >> 6] |= 1_u64 << (s & 63);
                }
                if (s * 11 + site * 5) % 6 == 0 {
                    h1[s >> 6] |= 1_u64 << (s & 63);
                }
            }
            h0s.push(h0);
            h1s.push(h1);
        }
        let inputs: Vec<WsylSiteInput<'_>> = (0..16)
            .map(|i| WsylSiteInput {
                site_key: u32::try_from(i).unwrap(),
                hap0: &h0s[i],
                hap1: &h1s[i],
                unphased: &[],
            })
            .collect();
        let block = WsylBlock::encode(u32::try_from(subjects).unwrap(), &inputs).unwrap();

        let mut rows = Vec::new();
        let mut y = Vec::new();
        for s in 0..subjects {
            let sf = f64::from(u32::try_from(s).unwrap());
            let c1 = (sf * 0.13).sin();
            let c2 = (sf * 0.29).cos();
            rows.extend([1.0, c1, c2]);
            y.push(0.5 * c1 - 0.3 * c2 + (sf * 0.41).sin());
        }
        let everyone = vec![true; subjects];
        let null = Null::linear(&y, &rows, 3, &everyone).unwrap();
        let locals: Vec<u16> = (0..subjects).map(|s| u16::try_from(s).unwrap()).collect();
        let row_idxs: Vec<usize> = (0..subjects).collect();
        let batch = null
            .project_wsyl_block(&block, &locals, &row_idxs, &rows)
            .unwrap();
        assert_eq!(batch.len(), 16);
        for (bit_i, proj) in batch.iter().enumerate() {
            let bit = u8::try_from(bit_i).unwrap();
            let carriers: Vec<(usize, f64)> = (0..subjects)
                .filter_map(|s| {
                    let d = block.dosage(bit, u16::try_from(s).unwrap());
                    (d > 0).then_some((s, f64::from(d)))
                })
                .collect();
            let expected = null.project(&carriers, &rows).unwrap();
            assert!((proj.score - expected.score).abs() < 1e-11);
            assert!((proj.total - expected.total).abs() < 1e-11);
            assert!((proj.left() - expected.left()).abs() < 1e-11);
        }
    }
}
