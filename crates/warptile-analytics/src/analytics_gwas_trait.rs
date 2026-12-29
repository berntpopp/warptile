//! Centred phenotype column and single-trait OLS regression for GWAS.

use warptile_core::CoreError;

use crate::analytics::u64_to_f64;
use crate::analytics_dosages::DosageSummary;
use crate::analytics_gwas::GwasTraitResult;
use crate::analytics_planes::{Plane, plane_of};
use crate::analytics_sites::SiteGenotypes;
use crate::analytics_stats::RegressionSums;

/// One phenotype, centred to keep the regression sums well conditioned.
pub(crate) struct TraitColumn {
    pub(crate) mean: f64,
    /// Centred values; `NaN` marks a missing phenotype.
    pub(crate) centred: Vec<f64>,
    /// Subjects with a non-missing phenotype, one bit per subject.
    mask: Plane,
    pub(crate) n: u64,
    pub(crate) y: f64,
    pub(crate) yy: f64,
}

impl TraitColumn {
    pub(super) fn new(
        idx: usize,
        values: &[Option<f64>],
        n_subjects: usize,
    ) -> Result<Self, CoreError> {
        if values.len() != n_subjects {
            return Err(CoreError::Codec(format!(
                "phenotype trait {idx} length {} does not match live subject count {n_subjects}",
                values.len()
            )));
        }
        let (mut n, mut mean) = (0_u64, 0.0);
        for value in values.iter().copied().flatten() {
            if !value.is_finite() {
                return Err(CoreError::Codec(format!(
                    "non-finite phenotype value {value} in trait {idx}"
                )));
            }
            n = n.saturating_add(1);
            mean += (value - mean) / u64_to_f64(n);
        }
        let centred: Vec<f64> = values
            .iter()
            .map(|v| v.map_or(f64::NAN, |v| v - mean))
            .collect();
        let mask = plane_of(values.iter().map(Option::is_some));
        let present = || centred.iter().copied().filter(|v| !v.is_nan());
        Ok(Self {
            mean,
            n,
            y: present().sum(),
            yy: present().map(|v| v * v).sum(),
            centred,
            mask,
        })
    }

    /// Centred phenotype of a subject, `None` when missing.
    fn value(&self, subject: u32) -> Option<f64> {
        self.centred
            .get(usize::try_from(subject).ok()?)
            .copied()
            .filter(|v| !v.is_nan())
    }

    pub(super) fn regress(&self, site: &SiteGenotypes) -> GwasTraitResult {
        let mut sums = RegressionSums {
            y: self.y,
            yy: self.yy,
            ..RegressionSums::default()
        };
        let (mut n, mut ac) = (self.n, 0_u64);
        for &subject in site.missing.iter().chain(&site.absent) {
            if let Some(y) = self.value(subject) {
                n = n.saturating_sub(1);
                sums.y -= y;
                sums.yy -= y * y;
            }
        }
        let mut xty = 0.0;
        for &(subject, dosage) in &site.carriers {
            if let Some(y) = self.value(subject) {
                let x = f64::from(dosage);
                ac += u64::from(dosage);
                sums.xx += x * x;
                sums.xy += x * y;
                xty += x * (y + self.mean);
            }
        }
        if !site.planes[0].is_empty() || !site.planes[1].is_empty() {
            let [one_plane, two_plane] = &site.planes;
            let mut add_plane = |plane: &[u64], x: f64| -> u64 {
                let mut count = 0_u64;
                for (word_idx, (&word, &mask)) in plane.iter().zip(&self.mask).enumerate() {
                    let mut bits = word & mask;
                    if bits == 0 {
                        continue;
                    }
                    count = count.saturating_add(u64::from(bits.count_ones()));
                    let start = word_idx.saturating_mul(64);
                    while bits != 0 {
                        let bit = usize::try_from(bits.trailing_zeros()).unwrap_or(0);
                        bits &= bits - 1;
                        if let Some(&y) = self.centred.get(start.saturating_add(bit)) {
                            sums.xy += x * y;
                            xty += x * (y + self.mean);
                        }
                    }
                }
                count
            };
            let c1 = add_plane(one_plane, 1.0);
            let c2 = add_plane(two_plane, 2.0);
            ac = ac.saturating_add(c1).saturating_add(c2.saturating_mul(2));
            sums.xx += u64_to_f64(c1.saturating_add(c2.saturating_mul(4)));
        }
        let haploid = site
            .haploid
            .iter()
            .filter(|&&s| self.value(s).is_some())
            .count();
        (sums.n, sums.x) = (u64_to_f64(n), u64_to_f64(ac));
        for d in &site.differences {
            if let Some(y) = self.value(d.subject) {
                sums.x += d.more;
                sums.xx += d.more * 2.0_f64.mul_add(d.copies, d.more);
                sums.xy += d.more * y;
                xty += d.more * (y + self.mean);
            }
        }
        let slope = sums.slope();
        let an = n
            .saturating_mul(2)
            .saturating_sub(u64::try_from(haploid).unwrap_or(u64::MAX));
        GwasTraitResult {
            n,
            ac,
            an,
            xty,
            beta: slope.map(|s| s.beta),
            se: slope.map(|s| s.se),
            t_stat: slope.map(|s| s.t),
            p_value: slope.map(|s| s.p),
            dosage: site
                .has_dosages
                .then(|| DosageSummary::new(n, an, sums.x, sums.xx)),
        }
    }
}
