//! Sums of one allele over the subjects of a regression, and the effect that follows from them.

use crate::analytics::usize_to_f64;
use crate::analytics_linalg::{Collinear, Factor, dot};
use crate::analytics_stats::{Slope, StudentT, slope_of};

/// Sums over the subjects with a genotype at a site, for the genotype coding `x`.
#[derive(Default)]
pub(crate) struct SiteSums {
    /// Subjects with a genotype, the trait and all covariates.
    pub(crate) n: usize,
    pub(crate) x: f64,
    pub(crate) xx: f64,
    /// `Q'x`.
    pub(crate) onto_basis: Vec<f64>,
    /// `x'e` per trait, then `x'y`.
    pub(crate) by_trait: Vec<f64>,
}

impl SiteSums {
    /// Adds `more` to the genotype `x` of the subject with these basis values and traits.
    pub(crate) fn shift(&mut self, x: f64, more: f64, (basis, traits): (&[f64], &[f64])) {
        let sums = self.onto_basis.iter_mut().chain(&mut self.by_trait);
        for (sum, v) in sums.zip(basis.iter().chain(traits)) {
            *sum += more * v;
        }
        self.x += more;
        self.xx += more * 2.0_f64.mul_add(x, more);
    }

    /// Sums of the dosages and their squares, of which `x` leaves out `common`.
    pub(crate) fn of_dosage(&self, common: f64) -> (f64, f64) {
        let n = usize_to_f64(self.n);
        let xx = common.mul_add(2.0_f64.mul_add(self.x, n * common), self.xx);
        (common.mul_add(n, self.x), xx)
    }
}

/// Projections over the subjects left after a downdate.
pub(crate) struct Reduced {
    pub(crate) factor: Result<Factor, Collinear>,
    pub(crate) onto_basis: Vec<f64>,
    /// Per trait `(x'e, e'e)` of the residuals.
    pub(crate) traits: Vec<(f64, f64)>,
}

/// Subjects less intercept, covariates and genotype.
pub(crate) fn degrees_of_freedom(n: usize, covariates: usize) -> f64 {
    usize_to_f64(n) - usize_to_f64(covariates) - 2.0
}

/// Effects of a genotype with projection `onto_basis`; `None` when it is collinear with the
/// covariates.
pub(crate) fn test_genotype(
    factor: &Factor,
    onto_basis: &[f64],
    sums: &SiteSums,
    traits: &[(f64, f64)],
    residuals: &StudentT,
) -> Option<Vec<Option<Slope>>> {
    let (intercept, along) = onto_basis.split_first()?;
    let total = intercept.mul_add(-*intercept, sums.xx);
    let left = total - dot(along, along);
    if !factor.admits(along, total, left) {
        return None;
    }
    let slope = |&(xy, yy): &(f64, f64)| (yy > 0.0).then(|| slope_of(left, xy, yy, residuals));
    Some(traits.iter().map(slope).collect())
}
