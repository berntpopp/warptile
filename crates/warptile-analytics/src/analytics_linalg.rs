//! Small dense triangular systems and the collinearity checks of `plink2 --glm`.

use rayon::prelude::*;

use crate::analytics::u64_to_f64;

/// Largest absolute correlation of two predictors (`plink2 --max-corr` default).
pub(crate) const MAX_CORRELATION: f64 = 0.999;
/// Largest variance inflation factor of a predictor (`plink2 --vif` default).
pub(crate) const MAX_INFLATION: f64 = 50.0;

pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

/// Lower Cholesky factor by rows of a symmetric matrix given by its lower rows. `None` when a
/// pivot is below `min_pivot`.
pub(crate) fn cholesky(rows: &[Vec<f64>], min_pivot: f64) -> Option<Vec<Vec<f64>>> {
    let mut lower: Vec<Vec<f64>> = Vec::with_capacity(rows.len());
    for row in rows {
        let (&diagonal, rest) = row.split_last()?;
        let mut out: Vec<f64> = Vec::with_capacity(row.len());
        for (v, earlier) in rest.iter().zip(&lower) {
            out.push((v - dot(&out, earlier)) / earlier.last()?);
        }
        let pivot = diagonal - dot(&out, &out);
        if pivot.is_nan() || pivot < min_pivot {
            return None;
        }
        out.push(pivot.sqrt());
        lower.push(out);
    }
    Some(lower)
}

/// Solves `L x = b`.
pub(crate) fn solve_lower(lower: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let mut x: Vec<f64> = Vec::with_capacity(b.len());
    for (row, b) in lower.iter().zip(b) {
        let pivot = row.last().copied().unwrap_or(f64::NAN);
        x.push((b - dot(&x, row)) / pivot);
    }
    x
}

/// Solves `L' x = b`.
pub(crate) fn solve_lower_transposed(lower: &[Vec<f64>], b: &[f64]) -> Vec<f64> {
    let mut x = b.to_vec();
    for (i, row) in lower.iter().enumerate().rev() {
        let Some((pivot, rest)) = row.split_last() else {
            continue;
        };
        let solved = x.get(i).copied().unwrap_or(f64::NAN) / pivot;
        for (x, v) in x.iter_mut().zip(rest) {
            *x -= solved * v;
        }
        if let Some(x) = x.get_mut(i) {
            *x = solved;
        }
    }
    x
}

/// Lower rows of the inverse of `L L'`.
pub(crate) fn inverse_from_factor(lower: &[Vec<f64>]) -> Vec<Vec<f64>> {
    (0..lower.len()).map(|i| inverse_row(lower, i)).collect()
}

/// [`inverse_from_factor`] for hundreds of rows, by several threads.
pub(crate) fn large_inverse_from_factor(lower: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let rows = (0..lower.len()).into_par_iter().with_min_len(16);
    rows.map(|i| inverse_row(lower, i)).collect()
}

/// Row `i` of the inverse of `L L'` up to the diagonal.
fn inverse_row(lower: &[Vec<f64>], i: usize) -> Vec<f64> {
    // Solves `L x = unit vector`, whose first `i` values are zero.
    let mut x = vec![0.0; i];
    x.reserve(lower.len().saturating_sub(i));
    for row in lower.iter().skip(i) {
        let unit = f64::from(u8::from(x.len() == i));
        let pivot = row.last().copied().unwrap_or(f64::NAN);
        let known = x.get(i..).unwrap_or_default();
        let sum = dot(known, row.get(i..).unwrap_or_default());
        x.push((unit - sum) / pivot);
    }
    let mut row = solve_lower_transposed(lower, &x);
    row.truncate(i.saturating_add(1));
    row
}

/// `x' A x` for a symmetric `A` given by its lower rows.
pub(crate) fn quadratic_form(rows: &[Vec<f64>], x: &[f64]) -> f64 {
    let mut sum = 0.0;
    for (row, v) in rows.iter().zip(x) {
        if let Some((diagonal, before)) = row.split_last() {
            sum += v * 2.0_f64.mul_add(dot(before, x), diagonal * v);
        }
    }
    sum
}

/// Predictors that carry almost the same information.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) enum Collinear {
    /// Two covariates and their correlation.
    Correlated(usize, usize, f64),
    /// A covariate and its variance inflation factor.
    Inflated(usize, f64),
}

impl Collinear {
    /// Replaces positions within a fit by the covariate columns they stand for.
    pub(crate) fn rename(self, columns: &[usize]) -> Self {
        let column = |i: usize| columns.get(i).copied().unwrap_or(i);
        match self {
            Self::Correlated(a, b, r) => Self::Correlated(column(a), column(b), r),
            Self::Inflated(c, vif) => Self::Inflated(column(c), vif),
        }
    }
}

/// Upper triangular `R` with `[1, C] = Q R` and orthonormal `Q`, for covariates `C` that passed
/// the collinearity checks.
pub(crate) struct Factor {
    /// Columns down to the diagonal; the first belongs to the intercept.
    columns: Vec<Vec<f64>>,
    /// Centred sum of squares of each covariate.
    squares: Vec<f64>,
    /// Rows from the diagonal of the inverse of `R` without the intercept.
    inverse: Vec<Vec<f64>>,
}

impl Factor {
    pub(crate) fn new(columns: Vec<Vec<f64>>) -> Result<Self, Collinear> {
        let k = columns.len().saturating_sub(1);
        let mut out = Self {
            columns,
            squares: Vec::with_capacity(k),
            inverse: Vec::with_capacity(k),
        };
        out.squares = out.covariates().map(|c| dot(c, c)).collect();
        for (j, (b, b_squares)) in out.covariates().zip(&out.squares).enumerate() {
            for (i, (a, a_squares)) in out.covariates().zip(&out.squares).take(j).enumerate() {
                let r = dot(a, b) / (a_squares * b_squares).sqrt();
                if r.is_nan() || r.abs() > MAX_CORRELATION {
                    return Err(Collinear::Correlated(i, j, r));
                }
            }
        }
        // Row r of the inverse W solves W R = I from the diagonal rightwards.
        out.inverse = (0..k)
            .map(|r| {
                let mut row: Vec<f64> = Vec::with_capacity(k.saturating_sub(r));
                for column in out.covariates().skip(r) {
                    let below = column.get(r..).unwrap_or_default();
                    let pivot = below.last().copied().unwrap_or(f64::NAN);
                    let sum = if row.is_empty() {
                        1.0
                    } else {
                        -dot(&row, below)
                    };
                    row.push(sum / pivot);
                }
                row
            })
            .collect();
        for (c, (row, squares)) in out.inverse.iter().zip(&out.squares).enumerate() {
            let inflation = squares * dot(row, row);
            if inflation.is_nan() || inflation > MAX_INFLATION {
                return Err(Collinear::Inflated(c, inflation));
            }
        }
        Ok(out)
    }

    /// Covariate columns without the intercept row.
    fn covariates(&self) -> impl Iterator<Item = &[f64]> {
        self.columns
            .iter()
            .skip(1)
            .map(|c| c.get(1..).unwrap_or_default())
    }

    /// The factor `L'R` over a subset of rows whose `Q` rows have the Gram matrix `LL'`.
    pub(crate) fn times_lower(&self, lower: &[Vec<f64>]) -> Result<Self, Collinear> {
        let product = |column: &Vec<f64>| {
            (0..column.len())
                .map(|i| {
                    let terms = lower.iter().zip(column).skip(i);
                    terms.filter_map(|(row, v)| Some(row.get(i)? * v)).sum()
                })
                .collect()
        };
        Self::new(self.columns.iter().map(product).collect())
    }

    /// Maximum variance inflation factor among the fitted covariates (`1.0` with no covariates).
    pub(crate) fn max_vif(&self) -> f64 {
        self.inverse
            .iter()
            .zip(&self.squares)
            .map(|(row, &squares)| squares * dot(row, row))
            .fold(1.0_f64, f64::max)
    }

    /// Whether a genotype passes the collinearity checks together with the covariates. `along` is
    /// its projection onto the basis without the intercept, `total` its centred sum of squares
    /// and `left` what the covariates leave of it.
    pub(crate) fn admits(&self, along: &[f64], total: f64, left: f64) -> bool {
        let inflated = |v: f64| v.is_nan() || v > MAX_INFLATION;
        if left <= 0.0 || inflated(total / left) {
            return false;
        }
        let covariates = self.covariates().zip(&self.squares).zip(&self.inverse);
        for (r, ((column, squares), inverse)) in covariates.enumerate() {
            let correlation = dot(column, along) / (squares * total).sqrt();
            let coefficient = dot(inverse, along.get(r..).unwrap_or_default());
            let inflation = squares * (dot(inverse, inverse) + coefficient * coefficient / left);
            if correlation.abs() > MAX_CORRELATION || inflated(inflation) {
                return false;
            }
        }
        true
    }
}

/// Names what makes the `nth` fitted covariate an exact combination of the earlier ones.
pub(crate) fn collinear_column(
    basis: &[Vec<f64>],
    z: &[f64],
    fitted: &[usize],
    nth: usize,
    triangle: &[Vec<f64>],
) -> Collinear {
    let column = |i: usize| fitted.get(i).copied().unwrap_or(0);
    let along: Vec<f64> = basis.iter().map(|q| dot(q, z)).collect();
    for (i, earlier) in triangle.iter().skip(1).enumerate() {
        let r = dot(earlier.get(1..).unwrap_or_default(), &along);
        if r.abs() > MAX_CORRELATION {
            return Collinear::Correlated(column(i), column(nth), r);
        }
    }
    Collinear::Inflated(column(nth), f64::INFINITY)
}

/// Shifts the values to mean zero.
pub(crate) fn subtract_mean(values: &mut [f64]) {
    // The second pass removes the rounding error of the first.
    for _ in 0..2 {
        let mut mean = 0.0;
        for (v, n) in values.iter().zip(1_u64..) {
            mean += (v - mean) / u64_to_f64(n);
        }
        for v in values.iter_mut() {
            *v -= mean;
        }
    }
}

/// Removes from `values` its projection onto each orthonormal column, twice for full precision.
pub(crate) fn orthogonalise(values: &mut [f64], basis: &[Vec<f64>]) {
    for _ in 0..2 {
        for q in basis {
            let along = dot(values, q);
            for (v, q) in values.iter_mut().zip(q) {
                *v -= along * q;
            }
        }
        subtract_mean(values);
    }
}

/// Whether the squares `left` of the residuals of `y` are only rounding errors: `y` is constant, or its
/// predictors explain it fully, so that there is nothing to test.
pub(crate) fn is_explained(left: f64, y: impl Iterator<Item = f64> + Clone) -> bool {
    let (n, sum, raw) = y.clone().fold((0.0, 0.0, 0.0), |(n, sum, raw), y| {
        (n + 1.0, sum + y, y.mul_add(y, raw))
    });
    let mean = sum / n;
    let total: f64 = y.map(|y| (y - mean) * (y - mean)).sum();
    // The second limit is for a constant, whose own variance is a rounding error.
    left <= 1e-12 * total || left <= 1e-24 * raw
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn an_inverse_does_not_depend_on_the_threads() {
        let mut next = 1_u32;
        let mut value = || {
            next = next.wrapping_mul(1_103_515_245).wrapping_add(12_345);
            f64::from(next >> 16) / 65_536.0 - 0.5
        };
        // Large diagonals make the matrix positive definite.
        let rows: Vec<Vec<f64>> = (0..70_u32)
            .map(|n| (0..n).map(|_| value()).chain([40.0]).collect())
            .collect();
        let lower = cholesky(&rows, 1e-9).unwrap();
        let inverse = inverse_from_factor(&lower);
        assert_eq!(large_inverse_from_factor(&lower), inverse);
        let at =
            |m: &[Vec<f64>], i: usize, j: usize| *m.get(i.max(j)).unwrap().get(i.min(j)).unwrap();
        for (i, j) in (0..70).flat_map(|i| (0..70).map(move |j| (i, j))) {
            let product: f64 = (0..70).map(|k| at(&rows, i, k) * at(&inverse, k, j)).sum();
            assert!((product - f64::from(u8::from(i == j))).abs() < 1e-12);
        }
    }
}
