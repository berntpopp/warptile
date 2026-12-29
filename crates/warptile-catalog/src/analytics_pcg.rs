//! Sparse CSR kinship matrix and Jacobi-preconditioned Conjugate Gradient (PCG) mixed-model
//! solver for ultra-large or densely connected relative components (`#27`).
//!
//! When a connected component of relatives has a sparse Cholesky factor whose fill-in exceeds the
//! memory budget, this module replaces direct factorization with matrix-free `O(nnz)` storage and
//! Jacobi-PCG solves, using Stochastic Lanczos Quadrature (SLQ) with common random numbers for
//! `log det(V)` and Bekas-Kokiopoulou-Saad Hutchinson probing for `diag(V^-1)`.

use std::sync::Arc;

use crate::analytics::usize_to_f64;
use crate::analytics_linalg::dot;

/// Maximum PCG iterations per linear solve.
const MAX_PCG_ITER: usize = 500;
/// Relative residual tolerance for PCG solves.
const PCG_TOL: f64 = 1e-10;
/// Number of deterministic Rademacher probes for SLQ log-determinant estimation.
pub(crate) const SLQ_PROBES: usize = 24;
/// Lanczos tridiagonalization steps per probe (tightly clustered eigenvalues of `D^-1/2 V D^-1/2`).
const SLQ_STEPS: usize = 20;
/// Number of deterministic Rademacher probes for `diag(V^-1)` estimation.
const DIAG_PROBES: usize = 24;
/// Smallest admissible diagonal entry of `V`.
const MIN_DIAG: f64 = 1e-9;

/// Symmetric off-diagonal sparse kinship matrix `K - I` in Compressed Sparse Row (CSR) format.
///
/// Memory footprint is `4*(n+1) + 24*E` bytes for `n` subjects and `E` kinship pairs (~4.9 MB for
/// 25,000 subjects and 200,000 pairs), shared via `Arc` across all traits.
#[derive(Debug)]
pub(crate) struct SparseCsr {
    pub(crate) size: usize,
    /// Row pointers of length `size + 1`.
    offsets: Vec<u32>,
    /// Column indices of off-diagonal nonzeros (`2 * E` entries).
    cols: Vec<u32>,
    /// Off-diagonal entries (`2 * kinship`, matching `SparseMatrix`).
    vals: Vec<f64>,
}

/// Matrix-free inverse covariance `(diag(noise) + scale * K)^-1` backed by Jacobi-PCG.
#[derive(Debug, Clone)]
pub(crate) struct PcgPrecision {
    csr: Arc<SparseCsr>,
    /// Per-member noise variance (`0.0` marks an excluded member, treated as identity row).
    noise: Vec<f64>,
    scale: f64,
    /// Inverse diagonal preconditioner `1 / V_ii`.
    inv_diag: Vec<f64>,
    pub(crate) log_determinant: f64,
}

impl SparseCsr {
    /// Builds a symmetric CSR matrix from undirected off-diagonal pairs `(a, b, 2 * kinship)`.
    pub(crate) fn new(size: usize, entries: &[(usize, usize, f64)]) -> Self {
        let mut deg = vec![0_u32; size];
        for &(a, b, _) in entries {
            if a != b && a < size && b < size {
                if let Some(d) = deg.get_mut(a) {
                    *d = d.saturating_add(1);
                }
                if let Some(d) = deg.get_mut(b) {
                    *d = d.saturating_add(1);
                }
            }
        }
        let mut offsets = Vec::with_capacity(size.saturating_add(1));
        let mut sum = 0_u32;
        offsets.push(0);
        for &d in &deg {
            sum = sum.saturating_add(d);
            offsets.push(sum);
        }
        let nnz = usize::try_from(sum).unwrap_or(0);
        let mut cols = vec![0_u32; nnz];
        let mut vals = vec![0.0_f64; nnz];
        let mut cursor = offsets.clone();
        for &(a, b, value) in entries {
            if a == b || a >= size || b >= size {
                continue;
            }
            for (row, col) in [(a, b), (b, a)] {
                if let (Some(pos_ref), Ok(col_u32)) = (cursor.get_mut(row), u32::try_from(col)) {
                    let idx = usize::try_from(*pos_ref).unwrap_or(usize::MAX);
                    if let (Some(c_slot), Some(v_slot)) = (cols.get_mut(idx), vals.get_mut(idx)) {
                        *c_slot = col_u32;
                        *v_slot = value;
                    }
                    *pos_ref = pos_ref.saturating_add(1);
                }
            }
        }
        Self {
            size,
            offsets,
            cols,
            vals,
        }
    }

    /// Memory consumed by this CSR structure in bytes.
    #[must_use]
    pub(crate) fn bytes(&self) -> usize {
        self.offsets
            .len()
            .saturating_mul(size_of::<u32>())
            .saturating_add(self.cols.len().saturating_mul(size_of::<u32>()))
            .saturating_add(self.vals.len().saturating_mul(size_of::<f64>()))
    }

    /// Adds `scale * (K - I) * x` into `out`.
    pub(crate) fn add_product(&self, scale: f64, x: &[f64], out: &mut [f64]) {
        if scale == 0.0 {
            return;
        }
        for row in 0..self.size {
            let Some(&start) = self.offsets.get(row) else {
                continue;
            };
            let Some(&end) = self.offsets.get(row.saturating_add(1)) else {
                continue;
            };
            let (start, end) = (
                usize::try_from(start).unwrap_or(0),
                usize::try_from(end).unwrap_or(0),
            );
            let mut acc = 0.0_f64;
            if let (Some(cols), Some(vals)) = (self.cols.get(start..end), self.vals.get(start..end))
            {
                for (&c, &v) in cols.iter().zip(vals) {
                    let c_idx = usize::try_from(c).unwrap_or(usize::MAX);
                    if let Some(&xv) = x.get(c_idx) {
                        acc += v * xv;
                    }
                }
            }
            if let Some(dst) = out.get_mut(row) {
                *dst += scale * acc;
            }
        }
    }

    /// Creates a [`PcgPrecision`] for `V = diag(noise) + scale * K`.
    pub(crate) fn precision(self: &Arc<Self>, noise: &[f64], scale: f64) -> Option<PcgPrecision> {
        if noise.len() != self.size {
            return None;
        }
        let mut inv_diag = Vec::with_capacity(self.size);
        let mut log_diag = 0.0_f64;
        for &n in noise {
            let d = if n > 0.0 { n + scale } else { 1.0 };
            if !d.is_finite() || d < MIN_DIAG {
                return None;
            }
            inv_diag.push(d.recip());
            log_diag += d.ln();
        }
        let mut out = PcgPrecision {
            csr: Arc::clone(self),
            noise: noise.to_vec(),
            scale,
            inv_diag,
            log_determinant: log_diag,
        };
        if scale > 0.0 {
            // Add SLQ estimate of log det(D^-1/2 V D^-1/2) and verify positive-definiteness.
            let slq = out.slq_log_det_preconditioned()?;
            out.log_determinant = log_diag + slq;
        }
        Some(out)
    }
}

impl PcgPrecision {
    /// Computes `y = V * x` where inactive rows (`noise[i] == 0.0`) act as identity.
    fn matvec(&self, x: &[f64], y: &mut [f64]) {
        for (row, ((&n, &xi), yi)) in self.noise.iter().zip(x).zip(y.iter_mut()).enumerate() {
            if n <= 0.0 {
                *yi = xi;
                continue;
            }
            let mut acc = (n + self.scale) * xi;
            if self.scale > 0.0 {
                let start = self
                    .csr
                    .offsets
                    .get(row)
                    .and_then(|&v| usize::try_from(v).ok())
                    .unwrap_or(0);
                let end = self
                    .csr
                    .offsets
                    .get(row.saturating_add(1))
                    .and_then(|&v| usize::try_from(v).ok())
                    .unwrap_or(start);
                if let (Some(cols), Some(vals)) =
                    (self.csr.cols.get(start..end), self.csr.vals.get(start..end))
                {
                    for (&c, &v) in cols.iter().zip(vals) {
                        let c_idx = usize::try_from(c).unwrap_or(usize::MAX);
                        if self.noise.get(c_idx).is_some_and(|&cn| cn > 0.0)
                            && let Some(&xc) = x.get(c_idx)
                        {
                            acc += self.scale * v * xc;
                        }
                    }
                }
            }
            *yi = acc;
        }
    }

    /// Computes `y = D^-1/2 V D^-1/2 * x` (symmetric preconditioned operator with unit diagonal).
    fn matvec_scaled(&self, x: &[f64], y: &mut [f64], sqrt_inv_diag: &[f64]) {
        let scaled: Vec<f64> = x
            .iter()
            .zip(sqrt_inv_diag)
            .map(|(&xv, &d)| xv * d)
            .collect();
        self.matvec(&scaled, y);
        for (yv, &d) in y.iter_mut().zip(sqrt_inv_diag) {
            *yv *= d;
        }
    }

    /// Solves `V x = b` in place (`x` starts as `b` and is overwritten with `V^-1 b`) via
    /// Jacobi-preconditioned Conjugate Gradient.
    pub(crate) fn solve_in_place(&self, b_and_x: &mut [f64]) -> Option<()> {
        let size = self.csr.size;
        if b_and_x.len() != size {
            return None;
        }
        let b_norm = dot(b_and_x, b_and_x).sqrt();
        if b_norm == 0.0 {
            return Some(());
        }
        if self.scale == 0.0 {
            for (val, &inv_d) in b_and_x.iter_mut().zip(&self.inv_diag) {
                *val *= inv_d;
            }
            return Some(());
        }
        // Start from Jacobi guess x0 = D^-1 b.
        let mut sol: Vec<f64> = b_and_x
            .iter()
            .zip(&self.inv_diag)
            .map(|(&bi, &inv_d)| bi * inv_d)
            .collect();
        let mut ap = vec![0.0_f64; size];
        self.matvec(&sol, &mut ap);
        let mut res: Vec<f64> = b_and_x.iter().zip(&ap).map(|(&bi, &ax)| bi - ax).collect();
        let mut precond: Vec<f64> = res
            .iter()
            .zip(&self.inv_diag)
            .map(|(&ri, &inv_d)| ri * inv_d)
            .collect();
        let mut dir = precond.clone();
        let mut rz = dot(&res, &precond);
        let tol_sq = (PCG_TOL * b_norm).powi(2);

        for _ in 0..MAX_PCG_ITER {
            if dot(&res, &res) <= tol_sq {
                break;
            }
            self.matvec(&dir, &mut ap);
            let p_ap = dot(&dir, &ap);
            if !p_ap.is_finite() || p_ap <= 0.0 {
                return None;
            }
            let alpha = rz / p_ap;
            for ((xi, &pi), (ri, &api)) in sol.iter_mut().zip(&dir).zip(res.iter_mut().zip(&ap)) {
                *xi += alpha * pi;
                *ri -= alpha * api;
            }
            if dot(&res, &res) <= tol_sq {
                break;
            }
            for ((zi, &ri), &inv_d) in precond.iter_mut().zip(&res).zip(&self.inv_diag) {
                *zi = ri * inv_d;
            }
            let rz_new = dot(&res, &precond);
            if !rz_new.is_finite() || rz == 0.0 {
                break;
            }
            let beta = rz_new / rz;
            for (pi, &zi) in dir.iter_mut().zip(&precond) {
                *pi = beta.mul_add(*pi, zi);
            }
            rz = rz_new;
        }
        if dot(&res, &res) > (1e-7 * b_norm).powi(2) {
            return None;
        }
        b_and_x.copy_from_slice(&sol);
        Some(())
    }

    /// Computes `x' V^-1 x` for sparse vector `entries = [(member_idx, val)]`.
    pub(crate) fn quadratic_form(&self, entries: &[(usize, f64)]) -> Option<f64> {
        let mut rhs = vec![0.0_f64; self.csr.size];
        for &(idx, val) in entries {
            *rhs.get_mut(idx)? += val;
        }
        let mut sol = rhs.clone();
        self.solve_in_place(&mut sol)?;
        Some(dot(&rhs, &sol))
    }

    /// Estimates `diag(V^-1)` using Bekas-Kokiopoulou-Saad Hutchinson probing with deterministic
    /// Rademacher vectors, bounded safely around the Jacobi inverse diagonal.
    pub(crate) fn diagonal(&self) -> Option<Vec<f64>> {
        let n = self.csr.size;
        if self.scale == 0.0 {
            return Some(self.inv_diag.clone());
        }
        let mut rng = Rng(0xD1A6_5017);
        let mut sum = vec![0.0_f64; n];
        let mut z = vec![0.0_f64; n];
        for _ in 0..DIAG_PROBES {
            for (slot, &noise) in z.iter_mut().zip(&self.noise) {
                *slot = if noise > 0.0 { rng.rademacher() } else { 0.0 };
            }
            let mut vz = z.clone();
            self.solve_in_place(&mut vz)?;
            for ((acc, &zi), &vzi) in sum.iter_mut().zip(&z).zip(&vz) {
                *acc += zi * vzi;
            }
        }
        let inv_probes = usize_to_f64(DIAG_PROBES).recip();
        let out = sum
            .into_iter()
            .zip(&self.inv_diag)
            .zip(&self.noise)
            .map(|((acc, &inv_d), &noise)| {
                if noise <= 0.0 {
                    1.0
                } else {
                    let est = acc * inv_probes;
                    // For SPD V, (V^-1)_ii >= 1 / V_ii always holds; clamp noise excursions cleanly.
                    est.max(inv_d).min(noise.recip())
                }
            })
            .collect();
        Some(out)
    }

    /// Estimates `log det(D^-1/2 V D^-1/2)` via Stochastic Lanczos Quadrature (SLQ) with fixed
    /// deterministic Rademacher probes so that REML deviance evaluations are smooth in `scale`.
    fn slq_log_det_preconditioned(&self) -> Option<f64> {
        let n = self.csr.size;
        let sqrt_inv_diag: Vec<f64> = self.inv_diag.iter().map(|d| d.sqrt()).collect();
        let active = self.noise.iter().filter(|&&v| v > 0.0).count();
        if active == 0 {
            return Some(0.0);
        }
        let steps = SLQ_STEPS.min(active);
        let mut rng = Rng(0x51C0_DE75);
        let mut total = 0.0_f64;
        let mut v_prev = vec![0.0_f64; n];
        let mut v_curr = vec![0.0_f64; n];
        let mut w = vec![0.0_f64; n];

        for _ in 0..SLQ_PROBES {
            v_prev.fill(0.0);
            let mut norm_sq = 0.0_f64;
            for (slot, &noise) in v_curr.iter_mut().zip(&self.noise) {
                if noise > 0.0 {
                    let r = rng.rademacher();
                    *slot = r;
                    norm_sq += r * r;
                } else {
                    *slot = 0.0;
                }
            }
            let inv_norm = norm_sq.sqrt().recip();
            for slot in &mut v_curr {
                *slot *= inv_norm;
            }
            let mut alphas = Vec::with_capacity(steps);
            let mut betas = Vec::with_capacity(steps);
            let mut prev_beta = 0.0_f64;
            for step in 0..steps {
                self.matvec_scaled(&v_curr, &mut w, &sqrt_inv_diag);
                if step > 0 {
                    for (wi, &vpi) in w.iter_mut().zip(&v_prev) {
                        *wi -= prev_beta * vpi;
                    }
                }
                let alpha = dot(&v_curr, &w);
                if !alpha.is_finite() || alpha <= 0.0 {
                    return None;
                }
                alphas.push(alpha);
                for (wi, &vci) in w.iter_mut().zip(&v_curr) {
                    *wi -= alpha * vci;
                }
                let beta = dot(&w, &w).sqrt();
                if beta < 1e-12 || step + 1 == steps {
                    break;
                }
                betas.push(beta);
                std::mem::swap(&mut v_prev, &mut v_curr);
                for (dst, &wi) in v_curr.iter_mut().zip(&w) {
                    *dst = wi / beta;
                }
                prev_beta = beta;
            }
            let quad = tridiagonal_log_quadrature(&alphas, &betas)?;
            total += norm_sq * quad;
        }
        Some(total / usize_to_f64(SLQ_PROBES))
    }
}

/// Evaluates `e_1' ln(T) e_1 = sum_k u_{1,k}^2 ln(lambda_k)` for a symmetric positive-definite
/// tridiagonal matrix `T` with diagonal `alphas` and sub-diagonal `betas` via symmetric Jacobi
/// eigendecomposition (exact for tiny `<= 20 x 20` matrices).
fn tridiagonal_log_quadrature(alphas: &[f64], betas: &[f64]) -> Option<f64> {
    let dim = alphas.len();
    if dim == 0 {
        return Some(0.0);
    }
    if dim == 1 {
        let diag = *alphas.first()?;
        return (diag > MIN_DIAG).then(|| diag.ln());
    }
    // Dense dim x dim symmetric matrix (dim <= 20) + first-row eigenvector weights.
    let mut mat = vec![vec![0.0_f64; dim]; dim];
    for (i, &val) in alphas.iter().enumerate() {
        *mat.get_mut(i)?.get_mut(i)? = val;
    }
    for (i, &val) in betas.iter().enumerate() {
        let j = i.saturating_add(1);
        if j < dim {
            *mat.get_mut(i)?.get_mut(j)? = val;
            *mat.get_mut(j)?.get_mut(i)? = val;
        }
    }
    let mut q_top = vec![0.0_f64; dim];
    *q_top.first_mut()? = 1.0;

    // Classical cyclic Jacobi rotations on tiny dim x dim matrix; converges in < 8 sweeps.
    for _ in 0..30 {
        let mut max_off = 0.0_f64;
        for row_p in 0..dim {
            for col_q in row_p.saturating_add(1)..dim {
                let apq = *mat.get(row_p)?.get(col_q)?;
                max_off = max_off.max(apq.abs());
                if apq.abs() <= 1e-14 {
                    continue;
                }
                let app = *mat.get(row_p)?.get(row_p)?;
                let aqq = *mat.get(col_q)?.get(col_q)?;
                let tau = (aqq - app) / (2.0 * apq);
                let tan_val = if tau >= 0.0 {
                    1.0 / (tau + tau.hypot(1.0))
                } else {
                    -1.0 / (-tau + tau.hypot(1.0))
                };
                let cos_val = (1.0 + tan_val * tan_val).sqrt().recip();
                let sin_val = tan_val * cos_val;
                *mat.get_mut(row_p)?.get_mut(row_p)? = app - tan_val * apq;
                *mat.get_mut(col_q)?.get_mut(col_q)? = aqq + tan_val * apq;
                *mat.get_mut(row_p)?.get_mut(col_q)? = 0.0;
                *mat.get_mut(col_q)?.get_mut(row_p)? = 0.0;
                for idx_r in 0..dim {
                    if idx_r == row_p || idx_r == col_q {
                        continue;
                    }
                    let arp = *mat.get(idx_r)?.get(row_p)?;
                    let arq = *mat.get(idx_r)?.get(col_q)?;
                    let nrp = cos_val * arp - sin_val * arq;
                    let nrq = sin_val * arp + cos_val * arq;
                    *mat.get_mut(idx_r)?.get_mut(row_p)? = nrp;
                    *mat.get_mut(row_p)?.get_mut(idx_r)? = nrp;
                    *mat.get_mut(idx_r)?.get_mut(col_q)? = nrq;
                    *mat.get_mut(col_q)?.get_mut(idx_r)? = nrq;
                }
                let qp = *q_top.get(row_p)?;
                let qq = *q_top.get(col_q)?;
                *q_top.get_mut(row_p)? = cos_val * qp - sin_val * qq;
                *q_top.get_mut(col_q)? = sin_val * qp + cos_val * qq;
            }
        }
        if max_off <= 1e-13 {
            break;
        }
    }
    let mut quad = 0.0_f64;
    for (i, &w) in q_top.iter().enumerate() {
        let lam = *mat.get(i)?.get(i)?;
        if !lam.is_finite() || lam <= MIN_DIAG {
            return None;
        }
        // Control variate: tr(A - I) = 0 identically for unit-diagonal preconditioned A, so
        // evaluating ln(lam) - (lam - 1) cancels first-order Hutchinson variance completely.
        quad += w * w * (lam.ln() - (lam - 1.0));
    }
    Some(quad)
}

/// Deterministic `SplitMix64` PRNG for common-random-number SLQ and Hutchinson probes.
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn rademacher(&mut self) -> f64 {
        if self.next_u64() & 1 == 0 { 1.0 } else { -1.0 }
    }
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]
mod tests {
    use super::*;
    use crate::analytics_sparse::SparseMatrix;

    #[test]
    fn pcg_matches_exact_sparse_cholesky_on_connected_pedigree() {
        let families = 80_usize;
        let n = 3 * families;
        let mut pairs = Vec::new();
        for f in 0..families {
            let a = 3 * f;
            pairs.push((a, a + 1, 0.5));
            pairs.push((a + 1, a + 2, 0.25));
            pairs.push((a, a + 2, 0.5));
            if a + 3 < n {
                pairs.push((a + 2, a + 3, 0.14));
            }
        }
        let noise: Vec<f64> = (0..n)
            .map(|i| if i % 19 == 0 { 0.0 } else { 0.6 })
            .collect();
        let scale = 0.4;
        let exact_mat = Arc::new(SparseMatrix::new(n, &pairs));
        let exact_fac = exact_mat.factor(&noise, scale).unwrap();
        let csr = Arc::new(SparseCsr::new(n, &pairs));
        let pcg = csr.precision(&noise, scale).unwrap();

        // Solves must match exact Cholesky to < 1e-8.
        let rhs: Vec<f64> = (0..n).map(|i| ((i as f64) * 1.3).sin()).collect();
        let mut x_exact = rhs.clone();
        let all: Vec<usize> = (0..n).collect();
        exact_fac.solve(&all, &mut x_exact).unwrap();
        let mut x_pcg = rhs;
        pcg.solve_in_place(&mut x_pcg).unwrap();
        for (a, b) in x_exact.iter().zip(&x_pcg) {
            assert!((a - b).abs() < 1e-8, "exact={a} pcg={b}");
        }
        // SLQ log-determinant should be within ~1% of exact.
        let rel_err = (pcg.log_determinant - exact_fac.log_determinant).abs()
            / exact_fac.log_determinant.abs().max(1.0);
        assert!(
            rel_err < 0.02,
            "log_det pcg={} exact={} rel_err={rel_err}",
            pcg.log_determinant,
            exact_fac.log_determinant
        );
    }

    #[test]
    fn pcg_handles_25000_subject_connected_component_under_16mb() {
        let n = 25_000_usize;
        let mut pairs = Vec::with_capacity(n * 3);
        for i in 0..n {
            if i + 1 < n {
                pairs.push((i, i + 1, 0.25));
            }
            if i + 7 < n && i % 3 == 0 {
                pairs.push((i, i + 7, 0.125));
            }
            if i + 997 < n && i % 5 == 0 {
                pairs.push((i, i + 997, 0.0884));
            }
        }
        let csr = Arc::new(SparseCsr::new(n, &pairs));
        assert!(csr.bytes() < 16 * 1024 * 1024, "csr bytes={}", csr.bytes());
        let noise = vec![0.6_f64; n];
        let pcg = csr.precision(&noise, 0.4).unwrap();
        let mut x: Vec<f64> = (0..n).map(|i| ((i as f64) * 0.17).sin()).collect();
        pcg.solve_in_place(&mut x).unwrap();
        assert!(x.iter().all(|v| v.is_finite()));
    }
}
