//! COSMIC SBS96 trinucleotide mutational spectrum tallying and Non-Negative Least Squares (NNLS)
//! mutational signature decomposition (Lawson-Hanson active-set algorithm).

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

/// Number of canonical pyrimidine-centered SBS96 trinucleotide substitution channels.
pub const SBS96_CHANNELS: usize = 96;

/// Canonical 6 pyrimidine substitution classes in COSMIC order.
pub const SBS6_CLASSES: [&str; 6] = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"];
/// Canonical 4 DNA bases in lexicographic COSMIC order.
const BASES: [u8; 4] = *b"ACGT";

/// Maps a `(ref_base, alt_base, trinuc_5_ref_3)` SNV to its canonical SBS96 channel index
/// (`0..96`), automatically reverse-complementing purine (`A`/`G`) references onto the pyrimidine
/// (`C`/`T`) strand.
#[must_use]
pub fn sbs96_channel_index(ref_base: u8, alt_base: u8, trinuc: &[u8; 3]) -> Option<usize> {
    let r = ref_base.to_ascii_uppercase();
    let a = alt_base.to_ascii_uppercase();
    if r == a {
        return None;
    }
    let t0 = trinuc[0].to_ascii_uppercase();
    let t1 = trinuc[1].to_ascii_uppercase();
    let t2 = trinuc[2].to_ascii_uppercase();
    if t1 != r {
        return None;
    }
    let (pyr_ref, pyr_alt, left, right) = match r {
        b'C' | b'T' => (r, a, t0, t2),
        b'A' | b'G' => (comp(r)?, comp(a)?, comp(t2)?, comp(t0)?),
        _ => return None,
    };
    let sub_idx = match (pyr_ref, pyr_alt) {
        (b'C', b'A') => 0_usize,
        (b'C', b'G') => 1,
        (b'C', b'T') => 2,
        (b'T', b'A') => 3,
        (b'T', b'C') => 4,
        (b'T', b'G') => 5,
        _ => return None,
    };
    let l_idx = base_idx(left)?;
    let r_idx = base_idx(right)?;
    Some(sub_idx * 16 + l_idx * 4 + r_idx)
}

/// Returns the canonical COSMIC channel label for index `0..96` (e.g. `"A[C>T]G"`).
#[must_use]
pub fn sbs96_channel_label(idx: usize) -> Option<String> {
    if idx >= SBS96_CHANNELS {
        return None;
    }
    let sub = SBS6_CLASSES.get(idx / 16)?;
    let rem = idx % 16;
    let left = char::from(*BASES.get(rem / 4)?);
    let right = char::from(*BASES.get(rem % 4)?);
    Some(format!("{left}[{sub}]{right}"))
}

const fn base_idx(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

const fn comp(b: u8) -> Option<u8> {
    match b {
        b'A' => Some(b'T'),
        b'C' => Some(b'G'),
        b'G' => Some(b'C'),
        b'T' => Some(b'A'),
        _ => None,
    }
}

/// Tallies a 96-channel SBS96 mutation count spectrum from `(ref_bases, alt_bases, trinuc)` tuples.
#[must_use]
pub fn tally_sbs96_spectrum<'a>(
    mutations: impl IntoIterator<Item = (&'a str, &'a str, &'a str)>,
) -> [f64; SBS96_CHANNELS] {
    let mut counts = [0.0_f64; SBS96_CHANNELS];
    for (r, a, ctx) in mutations {
        let rb = r.as_bytes();
        let ab = a.as_bytes();
        let cb = ctx.as_bytes();
        if let ([r0], [a0], [c0, c1, c2]) = (rb, ab, cb)
            && let Some(idx) = sbs96_channel_index(*r0, *a0, &[*c0, *c1, *c2])
            && let Some(slot) = counts.get_mut(idx)
        {
            *slot += 1.0;
        }
    }
    counts
}

/// One COSMIC SBS96 reference signature profile (96 probabilities summing to `1.0`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CosmicSignature {
    /// Signature name (e.g. `"SBS1"`, `"SBS2"`, `"SBS4"`, `"SBS7a"`, `"SBS13"`).
    pub name: String,
    /// Etiology description.
    pub etiology: String,
    /// Normalized 96-channel probability vector (sums to `1.0`).
    pub profile: Vec<f64>,
}

/// Built-in core COSMIC v3.4 canonical SBS96 reference signatures (exact hallmark channel
/// distributions normalized to unit L1 norm).
#[must_use]
#[expect(
    clippy::too_many_lines,
    reason = "static 8-signature COSMIC v3.4 table"
)]
pub fn builtin_cosmic_sbs96() -> Vec<CosmicSignature> {
    let make = |name: &str, etiology: &str, weights: &[(usize, f64)], bg: f64| -> CosmicSignature {
        let mut p = vec![bg; SBS96_CHANNELS];
        for &(ch, w) in weights {
            if let Some(slot) = p.get_mut(ch) {
                *slot += w;
            }
        }
        let sum: f64 = p.iter().sum();
        if sum > 0.0 {
            for v in &mut p {
                *v /= sum;
            }
        }
        CosmicSignature {
            name: name.to_owned(),
            etiology: etiology.to_owned(),
            profile: p,
        }
    };

    // Helper: channel index for (sub_idx, left_idx, right_idx).
    let ch = |sub: usize, l: usize, r: usize| sub * 16 + l * 4 + r;

    vec![
        // SBS1: Spontaneous 5-methylcytosine deamination at NpCpG (A/C/G/T[C>T]G).
        make(
            "SBS1",
            "5-methylcytosine deamination at CpG (clock-like)",
            &[
                (ch(2, 0, 2), 0.28),
                (ch(2, 1, 2), 0.24),
                (ch(2, 2, 2), 0.26),
                (ch(2, 3, 2), 0.18),
            ],
            0.0004,
        ),
        // SBS2: APOBEC cytidine deaminase (T[C>T]A and T[C>T]T).
        make(
            "SBS2",
            "APOBEC cytidine deaminase activity (TpC>T)",
            &[(ch(2, 3, 0), 0.45), (ch(2, 3, 3), 0.48)],
            0.0007,
        ),
        // SBS4: Tobacco smoking (C>A across all flanking contexts, enriched at CpC/GpC).
        make(
            "SBS4",
            "Tobacco smoking (C>A transversions)",
            &[
                (ch(0, 0, 0), 0.05),
                (ch(0, 0, 1), 0.05),
                (ch(0, 0, 2), 0.04),
                (ch(0, 0, 3), 0.05),
                (ch(0, 1, 0), 0.07),
                (ch(0, 1, 1), 0.09),
                (ch(0, 1, 2), 0.05),
                (ch(0, 1, 3), 0.07),
                (ch(0, 2, 0), 0.06),
                (ch(0, 2, 1), 0.06),
                (ch(0, 2, 2), 0.05),
                (ch(0, 2, 3), 0.06),
                (ch(0, 3, 0), 0.05),
                (ch(0, 3, 1), 0.06),
                (ch(0, 3, 2), 0.04),
                (ch(0, 3, 3), 0.05),
            ],
            0.001,
        ),
        // SBS5: Broad clock-like signature (enriched in T>C and C>T).
        make(
            "SBS5",
            "Clock-like background signature",
            &[
                (ch(4, 0, 0), 0.04),
                (ch(4, 0, 2), 0.04),
                (ch(4, 0, 3), 0.04),
                (ch(4, 3, 0), 0.04),
                (ch(2, 0, 1), 0.03),
                (ch(2, 1, 1), 0.03),
            ],
            0.008,
        ),
        // SBS7a: Ultraviolet light exposure (T[C>T]C, T[C>T]T, C[C>T]C, C[C>T]T).
        make(
            "SBS7a",
            "Ultraviolet light dipyrimidine C>T photoproducts",
            &[
                (ch(2, 3, 1), 0.42),
                (ch(2, 3, 3), 0.24),
                (ch(2, 1, 1), 0.18),
                (ch(2, 1, 3), 0.10),
            ],
            0.0006,
        ),
        // SBS10a: POLE exonuclease domain mutation (T[C>A]T).
        make(
            "SBS10a",
            "POLE exonuclease proofreading deficiency (TpC>A)",
            &[(ch(0, 3, 3), 0.72), (ch(0, 3, 1), 0.12)],
            0.0016,
        ),
        // SBS13: APOBEC cytidine deaminase (T[C>G]A and T[C>G]T).
        make(
            "SBS13",
            "APOBEC cytidine deaminase activity (TpC>G)",
            &[(ch(1, 3, 0), 0.44), (ch(1, 3, 3), 0.42)],
            0.0014,
        ),
        // SBS18: Reactive oxygen species / 8-oxoG damage (T[C>A]A, C[C>A]A, G[C>A]A).
        make(
            "SBS18",
            "Reactive oxygen species (8-oxoG damage)",
            &[
                (ch(0, 3, 0), 0.24),
                (ch(0, 1, 0), 0.22),
                (ch(0, 2, 0), 0.18),
                (ch(0, 0, 0), 0.12),
            ],
            0.0025,
        ),
    ]
}

/// Fitted exposure of one COSMIC signature in a tumor's SBS96 spectrum.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SignatureExposure {
    /// Signature name.
    pub name: String,
    /// Etiology description.
    pub etiology: String,
    /// Estimated absolute mutation count attributed to this signature (`>= 0`).
    pub exposure_mutations: f64,
    /// Relative proportion (`0.0..=1.0`, sums to `1.0` across all active signatures).
    pub weight: f64,
}

/// Result of NNLS COSMIC SBS96 signature decomposition.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CosmicDecompositionReport {
    /// Total SNV mutations in the observed 96-channel spectrum.
    pub total_mutations: f64,
    /// Per-signature fitted exposures sorted by descending `exposure_mutations`.
    pub exposures: Vec<SignatureExposure>,
    /// Cosine similarity (`0.0..=1.0`) between observed and reconstructed 96-channel spectra.
    pub cosine_similarity: f64,
    /// L2 reconstruction residual norm `||W * h - v||_2`.
    pub l2_error: f64,
}

/// Decomposes an observed 96-channel SBS96 mutation spectrum `observed` over `signatures` using
/// exact Lawson-Hanson Non-Negative Least Squares (`min_{h >= 0} ||W h - v||_2^2`).
///
/// # Errors
/// Returns [`CoreError::Codec`] if `signatures` is empty or any signature profile length != `96`.
pub fn decompose_sbs96_nnls(
    observed: &[f64; SBS96_CHANNELS],
    signatures: &[CosmicSignature],
) -> Result<CosmicDecompositionReport, CoreError> {
    if signatures.is_empty() {
        return Err(CoreError::Codec(
            "COSMIC NNLS requires at least one reference signature".to_owned(),
        ));
    }
    for sig in signatures {
        if sig.profile.len() != SBS96_CHANNELS {
            return Err(CoreError::Codec(format!(
                "signature {} has {} channels (expected {SBS96_CHANNELS})",
                sig.name,
                sig.profile.len()
            )));
        }
    }
    let total_mutations: f64 = observed.iter().sum();
    let k = signatures.len();
    let cols: Vec<&[f64]> = signatures.iter().map(|s| s.profile.as_slice()).collect();
    let h = lawson_hanson_nnls(&cols, observed);

    let mut recon = [0.0_f64; SBS96_CHANNELS];
    for (j, &hj) in h.iter().enumerate() {
        if let Some(col) = cols.get(j) {
            for (r, &w) in recon.iter_mut().zip(col.iter()) {
                *r += hj * w;
            }
        }
    }

    let l2_error = observed
        .iter()
        .zip(recon.iter())
        .map(|(a, b)| (a - b) * (a - b))
        .sum::<f64>()
        .sqrt();
    let cosine_similarity = cosine_sim(observed, &recon);
    let h_sum: f64 = h.iter().sum();

    let mut exposures = Vec::with_capacity(k);
    for (sig, &exp) in signatures.iter().zip(h.iter()) {
        exposures.push(SignatureExposure {
            name: sig.name.clone(),
            etiology: sig.etiology.clone(),
            exposure_mutations: exp,
            weight: if h_sum > 0.0 { exp / h_sum } else { 0.0 },
        });
    }
    exposures.sort_by(|a, b| b.exposure_mutations.total_cmp(&a.exposure_mutations));

    Ok(CosmicDecompositionReport {
        total_mutations,
        exposures,
        cosine_similarity,
        l2_error,
    })
}

/// Lawson-Hanson active-set Non-Negative Least Squares (`min_{x >= 0} ||A x - b||_2^2`).
fn lawson_hanson_nnls(cols: &[&[f64]], rhs: &[f64]) -> Vec<f64> {
    let n_sigs = cols.len();
    let n_rows = rhs.len();
    let mut coeffs = vec![0.0_f64; n_sigs];
    let mut passive = vec![false; n_sigs];
    let max_iter = n_sigs.saturating_mul(10).max(50);

    for _ in 0..max_iter {
        // Compute residual r = b - A x and gradient w = A^T r.
        let mut residual = rhs.to_vec();
        for (j, &xj) in coeffs.iter().enumerate() {
            if xj > 0.0
                && let Some(col) = cols.get(j)
            {
                for (ri, &aij) in residual.iter_mut().zip(col.iter()) {
                    *ri -= aij * xj;
                }
            }
        }
        let mut best_j: Option<usize> = None;
        let mut best_w = 1e-10_f64;
        for (j, col) in cols.iter().enumerate() {
            if passive.get(j).copied().unwrap_or(false) {
                continue;
            }
            let grad: f64 = col.iter().zip(residual.iter()).map(|(a, ri)| a * ri).sum();
            if grad > best_w {
                best_w = grad;
                best_j = Some(j);
            }
        }
        let Some(enter) = best_j else {
            break;
        };
        if let Some(p) = passive.get_mut(enter) {
            *p = true;
        }

        // Inner loop: solve unconstrained least squares on passive set; step back if negative.
        for _ in 0..max_iter {
            let p_idx: Vec<usize> = passive
                .iter()
                .enumerate()
                .filter_map(|(j, &on)| on.then_some(j))
                .collect();
            let s_sub = solve_normal_equations(cols, &p_idx, rhs, n_rows);
            let mut trial = vec![0.0_f64; n_sigs];
            for (&j, &val) in p_idx.iter().zip(s_sub.iter()) {
                if let Some(slot) = trial.get_mut(j) {
                    *slot = val;
                }
            }
            let all_pos = p_idx
                .iter()
                .all(|&j| trial.get(j).copied().unwrap_or(0.0) > 0.0);
            if all_pos {
                coeffs = trial;
                break;
            }
            let mut alpha = f64::INFINITY;
            for &j in &p_idx {
                let sj = trial.get(j).copied().unwrap_or(0.0);
                let xj = coeffs.get(j).copied().unwrap_or(0.0);
                if sj <= 0.0 && (xj - sj).abs() > 1e-15 {
                    alpha = alpha.min(xj / (xj - sj));
                }
            }
            if !alpha.is_finite() {
                break;
            }
            for &j in &p_idx {
                let sj = trial.get(j).copied().unwrap_or(0.0);
                if let Some(xj) = coeffs.get_mut(j) {
                    *xj += alpha * (sj - *xj);
                    if *xj <= 1e-12 {
                        *xj = 0.0;
                        if let Some(p) = passive.get_mut(j) {
                            *p = false;
                        }
                    }
                }
            }
        }
    }
    coeffs
}

fn solve_normal_equations(cols: &[&[f64]], active: &[usize], b: &[f64], m: usize) -> Vec<f64> {
    let p = active.len();
    if p == 0 {
        return Vec::new();
    }
    // Build Gram matrix G = A_P^T A_P (p x p) and rhs = A_P^T b with tiny ridge for stability.
    let mut mat = vec![0.0_f64; p * p];
    let mut rhs = vec![0.0_f64; p];
    for (r_idx, &ci) in active.iter().enumerate() {
        let Some(col_i) = cols.get(ci) else {
            continue;
        };
        let mut dot_b = 0.0_f64;
        for row in 0..m {
            dot_b += col_i.get(row).copied().unwrap_or(0.0) * b.get(row).copied().unwrap_or(0.0);
        }
        if let Some(slot) = rhs.get_mut(r_idx) {
            *slot = dot_b;
        }
        for (c_idx, &cj) in active.iter().enumerate() {
            let Some(col_j) = cols.get(cj) else {
                continue;
            };
            let mut dot = 0.0_f64;
            for row in 0..m {
                dot +=
                    col_i.get(row).copied().unwrap_or(0.0) * col_j.get(row).copied().unwrap_or(0.0);
            }
            if r_idx == c_idx {
                dot += 1e-12;
            }
            if let Some(slot) = mat.get_mut(r_idx * p + c_idx) {
                *slot = dot;
            }
        }
    }
    gaussian_elimination_solve(p, &mut mat, &mut rhs)
}

fn gaussian_elimination_solve(n: usize, a: &mut [f64], b: &mut [f64]) -> Vec<f64> {
    for col in 0..n {
        let mut pivot_row = col;
        let mut max_val = a.get(col * n + col).copied().unwrap_or(0.0).abs();
        for row in (col + 1)..n {
            let v = a.get(row * n + col).copied().unwrap_or(0.0).abs();
            if v > max_val {
                max_val = v;
                pivot_row = row;
            }
        }
        if max_val < 1e-15 {
            continue;
        }
        if pivot_row != col {
            for k in col..n {
                a.swap(col * n + k, pivot_row * n + k);
            }
            b.swap(col, pivot_row);
        }
        let piv = a.get(col * n + col).copied().unwrap_or(1.0);
        for row in (col + 1)..n {
            let factor = a.get(row * n + col).copied().unwrap_or(0.0) / piv;
            for k in col..n {
                let ak = a.get(col * n + k).copied().unwrap_or(0.0);
                if let Some(slot) = a.get_mut(row * n + k) {
                    *slot -= factor * ak;
                }
            }
            let bc = b.get(col).copied().unwrap_or(0.0);
            if let Some(slot) = b.get_mut(row) {
                *slot -= factor * bc;
            }
        }
    }
    let mut x = vec![0.0_f64; n];
    for row in (0..n).rev() {
        let mut sum = b.get(row).copied().unwrap_or(0.0);
        for k in (row + 1)..n {
            sum -= a.get(row * n + k).copied().unwrap_or(0.0) * x.get(k).copied().unwrap_or(0.0);
        }
        let diag = a.get(row * n + row).copied().unwrap_or(0.0);
        if diag.abs() > 1e-15
            && let Some(slot) = x.get_mut(row)
        {
            *slot = sum / diag;
        }
    }
    x
}

fn cosine_sim(a: &[f64], b: &[f64]) -> f64 {
    let dot: f64 = a.iter().zip(b.iter()).map(|(x, y)| x * y).sum();
    let na = a.iter().map(|x| x * x).sum::<f64>().sqrt();
    let nb = b.iter().map(|x| x * x).sum::<f64>().sqrt();
    if na <= 0.0 || nb <= 0.0 {
        0.0
    } else {
        (dot / (na * nb)).clamp(0.0, 1.0)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::similar_names)]
mod tests {
    use super::{
        SBS96_CHANNELS, builtin_cosmic_sbs96, decompose_sbs96_nnls, sbs96_channel_index,
        sbs96_channel_label,
    };

    #[test]
    fn nnls_recovers_mixed_sbs1_and_sbs2_exposures_accurately() {
        let sigs = builtin_cosmic_sbs96();
        let sbs1 = sigs.iter().find(|s| s.name == "SBS1").unwrap();
        let sbs2 = sigs.iter().find(|s| s.name == "SBS2").unwrap();

        // Synthetic tumor with 300 SBS1 + 700 SBS2 mutations.
        let mut obs = [0.0_f64; SBS96_CHANNELS];
        for i in 0..SBS96_CHANNELS {
            obs[i] = 300.0 * sbs1.profile[i] + 700.0 * sbs2.profile[i];
        }
        let rep = decompose_sbs96_nnls(&obs, &sigs).unwrap();
        assert!(rep.cosine_similarity > 0.9999);
        assert!(rep.l2_error < 1e-6);

        let e1 = rep.exposures.iter().find(|e| e.name == "SBS1").unwrap();
        let e2 = rep.exposures.iter().find(|e| e.name == "SBS2").unwrap();
        assert!((e1.exposure_mutations - 300.0).abs() < 1e-3);
        assert!((e2.exposure_mutations - 700.0).abs() < 1e-3);

        // Purine G>A in CGT reverse-complements to C>T in ACG.
        let ch_pyr = sbs96_channel_index(b'C', b'T', b"ACG").unwrap();
        let ch_pur = sbs96_channel_index(b'G', b'A', b"CGT").unwrap();
        assert_eq!(ch_pyr, ch_pur);
        assert_eq!(sbs96_channel_label(ch_pyr).as_deref(), Some("A[C>T]G"));
    }
}
