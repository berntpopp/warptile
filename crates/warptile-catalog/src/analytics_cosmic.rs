//! Authentic COSMIC v3.4 `GRCh38` SBS96 trinucleotide mutational spectrum tallying and Non-Negative
//! Least Squares (NNLS) mutational signature decomposition (Lawson-Hanson active-set algorithm).
//!
//! Built-in reference profiles are loaded directly from the embedded Sanger COSMIC v3.4 `GRCh38`
//! table (`cosmic_v3_4_grch38.tsv`, SHA-256 `c91957c0...5d1e1615`) with custom TSV loading via
//! [`parse_cosmic_sbs96_tsv`].

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

/// Number of canonical pyrimidine-centered SBS96 trinucleotide substitution channels.
pub const SBS96_CHANNELS: usize = 96;
/// Embedded reference signature catalogue version.
pub const COSMIC_VERSION: &str = "v3.4";
/// Reference genome build of the embedded COSMIC v3.4 signatures.
pub const COSMIC_GENOME_BUILD: &str = "GRCh38";
/// SHA-256 checksum of the embedded `cosmic_v3_4_grch38.tsv` table.
pub const COSMIC_TABLE_SHA256: &str =
    "c91957c02f6e3547a7d82e8b86cb31ba09e889a83c3c0f0625fd27045d1e1615";

const EMBEDDED_COSMIC_V3_4_GRCH38_TSV: &str = include_str!("cosmic_v3_4_grch38.tsv");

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

/// Parses a COSMIC channel label such as `"A[C>T]G"` into its canonical index `0..96`.
#[must_use]
pub fn parse_sbs96_label(label: &str) -> Option<usize> {
    let b = label.trim().as_bytes();
    if b.len() != 7 || b.get(1) != Some(&b'[') || b.get(3) != Some(&b'>') || b.get(5) != Some(&b']')
    {
        return None;
    }
    let left = *b.first()?;
    let ref_b = *b.get(2)?;
    let alt_b = *b.get(4)?;
    let right = *b.get(6)?;
    sbs96_channel_index(ref_b, alt_b, &[left, ref_b, right])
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
    /// Signature name (e.g. `"SBS1"`, `"SBS2"`, `"SBS4"`, `"SBS7a"`, `"SBS13"`, `"SBS18"`).
    pub name: String,
    /// Etiology description.
    pub etiology: String,
    /// Normalized 96-channel probability vector (sums to `1.0`).
    pub profile: Vec<f64>,
}

fn known_cosmic_etiology(name: &str) -> &'static str {
    match name {
        "SBS1" => "5-methylcytosine deamination at CpG (clock-like)",
        "SBS2" => "APOBEC cytidine deaminase activity (TpC>T)",
        "SBS3" => "Defective homologous recombination DNA repair (BRCA1/2)",
        "SBS4" => "Tobacco smoking (C>A transversions)",
        "SBS5" => "Clock-like background signature",
        "SBS6" => "Defective DNA mismatch repair (MMR)",
        "SBS7a" => "Ultraviolet light dipyrimidine C>T photoproducts",
        "SBS10a" => "POLE exonuclease proofreading deficiency (TpC>A)",
        "SBS13" => "APOBEC cytidine deaminase activity (TpC>G)",
        "SBS18" => "Reactive oxygen species (8-oxoG damage)",
        "SBS40a" => "Unknown etiology (age-correlated flat background)",
        _ => "Custom COSMIC SBS96 signature",
    }
}

/// Parses an official Sanger COSMIC SBS96 TSV (`Type\tSBS1\tSBS2\t...`) into validated,
/// L1-normalized [`CosmicSignature`] profiles.
///
/// # Errors
/// Returns [`CoreError::Codec`] if the header is missing, any channel label is invalid, fewer
/// than 96 distinct channels are supplied, or any probability is negative/non-finite.
pub fn parse_cosmic_sbs96_tsv(tsv: &str) -> Result<Vec<CosmicSignature>, CoreError> {
    let mut lines = tsv.lines().map(str::trim).filter(|l| !l.is_empty());
    let header = lines
        .next()
        .ok_or_else(|| CoreError::Codec("COSMIC SBS96 TSV is empty".to_owned()))?;
    let cols: Vec<&str> = header.split('\t').collect();
    if cols.len() < 2 {
        return Err(CoreError::Codec(
            "COSMIC SBS96 TSV header requires Type column plus >= 1 signature column".to_owned(),
        ));
    }
    let sig_names: Vec<&str> = cols.iter().skip(1).copied().collect();
    let mut profiles: Vec<Vec<f64>> = vec![vec![0.0_f64; SBS96_CHANNELS]; sig_names.len()];
    let mut seen = [false; SBS96_CHANNELS];

    for line in lines {
        let fields: Vec<&str> = line.split('\t').collect();
        if fields.len() != cols.len() {
            return Err(CoreError::Codec(format!(
                "COSMIC TSV row has {} columns (expected {})",
                fields.len(),
                cols.len()
            )));
        }
        let label = fields.first().copied().unwrap_or_default();
        let ch_idx = parse_sbs96_label(label)
            .ok_or_else(|| CoreError::Codec(format!("invalid COSMIC SBS96 channel {label:?}")))?;
        if let Some(flag) = seen.get_mut(ch_idx) {
            if *flag {
                return Err(CoreError::Codec(format!(
                    "duplicate COSMIC SBS96 channel {label:?}"
                )));
            }
            *flag = true;
        }
        for (s_idx, raw_val) in fields.iter().skip(1).enumerate() {
            let val: f64 = raw_val.parse().map_err(|_| {
                CoreError::Codec(format!(
                    "invalid COSMIC probability {raw_val:?} at channel {label}"
                ))
            })?;
            if !val.is_finite() || val < 0.0 {
                return Err(CoreError::Codec(format!(
                    "negative or non-finite COSMIC probability {val} at channel {label}"
                )));
            }
            if let Some(slot) = profiles.get_mut(s_idx).and_then(|p| p.get_mut(ch_idx)) {
                *slot = val;
            }
        }
    }

    if !seen.iter().all(|&ok| ok) {
        return Err(CoreError::Codec(
            "COSMIC SBS96 TSV must contain all 96 canonical trinucleotide channels".to_owned(),
        ));
    }

    let mut out = Vec::with_capacity(sig_names.len());
    for (name, mut profile) in sig_names.into_iter().zip(profiles) {
        let sum: f64 = profile.iter().sum();
        if sum <= 0.0 {
            return Err(CoreError::Codec(format!(
                "COSMIC signature {name:?} has zero probability sum"
            )));
        }
        for v in &mut profile {
            *v /= sum;
        }
        out.push(CosmicSignature {
            name: name.to_owned(),
            etiology: known_cosmic_etiology(name).to_owned(),
            profile,
        });
    }
    Ok(out)
}

/// Returns the authentic embedded Sanger COSMIC v3.4 `GRCh38` SBS96 reference signatures
/// (`SBS1`, `SBS2`, `SBS3`, `SBS4`, `SBS5`, `SBS6`, `SBS7a`, `SBS10a`, `SBS13`, `SBS18`, `SBS40a`).
#[must_use]
pub fn builtin_cosmic_sbs96() -> Vec<CosmicSignature> {
    parse_cosmic_sbs96_tsv(EMBEDDED_COSMIC_V3_4_GRCH38_TSV).unwrap_or_default()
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
    /// Reference catalogue version (e.g. `"v3.4"`).
    pub cosmic_version: String,
    /// Reference genome build (e.g. `"GRCh38"`).
    pub genome_build: String,
    /// Total SNV mutations in the observed 96-channel spectrum.
    pub total_mutations: f64,
    /// Per-signature fitted exposures sorted by descending `exposure_mutations`.
    pub exposures: Vec<SignatureExposure>,
    /// Cosine similarity (`0.0..=1.0`) between observed and reconstructed 96-channel spectra.
    pub cosine_similarity: f64,
    /// L2 reconstruction residual norm `||W * h - v||_2`.
    pub l2_error: f64,
    /// `true` iff `total_mutations >= 10.0` AND `cosine_similarity >= 0.85`.
    pub is_reliable: bool,
}

/// Decomposes an observed 96-channel SBS96 mutation spectrum `observed` over `signatures` using
/// exact Lawson-Hanson Non-Negative Least Squares (`min_{h >= 0} ||W h - v||_2^2`), tagging the
/// report with embedded COSMIC v3.4 `GRCh38` metadata.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `signatures` is empty or any signature profile length != `96`.
pub fn decompose_sbs96_nnls(
    observed: &[f64; SBS96_CHANNELS],
    signatures: &[CosmicSignature],
) -> Result<CosmicDecompositionReport, CoreError> {
    decompose_sbs96_nnls_with_metadata(observed, signatures, COSMIC_VERSION, COSMIC_GENOME_BUILD)
}

/// Like [`decompose_sbs96_nnls`], allowing callers supplying custom signature catalogues (e.g.
/// `--signatures-tsv`) to record accurate `cosmic_version` and `genome_build` provenance.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `signatures` is empty or any signature profile length != `96`.
pub fn decompose_sbs96_nnls_with_metadata(
    observed: &[f64; SBS96_CHANNELS],
    signatures: &[CosmicSignature],
    cosmic_version: &str,
    genome_build: &str,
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
        cosmic_version: cosmic_version.to_owned(),
        genome_build: genome_build.to_owned(),
        total_mutations,
        exposures,
        cosine_similarity,
        l2_error,
        is_reliable: total_mutations >= 10.0 && cosine_similarity >= 0.85,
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
    use sha2::{Digest as _, Sha256};

    use super::{
        COSMIC_TABLE_SHA256, EMBEDDED_COSMIC_V3_4_GRCH38_TSV, SBS96_CHANNELS, builtin_cosmic_sbs96,
        decompose_sbs96_nnls, sbs96_channel_index, sbs96_channel_label,
    };

    #[test]
    fn embedded_cosmic_v3_4_table_matches_sha256_and_recovers_sbs18_without_sbs4_bleed() {
        let digest = Sha256::digest(EMBEDDED_COSMIC_V3_4_GRCH38_TSV.as_bytes());
        let mut hex = String::with_capacity(64);
        for b in digest {
            use std::fmt::Write as _;
            let _ = write!(hex, "{b:02x}");
        }
        assert_eq!(hex, COSMIC_TABLE_SHA256);

        let sigs = builtin_cosmic_sbs96();
        assert_eq!(sigs.len(), 11);

        // Authentic COSMIC v3.4 SBS18 (ROS) must recover SBS18 > 0.999 and 0.0 SBS4!
        let sbs18 = sigs.iter().find(|s| s.name == "SBS18").unwrap();
        let mut obs18 = [0.0_f64; SBS96_CHANNELS];
        for i in 0..SBS96_CHANNELS {
            obs18[i] = 500.0 * sbs18.profile[i];
        }
        let rep18 = decompose_sbs96_nnls(&obs18, &sigs).unwrap();
        assert!(rep18.is_reliable);
        let e18 = rep18.exposures.iter().find(|e| e.name == "SBS18").unwrap();
        let e4 = rep18.exposures.iter().find(|e| e.name == "SBS4").unwrap();
        assert!(e18.weight > 0.999);
        assert!(e4.weight < 1e-6);

        // Mixed SBS1 + SBS2 recovery.
        let sbs1 = sigs.iter().find(|s| s.name == "SBS1").unwrap();
        let sbs2 = sigs.iter().find(|s| s.name == "SBS2").unwrap();
        let mut obs = [0.0_f64; SBS96_CHANNELS];
        for i in 0..SBS96_CHANNELS {
            obs[i] = 300.0 * sbs1.profile[i] + 700.0 * sbs2.profile[i];
        }
        let rep = decompose_sbs96_nnls(&obs, &sigs).unwrap();
        assert!(rep.cosine_similarity > 0.9999);
        assert!(rep.l2_error < 1e-6);

        let ch_pyr = sbs96_channel_index(b'C', b'T', b"ACG").unwrap();
        let ch_pur = sbs96_channel_index(b'G', b'A', b"CGT").unwrap();
        assert_eq!(ch_pyr, ch_pur);
        assert_eq!(sbs96_channel_label(ch_pyr).as_deref(), Some("A[C>T]G"));
    }
}
