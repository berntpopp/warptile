//! Shared-CpG allele-specific methylation (Fisher exact test) and cohort epi-outlier statistics
//! for [`super::MethCatalog`].

use super::{MAX_MOD_BPS, MethSite};

const MAD_TO_SIGMA: f64 = 1.482_602_218_505_602;
const COHORT_MAD_FLOOR: f64 = 0.02;

#[derive(Clone, Copy)]
pub(super) struct SharedAsmStats {
    pub shared_cpg: u32,
    pub n1: u64,
    pub n2: u64,
    pub hp1_frac: f64,
    pub hp2_frac: f64,
    pub p_value: f64,
}

pub(super) fn shared_cpg_asm(
    hp1: &[MethSite],
    hp2: &[MethSite],
    min_cov: u16,
) -> Option<SharedAsmStats> {
    let (mut i, mut j) = (0_usize, 0_usize);
    let (mut shared_cpg, mut n1, mut k1, mut n2, mut k2) = (0_u32, 0_u64, 0_u64, 0_u64, 0_u64);
    while let (Some(&s1), Some(&s2)) = (hp1.get(i), hp2.get(j)) {
        match s1.pos_0based.cmp(&s2.pos_0based) {
            std::cmp::Ordering::Less => i = i.saturating_add(1),
            std::cmp::Ordering::Greater => j = j.saturating_add(1),
            std::cmp::Ordering::Equal => {
                if s1.valid_cov >= min_cov && s2.valid_cov >= min_cov {
                    shared_cpg = shared_cpg.saturating_add(1);
                    let c1 = u64::from(s1.valid_cov);
                    let c2 = u64::from(s2.valid_cov);
                    let m1 = (c1
                        .saturating_mul(u64::from(s1.mod_bps))
                        .saturating_add(5_000))
                        / u64::from(MAX_MOD_BPS);
                    let m2 = (c2
                        .saturating_mul(u64::from(s2.mod_bps))
                        .saturating_add(5_000))
                        / u64::from(MAX_MOD_BPS);
                    n1 = n1.saturating_add(c1);
                    k1 = k1.saturating_add(m1.min(c1));
                    n2 = n2.saturating_add(c2);
                    k2 = k2.saturating_add(m2.min(c2));
                }
                i = i.saturating_add(1);
                j = j.saturating_add(1);
            }
        }
    }
    if shared_cpg == 0 || n1 == 0 || n2 == 0 {
        return None;
    }
    let hp1_frac = u64_to_f64(k1) / u64_to_f64(n1);
    let hp2_frac = u64_to_f64(k2) / u64_to_f64(n2);
    let p_value = fisher_exact_two_sided(k1, n1.saturating_sub(k1), k2, n2.saturating_sub(k2));
    Some(SharedAsmStats {
        shared_cpg,
        n1,
        n2,
        hp1_frac,
        hp2_frac,
        p_value,
    })
}

/// Two-sided Fisher's exact test p-value for a 2x2 table `[[m1, u1], [m2, u2]]`.
fn fisher_exact_two_sided(m1: u64, u1: u64, m2: u64, u2: u64) -> f64 {
    let row1 = m1.saturating_add(u1);
    let row2 = m2.saturating_add(u2);
    let col1 = m1.saturating_add(m2);
    let total = row1.saturating_add(row2);
    if total == 0 {
        return 1.0;
    }
    let lo = col1.saturating_sub(row2);
    let hi = row1.min(col1);
    if hi.saturating_sub(lo) > 50_000 {
        let pooled = u64_to_f64(col1) / u64_to_f64(total);
        let se =
            (pooled * (1.0 - pooled) * (1.0 / u64_to_f64(row1) + 1.0 / u64_to_f64(row2))).sqrt();
        if se <= 0.0 {
            return 1.0;
        }
        let z_stat =
            ((u64_to_f64(m1) / u64_to_f64(row1)) - (u64_to_f64(m2) / u64_to_f64(row2))).abs() / se;
        return erfc_approx(z_stat / std::f64::consts::SQRT_2).clamp(0.0, 1.0);
    }
    let log_denom = log_choose(total, col1);
    let log_p = |x: u64| log_choose(row1, x) + log_choose(row2, col1.saturating_sub(x)) - log_denom;
    let obs = log_p(m1);
    let tol = obs + 1e-12;
    let mut sum = 0.0_f64;
    for x in lo..=hi {
        let lp = log_p(x);
        if lp <= tol {
            sum += lp.exp();
        }
    }
    sum.clamp(0.0, 1.0)
}

fn log_choose(n: u64, k: u64) -> f64 {
    if k > n {
        return f64::NEG_INFINITY;
    }
    lgamma(u64_to_f64(n) + 1.0) - lgamma(u64_to_f64(k) + 1.0) - lgamma(u64_to_f64(n - k) + 1.0)
}

fn lgamma(x: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = x - 1.0;
    let mut acc = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        acc += c / (z + f64::from(u32::try_from(i).unwrap_or(1)));
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + acc.ln()
}

fn erfc_approx(x: f64) -> f64 {
    let t = 1.0 / (1.0 + 0.5 * x.abs());
    let tau = t
        * (-x * x - 1.265_512_23
            + t * (1.000_023_68
                + t * (0.374_091_96
                    + t * (0.096_784_18
                        + t * (-0.186_288_06
                            + t * (0.278_868_07
                                + t * (-1.135_203_98
                                    + t * (1.488_515_87
                                        + t * (-0.822_152_23 + t * 0.170_872_77)))))))))
            .exp();
    if x >= 0.0 { tau } else { 2.0 - tau }
}

pub(super) fn is_chrx_contig(contig: &str) -> bool {
    matches!(contig, "chrX" | "X" | "chrx" | "x")
}

pub(super) fn cohort_median_scale(fracs: &[f64], min_cohort_size: usize) -> Option<(f64, f64)> {
    if fracs.len() < min_cohort_size.max(2) {
        return None;
    }
    let mut sorted = fracs.to_vec();
    sorted.sort_by(f64::total_cmp);
    let median = sorted_median_f64(&sorted);
    let mut devs: Vec<f64> = sorted.iter().map(|v| (v - median).abs()).collect();
    devs.sort_by(f64::total_cmp);
    let mad = sorted_median_f64(&devs);
    let scale = (MAD_TO_SIGMA * mad).max(COHORT_MAD_FLOOR);
    Some((median, scale))
}

fn sorted_median_f64(sorted: &[f64]) -> f64 {
    let n = sorted.len();
    if n == 0 {
        return 0.0;
    }
    let mid = n / 2;
    if n.is_multiple_of(2) {
        let a = sorted.get(mid.saturating_sub(1)).copied().unwrap_or(0.0);
        let b = sorted.get(mid).copied().unwrap_or(0.0);
        f64::midpoint(a, b)
    } else {
        sorted.get(mid).copied().unwrap_or(0.0)
    }
}

pub(super) fn u64_to_f64(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(0);
    let lo = u32::try_from(value & 0xFFFF_FFFF).unwrap_or(0);
    f64::from(hi).mul_add(4_294_967_296.0, f64::from(lo))
}
