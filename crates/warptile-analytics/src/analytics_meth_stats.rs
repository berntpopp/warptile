//! Shared-CpG allele-specific methylation (Fisher exact test) and cohort epi-outlier statistics
//! for [`super::MethCatalog`].

use super::{MAX_MOD_BPS, MethSite};
use crate::analytics_stats::fisher_exact_two_sided;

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
    let p_value = fisher_exact_two_sided([k1, n1.saturating_sub(k1)], [k2, n2.saturating_sub(k2)]);
    Some(SharedAsmStats {
        shared_cpg,
        n1,
        n2,
        hp1_frac,
        hp2_frac,
        p_value,
    })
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

pub(super) use crate::analytics::u64_to_f64;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn equally_likely_tables_of_many_reads_count() {
        // Half of all reads are modified, so the mirror image of the table is as likely.
        let site = |valid_cov, mod_bps| {
            [MethSite {
                pos_0based: 7,
                valid_cov,
                mod_bps,
            }]
        };
        let stats = shared_cpg_asm(&site(1_198, 5_392), &site(2_378, 4_802), 1).unwrap();
        // scipy.stats.fisher_exact([[646, 552], [1142, 1236]])
        assert!(
            (stats.p_value / 9.804_836_348_611e-4 - 1.0).abs() < 1e-9,
            "{:e}",
            stats.p_value
        );
    }
}
