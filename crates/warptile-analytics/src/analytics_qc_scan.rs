//! Position-group flushing and per-sample/per-site accumulation helpers for single-pass `warptile qc`.

use warptile_core::{AlleleUid, ContigId, ContigPloidyKind};

use super::is_mendel_error;
use super::types::{KinshipAcc, QcOptions, QcSiteMetrics, RohTracker, exact_hwe_mid_p, f64_u64};
use crate::analytics_stats_count::types::{
    GT_ABSENT, GT_DOSAGE_MASK, GT_HAPLOID, GT_MISSING, GT_STAR,
};

#[derive(Default)]
pub(crate) struct SampleAcc {
    pub(crate) n_called: u64,
    pub(crate) n_missing: u64,
    pub(crate) n_hom_ref: u64,
    pub(crate) n_het: u64,
    pub(crate) n_hom_alt: u64,
    pub(crate) n_ts: u64,
    pub(crate) n_tv: u64,
    pub(crate) n_singletons: u64,
    pub(crate) f_het_called: u64,
    pub(crate) f_het_obs_hom: u64,
    pub(crate) f_het_exp_hom: f64,
    pub(crate) x_called: u32,
    pub(crate) x_het: u32,
    pub(crate) x_exp_hom: f64,
    pub(crate) y_called: u32,
    pub(crate) roh: RohTracker,
}

pub(crate) struct BufferedAllele {
    pub(crate) pos: u32,
    pub(crate) uid: AlleleUid,
    pub(crate) gt: Vec<u8>,
    pub(crate) ts_tv: Option<bool>,
    pub(crate) ac: u64,
    pub(crate) an: u64,
    pub(crate) af: f64,
}

pub(crate) struct QcScanState<'a> {
    pub(crate) options: &'a QcOptions,
    pub(crate) samples: Vec<SampleAcc>,
    pub(crate) sites_out: Vec<QcSiteMetrics>,
    pub(crate) kinship: Option<KinshipAcc>,
    pub(crate) trio_tested: Vec<u64>,
    pub(crate) trio_errors: Vec<u64>,
    pub(crate) total_sites: u64,
    pub(crate) autosomal_sites: u64,
    pub(crate) autosomal_covered_bp: u64,
    pub(crate) auto_last_contig: Option<ContigId>,
    pub(crate) auto_last_pos: u32,
    pub(crate) x_sites: u32,
    pub(crate) y_sites: u32,
}

impl QcScanState<'_> {
    #[expect(
        clippy::too_many_lines,
        reason = "flushes one genomic position group (biallelic or multiallelic) across sample/site QC"
    )]
    pub(crate) fn flush_position_group(
        &mut self,
        contig: ContigId,
        kind: ContigPloidyKind,
        in_par: bool,
        group: &[BufferedAllele],
    ) {
        let Some(first) = group.first() else {
            return;
        };
        let pos = first.pos;
        let is_multiallelic = group.len() >= 2;
        let n = self.samples.len();

        // 1. Emit per-site metrics per allele (diploid-only HWE & F_het; NA on haploid/Y/M/multi).
        if self.options.collect_sites {
            let diploid_contig =
                matches!(kind, ContigPloidyKind::Autosome | ContigPloidyKind::ChrX);
            for a in group {
                let (mut n_called, mut n_miss) = (0_u64, 0_u64);
                let (mut dip_hom_ref, mut dip_het, mut dip_hom_alt) = (0_u64, 0_u64, 0_u64);
                for &s in &a.gt {
                    if (s & GT_ABSENT) != 0 {
                        continue;
                    }
                    if (s & GT_MISSING) != 0 {
                        n_miss = n_miss.saturating_add(1);
                        continue;
                    }
                    n_called = n_called.saturating_add(1);
                    if (s & (GT_HAPLOID | GT_STAR)) == 0 {
                        match s & GT_DOSAGE_MASK {
                            0 => dip_hom_ref = dip_hom_ref.saturating_add(1),
                            1 => dip_het = dip_het.saturating_add(1),
                            _ => dip_hom_alt = dip_hom_alt.saturating_add(1),
                        }
                    }
                }
                let denom = n_called.saturating_add(n_miss);
                let dip_called = dip_hom_ref
                    .saturating_add(dip_het)
                    .saturating_add(dip_hom_alt);
                let dip_copies = dip_called.saturating_mul(2);
                let dip_alt = dip_het.saturating_add(dip_hom_alt.saturating_mul(2));
                let can_hwe = diploid_contig && !is_multiallelic && dip_called >= 2;
                let hwe_mid_p = can_hwe.then(|| exact_hwe_mid_p(dip_hom_ref, dip_het, dip_hom_alt));
                let site_f = if can_hwe && dip_alt > 0 && dip_alt < dip_copies {
                    let freq = f64_u64(dip_alt) / f64_u64(dip_copies);
                    let obs_het = f64_u64(dip_het) / f64_u64(dip_called);
                    let exp_het = 2.0 * freq * (1.0 - freq);
                    (exp_het > 0.0).then(|| 1.0 - obs_het / exp_het)
                } else {
                    None
                };
                self.sites_out.push(QcSiteMetrics {
                    contig,
                    pos_0based: a.pos,
                    allele_uid: a.uid,
                    ac: a.ac,
                    an: a.an,
                    af: a.af,
                    n_called,
                    n_missing: n_miss,
                    call_rate: if denom > 0 {
                        f64_u64(n_called) / f64_u64(denom)
                    } else {
                        0.0
                    },
                    geno_miss: if denom > 0 {
                        f64_u64(n_miss) / f64_u64(denom)
                    } else {
                        0.0
                    },
                    n_hom_ref: dip_hom_ref,
                    n_het: dip_het,
                    n_hom_alt: dip_hom_alt,
                    hwe_mid_p,
                    inbreeding_f: site_f,
                });
            }
        }

        // 2. Per-sample counts, collapsing multiallelic positions so `1/2` counts as ONE het (M4).
        if is_multiallelic {
            self.accumulate_multiallelic_position(contig, kind, pos, group, n);
            return;
        }

        let is_singleton = first.ac == 1;
        match kind {
            ContigPloidyKind::Autosome => {
                self.autosomal_sites = self.autosomal_sites.saturating_add(1);
                if self.auto_last_contig == Some(contig) {
                    let gap = pos.saturating_sub(self.auto_last_pos);
                    if gap <= self.options.roh_max_gap_bp {
                        self.autosomal_covered_bp =
                            self.autosomal_covered_bp.saturating_add(u64::from(gap));
                    }
                }
                self.auto_last_contig = Some(contig);
                self.auto_last_pos = pos;

                let (mut dip_called, mut dip_alt) = (0_u64, 0_u64);
                for &s in &first.gt {
                    if is_diploid_non_star(s) {
                        dip_called = dip_called.saturating_add(1);
                        dip_alt = dip_alt.saturating_add(u64::from(s & GT_DOSAGE_MASK));
                    }
                }
                let dip_copies = dip_called.saturating_mul(2);
                let poly_exp_hom = if dip_copies > 1 && dip_alt > 0 && dip_alt < dip_copies {
                    let p = f64_u64(dip_alt) / f64_u64(dip_copies);
                    let copies = f64_u64(dip_copies);
                    Some(1.0 - 2.0 * p * (1.0 - p) * copies / (copies - 1.0))
                } else {
                    None
                };

                for (acc, &state) in self.samples.iter_mut().zip(&first.gt) {
                    accumulate_autosome_sample(
                        acc,
                        state,
                        first.ts_tv,
                        is_singleton,
                        poly_exp_hom,
                        contig,
                        pos,
                        self.options,
                    );
                }

                if let Some(kin) = self.kinship.as_mut()
                    && first.ts_tv.is_some()
                    && dip_alt > 0
                    && dip_alt < dip_copies
                {
                    kin.add_site(&first.gt);
                }

                for (t_idx, trio) in self.options.trios.iter().enumerate() {
                    let cs = state_at(&first.gt, trio.child_idx);
                    let fs = state_at(&first.gt, trio.father_idx);
                    let ms = state_at(&first.gt, trio.mother_idx);
                    if is_diploid_non_star(cs) && is_diploid_non_star(fs) && is_diploid_non_star(ms)
                    {
                        if let Some(slot) = self.trio_tested.get_mut(t_idx) {
                            *slot = slot.saturating_add(1);
                        }
                        if is_mendel_error(
                            cs & GT_DOSAGE_MASK,
                            fs & GT_DOSAGE_MASK,
                            ms & GT_DOSAGE_MASK,
                        ) && let Some(slot) = self.trio_errors.get_mut(t_idx)
                        {
                            *slot = slot.saturating_add(1);
                        }
                    }
                }
            }
            ContigPloidyKind::ChrX if !in_par => {
                if first.an > 1 && first.af > 0.0 && first.af < 1.0 {
                    let copies = f64_u64(first.an);
                    let exp_hom = 1.0 - 2.0 * first.af * (1.0 - first.af) * copies / (copies - 1.0);
                    self.x_sites = self.x_sites.saturating_add(1);
                    for (acc, &state) in self.samples.iter_mut().zip(&first.gt) {
                        if (state & (GT_ABSENT | GT_MISSING)) != 0 {
                            continue;
                        }
                        acc.x_called = acc.x_called.saturating_add(1);
                        acc.x_exp_hom += exp_hom;
                        if is_diploid_non_star(state) && (state & GT_DOSAGE_MASK) == 1 {
                            acc.x_het = acc.x_het.saturating_add(1);
                        }
                    }
                }
                for (acc, &state) in self.samples.iter_mut().zip(&first.gt) {
                    accumulate_general_sample(acc, state, first.ts_tv, is_singleton);
                }
            }
            ContigPloidyKind::ChrY if !in_par => {
                self.y_sites = self.y_sites.saturating_add(1);
                for (acc, &state) in self.samples.iter_mut().zip(&first.gt) {
                    if (state & (GT_ABSENT | GT_MISSING)) == 0 {
                        acc.y_called = acc.y_called.saturating_add(1);
                        accumulate_general_sample(acc, state, first.ts_tv, is_singleton);
                    }
                }
            }
            _ => {
                for (acc, &state) in self.samples.iter_mut().zip(&first.gt) {
                    accumulate_general_sample(acc, state, first.ts_tv, is_singleton);
                }
            }
        }
    }

    fn accumulate_multiallelic_position(
        &mut self,
        contig: ContigId,
        kind: ContigPloidyKind,
        pos: u32,
        group: &[BufferedAllele],
        n: usize,
    ) {
        if kind == ContigPloidyKind::Autosome {
            self.autosomal_sites = self.autosomal_sites.saturating_add(1);
            if self.auto_last_contig == Some(contig) {
                let gap = pos.saturating_sub(self.auto_last_pos);
                if gap <= self.options.roh_max_gap_bp {
                    self.autosomal_covered_bp =
                        self.autosomal_covered_bp.saturating_add(u64::from(gap));
                }
            }
            self.auto_last_contig = Some(contig);
            self.auto_last_pos = pos;
        }
        for sidx in 0..n {
            let Some(acc) = self.samples.get_mut(sidx) else {
                continue;
            };
            let mut any_called = false;
            let mut any_missing = false;
            let mut any_hap = false;
            let mut any_star = false;
            let mut total_alt = 0_u8;
            let mut distinct_alt = 0_u8;
            let mut max_single_dosage = 0_u8;
            for a in group {
                let s = a.gt.get(sidx).copied().unwrap_or(GT_MISSING);
                if (s & GT_ABSENT) != 0 {
                    continue;
                }
                if (s & GT_MISSING) != 0 {
                    any_missing = true;
                    continue;
                }
                any_called = true;
                any_hap |= (s & GT_HAPLOID) != 0;
                any_star |= (s & GT_STAR) != 0;
                let d = s & GT_DOSAGE_MASK;
                if d > 0 {
                    total_alt = total_alt.saturating_add(d);
                    distinct_alt = distinct_alt.saturating_add(1);
                    max_single_dosage = max_single_dosage.max(d);
                    if let Some(is_ts) = a.ts_tv {
                        if is_ts {
                            acc.n_ts = acc.n_ts.saturating_add(1);
                        } else {
                            acc.n_tv = acc.n_tv.saturating_add(1);
                        }
                    }
                    if a.ac == 1 {
                        acc.n_singletons = acc.n_singletons.saturating_add(1);
                    }
                }
            }
            if !any_called {
                if any_missing && kind != ContigPloidyKind::ChrY {
                    acc.n_missing = acc.n_missing.saturating_add(1);
                }
                continue;
            }
            acc.n_called = acc.n_called.saturating_add(1);
            if any_hap || any_star {
                if total_alt == 0 && !any_star {
                    acc.n_hom_ref = acc.n_hom_ref.saturating_add(1);
                } else if total_alt > 0 && !any_star {
                    acc.n_hom_alt = acc.n_hom_alt.saturating_add(1);
                }
            } else if total_alt == 0 {
                acc.n_hom_ref = acc.n_hom_ref.saturating_add(1);
                if kind == ContigPloidyKind::Autosome {
                    acc.roh.observe_hom(
                        contig,
                        pos,
                        self.options.roh_min_bp,
                        self.options.roh_min_sites,
                        self.options.roh_max_gap_bp,
                    );
                }
            } else if distinct_alt >= 2 || max_single_dosage == 1 {
                acc.n_het = acc.n_het.saturating_add(1);
                if kind == ContigPloidyKind::Autosome {
                    acc.roh
                        .close(self.options.roh_min_bp, self.options.roh_min_sites);
                }
            } else {
                acc.n_hom_alt = acc.n_hom_alt.saturating_add(1);
                if kind == ContigPloidyKind::Autosome {
                    acc.roh.observe_hom(
                        contig,
                        pos,
                        self.options.roh_min_bp,
                        self.options.roh_min_sites,
                        self.options.roh_max_gap_bp,
                    );
                }
            }
        }
    }
}

const fn is_diploid_non_star(state: u8) -> bool {
    (state & (GT_ABSENT | GT_MISSING | GT_HAPLOID | GT_STAR)) == 0
}

fn state_at(gt_buf: &[u8], idx: u32) -> u8 {
    gt_buf
        .get(usize::try_from(idx).unwrap_or(usize::MAX))
        .copied()
        .unwrap_or(GT_MISSING)
}

#[expect(
    clippy::too_many_arguments,
    reason = "tight per-sample autosomal QC update helper"
)]
fn accumulate_autosome_sample(
    acc: &mut SampleAcc,
    state: u8,
    ts_tv: Option<bool>,
    is_singleton: bool,
    poly_exp_hom: Option<f64>,
    contig: ContigId,
    pos: u32,
    options: &QcOptions,
) {
    accumulate_general_sample(acc, state, ts_tv, is_singleton);
    if !is_diploid_non_star(state) {
        return;
    }
    match state & GT_DOSAGE_MASK {
        0 | 2 => {
            if let Some(eh) = poly_exp_hom {
                acc.f_het_called = acc.f_het_called.saturating_add(1);
                acc.f_het_obs_hom = acc.f_het_obs_hom.saturating_add(1);
                acc.f_het_exp_hom += eh;
            }
            acc.roh.observe_hom(
                contig,
                pos,
                options.roh_min_bp,
                options.roh_min_sites,
                options.roh_max_gap_bp,
            );
        }
        _ => {
            if let Some(eh) = poly_exp_hom {
                acc.f_het_called = acc.f_het_called.saturating_add(1);
                acc.f_het_exp_hom += eh;
            }
            acc.roh.close(options.roh_min_bp, options.roh_min_sites);
        }
    }
}

fn accumulate_general_sample(
    acc: &mut SampleAcc,
    state: u8,
    ts_tv: Option<bool>,
    is_singleton: bool,
) {
    if (state & GT_ABSENT) != 0 {
        return;
    }
    if (state & GT_MISSING) != 0 {
        acc.n_missing = acc.n_missing.saturating_add(1);
        return;
    }
    acc.n_called = acc.n_called.saturating_add(1);
    let dosage = state & GT_DOSAGE_MASK;
    let is_hap = (state & GT_HAPLOID) != 0;
    let has_star = (state & GT_STAR) != 0;

    if !is_hap && !has_star {
        match dosage {
            0 => acc.n_hom_ref = acc.n_hom_ref.saturating_add(1),
            1 => acc.n_het = acc.n_het.saturating_add(1),
            _ => acc.n_hom_alt = acc.n_hom_alt.saturating_add(1),
        }
    } else if is_hap && !has_star {
        if dosage == 0 {
            acc.n_hom_ref = acc.n_hom_ref.saturating_add(1);
        } else {
            acc.n_hom_alt = acc.n_hom_alt.saturating_add(1);
        }
    }

    if dosage >= 1 {
        if let Some(is_ts) = ts_tv {
            if is_ts {
                acc.n_ts = acc.n_ts.saturating_add(1);
            } else {
                acc.n_tv = acc.n_tv.saturating_add(1);
            }
        }
        if is_singleton {
            acc.n_singletons = acc.n_singletons.saturating_add(1);
        }
    }
}
