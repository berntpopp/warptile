//! Position-group flushing and per-sample/per-site accumulation helpers for single-pass `warptile qc`.

use std::collections::BTreeSet;

use warptile_core::{AlleleUid, ContigId, ContigPloidyKind};

use super::is_mendel_error;
use super::types::{
    KinshipAcc, QcOptions, QcSiteMetrics, RohTracker, exact_hwe_mid_p, f64_u64, fisher_exact_2x2,
};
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
    /// Autosomal positions where the sample is not called homozygous for the reference.
    others: u64,
    /// Polymorphic autosomal sites where it is heterozygous, where it has no diploid genotype, and
    /// the homozygosity expected at the latter.
    poly_het: u64,
    poly_uncalled: u64,
    poly_uncalled_exp_hom: f64,
    /// [`QcScanState::auto_positions`] before this one are in `roh`.
    roh_next: usize,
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
    /// Samples with another state than 0, and that state.
    pub(crate) others: Vec<(usize, u8)>,
    pub(crate) ts_tv: Option<bool>,
    pub(crate) ac: u64,
    pub(crate) an: u64,
    pub(crate) af: f64,
}

pub(crate) struct QcScanState<'a> {
    pub(crate) options: &'a QcOptions,
    pub(crate) is_female_x: Vec<bool>,
    pub(crate) samples: Vec<SampleAcc>,
    pub(crate) sites_out: Vec<QcSiteMetrics>,
    pub(crate) kinship: Option<KinshipAcc>,
    pub(crate) trio_tested: Vec<u64>,
    pub(crate) trio_errors: Vec<u64>,
    pub(crate) total_sites: u64,
    pub(crate) autosomal_sites: u64,
    /// Polymorphic ones of a single allele, and their sum of expected homozygosities.
    pub(crate) poly_sites: u64,
    pub(crate) poly_exp_hom: f64,
    /// Autosomal positions so far, from the last gap that ends every run of homozygosity. Samples
    /// are homozygous at those they have not been told of.
    pub(crate) auto_positions: Vec<u32>,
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

        // 1. Emit per-site metrics per allele (diploid-only HWE & F_het; female-only on non-PAR chrX; NA on Y/M/multi).
        if self.options.collect_sites {
            let diploid_contig =
                matches!(kind, ContigPloidyKind::Autosome | ContigPloidyKind::ChrX);
            let non_par_x = kind == ContigPloidyKind::ChrX && !in_par;
            let n_groups = self.options.group_names.len();
            let subj_groups = self.options.subject_groups.as_deref();
            for a in group {
                let (mut n_called, mut n_miss) = (0_u64, 0_u64);
                let (mut dip_hom_ref, mut dip_het, mut dip_hom_alt) = (0_u64, 0_u64, 0_u64);
                let mut g_called = vec![0_u64; n_groups];
                let mut g_miss = vec![0_u64; n_groups];
                for (sidx, &s) in a.gt.iter().enumerate() {
                    if (s & GT_ABSENT) != 0 {
                        continue;
                    }
                    let gid = subj_groups
                        .and_then(|g| g.get(sidx).copied().flatten())
                        .and_then(|g| usize::try_from(g).ok());
                    if (s & GT_MISSING) != 0 {
                        n_miss = n_miss.saturating_add(1);
                        if let Some(g) = gid
                            && let Some(slot) = g_miss.get_mut(g)
                        {
                            *slot = slot.saturating_add(1);
                        }
                        continue;
                    }
                    n_called = n_called.saturating_add(1);
                    if let Some(g) = gid
                        && let Some(slot) = g_called.get_mut(g)
                    {
                        *slot = slot.saturating_add(1);
                    }
                    let hwe_eligible = is_diploid_non_star(s)
                        && (!non_par_x || self.is_female_x.get(sidx).copied().unwrap_or(false));
                    if hwe_eligible {
                        match s & GT_DOSAGE_MASK {
                            0 => dip_hom_ref = dip_hom_ref.saturating_add(1),
                            1 => dip_het = dip_het.saturating_add(1),
                            _ => dip_hom_alt = dip_hom_alt.saturating_add(1),
                        }
                    }
                }
                let (group_call_rates, max_call_rate_diff, diff_miss_p) = if n_groups > 0 {
                    let rates: Vec<f64> = g_called
                        .iter()
                        .zip(&g_miss)
                        .map(|(&c, &m)| {
                            let d = c.saturating_add(m);
                            if d > 0 {
                                f64_u64(c) / f64_u64(d)
                            } else {
                                f64::NAN
                            }
                        })
                        .collect();
                    let mut max_diff: Option<f64> = None;
                    let mut min_p: Option<f64> = None;
                    let mut n_pairs = 0_u64;
                    for i in 0..n_groups {
                        let ci = g_called.get(i).copied().unwrap_or(0);
                        let mi = g_miss.get(i).copied().unwrap_or(0);
                        if ci.saturating_add(mi) == 0 {
                            continue;
                        }
                        let ri = rates.get(i).copied().unwrap_or(f64::NAN);
                        for j in (i + 1)..n_groups {
                            let cj = g_called.get(j).copied().unwrap_or(0);
                            let mj = g_miss.get(j).copied().unwrap_or(0);
                            if cj.saturating_add(mj) == 0 {
                                continue;
                            }
                            n_pairs = n_pairs.saturating_add(1);
                            let rj = rates.get(j).copied().unwrap_or(f64::NAN);
                            let diff = (ri - rj).abs();
                            max_diff = Some(max_diff.map_or(diff, |prev| prev.max(diff)));
                            let p = fisher_exact_2x2(ci, mi, cj, mj);
                            min_p = Some(min_p.map_or(p, |prev| prev.min(p)));
                        }
                    }
                    let corr_p = min_p.map(|p| {
                        if n_pairs > 1 {
                            (p * f64_u64(n_pairs)).min(1.0)
                        } else {
                            p
                        }
                    });
                    (rates, max_diff, corr_p)
                } else {
                    (Vec::new(), None, None)
                };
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
                    group_call_rates,
                    max_call_rate_diff,
                    diff_miss_p,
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
                self.start_autosomal_position(contig, pos);

                let (mut dip_called, mut dip_alt) =
                    (u64_usize(n.saturating_sub(first.others.len())), 0_u64);
                for &(_, s) in &first.others {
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

                if let Some(eh) = poly_exp_hom {
                    self.poly_sites = self.poly_sites.saturating_add(1);
                    self.poly_exp_hom += eh;
                }

                for &(sidx, state) in &first.others {
                    let Some(acc) = self.samples.get_mut(sidx) else {
                        continue;
                    };
                    acc.others = acc.others.saturating_add(1);
                    accumulate_general_sample(acc, state, first.ts_tv, is_singleton);
                    let is_called = is_diploid_non_star(state);
                    if let Some(eh) = poly_exp_hom {
                        if !is_called {
                            acc.poly_uncalled = acc.poly_uncalled.saturating_add(1);
                            acc.poly_uncalled_exp_hom += eh;
                        } else if state & GT_DOSAGE_MASK == 1 {
                            acc.poly_het = acc.poly_het.saturating_add(1);
                        }
                    }
                    if !is_called || state & GT_DOSAGE_MASK == 1 {
                        acc.leave_hom(contig, &self.auto_positions, self.options);
                    }
                    if is_called && state & GT_DOSAGE_MASK == 1 {
                        acc.roh
                            .close(self.options.roh_min_bp, self.options.roh_min_sites);
                    }
                }
                self.auto_positions.push(pos);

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
            _ => {
                // Non-autosomal contigs (chrX, chrY, chrM) accumulate sample metrics under stated
                // karyotypes (where XX/XO on non-PAR chrY are marked `GT_ABSENT`, and XY males on
                // non-PAR chrY count missing calls normally!). Unbiased sex-check counters are
                // collected separately under neutral karyotypes in `analytics_qc.rs`.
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
        let is_autosome = kind == ContigPloidyKind::Autosome;
        let samples: Vec<usize> = if is_autosome {
            self.start_autosomal_position(contig, pos);
            let others = group.iter().flat_map(|a| &a.others);
            let others: BTreeSet<usize> = others.map(|&(sidx, _)| sidx).collect();
            others.into_iter().collect()
        } else {
            (0..n).collect()
        };
        for sidx in samples {
            let Some(acc) = self.samples.get_mut(sidx) else {
                continue;
            };
            if is_autosome {
                acc.others = acc.others.saturating_add(1);
                acc.leave_hom(contig, &self.auto_positions, self.options);
            }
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
                if any_missing {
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
        if is_autosome {
            self.auto_positions.push(pos);
        }
    }

    fn start_autosomal_position(&mut self, contig: ContigId, pos: u32) {
        self.autosomal_sites = self.autosomal_sites.saturating_add(1);
        let gap = pos.saturating_sub(self.auto_last_pos);
        if self.auto_last_contig == Some(contig) && gap <= self.options.roh_max_gap_bp {
            self.autosomal_covered_bp = self.autosomal_covered_bp.saturating_add(u64::from(gap));
        } else {
            self.end_positions();
        }
        self.auto_last_contig = Some(contig);
        self.auto_last_pos = pos;
    }

    /// Tells every sample of the positions so far and forgets these.
    fn end_positions(&mut self) {
        if let Some(contig) = self.auto_last_contig {
            for acc in &mut self.samples {
                acc.leave_hom(contig, &self.auto_positions, self.options);
                acc.roh_next = 0;
            }
        }
        self.auto_positions.clear();
    }

    /// Ends all runs of homozygosity, and adds to each sample what it shares with the others.
    pub(crate) fn finish(&mut self) {
        self.end_positions();
        for acc in &mut self.samples {
            acc.roh
                .close(self.options.roh_min_bp, self.options.roh_min_sites);
            let hom_ref = self.autosomal_sites.saturating_sub(acc.others);
            acc.n_called = acc.n_called.saturating_add(hom_ref);
            acc.n_hom_ref = acc.n_hom_ref.saturating_add(hom_ref);
            acc.f_het_called = self.poly_sites.saturating_sub(acc.poly_uncalled);
            acc.f_het_obs_hom = acc.f_het_called.saturating_sub(acc.poly_het);
            acc.f_het_exp_hom = self.poly_exp_hom - acc.poly_uncalled_exp_hom;
        }
    }
}

impl SampleAcc {
    /// Adds the positions before the current one, the next of `positions`, where the sample is
    /// homozygous. The caller handles the current one.
    fn leave_hom(&mut self, contig: ContigId, positions: &[u32], options: &QcOptions) {
        let hom = positions.get(self.roh_next..).unwrap_or_default();
        self.roh_next = positions.len().saturating_add(1);
        if let (Some(&first), Some(&last)) = (hom.first(), hom.last()) {
            self.roh.observe_hom(
                contig,
                first,
                options.roh_min_bp,
                options.roh_min_sites,
                options.roh_max_gap_bp,
            );
            self.roh.extend(last, hom.len().saturating_sub(1));
        }
    }
}

/// Samples whose state is not 0, two called copies of the reference, and their states.
pub(crate) fn not_hom_ref(states: &[u8]) -> Vec<(usize, u8)> {
    let mut out = Vec::new();
    for (nth, states) in states.chunks(64).enumerate() {
        // Most chunks are of zeros, which the compiler tests with vectors.
        if states.iter().fold(0, |all, s| all | s) != 0 {
            let numbered = (nth.saturating_mul(64)..).zip(states.iter().copied());
            out.extend(numbered.filter(|&(_, s)| s != 0));
        }
    }
    out
}

pub(crate) fn u64_usize(n: usize) -> u64 {
    u64::try_from(n).unwrap_or(u64::MAX)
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
