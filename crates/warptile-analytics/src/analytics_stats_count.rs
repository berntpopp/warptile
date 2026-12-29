//! Composable filtered variant statistics engine (`warptile stats`).
//!
//! Uses precomputed `.wsum` window summaries with zero tile or capsule reads whenever the query
//! is full-cohort and requires no per-sample, per-group, zygosity, or call-level capsule filters;
//! falls back to parallel single-pass `.wtl` Super-Tile streaming otherwise.

#[path = "analytics_stats_count_types.rs"]
pub(crate) mod types;

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query_window::RegionRequest;
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, PrecedenceOrder, SexKaryotype, VariantClass,
};

use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use types::{
    GT_ABSENT, GT_DOSAGE_MASK, GT_HAPLOID, GT_MISSING, GT_STAR, f64_u64, fill_site_gt_states,
    infer_zero_star_an, matches_zygosity, passes_freq_filters, subject_ac_an,
};
pub use types::{
    RejectedRefIntervals, StatsConsequenceRow, StatsContigRow, StatsCountConfig, StatsCountReport,
    StatsGroupRow, StatsSampleRow, StatsSiteInput, StatsSummary, StatsWindowInput, StatsZygosity,
    VariantAlleleClass, classify_allele, make_stats_site,
};

struct WindowAcc {
    wsum_used: u64,
    wtl_scanned: u64,
    cohort: StatsSummary,
    by_contig: BTreeMap<String, StatsSummary>,
    by_consequence: BTreeMap<String, StatsSummary>,
    by_group: Vec<StatsSummary>,
    sample_called: Vec<u64>,
    sample_missing: Vec<u64>,
    sample_hom_ref: Vec<u64>,
    sample_het: Vec<u64>,
    sample_hom_alt: Vec<u64>,
    sample_ts: Vec<u64>,
    sample_tv: Vec<u64>,
    sample_snv: Vec<u64>,
    sample_indel: Vec<u64>,
    sample_mnv: Vec<u64>,
    sample_sv: Vec<u64>,
    sample_singletons: Vec<u64>,
    sample_doubletons: Vec<u64>,
}

impl WindowAcc {
    fn new(n_groups: usize, n_samples: usize, by_sample: bool) -> Self {
        let sc = if by_sample { n_samples } else { 0 };
        Self {
            wsum_used: 0,
            wtl_scanned: 0,
            cohort: StatsSummary::default(),
            by_contig: BTreeMap::new(),
            by_consequence: BTreeMap::new(),
            by_group: vec![StatsSummary::default(); n_groups],
            sample_called: vec![0; sc],
            sample_missing: vec![0; sc],
            sample_hom_ref: vec![0; sc],
            sample_het: vec![0; sc],
            sample_hom_alt: vec![0; sc],
            sample_ts: vec![0; sc],
            sample_tv: vec![0; sc],
            sample_snv: vec![0; sc],
            sample_indel: vec![0; sc],
            sample_mnv: vec![0; sc],
            sample_sv: vec![0; sc],
            sample_singletons: vec![0; sc],
            sample_doubletons: vec![0; sc],
        }
    }

    fn merge(&mut self, other: Self) {
        self.wsum_used = self.wsum_used.saturating_add(other.wsum_used);
        self.wtl_scanned = self.wtl_scanned.saturating_add(other.wtl_scanned);
        self.cohort.merge(&other.cohort);
        for (k, v) in other.by_contig {
            self.by_contig.entry(k).or_default().merge(&v);
        }
        for (k, v) in other.by_consequence {
            self.by_consequence.entry(k).or_default().merge(&v);
        }
        for (dst, src) in self.by_group.iter_mut().zip(&other.by_group) {
            dst.merge(src);
        }
        for (dst, src) in [
            (&mut self.sample_called, &other.sample_called),
            (&mut self.sample_missing, &other.sample_missing),
            (&mut self.sample_hom_ref, &other.sample_hom_ref),
            (&mut self.sample_het, &other.sample_het),
            (&mut self.sample_hom_alt, &other.sample_hom_alt),
            (&mut self.sample_ts, &other.sample_ts),
            (&mut self.sample_tv, &other.sample_tv),
            (&mut self.sample_snv, &other.sample_snv),
            (&mut self.sample_indel, &other.sample_indel),
            (&mut self.sample_mnv, &other.sample_mnv),
            (&mut self.sample_sv, &other.sample_sv),
            (&mut self.sample_singletons, &other.sample_singletons),
            (&mut self.sample_doubletons, &other.sample_doubletons),
        ] {
            for (d, &s) in dst.iter_mut().zip(src) {
                *d = d.saturating_add(s);
            }
        }
    }
}

/// Evaluates composable filtered variant statistics across `windows` using `.wsum` fast paths
/// when eligible and parallel single-pass `.wtl` Super-Tile scans otherwise.
///
/// # Errors
/// Returns [`CoreError`] on storage, decoding, or subject-index errors.
#[expect(
    clippy::too_many_lines,
    reason = "coordinates wsum fast-path and parallel ploidy/star-aware wtl counting"
)]
pub(crate) fn compute_stats_counts(
    engine: &WarptileEngine,
    config: &StatsCountConfig,
    windows: &[StatsWindowInput],
) -> Result<StatsCountReport, CoreError> {
    let n_samples = config.subjects.len();
    let n_groups = config.groups.len();
    if n_samples == 0 || windows.is_empty() {
        return Ok(StatsCountReport {
            n_samples: u64::try_from(n_samples).unwrap_or(u64::MAX),
            ..StatsCountReport::default()
        });
    }

    let has_capsule_filters =
        config.rejected_calls.is_some() || config.rejected_ref_intervals.is_some();
    let can_use_wsum = config.is_full_cohort
        && config.modality.is_none()
        && !config.by_sample
        && config.groups.is_empty()
        && config.private_group.is_none()
        && config.zygosity.is_none()
        && !has_capsule_filters;

    let index = SubjectIndex::new(config.subjects.clone())?;
    let private_mask: Option<Vec<bool>> = config.private_group.as_ref().map(|members| {
        let mut mask = vec![false; n_samples];
        for &idx in members {
            if let Some(slot) = mask.get_mut(idx) {
                *slot = true;
            }
        }
        mask
    });
    let ctx = engine.query_context();
    ctx.ensure_hydrated()?;
    let no_y_mask: Vec<bool> = config
        .subjects
        .iter()
        .map(|&s| {
            matches!(
                engine.subject_karyotype(s),
                Ok(SexKaryotype::XX | SexKaryotype::XO)
            )
        })
        .collect();

    let partials: Vec<WindowAcc> = windows
        .par_iter()
        .map(|win| -> Result<WindowAcc, CoreError> {
            let mut acc = WindowAcc::new(n_groups, n_samples, config.by_sample);
            if win.sites.is_empty() {
                return Ok(acc);
            }
            if can_use_wsum
                && let Some(digest) = win.wsum_digest
                && let Ok(Some(summary)) =
                    engine.window_summary_of(win.window, VariantClass::Snv, &digest, || {
                        Ok(win.wsum_alleles.clone())
                    })
            {
                acc.wsum_used = 1;
                let distinct = summary.distinct();
                let rows = summary.rows();
                let mut pos_counts: BTreeMap<u32, u32> = BTreeMap::new();
                for site in &win.sites {
                    if config
                        .rejected_sites
                        .as_ref()
                        .is_some_and(|rej| rej.contains(&site.allele_uid))
                    {
                        continue;
                    }
                    let Some(widx) = site.wsum_index else {
                        continue;
                    };
                    let Some(&row_id) = rows.get(widx) else {
                        continue;
                    };
                    let Some(counts) = distinct.get(usize::try_from(row_id).unwrap_or(usize::MAX))
                    else {
                        continue;
                    };
                    let ac = counts.ac;
                    let an = counts.an_non_star;
                    if an == 0 || !passes_freq_filters(config, ac, an) {
                        continue;
                    }
                    *pos_counts.entry(site.pos_0based).or_insert(0) += 1;
                    record_cohort_contig_cons(&mut acc, config, &win.contig_name, site, ac, an);
                }
                let multi =
                    u64::try_from(pos_counts.values().filter(|&&c| c >= 2).count()).unwrap_or(0);
                acc.cohort.multiallelic_sites = acc.cohort.multiallelic_sites.saturating_add(multi);
                if config.by_contig {
                    let entry = acc.by_contig.entry(win.contig_name.clone()).or_default();
                    entry.multiallelic_sites = entry.multiallelic_sites.saturating_add(multi);
                }
                return Ok(acc);
            }

            acc.wtl_scanned = 1;
            let wanted_uids: BTreeSet<AlleleUid> = win.sites.iter().map(|s| s.allele_uid).collect();
            let site_map: BTreeMap<AlleleUid, &StatsSiteInput> =
                win.sites.iter().map(|s| (s.allele_uid, s)).collect();
            let request = RegionRequest {
                contig: win.window.contig,
                range: 0..u32::MAX,
                order: PrecedenceOrder::default_for_class(VariantClass::Snv),
                only: config.modality,
                alleles: Some(&wanted_uids),
            };
            let mut gt_buf = vec![0_u8; n_samples];
            let mut pos_counts: BTreeMap<u32, u32> = BTreeMap::new();
            let mut group_pos_counts: Vec<BTreeMap<u32, u32>> = vec![BTreeMap::new(); n_groups];

            engine.leaving_tile_cache(win.window, || {
                for_each_site(
                    ctx,
                    &index,
                    win.window,
                    &request,
                    |site: &mut SiteGenotypes| {
                        let Some(uid) = site.uid else {
                            return Ok(());
                        };
                        let Some(&meta) = site_map.get(&uid) else {
                            return Ok(());
                        };
                        if config
                            .rejected_sites
                            .as_ref()
                            .is_some_and(|rej| rej.contains(&uid))
                        {
                            return Ok(());
                        }
                        fill_site_gt_states(site, &mut gt_buf);
                        if ctx.manifest.contig_kind(win.window.contig) == ContigPloidyKind::ChrY
                            && !ctx.manifest.par.is_y_par(site.pos)
                        {
                            for (slot, &no_y) in gt_buf.iter_mut().zip(&no_y_mask) {
                                if no_y && (*slot & GT_MISSING) != 0 {
                                    *slot |= GT_ABSENT;
                                }
                            }
                        }
                        apply_capsule_rejections(
                            config,
                            uid,
                            win.window.contig,
                            meta.pos_0based,
                            &mut gt_buf,
                        );

                        let zero_star_an = infer_zero_star_an(&gt_buf, site.star_ac);
                        let (mut ac, mut an, mut has_zyg) = (0_u64, 0_u64, false);
                        let (mut priv_in, mut priv_out) = (0_u64, 0_u64);
                        for (sidx, &state) in gt_buf.iter().enumerate() {
                            let (alt_c, called_n) = subject_ac_an(state, zero_star_an);
                            ac = ac.saturating_add(alt_c);
                            an = an.saturating_add(called_n);
                            if matches_zygosity(state, alt_c, called_n, config.zygosity) {
                                has_zyg = true;
                            }
                            if alt_c > 0
                                && let Some(pm) = &private_mask
                            {
                                if pm.get(sidx).copied().unwrap_or(false) {
                                    priv_in = priv_in.saturating_add(alt_c);
                                } else {
                                    priv_out = priv_out.saturating_add(alt_c);
                                }
                            }
                        }
                        // On full-cohort scans without capsule rejections, use exact `site.an - site.star_ac`
                        // to stay bit-exact with `.wsum` even on mixed `0/*` + `*/*` sites.
                        if config.is_full_cohort && !has_capsule_filters {
                            an = site.an.saturating_sub(site.star_ac);
                        }
                        if config.zygosity.is_some() && !has_zyg {
                            return Ok(());
                        }
                        if private_mask.is_some() && !(priv_in > 0 && priv_out == 0) {
                            return Ok(());
                        }
                        if an == 0 || !passes_freq_filters(config, ac, an) {
                            return Ok(());
                        }

                        *pos_counts.entry(meta.pos_0based).or_insert(0) += 1;
                        record_cohort_contig_cons(&mut acc, config, &win.contig_name, meta, ac, an);

                        for (g_idx, (_, members)) in config.groups.iter().enumerate() {
                            let (mut alt_copies, mut called_copies, mut g_zyg) =
                                (0_u64, 0_u64, false);
                            for &sidx in members {
                                let state = gt_buf.get(sidx).copied().unwrap_or(GT_MISSING);
                                let (alt_c, called_n) = subject_ac_an(state, zero_star_an);
                                alt_copies = alt_copies.saturating_add(alt_c);
                                called_copies = called_copies.saturating_add(called_n);
                                if matches_zygosity(state, alt_c, called_n, config.zygosity) {
                                    g_zyg = true;
                                }
                            }
                            let group_hit = if config.zygosity.is_some() {
                                g_zyg
                            } else {
                                alt_copies > 0
                            };
                            if group_hit && called_copies > 0 {
                                if let Some(g_sum) = acc.by_group.get_mut(g_idx) {
                                    g_sum.add_site(meta, alt_copies, called_copies);
                                }
                                if let Some(g_pos) = group_pos_counts.get_mut(g_idx) {
                                    *g_pos.entry(meta.pos_0based).or_insert(0) += 1;
                                }
                            }
                        }

                        if config.by_sample {
                            tally_per_sample(
                                &mut acc,
                                config.zygosity,
                                meta,
                                &gt_buf,
                                zero_star_an,
                                ac,
                            );
                        }
                        Ok(())
                    },
                )
            })?;

            let multi =
                u64::try_from(pos_counts.values().filter(|&&c| c >= 2).count()).unwrap_or(0);
            acc.cohort.multiallelic_sites = acc.cohort.multiallelic_sites.saturating_add(multi);
            if config.by_contig {
                let entry = acc.by_contig.entry(win.contig_name.clone()).or_default();
                entry.multiallelic_sites = entry.multiallelic_sites.saturating_add(multi);
            }
            for (g_idx, g_pos) in group_pos_counts.iter().enumerate() {
                let g_multi =
                    u64::try_from(g_pos.values().filter(|&&c| c >= 2).count()).unwrap_or(0);
                if let Some(g_sum) = acc.by_group.get_mut(g_idx) {
                    g_sum.multiallelic_sites = g_sum.multiallelic_sites.saturating_add(g_multi);
                }
            }
            Ok(acc)
        })
        .collect::<Result<Vec<_>, CoreError>>()?;

    let mut total = WindowAcc::new(n_groups, n_samples, config.by_sample);
    for part in partials {
        total.merge(part);
    }
    total.cohort.finalize();

    let by_contig: Vec<StatsContigRow> = if config.by_contig {
        total
            .by_contig
            .into_iter()
            .map(|(contig, mut summary)| {
                summary.finalize();
                StatsContigRow { contig, summary }
            })
            .collect()
    } else {
        Vec::new()
    };
    let by_consequence: Vec<StatsConsequenceRow> = if config.by_consequence {
        total
            .by_consequence
            .into_iter()
            .map(|(consequence, mut summary)| {
                summary.finalize();
                StatsConsequenceRow {
                    consequence,
                    summary,
                }
            })
            .collect()
    } else {
        Vec::new()
    };
    let by_group: Vec<StatsGroupRow> = config
        .groups
        .iter()
        .zip(total.by_group)
        .map(|((name, members), mut summary)| {
            summary.finalize();
            StatsGroupRow {
                group: name.clone(),
                n_samples: u64::try_from(members.len()).unwrap_or(u64::MAX),
                summary,
            }
        })
        .collect();

    let by_sample: Vec<StatsSampleRow> = if config.by_sample {
        index
            .subjects
            .iter()
            .enumerate()
            .map(|(i, &subject)| {
                let n_called = total.sample_called.get(i).copied().unwrap_or(0);
                let n_missing = total.sample_missing.get(i).copied().unwrap_or(0);
                let n_sites = n_called.saturating_add(n_missing);
                let n_hom_ref = total.sample_hom_ref.get(i).copied().unwrap_or(0);
                let n_het = total.sample_het.get(i).copied().unwrap_or(0);
                let n_hom_alt = total.sample_hom_alt.get(i).copied().unwrap_or(0);
                let call_rate = if n_sites > 0 {
                    f64_u64(n_called) / f64_u64(n_sites)
                } else {
                    0.0
                };
                let transitions = total.sample_ts.get(i).copied().unwrap_or(0);
                let transversions = total.sample_tv.get(i).copied().unwrap_or(0);
                StatsSampleRow {
                    subject,
                    n_sites,
                    n_called,
                    n_missing,
                    call_rate,
                    n_hom_ref,
                    n_het,
                    n_hom_alt,
                    n_ts: transitions,
                    n_tv: transversions,
                    ts_tv: (transversions > 0)
                        .then(|| f64_u64(transitions) / f64_u64(transversions)),
                    het_hom_ratio: (n_hom_alt > 0).then(|| f64_u64(n_het) / f64_u64(n_hom_alt)),
                    n_snv: total.sample_snv.get(i).copied().unwrap_or(0),
                    n_indel: total.sample_indel.get(i).copied().unwrap_or(0),
                    n_mnv: total.sample_mnv.get(i).copied().unwrap_or(0),
                    n_sv: total.sample_sv.get(i).copied().unwrap_or(0),
                    n_singletons: total.sample_singletons.get(i).copied().unwrap_or(0),
                    n_doubletons: total.sample_doubletons.get(i).copied().unwrap_or(0),
                }
            })
            .collect()
    } else {
        Vec::new()
    };

    Ok(StatsCountReport {
        n_samples: u64::try_from(n_samples).unwrap_or(u64::MAX),
        wsum_windows_used: total.wsum_used,
        wtl_windows_scanned: total.wtl_scanned,
        cohort: total.cohort,
        by_contig,
        by_group,
        by_consequence,
        by_sample,
    })
}

fn apply_capsule_rejections(
    cfg: &StatsCountConfig,
    uid: AlleleUid,
    contig: ContigId,
    pos_0based: u32,
    gt_buf: &mut [u8],
) {
    if let Some(rej_map) = &cfg.rejected_calls
        && let Some(rej_list) = rej_map.get(&uid)
    {
        for &sidx in rej_list {
            if let Some(slot) = gt_buf.get_mut(usize::try_from(sidx).unwrap_or(usize::MAX)) {
                *slot |= GT_MISSING;
            }
        }
    }
    if let Some(ref_rej) = &cfg.rejected_ref_intervals {
        for (sidx, slot) in gt_buf.iter_mut().enumerate() {
            if (*slot & (GT_ABSENT | GT_MISSING)) != 0 || (*slot & GT_DOSAGE_MASK) != 0 {
                continue;
            }
            let Ok(sidx_u32) = u32::try_from(sidx) else {
                continue;
            };
            if let Some(spans) = ref_rej.get(&(sidx_u32, contig))
                && interval_contains(spans, pos_0based)
            {
                *slot |= GT_MISSING;
            }
        }
    }
}

fn interval_contains(sorted_spans: &[(u32, u32)], pos: u32) -> bool {
    let idx = sorted_spans.partition_point(|&(s, _)| s <= pos);
    idx > 0 && sorted_spans.get(idx - 1).is_some_and(|&(_, end)| pos < end)
}

fn tally_per_sample(
    acc: &mut WindowAcc,
    zygosity: Option<StatsZygosity>,
    meta: &StatsSiteInput,
    gt_buf: &[u8],
    zero_star_an: u64,
    ac: u64,
) {
    let is_sing = ac == 1;
    let is_doub = ac == 2;
    for (sidx, &state) in gt_buf.iter().enumerate() {
        if (state & GT_ABSENT) != 0 {
            continue;
        }
        if (state & GT_MISSING) != 0 {
            inc_at(&mut acc.sample_missing, sidx);
            continue;
        }
        inc_at(&mut acc.sample_called, sidx);
        let (alt_c, _called_n) = subject_ac_an(state, zero_star_an);
        let is_dip_non_star = (state & (GT_HAPLOID | GT_STAR)) == 0;
        let dosage = state & GT_DOSAGE_MASK;
        if is_dip_non_star {
            match dosage {
                0 => inc_at(&mut acc.sample_hom_ref, sidx),
                1 => inc_at(&mut acc.sample_het, sidx),
                _ => inc_at(&mut acc.sample_hom_alt, sidx),
            }
        } else if (state & GT_HAPLOID) != 0 && (state & GT_STAR) == 0 {
            // Haploid calls are never counted as diploid `het`.
            if dosage == 0 {
                inc_at(&mut acc.sample_hom_ref, sidx);
            } else {
                inc_at(&mut acc.sample_hom_alt, sidx);
            }
        }
        let counts_as_alt = match zygosity {
            None | Some(StatsZygosity::Carrier) => alt_c >= 1,
            Some(StatsZygosity::Het) => is_dip_non_star && dosage == 1,
            Some(StatsZygosity::HomAlt) => is_dip_non_star && dosage == 2,
            Some(StatsZygosity::HomRef) => false,
        };
        if counts_as_alt {
            if let Some(is_ts) = meta.ts_tv {
                if is_ts {
                    inc_at(&mut acc.sample_ts, sidx);
                } else {
                    inc_at(&mut acc.sample_tv, sidx);
                }
            }
            match meta.class {
                VariantAlleleClass::Snv => inc_at(&mut acc.sample_snv, sidx),
                VariantAlleleClass::Indel => inc_at(&mut acc.sample_indel, sidx),
                VariantAlleleClass::Mnv => inc_at(&mut acc.sample_mnv, sidx),
                VariantAlleleClass::Sv => inc_at(&mut acc.sample_sv, sidx),
                VariantAlleleClass::Other => {}
            }
            if is_sing {
                inc_at(&mut acc.sample_singletons, sidx);
            } else if is_doub {
                inc_at(&mut acc.sample_doubletons, sidx);
            }
        }
    }
}

fn record_cohort_contig_cons(
    acc: &mut WindowAcc,
    config: &StatsCountConfig,
    contig_name: &str,
    site: &StatsSiteInput,
    ac: u64,
    an: u64,
) {
    acc.cohort.add_site(site, ac, an);
    if config.by_contig {
        acc.by_contig
            .entry(contig_name.to_owned())
            .or_default()
            .add_site(site, ac, an);
    }
    if config.by_consequence {
        acc.by_consequence
            .entry(site.consequence.clone())
            .or_default()
            .add_site(site, ac, an);
    }
}

fn inc_at(v: &mut [u64], idx: usize) {
    if let Some(slot) = v.get_mut(idx) {
        *slot = slot.saturating_add(1);
    }
}
