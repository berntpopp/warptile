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
    AlleleUid, ContigPloidyKind, CoreError, PrecedenceOrder, SexKaryotype, VariantClass,
};

use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use types::{
    GT_ABSENT, GT_DOSAGE_MASK, GT_HAPLOID, GT_MISSING, GT_STAR, WindowStarTwoCache,
    apply_capsule_rejections, f64_u64, fill_site_gt_states, matches_zygosity, passes_freq_filters,
    subject_ac_an,
};
pub use types::{
    RejectedRefIntervals, StatsConsequenceRow, StatsContigRow, StatsCountConfig, StatsCountReport,
    StatsGroupRow, StatsSampleRow, StatsSiteInput, StatsSummary, StatsWindowInput, StatsZygosity,
    VariantAlleleClass, classify_allele, make_stats_site,
};

#[derive(Default, Clone)]
struct SampleCounts {
    called: u64,
    missing: u64,
    hom_ref: u64,
    het: u64,
    hom_alt: u64,
    ts: u64,
    tv: u64,
    snv: u64,
    indel: u64,
    mnv: u64,
    sv: u64,
    singletons: u64,
    doubletons: u64,
}

impl SampleCounts {
    const fn merge(&mut self, other: &Self) {
        self.called = self.called.saturating_add(other.called);
        self.missing = self.missing.saturating_add(other.missing);
        self.hom_ref = self.hom_ref.saturating_add(other.hom_ref);
        self.het = self.het.saturating_add(other.het);
        self.hom_alt = self.hom_alt.saturating_add(other.hom_alt);
        self.ts = self.ts.saturating_add(other.ts);
        self.tv = self.tv.saturating_add(other.tv);
        self.snv = self.snv.saturating_add(other.snv);
        self.indel = self.indel.saturating_add(other.indel);
        self.mnv = self.mnv.saturating_add(other.mnv);
        self.sv = self.sv.saturating_add(other.sv);
        self.singletons = self.singletons.saturating_add(other.singletons);
        self.doubletons = self.doubletons.saturating_add(other.doubletons);
    }
}

struct WindowAcc {
    wsum_used: u64,
    wtl_scanned: u64,
    cohort: StatsSummary,
    by_contig: BTreeMap<String, StatsSummary>,
    by_consequence: BTreeMap<String, StatsSummary>,
    by_group: Vec<StatsSummary>,
    samples: Vec<SampleCounts>,
}

impl WindowAcc {
    fn new(n_groups: usize, n_samples: usize, by_sample: bool) -> Self {
        Self {
            wsum_used: 0,
            wtl_scanned: 0,
            cohort: StatsSummary::default(),
            by_contig: BTreeMap::new(),
            by_consequence: BTreeMap::new(),
            by_group: vec![StatsSummary::default(); n_groups],
            samples: vec![SampleCounts::default(); if by_sample { n_samples } else { 0 }],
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
        for (dst, src) in self.samples.iter_mut().zip(&other.samples) {
            dst.merge(src);
        }
    }
}

struct StatsScanCtx<'a> {
    ctx: warptile_catalog::query::QueryContext<'a>,
    index: SubjectIndex,
    can_use_wsum: bool,
    private_mask: Option<Vec<bool>>,
    no_y_mask: Vec<bool>,
}

impl<'a> StatsScanCtx<'a> {
    fn new(engine: &'a WarptileEngine, config: &StatsCountConfig) -> Result<Self, CoreError> {
        let n_samples = config.subjects.len();
        let has_capsule_filters =
            config.rejected_calls.is_some() || config.rejected_ref_intervals.is_some();
        let can_use_wsum = config.is_full_cohort
            && config.modality.is_none()
            && !config.by_sample
            && config.groups.is_empty()
            && config.private_group.is_none()
            && config.zygosity.is_none()
            && !has_capsule_filters
            && config.depth_filter.is_none();
        let mut index = SubjectIndex::new(config.subjects.clone())?;
        if let Some(depth) = &config.depth_filter {
            index.require_depth(depth.clone());
        }
        let private_mask = config.private_group.as_ref().map(|members| {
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
        let no_y_mask = config
            .subjects
            .iter()
            .map(|&s| {
                matches!(
                    engine.subject_karyotype(s),
                    Ok(SexKaryotype::XX | SexKaryotype::XO)
                )
            })
            .collect();
        Ok(Self {
            ctx,
            index,
            can_use_wsum,
            private_mask,
            no_y_mask,
        })
    }
}

/// Evaluates composable filtered variant statistics across `windows` using `.wsum` fast paths
/// when eligible and parallel single-pass `.wtl` Super-Tile scans otherwise.
///
/// # Errors
/// Returns [`CoreError`] on storage, decoding, or subject-index errors.
pub(crate) fn compute_stats_counts(
    engine: &WarptileEngine,
    config: &StatsCountConfig,
    windows: &[StatsWindowInput],
) -> Result<StatsCountReport, CoreError> {
    let n_samples = config.subjects.len();
    if n_samples == 0 || windows.is_empty() {
        return Ok(StatsCountReport {
            n_samples: u64::try_from(n_samples).unwrap_or(u64::MAX),
            ..StatsCountReport::default()
        });
    }
    let scan = StatsScanCtx::new(engine, config)?;
    let mut total = WindowAcc::new(config.groups.len(), n_samples, config.by_sample);
    fold_batch(engine, config, &scan, windows, &mut total)?;
    Ok(finalize_report(config, &scan.index, total))
}

/// Streaming/chunked variant of [`compute_stats_counts`]: pulls bounded batches from `next_batch`,
/// folds per-thread [`WindowAcc`] directly into one running accumulator, and finalizes ratios once.
///
/// # Errors
/// Returns [`CoreError`] on storage, decoding, subject-index, or batch-producer errors.
pub(crate) fn compute_stats_counts_stream(
    engine: &WarptileEngine,
    config: &StatsCountConfig,
    next_batch: &mut dyn FnMut() -> Result<Option<Vec<StatsWindowInput>>, CoreError>,
) -> Result<StatsCountReport, CoreError> {
    let n_samples = config.subjects.len();
    if n_samples == 0 {
        return Ok(StatsCountReport::default());
    }
    let scan = StatsScanCtx::new(engine, config)?;
    let mut total = WindowAcc::new(config.groups.len(), n_samples, config.by_sample);
    let mut any_windows = false;
    while let Some(batch) = next_batch()? {
        if batch.is_empty() {
            continue;
        }
        any_windows = true;
        fold_batch(engine, config, &scan, &batch, &mut total)?;
    }
    if !any_windows {
        return Ok(StatsCountReport {
            n_samples: u64::try_from(n_samples).unwrap_or(u64::MAX),
            ..StatsCountReport::default()
        });
    }
    Ok(finalize_report(config, &scan.index, total))
}

fn fold_batch(
    engine: &WarptileEngine,
    config: &StatsCountConfig,
    scan: &StatsScanCtx<'_>,
    windows: &[StatsWindowInput],
    total: &mut WindowAcc,
) -> Result<(), CoreError> {
    let n_groups = config.groups.len();
    let n_samples = config.subjects.len();
    let batch_acc = windows
        .par_iter()
        .try_fold(
            || WindowAcc::new(n_groups, n_samples, config.by_sample),
            |mut acc, win| -> Result<WindowAcc, CoreError> {
                process_window(engine, config, scan, win, &mut acc)?;
                Ok(acc)
            },
        )
        .try_reduce(
            || WindowAcc::new(n_groups, n_samples, config.by_sample),
            |mut left, right| {
                left.merge(right);
                Ok(left)
            },
        )?;
    total.merge(batch_acc);
    Ok(())
}

#[expect(
    clippy::too_many_lines,
    reason = "evaluates one window via wsum fast-path or ploidy/star-aware wtl scan"
)]
fn process_window(
    engine: &WarptileEngine,
    config: &StatsCountConfig,
    scan: &StatsScanCtx<'_>,
    win: &StatsWindowInput,
    acc: &mut WindowAcc,
) -> Result<(), CoreError> {
    if win.sites.is_empty() {
        return Ok(());
    }
    let n_samples = config.subjects.len();
    let n_groups = config.groups.len();
    if scan.can_use_wsum
        && let Some(digest) = win.wsum_digest
        && let Ok(Some(summary)) =
            engine.window_summary_of(win.window, VariantClass::Snv, &digest, || {
                Ok(win.wsum_alleles.clone())
            })
    {
        acc.wsum_used = acc.wsum_used.saturating_add(1);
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
            let Some(counts) = distinct.get(usize::try_from(row_id).unwrap_or(usize::MAX)) else {
                continue;
            };
            let ac = counts.ac;
            let an = counts.an_non_star;
            if an == 0 || !passes_freq_filters(config, ac, an) {
                continue;
            }
            *pos_counts.entry(site.pos_0based).or_insert(0) += 1;
            record_cohort_contig_cons(acc, config, &win.contig_name, site, ac, an);
        }
        let multi = u64::try_from(pos_counts.values().filter(|&&c| c >= 2).count()).unwrap_or(0);
        acc.cohort.multiallelic_sites = acc.cohort.multiallelic_sites.saturating_add(multi);
        if config.by_contig {
            let entry = acc.by_contig.entry(win.contig_name.clone()).or_default();
            entry.multiallelic_sites = entry.multiallelic_sites.saturating_add(multi);
        }
        return Ok(());
    }

    acc.wtl_scanned = acc.wtl_scanned.saturating_add(1);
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
    let mut star_two_cache = WindowStarTwoCache::default();
    let mut pos_counts: BTreeMap<u32, u32> = BTreeMap::new();
    let mut group_pos_counts: Vec<BTreeMap<u32, u32>> = vec![BTreeMap::new(); n_groups];

    engine.leaving_tile_cache(win.window, || {
        for_each_site(
            scan.ctx,
            &scan.index,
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
                star_two_cache.resolve(
                    scan.ctx,
                    &scan.index.subjects,
                    win.window,
                    &request,
                    uid,
                    &mut gt_buf,
                )?;
                if scan.ctx.manifest.contig_kind(win.window.contig) == ContigPloidyKind::ChrY
                    && !scan.ctx.manifest.par.is_y_par(site.pos)
                {
                    for (slot, &no_y) in gt_buf.iter_mut().zip(&scan.no_y_mask) {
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

                let (mut ac, mut an, mut has_zyg) = (0_u64, 0_u64, false);
                let (mut priv_in, mut priv_out) = (0_u64, 0_u64);
                for (sidx, &state) in gt_buf.iter().enumerate() {
                    let (alt_c, called_n) = subject_ac_an(state);
                    ac = ac.saturating_add(alt_c);
                    an = an.saturating_add(called_n);
                    if matches_zygosity(state, alt_c, called_n, config.zygosity) {
                        has_zyg = true;
                    }
                    if alt_c > 0
                        && let Some(pm) = &scan.private_mask
                    {
                        if pm.get(sidx).copied().unwrap_or(false) {
                            priv_in = priv_in.saturating_add(alt_c);
                        } else {
                            priv_out = priv_out.saturating_add(alt_c);
                        }
                    }
                }
                if config.zygosity.is_some() && !has_zyg {
                    return Ok(());
                }
                if scan.private_mask.is_some() && !(priv_in > 0 && priv_out == 0) {
                    return Ok(());
                }
                if an == 0 || !passes_freq_filters(config, ac, an) {
                    return Ok(());
                }

                *pos_counts.entry(meta.pos_0based).or_insert(0) += 1;
                record_cohort_contig_cons(acc, config, &win.contig_name, meta, ac, an);

                for (g_idx, (_, members)) in config.groups.iter().enumerate() {
                    let (mut alt_copies, mut called_copies, mut g_zyg) = (0_u64, 0_u64, false);
                    for &sidx in members {
                        let state = gt_buf.get(sidx).copied().unwrap_or(GT_MISSING);
                        let (alt_c, called_n) = subject_ac_an(state);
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
                    tally_per_sample(acc, config.zygosity, meta, &gt_buf, ac);
                }
                Ok(())
            },
        )
    })?;

    let multi = u64::try_from(pos_counts.values().filter(|&&c| c >= 2).count()).unwrap_or(0);
    acc.cohort.multiallelic_sites = acc.cohort.multiallelic_sites.saturating_add(multi);
    if config.by_contig {
        let entry = acc.by_contig.entry(win.contig_name.clone()).or_default();
        entry.multiallelic_sites = entry.multiallelic_sites.saturating_add(multi);
    }
    for (g_idx, g_pos) in group_pos_counts.iter().enumerate() {
        let g_multi = u64::try_from(g_pos.values().filter(|&&c| c >= 2).count()).unwrap_or(0);
        if let Some(g_sum) = acc.by_group.get_mut(g_idx) {
            g_sum.multiallelic_sites = g_sum.multiallelic_sites.saturating_add(g_multi);
        }
    }
    Ok(())
}

fn finalize_report(
    config: &StatsCountConfig,
    index: &SubjectIndex,
    mut total: WindowAcc,
) -> StatsCountReport {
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
            .zip(total.samples)
            .map(|(&subject, s)| {
                let n_sites = s.called.saturating_add(s.missing);
                let call_rate = if n_sites > 0 {
                    f64_u64(s.called) / f64_u64(n_sites)
                } else {
                    0.0
                };
                StatsSampleRow {
                    subject,
                    n_sites,
                    n_called: s.called,
                    n_missing: s.missing,
                    call_rate,
                    n_hom_ref: s.hom_ref,
                    n_het: s.het,
                    n_hom_alt: s.hom_alt,
                    n_ts: s.ts,
                    n_tv: s.tv,
                    ts_tv: (s.tv > 0).then(|| f64_u64(s.ts) / f64_u64(s.tv)),
                    het_hom_ratio: (s.hom_alt > 0).then(|| f64_u64(s.het) / f64_u64(s.hom_alt)),
                    n_snv: s.snv,
                    n_indel: s.indel,
                    n_mnv: s.mnv,
                    n_sv: s.sv,
                    n_singletons: s.singletons,
                    n_doubletons: s.doubletons,
                }
            })
            .collect()
    } else {
        Vec::new()
    };
    StatsCountReport {
        n_samples: u64::try_from(config.subjects.len()).unwrap_or(u64::MAX),
        wsum_windows_used: total.wsum_used,
        wtl_windows_scanned: total.wtl_scanned,
        cohort: total.cohort,
        by_contig,
        by_group,
        by_consequence,
        by_sample,
    }
}

fn tally_per_sample(
    acc: &mut WindowAcc,
    zygosity: Option<StatsZygosity>,
    meta: &StatsSiteInput,
    gt_buf: &[u8],
    ac: u64,
) {
    let is_sing = ac == 1;
    let is_doub = ac == 2;
    for (row, &state) in acc.samples.iter_mut().zip(gt_buf) {
        if (state & GT_ABSENT) != 0 {
            continue;
        }
        if (state & GT_MISSING) != 0 {
            row.missing = row.missing.saturating_add(1);
            continue;
        }
        row.called = row.called.saturating_add(1);
        let (alt_c, _called_n) = subject_ac_an(state);
        let is_dip_non_star = (state & (GT_HAPLOID | GT_STAR)) == 0;
        let dosage = state & GT_DOSAGE_MASK;
        if is_dip_non_star {
            match dosage {
                0 => row.hom_ref = row.hom_ref.saturating_add(1),
                1 => row.het = row.het.saturating_add(1),
                _ => row.hom_alt = row.hom_alt.saturating_add(1),
            }
        } else if (state & GT_HAPLOID) != 0 && (state & GT_STAR) == 0 {
            // Haploid calls are never counted as diploid `het`.
            if dosage == 0 {
                row.hom_ref = row.hom_ref.saturating_add(1);
            } else {
                row.hom_alt = row.hom_alt.saturating_add(1);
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
                    row.ts = row.ts.saturating_add(1);
                } else {
                    row.tv = row.tv.saturating_add(1);
                }
            }
            match meta.class {
                VariantAlleleClass::Snv => row.snv = row.snv.saturating_add(1),
                VariantAlleleClass::Indel => row.indel = row.indel.saturating_add(1),
                VariantAlleleClass::Mnv => row.mnv = row.mnv.saturating_add(1),
                VariantAlleleClass::Sv => row.sv = row.sv.saturating_add(1),
                VariantAlleleClass::Other => {}
            }
            if is_sing {
                row.singletons = row.singletons.saturating_add(1);
            } else if is_doub {
                row.doubletons = row.doubletons.saturating_add(1);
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
