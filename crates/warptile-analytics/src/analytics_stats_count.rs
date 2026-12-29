//! Ultra-fast Axis-2/Axis-3 and `.wsum` variant counting & summary engine (`warptile stats`).
//!
//! Supports per-cohort, per-contig, per-group (sex/ancestry/attribute), per-sample, and
//! per-consequence breakdowns with composable filters (`class`, `AF`/`AC`/`AN`, `zygosity`,
//! `singleton`, `doubleton`, `private-to`, and optional call-level rejection masks from
//! `--pass-only`/`--min-dp`/`--min-gq`).

#[path = "analytics_stats_count_types.rs"]
mod types;

use std::collections::{BTreeMap, BTreeSet};

use rayon::prelude::*;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query_window::RegionRequest;
use warptile_core::{AlleleUid, CoreError, PrecedenceOrder, VariantClass};

use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};

use types::f64_u64;
pub use types::{
    StatsConsequenceRow, StatsContigRow, StatsCountConfig, StatsCountReport, StatsGroupRow,
    StatsSampleRow, StatsSiteInput, StatsSummary, StatsWindowInput, StatsZygosity,
    VariantAlleleClass, classify_allele, make_stats_site,
};

#[derive(Default)]
struct WindowAcc {
    wsum_used: u64,
    wtl_scanned: u64,
    cohort: StatsSummary,
    by_contig: BTreeMap<String, StatsSummary>,
    by_consequence: BTreeMap<String, StatsSummary>,
    by_group: Vec<StatsSummary>,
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
        let s = if by_sample { n_samples } else { 0 };
        Self {
            by_group: vec![StatsSummary::default(); n_groups],
            sample_missing: vec![0; s],
            sample_hom_ref: vec![0; s],
            sample_het: vec![0; s],
            sample_hom_alt: vec![0; s],
            sample_ts: vec![0; s],
            sample_tv: vec![0; s],
            sample_snv: vec![0; s],
            sample_indel: vec![0; s],
            sample_mnv: vec![0; s],
            sample_sv: vec![0; s],
            sample_singletons: vec![0; s],
            sample_doubletons: vec![0; s],
            ..Self::default()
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
    reason = "coordinates wsum fast-path and parallel wtl per-sample/group/private-to counting"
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

    let can_use_wsum = config.is_full_cohort
        && config.modality.is_none()
        && !config.by_sample
        && config.groups.is_empty()
        && config.private_group.is_none()
        && config.zygosity.is_none()
        && config.rejected_calls.is_none();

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
                    let an = counts.an();
                    if !passes_freq_filters(config, ac, an) {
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
                        fill_stats_gt(site, &mut gt_buf);
                        if let Some(rej_map) = &config.rejected_calls
                            && let Some(rej_list) = rej_map.get(&uid)
                        {
                            for &sidx in rej_list {
                                if let Some(slot) =
                                    gt_buf.get_mut(usize::try_from(sidx).unwrap_or(usize::MAX))
                                {
                                    *slot = 3;
                                }
                            }
                        }

                        let (mut ac, mut an, mut has_zyg) = (0_u64, 0_u64, false);
                        let (mut priv_in, mut priv_out) = (0_u64, 0_u64);
                        for (sidx, &g) in gt_buf.iter().enumerate() {
                            match g {
                                0 => {
                                    an += 2;
                                    if matches!(config.zygosity, Some(StatsZygosity::HomRef)) {
                                        has_zyg = true;
                                    }
                                }
                                1 => {
                                    ac += 1;
                                    an += 2;
                                    if matches!(
                                        config.zygosity,
                                        Some(StatsZygosity::Het | StatsZygosity::Carrier)
                                    ) {
                                        has_zyg = true;
                                    }
                                    if let Some(pm) = &private_mask {
                                        if pm.get(sidx).copied().unwrap_or(false) {
                                            priv_in += 1;
                                        } else {
                                            priv_out += 1;
                                        }
                                    }
                                }
                                2 => {
                                    ac += 2;
                                    an += 2;
                                    if matches!(
                                        config.zygosity,
                                        Some(StatsZygosity::HomAlt | StatsZygosity::Carrier)
                                    ) {
                                        has_zyg = true;
                                    }
                                    if let Some(pm) = &private_mask {
                                        if pm.get(sidx).copied().unwrap_or(false) {
                                            priv_in += 2;
                                        } else {
                                            priv_out += 2;
                                        }
                                    }
                                }
                                _ => {}
                            }
                        }
                        if config.zygosity.is_some() && !has_zyg {
                            return Ok(());
                        }
                        if private_mask.is_some() && !(priv_in > 0 && priv_out == 0) {
                            return Ok(());
                        }
                        if !passes_freq_filters(config, ac, an) || an == 0 {
                            return Ok(());
                        }

                        *pos_counts.entry(meta.pos_0based).or_insert(0) += 1;
                        record_cohort_contig_cons(&mut acc, config, &win.contig_name, meta, ac, an);

                        for (g_idx, (_, members)) in config.groups.iter().enumerate() {
                            let (mut alt_copies, mut called_copies, mut g_zyg) =
                                (0_u64, 0_u64, false);
                            for &sidx in members {
                                match gt_buf.get(sidx).copied().unwrap_or(3) {
                                    0 => {
                                        called_copies += 2;
                                        if matches!(config.zygosity, Some(StatsZygosity::HomRef)) {
                                            g_zyg = true;
                                        }
                                    }
                                    1 => {
                                        alt_copies += 1;
                                        called_copies += 2;
                                        if matches!(
                                            config.zygosity,
                                            Some(StatsZygosity::Het | StatsZygosity::Carrier)
                                        ) {
                                            g_zyg = true;
                                        }
                                    }
                                    2 => {
                                        alt_copies += 2;
                                        called_copies += 2;
                                        if matches!(
                                            config.zygosity,
                                            Some(StatsZygosity::HomAlt | StatsZygosity::Carrier)
                                        ) {
                                            g_zyg = true;
                                        }
                                    }
                                    _ => {}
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
                            tally_per_sample(&mut acc, config.zygosity, meta, &gt_buf, ac);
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
        let total_sites = total.cohort.records;
        index
            .subjects
            .iter()
            .enumerate()
            .map(|(i, &subject)| {
                let n_missing = total.sample_missing.get(i).copied().unwrap_or(0);
                let n_hom_ref = total.sample_hom_ref.get(i).copied().unwrap_or(0);
                let n_het = total.sample_het.get(i).copied().unwrap_or(0);
                let n_hom_alt = total.sample_hom_alt.get(i).copied().unwrap_or(0);
                let n_called = n_hom_ref.saturating_add(n_het).saturating_add(n_hom_alt);
                let call_rate = if total_sites > 0 {
                    f64_u64(n_called) / f64_u64(total_sites)
                } else {
                    0.0
                };
                let transitions = total.sample_ts.get(i).copied().unwrap_or(0);
                let transversions = total.sample_tv.get(i).copied().unwrap_or(0);
                StatsSampleRow {
                    subject,
                    n_sites: total_sites,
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

fn tally_per_sample(
    acc: &mut WindowAcc,
    zygosity: Option<StatsZygosity>,
    meta: &StatsSiteInput,
    gt_buf: &[u8],
    ac: u64,
) {
    let is_sing = ac == 1;
    let is_doub = ac == 2;
    for (sidx, &g) in gt_buf.iter().enumerate() {
        let counts_as_alt = match zygosity {
            None | Some(StatsZygosity::Carrier) => g == 1 || g == 2,
            Some(StatsZygosity::Het) => g == 1,
            Some(StatsZygosity::HomAlt) => g == 2,
            Some(StatsZygosity::HomRef) => false,
        };
        match g {
            0 => inc_at(&mut acc.sample_hom_ref, sidx),
            1 => inc_at(&mut acc.sample_het, sidx),
            2 => inc_at(&mut acc.sample_hom_alt, sidx),
            _ => inc_at(&mut acc.sample_missing, sidx),
        }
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

fn passes_freq_filters(config: &StatsCountConfig, ac: u64, an: u64) -> bool {
    if let Some(min_an) = config.min_an
        && an < min_an
    {
        return false;
    }
    if let Some(min_ac) = config.min_ac
        && ac < min_ac
    {
        return false;
    }
    if let Some(max_ac) = config.max_ac
        && ac > max_ac
    {
        return false;
    }
    if config.singleton && ac != 1 {
        return false;
    }
    if config.doubleton && ac != 2 {
        return false;
    }
    let af = if an > 0 {
        f64_u64(ac) / f64_u64(an)
    } else {
        0.0
    };
    if let Some(min_af) = config.min_af
        && (an == 0 || af < min_af)
    {
        return false;
    }
    if let Some(max_af) = config.max_af
        && (an == 0 || af > max_af)
    {
        return false;
    }
    true
}

fn inc_at(v: &mut [u64], idx: usize) {
    if let Some(slot) = v.get_mut(idx) {
        *slot = slot.saturating_add(1);
    }
}

fn fill_stats_gt(site: &SiteGenotypes, gt_buf: &mut [u8]) {
    gt_buf.fill(0);
    for &(idx, dosage) in &site.carriers {
        if let Some(slot) = gt_buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
            *slot = if dosage >= 2 { 2 } else { 1 };
        }
    }
    for (plane_idx, plane) in site.planes.iter().enumerate() {
        let code = if plane_idx == 0 { 1_u8 } else { 2_u8 };
        for (word_idx, &word) in plane.iter().enumerate() {
            let mut w = word;
            let base = word_idx.saturating_mul(64);
            while w != 0 {
                let bit = usize::try_from(w.trailing_zeros()).unwrap_or(0);
                if let Some(slot) = gt_buf.get_mut(base.saturating_add(bit)) {
                    *slot = code;
                }
                w &= w - 1;
            }
        }
    }
    for list in [&site.missing, &site.absent, &site.star] {
        for &idx in list {
            if let Some(slot) = gt_buf.get_mut(usize::try_from(idx).unwrap_or(usize::MAX)) {
                *slot = 3;
            }
        }
    }
}
