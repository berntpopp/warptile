//! Single-pass cohort and site quality-control engine (`warptile qc`, Issue #28).
//!
//! Computes sample call rate, `F_MISS`, `Ti/Tv`, `Het/Hom`, singletons, autosomal inbreeding
//! `F_het`, non-PAR `chrX`/`chrY` sex-check summary, inline `F_ROH`, exact jointly-called
//! KING-robust kinship summary, per-site `GENO` & exact Wigginton HWE mid-p, and optional trio
//! Mendelian error rates in one streaming pass over `.wtl` Super-Tiles with per-window base loading.

#[path = "analytics_qc_scan.rs"]
mod scan;
#[path = "analytics_qc_types.rs"]
mod types;

use std::collections::HashMap;

use scan::{BufferedAllele, QcScanState, SampleAcc, not_hom_ref, u64_usize};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::facts::allele_linear_locus;
use warptile_catalog::query_window::RegionRequest;
use warptile_core::{
    AlleleUid, ContigPloidyKind, CoreError, GlobalSubjectId, PrecedenceOrder, SexKaryotype,
    VariantClass, WindowId,
};

use crate::AnalyticsEngine as _;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use crate::analytics_stats_count::types::{
    GT_ABSENT, GT_DOSAGE_MASK, GT_HAPLOID, GT_MISSING, GT_STAR, WindowStarTwoCache,
    fill_site_gt_states, subject_ac_an,
};
use types::{KinshipAcc, f64_u64};
pub use types::{
    QcAlleleBases, QcGroupSummary, QcOptions, QcReport, QcSampleMetrics, QcSiteMetrics, QcTrio,
    QcTrioMetrics, classify_ts_tv, exact_hwe_mid_p, fisher_exact_2x2,
};

/// Maximum sample count for the inline KING kinship accumulator (~140 MiB, and ~100 MiB for the
/// genotypes that wait to be counted).
pub const MAX_INLINE_KINSHIP_SAMPLES: usize = 4_096;

/// Returns `true` if `(child, father, mother)` diploid genotypes (`0`, `1`, `2`) violate
/// autosomal Mendelian inheritance.
#[must_use]
pub const fn is_mendel_error(child: u8, father: u8, mother: u8) -> bool {
    match (father, mother) {
        (0, 0) => child != 0,
        (2, 2) => child != 2,
        (0, 2) | (2, 0) => child != 1,
        (0, 1) | (1, 0) => child == 2,
        (1, 2) | (2, 1) => child == 0,
        _ => false,
    }
}

/// Runs single-pass sample, site, sex-check, inline ROH, kinship, and trio QC over `engine`,
/// streaming allele `Ti/Tv` base classifications one window at a time via `bases_for_window`.
///
/// # Errors
/// Returns [`CoreError`] on storage, decoding, or subject-index errors.
#[expect(
    clippy::too_many_lines,
    reason = "single-pass scan with per-window base loading, multiallelic grouping, and final summary"
)]
pub(crate) fn run_single_pass_qc(
    engine: &WarptileEngine,
    options: &QcOptions,
    bases_for_window: &mut dyn FnMut(
        WindowId,
    ) -> Result<HashMap<AlleleUid, Option<bool>>, CoreError>,
) -> Result<QcReport, CoreError> {
    let n = options.subjects.len();
    if n == 0 {
        return Ok(QcReport::default());
    }
    let mut index = SubjectIndex::new(options.subjects.clone())?;
    if let Some(depth) = &options.depth_filter {
        index.require_depth(depth.clone());
    }
    let kinship = (options.compute_kinship && (2..=MAX_INLINE_KINSHIP_SAMPLES).contains(&n))
        .then(|| KinshipAcc::new(n));
    let no_y_mask: Vec<bool> = index
        .subjects
        .iter()
        .map(|&s| {
            matches!(
                engine.subject_karyotype(s),
                Ok(SexKaryotype::XX | SexKaryotype::XO)
            )
        })
        .collect();
    let is_female_x: Vec<bool> = index
        .subjects
        .iter()
        .map(|&s| {
            matches!(
                engine.subject_karyotype(s),
                Ok(SexKaryotype::XX | SexKaryotype::Unknown)
            )
        })
        .collect();
    let mut scan = QcScanState {
        options,
        is_female_x,
        samples: (0..n).map(|_| SampleAcc::default()).collect(),
        sites_out: Vec::new(),
        kinship,
        trio_tested: vec![0_u64; options.trios.len()],
        trio_errors: vec![0_u64; options.trios.len()],
        total_sites: 0,
        autosomal_sites: 0,
        poly_sites: 0,
        poly_exp_hom: 0.0,
        auto_positions: Vec::new(),
        autosomal_covered_bp: 0,
        auto_last_contig: None,
        auto_last_pos: 0,
        x_sites: 0,
        y_sites: 0,
    };

    let mut gt_buf = vec![0_u8; n];
    let mut pos_group: Vec<BufferedAllele> = Vec::new();

    // Main pass uses stated karyotypes for accurate AC/AN/AF, female-only chrX HWE, and
    // male-vs-female chrY missingness (H-1, H-2). Sex-inference uses neutral karyotypes ONLY on
    // non-PAR chrX/chrY windows to avoid circularity from stated sex.
    let windows = engine.gwas_windows(GwasRegion::default());
    let mut sex_windows: Vec<(WindowId, ContigPloidyKind)> = Vec::new();
    let regular_ctx = engine.query_context();
    regular_ctx.ensure_hydrated()?;
    let par = regular_ctx.manifest.par.clone();

    for &window in &windows {
        if let Some(allowed) = &options.allowed_alleles
            && !allowed.contains_key(&window)
        {
            continue;
        }
        if let Some(windows) = &options.region_windows
            && !windows.contains(&window)
        {
            continue;
        }
        let kind = regular_ctx.manifest.contig_kind(window.contig);
        if kind == ContigPloidyKind::Autosome
            && let Some(prim) = &options.primary_autosomes
            && !prim.contains(&window.contig)
        {
            continue;
        }
        if matches!(kind, ContigPloidyKind::ChrX | ContigPloidyKind::ChrY) {
            sex_windows.push((window, kind));
        }
        let win_alleles = options
            .allowed_alleles
            .as_ref()
            .and_then(|map| map.get(&window));
        let win_ts_tv = bases_for_window(window)?;
        let request = RegionRequest {
            contig: window.contig,
            range: 0..u32::MAX,
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: options.modality,
            alleles: win_alleles,
        };
        let is_par_at = |pos: u32| match kind {
            ContigPloidyKind::ChrX => par.is_x_par(pos),
            ContigPloidyKind::ChrY => par.is_y_par(pos),
            _ => false,
        };
        let mut star_two_cache = WindowStarTwoCache::default();
        engine.leaving_tile_cache(window, || {
            for_each_site(
                regular_ctx,
                &index,
                window,
                &request,
                |site: &mut SiteGenotypes| {
                    let Some(uid) = site.uid else {
                        return Ok(());
                    };
                    let ref_len = allele_linear_locus(&uid).map_or(1, |(_, _, len)| len.max(1));
                    if let Some(intervals) = &options.region_intervals
                        && !intervals.covers_span(window.contig, site.pos, ref_len)
                    {
                        return Ok(());
                    }
                    if let Some(exclude) = &options.exclude_intervals
                        && exclude.covers_span(window.contig, site.pos, ref_len)
                    {
                        return Ok(());
                    }
                    if let Some(prev) = pos_group.first()
                        && prev.pos != site.pos
                    {
                        scan.flush_position_group(
                            window.contig,
                            kind,
                            is_par_at(prev.pos),
                            &pos_group,
                        );
                        pos_group.clear();
                    }
                    scan.total_sites = scan.total_sites.saturating_add(1);
                    fill_site_gt_states(site, &mut gt_buf);
                    if !site.star.is_empty() {
                        star_two_cache.resolve(
                            regular_ctx,
                            &index.subjects,
                            window,
                            &request,
                            uid,
                            &mut gt_buf,
                        )?;
                    }
                    if kind == ContigPloidyKind::ChrY && !par.is_y_par(site.pos) {
                        for (slot, &no_y) in gt_buf.iter_mut().zip(&no_y_mask) {
                            if no_y && (*slot & GT_MISSING) != 0 {
                                *slot |= GT_ABSENT;
                            }
                        }
                    }
                    let others = not_hom_ref(&gt_buf);
                    let (mut ac, mut an) = (0_u64, 2 * u64_usize(n.saturating_sub(others.len())));
                    for &(_, s) in &others {
                        let (alt_c, called_n) = subject_ac_an(s);
                        ac = ac.saturating_add(alt_c);
                        an = an.saturating_add(called_n);
                    }
                    let af = if an > 0 {
                        f64_u64(ac) / f64_u64(an)
                    } else {
                        0.0
                    };
                    pos_group.push(BufferedAllele {
                        pos: site.pos,
                        uid,
                        gt: gt_buf.clone(),
                        others,
                        ts_tv: win_ts_tv.get(&uid).copied().flatten(),
                        ac,
                        an,
                        af,
                    });
                    Ok(())
                },
            )
        })?;
        if let Some(first) = pos_group.first() {
            scan.flush_position_group(window.contig, kind, is_par_at(first.pos), &pos_group);
            pos_group.clear();
        }
    }

    // Neutral-karyotype sex-check counters ONLY over chrX/chrY windows (never alters AC/AN/HWE/F_MISS).
    if !sex_windows.is_empty() {
        engine.with_default_karyotypes(|neutral_ctx| {
            neutral_ctx.ensure_hydrated()?;
            for &(window, kind) in &sex_windows {
                let win_alleles = options
                    .allowed_alleles
                    .as_ref()
                    .and_then(|map| map.get(&window));
                let request = RegionRequest {
                    contig: window.contig,
                    range: 0..u32::MAX,
                    order: PrecedenceOrder::default_for_class(VariantClass::Snv),
                    only: options.modality,
                    alleles: win_alleles,
                };
                let mut pending_x: Option<(u32, Vec<u8>)> = None;
                let mut pending_x_multi = false;
                let mut last_y_pos: Option<u32> = None;
                let flush_x = |scan: &mut QcScanState<'_>,
                               pending: &mut Option<(u32, Vec<u8>)>,
                               is_multi: &mut bool| {
                    if let Some((_, ref x_gt)) = pending.take()
                        && !*is_multi
                    {
                        let (mut ac, mut an) = (0_u64, 0_u64);
                        for &s in x_gt {
                            let (alt_c, called_n) = subject_ac_an(s);
                            ac = ac.saturating_add(alt_c);
                            an = an.saturating_add(called_n);
                        }
                        if an > 1 && ac > 0 && ac < an {
                            let af = f64_u64(ac) / f64_u64(an);
                            let copies = f64_u64(an);
                            let exp_hom = 1.0 - 2.0 * af * (1.0 - af) * copies / (copies - 1.0);
                            scan.x_sites = scan.x_sites.saturating_add(1);
                            for (acc, &state) in scan.samples.iter_mut().zip(x_gt) {
                                if (state & (GT_ABSENT | GT_MISSING)) != 0 {
                                    continue;
                                }
                                acc.x_called = acc.x_called.saturating_add(1);
                                acc.x_exp_hom += exp_hom;
                                if (state & (GT_HAPLOID | GT_STAR)) == 0
                                    && (state & GT_DOSAGE_MASK) == 1
                                {
                                    acc.x_het = acc.x_het.saturating_add(1);
                                }
                            }
                        }
                    }
                    *is_multi = false;
                };
                engine.leaving_tile_cache(window, || {
                    for_each_site(
                        neutral_ctx,
                        &index,
                        window,
                        &request,
                        |site: &mut SiteGenotypes| {
                            let ref_len = site
                                .uid
                                .as_ref()
                                .and_then(allele_linear_locus)
                                .map_or(1, |(_, _, len)| len.max(1));
                            if let Some(intervals) = &options.region_intervals
                                && !intervals.covers_span(window.contig, site.pos, ref_len)
                            {
                                return Ok(());
                            }
                            if let Some(exclude) = &options.exclude_intervals
                                && exclude.covers_span(window.contig, site.pos, ref_len)
                            {
                                return Ok(());
                            }
                            match kind {
                                ContigPloidyKind::ChrX if !par.is_x_par(site.pos) => {
                                    if let Some((prev_pos, _)) = pending_x {
                                        if prev_pos == site.pos {
                                            pending_x_multi = true;
                                            return Ok(());
                                        }
                                        flush_x(&mut scan, &mut pending_x, &mut pending_x_multi);
                                    }
                                    fill_site_gt_states(site, &mut gt_buf);
                                    pending_x = Some((site.pos, gt_buf.clone()));
                                }
                                ContigPloidyKind::ChrY if !par.is_y_par(site.pos) => {
                                    if last_y_pos == Some(site.pos) {
                                        return Ok(());
                                    }
                                    last_y_pos = Some(site.pos);
                                    fill_site_gt_states(site, &mut gt_buf);
                                    scan.y_sites = scan.y_sites.saturating_add(1);
                                    for (acc, &state) in scan.samples.iter_mut().zip(&gt_buf) {
                                        if (state & (GT_ABSENT | GT_MISSING)) == 0 {
                                            acc.y_called = acc.y_called.saturating_add(1);
                                        }
                                    }
                                }
                                _ => {}
                            }
                            Ok(())
                        },
                    )
                })?;
                flush_x(&mut scan, &mut pending_x, &mut pending_x_multi);
            }
            Ok(())
        })?;
    }

    scan.finish();

    let (max_phis, rel_counts, kinship_pairs) = match scan.kinship {
        Some(k) => {
            let (phis, rels, pairs) = k.summarize(options.kinship_threshold);
            (phis, rels, Some(pairs))
        }
        None => (vec![None; n], vec![None; n], None),
    };

    let mut sample_rows = Vec::with_capacity(n);
    for (i, (&subject, acc)) in index.subjects.iter().zip(scan.samples).enumerate() {
        let n_sites = acc.n_called.saturating_add(acc.n_missing);
        let call_rate = if n_sites > 0 {
            f64_u64(acc.n_called) / f64_u64(n_sites)
        } else {
            0.0
        };
        let f_miss = if n_sites > 0 {
            f64_u64(acc.n_missing) / f64_u64(n_sites)
        } else {
            0.0
        };
        let ti_tv = (acc.n_tv > 0).then(|| f64_u64(acc.n_ts) / f64_u64(acc.n_tv));
        let het_hom_ratio =
            (acc.n_hom_alt > 0).then(|| f64_u64(acc.n_het) / f64_u64(acc.n_hom_alt));
        let inbreeding_f = {
            let denom = f64_u64(acc.f_het_called) - acc.f_het_exp_hom;
            (denom > 0.5).then(|| (f64_u64(acc.f_het_obs_hom) - acc.f_het_exp_hom) / denom)
        };
        let x_f = {
            let called_f = f64::from(acc.x_called);
            let hom_f = called_f - f64::from(acc.x_het);
            let denom = called_f - acc.x_exp_hom;
            (denom > 0.5).then(|| (hom_f - acc.x_exp_hom) / denom)
        };
        let inferred_sex = infer_sex_label(x_f, acc.x_called, acc.y_called, scan.y_sites);
        let f_roh = if scan.autosomal_covered_bp > 0 {
            (f64_u64(acc.roh.total_bp) / f64_u64(scan.autosomal_covered_bp)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        sample_rows.push(QcSampleMetrics {
            subject,
            n_sites,
            n_called: acc.n_called,
            n_missing: acc.n_missing,
            call_rate,
            f_miss,
            n_hom_ref: acc.n_hom_ref,
            n_het: acc.n_het,
            n_hom_alt: acc.n_hom_alt,
            n_ts: acc.n_ts,
            n_tv: acc.n_tv,
            ti_tv,
            het_hom_ratio,
            n_singletons: acc.n_singletons,
            inbreeding_f,
            x_called: acc.x_called,
            x_het: acc.x_het,
            x_f,
            y_called: acc.y_called,
            inferred_sex,
            roh_segments: acc.roh.segments,
            roh_total_bp: acc.roh.total_bp,
            f_roh,
            max_kinship: max_phis.get(i).copied().flatten(),
            n_relatives: rel_counts.get(i).copied().flatten(),
        });
    }

    let mut trio_rows = Vec::with_capacity(options.trios.len());
    for (idx, trio) in options.trios.iter().enumerate() {
        let tested = scan.trio_tested.get(idx).copied().unwrap_or(0);
        let errs = scan.trio_errors.get(idx).copied().unwrap_or(0);
        let rate = if tested > 0 {
            f64_u64(errs) / f64_u64(tested)
        } else {
            0.0
        };
        trio_rows.push(QcTrioMetrics {
            family_id: trio.family_id.clone(),
            child: subject_at(&index.subjects, trio.child_idx),
            father: subject_at(&index.subjects, trio.father_idx),
            mother: subject_at(&index.subjects, trio.mother_idx),
            tested_sites: tested,
            mendel_errors: errs,
            mendel_error_rate: rate,
        });
    }

    let groups = summarize_qc_groups(options, &sample_rows, &scan.sites_out);
    Ok(QcReport {
        samples: sample_rows,
        sites: scan.sites_out,
        trios: trio_rows,
        total_sites: scan.total_sites,
        autosomal_sites: scan.autosomal_sites,
        autosomal_covered_bp: scan.autosomal_covered_bp,
        x_sites: scan.x_sites,
        y_sites: scan.y_sites,
        kinship_pairs_above_threshold: kinship_pairs,
        groups,
    })
}

fn summarize_qc_groups(
    options: &QcOptions,
    samples: &[QcSampleMetrics],
    sites: &[QcSiteMetrics],
) -> Vec<QcGroupSummary> {
    let (Some(subject_groups), false) = (
        options.subject_groups.as_deref(),
        options.group_names.is_empty(),
    ) else {
        return Vec::new();
    };
    let sites_sig = sites
        .iter()
        .filter(|s| s.diff_miss_p.is_some_and(|p| p < 0.05))
        .count();
    let sites_sig = u64::try_from(sites_sig).unwrap_or(u64::MAX);
    options
        .group_names
        .iter()
        .enumerate()
        .map(|(gid, name)| {
            let mut n_samples = 0_u64;
            let (mut cr_sum, mut fm_sum) = (0.0_f64, 0.0_f64);
            let (mut tt_sum, mut tt_n) = (0.0_f64, 0_u64);
            let (mut hh_sum, mut hh_n) = (0.0_f64, 0_u64);
            for (row, &g) in samples.iter().zip(subject_groups) {
                if g.and_then(|v| usize::try_from(v).ok()) != Some(gid) {
                    continue;
                }
                n_samples = n_samples.saturating_add(1);
                cr_sum += row.call_rate;
                fm_sum += row.f_miss;
                if let Some(tt) = row.ti_tv {
                    tt_sum += tt;
                    tt_n = tt_n.saturating_add(1);
                }
                if let Some(hh) = row.het_hom_ratio {
                    hh_sum += hh;
                    hh_n = hh_n.saturating_add(1);
                }
            }
            let denom = f64_u64(n_samples).max(1.0);
            QcGroupSummary {
                group: name.clone(),
                n_samples,
                mean_call_rate: if n_samples > 0 { cr_sum / denom } else { 0.0 },
                mean_f_miss: if n_samples > 0 { fm_sum / denom } else { 0.0 },
                mean_ti_tv: (tt_n > 0).then(|| tt_sum / f64_u64(tt_n)),
                mean_het_hom: (hh_n > 0).then(|| hh_sum / f64_u64(hh_n)),
                sites_diff_miss_p_lt_005: sites_sig,
            }
        })
        .collect()
}

fn subject_at(subjects: &[GlobalSubjectId], idx: u32) -> GlobalSubjectId {
    subjects
        .get(usize::try_from(idx).unwrap_or(usize::MAX))
        .copied()
        .unwrap_or(GlobalSubjectId(0))
}

fn infer_sex_label(x_f: Option<f64>, x_called: u32, y_called: u32, y_sites: u32) -> String {
    let y_rate = if y_sites > 0 {
        f64::from(y_called) / f64::from(y_sites)
    } else {
        0.0
    };
    if let Some(f) = x_f
        && x_called >= 5
    {
        if f >= 0.7 && (y_sites == 0 || y_rate >= 0.1) {
            return "XY".to_owned();
        }
        if f <= 0.3 && (y_sites == 0 || y_rate < 0.2) {
            return "XX".to_owned();
        }
    }
    if y_sites >= 5 {
        if y_rate >= 0.5 {
            return "XY".to_owned();
        }
        if y_rate <= 0.05 {
            return "XX".to_owned();
        }
    }
    "unclear".to_owned()
}

#[cfg(test)]
#[path = "analytics_qc_tests.rs"]
mod tests;
