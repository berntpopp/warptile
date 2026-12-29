//! Single-pass cohort, sample, site, sex-check, inline `F_ROH`, kinship, and trio Mendelian QC
//! engine (`warptile qc`, Issue #28).

#[path = "analytics_qc_types.rs"]
mod types;

use std::collections::BTreeMap;

use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::query_window::RegionRequest;
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, PrecedenceOrder,
    VariantClass,
};

use crate::AnalyticsEngine as _;
use crate::analytics::usize_to_f64;
use crate::analytics_gwas::GwasRegion;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};

use types::{KinshipAcc, RohTracker, f64_u64};
pub use types::{
    QcAlleleBases, QcOptions, QcReport, QcSampleMetrics, QcSiteMetrics, QcTrio, QcTrioMetrics,
    classify_ts_tv, exact_hwe_mid_p,
};

/// Maximum cohort size for inline dense pairwise kinship accumulation in single-pass QC.
const MAX_INLINE_KINSHIP_SAMPLES: usize = 4_096;

#[derive(Debug, Default, Clone)]
struct SampleAcc {
    n_missing: u64,
    n_het: u64,
    n_hom_alt: u64,
    n_ts: u64,
    n_tv: u64,
    n_singletons: u64,
    f_het_called: u64,
    f_het_obs_hom: u64,
    f_het_exp_hom: f64,
    x_missing: u32,
    x_het: u32,
    x_exp_hom_miss: f64,
    y_missing: u32,
    roh: RohTracker,
}

const fn is_mendel_error(child: u8, father: u8, mother: u8) -> bool {
    match (father, mother) {
        (0, 0) => child != 0,
        (2, 2) => child != 2,
        (0, 2) | (2, 0) => child != 1,
        (0, 1) | (1, 0) => child == 2,
        (1, 2) | (2, 1) => child == 0,
        _ => false,
    }
}

/// Executes a single streaming pass over `.wtl` Super-Tiles computing sample, site, sex-check,
/// inline `F_ROH`, optional KING kinship, and optional trio Mendelian QC.
///
/// # Errors
/// Returns [`CoreError`] on storage, decoding, or subject-index errors.
#[expect(
    clippy::too_many_lines,
    reason = "single-pass QC scan coordinates autosomal, sex, ROH, kinship, and trio accumulators"
)]
pub(crate) fn run_single_pass_qc(
    engine: &WarptileEngine,
    options: &QcOptions,
    allele_bases: &BTreeMap<AlleleUid, QcAlleleBases>,
) -> Result<QcReport, CoreError> {
    let index = SubjectIndex::new(options.subjects.clone())?;
    let n = index.subjects.len();
    if n == 0 {
        return Ok(QcReport::default());
    }

    let mut samples = vec![SampleAcc::default(); n];
    let mut sites_out = Vec::new();
    let mut trio_tested = vec![0_u64; options.trios.len()];
    let mut trio_errors = vec![0_u64; options.trios.len()];
    let mut kinship = (options.compute_kinship && (2..=MAX_INLINE_KINSHIP_SAMPLES).contains(&n))
        .then(|| KinshipAcc::new(n));
    let mut gt_buf = vec![0_u8; n];

    let mut total_sites = 0_u64;
    let mut autosomal_sites = 0_u64;
    let mut autosomal_covered_bp = 0_u64;
    let mut auto_last_contig: Option<ContigId> = None;
    let mut auto_last_pos = 0_u32;
    let mut x_sites = 0_u32;
    let mut x_total_exp_hom = 0.0_f64;
    let mut y_sites = 0_u32;

    engine.with_default_karyotypes(|ctx| {
        ctx.ensure_hydrated()?;
        let windows = engine.gwas_windows(GwasRegion::default());
        let par = ctx.manifest.par.clone();

        for window in windows {
            if let Some(allowed) = &options.allowed_alleles
                && !allowed.contains_key(&window)
            {
                continue;
            }
            let kind = ctx.manifest.contig_kind(window.contig);
            if kind == ContigPloidyKind::Autosome
                && let Some(prim) = &options.primary_autosomes
                && !prim.contains(&window.contig)
            {
                continue;
            }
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
            engine.leaving_tile_cache(window, || {
                for_each_site(ctx, &index, window, &request, |site: &mut SiteGenotypes| {
                    let Some(uid) = site.uid else {
                        return Ok(());
                    };
                    total_sites = total_sites.saturating_add(1);
                    fill_gt_buffer(site, &mut gt_buf);

                    let (mut n_hom_ref, mut n_het, mut n_hom_alt, mut n_miss) =
                        (0_u64, 0_u64, 0_u64, 0_u64);
                    for &g in &gt_buf {
                        match g {
                            0 => n_hom_ref += 1,
                            1 => n_het += 1,
                            2 => n_hom_alt += 1,
                            _ => n_miss += 1,
                        }
                    }
                    let n_called = n_hom_ref + n_het + n_hom_alt;
                    let ac = n_het + 2 * n_hom_alt;
                    let an = 2 * n_called;
                    let af = if an > 0 {
                        f64_u64(ac) / f64_u64(an)
                    } else {
                        0.0
                    };

                    if options.collect_sites {
                        let hwe_mid_p = exact_hwe_mid_p(n_hom_ref, n_het, n_hom_alt);
                        let site_f = if n_called > 0 && af > 0.0 && af < 1.0 {
                            let obs_het_rate = f64_u64(n_het) / f64_u64(n_called);
                            let exp_het_rate = 2.0 * af * (1.0 - af);
                            Some(1.0 - obs_het_rate / exp_het_rate)
                        } else {
                            None
                        };
                        sites_out.push(QcSiteMetrics {
                            contig: window.contig,
                            pos_0based: site.pos,
                            allele_uid: uid,
                            ac,
                            an,
                            af,
                            n_called,
                            n_missing: n_miss,
                            call_rate: f64_u64(n_called) / usize_to_f64(n),
                            geno_miss: f64_u64(n_miss) / usize_to_f64(n),
                            n_hom_ref,
                            n_het,
                            n_hom_alt,
                            hwe_mid_p,
                            inbreeding_f: site_f,
                        });
                    }

                    let ts_tv = allele_bases
                        .get(&uid)
                        .and_then(|b| classify_ts_tv(&b.ref_bases, &b.alt_bases));
                    let is_singleton = ac == 1;

                    match kind {
                        ContigPloidyKind::Autosome => {
                            autosomal_sites = autosomal_sites.saturating_add(1);
                            if auto_last_contig == Some(window.contig) {
                                let gap = site.pos.saturating_sub(auto_last_pos);
                                if gap <= options.roh_max_gap_bp {
                                    autosomal_covered_bp =
                                        autosomal_covered_bp.saturating_add(u64::from(gap));
                                }
                            }
                            auto_last_contig = Some(window.contig);
                            auto_last_pos = site.pos;

                            let poly_exp_hom = if an > 1 && af > 0.0 && af < 1.0 {
                                let copies = f64_u64(an);
                                Some(1.0 - 2.0 * af * (1.0 - af) * copies / (copies - 1.0))
                            } else {
                                None
                            };

                            for (acc, &g) in samples.iter_mut().zip(&gt_buf) {
                                accumulate_autosome_sample(
                                    acc,
                                    g,
                                    ts_tv,
                                    is_singleton,
                                    poly_exp_hom,
                                    window.contig,
                                    site.pos,
                                    options,
                                );
                            }

                            if let Some(kin) = kinship.as_mut()
                                && ts_tv.is_some()
                                && af > 0.0
                                && af < 1.0
                            {
                                kin.add_site(&gt_buf);
                            }

                            for (t_idx, trio) in options.trios.iter().enumerate() {
                                let cg = gt_at(&gt_buf, trio.child_idx);
                                let fg = gt_at(&gt_buf, trio.father_idx);
                                let mg = gt_at(&gt_buf, trio.mother_idx);
                                if cg < 3 && fg < 3 && mg < 3 {
                                    if let Some(slot) = trio_tested.get_mut(t_idx) {
                                        *slot = slot.saturating_add(1);
                                    }
                                    if is_mendel_error(cg, fg, mg)
                                        && let Some(slot) = trio_errors.get_mut(t_idx)
                                    {
                                        *slot = slot.saturating_add(1);
                                    }
                                }
                            }
                        }
                        ContigPloidyKind::ChrX if !par.is_x_par(site.pos) => {
                            let mut is_hap = vec![false; n];
                            for &hidx in &site.haploid {
                                if let Some(slot) =
                                    is_hap.get_mut(usize::try_from(hidx).unwrap_or(usize::MAX))
                                {
                                    *slot = true;
                                }
                            }
                            let (mut x_copies, mut x_alt) = (0_u64, 0_u64);
                            for (sidx, &g) in gt_buf.iter().enumerate() {
                                if g == 3 {
                                    continue;
                                }
                                let hap = is_hap.get(sidx).copied().unwrap_or(false);
                                x_copies += if hap { 1 } else { 2 };
                                x_alt += match (g, hap) {
                                    (1 | 2, true) | (1, false) => 1,
                                    (2, false) => 2,
                                    _ => 0,
                                };
                            }
                            let x_af = if x_copies > 0 {
                                f64_u64(x_alt) / f64_u64(x_copies)
                            } else {
                                0.0
                            };
                            if x_copies > 1 && x_af > 0.0 && x_af < 1.0 {
                                let copies = f64_u64(x_copies);
                                let exp_hom =
                                    1.0 - 2.0 * x_af * (1.0 - x_af) * copies / (copies - 1.0);
                                x_sites = x_sites.saturating_add(1);
                                x_total_exp_hom += exp_hom;
                                for (sidx, (acc, &g)) in samples.iter_mut().zip(&gt_buf).enumerate()
                                {
                                    let hap = is_hap.get(sidx).copied().unwrap_or(false);
                                    if g == 3 {
                                        acc.x_missing = acc.x_missing.saturating_add(1);
                                        acc.x_exp_hom_miss += exp_hom;
                                    } else if g == 1 && !hap {
                                        acc.x_het = acc.x_het.saturating_add(1);
                                    }
                                }
                            }
                            for (acc, &g) in samples.iter_mut().zip(&gt_buf) {
                                accumulate_general_sample(acc, g, ts_tv, is_singleton);
                            }
                        }
                        ContigPloidyKind::ChrY if !par.is_y_par(site.pos) => {
                            y_sites = y_sites.saturating_add(1);
                            for (acc, &g) in samples.iter_mut().zip(&gt_buf) {
                                if g == 3 {
                                    acc.y_missing = acc.y_missing.saturating_add(1);
                                }
                                accumulate_general_sample(acc, g, ts_tv, is_singleton);
                            }
                        }
                        _ => {
                            for (acc, &g) in samples.iter_mut().zip(&gt_buf) {
                                accumulate_general_sample(acc, g, ts_tv, is_singleton);
                            }
                        }
                    }
                    Ok(())
                })
            })?;
        }
        Ok(())
    })?;

    for acc in &mut samples {
        acc.roh.close(options.roh_min_bp, options.roh_min_sites);
    }

    let (max_phis, rel_counts, kinship_pairs) = kinship.map_or_else(
        || (vec![None; n], vec![0_u32; n], 0_u64),
        |k| k.summarize(options.kinship_threshold),
    );

    let mut sample_rows = Vec::with_capacity(n);
    for (i, (&subject, acc)) in index.subjects.iter().zip(samples).enumerate() {
        let n_called = total_sites.saturating_sub(acc.n_missing);
        let n_hom_ref = n_called
            .saturating_sub(acc.n_het)
            .saturating_sub(acc.n_hom_alt);
        let call_rate = if total_sites > 0 {
            f64_u64(n_called) / f64_u64(total_sites)
        } else {
            0.0
        };
        let f_miss = if total_sites > 0 {
            f64_u64(acc.n_missing) / f64_u64(total_sites)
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
        let x_called = x_sites.saturating_sub(acc.x_missing);
        let x_exp_hom = x_total_exp_hom - acc.x_exp_hom_miss;
        let x_f = {
            let called_f = f64::from(x_called);
            let hom_f = called_f - f64::from(acc.x_het);
            let denom = called_f - x_exp_hom;
            (denom > 0.5).then(|| (hom_f - x_exp_hom) / denom)
        };
        let y_called = y_sites.saturating_sub(acc.y_missing);
        let inferred_sex = infer_sex_label(x_f, x_called, y_called, y_sites);
        let f_roh = if autosomal_covered_bp > 0 {
            (f64_u64(acc.roh.total_bp) / f64_u64(autosomal_covered_bp)).clamp(0.0, 1.0)
        } else {
            0.0
        };
        sample_rows.push(QcSampleMetrics {
            subject,
            n_sites: total_sites,
            n_called,
            n_missing: acc.n_missing,
            call_rate,
            f_miss,
            n_hom_ref,
            n_het: acc.n_het,
            n_hom_alt: acc.n_hom_alt,
            n_ts: acc.n_ts,
            n_tv: acc.n_tv,
            ti_tv,
            het_hom_ratio,
            n_singletons: acc.n_singletons,
            inbreeding_f,
            x_called,
            x_het: acc.x_het,
            x_f,
            y_called,
            inferred_sex,
            roh_segments: acc.roh.segments,
            roh_total_bp: acc.roh.total_bp,
            f_roh,
            max_kinship: max_phis.get(i).copied().flatten(),
            n_relatives: rel_counts.get(i).copied().unwrap_or(0),
        });
    }

    let mut trio_rows = Vec::with_capacity(options.trios.len());
    for (idx, trio) in options.trios.iter().enumerate() {
        let tested = trio_tested.get(idx).copied().unwrap_or(0);
        let errs = trio_errors.get(idx).copied().unwrap_or(0);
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

    Ok(QcReport {
        samples: sample_rows,
        sites: sites_out,
        trios: trio_rows,
        total_sites,
        autosomal_sites,
        autosomal_covered_bp,
        x_sites,
        y_sites,
        kinship_pairs_above_threshold: kinship_pairs,
    })
}

fn gt_at(gt_buf: &[u8], idx: u32) -> u8 {
    gt_buf
        .get(usize::try_from(idx).unwrap_or(usize::MAX))
        .copied()
        .unwrap_or(3)
}

fn subject_at(subjects: &[GlobalSubjectId], idx: u32) -> GlobalSubjectId {
    subjects
        .get(usize::try_from(idx).unwrap_or(usize::MAX))
        .copied()
        .unwrap_or(GlobalSubjectId(0))
}

#[expect(
    clippy::too_many_arguments,
    reason = "tight per-sample autosomal QC update helper"
)]
fn accumulate_autosome_sample(
    acc: &mut SampleAcc,
    gt: u8,
    ts_tv: Option<bool>,
    is_singleton: bool,
    poly_exp_hom: Option<f64>,
    contig: ContigId,
    pos: u32,
    options: &QcOptions,
) {
    match gt {
        0 => {
            if let Some(eh) = poly_exp_hom {
                acc.f_het_called += 1;
                acc.f_het_obs_hom += 1;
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
        1 => {
            accumulate_general_sample(acc, 1, ts_tv, is_singleton);
            if let Some(eh) = poly_exp_hom {
                acc.f_het_called += 1;
                acc.f_het_exp_hom += eh;
            }
            acc.roh.close(options.roh_min_bp, options.roh_min_sites);
        }
        2 => {
            accumulate_general_sample(acc, 2, ts_tv, is_singleton);
            if let Some(eh) = poly_exp_hom {
                acc.f_het_called += 1;
                acc.f_het_obs_hom += 1;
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
            acc.n_missing += 1;
        }
    }
}

fn accumulate_general_sample(acc: &mut SampleAcc, gt: u8, ts_tv: Option<bool>, is_singleton: bool) {
    match gt {
        0 => {}
        1 | 2 => {
            if gt == 1 {
                acc.n_het += 1;
            } else {
                acc.n_hom_alt += 1;
            }
            if let Some(is_ts) = ts_tv {
                if is_ts {
                    acc.n_ts += 1;
                } else {
                    acc.n_tv += 1;
                }
            }
            if is_singleton {
                acc.n_singletons += 1;
            }
        }
        _ => {
            acc.n_missing += 1;
        }
    }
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

fn fill_gt_buffer(site: &SiteGenotypes, gt_buf: &mut [u8]) {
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
