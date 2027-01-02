//! Specialised `warptile gwas` runners: HC3 `GxE` interaction (`--interaction`) and `SPACox`
//! survival analysis (`--survival-time` / `--survival-event`), with strict flag validation and
//! chunked streaming output (`#35 BLOCKER 3 & A-H5`).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::Write;
use std::path::Path;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use rayon::prelude::*;
use serde_json::json;
use warptile_analytics::{CoxNullModel, GwasRegion, SurvivalPlan};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, ModalitySlot};
use warptile_io::encode_uid_hex;

use super::{finish, write_error};
use crate::args_analytics::{GeneticModelArg, GwasArgs, GwasFormatArg};
use crate::output::TableFile;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;
use crate::summary_tsv::push_value;
use crate::traits::{Traits, code_event_column};

fn validate_special_gwas_flags<'a>(
    args: &'a GwasArgs,
    mode: &str,
    has_dosages: bool,
    is_survival: bool,
) -> Result<&'a Path, CoreError> {
    if args.traits.related.is_some() {
        return Err(CoreError::Codec(format!(
            "--related is not supported with {mode}"
        )));
    }
    if args.loco.loco {
        return Err(CoreError::Codec(format!(
            "--loco is not supported with {mode}"
        )));
    }
    if !args.condition.is_empty() {
        return Err(CoreError::Codec(format!(
            "--condition is not supported with {mode}"
        )));
    }
    if args.model != GeneticModelArg::Additive {
        return Err(CoreError::Codec(format!(
            "--model is not supported with {mode}"
        )));
    }
    if args.format != GwasFormatArg::Tsv {
        return Err(CoreError::Codec(format!(
            "--format gwas-ssf is not supported with {mode}"
        )));
    }
    if args.traits.min_depth.is_some() {
        return Err(CoreError::Codec(format!(
            "--min-depth is not supported with {mode}"
        )));
    }
    if has_dosages && !args.hard_calls {
        return Err(CoreError::Codec(format!(
            "imputed dosages are not supported with {mode}; pass --hard-calls to test hard calls"
        )));
    }
    if is_survival && args.traits.rank_normalize {
        return Err(CoreError::Codec(
            "--rank-normalize is not supported with --survival-time / --survival-event".to_owned(),
        ));
    }
    args.out
        .as_deref()
        .ok_or_else(|| CoreError::Codec(format!("{mode} requires --out <FILE>")))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn maybe_run_special_gwas(
    args: &GwasArgs,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    traits: &Traits,
    region: GwasRegion,
    selected: Option<&SelectedAlleles>,
    modality: Option<ModalitySlot>,
    has_dosages: bool,
    started: Instant,
) -> Option<Result<serde_json::Value, CoreError>> {
    if let Some(env_name) = args.interaction.as_deref() {
        let out_path = match validate_special_gwas_flags(args, "--interaction", has_dosages, false)
        {
            Ok(p) => p,
            Err(e) => return Some(Err(e)),
        };
        return Some(run_gwas_interaction(
            out_path,
            env_name,
            engine,
            meta,
            traits,
            region,
            selected,
            modality,
            args.max_p,
            args.no_allele_uid,
            started,
        ));
    }
    if let (Some(t_col), Some(e_col)) = (
        args.survival_time.as_deref(),
        args.survival_event.as_deref(),
    ) {
        let out_path = match validate_special_gwas_flags(args, "--survival-time", has_dosages, true)
        {
            Ok(p) => p,
            Err(e) => return Some(Err(e)),
        };
        return Some(run_gwas_survival(
            out_path,
            (t_col, e_col),
            engine,
            meta,
            traits,
            region,
            selected,
            modality,
            args.max_p,
            args.no_allele_uid,
            started,
        ));
    }
    None
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn run_gwas_interaction(
    out_path: &Path,
    env_name: &str,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    traits: &Traits,
    region: GwasRegion,
    selected: Option<&SelectedAlleles>,
    modality: Option<ModalitySlot>,
    max_p: Option<f64>,
    no_allele_uid: bool,
    started: Instant,
) -> Result<serde_json::Value, CoreError> {
    let covs = traits.covariates.as_ref().ok_or_else(|| {
        CoreError::Codec(format!(
            "--interaction {env_name:?} requires --covariates or --covar-names containing {env_name:?}"
        ))
    })?;
    let env_idx = covs
        .names
        .iter()
        .position(|n| n == env_name)
        .ok_or_else(|| {
            CoreError::NotFound(format!(
                "interaction covariate {env_name:?} (available: {})",
                covs.names.join(", ")
            ))
        })?;
    let env_col = covs
        .columns
        .get(env_idx)
        .ok_or_else(|| CoreError::NotFound(env_name.to_owned()))?;
    let plan = engine.interaction_plan(&traits.columns, Some(covs), env_col, modality)?;
    meta.region_sites()?;
    let labels = meta.window_alleles()?;
    let mut file = TableFile::create(out_path)?;
    let uid_header = if no_allele_uid { "" } else { "ALLELE_UID\t" };
    writeln!(
        file,
        "CHROM\tPOS\tREF\tALT\t{uid_header}TRAIT\tN\tAC\tBETA_G\tSE_G\tBETA_GXE\tSE_GXE\tZ_GXE\tP_GXE"
    )
    .map_err(|e| write_error(out_path, &e))?;
    let windows: Vec<_> = match selected {
        Some(s) => engine
            .gwas_windows(region)
            .into_iter()
            .filter(|w| s.in_window(*w).is_some_and(|a| !a.is_empty()))
            .collect(),
        None => engine.gwas_windows(region),
    };
    let mut sites_count = 0_usize;
    let mut lines_written = 0_usize;
    for chunk in windows.chunks(16) {
        let batch: Vec<(String, usize, usize)> = chunk
            .par_iter()
            .map(|&window| {
                let alleles = match selected {
                    Some(s) => match s.in_window(window) {
                        Some(a) if !a.is_empty() => Some(a),
                        _ => return Ok((String::new(), 0, 0)),
                    },
                    None => None,
                };
                let sites = engine.gwas_interaction_window(&plan, region, window, alleles)?;
                let chrom = meta.contigs.name_or_fallback(window.contig);
                let by_uid = window_ref_alt(&labels, window)?;
                let mut buf = String::new();
                let mut written = 0_usize;
                for site in &sites {
                    let (ref_a, alt_a) = by_uid
                        .get(&site.allele_uid)
                        .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
                    let uid = uid_cell(&site.allele_uid, no_allele_uid);
                    let pos = u64::from(site.pos_0based).saturating_add(1);
                    for (t_idx, (name, res)) in traits.names.iter().zip(&site.traits).enumerate() {
                        if let Some(limit) = max_p
                            && !res.is_some_and(|r| r.p_gxe.is_finite() && r.p_gxe <= limit)
                        {
                            continue;
                        }
                        let (t_n, t_ac) = site
                            .trait_counts
                            .get(t_idx)
                            .copied()
                            .unwrap_or((site.n, site.ac));
                        let _ = write!(
                            buf,
                            "{chrom}\t{pos}\t{ref_a}\t{alt_a}\t{uid}{name}\t{t_n}\t{t_ac}"
                        );
                        match res {
                            Some(r) => {
                                for value in [r.beta_g, r.se_g, r.beta_gxe, r.se_gxe] {
                                    push_value(&mut buf, Some(value), false);
                                }
                                let _ = writeln!(buf, "\t{:.6}\t{:.6e}", r.z_gxe, r.p_gxe);
                            }
                            None => buf.push_str("\tNA\tNA\tNA\tNA\tNA\tNA\n"),
                        }
                        written = written.saturating_add(1);
                    }
                }
                Ok((buf, sites.len(), written))
            })
            .collect::<Result<_, CoreError>>()?;
        for (buf, count, written) in batch {
            sites_count = sites_count.saturating_add(count);
            lines_written = lines_written.saturating_add(written);
            file.write_all(buf.as_bytes())
                .map_err(|e| write_error(out_path, &e))?;
        }
    }
    file.commit()?;
    let mut result = json!({
        "model": "interaction_hc3",
        "interaction": env_name,
        "sites": sites_count,
        "out": out_path.display().to_string(),
    });
    if let Some(limit) = max_p {
        super::set(&mut result, "max_p", json!(limit));
        super::set(&mut result, "lines_written", json!(lines_written));
    }
    Ok(finish(result, started, engine.range_fetch_stats()))
}

/// The cell of an allele with the tab behind it, or nothing with `--no-allele-uid`.
fn uid_cell(uid: &AlleleUid, no_allele_uid: bool) -> String {
    if no_allele_uid {
        String::new()
    } else {
        encode_uid_hex(uid) + "\t"
    }
}

fn window_ref_alt(
    labels: &crate::store_meta::WindowAlleles<'_>,
    window: warptile_core::WindowId,
) -> Result<BTreeMap<AlleleUid, (String, String)>, CoreError> {
    let block = labels.labels_of(window)?;
    Ok(block
        .sites()?
        .into_iter()
        .map(|s| {
            (
                s.allele_uid,
                (
                    String::from_utf8_lossy(&s.ref_bases).into_owned(),
                    String::from_utf8_lossy(&s.alt_bases).into_owned(),
                ),
            )
        })
        .collect())
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
fn run_gwas_survival(
    out_path: &Path,
    (time_col, event_col): (&str, &str),
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    traits: &Traits,
    region: GwasRegion,
    selected: Option<&SelectedAlleles>,
    modality: Option<ModalitySlot>,
    max_p: Option<f64>,
    no_allele_uid: bool,
    started: Instant,
) -> Result<serde_json::Value, CoreError> {
    let find_trait = |name: &str| -> Result<&Vec<Option<f64>>, CoreError> {
        let idx = traits.names.iter().position(|n| n == name).ok_or_else(|| {
            CoreError::NotFound(format!(
                "survival column {name:?} in --phenotypes/--traits (available: {})",
                traits.names.join(", ")
            ))
        })?;
        traits
            .columns
            .get(idx)
            .ok_or_else(|| CoreError::NotFound(name.to_owned()))
    };
    let time = find_trait(time_col)?;
    let event = code_event_column(event_col, find_trait(event_col)?)?;
    let cov_cols = traits
        .covariates
        .as_ref()
        .map_or(&[][..], |c| c.columns.as_slice());
    let cox_null = CoxNullModel::fit(time, &event, cov_cols).ok_or_else(|| {
        CoreError::Codec(
            "failed to fit Cox proportional-hazards null model (need >= 2 events and non-collinear covariates)"
                .to_owned(),
        )
    })?;
    let n_subjects = cox_null.n_subjects;
    let n_events = cox_null.n_events;
    let survival_plan = SurvivalPlan::new(engine, cox_null, modality)?;
    meta.region_sites()?;
    let labels = meta.window_alleles()?;
    let mut file = TableFile::create(out_path)?;
    let uid_header = if no_allele_uid { "" } else { "ALLELE_UID\t" };
    writeln!(
        file,
        "CHROM\tPOS\tREF\tALT\t{uid_header}N\tAC\tSCORE\tVAR\tZ\tP\tTEST"
    )
    .map_err(|e| write_error(out_path, &e))?;
    let windows: Vec<_> = match selected {
        Some(s) => engine
            .gwas_windows(region)
            .into_iter()
            .filter(|w| s.in_window(*w).is_some_and(|a| !a.is_empty()))
            .collect(),
        None => engine.gwas_windows(region),
    };
    let mut sites_count = 0_usize;
    let mut lines_written = 0_usize;
    for chunk in windows.chunks(16) {
        let batch: Vec<(String, usize, usize)> = chunk
            .par_iter()
            .map(|&window| {
                let alleles = match selected {
                    Some(s) => match s.in_window(window) {
                        Some(a) if !a.is_empty() => Some(a),
                        _ => return Ok((String::new(), 0, 0)),
                    },
                    None => None,
                };
                let sites = survival_plan.scan_window(engine, region, window, alleles)?;
                let chrom = meta.contigs.name_or_fallback(window.contig);
                let by_uid = window_ref_alt(&labels, window)?;
                let mut buf = String::new();
                let mut written = 0_usize;
                for site in &sites {
                    if let Some(limit) = max_p
                        && (!site.p_value.is_finite() || site.p_value > limit)
                    {
                        continue;
                    }
                    let (ref_a, alt_a) = by_uid
                        .get(&site.allele_uid)
                        .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
                    let uid = uid_cell(&site.allele_uid, no_allele_uid);
                    let pos = u64::from(site.pos_0based).saturating_add(1);
                    let test_label = if site.used_spa { "SPACOX" } else { "SCORE" };
                    let _ = writeln!(
                        buf,
                        "{chrom}\t{pos}\t{ref_a}\t{alt_a}\t{uid}{}\t{}\t{:.6e}\t{:.6e}\t{:.6}\t{:.6e}\t{test_label}",
                        site.n, site.ac, site.score, site.variance, site.z, site.p_value
                    );
                    written = written.saturating_add(1);
                }
                Ok((buf, sites.len(), written))
            })
            .collect::<Result<_, CoreError>>()?;
        for (buf, count, written) in batch {
            sites_count = sites_count.saturating_add(count);
            lines_written = lines_written.saturating_add(written);
            file.write_all(buf.as_bytes())
                .map_err(|e| write_error(out_path, &e))?;
        }
    }
    file.commit()?;
    let mut result = json!({
        "model": "spacox",
        "survival_time": time_col,
        "survival_event": event_col,
        "n_subjects": n_subjects,
        "n_events": n_events,
        "sites": sites_count,
        "out": out_path.display().to_string(),
    });
    if let Some(limit) = max_p {
        super::set(&mut result, "max_p", json!(limit));
        super::set(&mut result, "lines_written", json!(lines_written));
    }
    Ok(finish(result, started, engine.range_fetch_stats()))
}
