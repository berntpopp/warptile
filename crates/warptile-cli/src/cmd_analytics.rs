//! `warptile prs` (polygenic scores) and `warptile gwas` (single-variant association).

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use clap::ValueEnum;
use serde_json::json;
use warptile_catalog::{
    BatchPrsOutput, CoxNullModel, FirthAccuracy, GwasRegion, PrsOptions, WarptileEngine,
    allele_linear_locus,
};
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot};
use warptile_io::encode_uid_hex;

use crate::analytics_input::{named_alleles, parse_prs_weights_tsv};
use crate::args_analytics::{GeneticModelArg, GwasArgs, GwasFormatArg, PrsArgs};
use crate::cmd_read::apply_min_gq;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::{self, UsedDosages};
use crate::gwas_models::Models;
use crate::gwas_summary::TestSummary;
use crate::gwas_table::{GwasOutput, Layout, Plans, Results, test_region};
use crate::output::TableFile;
use crate::selection::{SelectedAlleles, chosen_samples, describe_rejected, reject_genotypes};
use crate::store_meta::StoreMeta;
use crate::traits::Traits;

/// Executes `warptile prs`: one score per subject and trait, the sum of `weight * dosage`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on unreadable or malformed weights TSV
/// files, or propagates engine/output write errors.
pub async fn run_prs(args: &PrsArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) =
        dosage_use::open_store(&args.access, args.hard_calls).await?;
    warn_about_basis(&engine, false);
    let weights = parse_prs_weights_tsv(&args.weights, &mut meta)?;
    meta.ensure_samples_loaded()?;
    let options = PrsOptions {
        mean_imputation: !args.no_mean_imputation,
    };
    let modality = args.modality.map(Into::into);
    let dosages = UsedDosages::find(&engine, &meta, modality, args.hard_calls)?;
    let source = dosages.source.clone();
    let chosen = chosen_samples(&args.samples, &args.group, &engine, &mut meta)?;
    let mut output = engine.score_prs_batch_dosages(&weights.specs, modality, options, source)?;
    if let Some(chosen) = chosen {
        // Only now, so that a score does not depend on who else is chosen.
        keep_scores(&mut output, &chosen);
    }
    let mut result = json!({
        "traits": output.trait_names,
        "subjects": output.subjects.len(),
        "matched_alleles_per_trait": output.matched_alleles_per_trait,
        "mean_imputation": options.mean_imputation,
        "missing_genotypes": output.missing_genotypes.iter().sum::<u64>(),
        "unknown_weight_rows": weights.unknown_rows,
        "unknown_weight_examples": weights.unknown_examples,
    });
    dosages.describe(&mut result);
    if let Some(out_path) = &args.out {
        write_prs_tsv(out_path, &meta, &output).map_err(|e| write_error(out_path, &e))?;
        set(&mut result, "out", json!(out_path.display().to_string()));
    } else {
        let scores: Vec<serde_json::Value> = output
            .subjects
            .iter()
            .zip(&output.scores)
            .zip(&output.missing_genotypes)
            .map(|((sid, row), missing)| {
                json!({
                    "subject_id": sid.0,
                    "sample_name": sample_name(&meta, *sid),
                    "scores": row,
                    "missing_genotypes": missing,
                })
            })
            .collect();
        set(&mut result, "scores", json!(scores));
    }
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

/// Leaves the scores of these persons, who are ascending.
fn keep_scores(output: &mut BatchPrsOutput, chosen: &[GlobalSubjectId]) {
    let is_chosen = |subject: &GlobalSubjectId| chosen.binary_search(subject).is_ok();
    let is_left: Vec<bool> = output.subjects.iter().map(is_chosen).collect();
    let mut left = is_left.iter();
    output.scores.retain(|_| left.next() == Some(&true));
    let mut left = is_left.iter();
    output
        .missing_genotypes
        .retain(|_| left.next() == Some(&true));
    output.subjects.retain(is_chosen);
}

/// Positions of a contig by name, start and end.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for a contig that the store does not have.
pub fn region(
    (contig, start_0based, end_0based_excl): (&Option<String>, Option<u32>, Option<u32>),
    meta: &StoreMeta,
) -> Result<GwasRegion, CoreError> {
    let contig = contig.as_ref().map(|name| {
        let known = meta.contigs.id_of(name);
        known.ok_or_else(|| CoreError::NotFound(format!("contig {name}")))
    });
    Ok(GwasRegion {
        contig: contig.transpose()?,
        start_0based,
        end_0based_excl,
    })
}

fn layout(args: &GwasArgs, traits: &Traits) -> Result<Layout, CoreError> {
    match args.format {
        GwasFormatArg::GwasSsf if args.out.is_none() || traits.names.len() != 1 => Err(
            CoreError::Codec("--format gwas-ssf needs --out and one trait".to_owned()),
        ),
        GwasFormatArg::GwasSsf if args.model != GeneticModelArg::Additive => Err(CoreError::Codec(
            "--format gwas-ssf has effects per allele, so it needs --model additive".to_owned(),
        )),
        GwasFormatArg::GwasSsf => Ok(Layout::Ssf),
        GwasFormatArg::Tsv if args.traits.case_control => Ok(Layout::CaseControl),
        GwasFormatArg::Tsv => Ok(Layout::Quantitative),
    }
}

fn firth_accuracy(args: &GwasArgs, layout: Layout) -> Result<FirthAccuracy, CoreError> {
    let is_ssf = layout == Layout::Ssf;
    if args.spa {
        if is_ssf {
            return Err(CoreError::Codec(
                "--spa cannot be used with --format gwas-ssf".to_owned(),
            ));
        }
        return Ok(FirthAccuracy::Spa);
    }
    match (args.fast_firth, args.exact_firth || is_ssf) {
        (true, true) => Err(CoreError::Codec(
            "--fast-firth cannot be used with --format gwas-ssf, which has no column to mark approximations"
                .to_owned(),
        )),
        (true, false) => Ok(FirthAccuracy::Fast),
        (false, true) => Ok(FirthAccuracy::Exact),
        (false, false) => Ok(FirthAccuracy::Standard),
    }
}

/// Adds the model of the genotypes and what was written to the status.
fn describe_tests(
    result: &mut serde_json::Value,
    args: &GwasArgs,
    output: &GwasOutput,
    all_tests: Option<serde_json::Value>,
) {
    if args.model != GeneticModelArg::Additive
        && let Some(model) = args.model.to_possible_value()
    {
        set(result, "genetic_model", json!(model.get_name()));
    }
    if let Some(all_tests) = all_tests {
        set(result, "max_p", json!(args.max_p));
        set(result, "all_tests", all_tests);
        if args.out.is_some() {
            set(result, "lines_written", json!(output.written));
        }
    }
    if args.format == GwasFormatArg::GwasSsf {
        set(result, "alleles_in_gwas_ssf", json!(output.written));
    }
    if let Some(out_path) = &args.out {
        set(result, "out", json!(out_path.display().to_string()));
    } else {
        set(result, "preview", json!(output.preview));
    }
}

/// Executes `warptile gwas`: linear or, for case-control traits, logistic regression of each trait
/// on the dosage of each allele, with an intercept and optional covariates.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown `--contig`, [`CoreError::Codec`] on malformed
/// phenotype or covariate TSV input or collinear covariates, or propagates engine/output write errors.
pub async fn run_gwas(args: &GwasArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) =
        dosage_use::open_store(&args.access, args.hard_calls).await?;
    apply_min_gq(&mut engine, args.traits.min_gq.as_deref())?;
    warn_about_basis(&engine, args.traits.min_gq.is_some());
    let modality = args.modality.map(ModalitySlot::from);
    let groups = &args.filter.group;
    let mut traits = Traits::load(&args.traits, groups, &engine, &mut meta, modality)?;
    let region = region((&args.contig, args.start, args.end), &meta)?;
    let call_filter = setup_gwas_call_filter(args, region, &mut engine, &mut meta)?;
    let depth = traits.depth_filter(&args.traits, &engine, &meta, modality)?;
    let dosages = UsedDosages::find(&engine, &meta, modality, args.hard_calls)?;
    let filters = (depth, dosages.source.clone());
    if !args.condition.is_empty() {
        let found = named_alleles(&args.condition, &mut meta)?;
        let columns = engine.dosages(&found, modality, filters.clone())?;
        traits.condition_on(&args.condition, columns);
    }
    let selected = SelectedAlleles::find(
        &args.filter,
        args.annotation.as_deref(),
        region,
        Some(&traits.tested(&args.traits, modality)),
        &engine,
        &mut meta,
    )?;
    if let Some(special) = maybe_run_special_gwas(
        args,
        &engine,
        &mut meta,
        &traits,
        region,
        selected.as_ref(),
        modality,
        started,
    ) {
        return special;
    }
    let layout = layout(args, &traits)?;
    let firth = firth_accuracy(args, layout)?;
    let mut models = Models::new(&engine, args, &traits, modality, filters, firth)?;
    if let Some(call_filter) = &call_filter
        && (args.loco.loco || !args.condition.is_empty())
    {
        call_filter.reset_for_region(&mut engine, region)?;
    }
    let one;
    let mut by_contig;
    let mut plans = if args.loco.loco {
        by_contig = |contig| models.plan(&engine, Some(contig));
        Plans::ByContig(&mut by_contig)
    } else {
        one = models.plan(&engine, None)?;
        Plans::One(&one)
    };
    let summary = args
        .max_p
        .map(|max_p| TestSummary::new(&traits.names, max_p));
    let output = test_region(
        &engine,
        &mut meta,
        &mut plans,
        (region, selected.as_ref()),
        &traits.names,
        Results {
            out_path: args.out.as_deref(),
            layout,
            summary: summary.as_ref(),
            has_dosages: dosages.source.is_some(),
        },
    )?;
    let all_tests = summary.map(|s| s.describe());
    let (described, loco) = models.describe();
    Ok(finalize_gwas_result(
        args,
        &engine,
        &mut traits,
        described,
        loco,
        &dosages,
        selected.as_ref(),
        region,
        &output,
        all_tests,
        started,
    ))
}

fn setup_gwas_call_filter(
    args: &GwasArgs,
    region: GwasRegion,
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<Option<crate::selection::CallFilterScope>, CoreError> {
    let Some(text) = &args.traits.genotypes else {
        return Ok(None);
    };
    let read = if args.loco.loco || !args.condition.is_empty() {
        GwasRegion::default()
    } else {
        region
    };
    reject_genotypes(text, &args.filter, read, engine, meta).map(Some)
}

#[allow(clippy::too_many_arguments)]
fn maybe_run_special_gwas(
    args: &GwasArgs,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    traits: &Traits,
    region: GwasRegion,
    selected: Option<&SelectedAlleles>,
    modality: Option<ModalitySlot>,
    started: Instant,
) -> Option<Result<serde_json::Value, CoreError>> {
    if let Some(env_name) = args.interaction.as_deref() {
        return Some(run_gwas_interaction(
            args, env_name, engine, meta, traits, region, selected, modality, started,
        ));
    }
    if let (Some(t_col), Some(e_col)) = (
        args.survival_time.as_deref(),
        args.survival_event.as_deref(),
    ) {
        return Some(run_gwas_survival(
            args,
            (t_col, e_col),
            engine,
            meta,
            traits,
            region,
            selected,
            modality,
            started,
        ));
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn finalize_gwas_result(
    args: &GwasArgs,
    engine: &WarptileEngine,
    traits: &mut Traits,
    described: Option<crate::gwas_models::Described>,
    loco: Option<serde_json::Value>,
    dosages: &UsedDosages,
    selected: Option<&SelectedAlleles>,
    region: GwasRegion,
    output: &GwasOutput,
    all_tests: Option<serde_json::Value>,
    started: Instant,
) -> serde_json::Value {
    if let Some((relatives, constant)) = described {
        if let Some(relatives) = relatives {
            traits.report_relatives(&relatives);
        }
        traits.report_constant(&constant);
    }
    let mut result = json!({ "sites": output.sites });
    dosages.describe(&mut result);
    if let Some(loco) = loco {
        set(&mut result, "loco", loco);
    }
    if let Some(selected) = selected {
        let is_here = |uid: &&AlleleUid| {
            allele_linear_locus(uid).is_some_and(|(contig, pos, _)| region.contains(contig, pos))
        };
        selected.describe(&mut result, selected.alleles().filter(is_here));
    }
    describe_rejected(&mut result, engine);
    traits.describe(&mut result);
    describe_tests(&mut result, args, output, all_tests);
    state_basis(engine, &mut result);
    finish(result, started, engine.range_fetch_stats())
}

pub fn set(object: &mut serde_json::Value, key: &str, value: serde_json::Value) {
    if let Some(map) = object.as_object_mut() {
        map.insert(key.to_owned(), value);
    }
}

pub fn finish(
    mut result: serde_json::Value,
    started: Instant,
    (range_requests, range_bytes): (u64, u64),
) -> serde_json::Value {
    let elapsed_ms = started.elapsed().as_secs_f64() * 1_000.0;
    set(&mut result, "elapsed_ms", json!(elapsed_ms));
    set(&mut result, "range_requests", json!(range_requests));
    set(&mut result, "range_bytes_fetched", json!(range_bytes));
    result
}

fn write_error(path: &Path, error: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("write {}: {error}", path.display()))
}

fn sample_name(meta: &StoreMeta, subject: GlobalSubjectId) -> &str {
    meta.samples
        .get(subject.0)
        .map_or(".", |sample| sample.name())
}

fn write_prs_tsv(
    out_path: &Path,
    meta: &StoreMeta,
    output: &BatchPrsOutput,
) -> std::io::Result<()> {
    let mut writer = BufWriter::new(File::create(out_path)?);
    write!(writer, "SUBJECT_ID\tSAMPLE\tMISSING_GENOTYPES")?;
    for name in &output.trait_names {
        write!(writer, "\t{name}")?;
    }
    writeln!(writer)?;
    let rows = output
        .subjects
        .iter()
        .zip(&output.scores)
        .zip(&output.missing_genotypes);
    for ((sid, row), missing) in rows {
        write!(writer, "{}\t{}\t{missing}", sid.0, sample_name(meta, *sid))?;
        for value in row {
            write!(writer, "\t{value}")?;
        }
        writeln!(writer)?;
    }
    writer.flush()
}

#[allow(clippy::too_many_arguments)]
fn run_gwas_interaction(
    args: &GwasArgs,
    env_name: &str,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    traits: &Traits,
    region: GwasRegion,
    selected: Option<&SelectedAlleles>,
    modality: Option<ModalitySlot>,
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
    let mut text = String::from(
        "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tBETA_G\tSE_G\tBETA_GXE\tSE_GXE\tZ_GXE\tP_GXE\n",
    );
    let mut sites_count = 0_usize;
    for window in engine.gwas_windows(region) {
        let alleles = selected.and_then(|s| s.in_window(window));
        let sites = engine.gwas_interaction_window(&plan, region, window, alleles)?;
        let chrom = meta.contigs.name_or_fallback(window.contig);
        let block = labels.labels_of(window)?;
        let by_uid: BTreeMap<AlleleUid, (String, String)> = block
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
            .collect();
        for site in sites {
            sites_count = sites_count.saturating_add(1);
            let (ref_a, alt_a) = by_uid
                .get(&site.allele_uid)
                .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
            let uid = encode_uid_hex(&site.allele_uid);
            let pos = u64::from(site.pos_0based).saturating_add(1);
            for (name, res) in traits.names.iter().zip(&site.traits) {
                let _ = write!(
                    text,
                    "{chrom}\t{pos}\t{ref_a}\t{alt_a}\t{uid}\t{name}\t{}\t{}",
                    site.n, site.ac
                );
                match res {
                    Some(r) => {
                        let _ = writeln!(
                            text,
                            "\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6}\t{:.6e}",
                            r.beta_g, r.se_g, r.beta_gxe, r.se_gxe, r.z_gxe, r.p_gxe
                        );
                    }
                    None => text.push_str("\tNA\tNA\tNA\tNA\tNA\tNA\n"),
                }
            }
        }
    }
    if let Some(out_path) = &args.out {
        let mut file = TableFile::create(out_path)?;
        file.write_all(text.as_bytes())
            .map_err(|e| write_error(out_path, &e))?;
        file.commit()?;
    }
    let result = json!({
        "model": "interaction_hc3",
        "interaction": env_name,
        "sites": sites_count,
        "out": args.out.as_ref().map(|p| p.display().to_string()),
    });
    Ok(finish(result, started, engine.range_fetch_stats()))
}

#[allow(clippy::too_many_arguments)]
fn run_gwas_survival(
    args: &GwasArgs,
    (time_col, event_col): (&str, &str),
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    traits: &Traits,
    region: GwasRegion,
    selected: Option<&SelectedAlleles>,
    modality: Option<ModalitySlot>,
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
    let event_raw = find_trait(event_col)?;
    let event: Vec<Option<bool>> = event_raw.iter().map(|opt| opt.map(|v| v > 0.5)).collect();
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
    meta.region_sites()?;
    let labels = meta.window_alleles()?;
    let mut text =
        String::from("CHROM\tPOS\tREF\tALT\tALLELE_UID\tN\tAC\tSCORE\tVAR\tZ\tP\tTEST\n");
    let mut sites_count = 0_usize;
    for window in engine.gwas_windows(region) {
        let alleles = selected.and_then(|s| s.in_window(window));
        let sites = engine.gwas_survival_window(&cox_null, region, window, alleles, modality)?;
        let chrom = meta.contigs.name_or_fallback(window.contig);
        let block = labels.labels_of(window)?;
        let by_uid: BTreeMap<AlleleUid, (String, String)> = block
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
            .collect();
        for site in sites {
            sites_count = sites_count.saturating_add(1);
            let (ref_a, alt_a) = by_uid
                .get(&site.allele_uid)
                .map_or((".", "."), |(r, a)| (r.as_str(), a.as_str()));
            let uid = encode_uid_hex(&site.allele_uid);
            let pos = u64::from(site.pos_0based).saturating_add(1);
            let test_label = if site.used_spa { "SPACOX" } else { "SCORE" };
            let _ = writeln!(
                text,
                "{chrom}\t{pos}\t{ref_a}\t{alt_a}\t{uid}\t{}\t{}\t{:.6e}\t{:.6e}\t{:.6}\t{:.6e}\t{test_label}",
                site.n, site.ac, site.score, site.variance, site.z, site.p_value
            );
        }
    }
    if let Some(out_path) = &args.out {
        let mut file = TableFile::create(out_path)?;
        file.write_all(text.as_bytes())
            .map_err(|e| write_error(out_path, &e))?;
        file.commit()?;
    }
    let result = json!({
        "model": "spacox",
        "survival_time": time_col,
        "survival_event": event_col,
        "n_subjects": cox_null.n_subjects,
        "n_events": cox_null.n_events,
        "sites": sites_count,
        "out": args.out.as_ref().map(|p| p.display().to_string()),
    });
    Ok(finish(result, started, engine.range_fetch_stats()))
}
