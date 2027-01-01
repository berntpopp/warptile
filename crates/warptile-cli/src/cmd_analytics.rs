//! `warptile prs` (polygenic scores) and `warptile gwas` (single-variant association).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use clap::ValueEnum;
use serde_json::json;
use warptile_analytics::{
    BatchPrsOutput, DepthFilter, DosageSource, FirthAccuracy, GeneticModel, GwasPlan, GwasRegion,
    LocoOptions, PrsOptions, RelativesReport, TraitKind, relatives_memory_budget,
};
use warptile_catalog::{WarptileEngine, allele_linear_locus};
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, ModalitySlot,
};

use crate::analytics_input::{named_alleles, parse_prs_weights_tsv};
use crate::args_analytics::{GeneticModelArg, GwasArgs, GwasFormatArg, PrsArgs};
use crate::cmd_read::apply_min_gq;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::{self, UsedDosages};
use crate::gwas_models::Models;
use crate::gwas_summary::TestSummary;
use crate::gwas_table::{GwasOutput, Layout, Plans, Results, test_region};
use crate::selection::{SelectedAlleles, chosen_samples, describe_rejected, reject_genotypes};
use crate::store_meta::StoreMeta;
use crate::store_open::apply_assume_hom_ref_args;
use crate::traits::Traits;

#[path = "cmd_analytics_special.rs"]
mod special;
use self::special::maybe_run_special_gwas;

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
    if weights.unknown_rows > 0 {
        eprintln!(
            "warning: {} weights are not part of the scores, because the store has no such allele; \
             {} of them would match with REF and ALT exchanged, but may also be other insertions \
             or deletions",
            weights.unknown_rows, weights.swapped_rows
        );
    }
    meta.ensure_samples_loaded()?;
    let options = PrsOptions {
        mean_imputation: !args.no_mean_imputation,
    };
    let modality = args.modality.map(Into::into);
    let dosages = UsedDosages::find(&engine, &meta, modality, args.hard_calls)?;
    let source = dosages.source.clone();
    let chosen = chosen_samples(&args.samples, &args.group, &engine, &mut meta)?;
    let mut output = engine.score_prs_batch_dosages(
        &weights.specs,
        &weights.references,
        modality,
        options,
        source,
    )?;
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
        "reference_weight_rows": weights.references.len(),
        "unknown_weight_rows": weights.unknown_rows,
        "unknown_weight_examples": weights.unknown_examples,
        "swapped_weight_rows": weights.swapped_rows,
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
    if args.model == GeneticModelArg::Genotypic && (args.spa || args.exact_firth || args.fast_firth)
    {
        return Err(CoreError::Codec(
            "--model genotypic chooses between a 2-df score test and Firth's test itself and cannot be combined with --spa, --exact-firth, or --fast-firth"
                .to_owned(),
        ));
    }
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
#[allow(clippy::too_many_lines)]
pub async fn run_gwas(args: &GwasArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) =
        dosage_use::open_store(&args.access, args.hard_calls).await?;
    apply_min_gq(&mut engine, args.traits.min_gq.as_deref())?;
    apply_assume_hom_ref_args(&mut engine, &meta, &args.hom_ref)?;
    warn_about_basis(&engine, args.traits.min_gq.is_some());
    let modality = args.modality.map(ModalitySlot::from);
    let groups = &args.filter.group;
    let mut traits = Traits::load_with_event(
        &args.traits,
        groups,
        args.survival_event.as_deref(),
        &engine,
        &mut meta,
        modality,
    )?;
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
    let mut effective_filter = crate::gene_ergonomics::filter_with_beds(&args.filter, &args.beds)?;
    let mut callrate_clauses: Vec<String> = Vec::new();
    if let Some(rate) = args.min_call_rate {
        if !(0.0..=1.0).contains(&rate) {
            return Err(CoreError::Codec(
                "--min-call-rate must be between 0 and 1".to_owned(),
            ));
        }
        if args.traits.case_control && traits.names.len() == 1 {
            callrate_clauses.push(format!(
                "callrate(tested_cases) >= {rate} and callrate(tested_controls) >= {rate}"
            ));
        } else {
            callrate_clauses.push(format!("callrate(tested) >= {rate}"));
        }
    }
    if let Some(diff) = args.max_call_rate_difference {
        if !(0.0..=1.0).contains(&diff) {
            return Err(CoreError::Codec(
                "--max-call-rate-difference must be between 0 and 1".to_owned(),
            ));
        }
        if traits.names.len() != 1 {
            return Err(CoreError::Codec(
                "--max-call-rate-difference requires a single --case-control trait".to_owned(),
            ));
        }
        callrate_clauses.push(format!(
            "abs(callrate(tested_cases) - callrate(tested_controls)) <= {diff}"
        ));
    }
    if !callrate_clauses.is_empty() {
        let joined = callrate_clauses.join(" and ");
        effective_filter.expression = Some(match effective_filter.expression.take() {
            Some(prev) => format!("({prev}) and ({joined})"),
            None => joined,
        });
    }
    let selected = SelectedAlleles::find(
        &effective_filter,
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
        dosages.source.is_some(),
        started,
    ) {
        return special;
    }
    let layout = layout(args, &traits)?;
    let firth = firth_accuracy(args, layout)?;
    // H5 (#41): Detect `chrY` presence in the GWAS region and apply the `chrY`-aware per-thread
    // subset-refit relatives memory budget so mixed-model scans on cohorts with `chrY` never OOM.
    let has_chry = region_includes_chry(&engine, region);
    let chry_budget = (traits.related.is_some() && has_chry).then(|| {
        let threads = rayon::current_num_threads().max(1);
        LocoOptions::relatives_budget(relatives_memory_budget(), threads, true)
    });
    let mut models_opt = if chry_budget.is_none() {
        Some(Models::new(
            &engine,
            args,
            &traits,
            modality,
            filters.clone(),
            firth,
        )?)
    } else {
        None
    };
    let chry_loco_opt = if chry_budget.is_some() {
        Some(crate::loco_traits::LocoTraits::new(
            &engine,
            &args.loco,
            &traits,
            modality,
            filters.0.as_ref(),
        )?)
    } else {
        None
    };
    if let Some(call_filter) = &call_filter
        && (args.loco.loco || !args.condition.is_empty())
    {
        call_filter.reset_for_region(&mut engine, region)?;
    }
    let mut chry_described: Option<crate::gwas_models::Described> = None;
    let summary = args
        .max_p
        .map(|max_p| TestSummary::new(&traits.names, max_p));
    let output = {
        let one;
        let mut by_contig_chry;
        let mut by_contig_std;
        let chry_budget_val = chry_budget.unwrap_or(0);
        let mut plans = if let Some(loco) = chry_loco_opt.as_ref() {
            if args.loco.loco {
                by_contig_chry = |contig| {
                    build_chry_budgeted_plan(
                        &engine,
                        &traits,
                        loco,
                        Some(contig),
                        modality,
                        &filters,
                        firth,
                        args,
                        chry_budget_val,
                        &mut chry_described,
                    )
                };
                Plans::ByContig(&mut by_contig_chry)
            } else {
                one = build_chry_budgeted_plan(
                    &engine,
                    &traits,
                    loco,
                    None,
                    modality,
                    &filters,
                    firth,
                    args,
                    chry_budget_val,
                    &mut chry_described,
                )?;
                Plans::One(&one)
            }
        } else {
            let models = models_opt
                .as_mut()
                .ok_or_else(|| CoreError::Codec("missing GWAS models".to_owned()))?;
            if args.loco.loco {
                by_contig_std = |contig| models.plan(&engine, Some(contig));
                Plans::ByContig(&mut by_contig_std)
            } else {
                one = models.plan(&engine, None)?;
                Plans::One(&one)
            }
        };
        test_region(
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
                include_allele_uid: !args.no_allele_uid,
            },
        )?
    };
    let all_tests = summary.map(|s| s.describe());
    let (described, loco) = if let Some(models) = models_opt {
        models.describe()
    } else {
        (chry_described, chry_loco_opt.and_then(|l| l.describe()))
    };
    let mut final_json = finalize_gwas_result(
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
    );
    if let Some(budget) = chry_budget {
        set(
            &mut final_json,
            "relatives_chry_budget_bytes",
            json!(budget),
        );
    }
    Ok(final_json)
}

pub(crate) fn region_includes_chry(engine: &WarptileEngine, region: GwasRegion) -> bool {
    let snap = engine.current_snapshot();
    if let Some(contig) = region.contig {
        return snap.contig_kind(contig) == ContigPloidyKind::ChrY;
    }
    engine
        .gwas_windows(GwasRegion::default())
        .into_iter()
        .any(|w| snap.contig_kind(w.contig) == ContigPloidyKind::ChrY)
}

#[allow(clippy::too_many_arguments)]
fn build_chry_budgeted_plan(
    engine: &WarptileEngine,
    traits: &Traits,
    loco: &crate::loco_traits::LocoTraits<'_>,
    contig: Option<ContigId>,
    modality: Option<ModalitySlot>,
    (depth, dosages): &(Option<DepthFilter>, Option<DosageSource>),
    firth: FirthAccuracy,
    args: &GwasArgs,
    relatives_budget: u64,
    first: &mut Option<crate::gwas_models::Described>,
) -> Result<GwasPlan, CoreError> {
    let covariates = traits.covariates.as_ref();
    let (columns, own) = loco.of(contig);
    let mut plan = if traits.kind == TraitKind::CaseControl {
        engine.case_control_plan_with(&columns, covariates, &own, modality)?
    } else if traits.related.is_some() {
        engine.related_plan(&columns, covariates, modality)?
    } else {
        engine.gwas_plan(&columns, covariates, modality)?
    };
    let reports: Option<Vec<RelativesReport>> = traits
        .related
        .as_ref()
        .map(|pairs| plan.correct_for_relatives_with_budget(pairs, relatives_budget))
        .transpose()?;
    let constant = || plan.constant_covariates().to_vec();
    first.get_or_insert_with(|| (reports, constant()));
    if let Some(dosages) = dosages {
        plan.use_dosages(dosages.clone())?;
    }
    if let Some(depth) = depth {
        plan.require_depth(depth.clone());
    }
    plan.set_firth(firth);
    plan.set_firth_p_threshold(args.firth_p_threshold);
    plan.set_genetic_model(match args.model {
        GeneticModelArg::Additive => GeneticModel::Additive,
        GeneticModelArg::Dominant => GeneticModel::Dominant,
        GeneticModelArg::Recessive => GeneticModel::Recessive,
        GeneticModelArg::Hetonly => GeneticModel::HetOnly,
        GeneticModelArg::Genotypic => GeneticModel::Genotypic,
    });
    Ok(plan)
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
    if !output.skipped_traits.is_empty() {
        for (trait_name, reason) in &output.skipped_traits {
            tracing::warn!(
                trait_name = %trait_name,
                reason = %reason,
                "emitting NA for trait in multi-trait batch and continuing"
            );
        }
        set(&mut result, "skipped_traits", json!(output.skipped_traits));
    }
    set(&mut result, "failed_firth_fits", json!(output.failed_fits));
    if output.failed_fits > 0 {
        tracing::warn!(
            "Firth's test found no result for {} tests, which are NA_FIRTH in the column TEST",
            output.failed_fits
        );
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

pub(super) fn write_error(path: &Path, error: &std::io::Error) -> CoreError {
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
