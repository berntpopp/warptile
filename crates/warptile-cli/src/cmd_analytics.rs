//! `warptile prs` (polygenic scores) and `warptile gwas` (single-variant association).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{BatchPrsOutput, GwasRegion, PrsOptions, allele_linear_locus};
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot};

use crate::analytics_input::parse_prs_weights_tsv;
use crate::args_analytics::{GwasArgs, GwasFormatArg, PrsArgs};
use crate::cmd_read::apply_min_gq;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::gwas_table::{Layout, test_region};
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;
use crate::traits::Traits;

/// Executes `warptile prs`: one score per subject and trait, the sum of `weight * dosage`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on unreadable or malformed weights TSV
/// files, or propagates engine/output write errors.
pub async fn run_prs(args: &PrsArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    warn_about_basis(&engine, false);
    let weights = parse_prs_weights_tsv(&args.weights, &mut meta)?;
    meta.ensure_samples_loaded()?;
    let options = PrsOptions {
        mean_imputation: !args.no_mean_imputation,
    };
    let output =
        engine.score_prs_batch_with(&weights.specs, args.modality.map(Into::into), options)?;
    let mut result = json!({
        "traits": output.trait_names,
        "subjects": output.subjects.len(),
        "matched_alleles_per_trait": output.matched_alleles_per_trait,
        "mean_imputation": options.mean_imputation,
        "missing_genotypes": output.missing_genotypes.iter().sum::<u64>(),
        "unknown_weight_rows": weights.unknown_rows,
        "unknown_weight_examples": weights.unknown_examples,
    });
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

/// Executes `warptile gwas`: linear or, for case-control traits, logistic regression of each trait
/// on the dosage of each allele, with an intercept and optional covariates.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown `--contig`, [`CoreError::Codec`] on malformed
/// phenotype or covariate TSV input or collinear covariates, or propagates engine/output write errors.
pub async fn run_gwas(args: &GwasArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.traits.min_gq.as_deref())?;
    warn_about_basis(&engine, args.traits.min_gq.is_some());
    let contig = args
        .contig
        .as_ref()
        .map(|name| {
            meta.contigs
                .id_of(name)
                .ok_or_else(|| CoreError::NotFound(format!("contig {name}")))
        })
        .transpose()?;
    let annotation = args.annotation.as_deref();
    let selected = SelectedAlleles::find(&args.filter, annotation, &engine, &mut meta)?;
    let modality = args.modality.map(ModalitySlot::from);
    let mut traits = Traits::load(&args.traits, &engine, &mut meta, modality)?;
    let region = GwasRegion {
        contig,
        start_0based: args.start,
        end_0based_excl: args.end,
    };
    let covariates = traits.covariates.as_ref();
    let mut plan = if args.traits.case_control {
        engine.case_control_plan(&traits.columns, covariates, modality)?
    } else if traits.related.is_some() {
        engine.related_plan(&traits.columns, covariates, modality)?
    } else {
        engine.gwas_plan(&traits.columns, covariates, modality)?
    };
    if let Some(pairs) = &traits.related {
        let reports = plan.correct_for_relatives(pairs)?;
        traits.report_relatives(&reports);
    }
    traits.report_constant(plan.constant_covariates());
    if let Some(filter) = traits.depth_filter(&args.traits, &engine, &meta, modality)? {
        plan.require_depth(filter);
    }
    let layout = match args.format {
        GwasFormatArg::GwasSsf if args.out.is_none() || traits.names.len() != 1 => {
            return Err(CoreError::Codec(
                "--format gwas-ssf needs --out and one trait".to_owned(),
            ));
        }
        GwasFormatArg::GwasSsf => Layout::Ssf,
        GwasFormatArg::Tsv if args.traits.case_control => Layout::CaseControl,
        GwasFormatArg::Tsv => Layout::Quantitative,
    };
    // GWAS-SSF has no column that would mark an approximation.
    if args.exact_firth || layout == Layout::Ssf {
        plan.require_exact_firth();
    }
    let output = test_region(
        &engine,
        &mut meta,
        &plan,
        (region, selected.as_ref()),
        &traits.names,
        args.out.as_deref(),
        layout,
    )?;
    let mut result = json!({ "sites": output.sites });
    if let Some(selected) = &selected {
        let is_here = |uid: &&AlleleUid| {
            allele_linear_locus(uid).is_some_and(|(contig, pos, _)| region.contains(contig, pos))
        };
        selected.describe(&mut result, selected.alleles().filter(is_here));
    }
    if layout == Layout::Ssf {
        set(&mut result, "alleles_in_gwas_ssf", json!(output.written));
    }
    traits.describe(&mut result);
    if let Some(out_path) = &args.out {
        set(&mut result, "out", json!(out_path.display().to_string()));
    } else {
        set(&mut result, "preview", json!(output.preview));
    }
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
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
        .get(&subject.0)
        .map_or(".", |entry| entry.sample_name.as_str())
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
