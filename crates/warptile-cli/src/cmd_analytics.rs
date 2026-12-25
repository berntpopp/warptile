//! `warptile prs` (polygenic scores) and `warptile gwas` (single-variant association).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{BatchPrsOutput, GwasCovariates, GwasRegion, PrsOptions};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};

use crate::analytics_input::{parse_covariates_tsv, parse_phenotypes_tsv, parse_prs_weights_tsv};
use crate::args_analytics::{GwasArgs, PrsArgs};
use crate::cmd_read::apply_min_gq;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::gwas_table::test_region;
use crate::store_meta::StoreMeta;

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
    apply_min_gq(&mut engine, args.min_gq.as_deref())?;
    warn_about_basis(&engine, args.min_gq.is_some());
    let contig = args
        .contig
        .as_ref()
        .map(|name| {
            meta.contigs
                .id_of(name)
                .ok_or_else(|| CoreError::NotFound(format!("contig {name}")))
        })
        .transpose()?;
    let modality = args.modality.map(ModalitySlot::from);
    let live_subjects = engine.live_subjects(modality)?;
    meta.ensure_samples_loaded()?;
    let mut parsed = parse_phenotypes_tsv(&args.phenotypes, &live_subjects, &meta)?;
    let region = GwasRegion {
        contig,
        start_0based: args.start,
        end_0based_excl: args.end,
    };
    let covariates = args
        .covariates
        .as_ref()
        .map(|path| parse_covariates_tsv(path, &live_subjects, &meta, args.covar_names.as_deref()))
        .transpose()?;
    let mut covariate_report = Vec::new();
    let covariates = covariates.map(|table| {
        let complete = (0..live_subjects.len())
            .filter(|&s| {
                table
                    .columns
                    .iter()
                    .all(|c| matches!(c.get(s), Some(Some(_))))
            })
            .count();
        covariate_report.push(("covariates", json!(table.names)));
        covariate_report.push(("subjects_with_all_covariates", json!(complete)));
        GwasCovariates {
            names: table.names,
            columns: table.columns,
        }
    });
    let plan = if args.case_control {
        for (name, column) in parsed.names.iter().zip(&mut parsed.columns) {
            code_as_zero_and_one(name, column)?;
        }
        engine.case_control_plan(&parsed.columns, covariates.as_ref(), modality)?
    } else {
        engine.gwas_plan(&parsed.columns, covariates.as_ref(), modality)?
    };
    if covariates.is_some() {
        let constant: serde_json::Map<String, serde_json::Value> = parsed
            .names
            .iter()
            .zip(plan.constant_covariates())
            .filter(|(_, names)| !names.is_empty())
            .map(|(name, names)| (name.clone(), json!(names)))
            .collect();
        covariate_report.push(("constant_covariates_ignored", json!(constant)));
    }
    let output = test_region(
        &engine,
        &mut meta,
        &plan,
        region,
        &parsed.names,
        args.out.as_deref(),
        args.case_control,
    )?;
    let mut result = json!({
        "sites": output.sites,
        "traits": parsed.names,
        "model": if args.case_control { "logistic" } else { "linear" },
        "subjects": live_subjects.len(),
        "matched_subjects": parsed.matched_subjects,
        "phenotyped_without_genotypes": parsed.without_genotypes,
    });
    for (key, value) in covariate_report {
        set(&mut result, key, value);
    }
    if let Some(out_path) = &args.out {
        set(&mut result, "out", json!(out_path.display().to_string()));
    } else {
        set(&mut result, "preview", json!(output.preview));
    }
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

/// Turns PLINK's coding, 1 for controls and 2 for cases, into 0 and 1.
fn code_as_zero_and_one(name: &str, column: &mut [Option<f64>]) -> Result<(), CoreError> {
    let has = |code: f64| {
        column
            .iter()
            .flatten()
            .any(|v| v.to_bits() == code.to_bits())
    };
    let (zero, two) = (has(0.0), has(2.0));
    if zero && two {
        return Err(CoreError::Codec(format!(
            "trait {name:?} has the values 0 and 2: code cases as 1 and controls as 0, or as 2 and \
             1, and missing values as NA"
        )));
    }
    if two {
        for value in column.iter_mut().flatten() {
            *value -= 1.0;
        }
    }
    Ok(())
}

fn set(object: &mut serde_json::Value, key: &str, value: serde_json::Value) {
    if let Some(map) = object.as_object_mut() {
        map.insert(key.to_owned(), value);
    }
}

fn finish(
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
