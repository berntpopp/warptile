//! `warptile prs` (polygenic scores) and `warptile gwas` (single-variant linear regression).

use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{
    BatchPrsOutput, GwasCovariates, GwasRegion, GwasSite, GwasTraitResult, PrsOptions,
};
use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot};
use warptile_io::encode_uid_hex;

use crate::analytics_input::{parse_covariates_tsv, parse_phenotypes_tsv, parse_prs_weights_tsv};
use crate::args_analytics::{GwasArgs, PrsArgs};
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::store_meta::StoreMeta;

/// Maximum site rows returned inline in `warptile gwas` JSON preview when `--out` is omitted.
const GWAS_JSON_PREVIEW_LIMIT: usize = 50;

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

/// Executes `warptile gwas`: ordinary least squares of each trait on the dosage of each allele,
/// with an intercept and optional covariates.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown `--contig`, [`CoreError::Codec`] on malformed
/// phenotype or covariate TSV input or collinear covariates, or propagates engine/output write errors.
pub async fn run_gwas(args: &GwasArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    warn_about_basis(&engine, false);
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
    meta.ensure_alleles_loaded()?;
    let parsed = parse_phenotypes_tsv(&args.phenotypes, &live_subjects, &meta)?;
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
    let sites = if let Some(table) = covariates {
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
        let covariates = GwasCovariates {
            names: table.names,
            columns: table.columns,
        };
        let adjusted =
            engine.gwas_linear_covariates(&parsed.columns, &covariates, region, modality)?;
        let constant: serde_json::Map<String, serde_json::Value> = parsed
            .names
            .iter()
            .zip(adjusted.constant_covariates)
            .filter(|(_, names)| !names.is_empty())
            .map(|(name, names)| (name.clone(), json!(names)))
            .collect();
        covariate_report.push(("constant_covariates_ignored", json!(constant)));
        adjusted.sites
    } else {
        engine.gwas_linear(&parsed.columns, region, modality)?
    };
    let mut result = json!({
        "sites": sites.len(),
        "traits": parsed.names,
        "subjects": live_subjects.len(),
        "matched_subjects": parsed.matched_subjects,
        "phenotyped_without_genotypes": parsed.without_genotypes,
    });
    for (key, value) in covariate_report {
        set(&mut result, key, value);
    }
    if let Some(out_path) = &args.out {
        write_gwas_tsv(out_path, &meta, &parsed.names, &sites)
            .map_err(|e| write_error(out_path, &e))?;
        set(&mut result, "out", json!(out_path.display().to_string()));
    } else {
        let preview: Vec<serde_json::Value> = sites
            .iter()
            .take(GWAS_JSON_PREVIEW_LIMIT)
            .map(|site| gwas_site_json(&meta, &parsed.names, site))
            .collect();
        set(&mut result, "preview", json!(preview));
    }
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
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

/// `REF` and `ALT` of a tested allele, `.` when the store does not list the site.
fn ref_alt(meta: &StoreMeta, site: &GwasSite) -> (String, String) {
    meta.sites_at(site.contig, site.pos_0based)
        .iter()
        .find(|s| s.allele_uid == site.allele_uid)
        .map_or_else(
            || (".".to_owned(), ".".to_owned()),
            |s| {
                (
                    String::from_utf8_lossy(&s.ref_bases).into_owned(),
                    String::from_utf8_lossy(&s.alt_bases).into_owned(),
                )
            },
        )
}

fn gwas_site_json(meta: &StoreMeta, traits: &[String], site: &GwasSite) -> serde_json::Value {
    let (ref_bases, alt_bases) = ref_alt(meta, site);
    let results: Vec<serde_json::Value> = traits
        .iter()
        .zip(&site.traits)
        .map(|(name, r)| {
            json!({
                "trait": name, "n": r.n, "ac": r.ac, "an": r.an, "beta": r.beta, "se": r.se,
                "t_stat": r.t_stat, "p_value": r.p_value, "xty": r.xty,
            })
        })
        .collect();
    json!({
        "contig": meta.contigs.name_or_fallback(site.contig),
        "pos_0based": site.pos_0based,
        "pos_1based": site.pos_0based.saturating_add(1),
        "ref": ref_bases,
        "alt": alt_bases,
        "allele_uid": encode_uid_hex(&site.allele_uid),
        "results": results,
    })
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

/// One line per allele and trait; undefined statistics are `NA`.
fn write_gwas_tsv(
    out_path: &Path,
    meta: &StoreMeta,
    traits: &[String],
    sites: &[GwasSite],
) -> std::io::Result<()> {
    let mut writer = BufWriter::new(File::create(out_path)?);
    writeln!(
        writer,
        "CHROM\tPOS\tREF\tALT\tALLELE_UID\tTRAIT\tN\tAC\tAN\tBETA\tSE\tT_STAT\tP\tXTY"
    )?;
    for site in sites {
        let chrom = meta.contigs.name_or_fallback(site.contig);
        let pos = u64::from(site.pos_0based) + 1;
        let (ref_bases, alt_bases) = ref_alt(meta, site);
        let uid = encode_uid_hex(&site.allele_uid);
        for (name, result) in traits.iter().zip(&site.traits) {
            write!(
                writer,
                "{chrom}\t{pos}\t{ref_bases}\t{alt_bases}\t{uid}\t{name}"
            )?;
            write_statistics(&mut writer, result)?;
        }
    }
    writer.flush()
}

fn write_statistics(writer: &mut impl Write, r: &GwasTraitResult) -> std::io::Result<()> {
    write!(writer, "\t{}\t{}\t{}", r.n, r.ac, r.an)?;
    for value in [r.beta, r.se, r.t_stat, r.p_value] {
        match value {
            Some(v) => write!(writer, "\t{v}")?,
            None => write!(writer, "\tNA")?,
        }
    }
    writeln!(writer, "\t{}", r.xty)
}
