//! `warptile export` Arrow handlers: `--format arrow-json`, `--format parquet`, and
//! `--format arrow-ipc`.

use std::io::{self, Write as _};
use std::path::Path;

use rayon::prelude::*;
use serde_json::json;
use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::{LocusQueryResult, WarptileEngine};
use warptile_core::{CallsetId, ConsequenceClass, CoreError, EnvelopeCryptor};
use warptile_io::{
    ArrowColumn, ArrowProjectionConfig, CohortVariantSite, DEFAULT_ARROW_BATCH_ROWS,
    ParquetExportOptions, build_projection_schema, export_arrow_batches,
    project_capsule_to_record_batch, project_locus_results_to_record_batch,
    record_batch_to_json_string, write_arrow_ipc_batches, write_parquet_batches,
};

use crate::args_export::{ExportArgs, ExportFormatArg};
use crate::cohort_scan::{select_sites, site_query};
use crate::output::OutputFile;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

/// Executes `warptile export` for `--format arrow-json`, `--format parquet`, or `--format arrow-ipc`.
///
/// Streams `8,192`-row Arrow `RecordBatch`es directly into binary Parquet (Zstd) or Arrow IPC
/// (Feather v2) files without materializing the full table in memory.
///
/// # Errors
/// Returns [`CoreError::Codec`] or [`CoreError::Storage`] on unsupported profile, projection,
/// query, or write failures.
pub async fn export_arrow(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &ExportArgs,
    selected: Option<&SelectedAlleles>,
) -> Result<serde_json::Value, CoreError> {
    let ann_table = meta.load_merged_annotations()?;
    let ann_opt = (!ann_table.is_empty()).then_some(&ann_table);
    let config = build_config(args)?;
    let label = arrow_format_label(args.format);

    if let Some(cid) = args.callset_id {
        return export_callset_arrow(engine, meta, cryptor, args, cid, ann_opt, &config, label)
            .await;
    }

    let sites = select_sites(meta, &args.regions, selected)?;
    let (rows, columns) = match args.format {
        ExportFormatArg::ArrowJson => {
            let entries: Vec<(CohortVariantSite, LocusQueryResult)> = sites
                .par_iter()
                .map(|site| Ok((site.clone(), engine.query_locus_an(&site_query(site))?)))
                .collect::<Result<_, CoreError>>()?;
            let batch =
                project_locus_results_to_record_batch(&entries, &meta.contigs, ann_opt, &config)?;
            write_json_output(&args.output, &batch)?;
            (
                u64::try_from(batch.num_rows()).unwrap_or(u64::MAX),
                batch.num_columns(),
            )
        }
        ExportFormatArg::Parquet => {
            let schema = build_projection_schema(&config.columns);
            let cols = schema.fields().len();
            let iter = stream_cohort_batches(
                &sites,
                engine,
                &meta.contigs,
                ann_opt,
                &config,
                DEFAULT_ARROW_BATCH_ROWS,
            );
            let mut out = OutputFile::create(&args.output)?;
            let n = write_parquet_batches(&mut out, schema, iter, ParquetExportOptions::default())?;
            out.commit()?;
            (n, cols)
        }
        ExportFormatArg::ArrowIpc => {
            let schema = build_projection_schema(&config.columns);
            let cols = schema.fields().len();
            let iter = stream_cohort_batches(
                &sites,
                engine,
                &meta.contigs,
                ann_opt,
                &config,
                DEFAULT_ARROW_BATCH_ROWS,
            );
            let mut out = OutputFile::create(&args.output)?;
            let n = write_arrow_ipc_batches(&mut out, &schema, iter)?;
            out.commit()?;
            (n, cols)
        }
        _ => unreachable_format(args.format)?,
    };

    Ok(export_report(label, rows, columns, &args.output))
}

/// Streams `batch_size`-site cohort Arrow [`arrow_array::RecordBatch`]es without materializing the whole cohort
/// `Vec<(CohortVariantSite, LocusQueryResult)>` in RAM at once (#31 / A-M1).
fn stream_cohort_batches<'a>(
    sites: &'a [CohortVariantSite],
    engine: &'a WarptileEngine,
    contigs: &'a warptile_io::ContigRegistry,
    ann_opt: Option<&'a warptile_stripe::AlleleAnnotationTable>,
    config: &'a ArrowProjectionConfig,
    batch_size: usize,
) -> impl Iterator<Item = Result<arrow_array::RecordBatch, CoreError>> + 'a {
    let chunk = batch_size.max(1);
    sites.chunks(chunk).map(move |slice| {
        let entries: Vec<(CohortVariantSite, LocusQueryResult)> = slice
            .par_iter()
            .map(|site| Ok((site.clone(), engine.query_locus_an(&site_query(site))?)))
            .collect::<Result<_, CoreError>>()?;
        project_locus_results_to_record_batch(&entries, contigs, ann_opt, config)
    })
}

#[allow(clippy::too_many_arguments)]
async fn export_callset_arrow(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
    args: &ExportArgs,
    cid: u64,
    ann_opt: Option<&warptile_stripe::AlleleAnnotationTable>,
    config: &ArrowProjectionConfig,
    label: &str,
) -> Result<serde_json::Value, CoreError> {
    if engine.storage_profile().is_locus_only() {
        return Err(CoreError::Codec(format!(
            "a store with profile {} cannot export a callset as {label}, because it does not \
             have the lines of the file; use --format vcf or bcf",
            engine.storage_profile().as_str()
        )));
    }
    let bytes = engine.read_callset_capsule(CallsetId(cid)).await?;
    let data = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;
    let (rows, columns) = match args.format {
        ExportFormatArg::ArrowJson => {
            let batch = project_capsule_to_record_batch(&data, &meta.contigs, ann_opt, config)?;
            write_json_output(&args.output, &batch)?;
            (
                u64::try_from(batch.num_rows()).unwrap_or(u64::MAX),
                batch.num_columns(),
            )
        }
        ExportFormatArg::Parquet => {
            let iter = export_arrow_batches(
                &data,
                &meta.contigs,
                ann_opt,
                config,
                DEFAULT_ARROW_BATCH_ROWS,
            );
            let schema = iter.schema();
            let cols = schema.fields().len();
            let mut out = OutputFile::create(&args.output)?;
            let n = write_parquet_batches(&mut out, schema, iter, ParquetExportOptions::default())?;
            out.commit()?;
            (n, cols)
        }
        ExportFormatArg::ArrowIpc => {
            let iter = export_arrow_batches(
                &data,
                &meta.contigs,
                ann_opt,
                config,
                DEFAULT_ARROW_BATCH_ROWS,
            );
            let schema = iter.schema();
            let cols = schema.fields().len();
            let mut out = OutputFile::create(&args.output)?;
            let n = write_arrow_ipc_batches(&mut out, &schema, iter)?;
            out.commit()?;
            (n, cols)
        }
        _ => unreachable_format(args.format)?,
    };
    Ok(export_report(label, rows, columns, &args.output))
}

fn export_report(label: &str, rows: u64, columns: usize, output: &Path) -> serde_json::Value {
    json!({
        "status": "exported",
        "format": label,
        "rows": rows,
        "columns": columns,
        "output": output.display().to_string(),
    })
}

fn write_json_output(path: &Path, batch: &arrow_array::RecordBatch) -> Result<(), CoreError> {
    let mut out = OutputFile::create(path)?;
    out.write_all(record_batch_to_json_string(batch)?.as_bytes())
        .map_err(|e| write_error(path, &e))?;
    out.commit()
}

fn write_error(path: &Path, e: &io::Error) -> CoreError {
    CoreError::Storage(format!("write {}: {e}", path.display()))
}

fn unreachable_format(format: ExportFormatArg) -> Result<(u64, usize), CoreError> {
    Err(CoreError::Codec(format!(
        "unexpected non-Arrow format {format:?} in Arrow exporter"
    )))
}

const fn arrow_format_label(format: ExportFormatArg) -> &'static str {
    match format {
        ExportFormatArg::ArrowJson => "arrow-json",
        ExportFormatArg::Parquet => "parquet",
        ExportFormatArg::ArrowIpc => "arrow-ipc",
        _ => "arrow",
    }
}

fn build_config(args: &ExportArgs) -> Result<ArrowProjectionConfig, CoreError> {
    let mut config = if !args.fields.is_empty() {
        ArrowProjectionConfig {
            columns: parse_arrow_columns(&args.fields)?,
            consequence_filter: None,
            require_all_consequences: false,
        }
    } else if args.callset_id.is_some() {
        ArrowProjectionConfig::default_callset()
    } else {
        ArrowProjectionConfig::cohort_summary()
    };
    if !args.consequence.is_empty() {
        let classes = args
            .consequence
            .iter()
            .copied()
            .map(ConsequenceClass::from)
            .collect();
        config = config.with_consequences(classes);
    }
    Ok(config)
}

fn parse_arrow_columns(fields: &[String]) -> Result<Vec<ArrowColumn>, CoreError> {
    let mut cols = Vec::with_capacity(fields.len());
    for raw in fields {
        let col = match raw.trim().to_ascii_lowercase().as_str() {
            "contig" => ArrowColumn::Contig,
            "pos" | "pos_0based" => ArrowColumn::Pos0Based,
            "allele_uid" | "uid" => ArrowColumn::AlleleUidHex,
            "subject" | "subject_id" => ArrowColumn::SubjectId,
            "dosage" => ArrowColumn::Dosage,
            "gt" => ArrowColumn::Gt,
            "filter" => ArrowColumn::Filter,
            "pass" => ArrowColumn::Pass,
            "gq" => ArrowColumn::Gq,
            "dp" => ArrowColumn::Dp,
            "vaf" => ArrowColumn::Vaf,
            "ps" => ArrowColumn::PhaseSet,
            "m5mc" => ArrowColumn::M5mc,
            "m5hmc" => ArrowColumn::M5hmc,
            "ref" => ArrowColumn::Ref,
            "alt" => ArrowColumn::Alt,
            "ac" => ArrowColumn::Ac,
            "an_non_star" => ArrowColumn::AnNonStar,
            "af" => ArrowColumn::Af,
            "star_ac" => ArrowColumn::StarAc,
            "hom_alt" => ArrowColumn::HomAlt,
            "consequence" => ArrowColumn::Consequence,
            other => {
                return Err(CoreError::Codec(format!(
                    "unknown Arrow export field {other:?}"
                )));
            }
        };
        if !cols.contains(&col) {
            cols.push(col);
        }
    }
    Ok(cols)
}
