//! `warptile sql`: Apache `DataFusion` SQL query runner over `variants`, `annotations`, `subjects`,
//! and `genotypes` with window/region and `.wtl.ann` consequence-bitmap pushdown (`#31`).
//!
//! Opens stores through `open_store_for_query` (enforcing reader locks, remote shared-state sync,
//! and pending GDPR erasure checks, `H11`) and preloads legacy `.wmeta` metadata once per session
//! on pre-V9 stores (`H10`).

#[cfg(feature = "sql")]
use std::collections::BTreeMap;
#[cfg(feature = "sql")]
use std::io::Write as _;
#[cfg(feature = "sql")]
use std::sync::Arc;
#[cfg(feature = "sql")]
use std::time::Instant;

#[cfg(feature = "sql")]
use arrow_array::RecordBatch;
use serde_json::Value;
#[cfg(feature = "sql")]
use serde_json::json;
use warptile_core::CoreError;
#[cfg(feature = "sql")]
use warptile_core::{GlobalSubjectId, WindowId};
#[cfg(feature = "sql")]
use warptile_io::{ParquetExportOptions, write_arrow_ipc_batches, write_parquet_batches};

use crate::args_sql::SqlArgs;
#[cfg(feature = "sql")]
use crate::args_sql::SqlFormatArg;
#[cfg(feature = "sql")]
use crate::cmd_analytics::finish;
#[cfg(feature = "sql")]
use crate::output::OutputFile;
#[cfg(feature = "sql")]
use crate::store_open::open_store_for_query;

/// Executes `warptile sql` against a local or remote Warptile store.
///
/// # Errors
/// Returns [`CoreError::Codec`] when built without the `sql` feature, on invalid or disallowed
/// SQL, or when binary output formats omit `--out`.
#[cfg(feature = "sql")]
#[allow(clippy::too_many_lines)]
pub async fn run_sql(args: &SqlArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    // H11: Open through guarded `open_store_for_query` (reader lock + shared files + erasure).
    let (engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;

    // H10: On pre-V9 stores lacking WALP/WCSP, preload binary `alleles.wmeta` & `SampleTable`
    // once per session so SQL returns real REF/ALT bases and sample names.
    let (legacy_sites, legacy_samples) = if engine.has_catalog_metadata() {
        (None, None)
    } else {
        meta.ensure_alleles_loaded()?;
        meta.ensure_samples_loaded()?;
        let mut by_win: warptile_sql::LegacyWindowSites = BTreeMap::new();
        for site in meta.sorted_sites()? {
            let win = WindowId::from_linear_pos(site.contig, site.pos_0based).0;
            by_win
                .entry(win)
                .or_default()
                .insert(site.allele_uid, site.clone());
        }
        let samples: warptile_sql::LegacySampleNames = meta
            .samples
            .iter()
            .map(|(id, entry)| (GlobalSubjectId(id), entry.name().to_owned()))
            .collect();
        (Some(by_win), Some(samples))
    };

    let ctx = warptile_sql::SqlStoreContext::from_opened(
        engine,
        meta.contigs,
        legacy_sites,
        legacy_samples,
    )
    .await?;
    let session = warptile_sql::WarptileSqlSession::from_context(Arc::new(ctx))?;
    let (schema, batches) = session.execute_sql_with_schema(&args.query).await?;
    let metrics = session.metrics();
    let total_rows: usize = batches.iter().map(RecordBatch::num_rows).sum();

    match args.format {
        SqlFormatArg::Parquet | SqlFormatArg::ArrowIpc => {
            let out_path = args.out.as_deref().ok_or_else(|| {
                CoreError::Codec(
                    "--format parquet and --format arrow-ipc require --out <FILE>".to_owned(),
                )
            })?;
            let mut out = OutputFile::create(out_path)?;
            let iter = batches.into_iter().map(Ok);
            if args.format == SqlFormatArg::Parquet {
                write_parquet_batches(&mut out, schema, iter, ParquetExportOptions::default())?;
            } else {
                write_arrow_ipc_batches(&mut out, &schema, iter)?;
            }
            out.commit()?;
            let status = json!({
                "status": "ok",
                "format": if args.format == SqlFormatArg::Parquet { "parquet" } else { "arrow-ipc" },
                "rows": total_rows,
                "out": out_path.display().to_string(),
                "pushdown": metrics,
            });
            Ok(finish(status, started, (0, 0)))
        }
        SqlFormatArg::Tsv => {
            let tsv = warptile_sql::format_batches_tsv(&schema, &batches)?;
            if let Some(out_path) = &args.out {
                let mut out = OutputFile::create(out_path)?;
                out.write_all(tsv.as_bytes()).map_err(|e| {
                    CoreError::Storage(format!("write {}: {e}", out_path.display()))
                })?;
                out.commit()?;
                let status = json!({
                    "status": "ok",
                    "format": "tsv",
                    "rows": total_rows,
                    "out": out_path.display().to_string(),
                    "pushdown": metrics,
                });
                Ok(finish(status, started, (0, 0)))
            } else {
                Ok(Value::String(tsv))
            }
        }
        SqlFormatArg::Json => {
            let rows = warptile_sql::format_batches_json(&batches)?;
            let result = json!({
                "status": "ok",
                "format": "json",
                "row_count": total_rows,
                "rows": rows,
                "pushdown": metrics,
            });
            if let Some(out_path) = &args.out {
                let text = serde_json::to_string_pretty(&result)
                    .map_err(|e| CoreError::Codec(format!("encode SQL JSON: {e}")))?;
                let mut out = OutputFile::create(out_path)?;
                out.write_all(text.as_bytes()).map_err(|e| {
                    CoreError::Storage(format!("write {}: {e}", out_path.display()))
                })?;
                out.commit()?;
                let status = json!({
                    "status": "ok",
                    "format": "json",
                    "rows": total_rows,
                    "out": out_path.display().to_string(),
                    "pushdown": metrics,
                });
                Ok(finish(status, started, (0, 0)))
            } else {
                Ok(finish(result, started, (0, 0)))
            }
        }
    }
}

/// Fallback when compiled with `--no-default-features` (without `sql`).
#[cfg(not(feature = "sql"))]
pub async fn run_sql(_args: &SqlArgs) -> Result<Value, CoreError> {
    Err(CoreError::Codec(
        "warptile was built without the `sql` (DataFusion) feature; rebuild with `--features sql`"
            .to_owned(),
    ))
}
