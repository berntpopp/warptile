//! `warptile sql`: Apache `DataFusion` SQL query runner over `variants`, `annotations`, `subjects`,
//! and `genotypes` with window/region and `.wtl.ann` consequence-bitmap pushdown (`#31`).

#[cfg(feature = "sql")]
use std::io::Write as _;
#[cfg(feature = "sql")]
use std::time::Instant;

#[cfg(feature = "sql")]
use arrow_array::RecordBatch;
use serde_json::Value;
#[cfg(feature = "sql")]
use serde_json::json;
use warptile_core::CoreError;
#[cfg(feature = "sql")]
use warptile_io::{ParquetExportOptions, write_arrow_ipc_batches, write_parquet_batches};

use crate::args_sql::SqlArgs;
#[cfg(feature = "sql")]
use crate::args_sql::SqlFormatArg;
#[cfg(feature = "sql")]
use crate::cmd_analytics::finish;
#[cfg(feature = "sql")]
use crate::output::OutputFile;

/// Executes `warptile sql` against a local or remote Warptile store.
///
/// # Errors
/// Returns [`CoreError::Codec`] when built without the `sql` feature, on invalid SQL, or when
/// binary output formats omit `--out`.
#[cfg(feature = "sql")]
pub async fn run_sql(args: &SqlArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let opts = warptile_sql::SqlOpenOptions {
        local_state_dir: args.access.local_state_dir.clone(),
        keyring: args.access.keyring.clone(),
        plaintext: args.access.plaintext,
    };
    let session = warptile_sql::WarptileSqlSession::open(&args.access.store, opts).await?;
    let batches = session.execute_sql(&args.query).await?;
    let metrics = session.metrics();
    let total_rows: usize = batches.iter().map(RecordBatch::num_rows).sum();

    match args.format {
        SqlFormatArg::Parquet | SqlFormatArg::ArrowIpc => {
            let out_path = args.out.as_deref().ok_or_else(|| {
                CoreError::Codec(
                    "--format parquet and --format arrow-ipc require --out <FILE>".to_owned(),
                )
            })?;
            let schema = batches.first().map_or_else(
                || std::sync::Arc::new(arrow_schema::Schema::empty()),
                RecordBatch::schema,
            );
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
            let tsv = warptile_sql::format_batches_tsv(&batches)?;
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
