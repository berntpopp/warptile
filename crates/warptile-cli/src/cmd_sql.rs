//! `warptile sql`: Apache `DataFusion` SQL query runner over `variants`, `annotations`, `subjects`,
//! and `genotypes` with window/region and `.wtl.ann` consequence-bitmap pushdown (`#31`).
//!
//! - Opens stores through `open_store_for_query` (reader locks, remote shared-state sync,
//!   and pending GDPR erasure checks, `H11`).
//! - Preloads legacy `.wmeta` metadata once per session on pre-V9 stores (`H10`).
//! - Streams batches lazily via `execute_sql_stream` directly into the writers of all formats, also
//!   on standard output, without buffering the full query output in RAM (`M-8`).

#[cfg(feature = "sql")]
use std::collections::BTreeMap;
#[cfg(feature = "sql")]
use std::io::{ErrorKind, Write as _};
#[cfg(feature = "sql")]
use std::path::Path;
#[cfg(feature = "sql")]
use std::sync::Arc;
#[cfg(feature = "sql")]
use std::time::Instant;

#[cfg(feature = "sql")]
use arrow_ipc::writer::FileWriter as ArrowIpcFileWriter;
#[cfg(feature = "sql")]
use parquet::arrow::ArrowWriter;
#[cfg(feature = "sql")]
use parquet::basic::{Compression, ZstdLevel};
#[cfg(feature = "sql")]
use parquet::file::properties::WriterProperties;
use serde_json::Value;
#[cfg(feature = "sql")]
use serde_json::json;
use warptile_core::CoreError;
#[cfg(feature = "sql")]
use warptile_core::{GlobalSubjectId, WindowId};

use crate::args_sql::SqlArgs;
#[cfg(feature = "sql")]
use crate::args_sql::SqlFormatArg;
#[cfg(feature = "sql")]
use crate::cmd_analytics::finish;
#[cfg(feature = "sql")]
use crate::count_basis::warn_about_basis;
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
    let (engine, mut meta, keyring) = open_store_for_query(&args.access).await?;
    warn_about_basis(&engine, false);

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

    let meta_dir = meta
        .annotations_dir()
        .parent()
        .map(std::path::Path::to_path_buf);
    let ctx = warptile_sql::SqlStoreContext::from_opened(
        engine,
        meta.contigs,
        legacy_sites,
        legacy_samples,
        keyring,
        meta_dir,
    )
    .await?;
    let session = warptile_sql::WarptileSqlSession::from_context(Arc::new(ctx))?;
    let mut stream = session.execute_sql_stream(&args.query).await?;
    let schema = stream.schema();

    match args.format {
        SqlFormatArg::Parquet => {
            let out_path = args.out.as_deref().ok_or_else(|| {
                CoreError::Codec("--format parquet requires --out <FILE>".to_owned())
            })?;
            let mut out = OutputFile::create(out_path)?;
            let props = WriterProperties::builder()
                .set_compression(Compression::ZSTD(ZstdLevel::default()))
                .set_max_row_group_row_count(Some(65_536))
                .build();
            let mut writer = ArrowWriter::try_new(&mut out, schema, Some(props))
                .map_err(|e| CoreError::Codec(format!("init Parquet writer: {e}")))?;
            let mut total_rows = 0_usize;
            while let Some(batch) = stream.next_batch().await {
                let batch = batch?;
                total_rows = total_rows.saturating_add(batch.num_rows());
                writer
                    .write(&batch)
                    .map_err(|e| CoreError::Codec(format!("write Parquet batch: {e}")))?;
            }
            writer
                .close()
                .map_err(|e| CoreError::Codec(format!("close Parquet writer: {e}")))?;
            out.commit()?;
            let status = json!({
                "status": "ok",
                "format": "parquet",
                "rows": total_rows,
                "out": out_path.display().to_string(),
                "pushdown": session.metrics(),
            });
            Ok(finish(status, started, (0, 0)))
        }
        SqlFormatArg::ArrowIpc => {
            let out_path = args.out.as_deref().ok_or_else(|| {
                CoreError::Codec("--format arrow-ipc requires --out <FILE>".to_owned())
            })?;
            let mut out = OutputFile::create(out_path)?;
            let mut writer = ArrowIpcFileWriter::try_new(&mut out, &schema)
                .map_err(|e| CoreError::Codec(format!("init Arrow IPC writer: {e}")))?;
            let mut total_rows = 0_usize;
            while let Some(batch) = stream.next_batch().await {
                let batch = batch?;
                total_rows = total_rows.saturating_add(batch.num_rows());
                writer
                    .write(&batch)
                    .map_err(|e| CoreError::Codec(format!("write Arrow IPC batch: {e}")))?;
            }
            writer
                .finish()
                .map_err(|e| CoreError::Codec(format!("finish Arrow IPC writer: {e}")))?;
            drop(writer);
            out.commit()?;
            let status = json!({
                "status": "ok",
                "format": "arrow-ipc",
                "rows": total_rows,
                "out": out_path.display().to_string(),
                "pushdown": session.metrics(),
            });
            Ok(finish(status, started, (0, 0)))
        }
        SqlFormatArg::Tsv | SqlFormatArg::Json => {
            let (format, rows) = write_text(args, &mut stream, || json!(session.metrics())).await?;
            let status = json!({
                "status": "ok",
                "format": format,
                "rows": rows,
                "out": args.out.as_ref().map(|path| path.display().to_string()),
                "pushdown": session.metrics(),
            });
            Ok(finish(status, started, (0, 0)))
        }
    }
}

/// Writes the rows as `TSV` or `JSON` while they arrive, to `--out` or to standard output. Returns
/// the format and the number of rows.
#[cfg(feature = "sql")]
async fn write_text(
    args: &SqlArgs,
    stream: &mut warptile_sql::SqlBatchStream,
    pushdown: impl Fn() -> Value,
) -> Result<(&'static str, usize), CoreError> {
    let is_json = args.format == SqlFormatArg::Json;
    let format = if is_json { "json" } else { "tsv" };
    let path = args.out.as_deref().unwrap_or_else(|| Path::new("-"));
    let mut out = OutputFile::create(path)?;
    let mut total_rows = 0_usize;
    let mut text = if is_json {
        "{\n  \"rows\": [".to_owned()
    } else {
        warptile_sql::format_tsv_header(&stream.schema())
    };
    let mut is_done = false;
    loop {
        let mut written = out.write_all(text.as_bytes());
        if is_done {
            written = written.and_then(|()| out.flush());
        }
        match written {
            // A reader of standard output that stops early, such as `head`, is no error.
            Err(e) if args.out.is_none() && e.kind() == ErrorKind::BrokenPipe => break,
            written => written.map_err(|e| CoreError::Storage(format!("write {e}")))?,
        }
        if is_done {
            out.commit()?;
            break;
        }
        text.clear();
        match stream.next_batch().await.transpose()? {
            Some(batch) if is_json => {
                for row in warptile_sql::format_batches_json(&[batch])? {
                    text.push_str(if total_rows == 0 { "\n    " } else { ",\n    " });
                    text.push_str(&row.to_string());
                    total_rows = total_rows.saturating_add(1);
                }
            }
            Some(batch) => {
                total_rows = total_rows.saturating_add(batch.num_rows());
                warptile_sql::append_batch_tsv_rows(&batch, &mut text)?;
            }
            None => {
                is_done = true;
                if is_json {
                    let end = json!({
                        "status": "ok",
                        "format": format,
                        "row_count": total_rows,
                        "pushdown": pushdown(),
                    });
                    let end = serde_json::to_string_pretty(&end)
                        .map_err(|e| CoreError::Codec(format!("encode SQL JSON: {e}")))?;
                    text.push_str("\n  ],");
                    text.push_str(end.trim_start_matches('{'));
                    text.push('\n');
                }
            }
        }
    }
    Ok((format, total_rows))
}

/// Fallback when compiled with `--no-default-features` (without `sql`).
#[cfg(not(feature = "sql"))]
#[expect(
    clippy::unused_async,
    reason = "signature must match the `sql` build, which awaits"
)]
pub async fn run_sql(_args: &SqlArgs) -> Result<Value, CoreError> {
    Err(CoreError::Codec(
        "warptile was built without the `sql` (DataFusion) feature; rebuild with `--features sql`"
            .to_owned(),
    ))
}
