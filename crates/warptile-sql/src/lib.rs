//! Apache `DataFusion` SQL `TableProvider` for Warptile (`#31`).
//!
//! Registers four read-only logical SQL tables over any Warptile store (V9 `WMDR`/`WALP`/`WCSP`
//! or legacy v0.2–v0.4):
//! - `variants`: cohort variant summaries with `(contig, pos_0based, pos_1based)` window pruning
//!   and `consequence` `.wtl.ann` bitmap pushdown (`0` `.wtl` tile decodes on pruned windows).
//! - `annotations`: normalized per-`(allele, consequence)` annotations directly from `.wtl.ann`
//!   (`0` `.wtl` tile decodes).
//! - `subjects`: registered cohort subjects from V9 `WCSP` sample pages / preloaded legacy
//!   metadata with `subject_id` and `stripe_id` pushdown.
//! - `genotypes`: per-carrier genotype calls with `(contig, pos_0based, pos_1based, subject_id,
//!   stripe_id)` window & stripe pushdown.
//!
//! Security contract (`H8`): DDL, DML, `COPY`, `CREATE EXTERNAL TABLE`, and `SET` statements are
//! strictly disabled via `SQLOptions`.
#![forbid(unsafe_code)]

mod provider_genotypes;
pub mod provider_meth;
mod provider_repeats;
mod provider_tables;
mod provider_variants;
mod pushdown;
mod store_ctx;
mod stream_exec;
mod window_table;

use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use datafusion::common::human_readable_size;
use datafusion::error::DataFusionError;
use datafusion::execution::SendableRecordBatchStream;
use datafusion::execution::disk_manager::{DiskManagerBuilder, DiskManagerMode};
use datafusion::execution::memory_pool::FairSpillPool;
use datafusion::execution::runtime_env::RuntimeEnvBuilder;
use datafusion::prelude::{SQLOptions, SessionConfig, SessionContext};
use warptile_analytics::half_of_free_memory;
use warptile_core::CoreError;

pub use provider_genotypes::GenotypesTableProvider;
pub use provider_meth::{
    MethylationSitesTableProvider, MethylationTableProvider, methylation_schema,
    methylation_sites_schema, register_meth_tables,
};
pub use provider_repeats::RepeatsTableProvider;
pub use provider_tables::{AnnotationsTableProvider, SubjectsTableProvider};
pub use provider_variants::VariantsTableProvider;
pub use pushdown::{ExtractedPredicates, parse_consequence_name};
pub use store_ctx::{
    LegacySampleNames, LegacyWindowSites, SqlOpenOptions, SqlScanMetrics, SqlScanSnapshot,
    SqlStoreContext,
};

/// Strict read-only `DataFusion` SQL execution options disabling DDL, DML, `COPY`, and statements.
fn readonly_sql_options() -> SQLOptions {
    SQLOptions::new()
        .with_allow_ddl(false)
        .with_allow_dml(false)
        .with_allow_statements(false)
}

/// Memory of a session. Large sorts and groupings of a plaintext store continue in temporary files
/// that only the owner can read; those of an encrypted store never leave the memory.
#[derive(Clone, Copy)]
struct MemoryLimit {
    bytes: usize,
    encrypted: bool,
}

impl MemoryLimit {
    fn context(self) -> Result<SessionContext, CoreError> {
        let mode = if self.encrypted {
            DiskManagerMode::Disabled
        } else {
            DiskManagerMode::OsTmpDirectory
        };
        let runtime = RuntimeEnvBuilder::new()
            .with_memory_pool(Arc::new(FairSpillPool::new(self.bytes)))
            .with_disk_manager_builder(DiskManagerBuilder::default().with_mode(mode))
            .build_arc()
            .map_err(|e| CoreError::Codec(format!("limit SQL memory: {e}")))?;
        let config = SessionConfig::new();
        Ok(SessionContext::new_with_config_rt(config, runtime))
    }

    /// Error of a query, which tells what to do if the memory was not enough.
    fn error(self, what: &str, e: &DataFusionError) -> CoreError {
        let root = e.find_root();
        if !matches!(root, DataFusionError::ResourcesExhausted(_)) {
            return CoreError::Codec(format!("{what}: {e}"));
        }
        let limit = human_readable_size(self.bytes);
        let reason = if self.encrypted {
            " The store is encrypted, so the query cannot continue in temporary files."
        } else {
            ""
        };
        CoreError::Codec(format!(
            "{what}: the query needs more than its memory limit of {limit} (half of the free \
             memory).{reason} Select a smaller region, fewer people or fewer columns, leave out \
             ORDER BY, or free more memory. {root}"
        ))
    }
}

/// Streaming cursor over `DataFusion` SQL output [`RecordBatch`]es (`M-8`).
pub struct SqlBatchStream {
    schema: SchemaRef,
    inner: SendableRecordBatchStream,
    memory: MemoryLimit,
}

impl SqlBatchStream {
    /// Output Arrow schema of the SQL query (available even if the query yields 0 rows).
    #[must_use]
    pub fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    /// Pulls the next bounded [`RecordBatch`] from the stream without buffering the whole result.
    pub async fn next_batch(&mut self) -> Option<Result<RecordBatch, CoreError>> {
        std::future::poll_fn(|cx| futures_core::Stream::poll_next(self.inner.as_mut(), cx))
            .await
            .map(|res| res.map_err(|e| self.memory.error("SQL stream error", &e)))
    }
}

/// `DataFusion` SQL query session backed by an opened Warptile store.
pub struct WarptileSqlSession {
    ctx: SessionContext,
    memory: MemoryLimit,
    store: Arc<SqlStoreContext>,
}

impl WarptileSqlSession {
    /// Opens an existing Warptile store and registers `variants`, `annotations`, `subjects`, and
    /// `genotypes` in a read-only `DataFusion` [`SessionContext`].
    ///
    /// # Errors
    /// Returns [`CoreError`] if the store does not exist, has a pending GDPR erasure, or fails
    /// catalog initialization.
    pub async fn open(store_uri: &str, options: SqlOpenOptions) -> Result<Self, CoreError> {
        let store = Arc::new(SqlStoreContext::open(store_uri, options).await?);
        Self::from_context(store)
    }

    /// Wraps an already-opened [`SqlStoreContext`] into a `DataFusion` SQL session.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if table registration fails.
    pub fn from_context(store: Arc<SqlStoreContext>) -> Result<Self, CoreError> {
        let limit = usize::try_from(half_of_free_memory()).unwrap_or(usize::MAX);
        Self::with_memory_limit(store, limit)
    }

    /// Like [`Self::from_context`], with a limit of `bytes` instead of half of the free memory.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if table registration fails.
    pub fn with_memory_limit(store: Arc<SqlStoreContext>, bytes: usize) -> Result<Self, CoreError> {
        let encrypted = store.keyring().is_some();
        let memory = MemoryLimit { bytes, encrypted };
        let ctx = memory.context()?;
        let register = |name: &str, provider: Arc<dyn datafusion::catalog::TableProvider>| {
            ctx.register_table(name, provider)
                .map_err(|e| CoreError::Codec(format!("register SQL table {name}: {e}")))?;
            Ok::<(), CoreError>(())
        };
        register(
            "variants",
            Arc::new(VariantsTableProvider::new(Arc::clone(&store))),
        )?;
        register(
            "annotations",
            Arc::new(AnnotationsTableProvider::new(Arc::clone(&store))),
        )?;
        register(
            "subjects",
            Arc::new(SubjectsTableProvider::new(Arc::clone(&store))),
        )?;
        register(
            "genotypes",
            Arc::new(GenotypesTableProvider::new(Arc::clone(&store))),
        )?;
        register(
            "repeats",
            Arc::new(RepeatsTableProvider::new(Arc::clone(&store))),
        )?;
        register_meth_tables(
            &ctx,
            Arc::clone(&store),
            store.meta_dir().map(std::path::Path::to_path_buf),
            store.keyring().cloned(),
        )?;
        Ok(Self { ctx, memory, store })
    }

    /// Executes a read-only SQL query and returns a lazy [`SqlBatchStream`] (constant RAM for
    /// streaming Parquet, Arrow IPC, and TSV `--out` exports, `M-8`).
    ///
    /// Rejects DDL, DML, `COPY`, `CREATE EXTERNAL TABLE`, and `SET` statements (`H8`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on disallowed statements or SQL parse/planning errors.
    pub async fn execute_sql_stream(&self, sql: &str) -> Result<SqlBatchStream, CoreError> {
        let df = self
            .ctx
            .sql_with_options(sql, readonly_sql_options())
            .await
            .map_err(|e| CoreError::Codec(format!("SQL planning failed: {e}")))?;
        let schema: SchemaRef = Arc::new(df.schema().as_arrow().clone());
        let inner = df
            .execute_stream()
            .await
            .map_err(|e| self.memory.error("SQL execution failed", &e))?;
        let memory = self.memory;
        Ok(SqlBatchStream {
            schema,
            inner,
            memory,
        })
    }

    /// Executes a read-only SQL query against the registered Warptile tables and returns the
    /// output Arrow [`SchemaRef`] alongside all collected [`RecordBatch`]es (preserving schema
    /// even when 0 rows match).
    ///
    /// Rejects DDL, DML, `COPY`, `CREATE EXTERNAL TABLE`, and `SET` statements (`H8`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on disallowed statements or SQL parse/planning/execution
    /// errors.
    pub async fn execute_sql_with_schema(
        &self,
        sql: &str,
    ) -> Result<(SchemaRef, Vec<RecordBatch>), CoreError> {
        let df = self
            .ctx
            .sql_with_options(sql, readonly_sql_options())
            .await
            .map_err(|e| CoreError::Codec(format!("SQL planning failed: {e}")))?;
        let schema: SchemaRef = Arc::new(df.schema().as_arrow().clone());
        let batches = df
            .collect()
            .await
            .map_err(|e| self.memory.error("SQL execution failed", &e))?;
        Ok((schema, batches))
    }

    /// Executes a read-only SQL query against the registered Warptile tables and collects the
    /// resulting Arrow [`RecordBatch`]es.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on disallowed statements or SQL parse/planning/execution
    /// errors.
    pub async fn execute_sql(&self, sql: &str) -> Result<Vec<RecordBatch>, CoreError> {
        Ok(self.execute_sql_with_schema(sql).await?.1)
    }

    /// Returns cumulative pushdown & tile-decode telemetry for this session.
    #[must_use]
    pub fn metrics(&self) -> SqlScanSnapshot {
        self.store.metrics.snapshot()
    }

    /// Resets cumulative pushdown telemetry counters to zero.
    pub fn reset_metrics(&self) {
        self.store.metrics.reset();
    }

    /// Returns the underlying `DataFusion` [`SessionContext`] for advanced library embedders.
    #[must_use]
    pub const fn session_context(&self) -> &SessionContext {
        &self.ctx
    }

    /// Returns the underlying [`SqlStoreContext`].
    #[must_use]
    pub const fn store_context(&self) -> &Arc<SqlStoreContext> {
        &self.store
    }
}

/// Formats only the TSV header line for `schema`.
#[must_use]
pub fn format_tsv_header(schema: &SchemaRef) -> String {
    let mut out = String::new();
    for (idx, field) in schema.fields().iter().enumerate() {
        if idx > 0 {
            out.push('\t');
        }
        push_tsv_cell(field.name(), &mut out);
    }
    if !schema.fields().is_empty() {
        out.push('\n');
    }
    out
}

/// Writes tabs, line breaks and backslashes as `\t`, `\n`, `\r` and `\\`, so that a cell stays one cell.
fn push_tsv_cell(text: &str, out: &mut String) {
    for c in text.chars() {
        match c {
            '\\' => out.push_str("\\\\"),
            '\t' => out.push_str("\\t"),
            '\n' => out.push_str("\\n"),
            '\r' => out.push_str("\\r"),
            c => out.push(c),
        }
    }
}

/// Appends TSV data rows for a single [`RecordBatch`] into `out` (`M-8` streaming TSV writer).
///
/// # Errors
/// Returns [`CoreError::Codec`] if an Arrow cell cannot be formatted.
pub fn append_batch_tsv_rows(batch: &RecordBatch, out: &mut String) -> Result<(), CoreError> {
    use arrow_array::array::Array as _;
    for row in 0..batch.num_rows() {
        for col in 0..batch.num_columns() {
            if col > 0 {
                out.push('\t');
            }
            let arr = batch.column(col);
            if arr.is_null(row) {
                out.push_str("NA");
            } else {
                let text =
                    datafusion::arrow::util::display::array_value_to_string(arr.as_ref(), row)
                        .map_err(|e| CoreError::Codec(format!("format Arrow cell: {e}")))?;
                push_tsv_cell(&text, out);
            }
        }
        out.push('\n');
    }
    Ok(())
}

/// Formats Arrow [`RecordBatch`]es as tab-separated values with a header row (`NA` for nulls),
/// preserving column headers even when `batches` is empty (`schema` is used).
///
/// # Errors
/// Returns [`CoreError::Codec`] if an Arrow cell cannot be formatted.
pub fn format_batches_tsv(
    schema: &SchemaRef,
    batches: &[RecordBatch],
) -> Result<String, CoreError> {
    let mut out = format_tsv_header(schema);
    for batch in batches {
        append_batch_tsv_rows(batch, &mut out)?;
    }
    Ok(out)
}

/// Formats Arrow [`RecordBatch`]es as JSON objects (one per row).
///
/// # Errors
/// Returns [`CoreError::Codec`] if an Arrow cell cannot be converted.
pub fn format_batches_json(batches: &[RecordBatch]) -> Result<Vec<serde_json::Value>, CoreError> {
    let mut rows = Vec::new();
    for batch in batches {
        let schema = batch.schema();
        for row in 0..batch.num_rows() {
            let mut obj = serde_json::Map::new();
            for (col, field) in schema.fields().iter().enumerate() {
                let arr = batch.column(col);
                obj.insert(field.name().clone(), cell_to_json(arr.as_ref(), row)?);
            }
            rows.push(serde_json::Value::Object(obj));
        }
    }
    Ok(rows)
}

fn cell_to_json(arr: &dyn arrow_array::Array, row: usize) -> Result<serde_json::Value, CoreError> {
    use arrow_array::{
        BooleanArray, Float32Array, Float64Array, Int32Array, Int64Array, StringArray, UInt8Array,
        UInt16Array, UInt32Array, UInt64Array,
    };
    use serde_json::json;
    if arr.is_null(row) {
        return Ok(serde_json::Value::Null);
    }
    if let Some(a) = arr.as_any().downcast_ref::<StringArray>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<UInt64Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<UInt32Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<UInt16Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<UInt8Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<Int64Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<Int32Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<Float64Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<Float32Array>() {
        return Ok(json!(a.value(row)));
    }
    if let Some(a) = arr.as_any().downcast_ref::<BooleanArray>() {
        return Ok(json!(a.value(row)));
    }
    let text = datafusion::arrow::util::display::array_value_to_string(arr, row)
        .map_err(|e| CoreError::Codec(format!("format Arrow cell: {e}")))?;
    Ok(serde_json::Value::String(text))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn tabs_and_line_breaks_stay_in_their_cell() {
        let values: arrow_array::ArrayRef =
            Arc::new(arrow_array::StringArray::from(vec!["a\tb\r\nc", "d\\t"]));
        let batch = RecordBatch::try_from_iter([("x\ty", values.clone()), ("z", values)]).unwrap();
        let text = format_batches_tsv(&batch.schema(), &[batch]).unwrap();
        assert_eq!(
            text,
            "x\\ty\tz\na\\tb\\r\\nc\ta\\tb\\r\\nc\nd\\\\t\td\\\\t\n"
        );
    }
}
