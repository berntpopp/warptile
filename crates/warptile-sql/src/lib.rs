//! Apache `DataFusion` SQL `TableProvider` for Warptile (`#31`).
//!
//! Registers four logical SQL tables over any Warptile store (V9 `WMDR`/`WALP`/`WCSP` or legacy
//! v0.2–v0.4):
//! - `variants`: cohort variant summaries with `(contig, pos_0based, pos_1based)` window pruning
//!   and `consequence` `.wtl.ann` bitmap pushdown (`0` `.wtl` tile decodes on pruned windows).
//! - `annotations`: per-allele consequence annotations directly from `.wtl.ann` (`0` `.wtl` tile
//!   decodes).
//! - `subjects`: registered cohort subjects from V9 `WCSP` sample pages / catalog karyotypes with
//!   `subject_id` and `stripe_id` pushdown.
//! - `genotypes`: per-carrier genotype calls with `(contig, pos_0based, pos_1based, subject_id)`
//!   window & stripe pushdown.
#![forbid(unsafe_code)]

mod provider_tables;
mod provider_variants;
mod pushdown;
mod store_ctx;

use std::sync::Arc;

use arrow_array::RecordBatch;
use datafusion::prelude::SessionContext;
use warptile_core::CoreError;

pub use provider_tables::{
    AnnotationsTableProvider, GenotypesTableProvider, SubjectsTableProvider,
};
pub use provider_variants::VariantsTableProvider;
pub use pushdown::{ExtractedPredicates, parse_consequence_name};
pub use store_ctx::{SqlOpenOptions, SqlScanMetrics, SqlScanSnapshot, SqlStoreContext};

/// `DataFusion` SQL query session backed by an opened Warptile store.
pub struct WarptileSqlSession {
    ctx: SessionContext,
    store: Arc<SqlStoreContext>,
}

impl WarptileSqlSession {
    /// Opens an existing Warptile store and registers `variants`, `annotations`, `subjects`, and
    /// `genotypes` in a `DataFusion` [`SessionContext`].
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
        let ctx = SessionContext::new();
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
        Ok(Self { ctx, store })
    }

    /// Executes an arbitrary read-only SQL query against the registered Warptile tables and
    /// collects the resulting Arrow [`RecordBatch`]es.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on SQL parse, planning, or execution errors.
    pub async fn execute_sql(&self, sql: &str) -> Result<Vec<RecordBatch>, CoreError> {
        let df = self
            .ctx
            .sql(sql)
            .await
            .map_err(|e| CoreError::Codec(format!("SQL planning failed: {e}")))?;
        df.collect()
            .await
            .map_err(|e| CoreError::Codec(format!("SQL execution failed: {e}")))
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

/// Formats Arrow [`RecordBatch`]es as tab-separated values with a header row (`NA` for nulls).
///
/// # Errors
/// Returns [`CoreError::Codec`] if an Arrow cell cannot be formatted.
pub fn format_batches_tsv(batches: &[RecordBatch]) -> Result<String, CoreError> {
    use arrow_array::array::Array as _;
    let mut out = String::new();
    let Some(first) = batches.first() else {
        return Ok(out);
    };
    let schema = first.schema();
    for (idx, field) in schema.fields().iter().enumerate() {
        if idx > 0 {
            out.push('\t');
        }
        out.push_str(field.name());
    }
    out.push('\n');
    for batch in batches {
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
                    out.push_str(&text);
                }
            }
            out.push('\n');
        }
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
