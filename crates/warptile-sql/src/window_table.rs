//! Tables whose rows are read window by window, several windows at once.

use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::{ArrayRef, RecordBatch, RecordBatchOptions};
use arrow_schema::SchemaRef;
use datafusion::arrow::compute::concat_batches;
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::physical_plan::ExecutionPlan;
use rayon::prelude::*;
use tokio::sync::mpsc::Sender;
use warptile_core::{CoreError, WindowId};
use warptile_io::DEFAULT_ARROW_BATCH_ROWS;

use crate::pushdown::ExtractedPredicates;
use crate::store_ctx::{LegacyWindowSites, SqlStoreContext};
use crate::stream_exec::WarptileScanExec;

/// Windows read at once, per thread.
const WINDOWS_PER_THREAD: usize = 2;
/// Rows up to which several windows are read at once, going by the largest window so far.
const ROWS_AT_ONCE: usize = 1 << 22;

/// A table that is read window by window.
pub(crate) trait WindowTable: Send + Sync + 'static {
    /// Rows of one window.
    type Rows: Send;

    fn store(&self) -> &SqlStoreContext;

    fn predicates(&self) -> &ExtractedPredicates;

    /// Whether `window` can have rows, as far as that is known before its metadata is read.
    fn can_match(&self, _window: WindowId) -> Result<bool, CoreError> {
        Ok(true)
    }

    /// Reads the rows of `window` that the predicates accept, for the columns of `schema`. `sites`
    /// has the metadata of its alleles.
    fn read(
        &self,
        window: WindowId,
        sites: Arc<LegacyWindowSites>,
        schema: &SchemaRef,
    ) -> Result<Self::Rows, CoreError>;

    fn len(rows: &Self::Rows) -> usize;

    /// The column `name` of some rows. `None` if there is no such column.
    fn column(&self, name: &str, rows: &Self::Rows, range: Range<usize>) -> Option<ArrayRef>;
}

/// Plan that reads `table` when it is executed, and nothing before (`H9`). `schema` has the selected
/// columns; others are not computed.
pub(crate) fn scan_windows(
    name: &'static str,
    schema: SchemaRef,
    limit: Option<usize>,
    table: impl WindowTable,
) -> Arc<dyn ExecutionPlan> {
    let table = Arc::new(table);
    let columns = Arc::clone(&schema);
    let producer = Arc::new(move |tx| {
        let (table, columns) = (Arc::clone(&table), Arc::clone(&columns));
        Box::pin(async move { stream(&*table, &columns, limit, tx).await }) as _
    });
    Arc::new(WarptileScanExec::new(name, schema, producer))
}

async fn stream<T: WindowTable>(
    table: &T,
    schema: &SchemaRef,
    limit: Option<usize>,
    tx: Sender<DfResult<RecordBatch>>,
) -> DfResult<()> {
    let failed = |e: CoreError| DataFusionError::Execution(e.to_string());
    let (store, preds) = (table.store(), table.predicates());
    let count = |n: usize| u64::try_from(n).unwrap_or(u64::MAX);
    let mut windows = store.all_windows();
    let total = count(windows.len());
    let metrics = &store.metrics;
    metrics.windows_total.fetch_add(total, Ordering::Relaxed);
    let mut left = limit.unwrap_or(usize::MAX);
    if preds.unsatisfiable || left == 0 {
        return Ok(());
    }
    windows.retain(|&window| preds.matches_window(window, &store.contigs));
    let pruned = total.saturating_sub(count(windows.len()));
    let metric = &metrics.windows_pruned_region;
    metric.fetch_add(pruned, Ordering::Relaxed);

    let most = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
    // A query with a limit often needs few windows, so the first step is small.
    let (mut at_once, mut largest) = (1_usize, 1_usize);
    let mut last_page = None;
    // Full batches, since the planner may reorder those of a filtered table.
    let (mut pending, mut pending_rows) = (Vec::new(), 0_usize);
    let mut windows = windows.into_iter().peekable();
    while windows.peek().is_some() {
        let mut step = Vec::with_capacity(at_once);
        for window in windows.by_ref().take(at_once) {
            if !table.can_match(window).map_err(failed)? {
                continue;
            }
            let sites = store.sites_near(window, &mut last_page).await;
            step.push((window, sites.map_err(failed)?));
        }
        // No thread of the pool may wait for the receiver, which can wait for another table.
        let read = step
            .into_par_iter()
            .map(|(window, sites)| table.read(window, sites, schema))
            .collect::<Result<Vec<T::Rows>, CoreError>>()
            .map_err(failed)?;
        for rows in read {
            let len = T::len(&rows);
            largest = largest.max(len);
            let mut start = 0_usize;
            while start < len && left > 0 {
                let end = len.min(start.saturating_add(DEFAULT_ARROW_BATCH_ROWS.min(left)));
                pending.push(batch(table, schema, &rows, start..end)?);
                let added = end.saturating_sub(start);
                pending_rows = pending_rows.saturating_add(added);
                left = left.saturating_sub(added);
                start = end;
                if pending_rows >= DEFAULT_ARROW_BATCH_ROWS {
                    let full = concat_batches(schema, &std::mem::take(&mut pending))?;
                    pending_rows = 0;
                    if tx.send(Ok(full)).await.is_err() {
                        return Ok(());
                    }
                }
            }
        }
        if left == 0 {
            break;
        }
        let affordable = ROWS_AT_ONCE.checked_div(largest).unwrap_or(1).max(1);
        at_once = at_once.saturating_mul(2).min(most).min(affordable);
    }
    if pending_rows > 0 {
        let _ = tx.send(Ok(concat_batches(schema, &pending)?)).await;
    }
    Ok(())
}

/// Rows `range` of `rows`. Without columns, as for `count(*)`, a batch still has its length.
fn batch<T: WindowTable>(
    table: &T,
    schema: &SchemaRef,
    rows: &T::Rows,
    range: Range<usize>,
) -> DfResult<RecordBatch> {
    let options = RecordBatchOptions::new().with_row_count(Some(range.len()));
    let columns = schema.fields().iter().map(|field| {
        let column = table.column(field.name(), rows, range.clone());
        column.ok_or_else(|| DataFusionError::Internal(format!("no column {}", field.name())))
    });
    let columns = columns.collect::<DfResult<Vec<ArrayRef>>>()?;
    RecordBatch::try_new_with_options(Arc::clone(schema), columns, &options)
        .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))
}
