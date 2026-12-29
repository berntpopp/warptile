//! Streaming `DataFusion` [`ExecutionPlan`] backed by [`RecordBatchReceiverStreamBuilder`] (`H9`).
//!
//! Ensures `TableProvider::scan()` performs **zero** catalog/tile I/O (so `EXPLAIN` touches zero
//! windows/tiles) and streams bounded [`RecordBatch`] chunks lazily with Arrow column projection
//! (preventing 32-bit Arrow string offset overflow on `>16.8M`-row cohorts).

use std::fmt;
use std::future::Future;
use std::pin::Pin;
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use datafusion::common::tree_node::TreeNodeRecursion;
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::execution::{SendableRecordBatchStream, TaskContext};
use datafusion::physical_expr::{EquivalenceProperties, PhysicalExpr};
use datafusion::physical_plan::execution_plan::{Boundedness, EmissionType};
use datafusion::physical_plan::stream::RecordBatchReceiverStreamBuilder;
use datafusion::physical_plan::{
    DisplayAs, DisplayFormatType, ExecutionPlan, Partitioning, PlanProperties,
};
use tokio::sync::mpsc::Sender;

/// Bounded channel capacity (number of in-flight `RecordBatch`es between producer and consumer).
const STREAM_CHANNEL_CAPACITY: usize = 4;

/// Async producer function invoked strictly inside [`ExecutionPlan::execute`].
pub(crate) type StreamProducer = Arc<
    dyn Fn(
            Sender<DfResult<RecordBatch>>,
        ) -> Pin<Box<dyn Future<Output = DfResult<()>> + Send + 'static>>
        + Send
        + Sync,
>;

/// Lazy, streaming `DataFusion` [`ExecutionPlan`] for a Warptile logical SQL table.
pub(crate) struct WarptileScanExec {
    table_name: &'static str,
    projected_schema: SchemaRef,
    properties: Arc<PlanProperties>,
    producer: StreamProducer,
}

impl fmt::Debug for WarptileScanExec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("WarptileScanExec")
            .field("table_name", &self.table_name)
            .field("columns", &self.projected_schema.fields().len())
            .finish_non_exhaustive()
    }
}

impl WarptileScanExec {
    pub(crate) fn new(
        table_name: &'static str,
        projected_schema: SchemaRef,
        producer: StreamProducer,
    ) -> Self {
        let properties = Arc::new(PlanProperties::new(
            EquivalenceProperties::new(Arc::clone(&projected_schema)),
            Partitioning::UnknownPartitioning(1),
            EmissionType::Incremental,
            Boundedness::Bounded,
        ));
        Self {
            table_name,
            projected_schema,
            properties,
            producer,
        }
    }
}

impl DisplayAs for WarptileScanExec {
    fn fmt_as(&self, _t: DisplayFormatType, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "WarptileScanExec: table={}, cols={}",
            self.table_name,
            self.projected_schema.fields().len()
        )
    }
}

impl ExecutionPlan for WarptileScanExec {
    fn name(&self) -> &'static str {
        "WarptileScanExec"
    }

    fn properties(&self) -> &Arc<PlanProperties> {
        &self.properties
    }

    fn apply_expressions(
        &self,
        _f: &mut dyn FnMut(&Arc<dyn PhysicalExpr>) -> DfResult<TreeNodeRecursion>,
    ) -> DfResult<TreeNodeRecursion> {
        Ok(TreeNodeRecursion::Continue)
    }

    fn children(&self) -> Vec<&Arc<dyn ExecutionPlan>> {
        Vec::new()
    }

    fn with_new_children(
        self: Arc<Self>,
        children: Vec<Arc<dyn ExecutionPlan>>,
    ) -> DfResult<Arc<dyn ExecutionPlan>> {
        if !children.is_empty() {
            return Err(DataFusionError::Plan(
                "WarptileScanExec is a leaf node and takes no children".to_owned(),
            ));
        }
        Ok(self)
    }

    fn execute(
        &self,
        partition: usize,
        _context: Arc<TaskContext>,
    ) -> DfResult<SendableRecordBatchStream> {
        if partition != 0 {
            return Err(DataFusionError::Execution(format!(
                "WarptileScanExec only has partition 0, requested {partition}"
            )));
        }
        let mut builder = RecordBatchReceiverStreamBuilder::new(
            Arc::clone(&self.projected_schema),
            STREAM_CHANNEL_CAPACITY,
        );
        let tx = builder.tx();
        let producer = Arc::clone(&self.producer);
        builder.spawn(async move { producer(tx).await });
        Ok(builder.build())
    }
}

/// Applies an optional Arrow column projection to `batch` (preserving row count even when 0
/// columns are projected, e.g., `SELECT COUNT(*) FROM ...`).
pub(crate) fn project_batch(
    batch: RecordBatch,
    projection: Option<&[usize]>,
    projected_schema: &SchemaRef,
) -> DfResult<RecordBatch> {
    let Some(indices) = projection else {
        return Ok(batch);
    };
    if indices.is_empty() {
        return RecordBatch::try_new_with_options(
            Arc::clone(projected_schema),
            Vec::new(),
            &arrow_array::RecordBatchOptions::new().with_row_count(Some(batch.num_rows())),
        )
        .map_err(|e| DataFusionError::ArrowError(Box::new(e), None));
    }
    batch
        .project(indices)
        .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))
}

/// Computes the projected [`SchemaRef`] for an optional projection index list.
pub(crate) fn project_schema(
    schema: &SchemaRef,
    projection: Option<&[usize]>,
) -> DfResult<SchemaRef> {
    match projection {
        Some(indices) => {
            Ok(Arc::new(schema.project(indices).map_err(|e| {
                DataFusionError::ArrowError(Box::new(e), None)
            })?))
        }
        None => Ok(Arc::clone(schema)),
    }
}
