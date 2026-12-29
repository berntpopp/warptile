//! Streaming `DataFusion` `TableProvider`s for `annotations` and `subjects` (`#31`, `H9`, `M12`).

use std::future::Future;
use std::pin::Pin;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::builder::{StringBuilder, UInt32Builder, UInt64Builder};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use tokio::sync::mpsc::Sender;
use warptile_catalog::allele_linear_locus;
use warptile_core::SexKaryotype;
use warptile_io::{DEFAULT_ARROW_BATCH_ROWS, encode_uid_hex};

use crate::pushdown::{ExtractedPredicates, classify_filters, consequence_sql_name};
use crate::store_ctx::SqlStoreContext;
use crate::stream_exec::{WarptileScanExec, project_batch, project_schema};

// ---------------------------------------------------------------------------
// 1. `annotations` TableProvider (normalized per-class .wtl.ann rows, 0 .wtl decodes)
// ---------------------------------------------------------------------------

/// `DataFusion` `TableProvider` exposing `.wtl.ann` consequence annotations (`annotations`).
///
/// Emits one normalized row per `(allele_uid, consequence_class)` so multi-class alleles match
/// any individual consequence filter cleanly (`M12`). Reads ONLY `.wtl.ann` (`0` `.wtl` decodes).
#[derive(Debug)]
pub struct AnnotationsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl AnnotationsTableProvider {
    /// Creates a new `annotations` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: annotations_schema(),
        }
    }
}

/// Arrow schema for the `annotations` logical SQL table.
#[must_use]
pub fn annotations_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("allele_uid", DataType::Utf8, false),
        Field::new("consequence", DataType::Utf8, false),
    ]))
}

#[async_trait]
impl TableProvider for AnnotationsTableProvider {
    fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    fn table_type(&self) -> TableType {
        TableType::Base
    }

    fn supports_filters_pushdown(
        &self,
        filters: &[&Expr],
    ) -> DfResult<Vec<TableProviderFilterPushDown>> {
        Ok(classify_filters(filters))
    }

    async fn scan(
        &self,
        _state: &dyn Session,
        projection: Option<&[usize]>,
        filters: &[Expr],
        limit: Option<usize>,
    ) -> DfResult<Arc<dyn ExecutionPlan>> {
        let preds = ExtractedPredicates::from_filters(filters);
        let proj_vec = projection.map(<[_]>::to_vec);
        let projected_schema = project_schema(&self.schema, proj_vec.as_deref())?;
        let full_schema = Arc::clone(&self.schema);
        let store = Arc::clone(&self.store);
        let ps = Arc::clone(&projected_schema);

        let producer = Arc::new(move |tx: Sender<DfResult<RecordBatch>>| {
            let store = Arc::clone(&store);
            let preds = preds.clone();
            let full_schema = Arc::clone(&full_schema);
            let projected_schema = Arc::clone(&ps);
            let proj_vec = proj_vec.clone();
            Box::pin(async move {
                stream_annotations(
                    store,
                    preds,
                    limit,
                    full_schema,
                    projected_schema,
                    proj_vec,
                    tx,
                )
                .await
            }) as Pin<Box<dyn Future<Output = DfResult<()>> + Send>>
        });
        Ok(Arc::new(WarptileScanExec::new(
            "annotations",
            projected_schema,
            producer,
        )))
    }
}

#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
async fn stream_annotations(
    store: Arc<SqlStoreContext>,
    preds: ExtractedPredicates,
    limit: Option<usize>,
    full_schema: SchemaRef,
    projected_schema: SchemaRef,
    projection: Option<Vec<usize>>,
    tx: Sender<DfResult<RecordBatch>>,
) -> DfResult<()> {
    let all_windows = store.all_windows();
    let metrics = &store.metrics;
    metrics.windows_total.fetch_add(
        u64::try_from(all_windows.len()).unwrap_or(u64::MAX),
        Ordering::Relaxed,
    );
    if preds.unsatisfiable || limit == Some(0) {
        return Ok(());
    }

    let mut contig_b = StringBuilder::new();
    let mut pos0_b = UInt32Builder::new();
    let mut pos1_b = UInt32Builder::new();
    let mut uid_b = StringBuilder::new();
    let mut cons_b = StringBuilder::new();
    let mut batch_rows = 0_usize;
    let mut emitted = 0_usize;

    let engine = &store.engine;
    let contigs = &store.contigs;

    'outer: for window in all_windows {
        if !preds.matches_window(window, contigs) {
            metrics
                .windows_pruned_region
                .fetch_add(1, Ordering::Relaxed);
            continue;
        }
        let ann_map = engine
            .query_catalog_annotations_in_window(window)
            .map_err(|e| DataFusionError::Execution(e.to_string()))?;
        if ann_map.is_empty() {
            if preds.consequences.is_some() {
                metrics
                    .windows_pruned_consequence
                    .fetch_add(1, Ordering::Relaxed);
            }
            continue;
        }
        let chrom = contigs.name_or_fallback(window.contig);
        let mut matched_window = false;
        for (uid, set) in ann_map {
            let Some((cid, pos, _)) = allele_linear_locus(&uid) else {
                continue;
            };
            if !preds.matches_locus(cid, pos, contigs) {
                continue;
            }
            let uid_hex = encode_uid_hex(&uid);
            for cls in set.iter() {
                if let Some(ref wanted) = preds.consequences
                    && !wanted.contains(&cls)
                {
                    continue;
                }
                matched_window = true;
                contig_b.append_value(&chrom);
                pos0_b.append_value(pos);
                pos1_b.append_value(pos.saturating_add(1));
                uid_b.append_value(&uid_hex);
                cons_b.append_value(consequence_sql_name(cls));
                batch_rows = batch_rows.saturating_add(1);
                emitted = emitted.saturating_add(1);
                if batch_rows >= DEFAULT_ARROW_BATCH_ROWS {
                    let cols: Vec<ArrayRef> = vec![
                        Arc::new(contig_b.finish()),
                        Arc::new(pos0_b.finish()),
                        Arc::new(pos1_b.finish()),
                        Arc::new(uid_b.finish()),
                        Arc::new(cons_b.finish()),
                    ];
                    batch_rows = 0;
                    let raw = RecordBatch::try_new(Arc::clone(&full_schema), cols)
                        .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))?;
                    let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
                    if tx.send(Ok(batch)).await.is_err() {
                        return Ok(());
                    }
                }
                if limit.is_some_and(|cap| emitted >= cap) {
                    break 'outer;
                }
            }
        }
        if !matched_window && preds.consequences.is_some() {
            metrics
                .windows_pruned_consequence
                .fetch_add(1, Ordering::Relaxed);
        }
    }
    if batch_rows > 0 {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(contig_b.finish()),
            Arc::new(pos0_b.finish()),
            Arc::new(pos1_b.finish()),
            Arc::new(uid_b.finish()),
            Arc::new(cons_b.finish()),
        ];
        let raw = RecordBatch::try_new(full_schema, cols)
            .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))?;
        let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
        let _ = tx.send(Ok(batch)).await;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// 2. `subjects` TableProvider (V9 WCSP + catalog karyotypes, stripe pushdown)
// ---------------------------------------------------------------------------

/// `DataFusion` `TableProvider` exposing live cohort subjects (`subjects`).
#[derive(Debug)]
pub struct SubjectsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl SubjectsTableProvider {
    /// Creates a new `subjects` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: subjects_schema(),
        }
    }
}

/// Arrow schema for the `subjects` logical SQL table.
#[must_use]
pub fn subjects_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("subject_id", DataType::UInt64, false),
        Field::new("stripe_id", DataType::UInt32, false),
        Field::new("sample_name", DataType::Utf8, false),
        Field::new("karyotype", DataType::Utf8, false),
    ]))
}

#[async_trait]
impl TableProvider for SubjectsTableProvider {
    fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    fn table_type(&self) -> TableType {
        TableType::Base
    }

    fn supports_filters_pushdown(
        &self,
        filters: &[&Expr],
    ) -> DfResult<Vec<TableProviderFilterPushDown>> {
        Ok(classify_filters(filters))
    }

    async fn scan(
        &self,
        _state: &dyn Session,
        projection: Option<&[usize]>,
        filters: &[Expr],
        limit: Option<usize>,
    ) -> DfResult<Arc<dyn ExecutionPlan>> {
        let preds = ExtractedPredicates::from_filters(filters);
        let proj_vec = projection.map(<[_]>::to_vec);
        let projected_schema = project_schema(&self.schema, proj_vec.as_deref())?;
        let full_schema = Arc::clone(&self.schema);
        let store = Arc::clone(&self.store);
        let ps = Arc::clone(&projected_schema);

        let producer = Arc::new(move |tx: Sender<DfResult<RecordBatch>>| {
            let store = Arc::clone(&store);
            let preds = preds.clone();
            let full_schema = Arc::clone(&full_schema);
            let projected_schema = Arc::clone(&ps);
            let proj_vec = proj_vec.clone();
            Box::pin(async move {
                stream_subjects(
                    store,
                    preds,
                    limit,
                    full_schema,
                    projected_schema,
                    proj_vec,
                    tx,
                )
                .await
            }) as Pin<Box<dyn Future<Output = DfResult<()>> + Send>>
        });
        Ok(Arc::new(WarptileScanExec::new(
            "subjects",
            projected_schema,
            producer,
        )))
    }
}

#[allow(clippy::too_many_arguments)]
async fn stream_subjects(
    store: Arc<SqlStoreContext>,
    preds: ExtractedPredicates,
    limit: Option<usize>,
    full_schema: SchemaRef,
    projected_schema: SchemaRef,
    projection: Option<Vec<usize>>,
    tx: Sender<DfResult<RecordBatch>>,
) -> DfResult<()> {
    if preds.unsatisfiable || limit == Some(0) {
        return Ok(());
    }
    let engine = &store.engine;
    let allowed_stripes = preds.allowed_stripes();
    let live = engine
        .live_subjects(None)
        .map_err(|e| DataFusionError::Execution(e.to_string()))?;

    let mut sid_b = UInt64Builder::new();
    let mut stripe_b = UInt32Builder::new();
    let mut name_b = StringBuilder::new();
    let mut karyo_b = StringBuilder::new();
    let mut batch_rows = 0_usize;
    let mut emitted = 0_usize;

    'outer: for stripe in engine.known_stripes() {
        if let Some(ref allowed) = allowed_stripes
            && !allowed.contains(&stripe.0)
        {
            store.metrics.stripes_pruned.fetch_add(1, Ordering::Relaxed);
            continue;
        }
        let names = store
            .stripe_sample_names(stripe)
            .await
            .map_err(|e| DataFusionError::Execution(e.to_string()))?;
        for &subject in &live {
            if subject.stripe_id().ok() != Some(stripe) {
                continue;
            }
            if !preds.matches_subject(subject.0, stripe.0) {
                continue;
            }
            let sample_name = names
                .get(&subject)
                .cloned()
                .unwrap_or_else(|| format!("S{}", subject.0));
            let karyo = engine
                .subject_karyotype(subject)
                .map_err(|e| DataFusionError::Execution(e.to_string()))?;
            sid_b.append_value(subject.0);
            stripe_b.append_value(stripe.0);
            name_b.append_value(&sample_name);
            karyo_b.append_value(karyotype_label(karyo));
            batch_rows = batch_rows.saturating_add(1);
            emitted = emitted.saturating_add(1);
            if batch_rows >= DEFAULT_ARROW_BATCH_ROWS {
                let cols: Vec<ArrayRef> = vec![
                    Arc::new(sid_b.finish()),
                    Arc::new(stripe_b.finish()),
                    Arc::new(name_b.finish()),
                    Arc::new(karyo_b.finish()),
                ];
                batch_rows = 0;
                let raw = RecordBatch::try_new(Arc::clone(&full_schema), cols)
                    .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))?;
                let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
                if tx.send(Ok(batch)).await.is_err() {
                    return Ok(());
                }
            }
            if limit.is_some_and(|cap| emitted >= cap) {
                break 'outer;
            }
        }
    }
    if batch_rows > 0 {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(sid_b.finish()),
            Arc::new(stripe_b.finish()),
            Arc::new(name_b.finish()),
            Arc::new(karyo_b.finish()),
        ];
        let raw = RecordBatch::try_new(full_schema, cols)
            .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))?;
        let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
        let _ = tx.send(Ok(batch)).await;
    }
    Ok(())
}

const fn karyotype_label(k: SexKaryotype) -> &'static str {
    match k {
        SexKaryotype::Unknown => "unknown",
        SexKaryotype::XX => "XX",
        SexKaryotype::XY => "XY",
        SexKaryotype::XO => "XO",
        SexKaryotype::XXY => "XXY",
        SexKaryotype::XYY => "XYY",
    }
}
