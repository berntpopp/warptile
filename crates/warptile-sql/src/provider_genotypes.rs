//! Streaming `DataFusion` `TableProvider` for the `genotypes` logical SQL table with window and
//! stripe pushdown (`#31`, `H9`, `M11`).

use std::collections::BTreeSet;
use std::future::Future;
use std::pin::Pin;
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::builder::{
    BooleanBuilder, StringBuilder, UInt8Builder, UInt32Builder, UInt64Builder,
};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use tokio::sync::mpsc::Sender;
use warptile_catalog::{LocusQuery, WalRecord, allele_linear_locus};
use warptile_core::{
    AlleleUid, CapsuleDeltaEvent, ModalitySlot, SubjectStripeId, VariantClass, WINDOW_SIZE_BP,
};
use warptile_io::{DEFAULT_ARROW_BATCH_ROWS, encode_uid_hex};

use crate::pushdown::{ExtractedPredicates, classify_filters};
use crate::store_ctx::SqlStoreContext;
use crate::stream_exec::{WarptileScanExec, project_batch, project_schema};

/// `DataFusion` `TableProvider` exposing per-carrier genotype calls (`genotypes`).
///
/// Prunes untouched `64 kb` windows AND untouched `SubjectStripeId`s **before** decoding `.wtl`
/// Super-Tiles (`M11`).
#[derive(Debug)]
pub struct GenotypesTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl GenotypesTableProvider {
    /// Creates a new `genotypes` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: genotypes_schema(),
        }
    }
}

/// Arrow schema for the `genotypes` logical SQL table.
#[must_use]
pub fn genotypes_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("allele_uid", DataType::Utf8, false),
        Field::new("subject_id", DataType::UInt64, false),
        Field::new("stripe_id", DataType::UInt32, false),
        Field::new("dosage", DataType::UInt8, false),
        Field::new("hom_alt", DataType::Boolean, false),
        Field::new("modality", DataType::Utf8, false),
    ]))
}

#[async_trait]
impl TableProvider for GenotypesTableProvider {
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
                stream_genotypes(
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
            "genotypes",
            projected_schema,
            producer,
        )))
    }
}

#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
async fn stream_genotypes(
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
    let allowed_stripes = preds.allowed_stripes();
    let allowed_stripe_ids: Option<BTreeSet<SubjectStripeId>> = allowed_stripes
        .as_ref()
        .map(|s| s.iter().copied().map(SubjectStripeId).collect());

    let mut contig_b = StringBuilder::new();
    let mut pos0_b = UInt32Builder::new();
    let mut pos1_b = UInt32Builder::new();
    let mut uid_b = StringBuilder::new();
    let mut sid_b = UInt64Builder::new();
    let mut stripe_b = UInt32Builder::new();
    let mut dosage_b = UInt8Builder::new();
    let mut hom_b = BooleanBuilder::new();
    let mut mod_b = StringBuilder::new();
    let mut batch_rows = 0_usize;
    let mut emitted = 0_usize;

    let engine = &store.engine;
    let contigs = &store.contigs;
    let stripes = engine.known_stripes();
    let wal = engine.memwal().view();

    'outer: for window in all_windows {
        if !preds.matches_window(window, contigs) {
            metrics
                .windows_pruned_region
                .fetch_add(1, Ordering::Relaxed);
            continue;
        }
        let meta_map = store
            .window_allele_meta(window)
            .await
            .map_err(|e| DataFusionError::Execution(e.to_string()))?;
        let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
        let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
        let mut loci: BTreeSet<(u32, AlleleUid)> = BTreeSet::new();
        for &stripe in &stripes {
            if let Some(ref allowed) = allowed_stripes
                && !allowed.contains(&stripe.0)
            {
                metrics.stripes_pruned.fetch_add(1, Ordering::Relaxed);
                continue;
            }
            if let Some(view) = engine
                .load_super_tile_view(window, stripe)
                .map_err(|e| DataFusionError::Execution(e.to_string()))?
            {
                metrics.tiles_decoded.fetch_add(1, Ordering::Relaxed);
                for (_, allele) in view
                    .alleles_in_range(win_start, win_end)
                    .map_err(|e| DataFusionError::Execution(e.to_string()))?
                {
                    if preds.matches_locus(window.contig, allele.pos_0based, contigs) {
                        loci.insert((allele.pos_0based, allele.uid));
                    }
                }
            }
            for entry in wal.entries(window, stripe) {
                if let WalRecord::CapsuleDelta {
                    event: CapsuleDeltaEvent::AlleleCountDelta { allele_uid, .. },
                    ..
                } = &entry.record
                    && let Some((_, pos, _)) = allele_linear_locus(allele_uid)
                    && preds.matches_locus(window.contig, pos, contigs)
                {
                    loci.insert((pos, *allele_uid));
                }
            }
        }
        let chrom = contigs.name_or_fallback(window.contig);
        for (pos, uid) in loci {
            // M-7: Use the site's real `VariantClass` (SV/TR/SNV) so multi-modality precedence
            // matches `variants.ac`. M-5: Restrict carrier resolution strictly to `allowed_stripes`
            // so pruned stripes decode 0 tiles!
            let variant_class = meta_map
                .get(&uid)
                .map_or(VariantClass::Snv, |s| s.variant_class);
            let q = LocusQuery::at(window.contig, pos, variant_class).with_allele(uid);
            let (carriers, _carrier_tiles) = engine
                .query_carriers_in_stripes(&q, allowed_stripe_ids.as_ref())
                .map_err(|e| DataFusionError::Execution(e.to_string()))?;
            let uid_hex = encode_uid_hex(&uid);
            for c in carriers {
                let stripe_id = c.subject.stripe_id().map_or(0, |s| s.0);
                if !preds.matches_subject(c.subject.0, stripe_id) {
                    continue;
                }
                contig_b.append_value(&chrom);
                pos0_b.append_value(pos);
                pos1_b.append_value(pos.saturating_add(1));
                uid_b.append_value(&uid_hex);
                sid_b.append_value(c.subject.0);
                stripe_b.append_value(stripe_id);
                dosage_b.append_value(c.dosage);
                hom_b.append_value(c.dosage >= 2);
                mod_b.append_value(modality_label(c.modality));
                batch_rows = batch_rows.saturating_add(1);
                emitted = emitted.saturating_add(1);
                if batch_rows >= DEFAULT_ARROW_BATCH_ROWS {
                    let cols: Vec<ArrayRef> = vec![
                        Arc::new(contig_b.finish()),
                        Arc::new(pos0_b.finish()),
                        Arc::new(pos1_b.finish()),
                        Arc::new(uid_b.finish()),
                        Arc::new(sid_b.finish()),
                        Arc::new(stripe_b.finish()),
                        Arc::new(dosage_b.finish()),
                        Arc::new(hom_b.finish()),
                        Arc::new(mod_b.finish()),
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
    }
    if batch_rows > 0 {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(contig_b.finish()),
            Arc::new(pos0_b.finish()),
            Arc::new(pos1_b.finish()),
            Arc::new(uid_b.finish()),
            Arc::new(sid_b.finish()),
            Arc::new(stripe_b.finish()),
            Arc::new(dosage_b.finish()),
            Arc::new(hom_b.finish()),
            Arc::new(mod_b.finish()),
        ];
        let raw = RecordBatch::try_new(full_schema, cols)
            .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))?;
        let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
        let _ = tx.send(Ok(batch)).await;
    }
    Ok(())
}

const fn modality_label(m: ModalitySlot) -> &'static str {
    match m {
        ModalitySlot::HiFiWgs => "hifi-wgs",
        ModalitySlot::OntWgs => "ont-wgs",
        ModalitySlot::SrsWgs => "srs-wgs",
        ModalitySlot::SrsWes => "srs-wes",
        ModalitySlot::TargetedAmplicon => "targeted-amplicon",
        ModalitySlot::SnpArray => "snp-array",
        ModalitySlot::DeNovoAssembly => "de-novo-assembly",
        ModalitySlot::GraphGiraffe => "graph-giraffe",
    }
}
