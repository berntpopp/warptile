//! Streaming `DataFusion` `TableProvider` for the `variants` logical SQL table with window/region
//! and `.wtl.ann` consequence-bitmap pushdown (`#31`, `H9`, `M10`, `M12`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::builder::{Float64Builder, StringBuilder, UInt32Builder, UInt64Builder};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use tokio::sync::mpsc::Sender;
use warptile_catalog::{LocusQuery, WalRecord, allele_linear_locus};
use warptile_core::{AlleleUid, CapsuleDeltaEvent, ConsequenceSet, ContigId, WINDOW_SIZE_BP};
use warptile_io::{CohortVariantSite, DEFAULT_ARROW_BATCH_ROWS, encode_uid_hex};

use crate::pushdown::{ExtractedPredicates, classify_filters, consequence_sql_name};
use crate::store_ctx::{SqlStoreContext, fallback_site};
use crate::stream_exec::{WarptileScanExec, project_batch, project_schema};

/// `DataFusion` `TableProvider` exposing live cohort variant summaries (`variants`).
///
/// - Zero I/O during `TableProvider::scan()` (`EXPLAIN` touches 0 windows/tiles, `H9`).
/// - Streams bounded Arrow batches (`DEFAULT_ARROW_BATCH_ROWS`) with column projection.
/// - Pushes `(contig, pos_0based, pos_1based)` down to `64 kb` `WindowId`s and `consequence`
///   down to `.wtl.ann` consequence bitmaps **before** decoding any `.wtl` genotype tile.
/// - Excludes deactivated-only (`ac == 0`) alleles so retracted/erased subjects' private variants
///   are never leaked (`M10`).
#[derive(Debug)]
pub struct VariantsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl VariantsTableProvider {
    /// Creates a new `variants` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: variants_schema(),
        }
    }
}

/// Arrow schema for the `variants` logical SQL table.
#[must_use]
pub fn variants_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("ref", DataType::Utf8, false),
        Field::new("alt", DataType::Utf8, false),
        Field::new("allele_uid", DataType::Utf8, false),
        Field::new("ac", DataType::UInt64, false),
        Field::new("an_non_star", DataType::UInt64, false),
        Field::new("an_total", DataType::UInt64, false),
        Field::new("star_ac", DataType::UInt64, false),
        Field::new("af", DataType::Float64, true),
        Field::new("carrier_subjects", DataType::UInt64, false),
        Field::new("hom_alt_subjects", DataType::UInt64, false),
        Field::new("callable_subjects", DataType::UInt64, false),
        Field::new("consequence", DataType::Utf8, false),
        // Last, so that the positions of the other columns stay. `end` would be an SQL keyword.
        Field::new("end_1based", DataType::UInt32, false),
    ]))
}

#[async_trait]
impl TableProvider for VariantsTableProvider {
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
        // H9: Zero catalog or tile I/O during planning (`EXPLAIN` touches 0 windows/tiles).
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
                stream_variants(
                    store,
                    preds,
                    limit,
                    full_schema,
                    projected_schema,
                    proj_vec,
                    tx,
                )
                .await
            })
                as std::pin::Pin<Box<dyn std::future::Future<Output = DfResult<()>> + Send>>
        });
        Ok(Arc::new(WarptileScanExec::new(
            "variants",
            projected_schema,
            producer,
        )))
    }
}

#[allow(clippy::too_many_lines, clippy::too_many_arguments)]
async fn stream_variants(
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

    let engine = &store.engine;
    let contigs = &store.contigs;
    let stripes = engine.known_stripes();
    let wal_view = engine.memwal().view();

    let mut builder = VariantsBatchBuilder::new();
    let mut emitted = 0_usize;

    'window_loop: for window in all_windows {
        if !preds.matches_window(window, contigs) {
            metrics
                .windows_pruned_region
                .fetch_add(1, Ordering::Relaxed);
            continue;
        }

        // Consequence-bitmap pushdown: check `.wtl.ann` BEFORE touching any `.wtl` tile!
        let ann_map = engine
            .query_catalog_annotations_in_window(window)
            .map_err(|e| DataFusionError::Execution(e.to_string()))?;
        let allowed_uids: Option<BTreeSet<AlleleUid>> =
            if let Some(wanted_classes) = &preds.consequences {
                let matching: BTreeSet<AlleleUid> = ann_map
                    .iter()
                    .filter(|(_, set)| wanted_classes.iter().any(|c| set.contains(*c)))
                    .map(|(&uid, _)| uid)
                    .collect();
                if matching.is_empty() {
                    metrics
                        .windows_pruned_consequence
                        .fetch_add(1, Ordering::Relaxed);
                    continue;
                }
                Some(matching)
            } else {
                None
            };

        let meta_map = store
            .window_allele_meta(window)
            .await
            .map_err(|e| DataFusionError::Execution(e.to_string()))?;
        let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
        let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
        let mut sites: BTreeMap<(ContigId, u32, AlleleUid), CohortVariantSite> = BTreeMap::new();

        for &stripe in &stripes {
            if let Some(view) = engine
                .load_super_tile_view(window, stripe)
                .map_err(|e| DataFusionError::Execution(e.to_string()))?
            {
                metrics.tiles_decoded.fetch_add(1, Ordering::Relaxed);
                for (_, allele) in view
                    .alleles_in_range(win_start, win_end)
                    .map_err(|e| DataFusionError::Execution(e.to_string()))?
                {
                    if let Some(ref allow) = allowed_uids
                        && !allow.contains(&allele.uid)
                    {
                        continue;
                    }
                    if !preds.matches_locus(window.contig, allele.pos_0based, contigs) {
                        continue;
                    }
                    let site = meta_map.get(&allele.uid).cloned().unwrap_or_else(|| {
                        fallback_site(window.contig, allele.pos_0based, allele.uid)
                    });
                    sites.insert((site.contig, site.pos_0based, site.allele_uid), site);
                }
            }
            for entry in wal_view.entries(window, stripe) {
                if let WalRecord::CapsuleDelta {
                    event: CapsuleDeltaEvent::AlleleCountDelta { allele_uid, .. },
                    ..
                } = &entry.record
                    && let Some((_, pos, _)) = allele_linear_locus(allele_uid)
                {
                    if let Some(ref allow) = allowed_uids
                        && !allow.contains(allele_uid)
                    {
                        continue;
                    }
                    if !preds.matches_locus(window.contig, pos, contigs) {
                        continue;
                    }
                    let site = meta_map
                        .get(allele_uid)
                        .cloned()
                        .unwrap_or_else(|| fallback_site(window.contig, pos, *allele_uid));
                    sites.insert((site.contig, site.pos_0based, site.allele_uid), site);
                }
            }
        }

        let chrom_name = contigs.name_or_fallback(window.contig);
        for site in sites.into_values() {
            let q = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
                .with_allele(site.allele_uid);
            let res = engine
                .query_locus_an(&q)
                .map_err(|e| DataFusionError::Execution(e.to_string()))?;
            // M10: Exclude deactivated-only alleles (`ac == 0`) so retracted/erased subjects'
            // private variants are never leaked by SQL `variants`.
            if res.ac == 0 {
                continue;
            }
            let cons_str = format_consequences(ann_map.get(&site.allele_uid).copied());
            builder.push(&chrom_name, &site, &res, &cons_str);
            emitted = emitted.saturating_add(1);
            if builder.len() >= DEFAULT_ARROW_BATCH_ROWS {
                let raw = builder.finish(Arc::clone(&full_schema))?;
                let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
                if tx.send(Ok(batch)).await.is_err() {
                    return Ok(());
                }
            }
            if limit.is_some_and(|cap| emitted >= cap) {
                break 'window_loop;
            }
        }
    }
    if builder.len() > 0 {
        let raw = builder.finish(full_schema)?;
        let batch = project_batch(raw, projection.as_deref(), &projected_schema)?;
        let _ = tx.send(Ok(batch)).await;
    }
    Ok(())
}

pub(crate) fn format_consequences(set: Option<ConsequenceSet>) -> String {
    let Some(set) = set else {
        return String::new();
    };
    let mut out = String::new();
    for cls in set.iter() {
        if !out.is_empty() {
            out.push(',');
        }
        out.push_str(consequence_sql_name(cls));
    }
    out
}

struct VariantsBatchBuilder {
    contig: StringBuilder,
    pos_0: UInt32Builder,
    pos_1: UInt32Builder,
    ref_b: StringBuilder,
    alt_b: StringBuilder,
    uid: StringBuilder,
    ac: UInt64Builder,
    an_non_star: UInt64Builder,
    an_total: UInt64Builder,
    star_ac: UInt64Builder,
    af: Float64Builder,
    carrier_subjects: UInt64Builder,
    hom_alt_subjects: UInt64Builder,
    callable_subjects: UInt64Builder,
    consequence: StringBuilder,
    end_1: UInt32Builder,
    rows: usize,
}

impl VariantsBatchBuilder {
    fn new() -> Self {
        Self {
            contig: StringBuilder::new(),
            pos_0: UInt32Builder::new(),
            pos_1: UInt32Builder::new(),
            ref_b: StringBuilder::new(),
            alt_b: StringBuilder::new(),
            uid: StringBuilder::new(),
            ac: UInt64Builder::new(),
            an_non_star: UInt64Builder::new(),
            an_total: UInt64Builder::new(),
            star_ac: UInt64Builder::new(),
            af: Float64Builder::new(),
            carrier_subjects: UInt64Builder::new(),
            hom_alt_subjects: UInt64Builder::new(),
            callable_subjects: UInt64Builder::new(),
            consequence: StringBuilder::new(),
            end_1: UInt32Builder::new(),
            rows: 0,
        }
    }

    const fn len(&self) -> usize {
        self.rows
    }

    fn push(
        &mut self,
        contig: &str,
        site: &CohortVariantSite,
        res: &warptile_catalog::LocusQueryResult,
        consequence: &str,
    ) {
        self.contig.append_value(contig);
        self.pos_0.append_value(site.pos_0based);
        self.pos_1.append_value(site.pos_0based.saturating_add(1));
        self.ref_b.append_value(if site.ref_bases.is_empty() {
            "."
        } else {
            std::str::from_utf8(&site.ref_bases).unwrap_or(".")
        });
        self.alt_b.append_value(if site.alt_bases.is_empty() {
            "."
        } else {
            std::str::from_utf8(&site.alt_bases).unwrap_or(".")
        });
        self.uid.append_value(encode_uid_hex(&site.allele_uid));
        self.ac.append_value(res.ac);
        self.an_non_star.append_value(res.an.an_non_star);
        self.an_total.append_value(res.an.an_total_with_star);
        self.star_ac.append_value(res.an.star_ac);
        if res.an.an_non_star == 0 {
            self.af.append_null();
        } else {
            #[allow(
                clippy::cast_precision_loss,
                reason = "allele frequency ratio is IEEE 754 f64"
            )]
            let af = (res.ac as f64) / (res.an.an_non_star as f64);
            self.af.append_value(af);
        }
        self.carrier_subjects.append_value(res.carrier_subjects);
        self.hom_alt_subjects.append_value(res.hom_alt_subjects);
        self.callable_subjects
            .append_value(res.an.callable_subjects);
        self.consequence.append_value(consequence);
        self.end_1.append_value(site.end_0based_excl());
        self.rows = self.rows.saturating_add(1);
    }

    fn finish(&mut self, schema: SchemaRef) -> DfResult<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(self.contig.finish()),
            Arc::new(self.pos_0.finish()),
            Arc::new(self.pos_1.finish()),
            Arc::new(self.ref_b.finish()),
            Arc::new(self.alt_b.finish()),
            Arc::new(self.uid.finish()),
            Arc::new(self.ac.finish()),
            Arc::new(self.an_non_star.finish()),
            Arc::new(self.an_total.finish()),
            Arc::new(self.star_ac.finish()),
            Arc::new(self.af.finish()),
            Arc::new(self.carrier_subjects.finish()),
            Arc::new(self.hom_alt_subjects.finish()),
            Arc::new(self.callable_subjects.finish()),
            Arc::new(self.consequence.finish()),
            Arc::new(self.end_1.finish()),
        ];
        self.rows = 0;
        RecordBatch::try_new(schema, cols)
            .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))
    }
}
