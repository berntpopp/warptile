//! `DataFusion` `TableProvider` for the `variants` logical SQL table with window/region and
//! `.wtl.ann` consequence-bitmap pushdown (`#31`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::builder::{Float64Builder, StringBuilder, UInt32Builder, UInt64Builder};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::datasource::memory::MemorySourceConfig;
use datafusion::datasource::source::DataSourceExec;
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use warptile_catalog::{LocusQuery, WalRecord, allele_linear_locus};
use warptile_core::{AlleleUid, CapsuleDeltaEvent, ConsequenceSet, ContigId, WINDOW_SIZE_BP};
use warptile_io::{CohortVariantSite, DEFAULT_ARROW_BATCH_ROWS, encode_uid_hex};

use crate::pushdown::{ExtractedPredicates, classify_filters, consequence_sql_name};
use crate::store_ctx::{SqlStoreContext, fallback_site};

/// `DataFusion` `TableProvider` exposing cohort variant summaries (`variants`).
///
/// Pushes `(contig, pos_0based, pos_1based)` predicates down to `64 kb` `WindowId`s and pushes
/// `consequence` predicates down to `.wtl.ann` consequence bitmaps **before** touching any `.wtl`
/// genotype tile (`0` `.wtl` decodes on eliminated windows).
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

/// Canonical Arrow schema for the SQL `variants` table.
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
        let preds = ExtractedPredicates::from_filters(filters);
        let batches = self
            .build_batches(&preds, limit)
            .await
            .map_err(|e| DataFusionError::External(Box::new(e)))?;
        let source = MemorySourceConfig::try_new(
            &[batches],
            Arc::clone(&self.schema),
            projection.map(<[_]>::to_vec),
        )?;
        Ok(DataSourceExec::from_data_source(source))
    }
}

impl VariantsTableProvider {
    #[allow(clippy::too_many_lines)]
    async fn build_batches(
        &self,
        preds: &ExtractedPredicates,
        limit: Option<usize>,
    ) -> Result<Vec<RecordBatch>, warptile_core::CoreError> {
        let all_windows = self.store.all_windows();
        let metrics = &self.store.metrics;
        metrics.windows_total.fetch_add(
            u64::try_from(all_windows.len()).unwrap_or(u64::MAX),
            Ordering::Relaxed,
        );
        if preds.unsatisfiable || limit == Some(0) {
            metrics.windows_pruned_region.fetch_add(
                u64::try_from(all_windows.len()).unwrap_or(u64::MAX),
                Ordering::Relaxed,
            );
            return Ok(Vec::new());
        }

        let engine = &self.store.engine;
        let contigs = &self.store.contigs;
        let stripes = engine.known_stripes();
        let wal_view = engine.memwal().view();

        let mut batches = Vec::new();
        let mut builder = VariantsBatchBuilder::new(DEFAULT_ARROW_BATCH_ROWS);
        let mut emitted = 0_usize;

        'window_loop: for window in all_windows {
            // 1. Region pushdown: prune untouched 64 kb windows before reading .wtl.ann or .wtl!
            if !preds.matches_window(window, contigs) {
                metrics
                    .windows_pruned_region
                    .fetch_add(1, Ordering::Relaxed);
                continue;
            }

            // 2. Consequence-bitmap pushdown: check .wtl.ann BEFORE touching any .wtl tile!
            let ann_map = engine.query_catalog_annotations_in_window(window)?;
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

            // 3. Collect unique alleles in this surviving window (tiles + WAL + WALP metadata).
            let meta_map = self.store.window_allele_meta(window).await?;
            let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
            let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
            let mut sites: BTreeMap<(ContigId, u32, AlleleUid), CohortVariantSite> =
                BTreeMap::new();

            for &stripe in &stripes {
                if let Some(view) = engine.load_super_tile_view(window, stripe)? {
                    metrics.tiles_decoded.fetch_add(1, Ordering::Relaxed);
                    for (_, allele) in view.alleles_in_range(win_start, win_end)? {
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
                let res = engine.query_locus_an(&q)?;
                let cons_str = format_consequences(ann_map.get(&site.allele_uid).copied());
                builder.push(&chrom_name, &site, &res, &cons_str);
                emitted = emitted.saturating_add(1);
                if builder.len() >= DEFAULT_ARROW_BATCH_ROWS {
                    batches.push(builder.finish(Arc::clone(&self.schema))?);
                }
                if limit.is_some_and(|cap| emitted >= cap) {
                    break 'window_loop;
                }
            }
        }
        if builder.len() > 0 {
            batches.push(builder.finish(Arc::clone(&self.schema))?);
        }
        Ok(batches)
    }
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
    carriers: UInt64Builder,
    hom_alt: UInt64Builder,
    callable: UInt64Builder,
    consequence: StringBuilder,
    rows: usize,
}

impl VariantsBatchBuilder {
    fn new(cap: usize) -> Self {
        Self {
            contig: StringBuilder::with_capacity(cap, cap * 6),
            pos_0: UInt32Builder::with_capacity(cap),
            pos_1: UInt32Builder::with_capacity(cap),
            ref_b: StringBuilder::with_capacity(cap, cap * 2),
            alt_b: StringBuilder::with_capacity(cap, cap * 2),
            uid: StringBuilder::with_capacity(cap, cap * 128),
            ac: UInt64Builder::with_capacity(cap),
            an_non_star: UInt64Builder::with_capacity(cap),
            an_total: UInt64Builder::with_capacity(cap),
            star_ac: UInt64Builder::with_capacity(cap),
            af: Float64Builder::with_capacity(cap),
            carriers: UInt64Builder::with_capacity(cap),
            hom_alt: UInt64Builder::with_capacity(cap),
            callable: UInt64Builder::with_capacity(cap),
            consequence: StringBuilder::with_capacity(cap, cap * 12),
            rows: 0,
        }
    }

    const fn len(&self) -> usize {
        self.rows
    }

    fn push(
        &mut self,
        chrom: &str,
        site: &CohortVariantSite,
        res: &warptile_catalog::LocusQueryResult,
        consequence: &str,
    ) {
        self.contig.append_value(chrom);
        self.pos_0.append_value(site.pos_0based);
        self.pos_1.append_value(site.pos_0based.saturating_add(1));
        let ref_s = if site.ref_bases.is_empty() {
            ".".into()
        } else {
            String::from_utf8_lossy(&site.ref_bases)
        };
        let alt_s = if site.alt_bases.is_empty() {
            ".".into()
        } else {
            String::from_utf8_lossy(&site.alt_bases)
        };
        self.ref_b.append_value(ref_s.as_ref());
        self.alt_b.append_value(alt_s.as_ref());
        self.uid.append_value(encode_uid_hex(&site.allele_uid));
        self.ac.append_value(res.ac);
        self.an_non_star.append_value(res.an.an_non_star);
        self.an_total.append_value(res.an.an_total_with_star);
        self.star_ac.append_value(res.an.star_ac);
        if res.an.an_non_star > 0 {
            #[allow(clippy::cast_precision_loss)]
            let af = res.ac as f64 / res.an.an_non_star as f64;
            self.af.append_value(af);
        } else {
            self.af.append_null();
        }
        self.carriers.append_value(res.carrier_subjects);
        self.hom_alt.append_value(res.hom_alt_subjects);
        self.callable.append_value(res.an.callable_subjects);
        self.consequence.append_value(consequence);
        self.rows = self.rows.saturating_add(1);
    }

    fn finish(&mut self, schema: SchemaRef) -> Result<RecordBatch, warptile_core::CoreError> {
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
            Arc::new(self.carriers.finish()),
            Arc::new(self.hom_alt.finish()),
            Arc::new(self.callable.finish()),
            Arc::new(self.consequence.finish()),
        ];
        self.rows = 0;
        RecordBatch::try_new(schema, cols).map_err(|e| {
            warptile_core::CoreError::Codec(format!("build variants RecordBatch: {e}"))
        })
    }
}
