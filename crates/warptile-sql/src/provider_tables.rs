//! `DataFusion` `TableProvider`s for `annotations`, `subjects`, and `genotypes` (`#31`).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::sync::atomic::Ordering;

use arrow_array::builder::{
    BooleanBuilder, StringBuilder, UInt8Builder, UInt16Builder, UInt32Builder, UInt64Builder,
};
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
use warptile_core::{
    AlleleUid, CapsuleDeltaEvent, CoreError, GlobalSubjectId, ModalitySlot, SexKaryotype,
    VariantClass, WINDOW_SIZE_BP,
};
use warptile_io::encode_uid_hex;

use crate::provider_variants::format_consequences;
use crate::pushdown::{ExtractedPredicates, classify_filters};
use crate::store_ctx::SqlStoreContext;

/// `DataFusion` `TableProvider` for `annotations` (`.wtl.ann` consequence tables, `0` `.wtl` decodes).
#[derive(Debug)]
pub struct AnnotationsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl AnnotationsTableProvider {
    /// Creates a new `annotations` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        let schema = Arc::new(Schema::new(vec![
            Field::new("contig", DataType::Utf8, false),
            Field::new("pos_0based", DataType::UInt32, false),
            Field::new("pos_1based", DataType::UInt32, false),
            Field::new("allele_uid", DataType::Utf8, false),
            Field::new("consequence", DataType::Utf8, false),
            Field::new("window_idx", DataType::UInt32, false),
        ]));
        Self { store, schema }
    }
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
        let batch = self
            .build_batch(&preds, limit)
            .map_err(|e| DataFusionError::External(Box::new(e)))?;
        let batches = batch.into_iter().collect();
        let source = MemorySourceConfig::try_new(
            &[batches],
            Arc::clone(&self.schema),
            projection.map(<[_]>::to_vec),
        )?;
        Ok(DataSourceExec::from_data_source(source))
    }
}

impl AnnotationsTableProvider {
    fn build_batch(
        &self,
        preds: &ExtractedPredicates,
        limit: Option<usize>,
    ) -> Result<Option<RecordBatch>, CoreError> {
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
            return Ok(None);
        }
        let mut contig_b = StringBuilder::new();
        let mut pos0_b = UInt32Builder::new();
        let mut pos1_b = UInt32Builder::new();
        let mut uid_b = StringBuilder::new();
        let mut cons_b = StringBuilder::new();
        let mut win_b = UInt32Builder::new();
        let mut rows = 0_usize;

        'outer: for window in all_windows {
            if !preds.matches_window(window, &self.store.contigs) {
                metrics
                    .windows_pruned_region
                    .fetch_add(1, Ordering::Relaxed);
                continue;
            }
            let ann_map = self
                .store
                .engine
                .query_catalog_annotations_in_window(window)?;
            if ann_map.is_empty() {
                continue;
            }
            let chrom = self.store.contigs.name_or_fallback(window.contig);
            for (uid, set) in ann_map {
                if let Some(wanted) = &preds.consequences
                    && !wanted.iter().any(|c| set.contains(*c))
                {
                    continue;
                }
                let pos = allele_linear_locus(&uid).map_or(0, |(_, p, _)| p);
                if !preds.matches_locus(window.contig, pos, &self.store.contigs) {
                    continue;
                }
                contig_b.append_value(&chrom);
                pos0_b.append_value(pos);
                pos1_b.append_value(pos.saturating_add(1));
                uid_b.append_value(encode_uid_hex(&uid));
                cons_b.append_value(format_consequences(Some(set)));
                win_b.append_value(window.window_idx);
                rows = rows.saturating_add(1);
                if limit.is_some_and(|cap| rows >= cap) {
                    break 'outer;
                }
            }
        }
        if rows == 0 {
            return Ok(None);
        }
        let cols: Vec<ArrayRef> = vec![
            Arc::new(contig_b.finish()),
            Arc::new(pos0_b.finish()),
            Arc::new(pos1_b.finish()),
            Arc::new(uid_b.finish()),
            Arc::new(cons_b.finish()),
            Arc::new(win_b.finish()),
        ];
        RecordBatch::try_new(Arc::clone(&self.schema), cols)
            .map(Some)
            .map_err(|e| CoreError::Codec(format!("build annotations RecordBatch: {e}")))
    }
}

/// `DataFusion` `TableProvider` for `subjects` with `subject_id` and `stripe_id` pushdown.
#[derive(Debug)]
pub struct SubjectsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl SubjectsTableProvider {
    /// Creates a new `subjects` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        let schema = Arc::new(Schema::new(vec![
            Field::new("subject_id", DataType::UInt64, false),
            Field::new("stripe_id", DataType::UInt32, false),
            Field::new("local_id", DataType::UInt16, false),
            Field::new("sample_name", DataType::Utf8, false),
            Field::new("karyotype", DataType::Utf8, false),
        ]));
        Self { store, schema }
    }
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
        let batch = self
            .build_batch(&preds, limit)
            .await
            .map_err(|e| DataFusionError::External(Box::new(e)))?;
        let batches = batch.into_iter().collect();
        let source = MemorySourceConfig::try_new(
            &[batches],
            Arc::clone(&self.schema),
            projection.map(<[_]>::to_vec),
        )?;
        Ok(DataSourceExec::from_data_source(source))
    }
}

impl SubjectsTableProvider {
    async fn build_batch(
        &self,
        preds: &ExtractedPredicates,
        limit: Option<usize>,
    ) -> Result<Option<RecordBatch>, CoreError> {
        if preds.unsatisfiable || limit == Some(0) {
            return Ok(None);
        }
        let mut sid_b = UInt64Builder::new();
        let mut stripe_b = UInt32Builder::new();
        let mut local_b = UInt16Builder::new();
        let mut name_b = StringBuilder::new();
        let mut karyo_b = StringBuilder::new();
        let mut rows = 0_usize;

        let allowed_stripes: Option<BTreeSet<u32>> = preds.stripe_ids.clone().or_else(|| {
            preds.subject_ids.as_ref().map(|ids| {
                ids.iter()
                    .filter_map(|&id| GlobalSubjectId(id).stripe_id().ok().map(|s| s.0))
                    .collect()
            })
        });

        let mut by_stripe: BTreeMap<warptile_core::SubjectStripeId, Vec<GlobalSubjectId>> =
            BTreeMap::new();
        for subj in self.store.engine.live_subjects(None)? {
            if let Ok(stripe) = subj.stripe_id() {
                by_stripe.entry(stripe).or_default().push(subj);
            }
        }
        let stripes = self.store.engine.known_stripes();
        'outer: for stripe in stripes {
            if let Some(ref allowed) = allowed_stripes
                && !allowed.contains(&stripe.0)
            {
                self.store
                    .metrics
                    .stripes_pruned
                    .fetch_add(1, Ordering::Relaxed);
                continue;
            }
            let Some(subjects) = by_stripe.get(&stripe) else {
                continue;
            };
            let names = self.store.stripe_sample_names(stripe).await?;
            for &subj in subjects {
                if !preds.matches_subject(subj.0, stripe.0) {
                    continue;
                }
                let sample_name = names
                    .get(&subj)
                    .cloned()
                    .unwrap_or_else(|| format!("S{}", subj.0));
                let karyo = self.store.engine.subject_karyotype(subj)?;
                sid_b.append_value(subj.0);
                stripe_b.append_value(stripe.0);
                local_b.append_value(subj.local_id().0);
                name_b.append_value(sample_name);
                karyo_b.append_value(karyotype_label(karyo));
                rows = rows.saturating_add(1);
                if limit.is_some_and(|cap| rows >= cap) {
                    break 'outer;
                }
            }
        }
        if rows == 0 {
            return Ok(None);
        }
        let cols: Vec<ArrayRef> = vec![
            Arc::new(sid_b.finish()),
            Arc::new(stripe_b.finish()),
            Arc::new(local_b.finish()),
            Arc::new(name_b.finish()),
            Arc::new(karyo_b.finish()),
        ];
        RecordBatch::try_new(Arc::clone(&self.schema), cols)
            .map(Some)
            .map_err(|e| CoreError::Codec(format!("build subjects RecordBatch: {e}")))
    }
}

/// `DataFusion` `TableProvider` for carrier `genotypes` with region and `subject_id` pushdown.
#[derive(Debug)]
pub struct GenotypesTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl GenotypesTableProvider {
    /// Creates a new `genotypes` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        let schema = Arc::new(Schema::new(vec![
            Field::new("contig", DataType::Utf8, false),
            Field::new("pos_0based", DataType::UInt32, false),
            Field::new("pos_1based", DataType::UInt32, false),
            Field::new("allele_uid", DataType::Utf8, false),
            Field::new("subject_id", DataType::UInt64, false),
            Field::new("dosage", DataType::UInt8, false),
            Field::new("hom_alt", DataType::Boolean, false),
            Field::new("modality", DataType::Utf8, false),
        ]));
        Self { store, schema }
    }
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
        let batch = self
            .build_batch(&preds, limit)
            .map_err(|e| DataFusionError::External(Box::new(e)))?;
        let batches = batch.into_iter().collect();
        let source = MemorySourceConfig::try_new(
            &[batches],
            Arc::clone(&self.schema),
            projection.map(<[_]>::to_vec),
        )?;
        Ok(DataSourceExec::from_data_source(source))
    }
}

impl GenotypesTableProvider {
    #[allow(clippy::too_many_lines)]
    fn build_batch(
        &self,
        preds: &ExtractedPredicates,
        limit: Option<usize>,
    ) -> Result<Option<RecordBatch>, CoreError> {
        let all_windows = self.store.all_windows();
        let metrics = &self.store.metrics;
        metrics.windows_total.fetch_add(
            u64::try_from(all_windows.len()).unwrap_or(u64::MAX),
            Ordering::Relaxed,
        );
        if preds.unsatisfiable || limit == Some(0) {
            return Ok(None);
        }
        let mut contig_b = StringBuilder::new();
        let mut pos0_b = UInt32Builder::new();
        let mut pos1_b = UInt32Builder::new();
        let mut uid_b = StringBuilder::new();
        let mut sid_b = UInt64Builder::new();
        let mut dosage_b = UInt8Builder::new();
        let mut hom_b = BooleanBuilder::new();
        let mut mod_b = StringBuilder::new();
        let mut rows = 0_usize;

        let engine = &self.store.engine;
        let contigs = &self.store.contigs;
        let stripes = engine.known_stripes();
        let wal = engine.memwal().view();

        'outer: for window in all_windows {
            if !preds.matches_window(window, contigs) {
                metrics
                    .windows_pruned_region
                    .fetch_add(1, Ordering::Relaxed);
                continue;
            }
            let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
            let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
            let mut loci: BTreeSet<(u32, AlleleUid)> = BTreeSet::new();
            for &stripe in &stripes {
                if let Some(view) = engine.load_super_tile_view(window, stripe)? {
                    metrics.tiles_decoded.fetch_add(1, Ordering::Relaxed);
                    for (_, allele) in view.alleles_in_range(win_start, win_end)? {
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
                let q = LocusQuery::at(window.contig, pos, VariantClass::Snv).with_allele(uid);
                let carriers = engine.query_carriers(&q)?;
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
                    dosage_b.append_value(c.dosage);
                    hom_b.append_value(c.dosage >= 2);
                    mod_b.append_value(modality_label(c.modality));
                    rows = rows.saturating_add(1);
                    if limit.is_some_and(|cap| rows >= cap) {
                        break 'outer;
                    }
                }
            }
        }
        if rows == 0 {
            return Ok(None);
        }
        let cols: Vec<ArrayRef> = vec![
            Arc::new(contig_b.finish()),
            Arc::new(pos0_b.finish()),
            Arc::new(pos1_b.finish()),
            Arc::new(uid_b.finish()),
            Arc::new(sid_b.finish()),
            Arc::new(dosage_b.finish()),
            Arc::new(hom_b.finish()),
            Arc::new(mod_b.finish()),
        ];
        RecordBatch::try_new(Arc::clone(&self.schema), cols)
            .map(Some)
            .map_err(|e| CoreError::Codec(format!("build genotypes RecordBatch: {e}")))
    }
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
