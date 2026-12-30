//! Streaming `DataFusion` `TableProvider` for the `repeats` logical SQL table over `.wtr` shards.
//!
//! Features:
//! - Contig pushdown: opens only matching `warptile_meta/tr/c<contig_id>.wtr` shard(s).
//! - `trid` pushdown: uses `WTRG\x02` trailing `(trid -> chunk_idx)` directory for `O(1)` chunk
//!   lookup without decoding unrelated loci.
//! - `subject_id` pushdown + GDPR live-subject filtering (`engine.live_subjects`).
//! - Fail-closed encryption via [`SqlStoreContext::keyring`].

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::future::Future;
use std::path::PathBuf;
use std::pin::Pin;
use std::sync::Arc;

use arrow_array::builder::{
    BooleanBuilder, Float64Builder, StringBuilder, UInt16Builder, UInt32Builder, UInt64Builder,
};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::{DataFusionError, Result as DfResult, ScalarValue};
use datafusion::logical_expr::{
    BinaryExpr, Expr, Operator, TableProviderFilterPushDown, TableType,
};
use datafusion::physical_plan::ExecutionPlan;
use tokio::sync::mpsc::Sender;
use warptile_analytics::{TrCallFlags, TrCatalog, TrLocusRecord};
use warptile_core::{ContigId, EnvelopeCryptor, GlobalSubjectId, SexKaryotype};
use warptile_io::DEFAULT_ARROW_BATCH_ROWS;

use crate::store_ctx::SqlStoreContext;
use crate::stream_exec::{WarptileScanExec, project_batch, project_schema};

/// `DataFusion` `TableProvider` exposing tandem-repeat calls (`repeats`).
#[derive(Debug)]
pub struct RepeatsTableProvider {
    store: Arc<SqlStoreContext>,
    schema: SchemaRef,
}

impl RepeatsTableProvider {
    /// Creates a new `repeats` table provider backed by `store`.
    #[must_use]
    pub fn new(store: Arc<SqlStoreContext>) -> Self {
        Self {
            store,
            schema: repeats_schema(),
        }
    }
}

/// Arrow schema for the `repeats` logical SQL table.
#[must_use]
pub fn repeats_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("trid", DataType::Utf8, false),
        Field::new("contig", DataType::Utf8, false),
        Field::new("start_0based", DataType::UInt32, false),
        Field::new("end_0based_excl", DataType::UInt32, false),
        Field::new("motif", DataType::Utf8, false),
        Field::new("subject_id", DataType::UInt64, false),
        Field::new("sample_name", DataType::Utf8, false),
        Field::new("phased", DataType::Boolean, false),
        Field::new("hap1_bp", DataType::UInt32, true),
        Field::new("hap2_bp", DataType::UInt32, true),
        Field::new("hap1_units", DataType::UInt32, true),
        Field::new("hap2_units", DataType::UInt32, true),
        Field::new("hap1_ci_lo", DataType::UInt32, true),
        Field::new("hap1_ci_hi", DataType::UInt32, true),
        Field::new("hap2_ci_lo", DataType::UInt32, true),
        Field::new("hap2_ci_hi", DataType::UInt32, true),
        Field::new("hap1_ap", DataType::Float64, true),
        Field::new("hap2_ap", DataType::Float64, true),
        Field::new("hap1_meth", DataType::Float64, true),
        Field::new("hap2_meth", DataType::Float64, true),
        Field::new("min_span_reads", DataType::UInt16, true),
        Field::new("gq", DataType::UInt16, true),
        Field::new("filter_pass", DataType::Boolean, false),
        Field::new("second_copy_unseen", DataType::Boolean, false),
        Field::new("motif_switch", DataType::Boolean, false),
        Field::new("clinical_class", DataType::Utf8, false),
        Field::new("tralala_meta", DataType::Utf8, true),
    ]))
}

#[derive(Debug, Clone, Default)]
struct RepeatPredicates {
    contigs: Option<BTreeSet<String>>,
    trids: Option<BTreeSet<String>>,
    subject_ids: Option<BTreeSet<u64>>,
    unsatisfiable: bool,
}

impl RepeatPredicates {
    fn from_filters(filters: &[Expr]) -> Self {
        let mut out = Self::default();
        for f in filters {
            out.apply_expr(f);
        }
        out
    }

    fn apply_expr(&mut self, expr: &Expr) {
        match expr {
            Expr::BinaryExpr(BinaryExpr { left, op, right }) => match op {
                Operator::And => {
                    self.apply_expr(left);
                    self.apply_expr(right);
                }
                Operator::Eq => {
                    if let (Some(col), Some(lit)) = (extract_col(left), extract_lit(right)) {
                        self.apply_eq(col, lit);
                    } else if let (Some(lit), Some(col)) = (extract_lit(left), extract_col(right)) {
                        self.apply_eq(col, lit);
                    }
                }
                _ => {}
            },
            Expr::InList(in_list) if !in_list.negated => {
                if let Some(col) = extract_col(&in_list.expr) {
                    self.apply_in(col, &in_list.list);
                }
            }
            _ => {}
        }
    }

    fn apply_eq(&mut self, col: &str, lit: &ScalarValue) {
        match col {
            "contig" => {
                if let Some(s) = scalar_str(lit) {
                    intersect_set(
                        &mut self.contigs,
                        BTreeSet::from([s]),
                        &mut self.unsatisfiable,
                    );
                }
            }
            "trid" => {
                if let Some(s) = scalar_str(lit) {
                    intersect_set(
                        &mut self.trids,
                        BTreeSet::from([s]),
                        &mut self.unsatisfiable,
                    );
                }
            }
            "subject_id" => {
                if let Some(v) = scalar_u64(lit) {
                    intersect_set(
                        &mut self.subject_ids,
                        BTreeSet::from([v]),
                        &mut self.unsatisfiable,
                    );
                }
            }
            _ => {}
        }
    }

    fn apply_in(&mut self, col: &str, list: &[Expr]) {
        match col {
            "contig" => {
                let mut set = BTreeSet::new();
                for e in list {
                    let Some(s) = extract_lit(e).and_then(scalar_str) else {
                        return;
                    };
                    set.insert(s);
                }
                intersect_set(&mut self.contigs, set, &mut self.unsatisfiable);
            }
            "trid" => {
                let mut set = BTreeSet::new();
                for e in list {
                    let Some(s) = extract_lit(e).and_then(scalar_str) else {
                        return;
                    };
                    set.insert(s);
                }
                intersect_set(&mut self.trids, set, &mut self.unsatisfiable);
            }
            "subject_id" => {
                let mut set = BTreeSet::new();
                for e in list {
                    let Some(v) = extract_lit(e).and_then(scalar_u64) else {
                        return;
                    };
                    set.insert(v);
                }
                intersect_set(&mut self.subject_ids, set, &mut self.unsatisfiable);
            }
            _ => {}
        }
    }
}

fn intersect_set<T: Ord>(slot: &mut Option<BTreeSet<T>>, incoming: BTreeSet<T>, unsat: &mut bool) {
    if let Some(existing) = slot.as_mut() {
        existing.retain(|v| incoming.contains(v));
        if existing.is_empty() {
            *unsat = true;
        }
    } else {
        if incoming.is_empty() {
            *unsat = true;
        }
        *slot = Some(incoming);
    }
}

fn extract_col(expr: &Expr) -> Option<&str> {
    match expr {
        Expr::Column(c) => Some(c.name.as_str()),
        Expr::Cast(c) => extract_col(&c.expr),
        Expr::TryCast(c) => extract_col(&c.expr),
        _ => None,
    }
}

fn extract_lit(expr: &Expr) -> Option<&ScalarValue> {
    match expr {
        Expr::Literal(v, _) => Some(v),
        Expr::Cast(c) => extract_lit(&c.expr),
        Expr::TryCast(c) => extract_lit(&c.expr),
        _ => None,
    }
}

fn scalar_str(v: &ScalarValue) -> Option<String> {
    match v {
        ScalarValue::Utf8(Some(s))
        | ScalarValue::LargeUtf8(Some(s))
        | ScalarValue::Utf8View(Some(s)) => Some(s.clone()),
        _ => None,
    }
}

fn scalar_u64(v: &ScalarValue) -> Option<u64> {
    match v {
        ScalarValue::UInt64(Some(n)) => Some(*n),
        ScalarValue::UInt32(Some(n)) => Some(u64::from(*n)),
        ScalarValue::Int64(Some(n)) => u64::try_from(*n).ok(),
        ScalarValue::Int32(Some(n)) => u64::try_from(*n).ok(),
        _ => None,
    }
}

#[async_trait]
impl TableProvider for RepeatsTableProvider {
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
        Ok(vec![TableProviderFilterPushDown::Inexact; filters.len()])
    }

    async fn scan(
        &self,
        _state: &dyn Session,
        projection: Option<&[usize]>,
        filters: &[Expr],
        limit: Option<usize>,
    ) -> DfResult<Arc<dyn ExecutionPlan>> {
        let preds = RepeatPredicates::from_filters(filters);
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
                stream_repeats(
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
            "repeats",
            projected_schema,
            producer,
        )))
    }
}

struct RepeatBatchBuilders {
    trid: StringBuilder,
    contig: StringBuilder,
    start: UInt32Builder,
    end: UInt32Builder,
    motif: StringBuilder,
    sid: UInt64Builder,
    sample_name: StringBuilder,
    phased: BooleanBuilder,
    hap1_bp: UInt32Builder,
    hap2_bp: UInt32Builder,
    hap1_units: UInt32Builder,
    hap2_units: UInt32Builder,
    hap1_ci_lo: UInt32Builder,
    hap1_ci_hi: UInt32Builder,
    hap2_ci_lo: UInt32Builder,
    hap2_ci_hi: UInt32Builder,
    hap1_ap: Float64Builder,
    hap2_ap: Float64Builder,
    hap1_meth: Float64Builder,
    hap2_meth: Float64Builder,
    min_sd: UInt16Builder,
    gq: UInt16Builder,
    pass: BooleanBuilder,
    scu: BooleanBuilder,
    motif_switch: BooleanBuilder,
    clinical_class: StringBuilder,
    tralala_meta: StringBuilder,
    rows: usize,
}

impl RepeatBatchBuilders {
    fn new() -> Self {
        Self {
            trid: StringBuilder::new(),
            contig: StringBuilder::new(),
            start: UInt32Builder::new(),
            end: UInt32Builder::new(),
            motif: StringBuilder::new(),
            sid: UInt64Builder::new(),
            sample_name: StringBuilder::new(),
            phased: BooleanBuilder::new(),
            hap1_bp: UInt32Builder::new(),
            hap2_bp: UInt32Builder::new(),
            hap1_units: UInt32Builder::new(),
            hap2_units: UInt32Builder::new(),
            hap1_ci_lo: UInt32Builder::new(),
            hap1_ci_hi: UInt32Builder::new(),
            hap2_ci_lo: UInt32Builder::new(),
            hap2_ci_hi: UInt32Builder::new(),
            hap1_ap: Float64Builder::new(),
            hap2_ap: Float64Builder::new(),
            hap1_meth: Float64Builder::new(),
            hap2_meth: Float64Builder::new(),
            min_sd: UInt16Builder::new(),
            gq: UInt16Builder::new(),
            pass: BooleanBuilder::new(),
            scu: BooleanBuilder::new(),
            motif_switch: BooleanBuilder::new(),
            clinical_class: StringBuilder::new(),
            tralala_meta: StringBuilder::new(),
            rows: 0,
        }
    }

    fn finish_batch(
        &mut self,
        full_schema: &SchemaRef,
        projected_schema: &SchemaRef,
        projection: Option<&[usize]>,
    ) -> DfResult<RecordBatch> {
        let cols: Vec<ArrayRef> = vec![
            Arc::new(self.trid.finish()),
            Arc::new(self.contig.finish()),
            Arc::new(self.start.finish()),
            Arc::new(self.end.finish()),
            Arc::new(self.motif.finish()),
            Arc::new(self.sid.finish()),
            Arc::new(self.sample_name.finish()),
            Arc::new(self.phased.finish()),
            Arc::new(self.hap1_bp.finish()),
            Arc::new(self.hap2_bp.finish()),
            Arc::new(self.hap1_units.finish()),
            Arc::new(self.hap2_units.finish()),
            Arc::new(self.hap1_ci_lo.finish()),
            Arc::new(self.hap1_ci_hi.finish()),
            Arc::new(self.hap2_ci_lo.finish()),
            Arc::new(self.hap2_ci_hi.finish()),
            Arc::new(self.hap1_ap.finish()),
            Arc::new(self.hap2_ap.finish()),
            Arc::new(self.hap1_meth.finish()),
            Arc::new(self.hap2_meth.finish()),
            Arc::new(self.min_sd.finish()),
            Arc::new(self.gq.finish()),
            Arc::new(self.pass.finish()),
            Arc::new(self.scu.finish()),
            Arc::new(self.motif_switch.finish()),
            Arc::new(self.clinical_class.finish()),
            Arc::new(self.tralala_meta.finish()),
        ];
        self.rows = 0;
        let full = RecordBatch::try_new(Arc::clone(full_schema), cols)?;
        project_batch(full, projection, projected_schema)
    }
}

#[expect(
    clippy::too_many_lines,
    reason = "streaming SQL scan over .wtr shards with contig/TRID/subject pushdown and GDPR filter"
)]
async fn stream_repeats(
    store: Arc<SqlStoreContext>,
    preds: RepeatPredicates,
    limit: Option<usize>,
    full_schema: SchemaRef,
    projected_schema: SchemaRef,
    projection: Option<Vec<usize>>,
    tx: Sender<DfResult<RecordBatch>>,
) -> DfResult<()> {
    if preds.unsatisfiable || limit == Some(0) {
        return Ok(());
    }
    let Some(meta_dir) = store.meta_dir() else {
        return Ok(());
    };
    let tr_dir = meta_dir.join("tr");
    if !tr_dir.is_dir() {
        return Ok(());
    }
    let live_vec = store
        .engine
        .live_subjects(None)
        .map_err(|e| DataFusionError::Execution(format!("live_subjects: {e}")))?;
    let live: BTreeSet<GlobalSubjectId> = live_vec.into_iter().collect();

    // Hydrate sample names across live stripes once for this scan.
    let mut stripes = BTreeSet::new();
    for &sid in &live {
        if let Ok(st) = sid.stripe_id() {
            stripes.insert(st);
        }
    }
    let mut names: BTreeMap<GlobalSubjectId, String> = BTreeMap::new();
    for st in stripes {
        let map = store
            .stripe_sample_names(st)
            .await
            .map_err(|e| DataFusionError::Execution(format!("stripe_sample_names: {e}")))?;
        names.extend(map);
    }

    let mut subject_is_one_x: BTreeMap<GlobalSubjectId, bool> = BTreeMap::new();
    for &sid in &live {
        if let Ok(karyo) = store.engine.subject_karyotype(sid) {
            let one_x = matches!(
                karyo,
                SexKaryotype::XY | SexKaryotype::XYY | SexKaryotype::XO
            );
            let two_x = matches!(karyo, SexKaryotype::XX | SexKaryotype::XXY);
            if one_x || two_x {
                subject_is_one_x.insert(sid, one_x);
            }
        }
    }

    let shard_paths = collect_tr_shard_paths(&tr_dir, &preds, &store)?;
    let cryptor: Option<&dyn EnvelopeCryptor> =
        store.keyring().map(|k| k.as_ref() as &dyn EnvelopeCryptor);

    let mut b = RepeatBatchBuilders::new();
    let mut emitted = 0_usize;

    for path in shard_paths {
        let file_name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default();
        let aad = format!("tr/{file_name}").into_bytes();
        let bytes = fs::read(&path)
            .map_err(|e| DataFusionError::Execution(format!("read {}: {e}", path.display())))?;

        let loci: Vec<TrLocusRecord> = if let Some(ref wanted_trids) = preds.trids {
            let mut found = Vec::new();
            for trid in wanted_trids {
                if let Some(locus) =
                    TrCatalog::decode_locus_with_cryptor(&bytes, trid, &aad, cryptor).map_err(
                        |e| DataFusionError::Execution(format!("decode {}: {e}", path.display())),
                    )?
                {
                    found.push(locus);
                }
            }
            found
        } else {
            TrCatalog::decode_with_cryptor(&bytes, &aad, cryptor)
                .map_err(|e| DataFusionError::Execution(format!("decode {}: {e}", path.display())))?
                .loci
                .into_values()
                .collect()
        };

        for locus in loci {
            let motif_idx = locus.target_motif_idx();
            let primary_motif = locus.primary_motif().to_owned();
            for call in &locus.calls {
                if !live.contains(&call.subject_id) {
                    continue;
                }
                if preds
                    .subject_ids
                    .as_ref()
                    .is_some_and(|ids| !ids.contains(&call.subject_id.0))
                {
                    continue;
                }
                let sample_name = names
                    .get(&call.subject_id)
                    .cloned()
                    .unwrap_or_else(|| format!("S{}", call.subject_id.0));
                let is_one_x = subject_is_one_x.get(&call.subject_id).copied();
                let clinical = locus.classify_call(call, is_one_x);

                b.trid.append_value(&locus.trid);
                b.contig.append_value(&locus.contig);
                b.start.append_value(locus.start_0based);
                b.end.append_value(locus.end_0based_excl);
                b.motif.append_value(&primary_motif);
                b.sid.append_value(call.subject_id.0);
                b.sample_name.append_value(&sample_name);
                b.phased.append_value(call.phased);
                b.hap1_bp.append_option(call.hap1().map(|a| a.length_bp));
                b.hap2_bp.append_option(call.hap2().map(|a| a.length_bp));
                b.hap1_units
                    .append_option(call.hap1().and_then(|a| a.units_for(motif_idx)));
                b.hap2_units
                    .append_option(call.hap2().and_then(|a| a.units_for(motif_idx)));
                b.hap1_ci_lo
                    .append_option(call.hap1().and_then(|a| a.ci_lo));
                b.hap1_ci_hi
                    .append_option(call.hap1().and_then(|a| a.ci_hi));
                b.hap2_ci_lo
                    .append_option(call.hap2().and_then(|a| a.ci_lo));
                b.hap2_ci_hi
                    .append_option(call.hap2().and_then(|a| a.ci_hi));
                b.hap1_ap.append_option(
                    call.hap1()
                        .and_then(|a| a.ap_bps)
                        .map(|v| f64::from(v) / 10_000.0),
                );
                b.hap2_ap.append_option(
                    call.hap2()
                        .and_then(|a| a.ap_bps)
                        .map(|v| f64::from(v) / 10_000.0),
                );
                b.hap1_meth.append_option(
                    call.hap1()
                        .and_then(|a| a.meth_bps)
                        .map(|v| f64::from(v) / 10_000.0),
                );
                b.hap2_meth.append_option(
                    call.hap2()
                        .and_then(|a| a.meth_bps)
                        .map(|v| f64::from(v) / 10_000.0),
                );
                b.min_sd.append_option(call.min_span_reads());
                b.gq.append_option(call.gq);
                b.pass.append_value(call.flags.contains(TrCallFlags::PASS));
                b.scu
                    .append_value(call.flags.contains(TrCallFlags::SECOND_COPY_UNSEEN));
                b.motif_switch
                    .append_value(call.flags.contains(TrCallFlags::MOTIF_SWITCH));
                b.clinical_class.append_value(clinical.as_str());
                if call.tralala_meta.is_empty() {
                    b.tralala_meta.append_null();
                } else {
                    b.tralala_meta.append_value(&call.tralala_meta);
                }

                b.rows = b.rows.saturating_add(1);
                emitted = emitted.saturating_add(1);
                if b.rows >= DEFAULT_ARROW_BATCH_ROWS {
                    let batch =
                        b.finish_batch(&full_schema, &projected_schema, projection.as_deref())?;
                    if tx.send(Ok(batch)).await.is_err() {
                        return Ok(());
                    }
                }
                if limit.is_some_and(|lim| emitted >= lim) {
                    if b.rows > 0 {
                        let batch =
                            b.finish_batch(&full_schema, &projected_schema, projection.as_deref())?;
                        let _ = tx.send(Ok(batch)).await;
                    }
                    return Ok(());
                }
            }
        }
    }

    if b.rows > 0 {
        let batch = b.finish_batch(&full_schema, &projected_schema, projection.as_deref())?;
        let _ = tx.send(Ok(batch)).await;
    }
    Ok(())
}

fn collect_tr_shard_paths(
    tr_dir: &std::path::Path,
    preds: &RepeatPredicates,
    store: &SqlStoreContext,
) -> DfResult<Vec<PathBuf>> {
    if let Some(ref contigs) = preds.contigs {
        let mut allowed_cids: BTreeSet<ContigId> = BTreeSet::new();
        for c in contigs {
            if let Some(cid) = store.contigs.id_of(c) {
                allowed_cids.insert(cid);
            }
        }
        let mut paths = Vec::new();
        for cid in allowed_cids {
            let p = tr_dir.join(format!("c{}.wtr", cid.0));
            if p.exists() {
                paths.push(p);
            }
        }
        return Ok(paths);
    }
    let mut paths: Vec<PathBuf> = fs::read_dir(tr_dir)
        .map_err(|e| DataFusionError::Execution(format!("read_dir {}: {e}", tr_dir.display())))?
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.extension().and_then(|e| e.to_str()) == Some("wtr"))
        .collect();
    paths.sort();
    Ok(paths)
}
