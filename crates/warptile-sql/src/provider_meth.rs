//! Bounded `DataFusion` SQL `TableProvider`s for `methylation` and `methylation_sites` over
//! `WMTH\x02` (`s<sid>.wmeth`) and legacy `WMTH\x01` shards.
//!
//! Enforces bounded scans (requiring both lower & upper `pos_0based` bounds + `contig`, or
//! `subject_id`), per-file streaming, GDPR live-subject filtering, and fail-closed encryption.

#[path = "provider_meth_io.rs"]
mod io;

use std::collections::BTreeMap;
use std::future::Future;
use std::path::PathBuf;
use std::pin::Pin;
use std::sync::Arc;

use arrow_array::builder::{
    Float64Builder, StringBuilder, UInt16Builder, UInt32Builder, UInt64Builder,
};
use arrow_array::{ArrayRef, RecordBatch};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use async_trait::async_trait;
use datafusion::catalog::{Session, TableProvider};
use datafusion::common::{DataFusionError, Result as DfResult};
use datafusion::logical_expr::{Expr, TableProviderFilterPushDown, TableType};
use datafusion::physical_plan::ExecutionPlan;
use datafusion::prelude::SessionContext;
use io::{prepare_meth_scan, read_one_file_rows};
use tokio::sync::mpsc::Sender;
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{CoreError, GlobalSubjectId};
use warptile_io::DEFAULT_ARROW_BATCH_ROWS;
use warptile_io::meth_v2::{MethV2Haplotype, MethV2ModKind, MethV2Site};

use crate::pushdown::{ExtractedPredicates, classify_filters};
use crate::store_ctx::SqlStoreContext;
use crate::stream_exec::{WarptileScanExec, project_batch, project_schema};

type SiteKey = (String, u32, MethV2ModKind);
type SiteAggRow = (String, u32, MethV2ModKind, u32, u64, u64, f64, f64);

/// Registers the bounded `methylation` and `methylation_sites` SQL tables on `ctx`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `DataFusion` table registration fails.
pub fn register_meth_tables(
    ctx: &SessionContext,
    store: Arc<SqlStoreContext>,
    meta_dir: Option<PathBuf>,
    keyring: Option<Arc<FileEnvelopeKeyring>>,
) -> Result<(), CoreError> {
    let meth = Arc::new(MethylationTableProvider::new(
        Arc::clone(&store),
        meta_dir.clone(),
        keyring.clone(),
    ));
    let sites = Arc::new(MethylationSitesTableProvider::new(store, meta_dir, keyring));
    let _ = ctx.deregister_table("methylation");
    let _ = ctx.deregister_table("methylation_sites");
    ctx.register_table("methylation", meth)
        .map_err(|e| CoreError::Codec(format!("register SQL table methylation: {e}")))?;
    ctx.register_table("methylation_sites", sites)
        .map_err(|e| CoreError::Codec(format!("register SQL table methylation_sites: {e}")))?;
    Ok(())
}

/// Arrow schema for the `methylation` logical SQL table.
#[must_use]
pub fn methylation_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("subject_id", DataType::UInt64, false),
        Field::new("mod_kind", DataType::Utf8, false),
        Field::new("haplotype", DataType::Utf8, false),
        Field::new("valid_cov", DataType::UInt16, false),
        Field::new("mod_count", DataType::UInt16, false),
        Field::new("beta", DataType::Float64, false),
    ]))
}

/// Arrow schema for the `methylation_sites` logical SQL table.
#[must_use]
pub fn methylation_sites_schema() -> SchemaRef {
    Arc::new(Schema::new(vec![
        Field::new("contig", DataType::Utf8, false),
        Field::new("pos_0based", DataType::UInt32, false),
        Field::new("pos_1based", DataType::UInt32, false),
        Field::new("mod_kind", DataType::Utf8, false),
        Field::new("n_subjects", DataType::UInt32, false),
        Field::new("total_cov", DataType::UInt64, false),
        Field::new("total_mod", DataType::UInt64, false),
        Field::new("mean_beta", DataType::Float64, false),
        Field::new("weighted_beta", DataType::Float64, false),
    ]))
}

#[derive(Clone)]
pub(super) struct MethScanCtx {
    pub(super) store: Arc<SqlStoreContext>,
    pub(super) meta_dir: Option<PathBuf>,
    pub(super) keyring: Option<Arc<FileEnvelopeKeyring>>,
    pub(super) preds: ExtractedPredicates,
    pub(super) limit: Option<usize>,
    full_schema: SchemaRef,
    projected_schema: SchemaRef,
    projection: Option<Vec<usize>>,
}

impl MethScanCtx {
    fn new(
        store: &Arc<SqlStoreContext>,
        meta_dir: Option<&PathBuf>,
        keyring: Option<&Arc<FileEnvelopeKeyring>>,
        preds: ExtractedPredicates,
        limit: Option<usize>,
        full_schema: &SchemaRef,
        projection: Option<&[usize]>,
    ) -> DfResult<Self> {
        let proj_vec = projection.map(<[_]>::to_vec);
        let projected_schema = project_schema(full_schema, proj_vec.as_deref())?;
        Ok(Self {
            store: Arc::clone(store),
            meta_dir: meta_dir.cloned(),
            keyring: keyring.cloned(),
            preds,
            limit,
            full_schema: Arc::clone(full_schema),
            projected_schema,
            projection: proj_vec,
        })
    }
}

/// Bounded `DataFusion` `TableProvider` for per-subject methylation observations (`methylation`).
#[derive(Debug)]
pub struct MethylationTableProvider {
    store: Arc<SqlStoreContext>,
    meta_dir: Option<PathBuf>,
    keyring: Option<Arc<FileEnvelopeKeyring>>,
    schema: SchemaRef,
}

impl MethylationTableProvider {
    /// Creates a new `methylation` table provider.
    #[must_use]
    pub fn new(
        store: Arc<SqlStoreContext>,
        meta_dir: Option<PathBuf>,
        keyring: Option<Arc<FileEnvelopeKeyring>>,
    ) -> Self {
        Self {
            store,
            meta_dir,
            keyring,
            schema: methylation_schema(),
        }
    }
}

#[async_trait]
impl TableProvider for MethylationTableProvider {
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
        let has_bounded_region = preds.contigs.is_some()
            && preds.pos_0based_min.is_some()
            && preds.pos_0based_max.is_some();
        if !preds.unsatisfiable && !has_bounded_region && preds.subject_ids.is_none() {
            return Err(DataFusionError::Plan(
                "methylation table requires a WHERE filter on (contig AND bounded \
                 pos_0based/pos_1based range) or subject_id"
                    .to_owned(),
            ));
        }
        let scan_ctx = MethScanCtx::new(
            &self.store,
            self.meta_dir.as_ref(),
            self.keyring.as_ref(),
            preds,
            limit,
            &self.schema,
            projection,
        )?;
        let projected_schema = Arc::clone(&scan_ctx.projected_schema);
        let producer = Arc::new(move |tx: Sender<DfResult<RecordBatch>>| {
            let ctx = scan_ctx.clone();
            Box::pin(async move { stream_methylation(ctx, tx).await })
                as Pin<Box<dyn Future<Output = DfResult<()>> + Send>>
        });
        Ok(Arc::new(WarptileScanExec::new(
            "methylation",
            projected_schema,
            producer,
        )))
    }
}

/// Bounded `DataFusion` `TableProvider` for cohort-aggregated `CpG` site summaries.
#[derive(Debug)]
pub struct MethylationSitesTableProvider {
    store: Arc<SqlStoreContext>,
    meta_dir: Option<PathBuf>,
    keyring: Option<Arc<FileEnvelopeKeyring>>,
    schema: SchemaRef,
}

impl MethylationSitesTableProvider {
    /// Creates a new `methylation_sites` table provider.
    #[must_use]
    pub fn new(
        store: Arc<SqlStoreContext>,
        meta_dir: Option<PathBuf>,
        keyring: Option<Arc<FileEnvelopeKeyring>>,
    ) -> Self {
        Self {
            store,
            meta_dir,
            keyring,
            schema: methylation_sites_schema(),
        }
    }
}

#[async_trait]
impl TableProvider for MethylationSitesTableProvider {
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
        let has_bounded_region = preds.contigs.is_some()
            && preds.pos_0based_min.is_some()
            && preds.pos_0based_max.is_some();
        if !preds.unsatisfiable && !has_bounded_region {
            return Err(DataFusionError::Plan(
                "methylation_sites table requires a WHERE filter on contig AND bounded \
                 pos_0based/pos_1based range"
                    .to_owned(),
            ));
        }
        let scan_ctx = MethScanCtx::new(
            &self.store,
            self.meta_dir.as_ref(),
            self.keyring.as_ref(),
            preds,
            limit,
            &self.schema,
            projection,
        )?;
        let projected_schema = Arc::clone(&scan_ctx.projected_schema);
        let producer = Arc::new(move |tx: Sender<DfResult<RecordBatch>>| {
            let ctx = scan_ctx.clone();
            Box::pin(async move { stream_methylation_sites(ctx, tx).await })
                as Pin<Box<dyn Future<Output = DfResult<()>> + Send>>
        });
        Ok(Arc::new(WarptileScanExec::new(
            "methylation_sites",
            projected_schema,
            producer,
        )))
    }
}

async fn emit_cols(
    cols: Vec<ArrayRef>,
    ctx: &MethScanCtx,
    tx: &Sender<DfResult<RecordBatch>>,
) -> DfResult<bool> {
    let batch = RecordBatch::try_new(Arc::clone(&ctx.full_schema), cols)
        .map_err(|e| DataFusionError::ArrowError(Box::new(e), None))?;
    let projected = project_batch(batch, ctx.projection.as_deref(), &ctx.projected_schema)?;
    Ok(tx.send(Ok(projected)).await.is_ok())
}

pub(super) struct MethRow {
    pub(super) contig: String,
    pub(super) pos_0based: u32,
    pub(super) subject_id: GlobalSubjectId,
    pub(super) mod_kind: MethV2ModKind,
    pub(super) haplotype: MethV2Haplotype,
    pub(super) site: MethV2Site,
}

async fn stream_methylation(ctx: MethScanCtx, tx: Sender<DfResult<RecordBatch>>) -> DfResult<()> {
    if ctx.preds.unsatisfiable || ctx.limit == Some(0) {
        return Ok(());
    }
    let Some((files, live, v2_subjects)) = prepare_meth_scan(&ctx)? else {
        return Ok(());
    };
    let mut emitted = 0_usize;
    for (path, kind) in &files {
        let remaining = ctx.limit.map(|l| l.saturating_sub(emitted));
        if remaining == Some(0) {
            break;
        }
        let rows = read_one_file_rows(path, *kind, &ctx, &live, &v2_subjects, remaining)?;
        for chunk in rows.chunks(DEFAULT_ARROW_BATCH_ROWS) {
            let (mut contig_b, mut pos0_b, mut pos1_b) = (
                StringBuilder::new(),
                UInt32Builder::new(),
                UInt32Builder::new(),
            );
            let (mut sid_b, mut mod_b, mut hap_b) = (
                UInt64Builder::new(),
                StringBuilder::new(),
                StringBuilder::new(),
            );
            let (mut cov_b, mut k_b, mut beta_b) = (
                UInt16Builder::new(),
                UInt16Builder::new(),
                Float64Builder::new(),
            );
            for r in chunk {
                contig_b.append_value(&r.contig);
                pos0_b.append_value(r.pos_0based);
                pos1_b.append_value(r.pos_0based.saturating_add(1));
                sid_b.append_value(r.subject_id.0);
                mod_b.append_value(r.mod_kind.as_str());
                hap_b.append_value(r.haplotype.as_str());
                cov_b.append_value(r.site.valid_cov);
                k_b.append_value(r.site.mod_count);
                beta_b.append_value(r.site.beta());
            }
            emitted = emitted.saturating_add(chunk.len());
            let cols: Vec<ArrayRef> = vec![
                Arc::new(contig_b.finish()),
                Arc::new(pos0_b.finish()),
                Arc::new(pos1_b.finish()),
                Arc::new(sid_b.finish()),
                Arc::new(mod_b.finish()),
                Arc::new(hap_b.finish()),
                Arc::new(cov_b.finish()),
                Arc::new(k_b.finish()),
                Arc::new(beta_b.finish()),
            ];
            if !emit_cols(cols, &ctx, &tx).await? {
                return Ok(());
            }
        }
    }
    Ok(())
}

/// Per-subject site accumulator preferring `Combined` over disjoint `Hap1`/`Hap2`/`Unassigned`.
#[derive(Default)]
struct SubjectSiteAcc {
    combined: Option<(u64, u64)>,
    phased: (u64, u64),
}

impl SubjectSiteAcc {
    fn add(&mut self, hap: MethV2Haplotype, site: MethV2Site) {
        let (n, k) = (u64::from(site.valid_cov), u64::from(site.mod_count));
        if hap == MethV2Haplotype::Combined {
            let entry = self.combined.get_or_insert((0, 0));
            entry.0 = entry.0.saturating_add(n);
            entry.1 = entry.1.saturating_add(k);
        } else {
            self.phased.0 = self.phased.0.saturating_add(n);
            self.phased.1 = self.phased.1.saturating_add(k);
        }
    }

    const fn resolve(&self) -> (u64, u64) {
        match self.combined {
            Some(c) => c,
            None => self.phased,
        }
    }
}

#[allow(clippy::too_many_lines)]
async fn stream_methylation_sites(
    ctx: MethScanCtx,
    tx: Sender<DfResult<RecordBatch>>,
) -> DfResult<()> {
    if ctx.preds.unsatisfiable || ctx.limit == Some(0) {
        return Ok(());
    }
    let Some((files, live, v2_subjects)) = prepare_meth_scan(&ctx)? else {
        return Ok(());
    };
    let mut agg: BTreeMap<SiteKey, BTreeMap<GlobalSubjectId, SubjectSiteAcc>> = BTreeMap::new();
    for (path, kind) in &files {
        let rows = read_one_file_rows(path, *kind, &ctx, &live, &v2_subjects, None)?;
        for r in rows {
            agg.entry((r.contig, r.pos_0based, r.mod_kind))
                .or_default()
                .entry(r.subject_id)
                .or_default()
                .add(r.haplotype, r.site);
        }
    }

    let mut site_rows: Vec<SiteAggRow> = Vec::new();
    for ((contig, pos_0based, mod_kind), by_sub) in agg {
        let (mut n_sub, mut total_cov, mut total_mod, mut beta_sum) = (0_u32, 0_u64, 0_u64, 0.0);
        for acc in by_sub.into_values() {
            let (n, k) = acc.resolve();
            if n == 0 {
                continue;
            }
            n_sub = n_sub.saturating_add(1);
            total_cov = total_cov.saturating_add(n);
            total_mod = total_mod.saturating_add(k.min(n));
            #[expect(
                clippy::cast_precision_loss,
                reason = "exact for all realistic coverages"
            )]
            {
                beta_sum += (k.min(n) as f64) / (n as f64);
            }
        }
        if n_sub == 0 {
            continue;
        }
        let mean_beta = beta_sum / f64::from(n_sub);
        #[expect(clippy::cast_precision_loss, reason = "exact for cohort read totals")]
        let weighted_beta = if total_cov > 0 {
            (total_mod as f64) / (total_cov as f64)
        } else {
            0.0
        };
        site_rows.push((
            contig,
            pos_0based,
            mod_kind,
            n_sub,
            total_cov,
            total_mod,
            mean_beta,
            weighted_beta,
        ));
        if ctx.limit.is_some_and(|l| site_rows.len() >= l) {
            break;
        }
    }

    for chunk in site_rows.chunks(DEFAULT_ARROW_BATCH_ROWS) {
        let (mut contig_b, mut pos0_b, mut pos1_b) = (
            StringBuilder::new(),
            UInt32Builder::new(),
            UInt32Builder::new(),
        );
        let (mut mod_b, mut nsub_b, mut cov_b) = (
            StringBuilder::new(),
            UInt32Builder::new(),
            UInt64Builder::new(),
        );
        let (mut k_b, mut mbeta_b, mut wbeta_b) = (
            UInt64Builder::new(),
            Float64Builder::new(),
            Float64Builder::new(),
        );
        for (contig, pos_0based, mod_kind, n_sub, total_cov, total_mod, mean_beta, weighted_beta) in
            chunk
        {
            contig_b.append_value(contig);
            pos0_b.append_value(*pos_0based);
            pos1_b.append_value(pos_0based.saturating_add(1));
            mod_b.append_value(mod_kind.as_str());
            nsub_b.append_value(*n_sub);
            cov_b.append_value(*total_cov);
            k_b.append_value(*total_mod);
            mbeta_b.append_value(*mean_beta);
            wbeta_b.append_value(*weighted_beta);
        }
        let cols: Vec<ArrayRef> = vec![
            Arc::new(contig_b.finish()),
            Arc::new(pos0_b.finish()),
            Arc::new(pos1_b.finish()),
            Arc::new(mod_b.finish()),
            Arc::new(nsub_b.finish()),
            Arc::new(cov_b.finish()),
            Arc::new(k_b.finish()),
            Arc::new(mbeta_b.finish()),
            Arc::new(wbeta_b.finish()),
        ];
        if !emit_cols(cols, &ctx, &tx).await? {
            return Ok(());
        }
    }
    Ok(())
}
