//! Bounded `DataFusion` SQL `TableProvider`s for `methylation` and `methylation_sites` over
//! `WMTH\x02` (`s<sid>.wmeth`) and legacy `WMTH\x01` shards.
//!
//! Enforces bounded scans, GDPR live-subject filtering, and fail-closed encryption.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::future::Future;
use std::path::{Path, PathBuf};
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
use tokio::sync::mpsc::Sender;
use warptile_capsule::FileEnvelopeKeyring;
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};
use warptile_io::DEFAULT_ARROW_BATCH_ROWS;
use warptile_io::meth_v2::{
    MethFileKind, MethV2ModKind, MethV2Reader, MethV2Site, decode_legacy_v1_payload,
    list_meth_files,
};

use crate::pushdown::{ExtractedPredicates, classify_filters};
use crate::store_ctx::SqlStoreContext;
use crate::stream_exec::{WarptileScanExec, project_batch, project_schema};

const LEGACY_ENC_MAGIC: [u8; 8] = *b"WTCE\x01\x00\x00\x00";
const NAMES_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX);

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
struct MethScanCtx {
    store: Arc<SqlStoreContext>,
    meta_dir: Option<PathBuf>,
    keyring: Option<Arc<FileEnvelopeKeyring>>,
    preds: ExtractedPredicates,
    limit: Option<usize>,
    full_schema: SchemaRef,
    projected_schema: SchemaRef,
    projection: Option<Vec<usize>>,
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
        let has_region = preds.contigs.is_some()
            && (preds.pos_0based_min.is_some() || preds.pos_0based_max.is_some());
        if !preds.unsatisfiable && !has_region && preds.subject_ids.is_none() {
            return Err(DataFusionError::Plan(
                "methylation table requires a WHERE filter on (contig AND pos_0based/pos_1based) \
                 or subject_id"
                    .to_owned(),
            ));
        }
        let proj_vec = projection.map(<[_]>::to_vec);
        let projected_schema = project_schema(&self.schema, proj_vec.as_deref())?;
        let scan_ctx = MethScanCtx {
            store: Arc::clone(&self.store),
            meta_dir: self.meta_dir.clone(),
            keyring: self.keyring.clone(),
            preds,
            limit,
            full_schema: Arc::clone(&self.schema),
            projected_schema: Arc::clone(&projected_schema),
            projection: proj_vec,
        };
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
        let has_region = preds.contigs.is_some()
            && (preds.pos_0based_min.is_some() || preds.pos_0based_max.is_some());
        if !preds.unsatisfiable && !has_region {
            return Err(DataFusionError::Plan(
                "methylation_sites table requires a WHERE filter on contig AND \
                 pos_0based/pos_1based"
                    .to_owned(),
            ));
        }
        let proj_vec = projection.map(<[_]>::to_vec);
        let projected_schema = project_schema(&self.schema, proj_vec.as_deref())?;
        let scan_ctx = MethScanCtx {
            store: Arc::clone(&self.store),
            meta_dir: self.meta_dir.clone(),
            keyring: self.keyring.clone(),
            preds,
            limit,
            full_schema: Arc::clone(&self.schema),
            projected_schema: Arc::clone(&projected_schema),
            projection: proj_vec,
        };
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

async fn stream_methylation(ctx: MethScanCtx, tx: Sender<DfResult<RecordBatch>>) -> DfResult<()> {
    let rows = load_sql_meth_rows(
        &ctx.store,
        ctx.meta_dir.as_deref(),
        &ctx.preds,
        ctx.limit,
        ctx.keyring.as_deref(),
    )?;
    for chunk in rows.chunks(DEFAULT_ARROW_BATCH_ROWS) {
        let mut contig_b = StringBuilder::new();
        let mut pos0_b = UInt32Builder::new();
        let mut pos1_b = UInt32Builder::new();
        let mut sid_b = UInt64Builder::new();
        let mut mod_b = StringBuilder::new();
        let mut hap_b = StringBuilder::new();
        let mut cov_b = UInt16Builder::new();
        let mut k_b = UInt16Builder::new();
        let mut beta_b = Float64Builder::new();
        for r in chunk {
            contig_b.append_value(&r.contig);
            pos0_b.append_value(r.pos_0based);
            pos1_b.append_value(r.pos_0based.saturating_add(1));
            sid_b.append_value(r.subject_id.0);
            mod_b.append_value(r.mod_kind.as_str());
            hap_b.append_value(r.haplotype);
            cov_b.append_value(r.site.valid_cov);
            k_b.append_value(r.site.mod_count);
            beta_b.append_value(r.site.beta());
        }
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
    Ok(())
}

#[allow(clippy::too_many_lines)]
async fn stream_methylation_sites(
    ctx: MethScanCtx,
    tx: Sender<DfResult<RecordBatch>>,
) -> DfResult<()> {
    let rows = load_sql_meth_rows(
        &ctx.store,
        ctx.meta_dir.as_deref(),
        &ctx.preds,
        None,
        ctx.keyring.as_deref(),
    )?;
    let mut agg: BTreeMap<SiteKey, BTreeMap<GlobalSubjectId, (u64, u64)>> = BTreeMap::new();
    for r in rows {
        let entry = agg
            .entry((r.contig, r.pos_0based, r.mod_kind))
            .or_default()
            .entry(r.subject_id)
            .or_insert((0, 0));
        entry.0 = entry.0.saturating_add(u64::from(r.site.valid_cov));
        entry.1 = entry.1.saturating_add(u64::from(r.site.mod_count));
    }

    let mut site_rows: Vec<SiteAggRow> = Vec::new();
    for ((contig, pos_0based, mod_kind), by_sub) in agg {
        let (mut n_sub, mut total_cov, mut total_mod, mut beta_sum) = (0_u32, 0_u64, 0_u64, 0.0);
        for (n, k) in by_sub.into_values() {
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
        let mut contig_b = StringBuilder::new();
        let mut pos0_b = UInt32Builder::new();
        let mut pos1_b = UInt32Builder::new();
        let mut mod_b = StringBuilder::new();
        let mut nsub_b = UInt32Builder::new();
        let mut cov_b = UInt64Builder::new();
        let mut k_b = UInt64Builder::new();
        let mut mbeta_b = Float64Builder::new();
        let mut wbeta_b = Float64Builder::new();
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

struct MethRow {
    contig: String,
    pos_0based: u32,
    subject_id: GlobalSubjectId,
    mod_kind: MethV2ModKind,
    haplotype: &'static str,
    site: MethV2Site,
}

fn load_sql_meth_rows(
    store: &SqlStoreContext,
    meta_dir: Option<&Path>,
    preds: &ExtractedPredicates,
    limit: Option<usize>,
    keyring: Option<&FileEnvelopeKeyring>,
) -> DfResult<Vec<MethRow>> {
    if preds.unsatisfiable || limit == Some(0) {
        return Ok(Vec::new());
    }
    let Some(dir) = meta_dir.map(|d| d.join("meth")) else {
        return Ok(Vec::new());
    };
    let live: BTreeSet<GlobalSubjectId> = store
        .engine
        .live_subjects(None)
        .map_err(|e| DataFusionError::Execution(e.to_string()))?
        .into_iter()
        .collect();
    let files = list_meth_files(&dir).map_err(|e| DataFusionError::Execution(e.to_string()))?;
    let pos_lo = preds.pos_0based_min.unwrap_or(0);
    let pos_hi_excl = preds
        .pos_0based_max
        .map_or(u32::MAX, |m| m.saturating_add(1));
    let cryptor: Option<&dyn EnvelopeCryptor> = keyring.map(|k| k as &dyn EnvelopeCryptor);
    let mut rows = Vec::new();
    for (path, kind) in &files {
        match *kind {
            MethFileKind::V2Subject(sid) => {
                if !live.contains(&sid)
                    || preds
                        .subject_ids
                        .as_ref()
                        .is_some_and(|ids| !ids.contains(&sid.0))
                {
                    continue;
                }
                let mut reader = MethV2Reader::open(path)
                    .map_err(|e| DataFusionError::Execution(e.to_string()))?;
                let contigs: Vec<String> = reader
                    .contigs
                    .iter()
                    .filter(|c| contig_matches_preds(c, preds, &store.contigs))
                    .cloned()
                    .collect();
                for contig in contigs {
                    let blocks = reader
                        .read_region(&contig, pos_lo, pos_hi_excl, None, None, cryptor)
                        .map_err(|e| DataFusionError::Execution(e.to_string()))?;
                    for ((mod_kind, hap), sites) in blocks {
                        for site in sites {
                            rows.push(MethRow {
                                contig: contig.clone(),
                                pos_0based: site.pos_0based,
                                subject_id: sid,
                                mod_kind,
                                haplotype: hap.as_str(),
                                site,
                            });
                            if limit.is_some_and(|l| rows.len() >= l) {
                                return Ok(rows);
                            }
                        }
                    }
                }
            }
            MethFileKind::LegacyContigSubject(_, sid) => {
                if !live.contains(&sid)
                    || preds
                        .subject_ids
                        .as_ref()
                        .is_some_and(|ids| !ids.contains(&sid.0))
                {
                    continue;
                }
                read_legacy_file_rows(
                    path,
                    &live,
                    store,
                    preds,
                    pos_lo,
                    pos_hi_excl,
                    keyring,
                    &mut rows,
                )?;
            }
            MethFileKind::LegacyContigOrSentinel(_) => {
                read_legacy_file_rows(
                    path,
                    &live,
                    store,
                    preds,
                    pos_lo,
                    pos_hi_excl,
                    keyring,
                    &mut rows,
                )?;
            }
        }
        if limit.is_some_and(|l| rows.len() >= l) {
            rows.truncate(limit.unwrap_or(rows.len()));
            return Ok(rows);
        }
    }
    Ok(rows)
}

#[allow(clippy::too_many_arguments)]
fn read_legacy_file_rows(
    path: &Path,
    live: &BTreeSet<GlobalSubjectId>,
    store: &SqlStoreContext,
    preds: &ExtractedPredicates,
    pos_lo: u32,
    pos_hi_excl: u32,
    keyring: Option<&FileEnvelopeKeyring>,
    out: &mut Vec<MethRow>,
) -> DfResult<()> {
    let stored = fs::read(path)
        .map_err(|e| DataFusionError::Execution(format!("read {}: {e}", path.display())))?;
    let plain = if let Some(ct) = stored.strip_prefix(&LEGACY_ENC_MAGIC) {
        let kr = keyring.ok_or_else(|| {
            DataFusionError::Execution(
                "encrypted methylation shard cannot be read without the store keyring".to_owned(),
            )
        })?;
        let name = path
            .file_name()
            .and_then(|n| n.to_str())
            .unwrap_or_default();
        let aad = format!("meth/{name}").into_bytes();
        kr.decrypt_with_aad(NAMES_SUBJECT, ct, &aad)
            .map_err(|e| DataFusionError::Execution(e.to_string()))?
    } else {
        stored
    };
    let decoded =
        decode_legacy_v1_payload(&plain).map_err(|e| DataFusionError::Execution(e.to_string()))?;
    for (sid, tracks) in decoded {
        if !live.contains(&sid)
            || preds
                .subject_ids
                .as_ref()
                .is_some_and(|ids| !ids.contains(&sid.0))
        {
            continue;
        }
        for ((contig, mod_kind, hap), sites) in tracks {
            if !contig_matches_preds(&contig, preds, &store.contigs) {
                continue;
            }
            for site in sites {
                if site.pos_0based >= pos_lo && site.pos_0based < pos_hi_excl {
                    out.push(MethRow {
                        contig: contig.clone(),
                        pos_0based: site.pos_0based,
                        subject_id: sid,
                        mod_kind,
                        haplotype: hap.as_str(),
                        site,
                    });
                }
            }
        }
    }
    Ok(())
}

fn contig_matches_preds(
    contig: &str,
    preds: &ExtractedPredicates,
    registry: &warptile_io::ContigRegistry,
) -> bool {
    let Some(allowed) = &preds.contigs else {
        return true;
    };
    let cid = registry.id_of(contig);
    allowed
        .iter()
        .any(|c| c == contig || (cid.is_some() && registry.id_of(c) == cid))
}
