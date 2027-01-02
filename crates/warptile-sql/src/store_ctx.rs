//! Store context and pushdown telemetry shared across `DataFusion` SQL `TableProvider`s (`#31`).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_catalog::{
    CatalogContigRegistry, EngineConfig, QueryPolicy, StoreUri, WarptileEngine, WindowPageId,
};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    SubjectStripeId, VariantClass, WindowId,
};
use warptile_io::{CohortVariantSite, ContigRegistry};

/// Preloaded per-window legacy variant site metadata (for pre-V9 `.wmeta` / `alleles.json` stores,
/// loaded once per session rather than per window, `H10`).
pub type LegacyWindowSites = BTreeMap<WindowId, BTreeMap<AlleleUid, CohortVariantSite>>;

/// Preloaded legacy sample names keyed by `GlobalSubjectId` (`H10`).
pub type LegacySampleNames = BTreeMap<GlobalSubjectId, String>;

/// Options controlling how [`SqlStoreContext`] opens a Warptile store.
#[derive(Debug, Clone, Default)]
pub struct SqlOpenOptions {
    /// Optional local state directory containing `warptile_meta/` for remote or split-state stores.
    pub local_state_dir: Option<PathBuf>,
    /// Optional explicit envelope keyring path.
    pub keyring: Option<PathBuf>,
    /// Open without loading a keyring (plaintext stores).
    pub plaintext: bool,
}

/// Atomic counters tracking SQL predicate pushdown effectiveness.
#[derive(Debug, Default)]
pub struct SqlScanMetrics {
    /// Total `64 kb` store windows considered across queries.
    pub windows_total: AtomicU64,
    /// Windows eliminated by `(contig, pos)` region pushdown before decoding tiles.
    pub windows_pruned_region: AtomicU64,
    /// Windows eliminated by `.wtl.ann` consequence-bitmap pushdown before decoding `.wtl` tiles.
    pub windows_pruned_consequence: AtomicU64,
    /// `.wtl` tile views actually decoded during scan execution.
    pub tiles_decoded: AtomicU64,
    /// Stripes eliminated by `subject_id`/`stripe_id` pushdown before tile decode (`M11`).
    pub stripes_pruned: AtomicU64,
}

/// Point-in-time snapshot of [`SqlScanMetrics`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct SqlScanSnapshot {
    /// Total `64 kb` store windows considered.
    pub windows_total: u64,
    /// Windows eliminated by region pushdown (`0` tile decodes).
    pub windows_pruned_region: u64,
    /// Windows eliminated by `.wtl.ann` consequence-bitmap pushdown (`0` tile decodes).
    pub windows_pruned_consequence: u64,
    /// `.wtl` Super-Tile views decoded.
    pub tiles_decoded: u64,
    /// Subject stripes pruned.
    pub stripes_pruned: u64,
}

impl SqlScanMetrics {
    /// Captures a consistent snapshot of all counters.
    #[must_use]
    pub fn snapshot(&self) -> SqlScanSnapshot {
        SqlScanSnapshot {
            windows_total: self.windows_total.load(Ordering::Relaxed),
            windows_pruned_region: self.windows_pruned_region.load(Ordering::Relaxed),
            windows_pruned_consequence: self.windows_pruned_consequence.load(Ordering::Relaxed),
            tiles_decoded: self.tiles_decoded.load(Ordering::Relaxed),
            stripes_pruned: self.stripes_pruned.load(Ordering::Relaxed),
        }
    }

    /// Resets all counters to zero.
    pub fn reset(&self) {
        self.windows_total.store(0, Ordering::Relaxed);
        self.windows_pruned_region.store(0, Ordering::Relaxed);
        self.windows_pruned_consequence.store(0, Ordering::Relaxed);
        self.tiles_decoded.store(0, Ordering::Relaxed);
        self.stripes_pruned.store(0, Ordering::Relaxed);
    }
}

/// Shared read-only store context passed to all `DataFusion` `TableProvider`s.
pub struct SqlStoreContext {
    /// Opened read-only Warptile catalog engine (holds any CLI reader guard).
    pub engine: Arc<WarptileEngine>,
    /// Contig registry resolved from V9 `meta_catalog` (preserving exact `ContigId`s, `H11`)
    /// or `warptile_meta/contigs.json`.
    pub contigs: Arc<ContigRegistry>,
    /// Session-cached legacy allele metadata (`None` on V9 stores with `WALP`).
    legacy_sites: Option<Arc<LegacyWindowSites>>,
    /// Session-cached legacy sample names (`None` on V9 stores with `WCSP`).
    legacy_samples: Option<Arc<LegacySampleNames>>,
    /// Optional store envelope keyring for encrypted sidecars (`.wtr`, `.wmeth`).
    keyring: Option<Arc<FileEnvelopeKeyring>>,
    /// Optional `warptile_meta/` directory for sidecar shards (`.wtr`, `.wmeth`).
    meta_dir: Option<PathBuf>,
    /// Pushdown & tile-decode telemetry.
    pub metrics: Arc<SqlScanMetrics>,
}

impl std::fmt::Debug for SqlStoreContext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SqlStoreContext")
            .field("contigs", &self.contigs.len())
            .field("has_legacy_sites", &self.legacy_sites.is_some())
            .finish_non_exhaustive()
    }
}

impl SqlStoreContext {
    /// Wraps an already-opened, guarded [`WarptileEngine`] (e.g., from CLI `open_store_for_query`
    /// with reader guard, shared-state sync, pending erasure checks, and preloaded `.wmeta`
    /// metadata on pre-V9 stores, `H10`/`H11`).
    ///
    /// # Errors
    /// Returns catalog errors if V9 catalog contigs cannot be read.
    pub async fn from_opened(
        mut engine: WarptileEngine,
        mut contigs: ContigRegistry,
        legacy_sites: Option<LegacyWindowSites>,
        legacy_samples: Option<LegacySampleNames>,
        keyring: Option<Arc<FileEnvelopeKeyring>>,
        meta_dir: Option<PathBuf>,
    ) -> Result<Self, CoreError> {
        let policy = QueryPolicy {
            min_ref_band: CallabilityBand::Band1Low,
            ..engine.effective_query_policy()
        };
        engine.set_query_override(Some(policy));
        if let Some(cat_reg) = engine.catalog_contigs_opt().await? {
            contigs = merge_catalog_contigs(&contigs, &cat_reg)?;
        }
        Ok(Self {
            engine: Arc::new(engine),
            contigs: Arc::new(contigs),
            legacy_sites: legacy_sites.map(Arc::new),
            legacy_samples: legacy_samples.map(Arc::new),
            keyring,
            meta_dir,
            metrics: Arc::new(SqlScanMetrics::default()),
        })
    }

    /// Returns the store envelope keyring, if opened with encryption enabled.
    #[must_use]
    pub const fn keyring(&self) -> Option<&Arc<FileEnvelopeKeyring>> {
        self.keyring.as_ref()
    }

    /// Returns the local `warptile_meta/` sidecar directory, if available.
    #[must_use]
    pub fn meta_dir(&self) -> Option<&Path> {
        self.meta_dir.as_deref()
    }

    /// Opens an existing Warptile store URI for read-only `DataFusion` SQL queries.
    ///
    /// Note: CLI callers should prefer [`Self::from_opened`] over `open_store_for_query` so
    /// remote shared-file sync, reader locks, and legacy `.wmeta` metadata are loaded cleanly.
    ///
    /// # Errors
    /// Returns [`CoreError`] on missing store, pending GDPR erasure, unmigrated `.wmeta`-only
    /// store without preloaded metadata (`H10`), or catalog errors.
    pub async fn open(store_uri: &str, options: SqlOpenOptions) -> Result<Self, CoreError> {
        let parsed = StoreUri::parse(store_uri)?;
        let meta_dir = match (&parsed, &options.local_state_dir) {
            (_, Some(dir)) => Some(dir.join("warptile_meta")),
            (StoreUri::Local(path), None) => {
                if !path.is_dir() {
                    return Err(CoreError::NotFound(format!(
                        "warptile store {} does not exist",
                        path.display()
                    )));
                }
                Some(path.join("warptile_meta"))
            }
            _ => None,
        };
        if let Some(ref md) = meta_dir
            && md.join("pending_erasure.bin").exists()
        {
            return Err(CoreError::Storage(
                "store has an incomplete GDPR erasure (`pending_erasure.bin`); finish it before querying"
                    .to_owned(),
            ));
        }

        let sidecar_contigs = meta_dir
            .as_deref()
            .map(load_sidecar_contigs)
            .transpose()?
            .unwrap_or_else(ContigRegistry::grch38_default);
        let cfg = EngineConfig {
            contig_kinds: sidecar_contigs.ploidy_kind_map(),
            ..EngineConfig::default()
        };
        let mut engine = WarptileEngine::open_readonly_uri(&parsed, cfg).await?;
        let keyring = load_keyring(
            meta_dir.as_deref(),
            options.keyring.as_deref(),
            options.plaintext,
        )?;
        if let Some(ref kr) = keyring {
            let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
            engine.set_cryptor(Some(dyn_cryptor));
        }

        // H10: Load legacy `alleles.json` ONCE per session (never per window), and refuse
        // unmigrated `.wmeta`-only stores cleanly when opened directly without CLI metadata.
        let legacy_sites = if engine.has_catalog_metadata() {
            None
        } else if let Some(ref md) = meta_dir {
            let json_path = md.join("alleles.json");
            let wmeta_path = md.join("alleles.wmeta");
            if json_path.exists() {
                Some(load_legacy_alleles_json(&json_path)?)
            } else if wmeta_path.exists() {
                return Err(CoreError::Storage(
                    "unmigrated pre-V9 store uses binary `alleles.wmeta`; open via `warptile sql` \
                     CLI (`SqlStoreContext::from_opened`) or upgrade with `warptile migrate --to-v9`"
                        .to_owned(),
                ));
            } else {
                None
            }
        } else {
            None
        };

        Self::from_opened(
            engine,
            sidecar_contigs,
            legacy_sites,
            None,
            keyring,
            meta_dir,
        )
        .await
    }

    /// Lists all linear `64 kb` windows currently populated in compacted `.wtl` tiles or live WAL.
    ///
    /// Explicitly excludes non-linear pangenome graph windows (`GRAPH_CONTIG`) so unfiltered
    /// linear SQL queries over `variants`, `annotations`, and `genotypes` never fail on stores
    /// containing graph alleles (`M-6`).
    #[must_use]
    pub fn all_windows(&self) -> Vec<WindowId> {
        let mut windows: BTreeSet<WindowId> = BTreeSet::new();
        for tile_id in self.engine.partitions().super_tiles.keys() {
            if tile_id.window.contig != warptile_capsule::GRAPH_CONTIG {
                windows.insert(tile_id.window);
            }
        }
        for &w in self.engine.partitions().annotations.keys() {
            if w.contig != warptile_capsule::GRAPH_CONTIG {
                windows.insert(w);
            }
        }
        let wal = self.engine.memwal().view();
        for stripe in self.engine.known_stripes() {
            for w in wal.windows_of_stripe(stripe) {
                if w.contig != warptile_capsule::GRAPH_CONTIG {
                    windows.insert(w);
                }
            }
        }
        windows.into_iter().collect()
    }

    /// Counts the tiles that a scan of `stripes` in `window` decodes.
    pub(crate) fn count_tiles(&self, window: WindowId, stripes: &[SubjectStripeId]) {
        let partitions = self.engine.partitions();
        let tiles = stripes
            .iter()
            .filter(|&&s| partitions.tile_stripe_ref(window, s).is_some());
        let tiles = u64::try_from(tiles.count()).unwrap_or(u64::MAX);
        self.metrics
            .tiles_decoded
            .fetch_add(tiles, Ordering::Relaxed);
    }

    /// `REF`/`ALT` allele metadata of `window` and those near it: the V9 `WALP` page that holds it,
    /// which is read again only if `last` is another one, or the session-cached preloaded legacy
    /// index (`H10`).
    ///
    /// # Errors
    /// Returns KV, storage, or decoding errors if the V9 `WALP` page cannot be read.
    pub(crate) async fn sites_near(
        &self,
        window: WindowId,
        last: &mut Option<(WindowPageId, Arc<LegacyWindowSites>)>,
    ) -> Result<Arc<LegacyWindowSites>, CoreError> {
        if !self.engine.has_catalog_metadata() {
            return Ok(self.legacy_sites.clone().unwrap_or_default());
        }
        if let Some((_, sites)) = last.as_ref().filter(|(page, _)| page.has_window(window)) {
            return Ok(Arc::clone(sites));
        }
        let page = WindowPageId::of_annotation(window);
        let (first, last_window) = page.windows();
        let position = |pos: u64| u32::try_from(pos).unwrap_or(u32::MAX);
        let (start, end) = (first.start_pos_0based(), last_window.end_pos_0based());
        let records = self
            .engine
            .query_catalog_alleles_in_region(window.contig, position(start), position(end))
            .await?;
        let mut sites = LegacyWindowSites::new();
        for rec in records {
            let site = CohortVariantSite {
                contig: rec.contig,
                pos_0based: rec.pos_0based,
                record_id: rec.record_id,
                ref_bases: rec.ref_bases,
                alt_bases: rec.alt_bases,
                allele_uid: rec.allele_uid,
                variant_class: rec.variant_class,
                svlen: None,
            };
            let window = WindowId::from_linear_pos(site.contig, site.pos_0based).0;
            let window = sites.entry(window).or_default();
            window.insert(site.allele_uid, site);
        }
        let sites = Arc::new(sites);
        *last = Some((page, Arc::clone(&sites)));
        Ok(sites)
    }

    /// Loads sample names for `stripe` from V9 `WCSP` sample pages (when present) or from the
    /// session-cached legacy sample table (`H10`), falling back to `S<subject_id>`.
    ///
    /// # Errors
    /// Returns KV, decryption, or decoding errors if the sample page cannot be read.
    pub async fn stripe_sample_names(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<BTreeMap<GlobalSubjectId, String>, CoreError> {
        if self.engine.has_catalog_metadata() {
            let mut out = BTreeMap::new();
            let page = self.engine.query_catalog_samples_in_stripe(stripe).await?;
            for rec in page.entries.into_values() {
                out.insert(rec.subject, rec.sample_name);
            }
            return Ok(out);
        }
        let mut out = BTreeMap::new();
        if let Some(ref legacy) = self.legacy_samples {
            for (&sid, name) in legacy.as_ref() {
                if sid.stripe_id().ok() == Some(stripe) {
                    out.insert(sid, name.clone());
                }
            }
        }
        Ok(out)
    }
}

/// Preserves exact stored [`ContigId`]s from V9 `CatalogContigRegistry` (`H11`), preventing
/// custom contigs from being renumbered when merged into a [`ContigRegistry`].
fn merge_catalog_contigs(
    base: &ContigRegistry,
    cat_reg: &CatalogContigRegistry,
) -> Result<ContigRegistry, CoreError> {
    if cat_reg.entries.is_empty() {
        return Ok(base.clone());
    }
    let mut id_to_name: BTreeMap<ContigId, String> = base
        .iter()
        .map(|(id, name)| (id, name.to_owned()))
        .collect();
    let mut name_to_id: BTreeMap<String, ContigId> = base
        .iter()
        .map(|(id, name)| (name.to_owned(), id))
        .collect();
    let mut max_id = id_to_name.keys().map(|c| c.0).max().unwrap_or(25);
    for (&id, entry) in &cat_reg.entries {
        id_to_name.insert(id, entry.name.clone());
        name_to_id.insert(entry.name.clone(), id);
        max_id = max_id.max(id.0);
    }
    let next_dynamic = max_id.saturating_add(1).max(26);
    let value = serde_json::json!({
        "name_to_id": name_to_id,
        "id_to_name": id_to_name,
        "next_dynamic": next_dynamic,
    });
    serde_json::from_value(value)
        .map_err(|e| CoreError::Codec(format!("merge catalog contig registry: {e}")))
}

fn load_legacy_alleles_json(path: &Path) -> Result<LegacyWindowSites, CoreError> {
    let text = std::fs::read_to_string(path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let all: Vec<CohortVariantSite> = serde_json::from_str(&text)
        .map_err(|e| CoreError::Codec(format!("parse {}: {e}", path.display())))?;
    let mut by_win: LegacyWindowSites = BTreeMap::new();
    for site in all {
        let win = WindowId::from_linear_pos(site.contig, site.pos_0based).0;
        by_win.entry(win).or_default().insert(site.allele_uid, site);
    }
    Ok(by_win)
}

/// Fallback [`CohortVariantSite`] when neither `WALP` nor legacy metadata has base strings.
#[must_use]
pub const fn fallback_site(contig: ContigId, pos_0based: u32, uid: AlleleUid) -> CohortVariantSite {
    CohortVariantSite {
        contig,
        pos_0based,
        record_id: None,
        ref_bases: Vec::new(),
        alt_bases: Vec::new(),
        allele_uid: uid,
        variant_class: VariantClass::Snv,
        svlen: None,
    }
}

fn load_sidecar_contigs(meta_dir: &Path) -> Result<ContigRegistry, CoreError> {
    let path = meta_dir.join("contigs.json");
    if !path.exists() {
        return Ok(ContigRegistry::grch38_default());
    }
    let text = std::fs::read_to_string(&path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    serde_json::from_str(&text)
        .map_err(|e| CoreError::Codec(format!("parse {}: {e}", path.display())))
}

fn load_keyring(
    meta_dir: Option<&Path>,
    explicit: Option<&Path>,
    plaintext: bool,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if let Some(path) = explicit {
        if !path.exists() {
            return Err(CoreError::NotFound(format!(
                "keyring file {} does not exist",
                path.display()
            )));
        }
        return Ok(Some(Arc::new(FileEnvelopeKeyring::open_readonly(path)?)));
    }
    if plaintext {
        return Ok(None);
    }
    if let Some(md) = meta_dir {
        let default_path = md.join("keyring.wkey");
        if default_path.exists() {
            return Ok(Some(Arc::new(FileEnvelopeKeyring::open_readonly(
                &default_path,
            )?)));
        }
    }
    Ok(None)
}
