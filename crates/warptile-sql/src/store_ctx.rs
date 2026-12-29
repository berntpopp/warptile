//! Store context and pushdown telemetry shared across `DataFusion` SQL `TableProvider`s (`#31`).

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use serde::{Deserialize, Serialize};
use warptile_capsule::FileEnvelopeKeyring;
use warptile_catalog::{EngineConfig, QueryPolicy, StoreUri, WarptileEngine};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId,
    SubjectStripeId, VariantClass, WindowId,
};
use warptile_io::{CohortVariantSite, ContigRegistry};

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
    /// Stripes eliminated by `subject_id`/`stripe_id` pushdown.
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
    /// Opened read-only Warptile catalog engine.
    pub engine: Arc<WarptileEngine>,
    /// Contig registry resolved from V9 `meta_catalog` or `warptile_meta/contigs.json`.
    pub contigs: Arc<ContigRegistry>,
    /// Optional local `warptile_meta/` directory for legacy sidecar fallback.
    pub meta_dir: Option<PathBuf>,
    /// Pushdown & tile-decode telemetry.
    pub metrics: Arc<SqlScanMetrics>,
}

impl std::fmt::Debug for SqlStoreContext {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("SqlStoreContext")
            .field("contigs", &self.contigs.len())
            .field("has_meta_dir", &self.meta_dir.is_some())
            .finish_non_exhaustive()
    }
}

impl SqlStoreContext {
    /// Opens an existing Warptile store URI for read-only `DataFusion` SQL queries.
    ///
    /// # Errors
    /// Returns [`CoreError`] on missing store, pending GDPR erasure, or catalog errors.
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
        if let Some(kr) = load_keyring(
            meta_dir.as_deref(),
            options.keyring.as_deref(),
            options.plaintext,
        )? {
            let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(&kr);
            engine.set_cryptor(Some(dyn_cryptor));
        }
        // Match CLI `count_every_call` so SQL queries report all called alleles consistently.
        let policy = QueryPolicy {
            min_ref_band: CallabilityBand::Band1Low,
            ..engine.effective_query_policy()
        };
        engine.set_query_override(Some(policy));

        // Prefer V9 unified in-catalog contigs when present.
        let mut contigs = sidecar_contigs;
        if let Some(cat_reg) = engine.catalog_contigs_opt().await? {
            for entry in cat_reg.entries.into_values() {
                if contigs.id_of(&entry.name).is_none() {
                    let _ = contigs.register(&entry.name);
                }
            }
        }
        Ok(Self {
            engine: Arc::new(engine),
            contigs: Arc::new(contigs),
            meta_dir,
            metrics: Arc::new(SqlScanMetrics::default()),
        })
    }

    /// Lists all `64 kb` windows currently populated in compacted `.wtl` tiles or live WAL.
    #[must_use]
    pub fn all_windows(&self) -> Vec<WindowId> {
        let mut windows: BTreeSet<WindowId> = BTreeSet::new();
        for tile_id in self.engine.partitions().super_tiles.keys() {
            windows.insert(tile_id.window);
        }
        for &w in self.engine.partitions().annotations.keys() {
            windows.insert(w);
        }
        let wal = self.engine.memwal().view();
        for stripe in self.engine.known_stripes() {
            for w in wal.windows_of_stripe(stripe) {
                windows.insert(w);
            }
        }
        windows.into_iter().collect()
    }

    /// Loads `REF`/`ALT` allele metadata for `window` from V9 `WALP` pages when available, falling
    /// back to legacy `warptile_meta/alleles.json` if present.
    ///
    /// # Errors
    /// Returns KV, storage, or decoding errors if the allele page or JSON sidecar cannot be read.
    pub async fn window_allele_meta(
        &self,
        window: WindowId,
    ) -> Result<BTreeMap<AlleleUid, CohortVariantSite>, CoreError> {
        let mut out = BTreeMap::new();
        if self.engine.has_catalog_metadata() {
            for rec in self.engine.query_catalog_alleles_in_window(window).await? {
                out.insert(
                    rec.allele_uid,
                    CohortVariantSite {
                        contig: rec.contig,
                        pos_0based: rec.pos_0based,
                        record_id: rec.record_id,
                        ref_bases: rec.ref_bases,
                        alt_bases: rec.alt_bases,
                        allele_uid: rec.allele_uid,
                        variant_class: rec.variant_class,
                    },
                );
            }
            return Ok(out);
        }
        if let Some(ref md) = self.meta_dir {
            let json_path = md.join("alleles.json");
            if json_path.exists() {
                let text = std::fs::read_to_string(&json_path).map_err(|e| {
                    CoreError::Storage(format!("read {}: {e}", json_path.display()))
                })?;
                let all: Vec<CohortVariantSite> = serde_json::from_str(&text)
                    .map_err(|e| CoreError::Codec(format!("parse {}: {e}", json_path.display())))?;
                for s in all {
                    if WindowId::from_linear_pos(s.contig, s.pos_0based).0 == window {
                        out.insert(s.allele_uid, s);
                    }
                }
            }
        }
        Ok(out)
    }

    /// Loads sample names for `stripe` from V9 `WCSP` sample pages (when present), falling back to
    /// `S<subject_id>`.
    ///
    /// # Errors
    /// Returns KV, decryption, or decoding errors if the sample page cannot be read.
    pub async fn stripe_sample_names(
        &self,
        stripe: SubjectStripeId,
    ) -> Result<BTreeMap<GlobalSubjectId, String>, CoreError> {
        let mut out = BTreeMap::new();
        if self.engine.has_catalog_metadata() {
            let page = self.engine.query_catalog_samples_in_stripe(stripe).await?;
            for rec in page.entries.into_values() {
                out.insert(rec.subject, rec.sample_name);
            }
        }
        Ok(out)
    }
}

/// Fallback [`CohortVariantSite`] when neither `WALP` nor legacy `alleles.json` has base strings.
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
