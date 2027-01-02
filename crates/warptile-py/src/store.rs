//! Pure-Rust local Warptile store reader producing lazy streaming Arrow [`RecordBatchReader`]s
//! with window-level region pruning, uncompacted WAL visibility, pending-erasure safety checks,
//! and consequence-bitmap pushdown.

mod helpers;
mod sites;

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, PoisonError};

use arrow_array::{RecordBatch, RecordBatchReader};
use arrow_schema::{ArrowError, SchemaRef};
use warptile_capsule::{FileEnvelopeKeyring, WarpCapsuleData, WarpCapsuleReader};
use warptile_catalog::{
    EngineConfig, LocusQuery, LocusQueryResult, ManifestManager, QueryPolicy, StoreUri, WalRecord,
    WarptileEngine,
};
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, CapsuleDeltaEvent, ContigId, CoreError, EnvelopeCryptor,
    LocusAnchor, VariantClass, WINDOW_SIZE_BP, WindowId,
};
use warptile_io::{
    ArrowProjectionConfig, CohortVariantSite, ContigRegistry, DEFAULT_ARROW_BATCH_ROWS,
    build_projection_schema, export_arrow_batches, project_locus_results_to_record_batch,
};
use warptile_stripe::AlleleAnnotationTable;

use self::helpers::{
    build_projection_config, ensure_no_pending_erasure, insert_site, linear_pos_from_uid,
    load_contigs, load_keyring, merge_annotations, site_overlaps_region,
};
pub use self::helpers::{parse_arrow_column, parse_consequence_class, parse_region_spec};
use self::sites::{BlockEnds, load_sites_for_windows};

/// Parsed 0-based half-open genomic region filter (`chr`, `chr:pos`, or `chr:start-end`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RegionSpec {
    /// Target contig identifier.
    pub contig: ContigId,
    /// Inclusive 0-based start coordinate.
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate.
    pub end_0based_excl: u32,
}

/// Parameters controlling an Arrow scan over a Warptile store.
#[derive(Debug, Clone, Default)]
pub struct ScanRequest {
    /// Optional genomic region string (`"chr17"`, `"chr17:43044295"`, `"chr17:43044295-43125483"`).
    pub region: Option<String>,
    /// Optional projected column names (defaults to cohort summary or callset projection).
    pub fields: Vec<String>,
    /// Optional consequence filter names (`"missense"`, `"loss_of_function"`, etc.).
    pub consequences: Vec<String>,
    /// Target rows per emitted Arrow `RecordBatch` (`0` defaults to `8,192`).
    pub batch_size: usize,
}

/// Lightweight summary of an opened Warptile store.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StoreSummary {
    /// Store root path or URI.
    pub store: String,
    /// Active storage profile name (`clinical-dual`, `biobank-dual`, `locus-bcf`, `locus-gt`).
    pub storage_profile: String,
    /// Registered coordinate system, if set.
    pub coord_system: Option<String>,
    /// Number of registered callsets in the catalog.
    pub callset_count: u64,
    /// Number of distinct Super-Tile and WAL windows.
    pub window_count: usize,
    /// Committed catalog sequence number.
    pub committed_seq: u64,
}

enum StreamState {
    /// Lazy cohort scanner querying `batch_size` sites per `Iterator::next()` call.
    Cohort {
        engine: Arc<WarptileEngine>,
        contigs: Arc<ContigRegistry>,
        annotations: Option<AlleleAnnotationTable>,
        config: ArrowProjectionConfig,
        sites: Vec<(CohortVariantSite, bool)>,
        cursor: usize,
        batch_size: usize,
    },
    /// Lazy single-callset scanner projecting `batch_size` capsule rows per `Iterator::next()`.
    Callset {
        data: Box<WarpCapsuleData>,
        contigs: Arc<ContigRegistry>,
        annotations: Option<AlleleAnnotationTable>,
        config: ArrowProjectionConfig,
        cursor: usize,
        batch_size: usize,
    },
}

/// Owned lazy Arrow [`RecordBatchReader`] yielding `batch_size`-row `RecordBatch`es across
/// FFI/PyCapsule boundaries without materializing the full cohort table in RAM.
pub struct OwnedBatchStream {
    schema: SchemaRef,
    state: StreamState,
}

impl OwnedBatchStream {
    /// Returns the Arrow schema of the stream.
    #[must_use]
    pub fn schema_ref(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }

    fn next_cohort_batch(
        engine: &WarptileEngine,
        contigs: &ContigRegistry,
        annotations: Option<&AlleleAnnotationTable>,
        config: &ArrowProjectionConfig,
        sites: &[(CohortVariantSite, bool)],
        cursor: &mut usize,
        batch_size: usize,
    ) -> Option<Result<RecordBatch, ArrowError>> {
        loop {
            if *cursor >= sites.len() {
                return None;
            }
            let end = cursor.saturating_add(batch_size).min(sites.len());
            let slice = sites.get(*cursor..end)?;
            *cursor = end;
            let mut entries: Vec<(CohortVariantSite, LocusQueryResult)> =
                Vec::with_capacity(slice.len());
            for (site, wal_only) in slice {
                let query = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
                    .with_allele(site.allele_uid);
                let res = match engine.query_locus_an(&query) {
                    Ok(r) => r,
                    Err(e) => return Some(Err(ArrowError::ExternalError(Box::new(e)))),
                };
                if *wal_only && res.ac == 0 && res.carrier_subjects == 0 && res.somatic.is_empty() {
                    continue;
                }
                entries.push((site.clone(), res));
            }
            if entries.is_empty() {
                continue;
            }
            let batch =
                project_locus_results_to_record_batch(&entries, contigs, annotations, config)
                    .map_err(|e| ArrowError::ExternalError(Box::new(e)));
            return Some(batch);
        }
    }

    fn next_callset_batch(
        data: &WarpCapsuleData,
        contigs: &ContigRegistry,
        annotations: Option<&AlleleAnnotationTable>,
        config: &ArrowProjectionConfig,
        cursor: &mut usize,
        batch_size: usize,
    ) -> Option<Result<RecordBatch, ArrowError>> {
        loop {
            if *cursor >= data.records.len() {
                return None;
            }
            let mut end = cursor.saturating_add(batch_size).min(data.records.len());
            // Keep all records at the same (contig, pos) together so `*` star-maps never split.
            if let Some(last_key) = data
                .records
                .get(end.saturating_sub(1))
                .and_then(|r| record_locus_key(&r.anchor))
            {
                while let Some(next_key) = data
                    .records
                    .get(end)
                    .and_then(|r| record_locus_key(&r.anchor))
                {
                    if next_key == last_key {
                        end = end.saturating_add(1);
                    } else {
                        break;
                    }
                }
            }
            let slice = data.records.get(*cursor..end)?;
            *cursor = end;
            let mut chunk_data =
                WarpCapsuleData::new(data.callset_id, data.subject, data.modality, data.mode);
            chunk_data.catalog_epoch = data.catalog_epoch;
            chunk_data.partition = data.partition;
            chunk_data.records = slice.to_vec();
            chunk_data
                .spanning_deletions
                .clone_from(&data.spanning_deletions);
            let mut iter = export_arrow_batches(
                &chunk_data,
                contigs,
                annotations,
                config,
                slice.len().max(1),
            );
            if let Some(res) = iter.next() {
                return Some(res.map_err(|e| ArrowError::ExternalError(Box::new(e))));
            }
        }
    }
}

const fn record_locus_key(anchor: &LocusAnchor) -> Option<(ContigId, u32)> {
    match *anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => Some((contig, pos_0based)),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => Some((contig, start_0based)),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

impl Iterator for OwnedBatchStream {
    type Item = Result<RecordBatch, ArrowError>;

    fn next(&mut self) -> Option<Self::Item> {
        match &mut self.state {
            StreamState::Cohort {
                engine,
                contigs,
                annotations,
                config,
                sites,
                cursor,
                batch_size,
            } => Self::next_cohort_batch(
                engine,
                contigs,
                annotations.as_ref(),
                config,
                sites,
                cursor,
                *batch_size,
            ),
            StreamState::Callset {
                data,
                contigs,
                annotations,
                config,
                cursor,
                batch_size,
            } => Self::next_callset_batch(
                data,
                contigs,
                annotations.as_ref(),
                config,
                cursor,
                *batch_size,
            ),
        }
    }
}

impl RecordBatchReader for OwnedBatchStream {
    fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }
}

struct LoadedStore {
    engine: Arc<WarptileEngine>,
    contigs: Arc<ContigRegistry>,
    committed_seq: u64,
}

/// Opened handle to an existing local Warptile store supporting lazy window-pruned Arrow
/// `RecordBatchReader` scans with automatic manifest freshness checks.
pub struct WarptileStoreHandle {
    store_path: PathBuf,
    meta_dir: PathBuf,
    keyring: Option<Arc<FileEnvelopeKeyring>>,
    state: Mutex<LoadedStore>,
    /// Spares the next region reads the alleles before their region.
    block_ends: Mutex<BlockEnds>,
    runtime: tokio::runtime::Runtime,
}

impl WarptileStoreHandle {
    /// Opens an **existing** local Warptile store directory (failing with [`CoreError::NotFound`]
    /// if the path does not hold a catalog, never creating an empty store on typos).
    ///
    /// Refuses to open if an interrupted GDPR erasure (`warptile_meta/pending_erasure.bin`) is
    /// present, and fails with [`CoreError::NotFound`] if an explicit `keyring_path` is missing.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], [`CoreError::Storage`], or [`CoreError::Codec`] if the
    /// store cannot be safely opened.
    pub fn open(
        store: impl AsRef<Path>,
        local_state_dir: Option<&Path>,
        keyring_path: Option<&Path>,
        plaintext: bool,
    ) -> Result<Self, CoreError> {
        let store_path = store.as_ref().to_path_buf();
        if !store_path.exists() {
            return Err(CoreError::NotFound(format!(
                "warptile store {} does not exist",
                store_path.display()
            )));
        }
        let state_root = local_state_dir.unwrap_or(&store_path);
        let meta_dir = state_root.join("warptile_meta");
        ensure_no_pending_erasure(&meta_dir)?;
        let keyring = load_keyring(&meta_dir, keyring_path, plaintext)?;

        let runtime = tokio::runtime::Builder::new_current_thread()
            .enable_all()
            .build()
            .map_err(|e| CoreError::Storage(format!("init tokio runtime: {e}")))?;

        let loaded = Self::load_engine(&store_path, &meta_dir, keyring.as_ref(), &runtime)?;
        Ok(Self {
            store_path,
            meta_dir,
            keyring,
            state: Mutex::new(loaded),
            block_ends: Mutex::default(),
            runtime,
        })
    }

    fn load_engine(
        store_path: &Path,
        meta_dir: &Path,
        keyring: Option<&Arc<FileEnvelopeKeyring>>,
        runtime: &tokio::runtime::Runtime,
    ) -> Result<LoadedStore, CoreError> {
        let contigs = load_contigs(meta_dir)?;
        let config = EngineConfig {
            contig_kinds: contigs.ploidy_kind_map(),
            ..EngineConfig::default()
        };
        let uri = store_path.to_str().ok_or_else(|| {
            CoreError::Storage(format!("non-UTF-8 store path {}", store_path.display()))
        })?;
        let mut engine = runtime.block_on(WarptileEngine::open_existing(uri, config))?;
        if let Some(kr) = keyring {
            let cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
            engine.set_cryptor(Some(cryptor));
        }
        // Match CLI `count_every_call`: exports state all calls regardless of store min_gq policy.
        let policy = QueryPolicy {
            min_ref_band: CallabilityBand::Band1Low,
            ..engine.effective_query_policy()
        };
        engine.set_query_override(Some(policy));
        let committed_seq = engine.inspect_summary().committed_seq.map_or(0, |s| s.0);
        Ok(LoadedStore {
            engine: Arc::new(engine),
            contigs: Arc::new(contigs),
            committed_seq,
        })
    }

    fn current_snapshot(&self) -> Result<(Arc<WarptileEngine>, Arc<ContigRegistry>), CoreError> {
        ensure_no_pending_erasure(&self.meta_dir)?;
        let mut guard = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        let uri = self.store_path.to_str().ok_or_else(|| {
            CoreError::Storage(format!(
                "non-UTF-8 store path {}",
                self.store_path.display()
            ))
        })?;
        let (_, kv) = StoreUri::parse(uri)?.build_existing()?;
        let latest_seq = self
            .runtime
            .block_on(ManifestManager::new(kv, "").load_latest())?
            .map_or(0, |s| s.seq.0);
        if latest_seq != guard.committed_seq {
            *guard = Self::load_engine(
                &self.store_path,
                &self.meta_dir,
                self.keyring.as_ref(),
                &self.runtime,
            )?;
        }
        Ok((Arc::clone(&guard.engine), Arc::clone(&guard.contigs)))
    }

    /// Returns metadata summary for this store (refreshing if a newer snapshot was committed).
    ///
    /// # Errors
    /// Returns [`CoreError`] if a pending GDPR erasure is present or the store cannot be refreshed.
    pub fn summary(&self) -> Result<StoreSummary, CoreError> {
        let (engine, _) = self.current_snapshot()?;
        let summary = engine.inspect_summary();
        let windows = Self::select_windows(&engine, None);
        Ok(StoreSummary {
            store: self.store_path.display().to_string(),
            storage_profile: engine.storage_profile().as_str().to_owned(),
            coord_system: engine.coord_system().map(str::to_owned),
            callset_count: summary.active_callsets,
            window_count: windows.len(),
            committed_seq: summary.committed_seq.map_or(0, |s| s.0),
        })
    }

    /// Scans cohort variant summaries (`contig`, `pos_0based`, `ref`, `alt`, `allele_uid`, `ac`,
    /// `an_non_star`, `af`, `star_ac`, `hom_alt`, `consequence`) lazily in `batch_size`-row chunks
    /// into a streaming Arrow [`OwnedBatchStream`], pruning `64 kb` windows outside `request.region`.
    ///
    /// # Errors
    /// Returns [`CoreError`] on pending erasure, invalid region/fields/consequence, or tile errors.
    pub fn scan(&self, request: &ScanRequest) -> Result<OwnedBatchStream, CoreError> {
        let (engine, contigs) = self.current_snapshot()?;
        let region = request
            .region
            .as_deref()
            .map(|r| parse_region_spec(r, &contigs))
            .transpose()?;
        let config = build_projection_config(request, false)?;
        let batch_size = if request.batch_size == 0 {
            DEFAULT_ARROW_BATCH_ROWS
        } else {
            request.batch_size
        };

        let mut windows = Self::select_windows(&engine, region);
        let window_set: BTreeSet<WindowId> = windows.iter().copied().collect();
        let sidecar_sites = load_sites_for_windows(
            &self.meta_dir,
            &window_set,
            region,
            &mut self
                .block_ends
                .lock()
                .unwrap_or_else(PoisonError::into_inner),
        )?;
        // Without these sites nothing is known about the windows, so that all must be read.
        if let (Some(r), Some(sites)) = (region, &sidecar_sites) {
            let hit: BTreeSet<WindowId> = sites
                .values()
                .map(|s| WindowId::from_linear_pos(s.contig, s.pos_0based).0)
                .collect();
            windows.retain(|w| hit.contains(w) || w.window_idx >= r.start_0based / WINDOW_SIZE_BP);
        }
        let sidecar_sites = sidecar_sites.unwrap_or_default();
        let stripes = engine.known_stripes();
        let mut annotations = AlleleAnnotationTable::new(WindowId {
            contig: ContigId(0),
            window_idx: 0,
        });
        let mut unique_alleles: BTreeMap<(ContigId, u32, AlleleUid), (CohortVariantSite, bool)> =
            BTreeMap::new();

        for window in &windows {
            if let Some(ann) = engine.load_window_annotation_table(*window)? {
                merge_annotations(&mut annotations, &ann)?;
            }
            let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
            let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
            let wal_view = engine.memwal().view();
            for &stripe in &stripes {
                if let Some(view) = engine.load_super_tile_view(*window, stripe)? {
                    for (_, allele) in view.alleles_in_range(win_start, win_end)? {
                        let site = sidecar_sites.get(&allele.uid).cloned().unwrap_or_else(|| {
                            fallback_site(window.contig, allele.pos_0based, allele.uid)
                        });
                        if region.is_none_or(|r| site_overlaps_region(&site, r)) {
                            insert_site(&mut unique_alleles, site, false);
                        }
                    }
                }
                for entry in wal_view.entries(*window, stripe) {
                    if let WalRecord::CapsuleDelta {
                        event: CapsuleDeltaEvent::AlleleCountDelta { allele_uid, .. },
                        ..
                    } = &entry.record
                        && let Some(pos) = linear_pos_from_uid(allele_uid)
                    {
                        let site = sidecar_sites
                            .get(allele_uid)
                            .cloned()
                            .unwrap_or_else(|| fallback_site(window.contig, pos, *allele_uid));
                        if region.is_none_or(|r| site_overlaps_region(&site, r)) {
                            insert_site(&mut unique_alleles, site, true);
                        }
                    }
                }
            }
        }

        let schema = build_projection_schema(&config.columns);
        let ann_opt = (!annotations.is_empty()).then_some(annotations);
        let sites: Vec<(CohortVariantSite, bool)> = unique_alleles.into_values().collect();
        Ok(OwnedBatchStream {
            schema,
            state: StreamState::Cohort {
                engine,
                contigs,
                annotations: ann_opt,
                config,
                sites,
                cursor: 0,
                batch_size,
            },
        })
    }

    /// Scans a single `.warp` callset capsule (`callset_id`) lazily into a streaming Arrow
    /// [`OwnedBatchStream`], loading co-partitioned consequence annotations when present.
    ///
    /// # Errors
    /// Returns [`CoreError`] if the store is locus-only, has a pending erasure, the callset does
    /// not exist, or decryption/decoding fails.
    pub fn scan_callset(
        &self,
        callset_id: u64,
        request: &ScanRequest,
    ) -> Result<OwnedBatchStream, CoreError> {
        let (engine, contigs) = self.current_snapshot()?;
        if engine.storage_profile().is_locus_only() {
            return Err(CoreError::Codec(format!(
                "store profile {} has no per-callset capsules; use scan() instead",
                engine.storage_profile().as_str()
            )));
        }
        let config = build_projection_config(request, true)?;
        let batch_size = if request.batch_size == 0 {
            DEFAULT_ARROW_BATCH_ROWS
        } else {
            request.batch_size
        };
        let cryptor: Option<&dyn EnvelopeCryptor> =
            self.keyring.as_deref().map(|k| k as &dyn EnvelopeCryptor);
        let bytes = self
            .runtime
            .block_on(engine.read_callset_capsule(CallsetId(callset_id)))?;
        let data = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;

        let mut ann_windows: BTreeSet<WindowId> = BTreeSet::new();
        for rec in &data.records {
            if let Some((contig, pos)) = record_locus_key(&rec.anchor) {
                ann_windows.insert(WindowId::from_linear_pos(contig, pos).0);
            }
        }
        let mut annotations = AlleleAnnotationTable::new(WindowId {
            contig: ContigId(0),
            window_idx: 0,
        });
        for w in ann_windows {
            if let Some(ann) = engine.load_window_annotation_table(w)? {
                merge_annotations(&mut annotations, &ann)?;
            }
        }
        let ann_opt = (!annotations.is_empty()).then_some(annotations);

        let schema = build_projection_schema(&config.columns);
        Ok(OwnedBatchStream {
            schema,
            state: StreamState::Callset {
                data: Box::new(data),
                contigs,
                annotations: ann_opt,
                config,
                cursor: 0,
                batch_size,
            },
        })
    }

    fn select_windows(engine: &WarptileEngine, region: Option<RegionSpec>) -> Vec<WindowId> {
        let mut windows: BTreeSet<WindowId> = BTreeSet::new();
        let mut consider = |w: WindowId| {
            if let Some(r) = region {
                if w.contig != r.contig {
                    return;
                }
                let lo = w.window_idx.saturating_mul(WINDOW_SIZE_BP);
                // Large deletions can reach the region from any window before it.
                if lo >= r.end_0based_excl {
                    return;
                }
            }
            windows.insert(w);
        };
        for tile_id in engine.partitions().super_tiles.keys() {
            consider(tile_id.window);
        }
        let wal_view = engine.memwal().view();
        for stripe in engine.known_stripes() {
            for w in wal_view.windows_of_stripe(stripe) {
                consider(w);
            }
        }
        windows.into_iter().collect()
    }
}

const fn fallback_site(contig: ContigId, pos_0based: u32, uid: AlleleUid) -> CohortVariantSite {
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

#[cfg(test)]
#[path = "store_tests.rs"]
mod tests;
