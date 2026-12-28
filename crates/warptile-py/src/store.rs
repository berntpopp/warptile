//! Pure-Rust local Warptile store reader producing streaming Arrow [`RecordBatchReader`]s with
//! window-level region pruning and consequence-bitmap pushdown.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use arrow_array::{RecordBatch, RecordBatchReader};
use arrow_schema::{ArrowError, SchemaRef};
use warptile_capsule::{FileEnvelopeKeyring, WarpCapsuleReader};
use warptile_catalog::{EngineConfig, LocusQuery, LocusQueryResult, WalRecord, WarptileEngine};
use warptile_core::{
    AlleleUid, CallsetId, CapsuleDeltaEvent, ConsequenceClass, ContigId, CoreError,
    EnvelopeCryptor, VariantClass, WINDOW_SIZE_BP, WindowId,
};
use warptile_io::{
    ArrowColumn, ArrowProjectionConfig, CohortVariantSite, ContigRegistry,
    DEFAULT_ARROW_BATCH_ROWS, export_arrow_batches, export_locus_arrow_batches,
};
use warptile_stripe::AlleleAnnotationTable;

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
    /// Number of distinct compacted Super-Tile windows.
    pub window_count: usize,
    /// Committed catalog sequence number.
    pub committed_seq: u64,
}

/// Owned Arrow [`RecordBatchReader`] yielding pre-chunked `RecordBatch`es across FFI/PyCapsule
/// boundaries without borrowing the store.
pub struct OwnedBatchStream {
    schema: SchemaRef,
    batches: std::vec::IntoIter<RecordBatch>,
}

impl OwnedBatchStream {
    /// Builds an [`OwnedBatchStream`] from a schema and pre-built batches.
    #[must_use]
    pub fn new(schema: SchemaRef, batches: Vec<RecordBatch>) -> Self {
        Self {
            schema,
            batches: batches.into_iter(),
        }
    }

    /// Returns the Arrow schema of the stream.
    #[must_use]
    pub fn schema_ref(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }
}

impl Iterator for OwnedBatchStream {
    type Item = Result<RecordBatch, ArrowError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.batches.next().map(Ok)
    }
}

impl RecordBatchReader for OwnedBatchStream {
    fn schema(&self) -> SchemaRef {
        Arc::clone(&self.schema)
    }
}

/// Opened handle to a local Warptile store supporting window-pruned Arrow `RecordBatchReader` scans.
pub struct WarptileStoreHandle {
    store_path: PathBuf,
    engine: WarptileEngine,
    contigs: ContigRegistry,
    keyring: Option<Arc<FileEnvelopeKeyring>>,
    runtime: tokio::runtime::Runtime,
}

impl WarptileStoreHandle {
    /// Opens a local Warptile store directory.
    ///
    /// Reads `warptile_meta/contigs.json` when present (falling back to `GRCh38` defaults) and
    /// optionally loads `warptile_meta/keyring.wkey` unless `plaintext` is `true`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] if the store cannot be opened.
    pub fn open(
        store: impl AsRef<Path>,
        local_state_dir: Option<&Path>,
        keyring_path: Option<&Path>,
        plaintext: bool,
    ) -> Result<Self, CoreError> {
        let store_path = store.as_ref().to_path_buf();
        let state_root = local_state_dir.unwrap_or(&store_path);
        let meta_dir = state_root.join("warptile_meta");
        let contigs = load_contigs(&meta_dir)?;
        let keyring = load_keyring(&meta_dir, keyring_path, plaintext)?;

        let runtime = tokio::runtime::Builder::new_current_thread()
            .enable_all()
            .build()
            .map_err(|e| CoreError::Storage(format!("init tokio runtime: {e}")))?;

        let config = EngineConfig {
            contig_kinds: contigs.ploidy_kind_map(),
            ..EngineConfig::default()
        };
        let mut engine = runtime.block_on(WarptileEngine::open_local(&store_path, config))?;
        if let Some(ref kr) = keyring {
            let cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
            engine.set_cryptor(Some(cryptor));
        }

        Ok(Self {
            store_path,
            engine,
            contigs,
            keyring,
            runtime,
        })
    }

    /// Returns metadata summary for this store.
    #[must_use]
    pub fn summary(&self) -> StoreSummary {
        let summary = self.engine.inspect_summary();
        let windows = self.select_windows(None);
        StoreSummary {
            store: self.store_path.display().to_string(),
            storage_profile: self.engine.storage_profile().as_str().to_owned(),
            coord_system: self.engine.coord_system().map(str::to_owned),
            callset_count: summary.active_callsets,
            window_count: windows.len(),
            committed_seq: summary.committed_seq.map_or(0, |s| s.0),
        }
    }

    /// Scans cohort variant summaries (`contig`, `pos_0based`, `allele_uid`, `ac`, `an_non_star`,
    /// `star_ac`, `hom_alt`, `consequence`) into a streaming Arrow [`OwnedBatchStream`], pruning
    /// untouched `64 kb` Super-Tile windows outside `request.region`.
    ///
    /// # Errors
    /// Returns [`CoreError`] on invalid region/fields/consequence or tile read errors.
    pub fn scan(&self, request: &ScanRequest) -> Result<OwnedBatchStream, CoreError> {
        let region = request
            .region
            .as_deref()
            .map(|r| parse_region_spec(r, &self.contigs))
            .transpose()?;
        let config = build_projection_config(request, false)?;
        let batch_size = if request.batch_size == 0 {
            DEFAULT_ARROW_BATCH_ROWS
        } else {
            request.batch_size
        };

        let windows = self.select_windows(region);
        let stripes = self.engine.known_stripes();
        let mut annotations = AlleleAnnotationTable::new(WindowId {
            contig: ContigId(0),
            window_idx: 0,
        });
        let mut unique_alleles: BTreeMap<(ContigId, u32, AlleleUid), CohortVariantSite> =
            BTreeMap::new();

        for window in &windows {
            if let Some(ann) = self.engine.load_window_annotation_table(*window)? {
                merge_annotations(&mut annotations, &ann)?;
            }
            let win_start = window.window_idx.saturating_mul(WINDOW_SIZE_BP);
            let win_end = win_start.saturating_add(WINDOW_SIZE_BP);
            let (q_start, q_end) = match region {
                Some(r) => (
                    win_start.max(r.start_0based),
                    win_end.min(r.end_0based_excl),
                ),
                None => (win_start, win_end),
            };
            if q_start >= q_end {
                continue;
            }
            let wal_view = self.engine.memwal().view();
            for &stripe in &stripes {
                if let Some(view) = self.engine.load_super_tile_view(*window, stripe)? {
                    for (_, allele) in view.alleles_in_range(q_start, q_end)? {
                        insert_site(
                            &mut unique_alleles,
                            window.contig,
                            allele.pos_0based,
                            allele.uid,
                        );
                    }
                }
                for entry in wal_view.entries(*window, stripe) {
                    if let WalRecord::CapsuleDelta {
                        event: CapsuleDeltaEvent::AlleleCountDelta { allele_uid, .. },
                        ..
                    } = &entry.record
                        && let Some(pos) = linear_pos_from_uid(allele_uid)
                        && pos >= q_start
                        && pos < q_end
                    {
                        insert_site(&mut unique_alleles, window.contig, pos, *allele_uid);
                    }
                }
            }
        }

        let mut entries: Vec<(CohortVariantSite, LocusQueryResult)> =
            Vec::with_capacity(unique_alleles.len());
        for site in unique_alleles.into_values() {
            let query = LocusQuery::at(site.contig, site.pos_0based, site.variant_class)
                .with_allele(site.allele_uid);
            let res = self.engine.query_locus_an(&query)?;
            if res.ac == 0 && res.carrier_subjects == 0 && res.somatic.is_empty() {
                continue;
            }
            entries.push((site, res));
        }

        let ann_opt = (!annotations.is_empty()).then_some(&annotations);
        let iter =
            export_locus_arrow_batches(&entries, &self.contigs, ann_opt, &config, batch_size);
        let schema = iter.schema();
        let batches: Vec<RecordBatch> = iter.collect::<Result<_, _>>()?;
        Ok(OwnedBatchStream::new(schema, batches))
    }

    /// Scans a single `.warp` callset capsule (`callset_id`) into a streaming Arrow
    /// [`OwnedBatchStream`].
    ///
    /// # Errors
    /// Returns [`CoreError`] if the store is locus-only, the callset does not exist, or
    /// decryption/decoding fails.
    pub fn scan_callset(
        &self,
        callset_id: u64,
        request: &ScanRequest,
    ) -> Result<OwnedBatchStream, CoreError> {
        if self.engine.storage_profile().is_locus_only() {
            return Err(CoreError::Codec(format!(
                "store profile {} has no per-callset capsules; use scan() instead",
                self.engine.storage_profile().as_str()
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
            .block_on(self.engine.read_callset_capsule(CallsetId(callset_id)))?;
        let data = WarpCapsuleReader::open(&bytes, cryptor)?.read_all()?;
        let iter = export_arrow_batches(&data, &self.contigs, None, &config, batch_size);
        let schema = iter.schema();
        let batches: Vec<RecordBatch> = iter.collect::<Result<_, _>>()?;
        Ok(OwnedBatchStream::new(schema, batches))
    }

    fn select_windows(&self, region: Option<RegionSpec>) -> Vec<WindowId> {
        let mut windows: BTreeSet<WindowId> = BTreeSet::new();
        let mut consider = |w: WindowId| {
            if let Some(r) = region {
                if w.contig != r.contig {
                    return;
                }
                let lo = w.window_idx.saturating_mul(WINDOW_SIZE_BP);
                let hi = lo.saturating_add(WINDOW_SIZE_BP);
                if hi <= r.start_0based || lo >= r.end_0based_excl {
                    return;
                }
            }
            windows.insert(w);
        };
        for tile_id in self.engine.partitions().super_tiles.keys() {
            consider(tile_id.window);
        }
        let wal_view = self.engine.memwal().view();
        for stripe in self.engine.known_stripes() {
            for w in wal_view.windows_of_stripe(stripe) {
                consider(w);
            }
        }
        windows.into_iter().collect()
    }
}

fn insert_site(
    map: &mut BTreeMap<(ContigId, u32, AlleleUid), CohortVariantSite>,
    contig: ContigId,
    pos_0based: u32,
    uid: AlleleUid,
) {
    map.entry((contig, pos_0based, uid))
        .or_insert_with(|| CohortVariantSite {
            contig,
            pos_0based,
            record_id: None,
            ref_bases: Vec::new(),
            alt_bases: Vec::new(),
            allele_uid: uid,
            variant_class: VariantClass::Snv,
        });
}

fn linear_pos_from_uid(uid: &AlleleUid) -> Option<u32> {
    if uid.anchor_sort_key.first().copied() != Some(1) {
        return None;
    }
    let bytes: [u8; 4] = uid.anchor_sort_key.get(4..8)?.try_into().ok()?;
    Some(u32::from_be_bytes(bytes))
}

fn load_contigs(meta_dir: &Path) -> Result<ContigRegistry, CoreError> {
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
    meta_dir: &Path,
    keyring_path: Option<&Path>,
    plaintext: bool,
) -> Result<Option<Arc<FileEnvelopeKeyring>>, CoreError> {
    if plaintext && keyring_path.is_none() {
        return Ok(None);
    }
    let path = keyring_path.map_or_else(|| meta_dir.join("keyring.wkey"), Path::to_path_buf);
    if !path.exists() {
        return Ok(None);
    }
    let kr = FileEnvelopeKeyring::open_readonly(&path)?;
    Ok(Some(Arc::new(kr)))
}

fn merge_annotations(
    dst: &mut AlleleAnnotationTable,
    src: &AlleleAnnotationTable,
) -> Result<(), CoreError> {
    let row_count = u32::try_from(src.len()).unwrap_or(u32::MAX);
    for row in 0..row_count {
        let Some(uid) = src.allele_uid(row) else {
            continue;
        };
        let mut classes = Vec::new();
        if let Some(set) = src.consequences(row) {
            classes.extend(set.iter());
        }
        if !classes.is_empty() {
            let _ = dst.insert_allele(uid, &classes)?;
        }
    }
    Ok(())
}

fn build_projection_config(
    request: &ScanRequest,
    is_callset: bool,
) -> Result<ArrowProjectionConfig, CoreError> {
    let mut config = if !request.fields.is_empty() {
        let mut cols = Vec::with_capacity(request.fields.len());
        for raw in &request.fields {
            let col = parse_arrow_column(raw)?;
            if !cols.contains(&col) {
                cols.push(col);
            }
        }
        ArrowProjectionConfig {
            columns: cols,
            consequence_filter: None,
            require_all_consequences: false,
        }
    } else if is_callset {
        ArrowProjectionConfig::default_callset()
    } else {
        ArrowProjectionConfig::cohort_summary()
    };
    if !request.consequences.is_empty() {
        let classes: Vec<ConsequenceClass> = request
            .consequences
            .iter()
            .map(|c| parse_consequence_class(c))
            .collect::<Result<_, _>>()?;
        config = config.with_consequences(classes);
    }
    Ok(config)
}

/// Parses `chr`, `chr:pos`, or `chr:start-end` (1-based inclusive) into a [`RegionSpec`].
///
/// # Errors
/// Returns [`CoreError::NotFound`] for unknown contigs or [`CoreError::Codec`] for malformed spans.
pub fn parse_region_spec(text: &str, contigs: &ContigRegistry) -> Result<RegionSpec, CoreError> {
    let trimmed = text.trim();
    if let Some(contig) = contigs.id_of(trimmed) {
        return Ok(RegionSpec {
            contig,
            start_0based: 0,
            end_0based_excl: u32::MAX,
        });
    }
    let bad = || {
        CoreError::Codec(format!(
            "invalid region {text:?} (expected chr[:start[-end]])"
        ))
    };
    let (name, span) = trimmed
        .rsplit_once(':')
        .ok_or_else(|| CoreError::NotFound(format!("unknown contig {trimmed:?}")))?;
    let contig = contigs
        .id_of(name)
        .ok_or_else(|| CoreError::NotFound(format!("unknown contig {name:?}")))?;
    let (start_s, end_s) = span.split_once('-').unwrap_or((span, span));
    let start: u32 = start_s.parse().map_err(|_| bad())?;
    let end: u32 = if end_s.is_empty() {
        u32::MAX
    } else {
        end_s.parse().map_err(|_| bad())?
    };
    if start == 0 || end < start {
        return Err(bad());
    }
    Ok(RegionSpec {
        contig,
        start_0based: start - 1,
        end_0based_excl: end,
    })
}

/// Maps a column name string to an [`ArrowColumn`].
///
/// # Errors
/// Returns [`CoreError::Codec`] for unknown column names.
pub fn parse_arrow_column(raw: &str) -> Result<ArrowColumn, CoreError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "contig" => Ok(ArrowColumn::Contig),
        "pos" | "pos_0based" => Ok(ArrowColumn::Pos0Based),
        "allele_uid" | "uid" => Ok(ArrowColumn::AlleleUidHex),
        "subject" | "subject_id" => Ok(ArrowColumn::SubjectId),
        "dosage" => Ok(ArrowColumn::Dosage),
        "gt" => Ok(ArrowColumn::Gt),
        "filter" => Ok(ArrowColumn::Filter),
        "pass" => Ok(ArrowColumn::Pass),
        "gq" => Ok(ArrowColumn::Gq),
        "dp" => Ok(ArrowColumn::Dp),
        "vaf" => Ok(ArrowColumn::Vaf),
        "ps" => Ok(ArrowColumn::PhaseSet),
        "m5mc" => Ok(ArrowColumn::M5mc),
        "m5hmc" => Ok(ArrowColumn::M5hmc),
        "ac" => Ok(ArrowColumn::Ac),
        "an_non_star" => Ok(ArrowColumn::AnNonStar),
        "star_ac" => Ok(ArrowColumn::StarAc),
        "hom_alt" => Ok(ArrowColumn::HomAlt),
        "consequence" => Ok(ArrowColumn::Consequence),
        other => Err(CoreError::Codec(format!("unknown Arrow field {other:?}"))),
    }
}

/// Maps a consequence class string to a [`ConsequenceClass`].
///
/// # Errors
/// Returns [`CoreError::Codec`] for unknown consequence names.
pub fn parse_consequence_class(raw: &str) -> Result<ConsequenceClass, CoreError> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "missense" => Ok(ConsequenceClass::Missense),
        "loss_of_function" | "lof" | "loss-of-function" => Ok(ConsequenceClass::LossOfFunction),
        "synonymous" => Ok(ConsequenceClass::Synonymous),
        "splice" => Ok(ConsequenceClass::Splice),
        "intronic" => Ok(ConsequenceClass::Intronic),
        "intergenic" => Ok(ConsequenceClass::Intergenic),
        "regulatory" => Ok(ConsequenceClass::Regulatory),
        "structural" => Ok(ConsequenceClass::Structural),
        "repeat_expansion" | "repeat-expansion" => Ok(ConsequenceClass::RepeatExpansion),
        other => Err(CoreError::Codec(format!(
            "unknown consequence class {other:?}"
        ))),
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
mod tests {
    use arrow_array::{StringArray, UInt32Array, UInt64Array};
    use warptile_capsule::HeaderTemplateStore;
    use warptile_core::{CallsetId, GlobalSubjectId};
    use warptile_io::{VcfIngestOptions, ingest_vcf_str, into_callset_submission};

    use super::*;

    #[test]
    fn store_handle_scans_regions_and_callsets_into_arrow_batches() {
        let dir = tempfile::tempdir().unwrap();
        let store_path = dir.path().join("store");
        let rt = tokio::runtime::Builder::new_current_thread()
            .enable_all()
            .build()
            .unwrap();
        let vcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##contig=<ID=chr1,length=248956422>\n",
            "##contig=<ID=chr2,length=242193529>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
            "chr1\t100\t.\tA\tG\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:25:99\n",
            "chr1\t70000\t.\tC\tT\t50\tPASS\t.\tGT:DP:GQ\t1/1:35:99\t0/1:28:99\n",
            "chr2\t500\t.\tG\tA\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99\t0/0:30:99\n",
        );
        let mut headers = HeaderTemplateStore::new();
        let mut contigs = ContigRegistry::grch38_default();
        let opts = VcfIngestOptions {
            base_callset_id: CallsetId(1),
            base_subject_id: GlobalSubjectId(1),
            ..VcfIngestOptions::default()
        };
        let callsets = ingest_vcf_str(vcf, &opts, &mut headers, &mut contigs, None).unwrap();
        rt.block_on(async {
            let mut engine = WarptileEngine::open_local(&store_path, EngineConfig::default())
                .await
                .unwrap();
            for item in callsets {
                engine
                    .ingest_callset(into_callset_submission(item))
                    .await
                    .unwrap();
            }
            engine.flush().await.unwrap();
        });
        std::fs::create_dir_all(store_path.join("warptile_meta")).unwrap();
        std::fs::write(
            store_path.join("warptile_meta/contigs.json"),
            serde_json::to_vec(&contigs).unwrap(),
        )
        .unwrap();

        // Scan uncompacted WAL store BEFORE compaction -> must see all 3 alleles.
        let wal_handle = WarptileStoreHandle::open(&store_path, None, None, true).unwrap();
        let wal_rows: usize = wal_handle
            .scan(&ScanRequest::default())
            .unwrap()
            .map(|b| b.unwrap().num_rows())
            .sum();
        assert_eq!(wal_rows, 3, "uncompacted WAL scan must return all 3 sites");
        drop(wal_handle);

        // Compact all stripes and verify identical scan results from .wtl Super-Tiles.
        rt.block_on(async {
            let mut engine = WarptileEngine::open_local(&store_path, EngineConfig::default())
                .await
                .unwrap();
            for stripe in engine.known_stripes() {
                engine
                    .compact_stripe(stripe, warptile_catalog::CompactionOptions { force: true })
                    .await
                    .unwrap();
            }
        });

        let handle = WarptileStoreHandle::open(&store_path, None, None, true).unwrap();
        let summary = handle.summary();
        assert_eq!(summary.callset_count, 2);
        assert_eq!(summary.window_count, 3);

        // Full scan yields 3 alleles across chr1 and chr2.
        let all_batches: Vec<RecordBatch> = handle
            .scan(&ScanRequest::default())
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let total_rows: usize = all_batches.iter().map(RecordBatch::num_rows).sum();
        assert_eq!(total_rows, 3);

        // Region-pruned scan on chr1:65537-80000 yields only chr1:70000 (0-based 69999).
        let req = ScanRequest {
            region: Some("chr1:65537-80000".to_owned()),
            fields: vec![
                "contig".to_owned(),
                "pos_0based".to_owned(),
                "ac".to_owned(),
                "an_non_star".to_owned(),
            ],
            consequences: Vec::new(),
            batch_size: 2,
        };
        let reg_batches: Vec<RecordBatch> =
            handle.scan(&req).unwrap().map(Result::unwrap).collect();
        assert_eq!(reg_batches.len(), 1);
        let b = &reg_batches[0];
        assert_eq!(b.num_rows(), 1);
        let c = b.column(0).as_any().downcast_ref::<StringArray>().unwrap();
        let p = b.column(1).as_any().downcast_ref::<UInt32Array>().unwrap();
        let ac = b.column(2).as_any().downcast_ref::<UInt64Array>().unwrap();
        assert_eq!(c.value(0), "chr1");
        assert_eq!(p.value(0), 69_999);
        assert_eq!(ac.value(0), 3);

        // Single-callset scan reads capsule #1 directly.
        let cap_batches: Vec<RecordBatch> = handle
            .scan_callset(1, &ScanRequest::default())
            .unwrap()
            .map(Result::unwrap)
            .collect();
        let cap_rows: usize = cap_batches.iter().map(RecordBatch::num_rows).sum();
        assert_eq!(cap_rows, 3);
    }
}
