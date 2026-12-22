//! Single-framed `.wtl.col` [`DetachedColumn`] swaps, `.wtl.ann` allele annotations (including
//! pangenome graph snarls), and single-CAS batched `.wtl` stripe compactions on [`WarptileEngine`].

use std::collections::BTreeMap;

use bytes::Bytes;
use warptile_core::{
    AlleleUid, ConsequenceSet, CoreError, FieldId, SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{ColumnValue, DetachedColumn, DetachedColumnKind};

use crate::compactor::{CompactionOptions, StripeCompactionInput, StripeCompactionResult};
use crate::engine::{DATA_PREFIX, WarptileEngine, fetch};
use crate::engine_commit::StagedStripeCompaction;
use crate::facts::{Fact, allele_graph_snarl_node, allele_linear_locus, graph_snarl_window_pos};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes};
use crate::manifest::{ColumnVersionRef, DetachedColumnDescriptor, StripeStateRef};
use crate::memwal::{CATALOG_WINDOW, WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord, WalShardKey};
use crate::model::PlaneEntry;
use crate::tile_codec::{classify_live_planes, extract_facts_from_tile_view, fresh_wtl_object_key};

type StripeBaseLoad = (
    BTreeMap<WindowId, BTreeMap<Fact, i64>>,
    BTreeMap<WindowId, BTreeMap<AlleleUid, PlaneEntry>>,
);

impl WarptileEngine {
    /// Atomically swaps a detached `FieldId` vertical `.wtl.col` column payload for `super_tile`
    /// without touching genotype planes.
    ///
    /// When `payload` is already an encoded [`DetachedColumn`] (`MAGIC_COLUMN_V1` + CRC32), it is
    /// validated with [`DetachedColumn::decode`] and stored directly **without double-framing** so
    /// [`DetachedColumn::decode`] succeeds on the raw `.wtl.col` object. When `payload` is raw
    /// unframed cell bytes, it is stored inside a genuine single-framed [`DetachedColumn`]
    /// (`DetachedColumnKind::CustomBytes`).
    ///
    /// # Errors
    /// Returns [`DetachedColumn`] validation or `PutMode::Create` object-store errors.
    pub async fn swap_detached_column(
        &mut self,
        super_tile: SuperTileId,
        field: FieldId,
        name: &str,
        payload: &[u8],
    ) -> Result<ColumnVersionRef, CoreError> {
        let prev = self
            .staged
            .columns
            .get(&field)
            .and_then(|d| d.versions.get(&super_tile))
            .map_or(0, |v| v.version);
        let version = prev.checked_add(1).ok_or(CoreError::IntegerOverflow {
            context: "detached column version",
        })?;

        let (wire_bytes, raw_passthrough) = if DetachedColumn::is_framed(payload) {
            let _verified = DetachedColumn::decode(payload)?;
            (payload.to_vec(), true)
        } else {
            let base_stripe = SubjectStripeId(super_tile.stripe_group.saturating_mul(256));
            let col = DetachedColumn::from_cells(
                field,
                DetachedColumnKind::CustomBytes,
                version,
                super_tile.window,
                base_stripe,
                &[(0, ColumnValue::Bytes(payload))],
            )?;
            (col.encode()?, false)
        };

        let byte_len = len_u64(wire_bytes.len(), "detached column length")?;
        let uid = fresh_object_uid()?;
        let object_key = format!(
            "{DATA_PREFIX}/columns/f{:010}/c{:05}_w{:010}_g{:010}/v{version:010}_{uid}.wtl.col",
            field.0,
            super_tile.window.contig.0,
            super_tile.window.window_idx,
            super_tile.stripe_group
        );
        put_create_bytes(&self.store, &object_key, wire_bytes).await?;

        let version_ref = ColumnVersionRef {
            object_key: object_key.clone(),
            version,
            byte_len,
            raw_passthrough,
        };
        let entry = self
            .staged
            .columns
            .entry(field)
            .or_insert_with(|| DetachedColumnDescriptor {
                field,
                name: name.to_owned(),
                versions: BTreeMap::new(),
            });
        name.clone_into(&mut entry.name);
        entry.versions.insert(super_tile, version_ref.clone());
        self.wal.append(
            WalShardKey {
                window: super_tile.window,
                stripe: WINDOW_GLOBAL_STRIPE,
            },
            WalRecord::FieldSwap {
                super_tile,
                field,
                name: name.to_owned(),
                object_key,
                version,
                byte_len,
                raw_passthrough,
            },
        );
        Ok(version_ref)
    }

    /// Reads and CRC-verifies the active detached `FieldId` `.wtl.col` column for `super_tile` via
    /// [`DetachedColumn::decode`].
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], storage errors, or `.wtl.col` CRC/codec errors.
    pub async fn read_detached_column(
        &self,
        super_tile: SuperTileId,
        field: FieldId,
    ) -> Result<Bytes, CoreError> {
        let version_ref = self
            .staged
            .columns
            .get(&field)
            .and_then(|d| d.versions.get(&super_tile))
            .ok_or_else(|| {
                CoreError::NotFound(format!(
                    "detached column field {} for window {}:{} group {}",
                    field.0,
                    super_tile.window.contig.0,
                    super_tile.window.window_idx,
                    super_tile.stripe_group
                ))
            })?;
        let raw = fetch(&self.store, &version_ref.object_key).await?;
        let decoded = DetachedColumn::decode(&raw)?;
        if version_ref.raw_passthrough {
            return Ok(raw);
        }
        let Some(ColumnValue::Bytes(cell)) = decoded.get(0) else {
            return Err(CoreError::Codec(
                "missing payload cell in detached column".to_owned(),
            ));
        };
        Ok(Bytes::copy_from_slice(cell))
    }

    /// Decodes the active `.wtl.col` object for `(super_tile, field)` directly as a typed
    /// [`DetachedColumn`].
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], storage errors, or `.wtl.col` decoding errors.
    pub async fn decode_detached_column(
        &self,
        super_tile: SuperTileId,
        field: FieldId,
    ) -> Result<DetachedColumn, CoreError> {
        let version_ref = self
            .staged
            .columns
            .get(&field)
            .and_then(|d| d.versions.get(&super_tile))
            .ok_or_else(|| {
                CoreError::NotFound(format!(
                    "detached column field {} for window {}:{} group {}",
                    field.0,
                    super_tile.window.contig.0,
                    super_tile.window.window_idx,
                    super_tile.stripe_group
                ))
            })?;
        let raw = fetch(&self.store, &version_ref.object_key).await?;
        DetachedColumn::decode(&raw)
    }

    /// Sets the functional consequences of a linear, repeat-region, or pangenome `GraphSnarl`
    /// allele in its co-partitioned window annotation table (`.wtl.ann`).
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if `allele_uid` carries an unrecognized anchor tag.
    pub fn set_allele_consequence(
        &mut self,
        allele_uid: AlleleUid,
        consequences: ConsequenceSet,
    ) -> Result<(), CoreError> {
        let window = if let Some((contig, pos, _)) = allele_linear_locus(&allele_uid) {
            WindowId::from_linear_pos(contig, pos).0
        } else if let Some(start_node_id) = allele_graph_snarl_node(&allele_uid) {
            graph_snarl_window_pos(start_node_id).0
        } else {
            return Err(CoreError::InvalidAllele(
                "allele does not carry a linear, repeat, or graph-snarl anchor".to_owned(),
            ));
        };
        self.set_allele_consequence_in_window(window, allele_uid, consequences);
        Ok(())
    }

    /// Sets the functional consequences of `allele_uid` in an explicit `window`.
    pub fn set_allele_consequence_in_window(
        &mut self,
        window: WindowId,
        allele_uid: AlleleUid,
        consequences: ConsequenceSet,
    ) {
        self.staged_annotations
            .entry(window)
            .or_default()
            .insert(allele_uid, consequences);
        self.wal.append(
            WalShardKey {
                window,
                stripe: WINDOW_GLOBAL_STRIPE,
            },
            WalRecord::AlleleAnnotation {
                window,
                allele_uid,
                consequences,
            },
        );
    }

    /// Compacts **only** `stripe` when its tombstone ratio is `>= 5%` (or `options.force` is set),
    /// encoding binary `.wtl` Super-Tiles, purging tombstones, reclassifying Common vs. Rare
    /// alleles, and committing an atomic MVCC snapshot.
    ///
    /// Sibling stripes are never read or rewritten.
    ///
    /// # Errors
    /// Returns compaction, object-store, or manifest CAS errors.
    pub async fn compact_stripe(
        &mut self,
        stripe: SubjectStripeId,
        options: CompactionOptions,
    ) -> Result<Option<StripeCompactionResult>, CoreError> {
        let mut results = self.compact_stripes_batch(&[stripe], options).await?;
        Ok(results.pop())
    }

    /// Compacts every stripe whose tombstone ratio meets or exceeds the 5% threshold, batching all
    /// rewritten `.wtl` Super-Tiles and MVCC vectors into a **single** atomic CAS manifest commit!
    ///
    /// # Errors
    /// Returns the first compaction, object-store, or manifest CAS error encountered.
    pub async fn compact_eligible_stripes(
        &mut self,
    ) -> Result<Vec<StripeCompactionResult>, CoreError> {
        let eligible: Vec<SubjectStripeId> = self
            .vectors
            .iter()
            .filter(|(_, v)| v.needs_compaction())
            .map(|(s, _)| *s)
            .collect();
        self.compact_stripes_batch(&eligible, CompactionOptions { force: false })
            .await
    }

    /// Compacts the given `stripes` into binary `.wtl` Super-Tiles and commits all rewritten
    /// tiles and MVCC vectors in a single atomic CAS manifest transaction.
    ///
    /// # Errors
    /// Returns compaction, object-store, or manifest CAS errors.
    pub async fn compact_stripes_batch(
        &mut self,
        stripes: &[SubjectStripeId],
        options: CompactionOptions,
    ) -> Result<Vec<StripeCompactionResult>, CoreError> {
        if stripes.is_empty() {
            return Ok(Vec::new());
        }
        let wal_snap_lsn = self.wal.last_lsn();
        let mut staged_batch: Vec<StagedStripeCompaction> = Vec::with_capacity(stripes.len());
        let mut results: Vec<StripeCompactionResult> = Vec::with_capacity(stripes.len());

        for &stripe in stripes {
            let Some(vector) = self.vectors.get(&stripe).cloned() else {
                continue;
            };
            if matches!(
                self.compactor.decide(&vector, options),
                crate::compactor::CompactionDecision::Skip { .. }
            ) {
                continue;
            }
            let (base_facts, previous_planes) = self.load_stripe_base_facts(stripe)?;
            let wal_entries = self.clone_stripe_wal_entries(stripe, wal_snap_lsn);
            let prev_folded = self.partitions.folded_lsn(stripe);
            let folded_lsn = wal_snap_lsn.max(prev_folded);
            let input = StripeCompactionInput {
                stripe,
                current_generation: self.partitions.generation(stripe),
                vector,
                base_facts,
                previous_planes,
                wal_entries,
                folded_lsn,
            };
            let Some(res) = self.compactor.compact(&input, options)? else {
                continue;
            };

            let mut uploaded_tiles: Vec<(WindowId, StripeStateRef)> =
                Vec::with_capacity(res.tiles.len());
            for (&window, encoded) in &res.tiles {
                let object_key = fresh_wtl_object_key(DATA_PREFIX, window, stripe, res.generation)?;
                let byte_len = len_u64(encoded.wtl_bytes.len(), ".wtl Super-Tile length")?;
                let wtl_bytes = Bytes::from(encoded.wtl_bytes.clone());
                put_create_bytes(&self.store, &object_key, encoded.wtl_bytes.clone()).await?;

                let aux_column_key = if let Some(aux_bytes) = &encoded.aux_col_bytes {
                    let uid = fresh_object_uid()?;
                    let aux_key = format!(
                        "{DATA_PREFIX}/tiles/c{:05}_w{:010}_g{:010}/s{:010}_gen{:010}_{uid}.wtl.col",
                        window.contig.0,
                        window.window_idx,
                        stripe.stripe_group(),
                        stripe.0,
                        res.generation
                    );
                    put_create_bytes(&self.store, &aux_key, aux_bytes.clone()).await?;
                    Some(aux_key)
                } else {
                    None
                };

                let aux_needed_for_an = encoded.aux_data.as_ref().map(|a| {
                    !a.band0_intervals.is_empty()
                        || !a.extra_somatic.is_empty()
                        || !a.zero_dosage_calls.is_empty()
                });
                self.tile_cache.put_encoded_tile(
                    object_key.clone(),
                    wtl_bytes,
                    encoded.aux_data.clone(),
                )?;
                uploaded_tiles.push((
                    window,
                    StripeStateRef {
                        stripe,
                        object_key,
                        aux_column_key,
                        generation: res.generation,
                        folded_lsn,
                        byte_len,
                        aux_needed_for_an,
                    },
                ));
            }

            staged_batch.push(StagedStripeCompaction {
                stripe,
                generation: res.generation,
                folded_lsn,
                purged_vector: res.vector.clone(),
                uploaded_tiles,
                removed_windows: res.removed_windows.clone(),
            });
            results.push(res);
        }

        if !staged_batch.is_empty() {
            self.flush_with_compactions(&staged_batch).await?;
        }
        Ok(results)
    }

    fn load_stripe_base_facts(&self, stripe: SubjectStripeId) -> Result<StripeBaseLoad, CoreError> {
        let mut base_facts = BTreeMap::new();
        let mut prev_planes = BTreeMap::new();
        for window in self.partitions.compacted_windows_of_stripe(stripe) {
            if let Some(sref) = self.partitions.tile_stripe_ref(window, stripe) {
                let cached = self.tile_cache.get_or_load_tile(sref)?;
                let facts_map =
                    extract_facts_from_tile_view(stripe, &cached.view, cached.aux.as_deref())?;
                let live_vec: Vec<Fact> = facts_map.keys().copied().collect();
                prev_planes.insert(window, classify_live_planes(&live_vec));
                base_facts.insert(window, facts_map);
            }
        }
        Ok((base_facts, prev_planes))
    }

    fn clone_stripe_wal_entries(&self, stripe: SubjectStripeId, upper_lsn: u64) -> Vec<WalEntry> {
        let view = self.wal.view_at(upper_lsn);
        let mut windows = view.windows_of_stripe(stripe);
        windows.insert(CATALOG_WINDOW);
        let mut entries: Vec<WalEntry> = windows
            .into_iter()
            .flat_map(|w| view.entries(w, stripe).cloned())
            .collect();
        entries.sort_by_key(|e| e.lsn);
        entries
    }
}
