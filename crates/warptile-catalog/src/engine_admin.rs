//! Detached `FieldId` column swaps, allele annotations, and 5%-threshold single-stripe
//! compaction operations on [`WarptileEngine`].

use std::collections::BTreeMap;

use bytes::Bytes;
use object_store::path::Path;
use object_store::{PutMode, PutOptions, PutPayload};
use warptile_core::wire::MAGIC_COLUMN_V1;
use warptile_core::{AlleleUid, CoreError, FieldId, SubjectStripeId, SuperTileId, WindowId};

use crate::compactor::{CompactionOptions, StripeCompactionInput, StripeCompactionResult};
use crate::engine::{DATA_PREFIX, WarptileEngine, fetch};
use crate::facts::allele_linear_locus;
use crate::frame::{decode_frame, encode_frame, len_u64, store_err};
use crate::manifest::{
    ColumnVersionRef, DetachedColumnDescriptor, StripeStateRef, SuperTileDescriptor,
};
use crate::memwal::{CATALOG_WINDOW, WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord, WalShardKey};
use crate::model::ConsequenceSet;
use crate::stripe_state::WindowStripeState;

impl WarptileEngine {
    /// Atomically swaps a detached `FieldId` vertical column payload for `super_tile` without
    /// touching genotype planes.
    ///
    /// # Errors
    /// Returns framing or object-store write errors.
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
        let framed = encode_frame(MAGIC_COLUMN_V1, payload)?;
        let byte_len = len_u64(framed.len(), "detached column length")?;
        let object_key = format!(
            "{DATA_PREFIX}/columns/f{:010}/w{:05}-{:010}-g{:010}/v{version:020}.wtl.col",
            field.0,
            super_tile.window.contig.0,
            super_tile.window.window_idx,
            super_tile.stripe_group
        );
        self.store
            .put_opts(
                &Path::from(object_key.as_str()),
                PutPayload::from(framed),
                PutOptions::from(PutMode::Create),
            )
            .await
            .map_err(|e| store_err(&e))?;
        let version_ref = ColumnVersionRef {
            object_key: object_key.clone(),
            version,
            byte_len,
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
                object_key,
                version,
            },
        );
        Ok(version_ref)
    }

    /// Reads and CRC-verifies the active detached `FieldId` column payload for `super_tile`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], storage errors, or frame/CRC errors.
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
        let body = decode_frame(MAGIC_COLUMN_V1, &raw)?;
        Ok(Bytes::copy_from_slice(body))
    }

    /// Sets the functional consequences of a linear-anchored allele in its co-partitioned
    /// window annotation table.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidAllele`] if `allele_uid` does not encode a linear locus.
    pub fn set_allele_consequence(
        &mut self,
        allele_uid: AlleleUid,
        consequences: ConsequenceSet,
    ) -> Result<(), CoreError> {
        let (contig, pos, _) = allele_linear_locus(&allele_uid).ok_or_else(|| {
            CoreError::InvalidAllele(
                "allele does not carry a linear anchor for window annotation".to_owned(),
            )
        })?;
        let (window, _) = WindowId::from_linear_pos(contig, pos);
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
        let table = self.staged.annotations.entry(window).or_default();
        if consequences.0 == 0 {
            table.entries.remove(&allele_uid);
        } else {
            table.entries.insert(allele_uid, consequences);
        }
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
    /// purging tombstoned subjects, reclassifying Common vs. Rare alleles, incrementing the
    /// stripe's compaction generation, and committing an atomic MVCC snapshot.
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
        let Some(vector) = self.vectors.get(&stripe).cloned() else {
            return Ok(None);
        };
        let states: BTreeMap<WindowId, WindowStripeState> = self
            .states
            .iter()
            .filter(|((_, s), _)| *s == stripe)
            .map(|((w, _), st)| (*w, st.clone()))
            .collect();
        let wal_entries = self.clone_stripe_wal_entries(stripe);
        let prev_folded = self.staged.folded_lsn.get(&stripe).copied().unwrap_or(0);
        let folded_lsn = self.wal.last_lsn().max(prev_folded);
        let input = StripeCompactionInput {
            stripe,
            current_generation: self.staged.generation(stripe),
            vector,
            states,
            wal_entries,
            folded_lsn,
        };
        let Some(result) = self.compactor.compact(&input, options)? else {
            return Ok(None);
        };
        let mut uploaded: Vec<(WindowId, StripeStateRef)> = Vec::with_capacity(result.states.len());
        for (window, state) in &result.states {
            let bytes = state.encode()?;
            let byte_len = len_u64(bytes.len(), "stripe state length")?;
            let object_key =
                WindowStripeState::object_key(DATA_PREFIX, *window, stripe, result.generation);
            self.store
                .put_opts(
                    &Path::from(object_key.as_str()),
                    PutPayload::from(bytes),
                    PutOptions::from(PutMode::Create),
                )
                .await
                .map_err(|e| store_err(&e))?;
            uploaded.push((
                *window,
                StripeStateRef {
                    stripe,
                    object_key,
                    generation: result.generation,
                    byte_len,
                },
            ));
        }
        self.apply_compaction_result(stripe, folded_lsn, &result, uploaded);
        self.flush().await?;
        Ok(Some(result))
    }

    /// Compacts every stripe whose tombstone ratio meets or exceeds the 5% threshold.
    ///
    /// # Errors
    /// Returns the first compaction or manifest error encountered.
    pub async fn compact_eligible_stripes(
        &mut self,
    ) -> Result<Vec<StripeCompactionResult>, CoreError> {
        let eligible: Vec<SubjectStripeId> = self
            .vectors
            .iter()
            .filter(|(_, v)| v.needs_compaction())
            .map(|(s, _)| *s)
            .collect();
        let mut results = Vec::with_capacity(eligible.len());
        for stripe in eligible {
            if let Some(res) = self
                .compact_stripe(stripe, CompactionOptions { force: false })
                .await?
            {
                results.push(res);
            }
        }
        Ok(results)
    }

    fn apply_compaction_result(
        &mut self,
        stripe: SubjectStripeId,
        folded_lsn: u64,
        result: &StripeCompactionResult,
        uploaded: Vec<(WindowId, StripeStateRef)>,
    ) {
        self.wal.drain_stripe(stripe);
        self.vectors.insert(stripe, result.vector.clone());
        self.dirty_vectors.insert(stripe);
        self.staged
            .compaction_generations
            .insert(stripe, result.generation);
        self.staged.folded_lsn.insert(stripe, folded_lsn);
        let offset = stripe.offset_in_group();
        for &window in &result.removed_windows {
            self.states.remove(&(window, stripe));
            let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
            if let Some(tile) = self.staged.super_tiles.get_mut(&tile_id) {
                tile.stripes.remove(&offset);
                if tile.stripes.is_empty() {
                    self.staged.super_tiles.remove(&tile_id);
                }
            }
        }
        for (window, state_ref) in uploaded {
            if let Some(state) = result.states.get(&window) {
                self.states.insert((window, stripe), state.clone());
            }
            let tile_id = SuperTileId::from_window_and_stripe(window, stripe);
            let tile =
                self.staged
                    .super_tiles
                    .entry(tile_id)
                    .or_insert_with(|| SuperTileDescriptor {
                        id: tile_id,
                        stripes: BTreeMap::new(),
                    });
            tile.stripes.insert(offset, state_ref);
        }
    }

    fn clone_stripe_wal_entries(&self, stripe: SubjectStripeId) -> Vec<WalEntry> {
        let view = self.wal.view();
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
