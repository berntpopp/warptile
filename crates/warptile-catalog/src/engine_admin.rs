//! Single-framed `.wtl.col` [`DetachedColumn`] swaps and `.wtl.ann` allele annotations (including
//! pangenome graph snarls) on [`WarptileEngine`].

use std::collections::BTreeMap;

use bytes::Bytes;
use warptile_core::{
    AlleleUid, ConsequenceSet, CoreError, FieldId, SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{ColumnValue, DetachedColumn, DetachedColumnKind};

use crate::engine::{DATA_PREFIX, WarptileEngine, fetch};
use crate::facts::{allele_graph_snarl_node, allele_linear_locus, graph_snarl_window_pos};
use crate::frame::{fresh_object_uid, len_u64, put_create_bytes};
use crate::manifest::{ColumnVersionRef, DetachedColumnDescriptor};
use crate::memwal::{WINDOW_GLOBAL_STRIPE, WalRecord, WalShardKey};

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
        self.ensure_writable()?;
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
        self.ensure_writable()?;
        let window = if let Some((contig, pos, _)) = allele_linear_locus(&allele_uid) {
            WindowId::from_linear_pos(contig, pos).0
        } else if let Some(start_node_id) = allele_graph_snarl_node(&allele_uid) {
            graph_snarl_window_pos(start_node_id).0
        } else {
            return Err(CoreError::InvalidAllele(
                "allele does not carry a linear, repeat, or graph-snarl anchor".to_owned(),
            ));
        };
        self.set_allele_consequence_in_window(window, allele_uid, consequences)
    }

    /// Sets the functional consequences of `allele_uid` in an explicit `window`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when opened with `lazy_directory: true`.
    pub fn set_allele_consequence_in_window(
        &mut self,
        window: WindowId,
        allele_uid: AlleleUid,
        consequences: ConsequenceSet,
    ) -> Result<(), CoreError> {
        self.ensure_writable()?;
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
        Ok(())
    }
}
