//! Stripe-disjoint multi-writer CAS conflict rebase, `.blob` pack ID collision rebinding, and
//! live-object reference collection for [`WarptileEngine`].

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use warptile_core::{BlobPackId, CoreError, SubjectStripeId, SuperTileId};

use crate::blob_pack::BlobPackDescriptor;
use crate::engine::{DATA_PREFIX, WarptileEngine, load_vectors};
use crate::engine_commit::StagedCommit;
use crate::manifest::{
    DetachedColumnDescriptor, HeaderTemplateEntry, ManifestSnapshot, SuperTileDescriptor, VectorRef,
};
use crate::memwal::{ShardedMemWal, WINDOW_GLOBAL_STRIPE, WalEntry, WalRecord, WalSegmentRef};
use crate::memwal_segment::{fetch_segments, write_segment};
use crate::packed::object_of;
use crate::partitions::{CatalogPartitions, DirtyPartitions};

/// Three-way merge of one setting: takes this engine's value if it changed it since `base`.
fn merge_setting<T: PartialEq + Clone>(
    base: Option<&T>,
    fresh: Option<&T>,
    ours: &T,
    conflict: impl Fn() -> CoreError,
) -> Result<Option<T>, CoreError> {
    if base == Some(ours) || fresh == Some(ours) {
        return Ok(None);
    }
    if fresh != base {
        return Err(conflict());
    }
    Ok(Some(ours.clone()))
}

impl WarptileEngine {
    #[expect(
        clippy::too_many_lines,
        reason = "stripe-disjoint multi-writer CAS rebase across all catalog namespaces"
    )]
    pub(crate) async fn rebase_onto_fresh(
        &self,
        fresh_snap: &ManifestSnapshot,
        cow: &StagedCommit,
    ) -> Result<StagedCommit, CoreError> {
        let conflict = || CoreError::CasConflict {
            expected: self.committed.seq.0,
            actual: fresh_snap.seq.0,
        };
        let (cow_snap, cow_parts, cow_dirty) = (&cow.snap, &cow.parts, &cow.dirty);
        let mut fresh_resolved = fresh_snap.clone();
        fresh_resolved.partitions =
            crate::engine_recover::resolve_snapshot_pointers(&self.manifests, fresh_snap).await?;
        let fresh_parts = &match self.partitions.callsets.stored_pages() {
            Some(pages) => {
                CatalogPartitions::load_on_demand(&self.manifests, &fresh_resolved, pages).await?
            }
            None => CatalogPartitions::load(&self.manifests, &fresh_resolved.partitions).await?,
        };
        let ext_stripes = changed_stripes_between(
            &self.committed_partitions,
            fresh_parts,
            &self.committed,
            &fresh_resolved,
        );
        if !cow_dirty.touched_stripes.is_disjoint(&ext_stripes) {
            return Err(conflict());
        }

        let mut merged_snap = fresh_resolved;
        let mut merged_parts = fresh_parts.clone();
        let mut merged_dirty = DirtyPartitions::default();

        let mut pack_remap: BTreeMap<BlobPackId, BlobPackDescriptor> = BTreeMap::new();
        let mut next_free_pack = None;
        let base_packs = &self.committed_partitions.blob_packs;
        for desc in cow_parts.blob_packs.changed_since(base_packs) {
            let pid = desc.pack_id;
            let base = base_packs.get(pid);
            let existing = fresh_parts.blob_packs.get(pid);
            fresh_parts.ensure_read()?;
            if base.is_some() && existing != base {
                return Err(conflict());
            }
            if let (None, Some(existing)) = (base, existing) {
                if existing.object_key != desc.object_key {
                    let after_all = || {
                        let ours = cow_parts.blob_packs.next_id();
                        ours.max(fresh_parts.blob_packs.next_id())
                    };
                    let new_pid = BlobPackId(next_free_pack.unwrap_or_else(after_all));
                    next_free_pack = Some(new_pid.0.saturating_add(1));
                    fresh_parts.ensure_read()?;
                    let rebound = self.packs.rebind_pack_id(desc, new_pid).await?;
                    pack_remap.insert(pid, rebound.clone());
                    merged_parts.insert_pack(rebound, &mut merged_dirty);
                }
            } else {
                merged_parts.insert_pack(desc.clone(), &mut merged_dirty);
            }
        }

        let base_callsets = &self.committed_partitions.callsets;
        for mut d in cow_parts.callsets.changed_since(base_callsets) {
            let cid = d.callset_id;
            let fresh = fresh_parts.callsets.get(&cid);
            if fresh.is_some() && fresh != base_callsets.get(&cid) {
                return Err(conflict());
            }
            if let Some(loc) = &mut d.location
                && let Some(rebound) = pack_remap.get(&loc.pack)
            {
                loc.pack = rebound.pack_id;
            }
            merged_parts.upsert_callset(d, &mut merged_dirty);
        }

        for &stripe in &cow_dirty.subj_stripes {
            merged_parts
                .karyotypes
                .copy_from(&cow_parts.karyotypes, stripe);
            merged_dirty.subj_stripes.insert(stripe);
        }
        for &stripe in &cow_dirty.vec_stripes {
            if let Some(vrec) = cow_parts.stripe_vectors.get(&stripe) {
                merged_parts.stripe_vectors.insert(stripe, vrec.clone());
                merged_dirty.vec_stripes.insert(stripe);
            }
        }
        // The tile with the summary can belong to a stripe that this commit leaves alone.
        for &window in &cow_dirty.cleared_summaries {
            merged_parts.clear_window_summary(window, &mut merged_dirty);
        }
        for &stripe in &cow_dirty.touched_stripes {
            let off = stripe.offset_in_group();
            for &tile_id in &cow_dirty.tiles {
                if tile_id.stripe_group != stripe.stripe_group() {
                    continue;
                }
                let sref = cow_parts
                    .super_tiles
                    .get(&tile_id)
                    .and_then(|t| t.stripes.get(&off))
                    .cloned();
                merged_parts.set_tile_stripe(tile_id.window, stripe, sref, &mut merged_dirty);
            }
        }

        for &win in &cow_dirty.ann_windows {
            if fresh_parts.annotations.get(&win) != self.committed_partitions.annotations.get(&win)
            {
                return Err(conflict());
            }
            match cow_parts.annotations.get(&win) {
                Some(aref) => {
                    merged_parts.annotations.insert(win, aref.clone());
                }
                None => {
                    merged_parts.annotations.remove(&win);
                }
            }
            merged_dirty.ann_windows.insert(win);
        }

        for (&field, desc) in &cow_snap.columns {
            let base_vers = self.committed.columns.get(&field).map(|d| &d.versions);
            for (&tile_id, vref) in &desc.versions {
                if base_vers.and_then(|m| m.get(&tile_id)) == Some(vref) {
                    continue;
                }
                let fresh_ver = fresh_snap
                    .columns
                    .get(&field)
                    .and_then(|d| d.versions.get(&tile_id));
                if fresh_ver != base_vers.and_then(|m| m.get(&tile_id)) {
                    return Err(conflict());
                }
                let entry =
                    merged_snap
                        .columns
                        .entry(field)
                        .or_insert_with(|| DetachedColumnDescriptor {
                            field,
                            name: desc.name.clone(),
                            versions: BTreeMap::new(),
                        });
                desc.name.clone_into(&mut entry.name);
                entry.versions.insert(tile_id, vref.clone());
            }
        }

        for (&sha, entry) in &cow_snap.header_templates {
            let base_rc = self
                .committed
                .header_templates
                .get(&sha)
                .map_or(0, |e| e.ref_count);
            let delta = entry.ref_count.saturating_sub(base_rc);
            if delta > 0 {
                merged_snap
                    .header_templates
                    .entry(sha)
                    .and_modify(|e| e.ref_count = e.ref_count.saturating_add(delta))
                    .or_insert(HeaderTemplateEntry {
                        first_callset: entry.first_callset,
                        ref_count: delta,
                    });
            }
        }
        merged_snap
            .shredded_subjects
            .extend(cow_snap.shredded_subjects.iter().copied());
        let (base, merged) = (&self.committed, &mut merged_snap);
        for (k, v) in &cow_snap.contig_kinds {
            let fresh = fresh_snap.contig_kinds.get(k);
            if let Some(v) = merge_setting(base.contig_kinds.get(k), fresh, v, conflict)? {
                merged.contig_kinds.insert(*k, v);
            }
        }
        for (k, v) in &cow_snap.assay_scopes {
            let fresh = fresh_snap.assay_scopes.get(k);
            if let Some(v) = merge_setting(base.assay_scopes.get(k), fresh, v, conflict)? {
                merged.assay_scopes.insert(*k, v);
            }
        }
        for (k, v) in &cow_snap.qc_states {
            let fresh = fresh_snap.qc_states.get(k);
            if let Some(v) = merge_setting(base.qc_states.get(k), fresh, v, conflict)? {
                merged.qc_states.insert(*k, v);
            }
        }
        let (ours, fresh) = (cow_snap, fresh_snap);
        if let Some(v) = merge_setting(Some(&base.par), Some(&fresh.par), &ours.par, conflict)? {
            merged.par = v;
        }
        if let Some(v) = merge_setting(
            Some(&base.coord_system),
            Some(&fresh.coord_system),
            &ours.coord_system,
            conflict,
        )? {
            merged.coord_system = v;
        }
        if let Some(v) = merge_setting(
            Some(&base.policy),
            Some(&fresh.policy),
            &ours.policy,
            conflict,
        )? {
            merged.policy = v;
        }
        if let Some(v) = merge_setting(
            Some(&base.storage_profile),
            Some(&fresh.storage_profile),
            &ours.storage_profile,
            conflict,
        )? {
            merged.storage_profile = v;
        }

        let base_segs: BTreeSet<&str> = self
            .committed
            .wal_segments
            .iter()
            .map(|s| s.object_key.as_str())
            .collect();
        let known_segs: BTreeSet<String> = merged_snap
            .wal_segments
            .iter()
            .map(|s| s.object_key.clone())
            .collect();
        let mut own_segments = cow.own_segments.clone();
        let mut replaced_segments = Vec::new();
        for seg in &cow_snap.wal_segments {
            if known_segs.contains(&seg.object_key) {
                continue;
            }
            let seg = if !pack_remap.is_empty() && !base_segs.contains(seg.object_key.as_str()) {
                self.rebind_staged_segment(
                    seg,
                    &pack_remap,
                    &mut own_segments,
                    &mut replaced_segments,
                )
                .await?
            } else {
                seg.clone()
            };
            merged_snap.wal_segments.push(seg);
        }
        merged_snap.next_wal_segment = merged_snap.next_wal_segment.max(cow_snap.next_wal_segment);
        merged_snap.last_lsn = merged_snap.last_lsn.max(cow_snap.last_lsn);
        merged_snap.window_global_folded_lsn = merged_snap
            .window_global_folded_lsn
            .max(cow_snap.window_global_folded_lsn);
        let (_, live_segs) = partition_obsolete_segments(&merged_snap, &merged_parts);
        merged_snap.wal_segments = live_segs;

        let vectors = load_vectors(&self.store, &merged_parts).await?;
        Ok(StagedCommit {
            snap: merged_snap,
            parts: merged_parts,
            dirty: merged_dirty,
            vectors,
            own_segments,
            pack_remap,
            replaced_segments,
        })
    }

    async fn rebind_staged_segment(
        &self,
        seg: &WalSegmentRef,
        pack_remap: &BTreeMap<BlobPackId, BlobPackDescriptor>,
        own_segments: &mut BTreeSet<String>,
        replaced_segments: &mut Vec<String>,
    ) -> Result<WalSegmentRef, CoreError> {
        let mut loaded = fetch_segments(&self.store, std::slice::from_ref(seg)).await?;
        let Some(mut entries) = loaded.pop() else {
            return Ok(seg.clone());
        };
        let mut changed = false;
        for entry in &mut entries {
            if rebind_wal_record(&mut entry.record, pack_remap) {
                changed = true;
            }
        }
        if !changed {
            return Ok(seg.clone());
        }
        let refs: Vec<&WalEntry> = entries.iter().collect();
        let rewritten = write_segment(&self.store, DATA_PREFIX, seg.segment_id, None, &refs)
            .await?
            .ok_or_else(|| CoreError::Codec("rebound WAL segment was empty".to_owned()))?;
        if own_segments.remove(&seg.object_key) {
            own_segments.insert(rewritten.object_key.clone());
        }
        replaced_segments.push(seg.object_key.clone());
        Ok(rewritten)
    }
}

fn rebind_wal_record(
    record: &mut WalRecord,
    remap: &BTreeMap<BlobPackId, BlobPackDescriptor>,
) -> bool {
    if let Some((location, _)) = record.capsule_mut()
        && let Some(rebound) = remap.get(&location.pack)
    {
        location.pack = rebound.pack_id;
        return true;
    }
    if let WalRecord::SealPack(desc) = record
        && let Some(rebound) = remap.get(&desc.pack_id)
    {
        *desc = rebound.clone();
        return true;
    }
    false
}

/// Applies CAS pack rebinding to in-memory `MemWAL` records after a rebased commit succeeds.
pub(crate) fn rebind_wal_packs(
    wal: &mut ShardedMemWal,
    remap: &BTreeMap<BlobPackId, BlobPackDescriptor>,
) {
    if remap.is_empty() {
        return;
    }
    for entries in wal.shards.values_mut() {
        for entry in entries {
            rebind_wal_record(&mut entry.record, remap);
        }
    }
}

/// Adds the objects that a snapshot refers to, other than its packs, which are in as many pages as
/// the people of the store need.
pub(crate) fn collect_referenced_keys(
    snap: &ManifestSnapshot,
    parts: &CatalogPartitions,
    out: &mut BTreeSet<String>,
) {
    collect_keys_beside(snap, parts, None, out);
}

fn keys_of_tile(tile: &SuperTileDescriptor) -> impl Iterator<Item = &String> {
    tile.stripes.values().flat_map(|t| {
        let summary = t.window_summary.as_ref();
        let base_sum = summary
            .filter(|s| !s.object_key.is_empty())
            .map(|s| &s.object_key);
        let deltas = summary
            .into_iter()
            .flat_map(|s| s.deltas.iter().map(|d| &d.object_key));
        t.object_keys().chain(base_sum).chain(deltas)
    })
}

/// Whether `tile` is one that a clone of its catalog shares with `other`.
fn is_shared(id: &SuperTileId, tile: &Arc<SuperTileDescriptor>, other: &CatalogPartitions) -> bool {
    let known = other.super_tiles.get(id);
    known.is_some_and(|known| Arc::ptr_eq(known, tile))
}

/// [`collect_referenced_keys`] without the objects of tiles that `parts` shares with `other`: a change
/// of a few must not list those of the whole cohort.
pub(crate) fn collect_keys_beside(
    snap: &ManifestSnapshot,
    parts: &CatalogPartitions,
    other: Option<&CatalogPartitions>,
    out: &mut BTreeSet<String>,
) {
    let tiles = parts.super_tiles.iter();
    let tiles = tiles.filter(|(id, tile)| other.is_none_or(|other| !is_shared(id, tile, other)));
    let keys = tiles
        .flat_map(|(_, tile)| keys_of_tile(tile))
        .chain(parts.annotations.values().map(|a| &a.object_key));
    // Neighbours mostly lie in the same object.
    let mut last = "";
    for key in keys {
        let object = object_of(key);
        if object != last && !out.contains(object) {
            out.insert(object.to_owned());
        }
        last = object;
    }
    for rec in parts.stripe_vectors.values() {
        if let VectorRef::Puffin { object_key, .. } = &rec.vector {
            out.insert(object_key.clone());
        }
    }
    for col in snap.columns.values() {
        for vref in col.versions.values() {
            out.insert(vref.object_key.clone());
        }
    }
    for seg in &snap.wal_segments {
        out.insert(seg.object_key.clone());
    }
}

/// Leaves out of `objects` those of tiles that `parts` shares with `other`.
pub(crate) fn retain_unshared(
    objects: &mut BTreeSet<String>,
    parts: &CatalogPartitions,
    other: &CatalogPartitions,
) {
    let tiles = parts.super_tiles.iter();
    let shared = tiles.filter(|(id, tile)| is_shared(id, tile, other));
    let mut last = "";
    for key in shared.flat_map(|(_, tile)| keys_of_tile(tile)) {
        if objects.is_empty() {
            return;
        }
        let object = object_of(key);
        if object != last {
            objects.remove(object);
        }
        last = object;
    }
}

pub(crate) fn partition_obsolete_segments(
    snap: &ManifestSnapshot,
    parts: &CatalogPartitions,
) -> (Vec<String>, Vec<WalSegmentRef>) {
    let is_folded = |s: SubjectStripeId, last_lsn: u64| -> bool {
        if s == WINDOW_GLOBAL_STRIPE {
            snap.window_global_folded_lsn >= last_lsn
        } else {
            parts.folded_lsn(s) >= last_lsn
        }
    };
    let (obsolete, live): (Vec<_>, Vec<_>) = snap
        .wal_segments
        .iter()
        .cloned()
        .partition(|seg| seg.stripes.iter().all(|&s| is_folded(s, seg.last_lsn)));
    (obsolete.into_iter().map(|s| s.object_key).collect(), live)
}

pub(crate) fn changed_stripes_between(
    base_parts: &CatalogPartitions,
    fresh_parts: &CatalogPartitions,
    base_snap: &ManifestSnapshot,
    fresh_snap: &ManifestSnapshot,
) -> BTreeSet<SubjectStripeId> {
    let mut out = BTreeSet::new();
    for desc in fresh_parts.callsets.changed_since(&base_parts.callsets) {
        if let Ok(s) = desc.subject.stripe_id() {
            out.insert(s);
        }
    }
    out.extend(fresh_parts.karyotypes.changed_since(&base_parts.karyotypes));
    for (&s, vrec) in &fresh_parts.stripe_vectors {
        if base_parts.stripe_vectors.get(&s) != Some(vrec) {
            out.insert(s);
        }
    }
    for (&tid, desc) in &fresh_parts.super_tiles {
        let base_tile = base_parts.super_tiles.get(&tid);
        if base_tile.is_some_and(|base| Arc::ptr_eq(base, desc)) {
            continue;
        }
        for (&off, sref) in &desc.stripes {
            if base_tile.and_then(|t| t.stripes.get(&off)) != Some(sref) {
                out.insert(sref.stripe);
            }
        }
    }
    for &subj in fresh_snap
        .shredded_subjects
        .difference(&base_snap.shredded_subjects)
    {
        if let Ok(s) = subj.stripe_id() {
            out.insert(s);
        }
    }
    out
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::cast_possible_truncation)]
mod tests {
    use tempfile::TempDir;
    use warptile_core::{
        CallsetId, GlobalSubjectId, LocalSubjectId, ModalitySlot, PartitionKind, SubjectStripeId,
    };

    use super::*;
    use crate::engine::{EngineConfig, WarptileEngine};
    use crate::model::CallsetSubmission;

    fn sub(id: u64, stripe: u32, local: u16) -> CallsetSubmission {
        let mut s = CallsetSubmission::new(
            CallsetId(id),
            GlobalSubjectId::from_stripe_and_local(SubjectStripeId(stripe), LocalSubjectId(local)),
            ModalitySlot::HiFiWgs,
            PartitionKind::GermlineDiploid,
        );
        s.capsule_bytes = format!("capsule-{id}").into_bytes();
        s
    }

    #[tokio::test]
    async fn rebase_rebinds_staged_wal_segments_and_ram_wal() {
        let dir = TempDir::new().unwrap();
        let cfg = EngineConfig {
            durable_wal: false,
            ..EngineConfig::default()
        };
        let mut a = WarptileEngine::open_local(dir.path(), cfg.clone())
            .await
            .unwrap();
        let mut b = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();

        // Both writers fill pack 0 (64 capsules) and open pack 1 (6 capsules) on disjoint stripes.
        for i in 0..70_u64 {
            a.ingest_callset(sub(i, 0, i as u16)).await.unwrap();
            b.ingest_callset(sub(1000 + i, 1, i as u16)).await.unwrap();
        }
        a.flush().await.unwrap();
        b.flush().await.unwrap();

        // A owns packs 0 and 1; B's packs must be rebound to 2 and 3 in manifest, WAL segments, and RAM.
        let b_packs: BTreeSet<BlobPackId> = (1000..1070_u64)
            .map(|id| b.callset(CallsetId(id)).unwrap().location.unwrap().pack)
            .collect();
        assert!(!b_packs.contains(&BlobPackId(0)));
        assert!(!b_packs.contains(&BlobPackId(1)));

        let segs = &b.current_snapshot().wal_segments;
        let decoded = fetch_segments(&b.store, segs).await.unwrap();
        let mut checked_reg = 0_usize;
        let mut checked_seal = 0_usize;
        for entry in decoded.iter().flatten() {
            if entry.shard.stripe != SubjectStripeId(1) {
                continue;
            }
            match &entry.record {
                WalRecord::RegisterCallset(reg) => {
                    let pack = reg.location.unwrap().pack;
                    assert!(
                        b_packs.contains(&pack),
                        "staged WAL segment still references colliding pack {pack:?}"
                    );
                    checked_reg += 1;
                }
                WalRecord::SealPack(desc) => {
                    assert!(
                        b_packs.contains(&desc.pack_id),
                        "staged WAL SealPack still references colliding pack {:?}",
                        desc.pack_id
                    );
                    checked_seal += 1;
                }
                _ => {}
            }
        }
        assert_eq!(checked_reg, 70);
        assert_eq!(checked_seal, 1);

        // Verify in-memory WAL was rebound too.
        for entry in b.wal.shards.values().flatten() {
            if entry.shard.stripe != SubjectStripeId(1) {
                continue;
            }
            if let WalRecord::RegisterCallset(reg) = &entry.record {
                assert!(b_packs.contains(&reg.location.unwrap().pack));
            } else if let WalRecord::SealPack(desc) = &entry.record {
                assert!(b_packs.contains(&desc.pack_id));
            }
        }
    }
}
