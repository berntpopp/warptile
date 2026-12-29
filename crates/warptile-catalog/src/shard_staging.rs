//! Lock-free distributed two-phase shard staging (`stage-shard` / `commit-batch`).
//!
//! Enables $N$ stateless cluster workers to write disjoint-stripe `.wtls` and `.blob` objects
//! concurrently using collision-free random 64-bit [`BlobPackId`]s and **zero lease contention**,
//! followed by a single atomic coordinator `commit-batch` verification and commit pass.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;
use std::time::{SystemTime, UNIX_EPOCH};

use bytes::Bytes;
use futures_util::TryStreamExt as _;
use object_store::path::Path as ObjPath;
use object_store::{ObjectStore, ObjectStoreExt as _, PutMode, PutOptions, PutPayload};
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::{BlobPackId, CoreError, SnapshotSeq, SubjectStripeId};

use crate::frame::store_err;
use crate::kv::CatalogKvStore;
use crate::manifest::{ManifestManager, ManifestSnapshot};

/// Receipt written atomically by one stateless worker to `stage/{batch_id}/{shard_id}.json`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StagedShardReceipt {
    /// Batch identifier shared across all workers in one distributed ingest wave.
    pub batch_id: String,
    /// Unique worker shard identifier.
    pub shard_id: String,
    /// Disjoint stripes owned exclusively by this worker shard.
    pub stripes: Vec<SubjectStripeId>,
    /// Random collision-free 64-bit `.blob` pack IDs written by this worker.
    pub blob_pack_ids: Vec<BlobPackId>,
    /// Immutable object-store keys written by this worker (`data/packs/...`, `data/tiles/...`).
    pub object_keys: Vec<String>,
    /// Number of callsets staged by this worker.
    pub callset_count: u64,
    /// Total bytes written across all `object_keys`.
    pub total_bytes: u64,
    /// Deterministic SHA-256 checksum over `(batch_id, shard_id, stripes, blob_pack_ids, object_keys)`.
    pub checksum_sha256: String,
    /// UTC epoch milliseconds when staged.
    pub staged_at_epoch_ms: u64,
}

impl StagedShardReceipt {
    /// Computes the canonical SHA-256 digest binding this receipt's manifest fields.
    #[must_use]
    pub fn compute_checksum(&self) -> String {
        let mut h = Sha256::new();
        h.update(b"WSTG\x01");
        h.update(self.batch_id.as_bytes());
        h.update(b"\0");
        h.update(self.shard_id.as_bytes());
        h.update(b"\0");
        for s in &self.stripes {
            h.update(s.0.to_le_bytes());
        }
        for p in &self.blob_pack_ids {
            h.update(p.0.to_le_bytes());
        }
        for k in &self.object_keys {
            h.update(k.as_bytes());
            h.update(b"\n");
        }
        let digest = h.finalize();
        let mut out = String::with_capacity(64);
        for b in digest {
            use std::fmt::Write as _;
            let _ = write!(out, "{b:02x}");
        }
        out
    }

    /// Returns `true` iff `checksum_sha256` matches the recomputed SHA-256 digest.
    #[must_use]
    pub fn verify_checksum(&self) -> bool {
        self.checksum_sha256 == self.compute_checksum()
    }
}

/// Summary produced by [`commit_batch`] after validating all worker receipts in a batch.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BatchCommitReceipt {
    /// Committed batch identifier.
    pub batch_id: String,
    /// Sorted list of exact worker shard IDs verified and committed in this batch.
    pub committed_shards: Vec<String>,
    /// Number of worker shards committed.
    pub shard_count: u32,
    /// Total distinct stripes covered across all shards.
    pub total_stripes: u32,
    /// Total callsets across all shards.
    pub total_callsets: u64,
    /// Total immutable object keys registered.
    pub total_objects: u64,
    /// Total bytes staged across all shards.
    pub total_bytes: u64,
    /// Object-store key of the atomically created commit marker (`stage/{batch_id}/COMMITTED.json`).
    pub commit_marker_key: String,
    /// Optional catalog manifest snapshot sequence if committed via [`commit_batch_with_manifest`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub manifest_seq: Option<u64>,
}

/// Generates a collision-free random 64-bit [`BlobPackId`] (guaranteed non-zero) for lock-free
/// parallel worker writes.
///
/// # Errors
/// Returns [`CoreError::Storage`] if OS randomness is unavailable.
pub fn random_blob_pack_id() -> Result<BlobPackId, CoreError> {
    let mut buf = [0_u8; 8];
    getrandom::fill(&mut buf)
        .map_err(|e| CoreError::Storage(format!("OS randomness unavailable: {e}")))?;
    let raw = u64::from_le_bytes(buf);
    Ok(BlobPackId(if raw == 0 { 1 } else { raw }))
}

/// Phase 1 (stateless worker): writes `objects` (`(key, payload)`) and atomically publishes a
/// [`StagedShardReceipt`] to `stage/{batch_id}/{shard_id}.json` with `PutMode::Create` and ZERO
/// global write-lease contention.
///
/// # Errors
/// Returns [`CoreError::Codec`] for empty batch/shard IDs or [`CoreError::Storage`] on I/O or
/// duplicate shard ID conflicts.
pub async fn stage_shard(
    store: &Arc<dyn ObjectStore>,
    batch_id: &str,
    shard_id: &str,
    stripes: Vec<SubjectStripeId>,
    blob_pack_ids: Vec<BlobPackId>,
    objects: Vec<(String, Bytes)>,
    callset_count: u64,
) -> Result<StagedShardReceipt, CoreError> {
    validate_stage_token(batch_id, "batch_id")?;
    validate_shard_id(shard_id)?;
    if stripes.is_empty() {
        return Err(CoreError::Codec(
            "staged shard must declare at least one SubjectStripeId".to_owned(),
        ));
    }
    // Reject late-arriving shards after the batch has already been committed.
    let committed_path = ObjPath::from(format!("stage/{batch_id}/COMMITTED.json"));
    if store.head(&committed_path).await.is_ok() {
        return Err(CoreError::Storage(format!(
            "batch {batch_id:?} is already committed; late shard {shard_id:?} rejected"
        )));
    }

    let mut object_keys = Vec::with_capacity(objects.len());
    let mut total_bytes = 0_u64;
    for (key, payload) in objects {
        total_bytes = total_bytes.saturating_add(u64::try_from(payload.len()).unwrap_or(0));
        let path = ObjPath::from(key.as_str());
        let _ = store
            .put_opts(
                &path,
                PutPayload::from_bytes(payload),
                PutOptions {
                    mode: PutMode::Create,
                    ..PutOptions::default()
                },
            )
            .await
            .map_err(|e| store_err(&e))?;
        object_keys.push(key);
    }

    let now_ms = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| u64::try_from(d.as_millis()).unwrap_or(u64::MAX));
    let mut receipt = StagedShardReceipt {
        batch_id: batch_id.to_owned(),
        shard_id: shard_id.to_owned(),
        stripes,
        blob_pack_ids,
        object_keys,
        callset_count,
        total_bytes,
        checksum_sha256: String::new(),
        staged_at_epoch_ms: now_ms,
    };
    receipt.checksum_sha256 = receipt.compute_checksum();

    let json = serde_json::to_vec(&receipt)
        .map_err(|e| CoreError::Codec(format!("serialize staged shard receipt: {e}")))?;
    let receipt_path = ObjPath::from(format!("stage/{batch_id}/{shard_id}.json"));
    let _ = store
        .put_opts(
            &receipt_path,
            PutPayload::from_bytes(Bytes::from(json)),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await
        .map_err(|e| store_err(&e))?;
    Ok(receipt)
}

/// Phase 2 (coordinator): discovers all staged receipts under `stage/{batch_id}/`, validates
/// that the discovered shard set matches `expected_shards` EXACTLY (no silent partial commits on
/// crashed workers or unexpected late shards), verifies checksums, **zero stripe overlap**, and
/// **zero `BlobPackId` collision**, and commits atomically via `PutMode::Create` on
/// `stage/{batch_id}/COMMITTED.json`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `expected_shards` is empty, missing/unexpected shards exist,
/// checksums fail, or stripes/pack IDs overlap; [`CoreError::Storage`] if already committed.
pub async fn commit_batch(
    store: &Arc<dyn ObjectStore>,
    batch_id: &str,
    expected_shards: &[&str],
) -> Result<BatchCommitReceipt, CoreError> {
    let summary = validate_and_summarize_batch(store, batch_id, expected_shards).await?;
    write_commit_marker(store, &summary).await?;
    Ok(summary)
}

#[expect(
    clippy::too_many_lines,
    reason = "atomic phase-2 receipt discovery and verification"
)]
async fn validate_and_summarize_batch(
    store: &Arc<dyn ObjectStore>,
    batch_id: &str,
    expected_shards: &[&str],
) -> Result<BatchCommitReceipt, CoreError> {
    validate_stage_token(batch_id, "batch_id")?;
    if expected_shards.is_empty() {
        return Err(CoreError::Codec(
            "commit_batch requires a non-empty expected_shards list".to_owned(),
        ));
    }
    let mut expected_set = BTreeSet::new();
    for &s in expected_shards {
        validate_shard_id(s)?;
        if !expected_set.insert(s.to_owned()) {
            return Err(CoreError::Codec(format!(
                "duplicate expected shard {s:?} in commit_batch"
            )));
        }
    }

    let prefix = ObjPath::from(format!("stage/{batch_id}"));
    let metas: Vec<_> = store
        .list(Some(&prefix))
        .try_collect()
        .await
        .map_err(|e| store_err(&e))?;

    let mut receipts = Vec::new();
    let mut found_shards = BTreeSet::new();
    for meta in metas {
        let key = meta.location.as_ref();
        if key.ends_with("/COMMITTED.json") {
            return Err(CoreError::Storage(format!(
                "batch {batch_id:?} was already committed"
            )));
        }
        if key.ends_with("/ATTEMPT.json") || !key.to_ascii_lowercase().ends_with(".json") {
            continue;
        }
        let raw = store
            .get(&meta.location)
            .await
            .map_err(|e| store_err(&e))?
            .bytes()
            .await
            .map_err(|e| store_err(&e))?;
        let receipt: StagedShardReceipt = serde_json::from_slice(&raw)
            .map_err(|e| CoreError::Codec(format!("corrupt shard receipt {key}: {e}")))?;
        if !receipt.verify_checksum() {
            return Err(CoreError::Codec(format!(
                "staged shard receipt {key} failed SHA-256 checksum verification"
            )));
        }
        if receipt.batch_id != batch_id {
            return Err(CoreError::Codec(format!(
                "staged shard receipt {key} batch_id mismatch"
            )));
        }
        found_shards.insert(receipt.shard_id.clone());
        receipts.push(receipt);
    }

    if found_shards != expected_set {
        let missing: Vec<&String> = expected_set.difference(&found_shards).collect();
        let unexpected: Vec<&String> = found_shards.difference(&expected_set).collect();
        return Err(CoreError::Codec(format!(
            "batch {batch_id:?} shard set mismatch: missing={missing:?}, unexpected={unexpected:?}"
        )));
    }

    let mut stripe_owners: BTreeMap<SubjectStripeId, String> = BTreeMap::new();
    let mut seen_packs: BTreeSet<BlobPackId> = BTreeSet::new();
    let mut total_callsets = 0_u64;
    let mut total_objects = 0_u64;
    let mut total_bytes = 0_u64;

    for r in &receipts {
        for &stripe in &r.stripes {
            if let Some(prev) = stripe_owners.insert(stripe, r.shard_id.clone()) {
                return Err(CoreError::Codec(format!(
                    "overlapping stripe {} claimed by shards {prev:?} and {:?}",
                    stripe.0, r.shard_id
                )));
            }
        }
        for &pack_id in &r.blob_pack_ids {
            if !seen_packs.insert(pack_id) {
                return Err(CoreError::Codec(format!(
                    "duplicate BlobPackId {} in batch {batch_id:?}",
                    pack_id.0
                )));
            }
        }
        for key in &r.object_keys {
            let path = ObjPath::from(key.as_str());
            let _ = store.head(&path).await.map_err(|e| store_err(&e))?;
        }
        total_callsets = total_callsets.saturating_add(r.callset_count);
        total_objects =
            total_objects.saturating_add(u64::try_from(r.object_keys.len()).unwrap_or(0));
        total_bytes = total_bytes.saturating_add(r.total_bytes);
    }

    let commit_marker_key = format!("stage/{batch_id}/COMMITTED.json");
    let committed_shards: Vec<String> = expected_set.into_iter().collect();
    Ok(BatchCommitReceipt {
        batch_id: batch_id.to_owned(),
        committed_shards,
        shard_count: u32::try_from(receipts.len()).unwrap_or(u32::MAX),
        total_stripes: u32::try_from(stripe_owners.len()).unwrap_or(u32::MAX),
        total_callsets,
        total_objects,
        total_bytes,
        commit_marker_key,
        manifest_seq: None,
    })
}

async fn write_commit_marker(
    store: &Arc<dyn ObjectStore>,
    summary: &BatchCommitReceipt,
) -> Result<(), CoreError> {
    let marker_json = serde_json::to_vec(summary)
        .map_err(|e| CoreError::Codec(format!("serialize batch commit marker: {e}")))?;
    let _ = store
        .put_opts(
            &ObjPath::from(summary.commit_marker_key.as_str()),
            PutPayload::from_bytes(Bytes::from(marker_json)),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await
        .map_err(|e| store_err(&e))?;
    Ok(())
}

async fn write_commit_marker_idempotent(
    store: &Arc<dyn ObjectStore>,
    summary: &BatchCommitReceipt,
) -> Result<(), CoreError> {
    let marker_json = serde_json::to_vec(summary)
        .map_err(|e| CoreError::Codec(format!("serialize batch commit marker: {e}")))?;
    match store
        .put_opts(
            &ObjPath::from(summary.commit_marker_key.as_str()),
            PutPayload::from_bytes(Bytes::from(marker_json)),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await
    {
        Ok(_) | Err(object_store::Error::AlreadyExists { .. }) => Ok(()),
        Err(e) => Err(store_err(&e)),
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
struct BatchAttemptRecord {
    batch_id: String,
    floor_seq: u64,
}

fn batch_idempotency_tag(batch_id: &str) -> String {
    format!("warptile-batch:{batch_id}")
}

/// Atomically records an immutable `stage/{batch_id}/ATTEMPT.json` with `floor_seq` before the
/// first manifest commit attempt for `batch_id`. If already present (from a prior crashed or
/// racing coordinator), loads and returns the persisted `floor_seq`.
async fn ensure_attempt_floor(
    store: &Arc<dyn ObjectStore>,
    batch_id: &str,
    initial_floor_seq: u64,
) -> Result<u64, CoreError> {
    let key = ObjPath::from(format!("stage/{batch_id}/ATTEMPT.json"));
    let rec = BatchAttemptRecord {
        batch_id: batch_id.to_owned(),
        floor_seq: initial_floor_seq,
    };
    let payload = serde_json::to_vec(&rec)
        .map_err(|e| CoreError::Codec(format!("serialize batch attempt marker: {e}")))?;
    match store
        .put_opts(
            &key,
            PutPayload::from_bytes(Bytes::from(payload)),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await
    {
        Ok(_) => Ok(initial_floor_seq),
        Err(object_store::Error::AlreadyExists { .. }) => {
            let raw = store
                .get(&key)
                .await
                .map_err(|e| store_err(&e))?
                .bytes()
                .await
                .map_err(|e| store_err(&e))?;
            let existing: BatchAttemptRecord = serde_json::from_slice(&raw)
                .map_err(|e| CoreError::Codec(format!("corrupt attempt marker {key}: {e}")))?;
            if existing.batch_id != batch_id {
                return Err(CoreError::Codec(format!(
                    "attempt marker {key} batch_id mismatch"
                )));
            }
            Ok(existing.floor_seq)
        }
        Err(e) => Err(store_err(&e)),
    }
}

/// Verifies EVERY snapshot in `(floor_seq + 1)..=base_seq` for `batch_id`'s idempotency token.
///
/// Fails closed (`Err`) if ANY snapshot in that range cannot be loaded (e.g. retired by cleanup
/// or transient I/O error), so a retry can never silently double-apply an already-committed batch.
async fn scan_committed_batch_since<K: CatalogKvStore>(
    manifest_mgr: &ManifestManager<K>,
    batch_id: &str,
    floor_seq: u64,
    base_seq: SnapshotSeq,
) -> Result<Option<SnapshotSeq>, CoreError> {
    let tag = batch_idempotency_tag(batch_id);
    let start = floor_seq.saturating_add(1);
    if start > base_seq.0 {
        return Ok(None);
    }
    for seq_num in start..=base_seq.0 {
        let seq = SnapshotSeq(seq_num);
        let snap = manifest_mgr.load(seq).await.map_err(|e| {
            CoreError::Storage(format!(
                "cannot verify batch {batch_id:?} idempotency at snapshot {seq_num} (retired or unreadable): {e}"
            ))
        })?;
        if snap.writer_id == tag {
            return Ok(Some(seq));
        }
    }
    Ok(None)
}

/// Phase 2 + Manifest CAS: validates staged receipts, records an immutable
/// `stage/{batch_id}/ATTEMPT.json` (`floor_seq`) before the first commit, loads `base`, scans
/// every snapshot in `(floor_seq + 1)..=base.seq` for `"warptile-batch:<batch_id>"`, commits under
/// CAS (`commit(base.seq, next)`), and writes `stage/{batch_id}/COMMITTED.json` after CAS succeeds.
///
/// - **No TOCTOU race**: `base` is loaded FIRST, then `(floor_seq + 1)..=base.seq` is scanned,
///   then `commit(base.seq, next)` executes — any concurrent commit after `base` causes
///   `CasConflict` and retries cleanly.
/// - **Fail-closed on retirement/I/O**: if any snapshot in `(floor_seq + 1)..=base.seq` was
///   retired or fails to read before `COMMITTED.json` was written, returns `Err` instead of
///   risking a double-apply.
///
/// # Errors
/// Propagates validation, retirement/I/O fail-closed, or CAS errors.
pub async fn commit_batch_with_manifest<K, F>(
    store: &Arc<dyn ObjectStore>,
    manifest_mgr: &ManifestManager<K>,
    batch_id: &str,
    expected_shards: &[&str],
    apply_to_snapshot: F,
) -> Result<(BatchCommitReceipt, SnapshotSeq), CoreError>
where
    K: CatalogKvStore,
    F: Fn(&mut ManifestSnapshot, &BatchCommitReceipt) -> Result<(), CoreError> + Send + Sync,
{
    let mut receipt = validate_and_summarize_batch(store, batch_id, expected_shards).await?;
    let initial_base = manifest_mgr
        .load_latest()
        .await?
        .ok_or_else(|| CoreError::NotFound("manifest not bootstrapped".to_owned()))?;
    let floor_seq = ensure_attempt_floor(store, batch_id, initial_base.seq.0).await?;
    let batch_tag = batch_idempotency_tag(batch_id);
    let max_retries = 8_u32;
    let mut last_conflict = CoreError::CasConflict {
        expected: 0,
        actual: 0,
    };

    for attempt in 0..=max_retries {
        if attempt > 0 {
            tokio::time::sleep(crate::manifest_manager::jittered_backoff(attempt - 1)).await;
        }
        // Load `base` FIRST so any concurrent commit after `base` triggers CasConflict!
        let mut base = manifest_mgr
            .load_latest()
            .await?
            .ok_or_else(|| CoreError::NotFound("manifest not bootstrapped".to_owned()))?;
        if let Some(existing_seq) =
            scan_committed_batch_since(manifest_mgr, batch_id, floor_seq, base.seq).await?
        {
            receipt.manifest_seq = Some(existing_seq.0);
            write_commit_marker_idempotent(store, &receipt).await?;
            return Ok((receipt, existing_seq));
        }
        if base.directory.is_some() {
            base.partitions =
                crate::engine_recover::resolve_snapshot_pointers(manifest_mgr, &base).await?;
        }
        let prev_ptrs = base.partitions.clone();
        let mut next = base.clone();
        apply_to_snapshot(&mut next, &receipt)?;
        if let Some(dir_root) = next.directory.take() {
            let mut dir = crate::manifest_directory::PagedCatalogDirectory::new(*dir_root);
            dir.sync_from_flat_diff(manifest_mgr, &prev_ptrs, &next.partitions)
                .await?;
            next.directory = Some(Box::new(dir.into_root()));
        }
        next.writer_id.clone_from(&batch_tag);
        match manifest_mgr.commit(base.seq, next).await {
            Ok(committed) => {
                receipt.manifest_seq = Some(committed.seq.0);
                write_commit_marker_idempotent(store, &receipt).await?;
                return Ok((receipt, committed.seq));
            }
            Err(err @ CoreError::CasConflict { .. }) => {
                last_conflict = err;
            }
            Err(err) => return Err(err),
        }
    }
    Err(last_conflict)
}

fn validate_shard_id(shard_id: &str) -> Result<(), CoreError> {
    validate_stage_token(shard_id, "shard_id")?;
    if shard_id.eq_ignore_ascii_case("COMMITTED") || shard_id.eq_ignore_ascii_case("ATTEMPT") {
        return Err(CoreError::Codec(format!(
            "shard_id {shard_id:?} is reserved for batch commit/attempt markers"
        )));
    }
    Ok(())
}

fn validate_stage_token(token: &str, label: &str) -> Result<(), CoreError> {
    if token.is_empty()
        || !token
            .bytes()
            .all(|b| b.is_ascii_alphanumeric() || b == b'-' || b == b'_')
    {
        return Err(CoreError::Codec(format!(
            "invalid {label} {token:?} (must be non-empty ASCII alphanumeric, '-', or '_')"
        )));
    }
    Ok(())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::too_many_lines)]
#[path = "shard_staging_tests.rs"]
mod tests;
