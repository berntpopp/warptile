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
use warptile_core::{BlobPackId, CoreError, SubjectStripeId};

use crate::frame::store_err;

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
    validate_stage_token(shard_id, "shard_id")?;
    if stripes.is_empty() {
        return Err(CoreError::Codec(
            "staged shard must declare at least one SubjectStripeId".to_owned(),
        ));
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
/// checksums, verifies **zero stripe overlap** and **zero `BlobPackId` collision**, and commits
/// the batch atomically via `PutMode::Create` on `stage/{batch_id}/COMMITTED.json`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if no shards exist, [`CoreError::Codec`] on checksum mismatch
/// or overlapping stripes/pack IDs, or [`CoreError::Storage`] if already committed (CAS failure).
#[expect(
    clippy::too_many_lines,
    reason = "atomic phase-2 verification and CAS commit"
)]
pub async fn commit_batch(
    store: &Arc<dyn ObjectStore>,
    batch_id: &str,
) -> Result<BatchCommitReceipt, CoreError> {
    validate_stage_token(batch_id, "batch_id")?;
    let prefix = ObjPath::from(format!("stage/{batch_id}"));
    let metas: Vec<_> = store
        .list(Some(&prefix))
        .try_collect()
        .await
        .map_err(|e| store_err(&e))?;

    let mut receipts = Vec::new();
    for meta in metas {
        let key = meta.location.as_ref();
        if key.ends_with("/COMMITTED.json") {
            return Err(CoreError::Storage(format!(
                "batch {batch_id:?} was already committed"
            )));
        }
        if !key.to_ascii_lowercase().ends_with(".json") {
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
        receipts.push(receipt);
    }

    if receipts.is_empty() {
        return Err(CoreError::NotFound(format!(
            "no staged shard receipts found for batch {batch_id:?}"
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
        // Verify every referenced object exists before committing.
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
    let summary = BatchCommitReceipt {
        batch_id: batch_id.to_owned(),
        shard_count: u32::try_from(receipts.len()).unwrap_or(u32::MAX),
        total_stripes: u32::try_from(stripe_owners.len()).unwrap_or(u32::MAX),
        total_callsets,
        total_objects,
        total_bytes,
        commit_marker_key: commit_marker_key.clone(),
    };
    let marker_json = serde_json::to_vec(&summary)
        .map_err(|e| CoreError::Codec(format!("serialize batch commit marker: {e}")))?;
    let _ = store
        .put_opts(
            &ObjPath::from(commit_marker_key.as_str()),
            PutPayload::from_bytes(Bytes::from(marker_json)),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await
        .map_err(|e| store_err(&e))?;
    Ok(summary)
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
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use bytes::Bytes;
    use object_store::memory::InMemory;
    use warptile_core::SubjectStripeId;

    use super::{commit_batch, random_blob_pack_id, stage_shard};

    #[tokio::test]
    async fn parallel_disjoint_shards_commit_atomically_and_reject_overlap() {
        let store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
        let p0 = random_blob_pack_id().unwrap();
        let p1 = random_blob_pack_id().unwrap();
        assert_ne!(p0, p1);

        let (r0, r1) = tokio::join!(
            stage_shard(
                &store,
                "wave2_batch",
                "worker_0",
                vec![SubjectStripeId(0), SubjectStripeId(1)],
                vec![p0],
                vec![(
                    format!("data/packs/p_{}.blob", p0.0),
                    Bytes::from_static(b"pack0")
                )],
                128,
            ),
            stage_shard(
                &store,
                "wave2_batch",
                "worker_1",
                vec![SubjectStripeId(2), SubjectStripeId(3)],
                vec![p1],
                vec![(
                    format!("data/packs/p_{}.blob", p1.0),
                    Bytes::from_static(b"pack1")
                )],
                256,
            )
        );
        assert!(r0.unwrap().verify_checksum());
        assert!(r1.unwrap().verify_checksum());

        let committed = commit_batch(&store, "wave2_batch").await.unwrap();
        assert_eq!(committed.shard_count, 2);
        assert_eq!(committed.total_stripes, 4);
        assert_eq!(committed.total_callsets, 384);
        assert_eq!(committed.total_objects, 2);

        // Second commit of the same batch is rejected by atomic PutMode::Create CAS.
        assert!(commit_batch(&store, "wave2_batch").await.is_err());

        // Overlapping stripe batch is rejected cleanly.
        let _ = stage_shard(
            &store,
            "overlap_batch",
            "w_a",
            vec![SubjectStripeId(0)],
            vec![random_blob_pack_id().unwrap()],
            vec![],
            1,
        )
        .await
        .unwrap();
        let _ = stage_shard(
            &store,
            "overlap_batch",
            "w_b",
            vec![SubjectStripeId(0)],
            vec![random_blob_pack_id().unwrap()],
            vec![],
            1,
        )
        .await
        .unwrap();
        assert!(commit_batch(&store, "overlap_batch").await.is_err());
    }
}
