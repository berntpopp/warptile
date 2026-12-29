//! [`ManifestManager`]: optimistic-concurrency commits of numbered manifest snapshots.
//!
//! Keys (relative to the manager prefix):
//!
//! - `manifest/snap/{seq:020}`: immutable binary snapshots created with `put_if_not_exists`;
//!   creating `seq + 1` is the linearization point of a commit.
//! - `manifest/head`: best-effort pointer (`u64` LE) advanced by compare-and-swap; readers probe
//!   forward from it using `HEAD` (`exists`) so a lagging pointer never hides a committed snapshot.

use std::time::{Duration, SystemTime, UNIX_EPOCH};

use bytes::Bytes;
use object_store::path::Path;
use warptile_core::{CoreError, SnapshotSeq};

use crate::kv::{CatalogKvStore, KvVersion, ObjectStoreCatalogKv, encode_kv_frame};
use crate::manifest::ManifestSnapshot;

/// Start of what remains of a snapshot after [`ManifestManager::retire`]; its number follows.
const MAGIC_RETIRED_SNAPSHOT: [u8; 8] = *b"WMNR\x01\x00\x00\x00";

/// Maximum compare-and-swap attempts when advancing the head pointer.
const HEAD_ADVANCE_ATTEMPTS: u32 = 16;

/// Current wall-clock time in Unix epoch milliseconds (`0` if the clock is before 1970).
#[must_use]
pub fn now_epoch_ms() -> u64 {
    SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0, |d| u64::try_from(d.as_millis()).unwrap_or(u64::MAX))
}

/// Jittered exponential backoff duration for CAS conflict retries.
#[must_use]
pub fn jittered_backoff(attempt: u32) -> Duration {
    let shift = attempt.min(6);
    let max_ms = (2_u64 << shift).max(2);
    Duration::from_millis(fastrand::u64(1..=max_ms))
}

/// Optimistic-concurrency manifest manager over a [`CatalogKvStore`].
#[derive(Debug, Clone)]
pub struct ManifestManager<K: CatalogKvStore> {
    kv: K,
    prefix: String,
}

impl ManifestManager<ObjectStoreCatalogKv> {
    /// Replaces the content of the outdated snapshot `seq` by a short mark. The object itself stays,
    /// so the number can never be taken again and [`Self::has_successor`] remains reliable.
    pub(crate) async fn retire(&self, seq: SnapshotSeq) -> Result<(), CoreError> {
        let mut mark = MAGIC_RETIRED_SNAPSHOT.to_vec();
        mark.extend_from_slice(&seq.0.to_le_bytes());
        self.kv.overwrite_first(&self.snap_key(seq), &mark).await
    }

    /// The object of snapshot `seq`.
    pub(crate) fn snapshot_object(&self, seq: SnapshotSeq) -> Path {
        self.kv.first_object(&self.snap_key(seq))
    }

    /// Where the objects of all snapshots are.
    pub(crate) fn snapshots_root(&self) -> Path {
        self.kv.directory(&self.key("snap/"))
    }
}

/// Size of the object that remains of a retired snapshot.
pub(crate) fn retired_size() -> u64 {
    encode_kv_frame(1, &[0; 16]).len() as u64
}

impl<K: CatalogKvStore> ManifestManager<K> {
    /// Creates a manager storing manifests under `prefix`.
    #[must_use]
    pub fn new(kv: K, prefix: &str) -> Self {
        Self {
            kv,
            prefix: prefix.trim_matches('/').to_owned(),
        }
    }

    /// Borrows the underlying KV store.
    #[must_use]
    pub const fn kv(&self) -> &K {
        &self.kv
    }

    /// Joins `tail` under this manager's prefix (used for `cs/`, `subj/`, `pack/`, `tile/`, `vec/`, `ann/`).
    #[must_use]
    pub fn prefixed_key(&self, tail: &str) -> String {
        let clean = tail.trim_start_matches('/');
        if self.prefix.is_empty() {
            clean.to_owned()
        } else {
            format!("{}/{clean}", self.prefix)
        }
    }

    fn key(&self, tail: &str) -> String {
        self.prefixed_key(&format!("manifest/{tail}"))
    }

    fn snap_key(&self, seq: SnapshotSeq) -> String {
        self.key(&format!("snap/{:020}", seq.0))
    }

    fn head_key(&self) -> String {
        self.key("head")
    }

    /// Writes the bootstrap snapshot (`seq` forced to `0`).
    ///
    /// # Errors
    /// Returns [`CoreError::CasConflict`] if the catalog was already bootstrapped.
    pub async fn bootstrap(
        &self,
        mut initial: ManifestSnapshot,
    ) -> Result<ManifestSnapshot, CoreError> {
        initial.seq = SnapshotSeq(0);
        initial.parent_seq = None;
        let bytes = Bytes::from(initial.encode()?);
        self.create_snapshot(initial.seq, bytes).await?;
        let _ = self.advance_head(initial.seq).await;
        Ok(initial)
    }

    /// Loads snapshot `seq`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if absent, or decoding errors.
    pub async fn load(&self, seq: SnapshotSeq) -> Result<ManifestSnapshot, CoreError> {
        let value = self
            .kv
            .get(&self.snap_key(seq))
            .await?
            .ok_or_else(|| CoreError::NotFound(format!("manifest snapshot {}", seq.0)))?;
        if value.value.starts_with(&MAGIC_RETIRED_SNAPSHOT) {
            return Err(CoreError::NotFound(format!(
                "manifest snapshot {}, which a cleanup removed after newer ones replaced it",
                seq.0
            )));
        }
        let snapshot = ManifestSnapshot::decode(&value.value)?;
        if snapshot.seq != seq {
            return Err(CoreError::Codec(format!(
                "manifest object {} holds snapshot {}",
                seq.0, snapshot.seq.0
            )));
        }
        Ok(snapshot)
    }

    /// Creates snapshot `seq`. If the backend reports a failure, the object is read back first: a
    /// lost response must not turn a durable commit into a reported error.
    async fn create_snapshot(&self, seq: SnapshotSeq, bytes: Bytes) -> Result<(), CoreError> {
        let key = self.snap_key(seq);
        let Err(err) = self.kv.put_if_not_exists(&key, bytes.clone()).await else {
            return Ok(());
        };
        match self.kv.get(&key).await {
            Ok(Some(stored)) if stored.value == bytes => Ok(()),
            _ => Err(err),
        }
    }

    /// Returns `true` if a snapshot newer than `seq` was committed. An outdated snapshot loses its
    /// content at most, never its object, so this one request is a reliable fence check.
    ///
    /// # Errors
    /// Returns KV errors.
    pub async fn has_successor(&self, seq: SnapshotSeq) -> Result<bool, CoreError> {
        self.exists(SnapshotSeq(seq.0.saturating_add(1))).await
    }

    async fn exists(&self, seq: SnapshotSeq) -> Result<bool, CoreError> {
        self.kv.exists(&self.snap_key(seq)).await
    }

    async fn read_head(&self) -> Result<Option<(u64, KvVersion)>, CoreError> {
        let Some(value) = self.kv.get(&self.head_key()).await? else {
            return Ok(None);
        };
        let raw: [u8; 8] = value
            .value
            .as_ref()
            .try_into()
            .map_err(|_| CoreError::Codec("manifest head pointer is not 8 bytes".to_owned()))?;
        Ok(Some((u64::from_le_bytes(raw), value.version)))
    }

    /// Returns the latest committed sequence, or `None` before bootstrap.
    ///
    /// # Errors
    /// Returns KV errors.
    pub async fn latest_seq(&self) -> Result<Option<SnapshotSeq>, CoreError> {
        let mut seq = match self.read_head().await? {
            Some((s, _)) => SnapshotSeq(s),
            None if self.exists(SnapshotSeq(0)).await? => SnapshotSeq(0),
            None => return Ok(None),
        };
        loop {
            let next = SnapshotSeq(seq.0.saturating_add(1));
            if next == seq || !self.exists(next).await? {
                return Ok(Some(seq));
            }
            seq = next;
        }
    }

    /// Loads the latest committed snapshot, or `None` before bootstrap.
    ///
    /// # Errors
    /// Returns KV or decoding errors.
    pub async fn load_latest(&self) -> Result<Option<ManifestSnapshot>, CoreError> {
        let mut latest = self.latest_seq().await?;
        while let Some(seq) = latest {
            match self.load(seq).await {
                // Newer ones can be committed after the first request, and a cleanup then removes it.
                Err(e @ CoreError::NotFound(_)) => {
                    latest = self.latest_seq().await?;
                    if latest.is_none_or(|newer| newer <= seq) {
                        return Err(e);
                    }
                }
                loaded => return loaded.map(Some),
            }
        }
        Ok(None)
    }

    /// Lists committed snapshot sequences in ascending order.
    ///
    /// # Errors
    /// Returns KV errors.
    pub async fn list_snapshots(&self) -> Result<Vec<SnapshotSeq>, CoreError> {
        let prefix = self.key("snap/");
        let keys = self.kv.list_prefix(&prefix).await?;
        Ok(keys
            .iter()
            .filter_map(|k| k.strip_prefix(&prefix)?.parse::<u64>().ok())
            .map(SnapshotSeq)
            .collect())
    }

    /// Commits `next` as snapshot `expected + 1` if `expected` is still the latest snapshot.
    ///
    /// `seq`, `parent_seq`, and `created_at_epoch_ms` of `next` are stamped by the manager.
    ///
    /// # Errors
    /// Returns [`CoreError::CasConflict`] when `expected` is stale (another writer committed) or
    /// does not exist, and KV/encoding errors otherwise.
    pub async fn commit(
        &self,
        expected: SnapshotSeq,
        mut next: ManifestSnapshot,
    ) -> Result<ManifestSnapshot, CoreError> {
        if !self.exists(expected).await? {
            let actual = self.latest_seq().await?.map_or(0, |s| s.0);
            return Err(CoreError::CasConflict {
                expected: expected.0,
                actual,
            });
        }
        let seq = SnapshotSeq(
            expected
                .0
                .checked_add(1)
                .ok_or(CoreError::IntegerOverflow {
                    context: "manifest snapshot sequence",
                })?,
        );
        next.seq = seq;
        next.parent_seq = Some(expected);
        next.created_at_epoch_ms = now_epoch_ms();
        let bytes = Bytes::from(next.encode()?);
        match self.create_snapshot(seq, bytes).await {
            Ok(()) => {}
            Err(CoreError::CasConflict { .. }) => {
                let actual = self.latest_seq().await?.map_or(0, |s| s.0);
                return Err(CoreError::CasConflict {
                    expected: expected.0,
                    actual,
                });
            }
            Err(e) => return Err(e),
        }
        // The snapshot is committed; the head pointer is only a hint that readers probe past.
        let _ = self.advance_head(seq).await;
        Ok(next)
    }

    /// Re-reads the latest snapshot, applies `mutate`, and commits, retrying on conflicts with
    /// jittered exponential backoff.
    ///
    /// # Errors
    /// Returns [`CoreError::CasConflict`] once `max_retries + 1` attempts all conflicted,
    /// [`CoreError::NotFound`] before bootstrap, or the first non-conflict error.
    pub async fn commit_with_retry<F>(
        &self,
        max_retries: u32,
        mut mutate: F,
    ) -> Result<ManifestSnapshot, CoreError>
    where
        F: FnMut(&ManifestSnapshot) -> Result<ManifestSnapshot, CoreError> + Send,
    {
        let mut last_conflict = CoreError::CasConflict {
            expected: 0,
            actual: 0,
        };
        for attempt in 0..=max_retries {
            if attempt > 0 {
                tokio::time::sleep(jittered_backoff(attempt - 1)).await;
            }
            let base = self
                .load_latest()
                .await?
                .ok_or_else(|| CoreError::NotFound("manifest not bootstrapped".to_owned()))?;
            let next = mutate(&base)?;
            match self.commit(base.seq, next).await {
                Ok(committed) => return Ok(committed),
                Err(conflict @ CoreError::CasConflict { .. }) => last_conflict = conflict,
                Err(e) => return Err(e),
            }
        }
        Err(last_conflict)
    }

    async fn advance_head(&self, seq: SnapshotSeq) -> Result<(), CoreError> {
        let value = Bytes::copy_from_slice(&seq.0.to_le_bytes());
        for attempt in 0..HEAD_ADVANCE_ATTEMPTS {
            if attempt > 0 {
                tokio::time::sleep(Duration::from_micros(fastrand::u64(50..=500))).await;
            }
            let result = match self.read_head().await? {
                None => {
                    self.kv
                        .put_if_not_exists(&self.head_key(), value.clone())
                        .await
                }
                Some((current, _)) if current >= seq.0 => return Ok(()),
                Some((_, version)) => {
                    self.kv
                        .compare_and_swap(&self.head_key(), &version, value.clone())
                        .await
                }
            };
            match result {
                Ok(_) => return Ok(()),
                Err(CoreError::CasConflict { .. }) => {}
                Err(e) => return Err(e),
            }
        }
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::CatalogEpochId;

    use super::*;
    use crate::kv::{InMemoryCatalogKv, KvValue};

    #[tokio::test]
    async fn retry_exhaustion_and_lagging_head_recovery() {
        let kv = InMemoryCatalogKv::new();
        let mgr = ManifestManager::new(kv, "t");
        let boot = mgr
            .bootstrap(ManifestSnapshot::empty(CatalogEpochId(0), 1))
            .await
            .unwrap();

        let mut s1 = boot.clone();
        s1.seq = SnapshotSeq(1);
        s1.parent_seq = Some(SnapshotSeq(0));
        mgr.kv()
            .put_if_not_exists(
                "t/manifest/snap/00000000000000000001",
                Bytes::from(s1.encode().unwrap()),
            )
            .await
            .unwrap();
        assert_eq!(mgr.latest_seq().await.unwrap(), Some(SnapshotSeq(1)));

        let err = mgr
            .commit_with_retry(2, |_| {
                Err(CoreError::CasConflict {
                    expected: 0,
                    actual: 1,
                })
            })
            .await;
        assert!(matches!(err, Err(CoreError::CasConflict { .. })));
    }

    /// Removes the content of a snapshot when it is asked for, as a cleanup does that runs after
    /// another commit.
    struct CleanupBetween {
        kv: InMemoryCatalogKv,
        outdated: &'static str,
        newer: Option<(&'static str, Bytes)>,
    }

    impl CatalogKvStore for CleanupBetween {
        async fn get(&self, key: &str) -> Result<Option<KvValue>, CoreError> {
            let mut found = self.kv.get(key).await?;
            if key == self.outdated {
                if let Some((newer, bytes)) = &self.newer {
                    let _ = self.kv.put_if_not_exists(newer, bytes.clone()).await;
                }
                if let Some(found) = &mut found {
                    found.value = Bytes::from_static(&MAGIC_RETIRED_SNAPSHOT);
                }
            }
            Ok(found)
        }

        async fn exists(&self, key: &str) -> Result<bool, CoreError> {
            self.kv.exists(key).await
        }

        async fn put_if_not_exists(&self, key: &str, value: Bytes) -> Result<KvVersion, CoreError> {
            self.kv.put_if_not_exists(key, value).await
        }

        async fn compare_and_swap(
            &self,
            key: &str,
            expected: &KvVersion,
            value: Bytes,
        ) -> Result<KvVersion, CoreError> {
            self.kv.compare_and_swap(key, expected, value).await
        }

        async fn list_prefix(&self, prefix: &str) -> Result<Vec<String>, CoreError> {
            self.kv.list_prefix(prefix).await
        }
    }

    #[tokio::test]
    async fn a_snapshot_removed_while_it_is_opened_is_replaced_by_the_newer_one() {
        let mut newer = ManifestSnapshot::empty(CatalogEpochId(0), 1);
        newer.seq = SnapshotSeq(1);
        newer.parent_seq = Some(SnapshotSeq(0));
        let newer = Bytes::from(newer.encode().unwrap());
        for newer in [Some(("t/manifest/snap/00000000000000000001", newer)), None] {
            let has_newer = newer.is_some();
            let kv = CleanupBetween {
                kv: InMemoryCatalogKv::new(),
                outdated: "t/manifest/snap/00000000000000000000",
                newer,
            };
            let mgr = ManifestManager::new(kv, "t");
            let first = ManifestSnapshot::empty(CatalogEpochId(0), 1);
            mgr.bootstrap(first).await.unwrap();
            let loaded = mgr.load_latest().await;
            if has_newer {
                assert_eq!(loaded.unwrap().unwrap().seq, SnapshotSeq(1));
            } else {
                // Without a newer one, the store is damaged.
                assert!(matches!(loaded, Err(CoreError::NotFound(_))));
            }
        }
    }
}
