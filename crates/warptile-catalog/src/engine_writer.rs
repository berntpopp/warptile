//! Writer fencing and durable `MemWAL` acknowledgement on [`WarptileEngine`].
//!
//! The manifest chain itself is the lease. Before its first durable write an engine *claims* the
//! store by committing a snapshot with the next `writer_epoch`. Because snapshot `N + 1` can be
//! created only once, that commit also fences off the previous writer:
//!
//! - a writer acknowledges a `.wal` segment only if, **after** the segment was stored, no newer
//!   snapshot exists. Every acknowledged segment therefore predates the next writer's claim;
//! - the next writer lists the unreferenced segments **after** its claim, so it sees all of them,
//!   references them in a second commit, and raises `wal_floor_epoch`. Segments of older epochs
//!   that appear later were never acknowledged and are ignored forever.
//!
//! There is no expiry to tune: a crashed writer simply stops, and a live one that lost the store
//! gets an error on its next write. See `.planning/ADR-0002-single-writer-fencing.md`.

use std::collections::BTreeSet;
use std::sync::Arc;

use warptile_core::{CoreError, SnapshotSeq};

use crate::engine::{DATA_PREFIX, WarptileEngine};
use crate::frame::fresh_object_uid;
use crate::manifest::ManifestSnapshot;
use crate::memwal::ShardedMemWal;

/// This engine's standing as a writer of the store.
#[derive(Debug)]
pub(crate) struct WriterState {
    /// Random identity recorded in claimed manifests.
    pub(crate) id: String,
    /// `true` while this engine holds the current `writer_epoch`.
    pub(crate) claimed: bool,
    /// `true` once this engine owned the store, so every acknowledged unreferenced segment is its
    /// own (or was adopted by it).
    pub(crate) owned: bool,
    /// Set when another writer took over; the in-memory state can no longer be committed.
    pub(crate) lost: bool,
    /// Objects that this engine's own commits stopped referencing.
    pub(crate) superseded: BTreeSet<String>,
    /// Catalog pages that this engine's own commits stopped referencing.
    pub(crate) superseded_pages: BTreeSet<String>,
    /// Snapshots that this engine's own commits replaced.
    pub(crate) superseded_snapshots: Vec<SnapshotSeq>,
    /// Cloned by every open bulk session.
    pub(crate) bulk_sessions: Arc<()>,
}

impl WriterState {
    pub(crate) fn new() -> Result<Self, CoreError> {
        Ok(Self {
            id: fresh_object_uid()?,
            claimed: false,
            owned: false,
            lost: false,
            superseded: BTreeSet::new(),
            superseded_pages: BTreeSet::new(),
            superseded_snapshots: Vec::new(),
            bulk_sessions: Arc::new(()),
        })
    }

    /// Stamps the bootstrap snapshot, which is the claim of the engine that creates the store.
    pub(crate) fn stamp_bootstrap(&self, snapshot: &mut ManifestSnapshot, durable_wal: bool) {
        snapshot.writer_epoch = 1;
        snapshot.wal_floor_epoch = 1;
        snapshot.writer_id.clone_from(&self.id);
        snapshot.wal_open = durable_wal;
    }

    pub(crate) fn mark_bootstrapped(&mut self, durable_wal: bool) {
        self.claimed = durable_wal;
        self.owned = durable_wal;
    }
}

impl WarptileEngine {
    pub(crate) fn lost_store_err(&mut self) -> CoreError {
        self.writer.claimed = false;
        self.writer.lost = true;
        CoreError::Storage(format!(
            "another writer committed to this store after snapshot {}; this engine is fenced off. \
             The failed change was not acknowledged, but that writer may have adopted it. Reopen \
             the store to see its state and to continue",
            self.committed.seq.0
        ))
    }

    /// Fails if a [`crate::BulkWindowIngestSession`] of this engine is open. The session derives
    /// tiles from the state at its start, so a change made now would be lost by its commit.
    pub(crate) fn ensure_no_bulk_session(&self) -> Result<(), CoreError> {
        if Arc::strong_count(&self.writer.bulk_sessions) > 1 {
            return Err(CoreError::Storage(
                "a bulk ingest session is open on this engine; finish or drop it first".to_owned(),
            ));
        }
        Ok(())
    }

    /// Makes this engine the store's only writer (see the module documentation).
    pub(crate) async fn ensure_writer(&mut self) -> Result<(), CoreError> {
        if self.writer.lost {
            return Err(self.lost_store_err());
        }
        if self.writer.claimed {
            return Ok(());
        }
        self.ensure_writable()?;
        let mut latest = self
            .manifests
            .load_latest()
            .await?
            .ok_or_else(|| CoreError::NotFound("manifest disappeared".to_owned()))?;
        if latest.seq != self.committed.seq {
            return Err(self.lost_store_err());
        }
        latest.partitions =
            crate::engine_recover::resolve_snapshot_pointers(&self.manifests, &latest).await?;
        let epoch = latest
            .writer_epoch
            .checked_add(1)
            .ok_or(CoreError::IntegerOverflow {
                context: "writer epoch",
            })?;
        let tail_is_known =
            !latest.wal_open || (self.writer.owned && latest.writer_id == self.writer.id);
        self.writer.owned = false;
        let (old_floor, applied_lsn) = (latest.wal_floor_epoch, latest.last_lsn);

        let mut claim = latest;
        claim.writer_epoch = epoch;
        claim.writer_id.clone_from(&self.writer.id);
        claim.wal_open = true;
        if tail_is_known {
            claim.wal_floor_epoch = epoch;
            claim.wal_segments.clone_from(&self.staged.wal_segments);
        }
        self.commit_header(claim).await?;

        if !tail_is_known {
            let known: BTreeSet<String> = self
                .staged
                .wal_segments
                .iter()
                .map(|s| s.object_key.clone())
                .collect();
            let unseen = ShardedMemWal::discover_tail(
                &self.store,
                DATA_PREFIX,
                applied_lsn,
                old_floor,
                &known,
            )
            .await?;
            if !unseen.is_empty() {
                return Err(self.lost_store_err());
            }
            let mut adopt = (*self.committed).clone();
            adopt.wal_floor_epoch = epoch;
            adopt.wal_segments.clone_from(&self.staged.wal_segments);
            self.commit_header(adopt).await?;
        }
        self.wal.writer_epoch = epoch;
        self.writer.claimed = true;
        self.writer.owned = true;
        Ok(())
    }

    /// Has `guard` called before every change that others can see.
    pub fn set_commit_guard(&mut self, guard: Arc<dyn crate::CommitGuard>) {
        self.guard = Some(guard);
    }

    /// Asks the guard before a commit on top of `latest`.
    pub(crate) async fn guard_commit(&self, latest: SnapshotSeq) -> Result<(), CoreError> {
        match &self.guard {
            Some(guard) => guard.before_commit(latest.0.saturating_add(1)).await,
            None => Ok(()),
        }
    }

    /// Commits a snapshot that changes only writer fields and segment references.
    async fn commit_header(&mut self, next: ManifestSnapshot) -> Result<(), CoreError> {
        self.guard_commit(self.committed.seq).await?;
        let committed = match self.manifests.commit(self.committed.seq, next).await {
            Ok(snapshot) => snapshot,
            Err(CoreError::CasConflict { .. }) => return Err(self.lost_store_err()),
            Err(e) => return Err(e),
        };
        self.writer.superseded_snapshots.push(self.committed.seq);
        self.staged.seq = committed.seq;
        self.staged.parent_seq = committed.parent_seq;
        self.staged.created_at_epoch_ms = committed.created_at_epoch_ms;
        self.staged.writer_epoch = committed.writer_epoch;
        self.staged.writer_id.clone_from(&committed.writer_id);
        self.staged.wal_open = committed.wal_open;
        self.staged.wal_floor_epoch = committed.wal_floor_epoch;
        self.committed = Arc::new(committed);
        Ok(())
    }

    /// Persists all pending `MemWAL` entries and returns once they are durable **and** this engine
    /// is known to have still been the store's writer when they became durable.
    ///
    /// On error nothing was acknowledged: the entries are pending again, and a segment that may
    /// have reached the store is fenced off by the next claim.
    pub(crate) async fn persist_wal(&mut self) -> Result<(), CoreError> {
        let durable_before = self.wal.durable_lsn;
        let result = self.persist_wal_segment().await;
        if result.is_err() {
            self.wal.durable_lsn = durable_before;
            self.writer.claimed = false;
        }
        result
    }

    async fn persist_wal_segment(&mut self) -> Result<(), CoreError> {
        self.ensure_writer().await?;
        self.partitions.ensure_read()?;
        if let Some(guard) = &self.guard {
            guard.before_log().await?;
        }
        let segment_id = self.staged.next_wal_segment;
        let Some(seg) = self
            .wal
            .persist_pending(&self.store, DATA_PREFIX, segment_id)
            .await?
        else {
            return Ok(());
        };
        if self.manifests.has_successor(self.committed.seq).await? {
            return Err(self.lost_store_err());
        }
        self.staged.last_lsn = self.staged.last_lsn.max(seg.last_lsn);
        self.staged.wal_segments.push(seg);
        self.staged.next_wal_segment = segment_id.saturating_add(1);
        Ok(())
    }

    /// Checks everything that must hold before a mutation may start: no open bulk session, this
    /// engine may write, and the `MemWAL` is within its ceilings.
    pub(crate) async fn prepare_mutation(&mut self) -> Result<(), CoreError> {
        self.ensure_writable()?;
        self.ensure_no_bulk_session()?;
        if self.config.durable_wal {
            self.ensure_writer().await?;
        }
        self.relieve_backpressure().await
    }

    /// Folds the `MemWAL` into `.wtl` Super-Tiles if it exceeds its configured ceilings.
    pub(crate) async fn relieve_backpressure(&mut self) -> Result<(), CoreError> {
        if self.wal.estimated_bytes() <= self.config.max_wal_bytes
            && self.wal.max_shard_len() <= self.config.max_shard_entries
        {
            return Ok(());
        }
        let active: Vec<_> = self.wal.active_stripes().into_iter().collect();
        if active.is_empty() {
            self.flush().await?;
        } else {
            self.fold_log(&active).await?;
        }
        Ok(())
    }
}
