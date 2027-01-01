//! Several stored callsets for one slot `(subject, modality, partition)`, one of which is the
//! current one.
//!
//! Only the current callset ([`CallsetStatus::Active`]) has facts in the log and the tiles. Any other
//! is a capsule and a line in the catalog: it cannot change a count, and costs nothing when reading.
//! To make it the current one, its facts are derived from the content of its capsule by the function
//! that an ingest uses, and the log gets the difference to the facts that the slot has now.

use std::collections::BTreeSet;
use std::time::Duration;

use warptile_core::{CallsetId, CoreError, SubjectStripeId, crash_point};

use crate::compactor::CompactionOptions;
use crate::engine::WarptileEngine;
use crate::engine_ops::{SlotChange, encode_fact_changes, ensure_active_callset};
use crate::engine_shred::Redactions;
use crate::facts::{SlotKind, WindowFact, derive_callset_facts};
use crate::manifest::CallsetDescriptor;
use crate::memwal::{CATALOG_WINDOW, RetireReason, ShardedMemWal, WalRecord, WalShardKey};
use crate::model::{CallsetStatus, CallsetSubmission, IngestReceipt};

/// What [`WarptileEngine::use_callset`] changed.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct UseReceipt {
    /// Callset that was the current one before and is kept.
    pub set_aside: Option<CallsetId>,
    /// Facts that only the new current callset has.
    pub added_events: u64,
    /// Facts that only the slot before had.
    pub retracted_events: u64,
}

impl WarptileEngine {
    /// The current callset of the slot of `like`.
    pub(crate) fn current_beside(&self, like: &CallsetDescriptor) -> Option<CallsetDescriptor> {
        let ids = self.partitions.callsets_of(like.subject).into_iter();
        ids.filter_map(|id| self.partitions.callsets.get(&id))
            .find(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == like.modality
                    && c.partition == like.partition
                    && c.domain == like.domain
            })
    }

    pub(crate) fn stored_callset(
        &self,
        callset: CallsetId,
    ) -> Result<CallsetDescriptor, CoreError> {
        let desc = self.partitions.callsets.known(callset)?;
        self.ensure_not_shredded(desc.subject)?;
        Ok(desc)
    }

    /// Stores a callset with its capsule without making it the current one of its slot. It does not
    /// contribute to any query until [`Self::use_callset`]. In a store without `.warp` capsules its
    /// capsule must hold its facts, see [`Self::use_callset_facts`].
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a submission without a capsule, and
    /// otherwise the errors of [`Self::ingest_callset`]. On error nothing is changed.
    pub async fn keep_callset(
        &mut self,
        submission: &CallsetSubmission,
    ) -> Result<IngestReceipt, CoreError> {
        self.prepare_mutation().await?;
        self.ensure_not_shredded(submission.subject)?;
        self.ensure_fresh_callset_id(submission.callset_id)?;
        if submission.capsule_bytes.is_empty() {
            return Err(CoreError::Codec(format!(
                "callset {} cannot be kept beside the current one without a capsule",
                submission.callset_id.0
            )));
        }
        if !self.storage_profile().is_locus_only() {
            // Facts that could not be derived later must fail now.
            derive_callset_facts(submission, self.staged.policy.min_dp)?;
        }
        let change = SlotChange {
            kept: true,
            ..SlotChange::default()
        };
        self.register_atomically(submission, change).await
    }

    /// Makes a stored callset the current one of its slot. The one that was current is kept.
    ///
    /// `content` is the content of the callset's capsule, with hom-ref runs of a bulk load expanded
    /// to the lines they stand for. Its capsule bytes are ignored. The answers of the store are then
    /// those of a store into which this content was ingested.
    ///
    /// The change is one segment of the log: after a crash the slot has either callset.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset, [`CoreError::CryptoShredded`] for an
    /// erased subject, [`CoreError::Storage`] for a callset that is deleted, current already, has no
    /// capsule, or is another one than `content` describes. On error nothing is changed.
    pub async fn use_callset(
        &mut self,
        content: &CallsetSubmission,
    ) -> Result<UseReceipt, CoreError> {
        self.prepare_mutation().await?;
        let desc = self.check_use(content)?;
        let facts = derive_callset_facts(content, self.staged.policy.min_dp)?;
        self.use_facts(desc, &facts, None).await
    }

    /// Fails unless the stored callset that `content` describes can become the current one.
    pub(crate) fn check_use(
        &self,
        content: &CallsetSubmission,
    ) -> Result<CallsetDescriptor, CoreError> {
        let desc = self.usable_callset(content.callset_id)?;
        // A capsule does not say its domain, so `content.domain` is not compared; `desc` has it.
        if (content.subject, content.modality, content.partition)
            != (desc.subject, desc.modality, desc.partition)
        {
            return Err(CoreError::Storage(format!(
                "the capsule of callset {} belongs to another subject, modality or partition",
                desc.callset_id.0
            )));
        }
        Ok(desc)
    }

    /// The stored callset `id` if it can become the current one.
    pub(crate) fn usable_callset(&self, id: CallsetId) -> Result<CallsetDescriptor, CoreError> {
        let desc = self.stored_callset(id)?;
        if !desc.status.is_set_aside() || desc.location.is_none() {
            return Err(CoreError::Storage(format!(
                "callset {} cannot become the current one ({})",
                id.0,
                match desc.status {
                    CallsetStatus::Active => "it is already",
                    CallsetStatus::Deleted => "it was deleted",
                    _ => "its genotypes are not stored",
                }
            )));
        }
        self.ensure_no_active_sibling_domain(&desc, "switch")?;
        Ok(desc)
    }

    /// Makes `desc` with `new_facts` the current callset of its slot. The one that was current gets
    /// the capsule `aside` if it has none.
    pub(crate) async fn use_facts(
        &mut self,
        mut desc: CallsetDescriptor,
        new_facts: &BTreeSet<WindowFact>,
        aside: Option<&[u8]>,
    ) -> Result<UseReceipt, CoreError> {
        let id = desc.callset_id;
        let stripe = desc.subject.stripe_id()?;
        // Also finds what a callset left behind that was deleted or set aside.
        let slot = SlotKind::of(desc.partition);
        let old_facts = self.collect_slot_facts(stripe, desc.subject, desc.modality, slot)?;
        let (retracted, added) = encode_fact_changes(&old_facts, new_facts)?;

        let mut current = self.current_beside(&desc);
        let set_aside = current.as_ref().map(|c| c.callset_id);
        let before = current.iter().chain([&desc]).cloned().collect();
        let undo = self.slot_undo(stripe, None, before);
        let sealed = match &mut current {
            Some(old) => match self.secure_capsule(old, aside).await {
                Ok(sealed) => sealed,
                Err(e) => return self.settle(Err(e), undo).await,
            },
            None => None,
        };
        self.wal.append(
            WalShardKey {
                window: CATALOG_WINDOW,
                stripe,
            },
            WalRecord::UseCallset {
                callset_id: id,
                sets_aside: set_aside,
            },
        );
        if let Some(mut old) = current {
            old.status = CallsetStatus::Kept;
            self.partitions
                .upsert_callset(old, &mut self.dirty_partitions);
        }
        desc.status = CallsetStatus::Active;
        self.activate_subject_slot(stripe, desc.subject, desc.modality, desc.partition);
        self.partitions
            .upsert_callset(desc, &mut self.dirty_partitions);
        let result = async {
            let receipt = UseReceipt {
                set_aside,
                retracted_events: self.append_wal_records(stripe, retracted)?,
                added_events: self.append_wal_records(stripe, added)?,
            };
            if self.config.durable_wal {
                self.persist_wal().await?;
            }
            if let Some(sealed) = sealed {
                self.commit_sealed_pack(sealed);
            }
            Ok(receipt)
        }
        .await;
        self.settle(result, undo).await
    }

    /// Keeps the current callset of a slot without a successor. The slot then answers as if its
    /// subject had never been examined with that technology, so another one can decide.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset, [`CoreError::CryptoShredded`] for an
    /// erased subject, and [`CoreError::Storage`] for a callset that is not the current one or has no
    /// capsule. On error nothing is changed.
    pub async fn set_aside_callset(&mut self, callset: CallsetId) -> Result<(), CoreError> {
        self.set_aside_with_capsule(callset, None).await
    }

    /// Like [`Self::set_aside_callset`]. A callset without a capsule gets `capsule`, see
    /// [`Self::use_callset_facts`].
    ///
    /// # Errors
    /// Returns the errors of [`Self::set_aside_callset`].
    pub async fn set_aside_with_capsule(
        &mut self,
        callset: CallsetId,
        capsule: Option<&[u8]>,
    ) -> Result<(), CoreError> {
        self.prepare_mutation().await?;
        let mut desc = self.stored_callset(callset)?;
        ensure_active_callset(&desc)?;
        let undo = self.slot_undo(desc.subject.stripe_id()?, None, vec![desc.clone()]);
        let result = async {
            let sealed = self.secure_capsule(&mut desc, capsule).await?;
            self.retire_active(&desc, CallsetStatus::Kept, RetireReason::SetAside)?;
            if self.config.durable_wal {
                self.persist_wal().await?;
            }
            if let Some(sealed) = sealed {
                self.commit_sealed_pack(sealed);
            }
            Ok(())
        }
        .await;
        self.settle(result, undo).await
    }

    /// Deletes a callset that is stored but not current, and erases its capsule from every object of
    /// the store, together with what the log or a hidden slot still has of its facts. Snapshots older
    /// than this can no longer be loaded. Returns the number of deleted objects.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset, [`CoreError::CryptoShredded`] for an
    /// erased subject, [`CoreError::Storage`] for a callset that is current or deleted, and storage
    /// errors, after which the callset may still be stored; call this again.
    pub async fn purge_callset(&mut self, callset: CallsetId) -> Result<u64, CoreError> {
        self.ensure_no_bulk_session()?;
        let mut desc = self.stored_callset(callset)?;
        if desc.status == CallsetStatus::Deleted && desc.location.is_none() {
            // Repeats what may be missing after an error or a crash.
            self.ensure_writer().await?;
            return self.purge_unreferenced().await;
        }
        if !desc.status.is_set_aside() {
            return Err(CoreError::Storage(format!(
                "callset {} is not one that was set aside ({:?})",
                callset.0, desc.status
            )));
        }
        // Erasure deletes objects without a grace period, so no other writer may be active.
        self.ensure_writer().await?;
        let subject = desc.subject;
        let stripe = subject.stripe_id()?;
        let hides_facts = self.current_beside(&desc).is_none();
        let folds = self.vectors.contains_key(&stripe)
            && (hides_facts || !self.wal.view().windows_of_stripe(stripe).is_empty());
        let redactions = Redactions {
            callsets: vec![callset],
            packs: self.redact_packs(&[callset]).await?,
            // Folding makes the other records about the subject obsolete.
            segments: self
                .redact_segments(stripe, |record| {
                    registers(record, callset) || (folds && record.is_erased_by_shred(subject))
                })
                .await?,
            ..Redactions::default()
        };
        let before = desc.clone();
        desc.status = CallsetStatus::Deleted;
        self.partitions
            .upsert_callset(desc, &mut self.dirty_partitions);
        self.wal.forget_registration(stripe, callset);

        crash_point();
        self.redactions = Some(Box::new(redactions));
        let committed = if folds {
            let force = CompactionOptions { force: true };
            self.compact_stripe(stripe, force).await.map(|_| ())
        } else {
            self.flush().await.map(|_| ())
        };
        self.redactions = None;
        if let Err(e) = committed {
            // Otherwise the next commit of something else would mark the callset as deleted, but leave
            // its capsule in the store.
            self.partitions
                .upsert_callset(before, &mut self.dirty_partitions);
            return Err(e);
        }
        crash_point();
        self.purge_unreferenced().await
    }

    /// Deletes everything that the current manifest does not refer to, also parts of objects.
    pub(crate) async fn purge_unreferenced(&mut self) -> Result<u64, CoreError> {
        self.repack_every_gap().await?;
        let objects = self.collect_garbage(Duration::ZERO).await?;
        Ok(objects.saturating_add(self.purge_catalog_history().await?))
    }

    /// The callsets that are stored without contributing.
    #[must_use]
    pub fn callsets_set_aside(&self) -> BTreeSet<CallsetId> {
        let stored = self.partitions.callsets.iter();
        stored
            .filter(|(_, c)| c.status.is_set_aside() && c.location.is_some())
            .map(|(id, _)| id)
            .collect()
    }
}

fn registers(record: &WalRecord, callset: CallsetId) -> bool {
    match record {
        WalRecord::RegisterCallset(reg) => reg.callset_id == callset,
        WalRecord::AttachCapsule(attached) => attached.callset_id == callset,
        _ => false,
    }
}

impl ShardedMemWal {
    /// Drops the registration of a callset, which may hold its capsule.
    fn forget_registration(&mut self, stripe: SubjectStripeId, callset: CallsetId) {
        let key = WalShardKey {
            window: CATALOG_WINDOW,
            stripe,
        };
        if let Some(entries) = self.shards.get_mut(&key) {
            entries.retain(|e| !registers(&e.record, callset));
            if entries.is_empty() {
                self.shards.remove(&key);
            }
            self.recompute_indexes();
        }
    }
}
