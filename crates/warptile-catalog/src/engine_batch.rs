//! Changing the current callsets of several slots at once.
//!
//! One change goes to the log. Many, or one with very many facts, would fill the log up to its
//! ceiling several times, and each time the stripe is compacted. Such a batch is applied during a
//! single compaction instead and committed together with its tiles, without any log record: after a
//! crash either all slots of the batch have their new callset or none has.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use warptile_core::{CallsetId, CoreError, PartitionKind, SexKaryotype, SubjectStripeId};

use crate::blob_pack::BlobPackDescriptor;
use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_bulk::seal_capsules_parallel;
use crate::engine_commit::BulkRegistration;
use crate::facts::{SlotKind, derive_callset_facts};
use crate::frame::len_u64;
use crate::manifest::{CallsetDescriptor, INGEST_RULES_VERSION};
use crate::memwal::ENTRY_BASE_BYTES;
use crate::model::{CallsetStatus, CallsetSubmission};
use crate::slot_swaps::{CallsetFacts, SlotKey, SlotSwaps};

/// Default of [`crate::EngineConfig::many_changes`].
pub const DEFAULT_MANY_CHANGES: usize = 8;

/// Size of the log records of a change below which the log is always fast.
const MANY_RECORD_BYTES: u64 = 8 << 20;

/// A callset that is to become the current one of its slot, with its facts.
#[derive(Debug)]
pub struct PlannedChange {
    /// Without records and blocks, which the facts replace.
    header: CallsetSubmission,
    /// What the callset does to the current one.
    kind: ChangeKind,
    facts: CallsetFacts,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ChangeKind {
    /// It is stored already, and the current one is kept.
    Use,
    /// It is new and replaces this one.
    Replace(CallsetId),
}

/// What a [`PlannedChange`] did.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ChangeReceipt {
    /// Callset that is current now.
    pub callset_id: CallsetId,
    /// Callset that was the current one before.
    pub former: Option<CallsetId>,
    /// Facts that only the new current callset has.
    pub added_events: u64,
    /// Facts that only the slot before had.
    pub retracted_events: u64,
}

impl PlannedChange {
    /// Memory that the change takes until it is applied.
    #[must_use]
    pub fn bytes(&self) -> usize {
        self.facts.bytes()
    }

    const fn slot(&self) -> SlotKey {
        let of = &self.header;
        (of.subject, of.modality, SlotKind::of(of.partition))
    }
}

/// Everything about a batch that is known before its tiles are written.
struct Exchange {
    registration: BulkRegistration,
    vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    receipts: BTreeMap<SlotKey, ChangeReceipt>,
    /// Slots in the order of the changes.
    order: Vec<SlotKey>,
}

impl WarptileEngine {
    /// Prepares to make a stored callset the current one of its slot, as
    /// [`Self::use_callset`] does, whose documentation describes `content`.
    ///
    /// # Errors
    /// Returns the errors of [`Self::use_callset`] for a callset that cannot become current.
    pub fn plan_use(&self, content: CallsetSubmission) -> Result<PlannedChange, CoreError> {
        self.check_use(&content)?;
        self.plan(content, ChangeKind::Use)
    }

    /// Prepares to replace the callset `old` by `new`, as [`Self::replace_callset`] does.
    ///
    /// # Errors
    /// Returns the errors of [`Self::replace_callset`] for callsets that do not fit.
    pub fn plan_replacement(
        &self,
        old: CallsetId,
        new: CallsetSubmission,
    ) -> Result<PlannedChange, CoreError> {
        self.check_replacement(old, &new)?;
        self.plan(new, ChangeKind::Replace(old))
    }

    fn plan(
        &self,
        mut content: CallsetSubmission,
        kind: ChangeKind,
    ) -> Result<PlannedChange, CoreError> {
        let facts = derive_callset_facts(&content, self.staged.policy.min_dp)?;
        content.records = Vec::new();
        content.ref_blocks = Vec::new();
        content.spanning_deletions = Vec::new();
        content.witnesses = Vec::new();
        Ok(PlannedChange {
            header: content,
            kind,
            facts: CallsetFacts::new(facts)?,
        })
    }

    /// Applies `changes`, of which no two may concern the same slot. The answers of the store are
    /// then those of a store into which only the new current callsets were ingested.
    ///
    /// Every slot changes atomically. After a crash some of the changes may be missing; the others
    /// can be recognized by the status of their callsets.
    ///
    /// # Errors
    /// Returns the errors of [`Self::use_callset`] and [`Self::replace_callset`]. Changes before the
    /// one that failed may have been applied.
    pub async fn change_callsets(
        &mut self,
        changes: Vec<PlannedChange>,
    ) -> Result<Vec<ChangeReceipt>, CoreError> {
        self.ensure_no_bulk_session()?;
        if self.exceeds_log(&changes)? {
            return self.exchange(changes).await;
        }
        let mut receipts = Vec::with_capacity(changes.len());
        for change in changes {
            self.prepare_mutation().await?;
            let callset_id = change.header.callset_id;
            receipts.push(match change.kind {
                ChangeKind::Use => {
                    let desc = self.check_use(&change.header)?;
                    let done = self.use_facts(desc, &change.facts.unpack()).await?;
                    ChangeReceipt {
                        callset_id,
                        former: done.set_aside,
                        added_events: done.added_events,
                        retracted_events: done.retracted_events,
                    }
                }
                ChangeKind::Replace(old) => {
                    let desc = self.check_replacement(old, &change.header)?;
                    let facts = change.facts.unpack();
                    let done = self.replace_by_facts(desc, &change.header, &facts);
                    let done = done.await?;
                    ChangeReceipt {
                        callset_id,
                        former: Some(old),
                        added_events: done.added_events,
                        retracted_events: done.retracted_events,
                    }
                }
            });
        }
        Ok(receipts)
    }

    /// Whether `changes` would make the log exceed its ceiling, or take longer by way of the log.
    fn exceeds_log(&self, changes: &[PlannedChange]) -> Result<bool, CoreError> {
        let mut facts = 0_u64;
        let mut stripes = BTreeSet::new();
        for change in changes {
            facts = facts.saturating_add(len_u64(change.facts.len(), "fact count")?);
            stripes.insert(change.header.subject.stripe_id()?);
        }
        // The facts that go are about as many as those that come.
        let records = facts.saturating_mul(2).saturating_mul(ENTRY_BASE_BYTES);
        if changes.len() >= self.config.many_changes
            || self.wal.estimated_bytes().saturating_add(records) > self.config.max_wal_bytes
        {
            return Ok(true);
        }
        // Few persons with many facts: rewriting their tiles is less work than writing the records
        // and reading them again until the next compaction.
        let tiles = self.partitions.super_tiles.values();
        let tiles = tiles.flat_map(|tile| tile.stripes.values());
        let tiles = tiles.filter(|tile| stripes.contains(&tile.stripe));
        let tiles = tiles.fold(0_u64, |sum, tile| sum.saturating_add(tile.byte_len));
        Ok(records >= MANY_RECORD_BYTES && records > tiles)
    }

    /// Applies `changes` in one compaction and one commit. On error nothing is changed.
    async fn exchange(
        &mut self,
        changes: Vec<PlannedChange>,
    ) -> Result<Vec<ChangeReceipt>, CoreError> {
        if self.config.durable_wal {
            self.ensure_writer().await?;
        }
        let mut swaps: BTreeMap<SubjectStripeId, SlotSwaps> = BTreeMap::new();
        let mut headers = Vec::with_capacity(changes.len());
        for change in changes {
            let slot = change.slot();
            let of_stripe = swaps.entry(slot.0.stripe_id()?).or_default();
            of_stripe.add(slot, change.facts)?;
            headers.push((slot, change.header, change.kind));
        }
        let mut exchange = self.plan_exchange(headers).await?;

        let lsn = self.wal.last_lsn();
        let mut staged = Vec::with_capacity(swaps.len());
        for (stripe, swaps) in swaps {
            let Some(vector) = exchange.vectors.get(&stripe) else {
                continue;
            };
            let swaps = Some(Arc::new(swaps));
            let (tiles, _, swapped) = self.rewrite_compacted(vector, true, lsn, swaps).await?;
            staged.push(tiles);
            for count in swapped {
                if let Some(receipt) = exchange.receipts.get_mut(&count.slot) {
                    receipt.added_events = receipt.added_events.saturating_add(count.added);
                    receipt.retracted_events =
                        receipt.retracted_events.saturating_add(count.retracted);
                }
            }
        }
        self.flush_with_compactions(&staged, Some(&exchange.registration))
            .await?;
        let receipts = exchange.order.iter();
        Ok(receipts
            .filter_map(|slot| exchange.receipts.get(slot).copied())
            .collect())
    }

    async fn plan_exchange(
        &self,
        headers: Vec<(SlotKey, CallsetSubmission, ChangeKind)>,
    ) -> Result<Exchange, CoreError> {
        let mut out = Exchange {
            registration: BulkRegistration {
                sealed_packs: Vec::new(),
                callsets: Vec::new(),
                changed: Vec::new(),
                karyotype: SexKaryotype::Unknown,
            },
            vectors: BTreeMap::new(),
            receipts: BTreeMap::new(),
            order: Vec::with_capacity(headers.len()),
        };
        let mut new = Vec::new();
        for (slot, header, kind) in headers {
            let id = header.callset_id;
            let former = match kind {
                ChangeKind::Use => {
                    let mut desc = self.check_use(&header)?;
                    let former = self.current_beside(&desc);
                    desc.status = CallsetStatus::Active;
                    out.registration.changed.push(desc);
                    former.map(|old| (old, CallsetStatus::Kept))
                }
                ChangeKind::Replace(old) => {
                    let old = self.check_replacement(old, &header)?;
                    Some((old, CallsetStatus::Replaced { by: id }))
                }
            };
            let receipt = ChangeReceipt {
                callset_id: id,
                former: former.as_ref().map(|(old, _)| old.callset_id),
                added_events: 0,
                retracted_events: 0,
            };
            out.receipts.insert(slot, receipt);
            out.order.push(slot);
            if let Some((mut old, status)) = former {
                old.status = status;
                out.registration.changed.push(old);
            }
            let stripe = header.subject.stripe_id()?;
            let vector = out.vectors.entry(stripe).or_insert_with(|| {
                let known = self.vectors.get(&stripe).cloned();
                known.unwrap_or_else(|| StripeMvccVector::new(stripe))
            });
            let local = header.subject.local_id();
            vector.untombstone(local);
            match header.partition {
                PartitionKind::GermlineDiploid => vector.activate(local, header.modality),
                PartitionKind::SomaticDisjoint => {
                    vector.register_subject(local);
                }
            }
            if kind != ChangeKind::Use {
                new.push(header);
            }
        }
        (out.registration.callsets, out.registration.sealed_packs) = self.store_new(new).await?;
        Ok(out)
    }

    /// Uploads the capsules of new callsets in packs of their own copy of the open pack, and
    /// describes the callsets.
    async fn store_new(
        &self,
        mut new: Vec<CallsetSubmission>,
    ) -> Result<(Vec<CallsetDescriptor>, Vec<BlobPackDescriptor>), CoreError> {
        let mut ids = BTreeSet::new();
        if let Some(twice) = new.iter().find(|n| !ids.insert(n.callset_id)) {
            return Err(CoreError::Storage(format!(
                "duplicate callset {} in one batch",
                twice.callset_id.0
            )));
        }
        let has_capsules = !self.storage_profile().is_locus_only()
            || new.iter().any(|n| !n.capsule_bytes.is_empty());
        let mut locations = Vec::new();
        let mut sealed = Vec::new();
        if has_capsules && !new.is_empty() {
            let raw = new.iter_mut();
            let raw = raw.map(|n| {
                let bytes = std::mem::take(&mut n.capsule_bytes);
                (n.callset_id, n.subject, bytes)
            });
            let items = seal_capsules_parallel(self.cryptor.as_ref(), raw.collect())?;
            let mut packs = self.packs.clone();
            (locations, sealed) = packs.append_capsules_batch(items).await?;
            sealed.extend(packs.flush_open_pack().await?);
        }
        let mut locations = locations.into_iter();
        let callsets = new.iter().map(|n| CallsetDescriptor {
            callset_id: n.callset_id,
            subject: n.subject,
            modality: n.modality,
            partition: n.partition,
            location: locations.next(),
            status: CallsetStatus::Active,
            header_template_sha256: n.header_template_sha256,
            ingest_rules: INGEST_RULES_VERSION,
        });
        Ok((callsets.collect(), sealed))
    }
}
