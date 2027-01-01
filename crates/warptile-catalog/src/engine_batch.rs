//! Changing the current callsets of several slots at once.
//!
//! One change goes to the log. Many, or one with very many facts, would fill the log up to its
//! ceiling several times, and each time the stripe is compacted. Such a batch is applied during a
//! single compaction instead and committed together with its tiles, without any log record: after a
//! crash either all slots of the batch have their new callset or none has.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use warptile_core::{CallsetId, CoreError, PartitionKind, SexKaryotype, SubjectStripeId};

use crate::deletion_vectors::StripeMvccVector;
use crate::engine::WarptileEngine;
use crate::engine_bulk::seal_capsules_parallel;
use crate::engine_commit::BulkRegistration;
use crate::engine_ops::ensure_active_callset;
use crate::engine_slot_capsules::ensure_facts_of;
use crate::facts::{SlotKind, WindowFact, derive_callset_facts};
use crate::facts_clear::united_callsets;
use crate::frame::len_u64;
use crate::manifest::{CallsetDescriptor, INGEST_RULES_VERSION};
use crate::memwal::ENTRY_BASE_BYTES;
use crate::model::{CallsetStatus, CallsetSubmission};
use crate::slot_swaps::{CallsetFacts, SlotKey, SlotSwaps};

/// Default of [`crate::EngineConfig::many_changes`].
pub const DEFAULT_MANY_CHANGES: usize = 8;

/// A callset that is to become the current one of its slot, with its facts.
#[derive(Debug)]
pub struct PlannedChange {
    /// Without records and blocks, which the facts replace.
    header: CallsetSubmission,
    /// What the callset does to the current one.
    kind: ChangeKind,
    facts: CallsetFacts,
    /// Capsule for the current callset, if it has none.
    aside: Option<Vec<u8>>,
    /// Callsets that stay current in the same slot. Their facts are among `facts`.
    beside: BTreeSet<CallsetId>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ChangeKind {
    /// It is stored already, and the current one is kept.
    Use,
    /// It is new and replaces this one.
    Replace(CallsetId),
    /// It is the current one, and ends with this status. Others in the slot stay.
    Retire(CallsetStatus),
}

/// What a [`PlannedChange`] did.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ChangeReceipt {
    /// Callset that is current now, or that was retired.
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
        let aside = self.aside.as_ref().map_or(0, Vec::len);
        self.facts.bytes().saturating_add(aside)
    }

    /// The stored callset whose slot changes: the one that is replaced, retired or to be used.
    #[must_use]
    pub const fn stored_callset(&self) -> CallsetId {
        match self.kind {
            ChangeKind::Replace(old) => old,
            ChangeKind::Use | ChangeKind::Retire(_) => self.header.callset_id,
        }
    }

    const fn slot(&self) -> SlotKey {
        let of = &self.header;
        (of.subject, of.modality, SlotKind::of(of.partition))
    }
}

/// Slot, new current callset, what it does, and the capsule for the one before.
type PlannedHeader = (SlotKey, CallsetSubmission, ChangeKind, Option<Vec<u8>>);

/// Everything about a batch that is known before its tiles are written.
struct Exchange {
    registration: BulkRegistration,
    vectors: BTreeMap<SubjectStripeId, StripeMvccVector>,
    receipts: BTreeMap<SlotKey, ChangeReceipt>,
    /// Slots in the order of the changes.
    order: Vec<SlotKey>,
}

/// A submission that says only which callset it is.
fn header_of(desc: &CallsetDescriptor) -> CallsetSubmission {
    let (subject, partition) = (desc.subject, desc.partition);
    let mut header = CallsetSubmission::new(desc.callset_id, subject, desc.modality, partition);
    header.header_template_sha256 = desc.header_template_sha256;
    header.domain = desc.domain;
    header
}

fn retired_alone(callset: CallsetId) -> CoreError {
    CoreError::Storage(format!(
        "no other callset is current in the slot of callset {}",
        callset.0
    ))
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

    /// Like [`Self::plan_use`] for a callset whose capsule holds `facts`, see
    /// [`Self::use_callset_facts`].
    ///
    /// # Errors
    /// Returns the errors of [`Self::use_callset_facts`] for a callset that cannot become current.
    pub fn plan_use_facts(
        &self,
        callset: CallsetId,
        facts: BTreeSet<WindowFact>,
        aside: Option<Vec<u8>>,
    ) -> Result<PlannedChange, CoreError> {
        let desc = self.usable_callset(callset)?;
        ensure_facts_of(&desc, &facts)?;
        if let Some(old) = self.current_beside(&desc) {
            Self::check_aside(&old, aside.as_deref())?;
        }
        Ok(PlannedChange {
            header: header_of(&desc),
            kind: ChangeKind::Use,
            facts: CallsetFacts::new(facts)?,
            aside,
            beside: BTreeSet::new(),
        })
    }

    /// Prepares to delete the current callset `callset`, or to set it aside if `keep`, while others
    /// in its slot stay current; see [`Self::with_beside`]. Without others use
    /// [`Self::delete_callset`] or [`Self::set_aside_callset`].
    ///
    /// # Errors
    /// Returns the errors of these functions for a callset that they refuse.
    pub fn plan_retire(&self, callset: CallsetId, keep: bool) -> Result<PlannedChange, CoreError> {
        let desc = self.stored_callset(callset)?;
        ensure_active_callset(&desc)?;
        let status = if keep {
            Self::check_aside(&desc, None)?;
            CallsetStatus::Kept
        } else {
            CallsetStatus::Deleted
        };
        Ok(PlannedChange {
            header: header_of(&desc),
            kind: ChangeKind::Retire(status),
            facts: CallsetFacts::default(),
            aside: None,
            beside: BTreeSet::new(),
        })
    }

    /// Adds to `change` the content of the current callsets that share the slot,
    /// [`Self::callsets_beside`], as [`Self::use_callset`] takes it. All facts of the slot are then
    /// exchanged for those of the callsets that are current afterwards, so none has to be told apart.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] for another callset than these, and the errors of an ingest.
    pub fn with_beside(
        &self,
        mut change: PlannedChange,
        contents: &[CallsetSubmission],
    ) -> Result<PlannedChange, CoreError> {
        let desc = self.stored_callset(change.stored_callset())?;
        let mut facts = change.facts.unpack();
        for content in contents {
            let own = derive_callset_facts(content, self.staged.policy.min_dp)?;
            ensure_facts_of(&desc, &own)?;
            facts = united_callsets(&facts, own);
            change.beside.insert(content.callset_id);
        }
        self.ensure_beside(&desc, &change.beside)?;
        change.facts = CallsetFacts::new(facts)?;
        Ok(change)
    }

    /// Prepares to replace the callset `old` by `new`, as [`Self::replace_with_capsule`] does.
    ///
    /// # Errors
    /// Returns the errors of [`Self::replace_with_capsule`] for callsets that do not fit.
    pub fn plan_replacement(
        &self,
        old: CallsetId,
        new: CallsetSubmission,
        aside: Option<Vec<u8>>,
    ) -> Result<PlannedChange, CoreError> {
        self.check_replacement(old, &new)?;
        let mut change = self.plan(new, ChangeKind::Replace(old))?;
        change.aside = aside;
        Ok(change)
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
            aside: None,
            beside: BTreeSet::new(),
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
        let mut shared = false;
        for change in &changes {
            let desc = self.stored_callset(change.stored_callset())?;
            self.ensure_beside(&desc, &change.beside)?;
            shared |= !change.beside.is_empty();
        }
        // The log counts a fact that two callsets share twice or once, so only an exchange of all
        // facts of the slot is exact.
        if shared || self.exceeds_log(&changes)? {
            return self.exchange(changes).await;
        }
        let mut receipts = Vec::with_capacity(changes.len());
        for change in changes {
            self.prepare_mutation().await?;
            let callset_id = change.header.callset_id;
            receipts.push(match change.kind {
                ChangeKind::Use => {
                    let desc = self.check_use(&change.header)?;
                    let facts = change.facts.unpack();
                    let done = self.use_facts(desc, &facts, change.aside.as_deref());
                    let done = done.await?;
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
                    let done = self.replace_by_facts(desc, &change.header, &facts, change.aside);
                    let done = done.await?;
                    ChangeReceipt {
                        callset_id,
                        former: Some(old),
                        added_events: done.added_events,
                        retracted_events: done.retracted_events,
                    }
                }
                ChangeKind::Retire(_) => return Err(retired_alone(callset_id)),
            });
        }
        Ok(receipts)
    }

    /// Whether `changes` would make the log exceed its ceiling, or take longer by way of the log.
    fn exceeds_log(&self, changes: &[PlannedChange]) -> Result<bool, CoreError> {
        let mut facts = 0_u64;
        for change in changes {
            facts = facts.saturating_add(len_u64(change.facts.len(), "fact count")?);
        }
        // The facts that go are about as many as those that come.
        let records = facts.saturating_mul(2).saturating_mul(ENTRY_BASE_BYTES);
        let bytes = self.wal.estimated_bytes().saturating_add(records);
        Ok(changes.len() >= self.config.many_changes || bytes > self.config.max_wal_bytes)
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
            headers.push((slot, change.header, change.kind, change.aside));
        }
        let mut exchange = self.plan_exchange(headers).await?;

        let lsn = self.wal.last_lsn();
        let mut staged = Vec::with_capacity(swaps.len());
        for (stripe, swaps) in swaps {
            let Some(vector) = exchange.vectors.get(&stripe) else {
                continue;
            };
            let swaps = Some(Arc::new(swaps));
            let (tiles, _, swapped) = self
                .rewrite_compacted(vector, true, lsn, (swaps, None))
                .await?;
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

    async fn plan_exchange(&self, headers: Vec<PlannedHeader>) -> Result<Exchange, CoreError> {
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
        // Capsules for callsets that had none, with their place among the changed ones.
        let mut asides = Vec::new();
        for (slot, header, kind, aside) in headers {
            let id = header.callset_id;
            let former = match kind {
                ChangeKind::Use => {
                    let mut desc = self.check_use(&header)?;
                    let former = self.current_beside(&desc);
                    if let Some(old) = &former {
                        Self::check_aside(old, aside.as_deref())?;
                    }
                    desc.status = CallsetStatus::Active;
                    out.registration.changed.push(desc);
                    former.map(|old| (old, CallsetStatus::Kept))
                }
                ChangeKind::Replace(old) => {
                    let old = self.check_replacement(old, &header)?;
                    Some((old, CallsetStatus::Replaced { by: id }))
                }
                ChangeKind::Retire(status) => {
                    let desc = self.stored_callset(id)?;
                    ensure_active_callset(&desc)?;
                    if self.beside(&desc).is_empty() {
                        return Err(retired_alone(id));
                    }
                    Some((desc, status))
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
                if let Some(aside) = aside.filter(|_| old.location.is_none()) {
                    asides.push((out.registration.changed.len(), aside));
                }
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
            if matches!(kind, ChangeKind::Replace(_)) {
                new.push(header);
            }
        }
        self.store_capsules(&mut out.registration, new, asides)
            .await?;
        Ok(out)
    }

    /// Uploads the capsules of `new` callsets, and `asides` for changed ones, in packs of their own
    /// copy of the open pack. Registers the new callsets and where the capsules are.
    async fn store_capsules(
        &self,
        out: &mut BulkRegistration,
        mut new: Vec<CallsetSubmission>,
        asides: Vec<(usize, Vec<u8>)>,
    ) -> Result<(), CoreError> {
        let mut ids = BTreeSet::new();
        if let Some(twice) = new.iter().find(|n| !ids.insert(n.callset_id)) {
            return Err(CoreError::Storage(format!(
                "duplicate callset {} in one batch",
                twice.callset_id.0
            )));
        }
        let tiles_only = self.storage_profile().is_locus_only();
        let mut raw = Vec::with_capacity(new.len().saturating_add(asides.len()));
        for n in &mut new {
            let bytes = std::mem::take(&mut n.capsule_bytes);
            if !(tiles_only && bytes.is_empty()) {
                raw.push((n.callset_id, n.subject, bytes));
            }
        }
        for (place, aside) in asides {
            if let Some(old) = out.changed.get(place) {
                raw.push((old.callset_id, old.subject, aside));
            }
        }
        let mut locations = BTreeMap::new();
        if !raw.is_empty() {
            let ids: Vec<CallsetId> = raw.iter().map(|(id, ..)| *id).collect();
            let items = seal_capsules_parallel(self.cryptor.as_ref(), raw)?;
            let mut packs = self.packs.clone();
            let (stored, sealed) = packs.append_capsules_batch(items).await?;
            locations.extend(ids.into_iter().zip(stored));
            out.sealed_packs = sealed;
            out.sealed_packs.extend(packs.flush_open_pack().await?);
        }
        for old in &mut out.changed {
            old.location = old.location.or_else(|| locations.remove(&old.callset_id));
        }
        let callsets = new.iter().map(|n| CallsetDescriptor {
            callset_id: n.callset_id,
            subject: n.subject,
            modality: n.modality,
            partition: n.partition,
            location: locations.remove(&n.callset_id),
            status: CallsetStatus::Active,
            header_template_sha256: n.header_template_sha256,
            ingest_rules: INGEST_RULES_VERSION,
            domain: n.domain,
        });
        out.callsets = callsets.collect();
        Ok(())
    }
}
