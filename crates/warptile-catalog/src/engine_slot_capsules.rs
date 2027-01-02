//! Capsules of callsets in profiles that store only tiles of the current ones.
//!
//! There a callset gets its capsule when it stops being the current one, or when it is stored beside
//! the current one. The engine does not look into it. The caller reads the facts of the slot
//! ([`WarptileEngine::facts_of_current`]), hands over a capsule with them in the same call that sets
//! the callset aside, and hands the facts back when the callset becomes the current one again. The
//! capsule and the change of the slot are one segment of the log.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::{CallsetId, CoreError, GlobalSubjectId};

use crate::blob_pack::{BlobPackDescriptor, CapsuleLocation};
use crate::engine::WarptileEngine;
use crate::engine_ops::ensure_active_callset;
use crate::engine_versions::UseReceipt;
use crate::facts::{SlotKind, WindowFact, derive_callset_facts};
use crate::kept_facts::facts_kept_by;
use crate::manifest::CallsetDescriptor;
use crate::memwal::{CATALOG_WINDOW, WalRecord, WalShardKey};
use crate::model::{CallsetSubmission, IngestReceipt};

/// A stored callset got a capsule.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CapsuleAttachment {
    /// Callset.
    pub callset_id: CallsetId,
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Where the capsule is.
    pub location: CapsuleLocation,
    /// Its bytes while the pack is open, see
    /// [`crate::memwal::CallsetRegistration::unsealed_capsule`].
    #[serde(default)]
    pub unsealed_capsule: Option<Vec<u8>>,
}

impl WalRecord {
    /// Where the capsule of the record is, with its bytes if the record has them.
    pub(crate) fn capsule_mut(&mut self) -> Option<(&mut CapsuleLocation, &mut Option<Vec<u8>>)> {
        match self {
            Self::RegisterCallset(r) => Some((r.location.as_mut()?, &mut r.unsealed_capsule)),
            Self::AttachCapsule(a) => Some((&mut a.location, &mut a.unsealed_capsule)),
            _ => None,
        }
    }
}

/// Fails if `facts` are not those of the slot of `desc`.
pub(crate) fn ensure_facts_of(
    desc: &CallsetDescriptor,
    facts: &BTreeSet<WindowFact>,
) -> Result<(), CoreError> {
    let slot = (desc.subject, desc.modality, SlotKind::of(desc.partition));
    let fits = |(_, fact): &WindowFact| (fact.subject(), fact.modality(), fact.slot()) == slot;
    if facts.first().is_none_or(fits) {
        return Ok(());
    }
    Err(CoreError::Storage(format!(
        "the genotypes are not those of callset {}",
        desc.callset_id.0
    )))
}

impl WarptileEngine {
    /// The facts that the store keeps of the current callset of a slot.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset, [`CoreError::Storage`] for one that is
    /// not current, [`CoreError::CryptoShredded`] for an erased subject, and `.wtl` errors.
    pub fn facts_of_current(&self, callset: CallsetId) -> Result<BTreeSet<WindowFact>, CoreError> {
        Ok(self.facts_of_several(&[callset])?.pop().unwrap_or_default())
    }

    /// [`Self::facts_of_current`] of each of the `callsets`, which takes little longer than for one.
    ///
    /// # Errors
    /// Returns the errors of [`Self::facts_of_current`].
    pub fn facts_of_several(
        &self,
        callsets: &[CallsetId],
    ) -> Result<Vec<BTreeSet<WindowFact>>, CoreError> {
        let mut slots: BTreeMap<_, Vec<_>> = BTreeMap::new();
        for (place, callset) in callsets.iter().enumerate() {
            let desc = self.stored_callset(*callset)?;
            ensure_active_callset(&desc)?;
            let slot = (desc.subject, desc.modality, SlotKind::of(desc.partition));
            let of_stripe = slots.entry(desc.subject.stripe_id()?).or_default();
            of_stripe.push((place, slot));
        }
        let mut found = Vec::with_capacity(callsets.len());
        for (stripe, slots) in slots {
            let (places, slots): (Vec<usize>, Vec<_>) = slots.into_iter().unzip();
            for (place, facts) in places
                .into_iter()
                .zip(self.collect_facts_of_slots(stripe, &slots, None)?)
            {
                found.push((place, facts_kept_by(self.storage_profile(), facts)?));
            }
        }
        found.sort_unstable_by_key(|(place, _)| *place);
        Ok(found.into_iter().map(|(_, facts)| facts).collect())
    }

    /// The facts that the store would keep of `submission` as the current callset of its slot.
    ///
    /// # Errors
    /// Returns validation and encoding errors.
    pub fn facts_of_submission(
        &self,
        submission: &CallsetSubmission,
    ) -> Result<BTreeSet<WindowFact>, CoreError> {
        let facts = derive_callset_facts(submission, self.staged.policy.min_dp)?;
        facts_kept_by(self.storage_profile(), facts)
    }

    /// Like [`Self::use_callset`] for a callset whose capsule holds `facts`. If the current callset of
    /// the slot has no capsule, `aside` must be one with its facts.
    ///
    /// # Errors
    /// Returns the errors of [`Self::use_callset`], and [`CoreError::Storage`] if the genotypes of the
    /// current callset would be lost. On error nothing is changed.
    pub async fn use_callset_facts(
        &mut self,
        callset: CallsetId,
        facts: &BTreeSet<WindowFact>,
        aside: Option<&[u8]>,
    ) -> Result<UseReceipt, CoreError> {
        self.prepare_mutation().await?;
        let desc = self.usable_callset(callset)?;
        ensure_facts_of(&desc, facts)?;
        self.ensure_alone(&desc)?;
        self.use_facts(desc, facts, aside).await
    }

    /// Like [`Self::replace_callset`]. An old callset without a capsule gets `aside`, see
    /// [`Self::use_callset_facts`]. The new one must then come without a capsule.
    ///
    /// # Errors
    /// Returns the errors of [`Self::replace_callset`].
    pub async fn replace_with_capsule(
        &mut self,
        old_callset: CallsetId,
        new_submission: CallsetSubmission,
        aside: Option<Vec<u8>>,
    ) -> Result<IngestReceipt, CoreError> {
        self.prepare_mutation().await?;
        let old = self.check_replacement(old_callset, &new_submission)?;
        self.ensure_alone(&old)?;
        let facts = derive_callset_facts(&new_submission, self.staged.policy.min_dp)?;
        self.replace_by_facts(old, &new_submission, &facts, aside)
            .await
    }

    /// Fails unless `old` can stop being the current callset without losing its genotypes: it needs a
    /// capsule, or `aside`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if it has neither.
    pub(crate) fn check_aside(
        old: &CallsetDescriptor,
        aside: Option<&[u8]>,
    ) -> Result<(), CoreError> {
        if old.location.is_some() || aside.is_some() {
            return Ok(());
        }
        Err(CoreError::Storage(format!(
            "callset {} cannot be set aside: its genotypes are stored only as the current ones",
            old.callset_id.0
        )))
    }

    /// Stores `raw` as the capsule of `desc`. If that fills the pack, a sealed copy is uploaded and
    /// its descriptor returned, which counts once the log is durable.
    pub(crate) async fn attach_capsule(
        &mut self,
        desc: &mut CallsetDescriptor,
        raw: &[u8],
    ) -> Result<Option<BlobPackDescriptor>, CoreError> {
        let id = desc.callset_id;
        let (location, sealed, unsealed_capsule) =
            self.append_or_skip_capsule(id, desc.subject, raw).await?;
        let location =
            location.ok_or_else(|| CoreError::Codec(format!("callset {}: no capsule", id.0)))?;
        desc.location = Some(location);
        let shard = WalShardKey {
            window: CATALOG_WINDOW,
            stripe: desc.subject.stripe_id()?,
        };
        let attached = CapsuleAttachment {
            callset_id: id,
            subject: desc.subject,
            location,
            unsealed_capsule,
        };
        self.wal.append(shard, WalRecord::AttachCapsule(attached));
        self.log_sealed_pack(shard, sealed.as_ref());
        Ok(sealed)
    }

    /// Gives `desc` the capsule `aside` unless it has one. Its genotypes must not be lost when it is
    /// no longer the current callset.
    pub(crate) async fn secure_capsule(
        &mut self,
        desc: &mut CallsetDescriptor,
        aside: Option<&[u8]>,
    ) -> Result<Option<BlobPackDescriptor>, CoreError> {
        Self::check_aside(desc, aside)?;
        match aside {
            Some(raw) if desc.location.is_none() => self.attach_capsule(desc, raw).await,
            _ => Ok(None),
        }
    }

    pub(crate) fn log_sealed_pack(
        &mut self,
        shard: WalShardKey,
        sealed: Option<&BlobPackDescriptor>,
    ) {
        if let Some(desc) = sealed {
            self.wal.append(shard, WalRecord::SealPack(desc.clone()));
            self.partitions
                .insert_pack(desc.clone(), &mut self.dirty_partitions);
        }
    }

    /// Ends the open pack once the log says that it is sealed.
    pub(crate) fn commit_sealed_pack(&mut self, sealed: BlobPackDescriptor) {
        let pack_id = sealed.pack_id;
        self.packs.commit_staged_seal(sealed);
        self.wal.clear_sealed_capsule_journals(pack_id);
    }
}
