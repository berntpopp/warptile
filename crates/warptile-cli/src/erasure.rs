//! Erasure of alleles and samples from the metadata files after a callset or subject was removed.
//!
//! The engine commits the removal first and the metadata files follow. What has to be erased is
//! written to `pending_erasure.bin` before that commit and removed at the very end, so that a crash
//! in between is finished by the next command that writes to the store, whichever it is.

use std::collections::BTreeSet;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use tracing::warn;
use warptile_catalog::{CallsetStatus, StoreUri, WarptileEngine};
use warptile_core::{AlleleUid, CallsetId, ContigId, CoreError, GlobalSubjectId, crash_point};
use warptile_io::CohortVariantSite;

use crate::args::StoreAccessArgs;
use crate::cmd_write::refresh_summaries;
use crate::coverage_layer::Coverage;
use crate::listed_alleles::{alleles_named_by, still_named};
use crate::named_sites::named_for_certain;
use crate::shared_state::publish;
use crate::store_lock::{LockProbe, META_DIR, atomic_write_bytes, probe_write_lock, sync_dir};
use crate::store_meta::StoreMeta;
use crate::store_prune::{carried_by_subjects, prune_named_uncarried, split_by_an};

#[path = "erasure_wire.rs"]
mod wire;

pub(crate) const FILE: &str = "pending_erasure.bin";
const MAGIC: [u8; 8] = *b"WPER\x01\x00\x00\x00";
/// Record with one of the fields that concern several stored callsets, which older releases would
/// not finish correctly.
const MAGIC_VERSIONS: [u8; 8] = *b"WPER\x02\x00\x00\x00";
/// Like [`MAGIC_VERSIONS`], with [`Switch::former`].
const MAGIC_FORMER: [u8; 8] = *b"WPER\x03\x00\x00\x00";
/// Like [`MAGIC_FORMER`], with [`PendingErasure::named`].
const MAGIC_NAMED: [u8; 8] = *b"WPER\x04\x00\x00\x00";

/// What to erase from the metadata files once the engine has committed.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct PendingErasure {
    /// Subject to be shredded.
    pub shred: Option<GlobalSubjectId>,
    /// Subjects that lose a callset.
    pub subjects: BTreeSet<GlobalSubjectId>,
    /// Listed alleles that only these subjects carry.
    pub alleles: BTreeSet<AlleleUid>,
    /// Sites at which these subjects call `*`.
    pub stars: BTreeSet<(ContigId, u32)>,
    /// The callset that replaces the one of the only subject.
    pub replacement: Option<Replacement>,
    /// Callsets that become the current ones, or the current one is set aside.
    pub switch: Option<Switch>,
    /// Callset that was set aside and is to be erased.
    pub purge: Option<CallsetId>,
    /// Alleles of erased callsets that had been set aside, which the site index may not list.
    pub sites: Vec<CohortVariantSite>,
    /// Uncarried (`0/0`) listed alleles named by deleted active callsets, dropped when `AN == 0`
    /// or no remaining active callset names them.
    pub named: BTreeSet<AlleleUid>,
}

/// What a change of current callsets does to the site index: it lists what the files of the current
/// callsets have. Site lists and annotations stay, because no genotype is erased.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Switch {
    /// Callsets that become current. Empty if one is only set aside.
    pub targets: BTreeSet<CallsetId>,
    /// Alleles in the files of the targets, which stay listed even without a carrier.
    pub wanted: BTreeSet<AlleleUid>,
    /// Alleles that the store did not list before.
    pub added: BTreeSet<AlleleUid>,
    /// Callsets that stop being current, in a store without `.warp` capsules. The planned alleles are
    /// then all that leave the index with them, see [`crate::named_sites`].
    pub former: BTreeSet<CallsetId>,
}

/// What a replacement changes in the metadata files, so that the sample name and the listed alleles
/// always belong to the genotypes that the engine has committed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Replacement {
    /// New callset. The engine knows it only if the replacement was committed.
    pub callset: CallsetId,
    /// Subject of both callsets.
    pub subject: GlobalSubjectId,
    /// Sample name of the new callset.
    pub sample_name: String,
    /// Whether the subject had another name before.
    pub renames: bool,
    /// Alleles that the store did not list before, to be erased if the engine did not commit.
    pub added: BTreeSet<AlleleUid>,
}

impl PendingErasure {
    /// Plans the erasure of what only `subjects` carry. Call this before changing the engine. An
    /// allele that nobody carried before is not part of it.
    ///
    /// # Errors
    /// Returns tile storage or decoding errors.
    pub fn plan(
        engine: &WarptileEngine,
        meta: &StoreMeta,
        subjects: BTreeSet<GlobalSubjectId>,
        shred: Option<GlobalSubjectId>,
        stars: BTreeSet<(ContigId, u32)>,
    ) -> Result<Self, CoreError> {
        let going = carried_by_subjects(engine, &subjects)?;
        let alleles: BTreeSet<AlleleUid> = meta.listed_among(&going)?.into_iter().collect();
        Ok(Self {
            shred,
            subjects,
            alleles,
            stars,
            replacement: None,
            switch: None,
            purge: None,
            sites: Vec::new(),
            named: BTreeSet::new(),
        })
    }

    /// Adds the listed alleles that the files of the current callsets `former` name, which are to be
    /// set aside, so that those without a carrier are not left in the site index.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub async fn add_named_by(
        &mut self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        former: &[CallsetId],
    ) -> Result<(), CoreError> {
        let active_former: BTreeSet<CallsetId> = former
            .iter()
            .copied()
            .filter(|id| {
                engine
                    .callset(*id)
                    .is_some_and(|c| c.status == CallsetStatus::Active)
            })
            .collect();
        if u64::try_from(active_former.len()).ok()
            == Some(engine.partitions().counts().active_callsets)
        {
            // Then every listed allele is examined, see `Switch::settle_index`.
            return Ok(());
        }
        let named = alleles_named_by(engine, meta, former.iter().copied()).await?;
        self.alleles.extend(meta.listed_among(&named)?);
        Ok(())
    }

    /// Adds uncarried (`0/0`) listed alleles named by active callsets being deleted, so deleted
    /// `0/0` sites become candidates for removal without dropping sites still named by others.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub async fn add_named_by_deleted(
        &mut self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        deleted: &[CallsetId],
    ) -> Result<(), CoreError> {
        let active_deleted: BTreeSet<CallsetId> = deleted
            .iter()
            .copied()
            .filter(|id| {
                engine
                    .callset(*id)
                    .is_some_and(|c| c.status == CallsetStatus::Active)
            })
            .collect();
        if u64::try_from(active_deleted.len()).ok()
            == Some(engine.partitions().counts().active_callsets)
        {
            // Every active callset is being deleted; `prune_alleles` drops all listed sites.
            return Ok(());
        }
        let named = alleles_named_by(engine, meta, active_deleted).await?;
        for uid in meta.listed_among(&named)? {
            if !self.alleles.contains(&uid) {
                self.named.insert(uid);
            }
        }
        Ok(())
    }

    /// Leaves out the alleles that another current file than that of the callset `purged` names.
    async fn keep_named_by_others(
        &mut self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        purged: CallsetId,
    ) -> Result<(), CoreError> {
        let same_file = meta.import_log().callsets_of_same_source(purged)?;
        let alleles = self.sites.iter().map(|s| s.allele_uid).collect();
        let listed = meta.listed_among(&alleles)?.into_iter().collect();
        let named = if engine.storage_profile().is_locus_only() {
            named_for_certain(engine, meta, &listed, &same_file).await?
        } else {
            still_named(engine, meta, &listed, &same_file).await?.0
        };
        self.sites.retain(|s| !named.contains(&s.allele_uid));
        Ok(())
    }

    /// Writes the record durably under `state_root`.
    ///
    /// # Errors
    /// Returns encoding or write errors.
    pub fn save(&self, state_root: &Path) -> Result<(), CoreError> {
        atomic_write_bytes(&file(state_root), &self.encode()?)
    }

    /// Reads the record of an unfinished erasure, if there is one.
    ///
    /// # Errors
    /// Returns read or decoding errors.
    pub fn load(state_root: &Path) -> Result<Option<Self>, CoreError> {
        let path = file(state_root);
        match fs::read(&path) {
            Ok(bytes) => Self::decode(&bytes).map(Some),
            Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
            Err(e) => Err(CoreError::Storage(format!("read {}: {e}", path.display()))),
        }
    }

    /// Erases the planned alleles, `*` sites and sample names from the metadata files, then the
    /// record itself. Returns the number of alleles erased. Safe to repeat after a crash.
    ///
    /// # Errors
    /// Returns query, read, or write errors; the record then stays for the next writer.
    pub async fn finish(
        mut self,
        access: &StoreAccessArgs,
        engine: &mut WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<usize, CoreError> {
        let renamed = self.replacement.iter().map(|new| new.subject);
        let concerned = self.subjects.iter().copied().chain(renamed);
        meta.samples.load_subjects(concerned.map(|s| s.0))?;
        // The genotypes of a replaced callset stay in its capsule, if there is one.
        let tiles_only = engine.storage_profile().is_locus_only();
        let keeps_old = self.replacement.as_ref().is_some_and(|new| {
            let by = CallsetStatus::Replaced { by: new.callset };
            let persons = self.subjects.iter().copied().chain([new.subject]);
            let stored = persons.flat_map(|person| engine.callsets_for_subject(person));
            let mut stored = stored.filter_map(|id| engine.callset(id));
            !tiles_only || stored.any(|c| c.status == by && c.location.is_some())
        });
        if let Some(new) = self.replacement.as_ref() {
            if engine.callset(new.callset).is_some() {
                let karyotype = engine.subject_karyotype(new.subject)?;
                let fallback = format!("S{}", new.subject.0);
                let name = if new.sample_name.is_empty() {
                    fallback.as_str()
                } else {
                    new.sample_name.as_str()
                };
                meta.samples.set_replacing(new.subject.0, name, karyotype)?;
            } else {
                self.alleles.extend(new.added.iter().copied());
            }
        }
        engine.partitions().callsets.ensure_read()?;
        let removed_alleles = if let Some(switch) = self.switch.as_ref() {
            self.alleles.extend(switch.added.iter().copied());
            if tiles_only {
                switch.settle_planned(engine, meta, &self.alleles)?
            } else {
                switch.settle_index(engine, meta, &self.alleles).await?
            }
        } else if keeps_old {
            meta.unlist_uncarried(engine, &self.alleles)?
        } else {
            if let Some(purged) = self.purge.filter(|_| self.shred.is_none()) {
                self.keep_named_by_others(engine, meta, purged).await?;
            }
            if !self.named.is_empty() && engine.partitions().counts().active_callsets > 0 {
                let dropped = prune_named_uncarried(engine, meta, &self.named).await?;
                self.alleles.extend(dropped);
            }
            engine.partitions().callsets.ensure_read()?;
            let gone = meta.prune_alleles(engine, &self.alleles, self.sites.clone());
            let gone = gone.await?;
            // Without capsules only the tiles would still name them, for others without a call.
            let mut found = tiles_only && Box::pin(engine.forget_alleles(&gone)).await?;
            if self.shred.is_some() || self.purge.is_some() {
                if engine.stage_annotation_removal(&gone)? {
                    engine.flush().await?;
                    found = true;
                }
                let before = engine.summary_keys();
                Box::pin(refresh_summaries(engine, meta)).await;
                // Tiles, tables and summaries were replaced, but are still in their objects. After a
                // crash the repeated removal in `complete` deletes them.
                if found || !before.is_subset(&engine.summary_keys()) {
                    Box::pin(engine.erase_history()).await?;
                }
            }
            gone
        };
        self.alleles.extend(removed_alleles.iter().copied());
        let erased = removed_alleles.len();
        meta.retain_stored_samples(engine, &self.subjects);
        engine.partitions().callsets.ensure_read()?;
        let mut coverage = Coverage::open(&meta.coverage_dir())?;
        coverage.retain(|subject| !meta.samples.was_removed(subject.0))?;
        crate::dosage_import::erase(engine, meta)?;
        let keyring = crate::store_lock::open_keyring_for_read(access)?;
        let keep = |subject: GlobalSubjectId| !meta.samples.was_removed(subject.0);
        crate::cmd_tr::erase_subjects(meta, &keep, keyring.as_deref())?;
        crate::cmd_meth::erase_subjects(meta, &keep, keyring.as_deref())?;
        let sv_cryptor = keyring
            .as_deref()
            .map(|k| k as &dyn warptile_core::EnvelopeCryptor);
        crate::selection::erase_sv_metrics(engine, meta, sv_cryptor)?;
        meta.import_log().erase(engine, meta, self.purge)?;
        let lists = meta.site_lists();
        lists.erase_stars(engine, self.stars.clone()).await?;
        lists.remove_unused(engine)?;
        meta.name_lists().remove_unused(engine)?;
        if self.shred.is_some() || self.purge.is_some() {
            meta.ensure_headers_loaded()?;
            let kept = &engine.current_snapshot().header_templates;
            meta.headers.retain(|sha| kept.contains_key(sha));
        }
        // Persist the updated `PendingErasure` (with merged `self.alleles` including any `0/0` /
        // `named` / `gone` alleles discovered above) BEFORE `meta.save()` so a crash between
        // `meta.save()` and `reconcile_after_erasure_if_unified` still reconciles them in WALP.
        if engine.has_catalog_metadata() && !self.alleles.is_empty() {
            self.save(&access.local_state_root()?)?;
        }
        meta.save()?;
        crate::store_meta_catalog::reconcile_after_erasure_if_unified(engine, meta, &self.alleles)
            .await?;
        if self.shred.is_some() {
            remove_crash_leftovers(access)?;
        }
        publish(access, self.shred.is_some()).await?;
        clear(&access.local_state_root()?)?;
        Ok(erased)
    }
}

impl Switch {
    /// Drops those of the alleles `going` from the site index, planned before the change, that no
    /// current callset has. After an interruption some persons may still have their former callset,
    /// whose names then stay until the command is repeated.
    fn settle_planned(
        &self,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        going: &BTreeSet<AlleleUid>,
    ) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let is_current = |id: &CallsetId| {
            let callset = engine.callset(*id);
            callset.is_some_and(|c| c.status == CallsetStatus::Active)
        };
        let any_done = self.targets.iter().any(is_current);
        let done = !self.former.iter().any(is_current) && self.targets.iter().all(is_current);
        let mut leaving = BTreeSet::new();
        if done {
            leaving.extend(going.difference(&self.wanted));
        }
        if !any_done {
            leaving.extend(&self.added);
        }
        meta.unlist_uncarried(engine, &leaving)
    }

    /// Drops the alleles from the site index that no current callset has. `carried` are those that
    /// had carriers among the changed subjects before.
    async fn settle_index(
        &self,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
        carried: &BTreeSet<AlleleUid>,
    ) -> Result<BTreeSet<AlleleUid>, CoreError> {
        let done = self.targets.iter().all(|id| {
            engine
                .callset(*id)
                .is_some_and(|c| c.status == CallsetStatus::Active)
        });
        // If no other callset is current, everything else that is listed came from earlier ones.
        let only = done
            && u64::try_from(self.targets.len()).ok()
                == Some(engine.partitions().counts().active_callsets);
        let mut examined = if only {
            meta.every_listed()?
        } else {
            carried.union(&self.added).copied().collect()
        };
        if done {
            examined.retain(|uid| !self.wanted.contains(uid));
        }
        if only {
            return meta.unlist_uncarried(engine, &examined);
        }
        let listed = meta.listed_among(&examined)?;
        let live = engine.alleles_with_live_calls(&listed, None)?;
        let uncarried: BTreeSet<AlleleUid> = listed
            .into_iter()
            .filter(|uid| !live.contains(uid))
            .collect();
        let except = if done {
            self.targets.clone()
        } else {
            BTreeSet::new()
        };
        let (named, complete) = still_named(engine, meta, &uncarried, &except).await?;
        let unconfirmed: BTreeSet<AlleleUid> = uncarried
            .into_iter()
            .filter(|uid| !named.contains(uid))
            .collect();
        let leaving = if complete {
            unconfirmed
        } else {
            // Not all files could be inspected (> MAX_FILES): unconditionally drop candidates
            // with AC == 0 && AN == 0, keeping only AN > 0 candidates an uninspected file may name.
            let (an_zero, with_an) = split_by_an(engine, &unconfirmed)?;
            if !with_an.is_empty() {
                warn!(
                    "some of {} sites without a carrier stay listed, because not all files were examined",
                    with_an.len()
                );
            }
            an_zero
        };
        meta.unlist_uncarried(engine, &leaving)
    }
}

fn file(state_root: &Path) -> PathBuf {
    state_root.join(META_DIR).join(FILE)
}

/// Removes the record. Call this without [`PendingErasure::finish`] only if the engine changed
/// nothing.
///
/// # Errors
/// Returns removal errors.
pub fn clear(state_root: &Path) -> Result<(), CoreError> {
    let path = file(state_root);
    crash_point();
    match fs::remove_file(&path) {
        Ok(()) => sync_dir(&state_root.join(META_DIR)),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => Err(CoreError::Storage(format!(
            "remove {}: {e}",
            path.display()
        ))),
    }
}

/// Finishes the erasure that a crashed command left behind. The caller holds the write lock;
/// `engine` is open for writing and `meta` is loaded.
///
/// # Errors
/// Returns shred, read, or write errors.
pub async fn complete(
    pending: PendingErasure,
    access: &StoreAccessArgs,
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    warn!("an earlier change of callsets was interrupted; finishing it first");
    if let Some(subject) = pending.shred {
        engine.stage_annotation_removal(&pending.alleles)?;
        crate::store_meta_catalog::remove_erased_alleles_if_unified(
            engine,
            meta,
            &pending.alleles,
        )?;
        engine.shred_and_scrub_subject_detailed(subject).await?;
    }
    // Opening the store may have replayed a removal from the log that no manifest has yet. Readers do
    // not replay it, so commit it before its alleles disappear from the metadata files.
    engine.flush().await?;
    if let Some(callset) = pending.purge {
        engine.purge_callset(callset).await?;
    }
    pending.finish(access, engine, meta).await?;
    Ok(())
}

/// Refuses to read a store whose metadata files still name data of an erased subject, or may give a
/// sample another name than its genotypes have. Call this after opening `engine`: a snapshot from
/// before the change is complete in itself while the command making it is still running.
///
/// # Errors
/// Returns [`CoreError::Storage`] if such a change is unfinished.
pub fn ensure_none_pending(state_root: &Path, engine: &WarptileEngine) -> Result<(), CoreError> {
    let Some(pending) = PendingErasure::load(state_root)? else {
        return Ok(());
    };
    let renamed = pending.replacement.filter(|new| new.renames);
    let (committed, change) = if let Some(subject) = pending.shred {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        (shredded.contains(&subject), "the erasure of a subject")
    } else if let Some(new) = renamed {
        let known = engine.callset(new.callset).is_some();
        (known, "the replacement of a renamed sample")
    } else {
        return Ok(());
    };
    match (probe_write_lock(state_root), committed) {
        (LockProbe::Active | LockProbe::CannotProbe, false) => Ok(()),
        (LockProbe::Active, true) => Err(CoreError::Storage(format!(
            "{change} is running on this store right now; try again when that command has finished"
        ))),
        (LockProbe::Free, _) if PendingErasure::load(state_root)?.is_none() => Ok(()),
        (LockProbe::Free | LockProbe::CannotProbe, _) => Err(CoreError::Storage(format!(
            "{change} was interrupted and the store may still name the old data; run \
             `warptile compact` on this store to finish it, then repeat this command"
        ))),
    }
}

/// Deletes the partly written files of crashed writers, which may hold data of the erased subject.
/// No writer is active: the caller holds the write lock and the engine has claimed the store.
fn remove_crash_leftovers(access: &StoreAccessArgs) -> Result<(), CoreError> {
    let mut dirs = vec![access.local_state_root()?.join(META_DIR)];
    if let StoreUri::Local(store) = StoreUri::parse(&access.store)? {
        dirs.extend(["data", "catalog"].map(|name| store.join(name)));
    }
    while let Some(dir) = dirs.pop() {
        let failed =
            |e: &std::io::Error| CoreError::Storage(format!("clean up {}: {e}", dir.display()));
        let entries = match fs::read_dir(&dir) {
            Err(e) if e.kind() == ErrorKind::NotFound => continue,
            entries => entries.map_err(|e| failed(&e))?,
        };
        let mut removed = false;
        for entry in entries {
            let entry = entry.map_err(|e| failed(&e))?;
            if entry.file_type().map_err(|e| failed(&e))?.is_dir() {
                dirs.push(entry.path());
            } else if entry.file_name().to_str().is_some_and(is_partial_file) {
                match fs::remove_file(entry.path()) {
                    Ok(()) => removed = true,
                    Err(e) if e.kind() == ErrorKind::NotFound => {}
                    Err(e) => return Err(failed(&e)),
                }
            }
        }
        if removed {
            sync_dir(&dir)?;
        }
    }
    Ok(())
}

/// Names given by `tempfile` (`.tmp` and six characters) and by `object_store` (`<name>#<number>`)
/// to files that are renamed when complete.
pub(crate) fn is_partial_file(name: &str) -> bool {
    let staged = name.rsplit_once('#').is_some_and(|(_, suffix)| {
        !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit())
    });
    staged || (name.len() == 10 && name.starts_with(".tmp"))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "erasure_tests.rs"]
mod tests;
