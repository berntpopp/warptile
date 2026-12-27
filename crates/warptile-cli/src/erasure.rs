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
use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_catalog::{CallsetStatus, StoreUri, WarptileEngine};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, CallsetId, ConsequenceSet, ContigId, CoreError, GlobalSubjectId, WindowId,
    crash_point,
};
use warptile_io::CohortVariantSite;

use crate::args::StoreAccessArgs;
use crate::coverage_layer::Coverage;
use crate::listed_alleles::{alleles_named_by, still_named};
use crate::named_sites::named_for_certain;
use crate::shared_state::publish;
use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir, try_acquire_write_lock};
use crate::store_meta::StoreMeta;
use crate::store_meta_bin::{decode_alleles_wmeta, encode_alleles_wmeta};

pub(crate) const FILE: &str = "pending_erasure.bin";
const MAGIC: [u8; 8] = *b"WPER\x01\x00\x00\x00";
/// Record with one of the fields that concern several stored callsets, which older releases would
/// not finish correctly.
const MAGIC_VERSIONS: [u8; 8] = *b"WPER\x02\x00\x00\x00";
/// Like [`MAGIC_VERSIONS`], with [`Switch::former`].
const MAGIC_FORMER: [u8; 8] = *b"WPER\x03\x00\x00\x00";
/// Subjects up to which each one's alleles are looked up.
const FEW_SUBJECTS: usize = 4;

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
        let mut alleles = BTreeSet::new();
        let few = subjects.len() <= FEW_SUBJECTS;
        if !few {
            // One pass over all tiles instead of one per subject.
            let listed: Vec<AlleleUid> = meta.every_listed()?.into_iter().collect();
            alleles.extend(engine.alleles_with_live_calls(&listed, None)?);
        }
        for &subject in subjects.iter().filter(|_| few) {
            // `finish` checks again who carries an allele, so listing too many is harmless. What two
            // of the subjects share must be listed.
            let going = if subjects.len() == 1 {
                engine.alleles_carried_only_by(subject)?
            } else {
                engine.alleles_carried_by(subject)?
            };
            alleles.extend(meta.listed_among(&going)?);
        }
        Ok(Self {
            shred,
            subjects,
            alleles,
            stars,
            replacement: None,
            switch: None,
            purge: None,
            sites: Vec::new(),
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
        let mut current = engine
            .callsets()
            .filter(|(_, c)| c.status == CallsetStatus::Active);
        if current.all(|(id, _)| former.contains(&id)) {
            // Then every listed allele is examined, see `Switch::settle_index`.
            return Ok(());
        }
        let named = alleles_named_by(engine, meta, former.iter().copied()).await?;
        self.alleles.extend(meta.listed_among(&named)?);
        Ok(())
    }

    /// Leaves out the alleles that another current file than that of the callset `purged` names.
    async fn keep_named_by_others(
        &mut self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        purged: CallsetId,
    ) -> Result<(), CoreError> {
        let imports = meta.import_log().by_callset()?;
        let file = |id: CallsetId| imports.get(&id).and_then(|i| i.sha256.as_ref());
        let same = |id: &CallsetId| file(*id).is_some() && file(*id) == file(purged);
        let same_file = imports.keys().copied().filter(same).collect();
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

    /// Removes the annotations of the alleles from the catalog, with the next commit.
    ///
    /// # Errors
    /// Returns annotation storage or decoding errors.
    pub fn stage_annotation_removal(&self, engine: &mut WarptileEngine) -> Result<(), CoreError> {
        let sites = self.sites.iter().map(|s| &s.allele_uid);
        for uid in self.alleles.iter().chain(sites) {
            let Some((contig, pos, _)) = warptile_catalog::allele_linear_locus(uid) else {
                continue;
            };
            let window = WindowId::from_linear_pos(contig, pos).0;
            let annotated = engine
                .load_window_annotation_table(window)?
                .is_some_and(|table| table.row_id(uid).is_some());
            if annotated {
                engine.set_allele_consequence_in_window(window, *uid, ConsequenceSet::EMPTY);
            }
        }
        Ok(())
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
        if let Some(new) = self.replacement.take() {
            if engine.callset(new.callset).is_some() {
                let karyotype = engine.subject_karyotype(new.subject);
                meta.register_sample(new.subject.0, &new.sample_name, karyotype);
            } else {
                self.alleles.extend(new.added);
            }
        }
        engine.partitions().callsets.ensure_read()?;
        let erased = if let Some(switch) = self.switch.take() {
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
            engine.partitions().callsets.ensure_read()?;
            let gone = meta.prune_alleles(engine, &self.alleles, self.sites);
            let gone = gone.await?;
            // Without capsules only the tiles would still name them, for others without a call.
            if tiles_only && Box::pin(engine.forget_alleles(&gone)).await? && self.shred.is_some() {
                Box::pin(engine.erase_history()).await?;
            }
            gone.len()
        };
        meta.retain_stored_samples(engine, &self.subjects);
        engine.partitions().callsets.ensure_read()?;
        let mut coverage = Coverage::open(&meta.coverage_dir())?;
        coverage.retain(|subject| !meta.samples.was_removed(subject.0))?;
        meta.import_log().erase(engine, meta, self.purge)?;
        let lists = meta.site_lists();
        lists.erase_stars(engine, self.stars).await?;
        lists.remove_unused(engine)?;
        meta.name_lists().remove_unused(engine)?;
        meta.save()?;
        if self.shred.is_some() {
            remove_crash_leftovers(access)?;
        }
        publish(access, self.shred.is_some()).await?;
        clear(&access.local_state_root()?)?;
        Ok(erased)
    }

    fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_u8(u8::from(self.shred.is_some()));
        w.write_u64(self.shred.map_or(0, |s| s.0));
        w.write_varint_u64(count(self.subjects.len())?);
        for subject in &self.subjects {
            w.write_u64(subject.0);
        }
        w.write_varint_u64(count(self.stars.len())?);
        for &(contig, pos) in &self.stars {
            w.write_u16(contig.0);
            w.write_u32(pos);
        }
        w.write_varint_u64(count(self.alleles.len())?);
        for uid in &self.alleles {
            w.write_raw(&uid.to_bytes());
        }
        w.write_u8(u8::from(self.replacement.is_some()));
        if let Some(new) = &self.replacement {
            w.write_u64(new.callset.0);
            w.write_u64(new.subject.0);
            w.write_u8(u8::from(new.renames));
            w.write_varint_u64(count(new.sample_name.len())?);
            w.write_raw(new.sample_name.as_bytes());
            w.write_varint_u64(count(new.added.len())?);
            for uid in &new.added {
                w.write_raw(&uid.to_bytes());
            }
        }
        if self.switch.is_none() && self.purge.is_none() && self.sites.is_empty() {
            return encode_frame(MAGIC, w.as_slice());
        }
        w.write_u8(u8::from(self.switch.is_some()));
        if let Some(switch) = &self.switch {
            w.write_varint_u64(count(switch.targets.len())?);
            for callset in &switch.targets {
                w.write_u64(callset.0);
            }
            for alleles in [&switch.wanted, &switch.added] {
                w.write_varint_u64(count(alleles.len())?);
                for uid in alleles {
                    w.write_raw(&uid.to_bytes());
                }
            }
        }
        w.write_u8(u8::from(self.purge.is_some()));
        w.write_u64(self.purge.map_or(0, |c| c.0));
        let former = self.switch.iter().flat_map(|s| &s.former);
        let former: Vec<&CallsetId> = former.collect();
        if !former.is_empty() {
            w.write_varint_u64(count(former.len())?);
            for callset in &former {
                w.write_u64(callset.0);
            }
        }
        let magic = if former.is_empty() {
            MAGIC_VERSIONS
        } else {
            MAGIC_FORMER
        };
        w.write_raw(&encode_alleles_wmeta(&self.sites)?);
        encode_frame(magic, w.as_slice())
    }

    fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_FORMER, bytes)?;
        let later = [MAGIC_VERSIONS, MAGIC_FORMER];
        let later = later.into_iter().find(|magic| bytes.starts_with(magic));
        let magic = later.unwrap_or(MAGIC);
        let mut r = WireCursor::new(decode_frame(magic, bytes)?);
        let shreds = r.read_u8()? != 0;
        let subject = GlobalSubjectId(r.read_u64()?);
        let mut out = Self {
            shred: shreds.then_some(subject),
            ..Self::default()
        };
        for _ in 0..r.read_varint_u64()? {
            out.subjects.insert(GlobalSubjectId(r.read_u64()?));
        }
        for _ in 0..r.read_varint_u64()? {
            out.stars.insert((ContigId(r.read_u16()?), r.read_u32()?));
        }
        for _ in 0..r.read_varint_u64()? {
            out.alleles.insert(AlleleUid::from_bytes(r.read_array()?)?);
        }
        if r.read_u8()? != 0 {
            let callset = CallsetId(r.read_u64()?);
            let subject = GlobalSubjectId(r.read_u64()?);
            let renames = r.read_u8()? != 0;
            let mut name = Vec::new();
            for _ in 0..r.read_varint_u64()? {
                name.push(r.read_u8()?);
            }
            let sample_name = String::from_utf8(name)
                .map_err(|e| CoreError::Codec(format!("pending sample name: {e}")))?;
            let mut added = BTreeSet::new();
            for _ in 0..r.read_varint_u64()? {
                added.insert(AlleleUid::from_bytes(r.read_array()?)?);
            }
            out.replacement = Some(Replacement {
                callset,
                subject,
                sample_name,
                renames,
                added,
            });
        }
        if later.is_some() {
            out.decode_versions(&mut r, later == Some(MAGIC_FORMER))?;
        }
        Ok(out)
    }

    fn decode_versions(
        &mut self,
        r: &mut WireCursor<'_>,
        has_former: bool,
    ) -> Result<(), CoreError> {
        if r.read_u8()? != 0 {
            let mut switch = Switch::default();
            for _ in 0..r.read_varint_u64()? {
                switch.targets.insert(CallsetId(r.read_u64()?));
            }
            for alleles in [&mut switch.wanted, &mut switch.added] {
                for _ in 0..r.read_varint_u64()? {
                    alleles.insert(AlleleUid::from_bytes(r.read_array()?)?);
                }
            }
            self.switch = Some(switch);
        }
        let purges = r.read_u8()? != 0;
        let callset = CallsetId(r.read_u64()?);
        self.purge = purges.then_some(callset);
        if has_former {
            for _ in 0..r.read_varint_u64()? {
                let callset = CallsetId(r.read_u64()?);
                if let Some(switch) = &mut self.switch {
                    switch.former.insert(callset);
                }
            }
        }
        self.sites = decode_alleles_wmeta(r.read_slice(r.remaining())?)?;
        Ok(())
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
    ) -> Result<usize, CoreError> {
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
    ) -> Result<usize, CoreError> {
        let current: BTreeSet<CallsetId> = engine
            .callsets()
            .filter(|(_, c)| c.status == CallsetStatus::Active)
            .map(|(id, _)| id)
            .collect();
        let done = self.targets.is_subset(&current);
        // If no other callset is current, everything else that is listed came from earlier ones.
        let only = done && current.is_subset(&self.targets);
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
        let uncarried = listed
            .into_iter()
            .filter(|uid| !live.contains(uid))
            .collect();
        let except = if done {
            self.targets.clone()
        } else {
            BTreeSet::new()
        };
        let (named, complete) = still_named(engine, meta, &uncarried, &except).await?;
        if !complete {
            warn!(
                "some of {} sites without a carrier stay listed, because not all files were examined",
                uncarried.len()
            );
            return Ok(0);
        }
        let leaving = uncarried.into_iter().filter(|uid| !named.contains(uid));
        meta.unlist_uncarried(engine, &leaving.collect())
    }
}

fn count(len: usize) -> Result<u64, CoreError> {
    u64::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "pending erasure count",
    })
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
        pending.stage_annotation_removal(engine)?;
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
    let running = matches!(try_acquire_write_lock(state_root), Ok(None));
    match (running, committed) {
        (true, false) => Ok(()),
        (true, true) => Err(CoreError::Storage(format!(
            "{change} is running on this store right now; try again when that command has finished"
        ))),
        (false, _) if PendingErasure::load(state_root)?.is_none() => Ok(()),
        (false, _) => Err(CoreError::Storage(format!(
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
                fs::remove_file(entry.path()).map_err(|e| failed(&e))?;
                removed = true;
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
