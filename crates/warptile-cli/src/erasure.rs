//! Erasure of alleles and samples from the metadata files after a callset or subject was removed.
//!
//! The engine commits the removal first and the metadata files follow. What has to be erased is
//! written to `pending_erasure.bin` before that commit and removed at the very end, so that a crash
//! in between is finished by the next command that writes to the store, whichever it is.

use std::collections::{BTreeSet, HashSet};
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use tracing::warn;
use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_catalog::{StoreUri, WarptileEngine};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, ConsequenceSet, ContigId, CoreError, GlobalSubjectId, WindowId, crash_point,
};

use crate::args::StoreAccessArgs;
use crate::store_lock::{META_DIR, atomic_write_bytes, sync_dir, try_acquire_write_lock};
use crate::store_meta::StoreMeta;

const FILE: &str = "pending_erasure.bin";
const MAGIC: [u8; 8] = *b"WPER\x01\x00\x00\x00";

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
        for &subject in &subjects {
            let carried = meta.listed_among(&engine.alleles_carried_by(subject)?);
            // `finish` checks again who carries an allele, so listing too many is harmless. What two
            // of the subjects share must be listed.
            let others = if subjects.len() == 1 {
                engine.alleles_with_live_calls(&carried, Some(subject))?
            } else {
                HashSet::new()
            };
            alleles.extend(carried.into_iter().filter(|uid| !others.contains(uid)));
        }
        Ok(Self {
            shred,
            subjects,
            alleles,
            stars,
        })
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
        for uid in &self.alleles {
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
    pub fn finish(
        self,
        access: &StoreAccessArgs,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<usize, CoreError> {
        let alleles: HashSet<AlleleUid> = self.alleles.into_iter().collect();
        let erased = meta.prune_alleles(engine, &alleles)?;
        let subjects: Vec<GlobalSubjectId> = self.subjects.into_iter().collect();
        meta.retain_active_samples(engine, &subjects);
        let lists = meta.site_lists();
        lists.erase_stars(engine, self.stars)?;
        lists.remove_unused(engine)?;
        meta.save()?;
        if self.shred.is_some() {
            remove_crash_leftovers(access)?;
        }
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
        encode_frame(MAGIC, w.as_slice())
    }

    fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut r = WireCursor::new(decode_frame(MAGIC, bytes)?);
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
        Ok(out)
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
    warn!("an earlier delete or replace was interrupted; finishing it first");
    if let Some(subject) = pending.shred {
        pending.stage_annotation_removal(engine)?;
        engine.shred_and_scrub_subject_detailed(subject).await?;
    }
    // Opening the store may have replayed a removal from the log that no manifest has yet. Readers do
    // not replay it, so commit it before its alleles disappear from the metadata files.
    engine.flush().await?;
    pending.finish(access, engine, meta)?;
    Ok(())
}

/// Refuses to read a store whose metadata files still name data of an erased subject. Call this
/// after opening `engine`: a snapshot from before the erasure is complete in itself while the
/// erasing command is still running.
///
/// # Errors
/// Returns [`CoreError::Storage`] if an erasure is unfinished.
pub fn ensure_none_pending(state_root: &Path, engine: &WarptileEngine) -> Result<(), CoreError> {
    let Some(subject) = PendingErasure::load(state_root)?.and_then(|p| p.shred) else {
        return Ok(());
    };
    let committed = engine
        .staged_snapshot()
        .shredded_subjects
        .contains(&subject);
    let running = matches!(try_acquire_write_lock(state_root), Ok(None));
    match (running, committed) {
        (true, false) => Ok(()),
        (true, true) => Err(CoreError::Storage(
            "a subject is being erased from this store right now; try again when that command has \
             finished"
                .to_owned(),
        )),
        (false, _) if PendingErasure::load(state_root)?.is_none() => Ok(()),
        (false, _) => Err(CoreError::Storage(
            "the erasure of a subject was interrupted and the store may still name its data; run \
             `warptile compact` on this store to finish it, then repeat this command"
                .to_owned(),
        )),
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
fn is_partial_file(name: &str) -> bool {
    let staged = name.rsplit_once('#').is_some_and(|(_, suffix)| {
        !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit())
    });
    staged || (name.len() == 10 && name.starts_with(".tmp"))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn records_survive_a_round_trip_and_damage_is_noticed() {
        let mut bytes = [7_u8; AlleleUid::WIRE_LEN];
        bytes[0] = 1;
        let record = PendingErasure {
            shred: Some(GlobalSubjectId(9)),
            subjects: [GlobalSubjectId(9), GlobalSubjectId(1 << 40)].into(),
            alleles: [AlleleUid::from_bytes(bytes).unwrap()].into(),
            stars: [(ContigId(3), 77)].into(),
        };
        let dir = tempfile::tempdir().unwrap();
        assert_eq!(PendingErasure::load(dir.path()).unwrap(), None);
        record.save(dir.path()).unwrap();
        assert_eq!(PendingErasure::load(dir.path()).unwrap(), Some(record));

        let mut raw = fs::read(file(dir.path())).unwrap();
        *raw.last_mut().unwrap() ^= 1;
        fs::write(file(dir.path()), raw).unwrap();
        assert!(PendingErasure::load(dir.path()).is_err());
        clear(dir.path()).unwrap();
        clear(dir.path()).unwrap();
        assert_eq!(PendingErasure::load(dir.path()).unwrap(), None);
    }

    #[test]
    fn partial_files_are_recognized() {
        for name in [".tmpAb3dE9", "seg_1.wal#1", "v00001#12"] {
            assert!(is_partial_file(name), "{name}");
        }
        for name in ["alleles.wmeta", ".write.lock", ".tmp", "a#b", "a#"] {
            assert!(!is_partial_file(name), "{name}");
        }
    }
}
