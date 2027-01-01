//! Which file each callset was read from: name, SHA-256, date and an optional label.
//!
//! The records are kept beside the sample names in `callsets.wmeta` and not in the catalog, because
//! file names and labels can hold the name of a person: the metadata files are rewritten when a
//! subject is erased, whereas the catalog also has a log and older snapshots. A record is written
//! before the catalog commits its callsets. If that never happens, readers do not see the record and
//! the next writer drops it.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};
use std::thread::JoinHandle;
use std::time::SystemTime;

use serde::{Deserialize, Serialize};
use warptile_catalog::frame::{decode_json_frame, encode_json_frame};
use warptile_catalog::{CallsetDescriptor, CallsetRange, CallsetStatus, WarptileEngine};
use warptile_core::{CallsetId, CoreError, GlobalSubjectId};
use warptile_io::{DEFAULT_MAX_SPANNING_DEL_BP, VcfIngestOptions};

use crate::cmd_annotate::sha256_of;
use crate::run_record::{name_of, timestamp};
use crate::store_lock::atomic_write_bytes;
use crate::store_meta::StoreMeta;

pub(crate) const FILE: &str = "callsets.wmeta";
const MAGIC: [u8; 8] = *b"WCSI\x01\x00\x00\x00";
/// Longest label in characters.
const MAX_LABEL: usize = 200;

/// What is known about the import of a callset.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ImportRecord {
    /// Name of the input file without its directory.
    pub file: String,
    /// `None` for input that is not a regular file.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sha256: Option<String>,
    /// [`warptile_io::ReferenceGenome::index_digest`] of `--reference`, with which the same file can give other
    /// alleles.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference: Option<String>,
    /// `--max-spanning-del-bp` if it was not the default, for the next `replace`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_spanning_del_bp: Option<u32>,
    /// Time of the import in UTC.
    pub imported: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub label: Option<String>,
}

impl ImportRecord {
    /// Tells whether two callsets come from the same content, read in the same way.
    pub fn source(&self) -> Option<String> {
        let sha256 = self.sha256.as_ref()?;
        Some(match &self.reference {
            Some(reference) => format!("{sha256}, aligned to {reference}"),
            None => sha256.clone(),
        })
    }
}

/// One import and the callsets it made.
#[derive(Debug, Serialize, Deserialize)]
struct Import {
    #[serde(flatten)]
    record: ImportRecord,
    /// First and last of each run of consecutive identifiers.
    callsets: Vec<(u64, u64)>,
}

/// Checks a `--label`.
///
/// # Errors
/// Returns a message for a label that would not fit a cell of a table.
pub fn parse_label(text: &str) -> Result<String, String> {
    if text.trim().is_empty() || text.chars().count() > MAX_LABEL {
        return Err(format!("a label has 1 to {MAX_LABEL} characters"));
    }
    if text.chars().any(char::is_control) {
        return Err("a label cannot have tabs or line breaks".to_owned());
    }
    Ok(text.to_owned())
}

/// The limit of spanning deletions, unless it is the default.
pub(crate) fn unusual_limit(options: &VcfIngestOptions) -> Option<u32> {
    Some(options.max_spanning_del_bp).filter(|limit| *limit != DEFAULT_MAX_SPANNING_DEL_BP)
}

/// An input file whose SHA-256 is computed on a thread of its own while the file is read.
pub struct ImportedFile {
    record: ImportRecord,
    sha256: Option<JoinHandle<Result<String, CoreError>>>,
}

impl ImportedFile {
    /// Starts to read `path`. If the command fails, the thread ends with the process.
    pub fn new(path: &Path, label: Option<&str>) -> Self {
        // A pipe can be read only once.
        let regular = fs::metadata(path).is_ok_and(|m| m.is_file());
        let owned = path.to_owned();
        Self {
            record: ImportRecord {
                file: name_of(path),
                sha256: None,
                reference: None,
                max_spanning_del_bp: None,
                imported: timestamp(SystemTime::now()),
                label: label.map(str::to_owned),
            },
            sha256: regular.then(|| std::thread::spawn(move || sha256_of(&owned))),
        }
    }

    /// Notes the genome that the file is aligned to, if any, and the limit of spanning deletions.
    pub fn read_with(mut self, options: &VcfIngestOptions) -> Self {
        let genome = options.reference.as_ref();
        self.record.reference = genome.map(|g| g.index_digest().to_owned());
        self.record.max_spanning_del_bp = unusual_limit(options);
        self
    }

    /// Waits for the SHA-256.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the file could not be read.
    pub fn finish(self) -> Result<ImportRecord, CoreError> {
        let mut record = self.record;
        if let Some(thread) = self.sha256 {
            let stopped = |_| CoreError::Storage(format!("hashing {} stopped", record.file));
            record.sha256 = Some(thread.join().map_err(stopped)??);
        }
        Ok(record)
    }
}

/// Adds the callsets `first..=last`, which follow all in `out`.
fn push_range(out: &mut Vec<(u64, u64)>, (first, last): (u64, u64)) {
    match out.last_mut() {
        Some(before) if before.1.checked_add(1) == Some(first) => before.1 = last,
        _ => out.push((first, last)),
    }
}

fn runs(callsets: &BTreeSet<u64>) -> Vec<(u64, u64)> {
    let mut out: Vec<(u64, u64)> = Vec::new();
    for id in callsets {
        push_range(&mut out, (*id, *id));
    }
    out
}

impl Import {
    /// Keeps the callsets that are in `kept`, which is in ascending order like the callsets here.
    /// Returns whether some were dropped.
    fn retain(&mut self, kept: &[(u64, u64)]) -> bool {
        let mut left = Vec::new();
        for (first, last) in &self.callsets {
            let from = kept.partition_point(|k| k.1 < *first);
            let common = kept.iter().skip(from).take_while(|k| k.0 <= *last);
            for (from, to) in common {
                push_range(&mut left, (*from.max(first), *to.min(last)));
            }
        }
        let changed = left != self.callsets;
        self.callsets = left;
        changed
    }
}

/// Ranges of the known callsets that `keep` accepts, without those in `gone`. The answer of `keep`
/// must not depend on the ids, subjects and places of the callsets.
fn known_ranges(
    engine: &WarptileEngine,
    gone: &BTreeSet<u64>,
    keep: impl Fn(&CallsetDescriptor) -> bool,
) -> Result<Vec<(u64, u64)>, CoreError> {
    let mut out = Vec::new();
    let callsets = &engine.partitions().callsets;
    // Callsets that were never committed are behind all others. This reads the last page.
    let _ = callsets.last_id();
    for range in callsets.ranges() {
        let (mut first, last) = match range {
            CallsetRange::Known(desc, len) if keep(desc) => {
                let first = desc.callset_id.0;
                (
                    first,
                    first.saturating_add(u64::from(len).saturating_sub(1)),
                )
            }
            CallsetRange::Known(..) => continue,
            // This command changes none of them, and the one that did has cleaned up after itself.
            CallsetRange::Unread(first, last) => (first, last),
        };
        for id in gone.range(first..=last) {
            if *id > first {
                push_range(&mut out, (first, id.saturating_sub(1)));
            }
            first = id.saturating_add(1);
        }
        if first <= last {
            push_range(&mut out, (first, last));
        }
    }
    callsets.ensure_read()?;
    Ok(out)
}

/// The records of a store.
pub struct ImportLog {
    path: PathBuf,
    /// Why the records cannot be used, if so.
    missing: Option<String>,
}

impl ImportLog {
    /// Records below the metadata directory `meta_root`, unless they are `missing` for some reason.
    pub fn new(meta_root: &Path, missing: Option<String>) -> Self {
        Self {
            path: meta_root.join(FILE),
            missing,
        }
    }

    fn read(&self) -> Result<Vec<Import>, CoreError> {
        if let Some(missing) = &self.missing {
            return Err(CoreError::Storage(missing.clone()));
        }
        let path = self.path.display();
        match fs::read(&self.path) {
            Ok(bytes) => decode_json_frame(MAGIC, &bytes).map_err(|e| match e {
                CoreError::NewerFormat { .. } => e,
                _ => CoreError::Codec(format!(
                    "{path} is damaged ({e}). It holds only the names, dates and labels of input \
                     files; without it the store can be used and these are shown as missing"
                )),
            }),
            Err(e) if e.kind() == ErrorKind::NotFound => Ok(Vec::new()),
            Err(e) => Err(CoreError::Storage(format!("read {path}: {e}"))),
        }
    }

    fn write(&self, imports: &[Import]) -> Result<(), CoreError> {
        atomic_write_bytes(&self.path, &encode_json_frame(MAGIC, &imports)?)
    }

    /// Whether the log holds no callsets, without expanding ranges.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn is_empty(&self) -> Result<bool, CoreError> {
        Ok(self.read()?.iter().all(|i| i.callsets.is_empty()))
    }

    /// Callsets imported with `label`, filtering `Import` entries before expanding `(first, last)`
    /// ranges.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn callsets_with_label(&self, label: &str) -> Result<Vec<CallsetId>, CoreError> {
        let mut out = Vec::new();
        for import in self.read()? {
            if import.record.label.as_deref() != Some(label) {
                continue;
            }
            for (first, last) in import.callsets {
                out.extend((first..=last).map(CallsetId));
            }
        }
        Ok(out)
    }

    /// Callsets imported from the same source (SHA-256 + reference) as `target`, filtering before
    /// expanding ranges. Empty if `target` has no recorded source.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn callsets_of_same_source(
        &self,
        target: CallsetId,
    ) -> Result<BTreeSet<CallsetId>, CoreError> {
        let imports = self.read()?;
        let contains = |i: &Import| {
            i.callsets
                .iter()
                .any(|&(first, last)| (first..=last).contains(&target.0))
        };
        let Some(source) = imports
            .iter()
            .rev()
            .find(|i| contains(i))
            .and_then(|i| i.record.source())
        else {
            return Ok(BTreeSet::new());
        };
        let mut out = BTreeSet::new();
        for import in imports {
            if import.record.source().as_deref() != Some(source.as_str()) {
                continue;
            }
            for (first, last) in import.callsets {
                out.extend((first..=last).map(CallsetId));
            }
        }
        Ok(out)
    }

    /// Whether one of `callsets` was read from a file that also gave callsets which `is_other` accepts,
    /// or may have been, because its import is not recorded.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn share_file(
        &self,
        callsets: &[CallsetId],
        is_other: impl Fn(CallsetId) -> bool,
    ) -> Result<bool, CoreError> {
        let imports = self.read()?;
        let has = |i: &Import, id: u64| i.callsets.iter().any(|&(a, b)| (a..=b).contains(&id));
        Ok(callsets.iter().any(|id| {
            let Some(own) = imports.iter().find(|i| has(i, id.0)) else {
                return true;
            };
            let source = own.record.source();
            let mut same_file = imports.iter().filter(|i| {
                std::ptr::eq(*i, own) || (source.is_some() && i.record.source() == source)
            });
            same_file.any(|i| {
                let mut ids = i.callsets.iter().flat_map(|&(first, last)| first..=last);
                ids.any(|id| is_other(CallsetId(id)))
            })
        }))
    }

    /// Records by callset. Those of callsets that the catalog does not know are of no meaning.
    ///
    /// # Errors
    /// Same as [`Self::of`].
    pub fn by_callset(&self) -> Result<BTreeMap<CallsetId, ImportRecord>, CoreError> {
        let mut out = BTreeMap::new();
        for import in self.read()? {
            for (first, last) in import.callsets {
                out.extend((first..=last).map(|id| (CallsetId(id), import.record.clone())));
            }
        }
        Ok(out)
    }

    /// The records of `callsets`, which are in ascending order.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] for a damaged file.
    pub fn of(
        &self,
        callsets: &[CallsetId],
    ) -> Result<BTreeMap<CallsetId, ImportRecord>, CoreError> {
        let mut out = BTreeMap::new();
        for import in self.read()? {
            for (first, last) in import.callsets {
                let from = callsets.partition_point(|id| id.0 < first);
                let listed = callsets.iter().skip(from).take_while(|id| id.0 <= last);
                out.extend(listed.map(|id| (*id, import.record.clone())));
            }
        }
        Ok(out)
    }

    /// Adds the record of `callsets`, which `engine` is about to commit.
    ///
    /// # Errors
    /// Returns the errors of [`Self::of`], and write errors.
    pub fn add(
        &self,
        engine: &WarptileEngine,
        record: ImportRecord,
        callsets: impl IntoIterator<Item = CallsetId>,
    ) -> Result<(), CoreError> {
        let new: BTreeSet<u64> = callsets.into_iter().map(|c| c.0).collect();
        self.add_entries(engine, vec![(record, new)])
    }

    /// Adds several `(record, callsets)` entries in one atomic rewrite of `callsets.wmeta`.
    ///
    /// # Errors
    /// Returns the errors of [`Self::of`], and write errors.
    pub(crate) fn add_many(
        &self,
        engine: &WarptileEngine,
        entries: Vec<(ImportRecord, Vec<CallsetId>)>,
    ) -> Result<(), CoreError> {
        if entries.is_empty() {
            return Ok(());
        }
        let entries = entries
            .into_iter()
            .map(|(record, callsets)| {
                let ids: BTreeSet<u64> = callsets.into_iter().map(|c| c.0).collect();
                (record, ids)
            })
            .collect();
        self.add_entries(engine, entries)
    }

    fn add_entries(
        &self,
        engine: &WarptileEngine,
        entries: Vec<(ImportRecord, BTreeSet<u64>)>,
    ) -> Result<(), CoreError> {
        let all_new: BTreeSet<u64> = entries
            .iter()
            .flat_map(|(_, ids)| ids.iter().copied())
            .collect();
        let mut imports = self.read()?;
        // An older release erases a subject without knowing of these records.
        let kept = known_ranges(engine, &all_new, |c| c.status != CallsetStatus::Shredded)?;
        for import in &mut imports {
            import.retain(&kept);
        }
        imports.retain(|import| !import.callsets.is_empty());
        for (record, ids) in entries {
            imports.push(Import {
                record,
                callsets: runs(&ids),
            });
        }
        self.write(&imports)
    }

    /// Erases the records of erased subjects, of subjects without a callset, which `meta` has
    /// forgotten already, and of callsets that were never committed.
    ///
    /// # Errors
    /// Same as [`Self::add`].
    pub fn erase(
        &self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        purged: Option<CallsetId>,
    ) -> Result<(), CoreError> {
        let mut imports = self.read()?;
        let removed = meta.samples.removed();
        let of_removed = removed.flat_map(|id| engine.callsets_for_subject(GlobalSubjectId(id)));
        let mut gone: BTreeSet<u64> = of_removed.map(|id| id.0).collect();
        // A callset whose capsule was erased leaves nothing to describe.
        let is_erased =
            |c: &CallsetDescriptor| c.status == CallsetStatus::Deleted && c.location.is_none();
        let purged = purged.and_then(|id| engine.callset(id));
        gone.extend(purged.filter(is_erased).map(|c| c.callset_id.0));
        let keeps_capsules = !engine.storage_profile().is_locus_only();
        let kept = known_ranges(engine, &gone, |c| {
            c.status != CallsetStatus::Shredded && !(is_erased(c) && keeps_capsules)
        })?;
        let mut changed = false;
        for import in &mut imports {
            changed |= import.retain(&kept);
        }
        if !changed {
            return Ok(());
        }
        imports.retain(|import| !import.callsets.is_empty());
        self.write(&imports)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_catalog::EngineConfig;

    use super::*;

    fn record(file: &str) -> ImportRecord {
        ImportRecord {
            file: file.to_owned(),
            sha256: None,
            reference: None,
            max_spanning_del_bp: None,
            imported: "2026-01-31T00:00:00+00:00".to_owned(),
            label: None,
        }
    }

    #[test]
    fn consecutive_callsets_are_stored_as_runs() {
        assert_eq!(runs(&[1, 2, 3, 7, 9, 10].into()), [(1, 3), (7, 7), (9, 10)]);
        let mut import = Import {
            record: record("a"),
            callsets: vec![(1, 5), (u64::MAX, u64::MAX)],
        };
        assert!(!import.retain(&[(0, 9), (12, u64::MAX)]));
        assert!(import.retain(&[(0, 2), (4, 4), (5, 7), (u64::MAX, u64::MAX)]));
        assert_eq!(import.callsets, [(1, 2), (4, 5), (u64::MAX, u64::MAX)]);
    }

    #[tokio::test]
    async fn uncommitted_records_are_dropped_and_damage_is_named() {
        let dir = tempfile::tempdir().unwrap();
        let uri = dir.path().join("store").display().to_string();
        let engine = WarptileEngine::open_uri(&uri, EngineConfig::default());
        let engine = engine.await.unwrap();
        let log = ImportLog::new(dir.path(), None);
        assert!(log.by_callset().unwrap().is_empty());
        log.add(&engine, record("a"), [CallsetId(1), CallsetId(2)])
            .unwrap();
        log.add(&engine, record("b"), [CallsetId(2)]).unwrap();
        let known = log.by_callset().unwrap();
        for some in [&[][..], &[4], &[0, 1, 3, 9]] {
            let some: Vec<CallsetId> = some.iter().map(|id| CallsetId(*id)).collect();
            let mut expected = known.clone();
            expected.retain(|id, _| some.contains(id));
            assert_eq!(log.of(&some).unwrap(), expected);
        }
        assert_eq!(known, [(CallsetId(2), record("b"))].into());

        log.add_many(
            &engine,
            vec![
                (record("c"), vec![CallsetId(10), CallsetId(11)]),
                (record("d"), vec![CallsetId(12)]),
            ],
        )
        .unwrap();
        assert_eq!(
            log.by_callset().unwrap(),
            [
                (CallsetId(10), record("c")),
                (CallsetId(11), record("c")),
                (CallsetId(12), record("d")),
            ]
            .into()
        );

        let path = dir.path().join(FILE);
        let mut bytes = fs::read(&path).unwrap();
        *bytes.get_mut(30).unwrap() ^= 1;
        fs::write(&path, bytes).unwrap();
        let err = log.by_callset().unwrap_err().to_string();
        assert!(err.contains("callsets.wmeta is damaged"), "{err}");
    }

    #[test]
    fn a_file_read_with_another_genome_is_another_source() {
        let mut import = record("a");
        assert_eq!(import.source(), None);
        import.reference = Some("g".to_owned());
        assert_eq!(import.source(), None);
        import.sha256 = Some("s".to_owned());
        assert_eq!(import.source().unwrap(), "s, aligned to g");
        import.reference = None;
        assert_eq!(import.source().unwrap(), "s");
    }

    #[test]
    fn labels_fit_a_cell() {
        assert_eq!(parse_label("deepvariant-1.8").unwrap(), "deepvariant-1.8");
        for bad in ["", " ", "a\tb", "a\nb", &"x".repeat(201)] {
            assert!(parse_label(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn a_directory_has_no_hash_and_a_file_has() {
        let dir = tempfile::tempdir().unwrap();
        let known = ImportedFile::new(dir.path(), None).finish().unwrap();
        assert_eq!(known.sha256, None);
        let path = dir.path().join("a.vcf");
        fs::write(&path, "abc").unwrap();
        let known = ImportedFile::new(&path, Some("x")).finish().unwrap();
        assert_eq!(
            (known.file.as_str(), known.label.as_deref()),
            ("a.vcf", Some("x"))
        );
        assert!(known.sha256.unwrap().starts_with("ba7816bf8f01cfea"));
    }

    #[test]
    fn filtered_lookups_match_label_and_source() {
        let dir = tempfile::tempdir().unwrap();
        let log = ImportLog::new(dir.path(), None);
        assert!(log.is_empty().unwrap());
        let mut a = record("a.vcf");
        a.sha256 = Some("aaa".to_owned());
        a.label = Some("v1".to_owned());
        let mut b = record("b.vcf");
        b.sha256 = Some("bbb".to_owned());
        b.label = Some("v2".to_owned());
        let mut a2 = record("a_copy.vcf");
        a2.sha256 = Some("aaa".to_owned());
        a2.label = Some("v2".to_owned());
        log.write(&[
            Import {
                record: a,
                callsets: vec![(1, 3)],
            },
            Import {
                record: b,
                callsets: vec![(4, 5)],
            },
            Import {
                record: a2,
                callsets: vec![(10, 11)],
            },
        ])
        .unwrap();
        assert!(!log.is_empty().unwrap());
        assert_eq!(
            log.callsets_with_label("v1").unwrap(),
            vec![CallsetId(1), CallsetId(2), CallsetId(3)]
        );
        assert_eq!(
            log.callsets_with_label("v2").unwrap(),
            vec![CallsetId(4), CallsetId(5), CallsetId(10), CallsetId(11)]
        );
        assert_eq!(
            log.callsets_of_same_source(CallsetId(2)).unwrap(),
            [1, 2, 3, 10, 11].into_iter().map(CallsetId).collect()
        );
        assert!(
            log.callsets_of_same_source(CallsetId(99))
                .unwrap()
                .is_empty()
        );
    }
}
