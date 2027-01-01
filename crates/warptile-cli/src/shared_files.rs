//! The files below `warptile_meta/` that machines share through the bucket of a remote store, and
//! what this machine knows about its copies. The format is in `docs/spec/shared-state-v1.md`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File, Metadata};
use std::io::{ErrorKind, Read as _};
use std::path::Path;
use std::time::UNIX_EPOCH;

use bytes::Bytes;
use serde::{Deserialize, Serialize};
use warptile_catalog::MAX_PART_BYTES;
use warptile_catalog::frame::{decode_json_frame, encode_json_frame, fresh_object_uid, sha256_hex};
use warptile_core::CoreError;

use crate::erasure::{self, is_partial_file};
use crate::import_log;
use crate::sample_table::{DIRECTORY_FILE, SHARDS_DIR};
use crate::site_lists::{SITE_LISTS_DIR, SITE_NAMES_DIR};
use crate::store_lock::atomic_write_bytes;
use crate::store_meta::{
    ALLELES_WMETA_FILE, ANNOTATIONS_DIR, CONTIGS_FILE, COVERAGE_DIR, DOSAGES_DIR, HEADERS_FILE,
    LEGACY_ALLELES_JSON_FILE, REGIONS_DIR,
};
use crate::store_sites::PARTS_DIR;
use crate::{sample_values, saved_groups};

/// Object that names the current shared files.
pub const HEAD: &str = "HEAD";
pub const HEAD_MAGIC: [u8; 8] = *b"WSTH\x01\x00\x00\x00";
/// `HEAD` magic when any non-name [`StoredFile`] is encrypted, so older binaries reject it cleanly.
pub const HEAD_MAGIC_V2: [u8; 8] = *b"WSTH\x02\x00\x00\x00";
const RECORD_FILE: &str = ".shared.json";
/// Files without any name of a person. Everything that is not listed here never leaves the machine
/// unasked.
const SHARED_FILES: [&str; 4] = [
    CONTIGS_FILE,
    ALLELES_WMETA_FILE,
    LEGACY_ALLELES_JSON_FILE,
    crate::selection::SV_FORMAT_FILE,
];
const SHARED_DIRS: [&str; 8] = [
    PARTS_DIR,
    ANNOTATIONS_DIR,
    COVERAGE_DIR,
    DOSAGES_DIR,
    REGIONS_DIR,
    SITE_LISTS_DIR,
    SITE_NAMES_DIR,
    crate::cmd_tr::TR_DIR,
];
/// Files that can hold the name of a person.
const NAME_FILES: [&str; 6] = [
    DIRECTORY_FILE,
    HEADERS_FILE,
    import_log::FILE,
    erasure::FILE,
    sample_values::FILE,
    saved_groups::FILE,
];
const NAME_DIRS: [&str; 1] = [SHARDS_DIR];

/// A file in the bucket.
#[derive(Debug, Clone, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct StoredFile {
    pub bytes: u64,
    /// SHA-256 of its parts, each of which is an object of this name.
    pub parts: Vec<String>,
    /// Whether the parts in the bucket are envelope-encrypted with the store keyring.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub encrypted: bool,
}

/// The files with names, of which others know only when they changed.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Names {
    /// Random; another one after every change.
    pub id: String,
    /// There is no name yet, so that a machine without the files misses nothing.
    pub blank: bool,
    /// The files themselves, for stores that share them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub shared: Option<SharedNames>,
}

#[derive(Debug, Clone, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct SharedNames {
    pub encrypted: bool,
    pub files: BTreeMap<String, StoredFile>,
}

/// Content of the object [`HEAD`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Head {
    /// One more after every write of the object.
    pub revision: u64,
    /// Random name of the store.
    pub store_id: String,
    /// Random; another one after every change of the files.
    pub publish_id: String,
    /// The files cover every manifest snapshot up to this one.
    pub covers_snapshot: u64,
    /// Version of the writer.
    pub warptile: String,
    pub files: BTreeMap<String, StoredFile>,
    pub names: Names,
    /// SHA-256 of the keyring, `None` while it has no key.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub keyring: Option<String>,
    /// Subject whose erasure has begun and not ended.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub erasing: Option<u64>,
}

impl Head {
    pub fn first() -> Result<Self, CoreError> {
        Ok(Self {
            revision: 0,
            store_id: fresh_object_uid()?,
            publish_id: String::new(),
            covers_snapshot: 0,
            warptile: String::new(),
            files: BTreeMap::new(),
            names: Names {
                id: String::new(),
                blank: true,
                shared: None,
            },
            keyring: None,
            erasing: None,
        })
    }

    #[must_use]
    pub fn magic(&self) -> [u8; 8] {
        if self.files.values().any(|f| f.encrypted) {
            HEAD_MAGIC_V2
        } else {
            HEAD_MAGIC
        }
    }

    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        encode_json_frame(self.magic(), self)
    }

    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(HEAD_MAGIC_V2, bytes)?;
        let magic = if bytes.starts_with(&HEAD_MAGIC_V2) {
            HEAD_MAGIC_V2
        } else {
            HEAD_MAGIC
        };
        decode_json_frame(magic, bytes)
    }

    /// Digests of all objects that the head refers to.
    pub fn parts(&self) -> BTreeSet<&String> {
        let names = self.names.shared.iter().flat_map(|n| n.files.values());
        let files = self.files.values().chain(names);
        files.flat_map(|f| &f.parts).collect()
    }
}

/// Tells whether a file was replaced since it was looked at.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct FileId {
    bytes: u64,
    modified_ns: u64,
    inode: u64,
}

impl FileId {
    pub fn of(meta: &Metadata) -> Self {
        let modified = meta.modified().ok();
        let modified = modified.and_then(|t| t.duration_since(UNIX_EPOCH).ok());
        Self {
            bytes: meta.len(),
            modified_ns: modified.map_or(0, |t| u64::try_from(t.as_nanos()).unwrap_or(u64::MAX)),
            inode: inode(meta),
        }
    }
}

#[cfg(unix)]
fn inode(meta: &Metadata) -> u64 {
    std::os::unix::fs::MetadataExt::ino(meta)
}

#[cfg(not(unix))]
const fn inode(_meta: &Metadata) -> u64 {
    0
}

/// A local file whose content is known.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct Known {
    pub id: FileId,
    pub content: StoredFile,
}

/// What this machine knows about its files. It stays in the state directory and is copied with it.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct Record {
    /// `None` before the first contact with the bucket.
    pub store_id: Option<String>,
    /// [`Head::publish_id`] of the files.
    pub publish_id: String,
    /// [`Names::id`] of the files with names.
    pub names_id: String,
    /// [`Head::keyring`] at that time.
    pub keyring: Option<String>,
    /// Whether a command changes the files, or was interrupted when it did.
    pub changing: bool,
    pub files: BTreeMap<String, Known>,
    pub names: BTreeMap<String, Known>,
    /// The state after a write of the head whose result is not known yet.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub planned: Option<Box<Self>>,
}

impl Record {
    pub fn load(meta_root: &Path) -> Result<Self, CoreError> {
        let path = meta_root.join(RECORD_FILE);
        match fs::read(&path) {
            Ok(bytes) => serde_json::from_slice(&bytes)
                .map_err(|e| CoreError::Codec(format!("{}: {e}", path.display()))),
            Err(e) if e.kind() == ErrorKind::NotFound => Ok(Self::default()),
            Err(e) => Err(io_error("read", &path, &e)),
        }
    }

    pub fn save(&self, meta_root: &Path) -> Result<(), CoreError> {
        let bytes = serde_json::to_vec(self)
            .map_err(|e| CoreError::Codec(format!("encode {RECORD_FILE}: {e}")))?;
        atomic_write_bytes(&meta_root.join(RECORD_FILE), &bytes)
    }

    /// Takes the planned state over if `head` shows that it was written.
    pub fn settle(&mut self, head: &Head) {
        let planned = self.planned.take();
        if let Some(planned) = planned.filter(|p| p.publish_id == head.publish_id) {
            *self = *planned;
        }
    }
}

fn io_error(what: &str, path: &Path, e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("{what} {}: {e}", path.display()))
}

fn look_at(path: &Path) -> Result<Option<FileId>, CoreError> {
    match fs::metadata(path) {
        Ok(meta) => Ok(meta.is_file().then(|| FileId::of(&meta))),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(None),
        Err(e) => Err(io_error("read", path, &e)),
    }
}

fn look_at_all(
    meta_root: &Path,
    names: &[&str],
    dirs: &[&str],
) -> Result<BTreeMap<String, FileId>, CoreError> {
    let mut out = BTreeMap::new();
    for name in names {
        if let Some(id) = look_at(&meta_root.join(name))? {
            out.insert((*name).to_owned(), id);
        }
    }
    for dir in dirs {
        let path = meta_root.join(dir);
        let entries = match fs::read_dir(&path) {
            Err(e) if e.kind() == ErrorKind::NotFound => continue,
            entries => entries.map_err(|e| io_error("read", &path, &e))?,
        };
        for entry in entries {
            let entry = entry.map_err(|e| io_error("read", &path, &e))?;
            if let Some(name) = entry.file_name().to_str().filter(|n| !is_partial_file(n))
                && let Some(id) = look_at(&entry.path())?
            {
                out.insert(format!("{dir}/{name}"), id);
            }
        }
    }
    Ok(out)
}

/// The local files to share.
pub fn shared_files(meta_root: &Path) -> Result<BTreeMap<String, FileId>, CoreError> {
    look_at_all(meta_root, &SHARED_FILES, &SHARED_DIRS)
}

/// The local files with names of persons.
pub fn name_files(meta_root: &Path) -> Result<BTreeMap<String, FileId>, CoreError> {
    look_at_all(meta_root, &NAME_FILES, &NAME_DIRS)
}

/// Whether `name` is a legacy v0.5 `meth/<file>` entry from an older remote `HEAD` that `v0.6.0+`
/// skips on read (instead of rejecting or eagerly downloading).
pub fn is_legacy_skipped_shared(name: &str, with_names: bool) -> bool {
    !with_names
        && name.split_once('/').is_some_and(|(dir, file)| {
            dir == crate::cmd_meth::METH_DIR
                && !file.is_empty()
                && !file.starts_with('.')
                && !file.contains(['/', '\\'])
        })
}

/// Whether the head may ask this machine to write the file `name`.
pub fn is_expected(name: &str, with_names: bool) -> bool {
    let (files, dirs): (&[&str], &[&str]) = if with_names {
        (&NAME_FILES, &NAME_DIRS)
    } else {
        (&SHARED_FILES, &SHARED_DIRS)
    };
    files.contains(&name)
        || name.split_once('/').is_some_and(|(dir, file)| {
            dirs.contains(&dir)
                && !file.is_empty()
                && !file.starts_with('.')
                && !file.contains(['/', '\\'])
        })
}

/// Reads the file at `path` part by part.
pub fn for_each_part(
    path: &Path,
    mut each: impl FnMut(Bytes) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut file = File::open(path).map_err(|e| io_error("read", path, &e))?;
    let limit = u64::try_from(MAX_PART_BYTES).unwrap_or(u64::MAX);
    loop {
        let mut part = Vec::new();
        file.by_ref()
            .take(limit)
            .read_to_end(&mut part)
            .map_err(|e| io_error("read", path, &e))?;
        if part.is_empty() {
            return Ok(());
        }
        each(Bytes::from(part))?;
    }
}

impl StoredFile {
    pub fn push(&mut self, digest: String, part: &Bytes) {
        let len = u64::try_from(part.len()).unwrap_or(u64::MAX);
        self.bytes = self.bytes.saturating_add(len);
        self.parts.push(digest);
    }

    /// Describes the content of a local file.
    pub fn of(path: &Path) -> Result<Self, CoreError> {
        let mut out = Self::default();
        for_each_part(path, |part| {
            out.push(sha256_hex(&part), &part);
            Ok(())
        })?;
        Ok(out)
    }
}

/// Whether the local `files` still are the known ones. A file that was replaced is read.
pub fn are_known(
    meta_root: &Path,
    files: &BTreeMap<String, FileId>,
    known: &BTreeMap<String, Known>,
) -> Result<bool, CoreError> {
    if !files.keys().eq(known.keys()) {
        return Ok(false);
    }
    for ((name, id), known) in files.iter().zip(known.values()) {
        if known.id != *id && StoredFile::of(&meta_root.join(name))? != known.content {
            return Ok(false);
        }
    }
    Ok(true)
}

/// What is known about a file that was just written.
pub fn now_known(path: &Path, content: StoredFile) -> Result<Known, CoreError> {
    let id = look_at(path)?;
    let id = id.ok_or_else(|| CoreError::NotFound(path.display().to_string()))?;
    Ok(Known { id, content })
}

/// Whether the name of the file has the hash of its content, so that it never changes.
pub fn is_named_by_content(name: &str) -> bool {
    let dir = name.split_once('/').map(|(dir, _)| dir);
    dir.is_some_and(|dir| dir == SHARDS_DIR || dir == PARTS_DIR)
}

/// Whether a shared file holds per-subject data (`coverage/`, `dosages/`, `tr/`, or `meth/`)
/// that must be encrypted in the bucket whenever the store is encrypted.
pub fn is_encrypted_shared(name: &str) -> bool {
    if name == crate::selection::SV_FORMAT_FILE {
        return true;
    }
    let dir = name.split_once('/').map(|(dir, _)| dir);
    dir.is_some_and(|dir| {
        dir == COVERAGE_DIR
            || dir == DOSAGES_DIR
            || dir == crate::cmd_tr::TR_DIR
            || dir == crate::cmd_meth::METH_DIR
    })
}

/// Binds an encrypted part to its place.
pub(crate) fn names_aad(store_id: &str, name: &str, part: usize) -> Vec<u8> {
    format!("{store_id}\n{name}\n{part}").into_bytes()
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_capsule::FileEnvelopeKeyring;
    use warptile_catalog::{SharedObjects, StoreUri};

    use super::*;
    use crate::shared_state::SharedState;
    use crate::store_lock::META_DIR;

    fn sample_head(encrypted_coverage: bool) -> Head {
        let mut files = BTreeMap::new();
        files.insert(
            "coverage/c.bin".to_owned(),
            StoredFile {
                bytes: 16,
                parts: vec!["abc".to_owned()],
                encrypted: encrypted_coverage,
            },
        );
        Head {
            revision: 1,
            store_id: "store-1".to_owned(),
            publish_id: "pub-1".to_owned(),
            covers_snapshot: 1,
            warptile: "0.1.0".to_owned(),
            files,
            names: Names {
                id: "n-1".to_owned(),
                blank: false,
                shared: Some(SharedNames {
                    encrypted: false,
                    files: BTreeMap::new(),
                }),
            },
            keyring: None,
            erasing: None,
        }
    }

    #[test]
    fn head_uses_v1_when_plaintext_and_v2_when_non_name_file_is_encrypted() {
        let plain = sample_head(false);
        let plain_bytes = plain.encode().unwrap();
        assert!(plain_bytes.starts_with(&HEAD_MAGIC));
        assert_eq!(Head::decode(&plain_bytes).unwrap(), plain);

        let enc = sample_head(true);
        let enc_bytes = enc.encode().unwrap();
        assert!(enc_bytes.starts_with(&HEAD_MAGIC_V2));
        assert_eq!(Head::decode(&enc_bytes).unwrap(), enc);
        assert!(
            decode_json_frame::<Head>(HEAD_MAGIC, &enc_bytes).is_err(),
            "older v1-only binaries must reject v2 encrypted HEAD"
        );

        let future = encode_json_frame(*b"WSTH\x03\x00\x00\x00", &enc).unwrap();
        assert!(Head::decode(&future).is_err());
    }

    #[test]
    fn shared_encryption_key_never_creates_missing_keyring() {
        let bucket = tempfile::tempdir().unwrap();
        let state_dir = tempfile::tempdir().unwrap();
        let missing_keyring = state_dir.path().join("ephemeral.wkey");
        let objects = SharedObjects::open(&StoreUri::Local(bucket.path().to_path_buf())).unwrap();
        let state = SharedState::new_for_test(
            objects,
            state_dir.path().to_path_buf(),
            Some(missing_keyring.clone()),
        );
        assert!(state.test_shared_encryption_key().unwrap().is_none());
        assert!(
            !missing_keyring.exists(),
            "shared_encryption_key must not create an ephemeral keyring on disk"
        );
    }

    #[tokio::test]
    async fn encrypted_coverage_does_not_flip_plaintext_shared_names() {
        let bucket = tempfile::tempdir().unwrap();
        let state_dir = tempfile::tempdir().unwrap();
        let meta_root = state_dir.path().join(META_DIR);
        fs::create_dir_all(meta_root.join(COVERAGE_DIR)).unwrap();
        fs::write(meta_root.join(COVERAGE_DIR).join("s1.cov"), b"cov-payload").unwrap();
        let mut headers = warptile_capsule::HeaderTemplateStore::new();
        headers.register(
            warptile_capsule::VcfHeaderTemplate::new(
                vec!["##fileformat=VCFv4.2".to_owned()],
                vec!["#CHROM".to_owned()],
            )
            .unwrap(),
        );
        fs::write(meta_root.join(HEADERS_FILE), headers.wire_encode().unwrap()).unwrap();

        let keyring_path = state_dir.path().join("store.wkey");
        drop(FileEnvelopeKeyring::open(&keyring_path).unwrap());

        let objects = SharedObjects::open(&StoreUri::Local(bucket.path().to_path_buf())).unwrap();
        let state =
            SharedState::new_for_test(objects, state_dir.path().to_path_buf(), Some(keyring_path));
        let mut head = Head::first().unwrap();
        head.names.shared = Some(SharedNames {
            encrypted: false,
            files: BTreeMap::new(),
        });
        let mut record = Record::default();
        state
            .test_add_shared_and_names(&mut head, &mut record)
            .await
            .unwrap();

        let cov = head.files.get("coverage/s1.cov").unwrap();
        assert!(cov.encrypted, "coverage file should be encrypted");
        assert_eq!(head.magic(), HEAD_MAGIC_V2);

        let shared_names = head.names.shared.as_ref().unwrap();
        assert!(
            !shared_names.encrypted,
            "plaintext shared names must stay encrypted: false even when coverage is encrypted"
        );
        assert!(shared_names.files.contains_key(HEADERS_FILE));
    }

    #[test]
    fn legacy_v051_head_meth_entries_are_skipped_not_rejected() {
        assert!(!is_expected("meth/c1_s1.wmeth", false));
        assert!(is_legacy_skipped_shared("meth/c1_s1.wmeth", false));
        assert!(!is_legacy_skipped_shared("meth/c1_s1.wmeth", true));
        assert!(!is_legacy_skipped_shared("meth/../escape", false));
        assert!(!is_legacy_skipped_shared("future/unknown.bin", false));
    }
}
