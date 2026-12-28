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
use warptile_catalog::frame::{decode_json_frame, sha256_hex};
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
const RECORD_FILE: &str = ".shared.json";
/// Files without any name of a person. Everything that is not listed here never leaves the machine
/// unasked.
const SHARED_FILES: [&str; 3] = [CONTIGS_FILE, ALLELES_WMETA_FILE, LEGACY_ALLELES_JSON_FILE];
const SHARED_DIRS: [&str; 7] = [
    PARTS_DIR,
    ANNOTATIONS_DIR,
    COVERAGE_DIR,
    DOSAGES_DIR,
    REGIONS_DIR,
    SITE_LISTS_DIR,
    SITE_NAMES_DIR,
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
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        decode_json_frame(HEAD_MAGIC, bytes)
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
    fn of(meta: &Metadata) -> Self {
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
