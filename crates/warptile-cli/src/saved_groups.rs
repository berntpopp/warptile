//! `warptile_meta/groups.json`: groups that are saved with a store, each a condition on the sample
//! table that is evaluated anew at each use.

use std::collections::BTreeMap;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::store_lock::atomic_write_bytes;

pub const FILE: &str = "groups.json";
const FORMAT: u32 = 1;

/// A condition with a name.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SavedGroup {
    pub name: String,
    #[serde(rename = "where")]
    pub condition: String,
}

#[derive(Serialize, Deserialize)]
struct Content {
    format: u32,
    /// Each can use those before it.
    groups: Vec<SavedGroup>,
}

/// The saved groups of a store.
pub struct SavedGroups {
    path: PathBuf,
}

impl SavedGroups {
    pub fn new(meta_root: &Path) -> Self {
        Self {
            path: meta_root.join(FILE),
        }
    }

    /// # Errors
    /// Returns [`CoreError::Storage`] on read errors and [`CoreError::Codec`] for a damaged file or
    /// one of a newer release.
    pub fn read(&self) -> Result<Vec<SavedGroup>, CoreError> {
        let path = self.path.display();
        let text = match fs::read_to_string(&self.path) {
            Ok(text) => text,
            Err(e) if e.kind() == ErrorKind::NotFound => return Ok(Vec::new()),
            Err(e) => return Err(CoreError::Storage(format!("read {path}: {e}"))),
        };
        let parsed = |e| CoreError::Codec(format!("parse {path}: {e}"));
        let value: serde_json::Value = serde_json::from_str(&text).map_err(parsed)?;
        let format = value.get("format").and_then(serde_json::Value::as_u64);
        if format.is_some_and(|format| format > u64::from(FORMAT)) {
            return Err(CoreError::Codec(format!(
                "{path} was written by a newer Warptile; this version knows format {FORMAT}"
            )));
        }
        let content: Content = serde_json::from_value(value).map_err(parsed)?;
        Ok(content.groups)
    }

    /// # Errors
    /// Returns [`CoreError::Storage`] on write errors.
    pub fn write(&self, groups: Vec<SavedGroup>) -> Result<(), CoreError> {
        let format = FORMAT;
        let text = serde_json::to_string_pretty(&Content { format, groups })
            .map_err(|e| CoreError::Codec(format!("serialize {FILE}: {e}")))?;
        atomic_write_bytes(&self.path, text.as_bytes())
    }
}

/// Refuses a change after which a group cannot be used any more. `before` and `after` tell for each
/// group why it cannot be used, if so.
///
/// # Errors
/// Returns [`CoreError::Codec`] that names the groups.
pub fn refuse_broken(
    before: &BTreeMap<String, Option<String>>,
    after: &BTreeMap<String, Option<String>>,
) -> Result<(), CoreError> {
    let broken = after.iter().filter_map(|(name, problem)| {
        let was_usable = matches!(before.get(name), Some(None));
        Some((name, problem.as_ref().filter(|_| was_usable)?))
    });
    let broken: Vec<String> = broken
        .map(|(name, problem)| format!("{name}: {problem}"))
        .collect();
    if broken.is_empty() {
        return Ok(());
    }
    Err(CoreError::Codec(format!(
        "saved groups use what this command would remove; change or remove them first, or give \
         --force; nothing was changed\n{}",
        broken.join("\n")
    )))
}
