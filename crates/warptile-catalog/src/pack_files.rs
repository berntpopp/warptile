//! Tells which objects of packs are in use.
//!
//! A store has as many pages of packs as its people need. Only garbage collection may look at all of
//! them. It compares the objects of one page after the other with it, and keeps none in memory.

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::{BlobPackId, CoreError};

use crate::engine::WarptileEngine;
use crate::engine_cleanup::StoredFile;
use crate::frame::{MAX_CONCURRENT_IO, run_bounded};
use crate::manifest::ManifestSnapshot;
use crate::pack_table::{PackPage, bucket_of};
use crate::partitions::partitions_io::read_pack_page;

/// Who refers to an object.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PackUse {
    /// The current state of the store or of this engine.
    Current,
    /// Only a snapshot that was replaced a short time ago.
    Recent,
    Nobody,
}

/// Snapshots whose packs stay.
pub(crate) struct PackOwners<'a> {
    pub(crate) latest: &'a ManifestSnapshot,
    /// Keys of the pages of older snapshots.
    pub(crate) recent: &'a BTreeMap<u64, BTreeSet<String>>,
}

/// Id of the pack in the object `path`: its name starts with it.
fn pack_of(path: &str) -> Option<BlobPackId> {
    let name = path.rsplit('/').next()?;
    let digits = name.bytes().take_while(u8::is_ascii_digit).count();
    name.get(..digits)?.parse().ok().map(BlobPackId)
}

fn names(page: &PackPage) -> impl Iterator<Item = String> {
    page.values().map(|pack| pack.object_key.clone())
}

impl WarptileEngine {
    /// Finds out who refers to each of `files`, the listed objects of packs.
    pub(crate) async fn users_of_packs(
        &self,
        files: Vec<StoredFile>,
        owners: &PackOwners<'_>,
    ) -> Result<Vec<(StoredFile, PackUse)>, CoreError> {
        let mut by_page: BTreeMap<Option<u64>, Vec<StoredFile>> = BTreeMap::new();
        for file in files {
            let page = pack_of(&file.path).map(bucket_of);
            by_page.entry(page).or_default().push(file);
        }
        let found = run_bounded(by_page, MAX_CONCURRENT_IO, |(page, files)| async move {
            // No release wrote a pack without its id in the name.
            let Some(page) = page else {
                return Ok(files.into_iter().map(|f| (f, PackUse::Nobody)).collect());
            };
            self.users_of_page(page, files, owners).await
        })
        .await?;
        Ok(found.into_iter().flat_map(|files: Vec<_>| files).collect())
    }

    async fn users_of_page(
        &self,
        page: u64,
        files: Vec<StoredFile>,
        owners: &PackOwners<'_>,
    ) -> Result<Vec<(StoredFile, PackUse)>, CoreError> {
        let mut current: BTreeSet<String> = BTreeSet::new();
        let committed = &self.committed_partitions.blob_packs;
        let own = [
            committed,
            &self.partitions.blob_packs,
            self.packs.descriptors(),
        ];
        for packs in own.into_iter().filter_map(|t| t.page_in_memory(page)) {
            current.extend(names(packs));
        }
        let latest = owners.latest.partitions.pack.get(&page);
        let opened = self.committed.partitions.pack.get(&page);
        let is_known = committed.page_in_memory(page).is_some();
        if let Some(key) = latest.filter(|key| !(is_known && opened == Some(*key))) {
            let packs = read_pack_page(self.manifests.kv(), page, key).await?;
            current.extend(names(&packs));
        }
        if let Some(key) = opened.filter(|key| !is_known && latest != Some(*key)) {
            current.extend(self.packs_of_older(page, key).await?);
        }
        let mut recent = BTreeSet::new();
        if files.iter().any(|file| !current.contains(&file.path)) {
            let keys = owners.recent.get(&page).into_iter().flatten();
            for key in keys.filter(|key| latest != Some(*key)) {
                recent.extend(self.packs_of_older(page, key).await?);
            }
        }
        let user = |file: StoredFile| {
            let user = if current.contains(&file.path) {
                PackUse::Current
            } else if recent.contains(&file.path) {
                PackUse::Recent
            } else {
                PackUse::Nobody
            };
            (file, user)
        };
        Ok(files.into_iter().map(user).collect())
    }

    /// Objects in the page `key` of an older snapshot. Nobody can use the packs of a page that was
    /// removed.
    async fn packs_of_older(&self, page: u64, key: &str) -> Result<Vec<String>, CoreError> {
        match read_pack_page(self.manifests.kv(), page, key).await {
            Ok(packs) => Ok(names(&packs).collect()),
            Err(CoreError::NotFound(_)) => Ok(Vec::new()),
            Err(e) => Err(e),
        }
    }

    /// Whether this engine refers to the object `path` of a pack.
    pub(crate) fn uses_pack(&self, path: &str) -> bool {
        let Some(id) = pack_of(path) else {
            return false;
        };
        let committed = &self.committed_partitions.blob_packs;
        let own = [
            committed,
            &self.partitions.blob_packs,
            self.packs.descriptors(),
        ];
        let mut packs = own.into_iter().filter_map(|table| table.get(id));
        packs.any(|pack| pack.object_key == path)
    }
}

#[cfg(test)]
#[path = "pack_files_tests.rs"]
mod tests;
