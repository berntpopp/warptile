//! Where the capsules of the sealed packs are, divided into the pages of the catalog.
//!
//! Copies share their pages, and a table made by [`PackTable::on_demand`] reads a page when somebody
//! asks for a pack in it. If that fails, the pack counts as unknown, which [`StoredPages`] remembers.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use warptile_core::{BlobPackId, CoreError};

use crate::blob_pack::BlobPackDescriptor;
use crate::callset_stored::StoredPages;
use crate::partitions::PACK_BUCKET_SHIFT;

/// Packs of one page.
pub(crate) type PackPage = BTreeMap<BlobPackId, BlobPackDescriptor>;

/// Reads the packs of the page `bucket` out of its stored form.
pub(crate) type DecodePackPage = fn(u64, &[u8]) -> Result<PackPage, CoreError>;

/// A page as it is in the store.
#[derive(Debug)]
struct StoredPackPage {
    key: String,
    packs: OnceLock<Arc<PackPage>>,
}

#[derive(Debug, Clone)]
enum Slot {
    /// In memory, and perhaps not in the store.
    Loaded(Arc<PackPage>),
    /// As in the store.
    Stored(Arc<StoredPackPage>),
}

/// Pages in the store and what is known about them together.
#[derive(Debug, Clone)]
struct OnDemand {
    pages: Arc<StoredPages>,
    decode: DecodePackPage,
    /// Number of packs in the stored pages.
    packs: u64,
}

/// Descriptors of the sealed packs by id.
#[derive(Debug, Clone, Default)]
pub struct PackTable {
    pages: BTreeMap<u64, Slot>,
    stored: Option<Box<OnDemand>>,
}

fn count(page: &PackPage) -> u64 {
    u64::try_from(page.len()).unwrap_or(u64::MAX)
}

pub(crate) const fn bucket_of(id: BlobPackId) -> u64 {
    id.0 >> PACK_BUCKET_SHIFT
}

impl PartialEq for PackTable {
    fn eq(&self, other: &Self) -> bool {
        self.len() == other.len()
            && self.pages.keys().eq(other.pages.keys())
            && self.pages.keys().all(|id| self.is_same_page(*id, other))
    }
}

impl Eq for PackTable {}

impl FromIterator<BlobPackDescriptor> for PackTable {
    fn from_iter<I: IntoIterator<Item = BlobPackDescriptor>>(packs: I) -> Self {
        let mut out = Self::default();
        for pack in packs {
            out.insert(pack);
        }
        out
    }
}

impl PackTable {
    /// The table with the pages of the keys `keys`, none of which is read. They have `packs` packs.
    pub(crate) fn on_demand(
        pages: Arc<StoredPages>,
        decode: DecodePackPage,
        keys: &BTreeMap<u64, String>,
        packs: u64,
    ) -> Self {
        let stored = |(bucket, key): (&u64, &String)| {
            let page = StoredPackPage {
                key: key.clone(),
                packs: OnceLock::new(),
            };
            (*bucket, Slot::Stored(Arc::new(page)))
        };
        Self {
            pages: keys.iter().map(stored).collect(),
            stored: Some(Box::new(OnDemand {
                pages,
                decode,
                packs,
            })),
        }
    }

    /// Fails if a page could not be read when it was needed.
    pub(crate) fn ensure_read(&self) -> Result<(), CoreError> {
        let stored = self.stored.as_ref();
        stored.map_or(Ok(()), |stored| stored.pages.ensure_read())
    }

    fn packs_of<'a>(&'a self, bucket: u64, slot: &'a Slot) -> Option<&'a Arc<PackPage>> {
        match slot {
            Slot::Loaded(packs) => Some(packs),
            Slot::Stored(page) => {
                let OnDemand { pages, decode, .. } = self.stored.as_deref()?;
                Some(
                    page.packs.get_or_init(|| {
                        pages.page(&page.key, |raw| decode(bucket, raw).map(Arc::new))
                    }),
                )
            }
        }
    }

    /// The page `bucket`, read if necessary.
    pub(crate) fn page(&self, bucket: u64) -> Option<&PackPage> {
        let packs = self.packs_of(bucket, self.pages.get(&bucket)?);
        packs.map(Arc::as_ref)
    }

    /// The page `bucket`, unless it is only in the store.
    pub(crate) fn page_in_memory(&self, bucket: u64) -> Option<&PackPage> {
        match self.pages.get(&bucket)? {
            Slot::Loaded(packs) => Some(packs),
            Slot::Stored(page) => page.packs.get().map(Arc::as_ref),
        }
    }

    fn is_same_page(&self, bucket: u64, other: &Self) -> bool {
        let (page, known) = match (self.pages.get(&bucket), other.pages.get(&bucket)) {
            (Some(page), Some(known)) => (page, known),
            (page, known) => return page.is_none() && known.is_none(),
        };
        if let (Slot::Stored(a), Slot::Stored(b)) = (page, known)
            && a.key == b.key
        {
            return true;
        }
        let packs = self.packs_of(bucket, page);
        let packs = packs.zip(other.packs_of(bucket, known));
        packs.is_some_and(|(a, b)| Arc::ptr_eq(a, b) || a == b)
    }

    /// Changes the page `bucket`, which is no longer the stored one then.
    fn change<T>(&mut self, bucket: u64, change: impl FnOnce(&mut PackPage) -> T) -> T {
        let mut packs = match self.pages.get(&bucket) {
            Some(slot) => {
                let packs = self.packs_of(bucket, slot).cloned().unwrap_or_default();
                if matches!(slot, Slot::Stored(_))
                    && let Some(stored) = &mut self.stored
                {
                    stored.packs = stored.packs.saturating_sub(count(&packs));
                }
                packs
            }
            None => Arc::default(),
        };
        self.pages.remove(&bucket);
        let out = change(Arc::make_mut(&mut packs));
        if !packs.is_empty() {
            self.pages.insert(bucket, Slot::Loaded(packs));
        }
        out
    }

    /// Number of packs. Reads no page.
    #[must_use]
    pub fn len(&self) -> u64 {
        let stored = self.stored.as_ref().map_or(0, |stored| stored.packs);
        let loaded = self.pages.values().filter_map(|slot| match slot {
            Slot::Loaded(packs) => Some(count(packs)),
            Slot::Stored(_) => None,
        });
        loaded.fold(stored, u64::saturating_add)
    }

    /// Whether there is no pack.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pages.is_empty()
    }

    /// The pack `id`.
    #[must_use]
    pub fn get(&self, id: BlobPackId) -> Option<&BlobPackDescriptor> {
        self.page(bucket_of(id))?.get(&id)
    }

    /// Adds or replaces a pack.
    pub(crate) fn insert(&mut self, pack: BlobPackDescriptor) {
        let id = pack.pack_id;
        self.change(bucket_of(id), |packs| packs.insert(id, pack));
    }

    pub(crate) fn remove(&mut self, id: BlobPackId) {
        self.change(bucket_of(id), |packs| packs.remove(&id));
    }

    /// Adds the page `bucket`, whose packs are unknown so far.
    pub(crate) fn add_page(&mut self, bucket: u64, packs: PackPage) {
        if !packs.is_empty() {
            self.pages.insert(bucket, Slot::Loaded(Arc::new(packs)));
        }
    }

    /// First id after those of all packs. Reads the last page.
    pub(crate) fn next_id(&self) -> u64 {
        let pages = self.pages.keys().rev();
        let mut last = pages.filter_map(|bucket| self.page(*bucket)?.keys().next_back());
        last.next().map_or(0, |id| id.0.saturating_add(1))
    }

    /// Packs that `base` does not have, or not like this. Reads the pages that differ.
    pub(crate) fn changed_since<'a>(
        &'a self,
        base: &'a Self,
    ) -> impl Iterator<Item = &'a BlobPackDescriptor> {
        let differs = |bucket: &&u64| !self.is_same_page(**bucket, base);
        let pages = self.pages.keys().filter(differs);
        let pages = pages.filter_map(|bucket| Some((self.page(*bucket)?, base.page(*bucket))));
        pages.flat_map(|(packs, known)| {
            let is_known = move |pack: &BlobPackDescriptor| {
                known.and_then(|known| known.get(&pack.pack_id)) == Some(pack)
            };
            packs.values().filter(move |pack| !is_known(pack))
        })
    }

    /// Objects of the packs in the pages `buckets` that `other` does not refer to.
    pub(crate) fn objects_missing_in(
        &self,
        other: &Self,
        buckets: &BTreeSet<u64>,
    ) -> BTreeSet<String> {
        let mut out = BTreeSet::new();
        for bucket in buckets.iter().filter(|b| !self.is_same_page(**b, other)) {
            let known = other.page(*bucket);
            for pack in self.page(*bucket).into_iter().flat_map(BTreeMap::values) {
                let known = known.and_then(|known| known.get(&pack.pack_id));
                if known.is_none_or(|known| known.object_key != pack.object_key) {
                    out.insert(pack.object_key.clone());
                }
            }
        }
        out
    }
}

#[cfg(test)]
#[path = "pack_table_tests.rs"]
mod tests;
