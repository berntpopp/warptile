//! Catalog pages of callsets and packs that are read when somebody asks for something in them.
//!
//! Looking something up cannot fail, so a page that cannot be read counts as empty, which is
//! remembered: [`StoredPages::ensure_read`] then fails, and with it every commit.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use bytes::Bytes;
use object_store::ObjectStore;
use smallvec::SmallVec;
use warptile_core::{CallsetId, CoreError, GlobalSubjectId};

use crate::callset_page::{CHUNK_SHIFT, CallsetPage};
use crate::compact_pages::{MAGIC_KV_PARTITION_V2, decode_subjects};
use crate::kv::decode_kv_frame;
use crate::kv_object_store::ObjectStoreCatalogKv;
use crate::tile_fetch::Fetcher;

/// Reads catalog pages from within functions that are not `async`.
pub(crate) struct StoredPages {
    kv: ObjectStoreCatalogKv,
    fetcher: Fetcher,
    /// Why a page could not be read, if so.
    failed: Mutex<Option<String>>,
}

impl std::fmt::Debug for StoredPages {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("StoredPages").finish_non_exhaustive()
    }
}

impl StoredPages {
    pub(crate) fn new(store: &Arc<dyn ObjectStore>, kv: &ObjectStoreCatalogKv) -> Arc<Self> {
        let mut fetcher = Fetcher::new(Arc::clone(kv.store()));
        fetcher.local_root = kv.local_root_of(store);
        Arc::new(Self {
            kv: kv.clone(),
            fetcher,
            failed: Mutex::new(None),
        })
    }

    fn read(&self, key: &str) -> Result<Bytes, CoreError> {
        let object = self.kv.first_object(key);
        let framed = self.fetcher.fetch_sync(object.as_ref())?;
        let (_, page) = decode_kv_frame(&framed)?;
        CoreError::reject_newer(MAGIC_KV_PARTITION_V2, &page)?;
        Ok(page)
    }

    /// Reads the page `key`. If that fails, it counts as empty.
    pub(crate) fn page<T: Default>(
        &self,
        key: &str,
        decode: impl FnOnce(&[u8]) -> Result<T, CoreError>,
    ) -> T {
        self.read(key)
            .and_then(|page| decode(&page))
            .unwrap_or_else(|e| {
                let mut failed = self.failed.lock().unwrap_or_else(PoisonError::into_inner);
                failed.get_or_insert_with(|| format!("read the catalog page {key}: {e}"));
                T::default()
            })
    }

    /// Fails if a page could not be read, so that a callset or a pack may have been taken for unknown.
    pub(crate) fn ensure_read(&self) -> Result<(), CoreError> {
        let failed = self.failed.lock().unwrap_or_else(PoisonError::into_inner);
        failed.as_ref().map_or(Ok(()), |what| {
            Err(CoreError::Storage(format!(
                "{what}. Repeat the command; nothing more was changed"
            )))
        })
    }
}

/// A callset page as it is in the store.
#[derive(Debug)]
pub(crate) struct StoredPage {
    pub(crate) key: String,
    runs: OnceLock<Arc<CallsetPage>>,
}

impl StoredPage {
    pub(crate) const fn new(key: String) -> Self {
        Self {
            key,
            runs: OnceLock::new(),
        }
    }

    pub(crate) fn runs(&self, id: u64, pages: &StoredPages) -> &Arc<CallsetPage> {
        self.runs.get_or_init(|| {
            let decode = |raw: &[u8]| CallsetPage::decode(id, raw).map(Arc::new);
            pages.page(&self.key, decode)
        })
    }

    /// Whether the page was read before.
    pub(crate) fn is_read(&self) -> bool {
        self.runs.get().is_some()
    }
}

/// `len` subjects from `subject` on, whose callsets ascend from `callset` on.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct SubjectRun {
    pub(crate) subject: u64,
    pub(crate) callset: u64,
    pub(crate) len: u32,
}

/// Where the callsets of the subjects of one stripe are.
#[derive(Debug, Default)]
pub(crate) struct SubjectPage {
    runs: Vec<SubjectRun>,
    /// Runs that have a subject of a chunk of subjects.
    chunks: BTreeMap<u64, SmallVec<[u32; 4]>>,
}

impl SubjectPage {
    pub(crate) fn new(runs: Vec<SubjectRun>) -> Self {
        let mut chunks: BTreeMap<u64, SmallVec<[u32; 4]>> = BTreeMap::new();
        for (run, at) in runs.iter().zip(0_u32..) {
            let last = run
                .subject
                .saturating_add(u64::from(run.len).saturating_sub(1));
            for chunk in run.subject >> CHUNK_SHIFT..=last >> CHUNK_SHIFT {
                chunks.entry(chunk).or_default().push(at);
            }
        }
        Self { runs, chunks }
    }

    pub(crate) fn runs(&self) -> &[SubjectRun] {
        &self.runs
    }

    pub(crate) fn find(&self, subject: GlobalSubjectId) -> impl Iterator<Item = CallsetId> + '_ {
        let runs = self.chunks.get(&(subject.0 >> CHUNK_SHIFT));
        let runs = runs.into_iter().flatten();
        let runs = runs.filter_map(|at| self.runs.get(usize::try_from(*at).ok()?));
        runs.filter_map(move |run| {
            let steps = subject.0.checked_sub(run.subject)?;
            (steps < u64::from(run.len)).then(|| CallsetId(run.callset.saturating_add(steps)))
        })
    }
}

/// A [`SubjectPage`] as it is in the store.
#[derive(Debug)]
pub(crate) struct StoredSubjects {
    pub(crate) key: String,
    page: OnceLock<SubjectPage>,
}

impl StoredSubjects {
    pub(crate) const fn new(key: String) -> Self {
        Self {
            key,
            page: OnceLock::new(),
        }
    }

    pub(crate) fn page(&self, stripe: u64, pages: &StoredPages) -> &SubjectPage {
        self.page
            .get_or_init(|| pages.page(&self.key, |raw| decode_subjects(stripe, raw)))
    }
}

#[cfg(test)]
#[path = "callset_stored_tests.rs"]
mod tests;
