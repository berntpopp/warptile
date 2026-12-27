//! All callsets of a store in little memory.
//!
//! Callsets that were read from one cohort file have ascending ids, subjects and places, and are
//! otherwise equal, so that a run of them needs one record. Runs are kept in pages of
//! [`CALLSETS_PER_PAGE`] callsets. A clone of the table shares the pages; a change copies the page it
//! concerns.
//!
//! Pages can stay in the store until a callset in them is needed, see [`crate::callset_stored`]. An
//! index of the subjects then tells where their callsets are.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use rayon::prelude::*;
use smallvec::SmallVec;
use warptile_core::{CallsetId, CoreError, GlobalSubjectId};

use crate::callset_page::{
    CALLSETS_PER_PAGE, CHUNK_SHIFT, CS_BUCKET_SHIFT, CallsetPage, Run, STRIPE_SHIFT, Totals,
    following, in_stripe, lower, place_of,
};
use crate::callset_stored::{StoredPage, StoredPages, StoredSubjects, SubjectRun};
use crate::manifest::{CallsetDescriptor, INGEST_RULES_VERSION};

/// A page of the table.
#[derive(Debug, Clone)]
enum Slot {
    /// In memory, and perhaps not in the store.
    Loaded(Arc<CallsetPage>),
    /// As in the store.
    Stored(Arc<StoredPage>),
}

impl Slot {
    fn is_unread(&self) -> bool {
        matches!(self, Self::Stored(page) if !page.is_read())
    }
}

/// Pages in the store and what is known about them together.
#[derive(Debug, Clone)]
struct OnDemand {
    pages: Arc<StoredPages>,
    /// Where the callsets of the subjects of a stripe are. It says nothing about pages that are
    /// loaded.
    subjects: BTreeMap<u64, Arc<StoredSubjects>>,
    /// Totals of the stored pages.
    totals: Totals,
    /// Whether a page that had callsets of the oldest rules is no longer among them.
    is_oldest_gone: bool,
}

impl OnDemand {
    /// Takes a page with `gone` out of the stored ones.
    fn leave(&mut self, gone: Totals) {
        let left = &mut self.totals;
        left.total = left.total.saturating_sub(gone.total);
        left.active = left.active.saturating_sub(gone.active);
        left.kept = left.kept.saturating_sub(gone.kept);
        self.is_oldest_gone |= gone.oldest.is_some() && gone.oldest <= left.oldest;
    }
}

/// Callsets with consecutive ids that differ only in ids, subjects, places in the packs and the
/// callset that replaced them.
#[derive(Debug, Clone, Copy)]
pub enum CallsetRange<'a> {
    /// The first of them and their number.
    Known(&'a CallsetDescriptor, u32),
    /// First and last id of a page that was not read.
    Unread(u64, u64),
}

/// Every callset of a store by its id, see the module documentation.
#[derive(Debug, Clone, Default)]
pub struct CallsetTable {
    pages: BTreeMap<u64, Slot>,
    /// Loaded pages that have, or had, a callset of a subject in the stripe.
    stripes: BTreeMap<u64, BTreeSet<u64>>,
    stored: Option<Box<OnDemand>>,
}

impl PartialEq for CallsetTable {
    fn eq(&self, other: &Self) -> bool {
        self.pages.len() == other.pages.len()
            && self.pages.iter().all(|(id, page)| {
                let known = other.pages.get(id);
                known.is_some_and(|known| self.is_same_page(*id, page, other, known))
            })
    }
}

impl Eq for CallsetTable {}

impl CallsetTable {
    /// The table with the pages `callsets`, none of which is read, and the index `subjects`.
    /// `totals` are those of all of them.
    pub(crate) fn on_demand(
        pages: Arc<StoredPages>,
        callsets: &BTreeMap<u64, String>,
        subjects: &BTreeMap<u64, String>,
        totals: Totals,
    ) -> Self {
        let stored = |(id, key): (&u64, &String)| {
            (*id, Slot::Stored(Arc::new(StoredPage::new(key.clone()))))
        };
        let subject =
            |(stripe, key): (&u64, &String)| (*stripe, Arc::new(StoredSubjects::new(key.clone())));
        Self {
            pages: callsets.iter().map(stored).collect(),
            stripes: BTreeMap::new(),
            stored: Some(Box::new(OnDemand {
                pages,
                subjects: subjects.iter().map(subject).collect(),
                totals,
                is_oldest_gone: false,
            })),
        }
    }

    /// Takes the pages of the index over that a commit wrote.
    pub(crate) fn adopt_index(&mut self, subjects: &BTreeMap<u64, String>) {
        let Some(stored) = &mut self.stored else {
            return;
        };
        stored
            .subjects
            .retain(|stripe, page| subjects.get(stripe) == Some(&page.key));
        for (stripe, key) in subjects {
            let new = || Arc::new(StoredSubjects::new(key.clone()));
            stored.subjects.entry(*stripe).or_insert_with(new);
        }
    }

    /// Fails if a page could not be read when it was needed. Answers since then may lack callsets.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] then.
    pub fn ensure_read(&self) -> Result<(), CoreError> {
        let stored = self.stored.as_ref();
        stored.map_or(Ok(()), |stored| stored.pages.ensure_read())
    }

    fn runs_of<'a>(&'a self, id: u64, page: &'a Slot) -> Option<&'a Arc<CallsetPage>> {
        match page {
            Slot::Loaded(runs) => Some(runs),
            Slot::Stored(page) => Some(page.runs(id, &self.stored.as_ref()?.pages)),
        }
    }

    /// The page `id`, read if necessary.
    pub(crate) fn page(&self, id: u64) -> Option<&CallsetPage> {
        self.runs_of(id, self.pages.get(&id)?).map(Arc::as_ref)
    }

    /// All pages. Those that are only in the store are read together first.
    fn all_pages(&self) -> impl Iterator<Item = &CallsetPage> {
        if self.pages.values().filter(|page| page.is_unread()).count() > 1 {
            let read = |(id, page): (&u64, &Slot)| self.runs_of(*id, page).is_some();
            self.pages.par_iter().map(read).count();
        }
        let pages = self.pages.iter();
        pages.filter_map(|(id, page)| self.runs_of(*id, page).map(Arc::as_ref))
    }

    fn is_same_page(&self, id: u64, page: &Slot, other: &Self, known: &Slot) -> bool {
        if let (Slot::Stored(a), Slot::Stored(b)) = (page, known)
            && a.key == b.key
        {
            return true;
        }
        // The runs of a page are as long as possible, so equal content has equal runs.
        let (a, b) = (self.runs_of(id, page), other.runs_of(id, known));
        a.zip(b)
            .is_some_and(|(a, b)| Arc::ptr_eq(a, b) || a.runs == b.runs)
    }

    /// Changes the page `id`, which is no longer the stored one then.
    fn change<T>(&mut self, id: u64, change: impl FnOnce(&mut CallsetPage) -> T) -> T {
        let mut runs = match (self.pages.remove(&id), &mut self.stored) {
            (Some(Slot::Loaded(runs)), _) => runs,
            (Some(Slot::Stored(page)), Some(stored)) => {
                let runs = Arc::clone(page.runs(id, &stored.pages));
                stored.leave(Totals::of(runs.runs.values()));
                for run in runs.runs.values() {
                    self.stripes_with(run, id);
                }
                runs
            }
            // Only a table that reads pages has stored ones.
            (Some(Slot::Stored(_)) | None, _) => Arc::default(),
        };
        let out = change(Arc::make_mut(&mut runs));
        if !runs.runs.is_empty() {
            self.pages.insert(id, Slot::Loaded(runs));
        }
        out
    }

    fn stripes_with(&mut self, run: &Run, page: u64) {
        let first = run.first.subject.0;
        let last = first.saturating_add(u64::from(run.len.saturating_sub(1)));
        for stripe in first >> STRIPE_SHIFT..=last >> STRIPE_SHIFT {
            self.stripes.entry(stripe).or_default().insert(page);
        }
    }

    /// Numbers of callsets. Reads no page, with rare exceptions.
    pub(crate) fn totals(&self) -> Totals {
        let loaded = self.pages.values().filter_map(|page| match page {
            Slot::Loaded(runs) => Some(runs.runs.values()),
            Slot::Stored(_) => None,
        });
        let mut out = Totals::of(loaded.flatten());
        let Some(OnDemand {
            totals,
            is_oldest_gone,
            ..
        }) = self.stored.as_deref()
        else {
            return out;
        };
        out.total = out.total.saturating_add(totals.total);
        out.active = out.active.saturating_add(totals.active);
        out.kept = out.kept.saturating_add(totals.kept);
        // No active callset has newer rules than this release, except in the store of a newer one.
        let may_be_newer =
            *is_oldest_gone && totals.active > 0 && totals.oldest != Some(INGEST_RULES_VERSION);
        if may_be_newer && out.oldest.is_none_or(|known| Some(known) > totals.oldest) {
            out.oldest = Totals::of(self.runs()).oldest;
        } else if totals.active > 0 {
            out.oldest = lower(out.oldest, totals.oldest);
        }
        out
    }

    /// Number of callsets.
    #[must_use]
    pub fn len(&self) -> u64 {
        self.totals().total
    }

    /// Whether there is none.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.pages.is_empty()
    }

    /// The callset `id`.
    #[must_use]
    pub fn get(&self, id: &CallsetId) -> Option<CallsetDescriptor> {
        let (page, place) = place_of(*id);
        self.page(page)?.get(place)
    }

    /// The callset `id`, which must be known.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`], or [`CoreError::Storage`] if a page could not be read.
    pub fn known(&self, id: CallsetId) -> Result<CallsetDescriptor, CoreError> {
        let desc = self.get(&id);
        self.ensure_read()?;
        desc.ok_or_else(|| CoreError::NotFound(format!("callset {}", id.0)))
    }

    /// Whether `id` is known.
    #[must_use]
    pub fn contains_key(&self, id: &CallsetId) -> bool {
        let (page, place) = place_of(*id);
        let page = self.page(page);
        page.is_some_and(|page| page.run_at(place).is_some())
    }

    /// Adds a callset, or replaces the one with the same id.
    pub fn insert(&mut self, desc: CallsetDescriptor) {
        let (page, place) = place_of(desc.callset_id);
        let stripe = desc.subject.0 >> STRIPE_SHIFT;
        self.stripes.entry(stripe).or_default().insert(page);
        self.change(page, |page| page.insert(place, desc));
    }

    /// Removes the callset `id`.
    pub fn remove(&mut self, id: &CallsetId) -> Option<CallsetDescriptor> {
        let (page, place) = place_of(*id);
        self.change(page, |page| page.remove(place))
    }

    /// All callsets by ascending id.
    pub fn iter(&self) -> impl Iterator<Item = (CallsetId, CallsetDescriptor)> {
        self.values().map(|desc| (desc.callset_id, desc))
    }

    /// All callsets by ascending id.
    pub fn values(&self) -> impl Iterator<Item = CallsetDescriptor> {
        self.all_pages().flat_map(CallsetPage::callsets)
    }

    /// The highest id.
    #[must_use]
    pub fn last_id(&self) -> Option<CallsetId> {
        let last = self.pages.keys().next_back()?;
        let run = self.page(*last)?.runs.values().next_back()?;
        following(&run.first, run.len.saturating_sub(1)).map(|desc| desc.callset_id)
    }

    /// Ids of the callsets of `subject`, ascending.
    #[must_use]
    pub fn of_subject(&self, subject: GlobalSubjectId) -> SmallVec<[CallsetId; 8]> {
        let mut out = SmallVec::new();
        let chunk = subject.0 >> CHUNK_SHIFT;
        let stripe = subject.0 >> STRIPE_SHIFT;
        for page in self.stripes.get(&stripe).into_iter().flatten() {
            let Some(Slot::Loaded(page)) = self.pages.get(page) else {
                continue;
            };
            for run in page.chunks.get(&chunk).into_iter().flatten() {
                let Some(run) = page.runs.get(run) else {
                    continue;
                };
                let steps = subject.0.checked_sub(run.first.subject.0);
                if let Some(steps) = steps.filter(|steps| *steps < u64::from(run.len)) {
                    out.push(CallsetId(run.first.callset_id.0.saturating_add(steps)));
                }
            }
        }
        if let Some(stored) = &self.stored
            && let Some(index) = stored.subjects.get(&stripe)
        {
            let known = index.page(stripe, &stored.pages).find(subject);
            out.extend(known.filter(|id| self.is_stored(place_of(*id).0)));
        }
        out.sort_unstable();
        out
    }

    fn is_stored(&self, page: u64) -> bool {
        matches!(self.pages.get(&page), Some(Slot::Stored(_)))
    }

    /// Where the callsets of the subjects of `stripe` are now, by subject.
    pub(crate) fn subjects_of(&self, stripe: u64) -> Vec<SubjectRun> {
        let mut out: Vec<SubjectRun> = Vec::new();
        for page in self.stripes.get(&stripe).into_iter().flatten() {
            if let Some(Slot::Loaded(page)) = self.pages.get(page) {
                let runs = page.runs.values();
                out.extend(runs.filter_map(|run| in_stripe(run, stripe)));
            }
        }
        if let Some(stored) = &self.stored
            && let Some(index) = stored.subjects.get(&stripe)
        {
            let known = index.page(stripe, &stored.pages).runs().iter();
            // A run of the index is in one page, as those of the table are.
            out.extend(known.filter(|run| self.is_stored(run.callset >> CS_BUCKET_SHIFT)));
        }
        out.sort_unstable();
        out
    }

    /// Stripes with subjects of loaded pages.
    pub(crate) fn loaded_stripes(&self) -> impl Iterator<Item = u64> {
        self.stripes.keys().copied()
    }

    /// Callsets of this table that `base` lacks or has differently.
    #[must_use]
    pub fn changed_since(&self, base: &Self) -> Vec<CallsetDescriptor> {
        let mut out = Vec::new();
        for (id, page) in &self.pages {
            let known = base.pages.get(id);
            if known.is_some_and(|known| self.is_same_page(*id, page, base, known)) {
                continue;
            }
            let known = base.page(*id);
            let Some(runs) = self.runs_of(*id, page) else {
                continue;
            };
            let changed = runs.callsets().filter(|desc| {
                let (_, place) = place_of(desc.callset_id);
                known.and_then(|known| known.get(place)).as_ref() != Some(desc)
            });
            out.extend(changed);
        }
        out
    }

    /// All callsets in ranges, ascending, without reading further pages.
    pub fn ranges(&self) -> impl Iterator<Item = CallsetRange<'_>> {
        self.pages.iter().flat_map(|(id, page)| {
            let unread = page.is_unread().then(|| {
                let first = id << CS_BUCKET_SHIFT;
                let last = first.saturating_add(u64::from(CALLSETS_PER_PAGE) - 1);
                CallsetRange::Unread(first, last)
            });
            let page = unread.is_none().then(|| self.runs_of(*id, page));
            let runs = page.flatten();
            let runs = runs.into_iter().flat_map(|page| page.runs.values());
            let known = runs.map(|run| CallsetRange::Known(&run.first, run.len));
            unread.into_iter().chain(known)
        })
    }

    /// Number of callsets that are set aside with their capsules.
    pub(crate) fn stored_aside(&self) -> u64 {
        let aside = |run: &&Run| run.first.status.is_set_aside() && run.first.location.is_some();
        let runs = self.runs().filter(aside);
        runs.map(|run| u64::from(run.len)).sum()
    }

    /// Runs of all pages, ascending. Everything but ids, subjects and places is equal in a run.
    pub(crate) fn runs(&self) -> impl Iterator<Item = &Run> {
        self.all_pages().flat_map(|page| page.runs.values())
    }

    pub(crate) fn page_ids(&self) -> impl Iterator<Item = u64> {
        self.pages.keys().copied()
    }

    /// Adds the page `id`, whose callsets are unknown so far.
    pub(crate) fn add_page(&mut self, id: u64, page: CallsetPage) {
        for run in page.runs.values() {
            self.stripes_with(run, id);
        }
        self.pages.insert(id, Slot::Loaded(Arc::new(page)));
    }

    /// Reads stored pages like this table.
    pub(crate) fn stored_pages(&self) -> Option<&Arc<StoredPages>> {
        self.stored.as_ref().map(|stored| &stored.pages)
    }
}

#[cfg(test)]
#[path = "callset_table_tests.rs"]
mod tests;
