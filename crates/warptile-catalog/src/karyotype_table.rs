//! Karyotypes of all stripes of a store.
//!
//! Only questions about sex chromosomes and about people need them, and a stripe has up to 65,536, so
//! the page of a stripe stays in the store until somebody asks for it, like those of
//! [`crate::callset_stored`].

use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

use warptile_core::{CoreError, LocalSubjectId, SexKaryotype, SubjectStripeId};

use crate::callset_stored::StoredPages;
use crate::karyotype_block::KaryotypeBlock;
use crate::partitions::partitions_io::decode_subject_page;

/// A page as it is in the store.
#[derive(Debug)]
struct StoredBlock {
    key: String,
    block: OnceLock<Arc<KaryotypeBlock>>,
}

#[derive(Debug, Clone)]
enum Slot {
    /// In memory, and perhaps not in the store. Never empty.
    Loaded(Arc<KaryotypeBlock>),
    /// As in the store.
    Stored(Arc<StoredBlock>),
}

/// Karyotypes by stripe. A clone shares the pages; a change copies the page it concerns.
#[derive(Debug, Clone, Default)]
pub struct KaryotypeTable {
    stripes: BTreeMap<SubjectStripeId, Slot>,
    pages: Option<Arc<StoredPages>>,
}

impl PartialEq for KaryotypeTable {
    fn eq(&self, other: &Self) -> bool {
        self.stripes.len() == other.stripes.len()
            && self.stripes.iter().all(|(stripe, slot)| {
                let known = other.stripes.get(stripe);
                known.is_some_and(|known| {
                    has_same_key(slot, known) || self.block(*stripe) == other.block(*stripe)
                })
            })
    }
}

impl Eq for KaryotypeTable {}

fn has_same_key(a: &Slot, b: &Slot) -> bool {
    matches!((a, b), (Slot::Stored(a), Slot::Stored(b)) if a.key == b.key)
}

impl KaryotypeTable {
    /// The pages `keys`, none of which is read.
    pub(crate) fn on_demand(
        pages: Arc<StoredPages>,
        keys: BTreeMap<SubjectStripeId, String>,
    ) -> Self {
        let stored = |key| {
            Slot::Stored(Arc::new(StoredBlock {
                key,
                block: OnceLock::new(),
            }))
        };
        let stripes = keys.into_iter().map(|(stripe, key)| (stripe, stored(key)));
        Self {
            stripes: stripes.collect(),
            pages: Some(pages),
        }
    }

    /// Fails if a page could not be read when it was needed. Answers since then may lack karyotypes.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] then.
    pub(crate) fn ensure_read(&self) -> Result<(), CoreError> {
        let pages = self.pages.as_ref();
        pages.map_or(Ok(()), |pages| pages.ensure_read())
    }

    fn block(&self, stripe: SubjectStripeId) -> Option<&Arc<KaryotypeBlock>> {
        let block = match self.stripes.get(&stripe)? {
            Slot::Loaded(block) => block,
            Slot::Stored(page) => {
                let pages = self.pages.as_ref()?;
                let read = || pages.page(&page.key, |raw| decode_subject_page(raw).map(Arc::new));
                page.block.get_or_init(read)
            }
        };
        (!block.is_empty()).then_some(block)
    }

    /// The karyotypes of `stripe`, `None` if none is known.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if a page could not be read.
    pub fn get(&self, stripe: SubjectStripeId) -> Result<Option<&KaryotypeBlock>, CoreError> {
        let block = self.block(stripe).map(Arc::as_ref);
        self.ensure_read()?;
        Ok(block)
    }

    /// Replaces the karyotypes of `stripe`.
    pub(crate) fn insert(&mut self, stripe: SubjectStripeId, block: Arc<KaryotypeBlock>) {
        if block.is_empty() {
            self.stripes.remove(&stripe);
        } else {
            self.stripes.insert(stripe, Slot::Loaded(block));
        }
    }

    /// Takes the karyotypes of `stripe` from `other`.
    pub(crate) fn copy_from(&mut self, other: &Self, stripe: SubjectStripeId) {
        self.insert(stripe, other.block(stripe).cloned().unwrap_or_default());
    }

    /// Sets the karyotype of a subject; `Unknown` removes it.
    pub(crate) fn set(
        &mut self,
        stripe: SubjectStripeId,
        local: LocalSubjectId,
        karyotype: SexKaryotype,
    ) {
        // Most often the block is this table's own, which must not be copied for each person.
        if let Some(Slot::Loaded(block)) = self.stripes.get_mut(&stripe) {
            if block.get(local) != karyotype {
                Arc::make_mut(block).set(local, karyotype);
            }
            if block.is_empty() {
                self.stripes.remove(&stripe);
            }
            return;
        }
        let mut block = self.block(stripe).cloned().unwrap_or_default();
        Arc::make_mut(&mut block).set(local, karyotype);
        self.insert(stripe, block);
    }

    /// Stripes whose karyotypes may differ from those in `before`. Reads no page that is only in
    /// the store.
    pub(crate) fn changed_since(&self, before: &Self) -> Vec<SubjectStripeId> {
        let is_same = |stripe: &SubjectStripeId, slot: &Slot| {
            let known = before.stripes.get(stripe);
            known.is_some_and(|known| match (slot, known) {
                (Slot::Stored(a), Slot::Stored(b)) => a.key == b.key,
                _ => self.block(*stripe) == before.block(*stripe),
            })
        };
        let changed = self.stripes.iter();
        let changed = changed.filter(|(stripe, slot)| !is_same(stripe, slot));
        let gone = before.stripes.keys();
        let gone = gone.filter(|stripe| !self.stripes.contains_key(stripe));
        changed
            .map(|(stripe, _)| stripe)
            .chain(gone)
            .copied()
            .collect()
    }
}

#[cfg(test)]
#[path = "karyotype_table_tests.rs"]
mod tests;
