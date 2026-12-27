//! Finds subjects by sample name.

use std::collections::HashSet;
use std::hash::{BuildHasher, RandomState};
use std::sync::OnceLock;

use hashbrown::HashTable;
use hashbrown::hash_table::Entry;
use warptile_core::GlobalSubjectId;

use crate::sample_table::SampleTable;
use crate::store_meta::StoreMeta;

/// Prefix that marks a numeric subject identifier, as opposed to a sample name.
pub const NUMERIC_ID_PREFIX: &str = "id:";

/// Finds subjects by sample name.
pub struct SampleLookup<'a> {
    samples: &'a SampleTable,
    /// In ascending order. Those without an entry can still be named by their number.
    live: &'a [GlobalSubjectId],
    names: OnceLock<Names<'a>>,
}

/// The first subject with each name. Only the numbers are stored, as a store can have many millions.
struct Names<'a> {
    hasher: RandomState,
    subjects: HashTable<u64>,
    /// Names of several subjects.
    shared: HashSet<&'a str>,
}

impl<'a> Names<'a> {
    fn new(samples: &'a SampleTable) -> Self {
        let hasher = RandomState::new();
        let mut subjects = HashTable::with_capacity(samples.len());
        let mut shared = HashSet::new();
        for (subject, sample) in samples.iter() {
            let name = sample.name();
            let is_same = |other: &u64| name_of(samples, *other) == name;
            let hash = |other: &u64| hasher.hash_one(name_of(samples, *other));
            match subjects.entry(hasher.hash_one(name), is_same, hash) {
                Entry::Vacant(place) => _ = place.insert(subject),
                Entry::Occupied(_) => _ = shared.insert(name),
            }
        }
        Self {
            hasher,
            subjects,
            shared,
        }
    }
}

fn name_of(samples: &SampleTable, subject: u64) -> &str {
    samples.get(subject).map_or("", |sample| sample.name())
}

impl<'a> SampleLookup<'a> {
    /// The samples of `meta` must be loaded. `live` has subjects in ascending order.
    pub fn new(meta: &'a StoreMeta, live: &'a [GlobalSubjectId]) -> Self {
        Self::of(&meta.samples, live)
    }

    /// Same as [`Self::new`] with only the samples of a store.
    pub fn of(samples: &'a SampleTable, live: &'a [GlobalSubjectId]) -> Self {
        Self {
            samples,
            live,
            names: OnceLock::new(),
        }
    }

    /// Subject for a sample name or `id:<number>`; `None` when the store has no such subject.
    ///
    /// # Errors
    /// Returns a message for a name that several subjects share.
    pub fn resolve(&self, token: &str) -> Result<Option<GlobalSubjectId>, String> {
        let names = self.names.get_or_init(|| Names::new(self.samples));
        if names.shared.contains(token) {
            return Err(format!(
                "sample name {token:?} is shared by several subjects; use id:<number>"
            ));
        }
        let is_same = |other: &u64| name_of(self.samples, *other) == token;
        let found = names.subjects.find(names.hasher.hash_one(token), is_same);
        if let Some(subject) = found {
            return Ok(Some(GlobalSubjectId(*subject)));
        }
        let number = token.strip_prefix(NUMERIC_ID_PREFIX);
        let number = number.and_then(|n| n.parse::<u64>().ok());
        let is_known = |subject: &GlobalSubjectId| {
            self.samples.contains(subject.0) || self.live.binary_search(subject).is_ok()
        };
        Ok(number.map(GlobalSubjectId).filter(is_known))
    }
}
