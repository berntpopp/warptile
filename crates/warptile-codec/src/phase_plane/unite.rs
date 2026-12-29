//! Union of the phase of disjoint sets of subjects.

use std::collections::BTreeMap;

use crate::RoaringBitmap as Bitmap;

use super::{PhasePlane, PhaseRun};

impl PhasePlane {
    /// The plane of the subjects of both sides, which must not share any and must number the
    /// alleles alike.
    #[must_use]
    pub fn unite(mut self, other: Self) -> Self {
        unite_sets(&mut self.first, other.first);
        unite_sets(&mut self.star_first, other.star_first);
        let mut runs = BTreeMap::new();
        let all = self.runs.into_iter().chain(other.runs);
        unite_sets(
            &mut runs,
            all.map(|run| ((run.kind, run.start, run.end), run.subjects)),
        );
        self.runs = runs
            .into_iter()
            .map(|((kind, start, end), subjects)| PhaseRun {
                kind,
                start,
                end,
                subjects,
            })
            .collect();
        self
    }
}

fn unite_sets<K: Ord>(sets: &mut BTreeMap<K, Bitmap>, more: impl IntoIterator<Item = (K, Bitmap)>) {
    for (key, set) in more {
        match sets.entry(key) {
            std::collections::btree_map::Entry::Vacant(slot) => {
                slot.insert(set);
            }
            std::collections::btree_map::Entry::Occupied(mut slot) => {
                slot.get_mut().or_inplace(&set);
            }
        }
    }
}
