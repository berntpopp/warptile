//! Exchanges all facts of some callset slots while their stripe is compacted.
//!
//! The log would need a record for every fact that goes or comes, and a pass over the tiles to find
//! those that go. A compaction reads and writes every tile anyway.

use std::cmp::Ordering;
use std::collections::{BTreeMap, HashMap};

use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot, WindowId};

use crate::facts::{Fact, SlotKind, WindowFact};
use crate::facts_runs::CoverIndex;

/// Subject, technology and partition.
pub(crate) type SlotKey = (GlobalSubjectId, ModalitySlot, SlotKind);

/// Facts that a slot lost and gained in one window.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct SwapCount {
    pub(crate) slot: SlotKey,
    pub(crate) retracted: u64,
    pub(crate) added: u64,
}

/// New facts of some slots of one stripe.
#[derive(Debug, Default)]
pub(crate) struct SlotSwaps {
    slots: HashMap<SlotKey, usize>,
    added: BTreeMap<WindowId, Vec<Fact>>,
}

impl SlotSwaps {
    /// Gives `slot` the facts `facts` instead of all that it has.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a run, whose covers would be missing, and for a slot that
    /// was added before.
    pub(crate) fn add(
        &mut self,
        slot: SlotKey,
        facts: impl IntoIterator<Item = WindowFact>,
    ) -> Result<(), CoreError> {
        let next = self.slots.len();
        if self.slots.insert(slot, next).is_some() {
            return Err(CoreError::Storage(format!(
                "two callsets of subject {} for one technology cannot both become current",
                slot.0.0
            )));
        }
        for (window, fact) in facts {
            if matches!(fact, Fact::Run(_) | Fact::Cover(_)) {
                return Err(CoreError::Codec(
                    "hom-ref runs of a bulk load must be expanded to their lines".to_owned(),
                ));
            }
            self.added.entry(window).or_default().push(fact);
        }
        Ok(())
    }

    /// Windows in which a slot gets facts.
    pub(crate) fn windows(&self) -> impl Iterator<Item = WindowId> + '_ {
        self.added.keys().copied()
    }

    /// Exchanges the facts in the folded `counts` of `window`.
    pub(crate) fn apply(
        &self,
        window: WindowId,
        counts: &mut BTreeMap<Fact, i64>,
    ) -> Vec<SwapCount> {
        let index = CoverIndex::new(counts.keys());
        let mut old = Vec::new();
        counts.retain(|fact, count| {
            if matches!(fact, Fact::Cover(_)) || self.slot_of(fact).is_none() {
                return true;
            }
            match fact {
                _ if *count <= 0 => {}
                Fact::Run(run) => old.extend(index.exact_bands(run).into_iter().map(Fact::Band)),
                _ => old.push(*fact),
            }
            false
        });
        old.sort_unstable();
        old.dedup();
        let mut new = self.added.get(&window).cloned().unwrap_or_default();
        new.sort_unstable();
        new.dedup();
        let changes = self.count_changes(&old, &new);
        counts.extend(new.into_iter().map(|fact| (fact, 1)));
        changes
    }

    fn slot_of(&self, fact: &Fact) -> Option<usize> {
        let slot = (fact.subject(), fact.modality(), fact.slot());
        self.slots.get(&slot).copied()
    }

    /// Compares two ascending lists.
    fn count_changes(&self, old: &[Fact], new: &[Fact]) -> Vec<SwapCount> {
        let mut changes = vec![(0_u64, 0_u64); self.slots.len()];
        let mut note = |fact: &Fact, is_new: bool| {
            if let Some(change) = self.slot_of(fact).and_then(|i| changes.get_mut(i)) {
                let count = if is_new { &mut change.1 } else { &mut change.0 };
                *count = count.saturating_add(1);
            }
        };
        let (mut old, mut new) = (old.iter().peekable(), new.iter().peekable());
        loop {
            let order = match (old.peek(), new.peek()) {
                (None, None) => break,
                (Some(_), None) => Ordering::Less,
                (None, Some(_)) => Ordering::Greater,
                (Some(a), Some(b)) => a.cmp(b),
            };
            let gone = old.next_if(|_| order.is_le());
            let come = new.next_if(|_| order.is_ge());
            match (gone, come) {
                (Some(fact), None) => note(fact, false),
                (None, Some(fact)) => note(fact, true),
                _ => {}
            }
        }
        let slots = self.slots.iter().filter_map(|(&slot, &i)| {
            let &(retracted, added) = changes.get(i)?;
            (retracted > 0 || added > 0).then_some(SwapCount {
                slot,
                retracted,
                added,
            })
        });
        slots.collect()
    }
}
