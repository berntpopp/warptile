//! Exchanges all facts of some callset slots while their stripe is compacted.
//!
//! The log would need a record for every fact that goes or comes, and a pass over the tiles to find
//! those that go. A compaction reads and writes every tile anyway.

use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap};

use warptile_core::{CoreError, GlobalSubjectId, ModalitySlot, WindowId};

use crate::facts::{BandFact, Fact, SlotKind, WindowFact};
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

/// Facts of one callset in one window. Nearly all are bands, for each of which a [`Fact`] would take
/// four times the memory.
#[derive(Debug, Clone, Default)]
struct FactGroup {
    bands: Vec<BandFact>,
    others: Vec<Fact>,
}

impl FactGroup {
    fn iter(&self) -> impl Iterator<Item = Fact> + '_ {
        let bands = self.bands.iter().map(|band| Fact::Band(*band));
        bands.chain(self.others.iter().copied())
    }
}

/// All facts of one callset, while many callsets wait for one commit.
#[derive(Debug, Default)]
pub(crate) struct CallsetFacts(Vec<(WindowId, FactGroup)>);

impl CallsetFacts {
    /// Packs `facts`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a run, whose covers would be missing.
    pub(crate) fn new(facts: BTreeSet<WindowFact>) -> Result<Self, CoreError> {
        let mut out: Vec<(WindowId, FactGroup)> = Vec::new();
        for (window, fact) in facts {
            if out.last().is_none_or(|(last, _)| *last != window) {
                if let Some((_, full)) = out.last_mut() {
                    full.bands.shrink_to_fit();
                    full.others.shrink_to_fit();
                }
                out.push((window, FactGroup::default()));
            }
            let Some((_, group)) = out.last_mut() else {
                continue;
            };
            match fact {
                Fact::Band(band) => group.bands.push(band),
                Fact::Run(_) | Fact::Cover(_) => {
                    return Err(CoreError::Codec(
                        "hom-ref runs of a bulk load must be expanded to their lines".to_owned(),
                    ));
                }
                other => group.others.push(other),
            }
        }
        Ok(Self(out))
    }

    pub(crate) fn len(&self) -> usize {
        let groups = self.0.iter();
        groups.map(|(_, g)| g.bands.len() + g.others.len()).sum()
    }

    /// Memory that the facts take.
    pub(crate) fn bytes(&self) -> usize {
        let groups = self.0.iter();
        groups
            .map(|(_, group)| {
                size_of::<(WindowId, FactGroup)>()
                    + size_of_val(group.bands.as_slice())
                    + size_of_val(group.others.as_slice())
            })
            .sum()
    }

    pub(crate) fn unpack(&self) -> BTreeSet<WindowFact> {
        let groups = self.0.iter();
        groups
            .flat_map(|(window, group)| group.iter().map(|fact| (*window, fact)))
            .collect()
    }
}

/// New facts of some slots of one stripe.
#[derive(Debug, Default)]
pub(crate) struct SlotSwaps {
    slots: HashMap<SlotKey, usize>,
    added: BTreeMap<WindowId, Vec<FactGroup>>,
}

impl SlotSwaps {
    /// Gives `slot` the facts `facts` instead of all that it has.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] for a slot that was added before.
    pub(crate) fn add(&mut self, slot: SlotKey, facts: CallsetFacts) -> Result<(), CoreError> {
        let next = self.slots.len();
        if self.slots.insert(slot, next).is_some() {
            return Err(CoreError::Storage(format!(
                "two callsets of subject {} for one technology cannot both become current",
                slot.0.0
            )));
        }
        for (window, group) in facts.0 {
            self.added.entry(window).or_default().push(group);
        }
        Ok(())
    }

    /// Those whose slots get other facts.
    pub(crate) fn subjects(&self) -> impl Iterator<Item = GlobalSubjectId> + '_ {
        self.slots.keys().map(|(subject, ..)| *subject)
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
        let added = self.added.get(&window);
        let added = added.into_iter().flatten().flat_map(FactGroup::iter);
        let mut new: Vec<Fact> = added.collect();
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
