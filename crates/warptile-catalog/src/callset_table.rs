//! All callsets of a store in little memory.
//!
//! Callsets that were read from one cohort file have ascending ids, subjects and places, and are
//! otherwise equal, so that a run of them needs one record. Runs are kept in pages of
//! [`CALLSETS_PER_PAGE`] callsets. A clone of the table shares the pages; a change copies the page it
//! concerns.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use smallvec::SmallVec;
use warptile_core::{BlobPackId, CAPSULES_PER_BLOB_PACK, CallsetId, GlobalSubjectId, PackSlot};

use crate::blob_pack::CapsuleLocation;
use crate::manifest::CallsetDescriptor;
use crate::model::CallsetStatus;

/// Page of a callset is its id shifted by this.
pub const CS_BUCKET_SHIFT: u32 = 16;
/// Callsets in one page.
pub const CALLSETS_PER_PAGE: u32 = 1 << CS_BUCKET_SHIFT;
/// Subjects that share one entry of the index of a page, as a shift.
const CHUNK_SHIFT: u32 = 8;
/// Chunks per subject stripe, as a shift.
const CHUNKS_PER_STRIPE_SHIFT: u32 = 16 - CHUNK_SHIFT;

/// `first` and the `len - 1` callsets that follow it regularly, see [`following`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Run {
    pub(crate) first: CallsetDescriptor,
    pub(crate) len: u32,
}

/// The descriptor `steps` after `first` in a run: the ids, the subjects, the places in the packs and
/// the callsets that replaced them ascend, and everything else is equal.
fn following(first: &CallsetDescriptor, steps: u32) -> Option<CallsetDescriptor> {
    let steps = u64::from(steps);
    let location = match first.location {
        None => None,
        Some(place) => {
            let per_pack = u64::from(CAPSULES_PER_BLOB_PACK);
            let slot = u64::from(place.slot.0).checked_add(steps)?;
            Some(CapsuleLocation {
                pack: BlobPackId(place.pack.0.checked_add(slot / per_pack)?),
                slot: PackSlot(u8::try_from(slot % per_pack).ok()?),
            })
        }
    };
    let status = match first.status {
        CallsetStatus::Replaced { by } => CallsetStatus::Replaced {
            by: CallsetId(by.0.checked_add(steps)?),
        },
        other => other,
    };
    Some(CallsetDescriptor {
        callset_id: CallsetId(first.callset_id.0.checked_add(steps)?),
        subject: GlobalSubjectId(first.subject.0.checked_add(steps)?),
        location,
        status,
        ..first.clone()
    })
}

/// Runs of one page by the place of their first callset in the page.
#[derive(Debug, Clone, Default)]
pub(crate) struct CallsetPage {
    runs: BTreeMap<u16, Run>,
    /// Runs that have a subject of a chunk of subjects.
    chunks: BTreeMap<u64, SmallVec<[u16; 4]>>,
}

fn chunks_of(run: &Run) -> std::ops::RangeInclusive<u64> {
    let first = run.first.subject.0;
    let last = first.saturating_add(u64::from(run.len.saturating_sub(1)));
    (first >> CHUNK_SHIFT)..=(last >> CHUNK_SHIFT)
}

/// Page of a callset and its place there.
fn place_of(id: CallsetId) -> (u64, u16) {
    let place = u16::try_from(id.0 & u64::from(CALLSETS_PER_PAGE - 1)).unwrap_or(u16::MAX);
    (id.0 >> CS_BUCKET_SHIFT, place)
}

impl CallsetPage {
    fn put(&mut self, place: u16, run: Run) {
        for chunk in chunks_of(&run) {
            let runs = self.chunks.entry(chunk).or_default();
            if !runs.contains(&place) {
                runs.push(place);
            }
        }
        self.runs.insert(place, run);
    }

    fn take(&mut self, place: u16) -> Option<Run> {
        let run = self.runs.remove(&place)?;
        for chunk in chunks_of(&run) {
            if let Some(runs) = self.chunks.get_mut(&chunk) {
                runs.retain(|p| *p != place);
                if runs.is_empty() {
                    self.chunks.remove(&chunk);
                }
            }
        }
        Some(run)
    }

    /// The run that contains `place`, with its own place and the steps from there.
    fn run_at(&self, place: u16) -> Option<(u16, &Run, u32)> {
        let (&start, run) = self.runs.range(..=place).next_back()?;
        let steps = u32::from(place - start);
        (steps < run.len).then_some((start, run, steps))
    }

    fn get(&self, place: u16) -> Option<CallsetDescriptor> {
        let (_, run, steps) = self.run_at(place)?;
        following(&run.first, steps)
    }

    fn remove(&mut self, place: u16) -> Option<CallsetDescriptor> {
        let (start, _, steps) = self.run_at(place)?;
        let run = self.take(start)?;
        let removed = following(&run.first, steps);
        let rest = run.len.saturating_sub(steps).saturating_sub(1);
        if rest > 0
            && let Some(first) = following(&run.first, steps.saturating_add(1))
        {
            self.put(place.saturating_add(1), Run { first, len: rest });
        }
        if steps > 0 {
            let first = run.first;
            self.put(start, Run { first, len: steps });
        }
        removed
    }

    fn insert(&mut self, place: u16, desc: CallsetDescriptor) {
        match self.get(place) {
            Some(known) if known == desc => return,
            Some(_) => {
                self.remove(place);
            }
            None => {}
        }
        let mut start = place;
        let mut run = Run {
            first: desc,
            len: 1,
        };
        let before = place.checked_sub(1).and_then(|p| self.run_at(p));
        if let Some((at, known, steps)) = before
            && steps.checked_add(1) == Some(known.len)
            && following(&known.first, known.len).as_ref() == Some(&run.first)
        {
            let after = place.checked_add(1).and_then(|p| self.runs.get(&p));
            let continues =
                after.is_some_and(|next| following(&run.first, 1).as_ref() == Some(&next.first));
            if !continues {
                self.extend(at);
                return;
            }
            if let Some(known) = self.take(at) {
                start = at;
                run = Run {
                    len: known.len.saturating_add(1),
                    ..known
                };
            }
        }
        if let Some(next) = place.checked_add(1)
            && let Some(after) = self.runs.get(&next)
            && following(&run.first, run.len).as_ref() == Some(&after.first)
            && let Some(after) = self.take(next)
        {
            run.len = run.len.saturating_add(after.len);
        }
        self.put(start, run);
    }

    /// Adds the callset after the run at `start` to it.
    fn extend(&mut self, start: u16) {
        let Some(run) = self.runs.get_mut(&start) else {
            return;
        };
        run.len = run.len.saturating_add(1);
        let chunk = *chunks_of(run).end();
        let runs = self.chunks.entry(chunk).or_default();
        if !runs.contains(&start) {
            runs.push(start);
        }
    }

    pub(crate) fn runs(&self) -> impl Iterator<Item = (u16, &Run)> {
        self.runs.iter().map(|(&place, run)| (place, run))
    }

    fn callsets(&self) -> impl Iterator<Item = CallsetDescriptor> {
        self.runs
            .values()
            .flat_map(|run| (0..run.len).filter_map(|steps| following(&run.first, steps)))
    }
}

/// Every callset of a store by its id, see the module documentation.
#[derive(Debug, Clone, Default)]
pub struct CallsetTable {
    pages: BTreeMap<u64, Arc<CallsetPage>>,
    /// Pages that have, or had, a callset of a subject in the stripe.
    stripes: BTreeMap<u64, BTreeSet<u64>>,
}

impl PartialEq for CallsetTable {
    fn eq(&self, other: &Self) -> bool {
        self.pages.len() == other.pages.len()
            && self.pages.iter().all(|(page, runs)| {
                let known = other.pages.get(page);
                known.is_some_and(|known| same_page(runs, known))
            })
    }
}

impl Eq for CallsetTable {}

/// The runs of a page are as long as possible, so equal content has equal runs.
fn same_page(a: &Arc<CallsetPage>, b: &Arc<CallsetPage>) -> bool {
    Arc::ptr_eq(a, b) || a.runs == b.runs
}

impl CallsetTable {
    /// Number of callsets.
    #[must_use]
    pub fn len(&self) -> u64 {
        self.runs().map(|run| u64::from(run.len)).sum()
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
        self.pages.get(&page)?.get(place)
    }

    /// Whether `id` is known.
    #[must_use]
    pub fn contains_key(&self, id: &CallsetId) -> bool {
        let (page, place) = place_of(*id);
        let page = self.pages.get(&page);
        page.is_some_and(|page| page.run_at(place).is_some())
    }

    /// Adds a callset, or replaces the one with the same id.
    pub fn insert(&mut self, desc: CallsetDescriptor) {
        let (page, place) = place_of(desc.callset_id);
        let stripe = desc.subject.0 >> (CHUNK_SHIFT + CHUNKS_PER_STRIPE_SHIFT);
        self.stripes.entry(stripe).or_default().insert(page);
        let runs = self.pages.entry(page).or_default();
        Arc::make_mut(runs).insert(place, desc);
    }

    /// Removes the callset `id`.
    pub fn remove(&mut self, id: &CallsetId) -> Option<CallsetDescriptor> {
        let (page, place) = place_of(*id);
        let runs = self.pages.get_mut(&page)?;
        let removed = Arc::make_mut(runs).remove(place);
        if runs.runs.is_empty() {
            self.pages.remove(&page);
        }
        removed
    }

    /// All callsets by ascending id.
    pub fn iter(&self) -> impl Iterator<Item = (CallsetId, CallsetDescriptor)> {
        let all = self.pages.values().flat_map(|page| page.callsets());
        all.map(|desc| (desc.callset_id, desc))
    }

    /// All callsets by ascending id.
    pub fn values(&self) -> impl Iterator<Item = CallsetDescriptor> {
        self.pages.values().flat_map(|page| page.callsets())
    }

    /// The highest id.
    #[must_use]
    pub fn last_id(&self) -> Option<CallsetId> {
        let run = self.pages.values().next_back()?.runs.values().next_back()?;
        following(&run.first, run.len.saturating_sub(1)).map(|desc| desc.callset_id)
    }

    /// Ids of the callsets of `subject`, ascending.
    #[must_use]
    pub fn of_subject(&self, subject: GlobalSubjectId) -> SmallVec<[CallsetId; 8]> {
        let mut out = SmallVec::new();
        let chunk = subject.0 >> CHUNK_SHIFT;
        let pages = self.stripes.get(&(chunk >> CHUNKS_PER_STRIPE_SHIFT));
        for page in pages.into_iter().flatten() {
            let Some(page) = self.pages.get(page) else {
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
        out.sort_unstable();
        out
    }

    /// Callsets of this table that `base` lacks or has differently.
    #[must_use]
    pub fn changed_since(&self, base: &Self) -> Vec<CallsetDescriptor> {
        let mut out = Vec::new();
        for (page, runs) in &self.pages {
            let known = base.pages.get(page);
            if known.is_some_and(|known| same_page(runs, known)) {
                continue;
            }
            let changed = runs.callsets().filter(|desc| {
                let (_, place) = place_of(desc.callset_id);
                known.and_then(|known| known.get(place)).as_ref() != Some(desc)
            });
            out.extend(changed);
        }
        out
    }

    /// The first callset and the length of ranges of callsets that differ only in ids, subjects,
    /// places in the packs and the callset that replaced them, ascending.
    pub fn ranges(&self) -> impl Iterator<Item = (&CallsetDescriptor, u32)> {
        self.runs().map(|run| (&run.first, run.len))
    }

    /// Number of callsets for which `holds`, which must not look at ids, subjects or places.
    pub(crate) fn count_if(&self, holds: impl Fn(&CallsetDescriptor) -> bool) -> u64 {
        let runs = self.runs().filter(|run| holds(&run.first));
        runs.map(|run| u64::from(run.len)).sum()
    }

    /// Runs of all pages, ascending. Everything but ids, subjects and places is equal in a run.
    pub(crate) fn runs(&self) -> impl Iterator<Item = &Run> {
        self.pages.values().flat_map(|page| page.runs.values())
    }

    pub(crate) fn page_ids(&self) -> impl Iterator<Item = u64> {
        self.pages.keys().copied()
    }

    pub(crate) fn page(&self, page: u64) -> Option<&CallsetPage> {
        self.pages.get(&page).map(Arc::as_ref)
    }

    /// Adds a run whose callsets are in one page and unknown so far.
    pub(crate) fn add_run(&mut self, run: Run) {
        let (page, place) = place_of(run.first.callset_id);
        for chunk in chunks_of(&run) {
            let stripe = chunk >> CHUNKS_PER_STRIPE_SHIFT;
            self.stripes.entry(stripe).or_default().insert(page);
        }
        Arc::make_mut(self.pages.entry(page).or_default()).put(place, run);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::collections::BTreeMap;

    use warptile_core::{ModalitySlot, PartitionKind};

    use super::*;

    fn desc(id: u64, subject: u64, status: CallsetStatus, place: Option<u64>) -> CallsetDescriptor {
        CallsetDescriptor {
            callset_id: CallsetId(id),
            subject: GlobalSubjectId(subject),
            modality: ModalitySlot::SrsWgs,
            partition: PartitionKind::GermlineDiploid,
            location: place.map(|n| CapsuleLocation {
                pack: BlobPackId(n / 64),
                slot: PackSlot(u8::try_from(n % 64).unwrap()),
            }),
            status,
            header_template_sha256: Some([7; 32]),
            ingest_rules: 1,
        }
    }

    #[test]
    fn a_cohort_is_one_run_per_page() {
        for place in [None, Some(60)] {
            let mut table = CallsetTable::default();
            for n in 0..200_000 {
                let place = place.map(|p| p + n);
                table.insert(desc(n + 1, n + 5, CallsetStatus::Active, place));
            }
            assert_eq!(table.len(), 200_000);
            assert_eq!(table.runs().count(), 4);
            assert_eq!(table.last_id(), Some(CallsetId(200_000)));
            let ids = table.of_subject(GlobalSubjectId(100_005));
            assert_eq!(ids.as_slice(), [CallsetId(100_001)]);
        }
    }

    /// Random changes, compared with a plain map after each of them.
    #[test]
    fn behaves_like_a_map() {
        let mut rng = fastrand::Rng::with_seed(5);
        for _ in 0..30 {
            let mut table = CallsetTable::default();
            let mut plain: BTreeMap<CallsetId, CallsetDescriptor> = BTreeMap::new();
            let base = u64::from(CALLSETS_PER_PAGE) - 20;
            let mut before = (table.clone(), plain.clone());
            for step in 0..400 {
                let id = base + rng.u64(0..40);
                if rng.u8(0..4) == 0 {
                    let id = CallsetId(id);
                    assert_eq!(table.remove(&id), plain.remove(&id));
                } else {
                    let status = match rng.u8(0..8) {
                        0 => CallsetStatus::Deleted,
                        1 => CallsetStatus::Replaced {
                            by: CallsetId(id + 100),
                        },
                        _ => CallsetStatus::Active,
                    };
                    let subject = if rng.u8(0..5) == 0 {
                        rng.u64(base..base + 40)
                    } else {
                        id
                    };
                    let place = (rng.u8(0..5) > 0).then_some(id);
                    let new = desc(id, subject, status, place);
                    table.insert(new.clone());
                    plain.insert(new.callset_id, new);
                }
                assert!(table.values().eq(plain.values().cloned()), "step {step}");
                assert_eq!(table.is_empty(), plain.is_empty());
                assert_eq!(table.last_id(), plain.keys().next_back().copied());
                for n in base..base + 41 {
                    assert_eq!(table.get(&CallsetId(n)).as_ref(), plain.get(&CallsetId(n)));
                    let of = plain.values().filter(|c| c.subject.0 == n);
                    let of: Vec<CallsetId> = of.map(|c| c.callset_id).collect();
                    assert_eq!(table.of_subject(GlobalSubjectId(n)).as_slice(), of);
                }
                if step % 50 == 0 {
                    let mut fresh = CallsetTable::default();
                    for c in plain.values() {
                        fresh.insert(c.clone());
                    }
                    assert_eq!(fresh, table);
                    let changed = plain.iter().filter(|(id, c)| before.1.get(id) != Some(c));
                    let changed: Vec<_> = changed.map(|(_, c)| c.clone()).collect();
                    assert_eq!(table.changed_since(&before.0), changed);
                    before = (table.clone(), plain.clone());
                }
            }
        }
    }
}
