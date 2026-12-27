//! Runs of callsets, a page of them, and their number, see [`crate::callset_table`].

use std::collections::BTreeMap;

use smallvec::SmallVec;
use warptile_core::{BlobPackId, CAPSULES_PER_BLOB_PACK, CallsetId, GlobalSubjectId, PackSlot};

use crate::blob_pack::CapsuleLocation;
use crate::callset_stored::SubjectRun;
use crate::manifest::CallsetDescriptor;
use crate::model::CallsetStatus;

/// Page of a callset is its id shifted by this.
pub const CS_BUCKET_SHIFT: u32 = 16;
/// Callsets in one page.
pub const CALLSETS_PER_PAGE: u32 = 1 << CS_BUCKET_SHIFT;
/// Subjects that share one entry of the index of a page, as a shift.
pub(crate) const CHUNK_SHIFT: u32 = 8;
/// Subjects per stripe, as a shift.
pub(crate) const STRIPE_SHIFT: u32 = 16;

/// `first` and the `len - 1` callsets that follow it regularly, see [`following`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Run {
    pub(crate) first: CallsetDescriptor,
    pub(crate) len: u32,
}

/// The descriptor `steps` after `first` in a run: the ids, the subjects, the places in the packs and
/// the callsets that replaced them ascend, and everything else is equal.
pub(crate) fn following(first: &CallsetDescriptor, steps: u32) -> Option<CallsetDescriptor> {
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
    pub(crate) runs: BTreeMap<u16, Run>,
    /// Runs that have a subject of a chunk of subjects.
    pub(crate) chunks: BTreeMap<u64, SmallVec<[u16; 4]>>,
}

pub(crate) fn chunks_of(run: &Run) -> std::ops::RangeInclusive<u64> {
    let first = run.first.subject.0;
    let last = first.saturating_add(u64::from(run.len.saturating_sub(1)));
    (first >> CHUNK_SHIFT)..=(last >> CHUNK_SHIFT)
}

/// Page of a callset and its place there.
pub(crate) fn place_of(id: CallsetId) -> (u64, u16) {
    let place = u16::try_from(id.0 & u64::from(CALLSETS_PER_PAGE - 1)).unwrap_or(u16::MAX);
    (id.0 >> CS_BUCKET_SHIFT, place)
}

impl CallsetPage {
    pub(crate) fn put(&mut self, place: u16, run: Run) {
        for chunk in chunks_of(&run) {
            let runs = self.chunks.entry(chunk).or_default();
            if !runs.contains(&place) {
                runs.push(place);
            }
        }
        self.runs.insert(place, run);
    }

    pub(crate) fn take(&mut self, place: u16) -> Option<Run> {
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
    pub(crate) fn run_at(&self, place: u16) -> Option<(u16, &Run, u32)> {
        let (&start, run) = self.runs.range(..=place).next_back()?;
        let steps = u32::from(place - start);
        (steps < run.len).then_some((start, run, steps))
    }

    pub(crate) fn get(&self, place: u16) -> Option<CallsetDescriptor> {
        let (_, run, steps) = self.run_at(place)?;
        following(&run.first, steps)
    }

    pub(crate) fn remove(&mut self, place: u16) -> Option<CallsetDescriptor> {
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

    pub(crate) fn insert(&mut self, place: u16, desc: CallsetDescriptor) {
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
    pub(crate) fn extend(&mut self, start: u16) {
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

    pub(crate) fn callsets(&self) -> impl Iterator<Item = CallsetDescriptor> {
        self.runs
            .values()
            .flat_map(|run| (0..run.len).filter_map(|steps| following(&run.first, steps)))
    }
}

/// Numbers of callsets.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct Totals {
    pub(crate) total: u64,
    pub(crate) active: u64,
    pub(crate) kept: u64,
    /// Lowest ingest rules of the active ones.
    pub(crate) oldest: Option<u16>,
}

impl Totals {
    pub(crate) fn of<'a>(runs: impl Iterator<Item = &'a Run>) -> Self {
        let mut out = Self::default();
        for run in runs {
            let len = u64::from(run.len);
            out.total = out.total.saturating_add(len);
            match run.first.status {
                CallsetStatus::Active => {
                    out.active = out.active.saturating_add(len);
                    out.oldest = lower(out.oldest, Some(run.first.ingest_rules));
                }
                CallsetStatus::Kept => out.kept = out.kept.saturating_add(len),
                _ => {}
            }
        }
        out
    }
}

pub(crate) fn lower(a: Option<u16>, b: Option<u16>) -> Option<u16> {
    match (a, b) {
        (Some(a), Some(b)) => Some(a.min(b)),
        (a, b) => a.or(b),
    }
}

/// Run of a loaded page as far as its subjects are in `stripe`.
pub(crate) fn in_stripe(run: &Run, stripe: u64) -> Option<SubjectRun> {
    let (first, last) = (run.first.subject.0, u64::from(run.len).checked_sub(1)?);
    let start = stripe << STRIPE_SHIFT;
    let end = start.saturating_add((1 << STRIPE_SHIFT) - 1);
    let from = first.max(start);
    let to = first.saturating_add(last).min(end);
    let len = to.checked_sub(from)?.saturating_add(1);
    Some(SubjectRun {
        subject: from,
        callset: run
            .first
            .callset_id
            .0
            .saturating_add(from.saturating_sub(first)),
        len: u32::try_from(len).ok()?,
    })
}
