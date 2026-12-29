//! Union of the planes of disjoint sets of subjects, without the intervals they were built from.
//!
//! The result equals the plane built from the intervals of both sides, so a store that grows in
//! steps ends up with the same bytes as one that is written at once.

use crate::RoaringBitmap as Bitmap;
use warptile_core::WINDOW_SIZE_BP;

use super::spanning::SpanningDeletionPlane;
use super::timeline::{
    PlaneTransition, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, Timeline, empty_planes, xor_planes,
};
use super::{BsiSubBlock, ComplementBsiWindow, block_coverage, next_covered_table};

impl Timeline {
    /// `true` if some subject has a state somewhere.
    fn has_state(&self) -> bool {
        let filled = |planes: &[Bitmap; 2]| planes.iter().any(|p| !p.is_empty());
        self.checkpoints.iter().any(filled) || self.transitions.iter().any(|t| !t.is_empty())
    }

    /// Window offsets at which some subject has a state.
    fn evidence(&self) -> Bitmap {
        let mut offsets = Bitmap::new();
        let mut block_start = 0_u32;
        for (checkpoint, transitions) in self.checkpoints.iter().zip(&self.transitions) {
            let mut state = checkpoint.clone();
            let mut from = block_start;
            let mut add = |state: &[Bitmap; 2], from: u32, to: u32| {
                if state.iter().any(|p| !p.is_empty()) {
                    offsets.add_range(from..to);
                }
            };
            for t in transitions {
                let at = u32::from(t.offset);
                add(&state, from, at);
                xor_planes(&mut state, &t.delta);
                from = at;
            }
            block_start += SUBBLOCK_SIZE_BP;
            add(&state, from, block_start);
        }
        offsets
    }

    /// The same states for the coverage `all` instead of `own`, which is a part of it: nobody has a
    /// state at the added offsets, and states change at offsets of `all` only.
    fn with_coverage(&self, own: &Bitmap, all: &Bitmap) -> Self {
        let next = next_covered_table(all);
        let next = |offset: u32| {
            let at = usize::try_from(offset).ok().and_then(|i| next.get(i));
            at.copied().unwrap_or(WINDOW_SIZE_BP)
        };
        let block_starts = (0..WINDOW_SIZE_BP).step_by(4096);
        let mut places: Vec<u32> = block_starts.map(next).collect();
        let changes = self.transitions.iter().flatten();
        places.extend(changes.map(|t| next(u32::from(t.offset))));
        let mut was_own = true;
        for offset in all.iter() {
            let is_own = own.contains(offset);
            if is_own != was_own {
                places.push(offset);
            }
            was_own = is_own;
        }
        places.sort_unstable();
        places.dedup();

        let mut out = Self {
            checkpoints: Vec::with_capacity(SUBBLOCKS_PER_WINDOW),
            transitions: Vec::with_capacity(SUBBLOCKS_PER_WINDOW),
        };
        let mut places = places
            .into_iter()
            .filter(|at| *at < WINDOW_SIZE_BP)
            .peekable();
        let mut current = empty_planes();
        let mut block_start = 0_u32;
        for (checkpoint, transitions) in self.checkpoints.iter().zip(&self.transitions) {
            let block_end = block_start + SUBBLOCK_SIZE_BP;
            let mut stored = checkpoint.clone();
            let mut later = transitions.iter().peekable();
            let mut kept: Vec<PlaneTransition> = Vec::new();
            let mut start_state = None;
            while let Some(at) = places.next_if(|at| *at < block_end) {
                while let Some(t) = later.next_if(|t| u32::from(t.offset) <= at) {
                    xor_planes(&mut stored, &t.delta);
                }
                if at > block_start && start_state.is_none() {
                    start_state = Some(current.clone());
                }
                let wanted = if own.contains(at) {
                    stored.clone()
                } else {
                    empty_planes()
                };
                let mut delta = std::mem::replace(&mut current, wanted);
                xor_planes(&mut delta, &current);
                if at > block_start
                    && delta.iter().any(|d| !d.is_empty())
                    && let Ok(offset) = u16::try_from(at)
                {
                    for plane in &mut delta {
                        plane.run_optimize();
                    }
                    kept.push(PlaneTransition { offset, delta });
                }
            }
            out.checkpoints
                .push(start_state.unwrap_or_else(|| current.clone()));
            out.transitions.push(kept);
            block_start = block_end;
        }
        out
    }

    /// Union with the states of other subjects.
    fn unite(self, other: Self) -> Self {
        let checkpoints = self.checkpoints.into_iter().zip(other.checkpoints);
        let transitions = self.transitions.into_iter().zip(other.transitions);
        Self {
            checkpoints: checkpoints.map(|(a, b)| unite_planes(a, &b)).collect(),
            transitions: transitions.map(|(a, b)| unite_transitions(a, b)).collect(),
        }
    }
}

fn unite_planes(mut planes: [Bitmap; 2], other: &[Bitmap; 2]) -> [Bitmap; 2] {
    for (plane, more) in planes.iter_mut().zip(other) {
        plane.or_inplace(more);
    }
    planes
}

fn unite_transitions(a: Vec<PlaneTransition>, b: Vec<PlaneTransition>) -> Vec<PlaneTransition> {
    if a.is_empty() {
        return b;
    }
    let mut out = Vec::with_capacity(a.len().max(b.len()));
    let mut b = b.into_iter().peekable();
    for t in a {
        while let Some(earlier) = b.next_if(|other| other.offset < t.offset) {
            out.push(earlier);
        }
        out.push(match b.next_if(|other| other.offset == t.offset) {
            Some(same) => PlaneTransition {
                offset: t.offset,
                delta: unite_planes(t.delta, &same.delta),
            },
            None => t,
        });
    }
    out.extend(b);
    out
}

impl ComplementBsiWindow {
    /// Covered offsets of the window, `None` when all are.
    fn coverage(&self) -> Option<Bitmap> {
        if self.sub_blocks.iter().all(|b| b.covered.is_none()) {
            return None;
        }
        let mut offsets = Bitmap::new();
        for (block, start) in self.sub_blocks.iter().zip((0_u32..).step_by(4096)) {
            match &block.covered {
                Some(covered) => offsets.or_inplace(&covered.add_offset(i64::from(start))),
                None => offsets.add_range(start..start + SUBBLOCK_SIZE_BP),
            }
        }
        Some(offsets)
    }

    fn into_timeline(self) -> Timeline {
        let active = &self.active;
        let blocks = self.sub_blocks.into_iter();
        let (checkpoints, transitions) = blocks
            .map(|block| (block.raw_checkpoint(active), block.transitions))
            .unzip();
        Timeline {
            checkpoints,
            transitions,
        }
    }

    /// Whether [`Self::unite`] can add other subjects: the whole window is in scope.
    #[must_use]
    pub fn is_whole(&self) -> bool {
        self.sub_blocks.len() == SUBBLOCKS_PER_WINDOW && self.sub_blocks.iter().all(|b| b.present)
    }

    /// The plane of the subjects of both sides, or `None` if they share a subject or a part of the
    /// window is out of scope.
    #[must_use]
    pub fn unite(self, other: Self) -> Option<Self> {
        if !self.is_whole() || !other.is_whole() || self.active.intersect(&other.active) {
            return None;
        }
        let active = self.active.or(&other.active);
        let coverages = [self.coverage(), other.coverage()];
        let mut sides = [self.into_timeline(), other.into_timeline()];
        // Without a state, coverage says nothing.
        let mut pairs = sides.iter().zip(&coverages);
        let partly = pairs.any(|(side, covered)| covered.is_some() && side.has_state());
        let mut coverage = None;
        if partly {
            let evidence = |(side, covered): (&Timeline, Option<Bitmap>)| {
                let is_partly = covered.is_some();
                (covered.unwrap_or_else(|| side.evidence()), is_partly)
            };
            let own = sides.iter().zip(coverages).map(evidence);
            let own: Vec<(Bitmap, bool)> = own.collect();
            let all = own.iter().fold(Bitmap::new(), |all, (c, _)| all.or(c));
            for (side, (covered, is_partly)) in sides.iter_mut().zip(&own) {
                if !is_partly || *covered != all {
                    *side = side.with_coverage(covered, &all);
                }
            }
            coverage = Some(all);
        }
        let [a, b] = sides;
        let timeline = a.unite(b);
        let blocks = timeline.checkpoints.into_iter().zip(timeline.transitions);
        let sub_blocks = blocks
            .zip((0_u32..).step_by(4096))
            .map(|((checkpoint, transitions), start)| {
                let covered = coverage.as_ref().and_then(|c| block_coverage(c, start));
                BsiSubBlock::from_raw(true, checkpoint, transitions, &active, covered)
            })
            .collect();
        Some(Self { active, sub_blocks })
    }
}

impl SpanningDeletionPlane {
    /// The plane of the subjects of both sides, which must not share any.
    #[must_use]
    pub fn unite(self, other: Self) -> Self {
        let timeline = |plane: Self| Timeline {
            checkpoints: plane.checkpoints,
            transitions: plane.transitions,
        };
        let united = timeline(self).unite(timeline(other));
        Self {
            checkpoints: united.checkpoints,
            transitions: united.transitions,
        }
    }
}

#[cfg(test)]
#[path = "unite_tests.rs"]
mod tests;
