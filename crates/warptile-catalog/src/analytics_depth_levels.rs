//! How many levels of coverage each subject reaches at a position, as bit masks per stripe.
//!
//! A [`DepthFilter`](crate::DepthFilter) knows one level and makes genotypes missing. Here the level
//! is a property of its own, which conditions on genotypes can use.

use std::collections::BTreeMap;

use warptile_core::{CoreError, GlobalSubjectId, SubjectStripeId, WindowId};

/// Most levels of coverage.
pub const MAX_DEPTH_LEVELS: u8 = 15;

/// A position at which a track starts to reach another number of levels.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub struct DepthLevelChange {
    /// 0-based position from which on the change applies.
    pub pos: u32,
    /// Number of the track.
    pub track: u32,
    /// Number of levels reached from here on, at most [`MAX_DEPTH_LEVELS`].
    pub reached: u8,
}

type Read = dyn Fn(WindowId) -> Result<Vec<DepthLevelChange>, CoreError> + Send + Sync;

/// The coverage of subjects in levels. The caller chooses what depth each level stands for, and has
/// to number them alike for all tracks.
pub struct DepthLevels {
    track_of: BTreeMap<GlobalSubjectId, u32>,
    read: Box<Read>,
}

impl DepthLevels {
    /// `read` returns the changes of all tracks in a window, sorted. At the start of a window no
    /// track reaches any level. Subjects without a track have no coverage data.
    pub fn new(
        track_of: BTreeMap<GlobalSubjectId, u32>,
        read: impl Fn(WindowId) -> Result<Vec<DepthLevelChange>, CoreError> + Send + Sync + 'static,
    ) -> Self {
        Self {
            track_of,
            read: Box::new(read),
        }
    }
}

/// A set of coverage states: bit `n` for `n` levels reached, and the one after the last level for no
/// data.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct DepthStates(u32);

impl DepthStates {
    pub(crate) const NONE: Self = Self(0);

    /// Every state, as the number of levels reached.
    pub(crate) fn each() -> impl Iterator<Item = Option<u8>> {
        (0..=MAX_DEPTH_LEVELS).map(Some).chain([None])
    }

    pub(crate) fn with(self, reached: Option<u8>) -> Self {
        let bit = reached.map_or(MAX_DEPTH_LEVELS + 1, |r| r.min(MAX_DEPTH_LEVELS));
        Self(self.0 | 1 << bit)
    }

    fn contains(self, reached: Option<u8>) -> bool {
        self.with(reached) == self
    }
}

/// Words of a stripe's mask that are not empty.
type SparseMask = Vec<(usize, u64)>;

/// [`DepthLevels`] arranged by stripe.
pub(crate) struct IndexedLevels {
    read: Box<Read>,
    /// Subjects of each track.
    tracks: Vec<Vec<(SubjectStripeId, SparseMask)>>,
}

impl IndexedLevels {
    /// Keeps the subjects that `wanted` accepts.
    pub(crate) fn new(
        levels: DepthLevels,
        wanted: impl Fn(GlobalSubjectId) -> bool,
    ) -> Result<Self, CoreError> {
        let mut tracks: Vec<Vec<(SubjectStripeId, SparseMask)>> = Vec::new();
        // Subjects ascend, so that those of one stripe and one word follow each other.
        for (&subject, &track) in levels.track_of.iter().filter(|(s, _)| wanted(**s)) {
            let track = usize::try_from(track).map_err(|_| CoreError::IntegerOverflow {
                context: "coverage track",
            })?;
            if track >= tracks.len() {
                tracks.resize(track.saturating_add(1), Vec::new());
            }
            let Some(stripes) = tracks.get_mut(track) else {
                continue;
            };
            let (stripe, local) = (subject.stripe_id()?, subject.local_id().0);
            if stripes.last().is_none_or(|(last, _)| *last != stripe) {
                stripes.push((stripe, SparseMask::new()));
            }
            let (word, bit) = (usize::from(local >> 6), 1_u64 << (local & 63));
            if let Some((_, words)) = stripes.last_mut() {
                match words.last_mut() {
                    Some((last, bits)) if *last == word => *bits |= bit,
                    _ => words.push((word, bit)),
                }
            }
        }
        Ok(Self {
            read: levels.read,
            tracks,
        })
    }

    pub(crate) fn changes(&self, window: WindowId) -> Result<Vec<DepthLevelChange>, CoreError> {
        (self.read)(window)
    }
}

/// The subjects in each of some sets of states, at a position that moves through a window.
pub(crate) struct DepthCursor<'a> {
    tracks: &'a [Vec<(SubjectStripeId, SparseMask)>],
    changes: std::iter::Peekable<std::slice::Iter<'a, DepthLevelChange>>,
    /// Levels that each track reaches.
    reached: Vec<u8>,
    sets: &'a [DepthStates],
    /// One mask per set.
    masks: BTreeMap<SubjectStripeId, Vec<Vec<u64>>>,
}

impl<'a> DepthCursor<'a> {
    /// `live` are the stripes and their subjects.
    pub(crate) fn new<'l>(
        levels: &'a IndexedLevels,
        changes: &'a [DepthLevelChange],
        sets: &'a [DepthStates],
        live: impl Iterator<Item = (SubjectStripeId, &'l [u64])>,
    ) -> Self {
        let masks = live.map(|(stripe, live)| {
            let masks = sets.iter().map(|set| {
                if set.contains(None) {
                    live.to_vec()
                } else {
                    vec![0; live.len()]
                }
            });
            (stripe, masks.collect())
        });
        let mut out = Self {
            tracks: &levels.tracks,
            changes: changes.iter().peekable(),
            reached: vec![0; levels.tracks.len()],
            sets,
            masks: masks.collect(),
        };
        for track in 0..out.reached.len() {
            out.move_track(track, None, 0);
        }
        out
    }

    fn move_track(&mut self, track: usize, from: Option<u8>, to: u8) {
        for (stripe, words) in self.tracks.get(track).into_iter().flatten() {
            let masks = self.masks.get_mut(stripe).into_iter().flatten();
            for (mask, set) in masks.zip(self.sets) {
                let is_in = set.contains(Some(to));
                if is_in == set.contains(from) {
                    continue;
                }
                for &(word, bits) in words {
                    if let Some(word) = mask.get_mut(word) {
                        *word = if is_in { *word | bits } else { *word & !bits };
                    }
                }
            }
        }
    }

    /// Moves to `pos`. Positions must not descend.
    pub(crate) fn seek(&mut self, pos: u32) {
        while let Some(change) = self.changes.next_if(|c| c.pos <= pos) {
            let Ok(track) = usize::try_from(change.track) else {
                continue;
            };
            // Tracks without a subject of interest have no entry.
            if let Some(reached) = self.reached.get_mut(track) {
                let from = std::mem::replace(reached, change.reached);
                self.move_track(track, Some(from), change.reached);
            }
        }
    }

    /// Subjects of `stripe` in each set.
    pub(crate) fn masks(&self, stripe: SubjectStripeId) -> &[Vec<u64>] {
        self.masks.get(&stripe).map_or(&[], Vec::as_slice)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn masks_follow_shared_and_missing_tracks() {
        // Track 0 is shared by both stripes; subject 2 has track 2, and subject 3 none.
        let track_of = [(0, 0), (1, 0), (65_536 + 70, 0), (2, 2)];
        let track_of = track_of.map(|(s, t)| (GlobalSubjectId(s), t)).into();
        let levels = DepthLevels::new(track_of, |_| Ok(Vec::new()));
        let levels = IndexedLevels::new(levels, |_| true).unwrap();
        let change = |pos, track, reached| DepthLevelChange {
            pos,
            track,
            reached,
        };
        let changes = [change(5, 0, 2), change(5, 2, 1), change(9, 0, 0)];
        let two = DepthStates::NONE.with(Some(2));
        let sets = [two, two.with(Some(1)), DepthStates::NONE.with(None)];
        let live = [
            (SubjectStripeId(0), &[0b1111][..]),
            (SubjectStripeId(1), &[0, 64]),
        ];
        let mut cursor = DepthCursor::new(&levels, &changes, &sets, live.into_iter());
        for (pos, first, second) in [
            (4, [0, 0, 0b1000], [0, 0, 0]),
            (5, [0b11, 0b111, 0b1000], [64, 64, 0]),
            (8, [0b11, 0b111, 0b1000], [64, 64, 0]),
            (20, [0, 0b100, 0b1000], [0, 0, 0]),
        ] {
            cursor.seek(pos);
            let found = cursor.masks(SubjectStripeId(0));
            assert_eq!(found, first.map(|word| vec![word]));
            let found = cursor.masks(SubjectStripeId(1));
            assert_eq!(found, second.map(|word| vec![0, word]));
        }
    }
}
