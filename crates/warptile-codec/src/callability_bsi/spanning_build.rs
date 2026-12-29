//! Builds a [`SpanningDeletionPlane`] from the deletions of single subjects and of many alike.

use std::collections::BTreeSet;

use crate::RoaringBitmap as Bitmap;
use rayon::prelude::*;
use warptile_core::{
    CoreError, LocalSubjectId, SpanningDeletionInterval, WINDOW_SIZE_BP, WindowId,
};

use super::spanning::{STATE_HET, STATE_HOM, SpanningDeletionPlane};
use super::timeline::{Delta, Segment, Timeline, deltas_of, empty_planes, xor_planes};
use super::{clip_interval_to_window, resolve_segments};

/// Builder collecting per-subject spanning-deletion intervals for one window.
#[derive(Debug, Clone)]
pub struct SpanningDeletionBuilder {
    window: WindowId,
    pieces: Vec<(u16, Segment)>,
    /// Spans of many subjects, none of whom is in `pieces`.
    shared: Vec<SharedSpan>,
}

/// The `[start, end)` span of a deletion that `subjects` have, all on two copies or all on one.
#[derive(Debug, Clone)]
struct SharedSpan {
    start: u32,
    end: u32,
    is_hom: bool,
    subjects: Bitmap,
}

impl SpanningDeletionBuilder {
    /// Creates a builder for `window`.
    #[must_use]
    pub fn new(window: WindowId) -> Self {
        Self {
            window,
            pieces: Vec::new(),
            shared: Vec::new(),
        }
    }

    /// Adds a window-relative `[start, end)` span.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for ranges outside `[0, 65_536]`.
    pub fn add_offsets(
        &mut self,
        subject: LocalSubjectId,
        start: u32,
        end: u32,
        is_hom: bool,
    ) -> Result<(), CoreError> {
        if start > end || end > WINDOW_SIZE_BP {
            return Err(CoreError::InvalidInterval { start, end });
        }
        if start < end {
            let state = if is_hom { STATE_HOM } else { STATE_HET };
            self.pieces.push((subject.0, (start, end, state)));
        }
        Ok(())
    }

    /// Adds a window-relative `[start, end)` span of all `subjects`. None of them may have a span
    /// from [`Self::add_offsets`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for ranges outside `[0, 65_536]`.
    pub fn add_offsets_of_all(
        &mut self,
        subjects: Bitmap,
        (start, end): (u32, u32),
        is_hom: bool,
    ) -> Result<(), CoreError> {
        if start > end || end > WINDOW_SIZE_BP {
            return Err(CoreError::InvalidInterval { start, end });
        }
        if start < end && !subjects.is_empty() {
            self.shared.push(SharedSpan {
                start,
                end,
                is_hom,
                subjects,
            });
        }
        Ok(())
    }

    /// Adds a genomic spanning-deletion interval; returns `false` if it misses the window.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for `start > end`.
    pub fn add_interval(
        &mut self,
        subject: LocalSubjectId,
        interval: &SpanningDeletionInterval,
    ) -> Result<bool, CoreError> {
        if interval.contig != self.window.contig {
            return Ok(false);
        }
        match clip_interval_to_window(self.window, interval.start_0based, interval.end_0based_excl)?
        {
            Some((s, e)) => {
                self.add_offsets(subject, s, e, interval.is_hom)?;
                Ok(true)
            }
            None => Ok(false),
        }
    }

    /// Builds the plane.
    ///
    /// # Errors
    /// Returns an error if internal timeline invariants are violated.
    pub fn build(self) -> Result<SpanningDeletionPlane, CoreError> {
        let mut deltas = deltas_of(self.pieces, |pieces| {
            resolve_segments(pieces, |counts| {
                let het = counts.get(usize::from(STATE_HET)).copied().unwrap_or(0);
                let hom = counts.get(usize::from(STATE_HOM)).copied().unwrap_or(0);
                if hom > 0 || het >= 2 {
                    STATE_HOM
                } else if het == 1 {
                    STATE_HET
                } else {
                    0
                }
            })
        })?;
        if !self.shared.is_empty() {
            // Nobody is in both parts.
            deltas.extend(deltas_of_shared(self.shared));
            deltas.sort_by_key(|delta| delta.0);
            deltas.dedup_by(|next, delta| {
                let same = next.0 == delta.0;
                if same {
                    xor_planes(&mut delta.1, &next.1);
                }
                same
            });
        }
        let timeline = Timeline::from_deltas(deltas)?;
        Ok(SpanningDeletionPlane {
            checkpoints: timeline.checkpoints,
            transitions: timeline.transitions,
        })
    }
}

/// Who changes between no deletion, one and two at which position, given all their `spans`.
fn deltas_of_shared(mut spans: Vec<SharedSpan>) -> Vec<Delta> {
    spans.sort_unstable_by_key(|span| (span.start, span.end));
    let mut groups: Vec<Vec<SharedSpan>> = Vec::new();
    let mut until = 0;
    for span in spans {
        let end = span.end;
        match groups.last_mut().filter(|_| span.start <= until) {
            Some(group) => group.push(span),
            None => groups.push(vec![span]),
        }
        until = end.max(until);
    }
    groups
        .par_iter()
        .flat_map_iter(|group| deltas_of_group(group))
        .collect()
}

/// [`deltas_of_shared`] for spans that overlap or touch each other, by their start.
fn deltas_of_group(spans: &[SharedSpan]) -> Vec<Delta> {
    let edges = spans.iter().flat_map(|span| [span.start, span.end]);
    let edges: BTreeSet<u32> = edges.collect();
    let mut spans = spans.iter().peekable();
    let mut open: Vec<&SharedSpan> = Vec::new();
    let mut before = empty_planes();
    let deltas = edges.into_iter().map(|at| {
        open.retain(|span| span.end > at);
        while let Some(span) = spans.next_if(|span| span.start <= at) {
            open.push(span);
        }
        let [mut any, mut twice] = empty_planes();
        for span in &open {
            if span.is_hom {
                twice.or_inplace(&span.subjects);
            } else {
                twice.or_inplace(&any.and(&span.subjects));
            }
            any.or_inplace(&span.subjects);
        }
        let now = [any.andnot(&twice), twice];
        let mut delta = std::mem::replace(&mut before, now.clone());
        xor_planes(&mut delta, &now);
        (at, delta)
    });
    deltas
        .filter(|(_, delta)| delta.iter().any(|plane| !plane.is_empty()))
        .collect()
}
