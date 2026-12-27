//! Positions that the lines of a window cover, and the runs of them in which a sample is called.

use warptile_catalog::{CoverFact, Fact};
use warptile_core::{ModalitySlot, SubjectStripeId};

use super::bulk::ParsedLine;

/// Sorted positions the lines of a window say something about.
pub(super) struct Coverage {
    positions: Vec<u32>,
    /// Number of lines per position.
    lines: Vec<u32>,
}

impl Coverage {
    pub(super) fn new(lines: &[ParsedLine<'_>]) -> Self {
        let mut all: Vec<u32> = lines
            .iter()
            .flat_map(|l| l.site.call_positions.iter().copied())
            .collect();
        all.sort_unstable();
        let groups = all.chunk_by(|a, b| a == b);
        let (positions, lines) = groups
            .filter_map(|g| Some((*g.first()?, u32::try_from(g.len()).ok()?)))
            .unzip();
        Self { positions, lines }
    }

    /// Runs of positions without the ones at which all lines are in `missing`, which holds one
    /// sorted entry per line and position.
    pub(super) fn runs(&self, missing: &[u32]) -> Vec<(u32, u32)> {
        // Only the few positions in `missing` can end a run.
        let mut runs = Vec::new();
        let mut rest = self.positions.as_slice();
        let mut rest_lines = self.lines.as_slice();
        for same in missing.chunk_by(|a, b| a == b) {
            let Some(pos) = same.first() else { continue };
            let before = rest.partition_point(|p| p < pos);
            let lines = rest_lines.get(before).copied().unwrap_or(u32::MAX);
            if rest.get(before) != Some(pos) || u32::try_from(same.len()).is_ok_and(|n| n < lines) {
                continue;
            }
            runs.extend(run_over(rest.get(..before)));
            rest = rest.get(before + 1..).unwrap_or(&[]);
            rest_lines = rest_lines.get(before + 1..).unwrap_or(&[]);
        }
        runs.extend(run_over(Some(rest)));
        runs
    }

    pub(super) fn facts(&self, stripe: SubjectStripeId, modality: ModalitySlot) -> Vec<Fact> {
        let touching = self.positions.chunk_by(|a, b| a.saturating_add(1) == *b);
        touching
            .filter_map(|g| Some((*g.first()?, g.last()?.saturating_add(1))))
            .map(|(start, end)| Fact::Cover(CoverFact::new(stripe, modality, start, end)))
            .collect()
    }
}

/// The interval from the first to the last of `positions`.
fn run_over(positions: Option<&[u32]>) -> Option<(u32, u32)> {
    let positions = positions?;
    Some((*positions.first()?, positions.last()?.saturating_add(1)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn runs_end_only_where_all_lines_are_missing() {
        let (positions, lines) = (vec![3, 4, 9, 10], vec![1, 2, 1, 1]);
        let coverage = Coverage { positions, lines };
        // Every choice of up to two missing entries per position.
        for choice in 0..3_u32.pow(4) {
            let missing_at = |i: u32| choice / 3_u32.pow(i) % 3;
            let mut missing = Vec::new();
            let mut expected: Vec<(u32, u32)> = Vec::new();
            let mut open = false;
            let all = coverage.positions.iter().zip(&coverage.lines);
            for (i, (&pos, &lines)) in (0..).zip(all) {
                missing.extend((0..missing_at(i)).map(|_| pos));
                let called = missing_at(i) < lines;
                match expected.last_mut().filter(|_| open) {
                    Some(run) if called => run.1 = pos + 1,
                    None if called => expected.push((pos, pos + 1)),
                    _ => {}
                }
                open = called;
            }
            assert_eq!(coverage.runs(&missing), expected, "{missing:?}");
        }
    }
}
