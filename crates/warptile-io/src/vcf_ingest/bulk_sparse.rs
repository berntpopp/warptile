//! Sample columns of genotype-only lines.
//!
//! Most cells of a population `VCF` are `0|0`. Such a line is scanned once for the cells that are
//! something else. A sample's hom-ref stretches between them are then applied as whole runs, so
//! the work follows the number of non-reference calls instead of the number of cells.

use std::ops::Range;

use warptile_capsule::WarpCapsuleData;
use warptile_core::WINDOW_SIZE_BP;

use super::bulk::ParsedLine;
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::gt_cells::GtCell;
use super::site::SiteContext;

/// Bytes of one `a|b` cell with its tab.
const CELL: usize = 4;
/// Cells compared at once while scanning.
const BLOCK: usize = 16;

/// Sample columns of one line.
pub(super) enum SampleCells<'a> {
    Split(Vec<&'a str>),
    /// Every column has exactly three bytes.
    Fixed(&'a str),
    /// Cells that are not listed are `0|0` or `0/0`.
    Listed(Vec<GtCell>),
}

impl SampleCells<'_> {
    pub(super) fn get(&self, sample: usize) -> Option<&str> {
        match self {
            Self::Split(cells) => cells.get(sample).copied(),
            Self::Fixed(tail) => {
                let start = sample.checked_mul(CELL)?;
                tail.get(start..start.checked_add(CELL - 1)?)
            }
            Self::Listed(cells) => {
                let sample = u32::try_from(sample).ok()?;
                let found = cells.binary_search_by_key(&sample, |c| c.sample);
                Some(
                    found
                        .ok()
                        .and_then(|i| cells.get(i))
                        .map_or("0|0", GtCell::text),
                )
            }
        }
    }
}

/// A line whose unlisted cells are all plain diploid hom-ref calls of equal evidence.
pub(super) struct SparseLine {
    pub(super) evidence: RefEvidence,
    /// Ascending sample indices of all other cells.
    pub(super) others: Vec<u32>,
}

/// Samples whose cell is not `0|0` or `0/0`, or `None` unless `tail` is `expected` three-byte cells.
pub(super) fn scan_fixed_cells(tail: &str, expected: usize) -> Option<Vec<u32>> {
    let bytes = tail.as_bytes();
    if expected == 0 || bytes.len() != expected.checked_mul(CELL)?.checked_sub(1)? {
        return None;
    }
    let blocks = [*b"0|0\t", *b"0/0\t"].map(|cell| cell.repeat(BLOCK));
    let mut others = Vec::new();
    let mut sample = 0_u32;
    for block in bytes.chunks(CELL * BLOCK) {
        if blocks.iter().any(|b| b.as_slice() == block) {
            sample = sample.checked_add(u32::try_from(BLOCK).ok()?)?;
            continue;
        }
        for cell in block.chunks(CELL) {
            match cell {
                [b'0', b'|' | b'/', b'0'] | [b'0', b'|' | b'/', b'0', b'\t'] => {}
                [a, b, c] | [a, b, c, b'\t'] if ![a, b, c].contains(&&b'\t') => others.push(sample),
                _ => return None,
            }
            sample = sample.checked_add(1)?;
        }
    }
    Some(others)
}

/// How the hom-ref runs of consecutive sparse lines join.
pub(super) struct RefPlan {
    /// Last line reachable from each line by joining neighbours.
    last: Vec<usize>,
    /// Number of joins with a gap up to and including each line.
    gaps: Vec<u32>,
}

impl RefPlan {
    pub(super) fn new(lines: &[ParsedLine<'_>], bridge: bool) -> Self {
        let mut last: Vec<usize> = (0..lines.len()).collect();
        let mut gaps = Vec::with_capacity(lines.len());
        let mut joined = Vec::with_capacity(lines.len());
        let mut count = 0_u32;
        let mut previous: Option<&ParsedLine<'_>> = None;
        for line in lines {
            let link = previous.and_then(|prev| link_gap(prev, line, bridge));
            count = count.saturating_add(u32::from(link == Some(true)));
            gaps.push(count);
            joined.push(link.is_some());
            previous = Some(line);
        }
        let mut reach = lines.len().saturating_sub(1);
        for (idx, (slot, linked)) in last.iter_mut().zip(&joined).enumerate().rev() {
            *slot = reach;
            if !linked {
                reach = idx.saturating_sub(1);
            }
        }
        Self { last, gaps }
    }

    /// Applies the hom-ref calls of one sample at `range`, all sparse lines that do not list it.
    ///
    /// Same result as one [`CallabilityRun::push_call`] per line.
    pub(super) fn extend(
        &self,
        lines: &[ParsedLine<'_>],
        range: Range<usize>,
        capsule: &mut WarpCapsuleData,
        run: &mut CallabilityRun,
    ) {
        let mut at = range.start;
        while at < range.end {
            let Some(line) = lines.get(at) else { return };
            let Some(sparse) = &line.sparse else { return };
            run.push_call(&line.site, sparse.evidence, capsule, |_| false);
            let last = self.last.get(at).copied().unwrap_or(at).min(range.end - 1);
            let gap = self.gaps.get(last) > self.gaps.get(at);
            if last > at
                && let Some(end) = lines.get(last)
                && run.jump(&end.site, gap, capsule)
            {
                at = last;
            }
            at = at.saturating_add(1);
        }
    }
}

/// Whether a hom-ref run at `prev` always continues at `next`; the value tells if a gap is bridged.
fn link_gap(prev: &ParsedLine<'_>, next: &ParsedLine<'_>, bridge: bool) -> Option<bool> {
    let evidence = |line: &ParsedLine<'_>| line.sparse.as_ref().map(|s| s.evidence);
    let own_position = |site: &SiteContext| site.call_positions.as_slice() == [site.pos_0based];
    let (a, b) = (&prev.site, &next.site);
    if evidence(prev)? != evidence(next)?
        || a.contig != b.contig
        || b.pos_0based < a.pos_0based
        || !own_position(a)
        || !own_position(b)
    {
        return None;
    }
    let end = a.pos_0based.saturating_add(1);
    if b.pos_0based <= end {
        return Some(false);
    }
    let bridged = bridge
        && a.site_ordinal.saturating_add(1) >= b.site_ordinal
        && end >= b.bridge_floor
        && a.pos_0based / WINDOW_SIZE_BP == b.pos_0based / WINDOW_SIZE_BP;
    bridged.then_some(true)
}
