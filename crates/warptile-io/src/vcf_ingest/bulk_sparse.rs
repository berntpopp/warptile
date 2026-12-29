//! Hom-ref stretches of genotype-only lines.
//!
//! Most cells of a population `VCF` are `0|0`, and only the others are listed. A sample's hom-ref
//! stretches between them are applied as whole runs, so the work follows the number of non-reference
//! calls instead of the number of cells.

use std::ops::Range;

use warptile_capsule::WarpCapsuleData;
use warptile_core::WINDOW_SIZE_BP;

use super::bulk::ParsedLine;
use super::bulk_runs::CallabilityRun;
use super::site::SiteContext;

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
        self.extend_blocks(lines, range, &mut capsule.ref_blocks, run);
    }

    /// Same as [`Self::extend`] writing directly into a [`Vec<ReferenceBlockInterval>`] (#69).
    pub(super) fn extend_blocks(
        &self,
        lines: &[ParsedLine<'_>],
        range: Range<usize>,
        blocks: &mut Vec<warptile_core::ReferenceBlockInterval>,
        run: &mut CallabilityRun,
    ) {
        let mut at = range.start;
        while at < range.end {
            let Some(line) = lines.get(at) else { return };
            let Some(usual) = line.usual else { return };
            run.push_call_blocks(&line.site, usual, blocks, |_| false);
            let last = self.last.get(at).copied().unwrap_or(at).min(range.end - 1);
            let gap = self.gaps.get(last) > self.gaps.get(at);
            if last > at
                && let Some(end) = lines.get(last)
                && run.jump_blocks(&end.site, gap, blocks)
            {
                at = last;
            }
            at = at.saturating_add(1);
        }
    }
}

/// Whether a hom-ref run at `prev` always continues at `next`; the value tells if a gap is bridged.
fn link_gap(prev: &ParsedLine<'_>, next: &ParsedLine<'_>, bridge: bool) -> Option<bool> {
    let own_position = |site: &SiteContext| site.call_positions.as_slice() == [site.pos_0based];
    let (a, b) = (&prev.site, &next.site);
    if prev.usual? != next.usual?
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
