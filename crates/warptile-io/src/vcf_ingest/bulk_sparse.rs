//! Sample columns of genotype-only lines.
//!
//! Most cells of a population `VCF` are `0|0`. Such a line is scanned once for the cells that are
//! something else. A sample's hom-ref stretches between them are then applied as whole runs, so
//! the work follows the number of non-reference calls instead of the number of cells.

use std::ops::Range;

use warptile_capsule::WarpCapsuleData;
use warptile_core::{CoreError, WINDOW_SIZE_BP};

use super::VcfIngestOptions;
use super::bulk::ParsedLine;
use super::bulk_runs::{CallabilityRun, RefEvidence};
use super::coded_cells::CodedCells;
use super::gt_cells::{GtCell, scan_gt_cells};
use super::record::ploidy_override;
use super::site::SiteContext;

/// Bytes of one `a|b` cell with its tab.
const CELL: usize = 4;
/// Cells compared at once while scanning.
const BLOCK: usize = 16;

/// Sample columns of one line.
pub(super) enum SampleCells<'a> {
    Split(Vec<&'a str>),
    Coded(CodedCells<'a>),
    /// Every column has exactly three bytes.
    Fixed(&'a str),
    /// Cells that are not listed are `0|0` if `ref_phased` is set, else `0/0`.
    Listed {
        cells: Vec<GtCell>,
        ref_phased: bool,
    },
}

impl<'a> SampleCells<'a> {
    pub(super) fn split(tail: Option<&'a str>) -> Self {
        Self::Split(tail.map_or_else(Vec::new, |tail| tail.split('\t').collect()))
    }

    /// Checks the number of columns, where the scan has not done so.
    pub(super) fn expect_count(&self, expected: usize) -> Result<(), CoreError> {
        let count = match self {
            Self::Split(cells) => cells.len(),
            Self::Coded(cells) => cells.len(),
            Self::Fixed(_) | Self::Listed { .. } => return Ok(()),
        };
        if count == expected {
            return Ok(());
        }
        Err(CoreError::Codec(format!(
            "{count} sample columns, but the header names {expected}"
        )))
    }

    pub(super) fn get(&self, sample: usize) -> Option<&str> {
        match self {
            Self::Split(cells) => cells.get(sample).copied(),
            Self::Coded(cells) => cells.get(sample),
            Self::Fixed(tail) => {
                let start = sample.checked_mul(CELL)?;
                tail.get(start..start.checked_add(CELL - 1)?)
            }
            Self::Listed { cells, ref_phased } => {
                let sample = u32::try_from(sample).ok()?;
                let found = cells.binary_search_by_key(&sample, |c| c.sample);
                let cell = found.ok().and_then(|i| cells.get(i));
                Some(cell.map_or(if *ref_phased { "0|0" } else { "0/0" }, GtCell::text))
            }
        }
    }
}

/// A line whose unlisted cells are all plain diploid hom-ref calls of equal evidence and phase.
pub(super) struct SparseLine {
    pub(super) evidence: RefEvidence,
    /// Ascending sample indices of all other cells.
    pub(super) others: Vec<u32>,
}

/// Whether the first diploid hom-ref cell is `0|0`. Cells with the other separator are listed.
pub(super) fn first_ref_phased(mut cells: impl Iterator<Item = [u8; 3]>) -> bool {
    cells.find_map(|cell| match cell {
        [b'0', sep @ (b'|' | b'/'), b'0'] => Some(sep == b'|'),
        _ => None,
    }) != Some(false)
}

/// Samples whose cell is not the usual hom-ref call, and whether that is `0|0` rather than `0/0`.
/// `None` unless `tail` is `expected` three-byte cells.
pub(super) fn scan_fixed_cells(tail: &str, expected: usize) -> Option<(Vec<u32>, bool)> {
    let bytes = tail.as_bytes();
    if expected == 0 || bytes.len() != expected.checked_mul(CELL)?.checked_sub(1)? {
        return None;
    }
    let texts = bytes.chunks(CELL).map(|c| c.first_chunk::<3>());
    let phased = first_ref_phased(texts.map_while(Option::<&[u8; 3]>::copied));
    let separator = if phased { b'|' } else { b'/' };
    let plain = [b'0', separator, b'0', b'\t'].repeat(BLOCK);
    let mut others = Vec::new();
    let mut sample = 0_u32;
    for block in bytes.chunks(CELL * BLOCK) {
        if plain.as_slice() == block {
            sample = sample.checked_add(u32::try_from(BLOCK).ok()?)?;
            continue;
        }
        for cell in block.chunks(CELL) {
            match cell {
                [b'0', sep, b'0'] | [b'0', sep, b'0', b'\t'] if *sep == separator => {}
                [a, b, c] | [a, b, c, b'\t'] if ![a, b, c].contains(&&b'\t') => others.push(sample),
                _ => return None,
            }
            sample = sample.checked_add(1)?;
        }
    }
    Some((others, phased))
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

/// Compact cells of a line whose plain diploid calls follow the standard ploidy and pass every
/// quality filter; `None` for all other lines.
pub(super) fn list_cells(
    site: &SiteContext,
    tail: &str,
    expected: usize,
    options: &VcfIngestOptions,
) -> Result<Option<(SampleCells<'static>, SparseLine)>, CoreError> {
    let ploidy = ploidy_override(site, 2)?;
    let evidence = RefEvidence::new(None, site.info_dp, ploidy, options);
    if ploidy.is_some() || site.gvcf_non_ref.is_some() || !evidence.is_high_pass() {
        return Ok(None);
    }
    let Some((cells, ref_phased)) = scan_gt_cells(tail, expected, site.alts.len()) else {
        return Ok(None);
    };
    let sparse = SparseLine {
        evidence: evidence.with_phased(ref_phased),
        others: Vec::new(),
    };
    Ok(Some((SampleCells::Listed { cells, ref_phased }, sparse)))
}
