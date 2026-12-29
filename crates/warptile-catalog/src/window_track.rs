//! How often an allele that nobody carries would be called at each position of a window.
//!
//! The counts of a site that a later batch brings for the first time depend on everybody who is
//! callable there. A summary keeps these numbers as a step function over the positions, which adds
//! up over stripes and batches, so that no stored genotypes have to be opened for new sites.

use std::collections::BTreeSet;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AssayScope, CoreError, ModalitySlot, PrecedenceOrder, SubjectStripeId, WindowId,
};
use warptile_stripe::callability::SUBBLOCKS_PER_WINDOW;
use warptile_stripe::{SitePlane, TileAllele};

use crate::facts::allele_scan_locus;
use crate::facts_runs::borders;
use crate::frame::{len_u64, to_usize};
use crate::query::QueryContext;
use crate::query_overlay::IntervalSweep;
use crate::query_region::{RegionSiteSummary, SiteCounts};
use crate::query_stripe::{ColdSection, ScanRequest, StripeScan};

const COLUMNS: usize = 4;

/// Callable subjects, allele number with `*`, copies of `*`, and subjects that are eligible for
/// Hardy-Weinberg statistics.
type Level = [u64; COLUMNS];
type Counts = [u64; SiteCounts::FIELDS];

const NOBODY: Level = [0; COLUMNS];

/// Step function over the positions of a window; nobody is callable before the first step.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(crate) struct CallableTrack {
    /// First position and level of each step, ascending. Neighbours differ.
    steps: Vec<(u32, Level)>,
}

impl CallableTrack {
    fn push(&mut self, pos: u32, level: Level) {
        if self.steps.last().map_or(NOBODY, |(_, l)| *l) != level {
            self.steps.push((pos, level));
        }
    }

    /// The integer fields of [`Self::counts_at`].
    pub(crate) fn levels_at(&self, pos: u32) -> Counts {
        self.counts_at(pos).counts()
    }

    /// Counts of an allele at `pos` that nobody carries.
    pub(crate) fn counts_at(&self, pos: u32) -> SiteCounts {
        let next = self.steps.partition_point(|(start, _)| *start <= pos);
        let step = next.checked_sub(1).and_then(|i| self.steps.get(i));
        let [callable, an, star, eligible] = step.map_or(NOBODY, |(_, level)| *level);
        SiteCounts {
            ac: 0,
            ac_pass: 0,
            an_non_star: an.saturating_sub(star),
            star_ac: star,
            callable_subjects: callable,
            carrier_subjects: 0,
            hom_alt_subjects: 0,
            hwe: [eligible, 0, 0],
            hwe_mid_p: warptile_core::popgen::hwe_mid_p(eligible, 0, 0),
        }
    }

    /// [`Self::counts_at`] of each allele, up to the first one that does not lie in `window`.
    pub(crate) fn counts_of(&self, window: WindowId, alleles: &[AlleleUid]) -> Vec<SiteCounts> {
        let locus = alleles.iter().map(allele_scan_locus);
        let here = locus.map_while(|locus| {
            let (contig, pos) = locus?;
            (WindowId::from_linear_pos(contig, pos).0 == window).then(|| self.counts_at(pos))
        });
        here.collect()
    }

    /// The track of the subjects of both, who must be different ones.
    pub(crate) fn plus(&self, other: &Self) -> Self {
        let sum = self.combined(other, |a, b| Some(a.saturating_add(b)));
        sum.unwrap_or_default()
    }

    /// The track without the subjects of `other`. `None` if they were not all in it.
    pub(crate) fn minus(&self, other: &Self) -> Option<Self> {
        self.combined(other, u64::checked_sub)
    }

    fn combined(&self, other: &Self, with: impl Fn(u64, u64) -> Option<u64>) -> Option<Self> {
        let mut out = Self::default();
        let (mut a, mut b) = (self.steps.iter().peekable(), other.steps.iter().peekable());
        let (mut of_a, mut of_b): (Level, Level) = Default::default();
        while let Some(pos) = [a.peek(), b.peek()]
            .into_iter()
            .flatten()
            .map(|s| s.0)
            .min()
        {
            if let Some((_, level)) = a.next_if(|s| s.0 == pos) {
                of_a = *level;
            }
            if let Some((_, level)) = b.next_if(|s| s.0 == pos) {
                of_b = *level;
            }
            let mut sum = of_a;
            for (sum, value) in sum.iter_mut().zip(of_b) {
                *sum = with(*sum, value)?;
            }
            out.push(pos, sum);
        }
        Some(out)
    }

    /// Counts the subjects of `ctx.scanned`.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub(crate) fn count(
        ctx: QueryContext<'_>,
        window: WindowId,
        order: PrecedenceOrder,
    ) -> Result<Self, CoreError> {
        let mut all = Self::default();
        for stripe in ctx.stripes_in_window(window) {
            all = all.plus(&count_stripe(ctx, window, stripe, order)?.track);
        }
        Ok(all)
    }

    /// Writes `varint n | n x varint (2 x distance + is_some) | 4 x (varint per step with subjects)`.
    /// Data without reference blocks has a step down to nobody after every site.
    pub(crate) fn write(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        w.write_varint_u64(len_u64(self.steps.len(), "callable steps")?);
        let mut last = 0;
        for (pos, level) in &self.steps {
            let distance = u64::from(pos.saturating_sub(last));
            w.write_varint_u64(distance << 1 | u64::from(*level != NOBODY));
            last = *pos;
        }
        let levels = self.steps.iter().map(|(_, level)| level);
        let levels: Vec<Level> = levels.filter(|l| **l != NOBODY).map(stored).collect();
        for column in 0..COLUMNS {
            let mut last = 0;
            for value in levels.iter().filter_map(|level| level.get(column)) {
                w.write_varint_u64(zigzag(value.wrapping_sub(last)));
                last = *value;
            }
        }
        Ok(())
    }

    pub(crate) fn read(r: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let len = to_usize(r.read_varint_u64()?, "callable steps")?;
        if len > r.remaining() {
            return Err(CoreError::Codec("callable steps are truncated".to_owned()));
        }
        let mut positions = Vec::with_capacity(len);
        let mut last = 0_u32;
        for _ in 0..len {
            let step = r.read_varint_u64()?;
            last = last.saturating_add(u32::try_from(step >> 1).unwrap_or(u32::MAX));
            positions.push((last, step & 1 == 1));
        }
        let mut levels = vec![NOBODY; positions.iter().filter(|(_, is_some)| *is_some).count()];
        for column in 0..COLUMNS {
            let mut last = 0_u64;
            for value in levels.iter_mut().filter_map(|level| level.get_mut(column)) {
                last = last.wrapping_add(unzigzag(r.read_varint_u64()?));
                *value = last;
            }
        }
        let mut levels = levels.iter().map(stored);
        let steps = positions.into_iter().map(|(pos, is_some)| {
            let level = if is_some { levels.next() } else { None };
            (pos, level.unwrap_or(NOBODY))
        });
        let steps = steps.collect();
        Ok(Self { steps })
    }
}

/// Counts of the subjects of one stripe.
#[derive(Default)]
pub(crate) struct StripeCounts {
    pub(crate) track: CallableTrack,
    /// Counts of the alleles of the tile that these subjects carry or have an own call of,
    /// ascending. Those of all others are in the track.
    pub(crate) alleles: Vec<(u32, AlleleUid, Counts)>,
    /// Bit per modality in the tile.
    pub(crate) modalities: u8,
    /// All alleles of the tile in the window.
    pub(crate) listed: Vec<AlleleUid>,
}

/// Counts the subjects of `ctx.scanned` in `stripe`.
///
/// # Errors
/// Returns storage or decoding errors.
pub(crate) fn count_stripe(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    order: PrecedenceOrder,
) -> Result<StripeCounts, CoreError> {
    let request = window_request(window, order);
    let Some(scan) = StripeScan::load(ctx, window, stripe, &request)? else {
        return Ok(StripeCounts::default());
    };
    let (mut alleles, mut modalities) = (Vec::new(), 0);
    if let Some(view) = &scan.view {
        alleles = view.alleles_in_range(request.range.start, request.range.end)?;
        for entry in view.section_directory()? {
            modalities |= entry.modality.bit();
        }
    }
    count_scan(scan, &request, &alleles, modalities)
}

/// Everything in `window`.
pub(crate) fn window_request(window: WindowId, order: PrecedenceOrder) -> ScanRequest {
    let clamp = |v: u64| u32::try_from(v).unwrap_or(u32::MAX);
    ScanRequest {
        contig: window.contig,
        range: clamp(window.start_pos_0based())..clamp(window.end_pos_0based()),
        order,
        only: None,
        phase: false,
        positions: None,
    }
}

/// Counts the subjects of `scan` for its tile, which has `alleles` with their index in the range of
/// `request` and `modalities`.
///
/// # Errors
/// Returns decoding errors.
pub(crate) fn count_scan(
    mut scan: StripeScan<'_>,
    request: &ScanRequest,
    alleles: &[(u32, TileAllele)],
    modalities: u8,
) -> Result<StripeCounts, CoreError> {
    let mut out = StripeCounts {
        modalities,
        ..StripeCounts::default()
    };
    let (changes, supported) = changes_of(&scan);
    let in_window = alleles.iter().filter(|(_, allele)| {
        let locus = allele_scan_locus(&allele.uid);
        locus.is_some_and(|(contig, _)| contig == request.contig)
    });
    let mut alleles = Vec::new();
    for (idx, allele) in in_window {
        out.listed.push(allele.uid);
        if supported.contains(idx) {
            alleles.push((allele.pos_0based, allele.uid, *idx));
        }
    }
    alleles.sort_unstable();
    let sites = alleles.iter().flat_map(|a| [a.0, a.0.saturating_add(1)]);
    let mut positions: Vec<u32> = changes.into_iter().chain(sites).collect();
    positions.retain(|pos| request.range.contains(pos));
    positions.sort_unstable();
    positions.dedup();
    let mut rest = alleles.as_slice();
    let mut indices = Vec::new();
    for pos in positions {
        let (here, after) = rest.split_at(rest.partition_point(|a| a.0 <= pos));
        rest = after;
        indices.clear();
        indices.extend(here.iter().map(|a| a.2));
        scan.seek(pos, &indices)?;
        let state = &scan.state;
        let level = [
            state.callable,
            state.an_total,
            state.star_ac,
            state.hwe_subjects,
        ];
        out.track.push(pos, level);
        for &(_, uid, idx) in here {
            scan.load_dose(Some(idx), &uid);
            let mut row = RegionSiteSummary::empty(pos, uid);
            row.add_stripe(&scan.state, &scan.dose);
            out.alleles.push((pos, uid, row.site_counts().counts()));
        }
    }
    Ok(out)
}

/// Swaps the numbers that mostly follow from the callable subjects with their difference from what
/// all being diploid gives. It is its own inverse.
fn stored(level: &Level) -> Level {
    let [callable, an, star, eligible] = *level;
    let diploid = callable.wrapping_mul(2);
    [
        callable,
        diploid.wrapping_sub(an),
        star,
        callable.wrapping_sub(eligible),
    ]
}

/// Puts small negative differences next to small positive ones.
pub(crate) const fn zigzag(value: u64) -> u64 {
    (value << 1) ^ (value >> 63).wrapping_neg()
}

pub(crate) const fn unzigzag(value: u64) -> u64 {
    (value >> 1) ^ (value & 1).wrapping_neg()
}

/// Positions at which the genotypes of `scan` can differ from those before, apart from the alleles of
/// the tile, and those alleles that the scanned subjects carry or have an own call of.
fn changes_of(scan: &StripeScan<'_>) -> (Vec<u32>, BTreeSet<u32>) {
    let start = u32::try_from(scan.window.start_pos_0based()).unwrap_or(0);
    let mut out = vec![start];
    let mut alleles = BTreeSet::new();
    let ctx = scan.ctx;
    for (evidence, cold) in scan.evidence.iter().zip(&scan.cold) {
        add_filter_changes(ctx, scan.window, evidence.modality, &mut out);
        let vector = ctx.vectors.get(&scan.stripe);
        if let (Some(cold), Some(vector)) = (cold, vector) {
            let mut active = vector.effective_active(evidence.modality);
            ctx.scanned.restrict(scan.stripe, &mut active);
            cold.add_changes(start, &active, &mut out);
            let section = &cold.section;
            let carried = section
                .sites
                .iter()
                .filter(|site| site.carriers().intersect(&active));
            alleles.extend(carried.map(SitePlane::allele_idx));
            let own = section.own_calls.iter();
            let own = own.filter(|o| o.missing.intersect(&active) || o.single.intersect(&active));
            alleles.extend(own.map(|o| o.allele_idx));
        }
    }
    let par = &ctx.manifest.par;
    out.extend(
        par.x_par
            .iter()
            .chain(&par.y_par)
            .flat_map(|&(start, end)| [start, end]),
    );
    if let Some(hot) = &scan.hot {
        out.extend(hot.changes());
    }
    (out, alleles)
}

fn add_filter_changes(
    ctx: QueryContext<'_>,
    window: WindowId,
    modality: ModalitySlot,
    out: &mut Vec<u32>,
) {
    if let AssayScope::Intervals(intervals) = ctx.manifest.assay_scope(modality) {
        let here = intervals.iter().filter(|(c, _, _)| *c == window.contig);
        out.extend(here.flat_map(|&(_, start, end)| [start, end]));
    }
    if let Some(qc) = ctx.manifest.qc_states.get(&(window, modality)) {
        let unmapped = qc.mappability_fail.iter();
        out.extend(unmapped.flat_map(|&(start, end)| [start, end]));
        let single = qc.site_fail.iter().chain(&qc.resolution_pass);
        out.extend(single.flat_map(|&p| [p, p.saturating_add(1)]));
    }
}

impl ColdSection {
    /// Adds the positions at which anything but the carriers can change for `active` subjects.
    fn add_changes(&self, start: u32, active: &Bitmap, out: &mut Vec<u32>) {
        let at = |offset: u32| start.saturating_add(offset);
        let section = &self.section;
        let blocks = section.callability.blocks();
        for (block, base) in blocks.iter().zip((0_u32..).step_by(4096)) {
            let deltas = block
                .deltas
                .iter()
                .filter(|d| d.slice0_xor.intersect(active) || d.slice1_xor.intersect(active));
            out.extend(deltas.map(|d| at(base.saturating_add(u32::from(d.offset_in_block)))));
            // Coverage can also begin or end between two blocks.
            out.push(at(base));
            let covered = block.covered.iter().flat_map(borders);
            out.extend(covered.map(|offset| at(base.saturating_add(offset))));
        }
        for index in 0..SUBBLOCKS_PER_WINDOW {
            if let Some((_, transitions)) = section.spanning_deletions.sub_block(index) {
                let own = transitions.iter();
                let own = own.filter(|t| t.delta.iter().any(|d| d.intersect(active)));
                out.extend(own.map(|t| at(u32::from(t.offset))));
            }
        }
        let explicit = section.stars.iter();
        out.extend(explicit.flat_map(|s| [s.pos_0based, s.pos_0based.saturating_add(1)]));
        for p in section.ploidy.iter().chain(&section.star_ploidy) {
            out.extend([p.start_0based, p.end_0based_excl]);
        }
        out.extend(self.band0.iter().flat_map(IntervalSweep::changes));
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn track(steps: &[(u32, Level)]) -> CallableTrack {
        let mut out = CallableTrack::default();
        for &(pos, level) in steps {
            out.push(pos, level);
        }
        out
    }

    #[test]
    fn tracks_add_up_and_are_read_back() {
        let a = track(&[(5, [3, 6, 0, 3]), (9, [0; 4]), (20, [1, 1, 1, 0])]);
        let b = track(&[(5, [1, 2, 0, 1]), (7, [2, 3, 0, 1]), (9, [5, 9, 1, 4])]);
        let sum = a.plus(&b);
        assert_eq!(sum, b.plus(&a));
        for pos in 0..30 {
            let (a, b) = (a.levels_at(pos), b.levels_at(pos));
            let both: Vec<u64> = a.iter().zip(b).map(|(a, b)| a + b).collect();
            assert_eq!(sum.levels_at(pos).as_slice(), both, "{pos}");
        }
        assert_eq!(sum.minus(&b), Some(a.clone()));
        assert_eq!(sum.minus(&sum), Some(CallableTrack::default()));
        assert_eq!(a.minus(&b), None);
        // The first person is no longer called where the second one starts to be.
        let after = track(&[(9, [3, 6, 0, 3]), (11, [0; 4])]);
        let joined = track(&[(5, [3, 6, 0, 3]), (9, [0; 4])]).plus(&after);
        assert_eq!(joined, track(&[(5, [3, 6, 0, 3]), (11, [0; 4])]));
        for track in [sum, joined, CallableTrack::default()] {
            let mut w = WireWriter::new();
            assert!(track.write(&mut w).is_ok());
            let bytes = w.into_bytes();
            let mut r = WireCursor::new(&bytes);
            assert_eq!(CallableTrack::read(&mut r).ok(), Some(track));
            assert!(r.is_eof());
        }
    }
}
