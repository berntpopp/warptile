//! Per-sample reference-block callability run state, gapless consecutive-site band-transition
//! bridging, and `StorageProfile::LocusGt` 1-bit band collapsing for parallel bulk `VCF` ingest.

use warptile_capsule::WarpCapsuleData;
use warptile_core::{
    CallabilityBand, ContigId, ReferenceBlockInterval, StorageProfile, WINDOW_SIZE_BP,
};

use super::site::SiteContext;

#[derive(Debug, Clone, Copy)]
pub(super) struct SampleCallabilityRun {
    contig: ContigId,
    window_idx: u32,
    last_site_ordinal: u32,
    pub(super) band: Option<CallabilityBand>,
}

impl Default for SampleCallabilityRun {
    fn default() -> Self {
        Self {
            contig: ContigId(0),
            window_idx: 0,
            last_site_ordinal: 0,
            band: None,
        }
    }
}

/// Collapses all callable bands (`Band1Low`, `Band2Medium`, `Band3HighPass`) to
/// [`CallabilityBand::Band3HighPass`] in [`StorageProfile::LocusGt`] mode while keeping
/// [`CallabilityBand::Band0Uncallable`] strictly uncallable.
pub(super) const fn normalize_band_for_profile(
    band: CallabilityBand,
    profile: StorageProfile,
) -> CallabilityBand {
    if profile.is_gt_only() && !matches!(band, CallabilityBand::Band0Uncallable) {
        CallabilityBand::Band3HighPass
    } else {
        band
    }
}

/// Extends the previous callable reference block right up to `site.pos_0based` (clamped to
/// `win_end`) when transitioning between two distinct non-`Band0` callability bands on
/// immediately consecutive VCF sites in the same `(contig, window_idx)`, eliminating artificial
/// inter-site `Band0` holes in `WBS3` bitplanes without ever bridging across `./.` or `Band0`.
fn close_inter_site_gap(
    site: &SiteContext,
    win_idx: u32,
    win_end: u32,
    next_band: CallabilityBand,
    capsule: &mut WarpCapsuleData,
    run: SampleCallabilityRun,
) {
    if let Some(prev_band) = run.band
        && prev_band != CallabilityBand::Band0Uncallable
        && next_band != CallabilityBand::Band0Uncallable
        && prev_band != next_band
        && run.contig == site.contig
        && run.window_idx == win_idx
        && run.last_site_ordinal.saturating_add(1) == site.site_ordinal
        && let Some(prev) = capsule.ref_blocks.last_mut()
        && prev.contig == site.contig
        && prev.band == prev_band
    {
        let gap_end = site.pos_0based.min(win_end);
        if prev.end_0based_excl < gap_end {
            prev.end_0based_excl = gap_end;
        }
    }
}

pub(super) fn push_or_extend_run(
    site: &SiteContext,
    band: CallabilityBand,
    min_dp: u32,
    gq: u8,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) {
    if band == CallabilityBand::Band0Uncallable {
        run.band = None;
        return;
    }
    let ref_len = u32::try_from(site.ref_bases.len().max(1)).unwrap_or(1);
    let win_idx = site.pos_0based / WINDOW_SIZE_BP;
    let win_end = win_idx.saturating_add(1).saturating_mul(WINDOW_SIZE_BP);
    let raw_end = site
        .info_end
        .filter(|&end| end > site.pos_0based)
        .unwrap_or_else(|| site.pos_0based.saturating_add(ref_len));
    let can_extend = run.band == Some(band)
        && run.contig == site.contig
        && run.window_idx == win_idx
        && raw_end <= win_end
        && (run.last_site_ordinal == site.site_ordinal
            || run.last_site_ordinal.saturating_add(1) == site.site_ordinal);
    if can_extend
        && let Some(prev) = capsule.ref_blocks.last_mut()
        && prev.contig == site.contig
        && prev.band == band
    {
        prev.end_0based_excl = prev.end_0based_excl.max(raw_end);
        prev.min_dp = prev.min_dp.min(min_dp);
        prev.min_gq = prev.min_gq.min(gq);
        run.last_site_ordinal = site.site_ordinal;
        return;
    }
    close_inter_site_gap(site, win_idx, win_end, band, capsule, *run);
    capsule.ref_blocks.push(ReferenceBlockInterval {
        contig: site.contig,
        start_0based: site.pos_0based,
        end_0based_excl: raw_end,
        band,
        min_dp,
        min_gq: gq,
    });
    *run = SampleCallabilityRun {
        contig: site.contig,
        window_idx: win_idx,
        last_site_ordinal: site.site_ordinal,
        band: Some(band),
    };
}

pub(super) fn try_bridge_active_run(
    site: &SiteContext,
    band: CallabilityBand,
    min_dp: u32,
    gq: u8,
    capsule: &mut WarpCapsuleData,
    run: &mut SampleCallabilityRun,
) {
    if band == CallabilityBand::Band0Uncallable {
        run.band = None;
        return;
    }
    let win_idx = site.pos_0based / WINDOW_SIZE_BP;
    let win_end = win_idx.saturating_add(1).saturating_mul(WINDOW_SIZE_BP);
    let next_end = site.pos_0based.saturating_add(1);
    if run.band == Some(band)
        && run.contig == site.contig
        && run.window_idx == win_idx
        && next_end <= win_end
        && (run.last_site_ordinal == site.site_ordinal
            || run.last_site_ordinal.saturating_add(1) == site.site_ordinal)
        && let Some(prev) = capsule.ref_blocks.last_mut()
        && prev.contig == site.contig
        && prev.band == band
    {
        prev.end_0based_excl = prev.end_0based_excl.max(next_end);
        prev.min_dp = prev.min_dp.min(min_dp);
        prev.min_gq = prev.min_gq.min(gq);
        run.last_site_ordinal = site.site_ordinal;
    } else {
        close_inter_site_gap(site, win_idx, win_end, band, capsule, *run);
        run.band = None;
    }
}
