//! Counts of the subjects of a window that have uncompacted data only.

use warptile_core::{AlleleUid, CoreError, PrecedenceOrder, WindowId};

use crate::facts::allele_scan_locus;
use crate::query::QueryContext;
use crate::query_eval::AlleleDose;
use crate::query_overlay::HotOverlay;
use crate::query_region::{RegionSiteSummary, SiteCounts};
use crate::query_stripe::{ScanRequest, StripeScan};

type Counts = [u64; SiteCounts::FIELDS];

/// What the subjects of `ctx.scanned`, who have uncompacted data only, add to the counts of `sites`.
/// These are ordered by position, then identifier, and lie in `window`. Hardy-Weinberg tests are not
/// computed.
///
/// # Errors
/// Returns decoding errors.
pub(crate) fn uncompacted_counts(
    ctx: QueryContext<'_>,
    window: WindowId,
    order: PrecedenceOrder,
    sites: &[AlleleUid],
) -> Result<Vec<Counts>, CoreError> {
    let clamp = |v: u64| u32::try_from(v).unwrap_or(u32::MAX);
    let request = ScanRequest {
        contig: window.contig,
        range: clamp(window.start_pos_0based())..clamp(window.end_pos_0based()),
        order,
        only: None,
        phase: false,
        positions: None,
    };
    let mut rows = vec![[0; SiteCounts::FIELDS]; sites.len()];
    for stripe in ctx.stripes_in_window(window) {
        if let Some(scan) = StripeScan::load(ctx, window, stripe, &request)? {
            add_stripe(scan, sites, &mut rows)?;
        }
    }
    Ok(rows)
}

/// Counts of an allele that nobody carries.
struct NotCarried {
    counts: Counts,
    /// Where they were counted, and the first position at which the genotypes can differ.
    pos: u32,
    until: u32,
    in_par: bool,
    scope: u8,
}

fn add_stripe(
    mut scan: StripeScan<'_>,
    sites: &[AlleleUid],
    rows: &mut [Counts],
) -> Result<(), CoreError> {
    if scan.hot.is_none() {
        return Ok(());
    }
    let alleles = scan.hot_alleles().to_vec();
    let mut alleles = alleles.iter().peekable();
    let none = AlleleDose::new(scan.words);
    let mut last: Option<NotCarried> = None;
    // Position of `scan`.
    let mut at = None;
    for (uid, row) in sites.iter().zip(rows) {
        let Some((_, pos)) = allele_scan_locus(uid) else {
            continue;
        };
        if last.as_ref().is_none_or(|l| l.pos != pos) {
            let in_par = scan.ctx.in_par(scan.contig, pos);
            let modalities = scan.evidence.iter().map(|e| e.modality);
            let scope = modalities
                .filter(|&m| scan.ctx.locus_in_scope(m, scan.contig, pos))
                .fold(0, |scope, m| scope | m.bit());
            let is_same = |l: &NotCarried| pos < l.until && l.in_par == in_par && l.scope == scope;
            if let Some(last) = last.as_mut().filter(|l| is_same(l)) {
                last.pos = pos;
            } else {
                scan.seek(pos, &[])?;
                at = Some(pos);
                last = Some(NotCarried {
                    counts: count(&scan, *uid, &none),
                    pos,
                    until: scan.hot.as_ref().map_or(pos, HotOverlay::steady_until),
                    in_par,
                    scope,
                });
            }
        }
        while alleles.next_if(|a| **a < (pos, *uid)).is_some() {}
        let counts = if alleles.next_if(|a| **a == (pos, *uid)).is_some() {
            if at != Some(pos) {
                scan.seek(pos, &[])?;
                at = Some(pos);
            }
            scan.load_dose(None, uid);
            Some(count(&scan, *uid, &scan.dose))
        } else {
            last.as_ref().map(|l| l.counts)
        };
        for (sum, value) in row.iter_mut().zip(counts.unwrap_or_default()) {
            *sum = sum.saturating_add(value);
        }
    }
    Ok(())
}

fn count(scan: &StripeScan<'_>, uid: AlleleUid, dose: &AlleleDose) -> Counts {
    let mut counts = RegionSiteSummary::empty(scan.pos, uid);
    counts.add_stripe(&scan.state, dose);
    counts.site_counts().counts()
}
