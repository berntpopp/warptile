//! Visits every `(site, stripe)` of one `64 kb` window in ascending order.
//!
//! Region summaries, polygenic scores, GWAS and runs of homozygosity are all folds over this one
//! traversal, so they cannot disagree about genotypes.

use std::collections::BTreeSet;
use std::ops::Range;

use rayon::prelude::*;
use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, ContigId, CoreError, ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId,
    WindowId,
};
use warptile_stripe::{SitePlane, TileView};

use crate::facts::{Fact, allele_scan_locus};
use crate::query::QueryContext;
use crate::query_stripe::{ScanRequest, StripeScan};
use crate::tile_codec::extract_subject_facts;

/// A region scan: which sites of `contig`, and how modalities are combined.
#[derive(Debug, Clone)]
pub struct RegionRequest<'a> {
    /// Target contig.
    pub contig: ContigId,
    /// Half-open zero-based genomic range.
    pub range: Range<u32>,
    /// Modality precedence order.
    pub order: PrecedenceOrder,
    /// Restricts evaluation to a single modality when set.
    pub only: Option<ModalitySlot>,
    /// Restricts the scan to these alleles (all alleles when `None`).
    pub alleles: Option<&'a BTreeSet<AlleleUid>>,
}

#[derive(Debug, Clone, Copy)]
struct StripeAllele {
    pos: u32,
    uid: AlleleUid,
    tile_idx: Option<u32>,
}

/// Event reported by [`WindowScan::visit`].
pub enum Visit<'v, 'a> {
    /// One site in one stripe: `scan.state` holds the genotypes at the position and `scan.dose`
    /// the dosages of the allele.
    Stripe {
        /// Index into [`WindowScan::sites`].
        site: usize,
        /// Whether this stripe's data mentions the allele.
        known: bool,
        /// Evaluated stripe scan state.
        scan: &'v StripeScan<'a>,
    },
    /// One site in one stripe where all subjects of [`WindowScan::expect_called`] have a genotype
    /// with two copies and no `*`, or one that counts as missing.
    Called {
        /// Index into [`WindowScan::sites`].
        site: usize,
        /// Whether this stripe's data mentions the allele.
        known: bool,
        /// Stripe identifier.
        stripe: SubjectStripeId,
        /// Carriers, among them possibly subjects that are no longer active.
        plane: Option<&'v SitePlane>,
        /// Stripe-local subjects whose genotype counts as missing for the allele, ascending.
        rejected: &'v [u16],
    },
    /// All stripes were reported for these sites.
    PositionDone(Range<usize>),
}

struct WindowStripe<'a> {
    scan: StripeScan<'a>,
    alleles: Vec<StripeAllele>,
    /// See [`WindowScan::expect_called`].
    everyone: Option<Vec<u64>>,
}

/// All sites of one window with the loaded stripes that carry evidence there.
pub struct WindowScan<'a> {
    /// Distinct `(position, allele)` pairs, ascending. In a scan restricted to some alleles these
    /// are all requested alleles of the window, whether or not any subject was found to carry them.
    pub sites: Vec<(u32, AlleleUid)>,
    stripes: Vec<WindowStripe<'a>>,
    /// Whether the site lists hold every allele, not just requested ones.
    complete: bool,
}

/// Windows of `contig` overlapping `range` that hold compacted or uncompacted data.
#[must_use]
pub fn windows_in_range(
    ctx: QueryContext<'_>,
    contig: ContigId,
    range: &Range<u32>,
) -> Vec<WindowId> {
    if range.is_empty() {
        return Vec::new();
    }
    let first = WindowId::from_linear_pos(contig, range.start).0.window_idx;
    let last = WindowId::from_linear_pos(contig, range.end.saturating_sub(1))
        .0
        .window_idx;
    let bound = |window_idx, stripe_group| SuperTileId {
        window: WindowId { contig, window_idx },
        stripe_group,
    };
    let mut windows: BTreeSet<WindowId> = ctx
        .partitions
        .super_tiles
        .range(bound(first, 0)..=bound(last, u32::MAX))
        .map(|(id, _)| id.window)
        .collect();
    for &stripe in ctx.vectors.keys() {
        windows.extend(
            ctx.wal
                .windows_of_stripe(stripe)
                .into_iter()
                .filter(|w| w.contig == contig && (first..=last).contains(&w.window_idx)),
        );
    }
    windows.into_iter().collect()
}

impl<'a> WindowScan<'a> {
    /// Loads the stripes and site list of `window`.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn load(
        ctx: QueryContext<'a>,
        window: WindowId,
        request: &RegionRequest<'_>,
    ) -> Result<Self, CoreError> {
        Self::load_stripes(ctx, window, request, |_| true)
    }

    /// [`Self::load`] for those stripes only that `wanted` accepts.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn load_stripes(
        ctx: QueryContext<'a>,
        window: WindowId,
        request: &RegionRequest<'_>,
        wanted: impl Fn(SubjectStripeId) -> bool,
    ) -> Result<Self, CoreError> {
        ctx.ensure_hydrated()?;
        let clamp = |v: u64| u32::try_from(v).unwrap_or(u32::MAX);
        let range = request.range.start.max(clamp(window.start_pos_0based()))
            ..request.range.end.min(clamp(window.end_pos_0based()));
        let mut out = Self {
            sites: Vec::new(),
            stripes: Vec::new(),
            complete: request.alleles.is_none(),
        };
        if range.is_empty() {
            return Ok(out);
        }
        let positions = request.alleles.map(|wanted| {
            let positions = wanted.iter().filter_map(allele_scan_locus);
            let positions = positions.filter(|(contig, _)| *contig == request.contig);
            let positions = positions.map(|(_, pos)| pos).filter(|p| range.contains(p));
            let mut positions: Vec<u32> = positions.collect();
            positions.sort_unstable();
            positions.dedup();
            positions
        });
        let scan_request = ScanRequest {
            contig: request.contig,
            range: range.clone(),
            order: request.order,
            only: request.only,
            phase: false,
            positions,
        };
        let stripes: Vec<SubjectStripeId> = ctx
            .stripes_in_window(window)
            .into_iter()
            .filter(|&stripe| wanted(stripe))
            .collect();
        let load = |stripe: SubjectStripeId| -> Result<Option<WindowStripe<'a>>, CoreError> {
            let Some(scan) = StripeScan::load(ctx, window, stripe, &scan_request)? else {
                return Ok(None);
            };
            let alleles = stripe_alleles(&scan, request, &range)?;
            Ok(Some(WindowStripe {
                scan,
                alleles,
                everyone: None,
            }))
        };
        let loaded: Vec<Option<WindowStripe<'a>>> = if stripes.len() > 1 {
            stripes
                .par_iter()
                .map(|&stripe| load(stripe))
                .collect::<Result<_, _>>()?
        } else {
            stripes.into_iter().map(load).collect::<Result<_, _>>()?
        };
        for stripe in loaded.into_iter().flatten() {
            out.sites
                .extend(stripe.alleles.iter().map(|a| (a.pos, a.uid)));
            out.stripes.push(stripe);
        }
        if let Some(wanted) = request.alleles {
            out.sites = wanted
                .iter()
                .filter_map(|&uid| Some((allele_scan_locus(&uid)?, uid)))
                .filter(|((contig, pos), _)| *contig == request.contig && range.contains(pos))
                .map(|((_, pos), uid)| (pos, uid))
                .collect();
        }
        if out.stripes.len() > 1 || request.alleles.is_some() {
            out.sites.sort_unstable();
            out.sites.dedup();
        }
        Ok(out)
    }

    /// Reports [`Visit::Called`] where it applies. `everyone` gives the subjects of interest of a
    /// stripe as a bit mask.
    pub fn expect_called<'e>(&mut self, everyone: impl Fn(SubjectStripeId) -> Option<&'e [u64]>) {
        for stripe in &mut self.stripes {
            let everyone = everyone(stripe.scan.stripe);
            let everyone = everyone.filter(|mask| stripe.scan.is_plain(mask));
            stripe.everyone = everyone.map(<[u64]>::to_vec);
        }
    }

    /// Loads what [`StripeScan::load_exact_quality`] does for every stripe.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub fn load_exact_quality(&mut self) -> Result<(), CoreError> {
        let mut stripes = self.stripes.iter_mut();
        stripes.try_for_each(|stripe| stripe.scan.load_exact_quality())
    }

    /// Loads what [`StripeScan::load_witnesses`] does for every stripe.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub fn load_witnesses(&mut self) -> Result<(), CoreError> {
        let mut stripes = self.stripes.iter_mut();
        stripes.try_for_each(|stripe| stripe.scan.load_witnesses())
    }

    /// Stripes that take part in the scan.
    #[must_use]
    pub fn stripe_ids(&self) -> BTreeSet<SubjectStripeId> {
        self.stripes.iter().map(|s| s.scan.stripe).collect()
    }

    /// Reports every site in every stripe, ascending by position.
    ///
    /// # Errors
    /// Returns decoding errors, or the first error of `visit`.
    pub fn visit(
        &mut self,
        mut visit: impl FnMut(Visit<'_, 'a>) -> Result<(), CoreError>,
    ) -> Result<(), CoreError> {
        let mut first_site = 0_usize;
        let mut cursors = vec![0_usize; self.stripes.len()];
        let mut indices: Vec<u32> = Vec::new();
        let mut rejected: Vec<u16> = Vec::new();
        for group in self.sites.chunk_by(|a, b| a.0 == b.0) {
            let Some(&(pos, _)) = group.first() else {
                continue;
            };
            for (stripe, cursor) in self.stripes.iter_mut().zip(&mut cursors) {
                let rest = stripe.alleles.get(*cursor..).unwrap_or_default();
                let here = rest.get(..rest.partition_point(|a| a.pos <= pos));
                let here = here.unwrap_or_default();
                *cursor = cursor.saturating_add(here.len());
                let mut own = here.iter().peekable();
                if let Some(everyone) = &stripe.everyone
                    && stripe.scan.seek_called(pos, everyone)?
                {
                    for (site, (_, uid)) in (first_site..).zip(group) {
                        let allele = own.next_if(|a| a.uid == *uid);
                        let idx = allele.and_then(|a| a.tile_idx);
                        let cold = stripe.scan.cold.first().and_then(Option::as_ref);
                        stripe.scan.rejected_of(pos, *uid, &mut rejected);
                        visit(Visit::Called {
                            site,
                            known: allele.is_some(),
                            stripe: stripe.scan.stripe,
                            plane: idx.zip(cold).and_then(|(idx, cold)| cold.site(idx)),
                            rejected: &rejected,
                        })?;
                    }
                    continue;
                }
                indices.clear();
                let listed = self.complete.then_some(here);
                stripe.scan.tile_alleles_at(pos, listed, &mut indices)?;
                stripe.scan.seek(pos, &indices)?;
                for (site_idx, (_, uid)) in (first_site..).zip(group) {
                    let allele = own.next_if(|a| a.uid == *uid);
                    if let Some(allele) = allele {
                        stripe.scan.load_dose(allele.tile_idx, uid);
                    } else {
                        stripe.scan.select(None, uid);
                        stripe.scan.dose.reset();
                    }
                    visit(Visit::Stripe {
                        site: site_idx,
                        known: allele.is_some(),
                        scan: &stripe.scan,
                    })?;
                }
            }
            let next_site = first_site.saturating_add(group.len());
            visit(Visit::PositionDone(first_site..next_site))?;
            first_site = next_site;
        }
        Ok(())
    }
}

/// Whether decoding `positions` alone is faster than decoding the whole tile.
pub(crate) fn is_few(positions: &[u32], view: &TileView) -> bool {
    const ALLELES_PER_POSITION: usize = 4;
    let alleles = usize::try_from(view.allele_count()).unwrap_or(usize::MAX);
    positions.len().saturating_mul(ALLELES_PER_POSITION) <= alleles
}

/// Site list of one stripe, ascending by `(position, allele)`.
fn stripe_alleles(
    scan: &StripeScan<'_>,
    request: &RegionRequest<'_>,
    range: &Range<u32>,
) -> Result<Vec<StripeAllele>, CoreError> {
    let wanted = |uid: &AlleleUid| request.alleles.is_none_or(|set| set.contains(uid));
    let in_range = |uid: &AlleleUid| {
        allele_scan_locus(uid).is_some_and(|(c, p)| c == request.contig && range.contains(&p))
    };
    let mut out = Vec::new();
    if let Some(view) = &scan.view {
        let supported = scan.cold_allele_support()?;
        let listed = match scan
            .only_at
            .as_deref()
            .filter(|positions| is_few(positions, view))
        {
            Some(positions) => {
                let here = positions.iter().map(|pos| view.alleles_at_pos(*pos));
                here.collect::<Result<Vec<_>, _>>()?.concat()
            }
            None => view.alleles_in_range(range.start, range.end)?,
        };
        for (idx, allele) in listed {
            if in_range(&allele.uid)
                && wanted(&allele.uid)
                && supported
                    .as_ref()
                    .is_none_or(|(sites, uids)| sites.contains(idx) || uids.contains(&allele.uid))
            {
                out.push(StripeAllele {
                    pos: allele.pos_0based,
                    uid: allele.uid,
                    tile_idx: Some(idx),
                });
            }
        }
    }
    for &(pos, uid) in scan.hot_alleles() {
        if range.contains(&pos) && wanted(&uid) {
            let tile_idx = scan.view.as_ref().and_then(|v| v.allele_index(&uid));
            out.push(StripeAllele { pos, uid, tile_idx });
        }
    }
    out.sort_unstable_by_key(|a| (a.pos, a.uid));
    out.dedup_by_key(|a| a.uid);
    Ok(out)
}

impl StripeScan<'_> {
    /// Tile indices of every allele anchored at `pos`: carriers of *any* allele make a subject
    /// callable, including alleles outside a restricted scan.
    fn tile_alleles_at(
        &self,
        pos: u32,
        listed: Option<&[StripeAllele]>,
        out: &mut Vec<u32>,
    ) -> Result<(), CoreError> {
        if let Some(listed) = listed {
            out.extend(listed.iter().filter_map(|a| a.tile_idx));
        } else if let Some(view) = &self.view {
            out.extend(view.alleles_at_pos(pos)?.into_iter().map(|(idx, _)| idx));
        }
        Ok(())
    }

    /// Tile alleles still supported by subjects without uncompacted deltas; `None` when the stripe
    /// has none, so every tile allele counts.
    fn cold_allele_support(&self) -> Result<Option<(Bitmap, BTreeSet<AlleleUid>)>, CoreError> {
        let (Some(hot), Some(view)) = (&self.hot_subjects, &self.view) else {
            return Ok(None);
        };
        let mut sites = Bitmap::new();
        let mut uids = BTreeSet::new();
        for section in self.sections() {
            for site in &section.sites {
                if site.carriers().andnot_cardinality(hot) > 0 {
                    sites.add(site.allele_idx());
                }
            }
            for own in &section.own_calls {
                if own.missing.or(&own.single).andnot_cardinality(hot) > 0 {
                    sites.add(own.allele_idx);
                }
            }
            uids.extend(
                section
                    .witnesses
                    .iter()
                    .filter(|w| !hot.contains(u32::from(w.local.0)))
                    .map(|w| w.witness.allele_uid),
            );
        }
        let others = hot.flip(0..=u32::from(u16::MAX));
        for fact in extract_subject_facts(
            self.stripe,
            view,
            self.aux.as_deref(),
            [],
            Some(&others),
            false,
        )? {
            if let Fact::Call(call) = fact {
                uids.insert(call.allele_uid);
            }
        }
        Ok(Some((sites, uids)))
    }
}
