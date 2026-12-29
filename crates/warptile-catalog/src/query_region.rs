//! Region summaries (`AC`/`AN`/`star_ac`/carriers/Hardy-Weinberg) and allele discovery.

use std::collections::{BTreeSet, HashMap};
use std::ops::Range;

use rayon::prelude::*;
use warptile_core::popgen::SitePopgenStats;
use warptile_core::{
    AlleleUid, AlleleUidHashSet, ContigId, CoreError, PrecedenceOrder, SubjectStripeId,
    VariantClass, WindowId,
};

use crate::engine::WarptileEngine;
use crate::facts::{Fact, allele_linear_locus};
use crate::manifest::StripeStateRef;
use crate::query::{QueryContext, STRIPES_AT_ONCE};
use crate::query_stripe::load_live_facts;
use crate::query_window::{RegionRequest, Visit, WindowScan, windows_in_range};

#[path = "query_region_stats.rs"]
mod query_region_stats;

pub use query_region_stats::{RegionSiteSummary, SiteCounts};

impl WarptileEngine {
    /// Returns all canonical linear [`AlleleUid`]s anchored at `(contig, pos_0based)` by reading
    /// directly from the `.wtl` Super-Tile `SoA` header directory and any uncommitted `MemWAL`
    /// shards (zero sidecar `alleles.json` or `.wtl.col` required).
    ///
    /// # Errors
    /// Returns `.wtl` object-store or decoding errors.
    pub fn alleles_at_pos(
        &self,
        contig: ContigId,
        pos_0based: u32,
    ) -> Result<Vec<AlleleUid>, CoreError> {
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let (window, _) = WindowId::from_linear_pos(contig, pos_0based);
        let anchored = |uid: &AlleleUid| {
            allele_linear_locus(uid).is_some_and(|(c, p, _)| c == contig && p == pos_0based)
        };
        let stripes = Vec::from_iter(ctx.stripes_in_window(window));
        let found = stripes.par_chunks(STRIPES_AT_ONCE).map(|stripes| {
            let mut out: BTreeSet<AlleleUid> = BTreeSet::new();
            for &stripe in stripes {
                let alleles = stripe_alleles_at(ctx, window, stripe, pos_0based)?;
                out.extend(alleles.into_iter().filter(anchored));
            }
            Ok(out)
        });
        let found: Vec<BTreeSet<AlleleUid>> = found.collect::<Result<_, CoreError>>()?;
        let out: BTreeSet<AlleleUid> = found.into_iter().flatten().collect();
        Ok(out.into_iter().collect())
    }

    /// Exact per-allele `AC`/`AN`/`star_ac`/carrier summaries across
    /// `[start_0based, end_0based_excl)` on `contig` using default precedence for `class`.
    ///
    /// Windows are evaluated in parallel; each touched `.wtl` window is decoded once. Counts equal
    /// [`WarptileEngine::query_locus_an`] at every site.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn query_region_summary(
        &self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
        class: VariantClass,
    ) -> Result<Vec<RegionSiteSummary>, CoreError> {
        self.query_context().ensure_hydrated()?;
        let range = start_0based..end_0based_excl;
        let per_window: Vec<Vec<RegionSiteSummary>> = self
            .region_windows(contig, &range)
            .into_par_iter()
            .map(|window| self.window_rows(window, &range, class, &[]))
            .collect::<Result<_, _>>()?;
        Ok(per_window.into_iter().flatten().collect())
    }

    /// Windows of `contig` overlapping `range` that hold data, ascending.
    #[must_use]
    pub fn region_windows(&self, contig: ContigId, range: &Range<u32>) -> Vec<WindowId> {
        windows_in_range(self.query_context(), contig, range)
    }

    /// [`WarptileEngine::query_region_summary`] of one window, plus a row for each allele of
    /// `listed` in `range` that the data does not mention. Rows are ordered by position and allele.
    ///
    /// Meant for passes over many windows: tiles that were not cached before are not kept.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors.
    pub fn query_window_summary(
        &self,
        window: WindowId,
        range: &Range<u32>,
        class: VariantClass,
        listed: &[AlleleUid],
    ) -> Result<Vec<RegionSiteSummary>, CoreError> {
        self.leaving_tile_cache(window, || self.window_rows(window, range, class, listed))
    }

    fn window_rows(
        &self,
        window: WindowId,
        range: &Range<u32>,
        class: VariantClass,
        listed: &[AlleleUid],
    ) -> Result<Vec<RegionSiteSummary>, CoreError> {
        let ctx = self.query_context();
        ctx.ensure_hydrated()?;
        let mut request = RegionRequest {
            contig: window.contig,
            range: range.clone(),
            order: PrecedenceOrder::default_for_class(class),
            only: None,
            alleles: None,
        };
        let mut rows = summarize_window(ctx, window, &request)?;
        let known: AlleleUidHashSet = rows.iter().map(|r| r.allele_uid).collect();
        let missing: BTreeSet<AlleleUid> = listed
            .iter()
            .filter(|&uid| !known.contains(uid))
            .copied()
            .collect();
        if !missing.is_empty() {
            request.alleles = Some(&missing);
            rows.extend(summarize_window(ctx, window, &request)?);
            rows.sort_unstable_by_key(|r| (r.pos_0based, r.allele_uid));
        }
        Ok(rows)
    }
}

fn stripe_alleles_at(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
    pos: u32,
) -> Result<Vec<AlleleUid>, CoreError> {
    let tile_ref = ctx.partitions.tile_stripe_ref(window, stripe);
    if let Some(sref) = tile_ref
        && !ctx.wal.has_entries(window, stripe)
    {
        let alleles_of = |tile: &StripeStateRef| {
            if let Some(view) = ctx.tile_cache.get_cached_view(tile) {
                view.alleles_at_pos(pos)
            } else if tile.byte_len > crate::tile_range_cache::PARTIAL_FETCH_MIN_TILE_BYTES {
                let prefix = ctx.tile_cache.get_or_fetch_prefix(tile)?;
                prefix.index.alleles_at_pos(pos)
            } else {
                ctx.tile_cache.get_or_load_view(tile)?.alleles_at_pos(pos)
            }
        };
        let alleles = sref.of_each_tile(&alleles_of)?;
        return Ok(alleles.into_iter().flatten().map(|(_, a)| a.uid).collect());
    }
    let facts = load_live_facts(ctx, window, stripe)?;
    Ok(facts.iter().filter_map(Fact::allele_uid).collect())
}

/// Counts of the alleles of `request` in `window`.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub(crate) fn summarize_window(
    ctx: QueryContext<'_>,
    window: WindowId,
    request: &RegionRequest<'_>,
) -> Result<Vec<RegionSiteSummary>, CoreError> {
    let mut scan = WindowScan::load(ctx, window, request)?;
    let mut rows: Vec<RegionSiteSummary> = scan
        .sites
        .iter()
        .map(|&(pos, uid)| RegionSiteSummary::empty(pos, uid))
        .collect();
    scan.visit(|event| {
        if let Visit::Stripe { site, scan, .. } = event
            && let Some(row) = rows.get_mut(site)
        {
            row.add_stripe(&scan.state, &scan.dose);
        }
        Ok(())
    })?;
    // Most sites are rare, so few distinct genotype counts occur per window.
    let mut hwe: HashMap<(u64, u64, u64), (f64, Option<f64>)> = HashMap::new();
    for row in &mut rows {
        let stats: SitePopgenStats = row.popgen_stats();
        (row.hwe_mid_p, row.inbreeding_f) = *hwe
            .entry((stats.n_hom_ref, stats.n_het, stats.n_hom_alt))
            .or_insert_with(|| (stats.hwe_mid_p(), stats.inbreeding_f()));
    }
    Ok(rows)
}
