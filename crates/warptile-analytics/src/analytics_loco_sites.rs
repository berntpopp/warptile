//! Which sites predict in [`crate::analytics_loco`], and their genotypes.
//!
//! Usable biallelic sites across all autosomes are discovered and thinned proportionally across
//! usable sites (instead of uniform genomic 16 kb buckets), so whole-exome (WES) cohorts utilize
//! up to `max_sites` without starving on empty intronic/intergenic buckets (`#67.1`), while WGS
//! cohorts retain even genome-wide spread.

use std::borrow::Cow;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};

use rayon::prelude::*;
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_few_in_order;
use warptile_catalog::query_window::RegionRequest;
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::AnalyticsEngine;
use crate::analytics::usize_to_f64;
use crate::analytics_folds::{Folds, Variant};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_loco::LocoOptions;
use crate::analytics_loco_memory::as_u64;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};

/// A selected predictor site anchored in its `64 kb` window.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Site {
    window: WindowId,
    pos: u32,
}

/// Reads the sites that predict.
pub(crate) struct Sites<'a> {
    engine: &'a WarptileEngine,
    index: &'a SubjectIndex,
    options: &'a LocoOptions,
    modality: Option<ModalitySlot>,
    by_contig: Vec<(ContigId, Vec<Site>)>,
    /// Genotypes by contig, if there is enough memory.
    genotypes: Option<Vec<Vec<Variant>>>,
    /// Total usable biallelic sites within the frequency and call-rate limits across autosomes;
    /// `None` when sites were thinned to preserve legacy `LocoPrediction::usable_sites` contract.
    pub(crate) usable: Option<usize>,
    /// Exact count of usable biallelic autosomal sites discovered prior to thinning (`M7`).
    pub(crate) total_usable: usize,
}

/// Selects `min(total, max_sites)` evenly spaced indices from `0..total` (or all when
/// `max_sites == 0`).
///
/// Allocating quota by usable-site rank rather than empty genomic bins guarantees that sparse
/// capture-target cohorts (WES) use up to `min(total, max_sites)` predictors while dense WGS
/// cohorts remain evenly spaced across chromosomes (`#67.1`).
pub(crate) fn select_usable_indices(total: usize, max_sites: usize) -> Vec<usize> {
    if max_sites == 0 || total <= max_sites {
        return (0..total).collect();
    }
    let total_u = total as u128;
    let max_u = max_sites as u128;
    let half = total_u / 2;
    let last = total.saturating_sub(1);
    (0..max_sites)
        .map(|k| {
            let num = (k as u128).saturating_mul(total_u).saturating_add(half);
            usize::try_from(num / max_u).unwrap_or(last).min(last)
        })
        .collect()
}

/// Per-contig selected sites list.
type ContigSites = Vec<(ContigId, Vec<Site>)>;
/// Optional per-contig materialized genotypes.
type ContigGenotypes = Option<Vec<Vec<Variant>>>;

/// Thins discovered per-contig usable sites (and optional in-memory genotypes) down to
/// `min(total, max_sites)` evenly spaced usable sites across all autosomes.
fn thin_by_usable_sites(
    all_sites: ContigSites,
    all_genotypes: ContigGenotypes,
    max_sites: usize,
) -> (ContigSites, ContigGenotypes) {
    let total: usize = all_sites.iter().map(|(_, s)| s.len()).sum();
    if max_sites == 0 || total <= max_sites {
        return (all_sites, all_genotypes);
    }
    let chosen = select_usable_indices(total, max_sites);
    let mut chosen_iter = chosen.into_iter().peekable();
    let mut kept_sites: Vec<(ContigId, Vec<Site>)> = Vec::with_capacity(all_sites.len());
    let mut kept_genos: Option<Vec<Vec<Variant>>> = all_genotypes
        .as_ref()
        .map(|_| Vec::with_capacity(all_sites.len()));
    let mut global_idx = 0_usize;
    let mut genos_iter = all_genotypes.into_iter().flatten();
    for (contig, sites) in all_sites {
        let mut contig_sites = Vec::new();
        let mut contig_genos = kept_genos.as_ref().map(|_| Vec::new());
        let mut g_iter = genos_iter.next().into_iter().flatten();
        for site in sites {
            let variant = g_iter.next();
            if chosen_iter.next_if_eq(&global_idx).is_some() {
                contig_sites.push(site);
                if let (Some(dst), Some(v)) = (contig_genos.as_mut(), variant) {
                    dst.push(v);
                }
            }
            global_idx = global_idx.saturating_add(1);
        }
        if !contig_sites.is_empty() {
            kept_sites.push((contig, contig_sites));
            if let (Some(dst), Some(cg)) = (kept_genos.as_mut(), contig_genos) {
                dst.push(cg);
            }
        }
    }
    (kept_sites, kept_genos)
}

impl<'a> Sites<'a> {
    /// Finds the sites. Their genotypes are kept if they need at most `memory` bytes.
    #[allow(clippy::too_many_lines)]
    pub(crate) fn find(
        engine: &'a WarptileEngine,
        index: &'a SubjectIndex,
        folds: &Folds,
        options: &'a LocoOptions,
        modality: Option<ModalitySlot>,
        memory: u64,
    ) -> Result<Self, CoreError> {
        let ctx = engine.query_context();
        ctx.ensure_hydrated()?;
        let manifest = ctx.manifest;
        let mut windows = engine.gwas_windows(GwasRegion::default());
        windows.retain(|w| manifest.contig_kind(w.contig) == ContigPloidyKind::Autosome);
        let mut out = Self {
            engine,
            index,
            options,
            modality,
            by_contig: Vec::new(),
            genotypes: None,
            usable: None,
            total_usable: 0,
        };
        let mut by_contig: Vec<(ContigId, Vec<Site>)> = Vec::new();
        let mut genotypes: Vec<Vec<Variant>> = Vec::new();
        // M7: When `max_sites > 0`, discover usable positions FIRST without buffering millions of
        // unthinned WGS genotypes in RAM; load genotypes ONLY for the thinned subset if it fits!
        let defer_genotypes = options.max_sites > 0;
        let (keep, mut used) = (AtomicBool::new(!defer_genotypes && memory > 0), 0_u64);
        let per_window = as_u64(folds.n_words())
            .saturating_mul(24)
            .saturating_mul(1_000)
            .max(1);
        let ahead = if memory > 0 {
            usize::try_from((memory / 4) / per_window)
                .unwrap_or(usize::MAX)
                .max(1)
        } else {
            rayon::current_num_threads().max(1)
        };
        map_few_in_order(
            &windows,
            ahead,
            |&window| {
                let mut found = out.read_window(window, None, folds)?;
                let sites: Vec<Site> = found.iter().map(|(site, _)| *site).collect();
                if !keep.load(Ordering::Relaxed) {
                    found.clear();
                }
                Ok((window.contig, sites, found))
            },
            |(contig, sites, found)| {
                if sites.is_empty() {
                    return Ok(());
                }
                if by_contig.last().is_none_or(|(last, _)| *last != contig) {
                    by_contig.push((contig, Vec::new()));
                    genotypes.push(Vec::new());
                }
                if let Some((_, known)) = by_contig.last_mut() {
                    known.extend(sites);
                }
                if keep.load(Ordering::Relaxed)
                    && let Some(kept) = genotypes.last_mut()
                {
                    for (_, variant) in found {
                        used = used.saturating_add(variant.bytes());
                        kept.push(variant);
                    }
                    if used > memory {
                        keep.store(false, Ordering::Relaxed);
                        for kept in &mut genotypes {
                            *kept = Vec::new();
                        }
                    }
                }
                Ok(())
            },
        )?;
        let total_usable: usize = by_contig.iter().map(|(_, s)| s.len()).sum();
        let thinned = options.max_sites > 0 && total_usable > options.max_sites;
        let kept_opt = keep.into_inner().then_some(genotypes);
        let (thinned_sites, mut thinned_genos) =
            thin_by_usable_sites(by_contig, kept_opt, options.max_sites);
        out.by_contig = thinned_sites;
        out.usable = (!thinned).then_some(total_usable);
        out.total_usable = total_usable;

        // If genotypes were deferred during thinning, check whether the thinned subset fits in
        // `memory` and cache ONLY those selected sites so we never overshoot RAM on WGS cohorts.
        if defer_genotypes && memory > 0 && thinned_genos.is_none() {
            let selected_count = out.count();
            let est_bytes =
                as_u64(selected_count).saturating_mul(as_u64(folds.n_words()).saturating_mul(24));
            if selected_count > 0 && est_bytes <= memory {
                let mut cached_by_contig: Vec<Vec<Variant>> =
                    Vec::with_capacity(out.by_contig.len());
                let mut cached_bytes = 0_u64;
                let mut fits = true;
                for contig_idx in 0..out.by_contig.len() {
                    let count = out
                        .by_contig
                        .get(contig_idx)
                        .map_or(0, |(_, sites)| sites.len());
                    let loaded = out.genotypes(folds, contig_idx, &(0..count))?.into_owned();
                    cached_bytes =
                        cached_bytes.saturating_add(loaded.iter().map(Variant::bytes).sum::<u64>());
                    if cached_bytes > memory {
                        fits = false;
                        break;
                    }
                    cached_by_contig.push(loaded);
                }
                if fits {
                    thinned_genos = Some(cached_by_contig);
                }
            }
        }
        out.genotypes = thinned_genos;
        Ok(out)
    }

    pub(crate) fn contigs(&self) -> Vec<ContigId> {
        self.by_contig.iter().map(|(contig, _)| *contig).collect()
    }

    /// Sites of each contig.
    pub(crate) fn counts(&self) -> Vec<usize> {
        self.by_contig.iter().map(|(_, s)| s.len()).collect()
    }

    pub(crate) fn count(&self) -> usize {
        self.by_contig.iter().map(|(_, s)| s.len()).sum()
    }

    /// Bytes of the genotypes that are kept.
    pub(crate) fn held(&self) -> u64 {
        let kept = self.genotypes.iter().flatten().flatten();
        kept.map(Variant::bytes).sum()
    }

    /// Frees the genotypes. [`Self::genotypes`] then reads them again.
    pub(crate) fn forget(&mut self) {
        self.genotypes = None;
    }

    /// Genotypes of the sites `wanted` of a contig.
    pub(crate) fn genotypes(
        &self,
        folds: &Folds,
        contig: usize,
        wanted: &Range<usize>,
    ) -> Result<Cow<'_, [Variant]>, CoreError> {
        if let Some(kept) = &self.genotypes {
            let kept = kept.get(contig).and_then(|kept| kept.get(wanted.clone()));
            return Ok(Cow::Borrowed(kept.unwrap_or_default()));
        }
        let sites = self.by_contig.get(contig).map(|(_, sites)| sites);
        let sites = sites
            .and_then(|s| s.get(wanted.clone()))
            .unwrap_or_default();
        let windows: Vec<&[Site]> = sites.chunk_by(|a, b| a.window == b.window).collect();
        let read = windows.par_iter().map(|window_sites| {
            let Some(first) = window_sites.first() else {
                return Ok(Vec::new());
            };
            let positions: Vec<u32> = window_sites.iter().map(|s| s.pos).collect();
            let found = self.read_window(first.window, Some(&positions), folds)?;
            Ok(found.into_iter().map(|(_, variant)| variant).collect())
        });
        let read: Vec<Vec<Variant>> = read.collect::<Result<_, CoreError>>()?;
        Ok(Cow::Owned(read.into_iter().flatten().collect()))
    }

    /// Reads all usable biallelic sites in `window`, optionally restricting to the sorted list of
    /// `selected_positions` (for out-of-core re-reads).
    fn read_window(
        &self,
        window: WindowId,
        selected_positions: Option<&[u32]>,
        folds: &Folds,
    ) -> Result<Vec<(Site, Variant)>, CoreError> {
        let (start, end) = match selected_positions {
            Some(positions) => {
                let (Some(&first), Some(&last)) = (positions.first(), positions.last()) else {
                    return Ok(Vec::new());
                };
                (first, last.saturating_add(1))
            }
            None => (
                u32::try_from(window.start_pos_0based()).unwrap_or(u32::MAX),
                u32::try_from(window.end_pos_0based()).unwrap_or(u32::MAX),
            ),
        };
        let request = RegionRequest {
            contig: window.contig,
            range: start..end,
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: self.modality,
            alleles: None,
        };
        let mut out: Vec<(Site, Variant)> = Vec::new();
        // The position before, and whether its only allele is currently the last entry of `out`.
        let mut before: Option<(u32, bool)> = None;
        let ctx = self.engine.query_context();
        self.engine.leaving_tile_cache(window, || {
            for_each_site(ctx, self.index, window, &request, |site| {
                if let Some((pos, kept)) = &mut before
                    && *pos == site.pos
                {
                    // Multi-allelic position: discard any previously pushed allele at this locus.
                    if std::mem::take(kept) {
                        out.pop();
                    }
                    return Ok(());
                }
                before = Some((site.pos, false));
                if let Some(positions) = selected_positions
                    && positions.binary_search(&site.pos).is_err()
                {
                    return Ok(());
                }
                if let Some(variant) = usable(site, folds, self.options) {
                    before = Some((site.pos, true));
                    out.push((
                        Site {
                            window,
                            pos: site.pos,
                        },
                        variant,
                    ));
                }
                Ok(())
            })
        })?;
        Ok(out)
    }
}

fn usable(site: &SiteGenotypes, folds: &Folds, options: &LocoOptions) -> Option<Variant> {
    // Most alleles are too rare, which their carriers alone show when not already in bit planes.
    let everybody = usize_to_f64(folds.subjects());
    let is_listed = site.planes.iter().all(Vec::is_empty);
    if is_listed
        && usize_to_f64(site.carriers.len()) < options.min_maf * options.min_call_rate * everybody
    {
        return None;
    }
    let variant = Variant::from_compact_site(folds, site)?;
    let called = everybody - usize_to_f64(variant.missing());
    (called >= options.min_call_rate * everybody && 0.5 * variant.mean() >= options.min_maf)
        .then_some(variant)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn usable_site_thinning_utilizes_full_quota_on_sparse_wes_windows() {
        // Simulate WES: 1000 genomic windows, only 50 exonic windows have 400 usable SNPs each
        // (20,000 total usable SNPs), max_sites = 100,000 -> MUST keep all 20,000 (not starved!).
        let mut sites_chr1 = Vec::new();
        for w in 0..50_u32 {
            let win = WindowId {
                contig: ContigId(1),
                window_idx: w * 20,
            };
            for i in 0..400_u32 {
                sites_chr1.push(Site {
                    window: win,
                    pos: w * 20 * 65_536 + i * 10,
                });
            }
        }
        let (kept, _) =
            thin_by_usable_sites(vec![(ContigId(1), sites_chr1.clone())], None, 100_000);
        assert_eq!(kept[0].1.len(), 20_000);

        // When total usable (20,000) exceeds max_sites (5,000), keep EXACTLY 5,000 evenly spread
        // proportionally across the 50 exonic windows (~100 per exonic window, strictly increasing).
        let (thinned, _) = thin_by_usable_sites(vec![(ContigId(1), sites_chr1)], None, 5_000);
        assert_eq!(thinned[0].1.len(), 5_000);
        for pair in thinned[0].1.windows(2) {
            assert!(pair[0].pos < pair[1].pos);
        }
        let per_win_min = (0..50_u32)
            .map(|w| {
                thinned[0]
                    .1
                    .iter()
                    .filter(|s| s.window.window_idx == w * 20)
                    .count()
            })
            .min()
            .unwrap();
        assert_eq!(per_win_min, 100);
    }

    #[test]
    fn select_usable_indices_is_strictly_increasing_and_exact() {
        for (total, max_sites) in [
            (0, 10),
            (5, 0),
            (5, 10),
            (5, 4),
            (100, 33),
            (150_000, 100_000),
        ] {
            let idxs = select_usable_indices(total, max_sites);
            let expected = if max_sites == 0 {
                total
            } else {
                total.min(max_sites)
            };
            assert_eq!(idxs.len(), expected);
            for pair in idxs.windows(2) {
                assert!(pair[0] < pair[1]);
            }
            if let Some(&last) = idxs.last() {
                assert!(last < total);
            }
        }
    }
}
