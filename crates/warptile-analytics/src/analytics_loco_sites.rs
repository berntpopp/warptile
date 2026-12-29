//! Which sites predict in [`crate::analytics_loco`], and their genotypes.
//!
//! Neighbours tell much the same. Every window is cut into parts of the same length, and the first
//! usable sites of a part are taken.

use crate::AnalyticsEngine;
use std::borrow::Cow;
use std::ops::Range;
use std::sync::atomic::{AtomicBool, Ordering};

use rayon::prelude::*;
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId,
};

use crate::analytics::usize_to_f64;
use crate::analytics_folds::{Folds, Variant};
use crate::analytics_gwas::GwasRegion;
use crate::analytics_loco::LocoOptions;
use crate::analytics_loco_memory::as_u64;
use crate::analytics_sites::{SiteGenotypes, SubjectIndex, for_each_site};
use warptile_catalog::engine::WarptileEngine;
use warptile_catalog::ordered::map_few_in_order;
use warptile_catalog::query_window::RegionRequest;

/// Most parts of a window on average.
const PARTS_PER_WINDOW: usize = 16;

/// A part of a window.
struct Part {
    window: WindowId,
    range: Range<u32>,
}

/// A site that predicts.
#[derive(Clone, Copy)]
struct Site {
    /// Number of the part.
    part: usize,
    pos: u32,
}

/// Reads the sites that predict.
pub(crate) struct Sites<'a> {
    engine: &'a WarptileEngine,
    index: &'a SubjectIndex,
    options: &'a LocoOptions,
    modality: Option<ModalitySlot>,
    parts: Vec<Part>,
    /// Most sites of a part.
    most: usize,
    by_contig: Vec<(ContigId, Vec<Site>)>,
    /// Genotypes by contig, if there is enough memory.
    genotypes: Option<Vec<Vec<Variant>>>,
    /// Sites within the limits of the options, if all were looked at.
    pub(crate) usable: Option<usize>,
}

/// Cuts windows into at most `sites` parts of about the same length, and how many sites each may
/// have. With more windows than sites, some windows are left out.
fn cut(windows: &[WindowId], sites: usize) -> (Vec<Part>, usize) {
    let all = windows.len().max(1);
    let parts = match sites {
        0 => all,
        sites => sites.min(all.saturating_mul(PARTS_PER_WINDOW)),
    };
    let most = sites.checked_div(parts).filter(|most| *most > 0);
    let before = |nth: usize| nth.saturating_mul(parts) / all;
    let mut out = Vec::with_capacity(parts);
    for (nth, &window) in windows.iter().enumerate() {
        let parts = as_u64(before(nth.saturating_add(1)).saturating_sub(before(nth)));
        let (start, end) = (window.start_pos_0based(), window.end_pos_0based());
        let border = |part: u64| {
            let offset = end.saturating_sub(start).saturating_mul(part) / parts.max(1);
            u32::try_from(start.saturating_add(offset)).unwrap_or(u32::MAX)
        };
        out.extend((0..parts).map(|part| Part {
            window,
            range: border(part)..border(part.saturating_add(1)),
        }));
    }
    (out, most.unwrap_or(usize::MAX))
}

impl<'a> Sites<'a> {
    /// Finds the sites. Their genotypes are kept if they need at most `memory` bytes.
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
        let (parts, most) = cut(&windows, options.max_sites);
        let mut out = Self {
            engine,
            index,
            options,
            modality,
            parts,
            most,
            by_contig: Vec::new(),
            genotypes: None,
            usable: None,
        };
        let mut by_window: Vec<Range<usize>> = Vec::new();
        for parts in out.parts.chunk_by(|a, b| a.window == b.window) {
            let start = by_window.last().map_or(0, |parts| parts.end);
            by_window.push(start..start.saturating_add(parts.len()));
        }
        let mut complete = by_window.len() == windows.len();
        let mut by_contig: Vec<(ContigId, Vec<Site>)> = Vec::new();
        let mut genotypes: Vec<Vec<Variant>> = Vec::new();
        let (keep, mut used) = (AtomicBool::new(memory > 0), 0_u64);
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
            &by_window,
            ahead,
            |parts| {
                let (mut found, complete) = out.read(parts, folds)?;
                let sites: Vec<Site> = found.iter().map(|(site, _)| *site).collect();
                if !keep.load(Ordering::Relaxed) {
                    found.clear();
                }
                Ok((sites, found, complete))
            },
            |(sites, found, all)| {
                complete &= all;
                let part = sites.first().and_then(|site| out.parts.get(site.part));
                let Some(contig) = part.map(|part| part.window.contig) else {
                    return Ok(());
                };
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
        out.by_contig = by_contig;
        out.usable = complete.then(|| out.count());
        out.genotypes = keep.into_inner().then_some(genotypes);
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
        let window = |site: &Site| self.parts.get(site.part).map(|part| part.window);
        let windows: Vec<&[Site]> = sites.chunk_by(|a, b| window(a) == window(b)).collect();
        let read = windows.par_iter().map(|sites| {
            let (Some(first), Some(last)) = (sites.first(), sites.last()) else {
                return Ok(Vec::new());
            };
            let parts = first.part..last.part.saturating_add(1);
            let (found, _) = self.read(&parts, folds)?;
            let wanted = first.pos..=last.pos;
            let found = found
                .into_iter()
                .filter(|(site, _)| wanted.contains(&site.pos));
            Ok(found.map(|(_, variant)| variant).collect())
        });
        let read: Vec<Vec<Variant>> = read.collect::<Result<_, CoreError>>()?;
        Ok(Cow::Owned(read.into_iter().flatten().collect()))
    }

    /// The first usable sites with one alternative allele of each of some parts of a window, and
    /// whether there are no more.
    fn read(
        &self,
        wanted: &Range<usize>,
        folds: &Folds,
    ) -> Result<(Vec<(Site, Variant)>, bool), CoreError> {
        let mut out: Vec<(Site, Variant)> = Vec::new();
        let parts = self.parts.get(wanted.clone()).unwrap_or_default();
        let (Some(first), Some(last)) = (parts.first(), parts.last()) else {
            return Ok((out, true));
        };
        let request = RegionRequest {
            contig: first.window.contig,
            range: first.range.start..last.range.end,
            order: PrecedenceOrder::default_for_class(VariantClass::Snv),
            only: self.modality,
            alleles: None,
        };
        // Parts from the one of the site before, and how many sites that one has.
        let mut ahead = wanted.clone().zip(parts).peekable();
        let mut taken = 0_usize;
        // The position before, and whether its only allele is the last of `out`.
        let mut before: Option<(u32, bool)> = None;
        let (mut complete, mut finished) = (true, false);
        let ctx = self.engine.query_context();
        let read = self.engine.leaving_tile_cache(first.window, || {
            // One visit for all parts, because the genotypes of a window are decoded together.
            for_each_site(ctx, self.index, first.window, &request, |site| {
                if let Some((pos, kept)) = &mut before
                    && *pos == site.pos
                {
                    if std::mem::take(kept) {
                        out.pop();
                        taken = taken.saturating_sub(1);
                    }
                    return Ok(());
                }
                before = Some((site.pos, false));
                while ahead
                    .next_if(|(_, part)| part.range.end <= site.pos)
                    .is_some()
                {
                    taken = 0;
                }
                let Some(&(part, _)) = ahead.peek() else {
                    return Ok(());
                };
                if taken >= self.most {
                    complete = false;
                    if part.saturating_add(1) < wanted.end {
                        return Ok(());
                    }
                    finished = true;
                    // Nothing else ends the visit.
                    return Err(CoreError::Codec("enough sites".to_owned()));
                }
                if let Some(variant) = usable(site, folds, self.options) {
                    before = Some((site.pos, true));
                    taken = taken.saturating_add(1);
                    let pos = site.pos;
                    out.push((Site { part, pos }, variant));
                }
                Ok(())
            })
        });
        if !finished {
            read?;
        }
        Ok((out, complete))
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
mod tests {
    use super::*;

    #[test]
    fn parts_are_spread_evenly() {
        let window = |window_idx| WindowId {
            contig: ContigId(1),
            window_idx,
        };
        let windows: Vec<WindowId> = (0..100).map(window).collect();
        let parts_of = |sites| {
            let (parts, most) = cut(&windows, sites);
            let count = |w| parts.iter().filter(|p| p.window == window(w)).count();
            ((0..100).map(count).collect::<Vec<_>>(), most)
        };
        assert_eq!(parts_of(0), (vec![1; 100], usize::MAX));
        assert_eq!(parts_of(200), (vec![2; 100], 1));
        assert_eq!(parts_of(100_000), (vec![16; 100], 62));
        let (parts, most) = parts_of(250);
        assert_eq!((parts.iter().sum::<usize>(), most), (250, 1));
        assert!(parts.iter().all(|n| [2, 3].contains(n)));
        let (parts, most) = parts_of(20);
        assert_eq!((parts.iter().sum::<usize>(), most), (20, 1));
        assert!(parts.chunks(5).all(|five| five.iter().sum::<usize>() == 1));

        let (parts, _) = cut(&windows, 300);
        let ends = parts.iter().map(|p| p.range.end);
        let starts = parts.iter().map(|p| p.range.start);
        assert!(ends.zip(starts.skip(1)).all(|(end, start)| end == start));
    }
}
