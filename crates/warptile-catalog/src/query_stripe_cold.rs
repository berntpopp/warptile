//! Compacted tile section forward cursors for [`super::StripeScan`].

use std::collections::HashMap;
use std::sync::Arc;

use warptile_core::{CallabilityBand, CoreError};
use warptile_stripe::{CallabilityForwardCursor, ModalitySection, SitePlane, StarForwardCursor};

use crate::query_bits::Bits;
use crate::query_eval::ModEvidence;
use crate::query_overlay::{IntervalSweep, ploidy_kind, star_ploidy_kind};
use crate::tile_codec::TileAuxData;

#[derive(Clone)]
pub(crate) struct ColdSection {
    pub(crate) section: Arc<ModalitySection>,
    pub(crate) cursor: CallabilityForwardCursor,
    stars: StarForwardCursor,
    pub(crate) star_entries: Arc<HashMap<u32, usize>>,
    pub(crate) ploidy: Option<IntervalSweep>,
    /// Position of each allele's site plane, indexed by tile allele index.
    site_of: Arc<Vec<u32>>,
    pub(crate) band0: Option<IntervalSweep>,
}

const NO_SITE: u32 = u32::MAX;

impl ColdSection {
    pub(super) fn new(
        section: ModalitySection,
        words: usize,
        aux_band0: Option<&TileAuxData>,
        band0_is_pass: bool,
    ) -> Result<Self, CoreError> {
        let cursor = section.callability.forward_cursor()?;
        let group = section.modality.as_u8();
        let has_ploidy = !section.ploidy.is_empty() || !section.star_ploidy.is_empty();
        let ploidy = has_ploidy.then(|| {
            let mut sweep = IntervalSweep::new(words);
            for p in &section.ploidy {
                let kind = ploidy_kind(p.exception.copy_count());
                sweep.push(group, kind, p.local.0, p.start_0based..p.end_0based_excl);
            }
            for p in &section.star_ploidy {
                let kind = star_ploidy_kind(Some(p.exception.copy_count()));
                sweep.push(group, kind, p.local.0, p.start_0based..p.end_0based_excl);
            }
            sweep.finish();
            sweep
        });
        let band0 = aux_band0.map(|aux| {
            let mut sweep = IntervalSweep::new(words);
            let kind = if band0_is_pass {
                crate::query_overlay::PlaneKind::RefPass
            } else {
                crate::query_overlay::PlaneKind::ExplicitMissing
            };
            for &(modality, local, start, end) in &aux.band0_intervals {
                if modality == section.modality {
                    sweep.push(group, kind, local, start..end);
                }
            }
            sweep.finish();
            sweep
        });
        let mut site_of = Vec::new();
        for (site, rank) in section.sites.iter().zip(0_u32..) {
            let idx = usize::try_from(site.allele_idx()).unwrap_or(usize::MAX);
            if idx >= site_of.len() {
                site_of.resize(idx.saturating_add(1), NO_SITE);
            }
            if let Some(slot) = site_of.get_mut(idx) {
                *slot = rank;
            }
        }
        let star_entries = section
            .stars
            .iter()
            .enumerate()
            .map(|(i, s)| (s.pos_0based, i))
            .collect();
        Ok(Self {
            cursor,
            stars: StarForwardCursor::new(words),
            star_entries: Arc::new(star_entries),
            ploidy,
            site_of: Arc::new(site_of),
            band0,
            section: Arc::new(section),
        })
    }

    pub(crate) fn site(&self, allele_idx: u32) -> Option<&SitePlane> {
        let rank = *self.site_of.get(usize::try_from(allele_idx).ok()?)?;
        self.section.sites.get(usize::try_from(rank).ok()?)
    }

    pub(super) fn add_to(
        &mut self,
        pos: u32,
        win_start: u32,
        min_band: CallabilityBand,
        alleles: &[u32],
        ev: &mut ModEvidence,
    ) -> Result<(), CoreError> {
        self.cursor.seek(pos)?;
        let floor = min_band.max(CallabilityBand::Band1Low);
        self.cursor.fill_words(floor, ev.ref_pass.words_mut());
        for &idx in alleles {
            if let Some(site) = self.site(idx) {
                ev.carriers.or_bitmap(site.sets()[0]);
            }
        }
        if !self.section.spanning_deletions.is_empty()
            && let Ok(offset) = u16::try_from(pos.saturating_sub(win_start))
            && self.stars.seek(&self.section.spanning_deletions, offset)
        {
            copy_words(&mut ev.inferred_het, self.stars.het_words());
            copy_words(&mut ev.inferred_hom, self.stars.hom_words());
            ev.has_inferred = true;
        }
        if ev.has_inferred && floor > CallabilityBand::Band1Low {
            self.cursor
                .fill_words(CallabilityBand::Band1Low, ev.called.words_mut());
        } else {
            ev.called.copy_from(&ev.ref_pass);
        }
        if let Some(entry) = self
            .star_entries
            .get(&pos)
            .and_then(|&i| self.section.stars.get(i))
        {
            ev.star_het.or_bitmap(&entry.star_het);
            ev.star_hom.or_bitmap(&entry.star_hom);
            ev.has_star = true;
        }
        for sweep in [&mut self.ploidy, &mut self.band0].into_iter().flatten() {
            sweep.seek(pos);
            sweep.add_to(ev.modality.as_u8(), false, ev);
        }
        Ok(())
    }
}

fn copy_words(dst: &mut Bits, src: &[u64]) {
    for (d, s) in dst.words_mut().iter_mut().zip(src) {
        *d = *s;
    }
}
