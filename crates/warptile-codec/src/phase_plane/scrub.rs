//! Removes subjects from an encoded phase block without building its sets.

use std::collections::BTreeMap;

use crate::RoaringBitmap as Bitmap;
use warptile_core::CoreError;

use super::order::{HaplotypeOrder, Scrubber, SiteCalls};
use super::range_coder::{Decoder, Encoder};
use super::{
    PhasePlane, PhaseRun, PhaseSiteRef, encode_block, parse_block, scrub_runs, scrub_sets,
    site_calls, subject_bound,
};

/// A phase block whose order bits are still encoded for the genotypes it was stored with.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StoredPhase {
    pub(super) runs: Vec<PhaseRun>,
    /// Order of calls that are not phased, by allele index.
    pub(super) unphased: BTreeMap<u32, Bitmap>,
    pub(super) star_first: BTreeMap<u32, Bitmap>,
    pub(super) order_bits: Vec<u8>,
}

impl StoredPhase {
    /// Parses a block written by [`PhasePlane::encode_wire`], leaving its order bits encoded.
    ///
    /// # Errors
    /// Returns wire errors, or [`CoreError::Codec`] for an unknown version or invalid lists.
    pub fn parse(bytes: &[u8]) -> Result<Self, CoreError> {
        let (mut stored, order_bits) = parse_block(bytes)?;
        stored.order_bits = order_bits.to_vec();
        Ok(stored)
    }

    /// Writes the block.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an empty run, or framing errors.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        encode_block(
            &self.runs,
            &self.unphased,
            &self.star_first,
            &self.order_bits,
        )
    }

    /// Removes `subjects`. `sites` are the genotypes that the block was stored with, from which
    /// `subjects` are still to be removed. The result is the block that
    /// [`PhasePlane::encode_wire`] writes without them.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the order bits do not fit `sites`.
    pub fn scrub_subjects(
        &mut self,
        subjects: &Bitmap,
        sites: &[PhaseSiteRef<'_>],
    ) -> Result<(), CoreError> {
        if let Some(order_bits) = self.scrub_order(subjects, sites)? {
            scrub_runs(&mut self.runs, subjects);
            scrub_sets(&mut self.unphased, subjects);
            scrub_sets(&mut self.star_first, subjects);
            self.order_bits = order_bits;
            return Ok(());
        }
        let mut plane = PhasePlane::decode_wire(&self.encode_wire()?, sites)?;
        plane.scrub_subjects(subjects);
        let kept: Vec<[Bitmap; 3]> = sites
            .iter()
            .map(|s| [s.carriers, s.hom_alt, s.phased].map(|set| set.andnot(subjects)))
            .collect();
        let sites: Vec<PhaseSiteRef<'_>> = sites
            .iter()
            .zip(&kept)
            .map(|(site, [carriers, hom_alt, phased])| PhaseSiteRef {
                site_key: site.site_key,
                carriers,
                hom_alt,
                phased,
                first: None,
            })
            .collect();
        *self = Self::parse(&plane.encode_wire(&sites)?)?;
        Ok(())
    }

    /// Codes the order bits again while reading them. `None` if the order of the haplotypes would
    /// develop differently without `subjects`.
    pub(super) fn scrub_order(
        &self,
        subjects: &Bitmap,
        sites: &[PhaseSiteRef<'_>],
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let bound = subject_bound(sites)?;
        let removed: Vec<u32> = subjects.iter().take_while(|s| *s < bound).collect();
        if removed.is_empty() {
            return Ok(Some(self.order_bits.clone()));
        }
        // A smaller bound renumbers the haplotypes.
        let Some(mut scrubber) = Scrubber::new(HaplotypeOrder::new(bound)?, removed) else {
            return Ok(None);
        };
        let mut decoder = Decoder::new(&self.order_bits);
        let mut encoder = Encoder::new();
        for site in sites {
            let phased_het = site.phased.andnot(site.hom_alt);
            let calls: SiteCalls<'_> = site_calls(site, &phased_het);
            if !scrubber.recode_site(&calls, &mut decoder, &mut encoder) {
                return Ok(None);
            }
        }
        decoder.finish()?;
        Ok(Some(encoder.finish()))
    }

    /// Renumbers alleles; alleles without a new number must have lost all carriers.
    pub fn remap_alleles(&mut self, new_index: impl Fn(u32) -> Option<u32>) {
        let old = std::mem::take(&mut self.unphased);
        self.unphased = old
            .into_iter()
            .filter_map(|(allele, set)| Some((new_index(allele)?, set)))
            .collect();
    }
}
