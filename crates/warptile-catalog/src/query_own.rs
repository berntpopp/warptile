//! Calls on the record of the queried allele that are less complete than the call at its position.
//!
//! The evidence of a position is shared by all alleles there. For the few subjects and alleles with
//! [own calls](crate::facts::OwnFact) it is adjusted before the evaluator runs.

use croaring::Bitmap;

use crate::facts::OwnFact;
use crate::query_bits::Bits;
use crate::query_eval::{LocusState, ModEvidence};
use crate::query_stripe::StripeScan;

/// Own calls of one modality on one allele.
struct OwnMasks {
    missing: Bits,
    single: Bits,
    /// Carriers of the allele among `single`.
    carriers: Bits,
}

impl ModEvidence {
    /// Replaces the calls of the subjects in `own`.
    fn apply_own(&mut self, own: &OwnMasks) {
        for bits in [
            &mut self.ref_pass,
            &mut self.called,
            &mut self.carriers,
            &mut self.star_het,
            &mut self.star_hom,
            &mut self.inferred_het,
            &mut self.inferred_hom,
        ] {
            bits.andnot(&own.missing);
        }
        if own.single.is_empty() {
            return;
        }
        // The single copy of a carrier is the allele itself.
        for bits in [
            &mut self.star_het,
            &mut self.star_hom,
            &mut self.inferred_het,
            &mut self.inferred_hom,
        ] {
            bits.andnot(&own.carriers);
        }
        self.ploidy_zero.andnot(&own.single);
        self.ploidy_dip.andnot(&own.single);
        self.ploidy_hap.or(&own.single);
        self.has_ploidy = true;
    }

    /// Applies the own calls of a tile, and those of `hot` that belong to this modality. `cold` are
    /// the subjects the tile answers for (`None` = all), and `carriers` everybody who has the allele.
    pub(crate) fn apply_own_calls(
        &mut self,
        tile: Option<&warptile_stripe::OwnCalls>,
        cold: Option<&Bits>,
        hot: &[(u32, OwnFact)],
        carriers: Bits,
    ) {
        let words = carriers.as_words().len();
        let load = |set: Option<&Bitmap>| {
            let mut bits = set.map_or_else(|| Bits::new(words), |s| Bits::from_bitmap(words, s));
            if let Some(cold) = cold {
                bits.and(cold);
            }
            bits
        };
        let mut own = OwnMasks {
            missing: load(tile.map(|o| &o.missing)),
            single: load(tile.map(|o| &o.single)),
            carriers,
        };
        for (_, fact) in hot.iter().filter(|(_, o)| o.modality == self.modality) {
            let set = if fact.copies == 0 {
                &mut own.missing
            } else {
                &mut own.single
            };
            set.set(fact.subject.local_id().0);
        }
        own.carriers.and(&own.single);
        self.apply_own(&own);
    }
}

/// Evidence and genotypes shared by the alleles of a position, kept while an allele differs.
pub(crate) struct SharedLocus {
    evidence: Vec<ModEvidence>,
    state: LocusState,
}

impl StripeScan<'_> {
    /// Goes back to the evidence shared by all alleles of the position.
    pub(crate) fn deselect(&mut self) {
        if let Some(shared) = self.shared.take() {
            self.evidence = shared.evidence;
            self.state = shared.state;
        }
    }

    /// Makes [`Self::evidence`] and [`Self::state`] those of one allele at the current position.
    pub(crate) fn select(&mut self, tile_idx: Option<u32>, uid: &warptile_core::AlleleUid) {
        self.deselect();
        let hot = self.hot.as_ref();
        let hot_own = hot.map_or(&[][..], |h| h.own_of(self.pos, uid));
        let tile_own = |section: &warptile_stripe::ModalitySection| {
            tile_idx.is_some_and(|idx| section.own_calls_of(idx).is_some())
        };
        if hot_own.is_empty() && !self.sections().any(tile_own) {
            return;
        }
        let shared = SharedLocus {
            evidence: self.evidence.clone(),
            state: self.state.clone(),
        };
        for (ev, cold) in self.evidence.iter_mut().zip(&self.cold) {
            let mut carriers = Bits::new(self.words);
            let mut tile = None;
            if let (Some(cold), Some(idx)) = (cold, tile_idx) {
                tile = cold.section.own_calls_of(idx);
                if let Some(site) = cold.site(idx) {
                    carriers.or_bitmap(site.carriers());
                }
            }
            if let Some(mask) = &self.cold_mask {
                carriers.and(mask);
            }
            let calls = hot.map_or(&[][..], |h| h.calls_of(self.pos, uid));
            for (_, call) in calls.iter().filter(|(_, c)| c.modality == ev.modality) {
                carriers.set(call.subject.local_id().0);
            }
            ev.apply_own_calls(tile, self.cold_mask.as_ref(), hot_own, carriers);
        }
        let par = self.ctx.in_par(self.contig, self.pos);
        self.state.evaluate(&self.evidence, &self.expected, par);
        self.shared = Some(shared);
    }
}
