//! Calls on the record of the queried allele that are less complete than the call at its position.
//!
//! The evidence of a position is shared by all alleles there. For the few subjects and alleles with
//! [own calls](crate::facts::OwnFact) it is adjusted before the evaluator runs.

use warptile_codec::RoaringBitmap as Bitmap;

use crate::facts::OwnFact;
use crate::query_bits::Bits;
use crate::query_eval::{
    AlleleDose, ExpectedPloidy, LocusState, ModEvidence, apply_assume_hom_ref_all,
};
use crate::query_stripe::StripeScan;

/// Own calls of one modality on one allele.
struct OwnMasks {
    missing: Bits,
    single: Bits,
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
        if !own.missing.is_empty() {
            // Preserve explicit `./.` on the allele's own record against `--assume-hom-ref` (`H2`).
            self.explicit_missing.or(&own.missing);
            self.has_explicit_missing = true;
        }
        if own.single.is_empty() {
            return;
        }
        // A recorded absence of the locus stays.
        self.ploidy_dip.andnot(&own.single);
        self.ploidy_hap.or(&own.single);
        self.has_ploidy = true;
    }

    /// Applies the own calls of a tile, and those of `hot` that belong to this modality. `cold` are
    /// the subjects the tile answers for (`None` = all).
    pub(crate) fn apply_own_calls(
        &mut self,
        tile: Option<&warptile_stripe::OwnCalls>,
        cold: Option<&Bits>,
        hot: &[(u32, OwnFact)],
    ) {
        let words = self.called.as_words().len();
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
        };
        for (_, fact) in hot.iter().filter(|(_, o)| o.modality == self.modality) {
            let set = if fact.copies == 0 {
                &mut own.missing
            } else {
                &mut own.single
            };
            set.set(fact.subject.local_id().0);
        }
        self.apply_own(&own);
    }
}

impl LocusState {
    /// Whether a record with `*` leaves less room than `dose` needs.
    fn has_star_conflict(&self, dose: &AlleleDose) -> bool {
        let stars = self
            .star_one
            .as_words()
            .iter()
            .zip(self.star_two.as_words());
        let doses = dose.one.as_words().iter().zip(dose.two.as_words());
        let mut words = stars.zip(doses).zip(self.dip.as_words());
        self.has_star
            && words.any(|(((s1, s2), (one, two)), dip)| {
                (two & (s1 | s2)) | (one & (s2 | (s1 & !dip))) != 0
            })
    }

    /// Leaves to `*` only the copies that `dose` does not need. Returns whether anything changed.
    pub(crate) fn fit_stars(
        &mut self,
        dose: &AlleleDose,
        expected: &ExpectedPloidy,
        par: bool,
    ) -> bool {
        if !self.has_star_conflict(dose) {
            return false;
        }
        let stars = self.star_one.words_mut().iter_mut();
        let stars = stars.zip(self.star_two.words_mut());
        let doses = dose.one.as_words().iter().zip(dose.two.as_words());
        for (((s1, s2), (one, two)), dip) in stars.zip(doses).zip(self.dip.as_words()) {
            *s1 = (*s1 | (*s2 & one)) & !two & !(one & !dip);
            *s2 &= !(one | two);
        }
        self.finish_counts(expected, par);
        true
    }
}

/// Evidence and genotypes shared by the alleles of a position, kept while an allele differs.
#[derive(Clone)]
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

    /// Fits the `*` copies of the position to [`Self::dose`].
    pub(crate) fn fit_stars(&mut self) {
        if !self.state.has_star_conflict(&self.dose) {
            return;
        }
        if self.shared.is_none() {
            self.shared = Some(SharedLocus {
                evidence: self.evidence.clone(),
                state: self.state.clone(),
            });
        }
        let par = self.ctx.in_par(self.contig, self.pos);
        self.state.fit_stars(&self.dose, &self.expected, par);
    }

    /// Makes [`Self::evidence`] and [`Self::state`] those of one allele at the current position.
    pub(crate) fn select(&mut self, tile_idx: Option<u32>, uid: &warptile_core::AlleleUid) {
        self.deselect();
        let hot = self.hot.as_ref();
        let hot_own = hot.map_or(&[][..], |h| h.own_of(self.pos, uid));
        let tile_own = |section: &warptile_stripe::ModalitySection| {
            tile_idx.is_some_and(|idx| section.own_calls_of(idx).is_some())
        };
        let has_own_calls = !hot_own.is_empty() || self.sections().any(tile_own);
        let needs_span_promote = self
            .ctx
            .assume_hom_ref_for_uid(self.contig, self.pos, Some(*uid))
            && !self.ctx.assume_hom_ref_at(self.contig, self.pos);
        if !has_own_calls && !needs_span_promote && !self.rejects_only(*uid) {
            return;
        }
        let shared = SharedLocus {
            evidence: self.evidence.clone(),
            state: self.state.clone(),
        };
        let par = self.ctx.in_par(self.contig, self.pos);
        if needs_span_promote {
            apply_assume_hom_ref_all(
                &mut self.evidence,
                self.stripe,
                self.contig,
                self.pos,
                self.ctx.assume_hom_ref,
            );
        }
        if has_own_calls {
            for (ev, cold) in self.evidence.iter_mut().zip(&self.cold) {
                let section = cold.as_ref().map(|c| &*c.section);
                let tile = section.and_then(|s| s.own_calls_of(tile_idx?));
                ev.apply_own_calls(tile, self.cold_mask.as_ref(), hot_own);
            }
        }
        if needs_span_promote || has_own_calls {
            self.state.evaluate(&self.evidence, &self.expected, par);
            self.reject_calls(None, par);
        }
        self.reject_calls(Some(*uid), par);
        self.shared = Some(shared);
    }
}
