//! Subthreshold witness loading, live-fact folding, and tile helpers for [`StripeScan`].

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_core::{
    AlleleUidHashMap, CallabilityBand, CoreError, LocalSubjectId, ModalitySlot, SubjectStripeId,
    SubthresholdWitness, WindowId,
};
use warptile_stripe::TileView;

use crate::facts::{Fact, fold_facts, is_fact_live};
use crate::manifest::StripeStateRef;
use crate::query::QueryContext;
use crate::query_bits::Bits;
use crate::query_stripe::StripeScan;
use crate::tile_codec::TileAuxData;

/// Witnesses of a stripe by evidence entry and allele. A repeated one is the one with most reads.
pub type Witnesses =
    BTreeMap<ModalitySlot, AlleleUidHashMap<BTreeMap<LocalSubjectId, SubthresholdWitness>>>;

impl StripeScan<'_> {
    /// Loads the live witnesses of the stripe.
    ///
    /// # Errors
    /// Returns storage or decoding errors.
    pub fn load_witnesses(&mut self) -> Result<(), CoreError> {
        let mut found = Witnesses::new();
        let mut add = |modality, local, witness: SubthresholdWitness| {
            let of_allele = found.entry(modality).or_default();
            let of_allele = of_allele.entry(witness.allele_uid).or_default();
            let slot = of_allele.entry(local).or_insert(witness);
            if (witness.ad_alt, witness.dp) > (slot.ad_alt, slot.dp) {
                *slot = witness;
            }
        };
        let hot = self.hot_subjects.as_ref();
        for section in self.sections() {
            for entry in &section.witnesses {
                if hot.is_none_or(|hot| !hot.contains(entry.local.0.into())) {
                    add(section.modality, entry.local, entry.witness);
                }
            }
        }
        if let Some(hot) = hot {
            for fact in load_live_facts(self.ctx, self.window, self.stripe)? {
                if let Fact::Witness(fact) = fact
                    && hot.contains(fact.subject.local_id().0.into())
                {
                    add(fact.modality, fact.subject.local_id(), fact.witness());
                }
            }
        }
        self.witnesses = found;
        Ok(())
    }

    /// Subjects whose genotype comes from the evidence `entry` and lacks the allele.
    #[must_use]
    pub fn without_allele(&self, entry: usize) -> Vec<u64> {
        let Some(claimed) = self.state.claimed.get(entry) else {
            return Vec::new();
        };
        let (state, dose) = (&self.state, &self.dose);
        let masks = [&state.dip, &state.hap, &dose.one, &dose.two].map(Bits::as_words);
        let of = |mask: &[u64], nth: usize| mask.get(nth).copied().unwrap_or(0);
        let [dip, hap, one, two] = masks;
        let words = claimed.as_words().iter().enumerate().map(|(nth, claimed)| {
            let hap = if state.has_hap { of(hap, nth) } else { 0 };
            claimed & (of(dip, nth) | hap) & !of(one, nth) & !of(two, nth)
        });
        words.collect()
    }
}

pub(crate) fn load_tile(
    ctx: QueryContext<'_>,
    sref: &StripeStateRef,
    has_wal: bool,
) -> Result<(TileView, Option<Arc<TileAuxData>>), CoreError> {
    let band0 = ctx.policy.min_ref_band == CallabilityBand::Band0Uncallable;
    if sref.may_have_aux() && (band0 || has_wal || ctx.assume_hom_ref.is_some()) {
        let cached = ctx.tile_cache.get_or_load_tile(sref)?;
        Ok((cached.view, cached.aux))
    } else {
        Ok((ctx.tile_cache.get_or_load_view(sref)?, None))
    }
}

/// Live facts of `(window, stripe)` after folding the `MemWAL` onto the compacted tile.
///
/// # Errors
/// Returns `.wtl` storage or decoding errors.
pub fn load_live_facts(
    ctx: QueryContext<'_>,
    window: WindowId,
    stripe: SubjectStripeId,
) -> Result<Vec<Fact>, CoreError> {
    let base = match ctx.partitions.tile_stripe_ref(window, stripe) {
        Some(sref) => {
            let cached = ctx.tile_cache.get_or_load_tile(sref)?;
            crate::tile_codec::extract_facts_from_tile_view(
                stripe,
                &cached.view,
                cached.aux.as_deref(),
            )?
            .into_keys()
            .collect()
        }
        None => Vec::new(),
    };
    let mut facts = fold_facts(base, window, ctx.wal.entries(window, stripe), true);
    facts.retain(|f| is_fact_live(f, ctx.vectors.get(&stripe)));
    Ok(facts)
}
