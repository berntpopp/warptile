//! Shortcut for positions where every subject has a plain diploid genotype.
//!
//! Most positions of a cohort call everybody. There the evaluator of [`crate::query_eval`] always
//! gives the same answer: all active subjects are claimed with two copies, no `*` counts, and the
//! dosages are the stored planes. [`StripeScan::seek_called`] recognises these positions.

use warptile_core::{CallabilityBand, CoreError};

use crate::query_stripe::StripeScan;

impl StripeScan<'_> {
    /// Whether the stripe holds nothing that could make a genotype differ from the stored planes:
    /// one compacted modality with exactly the subjects `everyone`, on an autosome.
    fn is_plain(&self, everyone: &[u64]) -> bool {
        let ([ev], [Some(cold)]) = (self.evidence.as_slice(), self.cold.as_slice()) else {
            return false;
        };
        self.hot.is_none()
            && self.cold_mask.is_none()
            && self.phase.is_none()
            && self.expected.is_autosome()
            && cold.ploidy.is_none()
            && cold.band0.is_none()
            && cold.section.own_calls.is_empty()
            && ev.active.as_words() == everyone
    }

    /// Returns `true` if all of `everyone`, who are the subjects of interest as a bit mask, are
    /// active, have two copies of the locus at `pos`, and have a genotype there without `*`. The
    /// planes of an allele then hold its dosages. Otherwise the position needs [`Self::seek`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos` lies outside the window.
    pub(crate) fn seek_called(&mut self, pos: u32, everyone: &[u64]) -> Result<bool, CoreError> {
        if !self.is_plain(everyone) {
            return Ok(false);
        }
        let floor = self.ctx.policy.min_ref_band.max(CallabilityBand::Band1Low);
        let modality = self.evidence.first().map(|ev| ev.modality);
        let (Some(modality), Some(Some(cold))) = (modality, self.cold.first_mut()) else {
            return Ok(false);
        };
        let rejected = self.rejected.as_ref();
        if rejected.is_some_and(|r| r.at(self.stripe, modality, pos).next().is_some()) {
            return Ok(false);
        }
        if cold.star_entries.contains_key(&pos)
            || !self.ctx.locus_in_scope(modality, self.contig, pos)
        {
            return Ok(false);
        }
        cold.cursor.seek(pos)?;
        Ok(cold.cursor.covers(floor, everyone))
    }
}
