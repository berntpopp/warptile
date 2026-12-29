//! Per-allele carrier dosage bitplanes and counts for one stripe.

use warptile_codec::RoaringBitmap as Bitmap;

use super::LocusState;
use crate::query_bits::{Bits, Locals};

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub(crate) struct DoseCounts {
    pub(crate) ac: u64,
    pub(crate) ac_pass: u64,
    pub(crate) carriers: u64,
    pub(crate) hom_alt: u64,
}

/// Dosage of one allele across the subjects of one stripe.
#[derive(Debug, Clone)]
pub struct AlleleDose {
    /// Subjects carrying one copy of the allele.
    pub one: Bits,
    /// Subjects carrying two copies of the allele.
    pub two: Bits,
    /// Carriers whose call passes `FILTER`.
    pub pass: Bits,
    raw: Bits,
    hom: Bits,
}

impl AlleleDose {
    pub(crate) fn new(words: usize) -> Self {
        let empty = || Bits::new(words);
        Self {
            one: empty(),
            two: empty(),
            pass: empty(),
            raw: empty(),
            hom: empty(),
        }
    }

    pub(crate) fn reset(&mut self) {
        self.one.clear_all();
        self.two.clear_all();
        self.pass.clear_all();
    }

    /// Clamped dosage of one subject.
    #[must_use]
    pub fn dosage_of(&self, local: u16) -> u8 {
        if self.two.contains(local) {
            2
        } else {
            u8::from(self.one.contains(local))
        }
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.one.is_empty() && self.two.is_empty()
    }

    pub(crate) fn counts(&self) -> DoseCounts {
        let (one, two) = (self.one.popcnt(), self.two.popcnt());
        if one == 0 && two == 0 {
            return DoseCounts::default();
        }
        DoseCounts {
            ac: one.saturating_add(two.saturating_mul(2)),
            ac_pass: self
                .one
                .and_popcnt(&self.pass)
                .saturating_add(self.two.and_popcnt(&self.pass).saturating_mul(2)),
            carriers: one.saturating_add(two),
            hom_alt: two,
        }
    }

    /// Adds the carriers of evidence entry `entry`; `mask` limits which subjects may contribute. `pass`
    /// are those that pass, `None` if all do.
    pub(crate) fn add_carriers<'a>(
        &mut self,
        state: &LocusState,
        entry: usize,
        mask: Option<&Bits>,
        carriers: impl Into<Locals<'a>>,
        hom_alt: impl Into<Locals<'a>>,
        pass: Option<&Bitmap>,
    ) {
        let Some(claimed) = state.claimed.get(entry) else {
            return;
        };
        self.raw.load_bitmap(carriers);
        self.raw.and(claimed);
        if let Some(mask) = mask {
            self.raw.and(mask);
        }
        self.hom.load_bitmap(hom_alt);
        self.hom.and(&self.raw);
        self.raw.andnot(&self.hom);
        if state.has_hap {
            let words = self.hom.words_mut().iter_mut().zip(self.raw.words_mut());
            for ((hom, het), dip) in words.zip(state.dip.as_words()) {
                *het |= *hom & !dip;
                *hom &= dip;
            }
        }
        self.one.or(&self.raw);
        self.two.or(&self.hom);
        self.raw.or(&self.hom);
        if let Some(pass) = pass {
            self.hom.load_bitmap(pass);
            self.pass.or_and(&self.raw, &self.hom);
        } else {
            self.pass.or(&self.raw);
        }
    }

    /// Adds one uncompacted call of evidence entry `entry`.
    pub(crate) fn add_call(
        &mut self,
        state: &LocusState,
        entry: usize,
        local: u16,
        dosage: u8,
        pass: bool,
    ) {
        if !state.claimed.get(entry).is_some_and(|c| c.contains(local)) {
            return;
        }
        match dosage.min(state.ploidy_of(local)) {
            0 => return,
            1 => {
                if !self.two.contains(local) {
                    self.one.set(local);
                }
            }
            _ => {
                self.one.clear(local);
                self.two.set(local);
            }
        }
        if pass {
            self.pass.set(local);
        }
    }
}
