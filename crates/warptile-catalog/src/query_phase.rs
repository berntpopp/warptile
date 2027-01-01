//! Phase and allele order of the genotypes of one stripe, for matrix exports.
//!
//! Counts never depend on phase, so only [`WarptileEngine::scan_genotypes`] loads it. The modality
//! that wins a subject's genotype also provides its phase.
//!
//! [`WarptileEngine::scan_genotypes`]: crate::engine::WarptileEngine::scan_genotypes

use std::collections::BTreeMap;
use std::sync::Arc;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{CoreError, ModalitySlot, OneCopy, WindowId};
use warptile_stripe::ModalitySection;

use crate::facts::{CallFact, Fact, PhaseFact, PhaseKind, is_explicit_star};
use crate::facts_phase::without_overlaps;
use crate::query_bits::Bits;
use crate::query_eval::{AlleleDose, LocusState, ModEvidence};

/// Phase and allele order of a [`GenotypeCell`](crate::GenotypeCell). By default a genotype is
/// unphased and its copies are written in ascending order after the missing ones.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CellPhase(u8);

impl CellPhase {
    const PHASED: u8 = 1;
    const ALLELE_FIRST: u8 = 2;
    const STAR_FIRST: u8 = 4;
    const CALLED_FIRST: u8 = 8;
    const HAPLOID: u8 = 16;
    const HALF: u8 = 32;

    const fn with(self, flag: u8, set: bool) -> Self {
        if set { Self(self.0 | flag) } else { self }
    }

    /// Marks the genotype as phased (`|`).
    #[must_use]
    pub const fn with_phased(self, set: bool) -> Self {
        self.with(Self::PHASED, set)
    }

    /// Marks the single copy of the queried allele as the first one of the genotype.
    #[must_use]
    pub const fn with_allele_first(self, set: bool) -> Self {
        self.with(Self::ALLELE_FIRST, set)
    }

    /// Marks the single `*` as the first copy of the genotype.
    #[must_use]
    pub const fn with_star_first(self, set: bool) -> Self {
        self.with(Self::STAR_FIRST, set)
    }

    /// Marks a half-called `REF` as written before the missing copy (`0/.`).
    #[must_use]
    pub const fn with_called_first(self, set: bool) -> Self {
        self.with(Self::CALLED_FIRST, set)
    }

    /// Says how a genotype with one called copy is written.
    #[must_use]
    pub const fn with_one_copy(self, written: OneCopy) -> Self {
        self.with(Self::HAPLOID, matches!(written, OneCopy::Haploid))
            .with(Self::HALF, matches!(written, OneCopy::Half))
    }

    /// See [`Self::with_one_copy`].
    #[must_use]
    pub const fn one_copy(self) -> OneCopy {
        if self.0 & Self::HALF != 0 {
            OneCopy::Half
        } else if self.0 & Self::HAPLOID != 0 {
            OneCopy::Haploid
        } else {
            OneCopy::Unknown
        }
    }

    /// `true` for `|`, whatever the genotype carries at the position.
    #[must_use]
    pub const fn is_phased(self) -> bool {
        self.0 & Self::PHASED != 0
    }

    /// See [`Self::with_allele_first`].
    #[must_use]
    pub const fn is_allele_first(self) -> bool {
        self.0 & Self::ALLELE_FIRST != 0
    }

    /// See [`Self::with_star_first`].
    #[must_use]
    pub const fn is_star_first(self) -> bool {
        self.0 & Self::STAR_FIRST != 0
    }

    /// See [`Self::with_called_first`].
    #[must_use]
    pub const fn is_called_first(self) -> bool {
        self.0 & Self::CALLED_FIRST != 0
    }
}

/// Union of the subject sets whose intervals cover the current position.
#[derive(Clone)]
struct SetSweep {
    sets: Arc<Vec<Bitmap>>,
    /// Position, opens, set index.
    events: Arc<Vec<(u32, bool, usize)>>,
    now: Bits,
    next: usize,
    last_pos: u32,
}

impl SetSweep {
    /// The intervals of one subject must not overlap.
    fn new(words: usize, intervals: BTreeMap<(u32, u32), Bitmap>) -> Self {
        let mut events = Vec::with_capacity(intervals.len().saturating_mul(2));
        let mut sets = Vec::with_capacity(intervals.len());
        for ((start, end), set) in intervals {
            events.push((start, true, sets.len()));
            events.push((end, false, sets.len()));
            sets.push(set);
        }
        // Closing sorts before opening.
        events.sort_unstable();
        Self {
            sets: Arc::new(sets),
            events: Arc::new(events),
            now: Bits::new(words),
            next: 0,
            last_pos: 0,
        }
    }

    fn seek(&mut self, pos: u32) -> &Bits {
        if pos < self.last_pos {
            self.next = 0;
            self.now.clear_all();
        }
        self.last_pos = pos;
        while let Some(&(at, open, set)) = self.events.get(self.next)
            && at <= pos
        {
            if let Some(set) = self.sets.get(set) {
                if open {
                    self.now.or_bitmap(set);
                } else {
                    self.now.andnot_bitmap(set);
                }
            }
            self.next = self.next.saturating_add(1);
        }
        &self.now
    }
}

/// Phase of one modality.
#[derive(Clone)]
struct EntryPhase {
    phased: SetSweep,
    phased_no_call: SetSweep,
    called_first: SetSweep,
    haploid: SetSweep,
    half: SetSweep,
    /// Subjects whose single explicit `*` is written first, by position.
    star_first: Arc<BTreeMap<u32, Bitmap>>,
}

impl EntryPhase {
    /// Combines the phase of a tile section with the facts of the subjects in `hot`.
    fn new(
        modality: ModalitySlot,
        section: Option<&ModalitySection>,
        win_start: u32,
        hot: Option<(&Bitmap, &[Fact])>,
        words: usize,
    ) -> Result<Self, CoreError> {
        let mut runs: BTreeMap<PhaseKind, BTreeMap<(u32, u32), Bitmap>> = BTreeMap::new();
        let mut star_first: BTreeMap<u32, Bitmap> = BTreeMap::new();
        if let Some(plane) = section.map(|s| s.phase.plane()).transpose()?.flatten() {
            let cold = |set: &Bitmap| hot.map_or_else(|| set.clone(), |(hot, _)| set.andnot(hot));
            for run in &plane.runs {
                let span = (
                    win_start.saturating_add(run.start),
                    win_start.saturating_add(run.end),
                );
                let sets = runs.entry(run.kind.into()).or_default();
                sets.entry(span)
                    .or_default()
                    .or_inplace(&cold(&run.subjects));
            }
            for (offset, set) in &plane.star_first {
                star_first.insert(win_start.saturating_add(*offset), cold(set));
            }
        }
        let facts = hot.map_or(&[][..], |(_, facts)| facts);
        let mut seen: Vec<PhaseFact> = Vec::new();
        for fact in facts.iter().filter(|f| f.modality() == modality) {
            let local = u32::from(fact.subject().local_id().0);
            match fact {
                Fact::Phase(p) => seen.push(*p),
                Fact::Star(s) if s.written_first && is_explicit_star(s) => {
                    star_first.entry(s.start_0based).or_default().add(local);
                }
                _ => {}
            }
        }
        for p in without_overlaps(seen) {
            let sets = runs.entry(p.kind).or_default();
            let span = (p.start_0based, p.end_0based_excl);
            let local = u32::from(p.subject.local_id().0);
            sets.entry(span).or_default().add(local);
        }
        let mut sweep = |kind| SetSweep::new(words, runs.remove(&kind).unwrap_or_default());
        Ok(Self {
            phased: sweep(PhaseKind::Phased),
            phased_no_call: sweep(PhaseKind::PhasedNoCall),
            called_first: sweep(PhaseKind::CalledFirst),
            haploid: sweep(PhaseKind::Haploid),
            half: sweep(PhaseKind::Half),
            star_first: Arc::new(star_first),
        })
    }
}

/// Phase of all entries of a stripe scan and its state at the current position.
#[derive(Clone)]
pub(crate) struct PhaseScan {
    entries: Vec<EntryPhase>,
    phased: Bits,
    /// Positions called without any copy and phased.
    phased_no_call: Bits,
    /// Those of [`Self::phased_no_call`] without a genotype on the record of the queried allele.
    allele_no_call: Bits,
    called_first: Bits,
    haploid: Bits,
    half: Bits,
    star_first: Bits,
    /// Carriers of the queried allele whose call of it is phased.
    allele_phased: Bits,
    /// Carriers of the queried allele that write it first.
    allele_first: Bits,
    tmp: Bits,
}

/// What a tile section or the overlay says about the carriers of a position or an allele.
pub(crate) enum CarrierPhase<'a> {
    /// Carriers in a tile, restricted to `mask`.
    Cold {
        entry: usize,
        carriers: &'a Bitmap,
        mask: Option<&'a Bits>,
    },
    /// One uncompacted carrier.
    Hot { entry: usize, local: u16 },
}

impl PhaseScan {
    /// `sections` are the entries of the scan in order, decoded with phase. `hot` holds the
    /// subjects with uncompacted deltas and their live facts.
    pub(crate) fn new<'s>(
        sections: impl Iterator<Item = (ModalitySlot, Option<&'s ModalitySection>)>,
        window: WindowId,
        hot: Option<(&Bitmap, &[Fact])>,
        words: usize,
    ) -> Result<Self, CoreError> {
        let win_start = u32::try_from(window.start_pos_0based()).unwrap_or(u32::MAX);
        let entries = sections
            .map(|(modality, section)| EntryPhase::new(modality, section, win_start, hot, words))
            .collect::<Result<_, _>>()?;
        Ok(Self {
            entries,
            phased: Bits::new(words),
            phased_no_call: Bits::new(words),
            allele_no_call: Bits::new(words),
            called_first: Bits::new(words),
            haploid: Bits::new(words),
            half: Bits::new(words),
            star_first: Bits::new(words),
            allele_phased: Bits::new(words),
            allele_first: Bits::new(words),
            tmp: Bits::new(words),
        })
    }

    /// Moves to `pos`. `phased_carriers` lists the phased calls of all alleles there, and
    /// `first_carriers` those that write their allele first.
    pub(crate) fn seek<'a>(
        &mut self,
        pos: u32,
        evidence: &[ModEvidence],
        state: &LocusState,
        phased_carriers: impl Iterator<Item = CarrierPhase<'a>>,
        first_carriers: impl Iterator<Item = CarrierPhase<'a>>,
    ) {
        for bits in [
            &mut self.phased,
            &mut self.phased_no_call,
            &mut self.called_first,
            &mut self.haploid,
            &mut self.half,
            &mut self.star_first,
        ] {
            bits.clear_all();
        }
        for (index, (entry, ev)) in self.entries.iter_mut().zip(evidence).enumerate() {
            let Some(claimed) = state.claimed.get(index).filter(|_| ev.in_scope) else {
                continue;
            };
            // Calls of `REF` or `*`. A `*` that follows from an upstream deletion has no phase.
            self.tmp.copy_from(entry.phased.seek(pos));
            self.tmp.andnot(&ev.carriers);
            if let Some(explicit) = state.explicit(index) {
                self.tmp.and(explicit);
            }
            self.phased.or_and(&self.tmp, claimed);
            self.tmp.copy_from(entry.called_first.seek(pos));
            self.tmp.andnot(&ev.carriers);
            self.called_first.or_and(&self.tmp, claimed);
            self.haploid.or_and(entry.haploid.seek(pos), claimed);
            self.half.or_and(entry.half.seek(pos), claimed);
            self.phased_no_call
                .or_and(entry.phased_no_call.seek(pos), &ev.active);
            if let Some(set) = entry.star_first.get(&pos) {
                self.tmp.load_bitmap(set);
                self.star_first.or_and(&self.tmp, claimed);
            }
        }
        add_carriers(phased_carriers, state, &mut self.tmp, &mut self.phased);
        // The record of another allele shows `1/.` as `0/.`.
        add_carriers(first_carriers, state, &mut self.tmp, &mut self.called_first);
    }

    /// Sets the carriers with a phased call of the queried allele, and those that write it first.
    pub(crate) fn set_allele<'a>(
        &mut self,
        state: &LocusState,
        phased: impl Iterator<Item = CarrierPhase<'a>>,
        first: impl Iterator<Item = CarrierPhase<'a>>,
    ) {
        self.allele_no_call.copy_from(&self.phased_no_call);
        self.allele_no_call.andnot(&state.taken);
        self.allele_phased.clear_all();
        self.allele_first.clear_all();
        add_carriers(phased, state, &mut self.tmp, &mut self.allele_phased);
        add_carriers(first, state, &mut self.tmp, &mut self.allele_first);
    }

    /// Phase of the genotype of `local`, called on `ploidy` copies, which `carries` the queried allele or not.
    pub(crate) fn cell(&self, local: u16, ploidy: u8, carries: bool) -> CellPhase {
        // Two source lines at one position can disagree, so the line of the allele decides.
        let phased = if carries {
            &self.allele_phased
        } else {
            &self.phased
        };
        let one_copy = if ploidy != 1 {
            OneCopy::Unknown
        } else if self.half.contains(local) {
            OneCopy::Half
        } else if self.haploid.contains(local) {
            OneCopy::Haploid
        } else {
            OneCopy::Unknown
        };
        CellPhase::default()
            .with_one_copy(one_copy)
            .with_phased(phased.contains(local))
            .with_allele_first(self.allele_first.contains(local))
            .with_star_first(self.star_first.contains(local))
            .with_called_first(self.called_first.contains(local))
    }

    /// Loads into `out` which of the genotypes `called` for the queried allele, and which
    /// no-calls, are phased.
    pub(crate) fn genotypes_with_phase(&self, dose: &AlleleDose, called: &Bits, out: &mut Bits) {
        out.copy_from(&self.phased);
        out.andnot(&dose.one);
        out.andnot(&dose.two);
        out.or_and(&self.allele_phased, &dose.one);
        out.or_and(&self.allele_phased, &dose.two);
        out.and(called);
        out.or(&self.allele_no_call);
    }

    /// Carriers of the queried allele that write it first.
    pub(crate) const fn first_carriers(&self) -> &Bits {
        &self.allele_first
    }

    /// Subjects without a genotype for the queried allele whose no-call is phased.
    pub(crate) const fn phased_no_calls(&self) -> &Bits {
        &self.allele_no_call
    }
}

/// Adds the carriers whose genotype comes from the entry that lists them.
fn add_carriers<'a>(
    carriers: impl Iterator<Item = CarrierPhase<'a>>,
    state: &LocusState,
    tmp: &mut Bits,
    out: &mut Bits,
) {
    for item in carriers {
        match item {
            CarrierPhase::Cold {
                entry,
                carriers,
                mask,
            } => {
                if let Some(claimed) = state.claimed.get(entry) {
                    tmp.load_bitmap(carriers);
                    if let Some(mask) = mask {
                        tmp.and(mask);
                    }
                    out.or_and(tmp, claimed);
                }
            }
            CarrierPhase::Hot { entry, local } => {
                if state.claimed.get(entry).is_some_and(|c| c.contains(local)) {
                    out.set(local);
                }
            }
        }
    }
}

/// Uncompacted `calls` for which `wanted` holds.
pub(crate) fn hot_carriers<'a>(
    calls: &'a [(u32, CallFact)],
    evidence: &'a [ModEvidence],
    wanted: impl Fn(&CallFact) -> bool + 'a,
) -> impl Iterator<Item = CarrierPhase<'a>> {
    let calls = calls.iter().filter(move |(_, call)| wanted(call));
    calls.filter_map(|(_, call)| {
        let entry = evidence.iter().position(|e| e.modality == call.modality)?;
        let local = call.subject.local_id().0;
        Some(CarrierPhase::Hot { entry, local })
    })
}
