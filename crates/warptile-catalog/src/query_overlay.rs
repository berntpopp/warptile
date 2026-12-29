//! Position-sorted sweep over interval facts, and the `MemWAL` overlay built on it.
//!
//! Only subjects with uncompacted deltas in a window are evaluated from facts; everybody else
//! keeps the compacted planes. Each fact opens and closes once per scan, so a single uncompacted
//! record costs a constant amount of work instead of a rescan per allele.

use std::ops::Range;

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{AlleleUid, CallabilityBand, ContigId, ModalitySlot};

use crate::facts::{
    CallFact, Fact, OwnFact, SlotKind, WitnessFact, allele_scan_locus, is_explicit_star,
};
use crate::facts_runs::CoverIndex;
use crate::query_bits::Bits;
use crate::query_eval::{AlleleDose, LocusState, ModEvidence};

/// Adds uncompacted calls to `dose`, attributing each to the evidence entry of its modality.
pub(crate) fn add_hot_calls(
    calls: &[(u32, CallFact)],
    evidence: &[ModEvidence],
    state: &LocusState,
    dose: &mut AlleleDose,
) {
    for (_, call) in calls {
        if let Some(entry) = evidence.iter().position(|ev| ev.modality == call.modality) {
            let local = call.subject.local_id().0;
            dose.add_call(state, entry, local, call.dosage, call.pass);
        }
    }
}

/// What an interval contributes while it covers the current position.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PlaneKind {
    RefPass = 0,
    Called = 1,
    Carrier = 2,
    StarHet = 3,
    StarHom = 4,
    InferredHet = 5,
    InferredHom = 6,
    PloidyZero = 7,
    PloidyHap = 8,
    PloidyDip = 9,
    /// Like `RefPass`, at covered positions only.
    RunPass = 10,
    /// Like `Called`, at covered positions only.
    RunCalled = 11,
    /// Inferred `*` of a deletion called on one copy.
    StarHap = 12,
    /// Inferred `*` of a deletion called on two copies.
    StarDip = 13,
    /// Inferred `*` of a deletion whose ploidy is the usual one, or not recorded.
    StarUsual = 14,
    /// Explicit `./.` (`Band0Uncallable`) interval blocking `--assume-hom-ref` promotion.
    ExplicitMissing = 15,
}

const PLANE_KINDS: usize = 16;

#[derive(Debug, Clone, Default)]
struct CountedPlane {
    /// Subjects covered by at least one interval.
    bits: Bits,
    /// Subjects covered by at least two intervals.
    twice: Bits,
    counts: Vec<u32>,
}

impl CountedPlane {
    fn new(words: usize) -> Self {
        Self {
            bits: Bits::new(words),
            twice: Bits::new(words),
            counts: vec![0; words.saturating_mul(64)],
        }
    }

    fn apply(&mut self, local: u16, open: bool) {
        let Some(count) = self.counts.get_mut(usize::from(local)) else {
            return;
        };
        *count = if open {
            count.saturating_add(1)
        } else {
            count.saturating_sub(1)
        };
        match *count {
            0 => self.bits.clear(local),
            1 => {
                self.bits.set(local);
                self.twice.clear(local);
            }
            _ => self.twice.set(local),
        }
    }

    fn reset(&mut self) {
        self.bits.clear_all();
        self.twice.clear_all();
        self.counts.fill(0);
    }
}

#[derive(Debug, Clone, Copy)]
struct Event {
    pos: u32,
    group: u8,
    kind: PlaneKind,
    open: bool,
    local: u16,
}

/// Sweeps intervals of up to eight groups (modalities) over ascending positions.
#[derive(Debug, Clone, Default)]
pub(crate) struct IntervalSweep {
    words: usize,
    events: Vec<Event>,
    next: usize,
    last_pos: u32,
    planes: Vec<Option<CountedPlane>>,
}

impl IntervalSweep {
    pub(crate) fn new(words: usize) -> Self {
        Self {
            words,
            ..Self::default()
        }
    }

    pub(crate) fn push(&mut self, group: u8, kind: PlaneKind, local: u16, span: Range<u32>) {
        if span.is_empty() {
            return;
        }
        for (pos, open) in [(span.start, true), (span.end, false)] {
            self.events.push(Event {
                pos,
                group,
                kind,
                open,
                local,
            });
        }
    }

    /// Sorts the events; must be called once after the last [`Self::push`].
    pub(crate) fn finish(&mut self) {
        self.events.sort_unstable_by_key(|e| e.pos);
        self.planes = (0..PLANE_KINDS.saturating_mul(8)).map(|_| None).collect();
    }

    pub(crate) fn seek(&mut self, pos: u32) {
        if pos < self.last_pos {
            self.next = 0;
            for plane in self.planes.iter_mut().flatten() {
                plane.reset();
            }
        }
        self.last_pos = pos;
        while let Some(event) = self.events.get(self.next)
            && event.pos <= pos
        {
            let slot = usize::from(event.group)
                .saturating_mul(PLANE_KINDS)
                .saturating_add(event.kind as usize);
            if let Some(plane) = self.planes.get_mut(slot) {
                plane
                    .get_or_insert_with(|| CountedPlane::new(self.words))
                    .apply(event.local, event.open);
            }
            self.next = self.next.saturating_add(1);
        }
    }

    /// Positions at which the planes change.
    pub(crate) fn changes(&self) -> impl Iterator<Item = u32> {
        self.events.iter().map(|e| e.pos)
    }

    /// Position up to which the planes stay as they are, exclusive.
    fn steady_until(&self) -> u32 {
        self.events.get(self.next).map_or(u32::MAX, |e| e.pos)
    }

    fn plane(&self, group: u8, kind: PlaneKind) -> Option<&CountedPlane> {
        self.planes
            .get(
                usize::from(group)
                    .saturating_mul(PLANE_KINDS)
                    .saturating_add(kind as usize),
            )?
            .as_ref()
    }

    /// Adds the planes of `group` at the current position to `ev`; runs count only if `covered`.
    pub(crate) fn add_to(&self, group: u8, covered: bool, ev: &mut ModEvidence) {
        let bits = |kind| self.plane(group, kind).map(|p| &p.bits);
        for (kind, dst) in [
            (PlaneKind::RefPass, &mut ev.ref_pass),
            (PlaneKind::Called, &mut ev.called),
            (PlaneKind::Carrier, &mut ev.carriers),
        ] {
            if let Some(b) = bits(kind) {
                dst.or(b);
            }
        }
        if covered {
            for (kind, dst) in [
                (PlaneKind::RunPass, &mut ev.ref_pass),
                (PlaneKind::RunCalled, &mut ev.called),
            ] {
                if let Some(b) = bits(kind) {
                    dst.or(b);
                }
            }
        }
        let merge = |kind, dst: &mut Bits| {
            let live = bits(kind).filter(|b| !b.is_empty());
            live.inspect(|b| dst.or(b)).is_some()
        };
        ev.has_star |= merge(PlaneKind::StarHet, &mut ev.star_het);
        ev.has_star |= merge(PlaneKind::StarHom, &mut ev.star_hom);
        ev.has_inferred |= merge(PlaneKind::InferredHet, &mut ev.inferred_het);
        ev.has_inferred |= merge(PlaneKind::InferredHom, &mut ev.inferred_hom);
        ev.has_ploidy |= merge(PlaneKind::PloidyZero, &mut ev.ploidy_zero);
        ev.has_ploidy |= merge(PlaneKind::PloidyHap, &mut ev.ploidy_hap);
        ev.has_ploidy |= merge(PlaneKind::PloidyDip, &mut ev.ploidy_dip);
        ev.has_star_ploidy |= merge(PlaneKind::StarHap, &mut ev.star_hap);
        ev.has_star_ploidy |= merge(PlaneKind::StarDip, &mut ev.star_dip);
        ev.has_explicit_missing |= merge(PlaneKind::ExplicitMissing, &mut ev.explicit_missing);
        if let Some(usual) = bits(PlaneKind::StarUsual) {
            // One copy is never more than the usual number.
            ev.star_hap.andnot(usual);
        }
        if let Some(p) = self.plane(group, PlaneKind::InferredHet) {
            // Two overlapping deletions of one subject leave no reference haplotype.
            ev.inferred_hom.or(&p.twice);
        }
    }
}

/// Plane selecting a ploidy exception of `copies` copies.
pub(crate) const fn ploidy_kind(copies: u8) -> PlaneKind {
    match copies {
        0 => PlaneKind::PloidyZero,
        1 => PlaneKind::PloidyHap,
        _ => PlaneKind::PloidyDip,
    }
}

/// Plane of an inferred `*` whose deletion was called on `copies` copies.
pub(crate) const fn star_ploidy_kind(copies: Option<u8>) -> PlaneKind {
    match copies {
        None | Some(0) => PlaneKind::StarUsual,
        Some(1) => PlaneKind::StarHap,
        Some(_) => PlaneKind::StarDip,
    }
}

/// Uncompacted view of the subjects that have `MemWAL` deltas in one `(window, stripe)`.
#[derive(Debug, Clone, Default)]
pub(crate) struct HotOverlay {
    sweep: IntervalSweep,
    /// Germline carrier calls, ascending by `(position, allele)`.
    calls: Vec<(u32, CallFact)>,
    pub(crate) somatic: Vec<CallFact>,
    /// Calls that differ on the record of their allele, ascending by `(position, allele)`.
    own: Vec<(u32, OwnFact)>,
    /// Every `(position, allele)` mentioned by a call or witness, ascending.
    alleles: Vec<(u32, AlleleUid)>,
    /// Positions at which the runs of each modality count.
    cover: CoverIndex,
    /// Modalities with germline facts.
    pub(crate) modalities: u8,
}

impl HotOverlay {
    /// Indexes the live `facts` that can matter inside `range` of `contig`.
    pub(crate) fn new<'f>(
        facts: impl IntoIterator<Item = &'f Fact> + Clone,
        words: usize,
        contig: ContigId,
        range: &Range<u32>,
        min_band: CallabilityBand,
    ) -> Self {
        let mut sweep = IntervalSweep::new(words);
        let mut out = Self {
            cover: CoverIndex::new(facts.clone()),
            ..Self::default()
        };
        let clip = |start: u32, end: u32| start.max(range.start)..end.min(range.end);
        for fact in facts {
            if let Fact::Call(CallFact { allele_uid, .. })
            | Fact::Witness(WitnessFact { allele_uid, .. })
            | Fact::Own(OwnFact { allele_uid, .. }) = fact
                && let Some((c, pos)) = allele_scan_locus(allele_uid)
                && c == contig
                && range.contains(&pos)
            {
                out.alleles.push((pos, *allele_uid));
                if let Fact::Own(own) = fact {
                    out.own.push((pos, *own));
                }
            }
            let group = fact.modality().as_u8();
            let local = fact.subject().local_id().0;
            let mut push = |kind, span: Range<u32>| sweep.push(group, kind, local, span);
            match *fact {
                Fact::Call(c) => {
                    if c.somatic {
                        out.somatic.push(c);
                        continue;
                    }
                    if c.slot != SlotKind::Germline || c.dosage == 0 {
                        continue;
                    }
                    let Some((call_contig, pos)) = allele_scan_locus(&c.allele_uid) else {
                        continue;
                    };
                    if call_contig != contig || !range.contains(&pos) {
                        continue;
                    }
                    push(PlaneKind::Carrier, pos..pos.saturating_add(1));
                    out.calls.push((pos, c));
                }
                Fact::Band(b) | Fact::Run(b) => {
                    let is_run = matches!(fact, Fact::Run(_));
                    let (pass, called) = if is_run {
                        (PlaneKind::RunPass, PlaneKind::RunCalled)
                    } else {
                        (PlaneKind::RefPass, PlaneKind::Called)
                    };
                    let span = clip(b.start_0based, b.end_0based_excl);
                    if b.band.meets(min_band) {
                        push(pass, span.clone());
                    }
                    if b.band.meets(CallabilityBand::Band1Low) {
                        push(called, span);
                    } else if !is_run {
                        push(PlaneKind::ExplicitMissing, span);
                    }
                }
                Fact::Star(s) => {
                    let kind = match (is_explicit_star(&s), s.is_hom) {
                        (true, true) => PlaneKind::StarHom,
                        (true, false) => PlaneKind::StarHet,
                        (false, true) => PlaneKind::InferredHom,
                        (false, false) => PlaneKind::InferredHet,
                    };
                    let span = clip(s.start_0based, s.end_0based_excl);
                    push(kind, span.clone());
                    if !is_explicit_star(&s) {
                        push(star_ploidy_kind(s.called_ploidy), span);
                    }
                }
                Fact::Ploidy(p) => {
                    push(
                        ploidy_kind(p.copies),
                        clip(p.start_0based, p.end_0based_excl),
                    );
                }
                // Missing genotypes can be phased, too, also where nobody has a genotype.
                Fact::Phase(_) => {}
                Fact::Witness(_) | Fact::Cover(_) | Fact::Own(_) => continue,
            }
            out.modalities |= fact.modality().bit();
        }
        out.own
            .sort_unstable_by_key(|&(pos, o)| (pos, o.allele_uid));
        out.alleles.sort_unstable();
        out.alleles.dedup();
        sweep.finish();
        out.sweep = sweep;
        out.calls
            .sort_unstable_by_key(|&(pos, c)| (pos, c.allele_uid, c.modality, c.subject, c.dosage));
        out
    }

    /// Moves to `pos` and adds the uncompacted evidence of `modality` to `ev`.
    pub(crate) fn add_to(&mut self, pos: u32, modality: ModalitySlot, ev: &mut ModEvidence) {
        self.sweep.seek(pos);
        let covered = self.cover.contains(modality, pos);
        self.sweep.add_to(modality.as_u8(), covered, ev);
    }

    /// Positions at which the genotypes can change.
    pub(crate) fn changes(&self) -> impl Iterator<Item = u32> {
        self.sweep.changes().chain(self.cover.changes())
    }

    /// Position up to which [`Self::add_to`] adds the same as at the current one, exclusive. Runs,
    /// which do not occur in uncompacted data, would change it.
    pub(crate) fn steady_until(&self) -> u32 {
        self.sweep.steady_until()
    }

    /// Uncompacted germline carrier calls of `(pos, uid)`.
    pub(crate) fn calls_of(&self, pos: u32, uid: &AlleleUid) -> &[(u32, CallFact)] {
        let lo = self
            .calls
            .partition_point(|(p, c)| (*p, &c.allele_uid) < (pos, uid));
        let hi = self
            .calls
            .partition_point(|(p, c)| (*p, &c.allele_uid) <= (pos, uid));
        self.calls.get(lo..hi).unwrap_or_default()
    }

    /// Uncompacted calls that differ on the record of `(pos, uid)`.
    pub(crate) fn own_of(&self, pos: u32, uid: &AlleleUid) -> &[(u32, OwnFact)] {
        let key = |(p, o): &(u32, OwnFact)| (*p, o.allele_uid);
        let lo = self.own.partition_point(|o| key(o) < (pos, *uid));
        let hi = self.own.partition_point(|o| key(o) <= (pos, *uid));
        self.own.get(lo..hi).unwrap_or_default()
    }

    /// Uncompacted germline carrier calls of all alleles at `pos`.
    pub(crate) fn calls_at(&self, pos: u32) -> &[(u32, CallFact)] {
        let lo = self.calls.partition_point(|(p, _)| *p < pos);
        let hi = self.calls.partition_point(|(p, _)| *p <= pos);
        self.calls.get(lo..hi).unwrap_or_default()
    }

    /// Distinct `(position, allele)` pairs of the overlaid subjects, ascending.
    pub(crate) fn alleles(&self) -> &[(u32, AlleleUid)] {
        &self.alleles
    }
}

/// Stripe-local subjects owning a fact-bearing `MemWAL` entry of `window`.
pub(crate) fn wal_subjects<'a>(
    window: warptile_core::WindowId,
    entries: impl Iterator<Item = &'a crate::memwal::WalEntry>,
) -> Bitmap {
    let mut out = Bitmap::new();
    for entry in entries {
        if let Some((w, fact, _)) = Fact::from_record(&entry.record)
            && w == window
        {
            out.add(u32::from(fact.subject().local_id().0));
        }
    }
    out
}
