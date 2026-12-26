//! Calls of one `(stripe, window)` stored per allele instead of per call.
//!
//! Bulk ingest of genotype-only files transposes its lines into a [`ColumnarWindow`], so a call
//! costs four bytes and no [`Fact`]. Everything that is not a plain germline call (callability,
//! `*`, ploidy) stays a [`Fact`]. [`ColumnarWindow::into_facts`] gives the equivalent fact list for
//! windows that have to be merged with stored data.

use std::collections::BTreeSet;

use croaring::Bitmap;
use warptile_codec::bitmap_from_u16s;
use warptile_core::{
    AlleleUid, CoreError, GlobalSubjectId, LocalSubjectId, ModalitySlot, SubjectStripeId,
};

use warptile_stripe::{SitePlane, quantize_gq};

use crate::facts::{CallFact, Fact, SlotKind};
use crate::tile_codec::TileAuxData;

/// One germline carrier of an allele: its stripe-local id and genotype flags in one word, so
/// carriers sort by id.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Carrier(u32);

impl Carrier {
    const PHASED: u32 = 1;
    const TWO_COPIES: u32 = 2;
    const HOM: u32 = 4;
    const WRITTEN_FIRST: u32 = 8;
    const FLAG_BITS: u32 = 8;

    /// Carrier `local` with one or two copies (`two_copies`); `hom` when every allele of the
    /// genotype is this one, which also holds for a haploid call.
    #[must_use]
    pub fn new(local: LocalSubjectId, two_copies: bool, hom: bool, phased: bool) -> Self {
        let flag = |set: bool, bit: u32| if set { bit } else { 0 };
        Self(
            (u32::from(local.0) << Self::FLAG_BITS)
                | flag(phased, Self::PHASED)
                | flag(two_copies, Self::TWO_COPIES)
                | flag(hom, Self::HOM),
        )
    }

    /// Marks the single copy as the first allele of the genotype: `1|0`.
    #[must_use]
    pub const fn with_written_first(mut self, first: bool) -> Self {
        if first {
            self.0 |= Self::WRITTEN_FIRST;
        }
        self
    }

    /// Stripe-local subject.
    #[must_use]
    pub fn local(self) -> LocalSubjectId {
        LocalSubjectId(u16::try_from(self.0 >> Self::FLAG_BITS).unwrap_or(u16::MAX))
    }

    /// `true` for two copies of the allele.
    #[must_use]
    pub const fn two_copies(self) -> bool {
        self.0 & Self::TWO_COPIES != 0
    }

    /// `true` when every allele of the genotype is this one.
    #[must_use]
    pub const fn is_hom(self) -> bool {
        self.0 & Self::HOM != 0
    }

    /// `true` when the single copy is the first allele of the genotype.
    #[must_use]
    pub const fn is_written_first(self) -> bool {
        self.0 & Self::WRITTEN_FIRST != 0
    }

    /// `true` for a phased genotype.
    #[must_use]
    pub const fn is_phased(self) -> bool {
        self.0 & Self::PHASED != 0
    }
}

/// All carriers of one allele in one stripe, without genotype quality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallColumn {
    /// Called allele.
    pub allele_uid: AlleleUid,
    /// `FILTER == PASS` (or no filter) on the allele's record.
    pub pass: bool,
    /// Carriers in strictly ascending order of their local id.
    pub carriers: Vec<Carrier>,
}

/// Calls and other facts of one fresh `(stripe, window)`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ColumnarWindow {
    /// Modality of all columns.
    pub modality: ModalitySlot,
    /// Germline calls, at most one column per allele.
    pub columns: Vec<CallColumn>,
    /// Everything else. Holds no [`Fact::Call`].
    pub facts: Vec<Fact>,
}

impl ColumnarWindow {
    /// Sorts the columns by allele and checks the documented invariants.
    pub(crate) fn normalize(&mut self) -> Result<(), CoreError> {
        self.columns.sort_unstable_by_key(|c| c.allele_uid);
        let repeated = |pair: &[CallColumn]| matches!(pair, [a, b] if a.allele_uid == b.allele_uid);
        let unsorted = |c: &CallColumn| {
            let mut pairs = c.carriers.windows(2);
            pairs.any(|p| matches!(p, [a, b] if a.local() >= b.local()))
        };
        if self.columns.windows(2).any(repeated) || self.columns.iter().any(unsorted) {
            return Err(CoreError::Codec(
                "call columns repeat an allele or a carrier".to_owned(),
            ));
        }
        if self.facts.iter().any(|f| matches!(f, Fact::Call(_))) {
            return Err(CoreError::Codec(
                "columnar window holds single calls".to_owned(),
            ));
        }
        Ok(())
    }

    /// Number of calls and facts.
    #[must_use]
    pub fn event_count(&self) -> usize {
        let calls = self.columns.iter().map(|c| c.carriers.len());
        calls.sum::<usize>().saturating_add(self.facts.len())
    }

    /// The same window as single facts of `stripe`.
    #[must_use]
    pub fn into_facts(self, stripe: SubjectStripeId) -> Vec<Fact> {
        let modality = self.modality;
        let mut facts = self.facts;
        for column in self.columns {
            facts.extend(column.carriers.iter().map(|c| {
                Fact::Call(CallFact {
                    allele_uid: column.allele_uid,
                    subject: GlobalSubjectId::from_stripe_and_local(stripe, c.local()),
                    modality,
                    slot: SlotKind::Germline,
                    dosage: 1 + u8::from(c.two_copies()),
                    hom: c.is_hom(),
                    phased: c.is_phased(),
                    written_first: c.is_written_first(),
                    pass: column.pass,
                    gq: 0,
                    zero_gq: false,
                    somatic: false,
                    somatic_vaf: None,
                    heteroplasmy: None,
                })
            }));
        }
        facts
    }
}

/// `facts` of one stripe in their natural order.
///
/// Facts are large, so small keys are sorted in their place; whole facts are compared only where
/// the keys are equal.
pub(crate) fn in_fact_order(facts: &[Fact]) -> Vec<Fact> {
    // Kind, subject, modality and start, in the order in which `Fact` compares them.
    let key = |fact: &Fact| {
        let (kind, start) = match fact {
            // These two do not start with a subject.
            Fact::Call(_) => return 0,
            Fact::Cover(_) => return 6 << 60,
            Fact::Band(b) => (1_u64, b.start_0based),
            Fact::Star(s) => (2, s.start_0based),
            Fact::Witness(_) => (3, 0),
            Fact::Ploidy(p) => (4, p.start_0based),
            Fact::Run(r) => (5, r.start_0based),
            Fact::Phase(p) => (7, p.start_0based),
            Fact::Own(_) => (8, 0),
        };
        let local = u64::from(fact.subject().local_id().0);
        let modality = u64::from(fact.modality().as_u8());
        kind << 60 | local << 40 | modality << 32 | u64::from(start)
    };
    let mut order: Vec<(u64, &Fact)> = facts.iter().map(|f| (key(f), f)).collect();
    order.sort_unstable();
    order.into_iter().map(|(_, f)| *f).collect()
}

/// Set of stripe-local ids that takes them in any order without a search.
#[derive(Debug, Default)]
pub(crate) struct LocalSet(Vec<u64>);

impl LocalSet {
    pub(crate) fn add(&mut self, local: u16) {
        if self.0.is_empty() {
            self.0.resize(1024, 0);
        }
        if let Some(word) = self.0.get_mut(usize::from(local >> 6)) {
            *word |= 1 << (local & 63);
        }
    }

    pub(crate) const fn is_empty(&self) -> bool {
        self.0.is_empty()
    }

    pub(crate) fn to_bitmap(&self) -> Bitmap {
        let mut ids: Vec<u16> = Vec::new();
        for (base, word) in (0..=u16::MAX).step_by(64).zip(&self.0) {
            if *word != 0 {
                let is_set = |bit: &u16| (word >> bit) & 1 == 1;
                ids.extend((0..64).filter(is_set).map(|bit| base | bit));
            }
        }
        bitmap_from_u16s(&ids)
    }
}

/// Local ids of everybody who carries an allele of `columns`.
pub(crate) fn carrier_set(columns: &[CallColumn]) -> Bitmap {
    let mut set = LocalSet::default();
    for carrier in columns.iter().flat_map(|c| &c.carriers) {
        set.add(carrier.local().0);
    }
    set.to_bitmap()
}

/// All alleles with calls in ascending order if some have own calls, else nothing.
///
/// An allele without a carrier would otherwise come last in the tile, which costs four bytes for
/// each allele because the directory is no longer sorted.
pub(crate) fn alleles_with_own_calls(columns: &[CallColumn], live: &[Fact]) -> BTreeSet<AlleleUid> {
    if !live.iter().any(|f| matches!(f, Fact::Own(_))) {
        return BTreeSet::new();
    }
    let in_facts = live.iter().filter_map(|f| match f {
        Fact::Call(c) => Some(c.allele_uid),
        Fact::Own(o) => Some(o.allele_uid),
        _ => None,
    });
    in_facts
        .chain(columns.iter().map(|c| c.allele_uid))
        .collect()
}

/// Site plane of one column, as built from the equivalent [`CallFact`]s.
pub(crate) fn column_plane(allele_idx: u32, column: &CallColumn) -> Result<SitePlane, CoreError> {
    let count = column.carriers.len();
    let mut ids: Vec<u16> = Vec::with_capacity(count);
    let mut two_copies: Vec<u16> = Vec::new();
    let mut is_phased: Vec<u16> = Vec::with_capacity(count);
    for c in &column.carriers {
        let id = c.local().0;
        ids.push(id);
        if c.two_copies() {
            two_copies.push(id);
        }
        if c.is_phased() {
            is_phased.push(id);
        }
    }
    let carriers = bitmap_from_u16s(&ids);
    let subset = |part: &[u16]| {
        if part.len() == count {
            carriers.clone()
        } else {
            bitmap_from_u16s(part)
        }
    };
    let hom_alt = subset(&two_copies);
    let phased = subset(&is_phased);
    let pass = if column.pass {
        carriers.clone()
    } else {
        Bitmap::new()
    };
    let gq_bins = vec![quantize_gq(0); count];
    SitePlane::new(allele_idx, carriers, hom_alt, phased, pass, gq_bins)
}

/// Keeps what the site plane of `column` does not store, by the same rule as for single calls.
pub(crate) fn add_column_attrs(aux: &mut TileAuxData, modality: ModalitySlot, column: &CallColumn) {
    let is_common = column.carriers.len() >= 512;
    for c in &column.carriers {
        if is_common || c.is_hom() != c.two_copies() {
            aux.insert_exact_call_attr(modality, column.allele_uid, c.local().0, 0, c.is_hom());
        }
    }
}

#[cfg(test)]
mod tests {
    use warptile_core::{
        AllelePayload, AlleleUid, CallabilityBand, ContigId, CoordSystemDigest, LocusAnchor,
    };

    use super::*;
    use crate::facts::{BandFact, CoverFact, OwnFact, PhaseFact, PhaseKind, PloidyFact, StarFact};
    use crate::facts_star::explicit_star_origin;

    /// The directory of a tile stores an index per allele unless the alleles ascend.
    #[test]
    fn an_allele_without_carriers_keeps_its_place() {
        let uid = |pos_0based: u32| {
            let anchor = LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based,
                ref_len: 1,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"C".to_vec(),
            };
            AlleleUid::compute(CoordSystemDigest([0; 24]), &anchor, &payload)
        };
        let column = |pos| CallColumn {
            allele_uid: uid(pos),
            carriers: Vec::new(),
            pass: true,
        };
        let columns = [column(3), column(9)];
        assert!(alleles_with_own_calls(&columns, &[]).is_empty());
        let own = Fact::Own(OwnFact {
            subject: GlobalSubjectId(1),
            modality: ModalitySlot::SrsWgs,
            allele_uid: uid(5),
            copies: 0,
        });
        let all: Vec<AlleleUid> = alleles_with_own_calls(&columns, &[own])
            .into_iter()
            .collect();
        assert_eq!(all, [uid(3), uid(5), uid(9)]);
    }

    #[test]
    fn keys_sort_like_facts() {
        let mut facts = Vec::new();
        for n in 0..4_000_u32 {
            // Few distinct values, so that all fields get to decide.
            let digit =
                |step: u32, base: u32| n.wrapping_mul(2_654_435_761).rotate_left(step) % base;
            let subject = GlobalSubjectId(u64::from(digit(3, 5)) + (7 << 16));
            let modality = match digit(7, 2) {
                0 => ModalitySlot::HiFiWgs,
                _ => ModalitySlot::SrsWgs,
            };
            let (start_0based, end_0based_excl) = (digit(11, 4), 10 + digit(13, 3));
            let band = BandFact {
                subject,
                modality,
                start_0based,
                end_0based_excl,
                band: match digit(17, 2) {
                    0 => CallabilityBand::Band0Uncallable,
                    _ => CallabilityBand::Band3HighPass,
                },
            };
            facts.push(match digit(19, 7) {
                6 => Fact::Own(OwnFact {
                    subject,
                    modality,
                    allele_uid: AlleleUid::compute(
                        CoordSystemDigest([u8::from(digit(23, 2) == 0); 24]),
                        &LocusAnchor::Linear {
                            contig: ContigId(1),
                            pos_0based: start_0based,
                            ref_len: 1,
                        },
                        &AllelePayload::LinearAlt {
                            ref_bases: b"A".to_vec(),
                            alt_bases: b"C".to_vec(),
                        },
                    ),
                    copies: u8::from(digit(17, 2) == 0),
                }),
                5 => Fact::Phase(PhaseFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                    kind: match digit(23, 2) {
                        0 => PhaseKind::Phased,
                        _ => PhaseKind::CalledFirst,
                    },
                }),
                0 => Fact::Band(band),
                1 => Fact::Run(band),
                2 => Fact::Cover(CoverFact::new(
                    SubjectStripeId(7),
                    modality,
                    start_0based,
                    end_0based_excl,
                )),
                3 => Fact::Ploidy(PloidyFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                    copies: 1,
                }),
                _ => Fact::Star(StarFact {
                    subject,
                    modality,
                    start_0based,
                    end_0based_excl,
                    is_hom: digit(23, 2) == 0,
                    origin_allele: explicit_star_origin(ContigId(1), digit(29, 3)),
                    written_first: digit(31, 2) == 0,
                    called_ploidy: None,
                }),
            });
        }
        let keyed = in_fact_order(&facts);
        facts.sort_unstable();
        assert_eq!(keyed, facts);
    }

    #[test]
    fn carriers_of_all_columns_are_found() {
        let column = |ids: &[u16]| CallColumn {
            allele_uid: explicit_star_origin(ContigId(1), 1),
            pass: true,
            carriers: ids
                .iter()
                .map(|id| Carrier::new(LocalSubjectId(*id), false, false, true))
                .collect(),
        };
        let set = carrier_set(&[
            column(&[0, 63, 64, 65_535]),
            column(&[63, 1_000]),
            column(&[]),
        ]);
        assert_eq!(set.to_vec(), [0, 63, 64, 1_000, 65_535]);
    }
}
