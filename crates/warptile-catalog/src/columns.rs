//! Calls of one `(stripe, window)` stored per allele instead of per call.
//!
//! Bulk ingest of genotype-only files transposes its lines into a [`ColumnarWindow`], so a call
//! costs four bytes and no [`Fact`]. Everything that is not a plain germline call (callability,
//! `*`, ploidy) stays a [`Fact`]. [`ColumnarWindow::into_facts`] gives the equivalent fact list for
//! windows that have to be merged with stored data.

use std::collections::BTreeSet;

use rayon::prelude::*;
use warptile_codec::{Portable, RoaringBitmap as Bitmap};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, AlleleUidHashSet, CoreError, GlobalSubjectId, LocalSubjectId,
    ModalitySlot, SubjectStripeId,
};

use warptile_stripe::{SitePlane, quantize_gq};

use crate::carriers::{CarrierSets, Carriers, LocalSet};
use crate::facts::{BandFact, CallFact, Fact, PhaseFact, SlotKind};
use crate::facts_star::{StarFact, is_explicit_star};
use crate::tile_codec::TileAuxData;

/// All carriers of one allele in one stripe, without genotype quality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CallColumn {
    /// Called allele.
    pub allele_uid: AlleleUid,
    /// `FILTER == PASS` (or no filter) on the allele's record.
    pub pass: bool,
    /// Everybody who carries it.
    pub carriers: Carriers,
}

/// Calls and other facts of one fresh `(stripe, window)`.
#[derive(Debug, Clone, PartialEq)]
pub struct ColumnarWindow {
    /// Modality of all columns.
    pub modality: ModalitySlot,
    /// Germline calls, at most one column per allele.
    pub columns: Vec<CallColumn>,
    /// Facts that hold for many subjects alike.
    pub shared: Vec<SharedFact>,
    /// Everything else. Holds no [`Fact::Call`].
    pub facts: Vec<Fact>,
}

/// A [`Fact::Run`], a [`Fact::Phase`] or an inferred [`Fact::Star`] of many subjects of a stripe.
#[derive(Debug, Clone, PartialEq)]
pub struct SharedFact {
    /// The fact; its subject is any of the stripe.
    pub fact: Fact,
    /// Local ids of the subjects for whom it holds.
    pub subjects: Bitmap,
}

impl SharedFact {
    /// The same as single facts of `stripe`.
    pub fn facts(&self, stripe: SubjectStripeId) -> impl Iterator<Item = Fact> {
        let ids = self.subjects.iter().filter_map(|id| id.try_into().ok());
        let subjects =
            ids.map(move |id| GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(id)));
        subjects.filter_map(|subject| match self.fact {
            Fact::Run(run) => Some(Fact::Run(BandFact { subject, ..run })),
            Fact::Phase(phase) => Some(Fact::Phase(PhaseFact { subject, ..phase })),
            Fact::Star(star) => Some(Fact::Star(StarFact { subject, ..star })),
            _ => None,
        })
    }
}

impl ColumnarWindow {
    /// Sorts the columns by allele and checks the documented invariants.
    pub(crate) fn normalize(&mut self) -> Result<(), CoreError> {
        self.columns.sort_unstable_by_key(|c| c.allele_uid);
        let repeated = |pair: &[CallColumn]| matches!(pair, [a, b] if a.allele_uid == b.allele_uid);
        let mut columns = self.columns.iter();
        if self.columns.windows(2).any(repeated) || !columns.all(|c| c.carriers.is_ascending()) {
            return Err(CoreError::Codec(
                "call columns repeat an allele or a carrier".to_owned(),
            ));
        }
        if self.facts.iter().any(|f| matches!(f, Fact::Call(_))) {
            return Err(CoreError::Codec(
                "columnar window holds single calls".to_owned(),
            ));
        }
        let is_shareable = |s: &SharedFact| match &s.fact {
            Fact::Run(_) | Fact::Phase(_) => true,
            Fact::Star(star) => !is_explicit_star(star) && star.called_ploidy.is_none(),
            _ => false,
        };
        if !self.shared.iter().all(is_shareable) {
            return Err(CoreError::Codec(
                "columnar window shares a fact of one subject".to_owned(),
            ));
        }
        Ok(())
    }

    /// Memory of the calls and facts.
    #[must_use]
    pub fn bytes(&self) -> usize {
        let carriers = self.columns.iter().map(|c| c.carriers.bytes());
        let carriers = carriers.sum::<usize>();
        let columns = self.columns.capacity();
        let columns = columns.saturating_mul(size_of::<CallColumn>());
        let facts = self.facts.capacity().saturating_mul(size_of::<Fact>());
        let shared = self.shared.iter().map(|s| {
            let set = s.subjects.get_serialized_size_in_bytes::<Portable>();
            set.saturating_add(size_of::<SharedFact>())
        });
        let shared = shared.sum::<usize>();
        carriers
            .saturating_add(columns)
            .saturating_add(facts)
            .saturating_add(shared)
    }

    /// Number of calls and facts.
    #[must_use]
    pub fn event_count(&self) -> usize {
        let calls = self.columns.iter().map(|c| c.carriers.len());
        let shared = self.shared.iter().map(|s| s.subjects.cardinality());
        let shared = shared.map(|n| usize::try_from(n).unwrap_or(usize::MAX));
        let count = calls.chain(shared).fold(0, usize::saturating_add);
        count.saturating_add(self.facts.len())
    }

    /// The shared `*` as single facts of `stripe`.
    pub(crate) fn shared_stars(&self, stripe: SubjectStripeId) -> impl Iterator<Item = Fact> {
        let stars = self
            .shared
            .iter()
            .filter(|s| matches!(s.fact, Fact::Star(_)));
        stars.flat_map(move |shared| shared.facts(stripe))
    }

    /// The same window as single facts of `stripe`.
    #[must_use]
    pub fn into_facts(self, stripe: SubjectStripeId) -> Vec<Fact> {
        let modality = self.modality;
        let mut facts = self.facts;
        facts.extend(self.shared.iter().flat_map(|shared| shared.facts(stripe)));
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

/// Puts `facts` of one stripe in their natural order.
///
/// Facts are large, so small keys are sorted in their place; whole facts are compared only where
/// the keys are equal.
pub(crate) fn sort_facts(facts: &mut [Fact]) {
    let calls = facts.iter().filter_map(|f| match f {
        Fact::Call(call) => Some(call.allele_uid),
        _ => None,
    });
    let alleles: AlleleUidHashSet = calls.collect();
    let mut alleles: Vec<AlleleUid> = alleles.into_iter().collect();
    alleles.sort_unstable();
    let rank_of: AlleleUidHashMap<u64> = alleles.into_iter().zip(0..).collect();
    // Kind, subject, modality and start, in the order in which `Fact` compares them.
    let key = |fact: &Fact| {
        let local = u64::from(fact.subject().local_id().0);
        let (kind, start) = match fact {
            // These two do not start with a subject.
            Fact::Call(c) => return rank_of.get(&c.allele_uid).unwrap_or(&0) << 16 | local,
            Fact::Cover(_) => return 6 << 60,
            Fact::Band(b) => (1_u64, b.start_0based),
            Fact::Star(s) => (2, s.start_0based),
            Fact::Witness(_) => (3, 0),
            Fact::Ploidy(p) => (4, p.start_0based),
            Fact::Run(r) => (5, r.start_0based),
            Fact::Phase(p) => (7, p.start_0based),
            Fact::Own(_) => (8, 0),
        };
        let modality = u64::from(fact.modality().as_u8());
        kind << 60 | local << 40 | modality << 32 | u64::from(start)
    };
    let keyed = facts.par_iter().enumerate().map(|(at, f)| (key(f), at));
    let mut order: Vec<(u64, usize)> = keyed.collect();
    order.par_sort_unstable_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| facts.get(a.1).cmp(&facts.get(b.1)))
    });
    // Follows each cycle of the permutation once. A place that has its fact points to itself.
    for first in 0..order.len() {
        let mut to = first;
        while let Some((_, from)) = order.get_mut(to) {
            let from = std::mem::replace(from, to);
            if from == first || from == to {
                break;
            }
            facts.swap(to, from);
            to = from;
        }
    }
}

/// Local ids of everybody who carries an allele of `columns`.
pub(crate) fn carrier_set(columns: &[CallColumn]) -> Bitmap {
    let mut set = LocalSet::default();
    for column in columns {
        column.carriers.add_to(&mut set);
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

/// Site plane of one column, as built from the equivalent [`CallFact`]s, and the subjects whose
/// single copy is written first.
pub(crate) fn column_plane(
    allele_idx: u32,
    column: &CallColumn,
) -> Result<(SitePlane, Bitmap), CoreError> {
    let CarrierSets {
        carriers,
        two_copies,
        phased,
        written_first,
    } = column.carriers.sets();
    let pass = if column.pass {
        carriers.clone()
    } else {
        Bitmap::new()
    };
    let gq_bins = vec![quantize_gq(0); column.carriers.len()];
    let plane = SitePlane::new(allele_idx, carriers, two_copies, phased, pass, gq_bins)?;
    Ok((plane, written_first))
}

/// Keeps what the site plane of `column` does not store. These calls have no `GQ`, and readers take
/// a call without an entry as one without `GQ` and with the copies of the plane.
pub(crate) fn add_column_attrs(aux: &mut TileAuxData, modality: ModalitySlot, column: &CallColumn) {
    for c in column.carriers.iter() {
        if c.is_hom() != c.two_copies() {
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
    use crate::carriers::Carrier;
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
            carriers: Carriers::default(),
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

    fn call(subject: GlobalSubjectId, modality: ModalitySlot, pos: u32, gq: u8) -> CallFact {
        CallFact {
            allele_uid: explicit_star_origin(ContigId(1), pos),
            subject,
            modality,
            slot: SlotKind::Germline,
            dosage: 1,
            hom: false,
            phased: true,
            written_first: false,
            pass: true,
            gq,
            zero_gq: false,
            somatic: false,
            somatic_vaf: None,
            heteroplasmy: None,
        }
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
            facts.push(match digit(19, 8) {
                7 => Fact::Call(call(
                    subject,
                    modality,
                    digit(11, 4),
                    if digit(13, 2) == 0 { 0 } else { 40 },
                )),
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
        let mut keyed = facts.clone();
        sort_facts(&mut keyed);
        facts.sort_unstable();
        assert_eq!(keyed, facts);
    }

    #[test]
    fn every_fact_counts_with_its_full_size() {
        let cover = Fact::Cover(crate::facts::CoverFact {
            subject: GlobalSubjectId(0),
            modality: ModalitySlot::SrsWgs,
            start_0based: 1,
            end_0based_excl: 2,
        });
        let window = ColumnarWindow {
            modality: ModalitySlot::SrsWgs,
            columns: Vec::new(),
            shared: Vec::new(),
            facts: vec![cover; 100],
        };
        assert!(window.bytes() >= 100 * size_of::<Fact>());
    }

    #[test]
    fn carriers_of_all_columns_are_found() {
        let column = |ids: &[u16]| CallColumn {
            allele_uid: explicit_star_origin(ContigId(1), 1),
            pass: true,
            carriers: Carriers::List(
                ids.iter()
                    .map(|id| Carrier::new(LocalSubjectId(*id), false, false, true))
                    .collect(),
            ),
        };
        let set = carrier_set(&[
            column(&[0, 63, 64, 65_535]),
            column(&[63, 1_000]),
            column(&[]),
        ]);
        assert_eq!(set.to_vec(), [0, 63, 64, 1_000, 65_535]);
    }
}
