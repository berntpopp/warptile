use std::collections::BTreeSet;

use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, CoordSystemDigest, CoreError, GlobalSubjectId,
    LocusAnchor, LogHeteroplasmy, LogMicroVaf, ModalitySlot, StorageProfile, WINDOW_SIZE_BP,
    WindowId,
};

use super::{AlleleNumbers, FactOwner, PHASE_KINDS, decode_stored_facts, encode_stored_facts};
use crate::facts::{
    BandFact, CallFact, Fact, OwnFact, PhaseFact, PloidyFact, SlotKind, StarFact, WindowFact,
    WitnessFact, explicit_star_origin,
};
use crate::kept_facts::facts_kept_by;

const OWNER: FactOwner = FactOwner {
    subject: GlobalSubjectId(70_001),
    modality: ModalitySlot::SrsWgs,
    slot: SlotKind::Germline,
};

fn uid(contig: ContigId, pos_0based: u32, digest: u8) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: 1,
    };
    AlleleUid {
        coord_system: CoordSystemDigest([7; 24]),
        anchor_sort_key: anchor.sort_key(),
        vrs_digest: [digest; 24],
    }
}

fn call(uid: AlleleUid, flags: u32) -> CallFact {
    let has = |bit: u32| flags >> bit & 1 == 1;
    CallFact {
        allele_uid: uid,
        subject: OWNER.subject,
        modality: OWNER.modality,
        slot: OWNER.slot,
        dosage: u8::from(has(0)) + 1,
        hom: has(0),
        phased: has(1),
        written_first: has(2),
        pass: has(3),
        gq: 17,
        zero_gq: has(4),
        somatic: has(5),
        somatic_vaf: has(6).then_some(LogMicroVaf(9)),
        heteroplasmy: has(7).then_some(LogHeteroplasmy(200)),
    }
}

/// Facts of every kind in windows of several contigs.
fn sample() -> BTreeSet<WindowFact> {
    let FactOwner {
        subject, modality, ..
    } = OWNER;
    let mut out = BTreeSet::new();
    for (contig, window_idx) in [(0, 0), (0, 2), (3, 1), (3, 5), (900, 0)] {
        let contig = ContigId(contig);
        let window = WindowId { contig, window_idx };
        let at = window_idx * WINDOW_SIZE_BP;
        for flags in 0..256 {
            let fact = Fact::Call(call(uid(contig, at + flags * 3, 1), flags));
            out.insert((window, fact));
        }
        for (step, band) in [(0, 0), (1, 1), (2, 2), (3, 3), (5, 1)] {
            let band = BandFact {
                subject,
                modality,
                start_0based: at + step * 100,
                end_0based_excl: at + step * 100 + 100,
                band: CallabilityBand::from_bits(band),
            };
            out.insert((window, Fact::Band(band)));
        }
        for (step, called_ploidy) in [None, Some(1), Some(2)].into_iter().enumerate() {
            let start = at + 7 * u32::try_from(step).unwrap();
            for origin_allele in [explicit_star_origin(contig, start), uid(contig, at, 9)] {
                let star = StarFact {
                    subject,
                    modality,
                    start_0based: start,
                    end_0based_excl: start + 1,
                    is_hom: step == 1,
                    origin_allele,
                    written_first: step == 2,
                    called_ploidy,
                };
                out.insert((window, Fact::Star(star)));
            }
        }
        let witness = WitnessFact {
            subject,
            modality,
            allele_uid: uid(contig, at + 5, 3),
            contig,
            pos_0based: at + 5,
            ad_alt: 3,
            dp: u16::MAX,
            vaf_bps: 40,
        };
        out.insert((window, Fact::Witness(witness)));
        let ploidy = PloidyFact {
            subject,
            modality,
            start_0based: at + 40,
            end_0based_excl: at + WINDOW_SIZE_BP,
            copies: 0,
        };
        out.insert((window, Fact::Ploidy(ploidy)));
        for (kind, start) in PHASE_KINDS.into_iter().zip(at..) {
            let phase = PhaseFact {
                subject,
                modality,
                start_0based: start,
                end_0based_excl: start + 1,
                kind,
            };
            out.insert((window, Fact::Phase(phase)));
        }
        let own = OwnFact {
            subject,
            modality,
            allele_uid: uid(contig, at + 6, 4),
            copies: 2,
        };
        out.insert((window, Fact::Own(own)));
    }
    out
}

#[test]
fn facts_of_every_kind_come_back() {
    for facts in [sample(), BTreeSet::new()] {
        // Some alleles have a number before, in an order of their own.
        let mut numbers = AlleleNumbers::new([
            uid(ContigId(3), 5, 1),
            uid(ContigId(1), 1, 1),
            uid(ContigId(0), 0, 1),
        ])
        .unwrap();
        let bytes = encode_stored_facts(&facts, &mut numbers).unwrap();
        let back = decode_stored_facts(&bytes, OWNER, numbers.alleles()).unwrap();
        assert_eq!(back, facts);
        for short in 0..bytes.len() {
            decode_stored_facts(&bytes[..short], OWNER, numbers.alleles()).unwrap_err();
        }
        if !facts.is_empty() {
            decode_stored_facts(&bytes, OWNER, &numbers.alleles()[..9]).unwrap_err();
        }
    }
}

#[test]
fn facts_that_cannot_be_stored_are_refused() {
    let window = WindowId {
        contig: ContigId(0),
        window_idx: 0,
    };
    let one = call(uid(ContigId(0), 1, 1), 0);
    let other = CallFact {
        subject: GlobalSubjectId(5),
        ..one
    };
    let mixed = BTreeSet::from([(window, Fact::Call(one)), (window, Fact::Call(other))]);
    let err = encode_stored_facts(&mixed, &mut AlleleNumbers::default()).unwrap_err();
    assert!(matches!(err, CoreError::Codec(_)), "{err}");
    let misplaced = StarFact {
        subject: OWNER.subject,
        modality: OWNER.modality,
        start_0based: 8,
        end_0based_excl: 9,
        is_hom: false,
        origin_allele: explicit_star_origin(ContigId(0), 7),
        written_first: false,
        called_ploidy: None,
    };
    let star = BTreeSet::from([(window, Fact::Star(misplaced))]);
    encode_stored_facts(&star, &mut AlleleNumbers::default()).unwrap_err();
}

#[test]
fn only_what_the_profile_stores_is_kept() {
    let window = WindowId {
        contig: ContigId(0),
        window_idx: 0,
    };
    let mut one = call(uid(ContigId(0), 1, 1), 2 + 8);
    one.gq = 57;
    let band = BandFact {
        subject: OWNER.subject,
        modality: OWNER.modality,
        start_0based: 1,
        end_0based_excl: 2,
        band: CallabilityBand::Band3HighPass,
    };
    let facts = BTreeSet::from([(window, Fact::Call(one)), (window, Fact::Band(band))]);
    let same = facts_kept_by(StorageProfile::LocusBcf, facts.clone()).unwrap();
    assert_eq!(same, facts);
    let kept = facts_kept_by(StorageProfile::LocusGt, facts).unwrap();
    let calls: Vec<CallFact> = kept
        .iter()
        .filter_map(|(_, fact)| match fact {
            Fact::Call(c) => Some(*c),
            _ => None,
        })
        .collect();
    let [stored] = calls[..] else {
        panic!("one call expected: {calls:?}");
    };
    assert_ne!(stored.gq, 57, "the exact quality is not stored");
    assert_eq!(CallFact { gq: 57, ..stored }, one);
    // What was stored once is not changed by storing it again.
    let again = facts_kept_by(StorageProfile::LocusGt, kept.clone()).unwrap();
    assert_eq!(again, kept);
}
