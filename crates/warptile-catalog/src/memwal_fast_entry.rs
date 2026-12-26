//! Fast reader for the JSON of the delta events in WAL segments.
//!
//! Adding a person writes tens of thousands of events, which every later command reads. All of them
//! have one of a few shapes, so reading them needs no general JSON parser. [`read_delta`] takes
//! exactly what `serde_json` writes for them, and the caller parses everything else as usual.

use warptile_core::{
    AlleleUid, CallabilityBand, CapsuleDeltaEvent, ContigId, CoordSystemDigest, GlobalSubjectId,
    ModalitySlot, PartitionKind, SubjectStripeId, WindowId,
};

use crate::facts::SlotKind;
use crate::memwal::{WalEntry, WalRecord, WalShardKey};

const BANDS: [(&[u8], CallabilityBand); 4] = [
    (b"\"Band3HighPass\"", CallabilityBand::Band3HighPass),
    (b"\"Band2Medium\"", CallabilityBand::Band2Medium),
    (b"\"Band1Low\"", CallabilityBand::Band1Low),
    (b"\"Band0Uncallable\"", CallabilityBand::Band0Uncallable),
];
const MODALITIES: [(&[u8], ModalitySlot); 8] = [
    (b"\"SrsWgs\"", ModalitySlot::SrsWgs),
    (b"\"SrsWes\"", ModalitySlot::SrsWes),
    (b"\"HiFiWgs\"", ModalitySlot::HiFiWgs),
    (b"\"OntWgs\"", ModalitySlot::OntWgs),
    (b"\"TargetedAmplicon\"", ModalitySlot::TargetedAmplicon),
    (b"\"SnpArray\"", ModalitySlot::SnpArray),
    (b"\"DeNovoAssembly\"", ModalitySlot::DeNovoAssembly),
    (b"\"GraphGiraffe\"", ModalitySlot::GraphGiraffe),
];
const PARTITIONS: [(&[u8], PartitionKind); 2] = [
    (b"\"GermlineDiploid\"", PartitionKind::GermlineDiploid),
    (b"\"SomaticDisjoint\"", PartitionKind::SomaticDisjoint),
];
const SLOTS: [(&[u8], SlotKind); 2] = [
    (b"\"Germline\"", SlotKind::Germline),
    (b"\"Somatic\"", SlotKind::Somatic),
];
const BOOLS: [(&[u8], bool); 2] = [(b"true", true), (b"false", false)];

/// The entry in `json` if it is a delta event in the usual form.
pub(crate) fn read_delta(json: &[u8]) -> Option<WalEntry> {
    let mut r = Reader(json);
    r.expect(b"{\"lsn\":")?;
    let lsn = r.unsigned()?;
    r.expect(b",\"shard\":{\"window\":")?;
    let window = r.window()?;
    r.expect(b",\"stripe\":")?;
    let stripe = SubjectStripeId(r.unsigned()?);
    r.expect(b"},\"record\":{\"CapsuleDelta\":{\"slot\":")?;
    let slot = r.one_of(&SLOTS)?;
    r.expect(b",\"sign\":")?;
    let sign = r.signed()?;
    r.expect(b",\"event\":{\"")?;
    let event = r.event()?;
    r.expect(b"}}}}}")?;
    r.0.is_empty().then_some(WalEntry {
        lsn,
        shard: WalShardKey { window, stripe },
        record: WalRecord::CapsuleDelta { slot, sign, event },
    })
}

/// Rest of the text. Methods return `None` if it does not start with what they read.
struct Reader<'a>(&'a [u8]);

impl Reader<'_> {
    fn expect(&mut self, text: &[u8]) -> Option<()> {
        self.0 = self.0.strip_prefix(text)?;
        Some(())
    }

    fn one_of<T: Copy>(&mut self, options: &[(&[u8], T)]) -> Option<T> {
        options
            .iter()
            .find_map(|(text, value)| self.expect(text).map(|()| *value))
    }

    fn unsigned<T: TryFrom<u64>>(&mut self) -> Option<T> {
        let mut value = 0_u64;
        let mut digits = 0_usize;
        while let Some(digit) = self.0.get(digits).filter(|b| b.is_ascii_digit()) {
            value = value
                .checked_mul(10)?
                .checked_add(u64::from(digit.wrapping_sub(b'0')))?;
            digits = digits.saturating_add(1);
        }
        // JSON has no leading zeros.
        if digits == 0 || (digits > 1 && self.0.first() == Some(&b'0')) {
            return None;
        }
        self.0 = self.0.get(digits..)?;
        T::try_from(value).ok()
    }

    fn signed(&mut self) -> Option<i8> {
        let is_negative = self.expect(b"-").is_some();
        let value = i8::try_from(self.unsigned::<u8>()?).ok()?;
        match (is_negative, value) {
            (false, _) => Some(value),
            (true, 0) => None,
            (true, _) => Some(value.saturating_neg()),
        }
    }

    fn bool(&mut self) -> Option<bool> {
        self.one_of(&BOOLS)
    }

    fn bytes<const N: usize>(&mut self) -> Option<[u8; N]> {
        let mut out = [0; N];
        let mut before: &[u8] = b"[";
        for byte in &mut out {
            self.expect(before)?;
            *byte = self.unsigned()?;
            before = b",";
        }
        self.expect(b"]")?;
        Some(out)
    }

    fn window(&mut self) -> Option<WindowId> {
        self.expect(b"{\"contig\":")?;
        let contig = ContigId(self.unsigned()?);
        self.expect(b",\"window_idx\":")?;
        let window_idx = self.unsigned()?;
        self.expect(b"}")?;
        Some(WindowId { contig, window_idx })
    }

    fn allele(&mut self) -> Option<AlleleUid> {
        self.expect(b"{\"coord_system\":")?;
        let coord_system = CoordSystemDigest(self.bytes()?);
        self.expect(b",\"anchor_sort_key\":")?;
        let anchor_sort_key = self.bytes()?;
        self.expect(b",\"vrs_digest\":")?;
        let vrs_digest = self.bytes()?;
        self.expect(b"}")?;
        Some(AlleleUid {
            coord_system,
            anchor_sort_key,
            vrs_digest,
        })
    }

    fn subject_and_modality(&mut self) -> Option<(GlobalSubjectId, ModalitySlot)> {
        self.expect(b",\"subject\":")?;
        let subject = GlobalSubjectId(self.unsigned()?);
        self.expect(b",\"modality\":")?;
        Some((subject, self.one_of(&MODALITIES)?))
    }

    fn interval(&mut self) -> Option<(u32, u32)> {
        self.expect(b",\"start_0based\":")?;
        let start = self.unsigned()?;
        self.expect(b",\"end_0based_excl\":")?;
        Some((start, self.unsigned()?))
    }

    fn event(&mut self) -> Option<CapsuleDeltaEvent> {
        if self
            .expect(b"CallabilityBandDelta\":{\"window\":")
            .is_some()
        {
            let window = self.window()?;
            let (subject, modality) = self.subject_and_modality()?;
            let (start_0based, end_0based_excl) = self.interval()?;
            self.expect(b",\"band\":")?;
            let band = self.one_of(&BANDS)?;
            self.expect(b",\"sign\":")?;
            return Some(CapsuleDeltaEvent::CallabilityBandDelta {
                window,
                subject,
                modality,
                start_0based,
                end_0based_excl,
                band,
                sign: self.signed()?,
            });
        }
        if self.expect(b"AlleleCountDelta\":{\"window\":").is_some() {
            return self.allele_count();
        }
        self.expect(b"SpanningDeletionDelta\":{\"window\":")?;
        let window = self.window()?;
        let (subject, modality) = self.subject_and_modality()?;
        let (start_0based, end_0based_excl) = self.interval()?;
        self.expect(b",\"is_hom\":")?;
        let is_hom = self.bool()?;
        self.expect(b",\"origin_allele\":")?;
        let origin_allele = self.allele()?;
        let written_first = self.expect(b",\"written_first\":true").is_some();
        let called_ploidy = match self.expect(b",\"called_ploidy\":") {
            Some(()) => Some(self.unsigned()?),
            None => None,
        };
        self.expect(b",\"sign\":")?;
        Some(CapsuleDeltaEvent::SpanningDeletionDelta {
            window,
            subject,
            modality,
            start_0based,
            end_0based_excl,
            is_hom,
            origin_allele,
            written_first,
            called_ploidy,
            sign: self.signed()?,
        })
    }

    fn allele_count(&mut self) -> Option<CapsuleDeltaEvent> {
        let window = self.window()?;
        self.expect(b",\"allele_uid\":")?;
        let allele_uid = self.allele()?;
        let (subject, modality) = self.subject_and_modality()?;
        self.expect(b",\"delta_ac\":")?;
        let delta_ac = self.signed()?;
        self.expect(b",\"delta_hom\":")?;
        let delta_hom = self.signed()?;
        self.expect(b",\"phased\":")?;
        let phased = self.bool()?;
        self.expect(b",\"written_first\":")?;
        let written_first = match self.expect(b"null") {
            Some(()) => None,
            None => Some(self.bool()?),
        };
        self.expect(b",\"pass\":")?;
        let pass = self.bool()?;
        self.expect(b",\"gq\":")?;
        let gq = self.unsigned()?;
        let zero_gq = self.expect(b",\"zero_gq\":true").is_some();
        self.expect(b",\"partition\":")?;
        let partition = self.one_of(&PARTITIONS)?;
        self.expect(b",\"somatic_vaf\":null,\"heteroplasmy\":null")?;
        Some(CapsuleDeltaEvent::AlleleCountDelta {
            window,
            allele_uid,
            subject,
            modality,
            delta_ac,
            delta_hom,
            phased,
            written_first,
            pass,
            gq,
            zero_gq,
            partition,
            somatic_vaf: None,
            heteroplasmy: None,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use proptest::prelude::*;
    use warptile_core::{LogHeteroplasmy, LogMicroVaf};

    use super::*;

    fn arb_uid() -> impl Strategy<Value = AlleleUid> {
        any::<([u8; 24], [u8; 16], [u8; 24])>().prop_map(|(a, anchor_sort_key, vrs_digest)| {
            AlleleUid {
                coord_system: CoordSystemDigest(a),
                anchor_sort_key,
                vrs_digest,
            }
        })
    }

    fn arb_event() -> impl Strategy<Value = CapsuleDeltaEvent> {
        let window = any::<(u16, u32)>().prop_map(|(contig, window_idx)| WindowId {
            contig: ContigId(contig),
            window_idx,
        });
        let subject = any::<u64>().prop_map(GlobalSubjectId);
        let owner = (
            window,
            subject,
            prop::sample::select(ModalitySlot::ALL.to_vec()),
        );
        let bands = prop::sample::select(BANDS.map(|(_, band)| band).to_vec());
        let partitions = prop::sample::select(PARTITIONS.map(|(_, p)| p).to_vec());
        let flags = any::<(bool, Option<bool>, bool, bool, bool)>();
        let numbers = any::<(i8, i8, i8, u8, u32, u32, Option<u8>)>();
        (owner, arb_uid(), flags, numbers, bands, partitions, 0..3_u8).prop_map(
            |((window, subject, modality), uid, flags, numbers, band, partition, kind)| {
                let (phased, written_first, pass, zero_gq, is_hom) = flags;
                let (sign, delta_ac, delta_hom, gq, start, end, called_ploidy) = numbers;
                match kind {
                    0 => CapsuleDeltaEvent::AlleleCountDelta {
                        window,
                        allele_uid: uid,
                        subject,
                        modality,
                        delta_ac,
                        delta_hom,
                        phased,
                        written_first,
                        pass,
                        gq,
                        zero_gq,
                        partition,
                        somatic_vaf: None,
                        heteroplasmy: None,
                    },
                    1 => CapsuleDeltaEvent::CallabilityBandDelta {
                        window,
                        subject,
                        modality,
                        start_0based: start,
                        end_0based_excl: end,
                        band,
                        sign,
                    },
                    _ => CapsuleDeltaEvent::SpanningDeletionDelta {
                        window,
                        subject,
                        modality,
                        start_0based: start,
                        end_0based_excl: end,
                        is_hom,
                        origin_allele: uid,
                        written_first: pass,
                        called_ploidy,
                        sign,
                    },
                }
            },
        )
    }

    fn has_least_i8(event: &CapsuleDeltaEvent) -> bool {
        serde_json::to_string(event).unwrap().contains(":-128")
    }

    proptest! {
        /// Reads the text of every usual event as the general parser does, and no damaged text.
        #[test]
        fn reads_what_the_general_parser_reads(
            event in arb_event(),
            lsn in any::<u64>(),
            stripe in any::<u32>(),
            sign in -127..=127_i8,
            somatic in any::<bool>(),
            cut in any::<prop::sample::Index>(),
        ) {
            let slot = if somatic { SlotKind::Somatic } else { SlotKind::Germline };
            let window = WindowId { contig: ContigId(1), window_idx: stripe };
            let entry = WalEntry {
                lsn,
                shard: WalShardKey { window, stripe: SubjectStripeId(stripe) },
                record: WalRecord::CapsuleDelta { slot, sign, event },
            };
            let WalRecord::CapsuleDelta { event, .. } = &entry.record else { unreachable!() };
            let json = serde_json::to_vec(&entry).unwrap();
            // The one value left to the general parser.
            let expected = (!has_least_i8(event)).then(|| entry.clone());
            prop_assert_eq!(read_delta(&json), expected);
            let cut = cut.index(json.len());
            let mut less = json.clone();
            less.remove(cut);
            if let Some(read) = read_delta(&less) {
                prop_assert_eq!(read, serde_json::from_slice::<WalEntry>(&less).unwrap());
            }
        }
    }

    #[test]
    fn leaves_rare_fields_to_the_general_parser() {
        let event = CapsuleDeltaEvent::AlleleCountDelta {
            window: WindowId {
                contig: ContigId(1),
                window_idx: 2,
            },
            allele_uid: AlleleUid {
                coord_system: CoordSystemDigest([1; 24]),
                anchor_sort_key: [2; 16],
                vrs_digest: [3; 24],
            },
            subject: GlobalSubjectId(4),
            modality: ModalitySlot::SrsWgs,
            delta_ac: 1,
            delta_hom: 0,
            phased: false,
            written_first: None,
            pass: true,
            gq: 5,
            zero_gq: false,
            partition: PartitionKind::SomaticDisjoint,
            somatic_vaf: Some(LogMicroVaf(6)),
            heteroplasmy: Some(LogHeteroplasmy(7)),
        };
        let entry = WalEntry {
            lsn: 1,
            shard: WalShardKey {
                window: WindowId {
                    contig: ContigId(1),
                    window_idx: 2,
                },
                stripe: SubjectStripeId(0),
            },
            record: WalRecord::CapsuleDelta {
                slot: SlotKind::Somatic,
                sign: 1,
                event,
            },
        };
        assert_eq!(read_delta(&serde_json::to_vec(&entry).unwrap()), None);
    }
}
