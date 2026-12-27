//! `read_call_reads` must say the same as the complete records.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::collections::BTreeMap;

use common::{basic_record, empty_capsule, ref_block, rich_record, span, witness};
use proptest::prelude::*;
use warptile_capsule::{
    CallReads, CapsuleMode, ChaCha20EnvelopeCryptor, WarpCapsuleData, WarpCapsuleReader,
    WarpCapsuleWriter,
};
use warptile_core::{
    AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigId, EnvelopeCryptor, GenotypeCall,
    LocusAnchor, MissingQuality,
};

fn start(record: &CapsuleVariantRecord) -> u32 {
    match record.anchor {
        LocusAnchor::Linear { pos_0based, .. } => pos_0based,
        _ => panic!("only linear records are made here"),
    }
}

/// Compares all ways to ask for the reads of `contig` with the records themselves.
fn check(reader: &WarpCapsuleReader<'_>, contig: ContigId, some: &[u32]) {
    let records = reader.read_contig(contig).unwrap().records;
    let reads: Vec<CallReads> = if reader.mode() == CapsuleMode::QuantizedBiobank {
        let calls = reader.read_quantized_contig(contig).unwrap();
        calls
            .iter()
            .map(|c| CallReads::of_quality(c.quality))
            .collect()
    } else {
        records.iter().map(CallReads::of_record).collect()
    };
    assert_eq!(records.len(), reads.len());
    let expected = |wanted: &[u32]| -> Vec<(AlleleUid, CallReads)> {
        let both = records.iter().zip(&reads);
        both.filter(|(record, _)| wanted.contains(&start(record)))
            .map(|(record, reads)| (record.allele_uid, *reads))
            .collect()
    };
    let mut all: Vec<u32> = records.iter().map(start).collect();
    all.sort_unstable();
    all.dedup();
    for wanted in [&all[..], some, &[]] {
        // Records at other positions may be listed, too.
        let read = |wanted: &[u32], all_alleles| {
            let mut found = reader.read_call_reads(contig, wanted, all_alleles).unwrap();
            found.retain(|found| wanted.contains(&found.pos_0based));
            found
        };
        let found = read(wanted, true);
        let named = found.iter().map(|f| (f.allele_uid.unwrap(), f.reads));
        let expected = expected(wanted);
        assert_eq!(named.collect::<Vec<_>>(), expected, "{:?}", reader.mode());
        // Only a single record at a position can stay without its allele.
        let few = read(wanted, false);
        assert_eq!(few.len(), expected.len());
        for (found, (uid, reads)) in few.iter().zip(&expected) {
            assert_eq!(found.reads, *reads);
            let here = few.iter().filter(|f| f.pos_0based == found.pos_0based);
            assert!(found.allele_uid == Some(*uid) || here.count() == 1);
        }
        let twice: Vec<u32> = wanted.iter().flat_map(|pos| [*pos; 2]).collect();
        assert_eq!(read(&twice, false), found);
    }
}

fn record() -> impl Strategy<Value = CapsuleVariantRecord> {
    let depths = (
        prop_oneof![Just(None), (0_u32..600).prop_map(Some)],
        prop_oneof![Just(None), (0_u32..600).prop_map(Some)],
    );
    (0_u32..40, 0_u32..200, 0_usize..5, depths).prop_map(|(pos, seed, kind, (dp, ad))| {
        let het = GenotypeCall::diploid(Some(0), Some(1), kind == 1);
        let mut record = match kind {
            0 => rich_record(1, pos, seed),
            1 => basic_record(1, pos, b"A", b"ACGT", het),
            _ => basic_record(1, pos, b"A", [b"C", b"G", b"T"][kind - 2], het),
        };
        record.dp = dp.unwrap_or(0);
        record.missing.set(MissingQuality::DP, dp.is_none());
        record.alt_depth = ad;
        if kind == 4 {
            // An identifier that does not follow from the record.
            let mut bytes = record.allele_uid.to_bytes();
            bytes[63] ^= 1;
            record.allele_uid = AlleleUid::from_bytes(bytes).unwrap();
        }
        record
    })
}

fn capsule(records: Vec<CapsuleVariantRecord>, mode: CapsuleMode) -> WarpCapsuleData {
    let mut data = empty_capsule(mode);
    if let Some(first) = records.first() {
        let uid = first.allele_uid;
        data.spanning_deletions.push(span(1, 5, 9, uid));
        data.witnesses.push(witness(1, 7, uid));
    }
    let band = CallabilityBand::Band3HighPass;
    data.ref_blocks.push(ref_block(1, 50, 90, band));
    data.records = records;
    data
}

fn in_chunks(records: &[CapsuleVariantRecord], mode: CapsuleMode) -> Vec<u8> {
    let (mut chunks, mut next) = (Vec::new(), BTreeMap::new());
    for part in records.chunks(7) {
        let mut data = empty_capsule(mode);
        data.records = part.to_vec();
        let sealed = WarpCapsuleWriter::seal_chunks_from_data(&data, None, false, &mut next);
        chunks.extend(sealed.unwrap());
    }
    WarpCapsuleWriter::stitch_chunks(&empty_capsule(mode), chunks, None, false).unwrap()
}

proptest! {
    #[test]
    fn reads_equal_those_of_the_records(
        records in prop::collection::vec(record(), 0..60),
        some in prop::collection::btree_set(0_u32..45, 0..12),
    ) {
        let some: Vec<u32> = some.into_iter().collect();
        for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
            let data = capsule(records.clone(), mode);
            // Bulk loads write several chunks. Those of a sorted file meet at one position at most.
            let mut sorted = records.clone();
            sorted.sort_by_key(start);
            for bytes in [
                WarpCapsuleWriter::write(&data, None).unwrap(),
                WarpCapsuleWriter::write_raw_sections(&data).unwrap(),
                in_chunks(&records, mode),
                in_chunks(&sorted, mode),
            ] {
                let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
                check(&reader, ContigId(1), &some);
                check(&reader, ContigId(2), &some);
            }
        }
    }
}

/// Files of released versions, with both layouts of a group.
#[test]
fn old_capsules_give_the_same_reads() {
    let subject = empty_capsule(CapsuleMode::LosslessClinical).subject;
    let cryptor = ChaCha20EnvelopeCryptor::new();
    cryptor.keyring().import_kek(subject, [0x5A; 32]).unwrap();
    let cryptor: &dyn EnvelopeCryptor = &cryptor;
    for bytes in [
        include_bytes!("golden/group_v1_lossless.golden").as_slice(),
        include_bytes!("golden/group_v1_quantized.golden"),
        include_bytes!("golden/group_v1_quantized_encrypted.golden"),
        include_bytes!("golden/group_v2_lossless.golden"),
        include_bytes!("golden/group_v2_quantized.golden"),
        include_bytes!("golden/group_v2_lossless_encrypted.golden"),
    ] {
        let reader = WarpCapsuleReader::open(bytes, Some(cryptor)).unwrap();
        for contig in reader.contigs() {
            assert_ne!(reader.read_contig(contig).unwrap().records.len(), 0);
            check(&reader, contig, &[501, 1010, 1047]);
        }
    }
}
