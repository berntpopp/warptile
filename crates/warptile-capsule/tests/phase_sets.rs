//! Phase sets in quantized capsules, and reading the calls at some positions only.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use common::{basic_record, empty_capsule};
use warptile_capsule::{
    CapsuleMode, StoredCall, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter,
};
use warptile_core::{CapsuleVariantRecord, ContigId, ExtTagValue, GenotypeCall};

const CONTIG: ContigId = ContigId(1);

fn text(key: &str, value: &str) -> (String, ExtTagValue) {
    (key.to_owned(), ExtTagValue::Str(value.to_owned()))
}

fn quantized(records: Vec<CapsuleVariantRecord>) -> WarpCapsuleData {
    let mut data = empty_capsule(CapsuleMode::QuantizedBiobank);
    data.records = records;
    data.keeps_phase_sets = true;
    data
}

/// `None` for a call without any phase.
type Told = Option<(Option<u32>, Vec<u32>, Vec<(String, ExtTagValue)>)>;

fn told(record: &CapsuleVariantRecord) -> Told {
    let is_phase = |key: &str| ["FORMAT:PS", "FORMAT:PGT", "FORMAT:PID"].contains(&key);
    let tags = record.ext_tags.iter().filter(|(k, _)| is_phase(k));
    let tags: Vec<_> = tags.cloned().collect();
    let phase = &record.phase;
    let any = phase.phase_set.is_some() || !phase.psl.is_empty() || !tags.is_empty();
    any.then(|| (phase.phase_set, phase.psl.clone(), tags))
}

fn random_records(rng: &mut fastrand::Rng) -> Vec<CapsuleVariantRecord> {
    let mut pos = rng.u32(0..100);
    let mut out: Vec<CapsuleVariantRecord> = Vec::new();
    for _ in 0..rng.usize(0..60) {
        pos += rng.u32(0..200);
        let alleles = [(0, 1), (1, 0), (1, 1), (1, 2), (2, 1)][rng.usize(0..5)];
        let gt = GenotypeCall::diploid(Some(alleles.0), Some(alleles.1), rng.bool());
        let is_het = !gt.phased && alleles.0 + alleles.1 == 1;
        let mut record = basic_record(1, pos, b"A", [b"C", b"G", b"T"][rng.usize(0..3)], gt);
        record.source_alt_index = rng.u16(0..2);
        record.phase.phased = record.gt.phased;
        if record.gt.phased {
            match rng.usize(0..6) {
                0 | 1 => record.phase.phase_set = Some(pos / 1_000 * 1_000 + 1),
                2 => record.ext_tags.push(text("FORMAT:PS", "left")),
                3 => record.phase.psl = vec![pos, 7],
                4 => record.ext_tags.push(text("FORMAT:PID", "12_A_G")),
                _ => {}
            }
        } else if is_het && rng.bool() {
            let names = [format!("{}_A_C", pos / 500 * 500), "x".to_owned()];
            let order = ["0|1", "1|0"][rng.usize(0..2)];
            record.ext_tags.push(text("FORMAT:PGT", order));
            let name = names[usize::from(rng.u8(0..8) == 0)].as_str();
            record.ext_tags.push(text("FORMAT:PID", name));
        }
        out.push(record);
    }
    out
}

#[test]
fn quantized_capsules_keep_phase_sets() {
    let mut rng = fastrand::Rng::with_seed(5);
    for _ in 0..500 {
        let records = random_records(&mut rng);
        let bytes = WarpCapsuleWriter::write(&quantized(records.clone()), None).unwrap();
        let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
        assert!(reader.keeps_phase_sets());
        let back = reader.read_contig(CONTIG).unwrap().records;
        assert_eq!(back.len(), records.len());
        for (old, new) in records.iter().zip(&back) {
            assert_eq!(told(old), told(new));
            assert_eq!(old.gt.phased, new.gt.phased);
        }
    }
}

fn stored(record: &CapsuleVariantRecord) -> StoredCall {
    let is_kept = |key: &str| key.starts_with("WARP:") || key.starts_with("FORMAT:P");
    let tags = record.ext_tags.iter().filter(|(k, _)| is_kept(k)).cloned();
    StoredCall {
        allele_uid: record.allele_uid,
        anchor: record.anchor.clone(),
        source_alt_index: record.source_alt_index,
        gt: record.gt.clone(),
        phase: record.phase.clone(),
        tags: tags.collect(),
    }
}

#[test]
fn calls_at_some_positions_equal_those_of_the_whole_contig() {
    let mut rng = fastrand::Rng::with_seed(6);
    for round in 0..500 {
        let mut data = quantized(random_records(&mut rng));
        for record in &mut data.records {
            if rng.bool() {
                record.ext_tags.push(text("WARP:SRC", "3:AT:GT"));
                let list = ExtTagValue::FloatVec(vec![0.5, 1.5]);
                record.ext_tags.push(("INFO:X".to_owned(), list));
            }
            if rng.u8(0..4) == 0 {
                record.local_alleles = None;
                record.alt_depth = None;
            }
        }
        if rng.bool() {
            data.mode = CapsuleMode::LosslessClinical;
        }
        let bytes = if round % 3 == 0 {
            WarpCapsuleWriter::write_legacy_v1(&data, None).unwrap()
        } else {
            WarpCapsuleWriter::write(&data, None).unwrap()
        };
        let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
        let all = reader.read_contig(CONTIG).unwrap().records;
        let position = |record: &CapsuleVariantRecord| match record.anchor {
            warptile_core::LocusAnchor::Linear { pos_0based, .. } => pos_0based,
            _ => unreachable!(),
        };
        let mut wanted: Vec<u32> = all.iter().map(position).filter(|_| rng.bool()).collect();
        wanted.dedup();
        let is_wanted = |pos: &u32| wanted.binary_search(pos).is_ok();
        let expected: Vec<StoredCall> = all
            .iter()
            .filter(|r| is_wanted(&position(r)))
            .map(stored)
            .collect();
        let mut calls = reader.read_stored_calls(CONTIG, &wanted).unwrap();
        calls.retain(|call| match call.anchor {
            warptile_core::LocusAnchor::Linear { pos_0based, .. } => is_wanted(&pos_0based),
            _ => unreachable!(),
        });
        assert_eq!(calls, expected);
    }
}

/// A capsule of a file without phase sets must stay as it was, so that older releases read it.
#[test]
fn a_capsule_without_phase_sets_has_no_mark() {
    let gt = GenotypeCall::diploid(Some(0), Some(1), true);
    let mut data = quantized(vec![basic_record(1, 9, b"A", b"C", gt)]);
    let with = WarpCapsuleWriter::write(&data, None).unwrap();
    data.keeps_phase_sets = false;
    let without = WarpCapsuleWriter::write(&data, None).unwrap();
    let keeps = |bytes: &[u8]| {
        let reader = WarpCapsuleReader::open(bytes, None).unwrap();
        reader.keeps_phase_sets()
    };
    assert!(keeps(&with) && !keeps(&without));
    assert_eq!(with.len(), without.len());
}
