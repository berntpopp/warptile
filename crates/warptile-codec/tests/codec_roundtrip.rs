//! Round-trip, validation, and property tests for every `warptile-codec` codec.
//!
//! This file covers the SNV key, epoch delta streams, FSST, and the indel dictionary; the
//! posting planes and the Complement-BSI live in the `codec_roundtrip/` submodules.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

#[path = "codec_roundtrip/bsi.rs"]
mod bsi;
#[path = "codec_roundtrip/perf_v2.rs"]
mod perf_v2;
#[path = "codec_roundtrip/planes.rs"]
mod planes;

use proptest::prelude::*;
use warptile_codec::{
    AlleleSnvCodec, DecodedAllele, EncodedSiteRecord, EpochDeltaStreamDecoder,
    EpochDeltaStreamEncoder, EscapeTag, FSST_ESCAPE, FSST_MAX_SYMBOLS, FsstSymbolTable,
    IndelAllele, IndelDictionaryCodec, Nucleotide, SNV_BLOCK_SPAN_BP,
};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AllelePayload, CatalogEpochId, OrientedNodeStep};

/// Deterministic xorshift64* generator shared by the test modules.
pub struct Lcg(u64);

impl Lcg {
    #[must_use]
    pub fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1)
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    pub fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next_u64() % n }
    }

    pub fn chance(&mut self, numerator: u64, denominator: u64) -> bool {
        self.below(denominator) < numerator
    }
}

// ---------------------------------------------------------------------------------------------
// AlleleSnvCodec / EncodedSiteRecord
// ---------------------------------------------------------------------------------------------

#[test]
fn snv_codes_enumerate_all_twelve_pairs() {
    let mut seen = Vec::new();
    for r in Nucleotide::ALL {
        for a in Nucleotide::ALL {
            if r == a {
                assert!(AlleleSnvCodec::snv_code(r, a).is_err());
                continue;
            }
            let code = AlleleSnvCodec::snv_code(r, a).unwrap();
            assert!(code < 12);
            assert_eq!(AlleleSnvCodec::snv_pair(code).unwrap(), (r, a));
            seen.push(code);
        }
    }
    seen.sort_unstable();
    assert_eq!(seen, (0..12).collect::<Vec<u8>>());
    assert!(AlleleSnvCodec::snv_pair(12).is_err());
}

#[test]
fn snv_key_boundaries_and_errors() {
    let max = SNV_BLOCK_SPAN_BP - 1;
    let key = AlleleSnvCodec::encode_snv(max, b'g', b't').unwrap();
    assert_eq!(key.decode_snv().unwrap(), (max, b'G', b'T'));
    assert_eq!(key.0.len(), AlleleSnvCodec::WIRE_LEN);
    assert!(!key.is_escape());
    assert!(AlleleSnvCodec::encode_snv(SNV_BLOCK_SPAN_BP, b'A', b'C').is_err());
    assert!(AlleleSnvCodec::encode_snv(0, b'A', b'A').is_err());
    assert!(AlleleSnvCodec::encode_snv(0, b'N', b'A').is_err());
    assert!(AlleleSnvCodec::encode_snv(0, b'A', b'*').is_err());
    let zero = AlleleSnvCodec::encode_snv(0, b'A', b'C').unwrap();
    assert_eq!(zero.0, [0, 0, 0]);
    assert_eq!(
        AlleleSnvCodec::split_coordinate(3 * u64::from(SNV_BLOCK_SPAN_BP) + 17),
        (3, 17)
    );
}

#[test]
fn escape_tags_round_trip_and_sort_after_snvs() {
    for (code, tag) in [
        (12, EscapeTag::MultiBaseIndel),
        (13, EscapeTag::StructuralVariant),
        (14, EscapeTag::GraphWalk),
        (15, EscapeTag::NovelAssemblySeq),
    ] {
        let key = AlleleSnvCodec::encode_escape(77, tag).unwrap();
        assert!(key.is_escape());
        assert_eq!(key.code(), code);
        assert_eq!(key.escape_tag(), Some(tag));
        assert_eq!(key.decode(), DecodedAllele::Escape { offset: 77, tag });
        assert!(key.decode_snv().is_err());
        assert!(key > AlleleSnvCodec::encode_snv(77, b'T', b'G').unwrap());
        assert!(key < AlleleSnvCodec::encode_snv(78, b'A', b'C').unwrap());
    }
    assert!(AlleleSnvCodec::encode_escape(SNV_BLOCK_SPAN_BP, EscapeTag::GraphWalk).is_err());
}

proptest! {
    #[test]
    fn snv_key_round_trip(offset in 0..SNV_BLOCK_SPAN_BP, r in 0_u8..4, delta in 1_u8..4) {
        let reference = Nucleotide::from_bits(r);
        let alternate = Nucleotide::from_bits((r + delta) % 4);
        let key = AlleleSnvCodec::encode_snv(offset, reference.to_ascii(), alternate.to_ascii()).unwrap();
        prop_assert_eq!(key.offset(), offset);
        prop_assert_eq!(key.decode(), DecodedAllele::Snv { offset, reference, alternate });
        prop_assert_eq!(AlleleSnvCodec(key.0), key);
    }

    #[test]
    fn snv_key_byte_order_matches_offset_code_order(
        o1 in 0..SNV_BLOCK_SPAN_BP, c1 in 12_u8..16, o2 in 0..SNV_BLOCK_SPAN_BP, c2 in 12_u8..16,
    ) {
        let k1 = AlleleSnvCodec::encode_escape(o1, EscapeTag::from_code(c1).unwrap()).unwrap();
        let k2 = AlleleSnvCodec::encode_escape(o2, EscapeTag::from_code(c2).unwrap()).unwrap();
        prop_assert_eq!(k1.0.cmp(&k2.0), (o1, c1).cmp(&(o2, c2)));
    }
}

#[test]
fn encoded_site_record_selects_snv_or_escape() {
    let snv = AllelePayload::LinearAlt {
        ref_bases: b"C".to_vec(),
        alt_bases: b"T".to_vec(),
    };
    let rec = EncodedSiteRecord::from_payload(5, &snv, None).unwrap();
    assert!(!rec.key.is_escape());
    assert_eq!(rec.escape_payload_index, None);
    let indel = AllelePayload::LinearAlt {
        ref_bases: b"CAG".to_vec(),
        alt_bases: b"C".to_vec(),
    };
    assert!(EncodedSiteRecord::from_payload(5, &indel, None).is_err());
    let rec_indel = EncodedSiteRecord::from_payload(5, &indel, Some(300)).unwrap();
    assert_eq!(rec_indel.key.escape_tag(), Some(EscapeTag::MultiBaseIndel));
    let star = AllelePayload::LinearAlt {
        ref_bases: b"A".to_vec(),
        alt_bases: b"*".to_vec(),
    };
    let rec_star = EncodedSiteRecord::from_payload(6, &star, Some(1)).unwrap();
    assert_eq!(rec_star.key.escape_tag(), Some(EscapeTag::MultiBaseIndel));
    let walk = AllelePayload::GraphWalk {
        steps: vec![OrientedNodeStep {
            node_id: 9,
            reverse: true,
        }],
    };
    let rec_walk = EncodedSiteRecord::from_payload(7, &walk, Some(u32::MAX)).unwrap();
    assert_eq!(rec_walk.key.escape_tag(), Some(EscapeTag::GraphWalk));

    let mut w = WireWriter::new();
    for r in [&rec, &rec_indel, &rec_walk] {
        r.encode_wire(&mut w).unwrap();
    }
    let bytes = w.into_bytes();
    assert_eq!(bytes.len(), 3 + (3 + 2) + (3 + 5));
    let mut cur = WireCursor::new(&bytes);
    for r in [rec, rec_indel, rec_walk] {
        assert_eq!(EncodedSiteRecord::decode_wire(&mut cur).unwrap(), r);
    }
    assert!(cur.is_eof());
    let broken = EncodedSiteRecord {
        key: rec.key,
        escape_payload_index: Some(1),
    };
    assert!(broken.encode_wire(&mut WireWriter::new()).is_err());
    assert!(EncodedSiteRecord::decode_wire(&mut WireCursor::new(&rec_indel.key.0)).is_err());
}

// ---------------------------------------------------------------------------------------------
// EpochDeltaStream
// ---------------------------------------------------------------------------------------------

fn encode_segments(segments: &[(u16, Vec<u64>)]) -> Vec<u8> {
    let mut enc = EpochDeltaStreamEncoder::new();
    for (epoch, coords) in segments {
        enc.begin_epoch(CatalogEpochId(*epoch)).unwrap();
        for &c in coords {
            enc.push(c).unwrap();
        }
    }
    enc.finish().unwrap()
}

#[test]
fn epoch_stream_round_trip_and_append() {
    let first = vec![
        (1, vec![10, 10, 250, 70_000]),
        (3, vec![]),
        (4, vec![u64::MAX]),
    ];
    let bytes = encode_segments(&first);
    let decoded = EpochDeltaStreamDecoder::new(&bytes).decode_all().unwrap();
    let expected: Vec<(CatalogEpochId, Vec<u64>)> = first
        .iter()
        .map(|(e, c)| (CatalogEpochId(*e), c.clone()))
        .collect();
    assert_eq!(decoded, expected);

    let mut resumed = EpochDeltaStreamEncoder::resume(&bytes).unwrap();
    assert!(resumed.begin_epoch(CatalogEpochId(4)).is_err());
    resumed.begin_epoch(CatalogEpochId(9)).unwrap();
    resumed.push(5).unwrap();
    assert!(resumed.push(4).is_err());
    let appended = resumed.finish().unwrap();
    assert!(appended.starts_with(&bytes));
    let all = EpochDeltaStreamDecoder::new(&appended)
        .decode_all()
        .unwrap();
    assert_eq!(all.len(), 4);
    assert_eq!(all[3], (CatalogEpochId(9), vec![5]));
}

#[test]
fn epoch_stream_rejects_misuse_and_corruption() {
    let mut enc = EpochDeltaStreamEncoder::new();
    assert!(enc.push(1).is_err());
    enc.begin_epoch(CatalogEpochId(2)).unwrap();
    assert!(enc.begin_epoch(CatalogEpochId(2)).is_err());
    assert!(enc.begin_epoch(CatalogEpochId(1)).is_err());
    assert_eq!(
        EpochDeltaStreamEncoder::new().finish().unwrap(),
        Vec::<u8>::new()
    );

    let bytes = encode_segments(&[(1, vec![1, 2, 3])]);
    assert!(
        EpochDeltaStreamDecoder::new(&bytes[..bytes.len() - 1])
            .decode_all()
            .is_err()
    );
    let mut dup = bytes.clone();
    dup.extend_from_slice(&bytes);
    assert!(EpochDeltaStreamDecoder::new(&dup).decode_all().is_err());
    // A huge declared count must fail fast instead of allocating.
    let bogus = [1, 0, 0xFF, 0xFF, 0xFF, 0xFF, 0x0F];
    assert!(EpochDeltaStreamDecoder::new(&bogus).decode_all().is_err());
    // Coordinate accumulation overflow.
    let mut w = WireWriter::new();
    w.write_u16(1);
    w.write_varint_u64(2);
    w.write_varint_u64(u64::MAX);
    w.write_varint_u64(1);
    assert!(
        EpochDeltaStreamDecoder::new(w.as_slice())
            .decode_all()
            .is_err()
    );
}

proptest! {
    #[test]
    fn epoch_stream_property(
        raw in prop::collection::vec((1_u16..50, prop::collection::vec(0_u64..1_000_000, 0..40)), 0..8),
    ) {
        let mut epoch = 0_u16;
        let segments: Vec<(u16, Vec<u64>)> = raw
            .into_iter()
            .map(|(step, mut coords)| {
                epoch += step;
                coords.sort_unstable();
                (epoch, coords)
            })
            .collect();
        let bytes = encode_segments(&segments);
        let decoded = EpochDeltaStreamDecoder::new(&bytes).decode_all().unwrap();
        prop_assert_eq!(decoded.len(), segments.len());
        for ((e, c), (de, dc)) in segments.iter().zip(decoded.iter()) {
            prop_assert_eq!(CatalogEpochId(*e), *de);
            prop_assert_eq!(c, dc);
        }
    }

    #[test]
    fn epoch_decoder_never_panics(bytes in prop::collection::vec(any::<u8>(), 0..64)) {
        let _ = EpochDeltaStreamDecoder::new(&bytes).decode_all();
    }
}

// ---------------------------------------------------------------------------------------------
// FSST
// ---------------------------------------------------------------------------------------------

fn dna(rng: &mut Lcg, len: usize) -> Vec<u8> {
    (0..len).map(|_| b"ACGT"[rng.below(4) as usize]).collect()
}

fn random_bytes(rng: &mut Lcg, len: usize) -> Vec<u8> {
    (0..len).map(|_| rng.next_u64() as u8).collect()
}

#[test]
fn fsst_empty_and_tiny_inputs() {
    let empty = FsstSymbolTable::train(&[]);
    assert!(empty.is_empty());
    assert_eq!(empty.compress(&[]), Vec::<u8>::new());
    assert_eq!(empty.compress(b"A"), vec![FSST_ESCAPE, b'A']);
    assert_eq!(empty.decompress(&[FSST_ESCAPE, 0xFF]).unwrap(), vec![0xFF]);
    let trained = FsstSymbolTable::train(&[b"A".as_slice()]);
    assert_eq!(trained.symbols(), &[b"A".to_vec()]);
    assert_eq!(trained.compress(b"A"), vec![0]);
    assert_eq!(
        trained.decompress(&trained.compress(b"AAAB")).unwrap(),
        b"AAAB"
    );
    assert_eq!(trained.decompress(&[]).unwrap(), Vec::<u8>::new());
}

#[test]
fn fsst_repetitive_dna_compresses_well_and_is_deterministic() {
    let mut rng = Lcg::new(7);
    let motif = dna(&mut rng, 40);
    let mut corpus = Vec::new();
    for i in 0..200 {
        corpus.extend_from_slice(&motif);
        corpus.push(b"ACGT"[i % 4]);
    }
    let a = FsstSymbolTable::train(&[corpus.as_slice()]);
    let b = FsstSymbolTable::train(&[corpus.as_slice()]);
    assert_eq!(a, b);
    assert_eq!(a.encode_wire().unwrap(), b.encode_wire().unwrap());
    assert!(a.len() <= FSST_MAX_SYMBOLS);
    assert!(a.symbols().iter().all(|s| (1..=8).contains(&s.len())));
    let codes = a.compress(&corpus);
    assert_eq!(a.decompress(&codes).unwrap(), corpus);
    assert!(
        codes.len() * 3 < corpus.len(),
        "{} vs {}",
        codes.len(),
        corpus.len()
    );
    let homopolymer = vec![b'A'; 4096];
    let t = FsstSymbolTable::train(&[homopolymer.as_slice()]);
    assert!(t.compress(&homopolymer).len() <= 4096 / 8);
}

#[test]
fn fsst_incompressible_data_round_trips() {
    let mut rng = Lcg::new(99);
    let noise = random_bytes(&mut rng, 20_000);
    let table = FsstSymbolTable::train(&[noise.as_slice()]);
    let codes = table.compress(&noise);
    assert_eq!(table.decompress(&codes).unwrap(), noise);
    assert!(codes.len() <= 2 * noise.len());
    let other = random_bytes(&mut rng, 5_000);
    assert_eq!(table.decompress(&table.compress(&other)).unwrap(), other);
}

#[test]
fn fsst_wire_round_trip_and_validation() {
    let table =
        FsstSymbolTable::train(&[b"GATTACAGATTACAGATTACA".as_slice(), b"CCCCGGGG".as_slice()]);
    let wire = table.encode_wire().unwrap();
    assert_eq!(FsstSymbolTable::decode_wire(&wire).unwrap(), table);
    let mut trailing = wire.clone();
    trailing.push(0);
    assert!(FsstSymbolTable::decode_wire(&trailing).is_err());
    assert!(FsstSymbolTable::decode_wire(&[1, 0]).is_err());
    assert!(FsstSymbolTable::decode_wire(&[1, 9, 1, 2, 3, 4, 5, 6, 7, 8, 9]).is_err());
    assert!(FsstSymbolTable::decode_wire(&[2, 1, b'A', 1, b'A']).is_err());
    assert!(FsstSymbolTable::decode_wire(&[1, 2, b'A']).is_err());
    assert!(FsstSymbolTable::from_symbols(vec![vec![0]; 256]).is_err());
    let small = FsstSymbolTable::from_symbols(vec![b"AC".to_vec()]).unwrap();
    assert!(small.decompress(&[FSST_ESCAPE]).is_err());
    assert!(small.decompress(&[1]).is_err());
    assert_eq!(small.decompress(&[0, 0]).unwrap(), b"ACAC");
}

proptest! {
    #[test]
    fn fsst_round_trip_property(
        sample in prop::collection::vec(prop::collection::vec(any::<u8>(), 0..200), 0..4),
        dna_sample in prop::collection::vec(prop::sample::select(b"ACGT".to_vec()), 0..400),
        input in prop::collection::vec(any::<u8>(), 0..300),
    ) {
        let mut slices: Vec<&[u8]> = sample.iter().map(Vec::as_slice).collect();
        slices.push(&dna_sample);
        let table = FsstSymbolTable::train(&slices);
        prop_assert_eq!(table.decompress(&table.compress(&input)).unwrap(), input);
        prop_assert_eq!(table.decompress(&table.compress(&dna_sample)).unwrap(), dna_sample);
        let wire = table.encode_wire().unwrap();
        prop_assert_eq!(FsstSymbolTable::decode_wire(&wire).unwrap(), table);
    }

    #[test]
    fn fsst_decoders_never_panic(bytes in prop::collection::vec(any::<u8>(), 0..80)) {
        if let Ok(table) = FsstSymbolTable::decode_wire(&bytes) {
            let _ = table.decompress(&bytes);
        }
        let _ = IndelDictionaryCodec::decode_wire(&bytes);
    }
}

// ---------------------------------------------------------------------------------------------
// Indel dictionary
// ---------------------------------------------------------------------------------------------

#[test]
fn indel_dictionary_interns_and_round_trips() {
    let mut rng = Lcg::new(3);
    let mut alleles = Vec::new();
    for _ in 0..300 {
        let anchor = dna(&mut rng, 1);
        let mut ins = anchor.clone();
        ins.extend_from_slice(&b"CAGCAGCAGCAG"[..3 * (1 + rng.below(4) as usize)]);
        alleles.push(if rng.chance(1, 2) {
            IndelAllele::new(&anchor, &ins)
        } else {
            IndelAllele::new(&ins, &anchor)
        });
    }
    alleles.push(IndelAllele::new(b"", b""));
    alleles.push(IndelAllele::new(b"A", b"<DEL>"));
    let dict = IndelDictionaryCodec::build(&alleles).unwrap();
    assert!(dict.len() < alleles.len(), "duplicates must be interned");
    for allele in &alleles {
        let idx = dict.index_of(allele).unwrap();
        assert_eq!(dict.get(idx), Some(allele));
    }
    assert_eq!(dict.get(u32::MAX), None);
    let wire = dict.encode_wire().unwrap();
    let decoded = IndelDictionaryCodec::decode_wire(&wire).unwrap();
    assert_eq!(decoded.entries(), dict.entries());
    assert_eq!(decoded.table(), dict.table());
    assert_eq!(decoded, dict);
    let raw: usize = dict
        .entries()
        .iter()
        .map(|a| a.ref_bases.len() + a.alt_bases.len())
        .sum();
    assert!(
        wire.len() < raw + 3 * dict.len(),
        "{} vs raw {raw}",
        wire.len()
    );

    let mut grown = decoded;
    let novel = IndelAllele::new(b"T", b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT");
    let idx = grown.intern(&novel).unwrap();
    assert_eq!(grown.intern(&novel).unwrap(), idx);
    let regrown = IndelDictionaryCodec::decode_wire(&grown.encode_wire().unwrap()).unwrap();
    assert_eq!(regrown.get(idx), Some(&novel));
}

#[test]
fn indel_dictionary_rejects_corruption() {
    let dict = IndelDictionaryCodec::build(&[IndelAllele::new(b"AT", b"A")]).unwrap();
    let wire = dict.encode_wire().unwrap();
    assert!(IndelDictionaryCodec::decode_wire(&wire[..wire.len() - 1]).is_err());
    let mut bad_tag = wire.clone();
    bad_tag[0] = b'X';
    assert!(IndelDictionaryCodec::decode_wire(&bad_tag).is_err());
    let empty = IndelDictionaryCodec::build(&[]).unwrap();
    assert!(empty.is_empty());
    assert_eq!(
        IndelDictionaryCodec::decode_wire(&empty.encode_wire().unwrap()).unwrap(),
        empty
    );
}

proptest! {
    #[test]
    fn indel_dictionary_property(
        pairs in prop::collection::vec(
            (prop::collection::vec(prop::sample::select(b"ACGTN".to_vec()), 0..30),
             prop::collection::vec(prop::sample::select(b"ACGTN".to_vec()), 0..30)),
            0..40,
        ),
    ) {
        let alleles: Vec<IndelAllele> = pairs.iter().map(|(r, a)| IndelAllele::new(r, a)).collect();
        let dict = IndelDictionaryCodec::build(&alleles).unwrap();
        let decoded = IndelDictionaryCodec::decode_wire(&dict.encode_wire().unwrap()).unwrap();
        prop_assert_eq!(&decoded, &dict);
        for a in &alleles {
            prop_assert_eq!(decoded.get(decoded.index_of(a).unwrap()), Some(a));
        }
    }
}
