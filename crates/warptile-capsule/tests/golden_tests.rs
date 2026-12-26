//! Decode tests over committed files written by released encoders.
//!
//! `group_v1_*` was written at commit `0536fc7`, `group_v2_*` at `d524428`, and
//! `group_v2_*_header_bound` by the first encoder with `MODE_FLAG_HEADER_BOUND`. Never regenerate
//! an existing file: a failure here means that stores in the field can no longer be read.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use common::{basic_record, empty_capsule, ref_block, rich_record, span, witness};
use warptile_capsule::{
    CapsuleMode, CapsuleOpenOptions, ChaCha20EnvelopeCryptor, FileEnvelopeKeyring,
    HeaderTemplateStore, QuantizedCall, WarpCapsuleData, WarpCapsuleReader,
};
use warptile_core::{CallabilityBand, ContigId, CoreError, GenotypeCall, GlobalSubjectId};

const KEK: [u8; 32] = [0x5A; 32];

macro_rules! golden {
    ($name:literal) => {
        include_bytes!(concat!("golden/", $name, ".golden")).as_slice()
    };
}

/// The content every `group_*` fixture was written from.
fn expected(mode: CapsuleMode) -> WarpCapsuleData {
    let mut d = empty_capsule(mode);
    for i in 0..3_u32 {
        if mode == CapsuleMode::LosslessClinical {
            d.records.push(rich_record(1, 1000 + i * 37, i));
        }
        let het = GenotypeCall::diploid(Some(0), Some(1), true);
        d.records
            .push(basic_record(1, 1010 + i * 37, b"A", b"G", het));
        let hemi = GenotypeCall {
            alleles: vec![Some(1)],
            phased: false,
        };
        d.records
            .push(basic_record(24, 500 + i, b"CTT", b"C", hemi));
    }
    let uid = d.records.first().unwrap().allele_uid;
    d.ref_blocks
        .push(ref_block(1, 5000, 5050, CallabilityBand::Band3HighPass));
    d.ref_blocks
        .push(ref_block(1, 5050, 5100, CallabilityBand::Band1Low));
    d.spanning_deletions.push(span(1, 2000, 2010, uid));
    d.witnesses.push(witness(1, 3000, uid));
    d
}

fn cryptor() -> ChaCha20EnvelopeCryptor {
    let c = ChaCha20EnvelopeCryptor::new();
    c.keyring()
        .import_kek(expected(CapsuleMode::LosslessClinical).subject, KEK)
        .unwrap();
    c
}

#[test]
fn lossless_capsules_of_every_version_decode_exactly() {
    let want = expected(CapsuleMode::LosslessClinical).canonicalized();
    let c = cryptor();
    for (name, bytes) in [
        ("v1", golden!("group_v1_lossless")),
        ("v1 raw", golden!("group_v1_lossless_raw")),
        ("v1 encrypted", golden!("group_v1_lossless_encrypted")),
        ("v2", golden!("group_v2_lossless")),
        ("v2 raw", golden!("group_v2_lossless_raw")),
        ("v2 encrypted", golden!("group_v2_lossless_encrypted")),
        (
            "v2 encrypted, header bound",
            golden!("group_v2_lossless_header_bound"),
        ),
    ] {
        let reader = WarpCapsuleReader::open(bytes, Some(&c)).expect(name);
        assert_eq!(reader.read_all().expect(name), want, "{name}");
    }
}

#[test]
fn quantized_capsules_of_every_version_decode_exactly() {
    let source = expected(CapsuleMode::QuantizedBiobank).canonicalized();
    let c = cryptor();
    for (name, bytes) in [
        ("v1", golden!("group_v1_quantized")),
        ("v1 raw", golden!("group_v1_quantized_raw")),
        ("v1 encrypted", golden!("group_v1_quantized_encrypted")),
        ("v2", golden!("group_v2_quantized")),
        ("v2 raw", golden!("group_v2_quantized_raw")),
        ("v2 encrypted", golden!("group_v2_quantized_encrypted")),
    ] {
        let reader = WarpCapsuleReader::open(bytes, Some(&c)).expect(name);
        assert!(!reader.keeps_phase_sets(), "{name}");
        let mut calls = reader.read_quantized_contig(ContigId(1)).expect(name);
        calls.extend(reader.read_quantized_contig(ContigId(24)).expect(name));
        let want: Vec<_> = source
            .records
            .iter()
            .map(QuantizedCall::from_record)
            .collect();
        assert_eq!(calls, want, "{name}");
        let got = reader.read_all().expect(name);
        assert_eq!(got.spanning_deletions, source.spanning_deletions, "{name}");
        assert_eq!(got.witnesses, source.witnesses, "{name}");
        let spans = |d: &WarpCapsuleData| -> Vec<_> {
            d.ref_blocks
                .iter()
                .map(|b| (b.contig, b.start_0based, b.end_0based_excl, b.band))
                .collect()
        };
        assert_eq!(spans(&got), spans(&source), "{name}");
    }
}

#[test]
fn header_store_and_keyring_v1_decode() {
    let store = HeaderTemplateStore::wire_decode(golden!("header_store_v1")).unwrap();
    assert_eq!((store.len(), store.registrations()), (1, 1));

    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("k");
    std::fs::write(&path, golden!("keyring_v1")).unwrap();
    let ring = FileEnvelopeKeyring::open(&path).unwrap();
    assert!(ring.is_shredded(GlobalSubjectId(7)));
    ring.with_kek(GlobalSubjectId(0x1_0042), |kek| {
        assert_eq!(kek, &KEK);
        Ok(())
    })
    .unwrap();
}

/// Both files are about 300 bytes; they reference one long ALT from thousands of records and
/// used to decode into 80 MB and 700 MB.
#[test]
fn table_reference_bombs_are_rejected() {
    let is_limit_error = |err: Option<CoreError>| matches!(&err, Some(CoreError::Codec(m)) if m.contains("decode memory limit"));
    let big = WarpCapsuleReader::open(golden!("bomb_700mb"), None).unwrap();
    assert!(is_limit_error(big.read_contig(ContigId(1)).err()));
    let small = WarpCapsuleReader::open(golden!("bomb_80mb"), None).unwrap();
    assert!(is_limit_error(small.read_all().err()));
    // A trusted old capsule stays readable through the explicit override.
    let options = CapsuleOpenOptions {
        max_decoded_group_bytes: Some(200 << 20),
        ..CapsuleOpenOptions::default()
    };
    let reader = WarpCapsuleReader::open_with(golden!("bomb_80mb"), None, options).unwrap();
    assert_eq!(reader.read_contig(ContigId(1)).unwrap().records.len(), 2000);
}
