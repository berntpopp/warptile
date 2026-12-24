//! Header authentication, encryption-downgrade, and decode-limit tests.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod common;

use common::{basic_record, empty_capsule, ref_block};
use warptile_capsule::format::{WARP_FOOTER_LEN, WARP_HEADER_LEN};
use warptile_capsule::{
    CapsuleMode, CapsuleOpenOptions, ChaCha20EnvelopeCryptor, MODE_FLAG_ENCRYPTED,
    MODE_FLAG_HEADER_BOUND, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter,
};
use warptile_core::{CallabilityBand, CoreError, GenotypeCall};

const FLAGS_AT: usize = 27;

fn sample() -> WarpCapsuleData {
    let mut d = empty_capsule(CapsuleMode::LosslessClinical);
    let gt = GenotypeCall::diploid(Some(0), Some(1), false);
    d.records.push(basic_record(1, 100, b"A", b"G", gt));
    d
}

fn encrypted(data: &WarpCapsuleData) -> (ChaCha20EnvelopeCryptor, Vec<u8>) {
    let c = ChaCha20EnvelopeCryptor::new();
    c.keyring().provision_subject(data.subject).unwrap();
    let bytes = WarpCapsuleWriter::write(data, Some(&c)).unwrap();
    (c, bytes)
}

/// Recomputes the footer CRC, which an attacker can always do.
fn fix_crc(bytes: &mut [u8]) {
    let body = bytes.len() - WARP_FOOTER_LEN;
    let crc = crc32fast::hash(&bytes[..body]).to_le_bytes();
    bytes[body + 20..body + 24].copy_from_slice(&crc);
}

#[test]
fn every_header_byte_of_an_encrypted_capsule_is_authenticated() {
    let data = sample();
    let (c, bytes) = encrypted(&data);
    assert_eq!(
        bytes[FLAGS_AT] & (MODE_FLAG_ENCRYPTED | MODE_FLAG_HEADER_BOUND),
        MODE_FLAG_ENCRYPTED | MODE_FLAG_HEADER_BOUND
    );
    assert_eq!(
        WarpCapsuleReader::open(&bytes, Some(&c))
            .unwrap()
            .read_all()
            .unwrap(),
        data
    );
    for at in 0..WARP_HEADER_LEN {
        for bit in 0..8 {
            let mut forged = bytes.clone();
            forged[at] ^= 1 << bit;
            fix_crc(&mut forged);
            assert!(
                WarpCapsuleReader::open(&forged, Some(&c)).is_err(),
                "byte {at} bit {bit}"
            );
        }
    }
}

#[test]
fn footer_totals_must_match_the_directory() {
    let (c, bytes) = encrypted(&sample());
    let footer = bytes.len() - WARP_FOOTER_LEN;
    for at in [footer + 12, footer + 16] {
        let mut forged = bytes.clone();
        forged[at] ^= 1;
        assert!(WarpCapsuleReader::open(&forged, Some(&c)).is_err());
    }
}

#[test]
fn require_encrypted_rejects_plaintext_replacement() {
    let data = sample();
    let (c, sealed) = encrypted(&data);
    let plain = WarpCapsuleWriter::write(&data, None).unwrap();
    let strict = CapsuleOpenOptions {
        require_encrypted: true,
        ..CapsuleOpenOptions::default()
    };
    assert!(WarpCapsuleReader::open_with(&sealed, Some(&c), strict).is_ok());
    assert!(matches!(
        WarpCapsuleReader::open_with(&plain, Some(&c), strict),
        Err(CoreError::DecryptionFailed(_))
    ));
    assert!(WarpCapsuleReader::open(&plain, Some(&c)).is_ok());
}

#[test]
fn header_binding_without_encryption_is_invalid() {
    let mut plain = WarpCapsuleWriter::write(&sample(), None).unwrap();
    plain[FLAGS_AT] |= MODE_FLAG_HEADER_BOUND;
    fix_crc(&mut plain);
    assert!(WarpCapsuleReader::open(&plain, None).is_err());
}

/// Content that would exceed the decode limit in one chunk is split, in order, by the writer.
#[test]
fn writer_splits_groups_so_the_default_reader_accepts_them() {
    for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
        let mut d = empty_capsule(mode);
        let alt = vec![b'A'; 5_000];
        for i in 0..300_u32 {
            let gt = GenotypeCall::diploid(Some(0), Some(1), false);
            d.records.push(basic_record(1, 100 + i, b"A", &alt, gt));
        }
        for i in 0..5_u32 {
            let band = CallabilityBand::Band3HighPass;
            d.ref_blocks
                .push(ref_block(1, 5_000 + i * 10, 5_005 + i * 10, band));
        }
        let bytes = WarpCapsuleWriter::write(&d, None).unwrap();
        let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
        assert!(reader.directory().len() > 1);
        let got = reader.read_all().unwrap();
        assert_eq!(got.records.len(), d.records.len());
        assert!(
            got.records
                .iter()
                .zip(&d.records)
                .all(|(a, b)| a.anchor == b.anchor && a.payload == b.payload && a.gt == b.gt)
        );
        let starts = |x: &WarpCapsuleData| -> Vec<u32> {
            x.ref_blocks.iter().map(|b| b.start_0based).collect()
        };
        assert_eq!(starts(&got), starts(&d));
    }
}
