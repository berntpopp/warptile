//! Tests for `WarpCapsuleWriter::join_raw_chunks` verifying single-pass compression & encryption,
//! zero decryption during assembly, single-chunk fast path, `MAX_JOINED` boundary renumbering,
//! and lossless/quantized roundtrip parity.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod common;

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicUsize, Ordering};

use common::{basic_record, empty_capsule, ref_block, rich_record, span, witness};
use warptile_capsule::format::WARP_HEADER_LEN;
use warptile_capsule::{
    CapsuleDiffer, CapsuleHeader, CapsuleMode, ChaCha20EnvelopeCryptor, WarpCapsuleData,
    WarpCapsuleReader, WarpCapsuleWriter,
};
use warptile_core::{CallabilityBand, CoreError, EnvelopeCryptor, GenotypeCall, GlobalSubjectId};

struct CountingCryptor {
    inner: ChaCha20EnvelopeCryptor,
    encrypt_calls: AtomicUsize,
    decrypt_calls: AtomicUsize,
    encrypt_bytes: AtomicUsize,
}

impl CountingCryptor {
    fn new(subject: GlobalSubjectId) -> Self {
        let inner = ChaCha20EnvelopeCryptor::new();
        inner.keyring().provision_subject(subject).unwrap();
        Self {
            inner,
            encrypt_calls: AtomicUsize::new(0),
            decrypt_calls: AtomicUsize::new(0),
            encrypt_bytes: AtomicUsize::new(0),
        }
    }

    fn counts(&self) -> (usize, usize) {
        (
            self.encrypt_calls.load(Ordering::Relaxed),
            self.decrypt_calls.load(Ordering::Relaxed),
        )
    }
}

impl EnvelopeCryptor for CountingCryptor {
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.encrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.encrypt_bytes
            .fetch_add(plaintext.len(), Ordering::Relaxed);
        self.inner.encrypt(subject, plaintext)
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.decrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.inner.decrypt(subject, envelope)
    }

    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.encrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.encrypt_bytes
            .fetch_add(plaintext.len(), Ordering::Relaxed);
        self.inner.encrypt_with_aad(subject, plaintext, aad)
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.decrypt_calls.fetch_add(1, Ordering::Relaxed);
        self.inner.decrypt_with_aad(subject, envelope, aad)
    }

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        self.inner.shred_subject(subject)
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.inner.is_shredded(subject)
    }

    fn provision_subjects_batch(&self, subjects: &[GlobalSubjectId]) -> Result<usize, CoreError> {
        self.inner.provision_subjects_batch(subjects)
    }
}

fn build_batch(mode: CapsuleMode, batch_idx: u32, include_chr2: bool) -> WarpCapsuleData {
    let mut data = empty_capsule(mode);
    let base = batch_idx * 65_536;
    let snv = basic_record(
        1,
        base + 100,
        b"A",
        b"G",
        GenotypeCall::diploid(Some(0), Some(1), false),
    );
    let del = basic_record(
        1,
        base + 500,
        b"ACGTT",
        b"A",
        GenotypeCall::diploid(Some(1), Some(1), true),
    );
    data.records.push(snv.clone());
    data.records.push(del.clone());
    if include_chr2 {
        data.records.push(rich_record(2, base + 200, batch_idx + 1));
    }
    data.ref_blocks.push(ref_block(
        1,
        base,
        base + 99,
        CallabilityBand::Band3HighPass,
    ));
    data.spanning_deletions
        .push(span(1, base + 501, base + 505, del.allele_uid));
    data.witnesses.push(witness(1, base + 300, snv.allele_uid));
    data
}

#[test]
fn join_raw_chunks_encrypts_once_with_zero_decryptions_and_exact_roundtrip() {
    for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
        let template = empty_capsule(mode);
        let cryptor = CountingCryptor::new(template.subject);

        // 8 batches on chr1 (merged into 1) + 1 batch on chr2 (single-chunk fast path).
        let mut combined = empty_capsule(mode);
        let mut next_ord = BTreeMap::new();
        let mut raw_chunks = Vec::new();
        for batch_idx in 0..8_u32 {
            let batch = build_batch(mode, batch_idx, batch_idx == 0);
            combined.records.extend(batch.records.iter().cloned());
            combined.ref_blocks.extend(batch.ref_blocks.iter().copied());
            combined
                .spanning_deletions
                .extend(batch.spanning_deletions.iter().copied());
            combined.witnesses.extend(batch.witnesses.iter().copied());
            raw_chunks.extend(
                WarpCapsuleWriter::seal_chunks_from_data(&batch, None, true, &mut next_ord)
                    .unwrap(),
            );
        }
        assert_eq!(raw_chunks.len(), 9);
        assert_eq!(cryptor.counts(), (0, 0));

        let joined_bytes =
            WarpCapsuleWriter::join_raw_chunks(&template, raw_chunks, Some(&cryptor), false)
                .unwrap();

        // Exact theoretical minimum: 2 joined contig chunks (chr1 + chr2) + metadata + directory = 4.
        // Zero decryptions during assembly!
        assert_eq!(cryptor.counts(), (4, 0));

        // Compare against monolithic `WarpCapsuleWriter::write`.
        let mono_cryptor = CountingCryptor::new(template.subject);
        let mono_bytes = WarpCapsuleWriter::write(&combined, Some(&mono_cryptor)).unwrap();

        let rd_joined = WarpCapsuleReader::open(&joined_bytes, Some(&cryptor)).unwrap();
        let rd_mono = WarpCapsuleReader::open(&mono_bytes, Some(&mono_cryptor)).unwrap();
        assert!(rd_joined.header().is_encrypted());
        assert!(!rd_joined.header().is_raw_sections());
        assert_eq!(
            CapsuleHeader::decode(&joined_bytes[..WARP_HEADER_LEN])
                .unwrap()
                .contig_count,
            0
        );
        assert_eq!(rd_joined.directory().len(), 2);
        assert_eq!(rd_joined.read_all().unwrap(), rd_mono.read_all().unwrap());
        for contig in rd_mono.contigs() {
            assert_eq!(
                rd_joined.read_contig(contig).unwrap(),
                rd_mono.read_contig(contig).unwrap()
            );
            assert_eq!(
                rd_joined.read_quantized_contig(contig).unwrap(),
                rd_mono.read_quantized_contig(contig).unwrap()
            );
        }
        assert_eq!(
            CapsuleDiffer::diff_readers(&rd_joined, &rd_mono).unwrap(),
            []
        );

        // Must fail closed without key or with a different key.
        assert!(WarpCapsuleReader::open(&joined_bytes, None).is_err());
        let other = CountingCryptor::new(template.subject);
        assert!(WarpCapsuleReader::open(&joined_bytes, Some(&other)).is_err());
    }
}

#[test]
fn join_raw_chunks_handles_max_joined_renumbering_empty_and_errors() {
    let template = empty_capsule(CapsuleMode::LosslessClinical);
    let cryptor = CountingCryptor::new(template.subject);

    // Invalid combination: raw_sections=true with cryptor=Some must fail immediately.
    assert!(
        WarpCapsuleWriter::join_raw_chunks(&template, Vec::new(), Some(&cryptor), true).is_err()
    );

    // Empty chunks produce a valid encrypted empty capsule.
    let empty_bytes =
        WarpCapsuleWriter::join_raw_chunks(&template, Vec::new(), Some(&cryptor), false).unwrap();
    assert_eq!(cryptor.counts(), (2, 0)); // metadata + directory only
    let rd_empty = WarpCapsuleReader::open(&empty_bytes, Some(&cryptor)).unwrap();
    assert_eq!(rd_empty.contigs(), []);
    assert_eq!(rd_empty.read_all().unwrap().records, []);

    // Pattern (1_000, 1_000, 17_000) on chr1:
    // chunks 0 and 1 merge into ord 0 (2_000 <= 16_384);
    // chunk 2 (> 16_384 combined) stays single and re-seals from ord 2 -> ord 1 via fast path.
    let cryptor2 = CountingCryptor::new(template.subject);
    let mut next_ord = BTreeMap::new();
    let mut raw_chunks = Vec::new();
    let mut expected_records = Vec::new();
    let mut pos = 10_u32;
    for count in [1_000_usize, 1_000, 17_000] {
        let mut batch = empty_capsule(CapsuleMode::LosslessClinical);
        for _ in 0..count {
            let rec = basic_record(
                1,
                pos,
                b"A",
                b"C",
                GenotypeCall::diploid(Some(0), Some(1), false),
            );
            pos += 5;
            expected_records.push(rec.clone());
            batch.records.push(rec);
        }
        raw_chunks.extend(
            WarpCapsuleWriter::seal_chunks_from_data(&batch, None, true, &mut next_ord).unwrap(),
        );
    }
    assert_eq!(raw_chunks.len(), 3);

    // Corrupted payload must fail CRC32 check before sealing.
    let mut bad = raw_chunks.clone();
    bad[2].stored[0] ^= 0xFF;
    assert!(WarpCapsuleWriter::join_raw_chunks(&template, bad, Some(&cryptor2), false).is_err());

    // Non-contiguous / duplicate / missing-zero ordinals must be rejected.
    let missing_zero = vec![raw_chunks[1].clone()];
    assert!(
        WarpCapsuleWriter::join_raw_chunks(&template, missing_zero, Some(&cryptor2), false)
            .is_err()
    );
    let gap = vec![raw_chunks[0].clone(), raw_chunks[2].clone()];
    assert!(WarpCapsuleWriter::join_raw_chunks(&template, gap, Some(&cryptor2), false).is_err());
    let dup = vec![raw_chunks[0].clone(), raw_chunks[0].clone()];
    assert!(WarpCapsuleWriter::join_raw_chunks(&template, dup, Some(&cryptor2), false).is_err());

    // Reverse mismatch: a single unencrypted Zstd chunk must NOT bypass encryption via the
    // verbatim shortcut in `join_chunks(..., Some(cryptor), false)`.
    let mut zstd_ord = BTreeMap::new();
    let single_zstd = WarpCapsuleWriter::seal_chunks_from_data(
        &build_batch(CapsuleMode::LosslessClinical, 0, false),
        None,
        false,
        &mut zstd_ord,
    )
    .unwrap();
    assert_eq!(single_zstd.len(), 1);
    let mismatch = WarpCapsuleWriter::join_chunks(&template, single_zstd, Some(&cryptor2), false);
    assert!(
        matches!(
            mismatch,
            Err(CoreError::DecryptionFailed(_) | CoreError::InvalidMagic { .. })
        ),
        "expected DecryptionFailed or InvalidMagic, got {mismatch:?}"
    );

    let cryptor3 = CountingCryptor::new(template.subject);
    let bytes =
        WarpCapsuleWriter::join_raw_chunks(&template, raw_chunks, Some(&cryptor3), false).unwrap();
    // 2 output contig chunks (ord 0 + ord 1) + metadata + directory = 4 encryptions, 0 decryptions.
    assert_eq!(cryptor3.counts(), (4, 0));
    let rd = WarpCapsuleReader::open(&bytes, Some(&cryptor3)).unwrap();
    assert_eq!(rd.directory().len(), 2);
    assert_eq!(rd.read_all().unwrap().records, expected_records);
}

#[test]
fn join_raw_chunks_supports_unencrypted_compressed_and_raw_outputs() {
    let template = empty_capsule(CapsuleMode::LosslessClinical);
    let mut next_ord = BTreeMap::new();
    let mut raw_chunks = Vec::new();
    let mut combined = empty_capsule(CapsuleMode::LosslessClinical);
    for idx in 0..4_u32 {
        let batch = build_batch(CapsuleMode::LosslessClinical, idx, idx == 0);
        combined.records.extend(batch.records.iter().cloned());
        combined.ref_blocks.extend(batch.ref_blocks.iter().copied());
        combined
            .spanning_deletions
            .extend(batch.spanning_deletions.iter().copied());
        combined.witnesses.extend(batch.witnesses.iter().copied());
        raw_chunks.extend(
            WarpCapsuleWriter::seal_chunks_from_data(&batch, None, true, &mut next_ord).unwrap(),
        );
    }
    let expected =
        WarpCapsuleReader::open(&WarpCapsuleWriter::write(&combined, None).unwrap(), None)
            .unwrap()
            .read_all()
            .unwrap();

    for out_raw in [false, true] {
        let bytes =
            WarpCapsuleWriter::join_raw_chunks(&template, raw_chunks.clone(), None, out_raw)
                .unwrap();
        let rd = WarpCapsuleReader::open(&bytes, None).unwrap();
        assert!(!rd.header().is_encrypted());
        assert_eq!(rd.header().is_raw_sections(), out_raw);
        assert_eq!(rd.directory().len(), 2);
        assert_eq!(rd.read_all().unwrap(), expected);
    }
}
