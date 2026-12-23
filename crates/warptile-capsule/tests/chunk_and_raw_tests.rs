//! Integration and property tests for `MODE_FLAG_RAW_SECTIONS` and native multi-chunk stitching.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::missing_panics_doc,
    clippy::assert_is_empty
)]

mod common;

use std::collections::BTreeMap;

use common::{basic_record, empty_capsule, ref_block, rich_record, span, witness};
use proptest::prelude::*;
use warptile_capsule::format::{
    MODE_FLAG_ENCRYPTED, MODE_FLAG_RAW_SECTIONS, WARP_FOOTER_LEN, WARP_HEADER_LEN,
};
use warptile_capsule::{
    CapsuleDiffer, CapsuleHeader, CapsuleMode, ChaCha20EnvelopeCryptor, ContigDirectoryEntry,
    GRAPH_CONTIG, MAX_CHUNK_ORD, SealedContigChunk, WarpCapsuleData, WarpCapsuleReader,
    WarpCapsuleWriter, contig_chunk_section_id,
};
use warptile_core::{
    AllelePayload, AlleleUid, CallabilityBand, ContigId, CoreError, GenotypeCall, LocusAnchor,
    OrientedNodeStep, PartitionKind,
};

fn reseal_footer_crc(bytes: &mut [u8]) {
    let body_end = bytes.len() - WARP_FOOTER_LEN;
    let crc = crc32fast::hash(&bytes[..body_end]).to_le_bytes();
    bytes[body_end + 20..body_end + 24].copy_from_slice(&crc);
}

fn make_graph_record(node_start: u64) -> warptile_core::CapsuleVariantRecord {
    let mut rec = basic_record(
        0,
        0,
        b"A",
        b"C",
        GenotypeCall::diploid(Some(0), Some(1), true),
    );
    rec.anchor = LocusAnchor::GraphSnarl {
        start_node_id: node_start,
        start_orient_rev: false,
        end_node_id: node_start + 10,
        end_orient_rev: true,
    };
    rec.payload = AllelePayload::GraphWalk {
        steps: vec![OrientedNodeStep {
            node_id: node_start + 1,
            reverse: false,
        }],
    };
    rec.allele_uid = AlleleUid::compute(common::coord(), &rec.anchor, &rec.payload);
    rec
}

fn make_batch(mode: CapsuleMode, batch_idx: u32) -> WarpCapsuleData {
    let mut data = empty_capsule(mode);
    let base = batch_idx * 10_000;
    let snv1 = basic_record(
        1,
        base + 100,
        b"C",
        b"T",
        GenotypeCall::diploid(Some(0), Some(1), false),
    );
    let del1 = basic_record(
        1,
        base + 500,
        b"ACGTT",
        b"A",
        GenotypeCall::diploid(Some(1), Some(1), true),
    );
    let rich2 = rich_record(2, base + 200, batch_idx + 1);
    let graph = make_graph_record(u64::from(batch_idx) * 100 + 1);
    data.records = vec![snv1.clone(), del1.clone(), rich2, graph];
    data.ref_blocks = vec![
        ref_block(1, base, base + 99, CallabilityBand::Band3HighPass),
        ref_block(2, base, base + 150, CallabilityBand::Band1Low),
    ];
    data.spanning_deletions = vec![span(1, base + 501, base + 505, del1.allele_uid)];
    data.witnesses = vec![
        witness(1, base + 300, snv1.allele_uid),
        witness(3, base + 50, snv1.allele_uid),
    ];
    data
}

const ZSTD_MAGIC: [u8; 4] = [0x28, 0xB5, 0x2F, 0xFD];

fn merge_batches(mode: CapsuleMode, batches: &[WarpCapsuleData]) -> WarpCapsuleData {
    let mut merged = empty_capsule(mode);
    for b in batches {
        merged.records.extend(b.records.iter().cloned());
        merged.ref_blocks.extend(b.ref_blocks.iter().copied());
        merged
            .spanning_deletions
            .extend(b.spanning_deletions.iter().copied());
        merged.witnesses.extend(b.witnesses.iter().copied());
    }
    merged
}

#[test]
fn raw_sections_round_trip_skips_zstd_and_matches_standard() {
    for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
        let mut data = merge_batches(mode, &[make_batch(mode, 0), make_batch(mode, 1)]);
        data.partition = PartitionKind::SomaticDisjoint;

        let std_bytes = WarpCapsuleWriter::write(&data, None).unwrap();
        let raw_bytes = WarpCapsuleWriter::write_raw_sections(&data).unwrap();

        let std_reader = WarpCapsuleReader::open(&std_bytes, None).unwrap();
        let raw_reader = WarpCapsuleReader::open(&raw_bytes, None).unwrap();

        assert!(!std_reader.header().is_raw_sections());
        assert!(raw_reader.header().is_raw_sections());
        assert!(!raw_reader.header().is_encrypted());
        assert_eq!(
            raw_reader.header().mode_flags & MODE_FLAG_RAW_SECTIONS,
            MODE_FLAG_RAW_SECTIONS
        );
        assert_eq!(raw_reader.contigs(), std_reader.contigs());
        assert_eq!(
            raw_reader.read_all().unwrap(),
            std_reader.read_all().unwrap()
        );
        for contig in raw_reader.contigs() {
            assert_eq!(
                raw_reader.read_contig(contig).unwrap(),
                std_reader.read_contig(contig).unwrap()
            );
            assert_eq!(
                raw_reader.read_quantized_contig(contig).unwrap(),
                std_reader.read_quantized_contig(contig).unwrap()
            );
        }
        assert!(
            CapsuleDiffer::diff_readers(&std_reader, &raw_reader)
                .unwrap()
                .is_empty()
        );

        // Verify stored section payloads are uncompressed (raw_len == stored_len and no Zstd magic).
        for entry in raw_reader.directory() {
            assert_eq!(entry.stored_len, entry.raw_len);
            let off = usize::try_from(entry.offset.0).unwrap();
            let len = usize::try_from(entry.stored_len.0).unwrap();
            let stored = &raw_bytes[off..off + len];
            assert_ne!(&stored[..4], &ZSTD_MAGIC);
            assert_eq!(&stored[..8], &data.callset_id.0.to_le_bytes());
        }
    }

    // Empty capsule also round-trips cleanly with raw sections.
    let empty = empty_capsule(CapsuleMode::LosslessClinical);
    let raw_empty = WarpCapsuleWriter::write_raw_sections(&empty).unwrap();
    let reader = WarpCapsuleReader::open(&raw_empty, None).unwrap();
    assert!(reader.header().is_raw_sections());
    assert!(reader.contigs().is_empty());
    assert_eq!(reader.read_all().unwrap(), empty);
}

#[test]
fn rejects_raw_sections_combined_with_encryption_and_tampered_raw_len() {
    let data = make_batch(CapsuleMode::LosslessClinical, 0);
    let cryptor = ChaCha20EnvelopeCryptor::new();
    cryptor.keyring().provision_subject(data.subject).unwrap();

    // Writer APIs reject raw_sections=true with a cryptor.
    let mut next_ord = BTreeMap::new();
    assert!(matches!(
        WarpCapsuleWriter::seal_chunks_from_data(&data, Some(&cryptor), true, &mut next_ord),
        Err(CoreError::Codec(_))
    ));
    assert!(next_ord.is_empty());
    assert!(matches!(
        WarpCapsuleWriter::stitch_chunks(&data, Vec::new(), Some(&cryptor), true),
        Err(CoreError::Codec(_))
    ));

    // CapsuleHeader::decode and WarpCapsuleReader::open reject MODE_FLAG_RAW_SECTIONS | MODE_FLAG_ENCRYPTED.
    let mut raw_bytes = WarpCapsuleWriter::write_raw_sections(&data).unwrap();
    let mut bad_flags = raw_bytes.clone();
    // Header layout: 8B magic | 8B callset | 8B subject | 2B epoch | 1B modality | 1B mode_flags (byte 27).
    bad_flags[27] |= MODE_FLAG_ENCRYPTED;
    assert!(matches!(
        CapsuleHeader::decode(&bad_flags[..WARP_HEADER_LEN]),
        Err(CoreError::Codec(_))
    ));
    reseal_footer_crc(&mut bad_flags);
    assert!(matches!(
        WarpCapsuleReader::open(&bad_flags, Some(&cryptor)),
        Err(CoreError::Codec(_))
    ));

    // Forged raw_len mismatch in a raw-section capsule is rejected.
    let reader = WarpCapsuleReader::open(&raw_bytes, None).unwrap();
    let dir_off = usize::try_from(reader.footer().directory_offset.0).unwrap();
    let raw_len_pos = dir_off + 20 + 4 + 30;
    let forged_len = (reader.directory()[0].raw_len.0 + 4).to_le_bytes();
    raw_bytes[raw_len_pos..raw_len_pos + 4].copy_from_slice(&forged_len);
    reseal_footer_crc(&mut raw_bytes);
    let forged_reader = WarpCapsuleReader::open(&raw_bytes, None).unwrap();
    assert!(matches!(
        forged_reader.read_contig(ContigId(1)),
        Err(CoreError::Codec(_))
    ));
}

type ChunkBytesMap = BTreeMap<(ContigId, u16), Vec<u8>>;

fn stitch_batches(
    mode: CapsuleMode,
    batches: &[WarpCapsuleData],
    crypt_opt: Option<&dyn warptile_core::EnvelopeCryptor>,
    raw_sections: bool,
    reverse_input: bool,
) -> (Vec<u8>, ChunkBytesMap) {
    let mut next_ord = BTreeMap::new();
    let mut all_chunks: Vec<SealedContigChunk> = Vec::new();
    for batch in batches {
        all_chunks.extend(
            WarpCapsuleWriter::seal_chunks_from_data(batch, crypt_opt, raw_sections, &mut next_ord)
                .unwrap(),
        );
    }
    if reverse_input {
        all_chunks.reverse();
    }
    let expected_stored: ChunkBytesMap = all_chunks
        .iter()
        .map(|c| ((c.contig, c.chunk_ord), c.stored.clone()))
        .collect();
    let template = empty_capsule(mode);
    let bytes =
        WarpCapsuleWriter::stitch_chunks(&template, all_chunks, crypt_opt, raw_sections).unwrap();
    (bytes, expected_stored)
}

fn assert_multi_chunk_mode_equivalence(
    mode: CapsuleMode,
    crypt_opt: Option<&dyn warptile_core::EnvelopeCryptor>,
    raw_sections: bool,
) {
    let batches = [
        make_batch(mode, 0),
        make_batch(mode, 1),
        make_batch(mode, 2),
    ];
    let merged = merge_batches(mode, &batches);
    let single_bytes = if raw_sections {
        WarpCapsuleWriter::write_raw_sections(&merged).unwrap()
    } else {
        WarpCapsuleWriter::write(&merged, crypt_opt).unwrap()
    };
    let (stitched_bytes, expected_stored) =
        stitch_batches(mode, &batches, crypt_opt, raw_sections, true);

    let single_reader = WarpCapsuleReader::open(&single_bytes, crypt_opt).unwrap();
    let multi_reader = WarpCapsuleReader::open(&stitched_bytes, crypt_opt).unwrap();

    assert_eq!(multi_reader.header().is_encrypted(), crypt_opt.is_some());
    assert_eq!(multi_reader.header().is_raw_sections(), raw_sections);
    assert_eq!(multi_reader.contigs(), single_reader.contigs());
    assert_eq!(multi_reader.list_contigs(), single_reader.list_contigs());
    assert_eq!(
        multi_reader.contigs(),
        vec![ContigId(1), ContigId(2), ContigId(3), GRAPH_CONTIG]
    );
    assert_eq!(multi_reader.directory().len(), 12);

    // Verify zero recompression/re-encryption: stored bytes appear verbatim at each entry offset.
    let mut ord_by_contig: BTreeMap<ContigId, u16> = BTreeMap::new();
    for entry in multi_reader.directory() {
        let ord = ord_by_contig.entry(entry.contig).or_insert(0);
        let off = usize::try_from(entry.offset.0).unwrap();
        let len = usize::try_from(entry.stored_len.0).unwrap();
        assert_eq!(
            &stitched_bytes[off..off + len],
            expected_stored[&(entry.contig, *ord)].as_slice()
        );
        *ord += 1;
    }

    // Seekable single-contig read only decodes that contig's 3 chunks.
    assert_eq!(multi_reader.groups_decoded(), 0);
    let c2 = multi_reader.read_contig(ContigId(2)).unwrap();
    assert_eq!(multi_reader.groups_decoded(), 3);
    assert_eq!(c2, single_reader.read_contig(ContigId(2)).unwrap());
    assert!(
        multi_reader
            .read_contig(ContigId(99))
            .unwrap()
            .records
            .is_empty()
    );

    for contig in multi_reader.contigs() {
        assert_eq!(
            multi_reader.read_contig(contig).unwrap(),
            single_reader.read_contig(contig).unwrap()
        );
        assert_eq!(
            multi_reader.read_quantized_contig(contig).unwrap(),
            single_reader.read_quantized_contig(contig).unwrap()
        );
    }
    assert_eq!(
        multi_reader.read_all().unwrap(),
        single_reader.read_all().unwrap()
    );
    assert!(
        CapsuleDiffer::diff_readers(&single_reader, &multi_reader)
            .unwrap()
            .is_empty()
    );

    // Diff against a second version matches single-chunk diffing identically.
    let v2_batches = [make_batch(mode, 0), make_batch(mode, 3)];
    let v2_merged = merge_batches(mode, &v2_batches);
    let (v2_stitched, _) = stitch_batches(mode, &v2_batches, crypt_opt, raw_sections, false);
    let v2_single = if raw_sections {
        WarpCapsuleWriter::write_raw_sections(&v2_merged).unwrap()
    } else {
        WarpCapsuleWriter::write(&v2_merged, crypt_opt).unwrap()
    };
    let v2_multi_reader = WarpCapsuleReader::open(&v2_stitched, crypt_opt).unwrap();
    let v2_single_reader = WarpCapsuleReader::open(&v2_single, crypt_opt).unwrap();
    assert_eq!(
        CapsuleDiffer::diff_readers(&multi_reader, &v2_multi_reader).unwrap(),
        CapsuleDiffer::diff_readers(&single_reader, &v2_single_reader).unwrap()
    );
}

#[test]
fn multi_chunk_stitching_matches_single_chunk_across_all_modes() {
    let cryptor = ChaCha20EnvelopeCryptor::new();
    let subject = empty_capsule(CapsuleMode::LosslessClinical).subject;
    cryptor.keyring().provision_subject(subject).unwrap();

    let configs: [(CapsuleMode, bool, bool); 6] = [
        (CapsuleMode::LosslessClinical, false, false),
        (CapsuleMode::QuantizedBiobank, false, false),
        (CapsuleMode::LosslessClinical, true, false),
        (CapsuleMode::QuantizedBiobank, true, false),
        (CapsuleMode::LosslessClinical, false, true),
        (CapsuleMode::QuantizedBiobank, false, true),
    ];

    for (mode, encrypted, raw_sections) in configs {
        let crypt_opt: Option<&dyn warptile_core::EnvelopeCryptor> =
            if encrypted { Some(&cryptor) } else { None };
        assert_multi_chunk_mode_equivalence(mode, crypt_opt, raw_sections);
    }
}

#[test]
fn encrypted_chunk_order_and_payload_tampering_fail_verification() {
    let cryptor = ChaCha20EnvelopeCryptor::new();
    let template = empty_capsule(CapsuleMode::LosslessClinical);
    cryptor
        .keyring()
        .provision_subject(template.subject)
        .unwrap();
    let b0 = make_batch(CapsuleMode::LosslessClinical, 0);
    let b1 = make_batch(CapsuleMode::LosslessClinical, 1);

    let mut next_ord = BTreeMap::new();
    let mut chunks =
        WarpCapsuleWriter::seal_chunks_from_data(&b0, Some(&cryptor), false, &mut next_ord)
            .unwrap();
    chunks.extend(
        WarpCapsuleWriter::seal_chunks_from_data(&b1, Some(&cryptor), false, &mut next_ord)
            .unwrap(),
    );

    // 1) Swapping chunk_ord fails AEAD (section AAD mismatch).
    let mut swapped = chunks.clone();
    for c in &mut swapped {
        if c.contig == ContigId(1) {
            c.chunk_ord ^= 1;
        }
    }
    let bad_order_enc =
        WarpCapsuleWriter::stitch_chunks(&template, swapped, Some(&cryptor), false).unwrap();
    let reader = WarpCapsuleReader::open(&bad_order_enc, Some(&cryptor)).unwrap();
    assert!(matches!(
        reader.read_contig(ContigId(1)),
        Err(CoreError::DecryptionFailed(_))
    ));

    // 2) Mutating chunk payload fails CRC32; re-computing CRC32 still fails AEAD.
    let mut bad_payload = chunks;
    let target = bad_payload
        .iter_mut()
        .find(|c| c.contig == ContigId(1) && c.chunk_ord == 1)
        .unwrap();
    let mid = target.stored.len() / 2;
    target.stored[mid] ^= 0xFF;
    let crc_bad =
        WarpCapsuleWriter::stitch_chunks(&template, bad_payload.clone(), Some(&cryptor), false)
            .unwrap();
    assert!(matches!(
        WarpCapsuleReader::open(&crc_bad, Some(&cryptor))
            .unwrap()
            .read_contig(ContigId(1)),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    let target_rehashed = bad_payload
        .iter_mut()
        .find(|c| c.contig == ContigId(1) && c.chunk_ord == 1)
        .unwrap();
    target_rehashed.crc32 = crc32fast::hash(&target_rehashed.stored);
    let aead_bad =
        WarpCapsuleWriter::stitch_chunks(&template, bad_payload, Some(&cryptor), false).unwrap();
    assert!(matches!(
        WarpCapsuleReader::open(&aead_bad, Some(&cryptor))
            .unwrap()
            .read_contig(ContigId(1)),
        Err(CoreError::DecryptionFailed(_))
    ));
}

#[test]
fn unencrypted_chunk_order_and_ordinal_validation_reject_tampering() {
    let template = empty_capsule(CapsuleMode::LosslessClinical);
    let b0 = make_batch(CapsuleMode::LosslessClinical, 0);
    let b1 = make_batch(CapsuleMode::LosslessClinical, 1);

    // 1) Unencrypted (Zstd and raw_sections): swapping chunk order fails section binding check.
    for raw_sections in [false, true] {
        let mut ord = BTreeMap::new();
        let mut unenc =
            WarpCapsuleWriter::seal_chunks_from_data(&b0, None, raw_sections, &mut ord).unwrap();
        unenc.extend(
            WarpCapsuleWriter::seal_chunks_from_data(&b1, None, raw_sections, &mut ord).unwrap(),
        );
        for c in &mut unenc {
            if c.contig == ContigId(2) {
                c.chunk_ord ^= 1;
            }
        }
        let stitched =
            WarpCapsuleWriter::stitch_chunks(&template, unenc, None, raw_sections).unwrap();
        let r = WarpCapsuleReader::open(&stitched, None).unwrap();
        assert!(matches!(
            r.read_contig(ContigId(2)),
            Err(CoreError::Codec(_))
        ));
    }

    // 2) Non-contiguous or overflowing chunk ordinals are rejected up front.
    let mut ord = BTreeMap::new();
    let valid_chunks =
        WarpCapsuleWriter::seal_chunks_from_data(&b0, None, false, &mut ord).unwrap();
    let mut missing_zero = valid_chunks.clone();
    missing_zero[0].chunk_ord = 1;
    assert!(matches!(
        WarpCapsuleWriter::stitch_chunks(&template, missing_zero, None, false),
        Err(CoreError::Codec(_))
    ));
    let mut duplicate = vec![valid_chunks[0].clone(), valid_chunks[0].clone()];
    duplicate[1].chunk_ord = 0;
    assert!(matches!(
        WarpCapsuleWriter::stitch_chunks(&template, duplicate, None, false),
        Err(CoreError::Codec(_))
    ));
    let mut gap = vec![valid_chunks[0].clone(), valid_chunks[0].clone()];
    gap[1].chunk_ord = 2;
    assert!(matches!(
        WarpCapsuleWriter::stitch_chunks(&template, gap, None, false),
        Err(CoreError::Codec(_))
    ));
    let mut max_ord_map = BTreeMap::new();
    max_ord_map.insert(ContigId(1), MAX_CHUNK_ORD + 1);
    assert!(matches!(
        WarpCapsuleWriter::seal_chunks_from_data(&b0, None, false, &mut max_ord_map),
        Err(CoreError::IntegerOverflow { .. })
    ));
    assert!(contig_chunk_section_id(ContigId(1), MAX_CHUNK_ORD + 1).is_err());

    // 3) Directory entry ordering check still rejects decreasing ContigId.
    let mut decreasing = WarpCapsuleWriter::write(&b0, None).unwrap();
    let base_reader = WarpCapsuleReader::open(&decreasing, None).unwrap();
    let dir_off = usize::try_from(base_reader.footer().directory_offset.0).unwrap();
    let entry0_off = dir_off + 20 + 4;
    let entry1_off = entry0_off + 38;
    let e0: Vec<u8> = decreasing[entry0_off..entry1_off].to_vec();
    let e1: Vec<u8> = decreasing[entry1_off..entry1_off + 38].to_vec();
    let _: ContigDirectoryEntry = base_reader.directory()[0];
    decreasing[entry0_off..entry1_off].copy_from_slice(&e1);
    decreasing[entry1_off..entry1_off + 38].copy_from_slice(&e0);
    reseal_footer_crc(&mut decreasing);
    assert!(matches!(
        WarpCapsuleReader::open(&decreasing, None),
        Err(CoreError::Codec(_))
    ));
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn prop_multi_chunk_stitching_equivalent_to_single_chunk(
        mode_idx in 0_u8..4,
        batch_specs in prop::collection::vec(
            prop::collection::vec((1_u16..=4, 1_u32..50_000, any::<bool>()), 0..6),
            1..=5,
        ),
    ) {
        let (mode, encrypted, raw_sections) = match mode_idx {
            0 => (CapsuleMode::LosslessClinical, false, false),
            1 => (CapsuleMode::QuantizedBiobank, false, false),
            2 => (CapsuleMode::LosslessClinical, true, false),
            _ => (CapsuleMode::LosslessClinical, false, true),
        };
        let cryptor = ChaCha20EnvelopeCryptor::new();
        let template = empty_capsule(mode);
        if encrypted {
            cryptor.keyring().provision_subject(template.subject).unwrap();
        }
        let crypt_opt: Option<&dyn warptile_core::EnvelopeCryptor> =
            if encrypted { Some(&cryptor) } else { None };

        let mut batches = Vec::with_capacity(batch_specs.len());
        for (b_idx, items) in batch_specs.iter().enumerate() {
            let mut batch = empty_capsule(mode);
            for (i_idx, &(contig, pos, is_del)) in items.iter().enumerate() {
                let offset = u32::try_from(b_idx * 100_000 + i_idx * 100).unwrap();
                let p = pos + offset;
                let rec = if contig == 4 {
                    make_graph_record(u64::from(p))
                } else if is_del {
                    basic_record(
                        contig,
                        p,
                        b"ACGTT",
                        b"A",
                        GenotypeCall::diploid(Some(1), Some(1), true),
                    )
                } else {
                    basic_record(
                        contig,
                        p,
                        b"C",
                        b"T",
                        GenotypeCall::diploid(Some(0), Some(1), false),
                    )
                };
                if contig != 4 {
                    batch.ref_blocks.push(ref_block(
                        contig,
                        p.saturating_sub(10),
                        p,
                        CallabilityBand::Band3HighPass,
                    ));
                    if is_del {
                        batch
                            .spanning_deletions
                            .push(span(contig, p + 1, p + 5, rec.allele_uid));
                    } else {
                        batch.witnesses.push(witness(contig, p, rec.allele_uid));
                    }
                }
                batch.records.push(rec);
            }
            batches.push(batch);
        }

        let merged = merge_batches(mode, &batches);
        let single_bytes = if raw_sections {
            WarpCapsuleWriter::write_raw_sections(&merged).unwrap()
        } else {
            WarpCapsuleWriter::write(&merged, crypt_opt).unwrap()
        };

        let mut next_ord = BTreeMap::new();
        let mut chunks = Vec::new();
        for batch in &batches {
            chunks.extend(
                WarpCapsuleWriter::seal_chunks_from_data(batch, crypt_opt, raw_sections, &mut next_ord)
                    .unwrap(),
            );
        }
        let stitched_bytes =
            WarpCapsuleWriter::stitch_chunks(&template, chunks, crypt_opt, raw_sections).unwrap();

        let single_reader = WarpCapsuleReader::open(&single_bytes, crypt_opt).unwrap();
        let multi_reader = WarpCapsuleReader::open(&stitched_bytes, crypt_opt).unwrap();

        prop_assert_eq!(multi_reader.contigs(), single_reader.contigs());
        prop_assert_eq!(multi_reader.read_all().unwrap(), single_reader.read_all().unwrap());
        for contig in single_reader.contigs() {
            prop_assert_eq!(
                multi_reader.read_contig(contig).unwrap(),
                single_reader.read_contig(contig).unwrap()
            );
            prop_assert_eq!(
                multi_reader.read_quantized_contig(contig).unwrap(),
                single_reader.read_quantized_contig(contig).unwrap()
            );
        }
        prop_assert!(
            CapsuleDiffer::diff_readers(&single_reader, &multi_reader)
                .unwrap()
                .is_empty()
        );
    }
}
