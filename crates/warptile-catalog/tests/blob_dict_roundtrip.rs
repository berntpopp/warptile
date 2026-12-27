//! Integration tests for `.blob` Pack v2 shared Zstd dictionaries, encryption bypass,
//! backward-compatible v1 decoding, and CRC32 corruption detection.

use std::sync::Arc;

use object_store::memory::InMemory;
use warptile_capsule::{
    CallsetProvenanceDiff, CapsuleMode, ChaCha20EnvelopeCryptor, WarpCapsuleData,
    WarpCapsuleReader, WarpCapsuleWriter, seal_envelope,
};
use warptile_catalog::blob_pack::{
    BLOB_DATA_START, BLOB_DICT_HEADER_LEN, MAGIC_BLOB_PACK_V2, is_already_zstd_warp_capsule,
    is_encrypted_warp_capsule,
};
use warptile_catalog::{BlobPackBuilder, BlobPackManager, BlobPackReader};
use warptile_core::wire::MAGIC_BLOB_PACK_V1;
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, BlobPackId, CallabilityBand, CallsetId,
    CapsuleVariantRecord, ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId,
    LocusAnchor, ModalitySlot, PackSlot, PartitionKind, PhaseInfo, ReferenceBlockInterval,
};

fn build_realistic_warp_capsule(
    idx: u64,
    cryptor: Option<&ChaCha20EnvelopeCryptor>,
    raw_sections: bool,
) -> Result<Vec<u8>, CoreError> {
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let callset_id = CallsetId(10_000 + idx);
    let subject = GlobalSubjectId(1_000 + idx);
    let mut data = WarpCapsuleData::new(
        callset_id,
        subject,
        ModalitySlot::SrsWgs,
        CapsuleMode::QuantizedBiobank,
    );
    data.header_template_sha256 = [0xA5_u8; 32];
    data.provenance = CallsetProvenanceDiff {
        sample_name: format!("SAMPLE_COHORT_{idx:05}"),
        caller_metadata: vec![
            (
                "source".to_owned(),
                "warptile-dict-roundtrip-suite".to_owned(),
            ),
            ("sample_index".to_owned(), idx.to_string()),
        ],
        ..CallsetProvenanceDiff::default()
    };

    for contig_idx in 1_u16..=6_u16 {
        let contig = ContigId(contig_idx);
        for var_i in 0_u32..4_u32 {
            let pos = 1_000_000_u32
                .saturating_add(u32::from(contig_idx).saturating_mul(10_000))
                .saturating_add(var_i.saturating_mul(250));
            let alt_byte = if (idx + u64::from(var_i)).is_multiple_of(2) {
                b'G'
            } else {
                b'T'
            };
            let anchor = LocusAnchor::Linear {
                contig,
                pos_0based: pos,
                ref_len: 1,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: vec![b'A'],
                alt_bases: vec![alt_byte],
            };
            let allele_uid = AlleleUid::compute(coord, &anchor, &payload);
            data.records.push(CapsuleVariantRecord {
                allele_uid,
                anchor,
                payload,
                flags: AlleleFlags::IS_SNV,
                partition: PartitionKind::GermlineDiploid,
                gt: GenotypeCall::diploid(Some(0), Some(1), false),
                phase: PhaseInfo::default(),
                filter: vec!["PASS".to_owned()],
                gq: 95,
                dp: 34,
                alt_depth: Some(17),
                somatic_vaf: None,
                heteroplasmy: None,
                local_alleles: None,
                source_alt_index: 1,
                record_id: Some(format!("rs_{contig_idx}_{var_i}")),
                qual: Some(120.0),
                m5mc: None,
                m5hmc: None,
                ploidy_override: None,
                missing: warptile_core::MissingQuality::empty(),
                ext_tags: Vec::new(),
            });
        }
        data.ref_blocks.push(ReferenceBlockInterval {
            contig,
            start_0based: 900_000,
            end_0based_excl: 1_200_000,
            band: CallabilityBand::Band3HighPass,
            min_dp: 25,
            min_gq: 40,
            attrs: warptile_core::RefBlockAttrs::default(),
        });
    }

    if raw_sections {
        WarpCapsuleWriter::write_raw_sections(&data)
    } else {
        let dyn_cryptor = cryptor.map(|c| c as &dyn warptile_core::EnvelopeCryptor);
        WarpCapsuleWriter::write(&data, dyn_cryptor)
    }
}

#[tokio::test]
async fn dict_pack_64_realistic_warp_capsules_roundtrip_and_savings() -> Result<(), CoreError> {
    let mut capsules: Vec<(CallsetId, Vec<u8>)> = Vec::with_capacity(64);
    for i in 0_u64..64_u64 {
        let bytes = build_realistic_warp_capsule(i, None, true)?;
        assert!(!is_encrypted_warp_capsule(&bytes));
        assert!(!is_already_zstd_warp_capsule(&bytes));
        capsules.push((CallsetId(10_000 + i), bytes));
    }

    let mut v1_builder = BlobPackBuilder::new(BlobPackId(1));
    let mut v2_builder = BlobPackBuilder::new(BlobPackId(1));
    for (cid, bytes) in &capsules {
        v1_builder.append_capsule(*cid, bytes)?;
        v2_builder.append_capsule(*cid, bytes)?;
    }
    let v1_pack = v1_builder.finish("packs/v1.blob".to_owned())?;
    let v2_pack = v2_builder.seal_with_dict("packs/v2.blob".to_owned())?;

    assert!(v1_pack.bytes.starts_with(&MAGIC_BLOB_PACK_V1));
    assert!(v2_pack.bytes.starts_with(&MAGIC_BLOB_PACK_V2));
    assert!(
        v2_pack.bytes.len() < v1_pack.bytes.len() * 95 / 100,
        "expected measurable dict savings: v2={} vs v1={}",
        v2_pack.bytes.len(),
        v1_pack.bytes.len()
    );

    let reader = BlobPackReader::open(&v2_pack.bytes)?;
    assert!(reader.is_dict_compressed());
    assert!(reader.dict_bytes().is_some_and(|d| !d.is_empty()));
    assert!(reader.read_slot(PackSlot(0)).is_err());

    // Verify random single-capsule reads and full 64-slot byte-for-byte identity.
    for slot_idx in [63_u8, 0, 31, 17, 42] {
        let Some((cid, expected)) = capsules.get(usize::from(slot_idx)) else {
            return Err(CoreError::NotFound("capsule index".to_owned()));
        };
        let got = reader.read_capsule(PackSlot(slot_idx))?;
        assert_eq!(&got, expected);
        let parsed = WarpCapsuleReader::open(&got, None)?;
        assert_eq!(parsed.header().callset_id, *cid);
    }
    for (idx, (_, expected)) in capsules.iter().enumerate() {
        let slot = PackSlot(u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "slot idx",
        })?);
        assert_eq!(&reader.read_capsule(slot)?, expected);
    }

    // Verify BlobPackManager::append_capsules_batch automatically packs with dict and reads back
    // via both cached and uncached single-capsule paths plus pack ID rebinding.
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
    let mut mgr = BlobPackManager::new(Arc::clone(&store), "dict_test");
    let (locs, sealed) = mgr.append_capsules_batch(capsules.clone()).await?;
    assert_eq!(locs.len(), 64);
    assert_eq!(sealed.len(), 1);
    let Some(first_desc) = sealed.first() else {
        return Err(CoreError::NotFound("sealed pack descriptor".to_owned()));
    };
    assert!(
        first_desc.byte_len < u64::try_from(v1_pack.bytes.len()).unwrap_or(u64::MAX),
        "manager batch pack should be dictionary-compressed"
    );

    for (idx, (_, expected)) in capsules.iter().enumerate() {
        let Some(&loc) = locs.get(idx) else {
            return Err(CoreError::NotFound("location".to_owned()));
        };
        let cached = mgr.read_capsule(loc).await?;
        assert_eq!(cached.as_ref(), expected.as_slice());
        if idx % 16 == 0 {
            let uncached = mgr.read_capsule_uncached(loc.pack, loc.slot).await?;
            assert_eq!(uncached.as_ref(), expected.as_slice());
        }
    }

    let rebound = mgr.rebind_pack_id(first_desc, BlobPackId(9)).await?;
    assert_eq!(rebound.pack_id, BlobPackId(9));
    mgr.register_descriptor(rebound);
    let rebound_cap = mgr
        .read_capsule(warptile_catalog::CapsuleLocation {
            pack: BlobPackId(9),
            slot: PackSlot(13),
        })
        .await?;
    let Some((_, expected13)) = capsules.get(13) else {
        return Err(CoreError::NotFound("capsule 13".to_owned()));
    };
    assert_eq!(rebound_cap.as_ref(), expected13.as_slice());
    Ok(())
}

#[tokio::test]
async fn already_zstd_warp_capsules_auto_bypass_dict_to_v1() -> Result<(), CoreError> {
    let mut zstd_capsules: Vec<(CallsetId, Vec<u8>)> = Vec::with_capacity(64);
    let mut raw_capsules: Vec<(CallsetId, Vec<u8>)> = Vec::with_capacity(64);
    for i in 0_u64..64_u64 {
        let zstd_bytes = build_realistic_warp_capsule(500 + i, None, false)?;
        let raw_bytes = build_realistic_warp_capsule(500 + i, None, true)?;
        assert!(is_already_zstd_warp_capsule(&zstd_bytes));
        assert!(!is_encrypted_warp_capsule(&zstd_bytes));
        assert!(!is_already_zstd_warp_capsule(&raw_bytes));
        zstd_capsules.push((CallsetId(10_500 + i), zstd_bytes));
        raw_capsules.push((CallsetId(10_500 + i), raw_bytes));
    }

    // Already-Zstd .warp capsules get no dictionary and emit .blob v1.
    let mut zstd_builder = BlobPackBuilder::new(BlobPackId(10));
    for (cid, bytes) in &zstd_capsules {
        zstd_builder.append_capsule(*cid, bytes)?;
    }
    let zstd_sealed = zstd_builder.seal_with_dict("packs/zstd_bypass.blob".to_owned())?;
    assert!(zstd_sealed.bytes.starts_with(&MAGIC_BLOB_PACK_V1));
    let zstd_reader = BlobPackReader::open(&zstd_sealed.bytes)?;
    assert!(!zstd_reader.is_dict_compressed());
    for (idx, (_, expected)) in zstd_capsules.iter().enumerate() {
        let slot = PackSlot(u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "slot idx",
        })?);
        assert_eq!(zstd_reader.read_slot(slot)?, expected.as_slice());
    }

    // MODE_FLAG_RAW_SECTIONS capsules pack into .blob v2 with real compression savings.
    let mut raw_builder = BlobPackBuilder::new(BlobPackId(11));
    for (cid, bytes) in &raw_capsules {
        raw_builder.append_capsule(*cid, bytes)?;
    }
    let raw_v2 = raw_builder.seal_with_dict("packs/raw_dict.blob".to_owned())?;
    assert!(raw_v2.bytes.starts_with(&MAGIC_BLOB_PACK_V2));
    assert!(
        raw_v2.bytes.len() < zstd_sealed.bytes.len(),
        "shared dict over raw-section capsules ({}) should beat individually Zstd-compressed pack ({})",
        raw_v2.bytes.len(),
        zstd_sealed.bytes.len()
    );
    let raw_reader = BlobPackReader::open(&raw_v2.bytes)?;
    assert!(raw_reader.is_dict_compressed());
    for (idx, (cid, expected)) in raw_capsules.iter().enumerate() {
        let slot = PackSlot(u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "slot idx",
        })?);
        let got = raw_reader.read_capsule(slot)?;
        assert_eq!(&got, expected);
        let parsed = WarpCapsuleReader::open(&got, None)?;
        assert_eq!(parsed.header().callset_id, *cid);
    }
    Ok(())
}

#[tokio::test]
async fn encrypted_capsules_and_warpenc1_auto_bypass_dict_to_v1() -> Result<(), CoreError> {
    let cryptor = ChaCha20EnvelopeCryptor::new();

    // Case 1: 16 encrypted .warp capsules (MODE_FLAG_ENCRYPTED set).
    let mut enc_warp_capsules = Vec::with_capacity(16);
    let mut b1 = BlobPackBuilder::new(BlobPackId(2));
    for i in 0_u64..16_u64 {
        cryptor
            .keyring()
            .provision_subject(GlobalSubjectId(1_000 + 100 + i))?;
        let bytes = build_realistic_warp_capsule(100 + i, Some(&cryptor), false)?;
        assert!(is_encrypted_warp_capsule(&bytes));
        b1.append_capsule(CallsetId(20_000 + i), &bytes)?;
        enc_warp_capsules.push((CallsetId(20_000 + i), bytes));
    }
    let sealed_enc = b1.seal_with_dict("packs/enc_warp.blob".to_owned())?;
    assert!(sealed_enc.bytes.starts_with(&MAGIC_BLOB_PACK_V1));
    let reader_enc = BlobPackReader::open(&sealed_enc.bytes)?;
    assert!(!reader_enc.is_dict_compressed());
    for (idx, (_, expected)) in enc_warp_capsules.iter().enumerate() {
        let slot = PackSlot(u8::try_from(idx).map_err(|_| CoreError::IntegerOverflow {
            context: "slot idx",
        })?);
        assert_eq!(reader_enc.read_slot(slot)?, expected.as_slice());
        assert_eq!(&reader_enc.read_capsule(slot)?, expected);
    }

    // Case 2: 64 raw WARPENC1 envelopes through BlobPackManager::append_capsules_batch.
    let kek = [0x42_u8; 32];
    let mut raw_envelopes = Vec::with_capacity(64);
    for i in 0_u64..64_u64 {
        let plain = vec![b'A'; 1024];
        let env = seal_envelope(&kek, GlobalSubjectId(i), &plain)?;
        assert!(is_encrypted_warp_capsule(&env));
        raw_envelopes.push((CallsetId(30_000 + i), env));
    }
    let store: Arc<dyn object_store::ObjectStore> = Arc::new(InMemory::new());
    let mut mgr = BlobPackManager::new(Arc::clone(&store), "enc_bypass");
    let (locs, sealed) = mgr.append_capsules_batch(raw_envelopes.clone()).await?;
    assert_eq!(sealed.len(), 1);
    let Some(desc) = sealed.first() else {
        return Err(CoreError::NotFound("sealed pack".to_owned()));
    };
    let Some(slot0) = desc.slots.first() else {
        return Err(CoreError::NotFound("slot 0".to_owned()));
    };
    assert_eq!(
        slot0.offset.0,
        u64::try_from(BLOB_DATA_START).unwrap_or(u64::MAX),
        "WARPENC1 pack must stay v1 with slot 0 directly at BLOB_DATA_START"
    );
    for (idx, (_, expected)) in raw_envelopes.iter().enumerate() {
        let Some(&loc) = locs.get(idx) else {
            return Err(CoreError::NotFound("loc".to_owned()));
        };
        let got = mgr.read_capsule(loc).await?;
        assert_eq!(got.as_ref(), expected.as_slice());
    }
    Ok(())
}

#[test]
fn v1_backward_compat_small_batch_fallback_and_v2_crc32_corruption() -> Result<(), CoreError> {
    // Small batch (< 8 capsules) gracefully emits v1.
    let mut small = BlobPackBuilder::new(BlobPackId(3));
    for i in 0_u64..4_u64 {
        let cap = build_realistic_warp_capsule(200 + i, None, true)?;
        small.append_capsule(CallsetId(40_000 + i), &cap)?;
    }
    let small_sealed = small.seal_with_dict("packs/small.blob".to_owned())?;
    assert!(small_sealed.bytes.starts_with(&MAGIC_BLOB_PACK_V1));
    let small_reader = BlobPackReader::open(&small_sealed.bytes)?;
    assert!(!small_reader.is_dict_compressed());
    assert_eq!(
        small_reader.read_slot(PackSlot(0))?,
        small_reader.read_capsule(PackSlot(0))?.as_slice()
    );

    // Build a v2 dict pack and test CRC32 corruption detection on dict, slot payload, and table.
    let mut builder = BlobPackBuilder::new(BlobPackId(4));
    let mut cap0 = Vec::new();
    for i in 0_u64..16_u64 {
        let cap = build_realistic_warp_capsule(300 + i, None, true)?;
        if i == 0 {
            cap0.clone_from(&cap);
        }
        builder.append_capsule(CallsetId(50_000 + i), &cap)?;
    }
    let sealed = builder.seal_with_dict("packs/crc.blob".to_owned())?;
    assert!(sealed.bytes.starts_with(&MAGIC_BLOB_PACK_V2));

    // Corrupt a dictionary byte -> open() fails with ChecksumMismatch.
    let mut bad_dict = sealed.bytes.clone();
    let dict_byte_idx = BLOB_DATA_START + BLOB_DICT_HEADER_LEN;
    if let Some(b) = bad_dict.get_mut(dict_byte_idx) {
        *b ^= 0x80;
    }
    assert!(matches!(
        BlobPackReader::open(&bad_dict),
        Err(CoreError::ChecksumMismatch { .. })
    ));

    // Corrupt the last byte (inside last slot payload) -> read_capsule() fails with ChecksumMismatch.
    let mut bad_slot = sealed.bytes.clone();
    if let Some(last) = bad_slot.last_mut() {
        *last ^= 0x01;
    }
    let bad_slot_reader = BlobPackReader::open(&bad_slot)?;
    assert!(matches!(
        bad_slot_reader.read_capsule(PackSlot(15)),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    // Uncorrupted slot 0 still decodes cleanly.
    assert_eq!(bad_slot_reader.read_capsule(PackSlot(0))?, cap0);

    // Corrupt a slot-table byte -> open() fails with ChecksumMismatch.
    let mut bad_table = sealed.bytes;
    if let Some(b) = bad_table.get_mut(32) {
        *b ^= 0x40;
    }
    assert!(matches!(
        BlobPackReader::open(&bad_table),
        Err(CoreError::ChecksumMismatch { .. })
    ));
    Ok(())
}

/// Large packs use excerpts of their own capsules as dictionary: they stay readable, become smaller,
/// and nothing of a capsule is left when the pack is written again without it.
#[test]
fn large_packs_use_excerpts_of_their_own_capsules() -> Result<(), CoreError> {
    // Lines that differ in their numbers; the first capsule has a word that no other has.
    let capsule = |i: u64| -> Vec<u8> {
        let word = if i == 0 { "OnlyInTheFirst" } else { "common" };
        let lines = (0_u64..2_000).map(|n| {
            let value = (n * 7_919 + i * 104_729) % 9_973;
            format!("{word} chr1 {} {value}\n", 1_000_000 + n * 37)
        });
        lines.collect::<String>().into_bytes()
    };
    let capsules: Vec<Vec<u8>> = (0..40).map(capsule).collect();
    let raw: usize = capsules.iter().map(Vec::len).sum();
    assert!(raw > 1024 * 1024);
    let seal = |first: u64| {
        let mut builder = BlobPackBuilder::new(BlobPackId(5));
        for (id, bytes) in (0_u64..).zip(&capsules).filter(|(id, _)| *id >= first) {
            builder.append_capsule(CallsetId(id), bytes)?;
        }
        builder.seal_with_dict("packs/large.blob".to_owned())
    };
    let names_first = |bytes: &[u8]| bytes.windows(14).any(|w| w == b"OnlyInTheFirst");
    for first in [0_u64, 1] {
        let sealed = seal(first)?;
        assert!(sealed.bytes.starts_with(&MAGIC_BLOB_PACK_V2));
        assert!(sealed.bytes.len() < raw / 2, "{}", sealed.bytes.len());
        assert_eq!(names_first(&sealed.bytes), first == 0);
        let reader = BlobPackReader::open(&sealed.bytes)?;
        for (slot, id) in (0_u8..).zip(first..40) {
            let expected = usize::try_from(id).ok().and_then(|id| capsules.get(id));
            assert_eq!(Some(&reader.read_capsule(PackSlot(slot))?), expected);
        }
    }
    Ok(())
}

/// Erased capsules stay in the pack as empty slots. Wherever they are, the others are still compressed.
#[test]
fn erased_capsules_do_not_cost_a_pack_its_dictionary() -> Result<(), CoreError> {
    let text = |i: u64| -> Vec<u8> {
        let lines = (0..500).map(|n| format!("chr1 {} {}\n", n * 37, (n * 7_919 + i) % 997));
        lines.collect::<String>().into_bytes()
    };
    for erased in [
        vec![0],
        vec![10],
        vec![0, 10],
        (0..15).collect::<Vec<u64>>(),
    ] {
        let mut builder = BlobPackBuilder::new(BlobPackId(6));
        let mut raw = 0;
        for id in 0..20 {
            let capsule = if erased.contains(&id) {
                Vec::new()
            } else {
                text(id)
            };
            raw += capsule.len();
            builder.append_capsule(CallsetId(id), &capsule)?;
        }
        let sealed = builder.seal_with_dict("packs/erased.blob".to_owned())?;
        assert!(sealed.bytes.starts_with(&MAGIC_BLOB_PACK_V2), "{erased:?}");
        assert!(sealed.bytes.len() < raw, "{erased:?}");
        let reader = BlobPackReader::open(&sealed.bytes)?;
        assert_eq!(reader.read_capsule(PackSlot(19))?, text(19));
    }
    Ok(())
}

/// A person with very many calls or long insertions has a capsule of more than 256 MiB.
#[test]
fn capsules_of_any_length_can_be_read_again() -> Result<(), CoreError> {
    let long = vec![7_u8; 257 * 1024 * 1024];
    let mut builder = BlobPackBuilder::new(BlobPackId(7));
    builder.append_capsule(CallsetId(0), &long)?;
    for id in 1..8 {
        builder.append_capsule(CallsetId(id), b"short")?;
    }
    let sealed = builder.seal_with_dict("packs/long.blob".to_owned())?;
    assert!(sealed.bytes.starts_with(&MAGIC_BLOB_PACK_V2));
    let reader = BlobPackReader::open(&sealed.bytes)?;
    assert!(reader.read_capsule(PackSlot(0))? == long);
    assert_eq!(reader.read_capsule(PackSlot(7))?, b"short");
    Ok(())
}
