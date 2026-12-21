//! Integration tests: `WARPENC1` AEAD AAD section binding, `FileEnvelopeKeyring`, and Zstd bounds.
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

use common::{basic_record, empty_capsule, ref_block, rich_record};
use warptile_capsule::format::WARP_FOOTER_LEN;
use warptile_capsule::{
    CapsuleMode, ChaCha20EnvelopeCryptor, FileEnvelopeKeyring, WarpCapsuleData, WarpCapsuleReader,
    WarpCapsuleWriter,
};
use warptile_core::{
    ByteLen, CallabilityBand, CallsetId, ContigId, CoreError, EnvelopeCryptor, GenotypeCall,
    GlobalSubjectId,
};

fn security_fixture() -> WarpCapsuleData {
    let mut data = empty_capsule(CapsuleMode::LosslessClinical);
    data.records = vec![
        basic_record(
            1,
            10_000,
            b"C",
            b"T",
            GenotypeCall::diploid(Some(0), Some(1), false),
        ),
        rich_record(1, 20_000, 7),
        basic_record(2, 500, b"A", b"G", GenotypeCall::haploid(Some(1))),
    ];
    data.ref_blocks = vec![ref_block(1, 0, 9_999, CallabilityBand::Band3HighPass)];
    data
}

fn reseal_footer_crc(bytes: &mut [u8]) {
    let body_end = bytes.len() - WARP_FOOTER_LEN;
    let crc = crc32fast::hash(&bytes[..body_end]).to_le_bytes();
    bytes[body_end + 20..body_end + 24].copy_from_slice(&crc);
}

#[test]
fn aad_rejects_cross_section_and_cross_callset_splicing_and_hides_chry() {
    // Include chrY (`ContigId(24)`) with a distinctive record count pattern and verify neither
    // `ContigDirectoryEntry` bytes nor contig counts appear in cleartext.
    let mut first_cap = empty_capsule(CapsuleMode::LosslessClinical);
    first_cap.callset_id = CallsetId(101);
    for pos in 0..7_u32 {
        first_cap.records.push(basic_record(
            24,
            1_000 + pos * 10,
            b"A",
            b"G",
            GenotypeCall::haploid(Some(1)),
        ));
    }
    let mut second_cap = first_cap.clone();
    second_cap.callset_id = CallsetId(202);

    let cryptor = ChaCha20EnvelopeCryptor::new();
    cryptor
        .keyring()
        .provision_subject(first_cap.subject)
        .unwrap();
    let first_bytes = WarpCapsuleWriter::write(&first_cap, Some(&cryptor)).unwrap();
    let second_bytes = WarpCapsuleWriter::write(&second_cap, Some(&cryptor)).unwrap();

    // `ContigId(24)` + `record_count = 7` (`18 00 07 00 00 00`) must not appear in cleartext.
    let cleartext_dir_prefix = [24_u8, 0, 7, 0, 0, 0];
    assert!(
        !first_bytes
            .windows(cleartext_dir_prefix.len())
            .any(|w| w == cleartext_dir_prefix)
    );

    // 1) Cross-callset splice: replace first_cap's encrypted directory with second_cap's
    // (same subject & KEK, different CallsetId) and fix footer length + CRC32.
    let first_reader = WarpCapsuleReader::open(&first_bytes, Some(&cryptor)).unwrap();
    let second_reader = WarpCapsuleReader::open(&second_bytes, Some(&cryptor)).unwrap();
    let first_dir_off = usize::try_from(first_reader.footer().directory_offset.0).unwrap();
    let second_dir_off = usize::try_from(second_reader.footer().directory_offset.0).unwrap();
    let second_dir_len = usize::try_from(second_reader.footer().directory_len.0).unwrap();
    let second_dir_slice = &second_bytes[second_dir_off..second_dir_off + second_dir_len];

    let mut cross_callset = Vec::from(&first_bytes[..first_dir_off]);
    cross_callset.extend_from_slice(second_dir_slice);
    let mut patched_footer = *first_reader.footer();
    patched_footer.directory_len = ByteLen(u32::try_from(second_dir_len).unwrap());
    patched_footer.payload_crc32 = crc32fast::hash(&cross_callset);
    cross_callset.extend_from_slice(&patched_footer.encode());
    assert!(matches!(
        WarpCapsuleReader::open(&cross_callset, Some(&cryptor)),
        Err(CoreError::DecryptionFailed(_))
    ));

    // 2) Cross-section splice within the same callset: splice first_cap's encrypted chrY contig
    // envelope into first_cap's directory slot (section_id 24 vs DIRECTORY_SECTION_ID).
    let chry_entry = first_reader.directory()[0];
    let sec_off = usize::try_from(chry_entry.offset.0).unwrap();
    let sec_len = usize::try_from(chry_entry.stored_len.0).unwrap();
    let mut cross_section = Vec::from(&first_bytes[..first_dir_off]);
    cross_section.extend_from_slice(&first_bytes[sec_off..sec_off + sec_len]);
    let mut footer_sec = *first_reader.footer();
    footer_sec.directory_len = chry_entry.stored_len;
    footer_sec.payload_crc32 = crc32fast::hash(&cross_section);
    cross_section.extend_from_slice(&footer_sec.encode());
    assert!(matches!(
        WarpCapsuleReader::open(&cross_section, Some(&cryptor)),
        Err(CoreError::DecryptionFailed(_))
    ));
}

#[test]
fn file_envelope_keyring_persists_permissions_and_reload_after_shred() {
    let dir = tempfile::tempdir().unwrap();
    let keyring_path = dir.path().join("nested").join("subjects.wkey");
    let retained_subj = GlobalSubjectId(1001);
    let shredded_subj = GlobalSubjectId(1002);
    let imported_kek = [0x7E_u8; 32];

    let mut retained_cap = security_fixture();
    retained_cap.subject = retained_subj;
    let mut shredded_cap = security_fixture();
    shredded_cap.subject = shredded_subj;
    shredded_cap.callset_id = CallsetId(0xDEAD_BEEF);

    let (retained_bytes, shredded_bytes) = {
        let keyring = FileEnvelopeKeyring::open(&keyring_path).unwrap();
        assert_eq!(keyring.path(), keyring_path.as_path());
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let mode = std::fs::metadata(&keyring_path)
                .unwrap()
                .permissions()
                .mode()
                & 0o777;
            assert_eq!(mode, 0o600);
        }
        // `retained_subj` auto-provisions through `&dyn EnvelopeCryptor`; `shredded_subj` imports an explicit KEK.
        keyring.import_kek(shredded_subj, imported_kek).unwrap();
        let rb = WarpCapsuleWriter::write(&retained_cap, Some(&keyring)).unwrap();
        let sb = WarpCapsuleWriter::write(&shredded_cap, Some(&keyring)).unwrap();
        assert!(keyring.has_active_kek(retained_subj));
        assert!(keyring.has_active_kek(shredded_subj));
        let disk_before = std::fs::read(&keyring_path).unwrap();
        assert!(disk_before.windows(32).any(|w| w == imported_kek));
        (rb, sb)
    };

    // Reload from disk in a fresh instance, verify decrypt, then shred `shredded_subj`.
    {
        let reloaded = FileEnvelopeKeyring::open(&keyring_path).unwrap();
        assert_eq!(
            WarpCapsuleReader::open(&retained_bytes, Some(&reloaded))
                .unwrap()
                .read_all()
                .unwrap(),
            retained_cap.canonicalized()
        );
        assert_eq!(
            WarpCapsuleReader::open(&shredded_bytes, Some(&reloaded))
                .unwrap()
                .read_all()
                .unwrap(),
            shredded_cap.canonicalized()
        );
        reloaded.shred_subject(shredded_subj).unwrap();
        let disk_after = std::fs::read(&keyring_path).unwrap();
        assert!(
            !disk_after.windows(32).any(|w| w == imported_kek),
            "shredded KEK bytes must be eliminated from disk keyring"
        );
    }

    // Second reload after shred: tombstone persists permanently while `retained_subj` remains readable.
    let after_shred = FileEnvelopeKeyring::open(&keyring_path).unwrap();
    assert!(after_shred.is_shredded(shredded_subj));
    assert!(!after_shred.has_active_kek(shredded_subj));
    assert!(format!("{after_shred:?}").contains("shredded_subjects: 1"));
    assert!(matches!(
        WarpCapsuleReader::open(&shredded_bytes, Some(&after_shred)),
        Err(CoreError::CryptoShredded(s)) if s == shredded_subj
    ));
    assert!(matches!(
        after_shred.provision_subject(shredded_subj),
        Err(CoreError::CryptoShredded(s)) if s == shredded_subj
    ));
    assert!(matches!(
        after_shred.import_kek(shredded_subj, imported_kek),
        Err(CoreError::CryptoShredded(s)) if s == shredded_subj
    ));
    assert_eq!(
        WarpCapsuleReader::open(&retained_bytes, Some(&after_shred))
            .unwrap()
            .read_all()
            .unwrap(),
        retained_cap.canonicalized()
    );
}

#[test]
fn forged_zstd_raw_len_bomb_is_rejected_without_oom() {
    let data = security_fixture();
    let base = WarpCapsuleWriter::write(&data, None).unwrap();
    let reader = WarpCapsuleReader::open(&base, None).unwrap();
    let dir_off = usize::try_from(reader.footer().directory_offset.0).unwrap();
    // Directory: 20B MetadataSection + 4B count + entry[0] (raw_len is at entry + 30..34).
    let raw_len_pos = dir_off + 20 + 4 + 30;

    for forged_raw_len in [u32::MAX, 128 * 1024 * 1024] {
        let mut forged = base.clone();
        forged[raw_len_pos..raw_len_pos + 4].copy_from_slice(&forged_raw_len.to_le_bytes());
        reseal_footer_crc(&mut forged);
        let forged_reader = WarpCapsuleReader::open(&forged, None).unwrap();
        assert!(matches!(
            forged_reader.read_contig(ContigId(1)),
            Err(CoreError::Codec(_))
        ));
    }
}
