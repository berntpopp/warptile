//! Unit tests for `HeldCapsules` memory bounding, encrypted ephemeral spills, and AAD checks.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;
use warptile_capsule::WARPENC_MAGIC;

fn zvecs(n: usize) -> Vec<Zeroizing<Vec<u8>>> {
    (0..n).map(|_| Zeroizing::new(Vec::new())).collect()
}

fn part(n: u8, ord: u16) -> SealedContigChunk {
    SealedContigChunk {
        contig: ContigId(3),
        chunk_ord: ord,
        record_count: 1,
        ref_block_count: 2,
        spanning_count: 3,
        witness_count: 4,
        raw_len: 5,
        crc32: 0xdead_beef,
        stored: vec![n; 1_000 + usize::from(n)],
    }
}

fn read_moves_from(held: &mut HeldCapsules, first: usize) -> Vec<Zeroizing<Vec<u8>>> {
    let mut out = zvecs(held.parts.len() - first);
    let file = held.file.as_mut().unwrap();
    let crypt = held.spill_cryptor.as_ref();
    for (idx, frames) in held.moves.iter().enumerate() {
        read_move(
            file,
            frames.get(first / GROUP..),
            idx,
            first / GROUP,
            crypt,
            &mut out,
        )
        .unwrap();
    }
    out
}

#[test]
fn parts_come_back_from_memory_and_file_in_order() {
    let dir = tempfile::tempdir().unwrap();
    for (samples, first) in [(5_usize, 0_usize), (150, 64), (150, 128)] {
        let mut held = HeldCapsules::new(samples, Some(dir.path().to_owned()), 1, true);
        let has = |n: usize, ord: u16| n + 1 < samples || ord == 1;
        let number = |n: usize| u8::try_from(n).unwrap();
        for ord in 0..3_u16 {
            for (n, parts) in held.parts_mut().iter_mut().enumerate() {
                if has(n, ord) {
                    parts.add(&part(number(n), ord)).unwrap();
                }
            }
            if ord < 2 {
                held.bound_memory().unwrap();
            }
        }
        assert_eq!(held.moves.len(), 2);
        let mut bytes = read_moves_from(&mut held, first);
        for (n, dst) in (first..).zip(&mut bytes) {
            held.parts[n].drain_into(dst);
            let expected: Vec<_> = (0..3)
                .filter(|o| has(n, *o))
                .map(|o| part(number(n), o))
                .collect();
            assert_eq!(read_parts(dst).unwrap(), expected);
            assert!(read_parts(&dst[..dst.len() - 1]).is_err());
        }
        let raw = pack_group(&mut held.parts[..3], None, 0, 0).unwrap();
        let raw = zstd::bulk::decompress(&raw.1, raw.0).unwrap();
        assert_eq!(unpack_group(&raw, &mut zvecs(3), false), Some(()));
        assert_eq!(
            unpack_group(&raw[..raw.len() - 1], &mut zvecs(3), false),
            None
        );
        assert_eq!(unpack_group(&raw, &mut zvecs(2), false), None);
    }
    assert_eq!(std::fs::read_dir(dir.path()).unwrap().count(), 0);
}

#[test]
fn encrypted_spill_hides_plaintext_compresses_before_encrypt_and_detects_tampering() {
    let dir = tempfile::tempdir().unwrap();
    let sentinel = b"SECRET_PATIENT_GENOTYPE_MARKER_ACGTACGT_0123456789";
    let payload = sentinel.repeat(64);
    let mut held = HeldCapsules::new(4, Some(dir.path().to_owned()), 1, false);
    for ord in 0..3_u16 {
        let chunk = SealedContigChunk {
            stored: payload.clone(),
            raw_len: u32::try_from(payload.len()).unwrap(),
            ..part(0, ord)
        };
        for parts in held.parts_mut() {
            parts.add_raw_for_encrypted(&chunk).unwrap();
        }
        held.bound_memory().unwrap();
    }
    assert!(held.spill_cryptor.is_some() && held.moves.len() == 3);
    let total_raw: usize = held.moves.iter().flatten().map(|f| f.raw_len).sum();
    let total_stored = usize::try_from(held.spill_bytes()).unwrap();
    assert!(
        total_stored * 10 < total_raw,
        "got {total_stored}/{total_raw}"
    );

    let mut on_disk = Vec::new();
    let file = held.file.as_mut().unwrap();
    file.seek(SeekFrom::Start(0)).unwrap();
    file.read_to_end(&mut on_disk).unwrap();
    assert_eq!(on_disk.len(), total_stored);
    for frame in held.moves.iter().flatten() {
        assert!(frame.encrypted);
        let slice = &on_disk[usize::try_from(frame.at).unwrap()..][..frame.len];
        assert!(slice.starts_with(&WARPENC_MAGIC));
        assert!(!slice.windows(sentinel.len()).any(|w| w == sentinel));
    }

    for sample_bytes in &read_moves_from(&mut held, 0) {
        let chunks = read_parts(sample_bytes).unwrap();
        assert_eq!(chunks.len(), 3);
        assert!(chunks.iter().all(|c| c.stored == payload));
    }

    // Missing key, wrong move_idx AAD, and 1-byte ciphertext tamper must fail closed.
    let (file, crypt, m0) = (
        held.file.as_mut().unwrap(),
        held.spill_cryptor.as_ref(),
        &held.moves[0],
    );
    let mut out = zvecs(4);
    assert!(matches!(
        read_move(file, Some(m0), 0, 0, None, &mut out),
        Err(CoreError::DecryptionFailed(_))
    ));
    assert!(matches!(
        read_move(file, Some(m0), 1, 0, crypt, &mut out),
        Err(CoreError::DecryptionFailed(_))
    ));
    let pos = m0[0].at + u64::try_from(m0[0].len - 1).unwrap();
    let mut b = [0_u8; 1];
    file.seek(SeekFrom::Start(pos)).unwrap();
    file.read_exact(&mut b).unwrap();
    b[0] ^= 0x01;
    file.seek(SeekFrom::Start(pos)).unwrap();
    file.write_all(&b).unwrap();
    assert!(matches!(
        read_move(file, Some(m0), 0, 0, crypt, &mut out),
        Err(CoreError::DecryptionFailed(_))
    ));
}

#[test]
fn encrypted_spill_multi_group_offsets_roundtrip_and_reject_group_swap() {
    let dir = tempfile::tempdir().unwrap();
    let samples = 150_usize;
    let mut held = HeldCapsules::new(samples, Some(dir.path().to_owned()), 1, false);
    for ord in 0..2_u16 {
        for (n, parts) in held.parts_mut().iter_mut().enumerate() {
            parts
                .add_raw_for_encrypted(&part(u8::try_from(n).unwrap(), ord))
                .unwrap();
        }
        held.bound_memory().unwrap();
    }
    assert_eq!(held.moves[0].len(), samples.div_ceil(GROUP));
    for first in [0_usize, GROUP, GROUP * 2] {
        for (n, sample_bytes) in (first..).zip(&read_moves_from(&mut held, first)) {
            let tag = u8::try_from(n).unwrap();
            assert_eq!(
                read_parts(sample_bytes).unwrap(),
                [part(tag, 0), part(tag, 1)]
            );
        }
    }
    let mut swapped = held.moves[0].clone();
    swapped.swap(0, 1);
    let err = read_move(
        held.file.as_mut().unwrap(),
        Some(&swapped),
        0,
        0,
        held.spill_cryptor.as_ref(),
        &mut zvecs(samples),
    );
    assert!(matches!(err, Err(CoreError::DecryptionFailed(_))));
}
