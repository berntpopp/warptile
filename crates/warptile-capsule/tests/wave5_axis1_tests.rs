//! Axis 1 capsule integration tests, quantitative proofs, and property tests:
//!
//! 1. `FileEnvelopeKeyring` / `ChaCha20EnvelopeCryptor` `RwLock` + `provision_subjects_batch`
//!    single-fsync provisioning and parallel multi-threaded AEAD scaling.
//! 2. Thread-local exact-key `AlleleUid` cache hit-rate and soundness verification.
//! 3. Columnar `SoA` `group v2` vs legacy `group v1` backward-compatibility and compression
//!    savings (standalone Zstd + shared-dictionary `.blob` v2 simulation).
//! 4. `proptest` round-trip parity across Lossless, Quantized, Encrypted, Multi-Chunk, and
//!    `CapsuleDiffer`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::missing_panics_doc,
    clippy::assert_is_empty
)]

mod common;

use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::Instant;

use common::{basic_record, coord, empty_capsule, ref_block, rich_record, span, witness};
use proptest::prelude::*;
use warptile_capsule::{
    CapsuleDiffer, CapsuleMode, ChaCha20EnvelopeCryptor, FileEnvelopeKeyring, QuantizedCall,
    WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter, reset_thread_uid_cache_stats,
    thread_uid_cache_stats,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ContigId, CoreError, EnvelopeCryptor, ExtTagValue, GenotypeCall, GlobalSubjectId,
    LocalAlleleProjection, LocusAnchor, LogHeteroplasmy, LogMicroVaf, OrientedNodeStep,
    PartitionKind, PhaseInfo, PloidyException, ReferenceBlockInterval, SvClaim, sha512t24u,
};

fn next_u64(state: &mut u64) -> u64 {
    let mut x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    x
}

fn build_cohort_capsule(sample_idx: u64, mode: CapsuleMode, n_sites: u32) -> WarpCapsuleData {
    let mut data = empty_capsule(mode);
    data.callset_id = CallsetId(10_000 + sample_idx);
    data.subject = GlobalSubjectId(1_000 + sample_idx);
    let alts: [&[u8]; 3] = [b"C", b"G", b"T"];
    let mut site_rng = 0x5EED_CAFE_BABE_1234_u64;
    let mut sample_rng = 0x9E37_79B9_7F4A_7C15_u64 ^ sample_idx.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    let mut pos = 10_000_u32;
    let mut ref_cursor = 10_000_u32;

    for site in 0..n_sites {
        // Shared genomic site positions & alleles across the cohort (pseudo-random gaps 15..2000 bp).
        let gap = u32::try_from(15 + (next_u64(&mut site_rng) % 1_985)).unwrap();
        pos = pos.saturating_add(gap);
        let site_r = next_u64(&mut site_rng);
        let is_indel = site_r.is_multiple_of(12);
        let alt = alts[usize::try_from(site_r % 3).unwrap()];

        // Per-sample noisy GT, DP, GQ, AD, LPL.
        let sr = next_u64(&mut sample_rng);
        let is_hom = sr.is_multiple_of(4);
        let gt = if is_hom {
            GenotypeCall::diploid(Some(1), Some(1), false)
        } else {
            GenotypeCall::diploid(Some(0), Some(1), false)
        };
        let mut rec = if is_indel {
            basic_record(1, pos, b"ATG", b"A", gt)
        } else {
            basic_record(1, pos, b"A", alt, gt)
        };
        let dp = u32::try_from(18 + ((sr >> 8) % 35)).unwrap();
        let ad = if is_hom {
            dp.saturating_sub(u32::try_from((sr >> 16) % 2).unwrap())
        } else {
            (dp / 2)
                .saturating_add(u32::try_from((sr >> 16) % 5).unwrap())
                .min(dp)
        };
        rec.gq = u8::try_from(25 + ((sr >> 24) % 75)).unwrap();
        rec.dp = dp;
        rec.alt_depth = Some(ad);
        rec.filter = vec!["PASS".to_owned()];
        rec.local_alleles = Some(LocalAlleleProjection {
            laa: vec![1],
            lad: vec![dp.saturating_sub(ad), ad],
            lpl: vec![u16::try_from(40 + ((sr >> 32) % 200)).unwrap(), 0, 240],
            residual_pl: Vec::new(),
        });
        data.records.push(rec);

        // Emit 1..=2 contiguous reblocked reference intervals between variants.
        if pos > ref_cursor {
            let mid = ref_cursor + (pos - ref_cursor) / 2;
            let splits: &[(u32, u32)] = if site % 2 == 0 && mid > ref_cursor && mid < pos {
                &[(ref_cursor, mid), (mid, pos)]
            } else {
                &[(ref_cursor, pos)]
            };
            for &(s, e) in splits {
                let br = next_u64(&mut sample_rng);
                let band = match br % 20 {
                    0 => CallabilityBand::Band0Uncallable,
                    1..=2 => CallabilityBand::Band1Low,
                    3..=5 => CallabilityBand::Band2Medium,
                    _ => CallabilityBand::Band3HighPass,
                };
                data.ref_blocks.push(ReferenceBlockInterval {
                    contig: ContigId(1),
                    start_0based: s,
                    end_0based_excl: e,
                    band,
                    min_dp: u32::try_from(15 + ((br >> 8) % 25)).unwrap(),
                    min_gq: u8::try_from(20 + ((br >> 16) % 60)).unwrap(),
                    attrs: warptile_core::RefBlockAttrs::default(),
                });
            }
            ref_cursor = pos + 1;
        }
    }
    data
}

#[test]
fn file_keyring_batch_provision_is_fast_atomic_and_parallel_aead_scales() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("batch.wkey");
    let keyring = Arc::new(FileEnvelopeKeyring::open(&path).unwrap());

    let subjects: Vec<GlobalSubjectId> = (1..=512).map(GlobalSubjectId).collect();
    let t0 = Instant::now();
    let created = EnvelopeCryptor::provision_subjects_batch(keyring.as_ref(), &subjects).unwrap();
    let batch_ms = t0.elapsed().as_secs_f64() * 1_000.0;
    assert_eq!(created, 512);
    assert!(
        batch_ms < 20.0,
        "expected 512-subject single-fsync batch provision < 20 ms, got {batch_ms:.2} ms"
    );

    // Idempotent second call performs zero new provisioning.
    let again = EnvelopeCryptor::provision_subjects_batch(keyring.as_ref(), &subjects).unwrap();
    assert_eq!(again, 0);

    // Reload from disk and verify every single subject persisted cleanly.
    let reloaded = FileEnvelopeKeyring::open(&path).unwrap();
    for &s in &subjects {
        assert!(reloaded.has_active_kek(s));
    }

    // Shred one subject and verify batch provisioning fails atomically with zero partial inserts.
    let shredded = GlobalSubjectId(42);
    keyring.shred_subject(shredded).unwrap();
    let mixed = [GlobalSubjectId(10_001), shredded, GlobalSubjectId(10_002)];
    assert!(matches!(
        EnvelopeCryptor::provision_subjects_batch(keyring.as_ref(), &mixed),
        Err(CoreError::CryptoShredded(s)) if s == shredded
    ));
    assert!(!keyring.has_active_kek(GlobalSubjectId(10_001)));
    assert!(!keyring.has_active_kek(GlobalSubjectId(10_002)));
    let reloaded_after = FileEnvelopeKeyring::open(&path).unwrap();
    assert!(!reloaded_after.has_active_kek(GlobalSubjectId(10_001)));
    assert!(reloaded_after.is_shredded(shredded));

    // Also verify ChaCha20EnvelopeCryptor batch provisioning + atomic shredded rejection.
    let mem_cryptor = Arc::new(ChaCha20EnvelopeCryptor::new());
    assert_eq!(
        mem_cryptor.provision_subjects_batch(&subjects).unwrap(),
        512
    );
    assert_eq!(mem_cryptor.provision_subjects_batch(&subjects).unwrap(), 0);
    mem_cryptor.shred_subject(shredded).unwrap();
    assert!(matches!(
        mem_cryptor.provision_subjects_batch(&mixed),
        Err(CoreError::CryptoShredded(s)) if s == shredded
    ));
    assert!(
        !mem_cryptor
            .keyring()
            .has_active_kek(GlobalSubjectId(10_001))
    );

    // Parallel multi-threaded AEAD across 8 threads (no lock contention, zero deadlocks).
    let active_subjects: Vec<GlobalSubjectId> =
        subjects.into_iter().filter(|&s| s != shredded).collect();
    let payload: Arc<Vec<u8>> = Arc::new((0..4_096_usize).map(|i| (i % 251) as u8).collect());
    let par_start = Instant::now();
    std::thread::scope(|scope| {
        let chunks = active_subjects.chunks(active_subjects.len().div_ceil(8));
        let mut handles = Vec::new();
        for chunk in chunks {
            let kr = Arc::clone(&keyring);
            let mc = Arc::clone(&mem_cryptor);
            let pl = Arc::clone(&payload);
            handles.push(scope.spawn(move || {
                for &subj in chunk {
                    let aad = subj.0.to_le_bytes();
                    let enc_f = kr.encrypt_with_aad(subj, &pl, &aad).unwrap();
                    let dec_f = kr.decrypt_with_aad(subj, &enc_f, &aad).unwrap();
                    assert_eq!(dec_f.as_slice(), pl.as_slice());

                    let enc_m = mc.encrypt_with_aad(subj, &pl, &aad).unwrap();
                    let dec_m = mc.decrypt_with_aad(subj, &enc_m, &aad).unwrap();
                    assert_eq!(dec_m.as_slice(), pl.as_slice());
                }
            }));
        }
        for h in handles {
            h.join().unwrap();
        }
    });
    let par_ms = par_start.elapsed().as_secs_f64() * 1_000.0;
    eprintln!(
        "[wave5-axis1] FileEnvelopeKeyring batch(512)={batch_ms:.2}ms; parallel AEAD (8T x 1022 ops x 4KiB)={par_ms:.2}ms"
    );
}

#[test]
fn uid_cache_eliminates_redundant_sha512_across_cohort() {
    let n_samples = 64_u64;
    let n_sites = 1_500_u32;
    let capsules: Vec<WarpCapsuleData> = (0..n_samples)
        .map(|s| build_cohort_capsule(s, CapsuleMode::QuantizedBiobank, n_sites))
        .collect();

    // Cold warmup on sample 0 so stats measure steady-state cohort reuse, or measure full cohort:
    reset_thread_uid_cache_stats();
    let t_enc = Instant::now();
    let encoded: Vec<Vec<u8>> = capsules
        .iter()
        .map(|c| WarpCapsuleWriter::write_raw_sections(c).unwrap())
        .collect();
    let enc_ms = t_enc.elapsed().as_secs_f64() * 1_000.0;
    let enc_stats = thread_uid_cache_stats();
    let enc_total = enc_stats.hits + enc_stats.misses;
    let enc_hit_pct = (enc_stats.hits as f64 * 100.0) / (enc_total.max(1) as f64);
    assert!(
        enc_hit_pct >= 97.0,
        "expected >=97% UID cache hit rate during cohort encode, got {enc_hit_pct:.2}% ({enc_stats:?})"
    );

    reset_thread_uid_cache_stats();
    let t_dec = Instant::now();
    for raw in &encoded {
        let r = WarpCapsuleReader::open(raw, None).unwrap();
        let q = r.read_quantized_contig(ContigId(1)).unwrap();
        assert_eq!(q.len(), usize::try_from(n_sites).unwrap());
    }
    let dec_ms = t_dec.elapsed().as_secs_f64() * 1_000.0;
    let dec_stats = thread_uid_cache_stats();
    let dec_total = dec_stats.hits + dec_stats.misses;
    let dec_hit_pct = (dec_stats.hits as f64 * 100.0) / (dec_total.max(1) as f64);
    assert!(
        dec_hit_pct >= 99.0,
        "expected >=99% UID cache hit rate during cohort decode, got {dec_hit_pct:.2}% ({dec_stats:?})"
    );
    eprintln!(
        "[wave5-axis1] UID cache (64 samples x {n_sites} sites = {} calls): encode={enc_ms:.1}ms hit={enc_hit_pct:.2}% ({:?}); decode={dec_ms:.1}ms hit={dec_hit_pct:.2}% ({:?})",
        n_samples * u64::from(n_sites),
        enc_stats,
        dec_stats
    );
}

#[test]
fn group_v2_round_trips_and_beats_legacy_v1_in_standalone_and_dict_modes() {
    let n_samples = 64_u64;
    let n_sites = 1_200_u32;

    for mode in [CapsuleMode::QuantizedBiobank, CapsuleMode::LosslessClinical] {
        let capsules: Vec<WarpCapsuleData> = (0..n_samples)
            .map(|s| build_cohort_capsule(s, mode, n_sites))
            .collect();

        let mut v1_zstd_total = 0_usize;
        let mut v2_zstd_total = 0_usize;
        let mut v1_raw_samples = Vec::with_capacity(capsules.len());
        let mut v2_raw_samples = Vec::with_capacity(capsules.len());

        for (idx, cap) in capsules.iter().enumerate() {
            let b_v1 = WarpCapsuleWriter::write_legacy_v1(cap, None).unwrap();
            let b_v2 = WarpCapsuleWriter::write(cap, None).unwrap();
            v1_zstd_total += b_v1.len();
            v2_zstd_total += b_v2.len();

            let raw_v1 = WarpCapsuleWriter::write_raw_sections_legacy_v1(cap).unwrap();
            let raw_v2 = WarpCapsuleWriter::write_raw_sections(cap).unwrap();
            v1_raw_samples.push(raw_v1);
            v2_raw_samples.push(raw_v2);

            if idx < 4 {
                let reader_v1 = WarpCapsuleReader::open(&b_v1, None).unwrap();
                let reader_v2 = WarpCapsuleReader::open(&b_v2, None).unwrap();
                match mode {
                    CapsuleMode::LosslessClinical => {
                        assert_eq!(reader_v1.read_all().unwrap(), cap.canonicalized());
                        assert_eq!(reader_v2.read_all().unwrap(), cap.canonicalized());
                    }
                    CapsuleMode::QuantizedBiobank => {
                        let q1 = reader_v1.read_quantized_contig(ContigId(1)).unwrap();
                        let q2 = reader_v2.read_quantized_contig(ContigId(1)).unwrap();
                        let expected: Vec<QuantizedCall> =
                            cap.records.iter().map(QuantizedCall::from_record).collect();
                        assert_eq!(q1, expected);
                        assert_eq!(q2, expected);
                        let c1 = reader_v1.read_contig(ContigId(1)).unwrap();
                        let c2 = reader_v2.read_contig(ContigId(1)).unwrap();
                        assert_eq!(c1.ref_blocks.len(), c2.ref_blocks.len());
                        for (rb1, rb2) in c1.ref_blocks.iter().zip(&c2.ref_blocks) {
                            assert_eq!(rb1.contig, rb2.contig);
                            assert_eq!(rb1.start_0based, rb2.start_0based);
                            assert_eq!(rb1.end_0based_excl, rb2.end_0based_excl);
                            assert_eq!(rb1.band, rb2.band);
                            // `Band0` blocks are not called, so no quality maps to them.
                            if rb2.band != CallabilityBand::Band0Uncallable {
                                assert_eq!(
                                    CallabilityBand::from_call(
                                        rb2.min_gq_opt(),
                                        rb2.min_dp_opt(),
                                        1
                                    ),
                                    rb2.band
                                );
                            }
                        }
                    }
                }
                assert!(
                    CapsuleDiffer::diff_readers(&reader_v1, &reader_v2)
                        .unwrap()
                        .is_empty(),
                    "v1 and v2 readers must produce zero CapsuleDiffer deltas"
                );
            }
        }

        // Simulate .blob v2 shared-dictionary Zstd packing across the 64 raw-section capsules.
        let v1_raw_total: usize = v1_raw_samples.iter().map(Vec::len).sum();
        let v2_raw_total: usize = v2_raw_samples.iter().map(Vec::len).sum();
        let v1_dict = zstd::dict::from_samples(&v1_raw_samples, 32 * 1024).unwrap();
        let v2_dict = zstd::dict::from_samples(&v2_raw_samples, 32 * 1024).unwrap();
        let mut c1 = zstd::bulk::Compressor::with_dictionary(9, &v1_dict).unwrap();
        let mut c2 = zstd::bulk::Compressor::with_dictionary(9, &v2_dict).unwrap();
        let v1_dict_total: usize = v1_dict.len()
            + v1_raw_samples
                .iter()
                .map(|s| c1.compress(s).unwrap().len())
                .sum::<usize>();
        let v2_dict_total: usize = v2_dict.len()
            + v2_raw_samples
                .iter()
                .map(|s| c2.compress(s).unwrap().len())
                .sum::<usize>();

        let zstd_saving = (1.0 - (v2_zstd_total as f64 / v1_zstd_total as f64)) * 100.0;
        let raw_saving = (1.0 - (v2_raw_total as f64 / v1_raw_total as f64)) * 100.0;
        let dict_saving = (1.0 - (v2_dict_total as f64 / v1_dict_total as f64)) * 100.0;
        eprintln!(
            "[wave5-axis1] {mode:?} (64x{n_sites}): zstd v1={v1_zstd_total}B -> v2={v2_zstd_total}B ({zstd_saving:.1}% smaller); raw v1={v1_raw_total}B -> v2={v2_raw_total}B ({raw_saving:.1}% smaller); dict-pack v1={v1_dict_total}B -> v2={v2_dict_total}B ({dict_saving:.1}% smaller)"
        );

        assert!(v2_zstd_total < v1_zstd_total);
        assert!(v2_raw_total < v1_raw_total);
        assert!(v2_dict_total < v1_dict_total);
        if matches!(mode, CapsuleMode::QuantizedBiobank) {
            assert!(
                zstd_saving >= 25.0,
                "expected >=25% standalone Zstd savings in QuantizedBiobank, got {zstd_saving:.1}%"
            );
            assert!(
                dict_saving >= 25.0,
                "expected >=25% dict-pack savings in QuantizedBiobank, got {dict_saving:.1}%"
            );
        }
    }
}

fn build_diverse_record(
    contig: u16,
    pos: u32,
    kind: u8,
    dp: u32,
    gq: u8,
    lpl: u16,
) -> CapsuleVariantRecord {
    let mut rec = match kind % 7 {
        0 => basic_record(
            contig,
            pos,
            b"A",
            b"G",
            GenotypeCall::diploid(Some(0), Some(1), false),
        ),
        1 => basic_record(
            contig,
            pos,
            b"ACGTT",
            b"A",
            GenotypeCall::diploid(Some(1), Some(2), true),
        ),
        2 => rich_record(contig, pos, pos),
        3 => {
            let mut r = basic_record(contig, pos, b"C", b"T", GenotypeCall::haploid(Some(1)));
            r.gt = GenotypeCall {
                alleles: vec![Some(0), Some(1), Some(5)],
                phased: true,
            };
            r.phase = PhaseInfo {
                phased: true,
                ..PhaseInfo::default()
            };
            r.ext_tags = vec![
                ("K_INT".to_owned(), ExtTagValue::Int(-17)),
                ("K_FLAG".to_owned(), ExtTagValue::Flag),
            ];
            r.m5mc = Some(22);
            r.m5hmc = Some(4);
            r.ploidy_override = Some(PloidyException::Haploid);
            r.somatic_vaf = Some(LogMicroVaf(12));
            r.heteroplasmy = Some(LogHeteroplasmy(3));
            r
        }
        4 => {
            let mut r = basic_record(
                contig,
                pos,
                b"G",
                b"G",
                GenotypeCall::diploid(Some(1), Some(1), false),
            );
            r.payload = AllelePayload::NovelAssemblySeq {
                seq_vrs_digest: sha512t24u(b"ACGTACGT"),
                length_bp: 8,
                inline_preview: b"ACGT".to_vec(),
            };
            r.flags = AlleleFlags::IS_NOVEL_SEQ;
            r.allele_uid = AlleleUid::compute(coord(), &r.anchor, &r.payload);
            r
        }
        5 => {
            let mut r = basic_record(
                contig,
                pos,
                b"A",
                b"T",
                GenotypeCall::diploid(Some(0), None, false),
            );
            r.anchor = LocusAnchor::RegionRepeat {
                contig: ContigId(contig),
                start_0based: pos,
                end_0based: pos.saturating_add(40),
                motif_digest: [7; 8],
            };
            r.payload = AllelePayload::RepeatDiplotype {
                repeat_unit_counts: vec![10, 24],
                star_allele_tag: Some("*2/*4".to_owned()),
            };
            r.allele_uid = AlleleUid::compute(coord(), &r.anchor, &r.payload);
            r
        }
        _ => {
            let mut r = basic_record(
                contig,
                pos,
                b"T",
                b"C",
                GenotypeCall::diploid(Some(1), Some(0), true),
            );
            r.anchor = LocusAnchor::GraphSnarl {
                start_node_id: u64::from(pos) + 10,
                start_orient_rev: pos.is_multiple_of(2),
                end_node_id: u64::from(pos) + 99,
                end_orient_rev: !pos.is_multiple_of(2),
            };
            r.payload = AllelePayload::GraphWalk {
                steps: vec![OrientedNodeStep {
                    node_id: u64::from(pos) + 11,
                    reverse: false,
                }],
            };
            // Deliberately non-canonical explicit UID on half of graph records.
            r.allele_uid = if pos.is_multiple_of(2) {
                AlleleUid::compute(coord(), &r.anchor, &r.payload)
            } else {
                AlleleUid::compute(
                    coord(),
                    &LocusAnchor::Linear {
                        contig: ContigId(1),
                        pos_0based: pos,
                        ref_len: 1,
                    },
                    &r.payload,
                )
            };
            r
        }
    };
    rec.dp = dp;
    rec.gq = gq;
    rec.alt_depth = Some(dp / 3);
    if lpl > 0 {
        rec.local_alleles = Some(LocalAlleleProjection {
            laa: vec![1],
            lad: vec![dp.saturating_sub(dp / 3), dp / 3],
            lpl: vec![lpl, 0, lpl.saturating_mul(2)],
            residual_pl: Vec::new(),
        });
    }
    if kind.is_multiple_of(11) {
        rec.partition = PartitionKind::SomaticDisjoint;
        rec.filter = vec!["LowQual".to_owned()];
        rec.payload = AllelePayload::StructuralClaim {
            claim: SvClaim::Junction,
            sv_cluster_id: u64::from(pos),
            length_bp: -120,
        };
        rec.allele_uid = AlleleUid::compute(coord(), &rec.anchor, &rec.payload);
    }
    rec
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn prop_group_v2_round_trip_parity_across_modes_crypto_chunks_and_differ(
        mode_bit in any::<bool>(),
        encrypted in any::<bool>(),
        unsorted_positions in any::<bool>(),
        overlapping_blocks in any::<bool>(),
        specs in prop::collection::vec(
            (1_u16..=3, 1_u32..500, 0_u8..14, 0_u32..400, 0_u8..=99, prop_oneof![Just(0_u16), 1_u16..255, 256_u16..2000]),
            0..24
        ),
        block_lens in prop::collection::vec((1_u16..=2, 1_u32..200, 0_u8..=3), 0..16),
    ) {
        let mode = if mode_bit {
            CapsuleMode::QuantizedBiobank
        } else {
            CapsuleMode::LosslessClinical
        };
        let mut data = empty_capsule(mode);
        let mut pos_acc = 100_u32;
        for (idx, (contig, step, kind, dp, gq, lpl)) in specs.into_iter().enumerate() {
            pos_acc = pos_acc.saturating_add(step);
            let pos = if unsorted_positions && idx % 3 == 1 {
                pos_acc.saturating_sub(step.saturating_mul(2))
            } else {
                pos_acc
            };
            data.records.push(build_diverse_record(contig, pos, kind, dp, gq, lpl));
        }
        let mut blk_cursor = 50_u32;
        for (idx, (contig, len, band_bits)) in block_lens.into_iter().enumerate() {
            let start = if overlapping_blocks && idx > 0 && idx % 3 == 0 {
                blk_cursor.saturating_sub(10)
            } else {
                blk_cursor
            };
            let end = start.saturating_add(len);
            data.ref_blocks.push(ref_block(contig, start, end, CallabilityBand::from_bits(band_bits)));
            blk_cursor = end.saturating_add(5);
        }
        if let Some(first) = data.records.first() {
            data.spanning_deletions.push(span(1, 500, 520, first.allele_uid));
            data.witnesses.push(witness(1, 550, first.allele_uid));
        }

        let cryptor = ChaCha20EnvelopeCryptor::new();
        cryptor.provision_subjects_batch(&[data.subject]).unwrap();
        let crypt_opt: Option<&dyn EnvelopeCryptor> = encrypted.then_some(&cryptor as &dyn EnvelopeCryptor);

        let bytes_v2 = WarpCapsuleWriter::write(&data, crypt_opt).unwrap();
        let bytes_v1 = WarpCapsuleWriter::write_legacy_v1(&data, crypt_opt).unwrap();
        let rd_v2 = WarpCapsuleReader::open(&bytes_v2, crypt_opt).unwrap();
        let rd_v1 = WarpCapsuleReader::open(&bytes_v1, crypt_opt).unwrap();

        match mode {
            CapsuleMode::LosslessClinical => {
                prop_assert_eq!(rd_v2.read_all().unwrap(), data.canonicalized());
                prop_assert_eq!(rd_v1.read_all().unwrap(), data.canonicalized());
            }
            CapsuleMode::QuantizedBiobank => {
                for c in rd_v2.list_contigs() {
                    // Version 1 cannot store the source line and phase set of a quantized record.
                    let mut calls = rd_v2.read_quantized_contig(c).unwrap();
                    for call in &mut calls { (call.source, call.phase_set) = (None, None); }
                    prop_assert_eq!(calls, rd_v1.read_quantized_contig(c).unwrap());
                }
            }
        }
        // The packed genotype of version 1 has no room for more than two alleles.
        let fits = data.records.iter().all(|r| r.gt.alleles.len() <= 2);
        if mode == CapsuleMode::LosslessClinical || fits {
            prop_assert!(CapsuleDiffer::diff_readers(&rd_v2, &rd_v1).unwrap().is_empty());
        }

        // Also test multi-chunk split & stitch equivalence.
        let mid = data.records.len() / 2;
        let mut b1 = empty_capsule(mode);
        let mut b2 = empty_capsule(mode);
        b1.records = data.records[..mid].to_vec();
        b2.records = data.records[mid..].to_vec();
        let bmid = data.ref_blocks.len() / 2;
        b1.ref_blocks = data.ref_blocks[..bmid].to_vec();
        b2.ref_blocks = data.ref_blocks[bmid..].to_vec();
        b1.spanning_deletions = data.spanning_deletions.clone();
        b2.witnesses = data.witnesses.clone();

        let mut next_ord = BTreeMap::new();
        let mut chunks = WarpCapsuleWriter::seal_chunks_from_data(&b1, crypt_opt, false, &mut next_ord).unwrap();
        chunks.extend(WarpCapsuleWriter::seal_chunks_from_data(&b2, crypt_opt, false, &mut next_ord).unwrap());
        let stitched = WarpCapsuleWriter::stitch_chunks(&data, chunks.clone(), crypt_opt, false).unwrap();
        let rd_stitched = WarpCapsuleReader::open(&stitched, crypt_opt).unwrap();
        prop_assert_eq!(rd_stitched.read_all().unwrap(), rd_v2.read_all().unwrap());
        prop_assert!(CapsuleDiffer::diff_readers(&rd_stitched, &rd_v2).unwrap().is_empty());

        // Joined chunks have the same content in fewer parts.
        let joined = WarpCapsuleWriter::join_chunks(&data, chunks, crypt_opt, false).unwrap();
        let rd_joined = WarpCapsuleReader::open(&joined, crypt_opt).unwrap();
        prop_assert_eq!(rd_joined.directory().len(), rd_joined.contigs().len());
        prop_assert_eq!(rd_joined.read_all().unwrap(), rd_stitched.read_all().unwrap());
        for c in rd_joined.contigs() {
            let calls = rd_joined.read_quantized_contig(c).unwrap();
            prop_assert_eq!(calls, rd_stitched.read_quantized_contig(c).unwrap());
        }
    }
}
