#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use warptile_capsule::{CallReads, CapsuleMode, ReadCount, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, EngineConfig, WarptileEngine};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
    CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocusAnchor, MissingQuality, ModalitySlot,
    PartitionKind, PhaseInfo, StorageProfile,
};

use super::{CapsuleReadStats, OpenCalls, Question};

fn make_record(contig: ContigId, pos_0based: u32, dp: u32, alt_depth: u32) -> CapsuleVariantRecord {
    let uid = AlleleUid::compute_linear(CoordSystemDigest([0; 24]), contig, pos_0based, b"A", b"G");
    CapsuleVariantRecord {
        allele_uid: uid,
        anchor: LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len: 1,
        },
        payload: AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
        },
        flags: AlleleFlags::empty(),
        partition: PartitionKind::GermlineDiploid,
        gt: GenotypeCall::diploid(Some(0), Some(1), false),
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq: 50,
        dp,
        missing: MissingQuality::empty(),
        alt_depth: Some(alt_depth),
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        ext_tags: Vec::new(),
    }
}

async fn setup_multi_contig_engine() -> (WarptileEngine, Vec<(ContigId, u32, AlleleUid)>) {
    let mut engine = WarptileEngine::init_in_memory(EngineConfig {
        storage_profile: StorageProfile::ClinicalDual,
        durable_wal: false,
        ..EngineConfig::default()
    })
    .await
    .unwrap();

    let mut loci = Vec::new();
    for c in 0_u16..8 {
        let contig = ContigId(c);
        let pos = 1_000 + u32::from(c) * 100;
        let uid = AlleleUid::compute_linear(CoordSystemDigest([0; 24]), contig, pos, b"A", b"G");
        loci.push((contig, pos, uid));
    }

    for s in 1_u64..=4 {
        let callset_id = CallsetId(s);
        let subject = GlobalSubjectId(s);
        let modality = ModalitySlot::SrsWgs;
        let mut records = Vec::new();
        for (c, &(contig, pos, _)) in loci.iter().enumerate() {
            let dp = u32::try_from(s).unwrap() * 10 + u32::try_from(c).unwrap() + 1;
            let ad = u32::try_from(c).unwrap() + 1;
            records.push(make_record(contig, pos, dp, ad));
        }
        let mut data =
            WarpCapsuleData::new(callset_id, subject, modality, CapsuleMode::LosslessClinical);
        data.records.clone_from(&records);
        let capsule_bytes = WarpCapsuleWriter::write(&data, None).unwrap();

        let mut sub = CallsetSubmission::new(
            callset_id,
            subject,
            modality,
            PartitionKind::GermlineDiploid,
        );
        sub.records = records;
        sub.capsule_bytes = capsule_bytes;
        engine.ingest_callset(sub).await.unwrap();
    }
    engine.flush().await.unwrap();
    (engine, loci)
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn cross_contig_decide_all_reads_each_carrier_capsule_once_and_matches_multi_flush() {
    let (engine, loci) = setup_multi_contig_engine().await;
    let modality = ModalitySlot::SrsWgs;

    // Query plan across 6 of the 8 contigs (contigs 6 and 7 are never queried):
    // - subject 1: contigs 0, 1, 2, 3, 4, 5 (6 contigs)
    // - subject 2: contigs 0, 2, 4, 5 (4 contigs)
    // - subject 3: contig 3 (1 contig)
    // - subject 4: NONE (must incur 0 capsule reads)
    let row_subjects: [(&[u64], usize); 6] = [
        (&[1, 2], 0),
        (&[1], 1),
        (&[1, 2], 2),
        (&[1, 3], 3),
        (&[1, 2], 4),
        (&[1, 2], 5),
    ];

    let run = |max_bytes: Option<usize>| {
        let mut open = OpenCalls::new(&engine).unwrap();
        if let Some(limit) = max_bytes {
            open.set_max_bytes(limit);
        }
        let mut results: BTreeMap<(u64, u32, u16), Option<CallReads>> = BTreeMap::new();
        let mut rows: Vec<(ContigId, u32, AlleleUid)> = Vec::new();
        let mut first_row = 0_u32;

        let flush =
            |open: &mut OpenCalls<'_>,
             rows: &mut Vec<(ContigId, u32, AlleleUid)>,
             first_row: &mut u32,
             results: &mut BTreeMap<(u64, u32, u16), Option<CallReads>>| {
                let base = *first_row;
                let allele_of = |row: u32| {
                    let idx = usize::try_from(row.checked_sub(base)?).ok()?;
                    rows.get(idx).map(|(c, pos, uid)| (*c, *pos, uid))
                };
                let decided = open
                    .decide_all(
                        allele_of,
                        |out: &mut Vec<(u32, u16, Option<CallReads>)>, row, q, reads| {
                            out.push((row, q.test, reads.copied()));
                        },
                    )
                    .unwrap();
                for (callset, entries) in open.callsets.iter().zip(decided) {
                    for (row, test, reads) in entries {
                        results.insert((callset.subject.0, row, test), reads);
                    }
                }
                *first_row += u32::try_from(rows.len()).unwrap();
                rows.clear();
            };

        for (subjects, contig_idx) in row_subjects {
            let row = first_row + u32::try_from(rows.len()).unwrap();
            rows.push(loci[contig_idx]);
            for &subj in subjects {
                let place = open.place(GlobalSubjectId(subj), modality).unwrap();
                open.add(row, place, Question { test: 0, case: 0 }).unwrap();
                open.add(row, place, Question { test: 1, case: 0 }).unwrap();
            }
            if open.is_full() {
                flush(&mut open, &mut rows, &mut first_row, &mut results);
            }
        }
        if !rows.is_empty() {
            flush(&mut open, &mut rows, &mut first_row, &mut results);
        }
        (results, open.stats())
    };

    let (single_results, single_stats) = run(None);
    assert_eq!(
        single_stats,
        CapsuleReadStats {
            flushes: 1,
            capsule_reads: 3,
            contig_reads: 11,
            groups_decoded: 11,
        }
    );

    // Verify every returned (dp, ad) matches the exact ingested values for (subject, contig).
    for (row_idx, (subjects, contig_idx)) in row_subjects.iter().enumerate() {
        for &subj in *subjects {
            let expected_dp =
                u32::try_from(subj).unwrap() * 10 + u32::try_from(*contig_idx).unwrap() + 1;
            let expected_ad = u32::try_from(*contig_idx).unwrap() + 1;
            for test in 0_u16..2 {
                let reads = single_results
                    .get(&(subj, u32::try_from(row_idx).unwrap(), test))
                    .unwrap()
                    .unwrap();
                assert_eq!(reads.depth, Some(ReadCount::Exact(expected_dp)));
                assert_eq!(reads.allele, Some(ReadCount::Exact(expected_ad)));
            }
        }
    }

    // Multi-flush with a tiny byte limit must yield bit-exact identical results.
    let (multi_results, multi_stats) = run(Some(4));
    assert!(multi_stats.flushes > 1, "{multi_stats:?}");
    assert_eq!(single_results, multi_results);
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn non_adjacent_contigs_out_of_order_positions_and_duplicate_allele_rows() {
    let mut engine = WarptileEngine::init_in_memory(EngineConfig {
        storage_profile: StorageProfile::ClinicalDual,
        durable_wal: false,
        ..EngineConfig::default()
    })
    .await
    .unwrap();

    let callset_id = CallsetId(1);
    let subject = GlobalSubjectId(1);
    let modality = ModalitySlot::SrsWgs;
    let c0 = ContigId(0);
    let c1 = ContigId(1);
    let r_c0_1000 = make_record(c0, 1_000, 11, 3);
    let r_c0_2000 = make_record(c0, 2_000, 22, 7);
    let r_c1_1500 = make_record(c1, 1_500, 33, 9);
    let records = vec![r_c0_1000.clone(), r_c0_2000.clone(), r_c1_1500.clone()];

    let mut data =
        WarpCapsuleData::new(callset_id, subject, modality, CapsuleMode::LosslessClinical);
    data.records.clone_from(&records);
    let capsule_bytes = WarpCapsuleWriter::write(&data, None).unwrap();

    let mut sub = CallsetSubmission::new(
        callset_id,
        subject,
        modality,
        PartitionKind::GermlineDiploid,
    );
    sub.records = records;
    sub.capsule_bytes = capsule_bytes;
    engine.ingest_callset(sub).await.unwrap();
    engine.flush().await.unwrap();

    // Queue non-adjacent contig + descending position within c0 + duplicate allele on a later row:
    // row 0: c0:2000, row 1: c1:1500, row 2: c0:1000 (rewind), row 3: c0:2000 (duplicate allele).
    let rows = [
        (c0, 2_000_u32, r_c0_2000.allele_uid),
        (c1, 1_500_u32, r_c1_1500.allele_uid),
        (c0, 1_000_u32, r_c0_1000.allele_uid),
        (c0, 2_000_u32, r_c0_2000.allele_uid),
    ];

    let mut open = OpenCalls::new(&engine).unwrap();
    let place = open.place(subject, modality).unwrap();
    for row in 0_u32..4 {
        open.add(row, place, Question { test: 0, case: 0 }).unwrap();
    }

    let decided = open
        .decide_all(
            |row| {
                rows.get(usize::try_from(row).ok()?)
                    .map(|(c, pos, uid)| (*c, *pos, uid))
            },
            |out: &mut BTreeMap<u32, CallReads>, row, _, reads| {
                out.insert(row, *reads.unwrap());
            },
        )
        .unwrap();

    assert_eq!(
        open.stats(),
        CapsuleReadStats {
            flushes: 1,
            capsule_reads: 1,
            contig_reads: 2,
            groups_decoded: 2,
        }
    );
    let got = &decided[0];
    assert_eq!(got[&0].depth, Some(ReadCount::Exact(22)));
    assert_eq!(got[&0].allele, Some(ReadCount::Exact(7)));
    assert_eq!(got[&1].depth, Some(ReadCount::Exact(33)));
    assert_eq!(got[&1].allele, Some(ReadCount::Exact(9)));
    assert_eq!(got[&2].depth, Some(ReadCount::Exact(11)));
    assert_eq!(got[&2].allele, Some(ReadCount::Exact(3)));
    assert_eq!(got[&3].depth, Some(ReadCount::Exact(22)));
    assert_eq!(got[&3].allele, Some(ReadCount::Exact(7)));
}
