//! Hand-calculated genotype counts for `.planning/CORRECTNESS_CONTRACT.md`: explicit calls beat an
//! inferred `*`, explicit `*` alleles are counted, the quality filter is opt-in, and every answer
//! is the same before and after compaction.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::collections::BTreeMap;

use warptile_catalog::{
    BatchPrsTraitSpec, CallsetSubmission, CompactionOptions, EngineConfig, GwasRegion, LocusQuery,
    ModalityQcState, PrsOptions, QueryPolicy, WarptileEngine,
};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CallsetId, CapsuleVariantRecord,
    ConsequenceClass, ConsequenceSet, ContigId, ContigPloidyKind, CoordSystemDigest, GenotypeCall,
    GlobalSubjectId, LocalSubjectId, LocusAnchor, MissingQuality, ModalitySlot, PartitionKind,
    PhaseInfo, SexKaryotype, SpanningDeletionInterval, SubjectStripeId, VariantClass, WindowId,
};
use warptile_stripe::SuperTile;

const CHR1: ContigId = ContigId(1);
const CHRX: ContigId = ContigId(23);
/// 0-based site position, inside every deletion of [`del`].
const SITE: u32 = 105;

fn subject(local: u16) -> GlobalSubjectId {
    GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(local))
}

fn gt(a: u16, b: u16) -> GenotypeCall {
    GenotypeCall::diploid(Some(a), Some(b), false)
}

fn uid(contig: ContigId, pos: u32, reference: &[u8], alt: &[u8]) -> AlleleUid {
    record(contig, pos, reference, alt, gt(0, 1), 50).allele_uid
}

fn record(
    contig: ContigId,
    pos_0based: u32,
    reference: &[u8],
    alt: &[u8],
    gt: GenotypeCall,
    gq: u8,
) -> CapsuleVariantRecord {
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: u32::try_from(reference.len()).unwrap(),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: reference.to_vec(),
        alt_bases: alt.to_vec(),
    };
    CapsuleVariantRecord {
        allele_uid: AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &anchor,
            &payload,
        ),
        anchor,
        payload,
        flags: if alt == b"*" {
            AlleleFlags::IS_SPANNING_DEL_STAR
        } else {
            AlleleFlags::empty()
        },
        partition: PartitionKind::GermlineDiploid,
        gt,
        phase: PhaseInfo::default(),
        filter: vec!["PASS".to_owned()],
        gq,
        dp: 30,
        alt_depth: None,
        somatic_vaf: None,
        heteroplasmy: None,
        local_alleles: None,
        source_alt_index: 1,
        record_id: None,
        qual: None,
        m5mc: None,
        m5hmc: None,
        ploidy_override: None,
        missing: MissingQuality::empty(),
        ext_tags: Vec::new(),
    }
}

fn snv(genotype: GenotypeCall, gq: u8) -> CapsuleVariantRecord {
    record(CHR1, SITE, b"A", b"G", genotype, gq)
}

fn star(genotype: GenotypeCall) -> CapsuleVariantRecord {
    record(CHR1, SITE, b"A", b"*", genotype, 50)
}

/// Callset with the given records and deletions, each starting at `start` and removing bases up to
/// position 119.
fn callset(
    id: u64,
    local: u16,
    modality: ModalitySlot,
    records: Vec<CapsuleVariantRecord>,
    deletions: &[(u32, bool)],
) -> CallsetSubmission {
    let mut sub = CallsetSubmission::new(
        CallsetId(id),
        subject(local),
        modality,
        PartitionKind::GermlineDiploid,
    );
    sub.records = records;
    for &(start, is_hom) in deletions {
        let len = usize::try_from(120 - start).unwrap();
        let reference = vec![b'A'; len];
        let genotype = if is_hom { gt(1, 1) } else { gt(0, 1) };
        let rec = record(CHR1, start, &reference, b"A", genotype, 50);
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: start + 1,
            end_0based_excl: 120,
            origin_allele: rec.allele_uid,
            is_hom,
            called_ploidy: None,
        });
        sub.records.push(rec);
    }
    sub
}

fn wgs(local: u16, records: Vec<CapsuleVariantRecord>, dels: &[(u32, bool)]) -> CallsetSubmission {
    callset(
        u64::from(local) + 1,
        local,
        ModalitySlot::SrsWgs,
        records,
        dels,
    )
}

async fn compact(engine: &mut WarptileEngine) {
    let stripes = engine.known_stripes();
    engine
        .compact_stripes_batch(&stripes, CompactionOptions { force: true })
        .await
        .unwrap();
    engine.flush().await.unwrap();
}

/// `[AC, AN, STAR_AC, callable, carriers, hom_alt]` from the single-locus query, after checking
/// that the region summary and the carrier list agree with it.
fn counts(engine: &WarptileEngine, contig: ContigId, allele: AlleleUid) -> [u64; 6] {
    let q = LocusQuery::at(contig, SITE, VariantClass::Snv).with_allele(allele);
    let r = engine.query_locus_an(&q).unwrap();
    let out = [
        r.ac,
        r.an.an_total_with_star,
        r.an.star_ac,
        r.an.callable_subjects,
        r.carrier_subjects,
        r.hom_alt_subjects,
    ];
    assert_eq!(r.an.an_non_star, out[1] - out[2]);
    let rows = engine
        .query_region_summary(contig, 0, 1_000, VariantClass::Snv)
        .unwrap();
    let row = rows.iter().find(|row| row.allele_uid == allele).unwrap();
    assert_eq!(
        [
            row.ac,
            row.an_total_with_star,
            row.star_ac,
            row.callable_subjects,
            row.carrier_subjects,
            row.hom_alt_subjects
        ],
        out,
        "summary and locus query differ"
    );
    let carriers = engine.query_carriers(&q).unwrap();
    let ac: u64 = carriers.iter().map(|c| u64::from(c.dosage)).sum();
    assert_eq!((ac, carriers.len() as u64), (out[0], out[4]));
    out
}

/// Nine subjects around one deletion:
///
/// | id | upstream deletion | genotype at the site | AC | AN | `*` |
/// |----|-------------------|----------------------|----|----|-----|
/// | 0  | 0/1               | 1/1                  | 2  | 2  | 0   |
/// | 1  | 0/1               | 0/0                  | 0  | 2  | 0   |
/// | 2  | 0/1               | G/*                  | 1  | 2  | 1   |
/// | 3  | 1/1               | */*                  | 0  | 2  | 2   |
/// | 4  | two 0/1           | none                 | 0  | 2  | 2   |
/// | 5  | 0/1               | none                 | 0  | 2  | 1   |
/// | 6  | none              | 0/1                  | 1  | 2  | 0   |
/// | 7  | none              | none                 | 0  | 0  | 0   |
/// | 8  | 0/1               | 0/0 with GQ 5        | 0  | 2  | 0   |
fn deletion_cohort() -> Vec<CallsetSubmission> {
    vec![
        wgs(0, vec![snv(gt(1, 1), 50)], &[(100, false)]),
        wgs(1, vec![snv(gt(0, 0), 50)], &[(100, false)]),
        wgs(2, vec![snv(gt(0, 1), 50), star(gt(0, 1))], &[(100, false)]),
        wgs(3, vec![star(gt(1, 1))], &[(100, true)]),
        wgs(4, vec![], &[(100, false), (102, false)]),
        wgs(5, vec![], &[(100, false)]),
        wgs(6, vec![snv(gt(0, 1), 50)], &[]),
        wgs(7, vec![], &[]),
        wgs(8, vec![snv(gt(0, 0), 5)], &[(100, false)]),
    ]
}

fn check_deletion_cohort(engine: &mut WarptileEngine, stage: &str) {
    let site = uid(CHR1, SITE, b"A", b"G");
    assert_eq!(
        counts(engine, CHR1, site),
        [4, 16, 6, 8, 3, 1],
        "{stage}: default policy"
    );
    let rows = engine
        .query_region_summary(CHR1, SITE, SITE + 1, VariantClass::Snv)
        .unwrap();
    let row = rows.iter().find(|r| r.allele_uid == site).unwrap();
    // Star-free diploid subjects: 1 and 8 (0/0), 6 (0/1), 0 (1/1).
    assert_eq!(
        [row.hwe_hom_ref, row.hwe_het, row.hwe_hom_alt],
        [2, 1, 1],
        "{stage}"
    );
    // Subject 8 drops out below GQ 20: it is neither reference nor an inferred `*`.
    engine.set_query_override(Some(QueryPolicy::from_min_gq(20).unwrap()));
    assert_eq!(
        counts(engine, CHR1, site),
        [4, 14, 6, 7, 3, 1],
        "{stage}: GQ >= 20"
    );
    engine.set_query_override(None);
}

#[tokio::test]
async fn explicit_calls_beat_inferred_stars_on_every_path() {
    let config = EngineConfig::default();
    assert_eq!(
        (config.policy.min_ref_band, config.policy.min_dp),
        (CallabilityBand::Band1Low, 0),
        "new stores count every called genotype"
    );
    let mut engine = WarptileEngine::init_in_memory(config).await.unwrap();
    let cohort = deletion_cohort();
    for sub in &cohort {
        engine.ingest_callset(sub.clone()).await.unwrap();
    }
    check_deletion_cohort(&mut engine, "uncompacted");
    compact(&mut engine).await;
    check_deletion_cohort(&mut engine, "compacted");

    // Half compacted, half in the MemWAL.
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    for (i, sub) in cohort.iter().enumerate() {
        engine.ingest_callset(sub.clone()).await.unwrap();
        if i == 3 {
            compact(&mut engine).await;
        }
    }
    check_deletion_cohort(&mut engine, "mixed");
}

#[test]
fn min_gq_between_bands_is_rejected() {
    assert!(QueryPolicy::from_min_gq(25).is_err());
}

#[tokio::test]
async fn a_star_only_site_counts_reference_genotypes() {
    // REF A, ALT *: genotypes 0/0, 0/*, */*. AN 6, `*` 3.
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    for (local, genotype) in [(0, gt(0, 0)), (1, gt(0, 1)), (2, gt(1, 1))] {
        engine
            .ingest_callset(wgs(local, vec![star(genotype)], &[]))
            .await
            .unwrap();
    }
    for _ in 0..2 {
        let q = LocusQuery::at(CHR1, SITE, VariantClass::Snv);
        let an = engine.query_locus_an(&q).unwrap().an;
        assert_eq!((an.an_total_with_star, an.star_ac), (6, 3));
        compact(&mut engine).await;
    }
}

#[tokio::test]
async fn triploid_genotypes_keep_their_allele_count_after_compaction() {
    // 0/1/1 carries two copies.
    let mut triploid = gt(1, 1);
    triploid.alleles.insert(0, Some(0));
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    engine
        .ingest_callset(wgs(0, vec![snv(triploid, 50)], &[]))
        .await
        .unwrap();
    let site = uid(CHR1, SITE, b"A", b"G");
    let hot = counts(&engine, CHR1, site);
    assert_eq!(hot[0], 2);
    compact(&mut engine).await;
    assert_eq!(counts(&engine, CHR1, site), hot);
}

#[tokio::test]
async fn scores_choose_the_modality_that_called_each_locus() {
    // Exome outranks the array but only covers the site; the array also types two other loci.
    // Exome 0/1 at the site (weight 1) and array 1/1 at both others (weights 4 and 6): 1 + 8 + 12.
    let array_a = record(CHR1, 500, b"A", b"G", gt(1, 1), 50);
    let array_b = record(CHR1, 70_000, b"A", b"G", gt(1, 1), 50);
    let weights = vec![
        (uid(CHR1, SITE, b"A", b"G"), 1.0),
        (array_a.allele_uid, 4.0),
        (array_b.allele_uid, 6.0),
    ];
    let mut engine = WarptileEngine::init_in_memory(EngineConfig::default())
        .await
        .unwrap();
    // Targeted assays count only where the assay is marked as resolved.
    for positions in [vec![SITE, 500], vec![70_000]] {
        let (window, _) = WindowId::from_linear_pos(CHR1, positions[0]);
        let qc = ModalityQcState {
            resolution_pass: positions.into_iter().collect(),
            ..ModalityQcState::default()
        };
        engine.set_modality_site_qc(window, ModalitySlot::SnpArray, qc);
    }
    let wes = callset(1, 0, ModalitySlot::SrsWes, vec![snv(gt(0, 1), 50)], &[]);
    let mut array = callset(2, 0, ModalitySlot::SnpArray, vec![array_a, array_b], &[]);
    array.records.push(snv(gt(1, 1), 50));
    engine.ingest_callset(wes).await.unwrap();
    engine.ingest_callset(array).await.unwrap();
    let spec = [warptile_catalog::BatchPrsTraitSpec {
        name: "score".to_owned(),
        weights,
    }];
    for stage in ["uncompacted", "compacted"] {
        let out = engine.score_prs_batch(&spec, None).unwrap();
        assert_eq!(out.scores, vec![vec![21.0]], "{stage}");
        compact(&mut engine).await;
    }
}

#[tokio::test]
async fn sex_chromosomes_score_and_test_one_copy_per_chromosome() {
    let config = EngineConfig {
        contig_kinds: BTreeMap::from([(CHRX, ContigPloidyKind::ChrX)]),
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::init_in_memory(config).await.unwrap();
    // Two women (0/1, 0/0) and three men (1, 0 and no call): AC 2, AN 6.
    let genotypes = [
        (SexKaryotype::XX, Some(gt(0, 1))),
        (SexKaryotype::XX, Some(gt(0, 0))),
        (SexKaryotype::XY, Some(GenotypeCall::haploid(Some(1)))),
        (SexKaryotype::XY, Some(GenotypeCall::haploid(Some(0)))),
        (SexKaryotype::XY, None),
    ];
    for (local, (karyotype, genotype)) in (0_u16..).zip(genotypes) {
        engine
            .register_subject_karyotype(subject(local), karyotype)
            .unwrap();
        let records = genotype.map(|g| record(CHRX, SITE, b"A", b"G", g, 50));
        engine
            .ingest_callset(wgs(local, records.into_iter().collect(), &[]))
            .await
            .unwrap();
    }
    compact(&mut engine).await;
    let allele = uid(CHRX, SITE, b"A", b"G");
    assert_eq!(counts(&engine, CHRX, allele), [2, 6, 0, 4, 2, 0]);
    let rows = engine
        .query_region_summary(CHRX, 0, 1_000, VariantClass::Snv)
        .unwrap();
    // Hardy-Weinberg uses the two women only.
    assert_eq!(
        [rows[0].hwe_hom_ref, rows[0].hwe_het, rows[0].hwe_hom_alt],
        [1, 1, 0]
    );
    let spec = [warptile_catalog::BatchPrsTraitSpec {
        name: "score".to_owned(),
        weights: vec![(allele, 3.0)],
    }];
    let out = engine.score_prs_batch(&spec, None).unwrap();
    // The missing man is imputed as 1 copy * 2/6 = 1/3.
    assert_eq!(
        out.scores,
        vec![vec![3.0], vec![0.0], vec![3.0], vec![0.0], vec![1.0]]
    );
    assert_eq!(out.missing_genotypes, vec![0, 0, 0, 0, 1]);
    // y = 1, 2, 4, missing, 9 for x = 1, 0, 1, 0, missing: three subjects remain.
    // Sxx = 2/3, Sxy = 1/3, so beta = 1/2; AN = 2 + 2 + 1.
    let y = vec![Some(1.0), Some(2.0), Some(4.0), None, Some(9.0)];
    let sites = engine
        .gwas_linear(&[y], GwasRegion::default(), None)
        .unwrap();
    let result = sites[0].traits[0];
    assert_eq!((result.n, result.ac, result.an), (3, 2, 5));
    assert!((result.beta.unwrap() - 0.5).abs() < 1e-12);
}

#[tokio::test]
async fn shredding_removes_a_private_crossing_deletion_from_every_tile() {
    // A 20-base deletion at 65_530 reaches the second 64 kb window. Subject 0 carries one,
    // subject 1 a longer one from the same position.
    let dir = tempfile::tempdir().unwrap();
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let mut uids = Vec::new();
    for (local, len) in [(0_u16, 20_u32), (1, 40)] {
        let reference = vec![b'A'; usize::try_from(len).unwrap()];
        let rec = record(CHR1, 65_530, &reference, b"A", gt(0, 1), 50);
        let mut sub = wgs(local, vec![], &[]);
        sub.spanning_deletions.push(SpanningDeletionInterval {
            contig: CHR1,
            start_0based: 65_531,
            end_0based_excl: 65_530 + len,
            origin_allele: rec.allele_uid,
            is_hom: false,
            called_ploidy: None,
        });
        uids.push(rec.allele_uid);
        sub.records.push(rec);
        engine.ingest_callset(sub).await.unwrap();
    }
    compact(&mut engine).await;
    assert_eq!(tiles_naming(dir.path(), &uids[0]), 2);
    engine.shred_and_scrub_subject(subject(0)).await.unwrap();
    engine.flush().await.unwrap();
    engine.gc_unreferenced_objects().await.unwrap();
    assert_eq!(tiles_naming(dir.path(), &uids[0]), 0);
    assert_eq!(tiles_naming(dir.path(), &uids[1]), 2);
}

/// A store whose objects disappeared must say so instead of reporting that nobody carries anything.
#[tokio::test]
async fn missing_objects_are_errors_in_every_query() {
    let dir = tempfile::tempdir().unwrap();
    let rec = snv(gt(0, 1), 50);
    let allele = rec.allele_uid;
    let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    engine.ingest_callset(wgs(0, vec![rec], &[])).await.unwrap();
    engine
        .set_allele_consequence(allele, ConsequenceSet::of(&[ConsequenceClass::Missense]))
        .unwrap();
    compact(&mut engine).await;
    engine.flush().await.unwrap();
    drop(engine);
    remove_tiles_and_annotations(dir.path());

    let engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
        .await
        .unwrap();
    let trait_spec = BatchPrsTraitSpec {
        name: "t".to_owned(),
        weights: vec![(allele, 1.0)],
    };
    let query = LocusQuery::at(CHR1, SITE, VariantClass::Snv).with_allele(allele);
    let failures = [
        engine.query_locus_an(&query).is_err(),
        engine
            .query_region_summary(CHR1, 0, 1_000, VariantClass::Snv)
            .is_err(),
        engine
            .query_subthreshold_witnesses(CHR1, SITE, None)
            .is_err(),
        engine
            .query_alleles_by_consequence(CHR1, 0, 1_000, ConsequenceClass::Missense)
            .is_err(),
        engine
            .score_prs_batch_with(&[trait_spec], None, PrsOptions::default())
            .is_err(),
    ];
    assert_eq!(failures, [true; 5]);
}

fn remove_tiles_and_annotations(root: &std::path::Path) {
    let mut dirs = vec![root.to_path_buf()];
    while let Some(dir) = dirs.pop() {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|e| e == "wtl" || e == "ann") {
                std::fs::remove_file(path).unwrap();
            }
        }
    }
}

/// Number of `.wtl` files below `root` whose allele or boundary directory names `uid`.
fn tiles_naming(root: &std::path::Path, uid: &AlleleUid) -> usize {
    let mut count = 0;
    let mut dirs = vec![root.to_path_buf()];
    while let Some(dir) = dirs.pop() {
        for entry in std::fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else if path.extension().is_some_and(|e| e == "wtl") {
                let tile = SuperTile::decode_wire(&std::fs::read(&path).unwrap()).unwrap();
                let named = tile.alleles().iter().any(|a| a.uid == *uid)
                    || tile
                        .boundary()
                        .surrogates()
                        .iter()
                        .any(|s| s.allele_uid == *uid);
                count += usize::from(named);
            }
        }
    }
    count
}
