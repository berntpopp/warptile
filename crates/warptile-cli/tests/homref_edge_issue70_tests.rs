//! Edge-case regression tests for Issue #70 (`--assume-hom-ref`):
//! - B1: 2-modality precedence (in both orders, window + single-locus paths)
//! - H1: absent vs explicit `./.` (`Band0Uncallable`) on WAL + compacted tiles
//! - H2: multi-part tile (`>= 2` parts) parity between `query_locus_an` and `query_region_summary`
//! - M5: boundary-overlapping deletion REF span vs `--assume-hom-ref-bed`
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::process::Command;

use warptile_catalog::{AssumeHomRef, EngineConfig, LocusQuery, WarptileEngine};
use warptile_core::{
    ContigId, ModalitySlot, PrecedenceOrder, SubjectStripeId, VariantClass, WindowId,
};

struct Store(tempfile::TempDir);

impl Store {
    fn new() -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run("init", &["--plaintext"]);
        s
    }

    fn path(&self, name: &str) -> String {
        self.0.path().join(name).display().to_string()
    }

    fn write(&self, name: &str, text: &str) -> String {
        let p = self.0.path().join(name);
        std::fs::write(&p, text).unwrap();
        p.display().to_string()
    }

    fn run(&self, command: &str, args: &[&str]) {
        let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{command} {args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }

    fn run_with_env(&self, env_key: &str, env_val: &str, command: &str, args: &[&str]) {
        let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
            .env(env_key, env_val)
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap();
        assert!(
            out.status.success(),
            "{command} {args:?}: {}",
            String::from_utf8_lossy(&out.stderr)
        );
    }
}

#[tokio::test]
#[allow(clippy::too_many_lines)]
async fn issue70_b1_h1_h2_m5_precedence_explicit_missing_multipart_and_boundary_indel() {
    // B1 + H1 + M5 test store:
    // - S00: ingested in SRS_WGS (no variant at pos 1000 -> absent) AND SRS_WES (0/1 at pos 1000,
    //   and a 4-bp boundary deletion at pos 999 -> 0-based [998, 1002) overlapping BED [1000, 1200)).
    // - S01: explicit `./.` at pos 1000 (`Band0Uncallable`) -> MUST stay missing under `--assume-hom-ref`.
    // - S02: absent at pos 1000 (only carries a variant at pos 2000) -> MUST be promoted to 0/0.
    let store = Store::new();
    let hdr = "##fileformat=VCFv4.3\n\
               ##contig=<ID=chr1,length=240000000>\n\
               ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
               ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n";
    let s0_wgs = store.write(
        "s0_wgs.vcf",
        &format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS00\n\
             chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n"
        ),
    );
    let s0_exome = store.write(
        "s0_wes.vcf",
        &format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS00\n\
             chr1\t999\t.\tACGT\tA\t50\tPASS\t.\tGT:GQ\t0/1:50\n\
             chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50\n"
        ),
    );
    let s1 = store.write(
        "s1.vcf",
        &format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS01\n\
             chr1\t1000\t.\tA\t<NON_REF>\t.\tPASS\tEND=1000\tGT:GQ\t./.:0\n\
             chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n"
        ),
    );
    let s2 = store.write(
        "s2.vcf",
        &format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS02\n\
             chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n"
        ),
    );
    for (vcf, modality, subj) in [
        (&s0_wgs, "srs-wgs", "1"),
        (&s0_exome, "srs-wes", "1"),
        (&s1, "srs-wgs", "2"),
        (&s2, "srs-wgs", "3"),
    ] {
        store.run(
            "ingest",
            &[
                "--input",
                vcf,
                "--subject-id",
                subj,
                "--modality",
                modality,
                "--plaintext",
            ],
        );
    }

    let order_wgs_top = PrecedenceOrder([
        ModalitySlot::SrsWgs,
        ModalitySlot::SrsWes,
        ModalitySlot::HiFiWgs,
        ModalitySlot::OntWgs,
        ModalitySlot::TargetedAmplicon,
        ModalitySlot::SnpArray,
        ModalitySlot::DeNovoAssembly,
        ModalitySlot::GraphGiraffe,
    ]);
    let order_exome_top = PrecedenceOrder([
        ModalitySlot::SrsWes,
        ModalitySlot::SrsWgs,
        ModalitySlot::HiFiWgs,
        ModalitySlot::OntWgs,
        ModalitySlot::TargetedAmplicon,
        ModalitySlot::SnpArray,
        ModalitySlot::DeNovoAssembly,
        ModalitySlot::GraphGiraffe,
    ]);

    for compacted in [false, true] {
        if compacted {
            store.run("compact", &["--plaintext"]);
        }
        let mut engine =
            WarptileEngine::open_existing(&store.path("store"), EngineConfig::default())
                .await
                .unwrap();
        engine.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));

        // B1 + H1 on window summary (`query_region_summary`):
        // At 1-based pos 1000 (0-based 999):
        // - S00 is 0/1 in SRS_WES (NOT overwritten by absent SRS_WGS -> AC=1)
        // - S01 is explicit `./.` -> stays missing (NOT promoted to 0/0)
        // - S02 is absent -> promoted to 0/0
        // => callable_subjects == 2 (S00, S02), AN == 4, AC == 1.
        let sum = engine
            .query_region_summary(ContigId(1), 990, 1_100, VariantClass::Snv)
            .unwrap();
        let snv = sum.iter().find(|r| r.pos_0based == 999).unwrap();
        assert_eq!(
            (snv.ac, snv.an_non_star, snv.callable_subjects),
            (1, 4, 2),
            "compacted={compacted}: B1+H1 failed on region summary: {snv:?}"
        );

        // B1 + H1 on single-locus (`query_locus_an`) in BOTH precedence orders.
        for order in [order_wgs_top, order_exome_top] {
            let loc = engine
                .query_locus_an(&LocusQuery {
                    contig: ContigId(1),
                    pos_0based: 999,
                    allele: Some(snv.allele_uid),
                    class: VariantClass::Snv,
                    precedence: Some(order),
                })
                .unwrap();
            assert_eq!(
                (loc.ac, loc.an.an_non_star, loc.an.callable_subjects),
                (1, 4, 2),
                "compacted={compacted} order={order:?}: B1+H1 failed on query_locus_an: {loc:?}"
            );
        }

        // M5: Boundary-overlapping deletion at 0-based pos 998 (`REF="ACGT"`, span [998, 1002))
        // with target BED [1000, 1200) -> anchor 998 < 1000, but REF overlaps [1000, 1002)!
        // Must promote absent S01 & S02 -> callable_subjects == 3, AN == 6, AC == 1.
        let mut bed_targets = BTreeMap::new();
        bed_targets.insert(ContigId(1), vec![(1_000_u32, 1_200_u32)]);
        engine.set_assume_hom_ref(Some(AssumeHomRef::with_targets(bed_targets)));
        let sum_indel = engine
            .query_region_summary(ContigId(1), 990, 1_100, VariantClass::SmallIndel)
            .unwrap();
        let del = sum_indel.iter().find(|r| r.pos_0based == 998).unwrap();
        assert_eq!(
            (del.ac, del.an_non_star, del.callable_subjects),
            (1, 6, 3),
            "compacted={compacted}: M5 boundary deletion failed on region summary: {del:?}"
        );
        let loc_del = engine
            .query_locus_an(&LocusQuery {
                contig: ContigId(1),
                pos_0based: 998,
                allele: Some(del.allele_uid),
                class: VariantClass::SmallIndel,
                precedence: Some(order_wgs_top),
            })
            .unwrap();
        assert_eq!(
            (
                loc_del.ac,
                loc_del.an.an_non_star,
                loc_del.an.callable_subjects
            ),
            (1, 6, 3),
            "compacted={compacted}: M5 boundary deletion failed on query_locus_an: {loc_del:?}"
        );
    }

    // H2: Multi-part tile (>= 2 parts in one stripe window) via `WARPTILE_TEST_PART_BYTES=1`:
    // Batch 1 ingests 8 samples, Batch 2 ingests 2 samples -> 2 disjoint tile parts.
    // Verify `query_locus_an` equals `query_region_summary` (zero double-counting across parts).
    let mp_store = Store::new();
    for (batch_idx, range, carrier, start_id) in [
        (1, 0..8_usize, 0_usize, "1"),
        (2, 8..10_usize, 8_usize, "9"),
    ] {
        let mut list = String::new();
        for s in range {
            let name = format!("P{s:02}");
            let mut vcf =
                format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n");
            if s == carrier {
                let _ = writeln!(vcf, "chr1\t5000\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50");
            }
            let _ = writeln!(vcf, "chr1\t6000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50");
            let p = mp_store.write(&format!("{name}.vcf"), &vcf);
            let _ = writeln!(list, "{p}");
        }
        let list_path = mp_store.write(&format!("b{batch_idx}.list"), &list);
        mp_store.run_with_env(
            "WARPTILE_TEST_PART_BYTES",
            "1",
            "ingest",
            &[
                "--input-list",
                &list_path,
                "--subject-id",
                start_id,
                "--plaintext",
            ],
        );
    }

    let mut mp_engine =
        WarptileEngine::open_existing(&mp_store.path("store"), EngineConfig::default())
            .await
            .unwrap();
    let win = WindowId::from_linear_pos(ContigId(1), 4_999).0;
    let sref = mp_engine
        .partitions()
        .tile_stripe_ref(win, SubjectStripeId(0))
        .expect("compacted tile must exist");
    assert!(
        !sref.parts.is_empty(),
        "expected >= 2 tile parts for H2 regression test"
    );

    mp_engine.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));
    let mp_sum = mp_engine
        .query_region_summary(ContigId(1), 4_900, 5_100, VariantClass::Snv)
        .unwrap();
    let mp_site = mp_sum.iter().find(|r| r.pos_0based == 4_999).unwrap();
    let mp_loc = mp_engine
        .query_locus_an(&LocusQuery {
            contig: ContigId(1),
            pos_0based: 4_999,
            allele: Some(mp_site.allele_uid),
            class: VariantClass::Snv,
            precedence: None,
        })
        .unwrap();
    assert_eq!(mp_site.ac, 2);
    assert_eq!(mp_site.an_non_star, 20);
    assert_eq!(mp_site.callable_subjects, 10);
    assert_eq!(
        (
            mp_loc.ac,
            mp_loc.an.an_non_star,
            mp_loc.an.callable_subjects
        ),
        (mp_site.ac, mp_site.an_non_star, mp_site.callable_subjects),
        "H2: multi-part query_locus_an must equal region summary without double-counting"
    );
}

#[tokio::test]
#[allow(clippy::too_many_lines)]
async fn issue70_round2_h1_star_multipart_h2_own_missing_and_m1_per_allele_two_stripe() {
    let hdr = "##fileformat=VCFv4.3\n\
               ##contig=<ID=chr1,length=240000000>\n\
               ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
               ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n";

    // H-1 + H-2: 2-part tile (`WARPTILE_TEST_PART_BYTES=1`) with:
    // - Batch 1 (8 samples, older part):
    //   * P00: explicit `*` (`0/1` on `ALT=*` at pos 5000)
    //   * P01: inferred `*` (upstream deletion at pos 4995 `ACGTACGTAA->A` spanning pos 5000)
    //   * P02: `0/1` on `A->G` at pos 5000
    //   * P03: multi-record own-missing at pos 7000 (`0/1` on `A->G`, explicit `./.` on `A->T`)
    //   * P04: `0/1` on `A->T` at pos 7000
    // - Batch 2 (2 samples, newer part): NO `*` at pos 5000, NO `A->T` at pos 7000!
    let mp = Store::new();
    let mut b1 = String::new();
    for s in 0..8_usize {
        let name = format!("P{s:02}");
        let mut vcf =
            format!("{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n");
        if s == 0 {
            let _ = writeln!(vcf, "chr1\t5000\t.\tA\t*\t50\tPASS\t.\tGT:GQ\t0/1:50");
        }
        if s == 1 {
            let _ = writeln!(
                vcf,
                "chr1\t4995\t.\tACGTACGTAA\tA\t50\tPASS\t.\tGT:GQ\t0/1:50"
            );
        }
        if s == 2 {
            let _ = writeln!(vcf, "chr1\t5000\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50");
        }
        if s == 3 {
            let _ = writeln!(vcf, "chr1\t7000\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50");
            let _ = writeln!(vcf, "chr1\t7000\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t./.:0");
        }
        if s == 4 {
            let _ = writeln!(vcf, "chr1\t7000\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t0/1:50");
        }
        let _ = writeln!(vcf, "chr1\t9000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50");
        let p = mp.write(&format!("{name}.vcf"), &vcf);
        let _ = writeln!(b1, "{p}");
    }
    let b1_list = mp.write("b1.list", &b1);
    mp.run_with_env(
        "WARPTILE_TEST_PART_BYTES",
        "1",
        "ingest",
        &["--input-list", &b1_list, "--subject-id", "1", "--plaintext"],
    );

    // Check single-part compacted first (H-2 on single-part tile):
    {
        let mut eng = WarptileEngine::open_existing(&mp.path("store"), EngineConfig::default())
            .await
            .unwrap();
        eng.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));
        let sum = eng
            .query_region_summary(ContigId(1), 6_990, 7_010, VariantClass::Snv)
            .unwrap();
        assert_eq!(sum.len(), 2);
        for site in &sum {
            let loc = eng
                .query_locus_an(&LocusQuery {
                    contig: ContigId(1),
                    pos_0based: site.pos_0based,
                    allele: Some(site.allele_uid),
                    class: VariantClass::Snv,
                    precedence: None,
                })
                .unwrap();
            assert_eq!(
                (loc.ac, loc.an.an_non_star, loc.an.callable_subjects),
                (site.ac, site.an_non_star, site.callable_subjects),
                "H-2 single-part parity failed: site={site:?} loc={loc:?}"
            );
        }
        assert!(
            sum.iter().any(|r| r.callable_subjects == 7),
            "H-2: P03 own-missing must stay missing (callable=7): {sum:?}"
        );
    }

    // Add Batch 2 (2 samples, NO `*` and NO own-missing) -> creates 2-part tile!
    let mut b2 = String::new();
    for s in 8..10_usize {
        let name = format!("P{s:02}");
        let vcf = format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{name}\n\
             chr1\t9000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n"
        );
        let p = mp.write(&format!("{name}.vcf"), &vcf);
        let _ = writeln!(b2, "{p}");
    }
    let b2_list = mp.write("b2.list", &b2);
    mp.run_with_env(
        "WARPTILE_TEST_PART_BYTES",
        "1",
        "ingest",
        &["--input-list", &b2_list, "--subject-id", "9", "--plaintext"],
    );

    let mut mp_eng = WarptileEngine::open_existing(&mp.path("store"), EngineConfig::default())
        .await
        .unwrap();
    let win = WindowId::from_linear_pos(ContigId(1), 4_999).0;
    let sref = mp_eng
        .partitions()
        .tile_stripe_ref(win, SubjectStripeId(0))
        .expect("2-part tile must exist");
    assert!(!sref.parts.is_empty(), "expected >= 2 tile parts");
    mp_eng.set_assume_hom_ref(Some(AssumeHomRef::genome_wide()));

    // H-1: explicit `*` (P00) + inferred `*` (P01) in older part MUST survive merge with newer part!
    let sum_star = mp_eng
        .query_region_summary(ContigId(1), 4_998, 5_002, VariantClass::Snv)
        .unwrap();
    let site_5000 = sum_star.iter().find(|r| r.pos_0based == 4_999).unwrap();
    assert_eq!(
        site_5000.star_ac, 2,
        "H-1: expected 2 star copies (explicit P00 + inferred P01): {site_5000:?}"
    );
    let loc_5000 = mp_eng
        .query_locus_an(&LocusQuery {
            contig: ContigId(1),
            pos_0based: 4_999,
            allele: Some(site_5000.allele_uid),
            class: VariantClass::Snv,
            precedence: None,
        })
        .unwrap();
    assert_eq!(
        (
            loc_5000.ac,
            loc_5000.an.star_ac,
            loc_5000.an.an_non_star,
            loc_5000.an.callable_subjects,
        ),
        (
            site_5000.ac,
            site_5000.star_ac,
            site_5000.an_non_star,
            site_5000.callable_subjects,
        ),
        "H-1: 2-part query_locus_an lost star evidence from older part"
    );

    // H-2 on 2-part tile: P03 own-missing on A->T must stay missing (callable=9 of 10)!
    let sum_7000 = mp_eng
        .query_region_summary(ContigId(1), 6_990, 7_010, VariantClass::Snv)
        .unwrap();
    assert!(
        sum_7000.iter().any(|r| r.callable_subjects == 9),
        "H-2: 2-part P03 own-missing must stay missing (callable=9): {sum_7000:?}"
    );
    for site in &sum_7000 {
        let loc = mp_eng
            .query_locus_an(&LocusQuery {
                contig: ContigId(1),
                pos_0based: site.pos_0based,
                allele: Some(site.allele_uid),
                class: VariantClass::Snv,
                precedence: None,
            })
            .unwrap();
        assert_eq!(
            (loc.ac, loc.an.an_non_star, loc.an.callable_subjects),
            (site.ac, site.an_non_star, site.callable_subjects),
            "H-2: 2-part own-missing parity failed: site={site:?} loc={loc:?}"
        );
    }

    // M-1: Shared position (1-based 999 -> 0-based 998) with BOTH an outside-target SNV (`A->G`)
    // AND a boundary-overlapping 4-bp deletion (`ACGT->A`, span [998, 1002) overlapping BED
    // [1000, 1200)), across TWO stripes (stripe 0: subject 1; stripe 1: subject 65_537 who has
    // NEITHER allele at pos 999). Also check H-2 WAL own-missing before compaction!
    let s2 = Store::new();
    let v_stripe0 = s2.write(
        "stripe0.vcf",
        &format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\n\
             chr1\t999\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50\n\
             chr1\t999\t.\tACGT\tA\t50\tPASS\t.\tGT:GQ\t0/1:50\n\
             chr1\t7000\t.\tA\tG\t50\tPASS\t.\tGT:GQ\t0/1:50\n\
             chr1\t7000\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t./.:0\n"
        ),
    );
    let v_stripe1 = s2.write(
        "stripe1.vcf",
        &format!(
            "{hdr}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\
             chr1\t2000\t.\tC\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n\
             chr1\t7000\t.\tA\tT\t50\tPASS\t.\tGT:GQ\t0/1:50\n"
        ),
    );
    s2.run(
        "ingest",
        &["--input", &v_stripe0, "--subject-id", "1", "--plaintext"],
    );
    s2.run(
        "ingest",
        &[
            "--input",
            &v_stripe1,
            "--subject-id",
            "65537",
            "--plaintext",
        ],
    );

    for compacted in [false, true] {
        if compacted {
            s2.run("compact", &["--plaintext"]);
        }
        let mut eng = WarptileEngine::open_existing(&s2.path("store"), EngineConfig::default())
            .await
            .unwrap();
        let mut targets = BTreeMap::new();
        targets.insert(ContigId(1), vec![(1_000_u32, 1_200_u32), (6_990, 7_010)]);
        eng.set_assume_hom_ref(Some(AssumeHomRef::with_targets(targets)));

        let sum = eng
            .query_region_summary(ContigId(1), 995, 1_005, VariantClass::Snv)
            .unwrap();
        assert_eq!(sum.len(), 2, "compacted={compacted}: {sum:?}");
        let snv = sum
            .iter()
            .find(|r| r.allele_uid.anchor_sort_key[8..12] == 1_u32.to_be_bytes())
            .expect("SNV at 998");
        let del = sum
            .iter()
            .find(|r| r.allele_uid.anchor_sort_key[8..12] == 4_u32.to_be_bytes())
            .expect("4-bp deletion at 998");
        assert_eq!(
            (snv.ac, snv.an_non_star, snv.callable_subjects),
            (1, 2, 1),
            "M-1 compacted={compacted}: outside-target SNV must NOT be promoted: {snv:?}"
        );
        assert_eq!(
            (del.ac, del.an_non_star, del.callable_subjects),
            (1, 4, 2),
            "M-1 compacted={compacted}: boundary deletion must promote stripe 1 too: {del:?}"
        );
        for site in [snv, del] {
            let loc = eng
                .query_locus_an(&LocusQuery {
                    contig: ContigId(1),
                    pos_0based: 998,
                    allele: Some(site.allele_uid),
                    class: VariantClass::Snv,
                    precedence: None,
                })
                .unwrap();
            assert_eq!(
                (loc.ac, loc.an.an_non_star, loc.an.callable_subjects),
                (site.ac, site.an_non_star, site.callable_subjects),
                "M-1 compacted={compacted}: scan vs query_locus_an mismatch: {site:?} vs {loc:?}"
            );
        }

        let sum_own = eng
            .query_region_summary(ContigId(1), 6_995, 7_005, VariantClass::Snv)
            .unwrap();
        assert!(
            sum_own.iter().any(|r| r.callable_subjects == 1),
            "H-2 compacted={compacted}: S0 own-missing must stay missing (callable=1): {sum_own:?}"
        );
        for site in &sum_own {
            let loc = eng
                .query_locus_an(&LocusQuery {
                    contig: ContigId(1),
                    pos_0based: site.pos_0based,
                    allele: Some(site.allele_uid),
                    class: VariantClass::Snv,
                    precedence: None,
                })
                .unwrap();
            assert_eq!(
                (loc.ac, loc.an.an_non_star, loc.an.callable_subjects),
                (site.ac, site.an_non_star, site.callable_subjects),
                "H-2 compacted={compacted}: own-missing scan vs locus mismatch"
            );
        }
    }
}
