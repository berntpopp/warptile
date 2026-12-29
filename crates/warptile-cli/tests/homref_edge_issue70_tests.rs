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
