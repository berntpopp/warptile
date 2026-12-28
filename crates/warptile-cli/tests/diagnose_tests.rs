//! End-to-end integration tests for `warptile diagnose`:
//! * GA4GH Phenopacket v2 JSON + HPO IC gene prioritization
//! * Pre-indexed `AlleleAnnotationTable` (`.wtl.ann`: `AlphaMissense` / `SpliceAI` / CADD v1.7 / `ClinVar`)
//! * Axis-3 internal cohort AF/AN artifact filtering
//! * Phased compound-het (`trans` vs `cis`), `de novo`, `ROH`, and `UPD` evaluation in `<200 ms`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::Store;
use common::trios::{cohort, sexes};

const PHENOPACKET_JSON: &str = r#"{
  "id": "case-dravet-001",
  "subject": { "id": "PROBAND" },
  "phenotypicFeatures": [
    { "type": { "id": "HP:0001250", "label": "Seizure" } },
    { "type": { "id": "HP:0002376", "label": "Developmental regression" } },
    { "type": { "id": "HP:0002069", "label": "Bilateral tonic-clonic seizure" } }
  ]
}"#;

const HPO_GENES_TSV: &str = "\
#ncbi_gene_id\tgene_symbol\thpo_id\thpo_name
6323\tSCN1A\tHP:0001250\tSeizure
6323\tSCN1A\tHP:0002376\tDevelopmental regression
6323\tSCN1A\tHP:0002069\tBilateral tonic-clonic seizure
57492\tARID1B\tHP:0001250\tSeizure
1001\tCOMP_TRANS\tHP:0001250\tSeizure
1001\tCOMP_TRANS\tHP:0002376\tDevelopmental regression
1002\tCOMP_CIS\tHP:0001250\tSeizure
1003\tARTIFACT_GENE\tHP:0001250\tSeizure
1004\tROH_GENE\tHP:0001250\tSeizure
";

#[test]
fn diagnose_trio_phenopacket_wtl_ann_axis3_filter_compound_het_and_sub200ms() {
    let store = Store::init(&["--plaintext"]);
    // 100 background controls + FATHER + MOTHER + PROBAND (103 samples total).
    let mut names: Vec<String> = (0..100).map(|i| format!("CTRL{i:03}")).collect();
    names.push("FATHER".to_owned());
    names.push("MOTHER".to_owned());
    names.push("PROBAND".to_owned());

    let mut sex_entries: Vec<String> = (0..100)
        .map(|i| format!("CTRL{i:03}:{}", if i % 2 == 0 { "M" } else { "F" }))
        .collect();
    sex_entries.push("FATHER:M".to_owned());
    sex_entries.push("MOTHER:F".to_owned());
    sex_entries.push("PROBAND:F".to_owned());

    let ctrl_ref = vec!["0/0"; 100].join(" ");
    let mut lines = Vec::new();

    // 1. Causal de novo ClinVar Pathogenic + high AlphaMissense + high CADD in SCN1A (chr2:10000).
    lines.push(format!("chr2 10000 A G GT {ctrl_ref} 0/0 0/0 0/1"));

    // 2. Phased & trio-proven compound-het IN TRANS in COMP_TRANS (chr1:50000 paternal, chr1:50200 maternal).
    lines.push(format!("chr1 50000 C T GT {ctrl_ref} 0/1 0/0 1|0"));
    lines.push(format!("chr1 50200 G A GT {ctrl_ref} 0/0 0/1 0|1"));

    // 3. Compound-het IN CIS in COMP_CIS (both paternal -> must be excluded by default).
    lines.push(format!("chr1 60000 A T GT {ctrl_ref} 0/1 0/0 1|0"));
    lines.push(format!("chr1 60300 C G GT {ctrl_ref} 0/1 0/0 1|0"));

    // 4. High internal-cohort artifact in ARTIFACT_GENE (present in 10 of 100 controls -> AF ~ 0.05 > 0.01):
    //    must be filtered out by Axis-3 internal cohort AF/AN filter even with high CADD!
    let mut artifact_ctrls = vec!["0/0"; 100];
    for slot in artifact_ctrls.iter_mut().take(10) {
        *slot = "0/1";
    }
    lines.push(format!(
        "chr1 70000 T C GT {} 0/0 0/0 0/1",
        artifact_ctrls.join(" ")
    ));

    // 5. Benign inherited variant in ARID1B (demoted strongly).
    lines.push(format!("chr1 80000 G T GT {ctrl_ref} 0/1 0/0 0/1"));

    // 6. Planted 2 Mb ROH on chr3 (1 Mb..3 Mb) with a rare homozygous missense in ROH_GENE inside it.
    for step in 100..=300_u32 {
        let pos = step * 10_000;
        let mut gts = Vec::with_capacity(103);
        for c in 0..100 {
            gts.push(match (c + step as usize) % 4 {
                0 => "0/0",
                1 | 2 => "0/1",
                _ => "1/1",
            });
        }
        let p_gt = if step % 2 == 0 { "1/1" } else { "0/0" };
        gts.push("0/1");
        gts.push("0/1");
        gts.push(p_gt);
        lines.push(format!("chr3 {pos} A G GT {}", gts.join(" ")));
        if step == 200 {
            // Rare hom-alt variant in ROH_GENE inside the chr3 ROH (chr3:2005000, coordinate-sorted).
            lines.push(format!("chr3 2005000 C A GT {ctrl_ref} 0/1 0/1 1/1"));
        }
    }

    let vcf_path = store.write("cohort.vcf", &cohort(&names.join(" "), &lines));
    let map_path = store.write("samples.tsv", &sexes(&sex_entries.join(" ")));
    store.run("ingest", &["--input", &vcf_path, "--samples", &map_path]);

    let scores_tsv = store.write(
        "scores.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tCONSEQUENCE\tALPHAMISSENSE\tSPLICEAI\tCADD\tCLINVAR\tCLINVAR_STARS\tGNOMAD_AF\n\
         chr2\t10000\tA\tG\tSCN1A\tmissense\t0.962\t0.02\t31.5\tPathogenic\t3\t0.00001\n\
         chr1\t50000\tC\tT\tCOMP_TRANS\tlof\t.\t0.85\t34.0\tLikely_pathogenic\t2\t0.0002\n\
         chr1\t50200\tG\tA\tCOMP_TRANS\tmissense\t0.880\t0.05\t28.2\t.\t.\t0.0004\n\
         chr1\t60000\tA\tT\tCOMP_CIS\tmissense\t0.910\t.\t29.0\t.\t.\t0.0001\n\
         chr1\t60300\tC\tG\tCOMP_CIS\tmissense\t0.900\t.\t28.5\t.\t.\t0.0001\n\
         chr1\t70000\tT\tC\tARTIFACT_GENE\tlof\t0.990\t0.95\t38.0\tPathogenic\t2\t0.00001\n\
         chr1\t80000\tG\tT\tARID1B\tsynonymous\t0.04\t0.01\t2.1\tBenign\t3\t0.0005\n\
         chr3\t2005000\tC\tA\tROH_GENE\tmissense\t0.840\t0.03\t27.5\tLikely_pathogenic\t2\t0.0003\n",
    );
    let pheno_path = store.write("proband.phenopacket.json", PHENOPACKET_JSON);
    let hpo_path = store.write("genes_to_phenotype.txt", HPO_GENES_TSV);
    let ped_path = store.write("family.ped", "FAM1\tPROBAND\tFATHER\tMOTHER\t2\t2\n");
    let out_tsv = store.path("diagnose.tsv");

    // Run 1: index clinical scores directly into `.wtl.ann` AlleleAnnotationTable + diagnose!
    let status1 = store.run(
        "diagnose",
        &[
            "--phenopacket",
            &pheno_path,
            "--hpo-genes",
            &hpo_path,
            "--pedigree",
            &ped_path,
            "--scores-tsv",
            &scores_tsv,
            "--index-scores",
            "--out",
            &out_tsv,
        ],
    );
    assert_eq!(status1["proband"], "PROBAND");
    assert_eq!(status1["father"], "FATHER");
    assert_eq!(status1["mother"], "MOTHER");
    assert_eq!(status1["phenopacket_hpo_terms"], 3);
    assert!(
        status1["filtered_by_internal_cohort"].as_u64().unwrap() >= 1,
        "Axis-3 internal cohort filter must remove ARTIFACT_GENE: {status1}"
    );
    assert!(
        status1["roh_segments"].as_u64().unwrap() >= 1,
        "expected chr3 ROH segment: {status1}"
    );
    assert!(status1["f_roh"].as_f64().unwrap() > 0.5);

    // Run 2: WITHOUT `--scores-tsv` — proves pre-indexed `.wtl.ann` AlleleAnnotationTable works
    // and checks `<200 ms` proband evaluation latency!
    let out_tsv2 = store.path("diagnose_cached.tsv");
    let status2 = store.run(
        "diagnose",
        &[
            "--phenopacket",
            &pheno_path,
            "--hpo-genes",
            &hpo_path,
            "--pedigree",
            &ped_path,
            "--out",
            &out_tsv2,
        ],
    );
    let diag_ms = status2["diagnose_ms"].as_f64().unwrap();
    assert!(
        diag_ms < 200.0,
        "expected diagnose_ms < 200 ms per proband, got {diag_ms:.2} ms"
    );

    let text = fs::read_to_string(&out_tsv2).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert!(!rows.is_empty(), "expected ranked candidates: {text}");
    // Rank 1 must be SCN1A de novo Pathogenic with full HPO match (1.000).
    assert_eq!(rows[0][1], "SCN1A", "{text}");
    assert_eq!(rows[0][6], "de_novo", "{text}");
    assert_eq!(rows[0][13], "Pathogenic", "{text}");
    assert_eq!(rows[0][19], "1.000", "{text}");

    // COMP_TRANS must appear as `compound_het_trans`; COMP_CIS and ARTIFACT_GENE must be absent.
    assert!(
        rows.iter()
            .any(|r| r[1] == "COMP_TRANS" && r[6] == "compound_het_trans"),
        "expected compound_het_trans in COMP_TRANS: {text}"
    );
    assert!(
        !rows.iter().any(|r| r[1] == "COMP_CIS"),
        "COMP_CIS must be excluded when --include-cis is false: {text}"
    );
    assert!(
        !rows.iter().any(|r| r[1] == "ARTIFACT_GENE"),
        "ARTIFACT_GENE must be filtered by Axis-3 internal cohort AF: {text}"
    );

    // ROH_GENE homozygous variant inside chr3 ROH must be classified as `hom_in_roh` with IN_ROH=yes.
    assert!(
        rows.iter()
            .any(|r| r[1] == "ROH_GENE" && r[6] == "hom_in_roh" && r[17] == "yes"),
        "expected hom_in_roh for ROH_GENE: {text}"
    );
}

#[test]
fn diagnose_trio_upd_isodisomy_boost() {
    let store = Store::init(&["--plaintext"]);
    let mut lines = Vec::new();
    // 25 controls + FATHER + MOTHER + CHILD on chr15 (1..12 Mb): child has maternal isodisomy
    // across chr15 (impossible paternal sites where father=1/1, mother=0/0, child=0/0 or father=0/0, mother=1/1, child=1/1).
    let mut names: Vec<String> = (0..25).map(|i| format!("C{i:02}")).collect();
    names.extend(["DAD".to_owned(), "MOM".to_owned(), "KID".to_owned()]);
    let mut sex_list: Vec<String> = (0..25).map(|i| format!("C{i:02}:F")).collect();
    sex_list.extend(["DAD:M".to_owned(), "MOM:F".to_owned(), "KID:F".to_owned()]);

    let ctrl_zeros = vec!["0/0"; 25].join(" ");
    for i in 1..=200_u32 {
        let pos = i * 50_000;
        let mut gts = String::new();
        for c in 0..25 {
            let gt = match (c + i as usize) % 3 {
                0 => "0/0",
                1 => "0/1",
                _ => "1/1",
            };
            let _ = write!(gts, " {gt}");
        }
        // Maternal isodisomy signature across 10 Mb on chr15.
        let (dad, mom, kid) = match i % 4 {
            0 => ("1/1", "0/0", "0/0"),
            1 => ("0/0", "1/1", "1/1"),
            2 => ("0/1", "0/1", "1/1"),
            _ => ("1/1", "0/1", "0/0"),
        };
        lines.push(format!("chr15 {pos} A G GT{gts} {dad} {mom} {kid}"));
        if i == 100 {
            // Rare recessive causal variant in UBE3A (chr15:5025000): mother het, father hom-ref, child hom-alt (mat UPD)!
            lines.push(format!("chr15 5025000 C T GT {ctrl_zeros} 0/0 0/1 1/1"));
        }
    }

    let vcf_path = store.write("upd.vcf", &cohort(&names.join(" "), &lines));
    let map_path = store.write("upd.samples", &sexes(&sex_list.join(" ")));
    store.run("ingest", &["--input", &vcf_path, "--samples", &map_path]);
    let scores = store.write(
        "upd.scores.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tCONSEQUENCE\tALPHAMISSENSE\tSPLICEAI\tCADD\tCLINVAR\tCLINVAR_STARS\tGNOMAD_AF\n\
         chr15\t5025000\tC\tT\tUBE3A\tlof\t.\t.\t35.0\tPathogenic\t3\t0.00005\n",
    );
    let out = store.path("upd_diag.tsv");
    let status = store.run(
        "diagnose",
        &[
            "--proband",
            "KID",
            "--father",
            "DAD",
            "--mother",
            "MOM",
            "--scores-tsv",
            &scores,
            "--no-roh",
            "--out",
            &out,
        ],
    );
    assert!(status["upd_segments"].as_u64().unwrap() >= 1, "{status}");
    let text = fs::read_to_string(&out).unwrap();
    assert!(
        text.contains("UBE3A\tchr15\t5025000\tC\tT\thom_in_upd") && text.contains("mat_isodisomy"),
        "expected maternal isodisomy boost on UBE3A: {text}"
    );
}
