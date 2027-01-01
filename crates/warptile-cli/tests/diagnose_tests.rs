//! End-to-end integration tests for `warptile diagnose`:
//! * GA4GH Phenopacket v2 JSON + HPO OBO DAG Resnik prioritization
//! * Pre-indexed `AlleleAnnotationTable` (`.wtl.ann`) + `.wann` (`--annotation`) support
//! * Axis-3 internal cohort AF/AN artifact filtering + `ClinVar` P/LP founder rescue
//! * Cis non-dropping (A-B1), capsule phase-set `PS` awareness (A-B2), `ALT/*` & `0/*` (A-B3),
//!   half-called `0/.` parent rejection (A-H1), `chrX` male / `chrM` / `chrY` (A-H2/H3),
//!   score overwrite & prune preservation (A-B9/A-H7), doubtful parents (A-M14), `<200 ms` latency.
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
1002\tCIS_DOM\tHP:0001250\tSeizure
1003\tARTIFACT_GENE\tHP:0001250\tSeizure
1004\tROH_GENE\tHP:0001250\tSeizure
";

#[test]
fn diagnose_trio_phenopacket_wtl_ann_axis3_filter_cis_rescue_and_sub200ms() {
    let store = Store::init(&["--plaintext"]);
    let mut names: Vec<String> = (0..100).map(|i| format!("CTRL{i:03}")).collect();
    names.extend([
        "FATHER".to_owned(),
        "MOTHER".to_owned(),
        "PROBAND".to_owned(),
    ]);

    let mut sex_entries: Vec<String> = (0..100)
        .map(|i| format!("CTRL{i:03}:{}", if i % 2 == 0 { "M" } else { "F" }))
        .collect();
    sex_entries.extend([
        "FATHER:M".to_owned(),
        "MOTHER:F".to_owned(),
        "PROBAND:F".to_owned(),
    ]);

    let ctrl_ref = vec!["0/0"; 100].join(" ");
    let mut lines = Vec::new();

    // 1. Causal de novo ClinVar Pathogenic + high AlphaMissense + high CADD in SCN1A (chr2:10000).
    lines.push(format!("chr2 10000 A G GT {ctrl_ref} 0/0 0/0 0/1"));

    // 2. Trio-proven compound-het IN TRANS in COMP_TRANS (chr1:50000 paternal, chr1:50200 maternal).
    lines.push(format!("chr1 50000 C T GT {ctrl_ref} 0/1 0/0 1|0"));
    lines.push(format!("chr1 50200 G A GT {ctrl_ref} 0/0 0/1 0|1"));

    // 3. A-B1: ClinVar Pathogenic dominant variant in CIS_DOM in cis with a rare neighbour:
    //    must NOT be dropped when `--include-cis` is false; falls through to `autosomal_dominant`!
    lines.push(format!("chr1 60000 A T GT {ctrl_ref} 0/1 0/0 1|0"));
    lines.push(format!("chr1 60300 C G GT {ctrl_ref} 0/1 0/0 1|0"));

    // 4. High internal-cohort artifact in ARTIFACT_GENE (non-ClinVar, present in 10 controls -> AF=5%):
    //    must be filtered out by Axis-3 internal cohort AF/AN filter!
    let mut artifact_ctrls = vec!["0/0"; 100];
    for slot in artifact_ctrls.iter_mut().take(10) {
        *slot = "0/1";
    }
    lines.push(format!(
        "chr1 70000 T C GT {} 0/0 0/0 0/1",
        artifact_ctrls.join(" ")
    ));

    // 5. A-H4: Known ClinVar Pathogenic (3-star) founder variant (AF = 3% in controls > 1%):
    //    must be RESCUED with `CLINVAR_RESCUED=yes`!
    let mut founder_ctrls = vec!["0/0"; 100];
    for slot in founder_ctrls.iter_mut().take(6) {
        *slot = "0/1";
    }
    lines.push(format!(
        "chr1 75000 G A GT {} 0/1 0/0 0/1",
        founder_ctrls.join(" ")
    ));

    // 6. ClinVar Benign variant in ARID1B (excluded by default).
    lines.push(format!("chr1 80000 G T GT {ctrl_ref} 0/1 0/0 0/1"));

    // 7. A-H1: Half-called parent `0/.` must NOT be called `de_novo`!
    lines.push(format!("chr1 85000 C A GT {ctrl_ref} 0/. 0/0 0/1"));

    // 8. A-B3: Proband `1/*` (ALT/* spanning deletion) must be called biallelic (`hom_recessive`),
    //    and `0/*` parent must count as 0 copies for de novo!
    lines.push(format!("chr1 90000 A G,* GT {ctrl_ref} 0/1 0/2 1/2"));
    lines.push(format!("chr1 95000 T C,* GT {ctrl_ref} 0/2 0/0 0/1"));

    // 9. Planted 2 Mb ROH on chr3 (1 Mb..3 Mb) with a rare homozygous missense in ROH_GENE.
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
        gts.extend(["0/1", "0/1", p_gt]);
        lines.push(format!("chr3 {pos} A G GT {}", gts.join(" ")));
        if step == 200 {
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
         chr1\t60000\tA\tT\tCIS_DOM\tmissense\t0.910\t.\t29.0\tPathogenic\t3\t0.0001\n\
         chr1\t60300\tC\tG\tCIS_DOM\tmissense\t0.400\t.\t18.0\t.\t.\t0.0001\n\
         chr1\t70000\tT\tC\tARTIFACT_GENE\tlof\t0.990\t0.95\t38.0\t.\t.\t0.00001\n\
         chr1\t75000\tG\tA\tCFTR\tlof\t.\t.\t34.0\tPathogenic\t3\t0.015\n\
         chr1\t80000\tG\tT\tARID1B\tsynonymous\t0.04\t0.01\t2.1\tBenign\t3\t0.0005\n\
         chr1\t85000\tC\tA\tHALFCALL_GENE\tmissense\t0.800\t.\t25.0\t.\t.\t0.0001\n\
         chr1\t90000\tA\tG\tSTAR_BIALLELIC\tmissense\t0.850\t.\t27.0\t.\t.\t0.0001\n\
         chr1\t95000\tT\tC\tSTAR_PARENT\tmissense\t0.850\t.\t27.0\t.\t.\t0.0001\n\
         chr3\t2005000\tC\tA\tROH_GENE\tmissense\t0.840\t0.03\t27.5\tLikely_pathogenic\t2\t0.0003\n",
    );
    let pheno_path = store.write("proband.phenopacket.json", PHENOPACKET_JSON);
    let hpo_path = store.write("genes_to_phenotype.txt", HPO_GENES_TSV);
    let ped_path = store.write("family.ped", "FAM1\tPROBAND\tFATHER\tMOTHER\t2\t2\n");
    let out_tsv = store.path("diagnose.tsv");

    // Index scores into `.wtl.ann` + diagnose.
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
    assert!(status1["filtered_by_internal_cohort"].as_u64().unwrap() >= 1);
    assert!(status1["roh_segments"].as_u64().unwrap() >= 1);

    // Run 2 without `--scores-tsv` to prove pre-indexed `.wtl.ann` + `<200 ms` total latency.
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
    let total_ms = status2["total_ms"].as_f64().unwrap();
    assert!(
        total_ms < 200.0,
        "expected total_ms < 200 ms, got {total_ms:.2} ms"
    );

    let text = fs::read_to_string(&out_tsv2).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    assert_eq!(rows[0][1], "SCN1A", "{text}");
    assert_eq!(rows[0][6], "de_novo", "{text}");
    assert!(
        rows.iter()
            .any(|r| r[1] == "COMP_TRANS" && r[6] == "compound_het_trans"),
        "{text}"
    );
    // A-B1: CIS_DOM Pathogenic dominant variant fell through instead of being dropped!
    assert!(
        rows.iter()
            .any(|r| r[1] == "CIS_DOM" && r[3] == "60000" && r[6] == "autosomal_dominant"),
        "A-B1: Pathogenic cis variant must fall through to autosomal_dominant: {text}"
    );
    // Artifact filtered, Benign excluded, CFTR founder rescued!
    assert!(!rows.iter().any(|r| r[1] == "ARTIFACT_GENE"), "{text}");
    assert!(!rows.iter().any(|r| r[1] == "ARID1B"), "{text}");
    assert!(
        rows.iter().any(|r| r[1] == "CFTR" && r[14] == "yes"),
        "A-H4: CFTR ClinVar Pathogenic founder must be rescued: {text}"
    );
    // A-H1: Half-called parent 0/. must NOT be called de_novo!
    assert!(
        rows.iter()
            .any(|r| r[1] == "HALFCALL_GENE" && r[6] != "de_novo"),
        "A-H1: half-called 0/. parent must not yield de_novo: {text}"
    );
    // A-B3: ALT/* is biallelic (`hom_recessive`), and 0/* parent allows real `de_novo`!
    assert!(
        rows.iter()
            .any(|r| r[1] == "STAR_BIALLELIC" && r[6] == "hom_recessive"),
        "A-B3: ALT/* must be classified hom_recessive: {text}"
    );
    assert!(
        rows.iter()
            .any(|r| r[1] == "STAR_PARENT" && r[6] == "de_novo"),
        "A-B3: 0/* parent must be 0 copies allowing de_novo: {text}"
    );
    assert!(
        rows.iter()
            .any(|r| r[1] == "ROH_GENE" && r[6] == "hom_in_roh" && r[18] == "yes"),
        "{text}"
    );
}

#[test]
fn diagnose_phase_sets_sex_contigs_and_doubtful_parents() {
    let store = Store::init(&["--plaintext"]);
    // Singleton male proband with:
    //  - Two het variants in DIFF_PS with DIFFERENT capsule phase sets (PS=100 vs PS=9000 -> MUST stay compound_het_possible, NOT trans!)
    //  - Two het variants in SAME_PS with SAME capsule phase set (PS=500 -> compound_het_trans!)
    //  - Male chrX 1/1 -> hemizygous_xl (NOT hom_recessive!), chrM -> mitochondrial, chrY -> y_linked.
    let vcf = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##contig=<ID=chrY,length=57227415>
##contig=<ID=chrM,length=16569>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tBOY
chr1\t10000\t.\tA\tG\t.\tPASS\t.\tGT:PS\t0|1:100
chr1\t10500\t.\tC\tT\t.\tPASS\t.\tGT:PS\t1|0:9000
chr1\t20000\t.\tA\tG\t.\tPASS\t.\tGT:PS\t0|1:500
chr1\t20500\t.\tC\tT\t.\tPASS\t.\tGT:PS\t1|0:500
chrX\t50000000\t.\tA\tG\t.\tPASS\t.\tGT:PS\t1/1:.
chrY\t15000000\t.\tC\tT\t.\tPASS\t.\tGT:PS\t1:.
chrM\t3243\t.\tA\tG\t.\tPASS\t.\tGT:PS\t1:.
";
    let vcf_path = store.write("boy.vcf", vcf);
    let sex_path = store.write("boy.sex", &sexes("BOY:M"));
    store.run("ingest", &["--input", &vcf_path, "--samples", &sex_path]);

    let scores = store.write(
        "boy.scores.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tCONSEQUENCE\tALPHAMISSENSE\tSPLICEAI\tCADD\tCLINVAR\tCLINVAR_STARS\tGNOMAD_AF\n\
         chr1\t10000\tA\tG\tDIFF_PS\tmissense\t0.85\t.\t28.0\t.\t.\t0.0001\n\
         chr1\t10500\tC\tT\tDIFF_PS\tmissense\t0.85\t.\t28.0\t.\t.\t0.0001\n\
         chr1\t20000\tA\tG\tSAME_PS\tmissense\t0.85\t.\t28.0\t.\t.\t0.0001\n\
         chr1\t20500\tC\tT\tSAME_PS\tmissense\t0.85\t.\t28.0\t.\t.\t0.0001\n\
         chrX\t50000000\tA\tG\tDMD\tlof\t.\t.\t35.0\t.\t.\t0.0001\n\
         chrY\t15000000\tC\tT\tSRY\tmissense\t0.90\t.\t30.0\t.\t.\t0.0001\n\
         chrM\t3243\tA\tG\tMT-TL1\tmissense\t.\t.\t25.0\tPathogenic\t3\t0.0001\n",
    );
    let out = store.path("boy_diag.tsv");
    store.run(
        "diagnose",
        &[
            "--proband",
            "BOY",
            "--scores-tsv",
            &scores,
            "--no-roh",
            "--out",
            &out,
        ],
    );
    let text = fs::read_to_string(&out).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    // A-B2: different phase sets (PS=100 vs PS=9000) MUST NOT be called trans!
    assert!(
        rows.iter()
            .any(|r| r[1] == "DIFF_PS" && r[6] == "compound_het_possible"),
        "A-B2: different PS must stay compound_het_possible: {text}"
    );
    assert!(
        rows.iter()
            .any(|r| r[1] == "SAME_PS" && r[6] == "compound_het_trans"),
        "A-B2: same PS opposite haplotypes must be compound_het_trans: {text}"
    );
    // A-H2 & A-H3: chrX male 1/1 -> hemizygous_xl; chrY -> y_linked; chrM -> mitochondrial.
    assert!(
        rows.iter()
            .any(|r| r[1] == "DMD" && r[6] == "hemizygous_xl"),
        "{text}"
    );
    assert!(
        rows.iter().any(|r| r[1] == "SRY" && r[6] == "y_linked"),
        "{text}"
    );
    assert!(
        rows.iter()
            .any(|r| r[1] == "MT-TL1" && r[6] == "mitochondrial"),
        "{text}"
    );
}

#[test]
fn diagnose_trio_upd_and_doubtful_parents_suppression() {
    let store = Store::init(&["--plaintext"]);
    let mut lines = Vec::new();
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
        let (dad, mom, kid) = match i % 4 {
            0 => ("1/1", "0/0", "0/0"),
            1 => ("0/0", "1/1", "1/1"),
            2 => ("0/1", "0/1", "1/1"),
            _ => ("1/1", "0/1", "0/0"),
        };
        lines.push(format!("chr15 {pos} A G GT{gts} {dad} {mom} {kid}"));
        if i == 100 {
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
        "{text}"
    );

    // A-M14: when `--no-upd` is passed on a mismatched trio (wrong parents -> high Mendelian
    // error rate), `pedigree_sanity.doubtful_parents` is STILL computed & suppresses false `de_novo`!
    let bad_store = Store::init(&["--plaintext"]);
    let mut bad_lines = Vec::new();
    for i in 1..=30_u32 {
        bad_lines.push(format!("chr1 {} A G GT 0/0 0/0 0/1", i * 10_000));
    }
    let bvcf = bad_store.write("swap.vcf", &cohort("DAD MOM KID", &bad_lines));
    let bsex = bad_store.write("swap.sex", &sexes("DAD:M MOM:F KID:F"));
    bad_store.run("ingest", &["--input", &bvcf, "--samples", &bsex]);
    let bout = bad_store.path("swap_diag.tsv");
    let bst = bad_store.run(
        "diagnose",
        &[
            "--proband",
            "KID",
            "--father",
            "DAD",
            "--mother",
            "MOM",
            "--no-roh",
            "--no-upd",
            "--out",
            &bout,
        ],
    );
    assert_eq!(bst["pedigree_sanity"]["doubtful_parents"], true, "{bst}");
    let btext = fs::read_to_string(&bout).unwrap();
    assert!(
        !btext.contains("\tde_novo\t"),
        "A-M14: doubtful parents must suppress false de_novo calls: {btext}"
    );
}

#[test]
fn diagnose_wann_annotation_column_matching_small_panel_de_novo_samesite_trans_and_exome_fallback()
{
    let store = Store::init(&["--plaintext"]);
    // 12-site small panel with 1 true de novo (must NOT trigger doubtful_parents!),
    // 1 same-site multiallelic 1/2 (must be compound_het_trans!),
    // 1 missense + synonymous pair with AF 0.005 (synonymous excluded from comp-het!),
    // and 0-star vs 3-star ClinVar Pathogenic via a real `.wann` layer (`warptile annotate`)!
    let mut lines = Vec::new();
    let names = "C1 C2 C3 C4 C5 C6 C7 C8 C9 C10 DAD MOM KID";
    // 11 Mendelian-consistent background sites on chr1.
    for i in 1..=11_u32 {
        lines.push(format!(
            "chr1 {} A G GT 0/1 0/1 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/0 0/1",
            i * 1000
        ));
    }
    // Site 12: 1 true de novo in SMALL_DN (1/12 = 8.3% > 5%, but only 1 error < 3 -> NOT doubtful!).
    lines.push("chr1 20000 A G GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1".to_owned());
    // Same-site multiallelic `1/2` in MULTIALT -> inherently `compound_het_trans`!
    lines
        .push("chr1 30000 C A,T GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/2 1/2".to_owned());
    // Missense (AF=0.005 via gnomAD_AF? No, internal: 1/10 ctrls -> wait, 2/20 = 0.1 > 0.01;
    // let's put 0 ctrls here and test synonymous exclusion: SYN_GENE has a missense + synonymous;
    // missense must NOT become compound_het_possible with the synonymous variant!).
    lines.push("chr1 40000 G A GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/0 0/1".to_owned());
    lines.push("chr1 40500 T C GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/1".to_owned());
    // 0-star Pathogenic with high gnomAD_AF=0.05 (must NOT rescue!) vs 3-star Pathogenic (DOES rescue!).
    lines.push("chr1 50000 A T GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/0 0/1".to_owned());
    lines.push("chr1 55000 G C GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/0 0/1".to_owned());
    // H3 + H4: gene-scoped VEP CSQ CLIN_SIG + LOW-impact `splice_donor_5th_base_variant` comp-het partner!
    lines.push("chr1 60000 A G GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/0 0/1".to_owned());
    lines.push("chr1 60400 C T GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/1".to_owned());
    // M4: `gnomADe_AF=0.0001` + `gnomADg_AF=0.05` -> max AF is 0.05 -> filtered out!
    lines.push("chr1 65000 T A GT 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/0 0/1 0/0 0/1".to_owned());

    let vcf_path = store.write("small.vcf", &cohort(names, &lines));
    let sex_path = store.write(
        "small.sex",
        &sexes("C1:F C2:F C3:F C4:F C5:F C6:F C7:F C8:F C9:F C10:F DAD:M MOM:F KID:F"),
    );
    store.run("ingest", &["--input", &vcf_path, "--samples", &sex_path]);

    // Build a real `.wann` annotation layer with misleading `SpliceAI_pred_DP_AG=42` (position!)
    // + real `SpliceAI_pred_DS_AG=0.85`, misleading `gnomAD_AC=500` + real `gnomAD_AF=0.0001`,
    // and `CLNSIG` + `CLNREVSTAT` (0-star vs 3-star)!
    let vep_vcf = store.write(
        "vep_wann.vcf",
        "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|CLIN_SIG\">
##INFO=<ID=SpliceAI_pred_DP_AG,Number=A,Type=Float,Description=\"SpliceAI delta position\">
##INFO=<ID=SpliceAI_pred_DS_AG,Number=A,Type=Float,Description=\"SpliceAI delta score AG\">
##INFO=<ID=SpliceAI_pred_DS_DL,Number=A,Type=Float,Description=\"SpliceAI delta score DL\">
##INFO=<ID=gnomAD_AC,Number=A,Type=Float,Description=\"gnomAD allele count\">
##INFO=<ID=gnomADe_AF,Number=A,Type=Float,Description=\"gnomAD exome allele frequency\">
##INFO=<ID=gnomADg_AF,Number=A,Type=Float,Description=\"gnomAD genome allele frequency\">
##INFO=<ID=CLNSIGCONF,Number=A,Type=String,Description=\"ClinVar conflicting details\">
##INFO=<ID=CLNREVSTAT,Number=A,Type=String,Description=\"ClinVar review status\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t20000\t.\tA\tG\t.\t.\tSpliceAI_pred_DP_AG=42;SpliceAI_pred_DS_AG=0.12;SpliceAI_pred_DS_DL=0.88;gnomAD_AC=500;gnomADe_AF=0.0001;CSQ=G|missense_variant|MODERATE|SMALL_DN|E1|
chr1\t30000\t.\tC\tA,T\t.\t.\tgnomADe_AF=0.0001,0.0001;CSQ=A|missense_variant|MODERATE|MULTIALT|E2|,T|missense_variant|MODERATE|MULTIALT|E2|
chr1\t40000\t.\tG\tA\t.\t.\tgnomADe_AF=0.0001;CSQ=A|missense_variant|MODERATE|SYN_GENE|E3|
chr1\t40500\t.\tT\tC\t.\t.\tgnomADe_AF=0.0001;CSQ=C|synonymous_variant|LOW|SYN_GENE|E3|
chr1\t50000\t.\tA\tT\t.\t.\tgnomADe_AF=0.05;CLNSIGCONF=Pathogenic(1);CLNREVSTAT=no_assertion_criteria_provided;CSQ=T|missense_variant|MODERATE|ZERO_STAR|E4|pathogenic
chr1\t55000\t.\tG\tC\t.\t.\tgnomADe_AF=0.05;CLNREVSTAT=reviewed_by_expert_panel;CSQ=C|missense_variant|MODERATE|THREE_STAR|E5|pathogenic
chr1\t60000\t.\tA\tG\t.\t.\tgnomADe_AF=0.0001;CSQ=G|missense_variant|MODERATE|SPLICE5_GENE|E6|
chr1\t60400\t.\tC\tT\t.\t.\tgnomADe_AF=0.0001;CSQ=T|splice_donor_5th_base_variant|LOW|SPLICE5_GENE|E6|
chr1\t65000\t.\tT\tA\t.\t.\tgnomADe_AF=0.0001;gnomADg_AF=0.05;CSQ=A|missense_variant|MODERATE|MAXAF_GENE|E7|
",
    );
    store.run(
        "annotate",
        &[
            "--input",
            &vep_vcf,
            "--name",
            "vep_clin",
            "--fields",
            "SpliceAI_pred_DP_AG,SpliceAI_pred_DS_AG,SpliceAI_pred_DS_DL,gnomAD_AC,gnomADe_AF,gnomADg_AF",
            "--text-fields",
            "CLNSIGCONF,CLIN_SIG,CLNREVSTAT",
        ],
    );

    // Run `diagnose --annotation vep_clin --roh-preset exome` on this 13-sample (<20) store:
    // must gracefully fall back to unweighted ROH instead of failing!
    let out = store.path("wann_diag.tsv");
    let st = store.run(
        "diagnose",
        &[
            "--proband",
            "KID",
            "--father",
            "DAD",
            "--mother",
            "MOM",
            "--annotation",
            "vep_clin",
            "--roh-preset",
            "exome",
            "--out",
            &out,
        ],
    );
    assert_eq!(st["pedigree_sanity"]["doubtful_parents"], false, "{st}");
    let text = fs::read_to_string(&out).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    // H2 + H4: SMALL_DN kept as de_novo with SpliceAI=0.880 (NOT DP=42!), gnomAD_AF=0.0001 (NOT AC=500!).
    let dn = rows.iter().find(|r| r[1] == "SMALL_DN").unwrap();
    assert_eq!(dn[6], "de_novo", "{text}");
    assert_eq!(dn[16], "0.880", "must take max SpliceAI DS, not DP: {text}");
    // Same-site 1/2 multiallelic -> compound_het_trans!
    assert!(
        rows.iter()
            .any(|r| r[1] == "MULTIALT" && r[6] == "compound_het_trans"),
        "same-site 1/2 must be compound_het_trans: {text}"
    );
    // H5: SYN_GENE missense must NOT pair with synonymous variant into compound-het!
    let syn_mis = rows
        .iter()
        .find(|r| r[1] == "SYN_GENE" && r[3] == "40000")
        .unwrap();
    assert_eq!(syn_mis[6], "autosomal_dominant", "{text}");
    // H3: 0-star Pathogenic must NOT rescue high gnomAD_AF, while 3-star Pathogenic DOES rescue!
    assert!(
        !rows.iter().any(|r| r[1] == "ZERO_STAR"),
        "0-star Pathogenic must not bypass gnomAD AF filter: {text}"
    );
    assert!(
        rows.iter().any(|r| r[1] == "THREE_STAR" && r[14] == "yes"),
        "H3: gene-scoped CSQ CLIN_SIG + 3-star expert-panel Pathogenic must rescue: {text}"
    );
    // H4: LOW-impact `splice_donor_5th_base_variant` must stay eligible for compound-het!
    assert!(
        rows.iter()
            .any(|r| r[1] == "SPLICE5_GENE" && r[6] == "compound_het_trans"),
        "H4: splice_donor_5th_base_variant must pair in compound_het_trans: {text}"
    );
    // M4: max across gnomADe_AF (0.0001) and gnomADg_AF (0.05) filters out MAXAF_GENE!
    assert!(
        !rows.iter().any(|r| r[1] == "MAXAF_GENE"),
        "M4: max across gnomADe_AF & gnomADg_AF must filter MAXAF_GENE: {text}"
    );
}

#[test]
fn a_heterozygous_variant_on_x_of_a_woman_is_not_autosomal() {
    let store = Store::init(&["--plaintext"]);
    // The first one is in the PAR, which is inherited like an autosome.
    let vcf = "##fileformat=VCFv4.2\n##contig=<ID=chrX,length=156040895>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tGIRL\n\
         chrX\t1000000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n\
         chrX\t50000000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n";
    let vcf = store.write("girl.vcf", vcf);
    let sex = store.write("girl.sex", &sexes("GIRL:F"));
    store.run("ingest", &["--input", &vcf, "--samples", &sex]);
    let scores = store.write(
        "girl.scores.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tCONSEQUENCE\n\
         chrX\t1000000\tA\tG\tPAR_GENE\tlof\nchrX\t50000000\tA\tG\tDMD\tlof\n",
    );
    let out = store.path("girl.tsv");
    let args = ["--proband", "GIRL", "--scores-tsv", &scores, "--no-roh"];
    store.run("diagnose", &[&args[..], &["--out", &out]].concat());
    let text = fs::read_to_string(&out).unwrap();
    for (gene, label) in [
        ("PAR_GENE", "autosomal_dominant"),
        ("DMD", "heterozygous_xl"),
    ] {
        let mut rows = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
        let row = rows.find(|r| r[1] == gene).unwrap();
        assert_eq!(row[6], label, "{text}");
    }
}
