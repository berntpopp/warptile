//! Wave 3 (`v0.6.1`) regression tests for GitHub Issues #85 (SKAT/SKAT-O kurtosis df collapse)
//! and #84 (`meta-gene` multi-ENSG symbols, `--export-control-masks` / `IS_CONTROL=1`, bounded-RSS
//! streaming, and upfront `gene-test` covariate separation validation with named trait/covariate +
//! `--skip-failed-traits`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss,
    clippy::too_many_lines
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::process::Command;

use common::Store;

type Row = BTreeMap<String, String>;

fn read_tsv(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'))
        .map(|l| {
            header
                .iter()
                .zip(l.split('\t'))
                .map(|(k, v)| ((*k).to_owned(), v.to_owned()))
                .collect()
        })
        .collect()
}

fn run_meta_gene(args: &[&str]) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .arg("meta-gene")
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "meta-gene failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

/// Issue #85: `meta-gene` single-variant (`M = 1`) with tiny variance and large `EXCESS_4` MUST
/// satisfy `P_SKAT == P_SKATO == P_BURDEN` and `P_SKAT > 0.5`; multi-variant (`M >= 2`) with one
/// tiny-variance carrier and `q <= sum(eigenvalues)` MUST NOT collapse below `1e-3`.
#[test]
fn issue85_meta_gene_kurtosis_no_df_collapse() {
    let dir = tempfile::tempdir().unwrap();
    let sum_path = dir.path().join("c1.sumstats.tsv");
    let cov_path = dir.path().join("c1.cov.tsv");
    let out_path = dir.path().join("meta.tsv");

    let sum_tsv = "\
GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\tCHROM\tPOS\tREF\tALT\tVARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\tSE\tP\tDISPERSION\tIS_CONTROL
#COHORT_TRAIT\ttrait_b\tcase_control\t1000\t30\t970\t2000\tchr1
GENEC\tENSG00000000001\tM1\ttrait_b\tcase_control\t1000\t2000\tchr1\t100\tA\tG\tchr1:100:A:G\t1000\t30\t970\t2\t2000\t0.001\t9.0e-8\t9.0e-8\t1.0\t3333.3\t0.99976\t1.0\t0
MULTI\tENSG00000999999\tM1\ttrait_b\tcase_control\t1000\t2000\tchr1\t200\tC\tT\tchr1:200:C:T\t1000\t30\t970\t2\t2000\t0.001\t1.0e-4\t9.0e-8\t5.0\t3333.3\t0.73\t1.0\t0
MULTI\tENSG00000999999\tM1\ttrait_b\tcase_control\t1000\t2000\tchr1\t300\tG\tA\tchr1:300:G:A\t1000\t30\t970\t5\t2000\t0.0025\t0.2\t0.5\t5.0\t1.414\t0.77\t1.0\t0
";
    let cov_tsv = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";
    fs::write(&sum_path, sum_tsv).unwrap();
    fs::write(&cov_path, cov_tsv).unwrap();

    run_meta_gene(&[
        "--input",
        dir.path().join("c1").to_str().unwrap(),
        "--collapse-copies",
        "0",
        "--max-af",
        "0.05",
        "--out",
        out_path.to_str().unwrap(),
    ]);

    let rows = read_tsv(out_path.to_str().unwrap());
    let genec = rows.iter().find(|r| r["GENE"] == "GENEC").unwrap();
    let p_b: f64 = genec["P_BURDEN"].parse().unwrap();
    let p_s: f64 = genec["P_SKAT"].parse().unwrap();
    let p_o: f64 = genec["P_SKATO"].parse().unwrap();
    assert!(p_s > 0.5, "GENEC P_SKAT collapsed: {p_s}");
    assert!((p_s - p_b).abs() < 1e-5, "P_SKAT {p_s} != P_BURDEN {p_b}");
    assert!((p_o - p_b).abs() < 1e-5, "P_SKATO {p_o} != P_BURDEN {p_b}");

    let multi = rows.iter().find(|r| r["GENE"] == "MULTI").unwrap();
    let m_skat: f64 = multi["P_SKAT"].parse().unwrap();
    let m_skato: f64 = multi["P_SKATO"].parse().unwrap();
    assert!(m_skat > 0.1, "MULTI null P_SKAT collapsed: {m_skat}");
    assert!(m_skato > 0.1, "MULTI null P_SKATO collapsed: {m_skato}");
}

/// Issue #84.1: `meta-gene` handles multi-ENSG gene symbols (same `GENE`, distinct `GENE_ID`)
/// across cohorts without colliding or crashing, and remains backwards-compatible with legacy
/// files lacking `GENE_ID` / `IS_CONTROL`.
#[test]
fn issue84_1_meta_gene_multi_ensg_and_legacy_compat() {
    let dir = tempfile::tempdir().unwrap();
    let c1_sum = dir.path().join("c1.sumstats.tsv");
    let c1_cov = dir.path().join("c1.cov.tsv");
    let c2_sum = dir.path().join("c2.sumstats.tsv");
    let c2_cov = dir.path().join("c2.cov.tsv");
    let out_path = dir.path().join("meta_ensg.tsv");

    // Same symbol `GENED` with two distinct ENSG IDs sharing an overlapping variant coordinate!
    let header = "GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\tCHROM\tPOS\tREF\tALT\tVARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\tSE\tP\tDISPERSION\n";
    let body1 = format!(
        "{header}\
         GENED\tENSG00000000002\tM1\tT1\tquantitative\t500\t1000\tchr14\t30000100\tC\tA\tchr14:30000100:C:A\t500\t500\t0\t4\t1000\t0.004\t3.0\t4.0\t0.0\t0.5\t0.13\t1.0\n\
         GENED\tENSG00000000002\tM2\tT1\tquantitative\t500\t1000\tchr14\t30000214\tG\tT\tchr14:30000214:G:T\t500\t500\t0\t3\t1000\t0.003\t2.0\t3.0\t0.0\t0.58\t0.25\t1.0\n\
         GENED\tENSG00000000003\tM1\tT1\tquantitative\t500\t1000\tchr14\t30000100\tC\tA\tchr14:30000100:C:A\t500\t500\t0\t4\t1000\t0.004\t-1.5\t4.0\t0.0\t0.5\t0.45\t1.0\n"
    );
    let body2 = format!(
        "{header}\
         GENED\tENSG00000000002\tM1\tT1\tquantitative\t400\t800\tchr14\t30000100\tC\tA\tchr14:30000100:C:A\t400\t400\t0\t3\t800\t0.00375\t2.5\t3.0\t0.0\t0.58\t0.15\t1.0\n\
         GENED\tENSG00000000003\tM1\tT1\tquantitative\t400\t800\tchr14\t30000100\tC\tA\tchr14:30000100:C:A\t400\t400\t0\t2\t800\t0.0025\t-1.0\t2.5\t0.0\t0.63\t0.52\t1.0\n"
    );
    let cov_hdr = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";
    fs::write(&c1_sum, body1).unwrap();
    fs::write(&c1_cov, cov_hdr).unwrap();
    fs::write(&c2_sum, body2).unwrap();
    fs::write(&c2_cov, cov_hdr).unwrap();

    run_meta_gene(&[
        "--input",
        dir.path().join("c1").to_str().unwrap(),
        "--input",
        dir.path().join("c2").to_str().unwrap(),
        "--max-af",
        "0.05",
        "--out",
        out_path.to_str().unwrap(),
    ]);

    let rows = read_tsv(out_path.to_str().unwrap());
    let ensg1_m1 = rows
        .iter()
        .find(|r| r["GENE_ID"] == "ENSG00000000002" && r["MASK"] == "M1")
        .unwrap();
    let ensg2_m1 = rows
        .iter()
        .find(|r| r["GENE_ID"] == "ENSG00000000003" && r["MASK"] == "M1")
        .unwrap();
    assert_eq!(ensg1_m1["GENE"], "GENED");
    assert_eq!(ensg2_m1["GENE"], "GENED");
    assert!(ensg1_m1["BETA"].parse::<f64>().unwrap() > 0.0);
    assert!(ensg2_m1["BETA"].parse::<f64>().unwrap() < 0.0);
    // Only ENSG00000000002 has >= 2 masks (M1 + M2), so only it gets MASK=ALL.
    let all_rows: Vec<&Row> = rows.iter().filter(|r| r["MASK"] == "ALL").collect();
    assert_eq!(all_rows.len(), 1);
    assert_eq!(all_rows[0]["GENE_ID"], "ENSG00000000002");
}

/// Issue #84.2: `gene-test --control-mask N=synonymous_variant --export-summary --export-control-masks`
/// flags `N` with `IS_CONTROL=1`, and `meta-gene` tests `N` for calibration while excluding `N`
/// from `MASK = ALL`.
#[test]
fn issue84_2_export_control_masks_and_meta_gene_exclusion() {
    let store = Store::init(&["--plaintext"]);
    let n = 80_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for p in 0..n {
        let _ = write!(vcf, "\tS{p}");
    }
    let sites = [
        (1000_u32, "HIGH", "stop_gained"),
        (1100, "MODERATE", "missense_variant"),
        (1200, "LOW", "synonymous_variant"),
    ];
    let mut eff = String::from("CHROM\tPOS\tREF\tALT\tGENE\tGENE_ID\tIMPACT\tCONSEQUENCE\n");
    for (idx, &(pos, imp, cons)) in sites.iter().enumerate() {
        let _ = writeln!(eff, "chr1\t{pos}\tA\tG\tG1\tENSG0001\t{imp}\t{cons}");
        let _ = write!(vcf, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for p in 0..n {
            let carries = (p + idx) % 19 == 0;
            vcf.push_str(if carries { "\t0/1" } else { "\t0/0" });
        }
    }
    vcf.push('\n');
    let vcf_p = store.write("c.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_p, "--bulk-load"]);
    let eff_p = store.write("eff.tsv", &eff);
    store.run("annotate", &["--input", &eff_p]);

    let mut pheno = String::from("SAMPLE\tQT\n");
    for p in 0..n {
        let _ = writeln!(pheno, "S{p}\t{:.3}", (p as f64 * 0.37).sin());
    }
    let pheno_p = store.write("qt.tsv", &pheno);

    let sum_no_ctrl = store.path("sum_no_ctrl");
    let sum_with_ctrl = store.path("sum_with_ctrl");
    let out1 = store.path("gt1.tsv");
    let out2 = store.path("gt2.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_p,
            "--mask",
            "M1=HIGH",
            "--mask",
            "M2=MODERATE",
            "--max-af",
            "0.2",
            "--export-summary",
            &sum_no_ctrl,
            "--out",
            &out1,
        ],
    );
    let st = store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_p,
            "--mask",
            "M1=HIGH",
            "--mask",
            "M2=MODERATE",
            "--control-mask",
            "N=synonymous_variant",
            "--export-summary",
            &sum_with_ctrl,
            "--export-control-masks",
            "--max-af",
            "0.2",
            "--out",
            &out2,
        ],
    );
    assert_eq!(
        st["export_summary"]["exported_control_masks"],
        serde_json::json!(["N"])
    );
    let exported = read_tsv(&format!("{sum_with_ctrl}.sumstats.tsv"));
    assert!(
        exported
            .iter()
            .any(|r| r["MASK"] == "N" && r["IS_CONTROL"] == "1")
    );
    assert!(
        exported
            .iter()
            .filter(|r| r["MASK"] != "N")
            .all(|r| r["IS_CONTROL"] == "0")
    );

    let meta_no_ctrl = store.path("meta_no_ctrl.tsv");
    let meta_with_ctrl = store.path("meta_with_ctrl.tsv");
    run_meta_gene(&[
        "--input",
        &sum_no_ctrl,
        "--max-af",
        "0.2",
        "--out",
        &meta_no_ctrl,
    ]);
    run_meta_gene(&[
        "--input",
        &sum_with_ctrl,
        "--max-af",
        "0.2",
        "--out",
        &meta_with_ctrl,
    ]);
    let rows_base = read_tsv(&meta_no_ctrl);
    let rows_ctrl = read_tsv(&meta_with_ctrl);
    assert!(
        rows_ctrl.iter().any(|r| r["MASK"] == "N"),
        "control mask N must be tested in meta-gene"
    );
    let all_base = rows_base.iter().find(|r| r["MASK"] == "ALL").unwrap();
    let all_ctrl = rows_ctrl.iter().find(|r| r["MASK"] == "ALL").unwrap();
    assert_eq!(
        all_base["P"], all_ctrl["P"],
        "IS_CONTROL=1 mask leaked into meta-gene MASK=ALL"
    );
    assert_eq!(all_base["P_SKATO"], all_ctrl["P_SKATO"]);
}

/// Issue #84.4: `gene-test` validates null models up front, names BOTH the trait column and
/// offending covariate column on separation failure, and supports `--skip-failed-traits` so valid
/// traits in a multi-trait batch complete cleanly.
#[test]
fn issue84_4_upfront_separation_names_trait_and_covariate_and_skips_failed_traits() {
    let store = Store::init(&["--plaintext"]);
    let n = 60_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\n",
    );
    let header_end = vcf.len() - 1;
    vcf.truncate(header_end);
    for p in 0..n {
        let _ = write!(vcf, "\tS{p}");
    }
    vcf.push_str("\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT");
    for p in 0..n {
        vcf.push_str(if p % 15 == 0 { "\t0/1" } else { "\t0/0" });
    }
    vcf.push('\n');
    let vcf_p = store.write("sep.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_p, "--bulk-load"]);
    let eff_p = store.write(
        "eff.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\nchr1\t1000\tA\tG\tG1\tHIGH\n",
    );
    store.run("annotate", &["--input", &eff_p]);

    // 3 binary traits: `trait_valid` (ok), `trait_separated` (separated by numeric 0/1 `flag_covariate`:
    // all 15 subjects with `flag_covariate == 1` are controls -> 0/15 separation), `other_valid` (ok).
    let mut pheno = String::from("SAMPLE\ttrait_valid\ttrait_separated\tother_valid\n");
    let mut covar = String::from("SAMPLE\tsex\tflag_covariate\n");
    for p in 0..n {
        let t1 = usize::from(p % 3 == 0);
        let age_imp = usize::from(p < 15);
        let t2 = usize::from(p >= 15 && p % 2 == 0);
        let t3 = usize::from(p % 5 == 0);
        let sex = p % 2;
        let _ = writeln!(pheno, "S{p}\t{t1}\t{t2}\t{t3}");
        let _ = writeln!(covar, "S{p}\t{sex}\t{age_imp}");
    }
    let pheno_p = store.write("pheno.tsv", &pheno);
    let covar_p = store.write("covar.tsv", &covar);

    // 1. Without `--skip-failed-traits`: fails fast naming BOTH `trait_separated` and `flag_covariate`.
    let out_fail = store.path("fail.tsv");
    let fail = store.output(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_p,
            "--covariates",
            &covar_p,
            "--case-control",
            "--max-af",
            "0.2",
            "--out",
            &out_fail,
        ],
    );
    assert!(!fail.status.success(), "separated trait should fail");
    let stderr = String::from_utf8_lossy(&fail.stderr);
    assert!(
        stderr.contains("trait_separated"),
        "error must name trait column: {stderr}"
    );
    assert!(
        stderr.contains("flag_covariate"),
        "error must name offending covariate: {stderr}"
    );

    // 2. With `--skip-failed-traits`: skips `trait_separated` with warning and completes valid traits.
    let out_skip = store.path("skip.tsv");
    let skip_out = store.output(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_p,
            "--covariates",
            &covar_p,
            "--case-control",
            "--skip-failed-traits",
            "--max-af",
            "0.2",
            "--out",
            &out_skip,
        ],
    );
    assert!(
        skip_out.status.success(),
        "skip-failed-traits should succeed: {}",
        String::from_utf8_lossy(&skip_out.stderr)
    );
    let status: serde_json::Value = serde_json::from_slice(&skip_out.stdout).unwrap();
    let skip_err = String::from_utf8_lossy(&skip_out.stderr);
    assert!(
        skip_err.contains("trait_separated") && skip_err.contains("flag_covariate"),
        "skip warning must name trait and offending covariate: {skip_err}"
    );
    let skipped = status["skipped_traits"].as_array().unwrap();
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0]["trait"], "trait_separated");

    let rows = read_tsv(&out_skip);
    assert!(rows.iter().any(|r| r["TRAIT"] == "trait_valid"));
    assert!(rows.iter().any(|r| r["TRAIT"] == "other_valid"));
    assert!(rows.iter().all(|r| r["TRAIT"] != "trait_separated"));
}

/// Audit regression tests (#116):
/// 1. Ensembl version suffixes (`ENSG...14` vs `ENSG...15`) and legacy `.` `GENE_ID` pool cleanly
///    without splitting or over-padding `#COHORT_TRAIT` N/AN.
/// 2. Legacy 4-field `#QC_DROPPED` lines match real `ENSG` blocks so dropped variants are NOT
///    counted as monomorphic in pooled meta-AF.
#[test]
fn audit_gene_id_normalization_no_overpadding_and_legacy_qc_dropped() {
    let dir = tempfile::tempdir().unwrap();
    let header = "GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\tCHROM\tPOS\tREF\tALT\tVARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\tSE\tP\tDISPERSION\n";
    let cov_hdr = "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n";

    // Cohort 1: versioned ENSG00000000002.14 on G1, multi-ENSG M_SYM (ENSG_A), and G3 chr1:300:T:G (AC=60/1000).
    let c1_sum = format!(
        "{header}\
         #COHORT_TRAIT\tT1\tquantitative\t500\t500\t0\t1000\tchr1\n\
         G1\tENSG00000000002.14\tM1\tT1\tquantitative\t500\t1000\tchr1\t100\tA\tG\tchr1:100:A:G\t500\t500\t0\t4\t1000\t0.004\t3.0\t4.0\t0.0\t0.5\t0.13\t1.0\n\
         M_SYM\tENSG00000000001.1\tM1\tT1\tquantitative\t500\t1000\tchr1\t200\tC\tT\tchr1:200:C:T\t500\t500\t0\t4\t1000\t0.004\t2.0\t3.0\t0.0\t0.58\t0.25\t1.0\n\
         G3\tENSG00000000003\tM1\tT1\tquantitative\t500\t1000\tchr1\t300\tT\tG\tchr1:300:T:G\t500\t500\t0\t60\t1000\t0.06\t4.0\t5.0\t0.0\t0.45\t0.07\t1.0\n"
    );
    // Cohort 2: versioned ENSG00000000002.15 on G1, legacy `.` on G2, and M_SYM (ENSG_B).
    // Also legacy 4-field #QC_DROPPED on G3 (which has real ENSG in Cohort 2 via another variant).
    let c2_sum = format!(
        "{header}\
         #COHORT_TRAIT\tT1\tquantitative\t400\t400\t0\t800\tchr1\n\
         G1\tENSG00000000002.15\tM1\tT1\tquantitative\t400\t800\tchr1\t100\tA\tG\tchr1:100:A:G\t400\t400\t0\t3\t800\t0.00375\t2.5\t3.0\t0.0\t0.58\t0.15\t1.0\n\
         M_SYM\tENSG00000000002.1\tM1\tT1\tquantitative\t400\t800\tchr1\t250\tG\tA\tchr1:250:G:A\t400\t400\t0\t2\t800\t0.0025\t1.5\t2.0\t0.0\t0.71\t0.29\t1.0\n\
         G3\tENSG00000000003\tM1\tT1\tquantitative\t400\t800\tchr1\t310\tA\tC\tchr1:310:A:C\t400\t400\t0\t2\t800\t0.0025\t1.0\t2.0\t0.0\t0.71\t0.48\t1.0\n\
         #QC_DROPPED\tG3\tM1\tT1\tchr1:300:T:G\n"
    );
    // Cohort 3: legacy `.` GENE_ID on G1, and G3 variant chr1:300:T:G with AC=8/AN=100 (AF=0.08 > max_af 0.05;
    // if Cohort 2's legacy #QC_DROPPED failed to match ENSG00000000003, Cohort 2's AN=800 would dilute AF to 8/900=0.0089 <= 0.05!).
    let c3_sum = format!(
        "{header}\
         #COHORT_TRAIT\tT1\tquantitative\t50\t50\t0\t100\tchr1\n\
         G1\t.\tM1\tT1\tquantitative\t50\t100\tchr1\t100\tA\tG\tchr1:100:A:G\t50\t50\t0\t1\t100\t0.01\t0.5\t1.0\t0.0\t1.0\t0.62\t1.0\n\
         G3\tENSG00000000003\tM1\tT1\tquantitative\t50\t100\tchr1\t300\tT\tG\tchr1:300:T:G\t50\t50\t0\t8\t100\t0.08\t4.0\t5.0\t0.0\t0.45\t0.07\t1.0\n"
    );
    for (name, body) in [("c1", c1_sum), ("c2", c2_sum), ("c3", c3_sum)] {
        fs::write(dir.path().join(format!("{name}.sumstats.tsv")), body).unwrap();
        fs::write(dir.path().join(format!("{name}.cov.tsv")), cov_hdr).unwrap();
    }

    let out_path = dir.path().join("meta_audit.tsv");
    run_meta_gene(&[
        "--input",
        dir.path().join("c1").to_str().unwrap(),
        "--input",
        dir.path().join("c2").to_str().unwrap(),
        "--input",
        dir.path().join("c3").to_str().unwrap(),
        "--max-af",
        "0.05",
        "--out",
        out_path.to_str().unwrap(),
    ]);

    let rows = read_tsv(out_path.to_str().unwrap());
    // 1. G1: all 3 cohorts (versioned .14, .15, and legacy `.`) pooled into ONE row with N=950, COHORTS=3.
    let g1_rows: Vec<&Row> = rows.iter().filter(|r| r["GENE"] == "G1").collect();
    assert_eq!(
        g1_rows.len(),
        1,
        "G1 split across versions/legacy: {g1_rows:?}"
    );
    assert_eq!(g1_rows[0]["GENE_ID"], "ENSG00000000002");
    assert_eq!(g1_rows[0]["COHORTS"], "3");
    assert_eq!(g1_rows[0]["N"], "950");

    // 2. M_SYM: Cohort 1 (ENSG_1) MUST NOT be padded into ENSG_2 (and vice versa).
    let m1 = rows
        .iter()
        .find(|r| r["GENE"] == "M_SYM" && r["GENE_ID"] == "ENSG00000000001")
        .unwrap();
    let m2 = rows
        .iter()
        .find(|r| r["GENE"] == "M_SYM" && r["GENE_ID"] == "ENSG00000000002")
        .unwrap();
    // Cohort 3 had no M_SYM block so only Cohort 3 (N=50) may be padded as monomorphic -> 500+50=550 and 400+50=450.
    assert_eq!(m1["N"], "550", "Cohort 2 over-padded into ENSG_1: {m1:?}");
    assert_eq!(m2["N"], "450", "Cohort 1 over-padded into ENSG_2: {m2:?}");

    // 3. G3: legacy 4-field #QC_DROPPED in Cohort 2 prevented diluting chr1:300:T:G AF below 0.05,
    // so only chr1:310:A:C (ALLELES == 1) remains!
    let g3 = rows.iter().find(|r| r["GENE"] == "G3").unwrap();
    assert_eq!(
        g3["ALLELES"], "1",
        "legacy #QC_DROPPED failed to match ENSG block: {g3:?}"
    );
}
