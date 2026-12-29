//! End-to-end tests for federated rare-variant meta-analysis:
//! `warptile gene-test --export-summary` + `warptile meta-gene` pooled-vs-federated parity,
//! zero-patient-data verification, and `BRaVa` / `MetaSTAARlite` format compatibility.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::process::Command;

use common::Store;

type Row = BTreeMap<String, String>;

fn noise(seed: usize) -> f64 {
    let s = seed as f64;
    ((s * 12.9898).sin() * 43_758.545).fract().abs()
}

/// Deterministic cohort slice `[start..start + count)` from a 600-person population with 2 genes:
/// - `GENE_SIG`: 4 rare causal variants (variants 0..3; variant 0 shared, variant 1 private to A,
///   variant 2 private to B, variant 3 shared).
/// - `GENE_NULL`: 3 rare null variants shared across cohorts.
fn build_cohort_store(start: usize, count: usize, include_cohort_indicator: bool) -> Store {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for p in start..(start + count) {
        let _ = write!(vcf, "\tSAMPLE_{p}");
    }
    let positions: [(u32, &str, &str, f64); 7] = [
        (1_000, "GENE_SIG", "HIGH", 30.0),
        (1_100, "GENE_SIG", "HIGH", 28.0),
        (1_200, "GENE_SIG", "HIGH", 26.0),
        (1_300, "GENE_SIG", "HIGH", 25.0),
        (20_000, "GENE_NULL", "HIGH", 5.0),
        (20_100, "GENE_NULL", "HIGH", 4.0),
        (20_200, "GENE_NULL", "HIGH", 3.0),
    ];
    let mut effects = String::from("CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCADD\n");
    let mut causal_load = vec![0.0_f64; count];
    for (v_idx, &(pos, gene, impact, cadd)) in positions.iter().enumerate() {
        let _ = writeln!(effects, "chr1\t{pos}\tA\tG\t{gene}\t{impact}\t{cadd}");
        let _ = write!(vcf, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for (local, p) in (start..(start + count)).enumerate() {
            let carries = match v_idx {
                0 => p % 37 == 0,
                1 => p < 300 && p % 29 == 1,
                2 => p >= 300 && p % 31 == 2,
                3 => p % 41 == 3,
                4 => p % 43 == 4,
                5 => p % 47 == 5,
                _ => p % 53 == 6,
            };
            if carries {
                vcf.push_str("\t0/1");
                if gene == "GENE_SIG" {
                    causal_load[local] += 1.0;
                }
            } else {
                vcf.push_str("\t0/0");
            }
        }
    }
    vcf.push('\n');
    let vcf_path = store.write("cohort.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);
    let eff_path = store.write("effects.tsv", &effects);
    store.run("annotate", &["--input", &eff_path, "--fields", "CADD"]);

    let mut pheno = String::from("SAMPLE\tqt\tcc\n");
    let mut covar = String::from("SAMPLE\tcohort\n");
    for (local, p) in (start..(start + count)).enumerate() {
        let cohort_shift = if p < 300 { 0.0 } else { 0.5 };
        // Gaussian-like zero-mean noise via Box-Muller from deterministic uniform hashes.
        let u1 = noise(p * 13 + 7).clamp(1e-4, 0.9999);
        let u2 = noise(p * 17 + 19);
        let eps = (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos();
        let qt = cohort_shift + 1.8 * causal_load[local] + eps;
        let cc = u8::from(1.8 * causal_load[local] + eps > 0.8);
        let _ = writeln!(pheno, "SAMPLE_{p}\t{qt:.6}\t{cc}");
        let _ = writeln!(covar, "SAMPLE_{p}\t{}", u8::from(p >= 300));
    }
    store.write("pheno.tsv", &pheno);
    if include_cohort_indicator {
        store.write("covar.tsv", &covar);
    }
    store
}

fn read_tsv(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').map(str::to_owned));
    let header: Vec<String> = lines.next().unwrap().collect();
    lines
        .map(|cells| header.iter().cloned().zip(cells).collect())
        .collect()
}

fn run_meta_gene(args: &[&str]) -> serde_json::Value {
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .arg("meta-gene")
        .args(args)
        .output()
        .unwrap();
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "meta-gene {args:?}: {err}");
    serde_json::from_slice(&out.stdout).unwrap()
}

fn find_gene<'a>(rows: &'a [Row], gene: &str) -> &'a Row {
    rows.iter().find(|r| r["GENE"] == gene).unwrap()
}

fn first_two_cols(store: &Store, name: &str) -> String {
    let body = fs::read_to_string(store.path("pheno.tsv"))
        .unwrap()
        .lines()
        .map(|l| {
            let mut c = l.split('\t');
            format!("{}\t{}", c.next().unwrap(), c.next().unwrap())
        })
        .collect::<Vec<_>>()
        .join("\n");
    store.write(name, &body)
}

#[test]
fn federated_meta_gene_matches_pooled_cohort_and_leaks_zero_patient_ids() {
    let cohort_a = build_cohort_store(0, 300, false);
    let cohort_b = build_cohort_store(300, 300, false);
    let pooled = build_cohort_store(0, 600, true);

    let (sum_a, sum_b) = (cohort_a.path("cohort_a"), cohort_b.path("cohort_b"));
    let (out_a, out_b) = (cohort_a.path("genes_a.tsv"), cohort_b.path("genes_b.tsv"));
    let qt_a = first_two_cols(&cohort_a, "qt_a.tsv");
    let qt_b = first_two_cols(&cohort_b, "qt_b.tsv");
    let qt_pool = first_two_cols(&pooled, "qt_pool.tsv");

    for (store, qt, sum, out) in [
        (&cohort_a, &qt_a, &sum_a, &out_a),
        (&cohort_b, &qt_b, &sum_b, &out_b),
    ] {
        let st = store.run(
            "gene-test",
            &[
                "--phenotypes",
                qt,
                "--mask",
                "lof=HIGH",
                "--max-af",
                "0.05",
                "--skat-o",
                "--staar-weights",
                "CADD",
                "--export-summary",
                sum,
                "--out",
                out,
            ],
        );
        assert!(st["export_summary"]["blocks"].as_u64().unwrap() >= 2);
        for suffix in [".sumstats.tsv", ".cov.tsv"] {
            let content = fs::read_to_string(format!("{sum}{suffix}")).unwrap();
            assert!(!content.contains("SAMPLE_"), "patient ID leaked");
        }
    }

    let meta_out = pooled.path("meta.tsv");
    let meta_status = run_meta_gene(&[
        "--input",
        &sum_a,
        "--input",
        &sum_b,
        "--max-af",
        "0.05",
        "--collapse-copies",
        "0",
        "--staar-o",
        "--out",
        &meta_out,
    ]);
    assert_eq!(meta_status["cohorts"], 2);
    assert_eq!(meta_status["gene_masks_tested"], 2);

    let pool_out = pooled.path("pooled.tsv");
    let cov_pool = pooled.path("covar.tsv");
    pooled.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_pool,
            "--covariates",
            &cov_pool,
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.05",
            "--skat-o",
            "--staar-weights",
            "CADD",
            "--out",
            &pool_out,
        ],
    );

    let meta_rows = read_tsv(&meta_out);
    let pool_rows = read_tsv(&pool_out);
    let m_sig = find_gene(&meta_rows, "GENE_SIG");
    let p_sig = find_gene(&pool_rows, "GENE_SIG");
    assert_eq!(
        (&m_sig["COHORTS"], &m_sig["ALLELES"], &m_sig["N"]),
        (&"2".to_owned(), &"4".to_owned(), &"600".to_owned())
    );
    let parse = |row: &Row, col: &str| row[col].parse::<f64>().unwrap();
    assert!(parse(m_sig, "P_BURDEN") < 1e-10 && parse(p_sig, "P_BURDEN") < 1e-10);
    assert!(parse(m_sig, "P_SKAT") < 1e-8 && parse(p_sig, "P_SKAT") < 1e-8);
    assert!(parse(m_sig, "P_SKATO") < 1e-8 && parse(p_sig, "P_SKATO") < 1e-8);
    let (m_beta, p_beta) = (parse(m_sig, "BETA"), parse(p_sig, "BETA"));
    assert!((m_beta - p_beta).abs() / p_beta.abs() < 0.15);
    assert!(parse(m_sig, "P_STAAR_O") < 1e-8);

    let (m_null_p, p_null_p) = (
        parse(find_gene(&meta_rows, "GENE_NULL"), "P_SKAT"),
        parse(find_gene(&pool_rows, "GENE_NULL"), "P_SKAT"),
    );
    assert!(m_null_p > 0.05 && p_null_p > 0.05);
    assert!(
        (m_null_p - p_null_p).abs() < 0.15,
        "meta={m_null_p} pooled={p_null_p}"
    );
}

#[test]
fn meta_gene_accepts_brava_metastaarlite_column_aliases_and_requires_cov_by_default() {
    let dir = tempfile::tempdir().unwrap();
    let c1 = dir.path().join("brava_c1.tsv");
    let c2 = dir.path().join("brava_c2.tsv");
    let out = dir.path().join("brava_meta.tsv");
    fs::write(
        &c1,
        "GROUP\tMASK\tPHENO\tCHR\tBP\tNEA\tEA\tN\tAC_Allele2\tAN\tTstat\tvarT\n\
         PCSK9\tpLoF\tLDL\tchr1\t55039974\tG\tA\t10000\t18\t20000\t-8.5\t16.0\n\
         PCSK9\tpLoF\tLDL\tchr1\t55046549\tC\tT\t10000\t12\t20000\t-6.0\t11.0\n",
    )
    .unwrap();
    fs::write(
        &c2,
        "GROUP\tMASK\tPHENO\tCHR\tBP\tNEA\tEA\tN\tAC_Allele2\tAN\tTstat\tvarT\n\
         PCSK9\tpLoF\tLDL\tchr1\t55039974\tG\tA\t15000\t24\t30000\t-10.2\t22.0\n\
         PCSK9\tpLoF\tLDL\tchr1\t55046549\tC\tT\t15000\t15\t30000\t-7.1\t14.0\n",
    )
    .unwrap();
    // Without companion `.cov.tsv` AND without `--assume-independent`, meta-gene MUST fail (#35 B-H4).
    let fail = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .arg("meta-gene")
        .args([
            "--input",
            c1.to_str().unwrap(),
            "--input",
            c2.to_str().unwrap(),
            "--max-af",
            "0.05",
            "--out",
            out.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(
        !fail.status.success(),
        "missing .cov.tsv must fail by default"
    );

    // With explicit `--assume-independent`, succeeds cleanly.
    let status = run_meta_gene(&[
        "--input",
        c1.to_str().unwrap(),
        "--input",
        c2.to_str().unwrap(),
        "--assume-independent",
        "--max-af",
        "0.05",
        "--out",
        out.to_str().unwrap(),
    ]);
    assert_eq!(status["cohorts"], 2);
    let rows = read_tsv(out.to_str().unwrap());
    assert_eq!(rows.len(), 1);
    let r = &rows[0];
    assert_eq!(r["GENE"], "PCSK9");
    assert_eq!(r["N"], "25000");
    let p_burden: f64 = r["P_BURDEN"].parse().unwrap();
    let p_skato: f64 = r["P_SKATO"].parse().unwrap();
    assert!(p_burden < 1e-4 && p_skato < 2e-4, "{r:?}");
}

fn col_by_index(store: &Store, name: &str, col: usize) -> String {
    let body = fs::read_to_string(store.path("pheno.tsv"))
        .unwrap()
        .lines()
        .map(|l| {
            let cells: Vec<&str> = l.split('\t').collect();
            format!("{}\t{}", cells[0], cells[col])
        })
        .collect::<Vec<_>>()
        .join("\n");
    store.write(name, &body)
}

#[test]
#[allow(clippy::too_many_lines)]
fn federated_meta_gene_exact_binary_parity_export_min_mac_and_mixed_trait_rejection() {
    let cohort_a = build_cohort_store(0, 300, false);
    let cohort_b = build_cohort_store(300, 300, false);
    let pooled = build_cohort_store(0, 600, true);

    let (cc_a, cc_b, cc_pool) = (
        col_by_index(&cohort_a, "cc_a.tsv", 2),
        col_by_index(&cohort_b, "cc_b.tsv", 2),
        col_by_index(&pooled, "cc_pool.tsv", 2),
    );
    let (sum_a, sum_b) = (cohort_a.path("cc_sum_a"), cohort_b.path("cc_sum_b"));
    let (out_a, out_b) = (cohort_a.path("cc_out_a.tsv"), cohort_b.path("cc_out_b.tsv"));
    for (store, cc, sum, out) in [
        (&cohort_a, &cc_a, &sum_a, &out_a),
        (&cohort_b, &cc_b, &sum_b, &out_b),
    ] {
        store.run(
            "gene-test",
            &[
                "--phenotypes",
                cc,
                "--case-control",
                "--spa",
                "--mask",
                "lof=HIGH",
                "--max-af",
                "0.1",
                "--export-summary",
                sum,
                "--out",
                out,
            ],
        );
    }

    let meta_out = pooled.path("cc_meta.tsv");
    run_meta_gene(&[
        "--input", &sum_a, "--input", &sum_b, "--max-af", "0.1", "--out", &meta_out,
    ]);
    let pool_out = pooled.path("cc_pool_out.tsv");
    let cov_pool = pooled.path("covar.tsv");
    pooled.run(
        "gene-test",
        &[
            "--phenotypes",
            &cc_pool,
            "--covariates",
            &cov_pool,
            "--case-control",
            "--spa",
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.1",
            "--skat-o",
            "--out",
            &pool_out,
        ],
    );
    // Verify binary case-control federated meta-analysis tracks stratified pooled binary gene-test.
    let meta_rows = read_tsv(&meta_out);
    let pool_rows = read_tsv(&pool_out);
    let m_sig = find_gene(&meta_rows, "GENE_SIG");
    let p_sig = find_gene(&pool_rows, "GENE_SIG");
    for col in ["P_BURDEN", "P_SKAT", "P_SKATO"] {
        let (mv, pv): (f64, f64) = (m_sig[col].parse().unwrap(), p_sig[col].parse().unwrap());
        assert!(
            mv < 1e-4 && pv < 1e-4,
            "GENE_SIG {col}: meta={mv} pooled={pv}"
        );
    }
    let m_null = find_gene(&meta_rows, "GENE_NULL");
    let p_null = find_gene(&pool_rows, "GENE_NULL");
    let (mn, pn): (f64, f64) = (
        m_null["P_SKAT"].parse().unwrap(),
        p_null["P_SKAT"].parse().unwrap(),
    );
    assert!(
        mn > 0.05 && pn > 0.05 && (mn - pn).abs() < 0.2,
        "null: {mn} vs {pn}"
    );

    // Verify `--export-min-mac 9` pre-collapses rare variants in `.sumstats.tsv` (#35 B-H5).
    let mac_prefix = cohort_a.path("mac_collapse");
    let mac_out = cohort_a.path("mac_out.tsv");
    cohort_a.run(
        "gene-test",
        &[
            "--phenotypes",
            &cc_a,
            "--case-control",
            "--mask",
            "lof=HIGH",
            "--export-summary",
            &mac_prefix,
            "--export-min-mac",
            "9",
            "--out",
            &mac_out,
        ],
    );
    let mac_rows = read_tsv(&format!("{mac_prefix}.sumstats.tsv"));
    assert!(
        mac_rows
            .iter()
            .any(|r| r["REF"] == "COLLAPSED" && r["ALT"] == "MAC9" && r["POS"] == "0"),
        "expected collapsed super-marker with sentinel POS=0 in {mac_rows:?}"
    );

    // Verify `meta-gene` rejects mixing quantitative and case-control summaries (#35 Part B M7).
    let qt_a = first_two_cols(&cohort_a, "qt_mix.tsv");
    let qt_prefix = cohort_a.path("qt_sum_mix");
    let qt_out = cohort_a.path("qt_out_mix.tsv");
    cohort_a.run(
        "gene-test",
        &[
            "--phenotypes",
            &qt_a,
            "--mask",
            "lof=HIGH",
            "--export-summary",
            &qt_prefix,
            "--out",
            &qt_out,
        ],
    );
    // Align trait name so both land in the same `(gene, mask, trait)` group with mismatched types.
    let qt_sum_path = format!("{qt_prefix}.sumstats.tsv");
    let qt_cov_path = format!("{qt_prefix}.cov.tsv");
    let rewritten = fs::read_to_string(&qt_sum_path)
        .unwrap()
        .replace("\tqt\t", "\tcc\t");
    fs::write(&qt_sum_path, rewritten).unwrap();
    let rewritten_cov = fs::read_to_string(&qt_cov_path)
        .unwrap()
        .replace("\tqt\t", "\tcc\t");
    fs::write(&qt_cov_path, rewritten_cov).unwrap();
    let mix_out = pooled.path("mix_fail.tsv");
    let mix_fail = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .arg("meta-gene")
        .args(["--input", &qt_prefix, "--input", &sum_b, "--out", &mix_out])
        .output()
        .unwrap();
    assert!(
        !mix_fail.status.success(),
        "mixing quantitative and case-control summaries must fail"
    );

    // `#65 H5`: A per-chromosome summary file scoped to `chr2` must NOT inflate `N`/`AN` for
    // `chr1` genes when passed alongside `chr1` inputs.
    let chr2_prefix = pooled.path("chr2_only");
    fs::write(
        format!("{chr2_prefix}.sumstats.tsv"),
        "GENE\tGENE_ID\tMASK\tTRAIT\tTRAIT_TYPE\tCOHORT_N\tCOHORT_AN\tCHROM\tPOS\tREF\tALT\t\
         VARIANT_ID\tN\tN_CASES\tN_CONTROLS\tAC\tAN\tAF\tSCORE\tVAR\tEXCESS_4\tSE\tP\tDISPERSION\n\
         #COHORT_TRAIT\tcc\tcase_control\t5000\t1000\t4000\t10000\tchr2\n",
    )
    .unwrap();
    fs::write(
        format!("{chr2_prefix}.cov.tsv"),
        "GENE\tGENE_ID\tMASK\tTRAIT\tVAR1\tVAR2\tCOV\n",
    )
    .unwrap();
    let scoped_out = pooled.path("scoped_meta.tsv");
    let scoped_ok = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .arg("meta-gene")
        .args([
            "--input",
            &sum_a,
            "--input",
            &sum_b,
            "--input",
            &chr2_prefix,
            "--out",
            &scoped_out,
        ])
        .output()
        .unwrap();
    assert!(
        scoped_ok.status.success(),
        "scoped meta-gene failed: {}",
        String::from_utf8_lossy(&scoped_ok.stderr)
    );
    let scoped_rows = read_tsv(&scoped_out);
    let scoped_sig = find_gene(&scoped_rows, "GENE_SIG");
    assert_eq!(scoped_sig["N"], m_sig["N"], "chr2 file inflated chr1 N!");
    assert_eq!(
        scoped_sig["COHORTS"], m_sig["COHORTS"],
        "chr2 file inflated chr1 COHORTS!"
    );
}
