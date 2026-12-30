//! End-to-end regression tests for Wave 3 (`v0.6.1`) Issue #82.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines,
    clippy::cast_precision_loss
)]

use std::fmt::Write as _;
use std::fs;
use std::path::Path;
use std::process::Command;

use serde_json::Value;

fn run_ok(args: &[&str]) -> String {
    let out = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "warptile {args:?} failed:\nstdout: {}\nstderr: {}",
        String::from_utf8_lossy(&out.stdout),
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

fn run_store(store: &str, cmd: &str, extra: &[&str]) -> String {
    let mut args = vec![cmd, "--store", store, "--plaintext"];
    args.extend_from_slice(extra);
    run_ok(&args)
}

fn run_store_json(store: &str, cmd: &str, extra: &[&str]) -> Value {
    serde_json::from_str(&run_store(store, cmd, extra)).expect("valid JSON output")
}

fn init_and_ingest(store: &Path, vcf: &Path, samples_tsv: Option<&Path>) {
    let s = store.to_str().unwrap();
    run_store(s, "init", &["--coord-system", "GRCh38"]);
    let mut args = vec!["--input", vcf.to_str().unwrap()];
    if let Some(sp) = samples_tsv {
        args.extend(["--samples", sp.to_str().unwrap()]);
    }
    run_store(s, "ingest", &args);
}

/// `#82.1`: In a 2-cohort store (200 total samples: 180 `big` + 20 `small`), a variant with
/// 3 het carriers in `small` has subset AF = 3/40 = 0.075 (> 0.05) while whole-store AF =
/// 3/400 = 0.0075 (< 0.05). `gene-test --samples small --max-af 0.05` MUST exclude it.
#[test]
fn gene_test_max_af_uses_tested_subset_not_whole_store() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("store");
    let vcf_path = dir.path().join("cohorts.vcf");
    let samples_path = dir.path().join("samples.tsv");
    let pheno_path = dir.path().join("pheno.tsv");
    let ann_path = dir.path().join("ann.tsv");
    let out_005 = dir.path().join("gene_005.tsv");
    let out_010 = dir.path().join("gene_010.tsv");

    let (n_big, n_small) = (180_usize, 20_usize);
    let total = n_big + n_small;
    let mut header_samples = Vec::with_capacity(total);
    let mut samples_tsv = String::from("sample\tsubject_id\tsex\tcohort\n");
    let mut pheno_tsv = String::from("sample\ttrait\n");
    for i in 0..n_big {
        let name = format!("BIG_{i:03}");
        let _ = writeln!(samples_tsv, "{name}\t{}\tF\tbig", i + 1);
        let _ = writeln!(pheno_tsv, "{name}\t{:.3}", (i % 7) as f64 * 0.1);
        header_samples.push(name);
    }
    for i in 0..n_small {
        let name = format!("SM_{i:02}");
        let _ = writeln!(samples_tsv, "{name}\t{}\tF\tsmall", n_big + i + 1);
        let _ = writeln!(pheno_tsv, "{name}\t{:.3}", (i % 5) as f64 * 0.5 + 1.0);
        header_samples.push(name);
    }
    fs::write(&samples_path, &samples_tsv).unwrap();
    fs::write(&pheno_path, &pheno_tsv).unwrap();

    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=5000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for name in &header_samples {
        let _ = write!(vcf, "\t{name}");
    }
    vcf.push('\n');
    // Variant 1: 3 hets in `small` (subset AF = 0.075; store AF = 0.0075).
    vcf.push_str("chr1\t10000\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
    for i in 0..total {
        let gt = if (n_big..n_big + 3).contains(&i) {
            "0/1:40"
        } else {
            "0/0:40"
        };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');
    // Variant 2: 1 het in `small` (subset AF = 0.025; store AF = 0.0025).
    vcf.push_str("chr1\t10100\t.\tC\tT\t50\tPASS\t.\tGT:GQ");
    for i in 0..total {
        let gt = if i == n_big + 5 { "0/1:40" } else { "0/0:40" };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');
    fs::write(&vcf_path, &vcf).unwrap();

    init_and_ingest(&store, &vcf_path, Some(&samples_path));
    let s = store.to_str().unwrap();
    let big_list = (0..n_big)
        .map(|i| format!("BIG_{i:03}"))
        .collect::<Vec<_>>()
        .join(",");
    let small_list = (0..n_small)
        .map(|i| format!("SM_{i:02}"))
        .collect::<Vec<_>>()
        .join(",");
    run_store(
        s,
        "samples",
        &["--samples", &big_list, "--set", "cohort=big"],
    );
    run_store(
        s,
        "samples",
        &["--samples", &small_list, "--set", "cohort=small"],
    );
    fs::write(
        &ann_path,
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tEFFECT\n\
         chr1\t10000\tA\tG\tGENEA\tHIGH\tstop_gained\n\
         chr1\t10100\tC\tT\tGENEA\tHIGH\tstop_gained\n",
    )
    .unwrap();
    run_store(s, "annotate", &["--input", ann_path.to_str().unwrap()]);

    let ph = pheno_path.to_str().unwrap();
    run_store(
        s,
        "gene-test",
        &[
            "--phenotypes",
            ph,
            "--samples",
            "cohort == small",
            "--max-af",
            "0.05",
            "--mask",
            "lof=HIGH",
            "--out",
            out_005.to_str().unwrap(),
        ],
    );
    let tsv_005 = fs::read_to_string(&out_005).unwrap();
    let header: Vec<&str> = tsv_005.lines().next().unwrap().split('\t').collect();
    let alleles_col = header.iter().position(|&c| c == "ALLELES").unwrap();
    let lof_005 = tsv_005
        .lines()
        .find(|l| l.contains("GENEA") && l.contains("\tlof\t"))
        .expect("GENEA lof row at max-af 0.05");
    assert_eq!(
        lof_005.split('\t').nth(alleles_col).unwrap(),
        "1",
        "variant with subset AF 0.075 leaked under --max-af 0.05: {tsv_005}"
    );

    run_store(
        s,
        "gene-test",
        &[
            "--phenotypes",
            ph,
            "--samples",
            "cohort == small",
            "--max-af",
            "0.10",
            "--mask",
            "lof=HIGH",
            "--out",
            out_010.to_str().unwrap(),
        ],
    );
    let tsv_010 = fs::read_to_string(&out_010).unwrap();
    let lof_010 = tsv_010
        .lines()
        .find(|l| l.contains("GENEA") && l.contains("\tlof\t"))
        .expect("GENEA lof row at max-af 0.10");
    assert_eq!(lof_010.split('\t').nth(alleles_col).unwrap(), "2");
}

/// `#82.2`, `#82.3`, `#82.4`: Multi-cohort `--min-depth` propagation, operand-vs-operand &
/// `abs(...)` `--where` expressions, `gwas` call-rate flags, `qc --group-by` Fisher differential
/// missingness, and CLI/perf parity across `qc`/`stats`/`pca`/`ld`/`relatedness`/`query`/`export`.
#[test]
fn multicohort_where_depth_qc_groupby_gwas_and_cli_parity() {
    let dir = tempfile::tempdir().unwrap();
    let store = dir.path().join("mc_store");
    let vcf_path = dir.path().join("mc.vcf");
    let samples_path = dir.path().join("samples.tsv");
    let pheno_path = dir.path().join("pheno.tsv");
    let cov_cohort_a_path = dir.path().join("cohort_a_cov.bed");
    let cov_b_path = dir.path().join("b_cov.bed");
    let target_bed = dir.path().join("targets.bed");
    let excl_bed = dir.path().join("exclude.bed");

    let mut sample_names = Vec::new();
    let mut samples_tsv = String::from("sample\tsubject_id\tsex\tcohort\n");
    let mut pheno_tsv = String::from("sample\tcase_ctrl\n");
    for i in 0..10_usize {
        let name = format!("G{i}");
        let _ = writeln!(samples_tsv, "{name}\t{}\tF\tcohort_a", i + 1);
        let _ = writeln!(pheno_tsv, "{name}\t1");
        sample_names.push(name);
    }
    for i in 0..10_usize {
        let name = format!("S{i}");
        let _ = writeln!(samples_tsv, "{name}\t{}\tF\tcohort_b", 10 + i + 1);
        let _ = writeln!(pheno_tsv, "{name}\t0");
        sample_names.push(name);
    }
    fs::write(&samples_path, &samples_tsv).unwrap();
    fs::write(&pheno_path, &pheno_tsv).unwrap();

    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=5000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for n in &sample_names {
        let _ = write!(vcf, "\t{n}");
    }
    vcf.push('\n');

    // Site 1 (100_000): balanced callrate (1.0 vs 1.0), >=20x in both, AF(cohort_a)=0.3 > AF(cohort_b)=0.1.
    vcf.push_str("chr1\t100000\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
    for i in 0..20_usize {
        let gt = if i < 6 || i == 10 || i == 11 {
            "0/1:40"
        } else {
            "0/0:40"
        };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');
    // Site 2 (200_000): differential missingness (Cohort A 10/10 called, cohort_b 2/10 called).
    vcf.push_str("chr1\t200000\t.\tC\tT\t50\tPASS\t.\tGT:GQ");
    for i in 0..20_usize {
        let gt = if i < 2 || (10..12).contains(&i) {
            "0/1:40"
        } else if i < 10 {
            "0/0:40"
        } else {
            "./.:0"
        };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');
    // Site 3 (300_000): Cohort A 5x depth, cohort_b 20x depth, Cohort A-private carriers (0 carriers in cohort_b).
    vcf.push_str("chr1\t300000\t.\tG\tA\t50\tPASS\t.\tGT:GQ");
    for i in 0..20_usize {
        let gt = if i < 4 { "0/1:40" } else { "0/0:40" };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');
    // Extra common polymorphic sites at 400_000..440_000 (20x in both) for relatedness/PCA/LD.
    for k in 0..15_u32 {
        let pos = 400_000 + k * 2_000;
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tC\t50\tPASS\t.\tGT:GQ");
        for i in 0..20_usize {
            let gt = match (i + k as usize) % 3 {
                0 => "0/0:40",
                1 => "0/1:40",
                _ => "1/1:40",
            };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    fs::write(&vcf_path, &vcf).unwrap();

    init_and_ingest(&store, &vcf_path, Some(&samples_path));
    let s = store.to_str().unwrap();
    run_store(
        s,
        "samples",
        &[
            "--samples",
            "G0,G1,G2,G3,G4,G5,G6,G7,G8,G9",
            "--set",
            "cohort=cohort_a",
        ],
    );
    run_store(
        s,
        "samples",
        &[
            "--samples",
            "S0,S1,S2,S3,S4,S5,S6,S7,S8,S9",
            "--set",
            "cohort=cohort_b",
        ],
    );

    fs::write(
        &cov_cohort_a_path,
        "chr1\t90000\t250000\t20\nchr1\t250000\t350000\t5\nchr1\t390000\t450000\t20\n",
    )
    .unwrap();
    fs::write(&cov_b_path, "chr1\t90000\t450000\t20\n").unwrap();
    run_store(
        s,
        "coverage",
        &[
            "--input",
            cov_cohort_a_path.to_str().unwrap(),
            "--sample",
            "G0,G1,G2,G3,G4,G5,G6,G7,G8,G9",
        ],
    );
    run_store(
        s,
        "coverage",
        &[
            "--input",
            cov_b_path.to_str().unwrap(),
            "--sample",
            "S0,S1,S2,S3,S4,S5,S6,S7,S8,S9",
        ],
    );

    fs::write(&target_bed, "chr1\t90000\t450000\n").unwrap();
    fs::write(&excl_bed, "chr1\t195000\t205000\n").unwrap();
    run_store(
        s,
        "regions",
        &["--add", &format!("kit={}", target_bed.display())],
    );
    let excl = excl_bed.to_str().unwrap();

    // #82.2: `--min-depth 10` propagates to named cohort tag `callrate(cohort_a)` in `--where`.
    let q_no_depth = run_store_json(
        s,
        "query",
        &[
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--start",
            "299000",
            "--end",
            "301000",
            "--group",
            "cohort_a=cohort == cohort_a",
            "--where",
            "callrate(cohort_a) >= 0.9",
        ],
    );
    assert_eq!(q_no_depth["site_count"], 1);
    let q_with_depth = run_store_json(
        s,
        "query",
        &[
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--start",
            "299000",
            "--end",
            "301000",
            "--group",
            "cohort_a=cohort == cohort_a",
            "--min-depth",
            "10",
            "--where",
            "callrate(cohort_a) >= 0.9",
        ],
    );
    assert_eq!(q_with_depth["site_count"], 0);

    // #82.3a: operand-vs-operand `af(cohort_a) > af(cohort_b)` & `abs(callrate(cohort_a) - callrate(cohort_b)) <= 0.05`.
    let q_af_cmp = run_store_json(
        s,
        "query",
        &[
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--start",
            "90000",
            "--end",
            "310000",
            "--group",
            "cohort_a=cohort == cohort_a",
            "--group",
            "cohort_b=cohort == cohort_b",
            "--where",
            "af(cohort_a) > af(cohort_b)",
        ],
    );
    assert_eq!(q_af_cmp["site_count"], 2);
    let q_abs_diff = run_store_json(
        s,
        "query",
        &[
            "--mode",
            "summary",
            "--contig",
            "chr1",
            "--start",
            "90000",
            "--end",
            "250000",
            "--group",
            "cohort_a=cohort == cohort_a",
            "--group",
            "cohort_b=cohort == cohort_b",
            "--where",
            "abs(callrate(cohort_a) - callrate(cohort_b)) <= 0.05",
        ],
    );
    assert_eq!(q_abs_diff["site_count"], 1);

    // #82.3b: `gwas --min-call-rate` and `--max-call-rate-difference`.
    let gwas_out = dir.path().join("gwas_cc.tsv");
    run_store(
        s,
        "gwas",
        &[
            "--phenotypes",
            pheno_path.to_str().unwrap(),
            "--case-control",
            "--contig",
            "chr1",
            "--start",
            "90000",
            "--end",
            "250000",
            "--min-call-rate",
            "0.8",
            "--max-call-rate-difference",
            "0.1",
            "--out",
            gwas_out.to_str().unwrap(),
        ],
    );
    let gwas_tsv = fs::read_to_string(&gwas_out).unwrap();
    let gwas_rows: Vec<&str> = gwas_tsv.lines().skip(1).collect();
    assert_eq!(gwas_rows.len(), 1, "gwas should exclude site 2: {gwas_tsv}");
    assert!(gwas_rows[0].contains("\t100000\t"));

    // #82.3c: `qc --group-by cohort` Fisher differential missingness.
    let qc_sites = dir.path().join("qc_sites.tsv");
    let qc_json = run_store_json(
        s,
        "qc",
        &[
            "--group-by",
            "cohort",
            "--regions",
            "chr1:90000-250000",
            "--site-out",
            qc_sites.to_str().unwrap(),
            "--format",
            "json",
        ],
    );
    assert_eq!(qc_json["groups"].as_array().unwrap().len(), 2);
    let site2 = qc_json["sites"]
        .as_array()
        .unwrap()
        .iter()
        .find(|r| r["pos"] == 200_000)
        .unwrap();
    assert!(site2["max_call_rate_diff"].as_f64().unwrap() > 0.7);
    assert!(site2["diff_miss_p"].as_f64().unwrap() < 0.005);
    let site_hdr = fs::read_to_string(&qc_sites).unwrap();
    assert!(site_hdr.lines().next().unwrap().contains("CR_cohort_a"));
    assert!(site_hdr.lines().next().unwrap().contains("DIFF_MISS_P"));

    // #82.4: CLI parity & subset perf.
    let qc_excl = run_store_json(
        s,
        "qc",
        &[
            "--regions",
            "chr1:90000-250000",
            "--exclude-bed",
            excl,
            "--format",
            "json",
        ],
    );
    assert_eq!(qc_excl["summary"]["total_sites"], 1);
    let qc_sub = run_store_json(
        s,
        "qc",
        &[
            "--samples",
            "cohort == cohort_b",
            "--regions",
            "chr1:290000-310000",
            "--format",
            "json",
        ],
    );
    assert_eq!(qc_sub["summary"]["total_sites"], 0);

    let stats_where = run_store_json(
        s,
        "stats",
        &[
            "--regions",
            "chr1:90000-310000",
            "--group",
            "cohort_a=cohort == cohort_a",
            "--group",
            "cohort_b=cohort == cohort_b",
            "--where",
            "af(cohort_a) > af(cohort_b)",
            "--exclude-bed",
            excl,
            "--min-depth",
            "10",
            "--format",
            "json",
        ],
    );
    assert_eq!(stats_where["cohort"]["records"], 1);

    let rel_out = dir.path().join("rel.tsv");
    let rel_json = run_store_json(
        s,
        "relatedness",
        &[
            "--bed",
            "kit",
            "--exclude-bed",
            excl,
            "--min-af",
            "0.05",
            "--min-call-rate",
            "0.8",
            "--min-depth",
            "10",
            "--out",
            rel_out.to_str().unwrap(),
        ],
    );
    assert!(rel_json["sites"].as_u64().unwrap() >= 15);

    let pca_out = dir.path().join("pca.tsv");
    let pca_json = run_store_json(
        s,
        "pca",
        &[
            "--components",
            "2",
            "--bed",
            "kit",
            "--exclude-bed",
            excl,
            "--min-af",
            "0.05",
            "--min-call-rate",
            "0.8",
            "--min-depth",
            "10",
            "--out",
            pca_out.to_str().unwrap(),
        ],
    );
    assert!(pca_json["alleles"].as_u64().unwrap() >= 1);

    let ld_out = dir.path().join("ld.tsv");
    let ld_json = run_store_json(
        s,
        "ld",
        &[
            "--min-af",
            "0.05",
            "--min-call-rate",
            "0.8",
            "--min-depth",
            "10",
            "--out",
            ld_out.to_str().unwrap(),
        ],
    );
    assert!(ld_json["independent_alleles"].as_u64().unwrap() >= 1);

    let vcf_out = dir.path().join("depth_export.vcf");
    let exp_json = run_store_json(
        s,
        "export",
        &[
            "--format",
            "vcf",
            "--regions",
            "chr1:90000-310000",
            "--group",
            "cohort_a=cohort == cohort_a",
            "--min-depth",
            "10",
            "--where",
            "callrate(cohort_a) >= 0.9",
            "--output",
            vcf_out.to_str().unwrap(),
        ],
    );
    assert_eq!(exp_json["sites"], 2);
}
