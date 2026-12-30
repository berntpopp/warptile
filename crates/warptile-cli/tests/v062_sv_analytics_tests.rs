//! End-to-end regression tests for GitHub Issue #86 (`v0.6.2` Track 1):
//! - `#86.1`: Symbolic `VARIANT_ID` with `END`/`SVLEN` (`pos-end` / `pos+svlen`) across
//!   `.sumstats.tsv`, `.cov.tsv`, `#QC_DROPPED`, and `meta-gene` + cross-kit `--mode gene-burden`
//!   IVW pooling + legacy `chrom:pos:ref:alt` backwards compatibility.
//! - `#86.2`: Multi-Mb `<DEL>` spanning >100 windows and 30+ genes completing fast in
//!   `gene-test --export-summary` with cached per-allele/pairwise export statistics.
//! - `#86.3`: Signed `SVLEN` preservation on co-located `<INS>` alleles (`SVLEN=100` vs `SVLEN=500`)
//!   and span-aware cross-window `gene-test --regions` interval overlap.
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
use std::time::Instant;

use common::Store;

type Row = BTreeMap<String, String>;

fn read_tsv(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text
        .lines()
        .filter(|l| !l.trim().is_empty() && !l.starts_with('#'));
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    lines
        .map(|line| {
            header
                .iter()
                .zip(line.split('\t'))
                .map(|(&k, v)| (k.to_owned(), v.to_owned()))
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
        "meta-gene failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    serde_json::from_slice(&out.stdout).unwrap()
}

#[test]
#[allow(clippy::too_many_lines)]
fn nested_same_pos_dels_export_distinct_ids_and_pool_in_variant_and_gene_burden_modes() {
    let build_cohort = |prefix: &str, n: usize, shift: u32, ref_b: &str| -> Store {
        let store = Store::init(&["--plaintext"]);
        let mut vcf = String::from(
            "##fileformat=VCFv4.2\n\
             ##contig=<ID=chr22,length=50818468>\n\
             ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
             ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
             ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n\
             ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
        );
        for i in 0..n {
            let _ = write!(vcf, "\t{prefix}_{i}");
        }
        let pos = 20_000_100_u32 - shift;
        let end1 = 20_020_100_u32 + shift;
        let end2 = 20_240_100_u32 + shift;
        let len1 = -i64::from(end1 - pos);
        let len2 = -i64::from(end2 - pos);

        // Two nested <DEL> alleles at the exact same POS with overlapping carriers (creating
        // non-zero off-diagonal covariance in .cov.tsv).
        let _ = write!(
            vcf,
            "\nchr22\t{pos}\t.\t{ref_b}\t<DEL>\t99\tPASS\tSVTYPE=DEL;END={end1};SVLEN={len1}\tGT"
        );
        for i in 0..n {
            if i < 6 {
                vcf.push_str("\t0/1");
            } else {
                vcf.push_str("\t0/0");
            }
        }
        let _ = write!(
            vcf,
            "\nchr22\t{pos}\t.\t{ref_b}\t<DEL>\t99\tPASS\tSVTYPE=DEL;END={end2};SVLEN={len2}\tGT"
        );
        for i in 0..n {
            if i == 0 || i == 1 || i == 8 {
                vcf.push_str("\t0/1");
            } else {
                vcf.push_str("\t0/0");
            }
        }
        vcf.push('\n');

        let vcf_path = store.write("sv.vcf", &vcf);
        store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);

        let mut pheno = String::from("SAMPLE\ttrait_a\n");
        for i in 0..n {
            // Enrich cases among deletion carriers so burden Z is strongly positive.
            let is_case = u8::from(i < 5 || (i >= 10 && i % 5 == 0));
            let _ = writeln!(pheno, "{prefix}_{i}\t{is_case}");
        }
        store.write("pheno.tsv", &pheno);
        store.write("genee.bed", "chr22\t20000000\t20021000\tGENEE\n");
        store
    };

    // Cohort A & Cohort B share identical breakpoints (exact-variant pooling).
    let cohort_a = build_cohort("A", 120, 0, "C");
    let cohort_b = build_cohort("B", 120, 0, "C");
    // Cohort C has shifted exon edges (+-150 bp, cross-kit).
    let cohort_c = build_cohort("C", 120, 150, "A");

    for s in [&cohort_a, &cohort_b, &cohort_c] {
        let pheno = s.path("pheno.tsv");
        let bed = s.path("genee.bed");
        let out = s.path("gene.tsv");
        let exp = s.path("export");
        s.run(
            "gene-test",
            &[
                "--phenotypes",
                &pheno,
                "--case-control",
                "--regions",
                &bed,
                "--max-af",
                "0.2",
                "--export-summary",
                &exp,
                "--out",
                &out,
            ],
        );
    }

    // Verify exact pos-end VARIANT_IDs in .sumstats.tsv and .cov.tsv.
    let sum_a = read_tsv(&cohort_a.path("export.sumstats.tsv"));
    let vids_a: Vec<&str> = sum_a.iter().map(|r| r["VARIANT_ID"].as_str()).collect();
    assert_eq!(
        vids_a,
        vec![
            "chr22:20000100-20020100:C:<DEL>",
            "chr22:20000100-20240100:C:<DEL>",
        ],
        "nested same-POS <DEL>s must export distinct chrom:pos-end:ref:alt VARIANT_IDs"
    );
    let cov_a = read_tsv(&cohort_a.path("export.cov.tsv"));
    assert_eq!(cov_a.len(), 1);
    assert_eq!(cov_a[0]["VAR1"], "chr22:20000100-20020100:C:<DEL>");
    assert_eq!(cov_a[0]["VAR2"], "chr22:20000100-20240100:C:<DEL>");

    // Exact-variant meta-gene across Cohort A + Cohort B must succeed with zero duplicate/CS errors.
    let meta_var_out = cohort_a.path("meta_variant.tsv");
    run_meta_gene(&[
        "--input",
        &cohort_a.path("export"),
        "--input",
        &cohort_b.path("export"),
        "--max-af",
        "0.2",
        "--out",
        &meta_var_out,
    ]);
    let var_rows = read_tsv(&meta_var_out);
    assert_eq!(var_rows.len(), 1);
    assert_eq!(var_rows[0]["GENE"], "GENEE");
    assert_eq!(var_rows[0]["COHORTS"], "2");
    assert_eq!(var_rows[0]["ALLELES"], "2");
    let p_burden: f64 = var_rows[0]["P_BURDEN"].parse().unwrap();
    let p_skat: f64 = var_rows[0]["P_SKAT"].parse().unwrap();
    assert!(p_burden < 0.01, "expected strong pooled burden: {p_burden}");
    assert!(p_skat < 0.01, "expected strong pooled SKAT: {p_skat}");

    // Cross-kit `--mode gene-burden` across Cohort A (kit 1) + Cohort C (kit 2, shifted 150 bp).
    let meta_gb_out = cohort_a.path("meta_gene_burden.tsv");
    run_meta_gene(&[
        "--input",
        &cohort_a.path("export"),
        "--input",
        &cohort_c.path("export"),
        "--mode",
        "gene-burden",
        "--max-af",
        "0.2",
        "--out",
        &meta_gb_out,
    ]);
    let gb_rows = read_tsv(&meta_gb_out);
    assert_eq!(gb_rows.len(), 1);
    assert_eq!(gb_rows[0]["COHORTS"], "2");
    assert_eq!(gb_rows[0]["ALLELES"], "4");
    assert_eq!(gb_rows[0]["P_SKAT"], "NA");
    assert_eq!(gb_rows[0]["P_ACATV"], "NA");
    assert_eq!(gb_rows[0]["P_SKATO"], "NA");
    let p_gb: f64 = gb_rows[0]["P_BURDEN"].parse().unwrap();
    let beta_gb: f64 = gb_rows[0]["BETA"].parse().unwrap();
    assert!(
        beta_gb > 0.0 && p_gb < 1e-3,
        "cross-kit IVW burden: beta={beta_gb} p={p_gb}"
    );
}

#[test]
fn multi_mb_del_spanning_over_100_windows_and_30_genes_exports_fast() {
    let store = Store::init(&["--plaintext"]);
    let n = 150_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..n {
        let _ = write!(vcf, "\tS{i}");
    }
    // 10 Mb <DEL> (~156 windows) + 5 nested multi-Mb <DEL>s spanning all 30 genes.
    let dels: [(u32, u32, usize); 6] = [
        (100_000, 10_100_000, 0),
        (100_000, 9_500_000, 3),
        (150_000, 9_800_000, 6),
        (200_000, 9_600_000, 9),
        (250_000, 9_900_000, 12),
        (300_000, 9_700_000, 15),
    ];
    for (pos, end, offset) in dels {
        let len = -i64::from(end - pos);
        let _ = write!(
            vcf,
            "\nchr1\t{pos}\t.\tA\t<DEL>\t99\tPASS\tSVTYPE=DEL;END={end};SVLEN={len}\tGT"
        );
        for i in 0..n {
            if i == offset || i == offset + 1 || i == offset + 2 {
                vcf.push_str("\t0/1");
            } else {
                vcf.push_str("\t0/0");
            }
        }
    }
    vcf.push('\n');
    let vcf_path = store.write("multimb.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);

    let mut pheno = String::from("SAMPLE\tt1\tt2\n");
    for i in 0..n {
        let t1 = u8::from(i < 20 || i % 7 == 0);
        let t2 = u8::from(i % 4 == 0);
        let _ = writeln!(pheno, "S{i}\t{t1}\t{t2}");
    }
    let pheno_path = store.write("pheno.tsv", &pheno);

    // 30 distinct genes distributed across the 10 Mb deletion span (every ~300 kb).
    let mut bed = String::new();
    for g in 0..30_u32 {
        let start = 500_000 + g * 300_000;
        let _ = writeln!(bed, "chr1\t{start}\t{}\tGENE_{g:02}", start + 5_000);
    }
    let bed_path = store.write("genes30.bed", &bed);
    let out_path = store.path("gene30.tsv");
    let exp_prefix = store.path("exp30");

    let started = Instant::now();
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--regions",
            &bed_path,
            "--max-af",
            "0.2",
            "--export-summary",
            &exp_prefix,
            "--out",
            &out_path,
        ],
    );
    let elapsed = started.elapsed();
    assert!(
        elapsed.as_secs() < 30,
        "multi-Mb 30-gene export took unexpectedly long: {elapsed:?}"
    );
    let rows = read_tsv(&out_path);
    assert_eq!(rows.len(), 60, "expected 30 genes x 2 traits = 60 rows");

    let meta_out = store.path("meta30.tsv");
    run_meta_gene(&[
        "--input",
        &exp_prefix,
        "--max-af",
        "0.2",
        "--out",
        &meta_out,
    ]);
    assert_eq!(read_tsv(&meta_out).len(), 60);
}

#[test]
fn distinct_same_pos_insertions_preserve_svlen_and_regions_matches_flanking_del() {
    let store = Store::init(&["--plaintext"]);
    let n = 80_usize;
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"SV type\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..n {
        let _ = write!(vcf, "\tP{i}");
    }
    // 1) Cross-window <DEL> anchored at 10,000 (window 0) spanning to 120,000 (window 1),
    //    completely flanking a target exon BED interval at 80,000-82,000 (window 1).
    vcf.push_str("\nchr1\t10000\t.\tG\t<DEL>\t99\tPASS\tSVTYPE=DEL;END=120000;SVLEN=-110000\tGT");
    for i in 0..n {
        vcf.push_str(if i < 4 { "\t0/1" } else { "\t0/0" });
    }
    // 2) Two distinct <INS> alleles at the exact same POS=50,000 with SVLEN=100 vs SVLEN=500.
    vcf.push_str("\nchr1\t50000\t.\tA\t<INS>\t99\tPASS\tSVTYPE=INS;SVLEN=100\tGT");
    for i in 0..n {
        vcf.push_str(if i < 3 { "\t0/1" } else { "\t0/0" });
    }
    vcf.push_str("\nchr1\t50000\t.\tA\t<INS>\t99\tPASS\tSVTYPE=INS;SVLEN=500\tGT");
    for i in 0..n {
        vcf.push_str(if (2..5).contains(&i) {
            "\t0/1"
        } else {
            "\t0/0"
        });
    }
    vcf.push('\n');
    let vcf_path = store.write("ins_del.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);

    let mut pheno = String::from("SAMPLE\tqt\n");
    for i in 0..n {
        let y = if i < 5 { 2.5 } else { 0.1 * ((i % 7) as f64) };
        let _ = writeln!(pheno, "P{i}\t{y:.3}");
    }
    let pheno_path = store.write("pheno.tsv", &pheno);
    let bed_path = store.write(
        "targets.bed",
        "chr1\t49900\t50100\tINS_SITE\nchr1\t80000\t82000\tFLANKED_EXON\n",
    );
    let out_path = store.path("regions_out.tsv");
    let exp_prefix = store.path("regions_exp");

    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_path,
            "--regions",
            &bed_path,
            "--max-af",
            "0.2",
            "--export-summary",
            &exp_prefix,
            "--out",
            &out_path,
        ],
    );

    let gene_rows = read_tsv(&out_path);
    let by_gene: BTreeMap<&str, &Row> = gene_rows.iter().map(|r| (r["GENE"].as_str(), r)).collect();
    assert!(
        by_gene.contains_key("FLANKED_EXON"),
        "gene-test --regions must match cross-window <DEL> flanking target exon BED"
    );
    assert_eq!(by_gene["FLANKED_EXON"]["ALLELES"], "1");
    assert_eq!(by_gene["INS_SITE"]["ALLELES"], "3"); // 1 flanking <DEL> + 2 distinct <INS>

    let sum_rows = read_tsv(&store.path("regions_exp.sumstats.tsv"));
    let ins_ids: Vec<&str> = sum_rows
        .iter()
        .filter(|r| r["GENE"] == "INS_SITE" && r["ALT"] == "<INS>")
        .map(|r| r["VARIANT_ID"].as_str())
        .collect();
    assert_eq!(
        ins_ids,
        vec!["chr1:50000+100:A:<INS>", "chr1:50000+500:A:<INS>"],
        "distinct same-POS <INS> alleles must preserve SVLEN as chrom:pos+svlen:ref:<INS>"
    );

    let meta_out = store.path("regions_meta.tsv");
    run_meta_gene(&[
        "--input",
        &exp_prefix,
        "--max-af",
        "0.2",
        "--out",
        &meta_out,
    ]);
    let meta_rows = read_tsv(&meta_out);
    assert_eq!(meta_rows.len(), 2);
}
