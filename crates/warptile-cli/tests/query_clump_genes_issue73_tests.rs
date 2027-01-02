//! Regression tests for Issue #73:
//! 1. `gwas --survival-time` (`SPACox`) and `--interaction` (`GxE`) must NOT invert `--where` on
//!    64 kb windows with zero matching alleles.
//! 2. `gwas --survival-time --max-p` and `--interaction --max-p` filter emitted rows cleanly.
//! 3. `warptile ld --clump` seamlessly reads BGZF/gzip `.tsv.gz` files produced by `warptile gwas`.
//! 4. `warptile gene-test --genes` warns on missing symbols and continues while >= 1 gene exists,
//!    erroring only when zero requested genes exist in the annotation.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::process::Command;

use serde_json::Value;

type Row = BTreeMap<String, String>;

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

    fn run_raw(&self, command: &str, args: &[&str]) -> std::process::Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .arg(command)
            .arg("--store")
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, command: &str, args: &[&str]) -> (Value, String) {
        let out = self.run_raw(command, args);
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(out.status.success(), "{command} {args:?}: {stderr}");
        (serde_json::from_slice(&out.stdout).unwrap(), stderr)
    }
}

fn read_tsv(path: &str) -> Vec<Row> {
    let text = std::fs::read_to_string(path).unwrap();
    let mut lines = text.lines();
    let header: Vec<&str> = lines
        .next()
        .unwrap()
        .trim_start_matches('#')
        .split('\t')
        .collect();
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|line| {
            header
                .iter()
                .map(|&h| h.to_owned())
                .zip(line.split('\t').map(str::to_owned))
                .collect()
        })
        .collect()
}

fn vcf_header(n: usize) -> String {
    let mut out = String::from(
        "##fileformat=VCFv4.3\n\
         ##contig=<ID=chr1,length=240000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..n {
        let _ = write!(out, "\tS{i:03}");
    }
    out.push('\n');
    out
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue73_1_and_2_survival_and_interaction_respect_where_on_empty_windows_and_max_p() {
    let n = 80_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);

    // Window 0 (pos 1_000, 2_000): common variants (AF = 0.25) -> match `af >= 0.10`.
    // Pos 1_000 has a strong survival & GxE signal; pos 2_000 is near-null.
    for &(pos, strong) in &[(1_000_u32, true), (2_000_u32, false)] {
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
        for s in 0..n {
            let carrier = if strong { s < 20 } else { s.is_multiple_of(4) };
            let gt = if carrier { "0/1:50" } else { "0/0:50" };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }

    // Window 1 (pos 100_000, 100_200, 100_400): rare variants (AF = 2/160 = 0.0125) ->
    // ZERO alleles in window 1 match `af >= 0.10`! Before the #73 fix, window 1 was
    // unfiltered and leaked all 3 sites into `--survival-time` and `--interaction`.
    for pos in [100_000_u32, 100_200, 100_400] {
        let _ = write!(vcf, "chr1\t{pos}\t.\tC\tT\t50\tPASS\t.\tGT:GQ");
        for s in 0..n {
            let gt = if s < 2 { "0/1:50" } else { "0/0:50" };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }

    let vcf_path = store.write("multiwin.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let mut surv_pheno = String::from("SAMPLE\tTIME\tEVENT\n");
    let mut gxe_pheno = String::from("SAMPLE\tY\n");
    let mut covar = String::from("SAMPLE\tENV\n");
    for s in 0..n {
        let env = if s % 2 == 0 { 1.0 } else { 0.0 };
        let g = if s < 20 { 1.0 } else { 0.0 };
        // Strong survival hazard for S000..S020 (early events) and strong G*ENV on Y.
        let (time, event) = if s < 20 {
            (1.0 + (s as f64) * 0.1, 1)
        } else {
            (20.0 + (s as f64) * 0.2, usize::from(s.is_multiple_of(5)))
        };
        let y = 0.5 * env + 4.0 * g * env + ((s * 7) % 11) as f64 * 0.05;
        let _ = writeln!(surv_pheno, "S{s:03}\t{time:.2}\t{event}");
        let _ = writeln!(gxe_pheno, "S{s:03}\t{y:.3}");
        let _ = writeln!(covar, "S{s:03}\t{env:.1}");
    }
    let surv_pheno_path = store.write("surv_pheno.tsv", &surv_pheno);
    let gxe_pheno_path = store.write("gxe_pheno.tsv", &gxe_pheno);
    let covar_path = store.write("covar.tsv", &covar);

    // 1a. Survival with `--where "af >= 0.10"` must test ONLY the 2 sites in window 0.
    let surv_out = store.path("surv.tsv");
    let (surv_json, _) = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &surv_pheno_path,
            "--survival-time",
            "TIME",
            "--survival-event",
            "EVENT",
            "--where",
            "af >= 0.10",
            "--out",
            &surv_out,
        ],
    );
    assert_eq!(surv_json["sites"].as_u64(), Some(2));
    let surv_rows = read_tsv(&surv_out);
    assert_eq!(surv_rows.len(), 2);
    assert!(
        surv_rows
            .iter()
            .all(|r| r["POS"].parse::<u32>().unwrap() < 65_536),
        "window 1 sites leaked into SPACox output: {surv_rows:?}"
    );

    // 1b. Survival with `--where "af >= 0.99"` (0 matching alleles anywhere) -> 0 sites.
    let surv_empty = store.path("surv_empty.tsv");
    let (surv_empty_json, _) = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &surv_pheno_path,
            "--survival-time",
            "TIME",
            "--survival-event",
            "EVENT",
            "--where",
            "af >= 0.99",
            "--out",
            &surv_empty,
        ],
    );
    assert_eq!(surv_empty_json["sites"].as_u64(), Some(0));
    assert_eq!(read_tsv(&surv_empty).len(), 0);

    // 1c. Interaction with `--where "af >= 0.10"` must also test ONLY the 2 sites in window 0.
    let gxe_out = store.path("gxe.tsv");
    let (gxe_json, _) = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &gxe_pheno_path,
            "--covariates",
            &covar_path,
            "--interaction",
            "ENV",
            "--where",
            "af >= 0.10",
            "--out",
            &gxe_out,
        ],
    );
    assert_eq!(gxe_json["sites"].as_u64(), Some(2));
    let gxe_rows = read_tsv(&gxe_out);
    assert_eq!(gxe_rows.len(), 2);
    assert!(
        gxe_rows
            .iter()
            .all(|r| r["POS"].parse::<u32>().unwrap() < 65_536),
        "window 1 sites leaked into GxE output: {gxe_rows:?}"
    );

    // 2a. `--max-p` works cleanly with `--survival-time`.
    let p_strong: f64 = surv_rows.iter().find(|r| r["POS"] == "1000").unwrap()["P"]
        .parse()
        .unwrap();
    let p_null: f64 = surv_rows.iter().find(|r| r["POS"] == "2000").unwrap()["P"]
        .parse()
        .unwrap();
    assert!(
        p_strong < 1e-3 && p_null > 0.05,
        "expected strong vs null survival p-values, got {p_strong} vs {p_null}"
    );
    let surv_maxp = store.path("surv_maxp.tsv");
    let (surv_maxp_json, _) = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &surv_pheno_path,
            "--survival-time",
            "TIME",
            "--survival-event",
            "EVENT",
            "--where",
            "af >= 0.10",
            "--max-p",
            "0.01",
            "--no-allele-uid",
            "--out",
            &surv_maxp,
        ],
    );
    assert_eq!(surv_maxp_json["sites"].as_u64(), Some(2));
    assert_eq!(surv_maxp_json["lines_written"].as_u64(), Some(1));
    let surv_maxp_rows = read_tsv(&surv_maxp);
    assert_eq!(surv_maxp_rows.len(), 1);
    assert_eq!(surv_maxp_rows[0]["POS"], "1000");

    // 2b. `--max-p` also works cleanly with `--interaction`.
    let gxe_maxp = store.path("gxe_maxp.tsv");
    let (gxe_maxp_json, _) = store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &gxe_pheno_path,
            "--covariates",
            &covar_path,
            "--interaction",
            "ENV",
            "--where",
            "af >= 0.10",
            "--max-p",
            "0.01",
            "--no-allele-uid",
            "--out",
            &gxe_maxp,
        ],
    );
    assert_eq!(gxe_maxp_json["sites"].as_u64(), Some(2));
    assert_eq!(gxe_maxp_json["lines_written"].as_u64(), Some(1));
    let gxe_maxp_rows = read_tsv(&gxe_maxp);
    assert_eq!(gxe_maxp_rows.len(), 1);
    assert_eq!(gxe_maxp_rows[0]["POS"], "1000");

    // 2c. Both leave out the identifiers with `--no-allele-uid`, and nothing else.
    for (with, without) in [(&surv_rows, &surv_maxp_rows), (&gxe_rows, &gxe_maxp_rows)] {
        let mut with = with.iter().find(|r| r["POS"] == "1000").unwrap().clone();
        assert!(with.remove("ALLELE_UID").is_some());
        assert_eq!(with, without[0]);
    }
}

#[test]
fn issue73_3_ld_clump_reads_bgzf_and_gzip_tsv_gz_identically_to_plain_tsv() {
    let n = 60_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);

    // Two perfectly correlated SNPs 1 kb apart + one independent SNP 20 kb away.
    for &(pos, pattern) in &[(1_000_u32, 0_u8), (2_000, 0), (22_000, 1)] {
        let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
        for s in 0..n {
            let carrier = match pattern {
                0 => s < 25,
                _ => s.is_multiple_of(3),
            };
            let gt = if carrier { "0/1:50" } else { "0/0:50" };
            let _ = write!(vcf, "\t{gt}");
        }
        vcf.push('\n');
    }
    let vcf_path = store.write("ld.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let mut pheno = String::from("SAMPLE\tY\n");
    for s in 0..n {
        let y = if s < 25 { 3.0 } else { 0.0 } + ((s * 5) % 7) as f64 * 0.05;
        let _ = writeln!(pheno, "S{s:03}\t{y:.3}");
    }
    let pheno_path = store.write("pheno.tsv", &pheno);

    let gwas_plain = store.path("gwas.tsv");
    let gwas_gz = store.path("gwas.tsv.gz");
    store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--out",
            &gwas_plain,
        ],
    );
    store.run(
        "gwas",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--out",
            &gwas_gz,
        ],
    );
    // Confirm `gwas.tsv.gz` really is BGZF/gzip-compressed.
    let raw = std::fs::read(&gwas_gz).unwrap();
    assert!(raw.starts_with(&[0x1f, 0x8b]));

    let clump_plain = store.path("clump_plain.tsv");
    let clump_gz = store.path("clump_gz.tsv");
    store.run(
        "ld",
        &[
            "--plaintext",
            "--clump",
            &gwas_plain,
            "--clump-p1",
            "0.05",
            "--clump-p2",
            "0.5",
            "--out",
            &clump_plain,
        ],
    );
    let (clump_gz_json, _) = store.run(
        "ld",
        &[
            "--plaintext",
            "--clump",
            &gwas_gz,
            "--clump-p1",
            "0.05",
            "--clump-p2",
            "0.5",
            "--out",
            &clump_gz,
        ],
    );
    assert_eq!(clump_gz_json["clumps"].as_u64(), Some(1));
    assert_eq!(
        std::fs::read_to_string(&clump_plain).unwrap(),
        std::fs::read_to_string(&clump_gz).unwrap()
    );
}

#[test]
fn issue73_4_gene_test_genes_warns_on_missing_alias_and_errors_only_when_all_missing() {
    let n = 40_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);

    let _ = write!(vcf, "chr1\t1000\t.\tA\tG\t50\tPASS\t.\tGT:GQ");
    for s in 0..n {
        let gt = if s < 4 { "0/1:50" } else { "0/0:50" };
        let _ = write!(vcf, "\t{gt}");
    }
    vcf.push('\n');
    let vcf_path = store.write("genes.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--plaintext"]);

    let ann = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\n\
               chr1\t1000\tA\tG\tDFNB59\tHIGH\n";
    let ann_path = store.write("ann.tsv", ann);
    store.run("annotate", &["--input", &ann_path, "--plaintext"]);

    let mut pheno = String::from("SAMPLE\tCASE\n");
    for s in 0..n {
        let _ = writeln!(pheno, "S{s:03}\t{}", usize::from(s < 10));
    }
    let pheno_path = store.write("pheno.tsv", &pheno);

    // Passing existing `DFNB59` alongside missing HGNC alias `PJVK` warns and continues.
    let out_panel = store.path("panel.tsv");
    let (res, stderr) = store.run(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--genes",
            "DFNB59,PJVK",
            "--mask",
            "lof=HIGH",
            "--max-af",
            "0.5",
            "--out",
            &out_panel,
        ],
    );
    assert_eq!(res["genes"].as_u64(), Some(1));
    assert!(
        stderr.contains("PJVK"),
        "expected warning mentioning missing gene PJVK on stderr, got: {stderr}"
    );
    let rows = read_tsv(&out_panel);
    assert_eq!(rows.len(), 1);
    assert_eq!(rows[0]["GENE"], "DFNB59");

    // Passing ONLY missing genes must still fail cleanly with the missing names.
    let out_none = store.path("none.tsv");
    let failed = store.run_raw(
        "gene-test",
        &[
            "--plaintext",
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--genes",
            "PJVK,NONEXISTENT",
            "--mask",
            "lof=HIGH",
            "--out",
            &out_none,
        ],
    );
    assert!(!failed.status.success());
    let fail_err = String::from_utf8_lossy(&failed.stderr);
    assert!(
        fail_err.contains("PJVK") && fail_err.contains("NONEXISTENT"),
        "expected both missing gene names in error, got: {fail_err}"
    );
}
