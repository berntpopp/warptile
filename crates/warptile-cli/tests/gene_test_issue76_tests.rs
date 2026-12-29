//! End-to-end tests for Issue #76 (`warptile gene-test`, `warptile gwas`, and `warptile meta-gene`
//! ergonomics):
//! 1. `--collapse-copies <N>` (default `1`, `0` disables, `10` legacy) + closing diagnostics & warn
//! 2. `--control-mask` & `--exclude-from-gene-p` (in `gene_test_issue76_tests/control_masks.rs`)
//! 3. `--include-bed` / `--exclude-bed` on `gene-test` and `gwas` (special-char paths, composition
//!    with `--mask`/`--rare-in`/`--genes`/`--where`, paren-bypass rejection, help docs).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_precision_loss
)]

#[path = "gene_test_issue76_tests/control_masks.rs"]
mod control_masks;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::Value;

pub(crate) type Row = BTreeMap<String, String>;

pub(crate) struct Store(tempfile::TempDir);

impl Store {
    pub(crate) fn new() -> Self {
        let s = Self(tempfile::tempdir().unwrap());
        s.run("init", &[]);
        s
    }

    pub(crate) fn path(&self, name: &str) -> PathBuf {
        self.0.path().join(name)
    }

    pub(crate) fn path_str(&self, name: &str) -> String {
        self.path(name).to_str().unwrap().to_owned()
    }

    pub(crate) fn write(&self, name: &str, text: &str) -> String {
        let p = self.path(name);
        fs::write(&p, text).unwrap();
        p.to_str().unwrap().to_owned()
    }

    pub(crate) fn raw(&self, command: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([command, "--plaintext", "--store"])
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap()
    }

    pub(crate) fn run_with_stderr(&self, command: &str, args: &[&str]) -> (Value, String) {
        let out = self.raw(command, args);
        let stderr = String::from_utf8_lossy(&out.stderr).into_owned();
        assert!(out.status.success(), "{command} {args:?}: {stderr}");
        (serde_json::from_slice(&out.stdout).unwrap(), stderr)
    }

    pub(crate) fn run(&self, command: &str, args: &[&str]) -> Value {
        self.run_with_stderr(command, args).0
    }
}

pub(crate) fn read_tsv(path: &str) -> Vec<Row> {
    let text = fs::read_to_string(path).unwrap();
    let mut lines = text.lines().filter(|l| !l.starts_with('#'));
    let header: Vec<String> = lines
        .next()
        .unwrap()
        .split('\t')
        .map(str::to_owned)
        .collect();
    lines
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let cells: Vec<String> = l.split('\t').map(str::to_owned).collect();
            assert_eq!(cells.len(), header.len(), "{cells:?}");
            header.iter().cloned().zip(cells).collect()
        })
        .collect()
}

pub(crate) fn find<'a>(rows: &'a [Row], gene: &str, mask: &str) -> &'a Row {
    let mut matches = rows
        .iter()
        .filter(|r| r["GENE"] == gene && r["MASK"] == mask);
    let row = matches.next().unwrap_or_else(|| panic!("{gene} {mask}"));
    assert!(matches.next().is_none(), "{gene} {mask} duplicated");
    row
}

pub(crate) fn vcf_header(n: usize) -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..n {
        let _ = write!(text, "\tP{i:03}");
    }
    text.push('\n');
    text
}

pub(crate) fn push_site(vcf: &mut String, pos: u32, carriers: &[usize], n: usize) {
    let _ = write!(vcf, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
    for s in 0..n {
        vcf.push_str(if carriers.contains(&s) {
            "\t0/1"
        } else {
            "\t0/0"
        });
    }
    vcf.push('\n');
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue76_genef_bidirectional_collapse_copies_and_diagnostics() {
    let n = 400_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);
    let site_specs: [(u32, Vec<usize>); 8] = [
        (1_000, (0..7).collect()),
        (1_100, (10..16).collect()),
        (1_200, (20..24).collect()),
        (1_300, (80..88).collect()),
        (1_400, (100..108).collect()),
        (1_500, (120..127).collect()),
        (1_600, (140..146).collect()),
        (1_700, vec![200]),
    ];
    for (pos, carriers) in &site_specs {
        push_site(&mut vcf, *pos, carriers, n);
    }
    let vcf_path = store.write("genef.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);

    let mut ann = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
         Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for (pos, _) in &site_specs {
        let _ = writeln!(
            ann,
            "chr1\t{pos}\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|GENEF|ENSG_GENEF|Transcript|T1"
        );
    }
    let ann_path = store.write("genef_vep.vcf", &ann);
    store.run("annotate", &["--input", &ann_path]);

    let mut pheno = String::from("SAMPLE\tCASE\n");
    for s in 0..n {
        let _ = writeln!(pheno, "P{s:03}\t{}", usize::from(s < 80));
    }
    let pheno_path = store.write("pheno.tsv", &pheno);
    let base = [
        "--phenotypes",
        &pheno_path,
        "--case-control",
        "--mask",
        "M1=missense_variant",
        "--max-af",
        "0.05",
        "--skat-o",
    ];

    // 1. Legacy `--collapse-copies 10`: collapses all 8 alleles -> P_SKATO == P_BURDEN + warn!
    let out10 = store.path_str("out10.tsv");
    let (st10, err10) = store.run_with_stderr(
        "gene-test",
        &[&base[..], &["--collapse-copies", "10", "--out", &out10]].concat(),
    );
    assert_eq!(st10["collapse_copies"], 10);
    assert_eq!(st10["multi_allele_rows"], 1);
    assert_eq!(st10["fully_collapsed_rows"], 1);
    assert!(
        err10.contains("collapse_copies=10") && err10.contains("--collapse-copies 1"),
        "{err10}"
    );
    let rows10 = read_tsv(&out10);
    let r10 = find(&rows10, "GENEF", "M1");
    assert_eq!((&r10["ALLELES"][..], &r10["COLLAPSED"][..]), ("8", "8"));
    let p_bur10: f64 = r10["P_BURDEN"].parse().unwrap();
    let p_skato10: f64 = r10["P_SKATO"].parse().unwrap();
    assert!(
        (p_skato10 / p_bur10 - 1.0).abs() < 1e-3,
        "skato={p_skato10} bur={p_bur10}"
    );

    // 2. Default (`1`): collapses only singleton, preserves MAC 2..8 bidirectional signal!
    let out_def = store.path_str("out_def.tsv");
    let (st_def, err_def) =
        store.run_with_stderr("gene-test", &[&base[..], &["--out", &out_def]].concat());
    assert_eq!(st_def["collapse_copies"], 1);
    assert_eq!(st_def["multi_allele_rows"], 1);
    assert_eq!(st_def["fully_collapsed_rows"], 0);
    assert!(!err_def.contains("degenerate to Burden"), "{err_def}");
    let rows_def = read_tsv(&out_def);
    let r_def = find(&rows_def, "GENEF", "M1");
    assert_eq!((&r_def["ALLELES"][..], &r_def["COLLAPSED"][..]), ("8", "1"));
    let p_bur_def: f64 = r_def["P_BURDEN"].parse().unwrap();
    let p_skato_def: f64 = r_def["P_SKATO"].parse().unwrap();
    assert!(
        p_skato_def < p_bur_def * 1e-3 && p_skato_def < 1e-5,
        "skato={p_skato_def:.3e} bur={p_bur_def:.3e}"
    );

    // 3. `--collapse-copies 0`: disables collapsing completely (COLLAPSED == 0).
    let out_zero = store.path_str("out0.tsv");
    let (st_zero, _) = store.run_with_stderr(
        "gene-test",
        &[&base[..], &["--collapse-copies", "0", "--out", &out_zero]].concat(),
    );
    assert_eq!(st_zero["collapse_copies"], 0);
    let rows_zero = read_tsv(&out_zero);
    let r_zero = find(&rows_zero, "GENEF", "M1");
    assert_eq!(
        (&r_zero["ALLELES"][..], &r_zero["COLLAPSED"][..]),
        ("8", "0")
    );
    assert!(r_zero["P_SKATO"].parse::<f64>().unwrap() < p_bur_def * 1e-3);
}

#[test]
#[allow(clippy::too_many_lines)]
fn issue76_include_and_exclude_bed_on_gene_test_and_gwas() {
    let n = 200_usize;
    let store = Store::new();
    let mut vcf = vcf_header(n);
    push_site(&mut vcf, 10_000, &(50..60).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 10_100, &(60..70).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 10_200, &(70..80).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 50_000, &(0..8).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 50_100, &(8..16).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 50_200, &(16..24).collect::<Vec<_>>(), n);
    push_site(&mut vcf, 80_000, &(100..106).collect::<Vec<_>>(), n);
    let vcf_path = store.write("pkd1.vcf", &vcf);
    store.run("ingest", &["--input", &vcf_path, "--bulk-load"]);

    let ann = "\
CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tGNOMAD\n\
chr1\t10000\tA\tG\tPKD1\tHIGH\t0.0001\n\
chr1\t10100\tA\tG\tPKD1\tHIGH\t0.0001\n\
chr1\t10200\tA\tG\tPKD1\tHIGH\t0.0001\n\
chr1\t50000\tA\tG\tPKD1\tHIGH\t0.0001\n\
chr1\t50100\tA\tG\tPKD1\tHIGH\t0.0001\n\
chr1\t50200\tA\tG\tPKD1\tHIGH\t0.0001\n\
chr1\t80000\tA\tG\tOTHER\tHIGH\t0.0001\n";
    let ann_path = store.write("pkd1_ann.tsv", ann);
    store.run("annotate", &["--input", &ann_path, "--fields", "GNOMAD"]);

    let mut pheno = String::from("SAMPLE\tCASE\n");
    for s in 0..n {
        let _ = writeln!(pheno, "P{s:03}\t{}", usize::from(s < 50));
    }
    let pheno_path = store.write("pkd1_pheno.tsv", &pheno);

    let segdup_bed = store.write("giab segdup (ex1-33) #1, 'pkd1'.bed", "chr1\t9900\t10300\n");
    let extra_excl = store.write("exclude \"other\".bed", "chr1\t79900\t80100\n");
    let inc_a = store.write("target a (clean).bed", "chr1\t49900\t50150\n");
    let inc_b = store.write("target b, part2.bed", "chr1\t50150\t50300\n");

    // 1. Unmasked PKD1 vs `--exclude-bed` with `--mask`, `--rare-in`, `--genes`, `--where`.
    let raw_out = store.path_str("pkd1_raw.tsv");
    let clean_out = store.path_str("pkd1_clean.tsv");
    let common = [
        "--phenotypes",
        &pheno_path,
        "--case-control",
        "--mask",
        "M1=HIGH",
        "--rare-in",
        "GNOMAD=0.001",
        "--genes",
        "PKD1",
        "--max-af",
        "0.1",
    ];
    store.run("gene-test", &[&common[..], &["--out", &raw_out]].concat());
    store.run(
        "gene-test",
        &[
            &common[..],
            &[
                "--where",
                "pos == 50000 or pos >= 10000",
                "--exclude-bed",
                &segdup_bed,
                "--out",
                &clean_out,
            ],
        ]
        .concat(),
    );
    let raw_rows = read_tsv(&raw_out);
    let clean_rows = read_tsv(&clean_out);
    let raw_row = find(&raw_rows, "PKD1", "M1");
    let clean_row = find(&clean_rows, "PKD1", "M1");
    assert_eq!(
        (&raw_row["ALLELES"][..], &clean_row["ALLELES"][..]),
        ("6", "3")
    );
    let p_raw: f64 = raw_row["P_BURDEN"].parse().unwrap();
    let p_clean: f64 = clean_row["P_BURDEN"].parse().unwrap();
    assert!(
        p_clean < 1e-6 && p_clean < p_raw * 1e-4,
        "clean={p_clean:.3e} raw={p_raw:.3e}"
    );

    // 2. Default masks preserved when `--exclude-bed` is used without `--mask` or `--where`.
    let def_out = store.path_str("pkd1_def_excl.tsv");
    store.run(
        "gene-test",
        &[
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--max-af",
            "0.1",
            "--exclude-bed",
            &segdup_bed,
            "--exclude-bed",
            &extra_excl,
            "--out",
            &def_out,
        ],
    );
    let def_rows = read_tsv(&def_out);
    assert_eq!(find(&def_rows, "PKD1", "high")["ALLELES"], "3");
    assert_eq!(find(&def_rows, "PKD1", "high_moderate")["ALLELES"], "3");
    assert!(def_rows.iter().all(|r| r["GENE"] != "OTHER"));

    // 3. Repeatable `--include-bed` (OR) + `--exclude-bed` + `--where` on `warptile gwas`.
    let gwas_out = store.path_str("gwas_bed.tsv");
    store.run(
        "gwas",
        &[
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--where",
            "pos == 50000 or pos >= 50100",
            "--include-bed",
            &inc_a,
            "--include-bed",
            &inc_b,
            "--exclude-bed",
            &segdup_bed,
            "--out",
            &gwas_out,
        ],
    );
    let gwas_pos: Vec<String> = read_tsv(&gwas_out)
        .into_iter()
        .map(|r| r["POS"].clone())
        .collect();
    assert_eq!(gwas_pos, vec!["50000", "50100", "50200"]);

    // 4. Reject missing BED, unquotable path, and unbalanced-paren `--where` bypass (L4).
    let miss_out = store.path_str("miss_out.tsv");
    let missing = store.path_str("does_not_exist.bed");
    let res_miss = store.raw(
        "gwas",
        &[
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--exclude-bed",
            &missing,
            "--out",
            &miss_out,
        ],
    );
    assert!(!res_miss.status.success());

    let both_quotes = store.write("bad'and\"quotes.bed", "chr1\t0\t100\n");
    let res_quote = store.raw(
        "gwas",
        &[
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--include-bed",
            &both_quotes,
            "--out",
            &miss_out,
        ],
    );
    assert!(!res_quote.status.success());
    assert!(String::from_utf8_lossy(&res_quote.stderr).contains("both single and double quotes"));

    let res_bypass = store.raw(
        "gwas",
        &[
            "--phenotypes",
            &pheno_path,
            "--case-control",
            "--where",
            "pos == 10000) or (pos >= 10000",
            "--exclude-bed",
            &segdup_bed,
            "--out",
            &miss_out,
        ],
    );
    assert!(
        !res_bypass.status.success(),
        "unbalanced-paren bypass must fail"
    );

    // 5. CLI `--help` documents `--exclude-bed` and `--transcripts-with CANONICAL`.
    let help = Command::new(env!("CARGO_BIN_EXE_warptile"))
        .args(["gene-test", "--help"])
        .output()
        .unwrap();
    assert!(help.status.success());
    let help_text = String::from_utf8_lossy(&help.stdout);
    for needle in [
        "--collapse-copies",
        "--control-mask",
        "--exclude-from-gene-p",
        "--include-bed",
        "--exclude-bed",
        "--transcripts-with CANONICAL",
    ] {
        assert!(
            help_text.contains(needle),
            "missing {needle} in gene-test --help"
        );
    }
}
