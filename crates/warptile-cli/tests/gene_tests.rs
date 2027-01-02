//! End-to-end tests of `warptile gene-test`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::Value;

const PEOPLE: usize = 400;
type Row = BTreeMap<String, String>;

struct Store {
    dir: tempfile::TempDir,
}

/// Sites as position, carriers and annotation (`SYMBOL|IMPACT` entries, `CADD`).
struct Site {
    pos: u32,
    carriers: Vec<usize>,
    missing: Vec<usize>,
    genes: &'static [(&'static str, &'static str)],
    cadd: Option<f32>,
}

/// The first quarter of the people are cases. `AAA` has carriers mostly among them and spans two
/// windows; `BBB` lies inside its intron, on the other strand.
fn sites() -> Vec<Site> {
    let every = |start: usize, step: usize, n: usize| (0..n).map(|i| start + i * step).collect();
    let site = |pos, carriers, genes, cadd| Site {
        pos,
        carriers,
        missing: Vec::new(),
        genes,
        cadd,
    };
    let mut out = vec![
        site(1_000, every(0, 3, 6), &[("AAA", "HIGH")], None),
        site(1_100, every(1, 40, 2), &[("AAA", "MODERATE")], Some(25.0)),
        site(1_200, every(150, 60, 4), &[("AAA", "MODERATE")], Some(3.0)),
        site(
            30_000,
            every(7, 50, 7),
            &[("AAA", "MODIFIER"), ("BBB", "HIGH")],
            None,
        ),
        site(70_000, every(2, 9, 8), &[("AAA", "HIGH")], None),
        // Too frequent for the default limit.
        site(70_100, every(0, 8, 50), &[("AAA", "HIGH")], None),
        site(140_000, every(5, 50, 7), &[("CCC", "HIGH")], None),
        // Missing in 15 of 100 cases.
        site(140_100, every(300, 3, 5), &[("CCC", "HIGH")], None),
    ];
    out[7].missing = (0..15).collect();
    out
}

fn cohort(sites: &[Site]) -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for i in 0..PEOPLE {
        let _ = write!(text, "\tP{i}");
    }
    for site in sites {
        let _ = write!(text, "\nchr1\t{}\t.\tA\tG\t.\tPASS\t.\tGT", site.pos);
        for i in 0..PEOPLE {
            text.push_str(if site.missing.contains(&i) {
                "\t./."
            } else if site.carriers.contains(&i) {
                "\t0/1"
            } else {
                "\t0/0"
            });
        }
    }
    text + "\n"
}

fn annotation(sites: &[Site]) -> String {
    let mut text = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
         Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|CADD\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    for site in sites {
        let cadd = site.cadd.map(|c| c.to_string()).unwrap_or_default();
        let entry = |(gene, impact): &(&str, &str)| {
            let term = match *impact {
                "HIGH" => "stop_gained",
                "MODERATE" => "missense_variant",
                _ => "intron_variant",
            };
            format!("G|{term}|{impact}|{gene}|ENSG_{gene}|Transcript|T_{gene}|{cadd}")
        };
        let entries: Vec<String> = site.genes.iter().map(entry).collect();
        let entries = entries.join(",");
        let _ = writeln!(text, "chr1\t{}\t.\tA\tG\t.\t.\tCSQ={entries}", site.pos);
    }
    text
}

impl Store {
    fn new() -> Self {
        let store = Self {
            dir: tempfile::tempdir().unwrap(),
        };
        let sites = sites();
        store.run("init", &[]);
        let vcf = store.write("cohort.vcf", &cohort(&sites));
        store.run("ingest", &["--input", &vcf, "--bulk-load"]);
        let vcf = store.write("vep.vcf", &annotation(&sites));
        store.run("annotate", &["--input", &vcf, "--fields", "CADD"]);
        let mut text = String::from("SAMPLE\tcase\tvalue\n");
        for i in 0..PEOPLE {
            let value = f64::from(u32::try_from(i * 7919 % 401).unwrap()) / 100.0;
            let _ = writeln!(text, "P{i}\t{}\t{value}", u8::from(i < PEOPLE / 4));
        }
        store.write("traits.tsv", &text);
        let case: Vec<&str> = text
            .lines()
            .map(|l| l.rsplit_once('\t').unwrap().0)
            .collect();
        store.write("case.tsv", &case.join("\n"));
        let value = |l: &str| {
            let cells: Vec<&str> = l.split('\t').collect();
            format!("{}\t{}", cells[0], cells[2])
        };
        let value: Vec<String> = text.lines().map(value).collect();
        store.write("value.tsv", &value.join("\n"));
        store
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn write(&self, name: &str, text: &str) -> String {
        fs::write(self.path(name), text).unwrap();
        self.path(name).to_str().unwrap().to_owned()
    }

    fn output(&self, command: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([command, "--plaintext", "--store"])
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let out = self.output(command, args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{command} {args:?}: {err}");
        serde_json::from_slice(&out.stdout).unwrap()
    }

    /// Table that a command writes for a trait file.
    fn table(&self, command: &str, traits: &str, args: &[&str]) -> Vec<Row> {
        let (traits, out) = (self.path(traits), self.path("out.tsv"));
        let files = [
            "--phenotypes",
            traits.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ];
        self.run(command, &[&files[..], args].concat());
        let text = fs::read_to_string(&out).unwrap();
        let mut lines = text.lines().map(|l| l.split('\t').map(str::to_owned));
        let header: Vec<String> = lines.next().unwrap().collect();
        let row = |cells| {
            let cells: Vec<String> = Iterator::collect(cells);
            assert_eq!(cells.len(), header.len(), "{cells:?}");
            header.iter().cloned().zip(cells).collect()
        };
        lines.map(row).collect()
    }

    fn error(&self, args: &[&str]) -> String {
        let (traits, out) = (self.path("case.tsv"), self.path("refused.tsv"));
        let files = [
            "--phenotypes",
            traits.to_str().unwrap(),
            "--out",
            out.to_str().unwrap(),
        ];
        let result = self.output("gene-test", &[&files[..], args].concat());
        assert!(!result.status.success(), "{args:?} succeeded");
        assert!(!out.exists());
        String::from_utf8_lossy(&result.stderr).into_owned()
    }
}

fn find<'a>(rows: &'a [Row], gene: &str, mask: &str) -> &'a Row {
    let mut found = rows
        .iter()
        .filter(|r| r["GENE"] == gene && r["MASK"] == mask);
    let row = found.next().unwrap_or_else(|| panic!("{gene} {mask}"));
    assert!(found.next().is_none(), "{gene} {mask} twice");
    row
}

fn number(row: &Row, column: &str) -> f64 {
    row[column].parse().unwrap()
}

fn cells<'a>(row: &'a Row, columns: &[&str]) -> Vec<&'a str> {
    columns.iter().map(|c| row[*c].as_str()).collect()
}

#[test]
fn masks_genes_and_counts() {
    let store = Store::new();
    let rows = store.table("gene-test", "case.tsv", &["--case-control"]);
    let columns = [
        "CHROM",
        "START",
        "END",
        "GENE_ID",
        "ALLELES",
        "CARRIERS_CASES",
        "CARRIERS_CONTROLS",
        "N_CASES",
        "N_CONTROLS",
    ];
    // From both windows of the gene.
    let high = find(&rows, "AAA", "high");
    assert_eq!(high["ALLELES"], "2");
    assert_eq!(high["CARRIERS_CASES"], "14");
    assert!(number(high, "P") < 1e-6);
    let both = find(&rows, "AAA", "high_moderate");
    assert_eq!(
        cells(both, &columns),
        [
            "chr1", "1000", "70000", "ENSG_AAA", "4", "16", "4", "100", "300"
        ]
    );
    // The allele at 30000 has a high impact on BBB alone.
    assert_eq!(
        cells(find(&rows, "BBB", "high"), &columns),
        [
            "chr1", "30000", "30000", "ENSG_BBB", "1", "2", "5", "100", "300"
        ]
    );
    let c = find(&rows, "CCC", "high");
    assert_eq!(cells(c, &["ALLELES", "LOW_CALL_RATE"]), ["1", "1"]);
    let c = store.table(
        "gene-test",
        "case.tsv",
        &["--case-control", "--min-call-rate", "0.8", "--genes", "CCC"],
    );
    assert!(c.iter().all(|r| r["GENE"] == "CCC"));
    let c = find(&c, "CCC", "high");
    assert_eq!(cells(c, &["ALLELES", "LOW_CALL_RATE"]), ["2", "0"]);
}

#[test]
fn one_allele_gives_the_result_of_gwas() {
    let store = Store::new();
    for (traits, case_control) in [("case.tsv", true), ("value.tsv", false)] {
        let model: &[&str] = if case_control {
            &["--case-control"]
        } else {
            &[]
        };
        let genes = store.table("gene-test", traits, model);
        let gene = find(&genes, "BBB", "high");
        let alleles = store.table("gwas", traits, model);
        let allele = alleles.iter().find(|r| r["POS"] == "30000").unwrap();
        for column in ["BETA", "SE"] {
            let (a, b) = (number(gene, column), number(allele, column));
            assert!(
                (a - b).abs() < 2e-6 * a.abs().max(1.0),
                "{traits} {column}: {a} {b}"
            );
        }
        let p = number(allele, "P");
        for column in ["P_BURDEN", "P_SKAT", "P_ACATV", "P"] {
            let gene = number(gene, column);
            assert!(
                (gene / p - 1.0).abs() < 1e-3,
                "{traits} {column}: {gene} {p}"
            );
        }
    }
}

#[test]
fn own_masks_and_limits() {
    let store = Store::new();
    let args = [
        "--case-control",
        "--mask",
        "damaging=HIGH,missense_variant+CADD>=20",
        "--mask",
        "missense=missense_variant",
        "--max-af",
        "0.01,0.1",
        "--genes",
        "ENSG_AAA,AAA",
    ];
    let rows = store.table("gene-test", "case.tsv", &args);
    let summary: Vec<_> = rows
        .iter()
        .map(|r| cells(r, &["MASK", "MAX_AF", "ALLELES"]).join(" "))
        .collect();
    assert_eq!(
        summary,
        [
            "damaging 0.01 3",
            "damaging 0.1 4",
            "missense 0.01 2",
            "missense 0.1 2",
            "ALL NA NA"
        ]
    );
    // Alleles without the number count as rare.
    let args = ["--case-control", "--genes", "AAA", "--rare-in", "CADD=5"];
    let rows = store.table("gene-test", "case.tsv", &args);
    assert_eq!(find(&rows, "AAA", "high_moderate")["ALLELES"], "3");
}

/// Statistics and counts, without the names of the set and the mask.
fn numbers(row: &Row) -> Row {
    let is_name = |column: &str| ["GENE", "GENE_ID", "MASK"].contains(&column);
    let cells = row.iter().filter(|(column, _)| !is_name(column));
    cells.map(|(c, v)| (c.clone(), v.clone())).collect()
}

#[test]
fn expressions_make_the_same_masks() {
    let store = Store::new();
    let args = [
        "--case-control",
        "--mask",
        "a=HIGH,missense_variant+CADD>=20",
        "--mask-where",
        "b=impact == HIGH or effect == missense_variant and CADD >= 20",
        "--mask-where",
        "c = ac(controls_only) >= 1 and impact >= MODERATE",
        "--group",
        "controls_only=index >= 100",
    ];
    let mut index = String::from("SAMPLE\tindex\n");
    for i in 0..PEOPLE {
        let _ = writeln!(index, "P{i}\t{i}");
    }
    let index = store.write("index.tsv", &index);
    store.run("samples", &["--input", &index]);
    let rows = store.table("gene-test", "case.tsv", &args);
    for gene in ["AAA", "BBB", "CCC"] {
        assert_eq!(
            numbers(find(&rows, gene, "a")),
            numbers(find(&rows, gene, "b"))
        );
    }
    // Only 1200 and 70100, which is too frequent, have carriers among them.
    assert_eq!(find(&rows, "AAA", "c")["ALLELES"], "1");
}

#[test]
fn the_limit_is_for_the_frequency_among_the_tested() {
    let store = Store::new();
    let alleles = |tested: &dyn Fn(usize) -> bool| {
        let mut text = String::from("SAMPLE\tvalue\n");
        for i in (0..PEOPLE).filter(|i| tested(*i)) {
            let _ = writeln!(text, "P{i}\t{}", i * 7919 % 401);
        }
        store.write("some.tsv", &text);
        let args = ["--mask", "m=HIGH,missense_variant"];
        let rows = store.table("gene-test", "some.tsv", &args);
        rows.iter()
            .filter(|r| r["GENE"] == "AAA")
            .map(|r| r["ALLELES"].clone())
            .collect::<Vec<_>>()
    };
    // 1200 has 4 carriers in the store, and one of them is among these 40 people.
    assert_eq!(
        alleles(&|i| (201..241).contains(&i) && i % 8 != 0 || i == 210),
        ["0"; 0]
    );
    // 70100 has 50 carriers in the store, and one is among these.
    assert_eq!(alleles(&|i| i % 8 != 0 || i == 8), ["5"]);
}

#[test]
fn regions_are_tested_like_genes() {
    let store = Store::new();
    let bed = store.write(
        "regions.bed",
        "chr1\t999\t1200\tsplit\nchr1\t29999\t30000\tpoint\nchr1\t69000\t71000\tsplit\n\
         chr1\t29000\t31000\twide\nchr1\t5\t9\tempty\n",
    );
    let genes = store.table("gene-test", "case.tsv", &["--case-control"]);
    let run = |args: &[&str]| {
        let args = [&["--case-control", "--regions", &bed], args].concat();
        store.table("gene-test", "case.tsv", &args)
    };
    let all = run(&[]);
    let same = |rows: &[Row], region, mask, gene, gene_mask| {
        let (region, gene) = (find(rows, region, mask), find(&genes, gene, gene_mask));
        assert_eq!(numbers(region), numbers(gene));
        assert_eq!(region["GENE_ID"], ".");
    };
    same(&all, "split", "all", "AAA", "high_moderate");
    same(&all, "point", "all", "BBB", "high");
    same(&all, "wide", "all", "BBB", "high");
    assert!(all.iter().all(|row| row["GENE"] != "empty"));
    let high = run(&["--mask-where", "high=impact == HIGH"]);
    same(&high, "split", "high", "AAA", "high");
    let one = run(&["--where", "pos != 1200 and pos != 1100"]);
    same(&one, "split", "where", "AAA", "high");
}

/// Sets, annotation and masks of REGENIE for the effects of `sites`, with alleles that the store does not
/// have.
const SET_FILES: [&str; 3] = [
    "AAA 1 1000 1:1000:A:G,1:1100:A:G,1:1200:A:G,1:30000:A:G,1:70000:A:G,1:70100:A:G,1:5:C:T\n\
     BBB\t1\t30000\t1:30000:A:G\n\
     CCC 1 140000 1:140100:A:G,1:140000:A:G,1:140000:A:C\n",
    "1:1000:A:G AAA LoF\n1:1100:A:G AAA missense\n1:1200:A:G\tAAA\tmissense 0.5\n\
     1:30000:A:G BBB LoF\n1:70000:A:G AAA LoF\n1:70100:A:G AAA LoF\n\
     1:140000:A:G CCC LoF\n1:140100:A:G CCC LoF\n1:140000:A:C CCC LoF\n\
     1:140000:A:C DDD LoF\n\n1:5:C:T AAA missense\n",
    "high LoF\nhigh_moderate LoF,missense,splice\nrest NULL\n",
];

/// Writes the files and returns arguments that use them.
fn with_files(store: &Store, texts: [&str; 3]) -> Vec<String> {
    let mut args = vec!["--case-control".to_owned()];
    let options = ["--set-list", "--anno-file", "--mask-def"];
    for (option, text) in options.into_iter().zip(texts) {
        args.extend([option.to_owned(), store.write(&option[2..], text)]);
    }
    args
}

#[test]
fn files_of_regenie_make_the_same_masks() {
    let store = Store::new();
    let args = with_files(&store, SET_FILES);
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    let genes = store.table("gene-test", "case.tsv", &["--case-control"]);
    let all = store.table("gene-test", "case.tsv", &args);
    for gene in ["AAA", "BBB", "CCC"] {
        for mask in ["high", "high_moderate"] {
            let expected = numbers(find(&genes, gene, mask));
            assert_eq!(numbers(find(&all, gene, mask)), expected);
        }
    }
    // Listed for the gene, but not in the annotation file.
    let rest = find(&all, "AAA", "rest");
    let columns = ["ALLELES", "CARRIERS_CASES", "BETA", "P_BURDEN", "P_SKAT"];
    let expected = cells(find(&all, "BBB", "high"), &columns);
    assert_eq!(cells(rest, &columns), expected);
    let some = [&args[..], &["--genes", "BBB", "--where", "pos > 2"]].concat();
    let some = store.table("gene-test", "case.tsv", &some);
    let tested = some.iter().filter(|row| row["MASK"] != "ALL");
    assert!(tested.map(|row| &row["GENE"]).eq(["BBB", "BBB"]));

    let (traits, out) = (store.path("case.tsv"), store.path("out.tsv"));
    let more = ["--phenotypes", traits.to_str().unwrap(), "--out"];
    let args = [&args[..], &more, &[out.to_str().unwrap()]].concat();
    let files = &store.run("gene-test", &args)["set_files"];
    for (key, expected) in [
        ("alleles_of_sets", 11),
        ("alleles_without_annotation", 1),
        ("alleles_in_masks", 11),
        ("alleles_not_in_store", 2),
    ] {
        assert_eq!(files[key], expected, "{key}");
    }
    let without = &files["categories_without_alleles"];
    assert_eq!(without, &serde_json::json!(["splice"]));
    assert_eq!(files["alleles_not_in_store_examples"][0], "1:5:C:T");
}

#[test]
fn unusable_files_of_regenie_are_refused() {
    let store = Store::new();
    let [sets, annotation, masks] = SET_FILES;
    let twice = "AAA 1 9 1:1000:A:G\nAAA 1 9 1:1:A:G";
    let (absent, of_absent) = ("AAA 1 9 1:1:A:G", "1:1:A:G AAA LoF");
    let several = "1:1000:A:G AAA LoF\n1:1000:A:G AAA low";
    let bad_extra = "1:1000:A:G AAA domain LoF extra_bad";
    let of_rs = "\"rs12\" is not chr:pos:ref:alt";
    for (texts, message) in [
        ([twice, annotation, masks], "line 2: the set \"AAA\""),
        (["AAA 1 1:1:A:G", annotation, masks], "line 1: not a set"),
        (["AAA 1 9 rs12", "rs12 AAA LoF", masks], of_rs),
        ([absent, of_absent, masks], "any of the 1 alleles"),
        ([sets, bad_extra, masks], "line 1: unexpected extra columns"),
        ([sets, "1:1000:A:G AAA", masks], "line 1: not an allele"),
        ([sets, several, masks], "several categories"),
        ([sets, annotation, "m stop"], "which has LoF, missense"),
        ([sets, annotation, "ALL LoF"], "ALL"),
        ([sets, annotation, "m LoF\nm missense"], "different names"),
    ] {
        let args = with_files(&store, texts);
        let args: Vec<&str> = args.iter().map(String::as_str).collect();
        let error = store.error(&args);
        assert!(error.contains(message), "{message}: {error}");
    }
}

#[test]
fn a_number_counts_only_for_its_gene() {
    let store = Store::new();
    let table = store.write(
        "scores.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCADD\n\
         chr1\t30000\tA\tG\tAAA\tMODERATE\t2\n\
         chr1\t30000\tA\tG\tBBB\tMODERATE\t30\n",
    );
    store.run("annotate", &["--input", &table, "--fields", "CADD"]);
    let genes = |args: &[&str]| -> Vec<String> {
        let args = [&["--case-control"], args].concat();
        let rows = store.table("gene-test", "case.tsv", &args);
        let tested = rows.iter().filter(|r| r["MASK"] != "ALL");
        tested.map(|r| r["GENE"].clone()).collect()
    };
    assert_eq!(genes(&["--mask", "m=MODERATE+CADD>=20"]), ["BBB"]);
    assert_eq!(genes(&["--mask", "m=MODERATE+CADD<=5"]), ["AAA"]);
    assert_eq!(
        genes(&["--mask", "m=MODERATE", "--rare-in", "CADD=5"]),
        ["AAA"]
    );
}

#[test]
fn rank_normalisation_only_needs_the_order() {
    let store = Store::new();
    let args = ["--rank-normalize"];
    let first = store.table("gene-test", "value.tsv", &args);
    let text = fs::read_to_string(store.path("value.tsv")).unwrap();
    let mut lines = text.lines();
    let mut out = format!("{}\n", lines.next().unwrap());
    for line in lines {
        let (name, value) = line.split_once('\t').unwrap();
        let _ = writeln!(
            out,
            "{name}\t{}",
            (value.parse::<f64>().unwrap() * 3.0).exp()
        );
    }
    store.write("skewed.tsv", &out);
    assert_eq!(first, store.table("gene-test", "skewed.tsv", &args));
    assert_ne!(first, store.table("gene-test", "skewed.tsv", &[]));
}

#[test]
fn unusable_input_is_refused_without_output() {
    let store = Store::new();
    for (args, message) in [
        (&["--mask", "m=REVEL>=0.5"][..], "CADD"),
        (&["--mask", "m=frameshift"], "frameshift"),
        (&["--mask", "a=HIGH", "--mask", "a=LOW"], "different names"),
        (&["--genes", "ZZZ"], "ZZZ"),
        (&["--annotation", "other"], "other"),
        (&["--contig", "scaffold_9"], "scaffold_9"),
        (&["--max-af", "0"], "--max-af"),
        (&["--weights", "1"], "--weights"),
        (&["--min-call-rate", "90"], "--min-call-rate"),
        (&["--mask-where", "m=REVEL >= 0.5"], "mask m"),
        (&["--mask-where", "impact >= HIGH"], "NAME=EXPR"),
        (&["--mask-where", "ALL=pos > 1"], "ALL"),
        (&["--regions", "missing.bed"], "missing.bed"),
    ] {
        let error = store.error(&[&["--case-control"][..], args].concat());
        assert!(error.contains(message), "{args:?}: {error}");
    }
}

#[test]
fn a_trait_without_variance_left_has_no_result() {
    let store = Store::new();
    let age = |i: usize| f64::from(u32::try_from(i * 37 % 61).unwrap());
    let (mut constant, mut explained) = ("S\ty\n".to_owned(), "S\ty\n".to_owned());
    let mut covariates = "S\tage\n".to_owned();
    for i in 0..PEOPLE {
        let _ = writeln!(constant, "P{i}\t0.3");
        let _ = writeln!(explained, "P{i}\t{}", 0.7f64.mul_add(age(i), 1.1));
        let _ = writeln!(covariates, "P{i}\t{}", age(i));
    }
    store.write("constant.tsv", &constant);
    store.write("explained.tsv", &explained);
    let covariates = store.write("age.tsv", &covariates);
    let kin = "#IID1\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\nP0\tP1\t9\t0.1\t0\t0.25\n";
    let kin = store.write("kin.tsv", kin);
    let covariates = ["--covariates", covariates.as_str()];
    for traits in ["constant.tsv", "explained.tsv"] {
        for more in [&[][..], &["--related", &kin]] {
            let args = [&covariates[..], more].concat();
            for (command, column) in [("gene-test", "BETA"), ("gene-test", "P"), ("gwas", "P")] {
                let rows = store.table(command, traits, &args);
                assert_ne!(rows.len(), 0);
                for row in rows {
                    assert_eq!(row[column], "NA", "{command} {traits} {more:?}");
                }
            }
        }
        let args = [&covariates[..], &["--interaction", "age"]].concat();
        for row in store.table("gwas", traits, &args) {
            assert_eq!(row["P_GXE"], "NA", "{traits}");
        }
    }
}

#[test]
fn effects_on_traits_in_small_units_keep_their_digits() {
    let store = Store::new();
    let mut covariates = "S\tage\n".to_owned();
    for i in 0..PEOPLE {
        let _ = writeln!(covariates, "P{i}\t{}", i * 37 % 61);
    }
    let covariates = store.write("age.tsv", &covariates);
    let values = fs::read_to_string(store.path("value.tsv")).unwrap();
    let (header, values) = values.split_once('\n').unwrap();
    let small = values.trim_end().replace('\n', "e-9\n");
    store.write("small.tsv", &format!("{header}\n{small}e-9\n"));
    let gxe = ["--covariates", covariates.as_str(), "--interaction", "age"];
    for (command, args, columns) in [
        ("gene-test", &[][..], &["BETA", "SE"][..]),
        ("gwas", &gxe, &["BETA_G", "SE_G", "BETA_GXE", "SE_GXE"]),
    ] {
        let [large, small] = ["value.tsv", "small.tsv"].map(|t| store.table(command, t, args));
        let rows = large.iter().zip(&small);
        for (large, small) in rows.filter(|(l, _)| l[columns[0]] != "NA") {
            for column in columns {
                let ratio = number(small, column) / number(large, column);
                assert!(
                    (ratio * 1e9 - 1.0).abs() < 2e-5,
                    "{command} {column} {ratio}"
                );
            }
        }
    }
}
