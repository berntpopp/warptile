//! Large deletions: found by regions far behind their start, and told apart in the summaries that
//! `gene-test` gives to `meta-gene` (`#86`).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::fs;

use common::Store;

const PEOPLE: usize = 40;
/// Start, end, type, and which people carry it.
const EVENTS: [(u32, u32, &str, usize); 7] = [
    (1_000, 5_000, "DEL", 5),
    (1_000, 400_000, "DEL", 7),
    (1_000, 900_000, "DEL", 9),
    (1_000, 900_000, "DUP:TANDEM", 6),
    (1_000, 1_000, "INS", 11),
    (1_000, 1_000, "INS", 8),
    (300_000, 310_000, "DEL", 4),
];

fn store(first: usize) -> Store {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
         ##INFO=<ID=SVLEN,Number=1,Type=Integer,Description=\"Length\">\n\
         ##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    let mut traits = String::from("sample\tq\n");
    for i in 0..PEOPLE {
        let _ = write!(vcf, "\tP{}", first + i);
        let _ = writeln!(traits, "P{}\t{}", first + i, (first + i) * 37 % 23);
    }
    for (nth, (start, end, kind, every)) in EVENTS.into_iter().enumerate() {
        let sv = &kind[..3];
        let length = if sv == "INS" { 300 + nth } else { 0 };
        let length = if length > 0 {
            format!("END={start};SVLEN={length}")
        } else {
            format!("END={end}")
        };
        let _ = write!(
            vcf,
            "\nchr1\t{start}\t.\tC\t<{kind}>\t.\tPASS\tSVTYPE={sv};{length}\tGT"
        );
        for i in 0..PEOPLE {
            let genotype = if (i + nth) % every == 0 { "0/1" } else { "0/0" };
            let _ = write!(vcf, "\t{genotype}");
        }
    }
    let vcf = store.write("events.vcf", &(vcf + "\n"));
    store.run("ingest", &["--input", &vcf]);
    store.write("traits.tsv", &traits);
    store.write("far.bed", "chr1\t350000\t351000\tEXON\n");
    store
}

/// Number of alleles in `file`.
fn alleles(file: &str) -> usize {
    let text = fs::read_to_string(file).unwrap();
    text.lines().filter(|l| l.starts_with("chr1\t")).count()
}

#[test]
fn regions_find_deletions_that_start_far_before() {
    let store = store(0);
    let bed = store.path("far.bed");
    let traits = store.path("traits.tsv");
    let out = store.path("out.tsv");
    let own = format!("in_bed(@{bed})");
    let gwas = ["--phenotypes", &traits, "--out", &out, "--where", &own];
    store.run("gwas", &gwas);
    assert_eq!(alleles(&out), 3);
    let genes = ["--phenotypes", &traits, "--max-af", "0.5", "--out", &out];
    let column = |args: &[&str]| {
        store.run("gene-test", &[&genes[..], args].concat());
        let text = fs::read_to_string(&out).unwrap();
        let row = text.lines().nth(1).expect("the region has alleles");
        row.split('\t').nth(8).unwrap().to_owned()
    };
    assert_eq!(column(&["--regions", &bed]), "3");
    assert_eq!(
        column(&["--regions", &bed, "--where", "alt == \"<DEL>\""]),
        "2"
    );
    let rows = |command: &str, args: &[&str]| {
        let status = store.run(command, &[args, &["--out", &out]].concat());
        (alleles(&out), status)
    };
    assert_eq!(rows("query", &["--mode", "summary", "--where", &own]).0, 3);
}

#[test]
fn exports_of_a_region_have_events_that_start_far_before() {
    let store = store(0);
    let genome = store.write("genome.fa", &format!(">chr1\n{}\n", "C".repeat(2_000)));
    let region = ["--regions", "chr1:350000-351000"];
    // A `V9` store reads the sites of a region in another way.
    for version in ["v8", "v9"] {
        if version == "v9" {
            store.run("migrate", &["--to-v9"]);
        }
        for format in ["vcf", "bcf", "parquet", "pgen", "vcz", "vrs"] {
            let out = store.path(&format!("{version}.{format}"));
            let mut args = vec!["--format", format, "--output", &out];
            args.extend(region);
            if format == "vrs" {
                args.extend(["--reference", &genome]);
            }
            let status = store.run("export", &args);
            let count = ["records", "variants", "rows", "sites", "alleles"];
            let count = count.iter().find_map(|key| status[*key].as_u64());
            assert_eq!(count, Some(3), "{version} {format}: {status}");
        }
    }
}

#[test]
fn events_at_one_position_stay_apart_in_the_meta_analysis() {
    let mut inputs = Vec::new();
    let stores = [store(0), store(100)];
    for store in &stores {
        let bed = store.write("all.bed", "chr1\t900\t1000000\tGENE\n");
        let (traits, out) = (store.path("traits.tsv"), store.path("genes.tsv"));
        let prefix = store.path("summary");
        let args = [
            "--phenotypes",
            &traits,
            "--regions",
            &bed,
            "--max-af",
            "0.5",
        ];
        let export = ["--export-summary", &prefix, "--out", &out];
        store.run("gene-test", &[&args[..], &export].concat());
        let text = fs::read_to_string(format!("{prefix}.sumstats.tsv")).unwrap();
        let ids = text.lines().filter(|l| l.starts_with("GENE\t.\t"));
        let ids: BTreeSet<String> = ids
            .map(|l| l.split('\t').nth(11).unwrap().to_owned())
            .collect();
        assert_eq!(ids.len(), EVENTS.len(), "{ids:?}");
        assert!(ids.contains("chr1:1000-400000:C:<DEL>"), "{ids:?}");
        inputs.push(prefix);
    }
    let out = stores[0].path("meta.tsv");
    let args = ["meta-gene", "--max-af", "0.5", "--out", &out];
    let args = [&args[..], &["--input", &inputs[0], "--input", &inputs[1]]].concat();
    let done = common::warptile(&args);
    let message = String::from_utf8_lossy(&done.stderr);
    assert!(done.status.success(), "{message}");
    let text = fs::read_to_string(&out).unwrap();
    let row: Vec<&str> = text.lines().nth(1).unwrap().split('\t').collect();
    // Two cohorts, and each event counted once.
    assert_eq!((row[7], row[11]), ("2", "7"), "{text}");
}
