//! `warptile gene-test --loco` against `warptile gwas --loco`: a gene with one allele is tested like
//! the allele.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use common::Store;
use serde_json::Value;

const PEOPLE: usize = 300;
const SITES: usize = 45;
const CONTIGS: [&str; 3] = ["chr1", "chr2", "chr3"];

type Row = BTreeMap<String, String>;

/// A number between 0 and 1 without a pattern.
fn noise(seed: usize) -> f64 {
    let seed = f64::from(u32::try_from(seed).unwrap());
    ((seed * 12.9898).sin() * 43_758.545).fract().abs()
}

/// Copies of the second allele, whose frequency is between 0.02 and 0.5. People 2 k and 2 k + 1 share
/// one of their two chromosomes, as siblings do on average.
fn copies(site: usize, person: usize) -> u8 {
    let frequency = 0.02 + 0.48 * noise(site + 7);
    let one = |seed: usize| u8::from(noise(site * 1_000 + seed + 10_000) < frequency);
    one(person / 2) + one(400 + person)
}

/// A gene for each site, and one with those at the same place on each chromosome.
fn store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from("##fileformat=VCFv4.2\n");
    let mut effects = String::from("CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\n");
    for contig in CONTIGS {
        writeln!(vcf, "##contig=<ID={contig},length=242193529>").unwrap();
    }
    vcf.push_str(
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    for person in 0..PEOPLE {
        write!(vcf, "\tP{person}").unwrap();
    }
    let mut values = vec![0.0; PEOPLE];
    for (nth, contig) in CONTIGS.iter().enumerate() {
        for site in 0..SITES {
            let (pos, id) = (site * 40_000 + 100, nth * SITES + site);
            write!(vcf, "\n{contig}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT").unwrap();
            writeln!(effects, "{contig}\t{pos}\tA\tG\tG{id}\tHIGH").unwrap();
            if site < 5 {
                writeln!(effects, "{contig}\t{pos}\tA\tG\tMANY\tHIGH").unwrap();
            }
            let effect = noise(id + 500) - 0.5;
            for (person, value) in values.iter_mut().enumerate() {
                let copies = copies(id, person);
                vcf.push_str(["\t0/0", "\t0/1", "\t1/1"][usize::from(copies)]);
                *value += effect * f64::from(copies);
            }
        }
    }
    vcf.push('\n');
    let vcf = store.write("cohort.vcf", &vcf);
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    let effects = store.write("effects.tsv", &effects);
    store.run("annotate", &["--input", &effects]);
    let mut traits = String::from("sample\tlevel\tstatus\tage\n");
    let mut pairs = String::from("IID1\tIID2\tKINSHIP\n");
    let mean = values.iter().sum::<f64>() / f64::from(u32::try_from(PEOPLE).unwrap());
    for (person, value) in values.iter().enumerate() {
        let (value, age) = (value + noise(person + 90_000), noise(person + 70_000));
        let status = if value + age > mean + 1.0 {
            "case"
        } else {
            "control"
        };
        writeln!(traits, "P{person}\t{value}\t{status}\t{age}").unwrap();
        if person % 2 == 1 {
            writeln!(pairs, "P{}\tP{person}\t0.25", person - 1).unwrap();
        }
    }
    let traits = store.write("traits.tsv", &traits);
    store.run("samples", &["--input", &traits]);
    store.write("pairs.tsv", &pairs);
    // Every third person has no reads at some of the sites.
    let all = CONTIGS
        .map(|contig| format!("{contig}\t0\t9000000\n"))
        .concat();
    let part = all.replace("chr2\t0", "chr2\t200000");
    let kits = [store.write("all.bed", &all), store.write("part.bed", &part)];
    let mut list = String::new();
    for person in 0..PEOPLE {
        let kit = &kits[usize::from(person % 3 == 0)];
        writeln!(list, "P{person}\t{kit}").unwrap();
    }
    let list = store.write("kits.tsv", &list);
    store.run("coverage", &["--list", &list, "--targets"]);
    store
}

fn table(store: &Store, command: &str, args: &[&str]) -> (Value, Vec<Row>) {
    let out = store.path("out.tsv");
    let status = store.run(command, &[args, &["--out", &out]].concat());
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines().map(|line| line.split('\t').map(str::to_owned));
    let header: Vec<String> = lines.next().unwrap().collect();
    let rows = lines.map(|cells| header.iter().cloned().zip(cells).collect());
    (status, rows.collect())
}

fn number(row: &Row, column: &str) -> f64 {
    row[column].parse().unwrap()
}

/// Compares every gene of one allele with the allele, and returns the rows of the genes.
fn compare(store: &Store, args: &[&str], least: usize) -> (Value, Vec<Row>) {
    let genes = [
        "--max-af",
        "0.5",
        "--mask",
        "all=HIGH",
        "--min-call-rate",
        "0.5",
    ];
    let (status, genes) = table(store, "gene-test", &[args, &genes].concat());
    // Gene tests expand the likelihood of people without a rare allele.
    let is_logistic = args.contains(&"--case-control");
    let fast: &[&str] = if is_logistic { &["--fast-firth"] } else { &[] };
    let (of_alleles, alleles) = table(store, "gwas", &[args, fast].concat());
    assert_eq!(status["loco"], of_alleles["loco"]);
    let alleles: BTreeMap<_, _> = alleles
        .iter()
        .map(|row| ((&row["CHROM"], &row["POS"]), row))
        .collect();
    let mut compared = 0;
    for gene in genes.iter().filter(|gene| gene["ALLELES"] == "1") {
        let allele = alleles[&(&gene["CHROM"], &gene["START"])];
        for (column, other) in [("BETA", "BETA"), ("SE", "SE"), ("P_BURDEN", "P")] {
            let (a, b) = (number(gene, column), number(allele, other));
            let near = (a - b).abs() <= 2e-6 * b.abs().max(1.0);
            assert!(near, "{args:?} {column}: {a} {b}\n{gene:?}\n{allele:?}");
        }
        compared += 1;
    }
    assert!(compared >= least, "{compared}");
    (status, genes)
}

#[test]
fn a_gene_of_one_allele_is_tested_like_the_allele() {
    let store = store();
    let pairs = store.path("pairs.tsv");
    let quantitative = ["--traits", "level"];
    let status = ["--traits", "status", "--case-control"];
    let related = ["--related", &pairs, "--min-depth", "10"];
    let some = ["--covar-names", "age", "--samples", "age < 0.9"];
    for (kind, traits) in [("level", &quantitative[..]), ("status", &status[..])] {
        let loco = [traits, &["--loco"]].concat();
        let (described, rows) = compare(&store, &loco, 100);
        assert_eq!(described["loco"]["chromosomes"], 3);
        let explained = described["loco"]["explained_variance"][kind].as_f64();
        assert!(explained.unwrap() > 0.1, "{explained:?}");
        // Effects of other chromosomes are no noise any more, and a gene on several is tested apart.
        let (_, plain) = compare(&store, traits, 100);
        assert_eq!(rows.len(), plain.len());
        assert_eq!(rows.iter().filter(|row| row["GENE"] == "MANY").count(), 3);
        if kind == "level" {
            let errors = |rows: &[Row]| rows.iter().map(|row| number(row, "SE")).sum::<f64>();
            assert!(errors(&rows) < 0.98 * errors(&plain));
        }
        compare(&store, &[&loco[..], &some].concat(), 100);
        compare(&store, &[&loco[..], &some, &related].concat(), 100);
        // The prediction is from the whole genome for one chromosome, too.
        let one = [&loco[..], &["--contig", "chr2"]].concat();
        let (_, of_one) = compare(&store, &one, 30);
        let on_two: Vec<Row> = rows.into_iter().filter(|r| r["CHROM"] == "chr2").collect();
        assert_eq!(of_one, on_two);
    }
}
