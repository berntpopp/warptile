//! End-to-end tests of `warptile sex-check`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::process::Command;

use serde_json::Value;

type Row = BTreeMap<String, String>;

struct Store(tempfile::TempDir);

impl Store {
    fn new() -> Self {
        let out = Self(tempfile::tempdir().unwrap());
        out.run("init", &[]);
        out
    }

    fn path(&self, name: &str) -> PathBuf {
        self.0.path().join(name)
    }

    fn write(&self, name: &str, text: &str) -> String {
        std::fs::write(self.path(name), text).unwrap();
        self.path(name).display().to_string()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let mut run = Command::new(env!("CARGO_BIN_EXE_warptile"));
        run.arg(command).arg("--store").arg(self.path("store"));
        let output = run.args(args).output().unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{command} {args:?}: {stderr}");
        serde_json::from_slice(&output.stdout).unwrap()
    }

    /// Status and rows by sample.
    fn check(&self, args: &[&str]) -> (Value, BTreeMap<String, Row>) {
        let out = self.path("out.tsv");
        let args = [args, &["--out", out.to_str().unwrap()]].concat();
        let status = self.run("sex-check", &args);
        let text = std::fs::read_to_string(out).unwrap();
        let mut lines = text.lines();
        let header: Vec<&str> = lines.next().unwrap()[1..].split('\t').collect();
        let rows = lines.map(|line| {
            let fields = line.split('\t').map(str::to_owned);
            let names = header.iter().map(|h| (*h).to_owned());
            let row: Row = names.zip(fields).collect();
            (row["IID"].clone(), row)
        });
        (status, rows.collect())
    }
}

fn header(samples: &[String]) -> String {
    let mut out = String::from("##fileformat=VCFv4.3\n");
    for contig in ["chr1", "chrX", "chrY"] {
        writeln!(out, "##contig=<ID={contig},length=240000000>").unwrap();
    }
    for (key, number, kind) in [
        ("GT", "1", "String"),
        ("DP", "1", "Integer"),
        ("MIN_DP", "1", "Integer"),
        ("GQ", "1", "Integer"),
    ] {
        let description = "Description=\"x\"";
        writeln!(
            out,
            "##FORMAT=<ID={key},Number={number},Type={kind},{description}>"
        )
        .unwrap();
    }
    out.push_str("##INFO=<ID=END,Number=1,Type=Integer,Description=\"x\">\n");
    out.push_str("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t");
    out.push_str(&samples.join("\t"));
    out.push('\n');
    out
}

const PEOPLE: usize = 40;
const X_SITES: usize = 200;
const Y_SITES: usize = 30;

/// Odd people are men.
const fn is_man(person: usize) -> bool {
    person % 2 == 1
}

/// Some numbers without a pattern.
fn mix(a: usize, b: usize) -> usize {
    let x = (a * 7_919 + b * 104_729 + 12_345) as u64;
    let x = (x ^ (x >> 7)).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    usize::try_from(x >> 48).unwrap()
}

/// Copies of the other allele on chrX, `None` without a genotype.
fn dosage(site: usize, person: usize) -> Option<usize> {
    let has = |copy: usize| usize::from(mix(site, person * 2 + copy) % 100 < 20 + site % 40);
    if mix(site + 1_000, person).is_multiple_of(50) {
        None
    } else if is_man(person) {
        Some(2 * has(0))
    } else {
        Some(has(0) + has(1))
    }
}

/// `haploid` writes the genotypes of men on chrX with one copy.
fn cohort(haploid: bool) -> Store {
    let names: Vec<String> = (0..PEOPLE).map(|p| format!("P{p:02}")).collect();
    let mut vcf = header(&names);
    let mut line = |contig: &str, pos: usize, alt: &str, genotype: &dyn Fn(usize) -> String| {
        write!(vcf, "{contig}\t{pos}\t.\tA\t{alt}\t.\tPASS\t.\tGT").unwrap();
        for person in 0..PEOPLE {
            write!(vcf, "\t{}", genotype(person)).unwrap();
        }
        vcf.push('\n');
    };
    // In the pseudoautosomal region men are heterozygous too.
    for site in 0..X_SITES {
        line("chrX", 100_000 + site, "G", &|_| "0/1".to_owned());
    }
    for site in 0..X_SITES {
        let genotype = |person| match dosage(site, person) {
            None => "./.".to_owned(),
            Some(n) if haploid && is_man(person) => format!("{}", n / 2),
            Some(n) => ["0/0", "0/1", "1/1"][n].to_owned(),
        };
        line("chrX", 5_000_000 + 400_000 * site, "G", &genotype);
    }
    // Positions with two other alleles are not used.
    line("chrX", 150_000_000, "G,T", &|p| {
        ["0/1", "1/2"][p % 2].to_owned()
    });
    for site in 0..Y_SITES {
        line("chrY", 7_000_000 + 100_000 * site, "G", &|p| {
            // Similar sequences give women some genotypes.
            let called = is_man(p) || mix(site, p) % 100 < 15;
            let genotype = ["0/0", "1/1"][usize::from(p < 8)];
            if called { genotype } else { "./." }.to_owned()
        });
    }
    line("chrY", 12_000_000, "G", &|p| {
        if is_man(p) { "1/1" } else { "./." }.to_owned()
    });
    let store = Store::new();
    // P00 is a woman and P01 a man, but stated the other way around.
    let mut table = String::from("sample\tsubject_id\tsex\n");
    for (person, name) in names.iter().enumerate() {
        let stated = match person {
            0 => "M",
            1 => "F",
            2 => "unknown",
            _ if is_man(person) => "M",
            _ => "F",
        };
        writeln!(table, "{name}\t{person}\t{stated}").unwrap();
    }
    let table = store.write("samples.tsv", &table);
    let input = store.write("c.vcf", &vcf);
    store.run("ingest", &["--input", &input, "--samples", &table]);
    store
}

/// `plink --check-sex` with all copies counted for the frequencies.
fn inbreeding(person: usize) -> f64 {
    let number = |n: usize| f64::from(u32::try_from(n).unwrap());
    let (mut called, mut hom, mut expected) = (0.0, 0.0, 0.0);
    for site in 0..X_SITES {
        let all: Vec<usize> = (0..PEOPLE).filter_map(|p| dosage(site, p)).collect();
        let copies = number(2 * all.len());
        let p = number(all.iter().sum()) / copies;
        let Some(own) = dosage(site, person) else {
            continue;
        };
        if p > 0.0 && p < 1.0 {
            called += 1.0;
            hom += number(usize::from(own != 1));
            expected += 1.0 - 2.0 * p * (1.0 - p) * copies / (copies - 1.0);
        }
    }
    (hom - expected) / (called - expected)
}

#[test]
fn genotypes_decide_whatever_sex_was_stated() {
    let store = cohort(false);
    let (status, rows) = store.check(&[]);
    for (person, (name, row)) in rows.iter().enumerate() {
        let expected = if is_man(person) {
            ["male", "XY"]
        } else {
            ["female", "XX"]
        };
        assert_eq!([&row["SEX"], &row["KARYOTYPE"]], expected, "{name} {row:?}");
        let differs = ["yes", "yes", "NA", "no"][person.min(3)];
        assert_eq!(row["DIFFERS"], differs, "{name} {row:?}");
        let f: f64 = row["X_F"].parse().unwrap();
        let expected = inbreeding(person);
        assert!((f - expected).abs() < 1e-4, "{name}: {f} {expected}");
    }
    assert_eq!(status["samples_unlike_stated"], 2);
    assert_eq!(status["sexes"]["male"], PEOPLE / 2);
    assert_eq!(status["y_sites"], Y_SITES + 1);
    assert_eq!(status["depth_sources"]["none"], PEOPLE);

    // The pedigree replaces what was stated before.
    let ped = "#family\nF P00 0 0 2 1\nF P01 0 0 1\nF P03 0 0 2\nF P04 0 0 0\nF other 0 0 1\n";
    let ped = store.write("f.ped", ped);
    let (_, rows) = store.check(&["--pedigree", &ped]);
    let differs = ["P00", "P01", "P02", "P03", "P04"].map(|p| rows[p]["DIFFERS"].as_str());
    assert_eq!(differs, ["no", "no", "NA", "yes", "NA"]);
}

#[test]
fn genotypes_with_one_copy_count_as_homozygous() {
    let store = cohort(true);
    let (_, rows) = store.check(&[]);
    for (person, (name, row)) in rows.iter().enumerate() {
        let expected = if is_man(person) { "male" } else { "female" };
        assert_eq!(row["SEX"], expected, "{name} {row:?}");
        let haploid = if is_man(person) { "1.0000" } else { "0.0000" };
        assert_eq!(row["X_HAPLOID"], haploid, "{name} {row:?}");
    }
}

/// As in a panel with one gene of chrX. Of the 1,604 women of the 1000 Genomes Project, 7 look like men by
/// the 4,000 positions from 2.78 to 2.9 Mb.
#[test]
fn a_woman_with_the_same_region_from_both_parents_is_no_man() {
    let names: Vec<String> = (0..PEOPLE).map(|p| format!("P{p:02}")).collect();
    let mut vcf = header(&names);
    for site in 0..X_SITES {
        write!(
            vcf,
            "chrX\t{}\t.\tA\tG\t.\tPASS\t.\tGT",
            32_000_000 + 500 * site
        )
        .unwrap();
        for person in 0..PEOPLE {
            // P00 is a woman with two equal copies.
            let copies = match dosage(site, person).unwrap_or(0) {
                1 if person == 0 => 2,
                copies => copies,
            };
            write!(vcf, "\t{}", ["0/0", "0/1", "1/1"][copies]).unwrap();
        }
        vcf.push('\n');
    }
    let store = Store::new();
    let input = store.write("c.vcf", &vcf);
    store.run("ingest", &["--input", &input]);
    let (_, rows) = store.check(&[]);
    for (person, (name, row)) in rows.iter().enumerate() {
        let is_open = person == 0 || is_man(person);
        let expected = if is_open { "unclear" } else { "female" };
        assert_eq!(row["SEX"], expected, "{name} {row:?}");
        assert_eq!(row["X_F"] == "1.0000", is_open, "{name} {row:?}");
    }
}

/// Depth of chrX and chrY where the autosomes have 30.
struct Person {
    name: &'static str,
    x: u32,
    y: u32,
    /// Heterozygous per homozygous carrier on chrX, in percent.
    het: usize,
    found: [&'static str; 2],
}

const fn person(
    name: &'static str,
    x: u32,
    y: u32,
    het: usize,
    found: [&'static str; 2],
) -> Person {
    Person {
        name,
        x,
        y,
        het,
        found,
    }
}

const KARYOTYPES: [Person; 10] = [
    person("XX", 30, 0, 60, ["female", "XX"]),
    person("XY", 15, 15, 0, ["male", "XY"]),
    person("X0", 15, 0, 0, ["female", "X0"]),
    person("XXY", 29, 14, 60, ["male", "XXY"]),
    person("XYY", 15, 30, 0, ["male", "XYY"]),
    person("XXX", 45, 0, 60, ["female", "XXX"]),
    // Both copies of chrX are the same.
    person("same", 30, 0, 0, ["female", "XX"]),
    // One chrX in most cells, two in the others.
    person("mosaic", 21, 0, 25, ["female", "NA"]),
    person("mosaic2", 16, 0, 60, ["female", "NA"]),
    // A man with some of a woman's DNA.
    person("mixed", 15, 15, 60, ["unclear", "NA"]),
];

#[test]
fn depth_of_a_gvcf_gives_the_karyotype() {
    let store = Store::new();
    for (number, person) in (1..).zip(&KARYOTYPES) {
        let mut vcf = header(&[person.name.to_owned()]);
        let mut lines: Vec<(String, usize, String)> = Vec::new();
        let mut variants = |contig: &str, start: usize, count: usize, depth: u32| {
            // Spread over 60 Mb of chrX, as in a whole genome.
            let step = if start == 90_000_000 { 300_000 } else { 1_000 };
            for i in 0..count {
                let gt = if i % 100 < person.het { "0/1" } else { "1/1" };
                let (pos, depth) = (start + step * i, depth + [0, 9][i % 40 / 39]);
                let format = format!("GT:DP:GQ\t{gt}:{depth}:50");
                let line = format!("{pos}\t.\tA\tG,<*>\t.\tPASS\t.\t{format}");
                lines.push((contig.to_owned(), pos, line));
            }
        };
        variants("chr1", 10_000_000, 200, 30);
        // Pseudoautosomal, which does not count.
        variants("chrX", 100_000, 200, 90);
        variants("chrX", 90_000_000, 200, person.x);
        // Without chrY there are errors in similar sequences.
        variants("chrY", 21_000_000, 110, person.y.max(12));
        variants("chrY", 21_200_500, 30, 900);
        // The blocks of chrX are long, so that their lowest depth is far from the usual one.
        let mut block = |contig: &str, start: usize, end: usize, depth: u32| {
            let gt = if depth == 0 { "./." } else { "0/0" };
            let format = format!("GT:DP:MIN_DP:GQ\t{gt}:{}:{depth}:50", depth + 5);
            let line = format!("{start}\t.\tA\t<*>\t.\tPASS\tEND={end}\t{format}");
            lines.push((contig.to_owned(), start, line));
        };
        block("chr1", 1_000_000, 5_000_000, 28);
        block("chrX", 3_000_000, 80_000_000, person.x / 2);
        block("chrY", 7_000_000, 7_050_000, person.y.max(3));
        block("chrY", 7_050_001, 20_000_000, person.y);
        lines.sort();
        for (contig, _, line) in lines {
            writeln!(vcf, "{contig}\t{line}").unwrap();
        }
        let input = store.write("g.vcf", &vcf);
        let id = number.to_string();
        store.run(
            "ingest",
            &["--input", &input, "--subject-id", &id, "--callset-id", &id],
        );
    }
    let (status, rows) = store.check(&[]);
    for person in &KARYOTYPES {
        let row = &rows[person.name];
        assert_eq!([&row["SEX"], &row["KARYOTYPE"]], person.found, "{row:?}");
        assert_eq!(row["DEPTH_SOURCE"], "gvcf");
        let depth = f64::from(person.x) / 30.0;
        assert_eq!(row["X_DEPTH"], format!("{depth:.4}"));
    }
    assert_eq!(status["depth_sources"]["gvcf"], KARYOTYPES.len());

    let (_, rows) = store.check(&["--no-genotype-depth"]);
    assert!(rows.values().all(|r| r["DEPTH_SOURCE"] == "NA"));
    assert_eq!(rows["XX"]["SEX"], "female");
    assert_eq!(rows["XY"]["SEX"], "male");
    coverage_files(&store);
}

/// Coverage files count more than the genotypes. The samples get those of others.
fn coverage_files(store: &Store) {
    let exact = |x: u32, y: u32| {
        format!(
            "chr1\t0\t50000000\t30\nchrX\t0\t2781479\t30\nchrX\t2781479\t90000000\t{x}\n\
             chrX\t90000000\t150000000\t{x}\nchrY\t7000000\t20000000\t{y}\nchrUn_1\t0\t9\t9999\n"
        )
    };
    let classes = "chr1\t0\t50000000\t20:inf\nchrX\t3000000\t90000000\t10:20\n\
                   chrY\t0\t7000000\t0:1\nchrY\t7000000\t20000000\t10:20\n";
    let list = [
        ("XX", exact(15, 15)),
        ("XY", exact(30, 0)),
        ("same", classes.to_owned()),
    ];
    let list = list.map(|(name, text)| {
        let file = store.write(&format!("{name}.bed"), &text);
        format!("{name}\t{file}\n")
    });
    let list = store.write("list.tsv", &list.concat());
    store.run("coverage", &["--list", &list]);
    let (status, rows) = store.check(&[]);
    let found = |name: &str| {
        let row = &rows[name];
        ["SEX", "KARYOTYPE", "DEPTH_SOURCE", "X_DEPTH"].map(|c| row[c].as_str())
    };
    // The genotypes of XX are heterozygous, which one copy cannot be.
    assert_eq!(found("XX"), ["unclear", "NA", "coverage", "0.5000"]);
    assert_eq!(found("XY"), ["female", "XX", "coverage", "1.0000"]);
    assert_eq!(found("same"), ["male", "XY", "coverage", "NA"]);
    assert_eq!(found("XYY"), ["male", "XYY", "gvcf", "0.5000"]);
    assert_eq!(status["depth_sources"]["coverage"], 3);
}
