//! End-to-end tests of `warptile ancestry`.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod structured;

use std::collections::HashMap;
use std::fmt::Write as _;

use structured::{PEOPLE, SITES, Store, name, position};

const POPULATIONS: [&str; 3] = ["one", "two", "three"];

/// The first 30 people of each population are the reference.
const fn is_reference(person: usize) -> bool {
    person < PEOPLE - 1 && person % 40 < 30
}

/// Writes the reference and returns its path.
fn reference(store: &Store) -> String {
    let mut keep = String::new();
    let mut labels = String::from("sample\tancestry\tpopulation\n");
    for person in (0..PEOPLE).filter(|person| is_reference(*person)) {
        writeln!(keep, "{}", name(person)).unwrap();
        let population = POPULATIONS[person / 40];
        writeln!(
            labels,
            "{}\t{}\t{population}",
            name(person),
            population.to_uppercase()
        )
        .unwrap();
    }
    let keep = store.write("keep.txt", &keep);
    let labels = store.write("labels.tsv", &labels);
    let path = store.path("reference.tsv").display().to_string();
    let (status, _) = store.table(
        "pca",
        &[
            "--keep",
            &keep,
            "--labels",
            &labels,
            "--loadings",
            &path,
            "--components",
            "4",
            "--indep-pairwise",
            "100kb",
            "1",
            "0.2",
        ],
    );
    assert_eq!(status["reference_samples"], 90);
    path
}

/// A file of people with a genotype for each site.
fn vcf(
    people: &[&str],
    genotype: impl Fn(usize, usize) -> &'static str,
    is_swapped: bool,
) -> String {
    let mut vcf = String::from(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100000000>\n##contig=<ID=chr2,length=100000000>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT",
    );
    write!(vcf, "\t{}\n", people.join("\t")).unwrap();
    for site in 0..SITES {
        let contig = if site < SITES / 2 { "chr1" } else { "chr2" };
        let alleles = if is_swapped { "G\t.\tA" } else { "A\t.\tG" };
        let (reference, alt) = alleles.split_once("\t.\t").unwrap();
        write!(
            vcf,
            "{contig}\t{}\t.\t{reference}\t{alt}\t.\tPASS\t.\tGT",
            position(site)
        )
        .unwrap();
        for person in 0..people.len() {
            write!(vcf, "\t{}", genotype(person, site)).unwrap();
        }
        vcf.push('\n');
    }
    vcf
}

/// Lines of the table by sample, each a map from the name of a column.
fn rows(text: &str) -> HashMap<String, HashMap<String, String>> {
    let mut lines = text.lines();
    let header: Vec<&str> = lines.next().unwrap().split('\t').collect();
    let row = |line: &str| {
        let cells = header.iter().zip(line.split('\t'));
        let cells: HashMap<String, String> = cells
            .map(|(name, cell)| ((*name).to_owned(), cell.to_owned()))
            .collect();
        (cells["sample"].clone(), cells)
    };
    lines.map(row).collect()
}

const fn written(dosage: Option<u32>) -> &'static str {
    match dosage {
        None => "./.",
        Some(0) => "0/0",
        Some(1) => "0/1",
        Some(_) => "1/1",
    }
}

#[test]
fn people_get_the_population_they_were_simulated_from() {
    let store = Store::new();
    let path = reference(&store);
    let (status, text) = store.table("ancestry", &["--reference", &path, "--save", "origin"]);
    // Two components separate three populations.
    assert_eq!(status["components"], 2);
    assert_eq!(status["reference_samples"], 90);
    let rows = rows(&text);
    assert_eq!(rows.len(), PEOPLE);
    let mut right = 0;
    for person in 0..PEOPLE - 1 {
        let row = &rows[&name(person)];
        let own = POPULATIONS[person / 40].to_uppercase();
        if is_reference(person) {
            assert_eq!(
                (row["basis"].as_str(), &row["ancestry"]),
                ("reference", &own)
            );
        } else {
            assert_eq!(row["basis"], "projected");
            assert!(
                row["ancestry"] == own || row["ancestry"] == "unassigned",
                "{row:?}"
            );
            right += usize::from(row["ancestry"] == own);
        }
        let sum: f64 = ["P_ONE", "P_TWO", "P_THREE"]
            .map(|p| row[p].parse::<f64>().unwrap())
            .iter()
            .sum();
        assert!((sum - 1.0).abs() < 2e-4, "{row:?}");
    }
    assert!(right >= 28, "{right} of 30");
    // The column can choose samples.
    let one = rows.values().filter(|row| row["ancestry"] == "ONE").count();
    let (_, table) = store.table("samples", &[]);
    let origin = table
        .lines()
        .next()
        .unwrap()
        .split('\t')
        .position(|c| c == "origin")
        .unwrap();
    let saved = table
        .lines()
        .filter(|line| line.split('\t').nth(origin) == Some("ONE"));
    assert_eq!(saved.count(), one);
    let of_samples = store.run("samples", &[]);
    assert_eq!(of_samples["columns"]["origin"]["values"]["ONE"], one);
}

#[test]
fn another_store_can_have_swapped_alleles_but_needs_reference_genotypes() {
    let store = Store::new();
    let path = reference(&store);
    let people: Vec<usize> = (0..PEOPLE - 1)
        .filter(|person| !is_reference(*person))
        .collect();
    let names: Vec<String> = people.iter().map(|person| name(*person)).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    let run = |vcf: &str| Store::other(vcf).table("ancestry", &["--reference", &path]);
    let (_, plain) = run(&vcf(
        &names,
        |i, site| written(store.dosages[site][people[i]]),
        false,
    ));
    let turned = |i: usize, site: usize| written(store.dosages[site][people[i]].map(|d| 2 - d));
    let (status, swapped) = run(&vcf(&names, turned, true));
    assert!(status["projected"]["alleles_swapped"].as_u64().unwrap() > 100);
    assert_eq!(rows(&plain), rows(&swapped));

    // As in a file of the variants of each person: nothing is known where somebody has two copies of REF.
    let only_variants = |i: usize, site: usize| match store.dosages[site][people[i]] {
        Some(0) => "./.",
        dosage => written(dosage),
    };
    let (status, text) = run(&vcf(&names, only_variants, false));
    assert_eq!(status["assigned"]["unassigned"], people.len());
    for row in rows(&text).values() {
        assert_eq!(row["basis"], "reference_genotypes_missing");
        assert_eq!(row["probability"], "NA");
    }
}

#[test]
fn people_between_or_outside_of_the_groups_are_unassigned() {
    let store = Store::new();
    let path = reference(&store);
    // One allele from somebody of the first population and one from somebody of the last, then a person
    // without any and one with only `ALT`.
    let genotype = |person: usize, site: usize| {
        let row = &store.dosages[site];
        let gamete = |parent: usize| row[parent].map(|d| u32::from(d > copy_of(site)));
        match person {
            0 => written(gamete(35).zip(gamete(115)).map(|(a, b)| a + b)),
            1 => "0/0",
            _ => "1/1",
        }
    };
    let input = vcf(&["mixed", "none", "all"], genotype, false);
    let (_, text) = Store::other(&input).table("ancestry", &["--reference", &path]);
    for (name, row) in rows(&text) {
        assert_eq!(row["ancestry"], "unassigned", "{name}: {row:?}");
    }
}

/// 0 or 1 in turn: from which of two different copies a gamete is.
fn copy_of(site: usize) -> u32 {
    u32::from(site % 2 == 1)
}

#[test]
fn unusable_input_is_refused() {
    let store = Store::new();
    let path = reference(&store);
    let plain = store.path("plain.tsv").display().to_string();
    store.table("pca", &["--components", "2", "--loadings", &plain]);
    let out = store.path("x.tsv").display().to_string();
    let labels = store.write("few.tsv", "sample\tancestry\nP000\tNA\n");
    for (command, args, message) in [
        (
            "ancestry",
            vec!["--reference", &plain],
            "no reference people",
        ),
        (
            "ancestry",
            vec!["--reference", &path, "--components", "9"],
            "too few components",
        ),
        (
            "ancestry",
            vec!["--reference", &path, "--min-probability", "0.2"],
            "--min-probability",
        ),
        (
            "ancestry",
            vec!["--reference", &path, "--save", "sex"],
            "cannot be the name of a column",
        ),
        (
            "pca",
            vec![
                "--components",
                "2",
                "--loadings",
                &plain,
                "--labels",
                &labels,
            ],
            "has all labels",
        ),
    ] {
        let output = store.output(command, &[&args[..], &["--out", &out]].concat(), "2");
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !output.status.success() && stderr.contains(message),
            "{args:?}: {stderr}"
        );
    }
}
