//! End-to-end tests of `warptile heteroplasmy`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::fs;

use common::Store;
use common::trios::{Random, cohort, sexes};

/// `(CHILD_FRACTION, MOTHER_FRACTION)` of each line by `CHILD POS ALT`.
fn fractions(path: &str) -> Vec<(String, [String; 2])> {
    let text = fs::read_to_string(path).unwrap();
    let rows = text.lines().skip(1).map(|line| {
        let row: Vec<&str> = line.split('\t').collect();
        let key = format!("{} {} {}", row[4], row[1], row[3]);
        (key, [row[6].to_owned(), row[7].to_owned()])
    });
    rows.collect()
}

fn is_near(text: &str, reads: u32, depth: u32) -> bool {
    let expected = f64::from(reads) / f64::from(depth);
    let found: f64 = text.parse().unwrap();
    // Half a step of the logarithmic scale, and the rounding of the text.
    if reads == 0 {
        text == "0"
    } else {
        (found - expected).abs() <= expected * 0.0184 + 0.0001
    }
}

#[test]
fn every_profile_keeps_the_fractions() {
    // Two children of one mother, and one whose mother is not there.
    let people = "C0:M C1:F DAD:M MOM:F C2:F";
    let names = "C0 C1 DAD MOM C2";
    let ped = "f C0 DAD MOM 0 0\nf C1 0 MOM 0 0\nf C2 DAD GONE 0 0\n";
    let mut random = Random::new(3);
    let mut lines = Vec::new();
    let mut expected: Vec<(String, [(u32, u32); 2])> = Vec::new();
    for n in 1..150_u32 {
        let pos = n * 100;
        let calls: Vec<(u32, u32)> = (0..5)
            .map(|_| {
                let depth = 500 + u32::try_from(random.below(2000)).unwrap();
                let part = [0, 0, 1, 20, 500, 997, 1000][random.below(7)];
                (depth * part / 1000, depth)
            })
            .collect();
        let text = |(reads, depth): &(u32, u32)| {
            let genotype = match f64::from(*reads) / f64::from(*depth) {
                part if part < 0.03 => "0",
                part if part > 0.95 => "1",
                _ => "0/1",
            };
            format!("{genotype}:50:{depth}:{},{reads}", depth - reads)
        };
        let texts: Vec<String> = calls.iter().map(text).collect();
        lines.push(format!("chrM {pos} A G GT:GQ:DP:AD {}", texts.join(" ")));
        for child in [0, 1] {
            let pair = [calls[child], calls[3]];
            if pair
                .iter()
                .any(|(reads, depth)| f64::from(*reads) >= f64::from(*depth) * 0.0102)
            {
                expected.push((format!("C{child} {pos} G"), pair));
            }
        }
    }
    let vcf = cohort(names, &lines);
    for (profile, bulk) in [
        ("clinical-dual", false),
        ("clinical-dual", true),
        ("biobank-dual", false),
        ("biobank-dual", true),
        ("locus-bcf", true),
        ("locus-gt", true),
    ] {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("c.vcf", &vcf);
        let map = store.write("map.tsv", &sexes(people));
        let mut args = vec!["--input", &input, "--samples", &map, "--profile", profile];
        args.extend(bulk.then_some("--bulk-load"));
        store.run("ingest", &args);
        let ped = store.write("p.ped", ped);
        let out = store.path("o");
        let status = store.run("heteroplasmy", &["--pedigree", &ped, "--out", &out]);
        assert_eq!(status["children_with_mother"], 2);
        let found = fractions(&out);
        let context = format!("{profile} bulk {bulk}");
        // `locus-gt` has fractions only of genotypes with the allele.
        let is_kept = |(reads, depth): &(u32, u32)| {
            profile != "locus-gt" || f64::from(*reads) / f64::from(*depth) >= 0.03
        };
        let is_listed = |(reads, depth): &(u32, u32)| {
            is_kept(&(*reads, *depth)) && f64::from(*reads) >= f64::from(*depth) * 0.0102
        };
        let expected = expected
            .iter()
            .filter(|(_, pair)| pair.iter().any(is_listed));
        let expected: Vec<&(String, [(u32, u32); 2])> = expected.collect();
        let keys: Vec<&String> = found.iter().map(|(key, _)| key).collect();
        let expected_keys: Vec<&String> = expected.iter().map(|(key, _)| key).collect();
        assert_eq!(keys, expected_keys, "{context}");
        for ((key, texts), (_, pair)) in found.iter().zip(expected) {
            for (text, (reads, depth)) in texts.iter().zip(pair) {
                // Without site lists or lines, it is not known that there were no reads.
                let is_unknown = text == "NA" && (*reads == 0 || !is_kept(&(*reads, *depth)));
                assert!(
                    (is_unknown && (profile, bulk) != ("clinical-dual", false))
                        || is_near(text, *reads, *depth),
                    "{context} {key} {texts:?} {pair:?}"
                );
            }
        }
        let unknown = found
            .iter()
            .flat_map(|(_, texts)| texts)
            .filter(|text| *text == "NA");
        assert_eq!(status["unknown_fractions"], unknown.count());
    }
}

#[test]
fn fractions_of_the_file_missing_genotypes_and_choices() {
    let lines = [
        ("100 A G", "0/1:0.25:900 0:.:800"),
        ("200 A G", "1:.:700 ./.:.:."),
        ("300 A G", "0/1:0.004:900 0:0.003:800"),
        ("400 A G,T", "0/1:0.1,0.2:900 0/2:0.0,0.5:800"),
    ];
    let lines = lines.map(|(site, calls)| format!("chrM {site} GT:HF:DP {calls}"));
    let vcf = cohort("KID MOM", &lines).replace(
        "#CHROM",
        "##FORMAT=<ID=HF,Number=A,Type=Float,Description=\"HF\">\n#CHROM",
    );
    let store = Store::init(&["--plaintext"]);
    let input = store.write("c.vcf", &vcf);
    let map = store.write("map.tsv", &sexes("KID:M MOM:F"));
    store.run("ingest", &["--input", &input, "--samples", &map]);
    let ped = store.write("p.ped", "f KID 0 MOM 0 0\n");
    let out = store.path("o");
    let args = ["--pedigree", &ped, "--out", &out];
    let error = store.fail("heteroplasmy", &["--out", &out]);
    assert!(error.contains("no child has its mother"), "{error}");
    store.run("heteroplasmy", &args);
    let text = fs::read_to_string(&out).unwrap();
    let rows: Vec<Vec<&str>> = text
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect())
        .collect();
    let short = |row: &Vec<&str>| [&row[1..2], &row[3..4], &row[6..]].concat().join(" ");
    let mut rows: Vec<String> = rows.iter().map(short).collect();
    rows.sort();
    // 200 has no fraction at all, and those at 300 are small.
    assert_eq!(rows.len(), 3, "{text}");
    assert!(
        rows[0].starts_with("100 G 0.2") && rows[0].ends_with(" NA yes no 900 800"),
        "{text}"
    );
    assert!(
        rows[1].starts_with("400 G 0.") && rows[1].ends_with(" NA yes no 900 800"),
        "{text}"
    );
    assert!(
        rows[2].starts_with("400 T 0.") && rows[2].ends_with(" no yes 900 800"),
        "{text}"
    );
    store.run(
        "heteroplasmy",
        &[&args[..], &["--min-fraction", "0.001"]].concat(),
    );
    assert_eq!(fractions(&out).len(), 4);
    store.run(
        "heteroplasmy",
        &[&args[..], &["--where", "pos == 100"]].concat(),
    );
    assert_eq!(fractions(&out).len(), 1);
}

/// The store rounds 0.0098 up and 0.0101 down to the same step.
#[test]
fn the_smallest_fraction_is_exact_where_reads_are_known() {
    let lines = [
        "chrM 100 A G GT:GQ:DP:AD 0:50:10000:9902,98 0:50:10000:10000,0",
        "chrM 200 A G GT:GQ:DP:AD 0:50:10000:9899,101 0:50:10000:10000,0",
        "chrM 300 A G GT:GQ:DP:AD 0:50:10000:9900,100 0:50:10000:9905,95",
        "chrM 400 A G GT:GQ:DP:AD 0:50:10000:10000,0 0:50:10000:9901,99",
    ];
    let vcf = cohort("KID MOM", &lines.map(str::to_owned));
    let store = Store::init(&["--plaintext"]);
    let input = store.write("c.vcf", &vcf);
    let map = store.write("map.tsv", &sexes("KID:M MOM:F"));
    store.run("ingest", &["--input", &input, "--samples", &map]);
    let ped = store.write("p.ped", "f KID 0 MOM 0 0\n");
    let out = store.path("o");
    let status = store.run("heteroplasmy", &["--pedigree", &ped, "--out", &out]);
    let keys: Vec<String> = fractions(&out).into_iter().map(|(key, _)| key).collect();
    assert_eq!(keys, ["KID 200 G", "KID 300 G"]);
    assert_eq!(status["lines"], 2);
}
