//! Filters on `dp`, `ad` and `ab`, which are read from the capsules. All expected results were worked
//! out by hand from the tables below.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::many_single_char_names
)]

mod common;

use common::{HEADER, Store};
use serde_json::Value;

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

fn vcf(samples: &str, lines: &str) -> String {
    let ad = "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n";
    format!(
        "{HEADER}{ad}{COLUMNS}\t{}\n{}",
        samples.replace(' ', "\t"),
        lines.replace(' ', "\t")
    )
}

/// `C` is a man.
const FAMILY: &str = "\
chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:15,5 0/0:50:20:20,0 0/0:50:30:29,1
chr1 2000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:16,4 0/1:50:9:4,5 0/0:50:30:30,0
chr1 3000 . A G,T . PASS . GT:GQ:DP:AD 1/2:50:40:0,10,30 0/2:50:20:10,1,9 1/1:50:30:0,30,0
chr1 4000 . A G . PASS . GT:GQ:DP:AD 0/1:50:.:15,5 0/1:50:20:. 0/1:50:0:0,0
chr1 5000 . A G . PASS . GT:GQ 0/1:50 0/0:50 0/0:50
chr1 6000 . A G . PASS . GT:GQ:DP:AD 0/1:50:10:5,20 1/1:50:7:0,0 0/0:50:30:30,0
chrX 50000000 . A G . PASS . GT:GQ:DP:AD 0/1:50:30:20,10 0/0:50:30:30,0 1:50:8:1,7
";

fn family(profile: &str, ingest: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let input = store.write("family.vcf", &vcf("A B C", FAMILY));
    let args = ["--input", &input, "--profile", profile];
    store.run("ingest", &[&args, ingest].concat());
    store
}

/// `CHROM:POS:ALT` of the selected alleles, sorted.
fn query(store: &Store, text: &str) -> Vec<String> {
    let out = store.path("query.tsv");
    let status = store.run("query", &["--where", text, "--out", &out]);
    let text = std::fs::read_to_string(out).unwrap();
    let rows = text.lines().skip(1).map(|line| {
        let row: Vec<&str> = line.split('\t').collect();
        format!("{}:{}:{}", row[0], row[1], row[3])
    });
    let mut rows: Vec<String> = rows.collect();
    rows.sort_unstable();
    assert_eq!(status["selected"], rows.len());
    assert_eq!(status["unknown"], 0);
    rows
}

#[test]
fn comparisons_see_the_reads_of_the_allele() {
    let [a, b, c, d, t] = [
        "chr1:1000:G",
        "chr1:2000:G",
        "chr1:3000:G",
        "chr1:4000:G",
        "chr1:3000:T",
    ];
    let [e, f, x] = ["chr1:5000:G", "chr1:6000:G", "chrX:50000000:G"];
    for profile in ["clinical-dual", "biobank-dual"] {
        for ingest in [&[][..], &["--bulk-load"], &["--collapse-hom-ref"]] {
            let store = family(profile, ingest);
            let check = |text: &str, expected: &[&str]| {
                assert_eq!(query(&store, text), expected, "{profile} {ingest:?} {text}");
            };
            check("any(\"A\", carrier and dp >= 20)", &[a, b, c, t, x]);
            check("any(\"A\", carrier and dp == 20)", &[a, b]);
            check("any(\"A\", carrier and dp != 20)", &[c, t, f, x]);
            // The first allele of 1/2 has 10 of 40 reads, the second 30.
            check("any(\"A\", het and ab == 0.25)", &[a, c]);
            check("any(\"A\", het and 0.2 < ab < 0.8)", &[a, c, t, x]);
            check("any(\"A\", het and ad > 5)", &[c, t, f, x]);
            check("any(\"A\", het and ad >= 10 and dp > 30)", &[c, t]);
            // More reads of the allele than DP.
            check("any(\"A\", carrier and ab == 1)", &[f]);
            check("any(\"A\", carrier and ad > 10)", &[t, f]);
            // Nothing is known of 5000, and DP but not AD at 4000. AD without DP is lost by rounding.
            check("any(\"A\", carrier and missing(dp))", &[d, e]);
            check("any(\"A\", carrier and missing(ab))", &[d, e]);
            check(
                "any(\"A\", carrier and not missing(dp) and not (dp >= 20))",
                &[f],
            );
            check("any(\"A\", carrier and rare(dp, 20))", &[d, e, f]);
            let lost: &[&str] = if profile == "biobank-dual" { &[] } else { &[d] };
            check("pos == 4000 and any(\"A\", carrier and ad == 5)", lost);
            check("any(\"B\", carrier and dp == 20)", &[t, d]);
            check("any(\"B\", carrier and ad == 0)", &[f]);
            // 0 of 0 reads.
            check("any(\"C\", carrier and dp == 0)", &[d]);
            check("any(\"C\", carrier and missing(ab))", &[d]);
            check("any(\"C\", hom and ab == 1)", &[c]);
            check("any(\"C\", hom and ab == 0.875)", &[x]);
            check(
                "any(\"A\", het and dp >= 10 and 0.2 <= ab <= 0.75) and none(\"B\", carrier and ad >= 2)",
                &[a, c, x],
            );
            check(
                "count(everyone, carrier and dp >= 7) == 2",
                &[b, c, t, f, x],
            );
            check("frac(everyone, carrier and dp >= 20) > 0.5", &[c, t]);
            check("all(everyone, noncarrier or dp < 10 and carrier)", &[]);
            check(
                "all(everyone, noncarrier or carrier and ab > 0.1)",
                &[a, b, c, t, x],
            );
        }
    }
}

#[test]
fn a_warning_tells_how_many_genotypes_lack_the_reads() {
    let store = family("clinical-dual", &[]);
    let warned = |text: &str| {
        let out = store.output("query", &["--where", text]);
        assert!(out.status.success());
        String::from_utf8(out.stderr).unwrap()
    };
    // `A` and `C` without a ratio and `B` without `AD` at 4000, `A` at 5000.
    let text = warned("any(everyone, carrier and ab >= 0.2)");
    assert!(text.contains("4 genotypes"), "{text}");
    // Nobody is looked up for an allele that is out already.
    let text = warned("pos < 4000 and any(everyone, carrier and ab >= 0.2)");
    assert!(!text.contains("genotypes"), "{text}");
}

#[test]
fn large_depths_are_rounded_in_biobank_stores() {
    let lines = "\
chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:400:200,200
chr1 2000 . A G . PASS . GT:GQ:DP:AD 0/1:50:255:155,100
chr1 3000 . A G . PASS . GT:GQ:DP:AD 0/1:50:254:127,127
chr1 4000 . A G . PASS . GT:GQ:DP:AD 0/1:50:3000:2997,3
";
    let store_of = |profile| {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("deep.vcf", &vcf("A", lines));
        store.run("ingest", &["--input", &input, "--profile", profile]);
        store
    };
    let all = ["chr1:1000:G", "chr1:2000:G", "chr1:3000:G", "chr1:4000:G"];
    let exact = store_of("clinical-dual");
    let rounded = store_of("biobank-dual");
    let check = |text: &str, in_exact: &[usize], in_rounded: &[usize]| {
        let named = |indices: &[usize]| indices.iter().map(|i| all[*i]).collect::<Vec<_>>();
        let text = format!("any(\"A\", het and {text})");
        assert_eq!(query(&exact, &text), named(in_exact), "{text}");
        assert_eq!(query(&rounded, &text), named(in_rounded), "{text}");
    };
    check("dp >= 255", &[0, 1, 3], &[0, 1, 3]);
    check("dp <= 254", &[2], &[2]);
    check("ab == 0.5", &[0, 2], &[0, 2]);
    check("ab < 0.0011", &[3], &[3]);
    check("ab >= 0.001", &[0, 1, 2, 3], &[0, 1, 2, 3]);
    // Of 200 reads, 255 * 0.5 rounded up are certain, all of 100 and 127, and 1 of 3.
    check("ad >= 100", &[0, 1, 2], &[0, 1, 2]);
    check("ad >= 128", &[0], &[0]);
    check("ad >= 129", &[0], &[]);
    check("not (ad >= 129)", &[1, 2, 3], &[2]);
    check("ad == 127", &[2], &[2]);
    for text in [
        "dp > 255",
        "dp == 255",
        "dp >= 256",
        "dp <= 300",
        "100 < dp < 300",
    ] {
        let message = rounded.fail(
            "query",
            &["--where", &format!("any(\"A\", het and {text})")],
        );
        assert!(message.contains("clinical-dual"), "{message}");
    }
    check("dp >= 100 and dp < 255", &[2], &[2]);
    assert_eq!(
        query(&exact, "any(\"A\", het and dp > 300)"),
        [all[0], all[3]]
    );
}

#[test]
fn profiles_without_capsules_refuse() {
    for profile in ["locus-bcf", "locus-gt"] {
        let store = family(profile, &[]);
        for text in ["dp >= 10", "missing(ad)", "ab < 0.5"] {
            let text = format!("any(everyone, carrier and {text})");
            let message = store.fail("query", &["--where", &text]);
            for name in [profile, "clinical-dual", "biobank-dual"] {
                assert!(message.contains(name), "{message}");
            }
        }
        let fields = store.run("fields", &["--json"]);
        for name in ["dp", "ad", "ab"] {
            let field = field(&fields, name);
            assert!(field.to_string().contains(profile), "{field}");
        }
    }
    let fields = family("clinical-dual", &[]).run("fields", &["--json"]);
    assert!(field(&fields, "ab").to_string().contains("ad / dp"));
}

/// The entry of a genotype field.
fn field(fields: &Value, name: &str) -> Value {
    let sections = fields["sections"].as_array().unwrap().iter();
    let mut all = sections.flat_map(|s| s["fields"].as_array().unwrap());
    all.find(|f| f["name"] == name).unwrap().clone()
}

#[test]
fn repeated_records_give_the_reads_of_the_genotype_that_counts() {
    // The third line has no more copies than the second, which therefore stays.
    let lines = "\
chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:20:30:20,10
chr1 1000 . AT GT . PASS . GT:GQ:DP:AD 1/1:50:12:1,11
chr1 1000 . ATT GTT . PASS . GT:GQ:DP:AD 1/1:30:14:1,13
chr1 2000 . A G . PASS . GT:GQ:DP:AD 1/1:50:12:1,11
chr1 2000 . AT GT . PASS . GT:GQ:DP:AD 0/1:20:30:20,10
";
    for profile in ["clinical-dual", "biobank-dual"] {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("repeated.vcf", &vcf("A", lines));
        store.run("ingest", &["--input", &input, "--profile", profile]);
        let both = "any(\"A\", hom and gq >= 50 and dp == 12 and ad == 11)";
        assert_eq!(query(&store, both).len(), 2, "{profile}");
        let other = "any(\"A\", carrier and (dp != 12 or ad != 11))";
        assert_eq!(query(&store, other).len(), 0, "{profile}");
    }
}

#[test]
fn reads_come_from_the_technology_and_version_of_the_genotype() {
    // Encrypted, with several callsets of each person.
    let store = Store::init(&[]);
    let ingest = |name: &str, lines: &str, args: &[&str]| {
        let input = store.write(name, &vcf("A B", lines));
        store.run("ingest", &[&["--input", &input], args].concat());
    };
    let genome = "chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:30:15,15 0/0:50:30:30,0\n";
    let exome = "chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:90:70,20 0/1:50:80:40,40\n\
                 chr1 2000 . A G . PASS . GT:GQ:DP:AD 0/0:50:90:90,0 0/1:50:70:35,35\n";
    let again = "chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:60:30,30 0/0:50:30:30,0\n";
    ingest(
        "genome.vcf",
        genome,
        &["--modality", "srs-wgs", "--label", "one"],
    );
    ingest(
        "exome.vcf",
        exome,
        &["--modality", "srs-wes", "--subject-id", "1"],
    );
    let keep = ["--modality", "srs-wgs", "--keep-current", "--label", "two"];
    ingest("again.vcf", again, &keep);
    let count = |text: &str| query(&store, text).len();
    let check = |depth: &str| {
        assert_eq!(count(&format!("any(\"A\", carrier and dp == {depth})")), 1);
        assert_eq!(count(&format!("any(\"A\", carrier and dp != {depth})")), 0);
        assert_eq!(
            count(&format!("any(\"A\", het and dp == {depth}, srs-wgs)")),
            1
        );
        assert_eq!(
            count("any(\"A\", het and dp == 90 and ad == 20, srs-wes)"),
            1
        );
        // The genome of B has no allele at 1000 and nothing at 2000.
        assert_eq!(count("any(\"B\", carrier and dp == 80)"), 0);
        assert_eq!(count("any(\"B\", carrier and dp == 80, srs-wes)"), 1);
        assert_eq!(count("any(\"B\", carrier and dp == 70)"), 1);
    };
    check("30");
    store.run("callsets", &["--use-label", "two"]);
    check("60");
    store.run("compact", &["--force"]);
    check("60");
    store.run("callsets", &["--use-label", "one"]);
    check("30");
}

#[test]
fn all_commands_with_a_filter_can_ask() {
    let store = family("clinical-dual", &[]);
    let table = store.write("samples.tsv", "sample\tage\nA\t70\nB\t30\nC\t65\n");
    store.run("samples", &["--input", &table]);
    let csq = "##fileformat=VCFv4.2\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: \
               Allele|Consequence|IMPACT|SYMBOL|Gene\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
               chr1\t1000\t.\tA\tG\t.\t.\tCSQ=G|stop_gained|HIGH|ONE|E1\n\
               chr1\t2000\t.\tA\tG\t.\t.\tCSQ=G|stop_gained|HIGH|ONE|E1\n";
    let annotation = store.write("annotation.vcf", csq);
    store.run("annotate", &["--input", &annotation]);
    let text = "any(everyone, het and dp >= 20 and ab < 0.25)";
    let out = store.path("out");
    for (command, args) in [
        ("export", vec!["--format", "vcf", "--output", &out]),
        ("gwas", vec!["--traits", "age", "--out", &out]),
        (
            "gene-test",
            vec!["--traits", "age", "--max-af", "0.5", "--out", &out],
        ),
    ] {
        let status = store.run(command, &[&args[..], &["--where", text]].concat());
        assert_eq!(status["selected"], 1, "{command}");
    }
    // Part of a chromosome, and an annotation in the same expression.
    let status = store.run(
        "query",
        &[
            "--where",
            "gene == ONE and any(everyone, het and dp >= 20)",
            "--contig",
            "chr1",
            "--start",
            "1500",
        ],
    );
    assert_eq!(status["selected"], 1);
}
