//! `--samples` in all commands, and the persons that a run record names.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs;

use common::Store;
use common::people::{exported, store_with, vcf};
use serde_json::json;

/// Names of samples win, whatever they look like, and only a name with two meanings is refused.
#[test]
fn a_list_is_told_from_an_expression() {
    let store = Store::init(&["--plaintext"]);
    let names = ["ukb and x", "not P1", "age>60", "(eur)", "NA12878", "7"];
    let sites: &[(u32, &[&str])] = &[(100, &["0/1", "0/1", "0/0", "0/0", "0/0", "0/0"])];
    let input = store.write("odd.vcf", &vcf(&names, sites));
    store.run("ingest", &["--input", &input]);
    store.run("samples", &["--set", "age=70", "--samples", "7,NA12878"]);
    store.run("samples", &["--add-tag", "ukb,x", "--samples", "NA12878"]);
    store.run("samples", &["--add-tag", "eur", "--samples", "id:6"]);
    for (text, expected) in [
        ("ukb and x", &["ukb and x"][..]),
        ("(ukb and x)", &["NA12878"]),
        ("not P1", &["not P1"]),
        ("age>60", &["age>60"]),
        ("age > 60", &["NA12878", "7"]),
        ("(eur)", &["(eur)"]),
        ("eur", &["7"]),
        ("7", &["7"]),
        ("ukb, 7", &["NA12878", "7"]),
        ("7,NA12878", &["7", "NA12878"]),
        ("7,ukb,eur", &["7", "NA12878"]),
        (
            "not ukb and not eur",
            &["ukb and x", "not P1", "age>60", "(eur)"],
        ),
        ("age in (70, 71)", &["NA12878", "7"]),
        ("id:2,id:1", &["not P1", "ukb and x"]),
    ] {
        assert_eq!(exported(&store, &["--samples", text]), expected, "{text}");
        let table = store.path("roh.tsv");
        let status = store.run("roh", &["--samples", text, "--out", &table]);
        assert_eq!(status["persons"], expected.len(), "{text}: {status}");
    }
    let twice = ["--samples", "7", "--samples", "ukb"];
    assert_eq!(exported(&store, &twice), ["7", "NA12878"]);

    // A sample that comes later can have the name of a tag.
    let input = store.write("late.vcf", &vcf(&["ukb"], &[(100, &["0/1"])]));
    store.run(
        "ingest",
        &[
            "--input",
            &input,
            "--subject-id",
            "10",
            "--callset-id",
            "10",
        ],
    );
    let out = store.path("x.vcf");
    let export = |text| ["--format", "vcf", "--output", &out, "--samples", text];
    let error = store.fail("export", &export("ukb"));
    assert!(
        error.contains("id:10 for the sample or (ukb) for the group"),
        "{error}"
    );
    assert_eq!(exported(&store, &["--samples", "(ukb)"]), ["NA12878"]);
    assert_eq!(exported(&store, &["--samples", "id:10"]), ["ukb"]);
    for (text, message) in [
        ("7,NA1287", "did you mean \"NA12878\"?"),
        ("eurr", "did you mean \"eur\"?"),
        ("age", "compare it"),
        ("7,7", "listed twice"),
        ("@missing.txt", "missing.txt"),
    ] {
        let error = store.fail("export", &export(text));
        assert!(error.contains(message), "{text}: {error}");
    }
}

/// Each command that chooses persons takes the same expression.
#[test]
fn all_commands_choose_persons_alike() {
    let store = store_with(&["--tag", "ukb"]);
    store.run("samples", &["--add-tag", "withdrawn", "--samples", "P1"]);
    store.run("samples", &["--add-tag", "other", "--samples", "P5"]);
    let who = ["--samples", "ukb and not withdrawn"];
    let out = store.path("out.tsv");
    let rows = || fs::read_to_string(&out).unwrap();

    let carriers = |samples: &[&str]| {
        let args = ["--contig", "chr1", "--pos", "99"];
        let found = store.run("query", &[&args, samples].concat());
        let mut subjects = Vec::new();
        for carrier in found["results"][0]["carriers"].as_array().unwrap() {
            subjects.push(carrier["subject"].as_u64().unwrap());
        }
        subjects
    };
    assert_eq!(carriers(&[]), [1, 2]);
    assert_eq!(carriers(&who), [1]);
    // Without P1, who has two of the three copies at 100.
    let counts = |filter: &[&str]| {
        let args = [
            &["--mode", "summary", "--out", out.as_str()],
            &who[..],
            filter,
        ]
        .concat();
        assert_eq!(store.run("query", &args)["samples"], 5);
        let row = |line: &str| {
            line.split('\t')
                .skip(1)
                .take(8)
                .collect::<Vec<_>>()
                .join(" ")
        };
        rows().lines().skip(1).map(row).collect::<Vec<_>>()
    };
    let expected = [
        "100 A G 1 10 0.100000 1 0",
        "200 A G 1 10 0.100000 1 0",
        "300 A G 1 10 0.100000 1 0",
    ];
    assert_eq!(counts(&[]), expected);
    // The filter still asks about all: 3 of 12.
    assert_eq!(counts(&["--where", "af == 0.25"]), expected[..1]);
    let args = [
        "--mode",
        "consequence",
        "--consequence",
        "structural",
        "--contig",
        "chr1",
    ];
    let error = store.fail("query", &[&args, &who[..]].concat());
    assert!(error.contains("--samples has no meaning"), "{error}");

    assert_eq!(exported(&store, &who), ["P0", "P2", "P3", "P4", "P5"]);

    let args = ["--out", &out, "--min-maf", "0", "--min-kinship=-9"];
    let status = store.run(
        "relatedness",
        &[&args, &["--samples", "P0,P2,other"][..]].concat(),
    );
    assert_eq!(status["samples"], 3, "{status}");
    assert_eq!(rows().lines().count(), 1 + 3);

    let traits = store.write(
        "traits.tsv",
        "sample\tt\nP0\t1\nP1\t5\nP2\t2\nP3\t4\nP4\t2\nP5\t3\n",
    );
    let args = ["--phenotypes", &traits, "--out", &out];
    let status = store.run("gwas", &[&args, &who[..]].concat());
    assert_eq!(
        (
            &status["people"]["tested"],
            &status["people"]["not_in_samples"]
        ),
        (&json!(5), &json!(1))
    );
    let status = store.run("gwas", &[&args, &["--samples", "P0,P2,P3,P4"][..]].concat());
    assert_eq!(status["people"]["tested"], 4);

    let pedigree = "F\tP2\tP0\tP1\nF\tP5\tP3\tP4\n";
    let pedigree = store.write("trios.ped", pedigree);
    let args = ["--pedigree", &pedigree, "--out", &out];
    store.run("de-novo", &[&args, &["--samples", "other"][..]].concat());
    assert!(
        rows().contains("\tP5\t") && !rows().contains("\tP2\t"),
        "{}",
        rows()
    );
    store.run(
        "de-novo",
        &[&args, &["--samples", "ukb and not other"][..]].concat(),
    );
    assert!(
        !rows().contains("\tP5\t") && rows().contains("\tP2\t"),
        "{}",
        rows()
    );
}

#[test]
fn a_run_record_has_the_persons_that_were_used() {
    let store = store_with(&["--tag", "ukb"]);
    store.run(
        "samples",
        &[
            "--save-group",
            "few=ukb and batch == 1",
            "--set",
            "batch=1",
            "--samples",
            "P0,P1",
        ],
    );
    let record = store.path("record.json");
    let list = store.write("list.txt", "P0\nP1\nP2\n");
    let value = |name: &str| {
        let text = fs::read_to_string(&record).unwrap();
        assert!(!text.contains(&store.path("")), "{text}");
        let record: serde_json::Value = serde_json::from_str(&text).unwrap();
        let graph = record["@graph"].as_array().unwrap().iter();
        let mut named = graph.filter(|item| item["name"] == name);
        named.next().unwrap()["value"].as_str().unwrap().to_owned()
    };
    let out = store.path("cohort.vcf");
    let args = [
        "--format",
        "vcf",
        "--output",
        &out,
        "--samples",
        &format!("@{list}"),
        "--where",
        "af(few) > 0 or any(none_of_it, het)",
        "--group",
        "none_of_it=not ukb or batch == 1",
        "--run-record",
        &record,
    ];
    store.run("export", &args);
    let persons: serde_json::Value = serde_json::from_str(&value("persons")).unwrap();
    let expected = json!({
        "groups": {
            "few": { "saved_group": "ukb and batch == 1", "samples": 2 },
            "none_of_it": { "samples": 2 },
        },
        "samples": { "@list.txt": 3 },
    });
    assert_eq!(persons, expected);
    assert_eq!(value("--samples"), "@list.txt");
}

/// The sample table has a file for each 65,536 subjects, and an export of a few only reads theirs.
#[test]
fn an_export_of_a_few_knows_the_names_of_all() {
    let store = Store::init(&["--plaintext"]);
    let add = |file: &str, names: [&str; 2], first: &str, tag: &[&str]| {
        let input = store.write(file, &vcf(&names, &[(100, &["0/1", "1/1"])]));
        let args = [
            "--input",
            &input,
            "--subject-id",
            first,
            "--callset-id",
            first,
        ];
        store.run("ingest", &[&args[..], tag].concat());
    };
    // A tag cannot get the name of a sample, but a later sample that of a tag.
    add("c.vcf", ["EMMA", "FRITZ"], "140000", &["--tag", "BERT"]);
    add("a.vcf", ["ANNA", "BERT"], "1", &[]);
    add("b.vcf", ["CARL", "ANNA"], "70000", &[]);
    let out = store.path("few.vcf");
    let export = |samples: &str| {
        store.run(
            "export",
            &["--format", "vcf", "--samples", samples, "--output", &out],
        );
        let text = fs::read_to_string(&out).unwrap();
        let header = text.lines().find(|l| l.starts_with("#CHROM")).unwrap();
        header.split('\t').skip(9).collect::<Vec<_>>().join(" ")
    };
    assert_eq!(export("CARL"), "CARL");
    assert_eq!(export("EMMA,CARL"), "EMMA CARL");
    // Another file has the same name.
    assert_eq!(export("id:1"), "ANNA.S1");
    assert_eq!(export("ANNA.S70001,CARL"), "ANNA.S70001 CARL");
    assert_eq!(export("(BERT)"), "EMMA FRITZ");
    // The tag is in a file that has no sample of this name.
    let args = ["--format", "vcf", "--output", &out, "--samples"];
    let error = store.fail("export", &[&args[..], &["BERT"]].concat());
    assert!(error.contains("also a tag or saved group"), "{error}");
    let error = store.fail("export", &[&args[..], &["CARLA"]].concat());
    assert!(error.contains("did you mean \"CARL\""), "{error}");
}
