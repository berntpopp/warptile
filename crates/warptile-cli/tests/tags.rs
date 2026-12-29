//! Tags, saved groups and values given at import.
#![allow(
    clippy::unwrap_used,
    clippy::indexing_slicing,
    clippy::panic,
    clippy::too_many_lines
)]

mod common;

use std::collections::BTreeMap;
use std::fs;

use common::Store;
use common::people::{cohort, column, selected, store_with, table, vcf};
use serde_json::json;

#[test]
fn an_import_gives_its_persons_tags_and_values() {
    let with_dosages = cohort()
        .replace("GT:GQ:DP", "GT:GQ:DP:DS")
        .replace("0/0:50:30", "0/0:50:30:0")
        .replace("0/1:50:30", "0/1:50:30:1")
        .replace("1/1:50:30", "1/1:50:30:2")
        .replace(
            "#CHROM",
            "##FORMAT=<ID=DS,Number=A,Type=Float,Description=\"Dosage\">\n#CHROM",
        );
    for (mode, text) in [
        (&[][..], cohort()),
        (&["--bulk-load"], cohort()),
        (&["--keep-current", "--subject-id", "1"], cohort()),
        (&["--dosages"], with_dosages.clone()),
        (&["--dosages", "--bulk-load"], with_dosages),
    ] {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("cohort.vcf", &text);
        let info =
            "sample\tage\ttags\nP0\t61\tukb, freeze1\nP1\t40\tukb\nP2\tNA\tukb\nP5\t70\tNA\n";
        let info = store.write("info.tsv", info);
        let args = [
            "--input",
            &input,
            "--tag",
            "all6,wgs",
            "--set",
            "batch=7",
            "--set",
            "site=Bonn West",
            "--sample-info",
            &info,
        ];
        let status = store.run("ingest", &[&args, mode].concat());
        let expected = json!({
            "samples": 6, "samples_not_in_table": 2,
            "tags": ["all6", "freeze1", "ukb", "wgs"], "columns": ["age", "batch", "site"],
        });
        assert_eq!(status["sample_values"], expected, "{mode:?}");
        assert_eq!(
            column(&store, "tags"),
            [
                "all6,freeze1,ukb,wgs",
                "all6,ukb,wgs",
                "all6,ukb,wgs",
                "all6,wgs",
                "all6,wgs",
                "all6,wgs"
            ]
        );
        assert_eq!(column(&store, "age"), ["61", "40", "NA", "NA", "NA", "70"]);
        assert_eq!(column(&store, "batch"), ["7"; 6]);
        assert_eq!(column(&store, "site"), ["Bonn West"; 6]);
        let status = store.run("samples", &[]);
        assert_eq!(
            status["tags"],
            json!({ "all6": 6, "freeze1": 1, "ukb": 3, "wgs": 6 })
        );
        // Three copies among the 6 alleles of P0 to P2, one, and none.
        assert_eq!(selected(&store, &["af(ukb) == 0.5"]), [100]);
        assert_eq!(selected(&store, &["af(ukb) < 0.2"]), [200, 300]);
        assert_eq!(selected(&store, &["none(ukb, carrier)"]), [300]);
        assert_eq!(selected(&store, &["any(freeze1, het)"]), [100]);
        assert_eq!(selected(&store, &["an(ukb) == 6"]).len(), 3);
    }
}

#[test]
fn an_import_with_bad_values_changes_nothing() {
    let store = store_with(&["--tag", "ukb", "--set", "batch=1"]);
    store.run("samples", &["--save-group", "late=batch >= 2"]);
    let input = store.write("more.vcf", &vcf(&["Q0"], &[(400, &["0/1"])]));
    let table = |text: &str| store.write("info.tsv", text);
    let before = common::contents_below(store.path("store").as_ref());
    let place = ["--input", &input, "--subject-id", "9", "--callset-id", "9"];
    for (args, message) in [
        (["--tag", "cases"], "word of the filter language"),
        (["--tag", "batch"], "has a column of this name"),
        (["--tag", "late"], "has a saved group of this name"),
        (["--tag", "a b"], "it needs letters"),
        (["--tag", "P3"], "name of a sample"),
        (["--set", "batch"], "expected COLUMN=VALUE"),
        (["--set", "ukb=1"], "has a tag of this name"),
        (["--set", "tag:x=1"], "how tags are stored"),
        (["--set", "sex=1"], "are set by `warptile ingest`"),
        (
            ["--sample-info", &table("sample\tage\nQ1\t3\n")],
            "match no sample name in the input",
        ),
    ] {
        for bulk in [&[][..], &["--bulk-load"]] {
            let error = store.fail("ingest", &[&place, &args[..], bulk].concat());
            assert!(error.contains(message), "{args:?} {error}");
            assert_eq!(store.run("inspect", &[])["active_callsets"], 6, "{args:?}");
        }
    }
    let bad = table("sample\ttags\nQ0\taf\n");
    let error = store.fail("ingest", &[&place, &["--sample-info", &bad][..]].concat());
    assert!(error.contains("word of the filter language"), "{error}");
    let twice = table("sample\tkit\nQ0\t3\n");
    let args = ["--sample-info", &twice, "--set", "kit=4"];
    let error = store.fail("ingest", &[&place, &args[..]].concat());
    assert!(
        error.contains("--sample-info has this column too"),
        "{error}"
    );
    assert_eq!(before, common::contents_below(store.path("store").as_ref()));
}

/// Persons keep their tags with a new callset, and get those of an import whose file is stored.
#[test]
fn tags_stay_with_the_person() {
    let store = store_with(&["--tag", "ukb", "--callset-id", "1", "--label", "one"]);
    let one = store.write("one.vcf", &vcf(&["P0"], &[(100, &["1/1"])]));
    let args = [
        "--old-callset-id",
        "1",
        "--new-callset-id",
        "20",
        "--input",
        &one,
    ];
    let status = store.run(
        "replace",
        &[&args, &["--tag", "redone", "--set", "batch=2"][..]].concat(),
    );
    assert_eq!(status["sample_values"]["tags"], json!(["redone"]));
    assert_eq!(table(&store)["P0"]["tags"], "redone,ukb");
    assert_eq!(table(&store)["P0"]["batch"], "2");

    let cohort = store.write("cohort.vcf", &cohort());
    let args = ["--input", &cohort, "--keep-current", "--callset-id", "30"];
    let status = store.run("ingest", &[&args, &["--tag", "again"][..]].concat());
    // For P0 it is stored as the callset that was replaced.
    assert_eq!(status["already_stored"].as_array().unwrap().len(), 6);
    let status = store.run("ingest", &[&args, &["--tag", "third"][..]].concat());
    assert_eq!(status["status"], "unchanged");
    let tags = column(&store, "tags");
    assert_eq!(tags[0], "again,redone,third,ukb");
    assert_eq!(tags[1..], ["again,third,ukb"; 5]);
}

/// At every point of an interruption, the persons whose callsets are stored have the values and the
/// others do not, for readers at once and also after the next change.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_import_has_values_with_its_callsets_only() {
    let empty = Store::init(&["--plaintext"]);
    let input = empty.write("in.vcf", &cohort());
    let info = empty.write("info.tsv", "sample\ttags\tage\nP0\tukb\t61\nP5\tukb\t70\n");
    let first = [
        "--input",
        input.as_str(),
        "--callset-id",
        "1",
        "--subject-id",
        "1",
    ];
    let values = ["--tag", "wgs", "--sample-info", info.as_str()];
    let with_first = empty.duplicate();
    with_first.run("ingest", &first);
    let other = with_first.write("other.vcf", &cohort().replace("\t100\t", "\t101\t"));
    let second = [
        "--input",
        other.as_str(),
        "--callset-id",
        "11",
        "--subject-id",
        "1",
    ];
    let one = with_first.write("one.vcf", &vcf(&["P0"], &[(100, &["1/1"])]));
    let one_info = with_first.write("one.tsv", "sample\ttags\tage\nP0\tukb\t61\n");
    let replace = [
        "--old-callset-id",
        "1",
        "--new-callset-id",
        "11",
        "--input",
        one.as_str(),
    ];
    let one_values = ["--tag", "wgs", "--sample-info", one_info.as_str()];
    for (base, command, args) in [
        (&empty, "ingest", [&first[..], &values].concat()),
        (
            &empty,
            "ingest",
            [&first[..], &values, &["--bulk-load"]].concat(),
        ),
        (
            &with_first,
            "ingest",
            [&second[..], &values, &["--make-current"]].concat(),
        ),
        (
            &with_first,
            "ingest",
            [&first[..], &values, &["--keep-current"]].concat(),
        ),
        (&with_first, "replace", [&replace[..], &one_values].concat()),
    ] {
        let ids = if args.contains(&"11") { 11_u64.. } else { 1.. };
        let (mut partly, mut waited) = (0, 0);
        for point in 1.. {
            let store = base.duplicate();
            let crashed = store.crash(command, &args, point);
            let listed = store.run("callsets", &["--all", "--json"]);
            let listed = listed["callsets"].as_array().unwrap();
            let id = |c: &serde_json::Value| c["callset_id"].as_str().unwrap().parse().unwrap();
            let is_stored = |c: &&serde_json::Value| ids.contains(&id(c));
            let stored = listed.iter().filter(is_stored).count();
            let same_file = args.contains(&"--keep-current");
            waited += u32::from(
                fs::exists(store.path("store/warptile_meta/pending_values.wmeta")).unwrap(),
            );
            let check = |when: &str| {
                let rows = table(&store);
                let with = |tag: &str| {
                    let has = |row: &&BTreeMap<String, String>| {
                        row.get("tags")
                            .is_some_and(|tags| tags.split(',').any(|t| t == tag))
                    };
                    rows.values()
                        .filter(has)
                        .map(|row| row["age"].clone())
                        .collect::<Vec<_>>()
                };
                let tagged = with("wgs").len();
                let of_ukb = with("ukb");
                let place = format!("{command} {args:?} at {point}, {when}");
                if same_file {
                    // All or nobody: no callset is added.
                    assert!(tagged == 0 && crashed || tagged == 6, "{place}: {tagged}");
                } else {
                    assert_eq!(tagged, stored, "{place}");
                }
                assert!(of_ukb.iter().all(|age| age != "NA"), "{place}");
                tagged
            };
            let tagged = check("for a reader");
            store.run("samples", &["--save-group", "g=everyone"]);
            assert_eq!(check("after a change"), tagged);
            assert!(!fs::exists(store.path("store/warptile_meta/pending_values.wmeta")).unwrap());
            partly += u32::from(crashed && (1..6).contains(&tagged));
            if !crashed {
                assert_eq!(tagged, if command == "replace" { 1 } else { 6 });
                break;
            }
        }
        assert!(waited > 0, "{args:?}: no crash left values that wait");
        if command == "ingest" && args.contains(&"1") && args.len() == 10 {
            assert!(partly > 0, "{args:?}: no crash left a part of the persons");
        }
    }
}

#[test]
fn tags_are_changed_for_chosen_persons_only() {
    let store = store_with(&[]);
    let change = |args: &[&str]| store.run("samples", args)["changed_samples"].clone();
    assert_eq!(
        change(&["--add-tag", "ukb,x", "--samples", "P0,P1,id:3"]),
        3
    );
    assert_eq!(change(&["--add-tag", "ukb", "--samples", "P2,P3"]), 1);
    assert_eq!(
        change(&[
            "--set",
            "age=61",
            "--set",
            "kit=v7",
            "--samples",
            "ukb and not x"
        ]),
        1
    );
    let list = store.write("list.txt", "P4\n\nP5\r\n");
    assert_eq!(
        change(&["--set", "kit=v8", "--samples", &format!("@{list}")]),
        2
    );
    assert_eq!(
        column(&store, "tags"),
        ["ukb,x", "ukb,x", "ukb,x", "ukb", "NA", "NA"]
    );
    assert_eq!(column(&store, "kit"), ["NA", "NA", "NA", "v7", "v8", "v8"]);

    let before = common::contents_below(store.path("store").as_ref());
    let dry = store.run(
        "samples",
        &["--remove-tag", "x", "--samples", "everyone", "--dry-run"],
    );
    assert_eq!(
        (&dry["changed_samples"], &dry["dry_run"]),
        (&json!(3), &json!(true))
    );
    assert_eq!(dry["tags"], json!({ "ukb": 4 }));
    for (args, message) in [
        (&["--add-tag", "y"][..], "--samples"),
        (&["--set", "a=1"], "--samples"),
        (&["--samples", "P0"], "--add-tag"),
        (
            &["--add-tag", "y", "--samples", "x and kit == v8"],
            "holds for nobody",
        ),
        (
            &["--add-tag", "y", "--samples", "ukbb"],
            "did you mean \"ukb\"?",
        ),
        (
            &["--add-tag", "y", "--samples", "ukbb and x"],
            "did you mean \"ukb\"?",
        ),
        (&["--add-tag", "y", "--samples", "kit"], "compare it"),
        (
            &["--add-tag", "y", "--samples", "ukb == 1"],
            "stands without a comparison",
        ),
        (&["--add-tag", "y", "--samples", ""], "expected"),
        (&["--add-tag", "P1", "--samples", "x"], "name of a sample"),
        (
            &["--add-tag", "kit", "--samples", "x"],
            "has a column of this name",
        ),
        (&["--remove-tag", "xx", "--samples", "x"], "tag \"xx\""),
        (
            &["--add-tag", "x", "--remove-tag", "x", "--samples", "x"],
            "twice",
        ),
        (&["--rename-tag", "x=ukb"], "a tag ukb already"),
        (&["--rename-tag", "x=af"], "word of the filter language"),
        (&["--remove", "x"], "--remove-tag"),
    ] {
        let error = store.fail("samples", args);
        assert!(error.contains(message), "{args:?}: {error}");
    }
    assert_eq!(before, common::contents_below(store.path("store").as_ref()));

    assert_eq!(change(&["--rename-tag", "x=new"]), 3);
    assert_eq!(
        column(&store, "tags"),
        ["new,ukb", "new,ukb", "new,ukb", "ukb", "NA", "NA"]
    );
    // What is chosen does not depend on what the command changes.
    let both = [
        "--remove-tag",
        "ukb",
        "--add-tag",
        "old",
        "--samples",
        "ukb",
    ];
    assert_eq!(change(&both), 4);
    assert_eq!(
        store.run("samples", &[])["tags"],
        json!({ "new": 3, "old": 4 })
    );
    assert_eq!(change(&["--set", "kit=", "--samples", "everyone"]), 3);
    assert_eq!(
        store.run("samples", &[])["columns"],
        json!({ "age": { "samples": 1, "min": 61.0, "max": 61.0 } })
    );
}

#[test]
fn a_written_table_restores_all_tags() {
    let store = store_with(&[]);
    store.run("samples", &["--add-tag", "a,b.c", "--samples", "P0,P2"]);
    store.run(
        "samples",
        &["--add-tag", "d-e", "--set", "age=5", "--samples", "P2,P3"],
    );
    let before = table(&store);
    let text = fs::read_to_string(store.path("samples.out.tsv")).unwrap();
    store.run(
        "samples",
        &["--remove-tag", "a,b.c,d-e", "--samples", "everyone"],
    );
    store.run("samples", &["--add-tag", "a,other", "--samples", "P1,P2"]);
    // Names and numbers are set by the import.
    let rows = text.lines().map(|line| {
        let mut cells = line.split('\t');
        let name = cells.next().unwrap();
        [&[name][..], &cells.skip(2).collect::<Vec<_>>()]
            .concat()
            .join("\t")
    });
    let input = store.write("again.tsv", &(rows.collect::<Vec<_>>().join("\n") + "\n"));
    store.run("samples", &["--input", &input]);
    assert_eq!(table(&store), before);
    assert_eq!(
        column(&store, "tags"),
        ["a,b.c", "NA", "a,b.c,d-e", "d-e", "NA", "NA"]
    );
    // The other persons keep theirs.
    let input = store.write("some.tsv", "sample\ttags\nP0\tz\n");
    store.run("samples", &["--input", &input]);
    assert_eq!(
        column(&store, "tags"),
        ["z", "NA", "a,b.c,d-e", "d-e", "NA", "NA"]
    );
}

#[test]
fn a_saved_group_follows_the_data_and_a_tag_does_not() {
    let store = store_with(&["--tag", "ukb"]);
    let input = "sample\tancestry\tstatus\nP0\tEUR\t2\nP1\tEUR\t1\nP2\tAFR\t2\nP3\tEUR\tNA\n";
    let input = store.write("in.tsv", input);
    store.run("samples", &["--input", &input]);
    let save = [
        "--save-group",
        "eur=ancestry == EUR",
        "--save-group",
        "eur_cases=eur and cases",
    ];
    let status = store.run("samples", &save);
    let expected = json!({
        "eur": { "where": "ancestry == EUR", "samples": 3 },
        "eur_cases": { "where": "eur and cases", "samples": 1 },
    });
    assert_eq!(status["groups"], expected);
    let freeze = ["--add-tag", "freeze1", "--samples", "eur_cases"];
    assert_eq!(store.run("samples", &freeze)["changed_samples"], 1);
    store.run("samples", &["--set", "status=2", "--samples", "P1"]);
    let status = store.run("samples", &[]);
    assert_eq!(status["groups"]["eur_cases"]["samples"], 2);
    assert_eq!(status["tags"], json!({ "freeze1": 1, "ukb": 6 }));
    // P0 has one of the two alleles at 100, and P1 two.
    assert_eq!(selected(&store, &["af(freeze1) == 0.5"]), [100]);
    assert_eq!(selected(&store, &["af(eur_cases) == 0.75"]), [100]);
    let both = ["all(both, carrier)", "--group", "both=eur_cases and ukb"];
    assert_eq!(selected(&store, &both), [100]);

    let fields = store.run("fields", &["--json"]);
    let fields = fields.to_string();
    for text in ["eur_cases", "freeze1", "saved: eur and cases", "a tag"] {
        assert!(fields.contains(text), "{text}");
    }
    assert!(!fields.contains("tag:"), "{fields}");

    let before = common::contents_below(store.path("store").as_ref());
    for (args, message) in [
        (
            &["--save-group", "eur=ancestry == AFR"][..],
            "saved already",
        ),
        (
            &["--save-group", "x=ancestri == EUR"],
            "did you mean \"ancestry\"?",
        ),
        (&["--save-group", "x=tested"], "tested"),
        (
            &["--save-group", "x=ancestry in @list.txt"],
            "cannot use a file",
        ),
        (&["--save-group", "ukb=everyone"], "has a tag of this name"),
        (
            &["--save-group", "af=everyone"],
            "word of the filter language",
        ),
        (
            &["--add-tag", "eur", "--samples", "P0"],
            "has a saved group of this name",
        ),
        (
            &["--set", "eur=1", "--samples", "P0"],
            "has a saved group of this name",
        ),
        (&["--remove", "ancestry"], "eur"),
        (
            &["--set", "status=NA", "--samples", "everyone"],
            "eur_cases",
        ),
        (&["--remove-group", "eur"], "eur_cases"),
        (&["--remove-group", "none"], "saved group \"none\""),
    ] {
        let error = store.fail("samples", args);
        assert!(error.contains(message), "{args:?}: {error}");
    }
    let clash = ["--where", "any(ukb, het)", "--group", "ukb=everyone"];
    assert!(store.fail("query", &clash).contains("name of a tag"));
    assert_eq!(before, common::contents_below(store.path("store").as_ref()));

    store.run("samples", &["--remove", "ancestry", "--force"]);
    let status = store.run("samples", &[]);
    assert!(
        status["groups"]["eur"]["error"]
            .as_str()
            .unwrap()
            .contains("ancestry")
    );
    // It is in the way of nobody who does not use it.
    assert_eq!(selected(&store, &["any(freeze1, het)"]), [100]);
    let error = store.fail("query", &["--where", "any(eur_cases, het)"]);
    assert!(error.contains("the saved group eur"), "{error}");
    store.run("samples", &["--remove-group", "eur_cases,eur"]);
    assert_eq!(store.run("samples", &[])["groups"], json!({}));
}

#[test]
fn a_tag_that_a_saved_group_uses_is_protected() {
    let store = store_with(&["--tag", "ukb,withdrawn"]);
    store.run("samples", &["--save-group", "usable=ukb and not withdrawn"]);
    for args in [
        &["--remove-tag", "withdrawn", "--samples", "everyone"][..],
        &["--rename-tag", "ukb=biobank"],
    ] {
        let error = store.fail("samples", args);
        assert!(
            error.contains("usable") && error.contains("--force"),
            "{error}"
        );
    }
    store.run(
        "samples",
        &["--remove-tag", "withdrawn", "--samples", "P0,P1"],
    );
    assert_eq!(store.run("samples", &[])["groups"]["usable"]["samples"], 2);
    store.run("samples", &["--rename-tag", "ukb=biobank", "--force"]);
    let group = "usable=biobank and not withdrawn";
    let status = store.run("samples", &["--save-group", group, "--force"]);
    assert_eq!(status["groups"]["usable"]["samples"], 2);
}

#[test]
fn erasure_removes_the_tags_of_a_person() {
    let store = store_with(&["--tag", "ukb", "--subject-id", "1"]);
    store.run("samples", &["--add-tag", "only-P0", "--samples", "P0"]);
    assert!(common::samples::samples_text(store.path("store").as_ref()).contains("only-P0"));
    store.run("delete", &["--shred-subject", "1"]);
    let status = store.run("samples", &[]);
    assert_eq!(status["tags"], json!({ "ukb": 5 }));
    for (name, bytes) in common::contents_below(store.path("store").as_ref()) {
        assert!(
            !String::from_utf8_lossy(&bytes).contains("only-P0"),
            "{name}"
        );
    }
}

/// Older releases show a tag as the column that it is.
#[test]
fn a_tag_is_a_column_of_the_sample_table() {
    let store = store_with(&["--tag", "ukb"]);
    let text = common::samples::samples_text(store.path("store").as_ref());
    assert!(text.contains("tag:ukb"), "{text}");
}
