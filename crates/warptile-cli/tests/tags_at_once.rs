//! Tags and values at an import into a store without capsules, which takes more than 16 persons at
//! once and fewer one after the other.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::Store;
use common::people::{column, selected, table, vcf};

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_import_without_capsules_gives_tags_and_values() {
    for (profile, persons) in [("locus-gt", 20), ("locus-bcf", 20), ("locus-bcf", 6)] {
        let empty = Store::init(&["--plaintext"]);
        // Tables are compared in the order of the names.
        let names: Vec<String> = (0..persons).map(|i| format!("P{i:02}")).collect();
        let names: Vec<&str> = names.iter().map(String::as_str).collect();
        // Every second person has one copy.
        let calls: Vec<&str> = (0..persons).map(|i| ["0/1", "0/0"][i % 2]).collect();
        let input = empty.write("in.vcf", &vcf(&names, &[(100, &calls), (90_000, &calls)]));
        let mut info = "sample\ttags\tage\n".to_owned();
        for (i, name) in names.iter().enumerate().filter(|(i, _)| i % 2 == 0) {
            writeln!(info, "{name}\tukb\t{}", 50 + i).unwrap();
        }
        let info = empty.write("info.tsv", &info);
        let args = [
            "--input",
            &input,
            "--profile",
            profile,
            "--sample-info",
            &info,
        ];
        let args = [&args[..], &["--tag", "wgs", "--set", "batch=7"]].concat();

        let store = empty.duplicate();
        let status = store.run("ingest", &args);
        assert_eq!(status.get("bulk_load").is_some(), persons > 16, "{status}");
        assert_eq!(status["sample_values"]["samples"], persons, "{status}");
        let expected = (0..persons).map(|i| ["ukb,wgs", "wgs"][i % 2]);
        assert_eq!(column(&store, "tags"), expected.collect::<Vec<_>>());
        assert_eq!(column(&store, "batch"), vec!["7"; persons]);
        let ages = (0..persons).map(|i| {
            if i % 2 == 0 {
                (50 + i).to_string()
            } else {
                "NA".to_owned()
            }
        });
        assert_eq!(column(&store, "age"), ages.collect::<Vec<_>>());
        assert_eq!(
            selected(&store, &["af(ukb) == 0.5 and an(wgs) >= 12"]),
            [100, 90_000]
        );

        // A person has its values as soon as it has a callset, wherever the import stops.
        let (mut waited, mut repeated) = (0, 0);
        for point in 1.. {
            let store = empty.duplicate();
            let crashed = store.crash("ingest", &args, point);
            let pending = store.path("store/warptile_meta/pending_values.wmeta");
            waited += u32::from(fs::exists(&pending).unwrap());
            let listed = store.run("callsets", &["--all", "--json"]);
            let stored = listed["callsets"].as_array().unwrap().len();
            let check = |when: &str| {
                let rows = table(&store);
                let tagged = rows.values().filter(|row| {
                    let tags = row.get("tags").is_some_and(|tags| tags.contains("wgs"));
                    tags && row["batch"] == "7"
                });
                assert_eq!(
                    tagged.count(),
                    stored,
                    "{profile} {persons} at {point}, {when}"
                );
            };
            check("for a reader");
            store.run("samples", &["--save-group", "g=everyone"]);
            check("after a change");
            assert!(!fs::exists(&pending).unwrap());
            if !crashed {
                assert_eq!(stored, persons);
                break;
            }
            // The same import again completes the store. It is refused if persons are stored already.
            if stored == 0 && repeated < 3 {
                repeated += 1;
                store.run("ingest", &args);
                assert_eq!(
                    column(&store, "batch"),
                    vec!["7"; persons],
                    "{profile} at {point}"
                );
            }
        }
        assert_eq!(repeated, 3, "{profile}");
        assert!(waited > 0, "{profile}: no crash left values that wait");
    }
}
