//! After an ingest was interrupted at any point, every command must see the same samples.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs;

use common::{HEADER, Store};

/// Every sample carries the only site once, so AN is twice the number of stored samples.
fn cohort(samples: usize) -> String {
    let names: Vec<String> = (0..samples).map(|i| format!("S{i}")).collect();
    format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\nchr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP{}\n",
        names.join("\t"),
        "\t0/1:50:30".repeat(samples)
    )
}

/// AC and AN of the site in the region summary; zero if it is not listed.
fn summary(store: &Store) -> (u64, u64) {
    let path = store.path("rows.tsv");
    let args = ["--mode", "summary", "--contig", "chr1", "--out", &path];
    store.run("query", &args);
    let text = fs::read_to_string(&path).unwrap();
    let Some(line) = text.lines().nth(1) else {
        return (0, 0);
    };
    let fields: Vec<&str> = line.split('\t').collect();
    (fields[4].parse().unwrap(), fields[5].parse().unwrap())
}

fn exported_samples(store: &Store) -> u64 {
    let path = store.path("cohort.vcf");
    store.run("export", &["--format", "vcf", "--output", &path]);
    let text = fs::read_to_string(&path).unwrap();
    let header = text.lines().find(|l| l.starts_with("#CHROM")).unwrap();
    u64::try_from(header.split('\t').count().saturating_sub(9)).unwrap()
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn queries_and_exports_agree_after_an_interrupted_ingest() {
    let empty = Store::init(&["--plaintext"]);
    let vcf = empty.write("in.vcf", &cohort(5));
    let args = [
        "--input",
        vcf.as_str(),
        "--callset-id",
        "1",
        "--subject-id",
        "1",
    ];
    let mut partly_stored = 0;
    for point in 1.. {
        let store = empty.duplicate();
        let crashed = store.crash("ingest", &args, point);
        let active = store.run("inspect", &[])["active_callsets"]
            .as_u64()
            .unwrap();
        assert_eq!(summary(&store), (active, active * 2), "point {point}");
        // Seen from another machine, nobody can tell whether the writer still runs.
        let lease = store.path("store/warptile_meta/.write.lease");
        if let Ok(text) = fs::read_to_string(&lease) {
            let mut remote: serde_json::Value = serde_json::from_str(&text).unwrap();
            remote["host"] = "another-machine".into();
            fs::write(&lease, remote.to_string()).unwrap();
            assert_eq!(summary(&store), (active, active * 2), "remote, {point}");
            fs::write(&lease, text).unwrap();
        }
        if active > 0 {
            assert_eq!(exported_samples(&store), active, "point {point}");
        }
        if crashed && (1..5).contains(&active) {
            partly_stored += 1;
            let error = store.fail("ingest", &args);
            assert!(
                error.contains(&format!("{active} of its 5 samples are already stored")),
                "{error}"
            );
        }
        store.run("compact", &["--force"]);
        assert_eq!(summary(&store), (active, active * 2), "compacted {point}");
        if !crashed {
            assert_eq!(active, 5);
            break;
        }
    }
    assert!(partly_stored > 0, "no crash left a part of the samples");
}
