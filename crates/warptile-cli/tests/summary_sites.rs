//! `query --mode summary` lists every allele of the input, including those nobody carries, as
//! `bcftools +fill-tags -- -t AC,AN` does. Expected counts are read off the genotypes by hand.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

use std::fs;

use common::{HEADER, Store};

/// Sites 4 and 5 lie in windows of their own; nobody is called at the last one.
const RECORDS: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB
chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0
chr1\t200\t.\tC\tT,G\t.\tPASS\t.\tGT\t0/0\t0/1
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/0
chr1\t5000000\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\t./.
chr1\t9000000\t.\tT\tC\t.\tPASS\t.\tGT\t./.\t./.
";

fn store(extra: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &format!("{HEADER}{RECORDS}"));
    let mut args = vec!["--input", vcf.as_str()];
    args.extend_from_slice(extra);
    store.run("ingest", &args);
    store
}

/// `POS REF ALT AC AN` rows of `range`, and the reported number of sites.
fn summary(store: &Store, start: &str, end: &str) -> (Vec<String>, u64) {
    let out = store.path("s.tsv");
    let args = [
        "--mode", "summary", "--contig", "chr1", "--start", start, "--end", end,
    ];
    let without_file = store.run("query", &args);
    let mut with_file = args.to_vec();
    with_file.extend(["--out", &out]);
    let status = store.run("query", &with_file);
    assert_eq!(status["site_count"], without_file["site_count"]);
    assert_eq!(status["total_an"], without_file["total_an"]);
    let rows: Vec<String> = fs::read_to_string(&out)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| l.split('\t').collect::<Vec<_>>()[1..6].join(" "))
        .collect();
    (rows, status["site_count"].as_u64().unwrap())
}

#[test]
fn alleles_without_carriers_are_listed_with_their_an() {
    for extra in [&[][..], &["--bulk-load"], &["--collapse-hom-ref"]] {
        let store = store(extra);
        let (mut rows, count) = summary(&store, "0", "10000000");
        rows.sort();
        assert_eq!(
            rows,
            [
                "100 A G 1 4",
                "200 C G 0 4",
                "200 C T 1 4",
                "300 G A 0 4",
                "5000000 A C 0 2",
                "9000000 T C 0 0",
            ],
            "{extra:?}"
        );
        assert_eq!(count, 6, "{extra:?}");
        // The range is 0-based and half-open.
        assert_eq!(summary(&store, "299", "4999999").0, ["300 G A 0 4"]);

        let an = store.run("an", &["--contig", "chr1", "--pos", "199"]);
        assert_eq!(an["alleles"].as_array().unwrap().len(), 2, "{an}");
    }
}

#[test]
fn shredding_the_only_carrier_removes_its_allele() {
    for extra in [&[][..], &["--bulk-load"]] {
        let store = store(extra);
        store.run("delete", &["--shred-subject", "1"]);
        let (rows, _) = summary(&store, "0", "1000");
        assert!(!rows.iter().any(|r| r.starts_with("100 ")), "{rows:?}");
        assert!(rows.contains(&"200 C T 1 2".to_owned()), "{rows:?}");
    }
}

/// Files of the store's stored window summaries.
fn summary_objects(store: &Store) -> Vec<std::path::PathBuf> {
    let mut out = Vec::new();
    let mut dirs = vec![std::path::PathBuf::from(store.path("store/data/summaries"))];
    while let Some(dir) = dirs.pop() {
        for entry in fs::read_dir(dir).into_iter().flatten() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else {
                out.push(path);
            }
        }
    }
    out
}

/// The rows of a bulk load or a compaction come from stored summaries: damage to those is noticed.
#[test]
fn stored_summaries_answer_after_bulk_loads_and_compaction() {
    let bulk = store(&["--bulk-load"]);
    let compacted = store(&[]);
    let expected = summary(&compacted, "0", "10000000");
    assert_eq!(summary_objects(&compacted).len(), 0);
    compacted.run("compact", &["--force"]);
    for store in [bulk, compacted] {
        let objects = summary_objects(&store);
        assert_ne!(objects.len(), 0);
        assert_eq!(summary(&store, "0", "10000000"), expected);
        for path in objects {
            // One bit of each summary in the object.
            let name = path.to_str().unwrap();
            let mut summaries = pieces::pieces_of(name, &fs::read(&path).unwrap());
            for (_, bytes) in &mut summaries {
                *bytes.last_mut().unwrap() ^= 1;
            }
            let damaged: Vec<Vec<u8>> = summaries.into_iter().map(|(_, bytes)| bytes).collect();
            fs::write(&path, damaged.concat()).unwrap();
        }
        let query = [
            "--mode", "summary", "--contig", "chr1", "--start", "0", "--end", "1000",
        ];
        // The genotypes still answer, and compaction writes the summaries again.
        let warned = store.output("query", &query);
        assert!(warned.status.success());
        let stderr = String::from_utf8(warned.stderr).unwrap();
        assert!(stderr.contains("missing or damaged"), "{stderr}");
        assert!(stderr.contains("warptile compact"), "{stderr}");
        assert_eq!(summary(&store, "0", "10000000"), expected);
        store.run("compact", &[]);
        let repaired = store.output("query", &query);
        assert!(!String::from_utf8_lossy(&repaired.stderr).contains("damaged"));
        assert_eq!(summary(&store, "0", "10000000"), expected);

        for path in summary_objects(&store) {
            fs::remove_file(path).unwrap();
        }
        let warned = store.output("query", &query);
        assert!(String::from_utf8_lossy(&warned.stderr).contains("missing or damaged"));
        assert_eq!(summary(&store, "0", "10000000"), expected);
    }
}
