//! What an erasure leaves in the calls of other people of the same file, and how to get rid of it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;
use std::path::Path;

use common::{HEADER, Store, one_site_vcf};
use warptile_capsule::WarpCapsuleReader;
use warptile_catalog::{EngineConfig, WarptileEngine};
use warptile_core::CallabilityBand;

const COLUMNS: &str = "##INFO=<ID=XX,Number=1,Type=String,Description=\"Text\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

/// Only ann has the variants at 200 and the first `ALT` at 300.
const LINES: &str = "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/1\t0/0\t0/0\n\
    chr1\t200\trs7\tA\tG\t.\tPASS\tXX=told\tGT\t0/1\t0/0\t0/.\t./.\n\
    chr1\t300\t.\tA\tC,T\t.\tPASS\t.\tGT\t0/1\t0/2\t0/0\t0/0\n";

/// The same as `bcftools view --no-version -s ^ann -c 1 --trim-alt-alleles` writes it.
const WITHOUT_ANN: &str = "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\n\
    chr1\t300\t.\tA\tT\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\n";

const NOTE: &str = "others_may_show_positions";

/// Every record, and every start and last base of a block, in the capsules.
async fn capsules(store: &Store) -> String {
    let root = store.path("store");
    let engine = WarptileEngine::open_local(Path::new(&root), EngineConfig::default());
    let engine = engine.await.unwrap();
    let mut out = String::new();
    for (id, callset) in engine.callsets() {
        if callset.location.is_none() {
            continue;
        }
        let Ok(bytes) = engine.read_callset_capsule(id).await else {
            continue;
        };
        let data = WarpCapsuleReader::open(&bytes, None).unwrap();
        let data = data.read_all().unwrap();
        for record in &data.records {
            writeln!(out, "{record:?}").unwrap();
        }
        for block in &data.ref_blocks {
            let called = block.band != CallabilityBand::Band0Uncallable;
            let (start, end) = (block.start_0based, block.end_0based_excl);
            writeln!(out, "starts {start} ends {} {called}", end - 1).unwrap();
        }
    }
    out
}

/// Whether `AN` at a position is above 0, whatever alleles are listed there.
fn is_called(store: &Store, pos_0based: u32) -> bool {
    let pos = pos_0based.to_string();
    let answer = store.run("an", &["--contig", "chr1", "--pos", &pos]);
    answer["an_total_with_star"].as_u64().unwrap() > 0
}

#[tokio::test]
async fn a_store_made_without_the_person_shows_neither_allele_nor_position() {
    for profile in ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"] {
        for bulk in [&[][..], &["--bulk-load"]] {
            let context = format!("{profile} {bulk:?}");
            let load = |text: String| {
                let store = Store::init(&["--plaintext"]);
                let input = store.write("in.vcf", &text);
                let args = [&["--input", &input, "--profile", profile][..], bulk].concat();
                store.run("ingest", &args);
                store
            };
            let shredded = load(format!("{HEADER}{COLUMNS}\tann\tbob\tcyd\tdan\n{LINES}"));
            let out = shredded.output("delete", &["--shred-subject", "1"]);
            assert!(out.status.success(), "{context}");
            let error = String::from_utf8(out.stderr).unwrap();
            assert_eq!(error.matches("note: ").count(), 1, "{context}: {error}");
            assert!(error.contains("Files with several people"), "{context}");
            // As the guide says.
            assert!(is_called(&shredded, 199), "{context}");
            let left = capsules(&shredded).await;
            let whole_line = profile == "clinical-dual" && bulk.is_empty();
            assert_eq!(left.contains("told"), whole_line, "{context}: {left}");
            assert_eq!(left.contains("rs7"), whole_line, "{context}: {left}");
            let has_capsules = profile.ends_with("dual");
            assert_eq!(left.contains(" 199"), has_capsules, "{context}: {left}");

            let again = load(format!("{HEADER}{COLUMNS}\tbob\tcyd\tdan\n{WITHOUT_ANN}"));
            assert!(!is_called(&again, 199), "{context}");
            assert!(is_called(&again, 99), "{context}");
            let left = capsules(&again).await;
            assert!(!left.contains(" 199"), "{context}: {left}");
            assert_eq!(left.contains(" 299"), has_capsules, "{context}: {left}");
            assert_eq!(again.run("inspect", &[])["known_alleles"], 2, "{context}");
        }
    }
}

#[test]
fn the_note_is_only_for_people_who_shared_a_file() {
    let store = Store::init(&["--plaintext"]);
    for (person, id) in [("ann", "1"), ("bob", "2"), ("cyd", "3")] {
        let input = store.write("in.vcf", &one_site_vcf(person, 100));
        store.run("ingest", &["--input", &input, "--subject-id", id]);
    }
    let out = store.output("delete", &["--shred-subject", "1"]);
    assert!(out.status.success());
    let error = String::from_utf8(out.stderr).unwrap();
    assert!(!error.contains("note: "), "{error}");
    let out: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(out[NOTE], false);

    // Nothing tells any more which file a deleted callset came from.
    let deleted = store.run("delete", &["--callset-id", "2"]);
    assert!(deleted[NOTE].is_null());
    assert_eq!(store.run("delete", &["--shred-subject", "2"])[NOTE], true);
}

#[test]
fn nobody_is_left_to_show_anything_after_the_last_person_of_a_file() {
    let store = Store::init(&["--plaintext"]);
    let text = format!("{HEADER}{COLUMNS}\tann\tbob\tcyd\tdan\n{LINES}");
    let input = store.write("in.vcf", &text);
    store.run("ingest", &["--input", &input]);
    for (id, others) in [("1", true), ("2", true), ("3", true), ("4", false)] {
        assert_eq!(store.run("delete", &["--shred-subject", id])[NOTE], others);
    }
}
