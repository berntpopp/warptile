//! People whose callsets are in different pages of the catalog and whose genotypes are in different
//! parts of a tile: after every change the store answers like a new one with the people who are left.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

use std::ops::Range;
use std::path::Path;

use common::Store;
use common::callers::{answers, vcf};

/// Callsets in one page of the catalog.
const PAGE: u64 = 1 << 16;
const PEOPLE: usize = 16;
/// Imports, each with a page of its own and small enough to become a part.
const BATCHES: [Range<usize>; 3] = [0..9, 9..13, 13..14];
const LATER: Range<usize> = 14..16;

/// The columns of `people` from the file of everybody.
fn columns(text: &str, people: &[usize]) -> String {
    let mut out = String::new();
    for line in text.lines() {
        if line.starts_with("##") {
            out.push_str(line);
        } else {
            let fields: Vec<&str> = line.split('\t').collect();
            let calls = people.iter().map(|n| fields[9 + n]);
            let kept: Vec<&str> = fields[..9].iter().copied().chain(calls).collect();
            out.push_str(&kept.join("\t"));
        }
        out.push('\n');
    }
    out
}

/// Imports `people` as consecutive callsets and subjects. The subjects do not depend on the page.
fn add(store: &Store, text: &str, people: Range<usize>, page: u64, profile: &str) {
    let columns = columns(text, &people.clone().collect::<Vec<_>>());
    let input = store.write("in.vcf", &columns);
    let callset = callset(people.start, page);
    let subject = (people.start + 1).to_string();
    let ids = ["--callset-id", &callset, "--subject-id", &subject];
    let args = ["--input", &input, "--profile", profile, "--bulk-load"];
    store.run("ingest", &[&args[..], &ids].concat());
}

fn callset(person: usize, page: u64) -> String {
    (page * PAGE + u64::try_from(person).unwrap() + 1).to_string()
}

/// A new store with `people`, of whom the `deleted` were deleted. It has one page of callsets, and
/// one tile per window.
fn fresh(text: &str, people: &[usize], deleted: &[usize], profile: &str) -> Store {
    let store = Store::init(&["--plaintext"]).with_object_per_tile();
    for &person in people {
        add(&store, text, person..person + 1, 0, profile);
    }
    for &person in deleted {
        store.run("delete", &["--callset-id", &callset(person, 0)]);
    }
    store.run("compact", &["--force"]);
    store
}

/// Number of tiles that are not outdated. Each has an object of its own.
fn tiles(store: &Store) -> usize {
    store.run("cleanup", &[]);
    pieces::count_with_suffix(Path::new(&store.path("store/data")), ".wtl")
}

/// A store with three pages of callsets and up to three tiles per window.
fn divided(text: &str, profile: &str) -> Store {
    let store = Store::init(&["--plaintext"])
        .with_object_per_tile()
        .with_small_parts();
    for (page, people) in (0..).zip(BATCHES) {
        add(&store, text, people, page, profile);
    }
    store
}

/// Counts of the alleles that somebody carries. Whether others are listed depends on whether the
/// last carrier was deleted or erased.
fn carried(answers: &[String; 3]) -> Vec<&str> {
    let mut header = answers[1].lines().next().unwrap().split('\t');
    let ac = header.position(|c| c == "AC").unwrap();
    let rows = answers[1].lines();
    rows.filter(|r| r.split('\t').nth(ac) != Some("0"))
        .collect()
}

fn without(gone: &[usize], end: usize) -> Vec<usize> {
    (0..end).filter(|n| !gone.contains(n)).collect()
}

fn text_of_all() -> String {
    let names: Vec<String> = (0..PEOPLE).map(|n| format!("P{n:02}")).collect();
    let names: Vec<&str> = names.iter().map(String::as_str).collect();
    vcf(&mut 77, &names)
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn changes_in_pages_and_parts_give_the_store_of_those_left() {
    let text = text_of_all();
    for profile in ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"] {
        let store = divided(&text, profile);
        // The same changes in one page and undivided tiles.
        let plain = Store::init(&["--plaintext"]).with_object_per_tile();
        for people in BATCHES {
            add(&plain, &text, people, 0, profile);
        }
        let same = |step: &str, gone: &[usize], deleted: &[usize], end: usize| {
            let found = answers(&store);
            assert!(found == answers(&plain), "{profile}: {step}");
            let fresh = fresh(&text, &without(gone, end), deleted, profile);
            let expected = answers(&fresh);
            if gone.contains(&2) {
                assert_eq!(carried(&found), carried(&expected), "{profile}: {step}");
            } else {
                assert!(found == expected, "{profile}: {step}: other than new");
            }
            tiles(&fresh)
        };
        let delete = |person: usize, page: u64| {
            store.run("delete", &["--callset-id", &callset(person, page)]);
            plain.run("delete", &["--callset-id", &callset(person, 0)]);
        };
        let both = |command: &str, args: &[&str]| {
            store.run(command, args);
            plain.run(command, args);
        };
        let whole = same("import", &[], &[], 14);
        assert!(tiles(&store) > whole, "{profile}: no parts");

        delete(10, 1);
        same("delete", &[], &[10], 14);
        both("delete", &["--shred-subject", "14"]);
        same("shred", &[13], &[10], 14);
        both("compact", &["--force"]);
        let whole = same("compact", &[13], &[10], 14);
        assert_eq!(tiles(&store), whole, "{profile}: parts are left");

        add(&store, &text, LATER, 3, profile);
        add(&plain, &text, LATER, 0, profile);
        let whole = same("import later", &[13], &[10], PEOPLE);
        assert!(tiles(&store) > whole, "{profile}: no parts later");
        both("delete", &["--shred-subject", "3"]);
        same("shred one of the first", &[2, 13], &[10], PEOPLE);
        delete(15, 3);
        both("compact", &["--force"]);
        let whole = same("compact again", &[2, 13], &[10, 15], PEOPLE);
        assert_eq!(tiles(&store), whole, "{profile}: parts are left");
    }
}

/// An erasure that stops is finished by the next one. `durability_faults.rs` has every write.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_erasure_in_pages_and_parts_is_finished() {
    let text = text_of_all();
    let full = divided(&text, "clinical-dual");
    let left = fresh(&text, &without(&[10], 14), &[], "clinical-dual");
    let want = answers(&left);
    let erase = ["--shred-subject", "11"];
    for point in (1..).step_by(5) {
        let store = full.duplicate();
        let crashed = store.crash("delete", &erase, point);
        store.run("delete", &erase);
        assert!(answers(&store) == want, "point {point}");
        assert_eq!(tiles(&store), tiles(&left), "point {point}");
        if !crashed {
            assert!(point > 20, "only {point} points");
            return;
        }
    }
}
