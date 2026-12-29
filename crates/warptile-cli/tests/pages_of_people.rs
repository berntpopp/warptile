//! People whose callsets are in different pages of the catalog: commands for one of them give what
//! they give when everybody is in one page, and read the pages of the others only if they must.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::collections::BTreeSet;
use std::fs;
use std::path::PathBuf;

use common::callers::{answers, vcf};
use common::{Store, files_below, one_site_vcf};

/// Callsets in one page of the catalog, and subjects in one stripe.
const PAGE: u64 = 1 << 16;
const PEOPLE: [&str; 5] = ["ann", "bob", "cas", "dan", "eve"];

/// Imports a file of one person as the callset and subject `n * apart + 1`.
fn add(store: &Store, person: &str, text: &str, n: u64, apart: u64, flags: &[&str]) {
    let input = store.write(&format!("{person}-{n}.vcf"), text);
    let id = (n * apart + 1).to_string();
    let subject = ((n % 5) * apart + 1).to_string();
    let ids = ["--callset-id", &id, "--subject-id", &subject];
    let args = [&["--input", input.as_str()], &ids[..], flags].concat();
    store.run("ingest", &args);
}

/// Everything but the numbers of callsets and subjects.
fn state(store: &Store) -> (Vec<String>, Vec<String>) {
    let answers = answers(store).to_vec();
    let listed = store.run("callsets", &["--all", "--json"]);
    let rows = listed["callsets"].as_array().unwrap().iter();
    let rows = rows.map(|r| format!("{} {}", r["sample"], r["status"]));
    let counts = store.run("inspect", &[]);
    let counts = ["active_callsets", "total_callsets", "kept_callsets"].map(|c| &counts[c]);
    let rows = rows.chain(counts.map(ToString::to_string)).collect();
    (answers, rows)
}

/// File of the page of callsets with number 1. Names are written in hex digits, here `p00000001`.
fn second_page(store: &Store) -> PathBuf {
    let root = PathBuf::from(store.path("store"));
    let files = files_below(&root).into_keys();
    let mut files = files.filter(|file| file.contains("/k703030303030303031/"));
    let file = files.next().unwrap();
    assert_eq!(files.next(), None);
    root.join(file)
}

#[test]
fn commands_for_one_person_do_not_depend_on_the_pages() {
    for (profile, bulk) in [
        ("clinical-dual", false),
        ("clinical-dual", true),
        ("locus-gt", false),
        ("locus-gt", true),
    ] {
        let mut flags = vec!["--profile", profile];
        flags.extend(bulk.then_some("--bulk-load"));
        let stores = [1, PAGE].map(|apart| (Store::init(&["--plaintext"]), apart));
        let same = |step: &str| {
            let [near, far] = [0, 1].map(|n: usize| state(&stores[n].0));
            assert_eq!(near, far, "{flags:?}: {step}");
        };
        let mut seed = 21;
        for (n, person) in (0..).zip(PEOPLE) {
            let text = vcf(&mut seed, &[person]);
            for (store, apart) in &stores {
                add(store, person, &text, n, *apart, &flags);
            }
        }
        same("ingest");
        let id = |n: u64, apart: u64| (n * apart + 1).to_string();
        let text = vcf(&mut seed, &["bob"]);
        for (store, apart) in &stores {
            let input = store.write("new.vcf", &text);
            let args = ["--input", &input, "--old-callset-id", &id(1, *apart)];
            let new = ["--new-callset-id", &id(6, *apart)];
            store.run("replace", &[&args[..], &new].concat());
        }
        same("replace");
        for (store, apart) in &stores {
            store.run("delete", &["--callset-id", &id(2, *apart)]);
        }
        same("delete");
        for (store, apart) in &stores {
            store.run("delete", &["--shred-subject", &id(1, *apart)]);
        }
        same("shred");
        let text = vcf(&mut seed, &["cas"]);
        for (store, apart) in &stores {
            add(store, "cas", &text, 7, *apart, &flags);
        }
        same("ingest again");
        for (store, _) in &stores {
            store.run("compact", &["--force"]);
        }
        same("compact");
    }
}

/// An erasure that stops at any point is finished, however the callsets are divided.
#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn an_interrupted_erasure_of_one_page_is_finished() {
    let mut seed = 4;
    let full = Store::init(&["--plaintext"]);
    for (n, person) in (0..3).zip(PEOPLE) {
        let text = vcf(&mut seed, &[person]);
        add(&full, person, &text, n, PAGE, &["--profile", "locus-gt"]);
    }
    let id = (PAGE + 1).to_string();
    let whole = full.duplicate();
    whole.run("delete", &["--shred-subject", &id]);
    let want = state(&whole);
    for point in 1.. {
        let store = full.duplicate();
        let crashed = store.crash("delete", &["--shred-subject", &id], point);
        store.run("delete", &["--shred-subject", &id]);
        assert_eq!(state(&store), want, "point {point}");
        let left: BTreeSet<_> = files_below(store.path("store/warptile_meta/alleles").as_ref())
            .into_keys()
            .collect();
        let expected = files_below(whole.path("store/warptile_meta/alleles").as_ref());
        assert_eq!(left, expected.into_keys().collect(), "point {point}");
        if !crashed {
            assert!(point > 20, "only {point} points");
            return;
        }
    }
}

#[test]
fn pages_of_others_are_not_needed_and_missing_ones_are_noticed() {
    let mut seed = 8;
    let store = Store::init(&["--plaintext"]);
    for (n, person) in (0..4).zip(PEOPLE) {
        let text = vcf(&mut seed, &[person]);
        add(&store, person, &text, n, PAGE, &["--profile", "locus-gt"]);
    }
    let whole = store.duplicate();
    let gone = second_page(&store);
    let page = fs::read(&gone).unwrap();
    fs::remove_file(&gone).unwrap();
    // Bob's page is gone, which nobody needs who changes Ann.
    let ann = ["--shred-subject", "1"];
    let without_bob = store.duplicate();
    without_bob.run("delete", &ann);
    let bob = (PAGE + 1).to_string();
    for args in [["--callset-id", &bob], ["--shred-subject", &bob]] {
        let refused = store.fail("delete", &args);
        assert!(refused.contains("cs/p00000001"), "{refused}");
    }
    // Nothing was lost by the attempts.
    fs::write(&gone, page).unwrap();
    store.run("compact", &[]);
    assert_eq!(state(&store), state(&whole));
    for store in [&store, &whole] {
        store.run("delete", &["--shred-subject", &bob]);
    }
    assert_eq!(state(&store), state(&whole));
}

/// Files with alleles are the same as if an erased person had never been there.
#[test]
fn an_erased_person_leaves_no_trace_in_the_site_index() {
    for bulk in [&[][..], &["--bulk-load"]] {
        for profile in ["locus-gt", "clinical-dual"] {
            let flags = [&["--profile", profile], bulk].concat();
            // Two of them share the file of a window, the third has one of its own.
            let with = |people: &[(&str, u32)]| {
                let store = Store::init(&["--plaintext"]);
                for (n, (person, pos)) in (0..).zip(people) {
                    let text = one_site_vcf(person, *pos);
                    add(&store, person, &text, n, 1, &flags);
                }
                store
            };
            let sites = |store: &Store| {
                let meta = files_below(store.path("store/warptile_meta").as_ref());
                let is_index = |(name, _): &(String, Vec<u8>)| name.starts_with("alleles");
                meta.into_iter().filter(is_index).collect::<Vec<_>>()
            };
            let (ann, bob, cas) = (("ann", 1_000), ("bob", 1_100), ("cas", 90_000_000));
            let store = with(&[ann, bob, cas]);
            assert_eq!(sites(&store).len(), 3);
            store.run("delete", &["--shred-subject", "3"]);
            assert_eq!(sites(&store), sites(&with(&[ann, bob])), "{flags:?}");
            store.run("delete", &["--shred-subject", "2"]);
            assert_eq!(sites(&store), sites(&with(&[ann])), "{flags:?}");
        }
    }
}
