//! Filters on the reads of calls without the allele, as for new variants of a child. All expected results
//! were worked out by hand from the table below.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use common::{HEADER, Store};

const LINES: &str = "\
chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:30:30,0 0/0:50:30:30,0
chr1 2000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:30:27,3 0/0:50:30:30,0
chr1 3000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:30:. 0/0:50:30:30,0
chr1 4000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 ./.:.:.:. 0/0:50:30:30,0
chr1 5000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:60:59,1 0/0:50:30:30,0
chr1 6000 . A G,T . PASS . GT:GQ:DP:AD 0/1:50:20:10,10,0 0/2:50:30:13,4,13 0/0:50:30:30,0,0
chr1 7000 . A G . PASS . GT:GQ 0/1:50 0/0:50 0/0:50
chr1 8000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:10:9,1 0/0:50:30:30,0
chr1 9000 . A G . PASS . GT:GQ:DP:AD 0/1:50:20:10,10 0/0:50:.:30,0 0/0:50:30:30,0
";

fn vcf(samples: &str, lines: &str) -> String {
    let ad = "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">\n";
    let columns = "#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT";
    let table = format!("{columns} {samples}\n{lines}").replace(' ', "\t");
    format!("{HEADER}{ad}{table}")
}

fn trio(profile: &str, ingest: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let input = store.write("trio.vcf", &vcf("CHILD DAD MUM", LINES));
    let args = ["--input", &input, "--profile", profile];
    store.run("ingest", &[&args, ingest].concat());
    store
}

/// Positions of the selected alleles in thousands, and the warnings.
fn ask(store: &Store, text: &str) -> (Vec<u32>, String) {
    let out = store.path("query.tsv");
    let done = store.output("query", &["--where", text, "--out", &out]);
    let warnings = String::from_utf8(done.stderr).unwrap();
    assert!(done.status.success(), "{text}: {warnings}");
    let table = std::fs::read_to_string(out).unwrap();
    let rows = table.lines().skip(1);
    let position = |line: &str| line.split('\t').nth(1).unwrap().parse::<u32>().unwrap() / 1000;
    (rows.map(position).collect(), warnings)
}

fn query(store: &Store, text: &str) -> Vec<u32> {
    ask(store, text).0
}

const NEW: &str = "any(\"CHILD\", het and dp >= 10 and ab >= 0.25) and none(\"DAD\", ad >= 2) \
                   and none(\"MUM\", ad >= 2)";
const STRICT: &str = "any(\"CHILD\", het) and all(\"DAD\", noncarrier and ad < 2) \
                      and all(\"MUM\", noncarrier and ad < 2)";
const MODES: [&[&str]; 3] = [&[], &["--bulk-load"], &["--collapse-hom-ref"]];

#[test]
fn new_variants_need_parents_without_reads() {
    for profile in ["clinical-dual", "biobank-dual"] {
        for (mode, ingest) in MODES.iter().enumerate() {
            let store = trio(profile, ingest);
            let check = || {
                let about = format!("{profile} {ingest:?}");
                // 3 of 30 reads at 2000, and 4 of the first allele at 6000 in a call of the second.
                assert_eq!(query(&store, NEW), [1, 3, 4, 5, 8, 9], "{about}");
                let balance = "any(\"DAD\", noncarrier and ab >= 0.05)";
                assert_eq!(query(&store, balance), [2, 6, 8], "{about}");
                let some = "any(\"DAD\", noncarrier and dp == 30 and ad == 3 and ab == 0.1)";
                assert_eq!(query(&store, some), [2], "{about}");
                // Without a witness, only a bulk load or the capsule tell that there are few reads.
                let every_line = profile == "clinical-dual" && mode == 0;
                let known: &[u32] = if mode == 1 || every_line {
                    &[1, 5, 8, 9]
                } else {
                    &[]
                };
                assert_eq!(query(&store, STRICT), known, "{about}");
                let one: &[u32] = if every_line {
                    &[2, 5, 6, 8]
                } else {
                    &[2, 6, 8]
                };
                let text = "any(\"DAD\", noncarrier and ad >= 1)";
                assert_eq!(query(&store, text), one, "{about}");
                let missing: &[u32] = if every_line { &[3, 7] } else { &[] };
                let text = "any(\"DAD\", noncarrier and missing(ad))";
                assert_eq!(query(&store, text), missing, "{about}");
            };
            check();
            store.run("compact", &["--force"]);
            check();
        }
    }
}

#[test]
fn what_is_not_known_is_said() {
    let store = trio("clinical-dual", &["--bulk-load"]);
    let warned = |text: &str| {
        let (_, warnings) = ask(&store, text);
        let line = warnings.lines().find(|line| line.contains("genotypes"));
        line.map(|line| line.split("genotypes").next().unwrap().to_owned())
    };
    // `DAD` at 3000 and 7000. The missing genotype at 4000 is not a call without reads.
    let count = warned("none(\"DAD\", ad >= 2)").unwrap();
    assert!(count.contains(" 2 "), "{count}");
    assert_eq!(warned("pos < 3000 and none(\"DAD\", ad >= 2)"), None);
    assert_eq!(
        warned("pos != 3000 and pos != 7000 and none(\"DAD\", ad >= 2)"),
        None
    );
}

#[test]
fn stores_without_capsules_know_the_witnesses() {
    let new = "any(\"CHILD\", het) and none(\"DAD\", carrier or ad >= 2) and none(\"MUM\", carrier or ad >= 2)";
    for (mode, ingest) in MODES.iter().enumerate() {
        let store = trio("locus-bcf", ingest);
        assert_eq!(query(&store, new), [1, 3, 4, 5, 7, 8, 9], "{ingest:?}");
        let known: &[u32] = if mode == 1 { &[1, 5, 8, 9] } else { &[] };
        let strict = STRICT.replace("noncarrier", "not carrier");
        assert_eq!(query(&store, &strict), known, "{ingest:?}");
        let message = store.fail("query", &["--where", "none(\"DAD\", ad >= 2)"]);
        assert!(message.contains("carrier or ad >= 2"), "{message}");
    }
    let store = trio("locus-gt", &["--bulk-load"]);
    let message = store.fail("query", &["--where", new]);
    assert!(message.contains("locus-gt"), "{message}");
}

#[test]
fn reads_follow_the_current_file_of_a_person() {
    // 4 of 30 reads instead of none, and none instead of 3.
    let lines = "\
chr1 1000 . A G . PASS . GT:GQ:DP:AD 0/0:50:30:26,4
chr1 2000 . A G . PASS . GT:GQ:DP:AD 0/0:50:30:30,0
";
    for profile in ["clinical-dual", "biobank-dual"] {
        let store = trio(profile, &["--bulk-load", "--label", "one"]);
        let input = store.write("dad.vcf", &vcf("DAD", lines));
        let args = ["--input", &input, "--make-current", "--label", "two"];
        store.run("ingest", &args);
        let close = |text: &str| query(&store, &format!("pos < 3000 and {text}"));
        assert_eq!(close(NEW), [2], "{profile}");
        store.run("callsets", &["--use-label", "one"]);
        assert_eq!(close(NEW), [1], "{profile}");
        assert_eq!(close(STRICT), [1], "{profile}");
        store.run("compact", &["--force"]);
        assert_eq!(close(STRICT), [1], "{profile}");
    }
}
