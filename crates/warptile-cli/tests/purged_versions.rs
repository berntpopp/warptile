//! What is left of the alleles that only an erased version of a person's callset had, while another
//! person's record of the same file names them without a genotype.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;
#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

use std::fmt::Write as _;
use std::path::Path;

use common::{HEADER, Store};
use warptile_catalog::memwal::decode_segment;
use warptile_core::AlleleUid;
use warptile_stripe::{AlleleAnnotationTable, SuperTile};

/// So many that a change in one of them leaves most of an object in use.
const WINDOWS: u32 = 40;
const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
/// Only `bob` has the allele, and `ann` a line without a genotype.
const PRIVATE: &str = "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t./.\t0/1\n";
/// Position of an allele that both have, in the second window.
const SHARED: u32 = 65_636;

/// `ann` and `bob`, with or without [`PRIVATE`].
fn both(private: &str) -> String {
    let mut out = format!("{HEADER}{COLUMNS}\tann\tbob\n{private}");
    out += "chr1\t100\t.\tA\tT\t.\tPASS\t.\tGT\t0/0\t0/0\n";
    for window in 1..WINDOWS {
        let pos = window * 65_536 + 100;
        let _ = writeln!(out, "chr1\t{pos}\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\t0/1");
    }
    out
}

/// Annotates the alleles at `pos` and returns them.
fn annotate(store: &Store, pos: u32) -> Vec<AlleleUid> {
    let pos = (pos - 1).to_string();
    let args = [
        "--contig",
        "chr1",
        "--pos",
        &pos,
        "--consequence",
        "missense",
    ];
    let done = store.run("annotate", &args);
    let named = done["alleles"].as_array().unwrap().iter();
    let uid = |hex: &serde_json::Value| {
        let hex = hex.as_str().unwrap();
        let bytes = (0..hex.len()).step_by(2);
        let bytes = bytes.map(|i| u8::from_str_radix(&hex[i..i + 2], 16).unwrap());
        AlleleUid::from_bytes(bytes.collect::<Vec<_>>().try_into().unwrap()).unwrap()
    };
    named.map(uid).collect()
}

/// Files of the store, and pieces of its objects, that name `uid`.
fn naming(store: &Store, uid: &AlleleUid) -> Vec<String> {
    let files = pieces::pieces_below(Path::new(&store.path("store")));
    let names_it = |name: &str, bytes: &[u8]| match name.rsplit_once('.').map(|n| n.1) {
        Some("wtl") => {
            let tile = SuperTile::decode_wire(bytes).unwrap();
            tile.allele_index(uid).is_some()
        }
        Some("wal") => {
            let entries = format!("{:?}", decode_segment(bytes).unwrap());
            entries.contains(&format!("{:?}", uid.vrs_digest))
        }
        Some("ann") => {
            let table = AlleleAnnotationTable::decode(bytes).unwrap();
            table.row_id(uid).is_some()
        }
        _ => bytes
            .windows(uid.vrs_digest.len())
            .any(|w| w == uid.vrs_digest),
    };
    let found = files.into_iter().filter(|(name, raw)| names_it(name, raw));
    found.map(|(name, _)| name).collect()
}

fn annotations(names: &[String]) -> usize {
    names
        .iter()
        .filter(|name| name.ends_with(".wtl.ann"))
        .count()
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn no_object_names_the_alleles_of_an_erased_version() {
    let without = Store::init(&["--plaintext"]);
    let input = without.write("in.vcf", &both(""));
    without.run("ingest", &["--input", &input, "--profile", "locus-bcf"]);
    let others = annotate(&without, 100);
    assert_eq!(others.len(), 1);

    for bulk in [true, false] {
        let full = Store::init(&["--plaintext"]);
        let input = full.write("in.vcf", &both(PRIVATE));
        let args = ["--input", &input, "--profile", "locus-bcf", "--bulk-load"];
        full.run("ingest", &args[..if bulk { 5 } else { 4 }]);
        full.run("compact", &["--force"]);
        let mut at_100 = annotate(&full, 100);
        at_100.retain(|uid| !others.contains(uid));
        let [private] = at_100[..] else {
            panic!("{at_100:?}")
        };
        let [shared] = annotate(&full, SHARED)[..] else {
            panic!("more than one allele")
        };
        let line = format!("chr1\t{SHARED}\t.\tA\tC\t.\tPASS\t.\tGT\t0/0\n");
        let second = format!("{HEADER}{COLUMNS}\tbob\n{line}");
        let second = full.write("second.vcf", &second);
        full.run("ingest", &["--input", &second, "--make-current"]);
        assert!(annotations(&naming(&full, &private)) > 0, "{bulk}");

        for removal in [["--callset-id", "2"], ["--shred-subject", "2"]] {
            let mut finished = 0;
            // Interruptions take long, so they are only tested for one kind.
            let interrupts = bulk && removal[0] == "--callset-id";
            let first = if interrupts { 1 } else { 1 << 40 };
            for point in (first..).step_by(2) {
                let context = format!("bulk {bulk} {removal:?} point {point}");
                let store = full.duplicate();
                let crashed = store.crash("delete", &removal, point);
                let pending =
                    Path::new(&store.path("store/warptile_meta/pending_erasure.bin")).exists();
                if crashed && pending {
                    finished += 1;
                    store.run("compact", &[]);
                } else if crashed {
                    // Nothing was changed yet, or all is done.
                    drop(store.output("delete", &removal));
                }
                assert_eq!(naming(&store, &private), [""; 0], "{context}");
                assert!(annotations(&naming(&store, &shared)) > 0, "{context}");
                if !crashed {
                    break;
                }
            }
            assert_eq!(finished > 5, interrupts, "{finished} interruptions");
        }
    }
}

#[test]
fn purge_scrubs_unreferenced_vcf_header_templates() {
    let store = Store::init(&["--plaintext"]);
    let v1_vcf = format!(
        "##fileformat=VCFv4.2\n\
         ##purged_only_header=secret_v1_tag\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         {COLUMNS}\talice\n\
         chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
    );
    let v2_vcf = format!(
        "##fileformat=VCFv4.2\n\
         ##kept_v2_header=active_v2_tag\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         {COLUMNS}\talice\n\
         chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t1/1\n"
    );
    let p1 = store.write("v1.vcf", &v1_vcf);
    let p2 = store.write("v2.vcf", &v2_vcf);
    store.run("ingest", &["--input", &p1, "--callset-id", "1"]);
    store.run(
        "replace",
        &[
            "--old-callset-id",
            "1",
            "--new-callset-id",
            "2",
            "--input",
            &p2,
        ],
    );
    assert_eq!(
        store.run("inspect", &[])["header_templates"]
            .as_u64()
            .unwrap(),
        2
    );

    // Purge the replaced (set-aside) callset 1.
    store.run("delete", &["--callset-id", "1"]);
    assert_eq!(
        store.run("inspect", &[])["header_templates"]
            .as_u64()
            .unwrap(),
        1
    );
    let hdr_bytes = std::fs::read(store.path("store/warptile_meta/headers.whdr")).unwrap();
    let hdr_text = String::from_utf8_lossy(&hdr_bytes);
    assert!(
        !hdr_text.contains("secret_v1_tag"),
        "purged callset header must be scrubbed from headers.whdr"
    );

    // Remaining active callset export still succeeds.
    let out = store.path("exported.vcf");
    store.run("export", &["--format", "vcf", "--output", &out]);
    let exported = std::fs::read_to_string(&out).unwrap();
    assert!(exported.contains("1/1"));
}
