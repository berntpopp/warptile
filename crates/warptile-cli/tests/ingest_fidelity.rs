//! What a file says reaches the exports, and what cannot be stored is reported. Expected values are
//! the input text.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

/// Modes that keep exact qualities.
const EXACT: [&[&str]; 5] = [
    &[],
    &["--collapse-hom-ref"],
    &["--profile", "biobank-dual"],
    &["--bulk-load"],
    &["--bulk-load", "--profile", "biobank-dual"],
];

/// `VCF` text; the fields of `rows` are separated by spaces.
fn vcf(samples: usize, rows: &[String]) -> String {
    let mut out = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in 1..=samples {
        let _ = write!(out, "\tS{s}");
    }
    for row in rows {
        out.push('\n');
        out.push_str(&row.replace(' ', "\t"));
    }
    out.push('\n');
    out
}

/// Data lines of an export, with spaces between the fields.
fn exported(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("out.vcf");
    let mut all = vec!["--format", "vcf", "--output", &out];
    all.extend_from_slice(args);
    store.run("export", &all);
    let text = fs::read_to_string(&out).unwrap();
    let lines = text.lines().filter(|l| !l.starts_with('#'));
    lines.map(|l| l.replace('\t', " ")).collect()
}

#[test]
fn a_quality_of_zero_is_not_a_missing_one() {
    // Calls in groups of six; the first line has more than 512 carriers, the second one few.
    let calls = |carrier: usize| {
        let mut row = String::new();
        for s in 0..700 {
            let gt = if s % carrier == 0 { "0/1" } else { "0/0" };
            let gq = [".", "0", "7", "0", "99", "."][s / carrier % 6];
            let _ = write!(row, " {gt}:{gq}:20");
        }
        row
    };
    let rows: Vec<String> = [(100, 1), (200, 50)]
        .iter()
        .map(|(pos, carrier)| format!("chr1 {pos} . A C . PASS . GT:GQ:DP{}", calls(*carrier)))
        .collect();
    let text = vcf(700, &rows);
    for mode in EXACT {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("in.vcf", &text);
        let mut args = vec!["--input", &input, "--subject-id", "1"];
        args.extend_from_slice(mode);
        store.run("ingest", &args);
        for compacted in [false, true] {
            if compacted {
                store.run("compact", &["--force"]);
            }
            for (got, want) in exported(&store, &[]).iter().zip(&rows) {
                let (got, want): (Vec<&str>, Vec<&str>) =
                    (got.split(' ').collect(), want.split(' ').collect());
                assert_eq!(got.len(), want.len());
                for (got, want) in got[9..].iter().zip(&want[9..]) {
                    let want: Vec<&str> = want.split(':').collect();
                    // The quality of a call without the allele is not in the cohort export.
                    let gq = if want[0] == "0/1" { want[1] } else { "." };
                    assert_eq!(*got, format!("{}:{gq}", want[0]), "{mode:?} {compacted}");
                }
            }
        }
    }
}
