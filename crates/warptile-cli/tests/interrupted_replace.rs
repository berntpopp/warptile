//! A crash at any point of `replace` leaves the old sample name with the old genotypes or the new
//! name with the new ones, and no allele that only the lost genotypes had.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fs;

use common::{HEADER, Store};

const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

/// The genotypes of two samples; only the first one is replaced.
fn old_vcf() -> String {
    format!(
        "{HEADER}{COLUMNS}\told\tother\n\
         chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\n\
         chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t1/1\t0/1\n"
    )
}

/// Loses `100 G`, keeps `200 T` and brings `300 A`.
fn new_vcf() -> String {
    format!(
        "{HEADER}{COLUMNS}\tnew\n\
         chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\n\
         chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT\t0/1\n\
         chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t1/1\n"
    )
}

/// Listed positions with AC, and the sample names of a cohort export with their genotypes at 200.
fn state(store: &Store) -> (Vec<String>, Vec<String>) {
    let table = store.path("rows.tsv");
    let args = ["--mode", "summary", "--contig", "chr1", "--out", &table];
    store.run("query", &args);
    let text = fs::read_to_string(&table).unwrap();
    let rows = text.lines().skip(1).map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        format!("{}:{}", f[1], f[4])
    });
    let rows = rows.collect();
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let text = fs::read_to_string(&export).unwrap();
    let line = |start: &str| {
        let line = text.lines().find(|l| l.starts_with(start)).unwrap();
        line.split('\t')
            .skip(9)
            .map(str::to_owned)
            .collect::<Vec<_>>()
    };
    let calls = line("chr1\t200\t").into_iter();
    let genotypes = calls.map(|c| c.split(':').next().unwrap().to_owned());
    let named = line("#CHROM").into_iter().zip(genotypes);
    (rows, named.map(|(n, g)| format!("{n}={g}")).collect())
}

#[test]
#[cfg_attr(
    not(debug_assertions),
    ignore = "requires debug crash/test-limit hooks (#42)"
)]
fn names_alleles_and_genotypes_belong_together_after_any_crash() {
    for (profile, bulk) in [
        ("clinical-dual", false),
        ("clinical-dual", true),
        ("locus-gt", true),
    ] {
        let full = Store::init(&["--plaintext"]);
        let old = full.write("old.vcf", &old_vcf());
        let new = full.write("new.vcf", &new_vcf());
        let mut args = vec!["--input", old.as_str(), "--profile", profile];
        args.extend(["--subject-id", "1", "--callset-id", "1"]);
        if bulk {
            args.push("--bulk-load");
        }
        full.run("ingest", &args);
        let before = state(&full);
        assert_eq!(before.0, ["100:1", "200:3"]);
        assert_eq!(before.1, ["old=1/1", "other=0/1"]);

        let mut args = vec!["--old-callset-id", "1", "--new-callset-id", "9"];
        args.extend(["--input", &new, "--allow-sample-rename"]);
        let mut seen = [false; 2];
        for point in 1.. {
            let store = full.duplicate();
            let crashed = store.crash("replace", &args, point);
            let context = format!("{profile} {bulk} point {point}");
            if crashed {
                // Readers never see a mixture: they answer as before or after, or refuse.
                let export = store.path("reader.vcf");
                let read = store.output("export", &["--format", "vcf", "--output", &export]);
                if read.status.success() {
                    let text = fs::read_to_string(&export).unwrap();
                    let renamed = text.lines().any(|l| l.ends_with("\tnew\tother"));
                    assert_eq!(text.contains("\t300\t"), renamed, "{context}");
                }
                store.run("compact", &[]);
            }
            let after = state(&store);
            let committed = after != before;
            if committed {
                assert_eq!(after.0, ["100:0", "200:2", "300:2"], "{context}");
                assert_eq!(after.1, ["new=0/1", "other=0/1"], "{context}");
            }
            seen[usize::from(committed)] = true;
            if !crashed {
                assert!(committed);
                break;
            }
        }
        assert_eq!(seen, [true; 2], "{profile} {bulk}");
    }
}
