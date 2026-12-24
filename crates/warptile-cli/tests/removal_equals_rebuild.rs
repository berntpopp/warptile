//! A store from which a sample was removed answers like one that never had it.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const SAMPLES: usize = 40;

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// Genotypes of all samples by position. Samples are mosaics of ten haplotypes, so that the order of
/// heterozygous genotypes is stored relative to other samples; some calls are missing or unphased.
fn cohort(state: &mut u64) -> Vec<(u32, Vec<String>)> {
    let mut copies: Vec<[usize; 2]> = (0..SAMPLES)
        .map(|_| [next(state, 10), next(state, 10)])
        .collect();
    let mut pos = 1_000;
    let mut out = Vec::new();
    for _ in 0..150 {
        pos += 1 + u32::try_from(next(state, 3_000)).unwrap();
        // About half of the sites are rare.
        let carriers = if next(state, 2) == 0 {
            0
        } else {
            next(state, 9)
        };
        let private = next(state, SAMPLES);
        let calls = copies.iter_mut().enumerate().map(|(s, copy)| {
            if next(state, 40) == 0 {
                copy[next(state, 2)] = next(state, 10);
            }
            if next(state, 30) == 0 {
                return "./.".to_owned();
            }
            let mut alleles = copy.map(|haplotype| u8::from(haplotype < carriers));
            if carriers == 0 && s == private {
                alleles[next(state, 2)] = 1;
            }
            let separator = if next(state, 12) == 0 { '/' } else { '|' };
            format!("{}{separator}{}", alleles[0], alleles[1])
        });
        out.push((pos, calls.collect()));
    }
    out
}

/// `VCF` text without the sample `left_out` and the sites that only it carries.
fn vcf(sites: &[(u32, Vec<String>)], left_out: Option<usize>) -> String {
    let columns: Vec<usize> = (0..SAMPLES).filter(|s| Some(*s) != left_out).collect();
    let mut out = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for c in &columns {
        let _ = write!(out, "\tS{c:02}");
    }
    for (pos, calls) in sites {
        let carried = |s: &usize| calls[*s].contains('1');
        if left_out.is_some_and(|s| carried(&s)) && !columns.iter().any(carried) {
            continue;
        }
        let _ = write!(out, "\nchr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT");
        for &c in &columns {
            let _ = write!(out, "\t{}", calls[c]);
        }
    }
    out.push('\n');
    out
}

fn ingest(text: &str, profile: &str, bulk: bool) -> Store {
    let store = Store::init(&["--plaintext"]);
    let input = store.write("in.vcf", text);
    let mut args = vec!["--input", input.as_str(), "--profile", profile];
    args.extend(["--subject-id", "1", "--callset-id", "1"]);
    if bulk {
        args.push("--bulk-load");
    }
    store.run("ingest", &args);
    store
}

/// Summary of every allele with its statistics, and the genotypes of all samples with their phase.
fn answers(store: &Store) -> [String; 2] {
    let table = store.path("rows.tsv");
    let region = ["--contig", "chr1", "--start", "0", "--end", "10000000"];
    let args = [&["--mode", "summary", "--out", &table], &region[..]].concat();
    store.run("query", &args);
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    [table, export].map(|path| fs::read_to_string(path).unwrap())
}

#[test]
fn a_removed_sample_leaves_the_store_that_was_built_without_it() {
    let mut state = 11;
    for (profile, bulk) in [
        ("clinical-dual", true),
        ("clinical-dual", false),
        ("locus-bcf", true),
        ("locus-gt", true),
        ("locus-gt", false),
    ] {
        let sites = cohort(&mut state);
        let full = ingest(&vcf(&sites, None), profile, bulk);
        let before = answers(&full);
        // The last sample is included: without it the cohort is numbered differently.
        for sample in [next(&mut state, SAMPLES - 1), SAMPLES - 1] {
            let id = (sample + 1).to_string();
            let expected = answers(&ingest(&vcf(&sites, Some(sample)), profile, bulk));
            assert_ne!(before, expected);
            for option in ["--shred-subject", "--callset-id"] {
                let context = format!("{profile} {bulk} {option} {id}");
                let store = full.duplicate();
                store.run("delete", &[option, &id]);
                assert!(answers(&store) == expected, "{context}");
                store.run("compact", &["--force"]);
                assert!(answers(&store) == expected, "{context} compacted");
            }

            // A replacement by the same genotypes changes nothing, neither before nor after it is
            // folded into the tiles.
            let own = sites.iter().map(|(pos, calls)| {
                format!("chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{}\n", calls[sample])
            });
            let same = full.write(
                "same.vcf",
                &format!(
                    "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS{sample:02}\n{}",
                    own.collect::<String>()
                ),
            );
            let store = full.duplicate();
            let args = [
                "--old-callset-id",
                &id,
                "--new-callset-id",
                "100",
                "--input",
            ];
            store.run("replace", &[&args[..], &[&same]].concat());
            assert!(answers(&store) == before, "{profile} {bulk} replaced {id}");
            store.run("compact", &["--force"]);
            assert!(answers(&store) == before, "{profile} {bulk} replaced {id}");
        }
    }
}
