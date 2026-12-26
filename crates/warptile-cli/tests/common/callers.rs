//! Different callsets of the same samples, and what readers get to see of a store.

use std::fmt::Write as _;
use std::fs;

use super::{HEADER, Store};

/// Next value below `below` of a linear congruential generator.
pub fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// `VCF` of the same samples from another caller: sites come and go, genotypes differ, alleles are
/// split over lines, deleted, starred, missing, half-called and haploid.
pub fn vcf(state: &mut u64, samples: &[&str]) -> String {
    let columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    let mut out = format!("{HEADER}{columns}\t{}\n", samples.join("\t"));
    for (contig, step) in [("chr1", 900), ("chrX", 90_000)] {
        for site in 0..40_u32 {
            if next(state, 4) == 0 {
                continue;
            }
            let pos = 1_000 + site * step;
            let (ref_bases, alt) = match site % 6 {
                0 => ("A", "G,T"),
                1 => ("ACGT", "A"),
                2 => ("C", "T,*"),
                _ => ("A", ["C", "G", "T"][next(state, 3)]),
            };
            let alleles = 2 + alt.matches(',').count();
            let filter = ["PASS", "PASS", "LowQual"][next(state, 3)];
            let _ = write!(
                out,
                "{contig}\t{pos}\t.\t{ref_bases}\t{alt}\t.\t{filter}\t.\tGT:GQ:DP"
            );
            for _ in samples {
                let mut allele = || {
                    let n = next(state, 3 * alleles + 1);
                    match n.checked_sub(2 * alleles) {
                        None => "0".to_owned(),
                        Some(n) if n < alleles => n.to_string(),
                        Some(_) => ".".to_owned(),
                    }
                };
                let gt = match (allele(), allele()) {
                    (a, _) if contig == "chrX" && site % 2 == 0 => a,
                    (a, b) if site % 5 == 0 => format!("{a}|{b}"),
                    (a, b) => format!("{a}/{b}"),
                };
                let _ = write!(out, "\t{gt}:{}:{}", next(state, 99), 5 + next(state, 300));
            }
            out.push('\n');
        }
    }
    out
}

/// Everything readers can ask: genotypes with their qualities, counts and carriers.
pub fn answers(store: &Store) -> [String; 3] {
    let export = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &export]);
    let table = store.path("rows.tsv");
    let mut rows = String::new();
    for contig in ["chr1", "chrX"] {
        let args = ["--mode", "summary", "--contig", contig, "--out", &table];
        store.run("query", &args);
        rows += &fs::read_to_string(&table).unwrap();
    }
    let alleles = store.run("inspect", &[])["known_alleles"].to_string();
    [fs::read_to_string(export).unwrap(), rows, alleles]
}

/// Position, bases and the other fields of every `ALT` copy in a `VCF` of one sample.
pub fn carried(text: &str) -> Vec<String> {
    let mut out = Vec::new();
    for line in text.lines().filter(|l| !l.starts_with('#')) {
        let f: Vec<&str> = line.split('\t').collect();
        let (gt, rest) = f[9].split_once(':').unwrap_or((f[9], ""));
        for n in gt.split(['/', '|']).filter_map(|n| n.parse::<usize>().ok()) {
            if let Some(alt) = n.checked_sub(1).and_then(|n| f[4].split(',').nth(n)) {
                out.push(format!("{} {} {} {alt} {} {rest}", f[0], f[1], f[3], f[6]));
            }
        }
    }
    out
}
