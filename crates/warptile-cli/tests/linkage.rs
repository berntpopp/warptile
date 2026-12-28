//! End-to-end tests of `warptile ld`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod structured;

use std::fmt::Write as _;

use structured::{SITES, Store, position};

/// How `plink2 --indep-pairwise` was asked, and how many and which sites it kept, with one hexadecimal
/// digit for four sites (v2.0.0-b.1.4, `--maf 0.01 --geno 0.05 --chr 1-22 --max-alleles 2`, no parents in
/// the `.fam` file).
const KEPT_BY_PLINK2: [([&str; 3], usize, &str); 3] = [
    (
        ["100kb", "1", "0.1"],
        188,
        "\
     12953c4350820092dd08b4814535289435440868801624484102a188e023e084041084e2201\
     8115c804442c420510be9080ba132662062080a4812a8d8b040850c82a40839b13096169112",
    ),
    (
        ["40", "7", "0.2"],
        210,
        "\
     12953c0350822092dd08b4894535289435444868809604484112a988e223e084049284e4211\
     8134c825442c420510be9094ba132667062090a481ea8dcb140950c80a4c839b13096969054",
    ),
    (
        ["9", "1", "0.05"],
        163,
        "\
     1285242310820092dd08b4814135288435440808801204484102a1084023e084041084e2201\
     8125c804442c420510ae1080b88322040620808481088d8b040850c80a40839b12096169110",
    ),
];

#[test]
fn independent_alleles_are_those_of_plink2() {
    let store = Store::new();
    for (rule, count, digits) in KEPT_BY_PLINK2 {
        let expected = digits.chars().enumerate().flat_map(|(nth, digit)| {
            let bits = digit.to_digit(16).unwrap();
            (0..4).filter_map(move |i| (bits >> (3 - i) & 1 == 1).then_some(4 * nth + i))
        });
        let expected: Vec<usize> = expected.collect();
        assert_eq!(expected.len(), count);
        assert_eq!(store.pruned(rule), expected, "{rule:?}");
    }
}

#[test]
fn no_two_kept_alleles_in_a_window_are_above_the_limit() {
    let store = Store::new();
    let kept = store.pruned(["100kb", "1", "0.1"]);
    assert!(kept.len() > 50 && kept.len() < SITES / 2);
    let mut pairs = 0;
    for (nth, &a) in kept.iter().enumerate() {
        for &b in &kept[nth + 1..] {
            let is_near =
                (a < SITES / 2) == (b < SITES / 2) && position(b) - position(a) <= 100_000;
            if is_near {
                pairs += 1;
                assert!(store.r2(a, b) <= 0.1 + 1e-12, "{a} {b}");
            }
        }
    }
    assert!(pairs > 100);
}

/// The options `p1`, `p2`, `r2` and `kb` of `plink2 --clump --clump-unphased`, and the first 40 groups with
/// more than one site, each with the one that names it before the others (v2.0.0-b.1.4).
const CLUMPED_BY_PLINK2: [([&str; 4], &str); 2] = [
    (
        ["1e-2", "0.5", "0.1", "45"],
        "\
     5,2,3,4 10,8,9 12,11 13,14 18,16,17 22,21,23 27,24,25,26,28,29,30 33,32 35,34,37 41,39,40 \
     45,42,43,44,46,47 52,48,49,50,51 56,53,54,55 57,58,59 62,60,61 63,64 67,66 69,70 71,72,73 \
     77,74,75,76 80,78,79,81 85,84 86,87,88,89,90 95,92,93,94 97,96,98,99 104,102,103 105,106 \
     109,108 111,110,112,113 115,116,117 119,118,120 123,121,122,124 128,126,127,129,130 \
     132,133 135,134 136,137 139,138,140,141,143 145,142,144,146,147,148 149,150 153,151,152",
    ),
    (
        ["1e-4", "0.01", "0.3", "100"],
        "\
     1,2 5,4 10,9 18,17 22,21 27,28 35,34 41,40 45,46 49,48,50 52,51,53 56,55 57,58 62,60,61 \
     80,79,81 85,84 86,87,88,89 95,94 97,96 104,103 105,106 111,110,112,113 119,120 123,122,124 \
     128,127 135,134 136,137 139,138,140 142,141,143 145,144,146 148,147,149 153,152 155,156 \
     158,157 163,164,165 167,166,168 172,171 176,175,177 179,178,180 182,183",
    ),
];

#[test]
fn groups_of_associated_alleles_are_those_of_plink2() {
    let store = Store::new();
    let mut table = String::from("CHROM\tPOS\tREF\tALT\tTRAIT\tP\n");
    for site in 0..SITES {
        let contig = if site < SITES / 2 { "chr1" } else { "chr2" };
        let exponent = f64::from(u32::try_from(site * site * 7_919 % 1_000).unwrap()) / 125.0;
        let (pos, p) = (position(site), 10_f64.powf(-exponent));
        writeln!(table, "{contig}\t{pos}\tA\tG\tfirst\t{p:e}").unwrap();
        writeln!(table, "{contig}\t{pos}\tA\tG\tsecond\tNA").unwrap();
    }
    let table = store.write("gwas.tsv", &table);
    let site = |contig: &str, pos: &str| {
        let first = if contig == "chr1" { 0 } else { SITES / 2 };
        first + (pos.parse::<usize>().unwrap() - 1_000) / 9_000
    };
    for ([p1, p2, r2, kb], expected) in CLUMPED_BY_PLINK2 {
        let args = [
            "--clump",
            &table,
            "--trait",
            "first",
            "--clump-p1",
            p1,
            "--clump-p2",
            p2,
        ];
        let more = ["--clump-r2", r2, "--clump-kb", kb];
        let (_, text) = store.table("ld", &[&args[..], &more].concat());
        let mut groups: Vec<Vec<usize>> = Vec::new();
        for line in text.lines().skip(1) {
            let columns: Vec<&str> = line.split('\t').collect();
            let members = columns[6].split(',').filter(|member| *member != ".");
            let members = members.map(|member| {
                let parts: Vec<&str> = member.split(':').collect();
                site(parts[0], parts[1])
            });
            let index = site(columns[0], columns[1]);
            groups.push(std::iter::once(index).chain(members).collect());
        }
        groups.retain(|group| group.len() > 1);
        groups.sort();
        groups.truncate(40);
        let text = |group: &Vec<usize>| {
            let sites: Vec<String> = group.iter().map(ToString::to_string).collect();
            sites.join(",")
        };
        let found: Vec<String> = groups.iter().map(text).collect();
        assert_eq!(found.join(" "), expected);
    }
    // Which trait is meant has to be said.
    let out = store.path("x.tsv").display().to_string();
    let output = store.output("ld", &["--clump", &table, "--out", &out], "1");
    assert!(!output.status.success());
}
