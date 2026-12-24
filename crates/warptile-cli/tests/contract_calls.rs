//! Counts and exported genotypes follow the called genotypes, in every ingest mode. Expected values
//! come from the input text by hand or from the model in [`expected_counts`], never from the engine.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const MODES: [&[&str]; 6] = [
    &[],
    &["--collapse-hom-ref"],
    &["--profile", "locus-bcf"],
    &["--bulk-load"],
    &["--bulk-load", "--profile", "locus-bcf"],
    &["--bulk-load", "--profile", "locus-gt"],
];

/// Next value below `below` of a linear congruential generator.
fn next(state: &mut u64, below: usize) -> usize {
    *state = state
        .wrapping_mul(6_364_136_223_846_793_005)
        .wrapping_add(1_442_695_040_888_963_407);
    usize::try_from(*state >> 33).unwrap() % below
}

/// `VCF` text with the samples `S<first>`, `S<first + 1>`, ... Rows are `CHROM POS REF ALT GT...`.
fn vcf(first: usize, rows: &[&str]) -> String {
    let samples = rows[0].split(' ').count() - 4;
    let mut out = format!("{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in first..first + samples {
        let _ = write!(out, "\tS{s}");
    }
    for row in rows {
        let f: Vec<&str> = row.split(' ').collect();
        let calls = f[4..].join("\t");
        let _ = write!(
            out,
            "\n{}\t{}\t.\t{}\t{}\t.\tPASS\t.\tGT\t{calls}",
            f[0], f[1], f[2], f[3]
        );
    }
    out.push('\n');
    out
}

/// Loads one file per batch; its samples get the subjects `100 * (batch + 1)` and up.
fn load(batches: &[Vec<&str>], mode: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    for (i, rows) in batches.iter().enumerate() {
        let first = 100 * (i + 1);
        let input = store.write(&format!("{i}.vcf"), &vcf(first, rows));
        let id = first.to_string();
        let mut args = vec!["--input", &input, "--subject-id", &id];
        args.extend_from_slice(mode);
        store.run("ingest", &args);
    }
    store
}

/// `(AC, AN, STAR_AC)` by `CHROM POS REF ALT`.
type Counts = BTreeMap<String, (u64, u64, u64)>;

fn summary(store: &Store) -> Counts {
    let mut out = Counts::new();
    for contig in ["chr1", "chrX", "chrY", "chrM"] {
        let path = store.path("summary.tsv");
        let args = ["--mode", "summary", "--contig", contig, "--out", &path];
        store.run("query", &args);
        let text = fs::read_to_string(&path).unwrap();
        let mut lines = text.lines();
        let names: Vec<&str> = lines.next().unwrap().split('\t').collect();
        for line in lines {
            let f: Vec<&str> = line.split('\t').collect();
            let get = |name: &str| f[names.iter().position(|n| *n == name).unwrap()];
            let count = |name: &str| get(name).parse().unwrap();
            let key = format!("{contig} {} {} {}", get("POS"), get("REF"), get("ALT"));
            out.insert(key, (count("AC"), count("AN"), count("STAR_AC")));
        }
    }
    out
}

/// Runs `check` on the store as loaded and after compaction, for every ingest mode.
fn in_every_mode(batches: &[Vec<&str>], check: impl Fn(&Store, &str)) {
    for mode in MODES {
        let store = load(batches, mode);
        check(&store, &format!("{mode:?}"));
        store.run("compact", &["--force"]);
        check(&store, &format!("{mode:?} compacted"));
    }
}

/// `POS REF ALT GT...` of every exported record.
fn exported(store: &Store) -> Vec<String> {
    let out = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &out]);
    let text = fs::read_to_string(&out).unwrap();
    let records = text.lines().filter(|l| !l.starts_with('#'));
    let row = |line: &str| {
        let f: Vec<&str> = line.split('\t').collect();
        let gts = f[9..].iter().map(|c| c.split(':').next().unwrap());
        let gts: Vec<&str> = gts.collect();
        format!("{} {} {} {}", f[1], f[3], f[4], gts.join(" "))
    };
    records.map(row).collect()
}

/// A genotype tells the ploidy, whatever the karyotype and the other record at the position say.
#[test]
fn the_karyotype_does_not_change_called_copies() {
    let rows = ["chrY 5000000 A C 0 1 0/1", "chrY 5000000 A G 0/1 ./. 1"];
    for karyotype in ["xx", "xo", "xy"] {
        for mode in MODES {
            let mode = [mode, &["--karyotype", karyotype]].concat();
            let store = load(&[rows.to_vec()], &mode);
            for context in ["loaded", "compacted"] {
                let counts = summary(&store);
                let context = format!("{mode:?} {context}");
                // bcftools +fill-tags: 1 + 1 + 2 and 2 + 0 + 1 called alleles.
                assert_eq!(counts["chrY 5000000 A C"], (2, 4, 0), "{context}");
                assert_eq!(counts["chrY 5000000 A G"], (2, 3, 0), "{context}");
                store.run("compact", &["--force"]);
            }
        }
    }
}

/// Four samples delete 201..=204 with 2, 2, 1 and 0 called or deleted copies.
#[test]
fn an_inferred_star_has_the_ploidy_of_its_deletion() {
    for contig in ["chr1", "chrX", "chrM"] {
        let first = format!("{contig} 200 ATTTT A 0/1 1/1 1 0");
        let second = format!("{contig} 203 T C 0/1");
        in_every_mode(&[vec![&first], vec![&second]], |store, context| {
            // 0/1 -> */T, 1/1 -> */*, 1 -> *, 0 says nothing about 203, plus 0/1.
            let snv = summary(store)[&format!("{contig} 203 T C")];
            assert_eq!(snv, (1, 7, 4), "{contig} {context}");
        });
    }
}

#[test]
fn a_one_base_deletion_leaves_a_star_too() {
    let batches = [vec!["chr1 200 AT A 0/1 1/1"], vec!["chr1 201 T C 0/1"]];
    in_every_mode(&batches, |store, context| {
        assert_eq!(summary(store)["chr1 201 T C"], (1, 6, 3), "{context}");
    });
}

/// The third sample is called on two copies by the first line and not at all by the second.
#[test]
fn an_allele_counts_the_calls_of_its_own_line() {
    let rows = vec![
        "chr1 100 A C 1/. 1/1 0/1 ./.",
        "chr1 100 A G ./1 ./0 ./. .|.",
        "chr1 100 AT A 0/0 0/0 ./. 0/1",
    ];
    // The other file has no line for A>G and A>C: its calls at the position count for both.
    let other = vec!["chr1 100 A T 0/1 0/0 ./. ./0"];
    in_every_mode(&[rows, other], |store, context| {
        let counts = summary(store);
        assert_eq!(counts["chr1 100 A C"], (4, 5 + 5, 0), "{context}");
        assert_eq!(counts["chr1 100 A G"], (1, 2 + 5, 0), "{context}");
        // The deleted base is 101, where only the first file has a line.
        assert_eq!(counts["chr1 100 AT A"], (1, 6 + 5, 0), "{context}");
        assert_eq!(counts["chr1 100 A T"], (1, 8 + 5, 0), "{context}");
    });
    // On chrM a single copy is the default, so the diploid call is the exception.
    let rows = vec!["chrM 100 A C 1 0/1", "chrM 100 A G 0 1"];
    in_every_mode(&[rows], |store, context| {
        let counts = summary(store);
        assert_eq!(counts["chrM 100 A C"], (2, 3, 0), "{context}");
        assert_eq!(counts["chrM 100 A G"], (1, 2, 0), "{context}");
    });
}

/// The two alleles of the line lie at different positions once they are trimmed.
#[test]
fn a_half_call_keeps_its_order_where_it_carries_an_allele_of_another_position() {
    let rows = vec!["chr1 200 CCAA C,CAAA 1|. .|1 2|. .|2 1/. ./2"];
    in_every_mode(&[rows], |store, context| {
        let expected = [
            "200 CCAA C 1|. .|1 0|. .|0 1/. ./0",
            "201 C A 0|. .|0 1|. .|1 0/. ./1",
        ];
        assert_eq!(exported(store), expected, "{context}");
    });
}

/// A haploid call of an allele is not homozygous.
#[test]
fn only_two_copies_count_as_homozygous() {
    in_every_mode(&[vec!["chr1 100 A C 1 0/1 1/1"]], |store, context| {
        let out = store.path("out.vcf");
        store.run("export", &["--format", "vcf", "--output", &out]);
        let text = fs::read_to_string(&out).unwrap();
        assert!(text.contains(";HOM_ALT=1;"), "{context}: {text}");
        let out = store.path("hom.tsv");
        let region = ["--mode", "summary", "--contig", "chr1", "--out", &out];
        let status = store.run("query", &region);
        assert_eq!(status["total_hom_alt"], 1, "{context}");
    });
}

/// Another line at the position changes neither scores nor association of an allele, and erasing a
/// sample leaves the calls of the others.
#[test]
fn analytics_and_erasure_follow_the_line_of_the_allele() {
    let line = "chr1 100 A C 0/1 ./. 1/1 0/0 1/. 0/1 0/0 1/1";
    let other = "chr1 100 A G 0/0 0/0 0/0 0/1 0/0 ./. 0/0 0/0";
    let analytics = |rows: Vec<&str>, mode: &[&str], compact: bool| {
        let store = load(&[rows], mode);
        if compact {
            store.run("compact", &["--force"]);
        }
        let weights = "TRAIT\tCHROM\tPOS_1BASED\tREF\tALT\tWEIGHT\nT\tchr1\t100\tA\tC\t1.5\n";
        let weights = store.write("weights.tsv", weights);
        let traits =
            "ID\tY\nS100\t1\nS101\t9\nS102\t4\nS103\t2\nS104\t3\nS105\t1\nS106\t5\nS107\t2\n";
        let traits = store.write("traits.tsv", traits);
        let (scores, tests) = (store.path("prs.tsv"), store.path("gwas.tsv"));
        store.run("prs", &["--weights", &weights, "--out", &scores]);
        let args = ["--phenotypes", &traits, "--contig", "chr1", "--out", &tests];
        store.run("gwas", &args);
        let tests = fs::read_to_string(&tests).unwrap();
        let tested: Vec<String> = tests
            .lines()
            .filter(|l| l.contains("\tA\tC\t"))
            .map(str::to_owned)
            .collect();
        assert_eq!(tested.len(), 1, "{tests}");
        (fs::read_to_string(&scores).unwrap(), tested, store)
    };
    for mode in MODES {
        for compact in [false, true] {
            let alone = analytics(vec![line], mode, compact);
            let (scores, tested, store) = analytics(vec![line, other], mode, compact);
            assert_eq!((scores, tested), (alone.0, alone.1), "{mode:?} {compact}");
            assert_eq!(summary(&store)["chr1 100 A C"], (7, 13, 0), "{mode:?}");
            // 101 has no call for A>C, 105 none for A>G, and 104 a single one for A>C.
            for (subject, a_c, a_g) in [
                ("101", (7, 13, 0), (1, 12, 0)),
                ("104", (6, 12, 0), (1, 10, 0)),
            ] {
                store.run("delete", &["--shred-subject", subject]);
                let counts = summary(&store);
                assert_eq!(counts["chr1 100 A C"], a_c, "{mode:?} without {subject}");
                assert_eq!(counts["chr1 100 A G"], a_g, "{mode:?} without {subject}");
            }
        }
    }
}

/// Alleles of one position with different calls cannot share a line.
#[test]
fn a_sample_is_exported_as_called_on_each_line() {
    let rows = vec![
        "chr1 100 A C 0/1 ./. 0/0 1/. .|.",
        "chr1 100 A G ./. 0/1 ./1 0/0 .|.",
        "chr1 101 A C 0/1 ./. 1/1 0/0 0/1",
    ];
    let mut expected: Vec<&str> = rows.iter().map(|r| r.split_once(' ').unwrap().1).collect();
    expected.sort_unstable();
    in_every_mode(&[rows], |store, context| {
        let mut got = exported(store);
        got.sort_unstable();
        assert_eq!(got, expected, "{context}");
    });
}

/// Subjects 1 (unknown sex), 2 (male) and 3 (female).
#[test]
fn haploid_calls_and_half_calls_stay_apart() {
    let rows = [
        "chr1 100 A C 1 ./1 1/.",
        "chr1 200 A C 0 1 0/.",
        "chr1 300 A C 0/1 0 ./0",
        "chr1 400 A C ./0 ./0 1",
        "chr1 500 A C 1 ./0 ./1",
        "chr1 600 A C ./0 1 0",
        "chr1 700 A C 0 0 ./1",
        "chr1 800 A C ./1 ./1 0",
        "chrX 50000000 A C ./1 1/. 1",
        "chrX 50000100 A C 1 ./1 0",
        "chrX 50000200 A C 0/1 0 ./1",
        "chrM 300 A C 1 ./1 0/1",
        "chrM 400 A C 0/. 1 0",
    ];
    for mode in MODES {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("in.vcf", &vcf(1, &rows));
        let map = "sample\tsubject_id\tsex\nS1\t1\tunknown\nS2\t2\tM\nS3\t3\tF\n";
        let map = store.write("map.tsv", map);
        let mut args = vec!["--input", &input, "--samples", &map];
        args.extend_from_slice(mode);
        store.run("ingest", &args);
        let expected: Vec<&str> = rows.iter().map(|r| r.split_once(' ').unwrap().1).collect();
        assert_eq!(exported(&store), expected, "{mode:?}");
        store.run("compact", &["--force"]);
        assert_eq!(exported(&store), expected, "{mode:?} compacted");
    }
}

/// Every way to write a genotype, at random. `.` and `./.` are the same no-call.
#[test]
fn random_genotypes_are_exported_as_written() {
    const CALLS: [&str; 18] = [
        "0/0", "0|0", "0/1", "1/0", "0|1", "1|0", "1/1", "1|1", "1", "0", "./.", ".|.", "./1",
        "1/.", ".|1", "1|.", "./0", "0|.",
    ];
    let mut rng = 11;
    let mut rows = Vec::new();
    for (contig, first) in [("chr1", 65_100), ("chrX", 50_000_000), ("chrM", 100)] {
        let mut pos = first;
        for _ in 0..60 {
            pos += 1 + next(&mut rng, 20);
            let mut row = format!("{contig} {pos} A C");
            for _ in 0..8 {
                let common = next(&mut rng, 2) == 0;
                let call = if common {
                    0
                } else {
                    next(&mut rng, CALLS.len())
                };
                let _ = write!(row, " {}", CALLS[call]);
            }
            // Alleles nobody carries need not be exported.
            row.push_str(" 0/1");
            rows.push(row);
        }
    }
    let expected: Vec<&str> = rows.iter().map(|r| r.split_once(' ').unwrap().1).collect();
    let batch = rows.iter().map(String::as_str).collect();
    in_every_mode(&[batch], |store, context| {
        let got: Vec<String> = exported(store)
            .iter()
            .map(|row| {
                let cells = row.split(' ').map(|c| if c == "." { "./." } else { c });
                cells.collect::<Vec<_>>().join(" ")
            })
            .collect();
        for (got, want) in got.iter().zip(&expected) {
            assert_eq!(got, want, "{context}");
        }
        assert_eq!(got.len(), expected.len(), "{context}");
    });
}

/// `1|.` is `0|.` on the line of the other allele, which has its own `REF`.
#[test]
fn a_phased_half_call_keeps_its_order_on_the_line_of_another_allele() {
    let rows = vec!["chr1 100 ATT ATTT,A 1|. .|1 2|. .|0"];
    in_every_mode(&[rows], |store, context| {
        let expected = ["100 A AT 1|. .|1 0|. .|0", "100 ATT A 0|. .|0 1|. .|0"];
        assert_eq!(exported(store), expected, "{context}");
    });
}

/// `chrX:2750000` lies in the pseudoautosomal region of `GRCh38` but not in that of `GRCh37`, whose
/// first one ends at 2,699,520. Outside it males do not count for Hardy-Weinberg statistics.
#[test]
fn a_store_has_one_coordinate_system_and_its_pseudoautosomal_regions() {
    let text = vcf(1, &["chrX 2750000 A C 0/1 0/1 1/1"]);
    let map = "sample\tsubject_id\tsex\nS1\t1\tM\nS2\t2\tM\nS3\t3\tF\n";
    let mut hwe = Vec::new();
    for (build, name) in [
        ("GRCh37", "GRCh37"),
        ("hg19", "GRCh37"),
        ("GRCh38", "GRCh38"),
    ] {
        for in_init in [true, false] {
            let store = Store::init(&["--plaintext"]);
            let (input, map) = (store.write("in.vcf", &text), store.write("map.tsv", map));
            let named = ["--coord-system", build];
            let mut args = vec!["--input", &input, "--samples", &map];
            if in_init {
                store.run("init", &named);
            } else {
                args.extend_from_slice(&named);
            }
            store.run("ingest", &args);
            let mut found = Vec::new();
            for _ in 0..2 {
                let out = store.path("summary.tsv");
                let region = ["--mode", "summary", "--contig", "chrX", "--out", &out];
                store.run("query", &region);
                found.push(fs::read_to_string(&out).unwrap());
                store.run("compact", &["--force"]);
            }
            assert_eq!(found[0], found[1], "{build}");
            hwe.push(found[0].clone());

            // Later input is taken to be of the same assembly unless it says otherwise.
            let more = store.write("more.vcf", &vcf(9, &["chr1 100 A C 0/1"]));
            store.run("ingest", &["--input", &more, "--subject-id", "9"]);
            let args = ["--input", &more, "--subject-id", "10", "--coord-system"];
            let error = store.fail("ingest", &[&args[..], &["T2T-CHM13v2.0"]].concat());
            assert!(
                error.contains(name) && error.contains("T2T-CHM13v2.0"),
                "{error}"
            );
        }
    }
    assert_eq!(hwe[0], hwe[1]);
    assert_eq!(hwe[0], hwe[2]);
    assert_ne!(hwe[0], hwe[4], "{}", hwe[0]);
}

/// Input of an assembly under any of its names gives the same alleles.
#[test]
fn the_names_of_an_assembly_are_one_coordinate_system() {
    for (names, other) in [
        (["hg38", "GRCh38", "grch38"], "hg19"),
        (["b37", "hg19", "GRCh37"], "hg38"),
    ] {
        let store = Store::init(&["--plaintext"]);
        for (i, name) in (1..).zip(names) {
            let input = store.write("in.vcf", &vcf(i, &["chr1 100 A C 0/1"]));
            let id = i.to_string();
            let args = [
                "--input",
                &input,
                "--subject-id",
                &id,
                "--coord-system",
                name,
            ];
            store.run("ingest", &args);
        }
        assert_eq!(summary(&store)["chr1 100 A C"], (3, 6, 0), "{names:?}");
        store.fail("init", &["--coord-system", other]);
    }
}

/// Copies written and copies of allele `allele` in `gt`; `.` is not called.
fn copies(gt: &str, allele: &str) -> (u64, u64) {
    let called = gt.split(['/', '|']).filter(|a| *a != ".");
    let own = called.clone().filter(|a| *a == allele).count();
    (
        u64::try_from(called.count()).unwrap(),
        u64::try_from(own).unwrap(),
    )
}

/// Model of the contract for biallelic lines: a subject counts with its call on the line of the
/// allele, or with its most complete call at the position if its file has no such line. Without a
/// line of its file there, it has `*` where it carries a deletion, with as
/// many copies as the genotypes of the deletions call.
fn expected_counts(batches: &[Vec<String>]) -> Counts {
    type Line<'a> = (&'a str, usize, &'a str, &'a str, Vec<&'a str>);
    let parse = |row: &'static str| -> Line<'static> {
        let f: Vec<&str> = row.split(' ').collect();
        (f[0], f[1].parse().unwrap(), f[2], f[3], f[4..].to_vec())
    };
    let batches: Vec<Vec<Line<'_>>> = batches
        .iter()
        .map(|rows| {
            let rows = rows.iter();
            rows.map(|r| parse(Box::leak(r.clone().into_boxed_str())))
                .collect()
        })
        .collect();
    let mut out = Counts::new();
    for site in batches.iter().flatten() {
        let (contig, pos, reference, alt, _) = site;
        let (mut ac, mut an, mut star) = (0, 0, 0);
        for lines in &batches {
            for sample in 0..lines[0].4.len() {
                let here = lines.iter().filter(|l| (l.0, l.1) == (*contig, *pos));
                if here.clone().next().is_some() {
                    let of = |l: &Line<'_>| copies(l.4[sample], "1");
                    let same = here
                        .clone()
                        .filter(|l| (l.2, l.3) == (*reference, *alt))
                        .map(of);
                    let own = same.clone().map(|c| c.0).max();
                    an += own.unwrap_or_else(|| here.map(|l| of(l).0).max().unwrap());
                    ac += same.map(|c| c.1).sum::<u64>();
                    continue;
                }
                let deletions = lines.iter().filter(|l| {
                    l.0 == *contig && l.1 < *pos && *pos <= l.1 + l.2.len() - l.3.len()
                });
                let calls = deletions.map(|l| copies(l.4[sample], "1"));
                let calls: Vec<(u64, u64)> = calls.filter(|c| c.1 > 0).collect();
                let ploidy = calls.iter().map(|c| c.0).max().unwrap_or(0);
                an += ploidy;
                star += calls.iter().map(|c| c.1).sum::<u64>().min(ploidy);
            }
        }
        out.insert(format!("{contig} {pos} {reference} {alt}"), (ac, an, star));
    }
    out
}

/// Lines of one file: `(rows, samples)`. Two lines at a position never call one copy twice.
fn random_batch(rng: &mut u64) -> Vec<String> {
    let samples = 1 + next(rng, 4);
    let mut rows = Vec::new();
    for contig in ["chr1", "chrX", "chrM"] {
        // Close to the end of a window on chr1, so that deletions cross it.
        let mut pos = if contig == "chr1" { 65_505 } else { 100 };
        for _ in 0..10 {
            pos += 1 + next(rng, 6);
            // REF bases follow from the position, so files agree on them.
            let base = |p: usize| "ACGT".as_bytes()[(p * 7 + p / 3) % 4] as char;
            let reference: String = (pos..pos + 9).map(base).collect();
            let other = ['A', 'C', 'G', 'T'].into_iter().find(|b| *b != base(pos));
            let mut alleles = vec![(reference[..1].to_owned(), other.unwrap().to_string())];
            if next(rng, 2) == 0 {
                let len = 2 + next(rng, 7);
                alleles.push((reference[..len].to_owned(), reference[..1].to_owned()));
            }
            for alt in ["A", "C", "G", "T"] {
                // Also a second line of the same allele.
                if next(rng, 4) == 0 && alt != &reference[..1] {
                    alleles.push((reference[..1].to_owned(), alt.to_owned()));
                }
            }
            let mut taken = vec![[false; 2]; samples];
            for (reference, alt) in alleles {
                let mut row = format!("{contig} {pos} {reference} {alt}");
                for taken in &mut taken {
                    let haploid = next(rng, 4) == 0;
                    let slots = if haploid { 1 } else { 2 };
                    let mut gt = String::new();
                    for slot in 0..slots {
                        if slot > 0 {
                            gt.push(if next(rng, 2) == 0 { '|' } else { '/' });
                        }
                        let any = taken.iter().any(|t| *t);
                        gt.push(match next(rng, 8) {
                            0 => '.',
                            1..=3 if !any => '1',
                            _ => '0',
                        });
                    }
                    if gt.contains('1') {
                        *taken = [true; 2];
                    }
                    let _ = write!(row, " {gt}");
                }
                rows.push(row);
            }
        }
    }
    rows
}

#[test]
fn random_batches_of_mixed_ploidy_and_deletions_match_the_model() {
    let mut rng = 5;
    for round in 0..6 {
        let batches: Vec<Vec<String>> = (0..=next(&mut rng, 3))
            .map(|_| random_batch(&mut rng))
            .collect();
        let expected = expected_counts(&batches);
        let rows: Vec<Vec<&str>> = batches
            .iter()
            .map(|b| b.iter().map(String::as_str).collect())
            .collect();
        in_every_mode(&rows, |store, context| {
            let got = summary(store);
            for (key, want) in &expected {
                // Alleles nobody carries need not be listed.
                if want.0 > 0 || got.contains_key(key) {
                    assert_eq!(got[key], *want, "round {round} {context} {key}\n{rows:#?}");
                }
            }
        });
    }
}
