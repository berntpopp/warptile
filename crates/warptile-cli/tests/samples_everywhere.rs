//! `--samples` in every command that chooses persons, on simulated families.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

mod common;

use std::fmt::Write as _;
use std::fs;

use common::Store;
use common::trios::{Random, cohort, sexes};
use serde_json::Value;

const FAMILIES: usize = 16;

/// Father, mother and child of each family; every second child is a girl.
fn people() -> Vec<(String, &'static str)> {
    let family = |i: usize| {
        let child = if i.is_multiple_of(2) { "F" } else { "M" };
        [("D", "M"), ("M", "F"), ("C", child)].map(|(who, sex)| (format!("{who}{i}"), sex))
    };
    (0..FAMILIES).flat_map(family).collect()
}

/// The 11 families that 'ukb and not withdrawn' chooses: the first 12 without family 3.
fn chosen() -> Vec<String> {
    let names = people().into_iter().take(36).map(|(name, _)| name);
    names.filter(|n| n[1..] != *"3").collect()
}

/// Contig, position, alleles, format and the genotype of each person. Two children, of whom one is
/// chosen, have both copies of the end of chr1 from the same chromosome of their father.
fn sites() -> Vec<(String, Vec<String>)> {
    let mut random = Random::new(11);
    let mut out = Vec::new();
    let mut add = |site: String, format: &str, calls: Vec<String>| {
        out.push((format!("{site} {format}"), calls));
    };
    for nth in 0..400 {
        #[allow(clippy::cast_precision_loss)]
        let frequency = 0.02 + 0.45 * (nth % 9) as f64 / 8.0;
        let mut calls = Vec::new();
        for family in 0..FAMILIES {
            let mut parent = || [(); 2].map(|()| u8::from(random.happens(frequency)));
            let (father, mother) = (parent(), parent());
            let mut child = [father[random.below(2)], mother[random.below(2)]];
            if nth % 40 == family {
                // Not from the parents, if they do not have it.
                child[0] = 1;
            }
            if nth >= 250 && (family == 5 || family == 13) {
                child = [father[0]; 2];
            }
            for call in [father, mother, child] {
                calls.push(if random.happens(0.02) {
                    "./.:0:0:0,0".to_owned()
                } else {
                    let reads = 15 * u32::from(call[0] + call[1]);
                    format!("{}/{}:60:30:{},{reads}", call[0], call[1], 30 - reads)
                });
            }
        }
        let pos = 1_000_000 + nth * 300_000;
        add(format!("chr1 {pos} A G"), "GT:GQ:DP:AD", calls);
    }
    for nth in 0..60 {
        let call = |(_, sex): (String, &str)| {
            let mut copy = || u8::from(random.happens(0.4));
            let first = copy();
            let second = if sex == "M" { first } else { copy() };
            format!("{first}/{second}:60:30:.,.")
        };
        let calls = people().into_iter().map(call).collect();
        let pos = 5_000_000 + nth * 1_000_000;
        add(format!("chrX {pos} C T"), "GT:GQ:DP:AD", calls);
    }
    for pos in [100, 200, 300] {
        let mut calls = Vec::new();
        for _ in 0..FAMILIES {
            let reads = 100 + 10 * random.below(50);
            for reads in [0, reads, reads / 2] {
                let gt = if reads == 0 { "0/0" } else { "0/1" };
                calls.push(format!("{gt}:60:1000:{},{reads}", 1000 - reads));
            }
        }
        add(format!("chrM {pos} A G"), "GT:GQ:DP:AD", calls);
    }
    out
}

/// A store of those persons whom `names` has, each with the same number in every store.
fn store_of(names: &[String]) -> Store {
    let all = people();
    let is_in: Vec<bool> = all.iter().map(|(name, _)| names.contains(name)).collect();
    let pick = |list: Vec<String>| {
        let list = list.into_iter().zip(&is_in);
        list.filter(|(_, is_in)| **is_in)
            .map(|(text, _)| text)
            .collect::<Vec<_>>()
    };
    let (mut lines, mut genes) = (
        Vec::new(),
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\n".to_owned(),
    );
    for (nth, (site, calls)) in sites().into_iter().enumerate() {
        let fields: Vec<&str> = site.split(' ').take(4).collect();
        writeln!(genes, "{}\tG{}\tHIGH", fields.join("\t"), nth / 10).unwrap();
        lines.push(format!("{site} {}", pick(calls).join(" ")));
    }
    let map = all.iter().map(|(name, sex)| format!("{name}:{sex}"));
    let map = sexes(&map.collect::<Vec<_>>().join(" "));
    let map: Vec<String> = map.lines().map(str::to_owned).collect();
    let map = [&map[..1], &pick(map[1..].to_vec())].concat().join("\n");
    let store = Store::init(&["--plaintext"]);
    let map = store.write("map.tsv", &(map + "\n"));
    let input = store.write(
        "c.vcf",
        &cohort(
            &pick(all.into_iter().map(|p| p.0).collect()).join(" "),
            &lines,
        ),
    );
    store.run("ingest", &["--input", &input, "--samples", &map]);
    let genes = store.write("genes.tsv", &genes);
    store.run("annotate", &["--input", &genes]);
    store
}

/// What a command says and writes, without what depends on the time, the store and the way to the
/// result.
fn result((store, names): (&Store, &[String]), command: &str, args: &[&str]) -> (Value, String) {
    let out = store.path("out.tsv");
    let _ = fs::remove_file(&out);
    let files = [("PED", "f D C M 0 0"), ("TRAITS", ""), ("WEIGHTS", "")]
        .map(|(name, _)| (name, store.path(name)));
    let mut ped = String::new();
    let mut traits = "sample\tt\n".to_owned();
    for (nth, (name, _)) in people().iter().enumerate() {
        if let Some(family) = name.strip_prefix('C') {
            writeln!(ped, "f{family}\t{name}\tD{family}\tM{family}\t0\t0").unwrap();
        }
        // A trait file may not name persons whom the store does not have.
        if names.contains(name) {
            writeln!(traits, "{name}\t{}", (nth * 7) % 11).unwrap();
        }
    }
    let mut weights = "TRAIT\tCHROM\tPOS_1BASED\tREF\tALT\tWEIGHT\n".to_owned();
    for nth in 0..50 {
        writeln!(
            weights,
            "s\tchr1\t{}\tA\tG\t0.{nth:02}1",
            1_000_000 + nth * 300_000
        )
        .unwrap();
    }
    for ((_, path), text) in files.iter().zip([ped, traits, weights]) {
        fs::write(path, text).unwrap();
    }
    let path = |arg: &&str| {
        let known = files.iter().find(|(name, _)| name == arg);
        known.map_or_else(|| (*arg).to_owned(), |(_, path)| path.clone())
    };
    let args: Vec<String> = args.iter().map(path).collect();
    let mut args: Vec<&str> = args.iter().map(String::as_str).collect();
    args.extend(["--out", &out]);
    let mut status = store.run(command, &args);
    if let Some(status) = status.as_object_mut() {
        for key in [
            "elapsed_ms",
            "out",
            "peak_rss_mib",
            "range_requests",
            "range_bytes_fetched",
        ] {
            status.remove(key);
        }
        match command {
            "query" => drop(status.remove("samples")),
            // How many persons the store has.
            "gwas" | "gene-test" => {
                status.remove("subjects");
                status.remove("matched_subjects");
            }
            _ => {}
        }
    }
    (status, fs::read_to_string(&out).unwrap())
}

/// The expression, the names of the persons and a saved group give the same result.
///
/// Where a command only looks at the chosen persons, it is that of a store without the others. The other
/// commands use frequencies of the whole store; there the lines are those of the whole result.
#[test]
fn an_expression_chooses_the_same_persons_everywhere() {
    let everybody: Vec<String> = people().into_iter().map(|(name, _)| name).collect();
    let store = store_of(&everybody);
    let all = (&store, everybody.as_slice());
    let chosen = chosen();
    let few = store_of(&chosen);
    let names = everybody[..36].join(",");
    let run = |args: &[&str]| store.run("samples", args);
    run(&["--add-tag", "ukb", "--samples", &names]);
    run(&["--add-tag", "withdrawn", "--samples", "D3,M3,C3"]);
    run(&["--save-group", "usable=ukb and not withdrawn"]);
    let list = chosen.join(",");
    let file = format!("@{}", store.write("list.txt", &chosen.join("\n")));
    let genes = ["--phenotypes", "TRAITS", "--max-af", "0.3"];
    let pairs = ["--where", "impact >= HIGH", "--pedigree", "PED"];
    for (command, args) in [
        ("query", &["--mode", "summary"][..]),
        ("query", &["--where", "gene == G3"]),
        ("gwas", &["--phenotypes", "TRAITS"]),
        ("gene-test", &genes),
        ("relatedness", &["--min-kinship", "0.1"]),
        ("compound-het", &pairs),
        ("heteroplasmy", &["--pedigree", "PED"]),
        ("pca", &["--components", "3"]),
        ("ld", &[]),
        ("sex-check", &[]),
        ("de-novo", &["--pedigree", "PED"]),
        ("upd", &["--pedigree", "PED"]),
        ("roh", &["--min-length", "3000000"]),
        ("prs", &["--weights", "WEIGHTS"]),
    ] {
        let run = |samples: &str| result(all, command, &[args, &["--samples", samples]].concat());
        let found = run("ukb and not withdrawn");
        assert!(found.1.lines().count() > 1, "{command}: {found:?}");
        for samples in ["usable", &list, &file, "(usable)"] {
            assert_eq!(run(samples), found, "{command} {samples}");
        }
        let (_, whole) = result(all, command, args);
        assert_ne!(whole, found.1, "{command}");
        let expected: Vec<String> = if ["de-novo", "upd", "roh", "prs"].contains(&command) {
            let mut lines = whole.lines();
            let header = lines.next().unwrap().to_owned();
            let is_chosen = |line: &&str| line.split('\t').any(|cell| names_one(cell, &chosen));
            let lines = lines.filter(is_chosen).map(str::to_owned);
            std::iter::once(header).chain(lines).collect()
        } else {
            // The frequencies for --max-af are those of the store, so there only the traits differ.
            let is_same_store = command == "gene-test";
            let other = if is_same_store { &store } else { &few };
            let (_, table) = result((other, &chosen), command, args);
            table.lines().map(str::to_owned).collect()
        };
        // An allele that only others have is still in the store, but cannot be tested.
        let is_tested = |line: &&str| command != "gwas" || !line.contains("\tNA\tNA\t");
        let found: Vec<&str> = found.1.lines().filter(is_tested).collect();
        let expected: Vec<&str> = expected.iter().map(String::as_str).collect();
        let expected: Vec<&str> = expected.into_iter().filter(is_tested).collect();
        assert_eq!(found, expected, "{command}");

        let nobody = [args, &["--samples", "ukb and sex == 3", "--out", "NONE"]].concat();
        let nobody = nobody.into_iter().map(|arg| match arg {
            "PED" | "TRAITS" | "WEIGHTS" | "NONE" => store.path(arg),
            arg => arg.to_owned(),
        });
        let nobody: Vec<String> = nobody.collect();
        let nobody: Vec<&str> = nobody.iter().map(String::as_str).collect();
        let error = store.fail(command, &nobody);
        assert!(error.contains("holds for nobody"), "{command}: {error}");
    }
}

fn names_one(cell: &str, chosen: &[String]) -> bool {
    chosen.iter().any(|name| name == cell)
}

/// `--keep` and `--samples` both have to choose a person.
#[test]
fn keep_and_samples_work_together() {
    let everybody: Vec<String> = people().into_iter().map(|(name, _)| name).collect();
    let store = store_of(&everybody);
    store.run(
        "samples",
        &["--add-tag", "ukb", "--samples", &everybody[..36].join(",")],
    );
    let parents = everybody.iter().filter(|name| !name.starts_with('C'));
    let parents = store.write(
        "parents.txt",
        &parents.cloned().collect::<Vec<_>>().join("\n"),
    );
    let both = ["--keep", parents.as_str(), "--samples", "ukb"];
    let args = [&both[..], &["--phenotypes", "TRAITS"]].concat();
    store.write("TRAITS", "");
    let (gwas, _) = result((&store, &everybody), "gwas", &args);
    assert_eq!(gwas["people"]["tested"], 24, "{gwas}");
    let (ld, _) = result((&store, &everybody), "ld", &both);
    assert_eq!(ld["samples"], 24, "{ld}");
    // The components are those of the 24 parents, among whom their 12 children are placed.
    let (pca, table) = result(
        (&store, &everybody),
        "pca",
        &[&both[..], &["--components", "2"]].concat(),
    );
    assert_eq!(pca["samples"], 24, "{pca}");
    assert_eq!(pca["projected"]["samples"], 12, "{pca}");
    assert_eq!(table.lines().count(), 1 + 36);
    // The usual words for the sexes mean the same as the codes.
    for (words, codes) in [
        ("sex == F", "sex == 2"),
        ("sex != male", "sex != 1"),
        ("sex in (m, Female) and ukb", "sex in (1, 2) and ukb"),
    ] {
        let [words, codes] = [words, codes].map(|samples| {
            let args = ["--phenotypes", "TRAITS", "--samples", samples];
            result((&store, &everybody), "gwas", &args).0["people"]["tested"].clone()
        });
        assert_ne!(codes, 0);
        assert_eq!(words, codes);
    }
}

/// Contig, position, `REF`, `ALT`, the base with the weight, the other base of its row, and genotypes
/// of three women and three men.
type Scored = (
    &'static str,
    u32,
    &'static str,
    &'static str,
    [&'static str; 2],
    &'static str,
);

/// Weights of `REF` count its copies: on chrX and chrY, at positions with several alleles, and for people
/// without a genotype.
#[test]
fn prs_scores_the_reference_allele() {
    let sites: [Scored; 7] = [
        ("chr1", 100, "A", "G", ["A", "G"], "0/0 0/1 1/1 ./. 0/1 0/0"),
        (
            "chr1",
            200,
            "C",
            "T,G",
            ["C", "G"],
            "0/2 1/2 0/0 ./. 2/2 0/1",
        ),
        // A base under a deletion is no copy either.
        (
            "chr1",
            300,
            "G",
            "A,*",
            ["G", "A"],
            "0/2 2/2 1/2 0/0 ./. 0/1",
        ),
        // Behind the base of an indel is the reference base.
        (
            "chr1",
            400,
            "GC",
            "G,AC",
            ["G", "A"],
            "0/1 1/1 0/2 1/2 ./. 0/0",
        ),
        // Nobody has the other allele.
        ("chr1", 500, "T", "C", ["T", "C"], "0/0 0/0 0/0 ./. 0/0 0/0"),
        (
            "chrX",
            50_000_000,
            "G",
            "A",
            ["G", "A"],
            "0/0 ./. 0/1 1 . 0",
        ),
        ("chrY", 15_000_000, "C", "T", ["C", "T"], ". . . 0 . 1"),
    ];
    let store = Store::init(&["--plaintext"]);
    let names = ["W1", "W2", "W3", "M1", "M2", "M3"];
    let mut vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##contig=<ID=chrX,length=156040895>\n##contig=<ID=chrY,length=57227415>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
        .to_owned();
    vcf += &names.join("\t");
    let mut weights = "TRAIT\tCHROM\tPOS\tREF\tALT\tWEIGHT\n".to_owned();
    let mut expected = [[0.0; 6]; 2];
    for (nth, (contig, pos, reference, alts, [scored, other], calls)) in (0_u32..).zip(sites) {
        let _ = write!(
            vcf,
            "\n{contig}\t{pos}\t.\t{reference}\t{alts}\t.\tPASS\t.\tGT"
        );
        let _ = write!(vcf, "\t{}", calls.replace(' ', "\t"));
        // Different powers show which site is wrong.
        let weight = 10_f64.powi(-i32::try_from(nth).unwrap());
        let _ = writeln!(weights, "T\t{contig}\t{pos}\t{other}\t{scored}\t{weight}");
        let calls: Vec<Vec<&str>> = calls.split(' ').map(|c| c.split('/').collect()).collect();
        // The indel `1` keeps the base.
        let is_copy = |allele: &&&str| **allele == "0" || pos == 400 && **allele == "1";
        let count = |n: usize| f64::from(u32::try_from(n).unwrap());
        let all = || calls.iter().flatten();
        let called = all().filter(|allele| **allele != ".").count();
        let mean = count(all().filter(is_copy).count()) / count(called);
        for (person, call) in calls.iter().enumerate() {
            let is_absent = contig == "chrY" && person < 3;
            let missing = if is_absent {
                0.0
            } else {
                count(call.len()) * mean
            };
            let copies = count(call.iter().filter(is_copy).count());
            let is_missing = call[0] == ".";
            expected[0][person] += weight * if is_missing { missing } else { copies };
            expected[1][person] += weight * copies;
        }
    }
    let vcf = store.write("in.vcf", &(vcf + "\n"));
    let sex = store.write("sex.tsv", &sexes("W1:F W2:F W3:F M1:M M2:M M3:M"));
    store.run("ingest", &["--input", &vcf, "--samples", &sex]);
    let weights = store.write("weights.tsv", &weights);
    for (args, expected) in [
        (&[][..], expected[0]),
        (&["--no-mean-imputation"], expected[1]),
    ] {
        let status = store.run("prs", &[&["--weights", &weights], args].concat());
        assert_eq!(status["reference_weight_rows"], 7, "{status}");
        assert_eq!(status["unknown_weight_rows"], 0);
        assert_eq!(status["matched_alleles_per_trait"][0], 7);
        assert_eq!(status["missing_genotypes"], 8);
        for (row, expected) in status["scores"].as_array().unwrap().iter().zip(expected) {
            let sum = row["scores"][0].as_f64().unwrap();
            assert!((sum - expected).abs() < 1e-12, "{args:?} {row} {expected}");
        }
    }
}

#[test]
fn prs_warns_of_weights_without_an_allele() {
    let store = Store::init(&["--plaintext"]);
    let input = common::one_site_vcf("S1", 100) + "chr1\t300\t.\tAT\tA\t.\tPASS\t.\tGT\t0/1\n";
    let input = store.write("in.vcf", &input);
    store.run("ingest", &["--input", &input]);
    let header = "TRAIT\tCHROM\tPOS\tREF\tALT\tWEIGHT\n";
    for (rows, unknown, swapped) in [
        ("T\tchr1\t100\tA\tG\t1\nT\tchr1\t100\tG\tA\t1\n", 0, 0),
        // The second may be the deletion of the store, or an insertion that it does not have.
        ("T\tchr1\t200\tG\tA\t1\nT\tchr1\t300\tA\tAT\t1\n", 2, 1),
    ] {
        let weights = store.write("weights.tsv", &format!("{header}{rows}"));
        let out = store.output("prs", &["--weights", &weights]);
        assert!(out.status.success());
        let status: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(status["unknown_weight_rows"], unknown);
        assert_eq!(status["swapped_weight_rows"], swapped);
        // One copy of each base, or nothing.
        assert_eq!(status["scores"][0]["scores"][0], f64::from(2 - unknown));
        let warning = String::from_utf8(out.stderr).unwrap();
        let expected = format!("{unknown} weights are not part of the scores");
        assert_eq!(warning.contains(&expected), unknown > 0, "{warning}");
    }
}
