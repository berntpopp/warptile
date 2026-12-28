//! End-to-end tests of `warptile pca`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod structured;

use std::fmt::Write as _;

use serde_json::Value;
use structured::{PEOPLE, SITES, Store, components, name, position};

#[test]
fn components_satisfy_their_definition() {
    let store = Store::new();
    let args = ["--components", "3", "--tolerance", "1e-6"];
    let pruning = ["--indep-pairwise", "100kb", "1", "0.2"];
    let (status, text) = store.table("pca", &[&args[..], &pruning].concat());
    let found = components(&text);
    let kept = store.pruned(["100kb", "1", "0.2"]);
    assert_eq!(status["alleles"], kept.len());
    // The matrix by its definition, one site after the other.
    let mut matrix = vec![vec![0.0; PEOPLE]; PEOPLE];
    let count = |n: usize| f64::from(u32::try_from(n).unwrap());
    for &site in &kept {
        let site = &store.dosages[site];
        let called: Vec<f64> = site.iter().flatten().map(|d| f64::from(*d)).collect();
        let p = called.iter().sum::<f64>() / (2.0 * count(called.len()));
        let scaled = |d: &Option<u32>| {
            d.map_or(0.0, |d| {
                (f64::from(d) - 2.0 * p) / (2.0 * p * (1.0 - p)).sqrt()
            })
        };
        let scaled: Vec<f64> = site.iter().map(scaled).collect();
        for (row, a) in matrix.iter_mut().zip(&scaled) {
            for (to, b) in row.iter_mut().zip(&scaled) {
                *to += a * b / count(kept.len());
            }
        }
    }
    let trace: f64 = (0..PEOPLE).map(|i| matrix[i][i]).sum();
    assert!((status["sum_of_all_eigenvalues"].as_f64().unwrap() - trace).abs() < 1e-9 * trace);
    for component in 0..3 {
        let value = status["eigenvalues"][component].as_f64().unwrap();
        let vector: Vec<f64> = found.iter().map(|row| row[component]).collect();
        let length: f64 = vector.iter().map(|x| x * x).sum();
        assert!((length - 1.0).abs() < 1e-6);
        let mut error = 0.0;
        for (row, own) in matrix.iter().zip(&vector) {
            let product: f64 = row.iter().zip(&vector).map(|(a, b)| a * b).sum();
            error += (product - value * own).powi(2);
        }
        assert!(error.sqrt() < 3e-6 * value, "{component}: {}", error.sqrt());
        // Nothing is left out: with the parts found so far taken away, the largest value of the rest is
        // below the next one.
        for (i, row) in matrix.iter_mut().enumerate() {
            for (j, x) in row.iter_mut().enumerate() {
                *x -= value * vector[i] * vector[j];
            }
        }
        let mut other: Vec<f64> = (0..PEOPLE).map(|i| count(i * i % 17) - 8.0).collect();
        let mut largest = 0.0;
        for _ in 0..300 {
            let next: Vec<f64> = matrix
                .iter()
                .map(|row| row.iter().zip(&other).map(|(a, b)| a * b).sum())
                .collect();
            largest = next.iter().map(|x: &f64| x * x).sum::<f64>().sqrt();
            other = next.iter().map(|x| x / largest).collect();
        }
        assert!(
            largest <= value * (1.0 + 1e-6),
            "{component}: {largest} {value}"
        );
    }
}

#[test]
fn neither_threads_nor_kept_genotypes_change_the_result() {
    let store = Store::new();
    let mut texts = Vec::new();
    let none = ["--keep-genotypes", "0"];
    for (threads, kept) in [
        ("1", &none[..]),
        ("4", &none),
        ("2", &["--keep-genotypes", "1"]),
        // By default, and more than there is memory for.
        ("2", &[]),
        ("2", &["--keep-genotypes", "4000000000"]),
    ] {
        let out = store.path("t.tsv").display().to_string();
        let args = [&["--components", "4", "--out", &out], kept].concat();
        assert!(store.output("pca", &args, threads).status.success());
        texts.push(std::fs::read_to_string(out).unwrap());
    }
    assert!(texts.iter().all(|text| *text == texts[0]));
}

#[test]
fn components_are_covariates_of_gwas() {
    let store = Store::new();
    store.run(
        "pca",
        &[
            "--components",
            "2",
            "--out",
            &store.path("pcs.tsv").display().to_string(),
        ],
    );
    let traits = (0..PEOPLE).map(|p| format!("{}\t{}\n", name(p), p * p % 23));
    let traits = store.write(
        "t.tsv",
        &format!("sample\tlevel\n{}", traits.collect::<String>()),
    );
    let pcs = store.path("pcs.tsv").display().to_string();
    let (status, _) = store.table("gwas", &["--phenotypes", &traits, "--covariates", &pcs]);
    assert_eq!(status["covariates"], serde_json::json!(["PC1", "PC2"]));
}

#[test]
fn a_left_out_person_gets_the_values_as_one_of_the_others() {
    let store = Store::new();
    let alleles = store.path("alleles.tsv").display().to_string();
    store.run(
        "ld",
        &["--indep-pairwise", "100kb", "1", "0.5", "--out", &alleles],
    );
    let args = ["--components", "2", "--alleles", &alleles];
    let (_, all) = store.table("pca", &args);
    let all = components(&all);
    let mut errors = [[0.0; 2]; 2];
    let people = [5, 25, 50, 70, 90, 110];
    for person in people {
        let kept: String = (0..PEOPLE)
            .filter(|p| *p != person)
            .fold(String::new(), |text, p| text + &name(p) + "\n");
        let kept = store.write("keep.txt", &kept);
        for (more, errors) in [&["--uncorrected"][..], &[]].iter().zip(&mut errors) {
            let (status, text) =
                store.table("pca", &[&args[..], &["--keep", &kept], more].concat());
            assert_eq!(status["projected"]["samples"], 1);
            let found = components(&text);
            // With one person more, components with similar eigenvalues turn a little together.
            for (column, error) in errors.iter_mut().enumerate() {
                let turned = |own: usize| -> f64 {
                    let others = (0..PEOPLE).filter(|p| *p != person);
                    others.map(|p| all[p][own] * found[p][column]).sum()
                };
                let expected = all[person][0] * turned(0) + all[person][1] * turned(1);
                *error += (found[person][column] - expected).abs();
            }
        }
    }
    // The correction neglects `1 / PEOPLE`, and missing genotypes pull the others towards 0 by 1 %.
    let [plain, corrected] = errors;
    for (column, (plain, corrected)) in plain.into_iter().zip(corrected).enumerate() {
        let size: f64 = people.iter().map(|p| all[*p][column].abs()).sum();
        let (plain, corrected) = (plain / size, corrected / size);
        assert!(
            plain > 0.08 && corrected < 0.05,
            "{column}: {plain} {corrected}"
        );
    }
}

/// Lines of a file of loadings: site, frequency and values.
fn loadings(text: &str) -> Vec<(usize, f64, Vec<f64>)> {
    let lines = text.lines().filter(|line| line.starts_with("chr"));
    let line = |line: &str| {
        let columns: Vec<&str> = line.split('\t').collect();
        assert_eq!(columns[2..5], ["A", "G", "G"]);
        let first = if columns[0] == "chr1" { 0 } else { SITES / 2 };
        let site = first + (columns[1].parse::<usize>().unwrap() - 1_000) / 9_000;
        let mut numbers = columns[5..].iter().map(|x| x.parse().unwrap());
        (site, numbers.next().unwrap(), numbers.collect())
    };
    lines.map(line).collect()
}

/// The projection without and with the correction, and the expected error of both, by the definition in
/// `docs/spec/`.
fn projected(
    loadings: &[(usize, f64, Vec<f64>)],
    eigenvalues: &[f64],
    dosage: impl Fn(usize) -> Option<u32>,
) -> [(Vec<f64>, Vec<f64>); 2] {
    let count = |n: usize| f64::from(u32::try_from(n).unwrap());
    let called: Vec<(f64, &Vec<f64>)> = loadings
        .iter()
        .filter_map(|(site, p, w)| {
            let copies = f64::from(dosage(*site)?);
            Some(((copies - 2.0 * p) / (2.0 * p * (1.0 - p)).sqrt(), w))
        })
        .collect();
    let along: Vec<f64> = (0..eigenvalues.len())
        .map(|k| {
            let product: f64 = called.iter().map(|(x, w)| x * w[k]).sum();
            product / called.iter().map(|(_, w)| w[k] * w[k]).sum::<f64>()
        })
        .collect();
    let all = count(loadings.len());
    let square: f64 = called.iter().map(|(x, _)| x * x).sum();
    let explained: f64 = along.iter().map(|b| b * b).sum();
    let left = square / count(called.len()) - explained / all;
    let plain = along.iter().zip(eigenvalues);
    let plain: Vec<f64> = plain.map(|(b, v)| b / (all * v).sqrt()).collect();
    let corrected = plain.iter().zip(eigenvalues);
    let corrected = corrected.map(|(t, v)| t / (1.0 - left / v)).collect();
    let more = left * count(PEOPLE) * (1.0 / count(called.len()) - 1.0 / all);
    let errors: Vec<f64> = eigenvalues.iter().map(|v| (more / v).sqrt()).collect();
    let larger = errors.iter().zip(eigenvalues);
    let larger = larger.map(|(error, v)| error / (1.0 - left / v)).collect();
    [(plain, errors), (corrected, larger)]
}

#[test]
#[allow(clippy::too_many_lines)]
fn loadings_fit_stores_with_other_sites() {
    let store = Store::new();
    let file = store.path("loadings.tsv").display().to_string();
    let (status, _) = store.table("pca", &["--components", "2", "--loadings", &file]);
    let eigenvalues: Vec<f64> = serde_json::from_value(status["eigenvalues"].clone()).unwrap();
    let text = std::fs::read_to_string(&file).unwrap();
    let loadings = loadings(&text);
    assert_eq!(status["alleles"], loadings.len());

    let check = |other: &Store, person: &str, dosage: &dyn Fn(usize) -> Option<u32>| {
        let expected = projected(&loadings, &eigenvalues, dosage);
        let mut last = Value::Null;
        for (more, (expected, errors)) in [&["--uncorrected"][..], &[]].iter().zip(expected) {
            let (status, text) = other.table("pca", &[&["--project", &file][..], more].concat());
            let line = text.lines().find(|line| line.starts_with(person)).unwrap();
            for (found, expected) in line.split('\t').skip(1).zip(expected) {
                let found: f64 = found.parse().unwrap();
                assert!(
                    (found - expected).abs() < 1e-6,
                    "{person}: {found} {expected}"
                );
            }
            last = status["projected"].clone();
            if last["samples"] == 1 {
                let found = last["expected_error"].clone();
                let found: Vec<f64> = serde_json::from_value(found).unwrap();
                for (found, expected) in found.iter().zip(errors) {
                    assert!((found - expected).abs() < 1e-6 && expected > 0.0);
                }
            }
        }
        last
    };

    // Two people. The other store lacks some sites, and has `A` and `G` the other way round at others.
    let header = "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=100000000>\n\
                  ##contig=<ID=chr2,length=100000000>\n\
                  ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
                  ##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">\n\
                  ##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n\
                  ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    let contig = |site: usize| if site < SITES / 2 { "chr1" } else { "chr2" };
    let mut vcf = format!("{header}P005\tP090");
    let (mut present, mut swapped) = (0, 0);
    for (site, dosages) in store.dosages.iter().enumerate() {
        if site % 5 == 2 {
            continue;
        }
        let is_swapped = site % 5 == 3;
        let is_used = loadings.iter().any(|(used, ..)| *used == site);
        let copies = [5, 90].map(|person| dosages[person]);
        let copies = copies.map(|d| d.map(|d| if is_swapped { 2 - d } else { d }));
        let genotypes = copies.map(|d| match d {
            None => "./.",
            Some(0) => "0/0",
            Some(1) => "0/1",
            Some(_) => "1/1",
        });
        present += u32::from(is_used);
        swapped += u32::from(is_used && is_swapped);
        let alleles = if is_swapped { ".\tG\tA" } else { ".\tA\tG" };
        let [a, b] = genotypes;
        let (contig, pos) = (contig(site), position(site));
        write!(
            vcf,
            "\n{contig}\t{pos}\t{alleles}\t.\tPASS\t.\tGT\t{a}\t{b}"
        )
        .unwrap();
    }
    vcf.push('\n');
    let other = Store::other(&vcf);
    let known = |person: usize| {
        let dosages = &store.dosages;
        move |site: usize| dosages[site][person].filter(|_| site % 5 != 2)
    };
    check(&other, "P005", &known(5));
    let status = check(&other, "P090", &known(90));
    assert_eq!(status["alleles"], loadings.len());
    assert_eq!(status["alleles_listed"], present);
    assert_eq!(status["alleles_swapped"], swapped);

    // A person with blocks of hom-ref genotypes on chr1 only, and nothing on chr2.
    let mut vcf = format!("{header}P050");
    let variants = (0..SITES / 2).filter(|s| store.dosages[*s][50].is_some_and(|d| d > 0));
    let mut next = 1;
    for site in variants {
        let pos = position(site);
        let genotype = ["0/1", "1/1"][store.dosages[site][50].unwrap() as usize - 1];
        let end = pos - 1;
        write!(
            vcf,
            "\nchr1\t{next}\t.\tA\t<NON_REF>\t.\tPASS\tEND={end}\tGT:GQ:DP\t0/0:60:30"
        )
        .unwrap();
        write!(
            vcf,
            "\nchr1\t{pos}\t.\tA\tG,<NON_REF>\t.\tPASS\t.\tGT:GQ:DP\t{genotype}:60:30"
        )
        .unwrap();
        next = pos + 1;
    }
    vcf.push('\n');
    let last = next - 1;
    let other = Store::other(&vcf);
    let status = check(&other, "P050", &|site| {
        let is_covered = site < SITES / 2 && position(site) <= last;
        is_covered.then(|| store.dosages[site][50].unwrap_or(0))
    });
    let listed = status["alleles_listed"].as_u64().unwrap();
    let with_genotypes = status["alleles_with_genotypes"].as_u64().unwrap();
    assert!(listed < with_genotypes && with_genotypes < status["alleles"].as_u64().unwrap());

    // Files that do not fit are refused, and a store with genotypes at a few alleles only.
    let few = Store::other(&format!(
        "{header}P050\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n"
    ));
    let out = few.path("x.tsv").display().to_string();
    let output = few.output("pca", &["--project", &file, "--out", &out], "1");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success() && stderr.contains("alleles of the loadings"));
    for (from, to) in [
        ("##warptile-pca-loadings=1", "##warptile-pca-loadings=2"),
        ("##coordinates=", "##coordinates=other"),
        ("##alleles=", "##alleles=1"),
    ] {
        let wrong = other.write("wrong.tsv", &text.replace(from, to));
        let out = other.path("x.tsv").display().to_string();
        let output = other.output("pca", &["--project", &wrong, "--out", &out], "1");
        assert!(!output.status.success(), "{to}");
    }
}
