//! `ingest --reference` stores the indels of different callers as the same alleles. Expected values
//! are read off the input by hand.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::Store;

/// Positions 1 to 40 of `chr1`; `CA` repeats from 3 to 8, and `A` from 26 to 35.
const GENOME: &str = "GGCACACATTTTTTTGCACGTACGTAAAAAAAAAACCGTT";
const HEADER: &str = "##fileformat=VCFv4.2\n\
    ##contig=<ID=chr1,length=40>\n\
    ##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";

fn genome(store: &Store) -> String {
    let path = store.write("g.fa", &format!(">chr1\n{GENOME}\n"));
    store.write("g.fa.fai", "chr1\t40\t6\t40\t41\n");
    path
}

fn vcf(store: &Store, name: &str, samples: &str, lines: &[&str]) -> String {
    let mut text = format!("{HEADER}\t{}\n", samples.replace(' ', "\t"));
    for line in lines {
        text += &line.replace(' ', "\t");
        text.push('\n');
    }
    store.write(name, &text)
}

/// `POS REF ALT AC AN` of every allele.
fn summary(store: &Store) -> Vec<String> {
    let out = store.path("summary.tsv");
    store.run("query", &["--mode", "summary", "--out", &out]);
    let text = fs::read_to_string(out).unwrap();
    let rows = text.lines().skip(1).map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        f[1..6].join(" ")
    });
    rows.collect()
}

/// The sites and genotypes of a cohort export.
fn exported(store: &Store) -> Vec<String> {
    let out = store.path("out.vcf");
    store.run("export", &["--format", "vcf", "--output", &out]);
    let text = fs::read_to_string(out).unwrap();
    let rows = text.lines().filter(|l| !l.starts_with('#')).map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        let gts = f[9..].iter().map(|s| s.split(':').next().unwrap());
        [f[1], f[3], f[4]]
            .into_iter()
            .chain(gts)
            .collect::<Vec<_>>()
            .join(" ")
    });
    rows.collect()
}

const PROFILES: [&[&str]; 4] = [
    &["--profile", "clinical-dual"],
    &["--profile", "clinical-dual", "--bulk-load"],
    &["--profile", "locus-gt"],
    &["--profile", "locus-gt", "--bulk-load"],
];

#[test]
fn spellings_of_an_indel_become_one_allele() {
    for options in PROFILES {
        let store = Store::init(&["--plaintext"]);
        let reference = genome(&store);
        // The same deletion of `CA`, then an SNV left of the deletion's old place.
        let a = vcf(&store, "a.vcf", "A", &["chr1 2 . GCA G . . . GT 0/1"]);
        let b = [
            "chr1 5 . C T . . . GT 0/1",
            "chr1 6 . ACA A . . END=8 GT 1/1",
            "chr1 34 . A AA . . . GT 0/1",
        ];
        let b = vcf(&store, "b.vcf", "B", &b);
        for (input, id) in [(&a, "1"), (&b, "2")] {
            let args = [
                "--input",
                input,
                "--subject-id",
                id,
                "--reference",
                &reference,
            ];
            let report = store.run("ingest", &[&args[..], options].concat());
            let moved = if id == "1" { 0 } else { 2 };
            assert_eq!(report["left_aligned_records"], moved, "{report}");
            assert_eq!(report["records_not_left_aligned"], 0);
        }
        let alleles = summary(&store);
        assert!(alleles.contains(&"2 GCA G 3 4".to_owned()), "{alleles:?}");
        assert!(
            alleles.iter().any(|a| a.starts_with("25 T TA 1 ")),
            "{alleles:?}"
        );
        assert_eq!(alleles.len(), 3, "{alleles:?}");
    }
}

#[test]
fn alleles_of_one_line_keep_their_genotypes() {
    for options in PROFILES {
        let store = Store::init(&["--plaintext"]);
        let reference = genome(&store);
        let line = "chr1 6 . ACAT AT,ACAG . . . GT 1/2 0/2 0/0 ./.";
        let input = vcf(&store, "a.vcf", "A B C D", &[line]);
        let args = ["--input", &input, "--reference", &reference];
        store.run("ingest", &[&args[..], options].concat());
        assert_eq!(summary(&store), ["2 GCA G 1 6", "9 T G 2 6"]);
    }
}

/// Two lines of a file can describe the same allele: it is counted once, with a warning if they
/// disagree, as without alignment.
#[test]
fn lines_that_become_one_allele_count_once() {
    for options in PROFILES {
        let store = Store::init(&["--plaintext"]);
        let reference = genome(&store);
        let lines = [
            "chr1 2 . GCA G . . . GT 0/1 0/1 0/0",
            "chr1 6 . ACA A . . . GT 0/1 0/0 0/0",
        ];
        let input = vcf(&store, "a.vcf", "A B C", &lines);
        let args = ["--input", &input, "--reference", &reference];
        let report = store.run("ingest", &[&args[..], options].concat());
        assert_eq!(report["conflicting_duplicate_calls"], 1, "{report}");
        assert_eq!(summary(&store), ["2 GCA G 2 6"]);
        assert_eq!(exported(&store), ["2 GCA G 0/1 0/1 0/0"]);
    }
}

#[test]
fn unusable_input_is_named() {
    let store = Store::init(&["--plaintext"]);
    let reference = genome(&store);
    let fails = |line: &str, reference: &str, text: &str| {
        let input = vcf(&store, "bad.vcf", "A", &["chr1 1 . G T . . . GT 0/1", line]);
        let error = store.fail("ingest", &["--input", &input, "--reference", reference]);
        assert!(error.contains(text), "{error}");
    };
    let line = "chr1 6 . ACA A . . . GT 0/1";
    fails(
        "chr1 6 . TCA T . . . GT 0/1",
        &reference,
        "VCF line 7: REF 'TCA' differs",
    );
    fails(
        "chr2 6 . A T . . . GT 0/1",
        &reference,
        "contig 'chr2' is not in",
    );
    fails(line, &store.path("none.fa"), "none.fa");
    fs::remove_file(store.path("g.fa.fai")).unwrap();
    fails(line, &reference, "samtools faidx");
}

#[test]
fn other_alleles_of_a_line_keep_it_in_place() {
    let store = Store::init(&["--plaintext"]);
    let reference = genome(&store);
    let input = vcf(&store, "a.vcf", "A", &["chr1 6 . ACA A,* . . . GT 1/2"]);
    let report = store.run("ingest", &["--input", &input, "--reference", &reference]);
    assert_eq!(report["records_not_left_aligned"], 1, "{report}");
    assert!(summary(&store).iter().any(|a| a.starts_with("6 ACA A 1 ")));
}

/// Without alignment the same file has other alleles, so it is not the import that is there already.
#[test]
fn a_file_is_stored_again_when_it_is_aligned() {
    let store = Store::init(&["--plaintext"]);
    let reference = genome(&store);
    let input = vcf(&store, "a.vcf", "A", &["chr1 6 . ACA A . . . GT 0/1"]);
    store.run("ingest", &["--input", &input]);
    assert_eq!(summary(&store), ["6 ACA A 1 2"]);
    let aligned = [
        "--input",
        &input,
        "--make-current",
        "--reference",
        &reference,
    ];
    store.run("ingest", &aligned);
    assert_eq!(summary(&store), ["2 GCA G 1 2"]);
    let versions = |store: &Store| {
        let text = store.run("callsets", &["--all", "--json"]).to_string();
        text.matches("callset_id").count()
    };
    let before = versions(&store);
    store.run("ingest", &aligned);
    assert_eq!(versions(&store), before, "the same import is not repeated");
}

#[test]
fn a_replacement_can_be_aligned_too() {
    let store = Store::init(&["--plaintext"]);
    let reference = genome(&store);
    let input = vcf(&store, "a.vcf", "A", &["chr1 6 . ACA A . . . GT 0/1"]);
    store.run("ingest", &["--input", &input]);
    let ids = ["--old-callset-id", "1", "--new-callset-id", "2"];
    let args = ["--input", &input, "--reference", &reference];
    let report = store.run("replace", &[&ids[..], &args].concat());
    assert_eq!(report["left_aligned_records"], 1, "{report}");
    assert_eq!(summary(&store), ["2 GCA G 1 2"]);
}

/// A failed import leaves nothing behind that would refuse the right reference.
#[test]
fn a_wrong_reference_does_not_lock_out_the_right_one() {
    for files in [1, 2] {
        let store = Store::init(&["--plaintext"]);
        let wrong = store.write("w.fa", &format!(">chr1\n{}\n", GENOME.replace('G', "N")));
        store.write("w.fa.fai", "chr1\t40\t6\t40\t41\n");
        let right = genome(&store);
        let a = vcf(&store, "a.vcf", "A", &["chr1 2 . G T . . . GT 0/1"]);
        let b = vcf(&store, "b.vcf", "B", &["chr1 2 . G T . . . GT 0/1"]);
        let inputs = ["--input", &a, "--input", &b];
        let args = |reference| [&inputs[..2 * files], &["--reference", reference]].concat();
        let error = store.fail("ingest", &args(&wrong));
        assert!(
            error.contains("differs from the reference genome"),
            "{error}"
        );
        store.run("ingest", &args(&right));
        assert_eq!(summary(&store).len(), 1);
        // From now on the store knows its reference.
        let error = store.fail("ingest", &args(&wrong));
        assert!(error.contains("disagrees with store seqcol"), "{error}");
    }
}

/// Options of other formats are refused, also with several files, and nothing is imported.
#[test]
fn options_of_other_formats_are_refused() {
    let store = Store::init(&["--plaintext"]);
    let a = vcf(&store, "a.vcf", "A", &["chr1 2 . G T . . . GT 0/1"]);
    let b = vcf(&store, "b.vcf", "B", &["chr1 2 . G T . . . GT 0/1"]);
    let inputs = ["--input", &a, "--input", &b];
    for option in [
        "--sample-file",
        "--rgfa",
        "--reference-sample",
        "--fasta",
        "--ref-fasta",
        "--haplotype",
        "--flagger-bed",
    ] {
        for files in [1, 2] {
            let args = [&inputs[..2 * files], &[option, "missing"]].concat();
            let error = store.fail("ingest", &args);
            assert!(error.contains(&format!("{option} applies to")), "{error}");
        }
    }
}
