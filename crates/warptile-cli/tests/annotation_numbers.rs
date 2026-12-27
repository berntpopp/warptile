//! End-to-end tests of the numeric fields of `warptile annotate --input --fields`, per gene.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::Store;

const COHORT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT\t0/1\t0/2
chr1\t200\t.\tCAG\tC,CAGAG\t.\tPASS\t.\tGT\t0/1\t0/2
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/1
chr1\t70000\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1
chr2\t50\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\t0/1
";

/// `G1` has 0.1 and 0.3, `G2` 0.9 and `G3` nothing at 300, where a motif has 0.95. `SCORE` is about
/// the allele.
const VEP: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Gene|REVEL|AF\">
##INFO=<ID=SCORE,Number=A,Type=Float,Description=\"Score\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tG\t.\t.\tSCORE=4;CSQ=G|missense_variant|MODERATE|G1|E1|0.7|0.01
chr1\t300\t.\tG\tA\t.\t.\tSCORE=5;CSQ=\
A|missense_variant|MODERATE|G1|E1|0.1|0.01,A|missense_variant|MODERATE|G1|E1|0.3|0.01,\
A|missense_variant|MODERATE|G2|E2|0.9|0.01,A|intron_variant|MODIFIER|G3|E3||0.01,\
A|TF_binding_site_variant|MODIFIER|||0.95|0.01
";

fn store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("cohort.vcf", COHORT);
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    store
}

/// `POS`, `ALT`, `GENE` and the columns from the first numeric one, of alleles with a gene.
fn rows(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("out.tsv");
    let fixed = ["--annotation", "default", "--out", &out];
    store.run("query", &[args, &fixed].concat());
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let at = |name: &str| header.iter().position(|h| *h == name).unwrap();
    let cells = |l: &Vec<&str>| {
        let first = [l[at("POS")], l[at("ALT")], l[at("GENE")]];
        [&first, &l[at("CONSEQUENCE") + 1..]].concat().join(" ")
    };
    let annotated = lines.filter(|l| l[at("GENE")] != "NA");
    annotated.map(|l| cells(&l)).collect()
}

const SUMMARY: [&str; 4] = ["--mode", "summary", "--contig", "chr1"];

fn layer(store: &Store) -> String {
    store.path("store/warptile_meta/annotations/default.wann")
}

#[test]
fn a_filter_and_the_table_use_the_number_of_each_gene() {
    let store = store();
    let vcf = store.write("vep.vcf", VEP);
    store.run("annotate", &["--input", &vcf, "--fields", "REVEL,AF,SCORE"]);
    let all = "300 A .,G1,G2,G3 0.95;0.3;0.9;NA 0.01 5";
    assert_eq!(rows(&store, &SUMMARY), ["100 G G1 0.7 0.01 4", all]);
    let of = |expression: &str| rows(&store, &["--where", expression]);
    assert_eq!(of("gene == G1 and REVEL >= 0.8").len(), 0);
    assert_eq!(of("gene == G3 and REVEL >= 0").len(), 0);
    assert_eq!(of("gene == G1 and REVEL < 0.5"), ["300 A G1 0.3 0.01 5"]);
    assert_eq!(of("gene == G3 and missing(REVEL)"), ["300 A G3 NA 0.01 5"]);
    assert_eq!(
        of("pos == 300 and REVEL >= 0.9"),
        ["300 A .,G2 0.95;0.9 0.01 5"]
    );
    assert_eq!(of("gene == G2 and SCORE == 5"), ["300 A G2 0.9 0.01 5"]);

    // S1 and S2 carry the allele at 300, and only S1 the one at 100.
    store.run("delete", &["--shred-subject", "1"]);
    assert_eq!(rows(&store, &SUMMARY), [all]);
}

#[test]
fn numbers_of_alleles_and_genes_from_several_files_are_joined() {
    let store = store();
    let genes = store.write(
        "genes.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tX\n\
         chr1\t300\tG\tA\tG2\tLOW\t2\nchr1\t300\tG\tA\tG1\tLOW\t7\nchr1\t300\tG\tA\tG2\tLOW\t3\n",
    );
    let alleles = store.write(
        "alleles.tsv",
        "CHROM\tPOS\tREF\tALT\tIMPACT\tX\nchr1\t300\tG\tA\tLOW\t5\n",
    );
    for files in [[&genes, &alleles], [&alleles, &genes]] {
        store.run(
            "annotate",
            &["--input", files[0], files[1], "--fields", "X"],
        );
        let found = rows(&store, &SUMMARY);
        assert_eq!(found.len(), 1);
        // The order of the genes follows the input, their numbers do not.
        let cells: Vec<&str> = found[0].split(' ').collect();
        let mut pairs: Vec<_> = cells[2].split(',').zip(cells[3].split(';')).collect();
        pairs.sort_unstable();
        assert_eq!(pairs, [(".", "5"), ("G1", "7"), ("G2", "5")]);
    }
}

/// `fixtures/wann/version1.wann` was written for the same alleles by a version that kept the largest
/// number of all genes.
#[test]
fn numbers_of_an_old_file_are_used_with_a_warning() {
    let store = store();
    let table = store.write("a.tsv", "CHROM\tPOS\tREF\tALT\nchr1\t300\tG\tA\n");
    store.run("annotate", &["--input", &table]);
    let known = store.run("inspect", &[]);
    assert_eq!(known["annotations"][0]["numbers_per_gene"], true);
    let old = include_bytes!("fixtures/wann/version1.wann");
    fs::write(layer(&store), old).unwrap();

    let known = store.run("inspect", &[]);
    assert_eq!(known["annotations"][0]["numbers_per_gene"], false);
    let args = [&SUMMARY[..], &["--annotation", "default"]].concat();
    let warnings = store.output("query", &args).stderr;
    let warnings = String::from_utf8(warnings).unwrap();
    assert!(warnings.contains("Import it again"), "{warnings}");
    assert_eq!(rows(&store, &SUMMARY), ["100 G G1 31", "300 A G1,G2 12.5"]);

    // What is left stays marked as old.
    store.run("delete", &["--shred-subject", "1"]);
    assert_eq!(rows(&store, &SUMMARY), ["300 A G1,G2 12.5"]);
    let known = store.run("inspect", &[]);
    assert_eq!(known["annotations"][0]["numbers_per_gene"], false);
    assert_eq!(fs::read(layer(&store)).unwrap()[..5], *b"WANL\x01");
}

/// Low values of `SIFT` and `LOEUF` stand for damage, high ones of `CADD_PHRED`.
const TRANSCRIPTS: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Gene|SIFT|CADD_PHRED|DISTANCE\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t100\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|G1|E1|tolerated(0.85)|12|,\
G|missense_variant|MODERATE|G1|E1|deleterious(0.01)|25|
chr1\t300\t.\tG\tA\t.\t.\tCSQ=\
A|missense_variant|MODERATE|G1|E1|0.85|12|-900,A|missense_variant|MODERATE|G1|E1|0.01|25|40,\
A|missense_variant|MODERATE|G2|E2|0.6|3|-7,A|intron_variant|MODIFIER|G3|E3|||
";

#[test]
fn the_most_damaging_transcript_counts() {
    let store = store();
    let vcf = store.write("vep.vcf", TRANSCRIPTS);
    let fields = "SIFT,CADD_PHRED,DISTANCE";
    store.run("annotate", &["--input", &vcf, "--fields", fields]);
    let lowest = [
        "100 G G1 0.01 25 NA",
        "300 A G1,G2,G3 0.01;0.6;NA 25;3;NA 40;-7;NA",
    ];
    assert_eq!(rows(&store, &SUMMARY), lowest);
    assert_eq!(fs::read(layer(&store)).unwrap()[..5], *b"WANL\x03");
    let of = |expression: &str| rows(&store, &["--where", expression]);
    assert_eq!(of("SIFT < 0.05").len(), 2);
    assert_eq!(of("gene == G2 and SIFT < 0.05").len(), 0);
    store.run("annotate", &["--refresh"]);
    assert_eq!(rows(&store, &SUMMARY), lowest);

    // The rule can be chosen, and importing again keeps it.
    let given = "SIFT:max,CADD_PHRED:min,DISTANCE:max";
    store.run("annotate", &["--input", &vcf, "--fields", given]);
    let chosen = [
        "100 G G1 0.85 12 NA",
        "300 A G1,G2,G3 0.85;0.6;NA 12;3;NA 40;-7;NA",
    ];
    assert_eq!(rows(&store, &SUMMARY), chosen);
    store.run("annotate", &["--refresh"]);
    assert_eq!(rows(&store, &SUMMARY), chosen);
    store.run("delete", &["--shred-subject", "1"]);
    assert_eq!(rows(&store, &SUMMARY), chosen[1..]);
}
