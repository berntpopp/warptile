//! `warptile annotate` for deletions, duplications and breakends without bases.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::Store;

const HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##ALT=<ID=DEL,Description=\"Deletion\">
##ALT=<ID=DUP,Description=\"Duplication\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description=\"Length\">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description=\"Type\">
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
";

const COHORT: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t1000\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=250000;SVLEN=-249000\tGT\t0/1\t0/0
chr1\t1000\t.\tA\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=5000;SVLEN=-4000\tGT\t0/0\t0/1
chr1\t2000\t.\tC\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=9000;SVLEN=7000\tGT\t0/0\t1/1
chr1\t3000\t.\tC\tC[chr1:9000[\t.\tPASS\tSVTYPE=BND\tGT\t0/1\t0/0
chr1\t4000\t.\tC\t<DEL>\t.\tPASS\tSVTYPE=DEL;END=4500\tGT\t0/1\t0/0
";

/// The long deletion takes two genes. The end of the one at 4000 is another than in the cohort.
const VEP: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t1000\t.\tA\t<DEL>\t.\t.\tEND=5000;CSQ=deletion|coding_sequence_variant|MODIFIER|G1|E1
chr1\t1000\t.\tA\t<DEL>\t.\t.\tSVLEN=-249000;SVTYPE=DEL;CSQ=\
deletion|transcript_ablation|HIGH|G1|E1,deletion|transcript_ablation|HIGH|G2|E2
chr1\t2000\t.\tC\t<DUP>\t.\t.\tEND=9000;CSQ=duplication|transcript_amplification|HIGH|G1|E1
chr1\t3000\t.\tC\tC[chr1:9000[\t.\t.\tSVTYPE=BND;CSQ=C[chr1:9000[|intron_variant|MODIFIER|G1|E1
chr1\t4000\t.\tC\t<DEL>\t.\t.\tEND=4600;CSQ=deletion|transcript_ablation|HIGH|G1|E1
";

/// `POS`, `ALT`, `GENE` and `IMPACT` of the alleles that `args` give, sorted.
fn rows(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("out.tsv");
    let fixed = ["--annotation", "default", "--out", &out];
    store.run("query", &[args, &fixed].concat());
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let at = |name: &str| header.iter().position(|h| *h == name).unwrap();
    let columns = ["POS", "ALT", "GENE", "IMPACT"].map(at);
    let mut rows: Vec<String> = lines.map(|l| columns.map(|c| l[c]).join(" ")).collect();
    rows.sort();
    rows
}

#[test]
fn events_are_matched_by_type_and_end() {
    let store = Store::init(&["--plaintext"]);
    let cohort = store.write("cohort.vcf", &format!("{HEADER}{COHORT}"));
    let vep = store.write("vep.vcf", &format!("{HEADER}{VEP}"));
    store.run("ingest", &["--input", &cohort, "--bulk-load"]);
    let report = store.run("annotate", &["--input", &vep]);
    assert_eq!(report["alleles_annotated"], 4);
    assert_eq!(report["input_symbolic"], 0);
    let expected = [
        "1000 <DEL> G1 MODIFIER",
        "1000 <DEL> G1,G2 HIGH,HIGH",
        "2000 <DUP> G1 HIGH",
        "3000 C[chr1:9000[ G1 MODIFIER",
        "4000 <DEL> NA NA",
    ];
    let summary = ["--mode", "summary", "--contig", "chr1"];
    assert_eq!(rows(&store, &summary), expected);
    assert_eq!(
        rows(&store, &["--where", "gene == G2 and impact == HIGH"]),
        ["1000 <DEL> G2 HIGH"]
    );

    // New sites make readers match by position instead of by index.
    let more = COHORT.lines().next().unwrap().replace("S1\tS2", "S3");
    let more = format!("{HEADER}{more}\nchr1\t900\t.\tG\tT\t.\tPASS\t.\tGT\t0/1\n");
    let more = store.write("more.vcf", &more);
    store.run(
        "ingest",
        &["--input", &more, "--subject-id", "3", "--bulk-load"],
    );
    let with_new = [&["900 T NA NA"][..], &expected].concat();
    let mut found = rows(&store, &summary);
    found.sort_by_key(|row| row.split(' ').next().unwrap().parse::<u32>().unwrap());
    assert_eq!(found, with_new);
}

#[test]
fn an_event_that_no_transcript_names_is_counted() {
    let store = Store::init(&["--plaintext"]);
    let record = |alts: &str| format!("chr1\t100\t.\tA\t{alts}\t.\tPASS\tEND=500");
    let cohort = COHORT.lines().next().unwrap();
    let cohort = format!("{HEADER}{cohort}\n{}\tGT\t0/1\t0/2\n", record("G,<DEL>"));
    let cohort = store.write("cohort.vcf", &cohort);
    store.run("ingest", &["--input", &cohort, "--bulk-load"]);
    let vep = VEP.lines().next().unwrap();
    let csq = "CSQ=G|missense_variant|MODERATE|G1|E1,deletion|transcript_ablation|HIGH|G1|E1";
    let vep = store.write(
        "vep.vcf",
        &format!("{HEADER}{vep}\n{};{csq}\n", record("G,<DEL>")),
    );
    let report = store.run("annotate", &["--input", &vep]);
    assert_eq!(report["input_symbolic"], 1);
    assert_eq!(report["alleles_annotated"], 1);
}

#[test]
fn insertions_of_all_lengths_are_annotated() {
    let store = Store::init(&["--plaintext"]);
    let names = COHORT.lines().next().unwrap();
    let insertion = |end: &str| format!("chr1\t1000\t.\tA\t<INS>\t.\tPASS\tSVTYPE=INS;{end}\n");
    let event = |length: u32, genotypes: &str| {
        let record = insertion(&format!("END=1000;SVLEN={length}"));
        format!("{}\tGT\t{genotypes}\n", record.trim_end())
    };
    let events = [event(300, "0/1\t0/0"), event(900, "0/0\t0/1")].concat();
    let cohort = store.write("cohort.vcf", &format!("{HEADER}{names}\n{events}"));
    store.run("ingest", &["--input", &cohort]);
    let columns = VEP.lines().next().unwrap();
    let effect = insertion("END=1000;CSQ=insertion|coding_sequence_variant|HIGH|G1|E1");
    let vep = store.write("vep.vcf", &format!("{HEADER}{columns}\n{effect}"));
    store.run("annotate", &["--input", &vep]);
    let expected = ["1000 <INS> G1 HIGH"; 2];
    let summary = ["--mode", "summary", "--contig", "chr1"];
    assert_eq!(rows(&store, &summary), expected);
    assert_eq!(rows(&store, &["--where", "gene == G1"]), expected);

    let field = "##INFO=<ID=score,Number=1,Type=Float,Description=\"Score\">\n";
    let scored = insertion("END=1000;score=7");
    let numbers = store.write(
        "numbers.vcf",
        &format!("{HEADER}{field}{columns}\n{scored}"),
    );
    let merge = ["--merge", "--input", &numbers, "--fields", "score"];
    store.run("annotate", &merge);
    assert_eq!(rows(&store, &["--where", "score == 7"]), expected);

    // An input with a length is for that insertion only.
    let field = field.replace("score", "other");
    let scored = insertion("END=1000;SVLEN=900;other=9");
    let numbers = store.write("longer.vcf", &format!("{HEADER}{field}{columns}\n{scored}"));
    store.run(
        "annotate",
        &["--merge", "--input", &numbers, "--fields", "other"],
    );
    assert_eq!(rows(&store, &["--where", "score == 7"]), expected);
    assert_eq!(rows(&store, &["--where", "other == 9"]), expected[..1]);
}
