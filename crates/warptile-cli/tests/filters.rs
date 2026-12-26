//! End-to-end tests of `--where`, `--group`, `--define` and `--definitions`.
//!
//! `scripts/filter_oracle` compares many more expressions with an independent implementation.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeSet;
use std::fs;

use common::Store;

/// `A`, `C` and `E` are men. The third site starts in another window than the base that
/// changes, which is where it is listed.
const COHORT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chrX,length=156040895>
##FILTER=<ID=LowQual,Description=\"Low quality\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\tD\tE\tF
chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/1:50\t0/1:50\t0/0:50\t0/0:50\t0/0:50\t0/0:50
chr1\t2000\t.\tC\tT\t.\tPASS\t.\tGT:GQ\t0/1:50\t0/1:15\t0/0:50\t0/0:50\t1/1:50\t0/0:50
chr1\t65535\t.\tGAC\tGAT\t.\tPASS\t.\tGT:GQ\t0/0:50\t0/0:50\t0/1:50\t0/0:50\t0/0:50\t0/0:50
chr1\t140000\t.\tCAT\tC\t.\tPASS\t.\tGT:GQ\t./.:0\t./.:0\t0/1:50\t0/1:50\t0/0:50\t0/0:50
chrX\t50000000\t.\tT\tC\t.\tPASS\t.\tGT:GQ\t1:50\t0/1:50\t0:50\t0/0:50\t0:50\t0/0:50
";

const ANNOTATION: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene|CADD_PHRED|CLIN_SIG\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t1000\t.\tA\tG\t.\t.\tCSQ=G|missense_variant|MODERATE|ONE|E1|26|benign&pathogenic
chr1\t2000\t.\tC\tT\t.\t.\tCSQ=T|stop_gained|HIGH|ONE|E1|35|pathogenic,T|intron_variant|MODIFIER|TWO|E2|35|
chr1\t65537\t.\tC\tT\t.\t.\tCSQ=T|missense_variant|MODERATE|TWO|E2|12|benign
chrX\t50000000\t.\tT\tC\t.\t.\tCSQ=C|synonymous_variant|LOW|THREE|E3||
";

fn store() -> Store {
    let store = Store::init(&[]);
    let cohort = store.write("cohort.vcf", COHORT);
    store.run("ingest", &["--input", &cohort, "--modality", "srs-wgs"]);
    let annotation = store.write("annotation.vcf", ANNOTATION);
    let columns = ["--fields", "CADD_PHRED", "--text-fields", "CLIN_SIG"];
    store.run(
        "annotate",
        &[&["--input", &annotation], &columns[..]].concat(),
    );
    let table = "sample\tstatus\tage\nA\tcase\t70\nB\tcase\t30\nC\tcontrol\t65\nD\tcontrol\t40\n\
                 E\tcontrol\t61\nF\tcontrol\tNA\n";
    let table = store.write("samples.tsv", table);
    store.run("samples", &["--input", &table]);
    store
}

/// Lines of a table as `CHROM:POS` and genes, and the number of unknown alleles.
fn query(store: &Store, args: &[&str]) -> (Vec<String>, u64) {
    let out = store.path("query.tsv");
    let status = store.run("query", &[args, &["--out", &out]].concat());
    let text = fs::read_to_string(out).unwrap();
    let mut lines = text
        .lines()
        .map(|line| line.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let gene = header.iter().position(|name| *name == "GENE");
    let rows: Vec<String> = lines
        .map(|row| match gene {
            Some(gene) => format!("{}:{} {}", row[0], row[1], row[gene]),
            None => format!("{}:{}", row[0], row[1]),
        })
        .collect();
    assert_eq!(status["selected"], rows.len(), "{args:?}");
    (rows, status["unknown"].as_u64().unwrap())
}

#[test]
fn expressions_use_sites_counts_annotation_groups_and_genotypes() {
    let store = store();
    let check = |args: &[&str], rows: &[&str], unknown: u64| {
        let found = query(&store, &[&["--where"], args].concat());
        assert_eq!(
            (found.0, found.1),
            (rows.iter().map(|r| (*r).to_owned()).collect(), unknown),
            "{args:?}"
        );
    };
    // All contigs, without the annotation, which the expression does not need.
    check(
        &["type == snv"],
        &["chr1:1000", "chr1:2000", "chr1:65537", "chrX:50000000"],
        0,
    );
    check(&["ac >= 4"], &["chr1:2000"], 0);
    // The only copy of a man is no heterozygous genotype.
    check(
        &["chrom == X and hets == 1 and homs == 1"],
        &["chrX:50000000"],
        0,
    );
    // Only the gene for which it holds, and the annotation `default` without asking for it.
    check(
        &["impact >= MODERATE and CADD_PHRED > 20"],
        &["chr1:1000 ONE", "chr1:2000 ONE"],
        1,
    );
    check(
        &["CLIN_SIG == pathogenic and not CLIN_SIG == benign"],
        &["chr1:2000 ONE"],
        2,
    );
    check(
        &["any(cases, het) and none(controls, carrier)"],
        &["chr1:1000", "chrX:50000000"],
        0,
    );
    check(
        &["count(cases, carrier and gq >= 20) == 2"],
        &["chr1:1000", "chrX:50000000"],
        0,
    );
    check(&["any(\"C\", carrier)"], &["chr1:65537", "chr1:140000"], 0);
    check(&["frac(everyone, called) < 0.9"], &["chr1:140000"], 0);
    check(&["count(age >= 60, carrier) >= 2"], &["chr1:2000"], 0);
    check(
        &["any(old, hom)", "--group", "old=age >= 60"],
        &["chr1:2000", "chrX:50000000"],
        0,
    );
    let definitions = store.write("rules.txt", "# rules\nsevere = impact == HIGH\n");
    let args = [
        "severe or private",
        "--define",
        "private=carriers == 1",
        "--definitions",
        &definitions,
    ];
    check(&args, &["chr1:2000 ONE", "chr1:65537 TWO"], 1);
    check(
        &[
            "ac > 0", "--contig", "chr1", "--start", "1500", "--end", "70000",
        ],
        &["chr1:2000", "chr1:65537"],
        0,
    );
}

#[test]
fn region_sets_and_depth_restrict_alleles() {
    let store = store();
    let panel = store.write("panel.bed", "chr1\t1990\t2010\nchr1\t65536\t65537\n");
    store.run("regions", &["--json", "--add", &format!("panel={panel}")]);
    let rows = |text: &str| query(&store, &["--where", text]).0;
    assert_eq!(rows("in_bed(panel)"), ["chr1:2000", "chr1:65537"]);
    assert_eq!(
        rows("in_bed(panel, 1000)"),
        ["chr1:1000", "chr1:2000", "chr1:65537"]
    );
    assert_eq!(
        rows(&format!("not in_bed(@{panel}) and chrom == 1")),
        ["chr1:1000", "chr1:140000"]
    );
    let depth = store.write("depth.bed", "chr1\t0\t1500\t30\nchr1\t1500\t3000\t5\n");
    store.run("coverage", &["--input", &depth, "--sample", "A,B,C"]);
    let text = "count(everyone, depth >= 20) == 3";
    let args = ["--where", text, "--out", &store.path("depth.tsv")];
    let status = store.run("query", &args);
    assert_eq!(
        (&status["selected"], &status["samples_without_coverage"]),
        (&1.into(), &3.into())
    );
}

#[test]
fn mistakes_name_their_place_and_say_what_is_known() {
    let store = store();
    let error = |command: &str, args: &[&str]| {
        let out = store.output(command, args);
        assert!(!out.status.success(), "{args:?}");
        String::from_utf8(out.stderr).unwrap()
    };
    for (text, expected) in [
        ("impct == HIGH", "impact"),
        ("impact == high", "HIGH"),
        ("any(casse, het)", "cases"),
        ("CLIN_SIG == pathogenc", "pathogenic"),
        ("ac >", "ac >"),
        ("-1 < ac < ", "ac"),
    ] {
        let message = error("query", &["--where", text]);
        assert!(message.contains(expected), "{text}: {message}");
    }
    let message = error("query", &["--where", "ac > 0", "--mode", "carriers"]);
    assert!(message.contains("--mode summary"), "{message}");
    let missing = ["--where", "ac > 0", "--annotation", "other"];
    assert!(error("query", &missing).contains("default"));
    let vcf = store.path("one.vcf");
    let one = [
        "--format",
        "vcf",
        "--output",
        &vcf,
        "--callset-id",
        "1",
        "--where",
        "ac > 0",
    ];
    assert!(error("export", &one).contains("--samples"));

    let small = Store::init(&[]);
    let cohort = small.write("cohort.vcf", COHORT);
    let args = ["--input", &cohort, "--profile", "locus-gt"];
    small.run("ingest", &[&args[..], &["--modality", "srs-wgs"]].concat());
    let text = "any(everyone, carrier and gq >= 20)";
    let out = small.output("query", &["--where", text]);
    assert!(String::from_utf8_lossy(&out.stderr).contains("locus-gt"));
    assert_eq!(query(&small, &["--where", "ac == 4"]).1, 0);
}

/// `CHROM:POS` of the lines that are no header.
fn places(text: &str) -> Vec<String> {
    let lines = text.lines().filter(|l| l.starts_with("chr"));
    lines
        .map(|l| l.split('\t').take(2).collect::<Vec<_>>().join(":"))
        .collect()
}

#[test]
fn exports_have_the_lines_of_the_selected_alleles() {
    let store = store();
    // A set of samples does not change what the expression means.
    let filter = [
        "--where",
        "carriers >= 2 and impact >= LOW",
        "--samples",
        "D,B",
    ];
    let expected = ["chr1:1000", "chr1:2000", "chrX:50000000"];
    for (format, suffix) in [("vcf", ""), ("pgen", ".pvar")] {
        let (all, some) = (store.path("all"), store.path("some"));
        let base = ["--format", format, "--output"];
        store.run("export", &[&base[..], &[&all, "--samples", "D,B"]].concat());
        let status = store.run("export", &[&base[..], &[&some], &filter].concat());
        assert_eq!(
            (&status["selected"], &status["unknown"]),
            (&3.into(), &1.into())
        );
        let read = |path: &str| fs::read_to_string(format!("{path}{suffix}")).unwrap();
        let (all, some) = (read(&all), read(&some));
        assert_eq!(places(&some), expected, "{format}");
        let all: BTreeSet<&str> = all.lines().collect();
        assert!(some.lines().all(|line| all.contains(line)), "{some}");
    }
    let vcf = store.path("region.vcf");
    let base = ["--format", "vcf", "--output", &vcf, "--sites-only"];
    let region = ["--regions", "chr1:1500-3000", "--where", "carriers >= 2"];
    let status = store.run("export", &[&base[..], &region].concat());
    assert_eq!(status["selected"], 1);
    assert_eq!(places(&fs::read_to_string(vcf).unwrap()), ["chr1:2000"]);
}

#[test]
fn association_tests_leave_out_other_alleles() {
    let store = store();
    let run = |command: &str, name: &str, args: &[&str]| {
        let out = store.path(name);
        let status = store.run(
            command,
            &[&["--traits", "age", "--out", &out], args].concat(),
        );
        (fs::read_to_string(out).unwrap(), status)
    };
    let (all, _) = run("gwas", "all.tsv", &[]);
    let (some, status) = run("gwas", "some.tsv", &["--where", "type == snv and ac <= 2"]);
    assert_eq!(places(&some), ["chr1:1000", "chr1:65537", "chrX:50000000"]);
    assert_eq!(
        (&status["selected"], &status["sites"]),
        (&3.into(), &3.into())
    );
    assert!(some.lines().all(|line| all.contains(line)));
    let near = [
        "--where",
        "type == snv",
        "--contig",
        "chr1",
        "--start",
        "65536",
        "--end",
        "65537",
    ];
    assert_eq!(places(&run("gwas", "near.tsv", &near).0), ["chr1:65537"]);

    let rows = |args: &[&str]| {
        let args = [&["--max-af", "0.5"], args].concat();
        let (text, _) = run("gene-test", "genes.tsv", &args);
        let rows = text.lines().skip(1).map(|line| {
            let row: Vec<&str> = line.split('\t').collect();
            format!("{} {} {}", row[3], row[5], row[8])
        });
        rows.filter(|row| !row.contains("ALL")).collect::<Vec<_>>()
    };
    // Gene, mask and number of alleles. The stop codon in ONE is not about TWO.
    assert_eq!(
        rows(&["--where", "impact >= MODERATE"]),
        ["ONE where 2", "TWO where 1"]
    );
    let both = [
        "--where",
        "CADD_PHRED >= 30",
        "--mask",
        "any=HIGH,MODERATE,MODIFIER",
    ];
    assert_eq!(rows(&both), ["ONE any 1", "TWO any 1"]);
}
