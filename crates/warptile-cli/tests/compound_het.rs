//! End-to-end tests of `warptile compound-het`. The expected classes were worked out by hand.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::fs;

use common::{HEADER, Store};

const PHASE_SET: &str = "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Phase set\">\n";
const WHERE: &str = "impact >= MODERATE";

/// A cohort `VCF`. `lines` are contig, position, `REF`, `ALT`, `FORMAT` and the genotypes.
fn cohort(header: &str, samples: &str, lines: &[&str]) -> String {
    let mut out = format!("{header}#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT {samples}\n");
    for line in lines {
        let fields: Vec<&str> = line.split_whitespace().collect();
        let (contig, pos, ref_bases, alt) = (fields[0], fields[1], fields[2], fields[3]);
        let rest = fields[4..].join(" ");
        let _ = writeln!(out, "{contig} {pos} . {ref_bases} {alt} . PASS . {rest}");
    }
    // The meta lines have spaces.
    let (meta, table) = out.split_at(header.len());
    format!("{meta}{}", table.replace(' ', "\t"))
}

/// `lines` are contig, position, `REF`, `ALT`, gene and impact.
fn annotation(lines: &[&str]) -> String {
    let mut out = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\n".to_owned();
    for line in lines {
        out.push_str(&line.split_whitespace().collect::<Vec<_>>().join("\t"));
        out.push('\n');
    }
    out
}

/// Lines of a table by its first two columns, as `COLUMN=VALUE` lookups.
fn table(store: &Store, name: &str) -> BTreeMap<(String, String), BTreeMap<String, String>> {
    let text = fs::read_to_string(store.path(name)).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').map(str::to_owned));
    let header: Vec<String> = lines.next().unwrap().collect();
    lines
        .map(|fields| {
            let row: Vec<String> = fields.collect();
            let key = (row[0].clone(), row[1].clone());
            (key, header.iter().cloned().zip(row).collect())
        })
        .collect()
}

/// `SAMPLE GENE CLASS EVIDENCE` of each line.
fn classes(store: &Store, name: &str) -> Vec<String> {
    let rows = table(store, name).into_values();
    rows.map(|r| {
        ["SAMPLE", "GENE", "CLASS", "EVIDENCE"]
            .map(|column| r[column].as_str())
            .join(" ")
    })
    .collect()
}

fn store(profile: &str, vcf: &str, sexes: &str, genes: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("c.vcf", vcf);
    let mut map = "sample\tsubject_id\tsex\n".to_owned();
    for (id, sample) in sexes.split_whitespace().enumerate() {
        let (name, sex) = sample.split_once(':').unwrap();
        let _ = writeln!(map, "{name}\t{}\t{sex}", id + 1);
    }
    let map = store.write("map.tsv", &map);
    store.run(
        "ingest",
        &["--input", &vcf, "--samples", &map, "--profile", profile],
    );
    let genes = store.write("a.tsv", &annotation(genes));
    store.run("annotate", &["--input", &genes]);
    store
}

const TRIO: &str = "f KID DAD MOM 0 0\n";
const FAMILY: &str = "KID:F DAD:M MOM:F ONE:F";

fn family(profile: &str) -> Store {
    let vcf = cohort(
        HEADER,
        "KID DAD MOM ONE",
        &[
            // AAA: one from each parent.
            "chr1 1000 A G GT 0/1 0/1 0/0 0/1",
            "chr1 90000 C T GT 0/1 0/0 0/1 0/1",
            // BBB: both from the mother.
            "chr1 200000 A G GT 0/1 0/0 0/1 0/0",
            "chr1 200100 C T GT 0/1 0/0 0/1 0/0",
            // CCC: the second one is new, so nobody knows its copy.
            "chr1 300000 A G GT 0/1 0/1 0/0 0/0",
            "chr1 300100 C T GT 0/1 0/0 0/0 0/0",
            // DDD: both parents have the first one.
            "chr1 400000 A G GT 0/1 0/1 0/1 0/0",
            "chr1 400100 C T GT 0/1 0/0 0/1 0/0",
            // EEE: homozygous. FFF: the mother is not called.
            "chr1 500000 A G GT 1/1 0/1 0/1 0/0",
            "chr1 600000 A G GT 0/1 0/1 0/0 0/0",
            "chr1 600100 C T GT 0/1 0/0 ./. 0/0",
            // GGG and HHH share the first; its other allele is only LOW for GGG.
            "chr1 700000 A G GT 0/1 0/1 0/0 0/0",
            "chr1 700100 C T GT 0/1 0/0 0/1 0/0",
            // III: two alleles of one line.
            "chr1 800000 A C,AT GT 1/2 0/0 0/0 0/0",
        ],
    );
    let genes = [
        "chr1 1000 A G AAA HIGH",
        "chr1 90000 C T AAA MODERATE",
        "chr1 200000 A G BBB HIGH",
        "chr1 200100 C T BBB HIGH",
        "chr1 300000 A G CCC HIGH",
        "chr1 300100 C T CCC HIGH",
        "chr1 400000 A G DDD HIGH",
        "chr1 400100 C T DDD HIGH",
        "chr1 500000 A G EEE HIGH",
        "chr1 600000 A G FFF HIGH",
        "chr1 600100 C T FFF HIGH",
        "chr1 700000 A G GGG HIGH",
        "chr1 700000 A G HHH HIGH",
        "chr1 700100 C T GGG LOW",
        "chr1 700100 C T HHH HIGH",
        "chr1 800000 A C III HIGH",
        "chr1 800000 A AT III HIGH",
    ];
    store(profile, &vcf, FAMILY, &genes)
}

#[test]
fn parents_prove_where_two_alleles_lie() {
    let store = family("clinical-dual");
    let ped = store.write("p.ped", TRIO);
    let (out, pairs, genes) = (store.path("o"), store.path("p"), store.path("g"));
    let args = [
        "--where",
        WHERE,
        "--pedigree",
        &ped,
        "--out",
        &out,
        "--pairs",
        &pairs,
        "--genes",
        &genes,
    ];
    let status = store.run("compound-het", &args);
    assert_eq!(
        classes(&store, "o"),
        [
            "KID AAA trans parents",
            "KID CCC possible .",
            "KID DDD possible .",
            "KID EEE hom .",
            "KID FFF possible .",
            "KID HHH trans parents",
            "KID III trans genotype",
            // Her own parents are not known.
            "MOM BBB possible .",
            "MOM DDD possible .",
            "ONE AAA possible .",
        ]
    );
    assert_eq!(status["with_both_parents"], 1);
    assert_eq!(status["persons_and_genes"]["trans"], 3);
    let rows = table(&store, "o");
    let variants = |gene: &str| rows[&("KID".to_owned(), gene.to_owned())]["VARIANTS"].clone();
    assert_eq!(variants("AAA"), "1000:A:G:father,90000:C:T:mother");
    assert_eq!(variants("CCC"), "300000:A:G:father,300100:C:T:new");
    assert_eq!(variants("DDD"), "400000:A:G:either,400100:C:T:mother");
    assert_eq!(variants("FFF"), "600000:A:G:father,600100:C:T:not_father");
    let text = fs::read_to_string(&pairs).unwrap();
    assert_eq!(text.lines().count(), 1 + 9);
    assert!(
        text.contains(
            "KID\tAAA\t.\tchr1\t1000\tA\tG\tfather\t90000\tC\tT\tmother\ttrans\tparents\n"
        )
    );
    let genes = table(&store, "g");
    let aaa = &genes[&("AAA".to_owned(), ".".to_owned())];
    let numbers = [
        "N_EVERYONE",
        "HOM_EVERYONE",
        "TRANS_EVERYONE",
        "POSSIBLE_EVERYONE",
    ];
    assert_eq!(numbers.map(|c| aaa[c].as_str()), ["4", "0", "1", "1"]);
    assert_eq!(
        [&aaa["START"], &aaa["END"], &aaa["ALLELES"]],
        ["1000", "90000", "2"]
    );

    // Those on one copy only when asked for.
    store.run("compound-het", &[&args[..], &["--cis"]].concat());
    assert!(classes(&store, "o").contains(&"KID BBB cis .".to_owned()));

    // The sample table can have the parents too.
    let samples = store.write(
        "s.tsv",
        "sample\tfather\tmother\nKID\tDAD\tMOM\nONE\t0\tNA\n",
    );
    store.run("samples", &["--input", &samples]);
    let from_file = fs::read_to_string(&out).unwrap();
    store.run("compound-het", &["--where", WHERE, "--cis", "--out", &out]);
    assert_eq!(fs::read_to_string(&out).unwrap(), from_file);
}

#[test]
fn persons_groups_and_wrong_requests() {
    let store = family("biobank-dual");
    let (out, genes) = (store.path("o"), store.path("g"));
    let samples = store.write("s.tsv", "sample\tstatus\nKID\t1\nONE\t0\nDAD\t0\n");
    store.run("samples", &["--input", &samples]);
    let args = ["--where", WHERE, "--out", &out, "--genes", &genes];
    let groups = ["--by", "patients,others"];
    let define = [
        "--group",
        "patients=status == 1",
        "--group",
        "others=status == 0",
    ];
    store.run("compound-het", &[&args[..], &groups, &define].concat());
    let row = &table(&store, "g")[&("AAA".to_owned(), ".".to_owned())];
    // Nobody has parents here, so both are possible.
    let columns = [
        "N_PATIENTS",
        "POSSIBLE_PATIENTS",
        "N_OTHERS",
        "POSSIBLE_OTHERS",
    ];
    assert_eq!(columns.map(|c| row[c].as_str()), ["1", "1", "2", "1"]);
    let status = store.run("compound-het", &[&args[..], &["--samples", "ONE"]].concat());
    assert_eq!(status["persons"], 1);
    assert_eq!(classes(&store, "o"), ["ONE AAA possible ."]);

    let error = store.fail("compound-het", &["--out", &out]);
    assert!(error.contains("--where is needed"), "{error}");
    let error = store.fail("compound-het", &[&args[..], &["--samples", "WHO"]].concat());
    assert!(error.contains("WHO"), "{error}");
    let ped = store.write("p.ped", "f KID DAD DAD 0 0\n");
    let error = store.fail("compound-het", &[&args[..], &["--pedigree", &ped]].concat());
    assert!(error.contains("three persons"), "{error}");
}

/// Two phase sets. The parents tell the copy of one allele in each. With `versions`, the callsets were
/// set aside for others and are current again.
fn phased(profile: &str, versions: bool) -> Vec<String> {
    let vcf = cohort(
        &format!("{HEADER}{PHASE_SET}"),
        "KID DAD MOM ONE",
        &[
            "chr1 1000 A G GT:PS 0|1:1000 0/1:. 0/0:. 0|1:1000",
            "chr1 1100 C T GT:PS 1|0:1000 0/1:. 0/1:. 1|0:1000",
            "chr1 5000 A G GT:PS 0|1:5000 0/1:. 0/1:. 0|1:5000",
            "chr1 5100 C T GT:PS 0|1:5000 0/0:. 0/1:. 0/1:.",
        ],
    );
    let genes = [
        // In one set.
        "chr1 1000 A G AAA HIGH",
        "chr1 1100 C T AAA HIGH",
        // In two, both alleles in both parents.
        "chr1 1100 C T BBB HIGH",
        "chr1 5000 A G BBB HIGH",
        "chr1 1000 A G CCC HIGH",
        "chr1 5000 A G CCC HIGH",
        "chr1 1000 A G DDD HIGH",
        "chr1 5000 A G DDD HIGH",
        "chr1 5100 C T DDD HIGH",
    ];
    let store = store(profile, &vcf, FAMILY, &genes);
    if versions {
        let other = vcf
            .replace("1|0", "0/0")
            .replace("chr1\t5000", "chr1\t5050");
        let other = store.write("other.vcf", &other);
        store.run("ingest", &["--input", &other, "--make-current"]);
        for id in ["1", "2", "3", "4"] {
            store.run("callsets", &["--use", id]);
        }
    }
    let (ped, out) = (store.write("p.ped", TRIO), store.path("o"));
    let args = ["--where", WHERE, "--pedigree", &ped, "--out", &out, "--cis"];
    store.run("compound-het", &args);
    classes(&store, "o")
        .into_iter()
        .filter(|line| !line.starts_with("DAD") && !line.starts_with("MOM"))
        .collect()
}

#[test]
fn phase_holds_within_a_phase_set() {
    let with = phased("clinical-dual", false);
    assert_eq!(
        with,
        [
            // The parents decide only one of the two alleles, the phase the pair.
            "KID AAA trans phase",
            // The gene has no allele that tells whose copy it is.
            "KID BBB possible .",
            "KID CCC possible .",
            // The third allele is from the mother and on the same copy as the second.
            "KID DDD trans parents,phase+parents",
            "ONE AAA trans phase",
            "ONE BBB possible .",
            "ONE CCC possible .",
            "ONE DDD possible .",
        ]
    );
    assert_eq!(phased("biobank-dual", false), with);
    // This profile does not keep phase sets, so phased genotypes prove nothing.
    let without = phased("locus-bcf", false);
    let proven: Vec<&String> = without
        .iter()
        .filter(|line| !line.ends_with("possible ."))
        .collect();
    assert_eq!(proven, ["KID DDD trans parents"]);
}

/// `PGT` and `PID` of GATK tell the copies where `GT` does not.
#[test]
fn physical_phasing_is_read_where_gt_is_not_phased() {
    const TAGS: &str = "##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Phase\">\n\
                        ##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Group\">\n";
    let vcf = cohort(
        &format!("{HEADER}{TAGS}"),
        "ONE TWO",
        &[
            "chr1 1000 A G GT:PGT:PID 0/1:0|1:1000_A_G 0/1:0|1:1000_A_G",
            "chr1 1100 C T GT:PGT:PID 0/1:1|0:1000_A_G 0/1:0|1:1000_A_G",
            "chr1 5000 A G GT:PGT:PID 0/1:0|1:5000_A_G 0/1",
            "chr1 5100 C T GT:PGT:PID 0/1:1|0:5100_C_T 0/1:1|0:1000_A_G",
        ],
    );
    let genes = [
        "chr1 1000 A G AAA HIGH",
        "chr1 1100 C T AAA HIGH",
        "chr1 5000 A G BBB HIGH",
        "chr1 5100 C T BBB HIGH",
    ];
    for profile in ["clinical-dual", "biobank-dual", "locus-bcf"] {
        for bulk in [&[][..], &["--bulk-load"]] {
            let store = Store::init(&["--plaintext"]);
            let vcf = store.write("c.vcf", &vcf);
            let args = [&["--input", &vcf, "--profile", profile][..], bulk].concat();
            store.run("ingest", &args);
            let genes = store.write("a.tsv", &annotation(&genes));
            store.run("annotate", &["--input", &genes]);
            let out = store.path("o");
            store.run("compound-het", &["--where", WHERE, "--out", &out, "--cis"]);
            let expected = if profile == "locus-bcf" {
                ["possible .", "possible .", "possible .", "possible ."]
            } else {
                ["trans phase", "possible .", "cis .", "possible ."]
            };
            let people = ["ONE AAA", "ONE BBB", "TWO AAA", "TWO BBB"].iter();
            let expected: Vec<String> = people
                .zip(expected)
                .map(|(who, class)| format!("{who} {class}"))
                .collect();
            assert_eq!(classes(&store, "o"), expected, "{profile} {bulk:?}");
        }
    }
}

#[test]
fn stored_versions_do_not_change_the_result() {
    for profile in ["clinical-dual", "biobank-dual", "locus-bcf", "locus-gt"] {
        assert_eq!(phased(profile, true), phased(profile, false), "{profile}");
    }
}

#[test]
fn males_have_one_copy_of_most_of_chr_x() {
    let vcf = cohort(
        HEADER,
        "SON DAD MOM GIRL",
        &[
            "chrX 1000000 A G GT 0/1 0/1 0/0 0/1",
            "chrX 1000100 C T GT 0/1 0/0 0/1 0/0",
            "chrX 50000000 A G GT 1 0 0/1 0/1",
            "chrX 60000000 A G GT 0/1 1 0/0 0/1",
            "chrX 60000100 C T GT 0/0 0 0/1 0/1",
        ],
    );
    let genes = [
        "chrX 1000000 A G PAR HIGH",
        "chrX 1000100 C T PAR HIGH",
        "chrX 50000000 A G ONE HIGH",
        "chrX 60000000 A G TWO HIGH",
        "chrX 60000100 C T TWO HIGH",
    ];
    let store = store("clinical-dual", &vcf, "SON:M DAD:M MOM:F GIRL:F", &genes);
    let ped = store.write("p.ped", "f SON DAD MOM 1 0\nf GIRL DAD MOM 2 0\n");
    let out = store.path("o");
    let args = ["--where", WHERE, "--pedigree", &ped, "--out", &out];
    let status = store.run("compound-het", &args);
    assert_eq!(
        classes(&store, "o"),
        [
            "DAD TWO hemi .",
            "GIRL TWO trans parents",
            "SON ONE hemi .",
            "SON PAR trans parents",
        ]
    );
    // `0/1` of the son at 60,000,000.
    assert_eq!(status["heterozygous_on_one_copy"], 1);
}

#[test]
fn a_poor_genotype_is_missing_in_children_and_parents() {
    let vcf = cohort(
        HEADER,
        "KID DAD MOM ONE",
        &[
            "chr1 1000 A G GT:GQ 0/1:50 0/1:50 0/0:12 0/1:12",
            "chr1 1100 C T GT:GQ 0/1:50 0/0:50 0/1:50 0/1:50",
        ],
    );
    let genes = ["chr1 1000 A G AAA HIGH", "chr1 1100 C T AAA HIGH"];
    let store = store("clinical-dual", &vcf, FAMILY, &genes);
    let (ped, out) = (store.write("p.ped", TRIO), store.path("o"));
    let args = ["--where", WHERE, "--pedigree", &ped, "--out", &out];
    store.run("compound-het", &args);
    assert_eq!(
        classes(&store, "o"),
        ["KID AAA trans parents", "ONE AAA possible ."]
    );
    store.run("compound-het", &[&args[..], &["--min-gq", "20"]].concat());
    assert_eq!(classes(&store, "o"), ["KID AAA possible ."]);
    let row = &table(&store, "o")[&("KID".to_owned(), "AAA".to_owned())];
    assert_eq!(row["VARIANTS"], "1000:A:G:perhaps_father,1100:C:T:mother");
}

/// The only other allele of the mother is `*`, whose quality the store keeps as that of the reference.
#[test]
fn a_poor_genotype_with_a_spanning_deletion_is_missing() {
    let result = |quality: u8| {
        let vcf = cohort(
            HEADER,
            "KID DAD MOM ONE",
            &[
                &format!("chr1 1000 A G,* GT:GQ 0/1:50 0/1:50 0/2:{quality} 0/0:50"),
                "chr1 1100 C T GT:GQ 0/1:50 0/0:50 0/1:50 0/0:50",
            ],
        );
        let genes = ["chr1 1000 A G AAA HIGH", "chr1 1100 C T AAA HIGH"];
        let store = store("clinical-dual", &vcf, FAMILY, &genes);
        let (ped, out) = (store.write("p.ped", TRIO), store.path("o"));
        let args = ["--where", WHERE, "--pedigree", &ped, "--out", &out];
        store.run("compound-het", &[&args[..], &["--min-gq", "20"]].concat());
        classes(&store, "o")
    };
    assert_eq!(result(50), ["KID AAA trans parents"]);
    assert_eq!(result(12), ["KID AAA possible ."]);
}

/// A merged annotation names a gene twice. An allele can be selected in a transcript of Ensembl only,
/// and the other one in a transcript of `RefSeq` only.
#[test]
fn a_gene_with_an_identifier_of_ensembl_and_of_refseq_is_one() {
    let store = family("clinical-dual");
    let csq = |pos: u32, ref_alt: &str, entries: &[(&str, &str, &str)]| {
        let alt = &ref_alt[2..];
        let entries = entries.iter().map(|(symbol, id, impact)| {
            let effect = match *impact {
                "MODERATE" => "missense_variant",
                _ => "synonymous_variant",
            };
            format!("{alt}|{effect}|{impact}|{symbol}|{id}")
        });
        let entries: Vec<String> = entries.collect();
        let bases = ref_alt.replace('>', "\t");
        format!(
            "chr1\t{pos}\t.\t{bases}\t.\tPASS\tCSQ={}\n",
            entries.join(",")
        )
    };
    let mut text = HEADER.to_owned();
    text.push_str(
        "##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl \
         VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
    );
    let (high, low) = ("MODERATE", "LOW");
    // From one parent each, as at AAA.
    text += &csq(1_000, "A>G", &[("AAA", "81", high), ("AAA", "ENSG01", low)]);
    text += &csq(90_000, "C>T", &[("AAA", "ENSG01", high)]);
    // Selected under both identifiers: still one line. The second mother's allele is in cis.
    text += &csq(
        200_000,
        "A>G",
        &[("BBB", "82", high), ("BBB", "ENSG02", high)],
    );
    text += &csq(
        200_100,
        "C>T",
        &[("BBB", "82", high), ("BBB", "ENSG02", high)],
    );
    // Two genes of Ensembl have the symbol: nothing tells which one is number 83.
    text += &csq(
        300_000,
        "A>G",
        &[("CCC", "83", high), ("CCC", "ENSG03", low)],
    );
    text += &csq(
        300_100,
        "C>T",
        &[("CCC", "ENSG03", high), ("CCC", "ENSG04", low)],
    );
    let input = store.write("merged.vcf", &text);
    store.run("annotate", &["--input", &input, "--name", "merged"]);
    let (out, pairs) = (store.path("m.tsv"), store.path("mp.tsv"));
    let ped = store.write("m.ped", TRIO);
    let args = [
        "--where",
        WHERE,
        "--annotation",
        "merged",
        "--pedigree",
        &ped,
    ];
    let args = [&args[..], &["--cis", "--out", &out, "--pairs", &pairs]].concat();
    store.run("compound-het", &args);
    let kid: Vec<String> = fs::read_to_string(&out)
        .unwrap()
        .lines()
        .filter(|line| line.starts_with("KID\t"))
        .map(|line| line.split('\t').take(3).collect::<Vec<_>>().join(" "))
        .collect();
    assert_eq!(kid, ["KID AAA ENSG01", "KID BBB ENSG02"]);
    let found = classes(&store, "m.tsv");
    assert!(
        found.contains(&"KID AAA trans parents".to_owned()),
        "{found:?}"
    );
    assert!(found.contains(&"KID BBB cis .".to_owned()), "{found:?}");
    let pairs = fs::read_to_string(&pairs).unwrap();
    let lines = pairs.lines().filter(|l| l.starts_with("KID\t"));
    assert_eq!(lines.count(), 2, "{pairs}");
}
