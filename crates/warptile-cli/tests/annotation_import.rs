//! End-to-end tests of `warptile annotate --input`.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fs;
use std::path::PathBuf;
use std::process::{Command, Output};

use serde_json::Value;

struct Store {
    dir: tempfile::TempDir,
}

const COHORT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT\t0/1\t0/2
chr1\t200\t.\tCAG\tC,CAGAG\t.\tPASS\t.\tGT\t0/1\t0/2
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/0
chr1\t70000\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1
chr2\t50\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\t0/1
";

impl Store {
    fn new() -> Self {
        let store = Self {
            dir: tempfile::tempdir().unwrap(),
        };
        store.run("init", &[]);
        let vcf = store.write("cohort.vcf", COHORT);
        store.run("ingest", &["--input", &vcf, "--bulk-load"]);
        store
    }

    fn path(&self, name: &str) -> PathBuf {
        self.dir.path().join(name)
    }

    fn write(&self, name: &str, text: &str) -> String {
        fs::write(self.path(name), text).unwrap();
        self.path(name).to_str().unwrap().to_owned()
    }

    fn output(&self, command: &str, args: &[&str]) -> Output {
        Command::new(env!("CARGO_BIN_EXE_warptile"))
            .args([command, "--plaintext", "--store"])
            .arg(self.path("store"))
            .args(args)
            .output()
            .unwrap()
    }

    fn run(&self, command: &str, args: &[&str]) -> Value {
        let out = self.output(command, args);
        let err = String::from_utf8_lossy(&out.stderr);
        assert!(out.status.success(), "{command} {args:?}: {err}");
        serde_json::from_slice(&out.stdout).unwrap()
    }

    fn error(&self, command: &str, args: &[&str]) -> String {
        let out = self.output(command, args);
        assert!(!out.status.success(), "{command} {args:?} succeeded");
        String::from_utf8_lossy(&out.stderr).into_owned()
    }

    /// Position, `REF`, `ALT` and the annotation columns of a contig.
    fn table(&self, contig: &str, name: &str) -> Vec<String> {
        let path = self.path("out.tsv");
        let out = path.to_str().unwrap();
        let args = ["--mode", "summary", "--contig", contig, "--out", out];
        self.run("query", &[&args[..], &["--annotation", name]].concat());
        let text = fs::read_to_string(&path).unwrap();
        let lines = text.lines().skip(1).map(|line| {
            let cells: Vec<&str> = line.split('\t').collect();
            [&cells[1..4], &cells[13..]].concat().join(" ")
        });
        let mut lines: Vec<String> = lines.collect();
        lines.sort_by_key(|l| {
            (
                l.split(' ').next().unwrap().parse::<u32>().unwrap(),
                l.clone(),
            )
        });
        lines
    }
}

const VEP_HEADER: &str = "\
##fileformat=VCFv4.2
##VEP=\"v110\" assembly=\"GRCh38.p14\"
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Gene|MANE_SELECT|gnomADe_AF|LoF\">
##INFO=<ID=SCORE,Number=A,Type=Float,Description=\"Score\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
";

#[test]
fn vep_effects_reach_the_allele_and_gene_they_are_about() {
    let store = Store::new();
    // The two genes at 300 have different effects. The insertion and deletion at 200 are named by
    // VEP without their first base, and the store holds them without the bases they share.
    let vcf = store.write(
        "vep.vcf",
        &format!(
            "{VEP_HEADER}\
             chr1\t100\t.\tA\tG,T\t.\t.\tSCORE=0.5,.;CSQ=\
             G|missense_variant|MODERATE|G1|E1|NM_1||,G|stop_gained|HIGH|G1|E1|||HC,\
             T|synonymous_variant|LOW|G1|E1|NM_1|0.25|\n\
             chr1\t200\t.\tCAG\tC,CAGAG\t.\t.\tSCORE=1,2;CSQ=\
             -|frameshift_variant|HIGH|G1|E1|NM_1||LC,AGAG|inframe_insertion|MODERATE|G1|E1|NM_1||\n\
             chr1\t300\t.\tG\tA\t.\t.\tCSQ=\
             A|stop_gained|HIGH|G1|E1|NM_1|0.001&0.002|HC,A|intron_variant&non_coding|MODIFIER||E2|||\n\
             chr2\t50\t.\tT\tG\t.\t.\tCSQ=G|stop_gained|HIGH|G3|E3|NM_3||\n\
             chrUn_x\t50\t.\tT\tG\t.\t.\tCSQ=G|stop_gained|HIGH|G3|E3|NM_3||\n"
        ),
    );
    let fields = ["--input", &vcf, "--fields", "gnomADe_AF,SCORE"];
    let report = store.run("annotate", &fields);
    assert_eq!(report["alleles_in_store"], 7);
    assert_eq!(report["alleles_annotated"], 5);
    assert_eq!(report["input_on_unknown_contigs"], 1);
    assert_eq!(report["origin"]["files"][0]["format"], "CSQ");
    assert!(report["origin"].to_string().contains("GRCh38.p14"));
    assert_eq!(
        store.table("chr1", "default"),
        [
            "100 A G G1 E1 HIGH HC missense_variant&stop_gained NA 0.5",
            "100 A T G1 E1 LOW . synonymous_variant 0.25 NA",
            "200 C CAG G1 E1 MODERATE . inframe_insertion NA 2",
            "200 CAG C G1 E1 HIGH LC frameshift_variant NA 1",
            "300 G A E2,G1 E2,E1 MODIFIER,HIGH .,HC intron_variant&non_coding,stop_gained NA;0.002 NA",
            "70000 G A NA NA NA NA NA NA NA",
        ]
    );
    // Another ALT at the same position is not this allele.
    assert_eq!(
        store.table("chr2", "default"),
        ["50 T C NA NA NA NA NA NA NA"]
    );

    let mane = [
        &fields[..],
        &["--transcripts-with", "MANE_SELECT", "--name", "mane"],
    ]
    .concat();
    store.run("annotate", &mane);
    let rows = store.table("chr1", "mane");
    assert_eq!(rows[0], "100 A G G1 E1 MODERATE . missense_variant NA 0.5");
    assert_eq!(rows[4], "300 G A G1 E1 HIGH HC stop_gained 0.002 NA");
    let known = store.run("inspect", &[]);
    assert_eq!(known["annotations"][0]["name"], "default");
    assert_eq!(known["annotations"][1]["name"], "mane");
}

#[test]
fn tables_and_snpeff_are_read_and_an_import_replaces_the_last() {
    let store = Store::new();
    // One row per gene, not sorted, and the variant at 200 is written with more bases than needed.
    let table = store.write(
        "a.tsv",
        "gene\tchrom\tpos\tref\talt\timpact\tCADD\tconsequence\n\
         G2\t1\t300\tG\tA\tLOW\t.\t.\n\
         G1\t1\t100\tA\tG\tHIGH\t31\tstop_gained,splice_region_variant\n\
         G1\t1\t300\tG\tA\tHIGH\t12.5\t.\n\
         G1\t1\t199\tTCAGG\tTCG\tHIGH\t7\t.\n",
    );
    let report = store.run("annotate", &["--input", &table, "--fields", "CADD"]);
    assert_eq!(report["alleles_annotated"], 3);
    let rows = store.table("chr1", "default");
    assert_eq!(
        rows[0],
        "100 A G G1 . HIGH . splice_region_variant&stop_gained 31"
    );
    assert_eq!(rows[3], "200 CAG C G1 . HIGH . . 7");
    assert_eq!(rows[4], "300 G A G2,G1 .,. LOW,HIGH .,. .,. NA;12.5");

    let header = "##fileformat=VCFv4.2\n##SnpEffVersion=\"5.2\"\n##INFO=<ID=ANN,Number=.,Type=String,\
                  Description=\"Functional annotations: 'Allele | Annotation | Annotation_Impact | \
                  Gene_Name | Gene_ID | Feature_Type' \">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let first = store.write(
        "1.vcf",
        &format!(
            "{header}chr1\t100\t.\tA\tG,T\t.\t.\tANN=T|stop_gained|HIGH|G1|1|t,\
             G|missense_variant|MODERATE|G1|1|t\n"
        ),
    );
    let second = store.write(
        "2.vcf",
        &format!("{header}chr2\t50\t.\tT\tC\t.\t.\tANN=C|intergenic_region|MODIFIER||||\n"),
    );
    let report = store.run("annotate", &["--input", &first, &second]);
    assert_eq!(report["alleles_annotated"], 3);
    assert_eq!(report["genes"], 1);
    let rows = store.table("chr1", "default");
    assert_eq!(rows[0], "100 A G G1 1 MODERATE . missense_variant");
    assert_eq!(rows[1], "100 A T G1 1 HIGH . stop_gained");
    assert_eq!(rows[4], "300 G A NA NA NA NA NA");
    assert_eq!(
        store.table("chr2", "default"),
        ["50 T C . . MODIFIER . intergenic_region"]
    );
}

#[test]
fn an_annotation_survives_new_samples_and_forgets_erased_ones() {
    let store = Store::new();
    let table = store.write(
        "a.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tX\nchr1\t100\tA\tG\tG1\t1\nchr1\t100\tA\tT\tG1\t2\nchr1\t300\tG\tA\tG1\t3\n",
    );
    store.run("annotate", &["--input", &table, "--fields", "X"]);
    let new = store.write(
        "new.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n\
         chr1\t100\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n",
    );
    store.run("ingest", &["--input", &new, "--subject-id", "3"]);
    let rows = store.table("chr1", "default");
    assert_eq!(rows.len(), 7);
    assert!(rows.contains(&"100 A C NA NA NA NA NA NA".to_owned()));
    assert!(rows.contains(&"100 A G G1 . . . . 1".to_owned()));
    assert!(rows.contains(&"100 A T G1 . . . . 2".to_owned()));

    // Only S1 carries A>G at 100 and G>A at 300.
    store.run("delete", &["--shred-subject", "1"]);
    let rows = store.table("chr1", "default");
    assert!(rows.contains(&"100 A T G1 . . . . 2".to_owned()));
    assert!(
        !rows
            .iter()
            .any(|r| r.starts_with("100 A G") || r.starts_with("300 "))
    );
    let known = store.run("inspect", &[]);
    assert_eq!(known["annotations"][0]["alleles"], 2);
}

fn layer(store: &Store) -> PathBuf {
    store.path("store/warptile_meta/annotations/default.wann")
}

#[test]
fn wrong_input_is_refused() {
    let store = Store::new();
    let plain = store.write("plain.vcf", COHORT);
    let err = store.error("annotate", &["--input", &plain]);
    assert!(err.contains("no CSQ (VEP) or ANN (SnpEff) field"), "{err}");
    let table = "CHROM\tPOS\tREF\tALT\tIMPACT\nchr1\t100\tA\tG\tHIGH\n";
    let good = store.write("good.tsv", table);
    let err = store.error("annotate", &["--input", &good, "--fields", "CADD"]);
    assert!(err.contains("no field \"CADD\""), "{err}");
    let elsewhere = store.write("elsewhere.tsv", &table.replace("100", "101"));
    let err = store.error("annotate", &["--input", &elsewhere]);
    assert!(err.contains("another genome build"), "{err}");
    let bad = store.write("bad.tsv", &table.replace("HIGH", "high-ish"));
    let err = store.error("annotate", &["--input", &bad]);
    assert!(err.contains("line 2: unknown impact"), "{err}");
    let err = store.error("annotate", &["--input", &good, "--name", "../x"]);
    assert!(err.contains("annotation layer name"), "{err}");
    let query = ["--mode", "summary", "--contig", "chr1", "--annotation", "x"];
    let err = store.error("query", &query);
    assert!(err.contains("the store has: none"), "{err}");

    store.run("annotate", &["--input", &good]);
    let mut bytes = fs::read(layer(&store)).unwrap();
    let last = bytes.len() - 1;
    bytes[last] ^= 1;
    fs::write(layer(&store), bytes).unwrap();
    let query = [
        "--mode",
        "summary",
        "--contig",
        "chr1",
        "--annotation",
        "default",
    ];
    store.error("query", &query);
}

/// gnomAD names the field `vep`, and does not escape the commas of LOFTEE.
#[test]
fn annotation_of_gnomad_is_read() {
    let store = Store::new();
    let path = store.write(
        "gnomad.vcf",
        "##fileformat=VCFv4.2\n##INFO=<ID=vep,Number=.,Type=String,Description=\"Consequence \
         annotations from Ensembl VEP. Format: Allele|Consequence|IMPACT|SYMBOL|Gene|LoF|LoF_info\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t.\t.\tvep=G|splice_donor_variant|HIGH|G1|E1|HC|INTRON_SIZE:9,\
         PERCENTILE:0.5,T|missense_variant|MODERATE|G1|E1||,G|intron_variant|MODIFIER|G2|E2||\n",
    );
    let done = store.run("annotate", &["--input", &path]);
    assert_eq!(done["alleles_annotated"], 2);
    let rows = store.table("chr1", "default");
    let has = |start: &str| rows.iter().any(|r| r.starts_with(start));
    assert!(has("100 A G G1,G2 E1,E2 HIGH,MODIFIER HC,."), "{rows:?}");
    assert!(has("100 A T G1 E1 MODERATE ."), "{rows:?}");
}

#[test]
fn output_of_vep_rs_is_read() {
    let store = Store {
        dir: tempfile::tempdir().unwrap(),
    };
    store.run("init", &[]);
    let vcf = store.write(
        "cohort.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr21,length=46709983>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n\
         chr21\t18281038\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t0/0\n\
         chr21\t25714639\t.\tG\tA,C,GT\t.\tPASS\t.\tGT\t1/2\t0/3\n\
         chr21\t30215764\t.\tG\tT\t.\tPASS\t.\tGT\t0/1\t0/0\n\
         chr21\t32631163\t.\tC\tCA\t.\tPASS\t.\tGT\t0/1\t0/0\n",
    );
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    let input = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/vep_rs");
    let compressed = input.join("vep-rs.vcf.gz");
    let done = store.run("annotate", &["--input", compressed.to_str().unwrap()]);
    assert_eq!(done["alleles_annotated"], 6);
    let rows: Vec<String> = store
        .table("chr21", "default")
        .iter()
        .map(|row| row.split(' ').take(7).collect::<Vec<_>>().join(" "))
        .collect();
    let jam2 = "ATP5PF,JAM2 ENSG00000154723,ENSG00000154721";
    assert_eq!(
        rows,
        [
            "18281038 A G TMPRSS15 ENSG00000154646 HIGH HC".to_owned(),
            format!("25714639 G A {jam2} MODIFIER,HIGH .,HC"),
            format!("25714639 G C {jam2} MODIFIER,HIGH .,HC"),
            format!("25714639 G GT {jam2} MODIFIER,LOW .,."),
            "30215764 G T CLDN8,LINC00307 ENSG00000156284,ENSG00000227342 HIGH,MODIFIER LC,."
                .to_owned(),
            "32631163 C CA SYNJ1 ENSG00000159082 HIGH LC".to_owned(),
        ]
    );
    let known = store.run("inspect", &[]).to_string();
    assert!(known.contains("##vep-rs=1.1.0"), "{known}");

    // A download that broke off must not pass for a complete file.
    let mut bytes = fs::read(&compressed).unwrap();
    bytes.truncate(bytes.len() / 2);
    fs::write(store.path("part.vcf.gz"), bytes).unwrap();
    let part = store.path("part.vcf.gz");
    store.error("annotate", &["--input", part.to_str().unwrap()]);
    let default_format = store.write(
        "out.txt",
        "## vep-rs 1.1.0\n#Uploaded_variation\tLocation\tAllele\tExtra\n",
    );
    let err = store.error("annotate", &["--input", &default_format]);
    assert!(err.contains("run it with --json"), "{err}");
}
