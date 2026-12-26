//! End-to-end tests of `warptile annotate --input --text-fields`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::Store;
use serde_json::{Value, json};

const COHORT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT\t0/1\t0/2
chr1\t200\t.\tCAG\tC\t.\tPASS\t.\tGT\t0/1\t0/0
chr1\t300\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/1
chr1\t70000\t.\tG\tA\t.\tPASS\t.\tGT\t0/0\t0/1
";

const VEP_HEADER: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
Format: Allele|Consequence|IMPACT|SYMBOL|Gene|HGVSp|SIFT|CLIN_SIG|Existing_variation|MOTIF\">
##INFO=<ID=NOTE,Number=A,Type=String,Description=\"Note\">
##INFO=<ID=LIST,Number=.,Type=String,Description=\"List\">
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"Flag\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
";

fn store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("cohort.vcf", COHORT);
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    store
}

/// Of each allele the position, `ALT`, and the columns from `GENE`, without those named in `skip`.
fn rows(store: &Store, skip: &[&str]) -> Vec<String> {
    let out = store.path("out.tsv");
    let args = ["--mode", "summary", "--contig", "chr1", "--out", &out];
    store.run("query", &[&args[..], &["--annotation", "default"]].concat());
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let wanted = |i: usize| i == 1 || i == 3 || (i >= 13 && !skip.contains(&header[i]));
    let mut out: Vec<(u32, String)> = lines
        .map(|cells| {
            assert_eq!(cells.len(), header.len());
            let kept = cells.iter().enumerate().filter(|(i, _)| wanted(*i));
            let kept: Vec<&str> = kept.map(|(_, c)| *c).collect();
            (cells[1].parse().unwrap(), kept.join(" "))
        })
        .collect();
    out.sort();
    out.into_iter().map(|(_, row)| row).collect()
}

const EFFECTS: [&str; 4] = ["GENE_ID", "IMPACT", "LOF", "CONSEQUENCE"];

fn text_fields(store: &Store) -> Value {
    store.run("inspect", &[])["annotations"][0]["text_fields"].clone()
}

fn layer(store: &Store) -> Vec<u8> {
    fs::read(store.path("store/warptile_meta/annotations/default.wann")).unwrap()
}

fn error(store: &Store, args: &[&str]) -> String {
    let out = store.output("annotate", args);
    assert!(!out.status.success(), "{args:?} succeeded");
    String::from_utf8(out.stderr).unwrap()
}

#[test]
fn text_of_vep_reaches_its_allele_and_gene() {
    let store = store();
    let records = [
        // Two transcripts of G1, and T has other values than G.
        "chr1\t100\t.\tA\tG,T\t.\t.\tNOTE=for%3BG,.;CSQ=\
         G|missense_variant|MODERATE|G1|E1|P1:p.Lys1Arg|deleterious(0.01)|pathogenic/likely_pathogenic&benign|rs1&COSV1|,\
         G|missense_variant|MODERATE|G1|E1|P2:p.Lys9Arg|tolerated(0.4)|pathogenic/likely_pathogenic&benign|rs1&COSV1|,\
         T|synonymous_variant|LOW|G1|E1|P1:p.Lys1%3D|||rs2|",
        // Three things at one place: two genes and a motif outside genes.
        "chr1\t300\t.\tG\tA\t.\t.\tCSQ=\
         A|stop_gained|HIGH|G1|E1|P1:p.Trp5Ter||conflicting_interpretations_of_pathogenicity||,\
         A|missense_variant|MODERATE|G2|E2|P3:p.Gly7Ser|tolerated(1)|conflicting_interpretations_of_pathogenicity||,\
         A|TF_binding_site_variant|MODIFIER|||||conflicting_interpretations_of_pathogenicity||M1",
        "chr1\t70000\t.\tG\tA\t.\t.\tCSQ=A|intron_variant|MODIFIER|G3|E3|||||",
    ];
    let vcf = store.write("vep.vcf", &format!("{VEP_HEADER}{}\n", records.join("\n")));
    let fields = "HGVSp,SIFT,CLIN_SIG,Existing_variation,MOTIF,NOTE";
    let report = store.run("annotate", &["--input", &vcf, "--text-fields", fields]);
    assert_eq!(report["text_fields"][2], "CLIN_SIG");
    let conflict = "conflicting_interpretations_of_pathogenicity";
    assert_eq!(
        rows(&store, &EFFECTS),
        [
            "100 G G1 P1:p.Lys1Arg,P2:p.Lys9Arg deleterious,tolerated \
             benign,likely_pathogenic,pathogenic COSV1,rs1 NA for%3BG"
                .to_owned(),
            "100 T G1 P1:p.Lys1= NA NA rs2 NA NA".to_owned(),
            "200 C NA NA NA NA NA NA NA".to_owned(),
            format!(
                "300 A .,G1,G2 NA;P1:p.Trp5Ter;P3:p.Gly7Ser NA;NA;tolerated {conflict} NA M1;NA;NA NA"
            ),
            "70000 A G3 NA NA NA NA NA NA".to_owned(),
        ]
    );
    let known = text_fields(&store);
    assert_eq!(known[2]["name"], "CLIN_SIG");
    let terms = ["benign", conflict, "likely_pathogenic", "pathogenic"];
    assert_eq!(known[2]["values"], json!(terms));

    // The order of the records and transcripts does not change the texts.
    let before = rows(&store, &EFFECTS);
    let mut reversed = records;
    reversed.reverse();
    let vcf = store.write("rev.vcf", &format!("{VEP_HEADER}{}\n", reversed.join("\n")));
    store.run("annotate", &["--input", &vcf, "--text-fields", fields]);
    assert_eq!(rows(&store, &EFFECTS), before);
    assert_eq!(text_fields(&store), known);
}

#[test]
fn the_file_of_clinvar_is_read_without_an_annotator() {
    let store = store();
    let header = "##fileformat=VCFv4.1\n\
        ##INFO=<ID=CLNSIG,Number=.,Type=String,Description=\"Aggregate classification\">\n\
        ##INFO=<ID=CLNDN,Number=.,Type=String,Description=\"Preferred disease name\">\n\
        #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let vcf = store.write(
        "clinvar.vcf",
        &format!(
            "{header}\
             1\t100\t11\tA\tG\t.\t.\tCLNDN=Deafness,_autosomal|not_provided;CLNSIG=Pathogenic/Likely_pathogenic|risk_factor\n\
             1\t100\t12\tA\tT\t.\t.\tCLNSIG=Conflicting_interpretations_of_pathogenicity\n\
             1\t200\t13\tCAG\tC\t.\t.\tCLNSIG=Pathogenic,_low_penetrance\n\
             1\t300\t14\tG\tA\t.\t.\tCLNDN=not_provided\n"
        ),
    );
    let done = store.run(
        "annotate",
        &["--input", &vcf, "--text-fields", "CLNSIG,CLNDN"],
    );
    assert_eq!(done["origin"]["files"][0]["format"], "INFO");
    assert_eq!(done["genes"], 0);
    assert_eq!(
        rows(&store, &EFFECTS),
        [
            "100 G . Likely_pathogenic,Pathogenic,risk_factor Deafness%2C_autosomal,not_provided",
            "100 T . Conflicting_interpretations_of_pathogenicity NA",
            "200 C . Pathogenic,low_penetrance NA",
            "300 A . NA not_provided",
            "70000 A NA NA NA",
        ]
    );
}

#[test]
fn tables_keep_text_per_gene_and_erasure_removes_it() {
    let store = store();
    let genes = store.write(
        "genes.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tHGVSp\tX\n\
         chr1\t300\tG\tA\tG2\tp.Two\t2\n\
         chr1\t100\tA\tG\tG1\tp.OnlyOfS1\t1\n\
         chr1\t300\tG\tA\tG1\tp.One\t2\n\
         chr1\t70000\tG\tA\tG1\tp.One\t.\n",
    );
    let import = ["--fields", "X", "--text-fields", "HGVSp"];
    store.run("annotate", &[&["--input", &genes], &import[..]].concat());
    // G2 is before G1 because the file names it first.
    assert_eq!(
        rows(&store, &EFFECTS),
        [
            "100 G G1 1 p.OnlyOfS1",
            "100 T NA NA NA",
            "200 C NA NA NA",
            "300 A G2,G1 2 p.Two;p.One",
            "70000 A G1 NA p.One",
        ]
    );
    assert_eq!(text_fields(&store)[0]["distinct"], 3);
    // Only S1 has A>G at 100.
    store.run("delete", &["--shred-subject", "1"]);
    let found = text_fields(&store);
    assert_eq!(found[0]["values"], json!(["p.One", "p.Two"]));
    let left = rows(&store, &EFFECTS);
    assert!(
        left.contains(&"300 A G2,G1 2 p.Two;p.One".to_owned()),
        "{left:?}"
    );

    // Without a column for genes, a text is about the allele.
    let alleles = store.write(
        "alleles.tsv",
        "CHROM\tPOS\tREF\tALT\tCLIN_SIG\nchr1\t300\tG\tA\tVUS\nchr1\t300\tG\tA\tbenign/VUS\n",
    );
    store.run(
        "annotate",
        &["--input", &alleles, "--text-fields", "CLIN_SIG"],
    );
    let left = rows(&store, &EFFECTS);
    assert!(left.contains(&"300 A . VUS,benign".to_owned()), "{left:?}");
}

#[test]
fn layers_without_text_stay_version_1_and_wrong_use_is_refused() {
    let store = store();
    let vcf = store.write(
        "vep.vcf",
        &format!("{VEP_HEADER}chr1\t300\t.\tG\tA\t.\t.\tLIST=a,b;CSQ=A|x|LOW|G1|E1|||||\n"),
    );
    store.run("annotate", &["--input", &vcf]);
    assert_eq!(layer(&store)[..8], *b"WANL\x01\x00\x00\x00");
    assert_eq!(text_fields(&store), json!([]));
    store.run("annotate", &["--input", &vcf, "--text-fields", "LIST"]);
    assert_eq!(layer(&store)[..8], *b"WANL\x02\x00\x00\x00");
    assert!(rows(&store, &EFFECTS).contains(&"300 A G1 a,b".to_owned()));

    for (args, expected) in [
        (&["--text-fields", "CLNSIG"][..], "no field \"CLNSIG\""),
        (&["--text-fields", "DB"], "is a flag"),
        (&["--text-fields", "HGVSp,HGVSp"], "more than once"),
        (
            &["--text-fields", "NOTE", "--fields", "NOTE"],
            "more than once",
        ),
    ] {
        let err = error(&store, &[&["--input", &vcf], args].concat());
        assert!(err.contains(expected), "{args:?}: {err}");
    }
    let several = store.write(
        "several.vcf",
        &format!("{VEP_HEADER}chr1\t100\t.\tA\tG,T\t.\t.\tLIST=a,b\n"),
    );
    let err = error(&store, &["--input", &several, "--text-fields", "LIST"]);
    assert!(
        err.contains("line 7") && err.contains("bcftools norm"),
        "{err}"
    );
}
