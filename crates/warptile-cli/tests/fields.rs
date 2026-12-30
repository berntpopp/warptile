//! End-to-end tests of `warptile fields`.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fs;

use common::{HEADER, Store, one_site_vcf};
use serde_json::{Value, json};

const COHORT: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tP1\tP2\tP3\n\
                      chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT\t0/1\t0/2\t0/0\n\
                      chr1\t200\t.\tCAG\tC\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0\n\
                      chr1\t70000\t.\tG\tGA\t.\tPASS\t.\tGT\t0/0\t0/1\t0/0\n";

const ANNOTATION: &str = "CHROM\tPOS\tREF\tALT\tGENE\tIMPACT\tCONSEQUENCE\tgnomAD_AF\tCADD\n\
    chr1\t100\tA\tG\tPKD1\tHIGH\tstop_gained&splice_region_variant\t0.0001\t35\n\
    chr1\t100\tA\tG\tPKD2\tMODIFIER\tintron_variant\t0.0001\t35\n\
    chr1\t100\tA\tT\tPKD1\tMODERATE\tmissense_variant\t.\t22.5\n\
    chr1\t200\tCAG\tC\tPKD1\tHIGH\tstop_gained\t0.2\t.\n";

fn text(store: &Store, args: &[&str]) -> String {
    let out = store.output("fields", args);
    let err = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{args:?}: {err}");
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn coverage_and_kits_are_told_apart() {
    let store = full_store();
    let depth = store.write("depth.bed", "chr1\t0\t100000\t25\n");
    store.run("coverage", &["--input", &depth, "--sample", "P1,P2"]);
    let kit = store.path("kit.bed");
    store.run(
        "coverage",
        &["--input", &kit, "--sample", "P3", "--targets"],
    );
    let found = store.run("fields", &["depth", "--json"]);
    let depth = field(&found, "genotypes", "depth");
    assert_eq!([&depth["present"], &depth["of"]], [3, 3]);
    // Target regions reach every level.
    let levels = json!([{ "value": "10", "count": 3 }, { "value": "20", "count": 3 }]);
    assert_eq!(depth["values"], levels);
    let meaning = depth["meaning"].as_str().unwrap();
    assert!(
        meaning.contains("target regions only for 1 samples"),
        "{meaning}"
    );
}

#[test]
fn text_fields_of_annotations_have_their_values() {
    let store = full_store();
    let header = "##fileformat=VCFv4.2\n##INFO=<ID=CLNSIG,Number=.,Type=String,Description=\"x\">\n\
                  ##INFO=<ID=CLNHGVS,Number=.,Type=String,Description=\"x\">\n\
                  #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let records = "chr1\t100\t.\tA\tG\t.\t.\tCLNSIG=Pathogenic/Likely_pathogenic;CLNHGVS=g.100\n\
                   chr1\t200\t.\tCAG\tC\t.\t.\tCLNSIG=Pathogenic\n";
    let vcf = store.write("clinvar.vcf", &format!("{header}{records}"));
    let args = [
        "--input",
        &vcf,
        "--name",
        "clinvar",
        "--text-fields",
        "CLNSIG,CLNHGVS",
    ];
    store.run("annotate", &args);
    let table = text(&store, &[]);
    assert!(
        table.contains("Annotation clinvar, from clinvar.vcf"),
        "{table}"
    );
    assert!(table.contains("Likely_pathogenic, Pathogenic"), "{table}");
    let one = store.run("fields", &["clnsig", "--json"]);
    let field = field(&one, "annotation", "CLNSIG");
    assert_eq!([&field["present"], &field["of"]], [2, 4]);
    let values = json!([
        { "value": "Pathogenic", "count": 2 }, { "value": "Likely_pathogenic", "count": 1 }
    ]);
    assert_eq!(field["values"], values);
    assert!(text(&store, &["likely_path"]).contains("Likely_pathogenic"));
}

/// The field `name` of the JSON output.
fn field(found: &Value, section: &str, name: &str) -> Value {
    let sections = found["sections"].as_array().unwrap();
    let section = sections.iter().find(|s| s["section"] == section);
    let fields = section.unwrap()["fields"].as_array().unwrap();
    fields.iter().find(|f| f["name"] == name).unwrap().clone()
}

/// A store with all that `fields` can show.
fn full_store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("cohort.vcf", &format!("{HEADER}{COHORT}"));
    store.run(
        "ingest",
        &["--input", &vcf, "--modality", "srs-wgs", "--bulk-load"],
    );
    let exome = store.write("exome.vcf", &one_site_vcf("P1", 100));
    store.run(
        "ingest",
        &[
            "--input",
            &exome,
            "--modality",
            "srs-wes",
            "--subject-id",
            "1",
        ],
    );
    let table = store.write("a.tsv", ANNOTATION);
    let args = [
        "--input",
        &table,
        "--name",
        "vep",
        "--fields",
        "gnomAD_AF,CADD",
    ];
    store.run("annotate", &args);
    let samples = "sample\tstatus\tage\tbatch\nP1\tcase\t61\tb1\nP2\tcontrol\t40.5\tb2\nP3\tcontrol\tNA\tb2\n";
    let samples = store.write("samples.tsv", samples);
    store.run("samples", &["--input", &samples]);
    let bed = store.write("kit.bed", "chr1\t50\t150\n");
    store.run("regions", &["--add", &format!("kit={bed}"), "--json"]);
    store
}

#[test]
fn everything_in_the_store_is_listed() {
    let store = full_store();
    let table = text(&store, &[]);
    for part in [
        "Every allele (4 in the store)",
        "Annotation vep, from a.tsv (needs --annotation vep)",
        "impact",
        "ascending: MODIFIER, MODERATE, HIGH",
        "intron_variant, missense_variant,\n",
        "symbol: 2 values",
        "1 regions, 100 bases, from kit.bed",
        "Example: --annotation vep --where 'impact >= MODERATE and rare(gnomAD_AF, 0.001) and \
         any(cases, carrier) and none(controls, carrier)'",
    ] {
        assert!(table.contains(part), "{part}: {table}");
    }
    assert!(
        table
            .lines()
            .all(|l| l.len() <= 100 || l.starts_with("Example")),
        "{table}"
    );

    let found = store.run("fields", &["--json"]);
    assert_eq!(found["example"]["annotation"], "vep");
    let example = found["example"]["where"].as_str().unwrap();
    let selected = store.run("query", &["--where", example, "--annotation", "vep"]);
    assert_eq!(selected["mode"], "summary");
    let groups = ["everyone", "cases", "controls"];
    let counts = groups.map(|g| field(&found, "groups", g)["present"].clone());
    assert_eq!(counts, [3, 1, 2]);
    let used = ["srs-wgs", "srs-wes"].map(|t| field(&found, "technologies", t)["present"].clone());
    assert_eq!(used, [3, 1]);
    let age = field(&found, "attributes", "age");
    assert_eq!(
        (&age["present"], &age["type"]),
        (&json!(2), &json!("number"))
    );
    assert_eq!([&age["min"], &age["max"]], [40.5, 61.0]);
    let batch = field(&found, "attributes", "batch");
    let counted = json!([{ "value": "b2", "count": 2 }, { "value": "b1", "count": 1 }]);
    assert_eq!(batch["values"], counted);
    // Without a full read there are no counts, and long lists only have a length.
    let gene = field(&found, "annotation", "gene");
    assert_eq!(
        (&gene["different"], &gene["values"]),
        (&json!(2), &Value::Null)
    );
    assert_eq!(field(&found, "annotation", "CADD")["present"], Value::Null);
}

#[test]
fn counts_of_annotations_are_exact() {
    let store = full_store();
    let found = store.run("fields", &["--json", "--stats"]);
    let count = |name: &str| {
        let field = field(&found, "annotation", name);
        let values = field["values"].as_array().unwrap().iter();
        let values = values.map(|v| format!("{}={}", v["value"].as_str().unwrap(), v["count"]));
        (
            field["present"].clone(),
            values.collect::<Vec<_>>().join(" "),
        )
    };
    assert_eq!(count("gene"), (json!(3), "PKD1=3 PKD2=1".to_owned()));
    assert_eq!(
        count("impact"),
        (json!(3), "MODIFIER=1 MODERATE=1 HIGH=2".to_owned())
    );
    let effects = "stop_gained=2 intron_variant=1 missense_variant=1 splice_region_variant=1";
    assert_eq!(count("effect"), (json!(3), effects.to_owned()));
    let cadd = field(&found, "annotation", "CADD");
    assert_eq!([&cadd["present"], &cadd["of"]], [2, 4]);
    assert_eq!([&cadd["min"], &cadd["max"]], [22.5, 35.0]);
    let frequency = field(&found, "annotation", "gnomAD_AF");
    assert_eq!([&frequency["min"], &frequency["max"]], [0.0001, 0.2]);
    let types = field(&found, "alleles", "type")["values"].clone();
    let expected = json!([
        { "value": "snv", "count": 2 }, { "value": "del", "count": 1 }, { "value": "ins", "count": 1 }
    ]);
    assert_eq!(types, expected);

    // One field alone has the same counts, whatever the case of its name.
    let one = store.run("fields", &["EFFECT", "--json"]);
    assert_eq!(one["sections"].as_array().unwrap().len(), 1);
    assert_eq!(
        field(&one, "annotation", "effect"),
        field(&found, "annotation", "effect")
    );
    let one = text(&store, &["cadd"]);
    assert!(one.contains("present: 2 of 4 alleles, missing: 2"), "{one}");
    assert!(one.contains("smallest: 22.5, largest: 35"), "{one}");
}

#[test]
fn text_finds_names_and_values() {
    let store = full_store();
    let found = store.run("fields", &["missense", "--json"]);
    let effect = field(&found, "annotation", "effect");
    assert_eq!(effect["values"], json!([{ "value": "missense_variant" }]));
    let found = store.run("fields", &["pkd2", "--json"]);
    assert_eq!(
        field(&found, "annotation", "gene")["values"],
        json!([{ "value": "PKD2" }])
    );
    assert!(text(&store, &["gnom"]).contains("gnomAD_AF"));
    let err = store.fail("fields", &["nothing-like-it"]);
    assert!(
        err.contains("neither in a name nor in a known value"),
        "{err}"
    );
}

#[test]
fn a_bare_store_has_an_example_too() {
    let store = Store::init(&["--plaintext"]);
    let empty = text(&store, &[]);
    assert!(empty.contains("Every allele (0 in the store)"), "{empty}");
    let vcf = store.write("a.vcf", &one_site_vcf("alice", 100));
    store.run("ingest", &["--input", &vcf]);
    let table = text(&store, &["--stats"]);
    let end = "\nExample: --where 'af < 0.01 and any(everyone, het)'\n";
    assert!(table.ends_with(end), "{table}");
    store.run("query", &["--where", "af < 0.01 and any(everyone, het)"]);
    assert!(
        !table.contains("Annotation") && !table.contains("Region sets"),
        "{table}"
    );
}

#[test]
fn damage_and_odd_codes_are_named() {
    let store = full_store();
    let samples = store.write("s.tsv", "sample\tstatus\nP1\tunclear\n");
    store.run("samples", &["--input", &samples]);
    let table = text(&store, &[]);
    assert!(table.contains("No cases and controls"), "{table}");
    let file = store.path("store/warptile_meta/annotations/vep.wann");
    let mut bytes = fs::read(&file).unwrap();
    bytes[30] ^= 1;
    fs::write(&file, bytes).unwrap();
    assert!(store.fail("fields", &[]).contains("vep"));
}
