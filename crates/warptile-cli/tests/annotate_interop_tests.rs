//! End-to-end interoperability tests for `warptile annotate` (issue #68):
//! 1. CSQ trailing-column commas (`vep-rs --plugin dbNSFP` / `--custom`).
//! 2. `NumberRule::read` separators (`&`, `,`, `;`) and VCF `Number=` (`A`, `R`, `.`, `1`, fixed `N`).
//! 3. Sites-only annotation VCFs with numeric-only `--fields` (gnomAD / CADD).
//! 4. Built-in `VCF_QUAL` and `VCF_FILTER` fields on VCFs.
//! 5. Incremental `annotate --vep`: execution-flag fingerprinting, `##contig` headers,
//!    empty-row seen-allele tracking, and batched window streaming (> 64 windows).
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

mod common;

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

use common::Store;

const COHORT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT\t0/1\t0/2
chr1\t200\t.\tG\tA\t.\tPASS\t.\tGT\t0/1\t0/0
chr1\t300\t.\tC\tT\t.\tPASS\t.\tGT\t0/0\t0/1
chr2\t50\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\t0/1
";

fn cohort_store() -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("cohort.vcf", COHORT);
    store.run("ingest", &["--input", &vcf, "--bulk-load"]);
    store
}

/// Returns `POS ALT <cols from GENE onward>` sorted by `(POS, ALT)` for a contig.
fn summary_rows(store: &Store, contig: &str) -> Vec<String> {
    let out = store.path("out.tsv");
    let args = [
        "--mode",
        "summary",
        "--contig",
        contig,
        "--annotation",
        "default",
        "--out",
        &out,
    ];
    store.run("query", &args);
    let text = fs::read_to_string(&out).unwrap();
    let mut lines = text.lines().map(|l| l.split('\t').collect::<Vec<_>>());
    let header = lines.next().unwrap();
    let gene_col = header.iter().position(|h| *h == "GENE").unwrap();
    let mut rows: Vec<(u32, String)> = lines
        .map(|cells| {
            let mut picked = vec![cells[1], cells[3]];
            picked.extend_from_slice(&cells[gene_col..]);
            (cells[1].parse().unwrap(), picked.join(" "))
        })
        .collect();
    rows.sort();
    rows.into_iter().map(|(_, r)| r).collect()
}

/// Returns `POS ALT` of rows matching a `--where` filter on annotation `default`.
fn query_where(store: &Store, expr: &str) -> Vec<String> {
    let out = store.path("where.tsv");
    store.run(
        "query",
        &["--where", expr, "--annotation", "default", "--out", &out],
    );
    let text = fs::read_to_string(&out).unwrap();
    let mut rows: Vec<String> = text
        .lines()
        .skip(1)
        .map(|l| {
            let c: Vec<&str> = l.split('\t').collect();
            format!("{} {}", c[1], c[3])
        })
        .collect();
    rows.sort();
    rows
}

#[test]
fn csq_trailing_column_commas_do_not_corrupt_transcripts() {
    let store = cohort_store();
    // Mirrors `vep-rs --plugin dbNSFP` + `--custom`: trailing CSQ column has multiple commas,
    // empty trailing values, and middle-column LOFTEE commas in the same record.
    let vcf = store.write(
        "vep_dbnsfp.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Consequence annotations from Ensembl VEP. \
         Format: Allele|Consequence|IMPACT|SYMBOL|Gene|LoF_info|dbNSFP_REVEL_score\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t.\t.\tCSQ=\
         G|missense_variant|MODERATE|G1|E1|INTRON_SIZE:9,PCT:0.5|.,0.027,\
         G|stop_gained|HIGH|G1|E1||0.812,.,0.95,\
         T|synonymous_variant|LOW|G2|E2||,\
         T|missense_variant|MODERATE|G2|E2||0.4,0.6\n\
         chr1\t200\t.\tG\tA\t.\t.\tCSQ=\
         A|missense_variant|MODERATE|G3|E3||.,0.73\n",
    );
    let report = store.run(
        "annotate",
        &["--input", &vcf, "--fields", "dbNSFP_REVEL_score"],
    );
    assert_eq!(report["alleles_annotated"], 3);
    let rows = summary_rows(&store, "chr1");
    assert_eq!(
        rows,
        [
            "100 G G1 E1 HIGH . missense_variant&stop_gained 0.95",
            "100 T G2 E2 MODERATE . missense_variant&synonymous_variant 0.6",
            "200 A G3 E3 MODERATE . missense_variant 0.73",
            "300 T NA NA NA NA NA NA",
        ]
    );

    // Trailing custom text column with commas (e.g. vep-rs --custom ClinVar_CLNSIG).
    let custom = store.write(
        "vep_custom.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene|ClinVar_CLNSIG\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t.\t.\tCSQ=\
         G|missense_variant|MODERATE|G1|E1|Pathogenic,_low_penetrance,\
         T|synonymous_variant|LOW|G2|E2|Likely_benign\n",
    );
    store.run(
        "annotate",
        &["--input", &custom, "--text-fields", "ClinVar_CLNSIG"],
    );
    let rows = summary_rows(&store, "chr1");
    assert_eq!(
        rows[0],
        "100 G G1 E1 MODERATE . missense_variant Pathogenic,low_penetrance"
    );
    assert_eq!(
        rows[1],
        "100 T G2 E2 LOW . synonymous_variant Likely_benign"
    );
}

#[test]
fn snpsift_number_dot_r_a_and_separators_parse_accurately() {
    let store = cohort_store();
    let vcf = store.write(
        "snpsift.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Alt allele frequency\">\n\
         ##INFO=<ID=AD_SUM,Number=R,Type=Integer,Description=\"Ref and alt depth sums\">\n\
         ##INFO=<ID=dbNSFP_REVEL_score,Number=.,Type=Float,Description=\"REVEL scores across transcripts\">\n\
         ##INFO=<ID=dbNSFP_SIFT_score,Number=.,Type=Float,Description=\"SIFT scores across transcripts\">\n\
         ##INFO=<ID=PAIR_SCORE,Number=2,Type=Float,Description=\"Two fixed scores\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t.\t.\tAF=0.01,0.25;AD_SUM=100,15,40;dbNSFP_REVEL_score=.,0.027;dbNSFP_SIFT_score=0.85,0.01;PAIR_SCORE=0.2,0.8\n\
         chr1\t200\t.\tG\tA\t.\t.\tAF=0.05;AD_SUM=50,12;dbNSFP_REVEL_score=.,0.91,0.4;dbNSFP_SIFT_score=.,0.03;PAIR_SCORE=.,0.5\n\
         chr1\t300\t.\tC\tT\t.\t.\tAF=.;AD_SUM=.;dbNSFP_REVEL_score=.,.;dbNSFP_SIFT_score=.;PAIR_SCORE=.\n",
    );
    let fields = "AF,AD_SUM,dbNSFP_REVEL_score,dbNSFP_SIFT_score,PAIR_SCORE";
    let out = store.output("annotate", &["--input", &vcf, "--fields", fields]);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stderr = String::from_utf8_lossy(&out.stderr);
    // Ambiguous multiallelic Number=. with values.len() == alts emits a warning.
    assert!(
        stderr.contains("dbNSFP_REVEL_score (Number=.) has 2 comma-separated values"),
        "expected ambiguity warning in stderr: {stderr}"
    );
    let report: serde_json::Value = serde_json::from_slice(&out.stdout).unwrap();
    assert_eq!(report["origin"]["files"][0]["format"], "INFO");
    assert_eq!(report["alleles_annotated"], 4);

    let rows = summary_rows(&store, "chr1");
    assert_eq!(
        rows,
        [
            // Number=A indexes G->0.01, T->0.25; Number=R skips ref 100 -> G:15, T:40;
            // Number=. applies NumberRule across all scores (NOT mis-mapping . to G and 0.027 to T!).
            "100 G . . . . . 0.01 15 0.027 0.01 0.8",
            "100 T . . . . . 0.25 40 0.027 0.01 0.8",
            // Biallelic with 3 comma-separated Number=. values does NOT fail with "has 3 values for 1 alternate alleles".
            "200 A . . . . . 0.05 12 0.91 0.03 0.5",
            "300 T . . . . . NA NA NA NA NA",
        ]
    );

    // Mismatched Number=A count still errors cleanly.
    let bad_a = store.write(
        "bad_a.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"AF\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t.\t.\tAF=0.1,0.2,0.3\n",
    );
    let err = store.fail("annotate", &["--input", &bad_a, "--fields", "AF"]);
    assert!(err.contains("Number=A"), "{err}");

    // Mismatched Number=R count (missing REF entry) still errors cleanly.
    let bad_r = store.write(
        "bad_r.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AD_SUM,Number=R,Type=Integer,Description=\"AD\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t.\t.\tAD_SUM=15,40\n",
    );
    let err = store.fail("annotate", &["--input", &bad_r, "--fields", "AD_SUM"]);
    assert!(err.contains("Number=R"), "{err}");

    // Number=G (genotype-ordered) and Number=0 (Flag) are rejected for numeric --fields.
    let bad_g = store.write(
        "bad_g.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=PL_SUM,Number=G,Type=Float,Description=\"Genotype-ordered\">\n\
         ##INFO=<ID=DB,Number=0,Type=Flag,Description=\"Flag\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG\t.\t.\tPL_SUM=0.1,0.2,0.3;DB\n",
    );
    let err = store.fail("annotate", &["--input", &bad_g, "--fields", "PL_SUM"]);
    assert!(err.contains("Number=G"), "{err}");
    let err = store.fail("annotate", &["--input", &bad_g, "--fields", "DB"]);
    assert!(err.contains("is a flag"), "{err}");

    // Semicolon-separated scores in a TSV table (e.g. dbNSFP / VEP --tab) also apply NumberRule.
    let tsv = store.write(
        "semi.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\tREVEL\tSIFT\n\
         chr1\t100\tA\tG\tG1\t.;0.4;0.9\t0.85;0.01;.\n",
    );
    store.run("annotate", &["--input", &tsv, "--fields", "REVEL,SIFT"]);
    assert_eq!(summary_rows(&store, "chr1")[0], "100 G G1 . . . . 0.9 0.01");
}

#[test]
fn sites_only_numeric_vcf_and_vcf_qual_filter_work() {
    let store = cohort_store();
    // Sites-only gnomAD/CADD style VCF with no CSQ/ANN and only numeric `--fields`.
    let gnomad = store.write(
        "gnomad.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">\n\
         ##INFO=<ID=AF_nfe,Number=A,Type=Float,Description=\"NFE allele frequency\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t100\t.\tA\tG,T\t99.5\tPASS\tAF=0.001,0.12;AF_nfe=0.0005,0.10\n\
         chr1\t200\t.\tG\tA\t12.0\tRF;AC0\tAF=0.02;AF_nfe=0.015\n\
         chr1\t300\t.\tC\tT\t.\t.\tAF=0.5;AF_nfe=.\n",
    );
    let report = store.run("annotate", &["--input", &gnomad, "--fields", "AF,AF_nfe"]);
    assert_eq!(report["origin"]["files"][0]["format"], "INFO");
    assert_eq!(report["alleles_annotated"], 4);
    assert_eq!(
        summary_rows(&store, "chr1"),
        [
            "100 G . . . . . 0.001 0.0005",
            "100 T . . . . . 0.12 0.1",
            "200 A . . . . . 0.02 0.015",
            "300 T . . . . . 0.5 NA",
        ]
    );

    // Same sites-only VCF with built-in VCF_QUAL and VCF_FILTER.
    let report = store.run(
        "annotate",
        &[
            "--input",
            &gnomad,
            "--fields",
            "AF,VCF_QUAL",
            "--text-fields",
            "VCF_FILTER",
        ],
    );
    assert_eq!(report["alleles_annotated"], 4);
    assert_eq!(
        summary_rows(&store, "chr1"),
        [
            "100 G . . . . . 0.001 99.5 PASS",
            "100 T . . . . . 0.12 99.5 PASS",
            "200 A . . . . . 0.02 12 AC0,RF",
            "300 T . . . . . 0.5 NA NA",
        ]
    );
    assert_eq!(query_where(&store, "VCF_QUAL >= 50"), ["100 G", "100 T"]);
    assert_eq!(
        query_where(&store, "VCF_FILTER == PASS"),
        ["100 G", "100 T"]
    );
    assert_eq!(query_where(&store, "VCF_FILTER == RF"), ["200 A"]);

    // Also works on a CSQ VCF alongside transcript fields, and does not alter default columns
    // when VCF_QUAL / VCF_FILTER are not requested.
    let vep = store.write(
        "vep_qf.vcf",
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\
         chr1\t200\t.\tG\tA\t42.25\tLowQual;QD2\tCSQ=A|missense_variant|MODERATE|G1|E1\n",
    );
    store.run(
        "annotate",
        &[
            "--input",
            &vep,
            "--fields",
            "VCF_QUAL",
            "--text-fields",
            "VCF_FILTER",
        ],
    );
    let rows = summary_rows(&store, "chr1");
    assert!(
        rows.contains(&"200 A G1 E1 MODERATE . missense_variant 42.25 LowQual,QD2".to_owned()),
        "{rows:?}"
    );

    // Passing VCF_FILTER to --fields or VCF_QUAL to --text-fields gives a clear kind error.
    let err = store.fail("annotate", &["--input", &gnomad, "--fields", "VCF_FILTER"]);
    assert!(err.contains("--text-fields"), "{err}");
    let err = store.fail(
        "annotate",
        &["--input", &gnomad, "--text-fields", "VCF_QUAL"],
    );
    assert!(err.contains("--fields"), "{err}");
    // Sites-only VCF with a valid field plus a typo reports the missing field, not "no CSQ or ANN".
    let err = store.fail("annotate", &["--input", &gnomad, "--fields", "AF,TYPO"]);
    assert!(err.contains("no field \"TYPO\""), "{err}");
}

#[cfg(unix)]
fn write_mock_vep(store: &Store, script_name: &str, body: &str) -> String {
    use std::os::unix::fs::PermissionsExt as _;
    let path = store.write(script_name, body);
    fs::set_permissions(&path, fs::Permissions::from_mode(0o755)).unwrap();
    path
}

#[cfg(unix)]
const INCREMENTAL_MOCK_VEP: &str = r#"#!/bin/sh
set -eu
out=$(dirname "$0")
echo "call" >> "$out/calls.log"
in_vcf=""
while [ $# -gt 0 ]; do
    if [ "$1" = "--input_file" ]; then
        in_vcf="$2"
        shift 2
    else
        shift
    fi
done
cp "$in_vcf" "$out/last_input.vcf"
cat <<'HDR'
##fileformat=VCFv4.2
##VEP="v112"
##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|IMPACT|SYMBOL|Gene|REVEL">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
HDR
awk -F'\t' '!/^#/ {
    if ($1 == "chr1" && $2 == 100) {
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tCSQ=%s|missense_variant|MODERATE|G1|E1|.,0.85\n", $1, $2, $4, $5, $5
    } else if ($1 == "chr1" && $2 == 200) {
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tCSQ=%s|stop_gained|HIGH|G2|E2|0.95\n", $1, $2, $4, $5, $5
    } else if ($2 + 0 >= 1000) {
        printf "%s\t%s\t.\t%s\t%s\t.\t.\tCSQ=%s|missense_variant|MODERATE|GNEW|ENEW|0.5\n", $1, $2, $4, $5, $5
    }
}' "$in_vcf"
"#;

#[cfg(unix)]
#[test]
fn incremental_vep_fingerprint_contigs_and_empty_rows() {
    let store = cohort_store();
    let vep = write_mock_vep(&store, "mock_vep.sh", INCREMENTAL_MOCK_VEP);
    let run_vep = |extra: &[&str]| {
        let base = [
            "--fields",
            "REVEL",
            "--vep",
            &vep,
            "--",
            "--cache",
            "--dir",
            "/fake/cache",
        ];
        store.run("annotate", &[&base[..], extra].concat())
    };

    // Run 1: sends all 5 alleles; VEP annotates 3 and returns NO row for chr1:300 and chr2:50.
    let r1 = run_vep(&["--fork", "4", "--buffer_size", "5000"]);
    assert_eq!(r1["vep_alleles_sent"], 5);
    assert_eq!(r1["alleles_annotated"], 3);

    // Verify `##contig` headers are emitted in `write_sites_filtered`.
    let input_vcf = fs::read_to_string(store.path("last_input.vcf")).unwrap();
    assert!(input_vcf.contains("##contig=<ID=chr1>\n"), "{input_vcf}");
    assert!(input_vcf.contains("##contig=<ID=chr2>\n"), "{input_vcf}");

    // Run 2: change ONLY execution flags; cache stays valid & empty-row alleles are NOT re-queried.
    let r2 = run_vep(&[
        "--fork",
        "16",
        "--buffer_size=25000",
        "--threads",
        "8",
        "--quiet",
    ]);
    assert_eq!(r2["vep_alleles_sent"], 0);
    assert_eq!(r2["vep_retained_alleles"], 3);
    assert_eq!(r2["alleles_annotated"], 3);
    let calls = fs::read_to_string(store.path("calls.log")).unwrap();
    assert_eq!(calls.lines().count(), 1);

    // Ingest 1 new allele at chr1:1500; Run 3 sends ONLY that 1 allele.
    let extra = store.write(
        "extra.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n\
         chr1\t1500\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n",
    );
    store.run("ingest", &["--input", &extra, "--subject-id", "3"]);
    let r3 = run_vep(&["--fork", "2"]);
    assert_eq!(r3["vep_alleles_sent"], 1);
    assert_eq!(r3["vep_retained_alleles"], 3);
    assert_eq!(r3["alleles_annotated"], 4);

    // Run 4: changing `-t` (`--terms` SO -> NCBI) refuses silent full-refresh (#83.3a) and
    // rebuilds all alleles when `--force-full-refresh` is explicitly passed.
    let err4 = store.fail(
        "annotate",
        &[
            "--fields",
            "REVEL",
            "--vep",
            &vep,
            "--",
            "--cache",
            "--dir",
            "/fake/cache",
            "-t",
            "NCBI",
        ],
    );
    assert!(
        err4.contains("--force-full-refresh") && err4.contains("-t NCBI"),
        "expected silent full-refresh refusal for `-t NCBI`, got: {err4}"
    );
    let r4 = store.run(
        "annotate",
        &[
            "--fields",
            "REVEL",
            "--vep",
            &vep,
            "--force-full-refresh",
            "--",
            "--cache",
            "--dir",
            "/fake/cache",
            "-t",
            "NCBI",
        ],
    );
    assert_eq!(r4["vep_alleles_sent"], 6);
    assert_eq!(r4["vep_retained_alleles"], 0);

    // Sidecar lives under local-only `.vep_cache/`, stores ONLY the 1 unannotated-window allele
    // (chr2:50 -> 12 header + 32 sha256 + 1 varint + 64 uid = 109 bytes), and leaks no raw paths.
    let seen_file = store.path("store/warptile_meta/annotations/.vep_cache/default.vep_seen");
    let raw = fs::read(&seen_file).unwrap();
    assert_eq!(raw.len(), 12 + 32 + 1 + 64, "only 1 empty-row allele uid");
    assert!(!raw.windows(10).any(|w| w == b"fake/cache"));

    // Overwriting with a non-VEP import removes `.vep_seen`.
    let tsv = store.write(
        "plain.tsv",
        "CHROM\tPOS\tREF\tALT\tGENE\nchr1\t200\tG\tA\tG2\n",
    );
    store.run("annotate", &["--input", &tsv]);
    assert!(!Path::new(&seen_file).exists());
}

#[cfg(unix)]
#[test]
fn failure_after_vep_exit_does_not_commit_vep_seen() {
    let store = cohort_store();
    // 1) VEP exits 0 with a valid VCF whose alleles don't match the store (fails at
    //    `totals.annotated == 0` after `RunningVep::finish()` and before `write_layer()`).
    let wrong_build = write_mock_vep(
        &store,
        "vep_wrong_build.sh",
        "#!/bin/sh\nprintf '##fileformat=VCFv4.2\n\
         ##INFO=<ID=CSQ,Number=.,Type=String,Description=\"Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n\
         #CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\n\
         chr1\\t999999\\t.\\tA\\tG\\t.\\t.\\tCSQ=G|missense_variant|MODERATE|G1|E1\n'\n",
    );
    let err = store.fail("annotate", &["--vep", &wrong_build, "--", "--cache"]);
    assert!(err.contains("another genome build"), "{err}");
    let seen_file = store.path("store/warptile_meta/annotations/.vep_cache/default.vep_seen");
    assert!(!Path::new(&seen_file).exists());

    // 2) Establish a valid VEP layer, add a new unannotated-window allele (chr2:900), then crash
    //    inside `write_layer()` AFTER VEP exits 0.
    let vep = write_mock_vep(&store, "vep_stage.sh", INCREMENTAL_MOCK_VEP);
    let r1 = store.run(
        "annotate",
        &["--fields", "REVEL", "--vep", &vep, "--", "--cache"],
    );
    assert_eq!(r1["vep_alleles_sent"], 5);
    assert_eq!(r1["alleles_annotated"], 3);

    let extra = store.write(
        "extra_chr2.vcf",
        "##fileformat=VCFv4.2\n##contig=<ID=chr2,length=242193529>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS3\n\
         chr2\t900\t.\tA\tC\t.\tPASS\t.\tGT\t0/1\n",
    );
    store.run("ingest", &["--input", &extra, "--subject-id", "3"]);
    let vep_args = ["--fields", "REVEL", "--vep", &vep, "--", "--cache"];
    assert!(
        store.crash("annotate", &vep_args, 1),
        "expected crash at write_layer atomic_write_bytes"
    );

    // Because `write_layer` aborted, chr2:900 was NOT committed to `.vep_seen` and MUST be re-sent.
    let r3 = store.run("annotate", &vep_args);
    assert_eq!(r3["vep_alleles_sent"], 1);
    let r4 = store.run("annotate", &vep_args);
    assert_eq!(r4["vep_alleles_sent"], 0);
    // `.vep_seen` now holds chr2:50 and chr2:900 (2 UIDs).
    assert_eq!(fs::read(&seen_file).unwrap().len(), 12 + 32 + 1 + 2 * 64);

    // Shredding subject 3 prunes chr2:900 from `.vep_seen` (leaving only chr2:50).
    store.run("delete", &["--shred-subject", "3"]);
    assert_eq!(fs::read(&seen_file).unwrap().len(), 12 + 32 + 1 + 64);

    // When `warptile_meta/.shared.json` exists (shared store), `annotate --vep` writes no
    // `.vep_cache/` or `.vep_seen` and clears any pre-existing `.vep_cache/`.
    let cache_dir = store.path("store/warptile_meta/annotations/.vep_cache");
    assert!(Path::new(&cache_dir).exists());
    fs::write(store.path("store/warptile_meta/.shared.json"), b"{}").unwrap();
    store.run("annotate", &vep_args);
    assert!(!Path::new(&cache_dir).exists());
    assert!(!Path::new(&seen_file).exists());
}

#[cfg(unix)]
#[test]
fn retain_existing_vep_layer_streams_across_more_than_64_windows() {
    let store = Store::init(&["--plaintext"]);
    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
    );
    // 70 distinct 64 kb windows (> RETAIN_WINDOW_BATCH = 64).
    for i in 0_u32..70 {
        let pos = i * 70_000 + 100;
        writeln!(vcf, "chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t0/1").unwrap();
    }
    let cohort = store.write("many_windows.vcf", &vcf);
    store.run("ingest", &["--input", &cohort, "--bulk-load"]);

    let vep = write_mock_vep(
        &store,
        "batch_vep.sh",
        r#"#!/bin/sh
set -eu
in_vcf=""
while [ $# -gt 0 ]; do
    if [ "$1" = "--input_file" ]; then
        in_vcf="$2"
        shift 2
    else
        shift
    fi
done
cat <<'HDR'
##fileformat=VCFv4.2
##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|IMPACT|SYMBOL|Gene|SCORE">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
HDR
awk -F'\t' '!/^#/ {
    printf "%s\t%s\t.\t%s\t%s\t.\t.\tCSQ=%s|missense_variant|MODERATE|G%s|E%s|0.5\n", $1, $2, $4, $5, $5, $2, $2
}' "$in_vcf"
"#,
    );

    let r1 = store.run(
        "annotate",
        &["--fields", "SCORE", "--vep", &vep, "--", "--cache"],
    );
    assert_eq!(r1["vep_alleles_sent"], 70);
    assert_eq!(r1["alleles_annotated"], 70);
    // All 70 alleles are recorded in `.wann` windows, so no `.vep_seen` sidecar is needed.
    let seen_file = store.path("store/warptile_meta/annotations/.vep_cache/default.vep_seen");
    assert!(!Path::new(&seen_file).exists());

    // Add 1 allele in window 71; incremental run must stream all 70 existing windows across
    // multiple 64-window batches and send only the 1 new allele.
    let extra = store.write(
        "w71.vcf",
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS2\n\
         chr1\t5000100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n",
    );
    store.run("ingest", &["--input", &extra, "--subject-id", "2"]);
    let r2 = store.run(
        "annotate",
        &[
            "--fields", "SCORE", "--vep", &vep, "--", "--cache", "--fork", "8",
        ],
    );
    assert_eq!(r2["vep_alleles_sent"], 1);
    assert_eq!(r2["vep_retained_alleles"], 70);
    assert_eq!(r2["alleles_annotated"], 71);

    let rows = summary_rows(&store, "chr1");
    assert_eq!(rows.len(), 71);
    assert!(rows.iter().any(|r| r.starts_with("100 G G100 E100")));
    assert!(
        rows.iter()
            .any(|r| r.starts_with("4830100 G G4830100 E4830100"))
    );
    assert!(
        rows.iter()
            .any(|r| r.starts_with("5000100 G G5000100 E5000100"))
    );
}
