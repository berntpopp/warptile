//! Single-callset export of collapsed capsules: allele numbering, missing `GQ`/`DP`, contig
//! spelling and separate same-locus lines. Expected rows are derived by hand from the source line.

use warptile_capsule::HeaderTemplateStore;
use warptile_io::{
    ContigRegistry, VcfExportOptions, VcfIngestOptions, export_capsule_vcf_to_string,
    ingest_vcf_str, ingest_vcf_str_collapsing,
};

const HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=1,length=248956422>
##FILTER=<ID=PASS,Description=\"All filters passed\">
##INFO=<ID=XA,Number=A,Type=Integer,Description=\"Per-ALT value\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"AD\">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

fn round_trip(rows: &str, collapse: bool) -> Vec<String> {
    let text = format!("{HEADER}{rows}");
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::grch38_default();
    let opts = VcfIngestOptions::default();
    let ingest = if collapse {
        ingest_vcf_str_collapsing
    } else {
        ingest_vcf_str
    };
    let callsets = ingest(&text, &opts, &mut headers, &mut contigs, None).unwrap();
    let data = &callsets[0].data;
    let template = headers.get(&data.header_template_sha256).unwrap();
    export_capsule_vcf_to_string(data, template, &contigs, &VcfExportOptions::default())
        .unwrap()
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_owned)
        .collect()
}

#[test]
fn collapsed_multiallelic_call_keeps_its_allele() {
    // Only T (source ALT 2) is called: PL 00,02,22 = 500,0,800.
    let row = "1\t200\t.\tA\tG,T\t50\tPASS\tXA=7,9\tGT:GQ:DP:AD:PL\t0/2:85:50:25,0,25:500,500,1000,0,500,800\n";
    assert_eq!(
        round_trip(row, true),
        ["1\t200\t.\tA\tT\t50\tPASS\tXA=9\tGT:GQ:DP:AD:PL\t0/1:85:50:25,25:500,0,800"]
    );
    assert_eq!(round_trip(row, false), [row.trim_end()]);
}

#[test]
fn collapsed_call_with_two_of_three_alts() {
    // PL order 00 01 11 02 12 22 03 13 23 33; keeping {REF, C(1), T(3)} leaves 00 01 11 03 13 33.
    let row = "1\t200\t.\tA\tC,G,T\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t3|1:85:50:0,20,0,30:90,91,92,93,94,95,96,0,97,98\n";
    assert_eq!(
        round_trip(row, true),
        ["1\t200\t.\tA\tC,T\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t2|1:85:50:0,20,30:90,91,92,96,0,98"]
    );
}

#[test]
fn colisted_non_ref_survives_collapsing() {
    let row = "1\t200\t.\tA\tG,T,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/2:85:50:25,0,25,0:500,501,502,0,503,504,505,506,507,508\n";
    // Kept {REF, T(2), NON_REF(3)}: 00 02 22 03 23 33.
    assert_eq!(
        round_trip(row, true),
        [
            "1\t200\t.\tA\tT,<NON_REF>\t50\tPASS\t.\tGT:GQ:DP:AD:PL\t0/1:85:50:25,25,0:500,0,504,505,507,508"
        ]
    );
}

#[test]
fn missing_gq_and_dp_are_not_zero() {
    let row = "1\t200\t.\tA\tG\t50\t.\t.\tGT:GQ:DP\t0/1:.:.\n";
    assert_eq!(round_trip(row, false), [row.trim_end()]);
}

#[test]
fn separate_lines_at_one_locus_stay_separate() {
    let rows = "1\t200\t.\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t1/1:80:30\n1\t200\t.\tA\tT\t50\tPASS\t.\tGT:GQ:DP\t0/1:40:30\n";
    let want: Vec<&str> = rows.lines().collect();
    assert_eq!(round_trip(rows, false), want);
    assert_eq!(round_trip(rows, true), want);
}
