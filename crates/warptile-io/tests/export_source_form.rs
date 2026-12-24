//! Exports keep the source spelling of trimmed alleles and claim nothing between bridged calls.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use std::fmt::Write as _;
use std::io::Cursor;

use warptile_capsule::{HeaderTemplateStore, WarpCapsuleData, WarpCapsuleReader};
use warptile_io::{
    ContigRegistry, StreamingBulkConfig, VcfExportOptions, VcfIngestOptions,
    export_capsule_vcf_to_string, ingest_vcf_reader_collapsing, ingest_vcf_str,
    stream_vcf_reader_bulk_collapsing,
};

const HEADER: &str = "##fileformat=VCFv4.3\n##contig=<ID=chr1>\n\
    ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n\
    #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n";

/// `POS REF ALT GT` of every exported line; blocks add their `END`.
fn rows(
    data: &WarpCapsuleData,
    headers: &HeaderTemplateStore,
    contigs: &ContigRegistry,
) -> Vec<String> {
    let template = headers.get(&data.header_template_sha256).unwrap();
    let text = export_capsule_vcf_to_string(data, template, contigs, &VcfExportOptions::default())
        .unwrap();
    let body = text.lines().filter(|l| !l.starts_with('#'));
    body.map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        let end = f[7].split(';').find(|kv| kv.starts_with("END="));
        let gt = f[9].split(':').next().unwrap();
        let end = end.map(|e| format!(" {e}")).unwrap_or_default();
        format!("{} {} {} {gt}{end}", f[1], f[3], f[4])
    })
    .collect()
}

#[test]
fn trimmed_alleles_export_as_written() {
    let text = format!(
        "{HEADER}chr1\t100\t.\tAT\tGT\t.\t.\t.\tGT\t0/1\n\
         chr1\t200\t.\tCAG\tC,CAT\t.\t.\t.\tGT\t1/2\n"
    );
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::grch38_default());
    let options = VcfIngestOptions::default();
    let out = ingest_vcf_str(&text, &options, &mut headers, &mut contigs, None).unwrap();
    let stored = WarpCapsuleReader::open(&out[0].capsule_bytes, None).unwrap();
    assert_eq!(
        rows(&stored.read_all().unwrap(), &headers, &contigs),
        ["100 AT GT 0/1", "200 CAG C,CAT 1/2"]
    );
}

#[test]
fn bridged_calls_export_their_known_sites_only() {
    let text = format!(
        "{HEADER}chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/0\n\
         chr1\t300\t.\tA\tG\t.\t.\t.\tGT\t0/0\n\
         chr1\t500\t.\tA\tG\t.\t.\t.\tGT\t0/0\n"
    );
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::grch38_default());
    let out = stream_vcf_reader_bulk_collapsing(
        Cursor::new(text),
        &VcfIngestOptions::default(),
        &mut headers,
        &mut contigs,
        None,
        StreamingBulkConfig::default(),
        |_| Ok(()),
    )
    .unwrap();
    let (_, _, bytes) = out
        .capsules
        .into_iter()
        .next()
        .unwrap()
        .into_payload_tuple();
    let data = WarpCapsuleReader::open(&bytes, None)
        .unwrap()
        .read_all()
        .unwrap();
    assert_eq!(
        rows(&data, &headers, &contigs),
        ["100 N <*> 0/0 END=100", "500 N <*> 0/0 END=500"]
    );
}

/// Reference blocks keep the number of copies and the spelling of the source genotype.
#[test]
fn reference_blocks_export_their_genotype() {
    let blocks = [
        ("chr1", "0/0"),
        ("chr1", "0|0"),
        ("chr1", "0"),
        ("chr1", "0/."),
        ("chr1", "./0"),
        ("chr1", ".|0"),
        ("chr1", "./."),
        ("chrX", "0"),
        ("chrX", "0/0"),
        ("chrM", "0"),
        ("chrM", "0/0"),
    ];
    let mut text = HEADER.replace(
        "##FORMAT",
        "##contig=<ID=chrX>\n##contig=<ID=chrM>\n##ALT=<ID=NON_REF,Description=\"r\">\n\
         ##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n##FORMAT",
    );
    let mut expected = Vec::new();
    for ((contig, gt), start) in blocks.iter().zip((100_u32..).step_by(100)) {
        let end = start + 49;
        writeln!(
            text,
            "{contig}\t{start}\t.\tN\t<NON_REF>\t.\t.\tEND={end}\tGT\t{gt}"
        )
        .unwrap();
        expected.push(format!("{start} N <NON_REF> {gt} END={end}"));
    }
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::grch38_default());
    let options = VcfIngestOptions::default();
    let plain = ingest_vcf_str(&text, &options, &mut headers, &mut contigs, None).unwrap();
    let source = Cursor::new(text);
    let collapsed =
        ingest_vcf_reader_collapsing(source, &options, &mut headers, &mut contigs, None).unwrap();
    for out in [plain, collapsed] {
        let stored = WarpCapsuleReader::open(&out[0].capsule_bytes, None).unwrap();
        let data = stored.read_all().unwrap();
        assert_eq!(rows(&data, &headers, &contigs), expected);
    }
}
