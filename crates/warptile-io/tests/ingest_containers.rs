//! Container handling at ingest: `BGZF` completeness, plain gzip, bounded `BCF` records, and `BCF`
//! giving the same result as the `VCF` it was written from.
#![allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::panic)]

use std::io::Write as _;
use std::path::PathBuf;

use noodles::{bcf, bgzf, vcf};
use tempfile::TempDir;
use warptile_capsule::HeaderTemplateStore;
use warptile_io::{
    ContigRegistry, IngestedCallset, StreamingBulkConfig, VcfIngestOptions, ingest_vcf_or_bcf_path,
    ingest_vcf_or_bcf_path_collapsing, spool_vcf_or_bcf_path, stream_vcf_bulk_collapsing,
};

const VCF: &str = "\
##fileformat=VCFv4.3
##contig=<ID=chr1>
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"d\">
##INFO=<ID=GENE,Number=1,Type=String,Description=\"g\">
##INFO=<ID=DB,Number=0,Type=Flag,Description=\"f\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"q\">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"a\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb
chr1\t100\trs1\tA\tG\t50\t.\tDP=7;GENE=007;DB\tGT:GQ:AD\t0|1:.:3,4\t0/0:0:.
chr1\t200\t.\tCAG\tC,CAT\t.\t.\t.\tGT:GQ:AD\t1/2:9:0,3,4\t./.:.:.
chr1\t300\t.\tC\t.\t.\t.\t.\tGT\t0/0\t0
";

struct Files {
    dir: TempDir,
}

impl Files {
    fn new() -> Self {
        Self {
            dir: TempDir::new().unwrap(),
        }
    }

    fn write(&self, name: &str, bytes: &[u8]) -> PathBuf {
        let path = self.dir.path().join(name);
        std::fs::write(&path, bytes).unwrap();
        path
    }
}

fn bgzip(bytes: &[u8]) -> Vec<u8> {
    let mut w = bgzf::io::Writer::new(Vec::new());
    w.write_all(bytes).unwrap();
    w.finish().unwrap()
}

/// `BCF` bytes before compression.
fn raw_bcf() -> Vec<u8> {
    let mut reader = vcf::io::Reader::new(VCF.as_bytes());
    let header = reader.read_header().unwrap();
    let mut writer = bcf::io::Writer::from(Vec::new());
    writer.write_header(&header).unwrap();
    for record in reader.record_bufs(&header) {
        vcf::variant::io::Write::write_variant_record(&mut writer, &header, &record.unwrap())
            .unwrap();
    }
    writer.into_inner()
}

fn ingest(path: &std::path::Path) -> Result<Vec<IngestedCallset>, String> {
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::grch38_default();
    let options = VcfIngestOptions::default();
    ingest_vcf_or_bcf_path(path, &options, &mut headers, &mut contigs, None)
        .map_err(|e| e.to_string())
}

/// The error of every ingest path; panics if one accepts the file.
fn errors(path: &std::path::Path) -> Vec<String> {
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::grch38_default();
    let options = VcfIngestOptions::default();
    let collapsed =
        ingest_vcf_or_bcf_path_collapsing(path, &options, &mut headers, &mut contigs, None);
    let streamed = stream_vcf_bulk_collapsing(
        path,
        &options,
        &mut headers,
        &mut contigs,
        None,
        StreamingBulkConfig::default(),
        |_| Ok(()),
    );
    vec![
        ingest(path).err().unwrap(),
        collapsed.err().unwrap().to_string(),
        streamed.err().unwrap().to_string(),
    ]
}

#[test]
fn vcf_bgzf_and_bcf_give_the_same_callsets() {
    let files = Files::new();
    let plain = ingest(&files.write("a.vcf", VCF.as_bytes())).unwrap();
    let records: Vec<usize> = plain.iter().map(|c| c.data.records.len()).collect();
    // Default ingest keeps one record per ALT and sample, no-calls included; the `ALT=.` line becomes a reference block.
    assert_eq!(records, [3, 3]);
    for (name, bytes) in [
        ("a.vcf.gz", bgzip(VCF.as_bytes())),
        ("a.bcf", bgzip(&raw_bcf())),
        // The content decides, not the name.
        ("b.txt", bgzip(&raw_bcf())),
    ] {
        let other = ingest(&files.write(name, &bytes)).unwrap();
        for (a, b) in plain.iter().zip(&other) {
            assert_eq!(a.data.records, b.data.records, "{name}");
            assert_eq!(a.data.ref_blocks, b.data.ref_blocks, "{name}");
        }
    }
}

#[test]
fn truncated_bgzf_is_rejected() {
    let files = Files::new();
    for (name, full) in [
        ("a.vcf.gz", bgzip(VCF.as_bytes())),
        ("a.bcf", bgzip(&raw_bcf())),
    ] {
        let path = files.write(name, &full[..full.len() - 28]);
        for err in errors(&path) {
            assert!(err.contains("end-of-file"), "{err}");
        }
    }
}

#[test]
fn plain_gzip_and_uncompressed_bcf_name_the_fix() {
    let files = Files::new();
    // A stored-deflate gzip member without the BGZF extra field.
    let gz = [&[0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 255][..], &[0; 40]].concat();
    for err in errors(&files.write("a.vcf.gz", &gz)) {
        assert!(err.contains("bgzip"), "{err}");
    }
    for err in errors(&files.write("a.bcf", &raw_bcf())) {
        assert!(err.contains("bcftools view -Ob"), "{err}");
    }
}

#[test]
fn forged_bcf_lengths_do_not_allocate() {
    let files = Files::new();
    let raw = raw_bcf();
    let text_len = u32::from_le_bytes(raw[5..9].try_into().unwrap());
    let first = 9 + usize::try_from(text_len).unwrap();
    for forged in [u32::MAX, 900_000_000] {
        let mut bytes = raw.clone();
        bytes[first..first + 4].copy_from_slice(&forged.to_le_bytes());
        for err in errors(&files.write("forged.bcf", &bgzip(&bytes))) {
            assert!(err.contains("BCF record 1"), "{err}");
        }
    }
}

#[test]
fn spooled_callsets_come_in_sample_order() {
    let files = Files::new();
    let path = files.write("a.vcf", VCF.as_bytes());
    let mut headers = HeaderTemplateStore::new();
    let mut contigs = ContigRegistry::grch38_default();
    let options = VcfIngestOptions::default();
    let mut spool =
        spool_vcf_or_bcf_path(&path, &options, false, &mut headers, &mut contigs).unwrap();
    assert_eq!(spool.len(), 2);
    let mut names = Vec::new();
    while let Some(callset) = spool.next_callset(None).unwrap() {
        names.push(callset.sample_name);
    }
    assert_eq!(names, ["a", "b"]);
    assert!(spool.is_empty());
}
