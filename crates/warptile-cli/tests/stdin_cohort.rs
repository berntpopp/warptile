//! A cohort from stdin is imported the same fast way as the same file given by its path.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;
use std::fs;
use std::io::Write as _;
use std::process::Stdio;

use common::Store;
use serde_json::Value;
use warptile_io::ParallelBgzf;

#[test]
fn a_cohort_from_stdin_is_imported_all_at_once() {
    let mut vcf = "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
        .to_owned();
    (1..=20).for_each(|person| write!(vcf, "\tS{person}").unwrap());
    for site in 1..=3000_usize {
        write!(vcf, "\nchr1\t{}\t.\tA\tG\t.\tPASS\t.\tGT", site * 50).unwrap();
        for person in 0..20 {
            let genotype = if (site + person) % 7 == 0 {
                "0/1"
            } else {
                "0/0"
            };
            write!(vcf, "\t{genotype}").unwrap();
        }
    }
    vcf.push('\n');
    let mut bgzf = ParallelBgzf::new(Vec::new());
    bgzf.write_all(vcf.as_bytes()).unwrap();
    let bgzf = bgzf.finish().unwrap();

    let export = |store: &Store| {
        let out = store.path("out.vcf");
        store.run("export", &["--format", "vcf", "--output", &out]);
        fs::read_to_string(out).unwrap()
    };
    let by_path = Store::init(&["--plaintext"]);
    let file = by_path.write("in.vcf", &vcf);
    let report = by_path.run("ingest", &["--input", &file, "--profile", "locus-bcf"]);
    assert_eq!(report["bulk_load"], true);

    for input in [vcf.as_bytes(), &bgzf] {
        let store = Store::init(&["--plaintext"]);
        let mut child = store
            .command("ingest", &["--input", "-", "--profile", "locus-bcf"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.take().unwrap().write_all(input).unwrap();
        let out = child.wait_with_output().unwrap();
        assert!(out.status.success());
        let report: Value = serde_json::from_slice(&out.stdout).unwrap();
        assert_eq!(report["bulk_load"], true);
        assert_eq!(export(&store), export(&by_path));
    }
}
