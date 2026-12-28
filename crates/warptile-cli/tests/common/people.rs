//! A cohort of six persons, and what the commands say about its sample table.

use std::collections::BTreeMap;
use std::fs;

use super::{HEADER, Store};

/// A cohort `VCF`; the genotypes of a site are those of the samples in their order.
pub fn vcf(samples: &[&str], sites: &[(u32, &[&str])]) -> String {
    let mut text = format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{}\n",
        samples.join("\t")
    );
    for (pos, genotypes) in sites {
        let calls: Vec<String> = genotypes.iter().map(|gt| format!("{gt}:50:30")).collect();
        let calls = calls.join("\t");
        text += &[
            "chr1\t",
            &pos.to_string(),
            "\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t",
            &calls,
            "\n",
        ]
        .concat();
    }
    text
}

pub const PEOPLE: [&str; 6] = ["P0", "P1", "P2", "P3", "P4", "P5"];

/// Position 100 is heterozygous in P0 and homozygous in P1, 200 heterozygous in P2, 300 in P5.
pub fn cohort() -> String {
    vcf(
        &PEOPLE,
        &[
            (100, &["0/1", "1/1", "0/0", "0/0", "0/0", "0/0"]),
            (200, &["0/0", "0/0", "0/1", "0/0", "0/0", "0/0"]),
            (300, &["0/0", "0/0", "0/0", "0/0", "0/0", "0/1"]),
        ],
    )
}

pub fn store_with(args: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let input = store.write("cohort.vcf", &cohort());
    store.run("ingest", &[&["--input", input.as_str()], args].concat());
    store
}

/// Rows of the sample table by sample name, each value by column.
pub fn table(store: &Store) -> BTreeMap<String, BTreeMap<String, String>> {
    let path = store.path("samples.out.tsv");
    store.run("samples", &["--out", &path]);
    let text = fs::read_to_string(&path).unwrap();
    let mut lines = text.lines().map(|line| line.split('\t').map(str::to_owned));
    let header: Vec<String> = lines.next().unwrap().collect();
    let row = |cells| header.iter().cloned().zip(cells).collect();
    let rows = lines.map(row);
    rows.map(|row: BTreeMap<String, String>| (row["sample"].clone(), row))
        .collect()
}

/// The values of a column, by sample.
pub fn column(store: &Store, name: &str) -> Vec<String> {
    let rows = table(store);
    let value = |row: &BTreeMap<String, String>| row.get(name).cloned().unwrap_or_default();
    rows.values().map(value).collect()
}

/// Positions of the alleles for which a filter holds.
pub fn selected(store: &Store, args: &[&str]) -> Vec<u32> {
    let path = store.path("rows.tsv");
    store.run(
        "query",
        &[&["--out", path.as_str(), "--where"], args].concat(),
    );
    let text = fs::read_to_string(&path).unwrap();
    let positions = text.lines().skip(1);
    let position = |line: &str| line.split('\t').nth(1).unwrap().parse().unwrap();
    positions.map(position).collect()
}

/// The samples of a cohort export in its order.
pub fn exported(store: &Store, samples: &[&str]) -> Vec<String> {
    let path = store.path("cohort.out.vcf");
    let args = ["--format", "vcf", "--output", &path];
    store.run("export", &[&args, samples].concat());
    let text = fs::read_to_string(&path).unwrap();
    let header = text.lines().find(|l| l.starts_with("#CHROM")).unwrap();
    header.split('\t').skip(9).map(str::to_owned).collect()
}
