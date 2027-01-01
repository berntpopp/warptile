//! `SQL` reads whole windows: from their stored summaries or in one pass over their genotypes.
#![cfg(feature = "sql")]
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::fmt::Write as _;

use common::Store;
use common::callers::vcf;

fn table(store: &Store, query: &str) -> String {
    let out = store.output("sql", &[query]);
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{query}: {error}");
    String::from_utf8(out.stdout).unwrap()
}

/// Two technologies per person, so that genotypes come from either, and alleles of several kinds.
#[test]
fn summaries_and_genotypes_give_the_same_tables() {
    let store = Store::init(&[]);
    let mut state = 7;
    let samples = ["S1", "S2", "S3", "S4", "S5"];
    let people = "sample\tsubject_id\tsex\nS1\t1\tM\nS2\t2\tF\nS3\t3\tM\nS4\t4\tF\nS5\t5\tM\n";
    let people = store.write("people.tsv", people);
    for technology in ["srs-wgs", "hifi-wgs"] {
        let text = vcf(&mut state, &samples);
        let (chr1, chr_x) = text.split_at(text.find("\nchrX\t").unwrap() + 1);
        let mut text = chr1.to_owned();
        for (pos, end) in [(90_001, 90_900), (90_001, 250_000), (131_072, 131_073)] {
            let info = format!("SVTYPE=DEL;END={end}");
            let calls = "0/1\t1/1\t./.\t0/0\t0/1";
            let _ = writeln!(
                text,
                "chr1\t{pos}\t.\tA\t<DEL>\t.\tPASS\t{info}\tGT\t{calls}"
            );
        }
        let input = store.write("in.vcf", &(text + chr_x));
        let args = ["--input", &input, "--samples", &people];
        store.run("ingest", &[&args[..], &["--modality", technology]].concat());
    }
    let queries = [
        "SELECT * FROM variants",
        "SELECT * FROM variants WHERE contig = 'chr1' AND pos_1based BETWEEN 5000 AND 90001",
        "SELECT * FROM genotypes",
        "SELECT * FROM genotypes WHERE subject_id = 3 LIMIT 20",
    ];
    let before = queries.map(|query| table(&store, query));
    assert!(before[0].lines().count() > 50, "{}", before[0]);
    store.run("compact", &["--force"]);
    assert_eq!(queries.map(|query| table(&store, query)), before);

    let differ = "SELECT count(*) AS n FROM variants v FULL JOIN \
        (SELECT allele_uid, sum(dosage) AS ac, count(*) AS carriers FROM genotypes GROUP BY 1) g \
        ON v.allele_uid = g.allele_uid \
        WHERE v.ac IS DISTINCT FROM g.ac OR v.carrier_subjects IS DISTINCT FROM g.carriers";
    assert_eq!(table(&store, differ), "n\n0\n");

    let count = "SELECT count(*) AS n, sum(ac) AS ac FROM variants";
    let answer = store.run("sql", &["--format", "json", count]);
    assert_eq!(answer["pushdown"]["tiles_decoded"], 0, "{answer}");
    let numbers = format!(
        "n\tac\n{}\t{}\n",
        answer["rows"][0]["n"], answer["rows"][0]["ac"]
    );
    assert_eq!(numbers, table(&store, count));
}
