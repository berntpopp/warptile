//! Queries of a region open only its part of the catalog, and give the rows that a query of
//! everything has there.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use common::{HEADER, Store};

/// Bases of a window, and of the windows that share a page of the catalog.
const WINDOW: u32 = 1 << 16;
const PAGE: u32 = WINDOW << 8;

fn rows(store: &Store, args: &[&str]) -> Vec<String> {
    let out = store.path("rows.tsv");
    store.run(
        "query",
        &[&["--mode", "summary", "--out", &out], args].concat(),
    );
    let table = std::fs::read_to_string(out).unwrap();
    table.lines().skip(1).map(str::to_owned).collect()
}

#[test]
fn a_region_has_the_rows_of_everything() {
    let positions = [
        1,
        WINDOW - 1,
        WINDOW,
        WINDOW + 1,
        3 * WINDOW + 7,
        PAGE,
        PAGE + 1,
        PAGE + 2 * WINDOW,
        3 * PAGE,
    ];
    let mut lines = String::from("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\n");
    for contig in ["chr1", "chr2"] {
        for (n, pos) in positions.iter().enumerate() {
            let second = if n % 2 == 0 { "0/0" } else { "1/1" };
            let line = format!("{contig}\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t{second}\n");
            lines.push_str(&line);
        }
    }
    for flags in [&[][..], &["--bulk-load"]] {
        let store = Store::init(&["--plaintext"]);
        let input = store.write("in.vcf", &format!("{HEADER}{lines}"));
        store.run("ingest", &[&["--input", &input], flags].concat());
        let all = rows(&store, &[]);
        assert_eq!(all.len(), 18);
        let ends = [
            0,
            1,
            WINDOW - 1,
            WINDOW,
            PAGE - 1,
            PAGE,
            PAGE + WINDOW,
            u32::MAX,
        ];
        for contig in ["chr1", "chr2"] {
            for start in ends {
                for end in ends.into_iter().filter(|end| *end >= start) {
                    let expected = all.iter().filter(|row| {
                        let cells: Vec<&str> = row.split('\t').collect();
                        let pos: u32 = cells[1].parse().unwrap();
                        cells[0] == contig && (start..end).contains(&(pos - 1))
                    });
                    let (from, to) = (start.to_string(), end.to_string());
                    let region = ["--contig", contig, "--start", &from, "--end", &to];
                    let found = rows(&store, &region);
                    assert!(found.iter().eq(expected), "{contig}:{start}-{end}");
                }
            }
        }
    }
}
