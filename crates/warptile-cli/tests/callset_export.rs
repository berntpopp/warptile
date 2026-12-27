//! `export --callset-id` of bulk-loaded stores writes every line of the source file, also after
//! another subject was shredded or a callset was replaced. Expected values are read off the input.
#![allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]

mod common;

#[path = "../../warptile-core/tests/support/pieces.rs"]
mod pieces;

use std::fs;
use std::path::Path;

use common::{HEADER, Store};
use warptile_stripe::SuperTile;

/// `chr1:300 G>T` is carried by A alone, and so is the `G` allele of `chr1:400`.
const RECORDS: &str = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t100\trs1\tA\tG\t50\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t./.:.:.\t0/0:40:20
chr1\t150\t.\tA\tG\t.\tPASS\t.\tGT:GQ:DP\t0/0:51:31\t0/1:43:21\t0/0:41:21
chr1\t200\t.\tCAT\tC,CAG\t.\tPASS\t.\tGT:GQ:DP\t0/0:60:30\t0/2:45:22\t0/1:33:9
chr1\t202\t.\tT\t*,A\t.\tPASS\t.\tGT:GQ:DP\t0/0:60:30\t0/0:45:22\t0/1:33:9
chr1\t300\tprivate_id\tG\tT\t.\tLowQual\t.\tGT:GQ:DP\t1/1:70:31\t0/0:99:30\t0/0:5:3
chr1\t400\t.\tC\tG,T\t.\tPASS\t.\tGT:GQ:DP\t0/1:70:31\t0/2:99:30\t0/0:5:3
chr1\t500\t.\tC\tG\t.\tPASS\t.\tGT:GQ:DP\t0/0:70:31\t0/1:99:30\t0/0:5:3
chrX\t50000000\t.\tT\tC\t.\tPASS\t.\tGT:GQ:DP\t0/1:50:30\t0:50:15\t0/0:50:30
";

fn bulk_store(extra: &[&str]) -> Store {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &format!("{HEADER}{RECORDS}"));
    let mut args = vec!["--input", &vcf, "--bulk-load"];
    args.extend_from_slice(extra);
    store.run("ingest", &args);
    store
}

/// `CHROM POS ID REF ALT GT:GQ:DP` of each line.
fn lines(vcf: &str, column: usize) -> Vec<String> {
    let body = vcf.lines().filter(|l| !l.starts_with('#'));
    body.map(|line| {
        let f: Vec<&str> = line.split('\t').collect();
        let values: Vec<&str> = f[column].split(':').collect();
        let get = |key| {
            let at = f[8].split(':').position(|k| k == key);
            at.map_or(".", |at| values[at])
        };
        let call = [get("GT"), get("GQ"), get("DP")].join(":");
        format!("{} {} {} {} {} {call}", f[0], f[1], f[2], f[3], f[4])
    })
    .collect()
}

/// Source lines of sample `n` (from 1) as an export must show them: hom-ref and missing calls have
/// no quality of their own in a bulk load.
fn expected(n: usize) -> Vec<String> {
    let source = lines(RECORDS, 8 + n);
    let without_quality = |line: String| {
        let (site, call) = line.rsplit_once(' ').unwrap();
        let gt = call.split(':').next().unwrap();
        if gt.split('/').all(|a| matches!(a, "0" | ".")) {
            format!("{site} {gt}:.:.")
        } else {
            line.clone()
        }
    };
    source.into_iter().map(without_quality).collect()
}

fn export(store: &Store, callset: &str) -> (serde_json::Value, String) {
    let out = store.path("one.vcf");
    let args = ["--format", "vcf", "--output", &out, "--callset-id", callset];
    let status = store.run("export", &args);
    (status, fs::read_to_string(&out).unwrap())
}

fn files_containing(dir: &Path, needle: &[u8]) -> Vec<String> {
    let mut found = Vec::new();
    for entry in fs::read_dir(dir).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            found.extend(files_containing(&path, needle));
            continue;
        }
        let bytes = fs::read(&path).unwrap();
        // Zstd frames start anywhere in the file.
        let magic = [0x28, 0xb5, 0x2f, 0xfd];
        let frames = (0..bytes.len()).filter(|&i| bytes[i..].starts_with(&magic));
        let mut texts: Vec<Vec<u8>> = frames
            .filter_map(|i| {
                let mut out = Vec::new();
                let mut frame = zstd::stream::read::Decoder::new(&bytes[i..])
                    .ok()?
                    .single_frame();
                std::io::copy(&mut frame, &mut out).ok()?;
                Some(out)
            })
            .collect();
        texts.push(bytes);
        if texts
            .iter()
            .any(|t| t.windows(needle.len()).any(|w| w == needle))
        {
            found.push(path.display().to_string());
        }
    }
    found
}

#[test]
fn every_source_line_is_exported() {
    let store = bulk_store(&[]);
    for n in 1..=3 {
        let (status, vcf) = export(&store, &n.to_string());
        assert_eq!(lines(&vcf, 9), expected(n), "sample {n}");
        assert_eq!(status["sites"], 8);
        assert!(status.get("warning").is_none());
    }
}

#[test]
fn shredding_erases_private_alleles_from_the_shared_list() {
    let store = bulk_store(&[]);
    let root = Path::new(&store.path("")).to_path_buf();
    let lists = |needle: &[u8]| {
        let mut files = files_containing(&root, needle);
        files.retain(|f| f.contains("site_lists"));
        files
    };
    assert_eq!(lists(b"private_id").len(), 1);
    store.run("delete", &["--shred-subject", "1"]);
    let left = files_containing(&root, b"private_id");
    assert!(left.iter().all(|f| f.ends_with("in.vcf")), "{left:?}");
    for n in 2..=3 {
        let want: Vec<String> = expected(n)
            .into_iter()
            // Only A carries an allele of these lines.
            .filter(|l| {
                let private = ["chr1 100 ", "chr1 300 ", "chrX "];
                !private.iter().any(|p| l.starts_with(p))
            })
            // `T` is the only `ALT` left at `chr1:400`.
            .map(|l| {
                if l.starts_with("chr1 400 ") {
                    l.replace("G,T 0/2", "T 0/1").replace("G,T 0/0", "T 0/0")
                } else {
                    l
                }
            })
            .collect();
        let got = lines(&export(&store, &n.to_string()).1, 9);
        assert_eq!(got, want, "sample {n}");
    }
    // The list goes with the last callset that uses it.
    store.run("delete", &["--callset-id", "2"]);
    assert_eq!(files_containing(&root, b"WSLT").len(), 1);
    store.run("delete", &["--callset-id", "3"]);
    assert_eq!(files_containing(&root, b"WSLT").len(), 0);
}

#[test]
fn replacing_a_bulk_callset_matches_a_fresh_store() {
    // Sample B changes at three lines: `./.`, a variant that goes, and one that comes.
    let replaced = RECORDS
        .replace("./.:.:.", "0/1:44:23")
        .replace("0/1:43:21", "0/0:43:21")
        .replace(
            "0/0:99:30\t0/0:5:3\nchr1\t400",
            "./.:.:.\t0/0:5:3\nchr1\t400",
        );
    let only_b: Vec<String> = replaced
        .lines()
        .map(|l| {
            let f: Vec<&str> = l.split('\t').collect();
            format!("{}\t{}", f[..9].join("\t"), f[10])
        })
        .collect();
    let only_b = only_b.join("\n");
    let store = bulk_store(&[]);
    let b = store.write("b.vcf", &format!("{HEADER}{only_b}\n"));
    let args = [
        "--old-callset-id",
        "2",
        "--new-callset-id",
        "9",
        "--input",
        &b,
    ];
    let status = store.run("replace", &args);
    assert!(status["differ_events"].as_u64().unwrap() > 0);

    let fresh = Store::init(&["--plaintext"]);
    let vcf = fresh.write("in.vcf", &format!("{HEADER}{replaced}"));
    fresh.run("ingest", &["--input", &vcf]);
    let cohort = |store: &Store| {
        let out = store.path("cohort.vcf");
        store.run("export", &["--format", "vcf", "--output", &out]);
        let text = fs::read_to_string(&out).unwrap();
        // The replace erased `chr1:150`, which nobody carries any more.
        let body = text
            .lines()
            .filter(|l| !l.starts_with("##") && !l.starts_with("chr1\t150\t"));
        body.map(str::to_owned).collect::<Vec<_>>()
    };
    assert_eq!(cohort(&store), cohort(&fresh));
    // The replaced callset is still stored, so all of the load keep every line.
    for n in 1..=3 {
        assert_eq!(lines(&export(&store, &n.to_string()).1, 9), expected(n));
    }
    // Once it is erased, the other samples of the load keep the lines that still have a carrier.
    store.run("delete", &["--callset-id", "2"]);
    assert_eq!(cohort(&store), cohort(&fresh));
    let mut want = expected(3);
    want.retain(|l| !l.starts_with("chr1 150 "));
    assert_eq!(lines(&export(&store, "3").1, 9), want);
}

#[test]
fn locus_only_stores_export_a_callset_from_the_tiles() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &format!("{HEADER}{RECORDS}"));
    let args = ["--input", &vcf, "--bulk-load", "--profile", "locus-gt"];
    store.run("ingest", &args);
    let (status, vcf) = export(&store, "2");
    assert!(status["source"].as_str().unwrap().starts_with("tiles"));
    let at = |pos: &str| -> Vec<String> {
        lines(&vcf, 9)
            .into_iter()
            .filter(|l| l.split(' ').nth(1) == Some(pos))
            .collect()
    };
    assert_eq!(at("100"), ["chr1 100 rs1 A G ./.:.:."]);
    assert_eq!(at("500"), ["chr1 500 . C G 0/1:.:."]);
    assert!(vcf.contains("\tFORMAT\tB\n"));
}

/// `*` calls: private to A at 600 and 601, shared at 602, and left alone on the line at 603.
#[test]
fn shredding_erases_private_star_alleles_only() {
    let records = "\
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC
chr1\t600\t.\tA\tG,*\t.\tPASS\t.\tGT\t0/2\t0/1\t0/0
chr1\t601\tstar_id\tA\t*\t.\tPASS\t.\tGT\t0/1\t0/0\t0/0
chr1\t602\t.\tA\tG,*\t.\tPASS\t.\tGT\t0/2\t0/1\t0/2
chr1\t603\tprivate_id\tA\tG,*\t.\tPASS\t.\tGT\t0/1\t0/0\t0/2
";
    let load = || {
        let store = Store::init(&["--plaintext"]);
        let vcf = store.write("in.vcf", &format!("{HEADER}{records}"));
        store.run("ingest", &["--input", &vcf, "--bulk-load"]);
        store
    };
    let sites = |store: &Store, callset: &str| -> Vec<String> {
        let all = lines(&export(store, callset).1, 9).into_iter();
        all.map(|l| l.replace(":.:.", "")).collect()
    };
    let store = load();
    store.run("delete", &["--shred-subject", "1"]);
    let b = [
        "chr1 600 . A G 0/1",
        "chr1 602 . A G,* 0/1",
        "chr1 603 . A * 0/0",
    ];
    let c = [
        "chr1 600 . A G 0/0",
        "chr1 602 . A G,* 0/2",
        "chr1 603 . A * 0/1",
    ];
    assert_eq!(sites(&store, "2"), b);
    assert_eq!(sites(&store, "3"), c);
    // The same through an ordinary delete.
    let store = load();
    store.run("delete", &["--callset-id", "1"]);
    assert_eq!(sites(&store, "2"), b);
    assert_eq!(sites(&store, "3"), c);
}

#[test]
fn quantized_callsets_keep_phase_sets() {
    let header = HEADER.to_owned()
        + "##FORMAT=<ID=PS,Number=1,Type=Integer,Description=\"Set\">\n\
           ##FORMAT=<ID=PGT,Number=1,Type=String,Description=\"Phase\">\n\
           ##FORMAT=<ID=PID,Number=1,Type=String,Description=\"Group\">\n\
           #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tONE\n";
    let calls = [
        ["1000", "GT:PS", "0|1:1000"],
        ["1100", "GT:PS", "1|0:1000"],
        ["1200", "GT", "0|1"],
        ["2000", "GT:PGT:PID", "0/1:1|0:2000_A_G"],
        ["2100", "GT", "0/1"],
    ];
    let records = calls
        .map(|[pos, format, call]| format!("chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\t{format}\t{call}\n"));
    for bulk in [&[][..], &["--bulk-load"]] {
        let store = Store::init(&["--plaintext"]);
        let vcf = store.write("c.vcf", &(header.clone() + &records.concat()));
        let args = [&["--input", &vcf, "--profile", "biobank-dual"][..], bulk].concat();
        store.run("ingest", &args);
        let (_, text) = export(&store, "1");
        let found = text.lines().filter(|l| !l.starts_with('#')).map(|line| {
            let f: Vec<&str> = line.split('\t').collect();
            let values: Vec<&str> = f[9].split(':').collect();
            let get = |key| {
                let at = f[8].split(':').position(|k| k == key);
                at.and_then(|at| values.get(at)).map_or(".", |v| *v)
            };
            [f[1], get("GT"), get("PS"), get("PGT"), get("PID")].join(" ")
        });
        let expected = [
            "1000 0|1 1000 . .",
            "1100 1|0 1000 . .",
            "1200 0|1 . . .",
            "2000 0/1 . 1|0 2000_A_G",
            "2100 0/1 . . .",
        ];
        assert_eq!(found.collect::<Vec<_>>(), expected, "{bulk:?}");
    }
}

/// The second sample has the line of the erased allele without a genotype, but another call at the
/// position. A capsule keeps that line; without capsules nothing may name the allele any more.
#[test]
fn erased_alleles_leave_the_tiles_of_stores_without_capsules() {
    let text = format!(
        "{HEADER}#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tann\tbob\n\
         chr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\t./.\n\
         chr1\t1000\t.\tA\tT\t.\tPASS\t.\tGT\t0/0\t0/1\n"
    );
    for (profile, left) in [("clinical-dual", 2), ("locus-bcf", 1), ("locus-gt", 1)] {
        for load in [&[][..], &["--bulk-load"]] {
            let store = Store::init(&["--plaintext"]);
            let input = store.write("in.vcf", &text);
            let args = ["--input", &input, "--profile", profile];
            store.run("ingest", &[&args[..], load].concat());
            let shred = store.run("delete", &["--shred-subject", "1"]);
            assert_eq!(shred["pruned_alleles"], 1, "{profile} {load:?}");
            store.run("compact", &["--force"]);
            let root = store.path("store/data");
            let tiles = pieces::pieces_below(Path::new(&root)).into_iter();
            let mut tiles =
                tiles.filter(|(name, _)| Path::new(name).extension().is_some_and(|e| e == "wtl"));
            let (_, tile) = tiles.next().unwrap();
            assert!(tiles.next().is_none(), "{profile} {load:?}");
            let tile = SuperTile::decode_wire(&tile).unwrap();
            assert_eq!(tile.alleles().len(), left, "{profile} {load:?}");
        }
    }
}
