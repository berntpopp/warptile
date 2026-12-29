//! A store with one file of a later format version is refused with a message that says so.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;

use common::{Store, files_below, one_site_vcf};

/// Kind of the file and offset of its version byte, for files that have one.
fn version_at(bytes: &[u8]) -> Option<(String, usize)> {
    // A catalog value frames another file: `WKV1 | seq u64 | crc32 u32 | payload`.
    let at = if bytes.starts_with(b"WKV1") { 16 } else { 0 };
    let magic = bytes.get(at..at + 8)?;
    let versioned = magic[0] == b'W' && (1..10).contains(&magic[4]) && magic[5..] == [0, 0, 0];
    versioned.then(|| (String::from_utf8_lossy(&magic[..4]).into_owned(), at + 4))
}

fn crc32(bytes: &[u8]) -> u32 {
    !bytes.iter().fold(u32::MAX, |crc, &byte| {
        (0..8).fold(crc ^ u32::from(byte), |c, _| {
            (c >> 1) ^ (0xEDB8_8320 & (c & 1).wrapping_neg())
        })
    })
}

#[test]
fn files_of_a_newer_release_are_named_as_such() {
    let store = Store::init(&["--plaintext"]);
    let vcf = store.write("in.vcf", &one_site_vcf("alice", 100));
    store.run("ingest", &["--input", &vcf]);
    store.run("compact", &["--force"]);
    let out = store.path("out.vcf");
    let commands: [(&str, Vec<&str>); 4] = [
        (
            "query",
            vec![
                "--mode", "summary", "--contig", "chr1", "--start", "0", "--end", "1000",
            ],
        ),
        ("export", vec!["--format", "vcf", "--output", &out]),
        (
            "export",
            vec!["--callset-id", "1", "--format", "vcf", "--output", &out],
        ),
        ("callsets", vec![]),
    ];
    for (command, args) in &commands {
        assert!(store.output(command, args).status.success(), "{command}");
    }

    let mut files: BTreeMap<String, Vec<(PathBuf, usize, Vec<u8>)>> = BTreeMap::new();
    let root = PathBuf::from(store.path("store"));
    for (name, bytes) in files_below(&root) {
        if let Some((kind, at)) = version_at(&bytes) {
            let of_kind = files.entry(kind).or_default();
            of_kind.push((root.join(name), at, bytes));
        }
    }
    let mut refused = Vec::new();
    for (kind, of_kind) in files {
        for (path, at, good) in &of_kind {
            let mut newer = good.clone();
            newer[*at] = 10;
            if *at > 4 {
                let crc = crc32(&newer[16..]).to_le_bytes();
                newer[12..16].copy_from_slice(&crc);
            }
            fs::write(path, &newer).unwrap();
        }
        let mut told = false;
        for (command, args) in &commands {
            let run = store.output(command, args);
            let message = String::from_utf8(run.stderr).unwrap();
            if !run.status.success() {
                assert!(
                    message.contains("this store was written by a newer Warptile; needs at least")
                        && message.contains(&format!("format 10 of {kind} files")),
                    "{command} with a newer {kind}: {message}"
                );
                told = true;
            }
        }
        if told {
            refused.push(kind);
        }
        for (path, _, good) in of_kind {
            fs::write(path, good).unwrap();
        }
    }
    for kind in ["WMNF", "WKVP", "WTL1", "WHDR", "WMTA", "WSMP"] {
        assert!(refused.iter().any(|k| k == kind), "{kind}: {refused:?}");
    }
}
