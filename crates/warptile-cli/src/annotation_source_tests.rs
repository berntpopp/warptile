#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

use super::*;

fn header(files: &Value) -> LayerHeader {
    LayerHeader {
        origin: json!({"files": files, "alleles_in_store": 5}),
        fields: vec!["X".to_owned()],
        has_united_numbers: true,
        ..LayerHeader::default()
    }
}

#[test]
fn the_command_names_files_that_are_not_where_they_were() {
    let dir = tempfile::tempdir().unwrap();
    let state = dir.path().join("my store");
    std::fs::create_dir_all(state.join("catalog")).unwrap();
    let annotations = state.join("warptile_meta/annotations");
    let input = dir.path().join("a.tsv");
    std::fs::write(&input, "").unwrap();
    let start = format!(
        "warptile annotate --store '{}' --name x --refresh",
        state.display()
    );
    let command = |files| refresh_command(&annotations, "x", &header(&files));
    let there = file_entry(&input, "00", "table");
    assert_eq!(command(json!([there])), start);
    let old = json!({"file": "b c.tsv", "sha256": "11"});
    assert_eq!(
        command(json!([there, old])),
        format!("{start} --input {} 'DIR/b c.tsv'", input.display())
    );
    // A store in a bucket is not where its annotations are.
    std::fs::remove_dir(state.join("catalog")).unwrap();
    assert!(command(json!([there])).contains("--store STORE --local-state-dir '"));
}

#[test]
fn added_alleles_are_counted_from_the_import() {
    let known = header(&json!([]));
    assert_eq!(added_since(&known, 7), Some(2));
    assert_eq!(added_since(&known, 4), Some(0));
    assert_eq!(added_since(&LayerHeader::default(), 7), None);
}

#[test]
fn words_are_safe_in_a_shell() {
    assert_eq!(quoted("/a/b-1.vcf.gz"), "/a/b-1.vcf.gz");
    assert_eq!(quoted("it's $HOME"), r"'it'\''s $HOME'");
    assert_eq!(quoted(""), "''");
}
