//! Removes the names of input files, which can hold the name of a person, from files that go to the
//! bucket of a remote store. Their SHA-256 stays.

use std::path::Path;

use serde_json::Value;
use warptile_core::CoreError;
use warptile_core::wire::{WireCursor, WireWriter};

use crate::layer_file::change_header;
use crate::region_set::RegionSet;
use crate::store_meta::{ANNOTATIONS_DIR, COVERAGE_DIR, REGIONS_DIR};

/// Stands for the name of an input file where a name is needed.
const NOT_SHARED: &str = "(not shared)";

/// Removes the names of input files from the metadata file `name` below `meta_root`. A file without
/// any is not written.
///
/// # Errors
/// Returns read, decoding and write errors.
pub fn remove_file_names(meta_root: &Path, name: &str) -> Result<(), CoreError> {
    let path = meta_root.join(name);
    let Some((dir, file)) = name.split_once('/') else {
        return Ok(());
    };
    let Some((stem, extension)) = file.rsplit_once('.') else {
        return Ok(());
    };
    match (dir, extension) {
        (ANNOTATIONS_DIR, "wann") => change_header(&path, without_annotation_source),
        (COVERAGE_DIR, "wcov") => change_header(&path, without_coverage_source),
        (REGIONS_DIR, "wreg") => {
            let dir = meta_root.join(REGIONS_DIR);
            match RegionSet::open(&dir, stem)? {
                Some(mut set) if set.origin.file != NOT_SHARED => {
                    NOT_SHARED.clone_into(&mut set.origin.file);
                    set.save(&dir, stem)
                }
                _ => Ok(()),
            }
        }
        _ => Ok(()),
    }
}

fn parse(json: &[u8]) -> Result<Value, CoreError> {
    serde_json::from_slice(json).map_err(|e| CoreError::Codec(format!("layer origin: {e}")))
}

fn without_annotation_source(header: &[u8]) -> Result<Option<Vec<u8>>, CoreError> {
    let mut cur = WireCursor::new(header);
    let text = cur.read_str_u32()?;
    let rest = header.get(text.len().saturating_add(4)..);
    let old = parse(text.as_bytes())?;
    let mut origin = old.clone();
    // Older releases recorded one file at the top.
    let files = origin.get_mut("files").and_then(Value::as_array_mut);
    for file in files.into_iter().flatten() {
        remove(file, &["file", "path"]);
    }
    let gene_tables = origin.get_mut("gene_tables").and_then(Value::as_array_mut);
    for table in gene_tables.into_iter().flatten() {
        remove(table, &["file", "path"]);
    }
    let merged = origin.get_mut("merged").and_then(Value::as_array_mut);
    for entry in merged.into_iter().flatten() {
        let mfiles = entry.get_mut("files").and_then(Value::as_array_mut);
        for file in mfiles.into_iter().flatten() {
            remove(file, &["file", "path"]);
        }
    }
    remove(&mut origin, &["file", "path"]);
    if let Some(vep) = origin.get_mut("vep") {
        remove(vep, &["program", "arguments"]);
    }
    if let Some(lines) = origin.get_mut("annotator").and_then(Value::as_array_mut) {
        // The command lines of annotators name their input.
        lines.retain(|line| !line.as_str().is_some_and(|l| l.starts_with("##SnpEffCmd")));
        for line in lines {
            if let Some(first) = line.as_str().and_then(|l| l.split_whitespace().next()) {
                *line = first.into();
            }
        }
    }
    if origin == old {
        return Ok(None);
    }
    let mut out = WireWriter::new();
    out.write_str_u32(&origin.to_string())?;
    out.write_raw(rest.unwrap_or_default());
    Ok(Some(out.into_bytes()))
}

fn remove(value: &mut Value, keys: &[&str]) {
    if let Some(object) = value.as_object_mut() {
        object.retain(|key, _| !keys.contains(&key.as_str()));
    }
}

fn without_coverage_source(header: &[u8]) -> Result<Option<Vec<u8>>, CoreError> {
    let old = parse(header)?;
    let mut new = old.clone();
    let tracks = new.get_mut("tracks").and_then(Value::as_array_mut);
    for track in tracks.into_iter().flatten() {
        if let Some(file) = track.get_mut("file") {
            *file = NOT_SHARED.into();
        }
    }
    Ok((new != old).then(|| new.to_string().into_bytes()))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use serde_json::json;

    use super::*;

    #[test]
    fn the_source_of_annotations_loses_only_names() {
        let origin = json!({
            "warptile": "1",
            "files": [{"file": "Smith.vcf", "path": "/x/Smith.vcf", "sha256": "ab", "format": "vcf"}],
            "gene_tables": [{"file": "Smith_ncs.tsv", "path": "/x/Smith_ncs.tsv", "sha256": "cd", "format": "gene_table"}],
            "merged": [{"files": [{"file": "Smith_nvs.tsv", "path": "/x/Smith_nvs.tsv", "sha256": "ef", "format": "table"}], "fields": ["nvs"]}],
            "vep": {"program": "/home/smith/vep", "arguments": ["--cache"]},
            "annotator": ["##VEP=\"v110\" cache=\"/home/smith\"", "##SnpEffCmd=\"x Smith.vcf\""],
        });
        let mut w = WireWriter::new();
        w.write_str_u32(&origin.to_string()).unwrap();
        w.write_raw(b"genes");
        let new = without_annotation_source(w.as_slice()).unwrap().unwrap();
        assert!(
            !String::from_utf8_lossy(&new)
                .to_lowercase()
                .contains("smith")
        );
        let text = WireCursor::new(&new).read_str_u32().unwrap();
        let expected = json!({
            "warptile": "1",
            "files": [{"sha256": "ab", "format": "vcf"}],
            "gene_tables": [{"sha256": "cd", "format": "gene_table"}],
            "merged": [{"files": [{"sha256": "ef", "format": "table"}], "fields": ["nvs"]}],
            "vep": {},
            "annotator": ["##VEP=\"v110\""],
        });
        assert_eq!(serde_json::from_str::<Value>(&text).unwrap(), expected);
        assert!(new.ends_with(b"genes"));
        assert!(without_annotation_source(&new).unwrap().is_none());
    }
}
