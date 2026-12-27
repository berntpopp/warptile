//! Takes packed objects apart for tests that look at the files of a store (included with `#[path]`).
//!
//! It does not ask the catalog where the pieces are: also those count that nothing refers to.
#![allow(dead_code, clippy::unwrap_used, clippy::indexing_slicing)]

use std::path::Path;

/// Extension of a packed object, and start and extension of its pieces.
const PACKED: [(&str, &[u8; 4], &str); 4] = [
    ("wtls", b"WTL1", "wtl"),
    ("wtls", b"WCOL", "wtl.col"),
    ("wsums", b"WSUM", "wsum"),
    ("wanns", b"WANN", "wtl.ann"),
];

/// The pieces of the file `name` with names of their own, or the file itself.
pub fn pieces_of(name: &str, raw: &[u8]) -> Vec<(String, Vec<u8>)> {
    let extension = Path::new(name).extension().and_then(|e| e.to_str());
    let kinds = PACKED.iter().filter(|(e, ..)| extension == Some(*e));
    let kinds: Vec<_> = kinds.collect();
    if kinds.is_empty() {
        return vec![(name.to_owned(), raw.to_vec())];
    }
    // Every piece starts with four letters and a version.
    let kind_at = |at: usize| {
        let start = raw.get(at..at + 8)?;
        let is_version = (1..16).contains(&start[4]) && start[5..] == [0; 3];
        let kind = kinds.iter().find(|(_, magic, _)| start[..4] == magic[..]);
        kind.filter(|_| is_version).map(|(.., piece)| *piece)
    };
    let starts: Vec<(usize, &str)> = (0..raw.len())
        .filter_map(|at| Some((at, kind_at(at)?)))
        .collect();
    assert_eq!(starts.first().map(|s| s.0), Some(0), "start of {name}");
    let ends = starts.iter().skip(1).map(|s| s.0).chain([raw.len()]);
    let pieces = starts.iter().zip(ends).map(|((start, kind), end)| {
        let bytes = raw[*start..end].to_vec();
        (format!("{name}/{start:09}.{kind}"), bytes)
    });
    pieces.collect()
}

/// All files below `root` with packed objects taken apart.
pub fn pieces_below(root: &Path) -> Vec<(String, Vec<u8>)> {
    let mut out = Vec::new();
    let mut dirs = vec![root.to_owned()];
    while let Some(next) = dirs.pop() {
        for entry in std::fs::read_dir(next).into_iter().flatten() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                dirs.push(path);
            } else {
                let raw = std::fs::read(&path).unwrap();
                out.extend(pieces_of(path.to_str().unwrap(), &raw));
            }
        }
    }
    out
}

/// Number of files and pieces whose name ends in `suffix`.
pub fn count_with_suffix(root: &Path, suffix: &str) -> usize {
    let pieces = pieces_below(root).into_iter();
    pieces.filter(|(name, _)| name.ends_with(suffix)).count()
}
