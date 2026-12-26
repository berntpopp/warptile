//! Text in the files of the sample table.

use std::fmt::Write as _;
use std::fs;
use std::path::Path;

/// Content of a file with samples, without its compression.
pub fn plain(bytes: &[u8]) -> Vec<u8> {
    assert!(bytes.starts_with(b"WSMP\x01\x00\x00\x00"));
    zstd::stream::decode_all(&bytes[16..bytes.len() - 4]).unwrap()
}

/// The directory and all files of the sample table of `store`. Of a name only the end that differs
/// from the name before is in a file.
pub fn samples_text(store: &Path) -> String {
    let meta = store.join("warptile_meta");
    let mut text = fs::read_to_string(meta.join("samples.json")).unwrap();
    for entry in fs::read_dir(meta.join("samples")).into_iter().flatten() {
        let bytes = plain(&fs::read(entry.unwrap().path()).unwrap());
        writeln!(text, "{}", String::from_utf8_lossy(&bytes)).unwrap();
    }
    text
}
