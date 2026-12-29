//! VEP cache fingerprinting and seen-allele persistence for incremental `annotate --vep`.

use std::collections::BTreeSet;
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};

use serde_json::Value;
use tracing::warn;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{AlleleUid, CoreError};

use crate::annotation_run::VepCommand;
use crate::layer_file;
use crate::store_lock::atomic_write_bytes;

/// Binary magic header for the sidecar tracking alleles already queried against VEP.
const SEEN_MAGIC: [u8; 8] = *b"WVEP\x01\x00\x00\x00";
const SEEN_EXTENSION: &str = "vep_seen";

/// Execution-only VEP / `vep-rs` flags that take a following value argument and do not change
/// annotation semantics.
const VALUE_EXEC_FLAGS: [&str; 14] = [
    "--fork",
    "--buffer_size",
    "--buffer-size",
    "--threads",
    "-t",
    "--jobs",
    "-j",
    "--batch_size",
    "--batch-size",
    "--chunk_size",
    "--chunk-size",
    "--stats_file",
    "--warning_file",
    "--compress_output",
];

/// Execution-only boolean VEP / `vep-rs` flags that take no value argument.
const BOOL_EXEC_FLAGS: [&str; 9] = [
    "--quiet",
    "-q",
    "--verbose",
    "-v",
    "--no_progress",
    "--no-progress",
    "--no_stats",
    "--no-stats",
    "--force_overwrite",
];

/// Strips execution-only flags (such as `--fork`, `--buffer_size`, `--threads`) from a VEP
/// argument list so changing runtime parallelism or buffering does not invalidate cached
/// incremental annotations.
pub(crate) fn fingerprint_vep_args(args: &[String]) -> Vec<&str> {
    let mut out = Vec::with_capacity(args.len());
    let mut skip_next = false;
    for arg in args {
        if skip_next {
            skip_next = false;
            continue;
        }
        let s = arg.as_str();
        if VALUE_EXEC_FLAGS.contains(&s) {
            skip_next = true;
            continue;
        }
        if let Some((flag, _)) = s.split_once('=')
            && VALUE_EXEC_FLAGS.contains(&flag)
        {
            continue;
        }
        if (s.starts_with("-t") || s.starts_with("-j"))
            && s.len() > 2
            && s.get(2..)
                .is_some_and(|rest| rest.bytes().all(|b| b.is_ascii_digit()))
        {
            continue;
        }
        if BOOL_EXEC_FLAGS.contains(&s) {
            continue;
        }
        out.push(s);
    }
    out
}

/// Returns `true` if `existing_origin["vep"]` refers to the same VEP program and semantically
/// equivalent arguments (ignoring execution-only flags) as `vep`.
pub(crate) fn vep_matches(existing_origin: &Value, vep: &VepCommand) -> bool {
    let Some(existing_vep) = existing_origin.get("vep") else {
        return false;
    };
    let existing_prog = existing_vep.get("program").and_then(Value::as_str);
    if existing_prog != Some(&*vep.program.to_string_lossy()) {
        return false;
    }
    let Some(existing_args) = existing_vep
        .get("arguments")
        .and_then(Value::as_array)
        .and_then(|arr| {
            arr.iter()
                .map(|v| v.as_str().map(str::to_owned))
                .collect::<Option<Vec<String>>>()
        })
    else {
        return false;
    };
    fingerprint_vep_args(&existing_args) == fingerprint_vep_args(&vep.arguments)
}

fn seen_path(dir: &Path, name: &str) -> Result<PathBuf, CoreError> {
    layer_file::named_path(dir, name, "annotation layer", SEEN_EXTENSION)
}

/// Loads the set of alleles previously sent to VEP for layer `name`, returning an empty set if
/// absent, corrupt, or recorded for a different VEP fingerprint.
pub(crate) fn load_vep_seen(dir: &Path, name: &str, vep: &VepCommand) -> BTreeSet<AlleleUid> {
    let Ok(path) = seen_path(dir, name) else {
        return BTreeSet::new();
    };
    let bytes = match fs::read(&path) {
        Ok(bytes) => bytes,
        Err(e) if e.kind() == ErrorKind::NotFound => return BTreeSet::new(),
        Err(e) => {
            warn!(
                "ignore unreadable VEP seen-allele cache {}: {e}",
                path.display()
            );
            return BTreeSet::new();
        }
    };
    let expected_fp = vep_fingerprint_bytes(vep);
    match decode_vep_seen(&bytes) {
        Ok((fp, set)) if fp == expected_fp => set,
        Ok(_) => BTreeSet::new(),
        Err(e) => {
            warn!(
                "ignore corrupt VEP seen-allele cache {}: {e}",
                path.display()
            );
            BTreeSet::new()
        }
    }
}

/// Atomically persists the set of alleles already sent to VEP for layer `name`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] if writing fails.
pub(crate) fn save_vep_seen(
    dir: &Path,
    name: &str,
    vep: &VepCommand,
    seen: &BTreeSet<AlleleUid>,
) -> Result<(), CoreError> {
    let path = seen_path(dir, name)?;
    let fp = vep_fingerprint_bytes(vep);
    let bytes = encode_vep_seen(&fp, seen)?;
    atomic_write_bytes(&path, &bytes)
}

/// Removes the VEP seen-allele sidecar for layer `name` if it exists (for example, when a layer
/// is overwritten by a non-VEP import).
pub(crate) fn remove_vep_seen(dir: &Path, name: &str) {
    if let Ok(path) = seen_path(dir, name) {
        let _ = fs::remove_file(path);
    }
}

/// Removes erased alleles from the VEP seen-allele sidecar for layer `name`, if one exists.
///
/// # Errors
/// Returns [`CoreError::Storage`] if updating the sidecar fails.
pub(crate) fn prune_vep_seen(
    dir: &Path,
    name: &str,
    gone: &BTreeSet<AlleleUid>,
) -> Result<(), CoreError> {
    let path = seen_path(dir, name)?;
    let bytes = match fs::read(&path) {
        Ok(bytes) => bytes,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(()),
        Err(e) => {
            warn!(
                "ignore unreadable VEP seen-allele cache {}: {e}",
                path.display()
            );
            return Ok(());
        }
    };
    let Ok((fp, mut seen)) = decode_vep_seen(&bytes) else {
        return Ok(());
    };
    let before = seen.len();
    seen.retain(|uid| !gone.contains(uid));
    if seen.len() != before {
        let encoded = encode_vep_seen(&fp, &seen)?;
        atomic_write_bytes(&path, &encoded)?;
    }
    Ok(())
}

fn vep_fingerprint_bytes(vep: &VepCommand) -> Vec<u8> {
    let prog = vep.program.to_string_lossy();
    let args = fingerprint_vep_args(&vep.arguments);
    let mut out = Vec::with_capacity(prog.len().saturating_add(args.len().saturating_mul(16)));
    out.extend_from_slice(prog.as_bytes());
    for arg in args {
        out.push(0);
        out.extend_from_slice(arg.as_bytes());
    }
    out
}

fn encode_vep_seen(fp: &[u8], seen: &BTreeSet<AlleleUid>) -> Result<Vec<u8>, CoreError> {
    let mut body = WireWriter::with_capacity(
        fp.len()
            .saturating_add(seen.len().saturating_mul(AlleleUid::WIRE_LEN))
            .saturating_add(24),
    );
    body.write_bytes_u32(fp)?;
    body.write_varint_u64(u64::try_from(seen.len()).unwrap_or(u64::MAX));
    for uid in seen {
        body.write_raw(&uid.to_bytes());
    }
    let mut out = WireWriter::with_capacity(body.len().saturating_add(12));
    out.write_raw(&SEEN_MAGIC);
    out.write_u32(body.crc32());
    out.write_raw(body.as_slice());
    Ok(out.into_bytes())
}

fn decode_vep_seen(bytes: &[u8]) -> Result<(Vec<u8>, BTreeSet<AlleleUid>), CoreError> {
    let mut cur = WireCursor::new(bytes);
    let magic = cur.read_array::<8>()?;
    if magic != SEEN_MAGIC {
        return Err(CoreError::Codec("vep_seen: bad magic".to_owned()));
    }
    let crc = cur.read_u32()?;
    let body = bytes
        .get(12..)
        .ok_or_else(|| CoreError::Codec("vep_seen: truncated body".to_owned()))?;
    verify_crc32(body, crc)?;
    let mut body_cur = WireCursor::new(body);
    let fp = body_cur.read_bytes_u32()?.to_vec();
    let count = body_cur.read_varint_u64()?;
    let count = usize::try_from(count)
        .map_err(|_| CoreError::Codec("vep_seen: count overflow".to_owned()))?;
    let mut out = BTreeSet::new();
    for _ in 0..count {
        let raw = body_cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        out.insert(AlleleUid::from_bytes(raw)?);
    }
    if !body_cur.is_eof() {
        return Err(CoreError::Codec("vep_seen: trailing bytes".to_owned()));
    }
    Ok((fp, out))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{AllelePayload, ContigId, CoordSystemDigest, LocusAnchor};

    use super::*;

    #[test]
    fn fingerprint_excludes_execution_only_flags() {
        let base: Vec<String> = ["--cache", "--dir", "/cache", "--plugin", "dbNSFP,db.gz"]
            .into_iter()
            .map(str::to_owned)
            .collect();
        let varied: Vec<String> = [
            "--fork",
            "8",
            "--cache",
            "--buffer_size=20000",
            "--dir",
            "/cache",
            "--threads",
            "16",
            "-t4",
            "-j",
            "2",
            "--quiet",
            "--no_progress",
            "--plugin",
            "dbNSFP,db.gz",
            "--batch-size",
            "5000",
        ]
        .into_iter()
        .map(str::to_owned)
        .collect();
        assert_eq!(fingerprint_vep_args(&base), fingerprint_vep_args(&varied));

        let different: Vec<String> = ["--cache", "--dir", "/other", "--plugin", "dbNSFP,db.gz"]
            .into_iter()
            .map(str::to_owned)
            .collect();
        assert_ne!(
            fingerprint_vep_args(&base),
            fingerprint_vep_args(&different)
        );
    }

    #[test]
    fn vep_seen_roundtrip_and_corruption_fallback() {
        let dir = tempfile::tempdir().unwrap();
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let make_uid = |pos: u32| {
            AlleleUid::compute(
                coord,
                &LocusAnchor::Linear {
                    contig: ContigId(1),
                    pos_0based: pos,
                    ref_len: 1,
                },
                &AllelePayload::LinearAlt {
                    ref_bases: b"A".to_vec(),
                    alt_bases: b"G".to_vec(),
                },
            )
        };
        let u1 = make_uid(100);
        let u2 = make_uid(200);
        let vep = VepCommand {
            program: PathBuf::from("vep"),
            arguments: vec!["--cache".to_owned(), "--fork".to_owned(), "4".to_owned()],
        };
        let vep_same_fp = VepCommand {
            program: PathBuf::from("vep"),
            arguments: vec!["--cache".to_owned(), "--fork".to_owned(), "16".to_owned()],
        };
        let vep_diff_fp = VepCommand {
            program: PathBuf::from("vep"),
            arguments: vec![
                "--cache".to_owned(),
                "--plugin".to_owned(),
                "dbNSFP".to_owned(),
            ],
        };
        let set: BTreeSet<AlleleUid> = [u1, u2].into_iter().collect();
        save_vep_seen(dir.path(), "default", &vep, &set).unwrap();
        assert_eq!(load_vep_seen(dir.path(), "default", &vep_same_fp), set);
        assert_eq!(
            load_vep_seen(dir.path(), "default", &vep_diff_fp),
            BTreeSet::new()
        );

        let gone: BTreeSet<AlleleUid> = [u1].into_iter().collect();
        prune_vep_seen(dir.path(), "default", &gone).unwrap();
        assert_eq!(
            load_vep_seen(dir.path(), "default", &vep_same_fp),
            [u2].into_iter().collect()
        );

        // Corrupt bytes fall back safely to empty set instead of erroring.
        let path = seen_path(dir.path(), "default").unwrap();
        fs::write(&path, b"WVEP\x01\x00\x00\x00badcrc").unwrap();
        assert_eq!(load_vep_seen(dir.path(), "default", &vep), BTreeSet::new());

        remove_vep_seen(dir.path(), "default");
        assert!(!path.exists());
    }
}
