//! VEP cache fingerprinting and seen-allele persistence for incremental `annotate --vep`.
//!
//! Sidecar files live in the local-only subdirectory `annotations/.vep_cache/<name>.vep_seen`
//! (never uploaded to remote buckets by [`crate::shared_files::shared_files`]) and follow
//! `docs/spec/wvep-seen-v1.md`.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::ErrorKind;
use std::path::{Path, PathBuf};
use std::sync::{Mutex, OnceLock};

use aws_lc_rs::digest::{Context, SHA256};
#[cfg(test)]
use serde_json::Value;
use tracing::warn;
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{AlleleUid, CoreError, WindowId};

use crate::annotation_layer::LayerWindow;
use crate::annotation_run::VepCommand;
use crate::layer_file;
use crate::store_lock::atomic_write_bytes;

/// Minimum `origin["vep"]["parser_version"]` required to reuse an existing VEP layer
/// incrementally. Bumped when annotation parsing semantics change (issue #68).
pub(crate) const VEP_PARSER_VERSION: u64 = 2;

/// Binary magic header for the sidecar tracking empty-row alleles already queried against VEP.
const SEEN_MAGIC: [u8; 8] = *b"WVEP\x01\x00\x00\x00";
const CACHE_SUBDIR: &str = ".vep_cache";
const SEEN_EXTENSION: &str = "vep_seen";
const FINGERPRINT_LEN: usize = 32;

/// Verified execution-only VEP / `vep-rs` flags that take a following value argument and do not
/// alter annotation semantics.
///
/// NOTE: `-t` is `--terms` (`SO`/`NCBI`) in both Ensembl VEP and `vep-rs`, so it is deliberately
/// NOT excluded here.
const VALUE_EXEC_FLAGS: [&str; 7] = [
    "--fork",
    "--buffer_size",
    "--buffer-size",
    "--threads",
    "--stats_file",
    "--warning_file",
    "--compress_output",
];

/// Verified execution-only boolean VEP / `vep-rs` flags that take no value argument.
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

/// Pending seen-allele state staged after VEP exits cleanly and committed only after
/// [`crate::annotation_layer::write_layer`] atomically replaces `<name>.wann`.
pub(crate) struct PendingSeen {
    fp_sha256: [u8; FINGERPRINT_LEN],
    candidates: BTreeSet<AlleleUid>,
}

fn pending_store() -> &'static Mutex<BTreeMap<(PathBuf, String), PendingSeen>> {
    static PENDING: OnceLock<Mutex<BTreeMap<(PathBuf, String), PendingSeen>>> = OnceLock::new();
    PENDING.get_or_init(|| Mutex::new(BTreeMap::new()))
}

/// Clears any stale staged seen-allele state for `(dir, name)`.
pub(crate) fn clear_pending_vep_seen(dir: &Path, name: &str) {
    if let Ok(mut guard) = pending_store().lock() {
        guard.remove(&(dir.to_path_buf(), name.to_owned()));
    }
}

/// Stages `candidates` for `(dir, name)` to be committed once `write_layer` succeeds.
#[cfg(test)]
pub(crate) fn stage_pending_vep_seen(
    dir: &Path,
    name: &str,
    vep: &VepCommand,
    candidates: BTreeSet<AlleleUid>,
) {
    let entry = PendingSeen {
        fp_sha256: vep_fingerprint_sha256(vep),
        candidates,
    };
    if let Ok(mut guard) = pending_store().lock() {
        guard.insert((dir.to_path_buf(), name.to_owned()), entry);
    }
}

/// Pops staged seen-allele state for `(dir, name)`, if any.
pub(crate) fn take_pending_vep_seen(dir: &Path, name: &str) -> Option<PendingSeen> {
    pending_store()
        .lock()
        .ok()
        .and_then(|mut guard| guard.remove(&(dir.to_path_buf(), name.to_owned())))
}

/// Commits staged seen-allele state after `<name>.wann` has been written atomically, storing ONLY
/// alleles absent from the written `.wann` windows (`candidates \ uids_in_windows`). Removes the
/// sidecar if empty. Shared (`gs://`) stores keep no local `.vep_cache/` sidecar and clear any
/// pre-existing one. Any I/O error logs a warning rather than failing the already-committed import.
pub(crate) fn commit_pending_vep_seen(
    dir: &Path,
    name: &str,
    mut pending: PendingSeen,
    windows: &[(WindowId, LayerWindow)],
) {
    if is_shared_store(dir) {
        if let Err(e) = remove_cache_dir(dir) {
            warn!("failed to clear VEP cache dir on shared store: {e}");
        }
        return;
    }
    if !pending.candidates.is_empty() {
        for (_, lw) in windows {
            if pending.candidates.is_empty() {
                break;
            }
            match lw.sites.alleles() {
                Ok(uids) => {
                    for uid in uids {
                        pending.candidates.remove(&uid);
                    }
                }
                Err(e) => {
                    warn!("skip VEP seen-allele sidecar update for {name:?}: {e}");
                    return;
                }
            }
        }
    }
    if pending.candidates.is_empty() {
        remove_vep_seen(dir, name);
        return;
    }
    let path = match seen_path(dir, name) {
        Ok(path) => path,
        Err(e) => {
            warn!("skip VEP seen-allele sidecar for {name:?}: {e}");
            return;
        }
    };
    let bytes = encode_vep_seen(&pending.fp_sha256, &pending.candidates);
    if let Err(e) = atomic_write_bytes(&path, &bytes) {
        warn!(
            "failed to write VEP seen-allele cache {}: {e}",
            path.display()
        );
    }
}

/// Writes the exact empty-row seen-allele set after a streamed `<name>.wann` commit without
/// materializing all sent alleles in RAM.
pub(crate) fn commit_vep_seen_uids(
    dir: &Path,
    name: &str,
    vep: &VepCommand,
    empty_seen: BTreeSet<AlleleUid>,
) {
    let pending = PendingSeen {
        fp_sha256: vep_fingerprint_sha256(vep),
        candidates: empty_seen,
    };
    commit_pending_vep_seen(dir, name, pending, &[]);
}

/// Strips verified execution-only flags (such as `--fork`, `--buffer_size`, `--threads`) from a
/// VEP argument list so changing runtime parallelism or buffering does not invalidate cached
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
        if BOOL_EXEC_FLAGS.contains(&s) {
            continue;
        }
        out.push(s);
    }
    out
}

/// Returns `true` if `existing_origin["vep"]` refers to the same VEP program, semantically
/// equivalent arguments (ignoring verified execution-only flags), and a compatible
/// `parser_version >= VEP_PARSER_VERSION`.
#[cfg(test)]
pub(crate) fn vep_matches(existing_origin: &Value, vep: &VepCommand) -> bool {
    let Some(existing_vep) = existing_origin.get("vep") else {
        return false;
    };
    let parser_version = existing_vep
        .get("parser_version")
        .and_then(Value::as_u64)
        .unwrap_or(0);
    if parser_version < VEP_PARSER_VERSION {
        return false;
    }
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

fn cache_dir(dir: &Path) -> PathBuf {
    dir.join(CACHE_SUBDIR)
}

/// Returns `true` when `dir` (`<meta_root>/annotations`) belongs to a shared remote store
/// (`<meta_root>/.shared.json` exists). Shared stores keep no local `.vep_seen` sidecar so
/// local caches cannot retain `AlleleUid`s erased remotely by another host.
fn is_shared_store(dir: &Path) -> bool {
    dir.parent()
        .is_some_and(|meta_root| meta_root.join(".shared.json").exists())
}

fn remove_cache_dir(dir: &Path) -> Result<(), CoreError> {
    let cdir = cache_dir(dir);
    match fs::remove_dir_all(&cdir) {
        Ok(()) => Ok(()),
        Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
        Err(e) => Err(CoreError::Storage(format!(
            "remove VEP cache dir {}: {e}",
            cdir.display()
        ))),
    }
}

fn seen_path(dir: &Path, name: &str) -> Result<PathBuf, CoreError> {
    layer_file::named_path(&cache_dir(dir), name, "annotation layer", SEEN_EXTENSION)
}

/// Loads the set of empty-row alleles previously sent to VEP for layer `name`, returning an empty
/// set if absent, corrupt, on a shared store, or recorded for a different VEP fingerprint.
pub(crate) fn load_vep_seen(dir: &Path, name: &str, vep: &VepCommand) -> BTreeSet<AlleleUid> {
    if is_shared_store(dir) {
        let _ = remove_cache_dir(dir);
        return BTreeSet::new();
    }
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
    let expected_fp = vep_fingerprint_sha256(vep);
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

/// Removes the VEP seen-allele sidecar for layer `name` if it exists.
pub(crate) fn remove_vep_seen(dir: &Path, name: &str) {
    if let Ok(path) = seen_path(dir, name) {
        let _ = fs::remove_file(path);
    }
}

/// Prunes erased alleles from EVERY `.vep_seen` sidecar in `dir/.vep_cache/` (including orphaned
/// sidecars whose `.wann` layer no longer exists). On shared stores, deletes any pre-existing
/// `.vep_cache/` directory. Corrupt or unreadable sidecars are deleted so erased alleles cannot
/// survive in them; failure to delete returns [`CoreError::Storage`].
///
/// # Errors
/// Returns [`CoreError::Storage`] if enumerating, rewriting, or deleting a sidecar fails.
pub(crate) fn prune_all_vep_seen(dir: &Path, gone: &BTreeSet<AlleleUid>) -> Result<(), CoreError> {
    if is_shared_store(dir) {
        return remove_cache_dir(dir);
    }
    let cdir = cache_dir(dir);
    let entries = match fs::read_dir(&cdir) {
        Ok(entries) => entries,
        Err(e) if e.kind() == ErrorKind::NotFound => return Ok(()),
        Err(e) => {
            return Err(CoreError::Storage(format!(
                "read_dir {}: {e}",
                cdir.display()
            )));
        }
    };
    for entry in entries {
        let path = entry
            .map_err(|e| CoreError::Storage(format!("read_dir {}: {e}", cdir.display())))?
            .path();
        if path.extension().is_none_or(|e| e != SEEN_EXTENSION) {
            continue;
        }
        let delete_sidecar = || -> Result<(), CoreError> {
            match fs::remove_file(&path) {
                Ok(()) => Ok(()),
                Err(e) if e.kind() == ErrorKind::NotFound => Ok(()),
                Err(e) => Err(CoreError::Storage(format!(
                    "delete VEP seen-allele cache {}: {e}",
                    path.display()
                ))),
            }
        };
        let bytes = match fs::read(&path) {
            Ok(bytes) => bytes,
            Err(e) if e.kind() == ErrorKind::NotFound => continue,
            Err(_) => {
                delete_sidecar()?;
                continue;
            }
        };
        let Ok((fp, mut seen)) = decode_vep_seen(&bytes) else {
            delete_sidecar()?;
            continue;
        };
        let before = seen.len();
        seen.retain(|uid| !gone.contains(uid));
        if seen.is_empty() {
            delete_sidecar()?;
        } else if seen.len() != before {
            let encoded = encode_vep_seen(&fp, &seen);
            atomic_write_bytes(&path, &encoded)?;
        }
    }
    Ok(())
}

/// 32-byte SHA-256 digest of `(program, NUL, normalized_args..., NUL, parser_version)` so no raw
/// program path or command-line arguments are ever written into `.vep_seen`.
pub(crate) fn vep_fingerprint_sha256(vep: &VepCommand) -> [u8; FINGERPRINT_LEN] {
    let mut ctx = Context::new(&SHA256);
    ctx.update(vep.program.to_string_lossy().as_bytes());
    for arg in fingerprint_vep_args(&vep.arguments) {
        ctx.update(&[0]);
        ctx.update(arg.as_bytes());
    }
    ctx.update(&[0]);
    ctx.update(&VEP_PARSER_VERSION.to_le_bytes());
    let digest = ctx.finish();
    let mut out = [0_u8; FINGERPRINT_LEN];
    out.copy_from_slice(digest.as_ref());
    out
}

fn encode_vep_seen(fp_sha256: &[u8; FINGERPRINT_LEN], seen: &BTreeSet<AlleleUid>) -> Vec<u8> {
    let mut body = WireWriter::with_capacity(
        FINGERPRINT_LEN
            .saturating_add(seen.len().saturating_mul(AlleleUid::WIRE_LEN))
            .saturating_add(16),
    );
    body.write_raw(fp_sha256);
    body.write_varint_u64(u64::try_from(seen.len()).unwrap_or(u64::MAX));
    for uid in seen {
        body.write_raw(&uid.to_bytes());
    }
    let mut out = WireWriter::with_capacity(body.len().saturating_add(12));
    out.write_raw(&SEEN_MAGIC);
    out.write_u32(body.crc32());
    out.write_raw(body.as_slice());
    out.into_bytes()
}

fn decode_vep_seen(
    bytes: &[u8],
) -> Result<([u8; FINGERPRINT_LEN], BTreeSet<AlleleUid>), CoreError> {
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
    let fp = body_cur.read_array::<FINGERPRINT_LEN>()?;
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
    use serde_json::json;
    use warptile_core::{AllelePayload, ContigId, CoordSystemDigest, LocusAnchor};

    use super::*;

    fn make_uid(pos: u32) -> AlleleUid {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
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
    }

    fn cmd(args: &[&str]) -> VepCommand {
        VepCommand {
            program: PathBuf::from("/opt/secret-user-path/vep"),
            arguments: args.iter().map(|s| (*s).to_owned()).collect(),
        }
    }

    #[test]
    fn fingerprint_excludes_only_verified_exec_flags_and_keeps_terms() {
        let base = cmd(&["--cache", "--dir", "/cache", "--plugin", "dbNSFP,db.gz"]);
        let varied = cmd(&[
            "--fork",
            "8",
            "--cache",
            "--buffer_size=20000",
            "--dir",
            "/cache",
            "--threads",
            "16",
            "--quiet",
            "--no_progress",
            "--plugin",
            "dbNSFP,db.gz",
        ]);
        assert_eq!(
            fingerprint_vep_args(&base.arguments),
            fingerprint_vep_args(&varied.arguments)
        );
        assert_eq!(
            vep_fingerprint_sha256(&base),
            vep_fingerprint_sha256(&varied)
        );

        // `-t` is `--terms` (SO vs NCBI) in VEP and vep-rs and MUST invalidate cache.
        let terms_so = cmd(&["--cache", "-t", "SO"]);
        let terms_ncbi = cmd(&["--cache", "-t", "NCBI"]);
        assert_ne!(
            fingerprint_vep_args(&terms_so.arguments),
            fingerprint_vep_args(&terms_ncbi.arguments)
        );
        assert_ne!(
            vep_fingerprint_sha256(&terms_so),
            vep_fingerprint_sha256(&terms_ncbi)
        );

        // Undefined/unknown flags (e.g. `-j`, `--batch_size`) MUST NOT be silently stripped.
        let unknown = cmd(&[
            "--cache",
            "--dir",
            "/cache",
            "--plugin",
            "dbNSFP,db.gz",
            "-j",
            "4",
        ]);
        assert_ne!(
            fingerprint_vep_args(&base.arguments),
            fingerprint_vep_args(&unknown.arguments)
        );
    }

    #[test]
    fn vep_matches_requires_current_parser_version() {
        let vep = cmd(&["--cache", "--fork", "4"]);
        let legacy_origin = json!({
            "vep": { "program": "/opt/secret-user-path/vep", "arguments": ["--cache"] }
        });
        assert!(!vep_matches(&legacy_origin, &vep));

        let old_v1 = json!({
            "vep": {
                "program": "/opt/secret-user-path/vep",
                "arguments": ["--cache"],
                "parser_version": 1
            }
        });
        assert!(!vep_matches(&old_v1, &vep));

        let current = json!({ "vep": vep.describe() });
        assert!(vep_matches(&current, &cmd(&["--cache", "--fork", "16"])));
    }

    #[test]
    fn vep_seen_is_local_only_redacted_and_prunes_orphans_and_corrupt_files() {
        let meta_root = tempfile::tempdir().unwrap();
        let ann_dir = meta_root.path().join("annotations");
        let u1 = make_uid(100);
        let u2 = make_uid(200);
        let vep = cmd(&["--cache", "--dir", "/home/alice/private_vep", "--fork", "4"]);
        let vep_same_fp = cmd(&["--cache", "--dir", "/home/alice/private_vep", "--fork", "8"]);
        let vep_diff_fp = cmd(&["--cache", "--dir", "/home/alice/private_vep", "-t", "NCBI"]);

        let set: BTreeSet<AlleleUid> = [u1, u2].into_iter().collect();
        stage_pending_vep_seen(&ann_dir, "default", &vep, set.clone());
        let pending = take_pending_vep_seen(&ann_dir, "default").unwrap();
        commit_pending_vep_seen(&ann_dir, "default", pending, &[]);

        // Sidecar is hidden inside `annotations/.vep_cache/` and never included in `shared_files`.
        let shared = crate::shared_files::shared_files(meta_root.path()).unwrap();
        assert_eq!(shared, BTreeMap::new());

        // Raw program path and arguments never appear in the sidecar bytes.
        let path = seen_path(&ann_dir, "default").unwrap();
        let raw = fs::read(&path).unwrap();
        assert!(!raw.windows(6).any(|w| w == b"secret"));
        assert!(!raw.windows(5).any(|w| w == b"alice"));

        assert_eq!(load_vep_seen(&ann_dir, "default", &vep_same_fp), set);
        assert_eq!(
            load_vep_seen(&ann_dir, "default", &vep_diff_fp),
            BTreeSet::new()
        );

        // Orphaned sidecar (no `.wann`) is pruned by `prune_all_vep_seen`.
        let gone: BTreeSet<AlleleUid> = [u1].into_iter().collect();
        prune_all_vep_seen(&ann_dir, &gone).unwrap();
        assert_eq!(
            load_vep_seen(&ann_dir, "default", &vep_same_fp),
            [u2].into_iter().collect()
        );

        // Corrupt sidecar is deleted during erasure so erased alleles cannot survive.
        let corrupt = seen_path(&ann_dir, "corrupt_layer").unwrap();
        fs::write(&corrupt, b"WVEP\x01\x00\x00\x00badcrc").unwrap();
        assert_eq!(
            load_vep_seen(&ann_dir, "corrupt_layer", &vep),
            BTreeSet::new()
        );
        prune_all_vep_seen(&ann_dir, &gone).unwrap();
        assert!(!corrupt.exists());

        // Stray dotfile sidecar is also pruned cleanly without failing erasure.
        let stray = cache_dir(&ann_dir).join("._stray.vep_seen");
        fs::write(&stray, b"corrupt").unwrap();
        prune_all_vep_seen(&ann_dir, &gone).unwrap();
        assert!(!stray.exists());

        remove_vep_seen(&ann_dir, "default");
        assert!(!path.exists());
    }

    #[test]
    fn shared_store_never_writes_and_clears_vep_cache() {
        let meta_root = tempfile::tempdir().unwrap();
        let ann_dir = meta_root.path().join("annotations");
        let u1 = make_uid(100);
        let vep = cmd(&["--cache"]);
        let set: BTreeSet<AlleleUid> = [u1].into_iter().collect();

        // Pre-populate `.vep_cache/` before marking the store as shared.
        stage_pending_vep_seen(&ann_dir, "default", &vep, set.clone());
        let pending = take_pending_vep_seen(&ann_dir, "default").unwrap();
        commit_pending_vep_seen(&ann_dir, "default", pending, &[]);
        assert!(cache_dir(&ann_dir).exists());

        // Mark as shared store (`<meta_root>/.shared.json`).
        fs::write(meta_root.path().join(".shared.json"), b"{}").unwrap();

        // Committing on a shared store clears any pre-existing `.vep_cache/` and writes nothing.
        stage_pending_vep_seen(&ann_dir, "default", &vep, set.clone());
        let pending = take_pending_vep_seen(&ann_dir, "default").unwrap();
        commit_pending_vep_seen(&ann_dir, "default", pending, &[]);
        assert!(!cache_dir(&ann_dir).exists());

        // `load_vep_seen` returns empty and clears pre-existing `.vep_cache/`.
        fs::create_dir_all(cache_dir(&ann_dir)).unwrap();
        fs::write(cache_dir(&ann_dir).join("default.vep_seen"), b"x").unwrap();
        assert_eq!(load_vep_seen(&ann_dir, "default", &vep), BTreeSet::new());
        assert!(!cache_dir(&ann_dir).exists());

        // `prune_all_vep_seen` also clears pre-existing `.vep_cache/`.
        fs::create_dir_all(cache_dir(&ann_dir)).unwrap();
        fs::write(cache_dir(&ann_dir).join("default.vep_seen"), b"x").unwrap();
        prune_all_vep_seen(&ann_dir, &set).unwrap();
        assert!(!cache_dir(&ann_dir).exists());
    }
}
