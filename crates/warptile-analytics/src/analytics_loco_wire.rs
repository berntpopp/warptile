//! Streamed fixed-width binary `WLOC v1` persistence (`docs/spec/wloc-v1.md`) and SHA-256
//! context binding for [`crate::analytics_loco::LocoPrediction`] (`#25`/`H2`/`H3`/`H4`/`M9`).

use std::fs::{self, File, OpenOptions};
use std::io::{BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};

use sha2::{Digest as _, Sha256};
use warptile_catalog::engine::WarptileEngine;
use warptile_core::{ContigId, CoreError, GlobalSubjectId, ModalitySlot};

use super::{LocoOptions, LocoPrediction};
use crate::analytics_covariates::GwasCovariates;

/// Magic bytes for persisted REGENIE Step-1 LOCO predictions (`--save-loco` / `--load-loco`).
const MAGIC_LOCO_V1: [u8; 8] = *b"WLOC\x01\x00\x00\x00";
/// Format version recorded in the WLOC v1 header.
const WLOC_VERSION_1: u32 = 1;
/// Header length in bytes: `magic(8)` + `version(4)` + `flags(4)` + `raw_len(8)` + `context_digest(32)` + `crc32(4)`.
const WLOC_HEADER_LEN: usize = 60;
/// Hard cap on uncompressed WLOC payload size (`512 MiB`) to prevent OOM on corrupt headers (`H3`).
const MAX_WLOC_RAW_BYTES: u64 = 512 * 1024 * 1024;
/// Monotonic counter for unique sibling temp file names during atomic WLOC writes (`M9`).
static WLOC_TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Computes a deterministic SHA-256 context digest binding phenotype values, covariate values,
/// `LocoOptions`, modality, depth filter presence, and store snapshot state (`H2`).
#[must_use]
#[allow(clippy::too_many_arguments)]
pub(super) fn compute_loco_context_digest(
    engine: &WarptileEngine,
    trait_names: &[String],
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    options: &LocoOptions,
    modality: Option<ModalitySlot>,
    has_depth_filter: bool,
    extra_tag: &[u8],
) -> [u8; 32] {
    let mut h = Sha256::new();
    h.update(b"warptile-wloc-v1-context");

    let snap = engine.current_snapshot();
    h.update(snap.seq.0.to_le_bytes());
    h.update(snap.last_lsn.to_le_bytes());
    h.update((snap.shredded_subjects.len() as u64).to_le_bytes());
    for s in &snap.shredded_subjects {
        h.update(s.0.to_le_bytes());
    }
    let policy = engine.effective_query_policy();
    h.update([policy.min_ref_band as u8]);
    h.update([engine.storage_profile() as u8]);

    h.update((options.max_sites as u64).to_le_bytes());
    h.update(options.min_maf.to_bits().to_le_bytes());
    h.update(options.min_call_rate.to_bits().to_le_bytes());
    h.update([modality.map_or(u8::MAX, ModalitySlot::as_u8)]);
    h.update([u8::from(has_depth_filter)]);
    h.update((extra_tag.len() as u64).to_le_bytes());
    h.update(extra_tag);

    hash_named_columns(&mut h, trait_names, phenotypes);
    let (cov_names, cov_cols) = covariates.map_or((&[][..], &[][..]), |c| {
        (c.names.as_slice(), c.columns.as_slice())
    });
    hash_named_columns(&mut h, cov_names, cov_cols);
    h.finalize().into()
}

fn hash_named_columns(h: &mut Sha256, names: &[String], cols: &[Vec<Option<f64>>]) {
    h.update((names.len() as u64).to_le_bytes());
    for (name, col) in names.iter().zip(cols) {
        h.update((name.len() as u64).to_le_bytes());
        h.update(name.as_bytes());
        h.update((col.len() as u64).to_le_bytes());
        for v in col {
            if let Some(x) = v {
                h.update([1_u8]);
                h.update(x.to_bits().to_le_bytes());
            } else {
                h.update([0_u8]);
            }
        }
    }
}

struct CountingWriter<W> {
    inner: W,
    bytes: u64,
}

impl<W: Write> Write for CountingWriter<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let n = self.inner.write(buf)?;
        self.bytes = self.bytes.saturating_add(n as u64);
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

struct CrcWriter<W> {
    inner: W,
    hasher: crc32fast::Hasher,
}

impl<W: Write> Write for CrcWriter<W> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let n = self.inner.write(buf)?;
        if let Some(written) = buf.get(..n) {
            self.hasher.update(written);
        }
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

fn create_private_tmp(path: &Path) -> Result<(File, std::path::PathBuf), CoreError> {
    let parent = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."));
    fs::create_dir_all(parent)
        .map_err(|e| CoreError::Storage(format!("create LOCO parent {}: {e}", parent.display())))?;
    let seq = WLOC_TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let tmp_path = parent.join(format!(".wloc.{pid}.{seq}.tmp"));
    let mut opts = OpenOptions::new();
    opts.create_new(true).write(true).read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt as _;
        opts.mode(0o600);
    }
    let file = opts.open(&tmp_path).map_err(|e| {
        CoreError::Storage(format!("create temp LOCO file {}: {e}", tmp_path.display()))
    })?;
    Ok((file, tmp_path))
}

fn write_exact(w: &mut impl Write, bytes: &[u8]) -> Result<(), CoreError> {
    w.write_all(bytes)
        .map_err(|e| CoreError::Storage(format!("write WLOC payload: {e}")))
}

fn read_exact_arr<const N: usize>(r: &mut impl Read) -> Result<[u8; N], CoreError> {
    let mut buf = [0_u8; N];
    r.read_exact(&mut buf)
        .map_err(|e| CoreError::Codec(format!("truncated WLOC payload: {e}")))?;
    Ok(buf)
}

#[allow(clippy::too_many_lines)]
pub(super) fn save_wloc_v1(
    pred: &LocoPrediction,
    path: &Path,
    trait_names: &[String],
    subjects: &[GlobalSubjectId],
    context_digest: [u8; 32],
) -> Result<(), CoreError> {
    let n_traits = u32::try_from(trait_names.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "WLOC traits",
    })?;
    let n_contigs = u32::try_from(pred.contigs.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "WLOC contigs",
    })?;
    let n_subjects = u32::try_from(subjects.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "WLOC subjects",
    })?;
    if pred.explained.len() != trait_names.len() || pred.parts.len() != trait_names.len() {
        return Err(CoreError::Codec(
            "WLOC save: trait dimension mismatch".to_owned(),
        ));
    }
    for trait_parts in &pred.parts {
        if trait_parts.len() != pred.contigs.len()
            || trait_parts.iter().any(|c| c.len() != subjects.len())
        {
            return Err(CoreError::Codec(
                "WLOC save: contig/subject tensor shape mismatch".to_owned(),
            ));
        }
    }

    let (mut file, tmp_path) = create_private_tmp(path)?;
    let write_res = (|| -> Result<(), CoreError> {
        write_exact(&mut file, &[0_u8; WLOC_HEADER_LEN])?;

        let (raw_len, body_hasher) = {
            let body_crc = CrcWriter {
                inner: BufWriter::new(&mut file),
                hasher: crc32fast::Hasher::new(),
            };
            let zstd_enc = zstd::stream::Encoder::new(body_crc, 3)
                .map_err(|e| CoreError::Codec(format!("init WLOC zstd encoder: {e}")))?;
            let mut cw = CountingWriter {
                inner: zstd_enc,
                bytes: 0,
            };

            write_exact(&mut cw, &(pred.sites as u64).to_le_bytes())?;
            if let Some(u) = pred.usable_sites {
                write_exact(&mut cw, &[1_u8])?;
                write_exact(&mut cw, &(u as u64).to_le_bytes())?;
            } else {
                write_exact(&mut cw, &[0_u8])?;
                write_exact(&mut cw, &0_u64.to_le_bytes())?;
            }
            write_exact(&mut cw, &(pred.total_usable_sites as u64).to_le_bytes())?;
            write_exact(&mut cw, &(pred.block_size as u64).to_le_bytes())?;
            write_exact(&mut cw, &n_traits.to_le_bytes())?;
            write_exact(&mut cw, &n_contigs.to_le_bytes())?;
            write_exact(&mut cw, &n_subjects.to_le_bytes())?;
            for (name, &exp) in trait_names.iter().zip(&pred.explained) {
                let nlen = u32::try_from(name.len()).map_err(|_| CoreError::IntegerOverflow {
                    context: "WLOC trait name",
                })?;
                write_exact(&mut cw, &nlen.to_le_bytes())?;
                write_exact(&mut cw, name.as_bytes())?;
                write_exact(&mut cw, &exp.to_bits().to_le_bytes())?;
            }
            for c in &pred.contigs {
                write_exact(&mut cw, &c.0.to_le_bytes())?;
            }
            for s in subjects {
                write_exact(&mut cw, &s.0.to_le_bytes())?;
            }
            for t in &pred.parts {
                for c in t {
                    for &val in c {
                        write_exact(&mut cw, &val.to_bits().to_le_bytes())?;
                    }
                }
            }
            let raw_len = cw.bytes;
            let mut body_crc = cw
                .inner
                .finish()
                .map_err(|e| CoreError::Codec(format!("finish WLOC zstd frame: {e}")))?;
            body_crc
                .flush()
                .map_err(|e| CoreError::Storage(format!("flush WLOC payload: {e}")))?;
            let _ = body_crc
                .inner
                .into_inner()
                .map_err(|e| CoreError::Storage(format!("flush WLOC buf: {e}")))?;
            (raw_len, body_crc.hasher)
        };

        let mut header_prefix = [0_u8; 56];
        header_prefix[..8].copy_from_slice(&MAGIC_LOCO_V1);
        header_prefix[8..12].copy_from_slice(&WLOC_VERSION_1.to_le_bytes());
        header_prefix[12..16].copy_from_slice(&0_u32.to_le_bytes());
        header_prefix[16..24].copy_from_slice(&raw_len.to_le_bytes());
        header_prefix[24..56].copy_from_slice(&context_digest);
        let mut full_crc = crc32fast::Hasher::new();
        full_crc.update(&header_prefix);
        full_crc.combine(&body_hasher);
        let crc_val = full_crc.finalize();

        file.seek(SeekFrom::Start(0))
            .map_err(|e| CoreError::Storage(format!("seek WLOC header: {e}")))?;
        write_exact(&mut file, &header_prefix)?;
        write_exact(&mut file, &crc_val.to_le_bytes())?;
        file.sync_all()
            .map_err(|e| CoreError::Storage(format!("sync WLOC temp file: {e}")))?;
        Ok(())
    })();
    drop(file);
    if let Err(err) = write_res {
        let _ = fs::remove_file(&tmp_path);
        return Err(err);
    }
    fs::rename(&tmp_path, path).map_err(|e| {
        let _ = fs::remove_file(&tmp_path);
        CoreError::Storage(format!("commit WLOC file {}: {e}", path.display()))
    })
}

#[allow(clippy::too_many_lines)]
pub(super) fn load_wloc_v1(
    path: &Path,
    expected_traits: &[String],
    expected_subjects: &[GlobalSubjectId],
    expected_context_digest: [u8; 32],
) -> Result<LocoPrediction, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open LOCO file {}: {e}", path.display())))?;
    let mut header = [0_u8; WLOC_HEADER_LEN];
    file.read_exact(&mut header).map_err(|_| {
        CoreError::Codec(format!(
            "{}: invalid LOCO file magic or truncated header",
            path.display()
        ))
    })?;
    if header.get(..8) != Some(MAGIC_LOCO_V1.as_slice()) {
        return Err(CoreError::Codec(format!(
            "{}: invalid LOCO file magic",
            path.display()
        )));
    }
    let version = u32::from_le_bytes(
        header
            .get(8..12)
            .and_then(|s| s.try_into().ok())
            .unwrap_or([0; 4]),
    );
    let flags = u32::from_le_bytes(
        header
            .get(12..16)
            .and_then(|s| s.try_into().ok())
            .unwrap_or([0; 4]),
    );
    if version != WLOC_VERSION_1 || flags != 0 {
        return Err(CoreError::Codec(format!(
            "{}: unsupported WLOC version {version} or flags {flags}",
            path.display()
        )));
    }
    let raw_len = u64::from_le_bytes(
        header
            .get(16..24)
            .and_then(|s| s.try_into().ok())
            .unwrap_or([0; 8]),
    );
    if raw_len > MAX_WLOC_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "{}: WLOC raw_len ({raw_len} bytes) exceeds limit ({MAX_WLOC_RAW_BYTES} bytes)",
            path.display()
        )));
    }
    let mut stored_digest = [0_u8; 32];
    if let Some(d) = header.get(24..56) {
        stored_digest.copy_from_slice(d);
    }
    let stored_crc = u32::from_le_bytes(
        header
            .get(56..60)
            .and_then(|s| s.try_into().ok())
            .unwrap_or([0; 4]),
    );

    let mut hasher = crc32fast::Hasher::new();
    if let Some(prefix) = header.get(..56) {
        hasher.update(prefix);
    }
    let mut buf = [0_u8; 16_384];
    loop {
        let n = file
            .read(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read LOCO file {}: {e}", path.display())))?;
        if n == 0 {
            break;
        }
        if let Some(chunk) = buf.get(..n) {
            hasher.update(chunk);
        }
    }
    if hasher.finalize() != stored_crc {
        return Err(CoreError::Codec(format!(
            "{}: LOCO file CRC32 checksum mismatch",
            path.display()
        )));
    }
    if stored_digest != expected_context_digest {
        return Err(CoreError::Codec(format!(
            "{}: LOCO file context digest mismatch (phenotypes, covariates, options, \
             modality, depth filter, or store snapshot changed since --save-loco)",
            path.display()
        )));
    }

    file.seek(SeekFrom::Start(WLOC_HEADER_LEN as u64))
        .map_err(|e| CoreError::Storage(format!("seek WLOC body: {e}")))?;
    let dec = zstd::stream::Decoder::new(BufReader::new(file))
        .map_err(|e| CoreError::Codec(format!("open WLOC zstd decoder: {e}")))?;
    let mut bounded = dec.take(raw_len.saturating_add(1));

    let sites_u64 = u64::from_le_bytes(read_exact_arr::<8>(&mut bounded)?);
    let has_usable = read_exact_arr::<1>(&mut bounded)?[0];
    let usable_u64 = u64::from_le_bytes(read_exact_arr::<8>(&mut bounded)?);
    let total_usable_u64 = u64::from_le_bytes(read_exact_arr::<8>(&mut bounded)?);
    let block_size_u64 = u64::from_le_bytes(read_exact_arr::<8>(&mut bounded)?);
    let n_traits = usize::try_from(u32::from_le_bytes(read_exact_arr::<4>(&mut bounded)?))
        .map_err(|_| CoreError::IntegerOverflow {
            context: "WLOC traits",
        })?;
    let n_contigs = usize::try_from(u32::from_le_bytes(read_exact_arr::<4>(&mut bounded)?))
        .map_err(|_| CoreError::IntegerOverflow {
            context: "WLOC contigs",
        })?;
    let n_subjects = usize::try_from(u32::from_le_bytes(read_exact_arr::<4>(&mut bounded)?))
        .map_err(|_| CoreError::IntegerOverflow {
            context: "WLOC subjects",
        })?;

    if n_traits != expected_traits.len() {
        return Err(CoreError::Codec(format!(
            "LOCO file trait count ({n_traits}) does not match requested traits ({})",
            expected_traits.len()
        )));
    }
    if n_subjects != expected_subjects.len() {
        return Err(CoreError::Codec(format!(
            "LOCO file subject count ({n_subjects}) does not match live subjects ({})",
            expected_subjects.len()
        )));
    }
    let expected_part_bytes = (n_traits as u64)
        .checked_mul(n_contigs as u64)
        .and_then(|v| v.checked_mul(n_subjects as u64))
        .and_then(|v| v.checked_mul(4))
        .ok_or(CoreError::IntegerOverflow {
            context: "WLOC tensor bytes",
        })?;
    if expected_part_bytes > raw_len {
        return Err(CoreError::Codec(format!(
            "WLOC header dimensions ({n_traits}x{n_contigs}x{n_subjects}) exceed raw_len \
             ({raw_len})"
        )));
    }

    let mut trait_names = Vec::with_capacity(n_traits);
    let mut explained = Vec::with_capacity(n_traits);
    for _ in 0..n_traits {
        let name_len = usize::try_from(u32::from_le_bytes(read_exact_arr::<4>(&mut bounded)?))
            .map_err(|_| CoreError::IntegerOverflow {
                context: "WLOC trait name",
            })?;
        if (name_len as u64) > raw_len {
            return Err(CoreError::Codec(
                "WLOC trait name exceeds raw_len".to_owned(),
            ));
        }
        let mut nb = vec![0_u8; name_len];
        bounded
            .read_exact(&mut nb)
            .map_err(|e| CoreError::Codec(format!("truncated WLOC trait name: {e}")))?;
        let name = String::from_utf8(nb)
            .map_err(|e| CoreError::Codec(format!("invalid UTF-8 in WLOC trait name: {e}")))?;
        let exp = f64::from_bits(u64::from_le_bytes(read_exact_arr::<8>(&mut bounded)?));
        trait_names.push(name);
        explained.push(exp);
    }
    if trait_names != expected_traits {
        return Err(CoreError::Codec(format!(
            "LOCO file traits {trait_names:?} do not match requested traits {expected_traits:?}"
        )));
    }

    let mut contigs = Vec::with_capacity(n_contigs);
    for _ in 0..n_contigs {
        contigs.push(ContigId(u16::from_le_bytes(read_exact_arr::<2>(
            &mut bounded,
        )?)));
    }

    for expected in expected_subjects {
        let sid = u64::from_le_bytes(read_exact_arr::<8>(&mut bounded)?);
        if sid != expected.0 {
            return Err(CoreError::Codec(format!(
                "LOCO file subject ordering mismatch (got {sid}, expected {})",
                expected.0
            )));
        }
    }

    let mut parts = Vec::with_capacity(n_traits);
    for _ in 0..n_traits {
        let mut by_contig = Vec::with_capacity(n_contigs);
        for _ in 0..n_contigs {
            let mut by_subj = Vec::with_capacity(n_subjects);
            for _ in 0..n_subjects {
                let bits = u32::from_le_bytes(read_exact_arr::<4>(&mut bounded)?);
                by_subj.push(f32::from_bits(bits));
            }
            by_contig.push(by_subj);
        }
        parts.push(by_contig);
    }

    let mut extra = [0_u8; 1];
    if bounded.read(&mut extra).unwrap_or(0) != 0 || bounded.limit() != 1 {
        return Err(CoreError::Codec(format!(
            "{}: WLOC payload length mismatch vs header raw_len ({raw_len})",
            path.display()
        )));
    }

    let sites = usize::try_from(sites_u64).map_err(|_| CoreError::IntegerOverflow {
        context: "WLOC sites",
    })?;
    let usable_sites = match has_usable {
        0 => None,
        1 => Some(
            usize::try_from(usable_u64).map_err(|_| CoreError::IntegerOverflow {
                context: "WLOC usable_sites",
            })?,
        ),
        other => {
            return Err(CoreError::Codec(format!(
                "invalid WLOC has_usable_sites tag: {other}"
            )));
        }
    };
    let total_usable_sites =
        usize::try_from(total_usable_u64).map_err(|_| CoreError::IntegerOverflow {
            context: "WLOC total_usable_sites",
        })?;
    let block_size = usize::try_from(block_size_u64).map_err(|_| CoreError::IntegerOverflow {
        context: "WLOC block_size",
    })?;

    Ok(LocoPrediction {
        sites,
        usable_sites,
        total_usable_sites,
        block_size,
        explained,
        contigs,
        parts,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    fn sample_loco() -> LocoPrediction {
        LocoPrediction {
            sites: 42,
            usable_sites: Some(100),
            total_usable_sites: 100,
            block_size: 500,
            explained: vec![0.125, 0.25],
            contigs: [1, 2].map(ContigId).to_vec(),
            parts: vec![
                vec![vec![0.5, f32::NAN, 1.25], vec![-0.5, f32::NAN, 0.75]],
                vec![vec![1.0, 2.0, 3.0], vec![4.0, 5.0, 6.0]],
            ],
        }
    }

    #[test]
    fn wloc_v1_golden_header_roundtrip_and_tamper_rejection() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("step1.wloc");
        let loco = sample_loco();
        let traits = vec!["height".to_owned(), "bmi".to_owned()];
        let subjects = vec![
            GlobalSubjectId(10),
            GlobalSubjectId(20),
            GlobalSubjectId(30),
        ];
        let digest = [0xAB_u8; 32];
        loco.save_to_path(&path, &traits, &subjects, digest)
            .unwrap();

        let bytes = fs::read(&path).unwrap();
        assert_eq!(&bytes[0..8], &MAGIC_LOCO_V1);
        assert_eq!(u32::from_le_bytes(bytes[8..12].try_into().unwrap()), 1);
        assert_eq!(u32::from_le_bytes(bytes[12..16].try_into().unwrap()), 0);
        assert_eq!(&bytes[24..56], &digest);
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let mode = fs::metadata(&path).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode, 0o600);
        }

        let loaded = LocoPrediction::load_from_path(&path, &traits, &subjects, digest).unwrap();
        assert_eq!(loaded.sites, 42);
        assert_eq!(loaded.usable_sites, Some(100));
        assert_eq!(loaded.total_usable_sites, 100);
        assert_eq!(loaded.block_size, 500);
        assert_eq!(loaded.explained, vec![0.125, 0.25]);
        assert_eq!(loaded.without(ContigId(1), 0), loco.without(ContigId(1), 0));
        assert_eq!(loaded.without(ContigId(2), 1), loco.without(ContigId(2), 1));

        assert!(LocoPrediction::load_from_path(&path, &traits, &subjects, [0xCD_u8; 32]).is_err());

        let mut tampered_len = bytes.clone();
        tampered_len[16..24].copy_from_slice(&u64::MAX.to_le_bytes());
        let bad_len_path = dir.path().join("bad_len.wloc");
        fs::write(&bad_len_path, &tampered_len).unwrap();
        assert!(LocoPrediction::load_from_path(&bad_len_path, &traits, &subjects, digest).is_err());

        let mut capped = bytes;
        capped[16..24].copy_from_slice(&(MAX_WLOC_RAW_BYTES + 1).to_le_bytes());
        let mut h = crc32fast::Hasher::new();
        h.update(&capped[..56]);
        h.update(&capped[60..]);
        capped[56..60].copy_from_slice(&h.finalize().to_le_bytes());
        let capped_path = dir.path().join("capped.wloc");
        fs::write(&capped_path, &capped).unwrap();
        assert!(LocoPrediction::load_from_path(&capped_path, &traits, &subjects, digest).is_err());

        assert!(
            LocoPrediction::load_from_path(&path, &["height".to_owned()], &subjects, digest)
                .is_err()
        );
        assert!(LocoPrediction::load_from_path(&path, &traits, &subjects[..2], digest).is_err());
    }
}
