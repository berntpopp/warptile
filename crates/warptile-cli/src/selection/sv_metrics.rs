//! Compact Zstd-compressed sidecar (`warptile_meta/sv_format.wsv`) storing per-carrier SV
//! `FORMAT` quality metrics (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`) with zero bytes written on SNV
//! stores, AEAD envelope encryption on encrypted stores, subject erasure scrubbing, and full
//! backwards compatibility with v0.5/v0.6 stores (`#87.3`).

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CoordSystemDigest, CoreError, EnvelopeCryptor, GlobalSubjectId,
};
use warptile_io::{SvCallMetric, SvFormatMetrics};

use crate::cmd_tr::atomic_write_private_bytes;
use crate::store_lock::{atomic_write_bytes, sync_dir};
use crate::store_meta::StoreMeta;

pub(crate) const SV_FORMAT_FILE: &str = "sv_format.wsv";
const MAGIC_PLAIN: &[u8; 5] = b"WTSV\x01";
const MAGIC_ENC: &[u8; 5] = b"WTSV\x02";
const AAD: &[u8] = b"warptile:sv_format:v1";
/// Dedicated reserved subject slot for sidecar envelope encryption (never a real person).
const SV_METRICS_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX - 2);
const ZSTD_LEVEL: i32 = 3;

const BIT_CN: u8 = 1 << 0;
const BIT_QS: u8 = 1 << 1;
const BIT_NP: u8 = 1 << 2;
const BIT_PE: u8 = 1 << 3;
const BIT_SR: u8 = 1 << 4;

fn sidecar_path(meta: &StoreMeta) -> PathBuf {
    let root = meta
        .annotations_dir()
        .parent()
        .map_or_else(|| meta.annotations_dir(), Path::to_path_buf);
    root.join(SV_FORMAT_FILE)
}

/// Persists carrier-level SV `FORMAT` metrics into `warptile_meta/sv_format.wsv`, merging with any
/// existing entries (latest-wins per `(allele_uid, subject)`). Does nothing when `entries` is empty
/// so SNV-only stores incur zero bytes of overhead.
///
/// # Errors
/// Returns [`CoreError::Storage`], [`CoreError::Codec`], or encryption errors.
pub(crate) fn persist_sv_metrics(
    meta: &StoreMeta,
    entries: Vec<SvCallMetric>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    if entries.is_empty() {
        return Ok(());
    }
    let path = sidecar_path(meta);
    let mut merged: BTreeMap<(AlleleUid, u64), SvFormatMetrics> = BTreeMap::new();
    if path.exists() {
        for (uid, subject, metrics) in decode_file(&path, cryptor)? {
            merged.insert((uid, subject), metrics);
        }
    }
    for entry in entries {
        if entry.metrics.any_present() {
            merged.insert((entry.allele_uid, entry.subject.0), entry.metrics);
        }
    }
    write_map(&path, &merged, cryptor)
}

/// Replaces all stored SV `FORMAT` metrics for `subject` with `entries` (removing stale entries
/// from the replaced callset).
///
/// # Errors
/// Returns [`CoreError::Storage`], [`CoreError::Codec`], or encryption errors.
pub(crate) fn replace_subject_sv_metrics(
    meta: &StoreMeta,
    subject: GlobalSubjectId,
    entries: Vec<SvCallMetric>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    let path = sidecar_path(meta);
    if entries.is_empty() && !path.exists() {
        return Ok(());
    }
    let mut merged: BTreeMap<(AlleleUid, u64), SvFormatMetrics> = BTreeMap::new();
    if path.exists() {
        for (uid, subj, metrics) in decode_file(&path, cryptor)? {
            if subj != subject.0 {
                merged.insert((uid, subj), metrics);
            }
        }
    }
    for entry in entries {
        if entry.metrics.any_present() {
            merged.insert((entry.allele_uid, entry.subject.0), entry.metrics);
        }
    }
    write_map(&path, &merged, cryptor)
}

/// Removes all SV `FORMAT` entries for subjects not accepted by `keep`, deleting `sv_format.wsv`
/// if no entries remain.
///
/// # Errors
/// Returns [`CoreError::Storage`], [`CoreError::Codec`], or decryption/encryption errors.
pub(crate) fn erase_sv_metrics(
    meta: &StoreMeta,
    keep: &dyn Fn(GlobalSubjectId) -> bool,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    let path = sidecar_path(meta);
    if !path.exists() {
        return Ok(());
    }
    let decoded = decode_file(&path, cryptor)?;
    let before = decoded.len();
    let mut retained: BTreeMap<(AlleleUid, u64), SvFormatMetrics> = BTreeMap::new();
    for (uid, subj, metrics) in decoded {
        if keep(GlobalSubjectId(subj)) {
            retained.insert((uid, subj), metrics);
        }
    }
    if retained.len() == before {
        return Ok(());
    }
    write_map(&path, &retained, cryptor)
}

/// In-memory lookup of carrier SV `FORMAT` metrics keyed by [`AlleleUid`].
#[derive(Debug, Default)]
pub(crate) struct SvMetricStore {
    by_allele: AlleleUidHashMap<Vec<SvFormatMetrics>>,
}

impl SvMetricStore {
    /// Loads `warptile_meta/sv_format.wsv` if present, or returns an empty store for older/SNV-only
    /// stores.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`], [`CoreError::Codec`], or decryption errors.
    pub(crate) fn load(
        meta: &StoreMeta,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Self, CoreError> {
        let path = sidecar_path(meta);
        if !path.exists() {
            return Ok(Self::default());
        }
        let entries = decode_file(&path, cryptor)?;
        let mut by_allele: AlleleUidHashMap<Vec<SvFormatMetrics>> = AlleleUidHashMap::default();
        for (uid, _, metrics) in entries {
            by_allele.entry(uid).or_default().push(metrics);
        }
        Ok(Self { by_allele })
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.by_allele.is_empty()
    }

    pub(crate) fn get(&self, uid: &AlleleUid) -> &[SvFormatMetrics] {
        self.by_allele.get(uid).map_or(&[], Vec::as_slice)
    }
}

fn write_map(
    path: &Path,
    entries: &BTreeMap<(AlleleUid, u64), SvFormatMetrics>,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    if entries.is_empty() {
        if path.exists() {
            fs::remove_file(path)
                .map_err(|e| CoreError::Storage(format!("remove {}: {e}", path.display())))?;
            if let Some(dir) = path.parent() {
                sync_dir(dir)?;
            }
        }
        return Ok(());
    }
    let payload = encode_entries(entries)?;
    let compressed = zstd::bulk::compress(&payload, ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("compress {SV_FORMAT_FILE}: {e}")))?;
    if let Some(c) = cryptor {
        let sealed = c.encrypt_with_aad(SV_METRICS_SUBJECT, &compressed, AAD)?;
        let mut out = Vec::with_capacity(MAGIC_ENC.len().saturating_add(sealed.len()));
        out.extend_from_slice(MAGIC_ENC);
        out.extend_from_slice(&sealed);
        atomic_write_private_bytes(path, &out)
    } else {
        let mut out = Vec::with_capacity(MAGIC_PLAIN.len().saturating_add(compressed.len()));
        out.extend_from_slice(MAGIC_PLAIN);
        out.extend_from_slice(&compressed);
        atomic_write_bytes(path, &out)
    }
}

fn encode_entries(
    entries: &BTreeMap<(AlleleUid, u64), SvFormatMetrics>,
) -> Result<Vec<u8>, CoreError> {
    let count = u32::try_from(entries.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "sv_format entry count (u32)",
    })?;
    let mut w = WireWriter::with_capacity(entries.len().saturating_mul(84).saturating_add(4));
    w.write_u32(count);
    for (&(uid, subject), &m) in entries {
        w.write_raw(&uid.coord_system.0);
        w.write_raw(&uid.anchor_sort_key);
        w.write_raw(&uid.vrs_digest);
        w.write_u64(subject);
        let mask = (u8::from(m.cn.is_some()) * BIT_CN)
            | (u8::from(m.qs.is_some()) * BIT_QS)
            | (u8::from(m.np.is_some()) * BIT_NP)
            | (u8::from(m.pe.is_some()) * BIT_PE)
            | (u8::from(m.sr.is_some()) * BIT_SR);
        w.write_u8(mask);
        if let Some(v) = m.cn {
            w.write_u32(v.to_bits());
        }
        if let Some(v) = m.qs {
            w.write_u32(v.to_bits());
        }
        if let Some(v) = m.np {
            w.write_u32(v);
        }
        if let Some(v) = m.pe {
            w.write_u32(v);
        }
        if let Some(v) = m.sr {
            w.write_u32(v);
        }
    }
    Ok(w.into_bytes())
}

fn decode_file(
    path: &Path,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<(AlleleUid, u64, SvFormatMetrics)>, CoreError> {
    let raw =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let compressed = if let Some(body) = raw.strip_prefix(MAGIC_PLAIN) {
        std::borrow::Cow::Borrowed(body)
    } else if let Some(body) = raw.strip_prefix(MAGIC_ENC) {
        let c = cryptor.ok_or_else(|| {
            CoreError::DecryptionFailed(format!(
                "{}: encrypted sv_format sidecar requires store keyring",
                path.display()
            ))
        })?;
        std::borrow::Cow::Owned(c.decrypt_with_aad(SV_METRICS_SUBJECT, body, AAD)?)
    } else {
        return Err(CoreError::Codec(format!(
            "{}: invalid magic",
            path.display()
        )));
    };
    let plain = zstd::stream::decode_all(compressed.as_ref())
        .map_err(|e| CoreError::Codec(format!("decompress {}: {e}", path.display())))?;
    let mut c = WireCursor::new(&plain);
    let count = usize::try_from(c.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "sv_format entry count",
    })?;
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let coord_system = CoordSystemDigest(c.read_array::<24>()?);
        let anchor_sort_key = c.read_array::<16>()?;
        let vrs_digest = c.read_array::<24>()?;
        let uid = AlleleUid {
            coord_system,
            anchor_sort_key,
            vrs_digest,
        };
        let subject = c.read_u64()?;
        let mask = c.read_u8()?;
        let cn = (mask & BIT_CN != 0).then(|| c.read_f32()).transpose()?;
        let qs = (mask & BIT_QS != 0).then(|| c.read_f32()).transpose()?;
        let np = (mask & BIT_NP != 0).then(|| c.read_u32()).transpose()?;
        let pe = (mask & BIT_PE != 0).then(|| c.read_u32()).transpose()?;
        let sr = (mask & BIT_SR != 0).then(|| c.read_u32()).transpose()?;
        out.push((uid, subject, SvFormatMetrics { cn, qs, np, pe, sr }));
    }
    Ok(out)
}
