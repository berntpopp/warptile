//! Compact Zstd-compressed sidecar (`warptile_meta/sv_format.wsv`) storing per-carrier SV
//! `FORMAT` quality metrics (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`) with zero bytes written on SNV
//! stores, AEAD envelope encryption on encrypted stores, subject erasure scrubbing, and full
//! backwards compatibility with v0.5/v0.6 stores (`#87.3`). Layout: `docs/spec/sv-format-v2.md`.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{BufReader, Read as _};
use std::path::{Path, PathBuf};

use tokio::runtime::Handle;
use warptile_catalog::{CallsetStatus, CallsetTable, WarptileEngine};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallsetDomain, CallsetId, CoordSystemDigest, CoreError,
    EnvelopeCryptor, GlobalSubjectId,
};
use warptile_io::{SvCallMetric, SvFormatMetrics};

use crate::cmd_tr::atomic_write_private_bytes;
use crate::store_lock::{atomic_write_bytes, sync_dir};
use crate::store_meta::StoreMeta;
use crate::store_prune::is_set_aside;

pub(crate) const SV_FORMAT_FILE: &str = "sv_format.wsv";
/// v0.6.2: entries name the person instead of the callset.
const MAGIC_PLAIN_V1: &[u8; 5] = b"WTSV\x01";
const MAGIC_ENC_V1: &[u8; 5] = b"WTSV\x02";
/// Followed by the `CRC32` of the rest: the list of callsets and the entries.
const MAGIC_PLAIN: &[u8; 5] = b"WTSV\x03";
/// Followed by the list of callsets, which is additional data of the encrypted entries after it.
const MAGIC_ENC: &[u8; 5] = b"WTSV\x04";
const AAD: &[u8] = b"warptile:sv_format:v1";
/// Dedicated reserved subject slot for sidecar envelope encryption (never a real person).
const SV_METRICS_SUBJECT: GlobalSubjectId = GlobalSubjectId(u64::MAX - 2);
const ZSTD_LEVEL: i32 = 3;
/// An entry has at least 73 bytes. If all have the same values, it takes half a byte when compressed,
/// a ratio of about 145, so real files are far below this one.
const MAX_RATIO: u64 = 1_024;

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

type Entries = BTreeMap<(AlleleUid, CallsetId), SvFormatMetrics>;

/// Whether the genotypes of `callset` are stored, so that it is current or can become so.
fn is_stored(callsets: &CallsetTable, callset: CallsetId) -> bool {
    callsets.get(&callset).is_some_and(|c| {
        c.status == CallsetStatus::Active || is_set_aside(c.status, c.location.is_some())
    })
}

/// Adds the SV `FORMAT` metrics of new callsets to `warptile_meta/sv_format.wsv`. Call it before the
/// commit of the callsets: until then no reader shows them, and after a crash the next call drops
/// them, also one without values (`new` is empty), which reads only the list of callsets if there is
/// nothing to drop. `extended` are pairs of a callset and the one that replaces it with the same calls and more.
/// SNV-only stores get no file.
///
/// # Errors
/// Returns [`CoreError::Storage`], [`CoreError::Codec`], or encryption errors.
pub(crate) fn persist_sv_metrics(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    new: Vec<SvCallMetric>,
    extended: &[(CallsetId, CallsetId)],
) -> Result<(), CoreError> {
    let path = sidecar_path(meta);
    if new.is_empty() && !path.exists() {
        return Ok(());
    }
    let cryptor = engine.cryptor().map(std::sync::Arc::as_ref);
    let callsets = &engine.partitions().callsets;
    if new.is_empty()
        && let Some(listed) = listed_callsets(&path)?
        && listed.iter().all(|id| is_stored(callsets, *id))
        && !extended.iter().any(|(old, _)| listed.contains(old))
    {
        return callsets.ensure_read();
    }
    let mut entries = read_entries(&path, callsets, cryptor)?;
    entries.retain(|(_, callset), _| is_stored(callsets, *callset));
    callsets.ensure_read()?;
    let successor: BTreeMap<_, _> = extended.iter().copied().collect();
    let carried: Vec<_> = entries
        .iter()
        .filter_map(|(&(uid, old), &m)| Some(((uid, *successor.get(&old)?), m)))
        .collect();
    entries.extend(carried);
    entries.extend(
        new.into_iter()
            .map(|e| ((e.allele_uid, e.callset), e.metrics)),
    );
    write_map(&path, &entries, cryptor)
}

/// Callsets are numbered from `first` by the place of their sample in a file. Numbers them by the
/// place in `order` instead, for a file with the samples `names`.
pub(crate) fn renumber_sv_metrics(
    metrics: &mut [SvCallMetric],
    first: CallsetId,
    names: &[String],
    order: &[String],
) {
    if metrics.is_empty() || names == order {
        return;
    }
    let number = |place| {
        CallsetId(
            first
                .0
                .saturating_add(u64::try_from(place).unwrap_or(u64::MAX)),
        )
    };
    let place = |name| order.iter().position(|n| n == name);
    let new: BTreeMap<CallsetId, CallsetId> = names
        .iter()
        .enumerate()
        .filter_map(|(old, name)| Some((number(old), number(place(name)?))))
        .collect();
    for metric in metrics {
        metric.callset = new.get(&metric.callset).copied().unwrap_or(metric.callset);
    }
}

/// Removes the SV `FORMAT` metrics of callsets that are no longer stored, and the file if none
/// remain.
///
/// # Errors
/// Returns [`CoreError::Storage`], [`CoreError::Codec`], or decryption/encryption errors.
pub(crate) fn erase_sv_metrics(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<(), CoreError> {
    let path = sidecar_path(meta);
    if !path.exists() {
        return Ok(());
    }
    let callsets = &engine.partitions().callsets;
    let mut entries = read_entries(&path, callsets, cryptor)?;
    entries.retain(|(_, callset), _| is_stored(callsets, *callset));
    callsets.ensure_read()?;
    write_map(&path, &entries, cryptor)
}

/// In-memory lookup of carrier SV `FORMAT` metrics keyed by [`AlleleUid`].
#[derive(Debug, Default)]
pub(crate) struct SvMetricStore {
    by_allele: AlleleUidHashMap<Vec<SvFormatMetrics>>,
}

impl SvMetricStore {
    /// Loads the metrics of the current callsets from `warptile_meta/sv_format.wsv` if present, or
    /// returns an empty store for older/SNV-only stores.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`], [`CoreError::Codec`], or decryption errors.
    pub(crate) fn load(engine: &WarptileEngine, meta: &StoreMeta) -> Result<Self, CoreError> {
        let path = sidecar_path(meta);
        if !path.exists() {
            return Ok(Self::default());
        }
        let cryptor = engine.cryptor().map(std::sync::Arc::as_ref);
        let runtime = Handle::try_current().map_err(|e| CoreError::Storage(e.to_string()))?;
        // This thread belongs to the runtime, so that it must not wait for it.
        let capsules = rayon::scope(|_| runtime.block_on(engine.capsules()))?;
        let callsets = capsules.callsets();
        let mut is_current: BTreeMap<CallsetId, bool> = BTreeMap::new();
        let mut by_allele: AlleleUidHashMap<Vec<SvFormatMetrics>> = AlleleUidHashMap::default();
        for ((uid, callset), metrics) in read_entries(&path, callsets, cryptor)? {
            let status = || callsets.get(&callset).map(|c| c.status);
            if *is_current
                .entry(callset)
                .or_insert_with(|| status() == Some(CallsetStatus::Active))
            {
                by_allele.entry(uid).or_default().push(metrics);
            }
        }
        callsets.ensure_read()?;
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
    entries: &Entries,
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
    let listed: BTreeSet<_> = entries.keys().map(|(_, callset)| *callset).collect();
    let count = u32::try_from(listed.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "sv_format callset count (u32)",
    })?;
    let mut body = WireWriter::new();
    body.write_u32(count);
    for callset in listed {
        body.write_u64(callset.0);
    }
    if let Some(c) = cryptor {
        let aad = [AAD, body.as_slice()].concat();
        let sealed = c.encrypt_with_aad(SV_METRICS_SUBJECT, &compressed, &aad)?;
        let out = [MAGIC_ENC.as_slice(), body.as_slice(), &sealed].concat();
        atomic_write_private_bytes(path, &out)
    } else {
        body.write_raw(&compressed);
        let crc = body.crc32().to_le_bytes();
        atomic_write_bytes(
            path,
            &[MAGIC_PLAIN.as_slice(), &crc, body.as_slice()].concat(),
        )
    }
}

/// The callsets with entries, without reading these, or `None` for a file of v0.6.2. Damage shows when
/// the entries are read.
fn listed_callsets(path: &Path) -> Result<Option<Vec<CallsetId>>, CoreError> {
    let failed = |e| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut file = BufReader::new(fs::File::open(path).map_err(failed)?);
    let mut magic = [0; 5];
    file.read_exact(&mut magic).map_err(failed)?;
    let mut word = [0; 4];
    if magic == *MAGIC_PLAIN {
        file.read_exact(&mut word).map_err(failed)?;
    } else if magic != *MAGIC_ENC {
        return Ok(None);
    }
    file.read_exact(&mut word).map_err(failed)?;
    let mut ids = Vec::new();
    for _ in 0..u32::from_le_bytes(word) {
        let mut id = [0; 8];
        file.read_exact(&mut id).map_err(failed)?;
        ids.push(CallsetId(u64::from_le_bytes(id)));
    }
    Ok(Some(ids))
}

/// Splits the list of callsets, with its length, from what follows.
fn split_list(body: &[u8]) -> Result<(&[u8], &[u8]), CoreError> {
    let count = WireCursor::new(body).read_u32()?;
    let size =
        usize::try_from(u64::from(count).saturating_mul(8).saturating_add(4)).unwrap_or(usize::MAX);
    body.split_at_checked(size).ok_or_else(|| {
        CoreError::Codec(format!("{SV_FORMAT_FILE}: the list of callsets is cut off"))
    })
}

fn encode_entries(entries: &Entries) -> Result<Vec<u8>, CoreError> {
    let count = u32::try_from(entries.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "sv_format entry count (u32)",
    })?;
    let mut w = WireWriter::with_capacity(entries.len().saturating_mul(84).saturating_add(4));
    w.write_u32(count);
    for (&(uid, callset), &m) in entries {
        w.write_raw(&uid.coord_system.0);
        w.write_raw(&uid.anchor_sort_key);
        w.write_raw(&uid.vrs_digest);
        w.write_u64(callset.0);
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

/// The entries of the file, none if there is no file.
fn read_entries(
    path: &Path,
    callsets: &CallsetTable,
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Entries, CoreError> {
    if !path.exists() {
        return Ok(Entries::new());
    }
    let raw =
        fs::read(path).map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let by_person = raw.starts_with(MAGIC_PLAIN_V1) || raw.starts_with(MAGIC_ENC_V1);
    let compressed = if let Some(body) = raw.strip_prefix(MAGIC_PLAIN) {
        let mut c = WireCursor::new(body);
        let crc = c.read_u32()?;
        let body = c.read_slice(c.remaining())?;
        verify_crc32(body, crc)?;
        Cow::Borrowed(split_list(body)?.1)
    } else if let Some(body) = raw.strip_prefix(MAGIC_PLAIN_V1) {
        Cow::Borrowed(body)
    } else if raw.starts_with(MAGIC_ENC) || raw.starts_with(MAGIC_ENC_V1) {
        let (_, body) = raw.split_at_checked(MAGIC_ENC.len()).unwrap_or_default();
        let (list, body) = if by_person {
            (&[][..], body)
        } else {
            split_list(body)?
        };
        let c = cryptor.ok_or_else(|| {
            CoreError::DecryptionFailed(format!(
                "{}: encrypted sv_format sidecar requires store keyring",
                path.display()
            ))
        })?;
        Cow::Owned(c.decrypt_with_aad(SV_METRICS_SUBJECT, body, &[AAD, list].concat())?)
    } else {
        return Err(CoreError::Codec(format!(
            "{}: invalid magic",
            path.display()
        )));
    };
    let failed = |e| CoreError::Codec(format!("decompress {}: {e}", path.display()));
    let size = u64::try_from(compressed.len()).unwrap_or(u64::MAX);
    let mut plain = Vec::new();
    zstd::stream::read::Decoder::new(compressed.as_ref())
        .map_err(failed)?
        .take(size.saturating_mul(MAX_RATIO))
        .read_to_end(&mut plain)
        .map_err(failed)?;
    let decoded = decode_entries(&plain)?;
    if !by_person {
        return Ok(decoded
            .into_iter()
            .map(|(uid, callset, m)| ((uid, CallsetId(callset)), m))
            .collect());
    }
    let mut owners = BTreeMap::new();
    Ok(decoded
        .into_iter()
        .filter_map(|(uid, subject, m)| {
            let owner = owners
                .entry(subject)
                .or_insert_with(|| callset_of_person(callsets, GlobalSubjectId(subject)));
            Some(((uid, (*owner)?), m))
        })
        .collect())
}

/// The callset that the entries of a person in a v0.6.2 file are from.
// shortcut: v0.6.2 did not note it, so this takes the last SV callset, or the last one of any kind;
// ingest the SV file of a person with several again if that is the wrong one.
fn callset_of_person(callsets: &CallsetTable, subject: GlobalSubjectId) -> Option<CallsetId> {
    let ids = callsets.of_subject(subject).into_iter();
    ids.filter(|id| is_stored(callsets, *id)).max_by_key(|id| {
        let domain = callsets.get(id).map(|c| c.domain);
        (domain != Some(CallsetDomain::All), *id)
    })
}

fn decode_entries(plain: &[u8]) -> Result<Vec<(AlleleUid, u64, SvFormatMetrics)>, CoreError> {
    let mut c = WireCursor::new(plain);
    let count = c.read_u32()?;
    let mut out = Vec::new();
    for _ in 0..count {
        let coord_system = CoordSystemDigest(c.read_array::<24>()?);
        let anchor_sort_key = c.read_array::<16>()?;
        let vrs_digest = c.read_array::<24>()?;
        let uid = AlleleUid {
            coord_system,
            anchor_sort_key,
            vrs_digest,
        };
        let owner = c.read_u64()?;
        let mask = c.read_u8()?;
        let cn = (mask & BIT_CN != 0).then(|| c.read_f32()).transpose()?;
        let qs = (mask & BIT_QS != 0).then(|| c.read_f32()).transpose()?;
        let np = (mask & BIT_NP != 0).then(|| c.read_u32()).transpose()?;
        let pe = (mask & BIT_PE != 0).then(|| c.read_u32()).transpose()?;
        let sr = (mask & BIT_SR != 0).then(|| c.read_u32()).transpose()?;
        out.push((uid, owner, SvFormatMetrics { cn, qs, np, pe, sr }));
    }
    Ok(out)
}
