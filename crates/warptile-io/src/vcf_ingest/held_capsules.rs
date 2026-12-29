//! Finished parts of the capsules of a bulk load, until the end of the file completes the capsules.
//!
//! Every window adds a part per sample. Most are too small to compress them on their own. When they
//! take too much memory, they move to a temporary file, compressed for many samples at once. In the
//! end the capsules are completed in groups, because
//! together they take many times the memory of the file.

use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::PathBuf;

use rayon::prelude::*;
use warptile_capsule::{
    ChaCha20EnvelopeCryptor, SealedContigChunk, WarpCapsuleData, WarpCapsuleWriter, Zeroize as _,
    Zeroizing,
};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId};

use super::bulk_stream_types::StreamedCapsule;

/// Size of the capsules completed at once. Packing them takes several times as much memory.
const MAX_COMPLETED: u64 = 256 * 1024 * 1024;
/// Capsules are completed in multiples of the number that is stored together.
const GROUP: usize = 64;
/// Groups completed at once if they are small.
const MAX_GROUPS: u64 = 32;
const LEVEL: i32 = 1;
/// Subject slot used inside the separate ephemeral spill keyring (isolated from any store
/// keyring; real patient subject IDs are never written to spill envelope headers).
const SPILL_SUBJECT: GlobalSubjectId = GlobalSubjectId(0);
/// Domain separator bound into every encrypted spill frame's AEAD AAD.
const SPILL_AAD_DOMAIN: &[u8; 16] = b"WARPTILE_SPILL_1";

/// Parts of one sample in memory.
#[derive(Debug, Default)]
pub(crate) struct HeldParts {
    bytes: Vec<u8>,
    /// Size of the capsule so far.
    capsule_len: u64,
    /// `true` when parts were kept as raw unencrypted sections for a store-encrypted ingest
    /// (spills are AEAD-encrypted and plaintext buffers are zeroized on drain/drop).
    raw_for_encrypted: bool,
}

impl Drop for HeldParts {
    fn drop(&mut self) {
        if self.raw_for_encrypted {
            self.bytes.zeroize();
        }
    }
}

/// Parts that were moved to the file, compressed for [`GROUP`] samples at a time.
#[derive(Debug, Clone, Copy)]
struct Frame {
    at: u64,
    len: usize,
    raw_len: usize,
    encrypted: bool,
}

/// Capsules of a bulk load, completed on demand in the order of the samples.
#[derive(Debug)]
pub struct HeldCapsules {
    samples: Vec<(String, WarpCapsuleData)>,
    parts: Vec<HeldParts>,
    /// Without it, everything stays in memory.
    directory: Option<PathBuf>,
    file: Option<File>,
    /// For each move to the file, one frame for every [`GROUP`] samples.
    moves: Vec<Vec<Frame>>,
    /// Ephemeral per-session AEAD cryptor for spill frames when store encryption is active.
    /// Lazily provisioned on the first encrypted spill and zeroized on drop.
    spill_cryptor: Option<ChaCha20EnvelopeCryptor>,
    max_held: usize,
    raw_sections: bool,
    join_in_order: bool,
    next: usize,
}

/// Ensures `dst` can hold `additional` more bytes without leaving an unwiped old heap
/// allocation behind on reallocation when `wipe` is `true`.
fn reserve_zeroizing(dst: &mut Vec<u8>, additional: usize, wipe: bool) {
    let need = dst.len().saturating_add(additional);
    if wipe && need > dst.capacity() {
        let mut next = Vec::with_capacity(need.max(dst.capacity().saturating_mul(2)));
        next.extend_from_slice(dst);
        dst.zeroize();
        *dst = next;
    }
}

/// Appends `src` to `dst`, zeroizing any replaced backing allocation when `wipe` is `true`.
fn append_zeroizing(dst: &mut Vec<u8>, src: &[u8], wipe: bool) {
    reserve_zeroizing(dst, src.len(), wipe);
    dst.extend_from_slice(src);
}

impl HeldParts {
    pub(crate) fn add(&mut self, part: &SealedContigChunk) -> Result<(), CoreError> {
        let stored_len = length(part.stored.len())?;
        reserve_zeroizing(
            &mut self.bytes,
            HEADER.saturating_add(part.stored.len()),
            self.raw_for_encrypted,
        );
        self.bytes.extend(part.contig.0.to_le_bytes());
        self.bytes.extend(part.chunk_ord.to_le_bytes());
        for n in [
            part.record_count,
            part.ref_block_count,
            part.spanning_count,
            part.witness_count,
            part.raw_len,
            part.crc32,
            stored_len,
        ] {
            self.bytes.extend(n.to_le_bytes());
        }
        self.bytes.extend_from_slice(&part.stored);
        let len = u64::try_from(part.stored.len()).unwrap_or(u64::MAX);
        self.capsule_len = self.capsule_len.saturating_add(len);
        Ok(())
    }

    pub(crate) fn add_raw_for_encrypted(
        &mut self,
        part: &SealedContigChunk,
    ) -> Result<(), CoreError> {
        self.raw_for_encrypted = true;
        self.add(part)
    }

    pub(super) fn take(&mut self) -> Result<Vec<SealedContigChunk>, CoreError> {
        let taken = std::mem::take(self);
        read_parts(&taken.bytes)
    }

    fn drain_into(&mut self, dst: &mut Vec<u8>) {
        append_zeroizing(dst, &self.bytes, self.raw_for_encrypted);
        if self.raw_for_encrypted {
            self.bytes.zeroize();
        }
        self.bytes = Vec::new();
    }
}

/// Bytes before the stored ones of a part.
const HEADER: usize = 32;

fn length(len: usize) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "capsule part length",
    })
}

fn read_parts(mut bytes: &[u8]) -> Result<Vec<SealedContigChunk>, CoreError> {
    let broken = || CoreError::Codec("temporary capsule parts are damaged".to_owned());
    let mut parts = Vec::new();
    while !bytes.is_empty() {
        let (header, rest) = bytes.split_first_chunk::<HEADER>().ok_or_else(broken)?;
        let (ids, numbers) = header.split_first_chunk::<4>().ok_or_else(broken)?;
        let [a, b, c, d] = *ids;
        let mut numbers = numbers.as_chunks().0.iter().map(|n| u32::from_le_bytes(*n));
        let mut number = || numbers.next().ok_or_else(broken);
        let mut part = SealedContigChunk {
            contig: ContigId(u16::from_le_bytes([a, b])),
            chunk_ord: u16::from_le_bytes([c, d]),
            record_count: number()?,
            ref_block_count: number()?,
            spanning_count: number()?,
            witness_count: number()?,
            raw_len: number()?,
            crc32: number()?,
            stored: Vec::new(),
        };
        let len = usize::try_from(number()?).map_err(|_| broken())?;
        let (stored, rest) = rest.split_at_checked(len).ok_or_else(broken)?;
        part.stored = stored.to_vec();
        parts.push(part);
        bytes = rest;
    }
    Ok(parts)
}

impl HeldCapsules {
    /// `raw_sections` tells whether the parts are not compressed yet.
    pub(crate) fn new(
        samples: usize,
        directory: Option<PathBuf>,
        max_held: usize,
        raw_sections: bool,
    ) -> Self {
        Self {
            samples: Vec::new(),
            parts: (0..samples).map(|_| HeldParts::default()).collect(),
            directory,
            file: None,
            moves: Vec::new(),
            spill_cryptor: None,
            max_held,
            raw_sections,
            join_in_order: false,
            next: 0,
        }
    }

    /// Marks held parts as chronologically ordered raw chunks whose `chunk_ord`s may repeat
    /// (`chunk_ord = 0`), coalescing and renumbering them per contig on completion (M-1).
    pub(crate) const fn with_join_in_order(mut self, join_in_order: bool) -> Self {
        self.join_in_order = join_in_order;
        self
    }

    pub(crate) fn parts_mut(&mut self) -> &mut [HeldParts] {
        &mut self.parts
    }

    /// Total bytes written to the temporary spill file across all moves so far.
    #[doc(hidden)]
    #[must_use]
    pub fn spill_bytes(&self) -> u64 {
        self.moves.iter().flatten().fold(0_u64, |acc, f| {
            acc.saturating_add(u64::try_from(f.len).unwrap_or(u64::MAX))
        })
    }

    fn is_encrypted(&self) -> bool {
        self.spill_cryptor.is_some() || self.parts.iter().any(|p| p.raw_for_encrypted)
    }

    /// Moves the parts to the file if they take too much memory.
    ///
    /// When store encryption is active, each spilled group frame is Zstd-compressed first and
    /// then AEAD-encrypted once under an ephemeral per-session ChaCha20-Poly1305 key so
    /// plaintext genotypes are never written to the spill file and ciphertext is never compressed.
    pub(crate) fn bound_memory(&mut self) -> Result<(), CoreError> {
        let held: usize = self.parts.iter().map(|p| p.bytes.capacity()).sum();
        let Some(directory) = self.directory.as_ref().filter(|_| held > self.max_held) else {
            return Ok(());
        };
        let encrypt_spill = self.is_encrypted();
        if encrypt_spill && self.spill_cryptor.is_none() {
            let cryptor = ChaCha20EnvelopeCryptor::new();
            cryptor.keyring().provision_subject(SPILL_SUBJECT)?;
            self.spill_cryptor = Some(cryptor);
        }
        let failed = |e: std::io::Error| {
            CoreError::Storage(format!("temporary file in {}: {e}", directory.display()))
        };
        let spill_cryptor = self.spill_cryptor.as_ref();
        let file = match &mut self.file {
            Some(file) => file,
            none => none.insert(tempfile::tempfile_in(directory).map_err(failed)?),
        };
        let mut at = file.stream_position().map_err(failed)?;
        let move_idx = self.moves.len();
        let mut frames = Vec::with_capacity(self.parts.len().div_ceil(GROUP));
        let mut group_base = 0_usize;
        // A few at a time, so that the compressed ones take little memory.
        for parts in self
            .parts
            .chunks_mut(GROUP.saturating_mul(rayon::current_num_threads().max(1)))
        {
            let packed: Vec<_> = parts
                .par_chunks_mut(GROUP)
                .enumerate()
                .map(|(offset, group)| {
                    pack_group(
                        group,
                        spill_cryptor,
                        move_idx,
                        group_base.saturating_add(offset),
                    )
                })
                .collect::<Result<_, _>>()?;
            group_base = group_base.saturating_add(packed.len());
            for (raw_len, packed) in packed {
                file.write_all(&packed).map_err(failed)?;
                let len = packed.len();
                frames.push(Frame {
                    at,
                    len,
                    raw_len,
                    encrypted: encrypt_spill,
                });
                at = at.saturating_add(u64::try_from(len).unwrap_or(u64::MAX));
            }
        }
        self.moves.push(frames);
        Ok(())
    }

    /// Ends the parts. `samples` have the rest of what the capsules contain.
    pub(crate) fn finish(&mut self, samples: Vec<(String, WarpCapsuleData)>) {
        self.samples = samples;
    }

    /// Completes the next capsules; none if there are no more.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the temporary file cannot be read,
    /// [`CoreError::DecryptionFailed`] if spill authentication fails or `cryptor` mismatches the
    /// bulk load's encryption mode, and any errors of `cryptor`.
    pub fn next_capsules(
        &mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<Vec<StreamedCapsule>, CoreError> {
        let left = self.samples.len().saturating_sub(self.next);
        let ahead = self.parts.iter().skip(self.next).take(GROUP);
        let group_len = ahead.map(|p| p.capsule_len).sum::<u64>().max(1);
        let groups = (MAX_COMPLETED / group_len).clamp(1, MAX_GROUPS);
        let count = usize::try_from(groups).unwrap_or(1).saturating_mul(GROUP);
        let count = count.min(left);
        if count == 0 {
            return Ok(Vec::new());
        }
        // Fail closed BEFORE reading spills, draining `part.bytes`, or advancing `self.next` so
        // a mismatched `cryptor` leaves `HeldCapsules` intact for retry.
        let session_encrypted = self.is_encrypted();
        if session_encrypted && cryptor.is_none() {
            return Err(CoreError::DecryptionFailed(
                "encrypted bulk ingest requires a cryptor when completing capsules".to_owned(),
            ));
        }
        let batch_parts = self
            .parts
            .get(self.next..self.next.saturating_add(count))
            .unwrap_or_default();
        if cryptor.is_some()
            && (self.raw_sections
                || batch_parts
                    .iter()
                    .any(|p| p.capsule_len > 0 && !p.raw_for_encrypted))
        {
            return Err(CoreError::DecryptionFailed(
                "cannot complete unencrypted held capsule parts with an encryption cryptor"
                    .to_owned(),
            ));
        }
        let mut bytes: Vec<Zeroizing<Vec<u8>>> =
            (0..count).map(|_| Zeroizing::new(Vec::new())).collect();
        if let Some(file) = &mut self.file {
            // Groups start at multiples of their size.
            let first = self.next / GROUP;
            let spill_cryptor = self.spill_cryptor.as_ref();
            for (move_idx, frames) in self.moves.iter().enumerate() {
                read_move(
                    file,
                    frames.get(first..),
                    move_idx,
                    first,
                    spill_cryptor,
                    &mut bytes,
                )?;
            }
        }
        let parts = self.parts.iter_mut().skip(self.next);
        let mut deferred_raw = Vec::with_capacity(count);
        for (dst, part) in bytes.iter_mut().zip(parts) {
            part.drain_into(dst);
            deferred_raw.push(part.raw_for_encrypted);
        }
        let samples: Vec<_> = self
            .samples
            .iter_mut()
            .skip(self.next)
            .take(count)
            .collect();
        self.next = self.next.saturating_add(count);
        let raw = self.raw_sections;
        let join_in_order = self.join_in_order;
        samples
            .into_par_iter()
            .zip(bytes)
            .zip(deferred_raw)
            .map(|(((name, data), bytes), is_deferred_raw)| {
                let parts = read_parts(&bytes)?;
                drop(bytes);
                // Chronologically-ordered imputed streams spill raw chunks with `chunk_ord = 0`
                // so per-contig spills never overflow `u16`; join & renumber them here (M-1).
                let capsule_bytes = if join_in_order {
                    WarpCapsuleWriter::join_raw_chunks_in_order(data, parts, cryptor, raw)?
                } else if is_deferred_raw {
                    WarpCapsuleWriter::join_raw_chunks(data, parts, cryptor, raw)?
                } else if cryptor.is_some() {
                    WarpCapsuleWriter::join_chunks(data, parts, cryptor, raw)?
                } else {
                    WarpCapsuleWriter::stitch_chunks(data, parts, None, raw)?
                };
                data.site_calls = None;
                Ok(StreamedCapsule {
                    sample_name: std::mem::take(name),
                    callset_id: data.callset_id,
                    subject: data.subject,
                    capsule_bytes,
                    header_template_sha256: data.header_template_sha256,
                    provenance: std::mem::take(&mut data.provenance),
                })
            })
            .collect()
    }
}

/// Builds domain-separated 40-byte AAD binding `(move_idx, group_idx, raw_len)` into an
/// encrypted spill frame's AEAD tags.
fn spill_frame_aad(move_idx: usize, group_idx: usize, raw_len: usize) -> [u8; 40] {
    let mut aad = [0_u8; 40];
    let m = u64::try_from(move_idx).unwrap_or(u64::MAX);
    let g = u64::try_from(group_idx).unwrap_or(u64::MAX);
    let r = u64::try_from(raw_len).unwrap_or(u64::MAX);
    if let Some(dst) = aad.get_mut(0..16) {
        dst.copy_from_slice(SPILL_AAD_DOMAIN);
    }
    if let Some(dst) = aad.get_mut(16..24) {
        dst.copy_from_slice(&m.to_le_bytes());
    }
    if let Some(dst) = aad.get_mut(24..32) {
        dst.copy_from_slice(&g.to_le_bytes());
    }
    if let Some(dst) = aad.get_mut(32..40) {
        dst.copy_from_slice(&r.to_le_bytes());
    }
    aad
}

/// Takes the parts of up to [`GROUP`] samples. Returns their compressed (and optionally
/// ephemerally AEAD-encrypted) form, in which the lengths come first, and its size before.
fn pack_group(
    parts: &mut [HeldParts],
    cryptor: Option<&ChaCha20EnvelopeCryptor>,
    move_idx: usize,
    group_idx: usize,
) -> Result<(usize, Vec<u8>), CoreError> {
    let len: usize = parts
        .iter()
        .map(|p| p.bytes.len().saturating_add(LENGTH))
        .sum();
    let mut raw = Zeroizing::new(Vec::with_capacity(len));
    for part in &*parts {
        let len = u64::try_from(part.bytes.len()).unwrap_or(u64::MAX);
        raw.extend(len.to_le_bytes());
    }
    for part in parts {
        part.drain_into(&mut raw);
    }
    let raw_len = raw.len();
    let mut compressed = Zeroizing::new(
        zstd::bulk::compress(&raw, LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress temporary spill frame: {e}")))?,
    );
    drop(raw);
    let stored = match cryptor {
        Some(cryptor) => {
            let aad = spill_frame_aad(move_idx, group_idx, raw_len);
            cryptor.encrypt_with_aad(SPILL_SUBJECT, &compressed, &aad)?
        }
        None => std::mem::take(&mut *compressed),
    };
    Ok((raw_len, stored))
}

/// Bytes of a length in a frame.
const LENGTH: usize = 8;

/// Appends the parts of consecutive samples, whose groups come first in `frames`.
fn read_move(
    file: &mut File,
    frames: Option<&[Frame]>,
    move_idx: usize,
    first_group: usize,
    cryptor: Option<&ChaCha20EnvelopeCryptor>,
    bytes: &mut [Zeroizing<Vec<u8>>],
) -> Result<(), CoreError> {
    let groups = bytes.chunks_mut(GROUP).zip(frames.unwrap_or_default());
    let mut read = Vec::new();
    for (offset, (group, frame)) in groups.enumerate() {
        let mut packed = vec![0; frame.len];
        file.seek(SeekFrom::Start(frame.at))
            .map_err(|e| CoreError::Storage(format!("read temporary file: {e}")))?;
        file.read_exact(&mut packed)
            .map_err(|e| CoreError::Storage(format!("read temporary file: {e}")))?;
        read.push((first_group.saturating_add(offset), group, packed, *frame));
    }
    read.into_par_iter()
        .try_for_each(|(group_idx, group, packed, frame)| {
            let compressed = if frame.encrypted {
                let cryptor = cryptor.ok_or_else(|| {
                    CoreError::DecryptionFailed(
                        "temporary spill frame is encrypted without an ephemeral key".to_owned(),
                    )
                })?;
                let aad = spill_frame_aad(move_idx, group_idx, frame.raw_len);
                Zeroizing::new(cryptor.decrypt_with_aad(SPILL_SUBJECT, &packed, &aad)?)
            } else {
                Zeroizing::new(packed)
            };
            let raw = Zeroizing::new(zstd::bulk::decompress(&compressed, frame.raw_len).map_err(
                |e| CoreError::Storage(format!("read temporary file: decompress failed: {e}")),
            )?);
            unpack_group(&raw, group, frame.encrypted).ok_or_else(|| {
                CoreError::Storage("read temporary file: invalid spill frame".to_owned())
            })
        })
}

/// Appends the parts in the frame `raw` to those of its samples. `None` if it is damaged.
fn unpack_group(raw: &[u8], group: &mut [Zeroizing<Vec<u8>>], wipe: bool) -> Option<()> {
    let (lengths, mut raw) = raw.split_at_checked(group.len().checked_mul(LENGTH)?)?;
    for (bytes, len) in group.iter_mut().zip(lengths.as_chunks().0) {
        let len = usize::try_from(u64::from_le_bytes(*len)).ok()?;
        let (parts, rest) = raw.split_at_checked(len)?;
        append_zeroizing(bytes, parts, wipe);
        raw = rest;
    }
    raw.is_empty().then_some(())
}

#[cfg(test)]
#[path = "held_capsules_tests.rs"]
mod tests;
