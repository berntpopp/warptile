//! `Crypt4GH`-compatible segmented AEAD envelope encryption with GDPR crypto-shredding.
//!
//! Each envelope carries a fresh random 32-byte data-encryption key (DEK) wrapped
//! under the subject's 32-byte key-encryption key (KEK) with `ChaCha20-Poly1305`.
//! The plaintext is split into 64-KiB segments that authenticate independently.
//! Segment `i` uses the nonce `base_nonce XOR le_bytes(i)` (first 8 bytes), so a
//! random per-envelope base nonce plus a unique DEK guarantees zero nonce reuse.
//! Each segment's AEAD associated data binds the full envelope header, the
//! segment index, and a final-segment flag, preventing reordering, splicing, and
//! truncation.
//!
//! Envelope layout (little-endian, 108-byte header):
//!
//! | Size | Field |
//! | --- | --- |
//! | `8` | magic `crypt4gh` |
//! | `4` | version (`1`) |
//! | `8` | `GlobalSubjectId` |
//! | `12` | DEK wrap nonce |
//! | `48` | wrapped DEK (`32` ciphertext + `16` tag) |
//! | `12` | segment base nonce |
//! | `8` | plaintext length |
//! | `4` | segment size (`65536`) |
//! | `4` | segment count |
//!
//! followed by `segment_count` segments of `ciphertext || 16-byte tag`.

use std::collections::HashMap;
use std::fmt;
use std::sync::{Mutex, MutexGuard};

use chacha20poly1305::aead::rand_core::RngCore as _;
use chacha20poly1305::aead::{Aead as _, KeyInit as _, OsRng, Payload};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};

/// `Crypt4GH` magic prefix.
pub const CRYPT4GH_MAGIC: [u8; 8] = *b"crypt4gh";
/// Envelope format version.
pub const ENVELOPE_VERSION: u32 = 1;
/// Plaintext segment size in bytes (`64 KiB`, matching `Crypt4GH`).
pub const ENVELOPE_SEGMENT_SIZE: usize = 65_536;
/// Poly1305 authentication tag length in bytes.
pub const AEAD_TAG_LEN: usize = 16;
/// Fixed envelope header length in bytes.
pub const ENVELOPE_HEADER_LEN: usize = 108;

/// Byte offset of the wrap nonce (end of the DEK-wrap associated data).
const WRAP_AAD_LEN: usize = 20;
/// Segment size as a wire `u32`.
const SEGMENT_SIZE_U32: u32 = 65_536;

/// Fills `buf` with operating-system randomness.
fn fill_random(buf: &mut [u8]) -> Result<(), CoreError> {
    OsRng
        .try_fill_bytes(buf)
        .map_err(|e| CoreError::Storage(format!("OS randomness unavailable: {e}")))
}

/// Overwrites key material with zeros in a way the optimizer must preserve.
fn wipe(key: &mut [u8; 32]) {
    key.fill(0);
    std::hint::black_box(&key);
}

fn cipher_for(key: &[u8; 32]) -> Result<ChaCha20Poly1305, CoreError> {
    ChaCha20Poly1305::new_from_slice(key)
        .map_err(|_| CoreError::DecryptionFailed("invalid ChaCha20-Poly1305 key length".to_owned()))
}

/// Derives the 12-byte nonce of segment `index` from the random base nonce.
fn segment_nonce(base: [u8; 12], index: u32) -> [u8; 12] {
    let mut nonce = base;
    for (dst, src) in nonce.iter_mut().zip(u64::from(index).to_le_bytes()) {
        *dst ^= src;
    }
    nonce
}

/// Builds the associated data for segment `index`.
fn segment_aad(header: &[u8], index: u32, last: bool) -> Vec<u8> {
    let mut aad = Vec::with_capacity(header.len().saturating_add(5));
    aad.extend_from_slice(header);
    aad.extend_from_slice(&index.to_le_bytes());
    aad.push(u8::from(last));
    aad
}

/// Seals `plaintext` for `subject` under `kek` into a segmented envelope.
///
/// # Errors
/// Returns [`CoreError::Storage`] if randomness is unavailable, [`CoreError::IntegerOverflow`]
/// for oversized inputs, or [`CoreError::DecryptionFailed`] if the AEAD rejects an operation.
pub fn seal_envelope(
    kek: &[u8; 32],
    subject: GlobalSubjectId,
    plaintext: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let mut dek = [0_u8; 32];
    let mut wrap_nonce = [0_u8; 12];
    let mut base_nonce = [0_u8; 12];
    fill_random(&mut dek)?;
    fill_random(&mut wrap_nonce)?;
    fill_random(&mut base_nonce)?;
    let result = seal_with_dek(kek, &dek, subject, wrap_nonce, base_nonce, plaintext);
    wipe(&mut dek);
    result
}

fn seal_with_dek(
    kek: &[u8; 32],
    dek: &[u8; 32],
    subject: GlobalSubjectId,
    wrap_nonce: [u8; 12],
    base_nonce: [u8; 12],
    plaintext: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let overflow = |context| CoreError::IntegerOverflow { context };
    let segment_count = plaintext.len().div_ceil(ENVELOPE_SEGMENT_SIZE).max(1);
    let segment_count_u32 =
        u32::try_from(segment_count).map_err(|_| overflow("envelope segment count"))?;
    let plain_len = u64::try_from(plaintext.len()).map_err(|_| overflow("envelope length"))?;

    let mut w = WireWriter::with_capacity(
        plaintext
            .len()
            .saturating_add(ENVELOPE_HEADER_LEN)
            .saturating_add(segment_count.saturating_mul(AEAD_TAG_LEN)),
    );
    w.write_raw(&CRYPT4GH_MAGIC);
    w.write_u32(ENVELOPE_VERSION);
    w.write_u64(subject.0);
    let wrap_aad = w.as_slice().to_vec();
    w.write_raw(&wrap_nonce);
    let wrapped = cipher_for(kek)?
        .encrypt(
            &Nonce::from(wrap_nonce),
            Payload {
                msg: dek,
                aad: &wrap_aad,
            },
        )
        .map_err(|_| CoreError::DecryptionFailed("DEK wrap failed".to_owned()))?;
    w.write_raw(&wrapped);
    w.write_raw(&base_nonce);
    w.write_u64(plain_len);
    w.write_u32(SEGMENT_SIZE_U32);
    w.write_u32(segment_count_u32);
    let header = w.as_slice().to_vec();

    let cipher = cipher_for(dek)?;
    let mut chunks = plaintext.chunks(ENVELOPE_SEGMENT_SIZE);
    for index in 0..segment_count_u32 {
        let chunk = chunks.next().unwrap_or_default();
        let last = index.saturating_add(1) == segment_count_u32;
        let sealed = cipher
            .encrypt(
                &Nonce::from(segment_nonce(base_nonce, index)),
                Payload {
                    msg: chunk,
                    aad: &segment_aad(&header, index, last),
                },
            )
            .map_err(|_| CoreError::DecryptionFailed("segment seal failed".to_owned()))?;
        w.write_raw(&sealed);
    }
    Ok(w.into_bytes())
}

/// Parsed fixed-size envelope header.
struct EnvelopeHeader<'a> {
    raw: &'a [u8],
    subject: GlobalSubjectId,
    wrap_nonce: [u8; 12],
    wrapped_dek: &'a [u8],
    base_nonce: [u8; 12],
    plain_len: usize,
    segment_count: u32,
}

fn parse_header(envelope: &[u8]) -> Result<(EnvelopeHeader<'_>, &[u8]), CoreError> {
    let bad = |msg: &str| CoreError::DecryptionFailed(msg.to_owned());
    if envelope.len() < ENVELOPE_HEADER_LEN {
        return Err(bad("envelope shorter than header"));
    }
    let (raw, body) = envelope.split_at(ENVELOPE_HEADER_LEN);
    let mut cur = WireCursor::new(raw);
    cur.expect_magic(CRYPT4GH_MAGIC)?;
    if cur.read_u32()? != ENVELOPE_VERSION {
        return Err(bad("unsupported envelope version"));
    }
    let subject = GlobalSubjectId(cur.read_u64()?);
    let wrap_nonce = cur.read_array::<12>()?;
    let wrapped_dek = cur.read_slice(32 + AEAD_TAG_LEN)?;
    let base_nonce = cur.read_array::<12>()?;
    let plain_len = usize::try_from(cur.read_u64()?).map_err(|_| bad("envelope too large"))?;
    if cur.read_u32()? != SEGMENT_SIZE_U32 {
        return Err(bad("unsupported envelope segment size"));
    }
    let segment_count = cur.read_u32()?;
    let expected_segments = plain_len.div_ceil(ENVELOPE_SEGMENT_SIZE).max(1);
    if usize::try_from(segment_count).ok() != Some(expected_segments) {
        return Err(bad("envelope segment count mismatch"));
    }
    let expected_body = plain_len
        .checked_add(expected_segments.saturating_mul(AEAD_TAG_LEN))
        .ok_or_else(|| bad("envelope length overflow"))?;
    if body.len() != expected_body {
        return Err(bad("envelope body length mismatch (truncated or extended)"));
    }
    let header = EnvelopeHeader {
        raw,
        subject,
        wrap_nonce,
        wrapped_dek,
        base_nonce,
        plain_len,
        segment_count,
    };
    Ok((header, body))
}

/// Returns the subject recorded in an envelope header without decrypting it.
///
/// # Errors
/// Returns [`CoreError::DecryptionFailed`] or [`CoreError::InvalidMagic`] for malformed input.
pub fn envelope_subject(envelope: &[u8]) -> Result<GlobalSubjectId, CoreError> {
    parse_header(envelope).map(|(header, _)| header.subject)
}

/// Opens an envelope sealed by [`seal_envelope`] for `subject` under `kek`.
///
/// # Errors
/// Returns [`CoreError::DecryptionFailed`] on subject mismatch, malformed framing, or any
/// authentication failure (tampering, truncation, wrong key).
pub fn open_envelope(
    kek: &[u8; 32],
    subject: GlobalSubjectId,
    envelope: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let (header, body) = parse_header(envelope)?;
    if header.subject != subject {
        return Err(CoreError::DecryptionFailed(format!(
            "envelope sealed for subject {}, not {subject}",
            header.subject
        )));
    }
    let wrap_aad = header.raw.get(..WRAP_AAD_LEN).unwrap_or_default();
    let mut dek_vec = cipher_for(kek)?
        .decrypt(
            &Nonce::from(header.wrap_nonce),
            Payload {
                msg: header.wrapped_dek,
                aad: wrap_aad,
            },
        )
        .map_err(|_| CoreError::DecryptionFailed("DEK unwrap authentication failed".to_owned()))?;
    let mut dek = <[u8; 32]>::try_from(dek_vec.as_slice())
        .map_err(|_| CoreError::DecryptionFailed("unwrapped DEK has wrong length".to_owned()))?;
    dek_vec.fill(0);
    let result = open_segments(&dek, &header, body);
    wipe(&mut dek);
    result
}

fn open_segments(
    dek: &[u8; 32],
    header: &EnvelopeHeader<'_>,
    body: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let cipher = cipher_for(dek)?;
    let mut out = Vec::with_capacity(header.plain_len);
    let mut sealed_chunks = body.chunks(ENVELOPE_SEGMENT_SIZE.saturating_add(AEAD_TAG_LEN));
    for index in 0..header.segment_count {
        let sealed = sealed_chunks.next().ok_or_else(|| {
            CoreError::DecryptionFailed(format!("envelope segment {index} missing"))
        })?;
        let last = index.saturating_add(1) == header.segment_count;
        let plain = cipher
            .decrypt(
                &Nonce::from(segment_nonce(header.base_nonce, index)),
                Payload {
                    msg: sealed,
                    aad: &segment_aad(header.raw, index, last),
                },
            )
            .map_err(|_| {
                CoreError::DecryptionFailed(format!("segment {index} authentication failed"))
            })?;
        out.extend_from_slice(&plain);
    }
    Ok(out)
}

/// One subject's KEK slot: active key material or a permanent shred tombstone.
enum KekSlot {
    Active([u8; 32]),
    Shredded,
}

impl Drop for KekSlot {
    fn drop(&mut self) {
        if let Self::Active(kek) = self {
            wipe(kek);
        }
    }
}

/// Thread-safe in-memory per-subject KEK store with permanent shred tombstones.
#[derive(Default)]
pub struct InMemoryEnvelopeKeyring {
    slots: Mutex<HashMap<GlobalSubjectId, KekSlot>>,
}

impl fmt::Debug for InMemoryEnvelopeKeyring {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let (active, shredded) = self.lock().map_or((0, 0), |slots| {
            let shredded = slots
                .values()
                .filter(|s| matches!(s, KekSlot::Shredded))
                .count();
            (slots.len().saturating_sub(shredded), shredded)
        });
        f.debug_struct("InMemoryEnvelopeKeyring")
            .field("active_subjects", &active)
            .field("shredded_subjects", &shredded)
            .finish_non_exhaustive()
    }
}

impl InMemoryEnvelopeKeyring {
    /// Creates an empty keyring.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    fn lock(&self) -> Result<MutexGuard<'_, HashMap<GlobalSubjectId, KekSlot>>, CoreError> {
        self.slots
            .lock()
            .map_err(|_| CoreError::Storage("envelope keyring mutex poisoned".to_owned()))
    }

    /// Generates a random KEK for `subject` if none exists (idempotent).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded, or
    /// [`CoreError::Storage`] if randomness or the lock is unavailable.
    pub fn provision_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let mut slots = self.lock()?;
        match slots.get(&subject) {
            Some(KekSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            Some(KekSlot::Active(_)) => Ok(()),
            None => {
                let mut kek = [0_u8; 32];
                fill_random(&mut kek)?;
                slots.insert(subject, KekSlot::Active(kek));
                wipe(&mut kek);
                Ok(())
            }
        }
    }

    /// Imports an externally managed KEK for `subject` (e.g., from an HSM export).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded.
    pub fn import_kek(&self, subject: GlobalSubjectId, mut kek: [u8; 32]) -> Result<(), CoreError> {
        let mut slots = self.lock()?;
        if matches!(slots.get(&subject), Some(KekSlot::Shredded)) {
            wipe(&mut kek);
            return Err(CoreError::CryptoShredded(subject));
        }
        if let Some(KekSlot::Active(old)) = slots.get_mut(&subject) {
            wipe(old);
        }
        slots.insert(subject, KekSlot::Active(kek));
        wipe(&mut kek);
        Ok(())
    }

    /// Returns `true` if `subject` currently has an active KEK.
    #[must_use]
    pub fn has_active_kek(&self, subject: GlobalSubjectId) -> bool {
        self.lock()
            .is_ok_and(|slots| matches!(slots.get(&subject), Some(KekSlot::Active(_))))
    }

    /// Runs `f` with the subject's KEK while holding the keyring lock.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] for shredded subjects, [`CoreError::NotFound`]
    /// for unknown subjects, or any error produced by `f`.
    pub fn with_kek<R>(
        &self,
        subject: GlobalSubjectId,
        f: impl FnOnce(&[u8; 32]) -> Result<R, CoreError>,
    ) -> Result<R, CoreError> {
        let slots = self.lock()?;
        match slots.get(&subject) {
            Some(KekSlot::Active(kek)) => f(kek),
            Some(KekSlot::Shredded) => Err(CoreError::CryptoShredded(subject)),
            None => Err(CoreError::NotFound(format!(
                "no envelope KEK provisioned for subject {subject}"
            ))),
        }
    }

    /// Irreversibly zeroes and removes the subject's KEK, leaving a shred tombstone.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the keyring lock is poisoned.
    pub fn shred(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        let mut slots = self.lock()?;
        if let Some(KekSlot::Active(kek)) = slots.get_mut(&subject) {
            wipe(kek);
        }
        slots.insert(subject, KekSlot::Shredded);
        Ok(())
    }

    /// Returns `true` if the subject has been shredded.
    #[must_use]
    pub fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.lock()
            .is_ok_and(|slots| matches!(slots.get(&subject), Some(KekSlot::Shredded)))
    }
}

/// `ChaCha20-Poly1305` [`EnvelopeCryptor`] backed by an [`InMemoryEnvelopeKeyring`].
#[derive(Debug, Default)]
pub struct ChaCha20EnvelopeCryptor {
    keyring: InMemoryEnvelopeKeyring,
}

impl ChaCha20EnvelopeCryptor {
    /// Creates a cryptor with an empty keyring.
    #[must_use]
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a cryptor over an existing keyring.
    #[must_use]
    pub const fn with_keyring(keyring: InMemoryEnvelopeKeyring) -> Self {
        Self { keyring }
    }

    /// Borrows the underlying keyring (for provisioning and imports).
    #[must_use]
    pub const fn keyring(&self) -> &InMemoryEnvelopeKeyring {
        &self.keyring
    }
}

impl EnvelopeCryptor for ChaCha20EnvelopeCryptor {
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.keyring
            .with_kek(subject, |kek| seal_envelope(kek, subject, plaintext))
    }

    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError> {
        self.keyring
            .with_kek(subject, |kek| open_envelope(kek, subject, envelope))
    }

    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError> {
        self.keyring.shred(subject)
    }

    fn is_shredded(&self, subject: GlobalSubjectId) -> bool {
        self.keyring.is_shredded(subject)
    }
}

#[cfg(test)]
mod tests {
    use super::{ENVELOPE_HEADER_LEN, segment_nonce};

    #[test]
    fn segment_nonces_are_unique_and_header_len_is_fixed() {
        let base = [7_u8; 12];
        assert_ne!(segment_nonce(base, 0), segment_nonce(base, 1));
        assert_eq!(segment_nonce(base, 0), base);
        assert_eq!(ENVELOPE_HEADER_LEN, 8 + 4 + 8 + 12 + 48 + 12 + 8 + 4 + 4);
    }
}
