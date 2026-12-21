//! `WARPENC1` segmented AEAD envelope encryption with AAD binding and GDPR crypto-shredding.
//!
//! Warptile uses a 64-KiB segmented `ChaCha20-Poly1305` symmetric envelope format identified by
//! [`MAGIC_WARPENC_V1`] (`*b"WARPENC1"`). Although inspired by GA4GH `Crypt4GH`'s 64-KiB segmented
//! data framing, Warptile wraps per-capsule DEKs directly under symmetric per-subject KEKs (for
//! O(1) biobank GDPR crypto-shredding) rather than X25519 recipient packets; the distinct
//! `WARPENC1` magic ensures these envelopes never collide with external `crypt4gh` CLI tools.
//!
//! Each envelope generates a fresh random 32-byte data-encryption key (DEK) wrapped under the
//! subject's 32-byte key-encryption key (KEK) with `ChaCha20-Poly1305`. Plaintext is split into
//! 64-KiB segments that authenticate independently. Segment `i` derives nonce
//! `base_nonce XOR le_bytes(i)` (first 8 bytes), guaranteeing zero nonce reuse under a unique
//! per-envelope `(DEK, base_nonce)` pair.
//!
//! Both the DEK-wrap AEAD tag and every segment's AEAD tag cryptographically bind the envelope
//! header, segment index, final-segment flag, and caller-supplied Additional Authenticated Data
//! (`aad`, e.g. `callset_id || section_id`), preventing segment reordering, truncation, and
//! cross-section or cross-callset ciphertext splicing.
//!
//! Envelope layout (little-endian, 108-byte header):
//!
//! | Size | Field |
//! | --- | --- |
//! | `8` | magic `WARPENC1` ([`MAGIC_WARPENC_V1`]) |
//! | `4` | version (`1`) |
//! | `8` | `GlobalSubjectId` |
//! | `12` | DEK wrap nonce |
//! | `48` | wrapped DEK (`32` ciphertext + `16` Poly1305 tag) |
//! | `12` | segment base nonce |
//! | `8` | plaintext length |
//! | `4` | segment size (`65536`) |
//! | `4` | segment count |
//!
//! followed by `segment_count` segments of `ciphertext || 16-byte Poly1305 tag`.

use std::collections::HashMap;
use std::fmt;
use std::sync::{Mutex, MutexGuard};

use chacha20poly1305::aead::{Aead as _, KeyInit as _, Payload};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
pub use warptile_core::wire::MAGIC_WARPENC_V1;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId};
use zeroize::{Zeroize as _, Zeroizing};

pub use crate::keyring_file::{FileEnvelopeKeyring, MAGIC_KEYRING_V1};

/// `WARPENC1` envelope magic prefix (`*b"WARPENC1"`).
pub const WARPENC_MAGIC: [u8; 8] = MAGIC_WARPENC_V1;
/// Envelope format version.
pub const ENVELOPE_VERSION: u32 = 1;
/// Plaintext segment size in bytes (`64 KiB`).
pub const ENVELOPE_SEGMENT_SIZE: usize = 65_536;
/// Poly1305 authentication tag length in bytes.
pub const AEAD_TAG_LEN: usize = 16;
/// Fixed envelope header length in bytes.
pub const ENVELOPE_HEADER_LEN: usize = 108;

/// Byte offset of the wrap nonce (end of the 20-byte header prefix bound into DEK-wrap AAD).
const WRAP_PREFIX_LEN: usize = 20;
/// Segment size as a wire `u32`.
const SEGMENT_SIZE_U32: u32 = 65_536;

/// Fills `buf` with operating-system cryptographic randomness.
pub(crate) fn fill_random(buf: &mut [u8]) -> Result<(), CoreError> {
    getrandom::fill(buf).map_err(|e| CoreError::Storage(format!("OS randomness unavailable: {e}")))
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

/// Builds the domain-separated AEAD AAD for wrapping/unwrapping the per-envelope DEK.
fn build_wrap_aad(prefix_20b: &[u8], caller_aad: &[u8]) -> Vec<u8> {
    let aad_len = u64::try_from(caller_aad.len()).unwrap_or(u64::MAX);
    let mut aad = Vec::with_capacity(
        prefix_20b
            .len()
            .saturating_add(8)
            .saturating_add(caller_aad.len()),
    );
    aad.extend_from_slice(prefix_20b);
    aad.extend_from_slice(&aad_len.to_le_bytes());
    aad.extend_from_slice(caller_aad);
    aad
}

/// Builds the domain-separated AEAD AAD for segment `index`, binding header, segment index,
/// final-segment marker, and caller AAD (`callset_id || section_id`).
fn build_segment_aad(header: &[u8], index: u32, last: bool, caller_aad: &[u8]) -> Vec<u8> {
    let aad_len = u64::try_from(caller_aad.len()).unwrap_or(u64::MAX);
    let mut aad = Vec::with_capacity(
        header
            .len()
            .saturating_add(13)
            .saturating_add(caller_aad.len()),
    );
    aad.extend_from_slice(header);
    aad.extend_from_slice(&index.to_le_bytes());
    aad.push(u8::from(last));
    aad.extend_from_slice(&aad_len.to_le_bytes());
    aad.extend_from_slice(caller_aad);
    aad
}

/// Seals `plaintext` for `subject` under `kek` into a segmented `WARPENC1` envelope (empty AAD).
///
/// # Errors
/// Returns [`CoreError::Storage`] if randomness is unavailable, [`CoreError::IntegerOverflow`]
/// for oversized inputs, or [`CoreError::DecryptionFailed`] if the AEAD rejects an operation.
pub fn seal_envelope(
    kek: &[u8; 32],
    subject: GlobalSubjectId,
    plaintext: &[u8],
) -> Result<Vec<u8>, CoreError> {
    seal_envelope_with_aad(kek, subject, plaintext, &[])
}

/// Heap-pinned 32-byte key whose allocation is volatile-zeroized in place before deallocation.
pub(crate) type BoxedKey = Box<Zeroizing<[u8; 32]>>;

pub(crate) fn new_boxed_key() -> BoxedKey {
    Box::new(Zeroizing::new([0_u8; 32]))
}

/// Seals `plaintext` for `subject` under `kek` into a segmented `WARPENC1` envelope, binding
/// explicit Additional Authenticated Data `aad` into both DEK-wrap and per-segment AEAD tags.
///
/// # Errors
/// Returns [`CoreError::Storage`] if randomness is unavailable, [`CoreError::IntegerOverflow`]
/// for oversized inputs, or [`CoreError::DecryptionFailed`] if the AEAD rejects an operation.
pub fn seal_envelope_with_aad(
    kek: &[u8; 32],
    subject: GlobalSubjectId,
    plaintext: &[u8],
    aad: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let mut dek = new_boxed_key();
    let mut wrap_nonce = [0_u8; 12];
    let mut base_nonce = [0_u8; 12];
    fill_random(dek.as_mut_slice())?;
    fill_random(&mut wrap_nonce)?;
    fill_random(&mut base_nonce)?;
    seal_with_dek(kek, &dek, subject, wrap_nonce, base_nonce, plaintext, aad)
}

fn seal_with_dek(
    kek: &[u8; 32],
    dek: &[u8; 32],
    subject: GlobalSubjectId,
    wrap_nonce: [u8; 12],
    base_nonce: [u8; 12],
    plaintext: &[u8],
    caller_aad: &[u8],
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
    w.write_raw(&WARPENC_MAGIC);
    w.write_u32(ENVELOPE_VERSION);
    w.write_u64(subject.0);
    let wrap_aad = build_wrap_aad(w.as_slice(), caller_aad);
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
        let seg_aad = build_segment_aad(&header, index, last, caller_aad);
        let sealed = cipher
            .encrypt(
                &Nonce::from(segment_nonce(base_nonce, index)),
                Payload {
                    msg: chunk,
                    aad: &seg_aad,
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
    cur.expect_magic(WARPENC_MAGIC)?;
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

/// Returns the subject recorded in a `WARPENC1` envelope header without decrypting it.
///
/// # Errors
/// Returns [`CoreError::DecryptionFailed`] or [`CoreError::InvalidMagic`] for malformed input.
pub fn envelope_subject(envelope: &[u8]) -> Result<GlobalSubjectId, CoreError> {
    parse_header(envelope).map(|(header, _)| header.subject)
}

/// Opens a `WARPENC1` envelope sealed by [`seal_envelope`] for `subject` under `kek` (empty AAD).
///
/// # Errors
/// Returns [`CoreError::DecryptionFailed`] on subject mismatch, malformed framing, or any
/// authentication failure (tampering, truncation, wrong key, or non-empty AAD).
pub fn open_envelope(
    kek: &[u8; 32],
    subject: GlobalSubjectId,
    envelope: &[u8],
) -> Result<Vec<u8>, CoreError> {
    open_envelope_with_aad(kek, subject, envelope, &[])
}

/// Opens a `WARPENC1` envelope sealed by [`seal_envelope_with_aad`], verifying `aad`.
///
/// # Errors
/// Returns [`CoreError::DecryptionFailed`] on subject mismatch, AAD mismatch, malformed framing,
/// or any AEAD tag authentication failure.
pub fn open_envelope_with_aad(
    kek: &[u8; 32],
    subject: GlobalSubjectId,
    envelope: &[u8],
    aad: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let (header, body) = parse_header(envelope)?;
    if header.subject != subject {
        return Err(CoreError::DecryptionFailed(format!(
            "envelope sealed for subject {}, not {subject}",
            header.subject
        )));
    }
    let wrap_prefix = header.raw.get(..WRAP_PREFIX_LEN).unwrap_or_default();
    let wrap_aad = build_wrap_aad(wrap_prefix, aad);
    let dek_vec = Zeroizing::new(
        cipher_for(kek)?
            .decrypt(
                &Nonce::from(header.wrap_nonce),
                Payload {
                    msg: header.wrapped_dek,
                    aad: &wrap_aad,
                },
            )
            .map_err(|_| {
                CoreError::DecryptionFailed("DEK unwrap authentication failed".to_owned())
            })?,
    );
    if dek_vec.len() != 32 {
        return Err(CoreError::DecryptionFailed(
            "unwrapped DEK has wrong length".to_owned(),
        ));
    }
    let mut dek = new_boxed_key();
    dek.copy_from_slice(&dek_vec);
    open_segments(&dek, &header, body, aad)
}

fn open_segments(
    dek: &[u8; 32],
    header: &EnvelopeHeader<'_>,
    body: &[u8],
    caller_aad: &[u8],
) -> Result<Vec<u8>, CoreError> {
    let cipher = cipher_for(dek)?;
    let mut out = Zeroizing::new(Vec::with_capacity(header.plain_len));
    let mut sealed_chunks = body.chunks(ENVELOPE_SEGMENT_SIZE.saturating_add(AEAD_TAG_LEN));
    for index in 0..header.segment_count {
        let sealed = sealed_chunks.next().ok_or_else(|| {
            CoreError::DecryptionFailed(format!("envelope segment {index} missing"))
        })?;
        let last = index.saturating_add(1) == header.segment_count;
        let seg_aad = build_segment_aad(header.raw, index, last, caller_aad);
        let plain = Zeroizing::new(
            cipher
                .decrypt(
                    &Nonce::from(segment_nonce(header.base_nonce, index)),
                    Payload {
                        msg: sealed,
                        aad: &seg_aad,
                    },
                )
                .map_err(|_| {
                    CoreError::DecryptionFailed(format!("segment {index} authentication failed"))
                })?,
        );
        out.extend_from_slice(&plain);
    }
    Ok(std::mem::take(&mut *out))
}

/// One subject's KEK slot: heap-pinned zeroizing key material or a permanent shred tombstone.
///
/// Boxing `Zeroizing<[u8; 32]>` on the heap ensures `HashMap` table resizes move only the 8-byte
/// heap pointer and never leave unzeroed copies of 32-byte KEKs in old bucket allocations.
pub(crate) enum KekSlot {
    Active(BoxedKey),
    Shredded,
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
                let mut kek = new_boxed_key();
                fill_random(kek.as_mut_slice())?;
                slots.insert(subject, KekSlot::Active(kek));
                Ok(())
            }
        }
    }

    /// Imports an externally managed KEK for `subject` (e.g., from an HSM export).
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject was shredded.
    pub fn import_kek(&self, subject: GlobalSubjectId, mut kek: [u8; 32]) -> Result<(), CoreError> {
        let mut boxed = new_boxed_key();
        boxed.copy_from_slice(&kek);
        kek.zeroize();

        let mut slots = self.lock()?;
        if matches!(slots.get(&subject), Some(KekSlot::Shredded)) {
            return Err(CoreError::CryptoShredded(subject));
        }
        // Replacing an existing `KekSlot::Active` drops and zeroizes the old heap-boxed key.
        drop(slots.insert(subject, KekSlot::Active(boxed)));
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
        drop(slots.insert(subject, KekSlot::Shredded));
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

    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.keyring.with_kek(subject, |kek| {
            seal_envelope_with_aad(kek, subject, plaintext, aad)
        })
    }

    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.keyring.with_kek(subject, |kek| {
            open_envelope_with_aad(kek, subject, envelope, aad)
        })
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
    use super::{
        ENVELOPE_HEADER_LEN, WARPENC_MAGIC, open_envelope_with_aad, seal_envelope_with_aad,
        segment_nonce,
    };
    use warptile_core::GlobalSubjectId;

    #[test]
    fn segment_nonces_are_unique_and_header_len_is_fixed() {
        let base = [7_u8; 12];
        assert_ne!(segment_nonce(base, 0), segment_nonce(base, 1));
        assert_eq!(segment_nonce(base, 0), base);
        assert_eq!(ENVELOPE_HEADER_LEN, 8 + 4 + 8 + 12 + 48 + 12 + 8 + 4 + 4);
        assert_eq!(&WARPENC_MAGIC, b"WARPENC1");
    }

    #[test]
    fn aad_mismatch_is_rejected() {
        let kek = [0x5A; 32];
        let subject = GlobalSubjectId(7);
        let sealed = seal_envelope_with_aad(&kek, subject, b"genomic-section", b"cs1:sec2")
            .unwrap_or_default();
        assert_eq!(
            open_envelope_with_aad(&kek, subject, &sealed, b"cs1:sec2").ok(),
            Some(b"genomic-section".to_vec())
        );
        assert!(open_envelope_with_aad(&kek, subject, &sealed, b"cs1:sec3").is_err());
        assert!(open_envelope_with_aad(&kek, subject, &sealed, b"cs9:sec2").is_err());
        assert!(open_envelope_with_aad(&kek, subject, &sealed, b"").is_err());
    }
}
