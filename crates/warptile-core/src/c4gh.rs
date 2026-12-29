//! Native GA4GH `Crypt4GH` v1 (`.c4gh`) envelope encryption and decryption.
//!
//! Implements the GA4GH `Crypt4GH` File Format Specification v1.0:
//! - Magic: `crypt4gh` (8 bytes), version `1_u32` LE, header packet count `u32` LE.
//! - Header packets using method `0` (`X25519_chacha20_ietf_poly1305`):
//!   shared secret `BLAKE2b-512(X25519(sk, pk) || recipient_pk || sender_pk)[0..32]`
//!   encrypting `[packet_type(u32=0), data_enc_method(u32=0), session_key(32)]`.
//! - Data segments of `65,536` plaintext bytes encrypted with `ChaCha20-Poly1305`
//!   framed as `nonce(12) || ciphertext || poly1305_tag(16)`.
//!
//! All private keys, shared secrets, session keys, and decrypted plaintext buffers are wrapped in
//! [`Zeroizing`]. Pure `#![forbid(unsafe_code)]` Rust.

use base64::Engine as _;
use base64::engine::general_purpose::STANDARD as B64;
use chacha20poly1305::aead::{Aead as _, KeyInit as _};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
use zeroize::Zeroizing;

pub use crate::c4gh_primitives::{blake2b_512, x25519, x25519_public_key};
use crate::error::CoreError;
use crate::wire::{WireCursor, WireWriter};

/// Official GA4GH `Crypt4GH` v1 magic bytes (`"crypt4gh"`).
pub const CRYPT4GH_MAGIC: [u8; 8] = *b"crypt4gh";
/// Official GA4GH `Crypt4GH` v1 format version.
pub const CRYPT4GH_VERSION: u32 = 1;
/// Header encryption method `0`: `X25519_chacha20_ietf_poly1305`.
pub const HEADER_METHOD_X25519_CHACHA20: u32 = 0;
/// Header packet type `0`: `Data Encryption Parameters`.
pub const PACKET_TYPE_DATA_ENC_PARAMS: u32 = 0;
/// Header packet type `1`: `Data Edit List`.
pub const PACKET_TYPE_DATA_EDIT_LIST: u32 = 1;
/// Data encryption method `0`: `chacha20_ietf_poly1305` (64-KiB segments).
pub const DATA_METHOD_CHACHA20_POLY1305: u32 = 0;
/// Plaintext segment size (`64 KiB`) per GA4GH `Crypt4GH` spec.
pub const CRYPT4GH_SEGMENT_SIZE: usize = 65_536;
/// `Crypt4GH` segment nonce length (12 bytes).
pub const CRYPT4GH_NONCE_LEN: usize = 12;
/// Poly1305 MAC tag length (16 bytes).
pub const CRYPT4GH_MAC_LEN: usize = 16;
/// Maximum permitted header packet count (`DoS` bound).
pub const MAX_C4GH_HEADER_PACKETS: u32 = 4096;
/// Maximum permitted single header packet size (`1 MiB`, `DoS` bound).
pub const MAX_C4GH_PACKET_BYTES: u32 = 1024 * 1024;

/// A `Crypt4GH` X25519 key pair (secret key zeroized on drop).
#[derive(Clone)]
pub struct C4ghKeyPair {
    secret: Zeroizing<[u8; 32]>,
    public: [u8; 32],
}

impl std::fmt::Debug for C4ghKeyPair {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("C4ghKeyPair")
            .field("public", &self.public)
            .finish_non_exhaustive()
    }
}

impl C4ghKeyPair {
    /// Generates a fresh random `X25519` key pair using OS cryptographic randomness.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if OS randomness is unavailable.
    pub fn generate() -> Result<Self, CoreError> {
        let mut sk = Zeroizing::new([0_u8; 32]);
        fill_random(sk.as_mut())?;
        Ok(Self::from_secret(*sk))
    }

    /// Constructs a key pair from a raw 32-byte `X25519` secret key.
    #[must_use]
    pub fn from_secret(secret: [u8; 32]) -> Self {
        let public = x25519_public_key(&secret);
        Self {
            secret: Zeroizing::new(secret),
            public,
        }
    }

    /// Returns the 32-byte `X25519` public key.
    #[must_use]
    pub const fn public_key(&self) -> &[u8; 32] {
        &self.public
    }

    /// Returns the 32-byte `X25519` secret key.
    #[must_use]
    pub fn secret_key(&self) -> &[u8; 32] {
        &self.secret
    }

    /// Encodes the public key in standard `-----BEGIN CRYPT4GH PUBLIC KEY-----` PEM armor.
    #[must_use]
    pub fn public_key_pem(&self) -> String {
        format!(
            "-----BEGIN CRYPT4GH PUBLIC KEY-----\n{}\n-----END CRYPT4GH PUBLIC KEY-----\n",
            B64.encode(self.public)
        )
    }
}

/// Parses a `-----BEGIN CRYPT4GH PUBLIC KEY-----` armored public key into 32 bytes.
///
/// # Errors
/// Returns [`CoreError::Codec`] if the PEM armor or base64 payload is invalid.
pub fn parse_c4gh_public_key_pem(pem: &str) -> Result<[u8; 32], CoreError> {
    let body: String = pem
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with("-----"))
        .collect();
    let raw = B64
        .decode(body.as_bytes())
        .map_err(|e| CoreError::Codec(format!("invalid Crypt4GH public key base64: {e}")))?;
    let key: [u8; 32] = raw
        .try_into()
        .map_err(|_| CoreError::Codec("Crypt4GH public key must be 32 bytes".to_owned()))?;
    Ok(key)
}

/// Parsed `Crypt4GH` v1 header containing the decrypted session keys and optional edit list.
#[derive(Clone)]
pub struct C4ghParsedHeader {
    /// Decrypted 32-byte `ChaCha20-Poly1305` data session keys (typically 1).
    pub session_keys: Vec<Zeroizing<[u8; 32]>>,
    /// Optional data edit list (`discard, keep, discard, keep, ...` byte lengths).
    pub edit_list: Option<Vec<u64>>,
    /// Total byte length of the header in the `.c4gh` stream (data segments begin here).
    pub header_byte_len: usize,
}

impl std::fmt::Debug for C4ghParsedHeader {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("C4ghParsedHeader")
            .field("session_key_count", &self.session_keys.len())
            .field("edit_list", &self.edit_list)
            .field("header_byte_len", &self.header_byte_len)
            .finish()
    }
}

/// Derives the `Crypt4GH` shared symmetric key per GA4GH spec:
/// `BLAKE2b-512(X25519(my_sk, peer_pk) || recipient_pk || sender_pk)[0..32]`.
fn derive_shared_key(
    my_sk: &[u8; 32],
    peer_pk: &[u8; 32],
    recipient_pk: &[u8; 32],
    sender_pk: &[u8; 32],
) -> Result<Zeroizing<[u8; 32]>, CoreError> {
    let dh = x25519(my_sk, peer_pk);
    // Reject all-zero low-order Curve25519 points (RFC 7748 section 6.1).
    if dh.iter().all(|&b| b == 0) {
        return Err(CoreError::DecryptionFailed(
            "Crypt4GH X25519 low-order public key rejected".to_owned(),
        ));
    }
    let mut material = Zeroizing::new([0_u8; 96]);
    if let Some(dst) = material.get_mut(0..32) {
        dst.copy_from_slice(dh.as_slice());
    }
    if let Some(dst) = material.get_mut(32..64) {
        dst.copy_from_slice(recipient_pk);
    }
    if let Some(dst) = material.get_mut(64..96) {
        dst.copy_from_slice(sender_pk);
    }
    let digest = blake2b_512(material.as_slice());
    let mut key = Zeroizing::new([0_u8; 32]);
    if let Some(src) = digest.get(0..32) {
        key.copy_from_slice(src);
    }
    Ok(key)
}

fn fill_random(buf: &mut [u8]) -> Result<(), CoreError> {
    getrandom::fill(buf).map_err(|e| CoreError::Storage(format!("OS randomness unavailable: {e}")))
}

fn aead_for(key: &[u8; 32]) -> Result<ChaCha20Poly1305, CoreError> {
    ChaCha20Poly1305::new_from_slice(key)
        .map_err(|_| CoreError::DecryptionFailed("invalid ChaCha20-Poly1305 key".to_owned()))
}

/// Builds a spec-compliant `Crypt4GH` v1 header encrypting `session_key` for every recipient in
/// `recipient_pubkeys` using `sender` (or an ephemeral sender key when `sender` is `None`).
///
/// # Errors
/// Returns [`CoreError::Codec`] if `recipient_pubkeys` is empty, or cryptographic/randomness errors.
pub fn encode_c4gh_header(
    sender: Option<&C4ghKeyPair>,
    recipient_pubkeys: &[[u8; 32]],
    session_key: &[u8; 32],
) -> Result<Vec<u8>, CoreError> {
    if recipient_pubkeys.is_empty() {
        return Err(CoreError::Codec(
            "Crypt4GH requires at least one recipient public key".to_owned(),
        ));
    }
    let packet_count =
        u32::try_from(recipient_pubkeys.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "Crypt4GH recipient count",
        })?;
    if packet_count > MAX_C4GH_HEADER_PACKETS {
        return Err(CoreError::Codec(format!(
            "Crypt4GH recipient count {packet_count} exceeds limit {MAX_C4GH_HEADER_PACKETS}"
        )));
    }
    let ephemeral = match sender {
        Some(_) => None,
        None => Some(C4ghKeyPair::generate()?),
    };
    let sender_kp = sender.or(ephemeral.as_ref()).ok_or_else(|| {
        CoreError::Storage("missing sender keypair for Crypt4GH header".to_owned())
    })?;

    // Plaintext header packet: packet_type(0) || data_enc_method(0) || session_key(32).
    let mut plain_pkt = Zeroizing::new([0_u8; 40]);
    if let Some(dst) = plain_pkt.get_mut(0..4) {
        dst.copy_from_slice(&PACKET_TYPE_DATA_ENC_PARAMS.to_le_bytes());
    }
    if let Some(dst) = plain_pkt.get_mut(4..8) {
        dst.copy_from_slice(&DATA_METHOD_CHACHA20_POLY1305.to_le_bytes());
    }
    if let Some(dst) = plain_pkt.get_mut(8..40) {
        dst.copy_from_slice(session_key);
    }

    let mut w = WireWriter::with_capacity(16 + recipient_pubkeys.len().saturating_mul(112));
    w.write_raw(&CRYPT4GH_MAGIC);
    w.write_u32(CRYPT4GH_VERSION);
    w.write_u32(packet_count);

    for recipient_pk in recipient_pubkeys {
        let shared = derive_shared_key(
            sender_kp.secret_key(),
            recipient_pk,
            recipient_pk,
            sender_kp.public_key(),
        )?;
        let mut nonce = [0_u8; CRYPT4GH_NONCE_LEN];
        fill_random(&mut nonce)?;
        let encrypted = aead_for(&shared)?
            .encrypt(&Nonce::from(nonce), plain_pkt.as_slice())
            .map_err(|_| {
                CoreError::DecryptionFailed("Crypt4GH header packet seal failed".to_owned())
            })?;
        // packet_len = 4 (len) + 4 (enc_method) + 32 (writer_pk) + 12 (nonce) + encrypted.len()
        let pkt_len =
            u32::try_from(4 + 4 + 32 + CRYPT4GH_NONCE_LEN + encrypted.len()).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "Crypt4GH header packet length",
                }
            })?;
        w.write_u32(pkt_len);
        w.write_u32(HEADER_METHOD_X25519_CHACHA20);
        w.write_raw(sender_kp.public_key());
        w.write_raw(&nonce);
        w.write_raw(&encrypted);
    }
    Ok(w.into_bytes())
}

/// Parses a `Crypt4GH` v1 header using `recipient`'s private key, returning decrypted session keys
/// and the byte offset where encrypted 64-KiB data segments begin.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::Codec`], or [`CoreError::DecryptionFailed`]
/// if no header packet can be decrypted by `recipient`.
pub fn parse_c4gh_header(
    bytes: &[u8],
    recipient: &C4ghKeyPair,
) -> Result<C4ghParsedHeader, CoreError> {
    let mut cur = WireCursor::new(bytes);
    cur.expect_magic(CRYPT4GH_MAGIC)?;
    let version = cur.read_u32()?;
    if version != CRYPT4GH_VERSION {
        return Err(CoreError::Codec(format!(
            "unsupported Crypt4GH version {version}"
        )));
    }
    let packet_count = cur.read_u32()?;
    if packet_count == 0 || packet_count > MAX_C4GH_HEADER_PACKETS {
        return Err(CoreError::Codec(format!(
            "invalid Crypt4GH header packet count {packet_count}"
        )));
    }

    let mut session_keys = Vec::new();
    let mut edit_list: Option<Vec<u64>> = None;

    for _ in 0..packet_count {
        let pkt_len = cur.read_u32()?;
        if !(4 + 4 + 32 + 12 + 16..=MAX_C4GH_PACKET_BYTES).contains(&pkt_len) {
            return Err(CoreError::Codec(format!(
                "invalid Crypt4GH header packet length {pkt_len}"
            )));
        }
        let body_len = usize::try_from(pkt_len - 4).map_err(|_| CoreError::IntegerOverflow {
            context: "Crypt4GH packet body length",
        })?;
        let body = cur.read_slice(body_len)?;
        let mut pcur = WireCursor::new(body);
        let enc_method = pcur.read_u32()?;
        if enc_method != HEADER_METHOD_X25519_CHACHA20 {
            continue;
        }
        let writer_pk = pcur.read_array::<32>()?;
        let nonce = pcur.read_array::<12>()?;
        let ciphertext = body.get(pcur.position()..).unwrap_or_default();

        let Ok(shared) = derive_shared_key(
            recipient.secret_key(),
            &writer_pk,
            recipient.public_key(),
            &writer_pk,
        ) else {
            continue;
        };
        let Ok(plain) = aead_for(&shared)?.decrypt(&Nonce::from(nonce), ciphertext) else {
            // Packet belongs to another recipient; continue checking remaining packets.
            continue;
        };
        let plain = Zeroizing::new(plain);
        let mut dcur = WireCursor::new(&plain);
        let pkt_type = dcur.read_u32()?;
        match pkt_type {
            PACKET_TYPE_DATA_ENC_PARAMS => {
                let data_method = dcur.read_u32()?;
                if data_method != DATA_METHOD_CHACHA20_POLY1305 {
                    return Err(CoreError::Codec(format!(
                        "unsupported Crypt4GH data encryption method {data_method}"
                    )));
                }
                let raw_key = dcur.read_array::<32>()?;
                session_keys.push(Zeroizing::new(raw_key));
            }
            PACKET_TYPE_DATA_EDIT_LIST => {
                let count = dcur.read_u32()?;
                let count_usize =
                    usize::try_from(count).map_err(|_| CoreError::IntegerOverflow {
                        context: "Crypt4GH edit list count",
                    })?;
                let mut lengths = Vec::with_capacity(count_usize.min(1024));
                for _ in 0..count {
                    lengths.push(dcur.read_u64()?);
                }
                edit_list = Some(lengths);
            }
            _ => {}
        }
    }

    if session_keys.is_empty() {
        return Err(CoreError::DecryptionFailed(
            "no Crypt4GH header packet decryptable by recipient key".to_owned(),
        ));
    }

    Ok(C4ghParsedHeader {
        session_keys,
        edit_list,
        header_byte_len: cur.position(),
    })
}

/// Encrypts one 64-KiB (or final shorter) `Crypt4GH` data segment using `session_key`.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `plaintext.len() > CRYPT4GH_SEGMENT_SIZE` or crypto errors.
pub fn seal_c4gh_segment(session_key: &[u8; 32], plaintext: &[u8]) -> Result<Vec<u8>, CoreError> {
    if plaintext.len() > CRYPT4GH_SEGMENT_SIZE {
        return Err(CoreError::Codec(format!(
            "Crypt4GH segment length {} exceeds {CRYPT4GH_SEGMENT_SIZE}",
            plaintext.len()
        )));
    }
    let mut nonce = [0_u8; CRYPT4GH_NONCE_LEN];
    fill_random(&mut nonce)?;
    let ciphertext = aead_for(session_key)?
        .encrypt(&Nonce::from(nonce), plaintext)
        .map_err(|_| {
            CoreError::DecryptionFailed("Crypt4GH segment encryption failed".to_owned())
        })?;
    let mut out = Vec::with_capacity(CRYPT4GH_NONCE_LEN.saturating_add(ciphertext.len()));
    out.extend_from_slice(&nonce);
    out.extend_from_slice(&ciphertext);
    Ok(out)
}

/// Decrypts one `Crypt4GH` data segment (`nonce(12) || ciphertext || tag(16)`), trying each
/// candidate `session_keys` entry.
///
/// # Errors
/// Returns [`CoreError::DecryptionFailed`] if the segment is malformed or fails authentication.
pub fn open_c4gh_segment(
    session_keys: &[Zeroizing<[u8; 32]>],
    segment: &[u8],
) -> Result<Zeroizing<Vec<u8>>, CoreError> {
    if segment.len() < CRYPT4GH_NONCE_LEN + CRYPT4GH_MAC_LEN {
        return Err(CoreError::DecryptionFailed(
            "Crypt4GH data segment shorter than nonce + Poly1305 tag".to_owned(),
        ));
    }
    let mut nonce = [0_u8; CRYPT4GH_NONCE_LEN];
    let (nonce_slice, ct) = segment.split_at(CRYPT4GH_NONCE_LEN);
    nonce.copy_from_slice(nonce_slice);
    for key in session_keys {
        if let Ok(plain) = aead_for(key)?.decrypt(&Nonce::from(nonce), ct) {
            return Ok(Zeroizing::new(plain));
        }
    }
    Err(CoreError::DecryptionFailed(
        "Crypt4GH data segment authentication failed".to_owned(),
    ))
}

/// Encrypts `plaintext` into a complete GA4GH `Crypt4GH` v1 file for `recipient_pubkeys`.
///
/// # Errors
/// Returns [`CoreError::Codec`], [`CoreError::Storage`], or [`CoreError::DecryptionFailed`].
pub fn encrypt_c4gh(
    plaintext: &[u8],
    recipient_pubkeys: &[[u8; 32]],
    sender: Option<&C4ghKeyPair>,
) -> Result<Vec<u8>, CoreError> {
    let mut session_key = Zeroizing::new([0_u8; 32]);
    fill_random(session_key.as_mut())?;
    let mut out = encode_c4gh_header(sender, recipient_pubkeys, &session_key)?;
    if plaintext.is_empty() {
        out.extend_from_slice(&seal_c4gh_segment(&session_key, &[])?);
    } else {
        for chunk in plaintext.chunks(CRYPT4GH_SEGMENT_SIZE) {
            out.extend_from_slice(&seal_c4gh_segment(&session_key, chunk)?);
        }
    }
    Ok(out)
}

/// Decrypts a complete GA4GH `Crypt4GH` v1 file using `recipient`'s private key.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::Codec`], or [`CoreError::DecryptionFailed`].
pub fn decrypt_c4gh(
    ciphertext: &[u8],
    recipient: &C4ghKeyPair,
) -> Result<Zeroizing<Vec<u8>>, CoreError> {
    let parsed = parse_c4gh_header(ciphertext, recipient)?;
    let data = ciphertext
        .get(parsed.header_byte_len..)
        .ok_or_else(|| CoreError::DecryptionFailed("Crypt4GH truncated data section".to_owned()))?;
    let cipher_seg_len = CRYPT4GH_NONCE_LEN + CRYPT4GH_SEGMENT_SIZE + CRYPT4GH_MAC_LEN;
    let mut plain = Zeroizing::new(Vec::with_capacity(data.len()));
    for seg in data.chunks(cipher_seg_len) {
        let dec = open_c4gh_segment(&parsed.session_keys, seg)?;
        plain.extend_from_slice(&dec);
    }
    if let Some(ref edits) = parsed.edit_list {
        plain = apply_edit_list(&plain, edits)?;
    }
    Ok(plain)
}

fn apply_edit_list(plain: &[u8], edits: &[u64]) -> Result<Zeroizing<Vec<u8>>, CoreError> {
    let mut out = Zeroizing::new(Vec::new());
    let mut pos = 0_usize;
    for (idx, &len_u64) in edits.iter().enumerate() {
        let len = usize::try_from(len_u64).map_err(|_| CoreError::IntegerOverflow {
            context: "Crypt4GH edit list segment length",
        })?;
        let end = pos.checked_add(len).ok_or(CoreError::IntegerOverflow {
            context: "Crypt4GH edit list offset",
        })?;
        if end > plain.len() {
            return Err(CoreError::Codec(
                "Crypt4GH edit list exceeds decrypted plaintext length".to_owned(),
            ));
        }
        // Even indices discard, odd indices keep per GA4GH Crypt4GH spec.
        if idx % 2 == 1
            && let Some(slice) = plain.get(pos..end)
        {
            out.extend_from_slice(slice);
        }
        pos = end;
    }
    // Per GA4GH Crypt4GH spec Section 3.2.2, an odd-length edit list ends on a discard entry and
    // keeps all remaining plaintext bytes through EOF.
    if edits.len() % 2 == 1
        && let Some(tail) = plain.get(pos..)
    {
        out.extend_from_slice(tail);
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn c4gh_roundtrip_multi_recipient_and_multi_segment() {
        let sender = C4ghKeyPair::generate().unwrap();
        let alice = C4ghKeyPair::generate().unwrap();
        let bob = C4ghKeyPair::generate().unwrap();
        let mallory = C4ghKeyPair::generate().unwrap();

        // 140 KiB payload (> 2 segments of 64 KiB).
        let payload: Vec<u8> = (0..140_000_usize)
            .map(|i| u8::try_from(i % 251).unwrap())
            .collect();
        let sealed = encrypt_c4gh(
            &payload,
            &[*alice.public_key(), *bob.public_key()],
            Some(&sender),
        )
        .unwrap();
        assert_eq!(&sealed[0..8], b"crypt4gh");

        assert_eq!(*decrypt_c4gh(&sealed, &alice).unwrap(), payload);
        assert_eq!(*decrypt_c4gh(&sealed, &bob).unwrap(), payload);
        assert!(decrypt_c4gh(&sealed, &mallory).is_err());

        // Tampering with ciphertext fails Poly1305 verification.
        let mut tampered = sealed.clone();
        let last = tampered.len() - 1;
        tampered[last] ^= 0x01;
        assert!(decrypt_c4gh(&tampered, &alice).is_err());
    }

    #[test]
    fn c4gh_pem_roundtrip_and_empty_payload() {
        let kp = C4ghKeyPair::generate().unwrap();
        let pem = kp.public_key_pem();
        assert_eq!(parse_c4gh_public_key_pem(&pem).unwrap(), *kp.public_key());

        let sealed = encrypt_c4gh(b"", &[*kp.public_key()], None).unwrap();
        assert_eq!(*decrypt_c4gh(&sealed, &kp).unwrap(), b"");
    }

    #[test]
    fn c4gh_odd_length_edit_list_keeps_trailing_bytes() {
        let plain = b"0123456789abcdef";
        // Discard 2 ("01"), keep 3 ("234"), discard 4 ("5678"), keep remainder ("9abcdef").
        let out = apply_edit_list(plain, &[2, 3, 4]).unwrap();
        assert_eq!(&*out, b"2349abcdef");
        // Even length: discard 2 ("01"), keep 3 ("234"), stop.
        let out_even = apply_edit_list(plain, &[2, 3]).unwrap();
        assert_eq!(&*out_even, b"234");
    }
}
