//! Error types shared across all Warptile crates.

use thiserror::Error;

use crate::ids::GlobalSubjectId;

/// Unified error type for core domain, wire framing, codec, cryptographic, and storage operations.
#[derive(Debug, Error)]
pub enum CoreError {
    /// Unexpected end of buffer while decoding a wire structure.
    #[error("unexpected end of wire buffer: needed {needed} bytes, {remaining} remaining")]
    WireEof {
        /// Number of bytes required by the decoder.
        needed: usize,
        /// Number of bytes remaining in the cursor.
        remaining: usize,
    },

    /// Binary format magic header did not match the expected signature.
    #[error("invalid wire magic header: expected {expected:?}, got {actual:?}")]
    InvalidMagic {
        /// Expected magic bytes.
        expected: [u8; 8],
        /// Observed magic bytes.
        actual: [u8; 8],
    },

    /// CRC32 integrity check failed.
    #[error("checksum mismatch: expected {expected:#010x}, computed {actual:#010x}")]
    ChecksumMismatch {
        /// Stored CRC32 checksum.
        expected: u32,
        /// Computed CRC32 checksum.
        actual: u32,
    },

    /// Arithmetic or integer width conversion overflowed.
    #[error("integer overflow while computing {context}")]
    IntegerOverflow {
        /// Operation or field name that overflowed.
        context: &'static str,
    },

    /// Encountered an unrecognized `ModalitySlot` discriminant.
    #[error("invalid modality slot discriminant: {0}")]
    InvalidModality(u8),

    /// Encountered an invalid or unsupported allele representation.
    #[error("invalid allele: {0}")]
    InvalidAllele(String),

    /// Invalid `VCFv4.5` local-allele (`LAA`/`LAD`/`LPL`) encoding or global reconstruction input.
    #[error("invalid VCFv4.5 local-allele state: {0}")]
    InvalidVcf45LocalAllele(String),

    /// Subject envelope key was permanently destroyed under GDPR crypto-shredding.
    #[error("subject {0} has been crypto-shredded; envelope key destroyed")]
    CryptoShredded(GlobalSubjectId),

    /// Envelope authentication or decryption failed.
    #[error("envelope decryption failed: {0}")]
    DecryptionFailed(String),

    /// Genomic interval had `start > end` or violated window boundaries.
    #[error("invalid genomic interval: start={start}, end={end}")]
    InvalidInterval {
        /// Zero-based inclusive start coordinate.
        start: u32,
        /// Zero-based exclusive end coordinate.
        end: u32,
    },

    /// Codec encoding or decoding failure.
    #[error("codec error: {0}")]
    Codec(String),

    /// Object-store, catalog, or local I/O failure.
    #[error("storage error: {0}")]
    Storage(String),

    /// Malformed or unsupported varint encoding.
    #[error("invalid LEB128 varint encoding (exceeded 64-bit limit)")]
    InvalidVarint,

    /// Requested record, capsule, or snapshot was not found.
    #[error("not found: {0}")]
    NotFound(String),

    /// Optimistic concurrency compare-and-swap conflict on catalog manifest.
    #[error("manifest CAS conflict: expected sequence {expected}, found {actual}")]
    CasConflict {
        /// Expected manifest sequence number.
        expected: u64,
        /// Actual observed sequence number.
        actual: u64,
    },
}
