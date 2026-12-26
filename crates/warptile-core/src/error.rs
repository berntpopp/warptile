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

    /// The file is of a known kind, in a version that this release does not know.
    #[error(
        "this store was written by a newer Warptile; needs at least format {needs} of {} files, and \
         this release reads up to {reads}",
        String::from_utf8_lossy(kind)
    )]
    NewerFormat {
        /// First four bytes of the file, which tell its kind.
        kind: [u8; 4],
        /// Version of the file.
        needs: u32,
        /// Newest version that this release reads.
        reads: u32,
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

impl CoreError {
    /// Error for a file that starts with `actual` where `newest` is the newest known version:
    /// [`Self::NewerFormat`] if only a version number in the last four bytes is higher, and otherwise
    /// [`Self::InvalidMagic`].
    #[cold]
    #[must_use]
    pub fn unknown_magic(newest: [u8; 8], actual: [u8; 8]) -> Self {
        let split = |magic: [u8; 8]| {
            let [k0, k1, k2, k3, version @ ..] = magic;
            ([k0, k1, k2, k3], u32::from_le_bytes(version))
        };
        let ((known, reads), (kind, needs)) = (split(newest), split(actual));
        // A magic without a version number has letters there.
        let is_version = |n: u32| (1..=0xFF).contains(&n);
        if known == kind && is_version(reads) && is_version(needs) && needs > reads {
            return Self::NewerFormat { kind, needs, reads };
        }
        Self::InvalidMagic {
            expected: newest,
            actual,
        }
    }

    /// Fails if `bytes` start with a newer version than `newest`, whatever follows. To be called
    /// before a checksum whose place only the known versions define.
    ///
    /// # Errors
    /// Returns [`Self::NewerFormat`].
    pub fn reject_newer(newest: [u8; 8], bytes: &[u8]) -> Result<(), Self> {
        match bytes.first_chunk::<8>() {
            Some(actual) => match Self::unknown_magic(newest, *actual) {
                newer @ Self::NewerFormat { .. } => Err(newer),
                _ => Ok(()),
            },
            None => Ok(()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_newer_version_is_told_from_a_foreign_file() {
        let newest = *b"WMNF\x03\0\0\0";
        let newer = CoreError::unknown_magic(newest, *b"WMNF\x05\0\0\0").to_string();
        assert!(newer.contains("written by a newer Warptile"), "{newer}");
        assert!(newer.contains("at least format 5 of WMNF files"), "{newer}");
        for other in [*b"WMNX\x05\0\0\0", *b"WMNF\0\0\0\0", *b"WMNF\x05\0\0\x01"] {
            let error = CoreError::unknown_magic(newest, other);
            assert!(matches!(error, CoreError::InvalidMagic { .. }), "{error}");
        }
        // These have no version number.
        let error = CoreError::unknown_magic(*b"WARPENC1", *b"WARPEND1");
        assert!(matches!(error, CoreError::InvalidMagic { .. }));
    }
}
