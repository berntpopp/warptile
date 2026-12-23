//! Trait boundaries for *de novo* assembly capsules and `Crypt4GH`-compatible envelope crypto.

use serde::{Deserialize, Serialize};

use crate::error::CoreError;
use crate::ids::GlobalSubjectId;
use crate::records::{CapsuleVariantRecord, SpanningDeletionInterval};

/// One `ragc`-style compressed contig block inside an [`AssemblyCapsule`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CompressedContigBlock {
    /// Assembly contig name (e.g., `hap1#chr1#0`).
    pub contig_name: String,
    /// Uncompressed contig length in base pairs.
    pub uncompressed_len: u64,
    /// Zstd-compressed sequence bytes.
    pub zstd_payload: Vec<u8>,
}

/// Haploid assembly callability state emitted by `Flagger` or `Merqury` QV diagnostics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[repr(u8)]
pub enum FlaggerState {
    /// Reliable haploid assembly interval (callable).
    Callable = 0,
    /// Collapsed repeat region (uncallable).
    Collapsed = 1,
    /// Duplicated assembly artifact (uncallable).
    Duplicated = 2,
    /// Erroneous switch/base region (uncallable).
    Erroneous = 3,
}

/// One half-open `[start_0based, end_0based_excl)` haploid `Flagger`/`Merqury` QV interval.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct HaploidQvInterval {
    /// Reference contig name.
    pub contig_name: String,
    /// Inclusive 0-based start coordinate.
    pub start_0based: u32,
    /// Exclusive 0-based end coordinate.
    pub end_0based_excl: u32,
    /// Phred-scaled Merqury consensus quality value (`QV`).
    pub merqury_qv: u8,
    /// `Flagger` structural reliability state.
    pub flagger_state: FlaggerState,
}

impl HaploidQvInterval {
    /// Returns `true` if the interval is structurally reliable and meets `min_qv`.
    #[must_use]
    pub const fn is_callable(&self, min_qv: u8) -> bool {
        matches!(self.flagger_state, FlaggerState::Callable) && self.merqury_qv >= min_qv
    }
}

/// Trait boundary for phased *de novo* assembly capsules (`ragc` contigs + `GAF`/`PAF` projection).
pub trait AssemblyCapsule: Send + Sync {
    /// Returns the haplotype label (e.g., `hap1`, `hap2`).
    fn haplotype_name(&self) -> &str;

    /// Returns all `ragc`-style compressed contig blocks.
    fn contig_blocks(&self) -> &[CompressedContigBlock];

    /// Projects `GAF`/`PAF` alignments into linear/graph variant records and spanning deletions.
    ///
    /// # Errors
    /// Returns [`CoreError`] if CIGAR projection or sequence lookup fails.
    fn project_variants(
        &self,
    ) -> Result<(Vec<CapsuleVariantRecord>, Vec<SpanningDeletionInterval>), CoreError>;

    /// Returns haploid `Flagger`/`Merqury` QV callability intervals.
    fn flagger_qv_intervals(&self) -> &[HaploidQvInterval];
}

/// Trait boundary for `Crypt4GH`-compatible envelope DEK encryption and GDPR crypto-shredding.
pub trait EnvelopeCryptor: Send + Sync {
    /// Encrypts `plaintext` under a freshly wrapped per-capsule DEK for `subject`.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject KEK was destroyed or encryption fails.
    fn encrypt(&self, subject: GlobalSubjectId, plaintext: &[u8]) -> Result<Vec<u8>, CoreError>;

    /// Decrypts `envelope` using the subject's KEK.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] or [`CoreError::DecryptionFailed`] if unavailable.
    fn decrypt(&self, subject: GlobalSubjectId, envelope: &[u8]) -> Result<Vec<u8>, CoreError>;

    /// Encrypts `plaintext` with explicit Additional Authenticated Data (e.g. `(callset_id, section_id)`).
    ///
    /// Default implementations fall back to [`Self::encrypt`]; production implementations should
    /// bind `aad` into the AEAD tag to prevent cross-section / cross-callset ciphertext splicing.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if the subject KEK was destroyed or encryption fails.
    fn encrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        plaintext: &[u8],
        _aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.encrypt(subject, plaintext)
    }

    /// Decrypts `envelope` verifying explicit Additional Authenticated Data `aad`.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] or [`CoreError::DecryptionFailed`] if unavailable
    /// or if `aad` does not match.
    fn decrypt_with_aad(
        &self,
        subject: GlobalSubjectId,
        envelope: &[u8],
        _aad: &[u8],
    ) -> Result<Vec<u8>, CoreError> {
        self.decrypt(subject, envelope)
    }

    /// Permanently destroys the subject's key-encryption key (instant GDPR crypto-shredding).
    ///
    /// # Errors
    /// Returns [`CoreError`] if key destruction fails.
    fn shred_subject(&self, subject: GlobalSubjectId) -> Result<(), CoreError>;

    /// Returns `true` if `subject`'s key has been permanently shredded.
    fn is_shredded(&self, subject: GlobalSubjectId) -> bool;

    /// Pre-provisions active KEKs for a batch of subjects in one atomic persistence operation,
    /// eliminating per-subject lock contention and repeated `fsync` storms during bulk ingest.
    ///
    /// Returns the number of newly provisioned subjects. Default implementations are a no-op.
    ///
    /// # Errors
    /// Returns [`CoreError::CryptoShredded`] if any subject was permanently shredded, or
    /// [`CoreError::Storage`] on keyring persistence errors.
    fn provision_subjects_batch(&self, _subjects: &[GlobalSubjectId]) -> Result<usize, CoreError> {
        Ok(0)
    }
}

/// Storage fidelity and axis-retention profile for a Warptile store or ingest batch.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum StorageProfile {
    /// Dual-axis Lossless Clinical mode: encrypted Axis 1 `.warp`/`.blob` capsules plus Axis 2+3
    /// `.wtl` Super-Tiles and exact `.wtl.col` sidecars.
    #[default]
    ClinicalDual,
    /// Dual-axis Quantized Biobank mode: quantized Axis 1 `.warp`/`.blob` v2 dictionary packs plus
    /// Axis 2+3 `.wtl` Super-Tiles and `.wtl.col` sidecars.
    BiobankDual,
    /// `bcftools`-equivalent locus-major mode: skips Axis 1 `.blob` capsule packs while preserving
    /// full Axis 2+3 `.wtl` Super-Tiles, 4-band BSI callability, and `.wtl.col` quality attributes.
    LocusBcf,
    /// `PLINK 2`-equivalent locus-major GT-only mode: skips Axis 1 `.blob` packs and `.wtl.col`
    /// sidecars, keeping Axis 2+3 `.wtl` genotypes, phase, and callability masks.
    LocusGt,
}

impl StorageProfile {
    /// Returns `true` if Axis 1 `.warp`/`.blob` sample-major capsules are retained.
    #[must_use]
    pub const fn has_axis1_capsules(self) -> bool {
        matches!(self, Self::ClinicalDual | Self::BiobankDual)
    }

    /// Returns `true` if detached `.wtl.col` exact-call attribute sidecars should be materialized.
    #[must_use]
    pub const fn has_aux_column(self) -> bool {
        !matches!(self, Self::LocusGt)
    }

    /// Returns `true` if this profile stores only locus-major Axis 2+3 hardcalls and callability.
    #[must_use]
    pub const fn is_gt_only(self) -> bool {
        matches!(self, Self::LocusGt)
    }

    /// Returns `true` if this profile skips Axis 1 `.blob` packs (`LocusBcf` or `LocusGt`).
    #[must_use]
    pub const fn is_locus_only(self) -> bool {
        !self.has_axis1_capsules()
    }

    /// Canonical kebab-case CLI/JSON identifier.
    #[must_use]
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::ClinicalDual => "clinical-dual",
            Self::BiobankDual => "biobank-dual",
            Self::LocusBcf => "locus-bcf",
            Self::LocusGt => "locus-gt",
        }
    }
}
