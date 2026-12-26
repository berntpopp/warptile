//! `.warp` v1 capsule data model, fixed header/footer layouts, and contig directory.

use serde::{Deserialize, Serialize};
use warptile_core::wire::{MAGIC_WARP_END_V1, MAGIC_WARP_V1, WireCursor, WireWriter};
use warptile_core::{
    ByteLen, ByteOffset, CallsetId, CapsuleVariantRecord, CatalogEpochId, ContigId, CoreError,
    GlobalSubjectId, LocusAnchor, ModalitySlot, PartitionKind, ReferenceBlockInterval,
    SpanningDeletionInterval, SubthresholdWitness,
};

use crate::header_store::CallsetProvenanceDiff;
use crate::site_calls::SiteCalls;

/// Fixed `.warp` file header length in bytes.
pub const WARP_HEADER_LEN: usize = 64;
/// Fixed `.warp` footer length in bytes.
pub const WARP_FOOTER_LEN: usize = 32;
/// Serialized [`ContigDirectoryEntry`] length in bytes.
pub const DIRECTORY_ENTRY_LEN: usize = 38;
/// Pseudo-contig grouping records anchored on pangenome graph snarls.
pub const GRAPH_CONTIG: ContigId = ContigId(u16::MAX);
/// `mode_flags` bit `0`: Quantized Biobank (`1`) vs Lossless Clinical (`0`).
pub const MODE_FLAG_QUANTIZED: u8 = 0x01;
/// `mode_flags` bit `1`: somatic partition capsule.
pub const MODE_FLAG_SOMATIC: u8 = 0x02;
/// `mode_flags` bit `2`: sections and contig directory are wrapped in `WARPENC1` AEAD envelopes.
pub const MODE_FLAG_ENCRYPTED: u8 = 0x04;
/// `mode_flags` bit `3`: section payloads are stored uncompressed without per-section Zstd
/// framing (valid only when unencrypted, e.g., for outer `.blob` v2 shared-dictionary packing).
pub const MODE_FLAG_RAW_SECTIONS: u8 = 0x08;
/// `mode_flags` bit `4`: the metadata and directory envelopes also authenticate the complete
/// 64-byte cleartext header (valid only when encrypted). Encrypted capsules without this bit use
/// the original AAD, which covers only `callset_id || section_id`.
pub const MODE_FLAG_HEADER_BOUND: u8 = 0x10;
/// Zstd compression level used for contig groups and metadata.
pub const ZSTD_LEVEL: i32 = 9;
/// Hard upper bound (`128 MiB`) on an uncompressed `.warp` section payload to prevent Zstd bombs.
pub const MAX_SECTION_BYTES: u64 = 128 * 1024 * 1024;
/// Hard upper bound (`512 MiB`) on an uncompressed assembly contig block (covers T2T `chr1`).
pub const MAX_ASSEMBLY_CONTIG_BYTES: u64 = 512 * 1024 * 1024;

/// Capsule fidelity mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CapsuleMode {
    /// Exact clinical round-trip of every stored field.
    LosslessClinical,
    /// Packed `4b-GQ + 8b-DP + 16b-VAF + 16b-LPL + GT/Phase/PASS` biobank representation.
    QuantizedBiobank,
}

/// Complete in-memory content of one immutable `.warp` callset capsule.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WarpCapsuleData {
    /// Immutable callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Catalog epoch the capsule's coordinates belong to.
    pub catalog_epoch: CatalogEpochId,
    /// Sequencing/assay modality.
    pub modality: ModalitySlot,
    /// Fidelity mode.
    pub mode: CapsuleMode,
    /// Germline vs. somatic partition.
    pub partition: PartitionKind,
    /// SHA-256 of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
    /// Per-callset header remainder.
    pub provenance: CallsetProvenanceDiff,
    /// Variant records.
    pub records: Vec<CapsuleVariantRecord>,
    /// Reblocked `<*>` reference intervals.
    pub ref_blocks: Vec<ReferenceBlockInterval>,
    /// Spanning deletion (`*`) intervals.
    pub spanning_deletions: Vec<SpanningDeletionInterval>,
    /// Sub-threshold alternate-read witnesses.
    pub witnesses: Vec<SubthresholdWitness>,
    /// Genotypes by source line, for samples of a bulk load whose lines are stored once.
    #[serde(default)]
    pub site_calls: Option<SiteCalls>,
    /// The source file declares phase sets, and the capsule is quantized. It then says that it has
    /// them. Lossless capsules always do.
    #[serde(default)]
    pub keeps_phase_sets: bool,
}

impl WarpCapsuleData {
    /// Creates an empty germline capsule with default provenance and a zero template digest.
    #[must_use]
    pub fn new(
        callset_id: CallsetId,
        subject: GlobalSubjectId,
        modality: ModalitySlot,
        mode: CapsuleMode,
    ) -> Self {
        Self {
            callset_id,
            subject,
            catalog_epoch: CatalogEpochId(0),
            modality,
            mode,
            partition: PartitionKind::GermlineDiploid,
            header_template_sha256: [0; 32],
            provenance: CallsetProvenanceDiff::default(),
            records: Vec::new(),
            ref_blocks: Vec::new(),
            spanning_deletions: Vec::new(),
            witnesses: Vec::new(),
            site_calls: None,
            keeps_phase_sets: false,
        }
    }

    /// Returns a copy with every list stably sorted by contig group (the on-disk order).
    #[must_use]
    pub fn canonicalized(&self) -> Self {
        let mut out = self.clone();
        out.records.sort_by_key(record_contig);
        out.ref_blocks.sort_by_key(|b| b.contig);
        out.spanning_deletions.sort_by_key(|s| s.contig);
        out.witnesses.sort_by_key(|w| w.contig);
        out
    }
}

/// Returns the contig group a record is stored in ([`GRAPH_CONTIG`] for graph snarls).
#[must_use]
pub fn record_contig(record: &CapsuleVariantRecord) -> ContigId {
    match &record.anchor {
        LocusAnchor::Linear { contig, .. } | LocusAnchor::RegionRepeat { contig, .. } => *contig,
        LocusAnchor::GraphSnarl { .. } => GRAPH_CONTIG,
    }
}

/// All data stored in a single seekable contig group.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CapsuleContigData {
    /// Contig identifier of the group.
    pub contig: ContigId,
    /// Variant records in on-disk order.
    pub records: Vec<CapsuleVariantRecord>,
    /// Reference block intervals.
    pub ref_blocks: Vec<ReferenceBlockInterval>,
    /// Spanning deletion intervals.
    pub spanning_deletions: Vec<SpanningDeletionInterval>,
    /// Sub-threshold witnesses.
    pub witnesses: Vec<SubthresholdWitness>,
}

impl CapsuleContigData {
    /// Creates empty data for `contig`.
    #[must_use]
    pub const fn empty(contig: ContigId) -> Self {
        Self {
            contig,
            records: Vec::new(),
            ref_blocks: Vec::new(),
            spanning_deletions: Vec::new(),
            witnesses: Vec::new(),
        }
    }
}

/// Decoded fixed 64-byte `.warp` file header.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct CapsuleHeader {
    /// Immutable callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Catalog epoch.
    pub catalog_epoch: CatalogEpochId,
    /// Modality slot.
    pub modality: ModalitySlot,
    /// Raw `mode_flags` byte.
    pub mode_flags: u8,
    /// Number of seekable contig groups.
    pub contig_count: u32,
    /// SHA-256 of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
}

impl CapsuleHeader {
    /// Returns the capsule fidelity mode encoded in `mode_flags`.
    #[must_use]
    pub const fn mode(&self) -> CapsuleMode {
        if self.mode_flags & MODE_FLAG_QUANTIZED != 0 {
            CapsuleMode::QuantizedBiobank
        } else {
            CapsuleMode::LosslessClinical
        }
    }

    /// Returns the partition encoded in `mode_flags`.
    #[must_use]
    pub const fn partition(&self) -> PartitionKind {
        if self.mode_flags & MODE_FLAG_SOMATIC != 0 {
            PartitionKind::SomaticDisjoint
        } else {
            PartitionKind::GermlineDiploid
        }
    }

    /// Returns `true` if sections are envelope-encrypted.
    #[must_use]
    pub const fn is_encrypted(&self) -> bool {
        self.mode_flags & MODE_FLAG_ENCRYPTED != 0
    }

    /// Returns `true` if sections are stored uncompressed without per-section Zstd framing.
    #[must_use]
    pub const fn is_raw_sections(&self) -> bool {
        self.mode_flags & MODE_FLAG_RAW_SECTIONS != 0
    }

    /// Returns `true` if the AEAD envelopes authenticate the complete cleartext header.
    #[must_use]
    pub const fn is_header_bound(&self) -> bool {
        self.mode_flags & MODE_FLAG_HEADER_BOUND != 0
    }

    /// Encodes the header into exactly [`WARP_HEADER_LEN`] bytes.
    #[must_use]
    pub fn encode(&self) -> Vec<u8> {
        let mut w = WireWriter::with_capacity(WARP_HEADER_LEN);
        w.write_raw(&MAGIC_WARP_V1);
        w.write_u64(self.callset_id.0);
        w.write_u64(self.subject.0);
        w.write_u16(self.catalog_epoch.0);
        w.write_u8(self.modality.as_u8());
        w.write_u8(self.mode_flags);
        w.write_u32(self.contig_count);
        w.write_raw(&self.header_template_sha256);
        w.into_bytes()
    }

    /// Decodes and validates a header from the first [`WARP_HEADER_LEN`] bytes of `bytes`.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`], [`CoreError::InvalidMagic`],
    /// [`CoreError::InvalidModality`], or [`CoreError::Codec`] for unknown or mutually
    /// exclusive flag bits (such as [`MODE_FLAG_RAW_SECTIONS`] combined with
    /// [`MODE_FLAG_ENCRYPTED`]).
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        cur.expect_magic(MAGIC_WARP_V1)?;
        let callset_id = CallsetId(cur.read_u64()?);
        let subject = GlobalSubjectId(cur.read_u64()?);
        let catalog_epoch = CatalogEpochId(cur.read_u16()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let mode_flags = cur.read_u8()?;
        let known_flags = MODE_FLAG_QUANTIZED
            | MODE_FLAG_SOMATIC
            | MODE_FLAG_ENCRYPTED
            | MODE_FLAG_RAW_SECTIONS
            | MODE_FLAG_HEADER_BOUND;
        if mode_flags & !known_flags != 0 {
            return Err(CoreError::Codec(format!(
                "unknown .warp mode_flags bits {mode_flags:#04x}"
            )));
        }
        validate_raw_and_encrypted(
            mode_flags & MODE_FLAG_RAW_SECTIONS != 0,
            mode_flags & MODE_FLAG_ENCRYPTED != 0,
        )?;
        if mode_flags & (MODE_FLAG_HEADER_BOUND | MODE_FLAG_ENCRYPTED) == MODE_FLAG_HEADER_BOUND {
            return Err(CoreError::Codec(
                "invalid .warp mode_flags: header binding requires encryption".to_owned(),
            ));
        }
        let contig_count = cur.read_u32()?;
        let header_template_sha256 = cur.read_array::<32>()?;
        Ok(Self {
            callset_id,
            subject,
            catalog_epoch,
            modality,
            mode_flags,
            contig_count,
            header_template_sha256,
        })
    }
}

/// Rejects combining [`MODE_FLAG_RAW_SECTIONS`] with [`MODE_FLAG_ENCRYPTED`].
pub(crate) fn validate_raw_and_encrypted(
    raw_sections: bool,
    encrypted: bool,
) -> Result<(), CoreError> {
    if raw_sections && encrypted {
        return Err(CoreError::Codec(
            "invalid .warp mode_flags: raw sections cannot be combined with encryption".to_owned(),
        ));
    }
    Ok(())
}

/// Directory entry locating one seekable Zstd contig group.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct ContigDirectoryEntry {
    /// Contig identifier.
    pub contig: ContigId,
    /// Variant records in the group.
    pub record_count: u32,
    /// Reference block intervals in the group.
    pub ref_block_count: u32,
    /// Spanning deletion intervals in the group.
    pub spanning_count: u32,
    /// Sub-threshold witnesses in the group.
    pub witness_count: u32,
    /// Absolute file offset of the stored (compressed, optionally encrypted) group.
    pub offset: ByteOffset,
    /// Stored group length in bytes.
    pub stored_len: ByteLen,
    /// Uncompressed group payload length in bytes.
    pub raw_len: ByteLen,
    /// IEEE CRC32 of the stored group bytes.
    pub crc32: u32,
}

impl ContigDirectoryEntry {
    pub(crate) fn encode_into(&self, w: &mut WireWriter) {
        w.write_u16(self.contig.0);
        w.write_u32(self.record_count);
        w.write_u32(self.ref_block_count);
        w.write_u32(self.spanning_count);
        w.write_u32(self.witness_count);
        w.write_u64(self.offset.0);
        w.write_u32(self.stored_len.0);
        w.write_u32(self.raw_len.0);
        w.write_u32(self.crc32);
    }

    pub(crate) fn decode_from(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        Ok(Self {
            contig: ContigId(cur.read_u16()?),
            record_count: cur.read_u32()?,
            ref_block_count: cur.read_u32()?,
            spanning_count: cur.read_u32()?,
            witness_count: cur.read_u32()?,
            offset: ByteOffset(cur.read_u64()?),
            stored_len: ByteLen(cur.read_u32()?),
            raw_len: ByteLen(cur.read_u32()?),
            crc32: cur.read_u32()?,
        })
    }
}

/// Location of the capsule-level metadata section (provenance, mode, partition).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct MetadataSection {
    /// Absolute file offset of the stored metadata section.
    pub offset: ByteOffset,
    /// Stored length in bytes.
    pub stored_len: ByteLen,
    /// Uncompressed length in bytes.
    pub raw_len: ByteLen,
    /// IEEE CRC32 of the stored bytes.
    pub crc32: u32,
}

/// Decoded fixed 32-byte `.warp` footer.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct WarpFooter {
    /// Offset of the contig directory.
    pub directory_offset: ByteOffset,
    /// Length of the contig directory.
    pub directory_len: ByteLen,
    /// Total variant records in the capsule.
    pub record_count: u32,
    /// Total reference block intervals in the capsule.
    pub ref_block_count: u32,
    /// IEEE CRC32 of every byte preceding the footer (header, sections, directory).
    pub payload_crc32: u32,
}

impl WarpFooter {
    /// Encodes the footer into exactly [`WARP_FOOTER_LEN`] bytes.
    #[must_use]
    pub fn encode(&self) -> Vec<u8> {
        let mut w = WireWriter::with_capacity(WARP_FOOTER_LEN);
        w.write_u64(self.directory_offset.0);
        w.write_u32(self.directory_len.0);
        w.write_u32(self.record_count);
        w.write_u32(self.ref_block_count);
        w.write_u32(self.payload_crc32);
        w.write_raw(&MAGIC_WARP_END_V1);
        w.into_bytes()
    }

    /// Decodes a footer from exactly [`WARP_FOOTER_LEN`] bytes.
    ///
    /// # Errors
    /// Returns [`CoreError::WireEof`] or [`CoreError::InvalidMagic`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let directory_offset = ByteOffset(cur.read_u64()?);
        let directory_len = ByteLen(cur.read_u32()?);
        let record_count = cur.read_u32()?;
        let ref_block_count = cur.read_u32()?;
        let payload_crc32 = cur.read_u32()?;
        cur.expect_magic(MAGIC_WARP_END_V1)?;
        Ok(Self {
            directory_offset,
            directory_len,
            record_count,
            ref_block_count,
            payload_crc32,
        })
    }
}

/// Converts a `usize` into a wire `u32` count/length.
pub(crate) fn wire_u32(value: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(value).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Converts a wire `u32`/`u64` into a `usize` offset.
pub(crate) fn to_usize(value: u64, context: &'static str) -> Result<usize, CoreError> {
    usize::try_from(value).map_err(|_| CoreError::IntegerOverflow { context })
}
