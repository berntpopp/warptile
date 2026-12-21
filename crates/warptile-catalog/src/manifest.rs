//! Immutable numbered MVCC catalog manifest snapshots.
//!
//! Binary encoding (little-endian):
//!
//! `MAGIC_MANIFEST_V1 | seq u64 | epoch u16 | reserved u16 | created_at_epoch_ms u64 |
//!  body_len u64 | body (canonical JSON) | crc32(all preceding bytes) u32`
//!
//! The fixed header fields are duplicated in the body and cross-checked on decode. Registries
//! keyed by structured identifiers are serialized as ordered `(key, value)` sequences, so
//! [`ManifestSnapshot::to_json_pretty`] is a lossless open export.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::wire::{MAGIC_MANIFEST_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleUid, AssayScope, BlobPackId, CallabilityBand, CallsetId, CatalogEpochId, ContigId,
    ContigPloidyKind, CoreError, FieldId, GlobalSubjectId, ModalitySlot, ParIntervals,
    PartitionKind, SexKaryotype, SnapshotSeq, SubjectStripeId, SuperTileId, WindowId,
};

use crate::blob_pack::{BlobPackDescriptor, CapsuleLocation};
use crate::frame::{json_err, len_u64, map_as_vec, to_usize};
use crate::memwal::WalSegmentRef;
use crate::model::{CallsetStatus, ConsequenceSet};

pub use crate::manifest_manager::ManifestManager;

/// Reference to one compacted `(window, stripe)` state object.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StripeStateRef {
    /// Stripe.
    pub stripe: SubjectStripeId,
    /// Object key of the `.wcs` state.
    pub object_key: String,
    /// Compaction generation.
    pub generation: u64,
    /// Object length in bytes.
    pub byte_len: u64,
}

/// Super-Tile descriptor: compacted state objects of up to 256 stripes in one window.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SuperTileDescriptor {
    /// Super-Tile identifier.
    pub id: SuperTileId,
    /// State objects keyed by stripe offset within the group (`0..256`).
    #[serde(with = "map_as_vec")]
    pub stripes: BTreeMap<u16, StripeStateRef>,
}

/// Detached `FieldId` column version within one Super-Tile.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ColumnVersionRef {
    /// Column object key.
    pub object_key: String,
    /// Monotonic column version.
    pub version: u64,
    /// Object length in bytes.
    pub byte_len: u64,
}

/// Detached vertical sub-column registry entry.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DetachedColumnDescriptor {
    /// Field identifier.
    pub field: FieldId,
    /// Human-readable column name (e.g., `GQ`, `CADD`).
    pub name: String,
    /// Current column object per Super-Tile.
    #[serde(with = "map_as_vec")]
    pub versions: BTreeMap<SuperTileId, ColumnVersionRef>,
}

/// Registered callset.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CallsetDescriptor {
    /// Callset.
    pub callset_id: CallsetId,
    /// Subject.
    pub subject: GlobalSubjectId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Partition.
    pub partition: PartitionKind,
    /// Capsule location.
    pub location: CapsuleLocation,
    /// Lifecycle status.
    pub status: CallsetStatus,
    /// Hex SHA-256 of the VCF header template.
    pub header_template: Option<String>,
}

/// Header template hash index entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct HeaderTemplateEntry {
    /// First callset registering the template.
    pub first_callset: CallsetId,
    /// Number of callsets referencing it.
    pub ref_count: u64,
}

/// Technology mappability, site QC, and targeted resolution state of one
/// `(WindowId, ModalitySlot)` (`TechMappabilityAndSitePass`).
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ModalityQcState {
    /// Half-open intervals where the technology cannot map reads.
    pub mappability_fail: Vec<(u32, u32)>,
    /// Positions failing site-level QC.
    pub site_fail: BTreeSet<u32>,
    /// Positions with an explicit targeted-assay resolution pass (`TargetedAmplicon`/`SnpArray`).
    pub resolution_pass: BTreeSet<u32>,
}

impl ModalityQcState {
    /// Evaluates `TechMappabilityAndSitePass` at `pos` for `modality`.
    #[must_use]
    pub fn passes(&self, modality: ModalitySlot, pos: u32) -> bool {
        let mappable = !self
            .mappability_fail
            .iter()
            .any(|&(s, e)| s <= pos && pos < e);
        let resolved = !modality.is_targeted() || self.resolution_pass.contains(&pos);
        mappable && !self.site_fail.contains(&pos) && resolved
    }
}

/// Storage reference of a serialized stripe MVCC vector.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum VectorRef {
    /// Inline bytes (`< 1 KiB` body).
    Inline {
        /// Encoded inline vector.
        bytes: Vec<u8>,
    },
    /// Standalone Puffin blob.
    Puffin {
        /// Object key.
        object_key: String,
        /// Blob length.
        byte_len: u64,
    },
}

/// Window-local allele annotation table.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct AnnotationTable {
    /// Consequences per allele.
    #[serde(with = "map_as_vec")]
    pub entries: BTreeMap<AlleleUid, ConsequenceSet>,
}

/// Locus query policy persisted with the catalog.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct QueryPolicy {
    /// Minimum reference band qualifying as `SampleRefPass`.
    pub min_ref_band: CallabilityBand,
    /// Minimum depth used when banding `0/0` records.
    pub min_dp: u32,
}

impl Default for QueryPolicy {
    fn default() -> Self {
        Self {
            min_ref_band: CallabilityBand::Band2Medium,
            min_dp: 1,
        }
    }
}

/// One immutable numbered MVCC manifest snapshot.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ManifestSnapshot {
    /// Snapshot sequence number.
    pub seq: SnapshotSeq,
    /// Parent snapshot (`None` for the bootstrap snapshot).
    pub parent_seq: Option<SnapshotSeq>,
    /// Coordinate/catalog epoch.
    pub epoch: CatalogEpochId,
    /// Commit wall-clock time (Unix epoch milliseconds).
    pub created_at_epoch_ms: u64,
    /// Compacted Super-Tile descriptors.
    #[serde(with = "map_as_vec")]
    pub super_tiles: BTreeMap<SuperTileId, SuperTileDescriptor>,
    /// Detached column registry.
    #[serde(with = "map_as_vec")]
    pub columns: BTreeMap<FieldId, DetachedColumnDescriptor>,
    /// Sealed `.blob` pack directory.
    #[serde(with = "map_as_vec")]
    pub blob_packs: BTreeMap<BlobPackId, BlobPackDescriptor>,
    /// Callset registry.
    #[serde(with = "map_as_vec")]
    pub callsets: BTreeMap<CallsetId, CallsetDescriptor>,
    /// Subject sex-karyotype registry.
    #[serde(with = "map_as_vec")]
    pub karyotypes: BTreeMap<GlobalSubjectId, SexKaryotype>,
    /// Irreversibly crypto-shredded subjects.
    pub shredded_subjects: BTreeSet<GlobalSubjectId>,
    /// Assay scope per modality (unset = `FullGenome`).
    #[serde(with = "map_as_vec")]
    pub assay_scopes: BTreeMap<ModalitySlot, AssayScope>,
    /// QC state per `(window, modality)`.
    #[serde(with = "map_as_vec")]
    pub qc_states: BTreeMap<(WindowId, ModalitySlot), ModalityQcState>,
    /// Header template hash index (hex SHA-256 -> entry).
    pub header_templates: BTreeMap<String, HeaderTemplateEntry>,
    /// Pseudoautosomal regions.
    pub par: ParIntervals,
    /// Contig ploidy kinds (unset = `Autosome`).
    #[serde(with = "map_as_vec")]
    pub contig_kinds: BTreeMap<ContigId, ContigPloidyKind>,
    /// Compaction generation per stripe.
    #[serde(with = "map_as_vec")]
    pub compaction_generations: BTreeMap<SubjectStripeId, u64>,
    /// Stripe MVCC vectors.
    #[serde(with = "map_as_vec")]
    pub stripe_vectors: BTreeMap<SubjectStripeId, VectorRef>,
    /// Durable `MemWAL` segments not yet fully folded.
    pub wal_segments: Vec<WalSegmentRef>,
    /// Highest folded `MemWAL` LSN per stripe (including the window-global pseudo-stripe).
    #[serde(with = "map_as_vec")]
    pub folded_lsn: BTreeMap<SubjectStripeId, u64>,
    /// Highest LSN ever assigned (recovery floor).
    pub last_lsn: u64,
    /// Next `MemWAL` segment id.
    pub next_wal_segment: u64,
    /// Window-local allele annotation tables.
    #[serde(with = "map_as_vec")]
    pub annotations: BTreeMap<WindowId, AnnotationTable>,
    /// Locus query policy.
    pub policy: QueryPolicy,
}

impl ManifestSnapshot {
    /// Creates an empty bootstrap snapshot (`seq = 0`).
    #[must_use]
    pub fn empty(epoch: CatalogEpochId, created_at_epoch_ms: u64) -> Self {
        Self {
            seq: SnapshotSeq(0),
            parent_seq: None,
            epoch,
            created_at_epoch_ms,
            super_tiles: BTreeMap::new(),
            columns: BTreeMap::new(),
            blob_packs: BTreeMap::new(),
            callsets: BTreeMap::new(),
            karyotypes: BTreeMap::new(),
            shredded_subjects: BTreeSet::new(),
            assay_scopes: BTreeMap::new(),
            qc_states: BTreeMap::new(),
            header_templates: BTreeMap::new(),
            par: ParIntervals::grch38(),
            contig_kinds: BTreeMap::new(),
            compaction_generations: BTreeMap::new(),
            stripe_vectors: BTreeMap::new(),
            wal_segments: Vec::new(),
            folded_lsn: BTreeMap::new(),
            last_lsn: 0,
            next_wal_segment: 0,
            annotations: BTreeMap::new(),
            policy: QueryPolicy::default(),
        }
    }

    /// Assay scope of `modality` (`FullGenome` when unset).
    #[must_use]
    pub fn assay_scope(&self, modality: ModalitySlot) -> &AssayScope {
        self.assay_scopes
            .get(&modality)
            .unwrap_or(&AssayScope::FullGenome)
    }

    /// Ploidy kind of `contig` (`Autosome` when unset).
    #[must_use]
    pub fn contig_kind(&self, contig: ContigId) -> ContigPloidyKind {
        self.contig_kinds
            .get(&contig)
            .copied()
            .unwrap_or(ContigPloidyKind::Autosome)
    }

    /// Karyotype of `subject` (`Unknown` when unset).
    #[must_use]
    pub fn karyotype(&self, subject: GlobalSubjectId) -> SexKaryotype {
        self.karyotypes
            .get(&subject)
            .copied()
            .unwrap_or(SexKaryotype::Unknown)
    }

    /// Evaluates `TechMappabilityAndSitePass` for `(window, modality, pos)`; without registered QC
    /// state, non-targeted modalities pass and targeted modalities fail (no resolution pass).
    #[must_use]
    pub fn site_passes(&self, window: WindowId, modality: ModalitySlot, pos: u32) -> bool {
        self.qc_states.get(&(window, modality)).map_or_else(
            || !modality.is_targeted(),
            |state| state.passes(modality, pos),
        )
    }

    /// Compaction generation of `stripe` (`0` if never compacted).
    #[must_use]
    pub fn generation(&self, stripe: SubjectStripeId) -> u64 {
        self.compaction_generations
            .get(&stripe)
            .copied()
            .unwrap_or(0)
    }

    /// Exports the snapshot as pretty-printed JSON.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on serialization failure.
    pub fn to_json_pretty(&self) -> Result<String, CoreError> {
        serde_json::to_string_pretty(self).map_err(|e| json_err(&e))
    }

    /// Parses a JSON export.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid JSON.
    pub fn from_json(text: &str) -> Result<Self, CoreError> {
        serde_json::from_str(text).map_err(|e| json_err(&e))
    }

    /// Encodes the CRC32-framed binary manifest.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on serialization failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let body = serde_json::to_vec(self).map_err(|e| json_err(&e))?;
        let mut w = WireWriter::with_capacity(body.len().saturating_add(48));
        w.write_raw(&MAGIC_MANIFEST_V1);
        w.write_u64(self.seq.0);
        w.write_u16(self.epoch.0);
        w.write_u16(0);
        w.write_u64(self.created_at_epoch_ms);
        w.write_u64(len_u64(body.len(), "manifest body length")?);
        w.write_raw(&body);
        let crc = w.crc32();
        w.write_u32(crc);
        Ok(w.into_bytes())
    }

    /// Decodes and verifies a binary manifest.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], [`CoreError::WireEof`],
    /// or [`CoreError::Codec`] when header and body disagree.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let framed_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
            needed: 4,
            remaining: bytes.len(),
        })?;
        let framed = bytes.get(..framed_len).unwrap_or_default();
        let mut tail = WireCursor::new(bytes.get(framed_len..).unwrap_or_default());
        verify_crc32(framed, tail.read_u32()?)?;
        let mut cur = WireCursor::new(framed);
        cur.expect_magic(MAGIC_MANIFEST_V1)?;
        let seq = cur.read_u64()?;
        let epoch = cur.read_u16()?;
        let _reserved = cur.read_u16()?;
        let created = cur.read_u64()?;
        let body_len = to_usize(cur.read_u64()?, "manifest body length")?;
        let body = cur.read_slice(body_len)?;
        if !cur.is_eof() {
            return Err(CoreError::Codec("trailing bytes in manifest".to_owned()));
        }
        let snapshot: Self = serde_json::from_slice(body).map_err(|e| json_err(&e))?;
        if snapshot.seq.0 != seq
            || snapshot.epoch.0 != epoch
            || snapshot.created_at_epoch_ms != created
        {
            return Err(CoreError::Codec(
                "manifest header disagrees with body".to_owned(),
            ));
        }
        Ok(snapshot)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn manifest_binary_crc_and_json_roundtrip() {
        let mut snap = ManifestSnapshot::empty(CatalogEpochId(2), 1_700_000_000_000);
        snap.seq = SnapshotSeq(5);
        snap.parent_seq = Some(SnapshotSeq(4));
        snap.karyotypes.insert(GlobalSubjectId(7), SexKaryotype::XY);

        let raw = snap.encode().unwrap();
        assert_eq!(ManifestSnapshot::decode(&raw).unwrap(), snap);

        let mut bad = raw;
        let mid = bad.len() / 2;
        bad[mid] ^= 0x55;
        assert!(matches!(
            ManifestSnapshot::decode(&bad),
            Err(CoreError::ChecksumMismatch { .. })
        ));

        let json = snap.to_json_pretty().unwrap();
        assert_eq!(ManifestSnapshot::from_json(&json).unwrap(), snap);
    }
}
