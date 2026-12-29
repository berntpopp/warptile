//! Compact immutable numbered MVCC catalog manifest snapshots.
//!
//! Root CAS manifests remain compact (`O(partitions)` pointers, summary counters, QC metadata,
//! and `[u8; 32]` header template digests) while bulky per-callset (`cs/`), per-subject karyotype
//! (`subj/`), per-pack (`pack/`), per-tile (`tile/`), per-stripe MVCC vector (`vec/`), and
//! per-window `.wtl.ann` annotation (`ann/`) records live in partitioned KV keys via
//! [`crate::kv::CatalogKvStore`].

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::wire::{MAGIC_MANIFEST_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AssayScope, CallabilityBand, CallsetId, CatalogEpochId, ContigId, ContigPloidyKind, CoreError,
    FieldId, GlobalSubjectId, ModalitySlot, ParIntervals, PartitionKind, SnapshotSeq,
    StorageProfile, SubjectStripeId, SuperTileId, WindowId,
};

use crate::blob_pack::CapsuleLocation;
use crate::frame::{json_err, len_u64, map_as_vec, to_usize};
use crate::lsm_summary::SummaryDeltaRef;
use crate::manifest_directory::ManifestDirectoryRoot;
use crate::memwal::WalSegmentRef;
use crate::meta_catalog::CatalogMetaRef;
use crate::model::CallsetStatus;
pub use crate::partition_pointers::PartitionPointers;
use crate::tile_parts::TilePart;

pub use crate::manifest_manager::ManifestManager;

/// Reference to one compacted `(window, stripe)` `.wtl` Super-Tile object.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StripeStateRef {
    /// Stripe.
    pub stripe: SubjectStripeId,
    /// Object key of the binary `.wtl` `SuperTile`.
    pub object_key: String,
    /// Optional companion `.wtl.col` auxiliary fidelity column object key.
    #[serde(default)]
    pub aux_column_key: Option<String>,
    /// Compaction generation.
    pub generation: u64,
    /// Highest `MemWAL` LSN folded into this `.wtl` object.
    #[serde(default)]
    pub folded_lsn: u64,
    /// `.wtl` object length in bytes.
    pub byte_len: u64,
    /// Whether `aux_column_key` carries data required for exact `AN`/`AC` queries (`band0`,
    /// `extra_somatic`, or `zero_dosage_calls`). `None` (legacy manifests) conservatively loads
    /// `aux`; `Some(false)` allows `query_locus_an` to skip `.wtl.col` completely.
    #[serde(default)]
    pub aux_needed_for_an: Option<bool>,
    /// Stored summary of the whole window, kept by one of its stripes.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub window_summary: Option<WindowSummaryRef>,
    /// Further tiles, with the data of other people, from the oldest on. See [`TilePart`].
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub parts: Vec<TilePart>,
}

/// Reference to a stored `.wsum` summary, see [`crate::WindowSummary`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct WindowSummaryRef {
    /// Object key.
    pub object_key: String,
    /// Object length in bytes.
    pub byte_len: u64,
    /// Append-only LSM delta segments folded on top of the base summary (#29).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub deltas: Vec<SummaryDeltaRef>,
}

/// Super-Tile descriptor stored under `tile/` in [`crate::kv::CatalogKvStore`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SuperTileDescriptor {
    /// Super-Tile identifier.
    pub id: SuperTileId,
    /// `.wtl` objects keyed by stripe offset within the group (`0..256`).
    #[serde(with = "map_as_vec")]
    pub stripes: BTreeMap<u16, StripeStateRef>,
}

/// Detached `FieldId` `.wtl.col` column version within one Super-Tile.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ColumnVersionRef {
    /// Single-framed `.wtl.col` (`MAGIC_COLUMN_V1`) object key.
    pub object_key: String,
    /// Monotonic column version.
    pub version: u64,
    /// Object length in bytes.
    pub byte_len: u64,
    /// `true` when the caller supplied an already-encoded `DetachedColumn` wire frame.
    #[serde(default)]
    pub raw_passthrough: bool,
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

/// Registered callset record stored under `cs/` in [`crate::kv::CatalogKvStore`].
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
    /// Capsule location in the `.blob` tier (`None` for locus-only ingests).
    #[serde(default)]
    pub location: Option<CapsuleLocation>,
    /// Lifecycle status.
    pub status: CallsetStatus,
    /// Raw 32-byte SHA-256 of the deduplicated VCF header template (never 64-byte hex `String`).
    pub header_template_sha256: Option<[u8; 32]>,
    /// [`INGEST_RULES_VERSION`] of the release that read the input (`0` if it recorded none).
    #[serde(default)]
    pub ingest_rules: u16,
}

/// Version of the rules that turn input records into stored genotypes. Increase it when a release
/// stores a genotype differently.
///
/// - `0`: releases that recorded no version. A hom-ref genotype without `GQ` or `DP` was stored as
///   not called, a deletion of one base left no inferred `*`, and the ploidy of the genotype behind
///   an inferred `*` was not recorded.
/// - `1`: every called genotype is stored as called, for each allele as on its own record.
pub const INGEST_RULES_VERSION: u16 = 1;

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
    /// Standalone Puffin blob (`PFA1`).
    Puffin {
        /// Object key.
        object_key: String,
        /// Blob length.
        byte_len: u64,
    },
}

/// Per-stripe MVCC vector, compaction generation, and folded LSN record stored under `vec/`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct StripeVectorRecord {
    /// Subject stripe.
    pub stripe: SubjectStripeId,
    /// Compaction generation (`0` before first compaction).
    pub generation: u64,
    /// Highest `MemWAL` LSN folded into `.wtl` for this stripe.
    pub folded_lsn: u64,
    /// Inline or Puffin vector storage reference.
    pub vector: VectorRef,
}

/// Reference to a co-partitioned binary `.wtl.ann` [`warptile_stripe::AlleleAnnotationTable`]
/// stored under `ann/` in [`crate::kv::CatalogKvStore`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AnnotationTableRef {
    /// Genomic or `GRAPH_CONTIG` window.
    pub window: WindowId,
    /// Object key of the binary `.wtl.ann` file.
    pub object_key: String,
    /// `.wtl.ann` byte length.
    pub byte_len: u64,
    /// Number of annotated alleles in the table.
    pub allele_count: u32,
}

/// Compact summary counters embedded in [`ManifestSnapshot`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ManifestCounts {
    /// Active callsets.
    pub active_callsets: u64,
    /// Total callsets (all statuses).
    pub total_callsets: u64,
    /// Sealed `.blob` packs.
    pub sealed_packs: u64,
    /// Stripes with MVCC vectors.
    pub stripes: u64,
    /// Super-Tiles with compacted `.wtl` objects.
    pub super_tiles: u64,
    /// Windows with persisted `.wtl.ann` annotation tables.
    pub annotated_windows: u64,
    /// Lowest [`CallsetDescriptor::ingest_rules`] of the active callsets. `0` in snapshots of
    /// releases that recorded no version.
    #[serde(default)]
    pub oldest_ingest_rules: u16,
    /// Callsets with [`CallsetStatus::Kept`].
    #[serde(default, skip_serializing_if = "is_zero")]
    pub kept_callsets: u64,
    /// Tiles of a window and stripe that have [`StripeStateRef::parts`].
    #[serde(default, skip_serializing_if = "is_zero")]
    pub divided_tiles: u64,
}

#[expect(
    clippy::trivially_copy_pass_by_ref,
    reason = "signature required by serde"
)]
const fn is_zero(count: &u64) -> bool {
    *count == 0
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
    /// Every called genotype counts, whatever its quality; filtering is opt-in.
    fn default() -> Self {
        Self {
            min_ref_band: CallabilityBand::Band1Low,
            min_dp: 0,
        }
    }
}

impl QueryPolicy {
    /// Policy counting only homozygous-reference genotypes with `GQ >= min_gq`.
    ///
    /// Reference quality is stored in bands, so only their edges (`0`, `20`, `30`) are exact.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for a threshold between band edges.
    pub fn from_min_gq(min_gq: u8) -> Result<Self, CoreError> {
        let min_ref_band = match min_gq {
            0 => CallabilityBand::Band1Low,
            20 => CallabilityBand::Band2Medium,
            30 => CallabilityBand::Band3HighPass,
            other => {
                return Err(CoreError::Codec(format!(
                    "minimum GQ {other} is not available: reference genotypes are stored in GQ \
                     bands, use 0, 20 or 30"
                )));
            }
        };
        Ok(Self {
            min_ref_band,
            min_dp: 0,
        })
    }
}

/// Compact root CAS manifest snapshot ([`MAGIC_MANIFEST_V2`]; `V1` is still readable).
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
    /// Compact inventory counters.
    pub counts: ManifestCounts,
    /// Pointers to partitioned `cs/`, `subj/`, `pack/`, `tile/`, `vec/`, and `ann/` KV records.
    pub partitions: PartitionPointers,
    /// Detached column registry.
    #[serde(with = "map_as_vec")]
    pub columns: BTreeMap<FieldId, DetachedColumnDescriptor>,
    /// Irreversibly crypto-shredded subjects.
    pub shredded_subjects: BTreeSet<GlobalSubjectId>,
    /// Assay scope per modality (unset = `FullGenome`).
    #[serde(with = "map_as_vec")]
    pub assay_scopes: BTreeMap<ModalitySlot, AssayScope>,
    /// QC state per `(window, modality)`.
    #[serde(with = "map_as_vec")]
    pub qc_states: BTreeMap<(WindowId, ModalitySlot), ModalityQcState>,
    /// Header template hash index (`[u8; 32]` SHA-256 -> entry).
    #[serde(with = "map_as_vec")]
    pub header_templates: BTreeMap<[u8; 32], HeaderTemplateEntry>,
    /// Pseudoautosomal regions.
    pub par: ParIntervals,
    /// Descriptor of the coordinate system of all alleles; empty until the first ingest, and in
    /// stores from before it was recorded.
    #[serde(default)]
    pub coord_system: String,
    /// Contig ploidy kinds (unset = `Autosome`).
    #[serde(with = "map_as_vec")]
    pub contig_kinds: BTreeMap<ContigId, ContigPloidyKind>,
    /// Durable `MemWAL` segments not yet fully folded.
    pub wal_segments: Vec<WalSegmentRef>,
    /// Highest folded `MemWAL` LSN for window-global entries (`WINDOW_GLOBAL_STRIPE`).
    pub window_global_folded_lsn: u64,
    /// Highest LSN ever assigned (recovery floor).
    pub last_lsn: u64,
    /// Next `MemWAL` segment id.
    pub next_wal_segment: u64,
    /// Locus query policy.
    pub policy: QueryPolicy,
    /// Active storage fidelity and axis-retention profile.
    #[serde(default)]
    pub storage_profile: StorageProfile,
    /// Fencing epoch of the writer that committed this snapshot (`0` for legacy stores).
    #[serde(default)]
    pub writer_epoch: u64,
    /// Random identity of the committing engine, distinguishing otherwise identical commits.
    #[serde(default)]
    pub writer_id: String,
    /// `true` while a writer may append `.wal` segments that this snapshot does not reference, so
    /// the next writer must claim the store and check the tail before committing.
    #[serde(default = "legacy_wal_open")]
    pub wal_open: bool,
    /// Unreferenced `.wal` segments of writer epochs below this are dead.
    #[serde(default)]
    pub wal_floor_epoch: u64,
    /// Optional 2-level binary manifest directory root (`< 4 KiB` even at `N = 10^9`, #29).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub directory: Option<Box<ManifestDirectoryRoot>>,
    /// Optional unified in-catalog metadata root (contigs, sharded alleles & samples, #29).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub meta_catalog: Option<Box<CatalogMetaRef>>,
}

const fn legacy_wal_open() -> bool {
    true
}

/// Magic of manifests carrying writer-fencing fields. Releases that predate fencing reject it, so
/// they cannot commit to a fenced store.
pub const MAGIC_MANIFEST_V2: [u8; 8] = *b"WMNF\x02\x00\x00\x00";
/// Manifest magic of a store with [`CallsetStatus::Kept`] callsets, which older releases do not know.
/// The layout is the same, and a store without such callsets is written as `V2`.
pub const MAGIC_MANIFEST_V3: [u8; 8] = *b"WMNF\x03\x00\x00\x00";
/// Manifest magic of a store with compact catalog pages (see `docs/spec/catalog-pages-v2.md`), which
/// older releases would overlook.
pub const MAGIC_MANIFEST_V4: [u8; 8] = *b"WMNF\x04\x00\x00\x00";
/// Manifest magic of a store with an index of the subjects, which older releases would not keep up to
/// date.
pub const MAGIC_MANIFEST_V5: [u8; 8] = *b"WMNF\x05\x00\x00\x00";
/// Manifest magic of a store with [divided tiles](StripeStateRef::parts), of which older releases would
/// read the first part only (see `docs/spec/tile-parts-v1.md`).
pub const MAGIC_MANIFEST_V6: [u8; 8] = *b"WMNF\x06\x00\x00\x00";
/// Manifest magic of a store whose tiles lie together in larger objects, which older releases cannot
/// find (see `docs/spec/packed-objects-v1.md`).
pub const MAGIC_MANIFEST_V7: [u8; 8] = *b"WMNF\x07\x00\x00\x00";
/// Manifest magic of a store with pages of the vectors of many stripes, which older releases would
/// overlook (see `docs/spec/catalog-pages-v2.md`).
pub const MAGIC_MANIFEST_V8: [u8; 8] = *b"WMNF\x08\x00\x00\x00";
/// Manifest magic of a store with a 2-level manifest directory or unified catalog metadata (#29).
pub const MAGIC_MANIFEST_V9: [u8; 8] = *b"WMNF\x09\x00\x00\x00";

impl ManifestSnapshot {
    /// Creates an empty bootstrap snapshot (`seq = 0`).
    #[must_use]
    pub fn empty(epoch: CatalogEpochId, created_at_epoch_ms: u64) -> Self {
        Self {
            seq: SnapshotSeq(0),
            parent_seq: None,
            epoch,
            created_at_epoch_ms,
            counts: ManifestCounts::default(),
            partitions: PartitionPointers::default(),
            columns: BTreeMap::new(),
            shredded_subjects: BTreeSet::new(),
            assay_scopes: BTreeMap::new(),
            qc_states: BTreeMap::new(),
            header_templates: BTreeMap::new(),
            par: ParIntervals::grch38(),
            coord_system: String::new(),
            contig_kinds: BTreeMap::new(),
            wal_segments: Vec::new(),
            window_global_folded_lsn: 0,
            last_lsn: 0,
            next_wal_segment: 0,
            policy: QueryPolicy::default(),
            storage_profile: StorageProfile::default(),
            writer_epoch: 0,
            writer_id: String::new(),
            wal_open: false,
            wal_floor_epoch: 0,
            directory: None,
            meta_catalog: None,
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

    /// Evaluates `TechMappabilityAndSitePass` for `(window, modality, pos)`; without registered QC
    /// state, non-targeted modalities pass and targeted modalities fail (no resolution pass).
    #[must_use]
    pub fn site_passes(&self, window: WindowId, modality: ModalitySlot, pos: u32) -> bool {
        self.qc_states.get(&(window, modality)).map_or_else(
            || !modality.is_targeted(),
            |state| state.passes(modality, pos),
        )
    }

    /// Exports the compact root snapshot as pretty-printed JSON.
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
        w.write_raw(if self.directory.is_some() || self.meta_catalog.is_some() {
            &MAGIC_MANIFEST_V9
        } else if !self.partitions.vectors.is_empty() {
            &MAGIC_MANIFEST_V8
        } else if self.partitions.is_packed() {
            &MAGIC_MANIFEST_V7
        } else if self.counts.divided_tiles > 0 {
            &MAGIC_MANIFEST_V6
        } else if !self.partitions.subjects.is_empty() {
            &MAGIC_MANIFEST_V5
        } else if self.partitions.is_compact() {
            &MAGIC_MANIFEST_V4
        } else if self.counts.kept_callsets > 0 {
            &MAGIC_MANIFEST_V3
        } else {
            &MAGIC_MANIFEST_V2
        });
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
        CoreError::reject_newer(MAGIC_MANIFEST_V9, bytes)?;
        let framed_len = bytes.len().checked_sub(4).ok_or(CoreError::WireEof {
            needed: 4,
            remaining: bytes.len(),
        })?;
        let framed = bytes.get(..framed_len).unwrap_or_default();
        let mut tail = WireCursor::new(bytes.get(framed_len..).unwrap_or_default());
        verify_crc32(framed, tail.read_u32()?)?;
        let mut cur = WireCursor::new(framed);
        let magic = cur.read_array::<8>()?;
        let known = [
            MAGIC_MANIFEST_V1,
            MAGIC_MANIFEST_V2,
            MAGIC_MANIFEST_V3,
            MAGIC_MANIFEST_V4,
            MAGIC_MANIFEST_V5,
            MAGIC_MANIFEST_V6,
            MAGIC_MANIFEST_V7,
            MAGIC_MANIFEST_V8,
            MAGIC_MANIFEST_V9,
        ];
        if !known.contains(&magic) {
            return Err(CoreError::unknown_magic(MAGIC_MANIFEST_V9, magic));
        }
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
        snap.header_templates.insert(
            [0xAB; 32],
            HeaderTemplateEntry {
                first_callset: CallsetId(1),
                ref_count: 3,
            },
        );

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

    #[test]
    fn legacy_manifest_and_callset_descriptor_serde_compat() {
        let snap = ManifestSnapshot::empty(CatalogEpochId(1), 1_700_000_000_000);
        let mut val: serde_json::Value = serde_json::to_value(&snap).unwrap();
        val.as_object_mut().unwrap().remove("storage_profile");
        let legacy_snap: ManifestSnapshot = serde_json::from_value(val).unwrap();
        assert_eq!(legacy_snap.storage_profile, StorageProfile::ClinicalDual);

        let bare_desc_json = r#"{
            "callset_id": 7,
            "subject": 42,
            "modality": "SrsWgs",
            "partition": "GermlineDiploid",
            "location": { "pack": 3, "slot": 11 },
            "status": "Active",
            "header_template_sha256": null
        }"#;
        let desc: CallsetDescriptor = serde_json::from_str(bare_desc_json).unwrap();
        assert_eq!(
            desc.location,
            Some(CapsuleLocation {
                pack: warptile_core::BlobPackId(3),
                slot: warptile_core::PackSlot(11),
            })
        );

        let locus_only_json = r#"{
            "callset_id": 8,
            "subject": 43,
            "modality": "SrsWgs",
            "partition": "GermlineDiploid",
            "location": null,
            "status": "Active",
            "header_template_sha256": null
        }"#;
        let locus_desc: CallsetDescriptor = serde_json::from_str(locus_only_json).unwrap();
        assert_eq!(locus_desc.location, None);

        let omitted_json = r#"{
            "callset_id": 9,
            "subject": 44,
            "modality": "SrsWgs",
            "partition": "GermlineDiploid",
            "status": "Active",
            "header_template_sha256": null
        }"#;
        let omitted_desc: CallsetDescriptor = serde_json::from_str(omitted_json).unwrap();
        assert_eq!(omitted_desc.location, None);
    }
}
