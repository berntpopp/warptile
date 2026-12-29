//! Unified in-catalog metadata types (`contigs`, sharded `alleles`, sharded `samples`) committed
//! atomically inside the single MVCC root [`crate::ManifestSnapshot`] (#29).
//!
//! KV persistence and encrypted `WCSP` page I/O live in `meta_catalog_io.rs`.

#[path = "meta_catalog_io.rs"]
mod io;

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::seqcol::{
    SeqColComparison, SeqColContig, SeqColLevel1, SeqColMetadata, compare_shared_contigs,
};
use warptile_core::{
    AlleleUid, ContigId, ContigPloidyKind, CoreError, GlobalSubjectId, SubjectStripeId, WindowId,
};

use crate::allele_pages::{CatalogAlleleRecord, CatalogSampleRecord};
use crate::frame::{MAGIC_KV_PARTITION_V1, decode_json_frame, encode_json_frame, map_as_vec};
use crate::tile_pages::WindowPageId;

pub use io::{
    CATALOG_SAMPLE_META_KEY_SUBJECT, collect_all_meta_keys, load_alleles_in_window,
    load_alleles_in_windows, load_contigs, load_samples_in_stripe, persist_staged_meta,
};

/// Contig metadata entry stored in [`CatalogContigRegistry`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogContigEntry {
    /// Numeric catalog contig identifier.
    pub id: ContigId,
    /// Primary contig name (e.g. `"chr1"` or `"1"`).
    pub name: String,
    /// Contig length in bases, if declared.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length: Option<u64>,
    /// Ploidy classification (`Autosome`, `ChrX`, `ChrY`, `Mitochondrial`).
    #[serde(default = "default_autosome")]
    pub ploidy: ContigPloidyKind,
}

const fn default_autosome() -> ContigPloidyKind {
    ContigPloidyKind::Autosome
}

/// Bidirectional contig registry persisted inside the catalog KV store.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogContigRegistry {
    /// Contigs indexed by [`ContigId`].
    #[serde(with = "map_as_vec")]
    pub entries: BTreeMap<ContigId, CatalogContigEntry>,
    /// Optional GA4GH `seqcol` Level-1 RFC-8785 digests recorded when `--reference` was supplied.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub seqcol: Option<SeqColLevel1>,
    /// Optional per-contig Refget `SQ.<sha512t24u>` digests stored as reference metadata.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub contig_digests: BTreeMap<ContigId, String>,
}

impl CatalogContigRegistry {
    /// Registers or updates a contig entry, preserving any existing `length` when `entry.length`
    /// is `None`, and rejecting conflicting ID/name/alias reassignments with
    /// [`CoreError::CasConflict`].
    ///
    /// # Errors
    /// Returns [`CoreError::CasConflict`] if `entry` conflicts with an existing contig ID or alias.
    pub fn upsert_checked(&mut self, mut entry: CatalogContigEntry) -> Result<(), CoreError> {
        if let Some(existing) = self.entries.get(&entry.id) {
            if !same_contig_identity(&existing.name, &entry.name) {
                return Err(CoreError::CasConflict {
                    expected: u64::from(existing.id.0),
                    actual: u64::from(entry.id.0),
                });
            }
            if entry.length.is_none() {
                entry.length = existing.length;
            }
        }
        if let Some(other) = self
            .entries
            .values()
            .find(|e| e.id != entry.id && same_contig_identity(&e.name, &entry.name))
        {
            return Err(CoreError::CasConflict {
                expected: u64::from(other.id.0),
                actual: u64::from(entry.id.0),
            });
        }
        self.entries.insert(entry.id, entry);
        Ok(())
    }

    /// Resolves a contig name (including `1 <-> chr1`, `X <-> chrX`, `Y <-> chrY`, `MT <-> chrM`
    /// aliasing) to its [`ContigId`].
    #[must_use]
    pub fn id_of(&self, name: &str) -> Option<ContigId> {
        if let Some(entry) = self.entries.values().find(|e| e.name == name) {
            return Some(entry.id);
        }
        let target = normalize_human_alias(name)?;
        self.entries
            .values()
            .find(|e| normalize_human_alias(&e.name) == Some(target))
            .map(|e| e.id)
    }

    /// Resolves a [`ContigId`] to its primary contig name.
    #[must_use]
    pub fn name_of(&self, id: ContigId) -> Option<&str> {
        self.entries.get(&id).map(|e| e.name.as_str())
    }

    /// Attaches GA4GH `seqcol` Level-1 metadata and per-contig `SQ.*` digests to matching contigs
    /// (strictly metadata; NEVER alters `AlleleUid` or `CoordSystemDigest`), returning the
    /// shared-contig `(length, SQ.*)` verification result (including NCBI `chrY` PAR-masking
    /// warnings).
    pub fn apply_seqcol(&mut self, incoming: &SeqColMetadata) -> SeqColComparison {
        let existing: Vec<SeqColContig> = self
            .entries
            .values()
            .filter_map(|e| {
                Some(SeqColContig {
                    name: e.name.clone(),
                    length: e.length?,
                    sequence_digest: self.contig_digests.get(&e.id)?.clone(),
                })
            })
            .collect();
        let cmp = compare_shared_contigs(&existing, &incoming.contigs);
        for c in &incoming.contigs {
            if let Some(cid) = self.id_of(&c.name) {
                if let Some(entry) = self.entries.get_mut(&cid)
                    && entry.length.is_none()
                {
                    entry.length = Some(c.length);
                }
                self.contig_digests
                    .entry(cid)
                    .or_insert_with(|| c.sequence_digest.clone());
            }
        }
        if self.seqcol.is_none() {
            self.seqcol = Some(incoming.level1.clone());
        }
        cmp
    }

    /// Encodes the registry into a CRC32-verified KV frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on serialization failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        encode_json_frame(MAGIC_KV_PARTITION_V1, self)
    }

    /// Decodes a registry frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        decode_json_frame(MAGIC_KV_PARTITION_V1, bytes)
    }
}

/// Compact root pointer block for unified in-catalog metadata embedded in [`crate::ManifestSnapshot`].
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogMetaRef {
    /// KV key of the serialized [`CatalogContigRegistry`].
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub contigs_key: Option<String>,
    /// L1 directory shards (`contig_id -> WindowDirShard KV key`) pointing to `WALP` allele pages.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub allele_l1_shards: BTreeMap<u32, String>,
    /// L1 directory shards (`stripe >> 8 -> U64DirShard KV key`) pointing to `WCSP` sample pages.
    #[serde(
        default,
        with = "map_as_vec",
        skip_serializing_if = "BTreeMap::is_empty"
    )]
    pub sample_l1_shards: BTreeMap<u32, String>,
    /// Total distinct alleles registered across all `WALP` pages.
    #[serde(default)]
    pub total_alleles: u64,
    /// Total samples registered across all `WCSP` pages.
    #[serde(default)]
    pub total_samples: u64,
    /// Whether `WCSP` sample pages are AEAD-encrypted with the store [`warptile_core::EnvelopeCryptor`].
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub samples_encrypted: bool,
}

impl CatalogMetaRef {
    /// Returns `true` when no metadata objects are referenced yet.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs_key.is_none()
            && self.allele_l1_shards.is_empty()
            && self.sample_l1_shards.is_empty()
    }

    /// Iterates over all top-level KV keys referenced directly by this root (contigs + L1 shards).
    pub fn direct_keys(&self) -> impl Iterator<Item = &str> {
        self.contigs_key
            .as_deref()
            .into_iter()
            .chain(self.allele_l1_shards.values().map(String::as_str))
            .chain(self.sample_l1_shards.values().map(String::as_str))
    }
}

/// Staged in-memory metadata mutations awaiting atomic commit inside [`crate::WarptileEngine::flush`].
#[derive(Debug, Clone, Default)]
pub struct StagedCatalogMeta {
    /// Dirty contig entries to merge into [`CatalogContigRegistry`].
    pub contigs: BTreeMap<ContigId, CatalogContigEntry>,
    /// Newly added alleles grouped by their `256`-window [`WindowPageId`].
    pub added_alleles: BTreeMap<WindowPageId, Vec<CatalogAlleleRecord>>,
    /// Pruned/removed alleles grouped by `256`-window [`WindowPageId`] then [`WindowId`].
    pub removed_alleles: BTreeMap<WindowPageId, BTreeMap<WindowId, BTreeSet<AlleleUid>>>,
    /// Last-write-wins per-subject sample changes (`Some(rec)` = upsert, `None` = remove).
    pub sample_changes:
        BTreeMap<SubjectStripeId, BTreeMap<GlobalSubjectId, Option<CatalogSampleRecord>>>,
    /// Optional per-page uncompressed byte budget for `WALP` page splitting (defaults to `64 MiB`).
    pub max_allele_page_bytes: Option<usize>,
}

impl StagedCatalogMeta {
    /// Returns `true` when no metadata mutations are staged.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.contigs.is_empty()
            && self.added_alleles.is_empty()
            && self.removed_alleles.is_empty()
            && self.sample_changes.is_empty()
    }

    /// Clears all staged mutations after a successful commit (preserving configured budget).
    pub fn clear(&mut self) {
        let budget = self.max_allele_page_bytes;
        *self = Self {
            max_allele_page_bytes: budget,
            ..Self::default()
        };
    }
}

fn same_contig_identity(a: &str, b: &str) -> bool {
    a == b
        || (normalize_human_alias(a).is_some()
            && normalize_human_alias(a) == normalize_human_alias(b))
}

fn normalize_human_alias(name: &str) -> Option<u8> {
    let bare = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    if let Ok(n) = bare.parse::<u8>()
        && (1..=22).contains(&n)
    {
        return Some(n);
    }
    match bare.to_ascii_uppercase().as_str() {
        "X" => Some(23),
        "Y" => Some(24),
        "M" | "MT" => Some(25),
        _ => None,
    }
}
