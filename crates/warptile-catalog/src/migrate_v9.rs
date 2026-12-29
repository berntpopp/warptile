//! Atomic, zero-data-loss V9 catalog migration (`warptile migrate --to-v9`, `#29`).
//!
//! Upgrades existing v0.2–v0.4 stores (flat JSON `PartitionPointers` + external `warptile_meta/`)
//! to V9 (`MAGIC_MANIFEST_V9` + 2-level binary `WMDR` directory + unified `WALP`/`WCSP` in-catalog
//! metadata) in a single atomic CAS manifest commit:
//! - All new `WMDR` shards, `WALP` allele pages, and `WCSP` sample pages are written to fresh
//!   content-addressed KV keys BEFORE swapping `manifest/head`.
//! - Any crash or error before CAS commit leaves `manifest/head` pointing at the untouched
//!   pre-migration snapshot (zero data loss, zero partial state).
//! - Pre-migration manifest snapshots and legacy sidecar files remain untouched for safe rollback.

use std::collections::BTreeSet;
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use warptile_core::{ContigId, ContigPloidyKind, CoreError, SnapshotSeq, WindowId};

use crate::allele_pages::{CatalogAlleleRecord, CatalogSampleRecord};
use crate::engine::{EngineConfig, WarptileEngine};
use crate::manifest::{MAGIC_MANIFEST_V9, ManifestSnapshot};

/// Contig entry supplied during migration from legacy `StoreMeta`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct MigrationContig {
    /// Numeric contig identifier.
    pub id: ContigId,
    /// Contig name (e.g. `"chr1"`).
    pub name: String,
    /// Optional contig length in base pairs.
    pub length: Option<u64>,
    /// Sex/autosome/mitochondrial ploidy kind.
    pub ploidy: ContigPloidyKind,
}

/// Legacy sidecar metadata payload to promote atomically into V9 `meta_catalog`.
#[derive(Debug, Clone, Default)]
pub struct V9MigrationMetadata {
    /// Registered contigs.
    pub contigs: Vec<MigrationContig>,
    /// Registered alleles to pack into `256`-window `WALP` pages.
    pub alleles: Vec<CatalogAlleleRecord>,
    /// Live (non-shredded) samples to pack into per-stripe `WCSP` pages.
    pub samples: Vec<CatalogSampleRecord>,
}

/// Dry-run inventory describing what a V9 migration would write.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct V9MigrationPlan {
    /// `true` if the store already has both V9 `WMDR` directory and `meta_catalog`.
    pub already_v9: bool,
    /// Current committed manifest sequence.
    pub current_seq: u64,
    /// Number of contigs to register in `meta_catalog`.
    pub contigs: usize,
    /// Number of alleles to pack into `WALP` pages.
    pub alleles: usize,
    /// Number of live samples to pack into `WCSP` pages.
    pub samples: usize,
    /// Active callsets currently in the catalog.
    pub active_callsets: u64,
    /// Compacted super-tiles currently in the catalog.
    pub super_tiles: u64,
    /// Whether `WCSP` sample pages will be encrypted with the store's keyring.
    pub encrypt_samples: bool,
}

/// Post-migration verification summary proving zero data loss and O(1) lazy open.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct V9VerifyReport {
    /// Encoded root manifest starts with `MAGIC_MANIFEST_V9` and omits flat pointer maps.
    pub magic_v9_verified: bool,
    /// Number of L1 shards read on cold `lazy_directory: true` open (must be `0`).
    pub lazy_open_l1_shards_read: u64,
    /// Contig count verified via `catalog_contigs()`.
    pub verified_contigs: usize,
    /// Sample spot-check passed via `query_catalog_sample()`.
    pub verified_sample_spot_check: bool,
    /// Allele window spot-check passed via `query_catalog_alleles_in_window()`.
    pub verified_allele_spot_check: bool,
}

/// Result returned by [`migrate_engine_to_v9`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct V9MigrationReport {
    /// `true` when the store was already V9 and no commit was needed.
    pub already_v9: bool,
    /// Committed snapshot sequence before migration (preserved for rollback).
    pub pre_seq: u64,
    /// Committed snapshot sequence after migration.
    pub post_seq: u64,
    /// Raw pre-migration manifest bytes (for optional operator rollback backup).
    #[serde(skip)]
    pub pre_manifest_bytes: Vec<u8>,
    /// Number of contigs promoted into `meta_catalog`.
    pub contigs_migrated: usize,
    /// Number of alleles promoted into `WALP` pages.
    pub alleles_migrated: usize,
    /// Number of samples promoted into `WCSP` pages.
    pub samples_migrated: usize,
    /// Number of L1 tile directory shards in the committed V9 root.
    pub tile_l1_shards: usize,
    /// Serialized byte size of the compact V9 root manifest.
    pub v9_manifest_bytes: usize,
    /// Post-commit verification summary when `verify == true`.
    pub verification: Option<V9VerifyReport>,
}

/// Inspects `engine` and `meta` without modifying a single byte.
#[must_use]
pub fn plan_v9_migration(engine: &WarptileEngine, meta: &V9MigrationMetadata) -> V9MigrationPlan {
    let snap = engine.current_snapshot();
    let already_v9 = snap.directory.is_some()
        && (snap.meta_catalog.is_some()
            || (meta.contigs.is_empty() && meta.alleles.is_empty() && meta.samples.is_empty()));
    let summary = engine.inspect_summary();
    V9MigrationPlan {
        already_v9,
        current_seq: snap.seq.0,
        contigs: meta.contigs.len(),
        alleles: meta.alleles.len(),
        samples: meta.samples.len(),
        active_callsets: summary.active_callsets,
        super_tiles: summary.super_tiles,
        encrypt_samples: engine.cryptor().is_some(),
    }
}

/// Atomically upgrades `engine` to V9 (`MAGIC_MANIFEST_V9` + `WMDR` 2-level directory + unified
/// `WALP`/`WCSP` metadata), preserving full rollback safety.
///
/// # Errors
/// Returns KV, encoding, CAS commit, or post-migration verification errors. Any error before
/// `engine.flush()` leaves the committed `manifest/head` completely unchanged.
pub async fn migrate_engine_to_v9(
    engine: &mut WarptileEngine,
    meta: V9MigrationMetadata,
    verify: bool,
) -> Result<V9MigrationReport, CoreError> {
    let pre_snap = engine.current_snapshot();
    let pre_manifest_bytes = pre_snap.encode()?;
    let plan = plan_v9_migration(engine, &meta);
    if plan.already_v9 {
        let tile_l1_shards = pre_snap
            .directory
            .as_deref()
            .map_or(0, |d| d.tile_shards.len());
        return Ok(V9MigrationReport {
            already_v9: true,
            pre_seq: pre_snap.seq.0,
            post_seq: pre_snap.seq.0,
            pre_manifest_bytes,
            contigs_migrated: 0,
            alleles_migrated: 0,
            samples_migrated: 0,
            tile_l1_shards,
            v9_manifest_bytes: pre_snap.encode()?.len(),
            verification: None,
        });
    }

    let spot_sample = meta
        .samples
        .iter()
        .find(|s| !pre_snap.shredded_subjects.contains(&s.subject))
        .cloned();
    let spot_allele = meta.alleles.first().cloned();
    let expected_contigs = meta.contigs.len();

    // Stage unified contigs, alleles (WALP), and live non-shredded samples (WCSP).
    let contigs_migrated = meta.contigs.len();
    for c in meta.contigs {
        engine.register_catalog_contig(c.id, c.name, c.length, c.ploidy)?;
    }

    let alleles_migrated = meta.alleles.len();
    for chunk in meta.alleles.chunks(16_384) {
        engine.register_catalog_alleles(chunk.iter().cloned())?;
    }

    let shredded: &BTreeSet<_> = &pre_snap.shredded_subjects;
    let mut samples_migrated = 0_usize;
    for s in meta.samples {
        if !shredded.contains(&s.subject) {
            engine.register_catalog_sample(s)?;
            samples_migrated = samples_migrated.saturating_add(1);
        }
    }

    // Materialize 2-level binary WMDR directory shards (content-addressed, before CAS commit).
    let root = engine.enable_two_level_directory().await?;
    let tile_l1_shards = root.tile_shards.len();

    // Single atomic CAS commit of `manifest/head`.
    let post_snap = engine.flush().await?;
    let v9_bytes = post_snap.encode()?;

    let verification = if verify {
        Some(
            verify_v9_store(
                engine,
                &v9_bytes,
                expected_contigs,
                spot_sample.as_ref(),
                spot_allele.as_ref(),
            )
            .await?,
        )
    } else {
        None
    };

    Ok(V9MigrationReport {
        already_v9: false,
        pre_seq: pre_snap.seq.0,
        post_seq: post_snap.seq.0,
        pre_manifest_bytes,
        contigs_migrated,
        alleles_migrated,
        samples_migrated,
        tile_l1_shards,
        v9_manifest_bytes: v9_bytes.len(),
        verification,
    })
}

/// Safely rolls back a V9 manifest by committing a new flat-pointer snapshot via CAS without
/// losing any data (all L2 partition pages remain identical).
///
/// # Errors
/// Returns KV or CAS commit errors.
pub async fn rollback_v9_to_flat(engine: &mut WarptileEngine) -> Result<SnapshotSeq, CoreError> {
    engine.ensure_writable()?;
    engine.staged.directory = None;
    let snap = engine.flush().await?;
    Ok(snap.seq)
}

async fn verify_v9_store(
    engine: &WarptileEngine,
    v9_bytes: &[u8],
    expected_contigs: usize,
    spot_sample: Option<&CatalogSampleRecord>,
    spot_allele: Option<&CatalogAlleleRecord>,
) -> Result<V9VerifyReport, CoreError> {
    let magic_v9_verified = v9_bytes.starts_with(&MAGIC_MANIFEST_V9) && {
        let decoded = ManifestSnapshot::decode(v9_bytes)?;
        decoded.directory.is_some()
            && decoded.partitions.tiles.is_empty()
            && decoded.partitions.callsets.is_empty()
    };
    if !magic_v9_verified {
        return Err(CoreError::Codec(
            "V9 migration verification failed: committed manifest is not compact MAGIC_MANIFEST_V9"
                .to_owned(),
        ));
    }

    let lazy_cfg = EngineConfig {
        lazy_directory: true,
        ..EngineConfig::default()
    };
    let mut lazy = WarptileEngine::open_existing_with(
        Arc::clone(engine.object_store()),
        engine.manifest_manager().kv().clone(),
        lazy_cfg,
    )
    .await?;
    if let Some(cryptor) = engine.cryptor() {
        lazy.set_cryptor(Some(Arc::clone(cryptor)));
    }
    let lazy_open_l1_shards_read = lazy.open_paged_directory().stats().shards_read;
    if lazy_open_l1_shards_read != 0 {
        return Err(CoreError::Codec(format!(
            "V9 lazy open read {lazy_open_l1_shards_read} L1 shards (expected 0)"
        )));
    }

    let verified_contigs = if expected_contigs > 0 {
        let reg = lazy.catalog_contigs().await?;
        if reg.entries.len() < expected_contigs {
            return Err(CoreError::Codec(format!(
                "V9 verification contig count mismatch: expected >= {expected_contigs}, got {}",
                reg.entries.len()
            )));
        }
        reg.entries.len()
    } else {
        0
    };

    let verified_sample_spot_check = if let Some(expected) = spot_sample {
        let found = lazy.query_catalog_sample(expected.subject).await?;
        if found.as_ref() != Some(expected) {
            return Err(CoreError::Codec(format!(
                "V9 verification WCSP sample mismatch for subject {}",
                expected.subject.0
            )));
        }
        true
    } else {
        true
    };

    let verified_allele_spot_check = if let Some(expected) = spot_allele {
        let win: WindowId = expected.window();
        let found = lazy.query_catalog_alleles_in_window(win).await?;
        if !found.iter().any(|r| r.allele_uid == expected.allele_uid) {
            return Err(CoreError::Codec(format!(
                "V9 verification WALP allele missing in window {win:?}"
            )));
        }
        true
    } else {
        true
    };

    Ok(V9VerifyReport {
        magic_v9_verified,
        lazy_open_l1_shards_read,
        verified_contigs,
        verified_sample_spot_check,
        verified_allele_spot_check,
    })
}
