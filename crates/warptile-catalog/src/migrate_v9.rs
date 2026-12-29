//! Atomic zero-data-loss V9 catalog migration (`warptile migrate --to-v9`, `#29`).
//!
//! Promotes existing v0.2–v0.4 stores (flat `PartitionPointers` + local sidecars) to the V9
//! 2-level binary `WMDR` directory + unified `WALP`/`WCSP` in-catalog metadata in a single atomic
//! CAS manifest commit, with full pre-commit pointer verification, post-commit count/digest
//! verification, and safe non-V9 flat rollback (`--rollback-to-flat`).

use std::collections::BTreeSet;
use std::sync::Arc;

use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::{ContigId, ContigPloidyKind, CoreError, SnapshotSeq, WindowId};

use crate::PartitionPointers;
use crate::allele_pages::{CatalogAlleleRecord, CatalogSampleRecord};
use crate::engine::{EngineConfig, WarptileEngine};
use crate::manifest::{MAGIC_MANIFEST_V9, ManifestSnapshot};
use crate::manifest_directory::PagedCatalogDirectory;

/// Single contig entry promoted from legacy `contigs.json` into V9 `meta_catalog`.
#[derive(Debug, Clone)]
pub struct MigrationContig {
    /// Registered contig identifier.
    pub id: ContigId,
    /// Primary contig name (e.g., `"chr1"`).
    pub name: String,
    /// Optional contig length in base pairs.
    pub length: Option<u64>,
    /// Sex/autosome ploidy classification.
    pub ploidy: ContigPloidyKind,
}

/// Legacy sidecar metadata payload to promote atomically into V9 `meta_catalog`.
#[derive(Debug, Clone, Default)]
pub struct V9MigrationMetadata {
    /// Contigs from `contigs.json`.
    pub contigs: Vec<MigrationContig>,
    /// Variant sites from `alleles.wmeta` / `alleles.json`.
    pub alleles: Vec<CatalogAlleleRecord>,
    /// Registered samples from `SampleTable`.
    pub samples: Vec<CatalogSampleRecord>,
}

/// Dry-run preview of `warptile migrate --to-v9`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct V9MigrationPlan {
    /// Current committed manifest sequence number.
    pub current_seq: u64,
    /// `true` if the store already has both V9 `WMDR` directory and `meta_catalog`.
    pub already_v9: bool,
    /// Number of flat tile L2 pages currently referenced in the manifest.
    pub flat_tile_pages: usize,
    /// Number of contigs to register in `meta_catalog`.
    pub contigs: usize,
    /// Number of alleles to promote into `WALP` pages.
    pub alleles: usize,
    /// Number of live (non-shredded) samples to promote into `WCSP` pages.
    pub samples: usize,
    /// Current encoded manifest size in bytes.
    pub current_manifest_bytes: usize,
}

/// Dry-run preview of `warptile migrate --rollback-to-flat`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct V9RollbackPlan {
    /// Current committed manifest sequence number.
    pub current_seq: u64,
    /// `true` when the committed manifest uses `MAGIC_MANIFEST_V9`.
    pub currently_v9: bool,
    /// `true` when a V9 2-level `WMDR` directory root is attached.
    pub has_directory: bool,
    /// `true` when a V9 `meta_catalog` (`WALP`/`WCSP`) root is attached.
    pub has_meta_catalog: bool,
    /// Current encoded manifest size in bytes.
    pub current_manifest_bytes: usize,
}

/// Full pre-commit & post-commit verification summary for `warptile migrate --to-v9`.
#[allow(
    clippy::struct_excessive_bools,
    reason = "JSON status report exposes distinct independent verification booleans"
)]
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct V9VerifyReport {
    /// Confirmed committed manifest starts with `MAGIC_MANIFEST_V9` and omits flat pointers.
    pub magic_v9_verified: bool,
    /// Confirmed pre-commit `WMDR` directory round-trip matched all flat partition pointers.
    pub partition_pointers_verified: bool,
    /// Number of L1 directory shards read on cold `lazy_directory: true` open (must be `0`).
    pub lazy_open_l1_shards_read: u64,
    /// Number of contigs read back from V9 `meta_catalog`.
    pub verified_contigs: usize,
    /// Total alleles verified across all `WALP` windows (count + SHA-256 digest match).
    pub verified_alleles: usize,
    /// Total live samples verified across all `WCSP` stripes (count + SHA-256 digest match).
    pub verified_samples: usize,
    /// Confirmed live sample WCSP lookup + digest match.
    pub verified_sample_spot_check: bool,
    /// Confirmed allele WALP window lookup + digest match.
    pub verified_allele_spot_check: bool,
}

/// Outcome report returned by [`migrate_engine_to_v9`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct V9MigrationReport {
    /// `true` if the store was already V9 (safe no-op, manifest untouched).
    pub already_v9: bool,
    /// Manifest sequence number prior to migration.
    pub pre_seq: u64,
    /// Manifest sequence number after migration (`== pre_seq` when `already_v9`).
    pub post_seq: u64,
    /// Encoded pre-migration manifest bytes (for optional caller backup).
    #[serde(skip)]
    pub pre_manifest_bytes: Vec<u8>,
    /// Number of contigs promoted into `meta_catalog`.
    pub contigs_migrated: usize,
    /// Number of alleles promoted into `WALP` pages.
    pub alleles_migrated: usize,
    /// Number of live samples promoted into `WCSP` pages.
    pub samples_migrated: usize,
    /// Number of L1 tile directory shards materialized.
    pub tile_l1_shards: usize,
    /// Compact V9 manifest root size in bytes.
    pub v9_manifest_bytes: usize,
    /// Optional verification report (populated when `verify == true`).
    pub verification: Option<V9VerifyReport>,
}

/// Returns `true` when `snap` already carries both the V9 2-level directory and unified
/// `meta_catalog` (or no sidecar metadata exists to promote).
#[must_use]
pub fn is_already_v9(snap: &ManifestSnapshot, meta: &V9MigrationMetadata) -> bool {
    snap.directory.is_some()
        && (snap.meta_catalog.is_some()
            || (meta.alleles.is_empty() && meta.samples.is_empty() && meta.contigs.is_empty()))
}

/// Computes a read-only dry-run migration plan without mutating the store.
#[must_use]
pub fn plan_v9_migration(engine: &WarptileEngine, meta: &V9MigrationMetadata) -> V9MigrationPlan {
    let snap = engine.current_snapshot();
    let shredded = &snap.shredded_subjects;
    let live_samples = meta
        .samples
        .iter()
        .filter(|s| !shredded.contains(&s.subject))
        .count();
    let current_manifest_bytes = snap.encode().map_or(0, |b| b.len());
    V9MigrationPlan {
        current_seq: snap.seq.0,
        already_v9: is_already_v9(&snap, meta),
        flat_tile_pages: snap.partitions.tiles.len(),
        contigs: meta.contigs.len(),
        alleles: meta.alleles.len(),
        samples: live_samples,
        current_manifest_bytes,
    }
}

/// Computes a read-only dry-run rollback plan without mutating the store.
#[must_use]
pub fn plan_v9_rollback(engine: &WarptileEngine) -> V9RollbackPlan {
    let snap = engine.current_snapshot();
    let bytes = snap.encode().unwrap_or_default();
    V9RollbackPlan {
        current_seq: snap.seq.0,
        currently_v9: bytes.starts_with(&MAGIC_MANIFEST_V9),
        has_directory: snap.directory.is_some(),
        has_meta_catalog: snap.meta_catalog.is_some(),
        current_manifest_bytes: bytes.len(),
    }
}

/// Atomically upgrades `engine` to V9 (`WMDR` 2-level binary directory + unified `WALP`/`WCSP`
/// `meta_catalog`) in a single CAS manifest commit (`#29`).
///
/// Safety guarantees:
/// - Idempotent: if already V9, returns `already_v9: true` with zero writes.
/// - Atomic: all L1/L2 `WMDR`, `WALP`, and `WCSP` shards are written content-addressed and
///   pre-commit verified against flat partition pointers BEFORE `manifest/head` is CAS-updated.
/// - Post-commit verification (when `verify == true`) validates `MAGIC_MANIFEST_V9`, `0` L1
///   reads on cold lazy open, and full count + SHA-256 digest parity of all migrated alleles and
///   live samples.
///
/// # Errors
/// Returns [`CoreError`] on storage, encoding, CAS conflict, or verification errors.
pub async fn migrate_engine_to_v9(
    engine: &mut WarptileEngine,
    meta: V9MigrationMetadata,
    verify: bool,
) -> Result<V9MigrationReport, CoreError> {
    engine.ensure_writable()?;
    let pre_snap = engine.current_snapshot();
    let pre_manifest_bytes = pre_snap.encode()?;
    if is_already_v9(&pre_snap, &meta) {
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

    let shredded: &BTreeSet<_> = &pre_snap.shredded_subjects;
    let live_samples: Vec<CatalogSampleRecord> = meta
        .samples
        .into_iter()
        .filter(|s| !shredded.contains(&s.subject))
        .collect();
    let expected_contigs = meta.contigs.len();
    let expected_allele_digest = digest_alleles(&meta.alleles);
    let expected_sample_digest = digest_samples(&live_samples);
    let allele_windows: BTreeSet<WindowId> = meta
        .alleles
        .iter()
        .map(CatalogAlleleRecord::window)
        .collect();
    let sample_stripes: BTreeSet<_> = live_samples
        .iter()
        .filter_map(|s| s.subject.stripe_id().ok())
        .collect();

    // Stage unified contigs, alleles (WALP), and live non-shredded samples (WCSP).
    let contigs_migrated = meta.contigs.len();
    for c in meta.contigs {
        engine.register_catalog_contig(c.id, c.name, c.length, c.ploidy)?;
    }

    let alleles_migrated = meta.alleles.len();
    for chunk in meta.alleles.chunks(16_384) {
        engine.register_catalog_alleles(chunk.iter().cloned())?;
    }

    let samples_migrated = live_samples.len();
    for s in live_samples {
        engine.register_catalog_sample(s)?;
    }

    // Materialize 2-level binary WMDR directory shards (content-addressed, before CAS commit).
    let pre_flat_ptrs = engine.staged.partitions.clone();
    let root = engine.enable_two_level_directory().await?;
    let tile_l1_shards = root.tile_shards.len();

    // Pre-commit verification: round-trip the newly written WMDR directory against the flat
    // partition pointers BEFORE touching `manifest/head` (M5).
    let roundtrip_ptrs = PagedCatalogDirectory::new(root)
        .to_flat_pointers(engine.manifest_manager())
        .await?;
    verify_partition_pointers_equal(&pre_flat_ptrs, &roundtrip_ptrs)?;

    // Single atomic CAS commit of `manifest/head`.
    let post_snap = engine.flush().await?;
    let v9_bytes = post_snap.encode()?;

    let verification = if verify {
        Some(
            verify_v9_store(
                engine,
                &v9_bytes,
                expected_contigs,
                alleles_migrated,
                expected_allele_digest,
                &allele_windows,
                samples_migrated,
                expected_sample_digest,
                &sample_stripes,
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

/// Validates that `engine` has no uncompacted window summary deltas that would be orphaned on
/// rollback from V9 to a flat-pointer manifest (`L-1`).
///
/// # Errors
/// Returns [`CoreError::Storage`] when uncompacted window summary deltas exist.
pub fn ensure_v9_rollback_allowed(engine: &WarptileEngine) -> Result<(), CoreError> {
    let has_deltas = engine.staged.has_summary_deltas
        || engine.partitions().super_tiles.values().any(|desc| {
            desc.stripes.values().any(|sref| {
                sref.window_summary
                    .as_ref()
                    .is_some_and(|ws| !ws.deltas.is_empty())
            })
        });
    if has_deltas {
        return Err(CoreError::Storage(
            "cannot roll back V9 manifest to flat format while uncompacted window summary deltas \
             exist; run `warptile compact --force` first"
                .to_owned(),
        ));
    }
    Ok(())
}

/// Safely rolls back a V9 manifest to a non-V9 flat-pointer manifest via CAS without losing any
/// data (all L2 partition pages remain identical, and `directory` + `meta_catalog` +
/// `has_summary_deltas` are cleared so older v0.4 binaries can read the store, `H7`).
///
/// # Errors
/// Returns KV, encoding, CAS commit, or uncompacted summary delta errors.
pub async fn rollback_v9_to_flat(engine: &mut WarptileEngine) -> Result<SnapshotSeq, CoreError> {
    engine.ensure_writable()?;
    ensure_v9_rollback_allowed(engine)?;
    engine.staged.directory = None;
    engine.staged.meta_catalog = None;
    engine.staged.has_summary_deltas = false;
    *engine.staged_meta = crate::meta_catalog::StagedCatalogMeta::default();
    let snap = engine.flush().await?;
    let encoded = snap.encode()?;
    if encoded.starts_with(&MAGIC_MANIFEST_V9) {
        return Err(CoreError::Codec(
            "V9 rollback failed: committed manifest still encoded with MAGIC_MANIFEST_V9"
                .to_owned(),
        ));
    }
    Ok(snap.seq)
}

fn verify_partition_pointers_equal(
    expected: &PartitionPointers,
    actual: &PartitionPointers,
) -> Result<(), CoreError> {
    if expected != actual {
        return Err(CoreError::Codec(format!(
            "pre-commit V9 WMDR verification mismatch: tiles {} vs {}, callsets {} vs {}, \
             subjects {} vs {}, pack {} vs {}, vectors {} vs {}, annotations {} vs {}",
            expected.tiles.len(),
            actual.tiles.len(),
            expected.callsets.len(),
            actual.callsets.len(),
            expected.subjects.len(),
            actual.subjects.len(),
            expected.pack.len(),
            actual.pack.len(),
            expected.vectors.len(),
            actual.vectors.len(),
            expected.annotations.len(),
            actual.annotations.len(),
        )));
    }
    Ok(())
}

fn digest_alleles(alleles: &[CatalogAlleleRecord]) -> [u8; 32] {
    let mut sorted: Vec<&CatalogAlleleRecord> = alleles.iter().collect();
    sorted.sort_unstable_by_key(|r| r.sort_key());
    sorted.dedup_by_key(|r| r.allele_uid);
    let mut h = Sha256::new();
    for r in sorted {
        h.update(r.contig.0.to_le_bytes());
        h.update(r.pos_0based.to_le_bytes());
        h.update(r.allele_uid.to_bytes());
        h.update((r.ref_bases.len() as u64).to_le_bytes());
        h.update(&r.ref_bases);
        h.update((r.alt_bases.len() as u64).to_le_bytes());
        h.update(&r.alt_bases);
    }
    h.finalize().into()
}

fn digest_samples(samples: &[CatalogSampleRecord]) -> [u8; 32] {
    let mut sorted: Vec<&CatalogSampleRecord> = samples.iter().collect();
    sorted.sort_unstable_by_key(|s| s.subject.0);
    sorted.dedup_by_key(|s| s.subject.0);
    let mut h = Sha256::new();
    for s in sorted {
        h.update(s.subject.0.to_le_bytes());
        h.update((s.sample_name.len() as u64).to_le_bytes());
        h.update(s.sample_name.as_bytes());
        h.update([s.karyotype as u8]);
    }
    h.finalize().into()
}

#[allow(clippy::too_many_arguments)]
async fn verify_v9_store(
    engine: &WarptileEngine,
    v9_bytes: &[u8],
    expected_contigs: usize,
    expected_alleles: usize,
    expected_allele_digest: [u8; 32],
    allele_windows: &BTreeSet<WindowId>,
    expected_samples: usize,
    expected_sample_digest: [u8; 32],
    sample_stripes: &BTreeSet<warptile_core::SubjectStripeId>,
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

    // Full WCSP sample count + SHA-256 digest verification across all migrated stripes (M5).
    let mut read_samples = Vec::with_capacity(expected_samples);
    for &stripe in sample_stripes {
        let page = lazy.query_catalog_samples_in_stripe(stripe).await?;
        read_samples.extend(page.entries.into_values());
    }
    if read_samples.len() != expected_samples {
        return Err(CoreError::Codec(format!(
            "V9 verification WCSP sample count mismatch: expected {expected_samples}, got {}",
            read_samples.len()
        )));
    }
    if digest_samples(&read_samples) != expected_sample_digest {
        return Err(CoreError::Codec(
            "V9 verification WCSP sample digest mismatch".to_owned(),
        ));
    }

    // Full WALP allele count + SHA-256 digest verification across all migrated windows (M5).
    let mut read_alleles = Vec::with_capacity(expected_alleles);
    for &win in allele_windows {
        read_alleles.extend(lazy.query_catalog_alleles_in_window(win).await?);
    }
    if read_alleles.len() != expected_alleles {
        return Err(CoreError::Codec(format!(
            "V9 verification WALP allele count mismatch: expected {expected_alleles}, got {}",
            read_alleles.len()
        )));
    }
    if digest_alleles(&read_alleles) != expected_allele_digest {
        return Err(CoreError::Codec(
            "V9 verification WALP allele digest mismatch".to_owned(),
        ));
    }

    Ok(V9VerifyReport {
        magic_v9_verified,
        partition_pointers_verified: true,
        lazy_open_l1_shards_read,
        verified_contigs,
        verified_alleles: read_alleles.len(),
        verified_samples: read_samples.len(),
        verified_sample_spot_check: true,
        verified_allele_spot_check: true,
    })
}
