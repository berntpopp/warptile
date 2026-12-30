//! Opening a store for reading, querying or writing.

use std::collections::BTreeMap;
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;

use tracing::warn;
use warptile_capsule::FileEnvelopeKeyring;
use warptile_catalog::{
    AssumeHomRef, EngineConfig, ManifestManager, ManifestSnapshot, StoreUri, WarptileEngine,
};
use warptile_core::{
    ContigId, CoordSystemDigest, CoreError, EnvelopeCryptor, ParIntervals, StorageProfile,
    WindowId, assembly_names,
};
use warptile_io::ContigRegistry;

use crate::args::StoreAccessArgs;
use crate::cleanup::{after_change, announce_reader};
use crate::erasure::{self, PendingErasure};
use crate::filter::{Bed, plain_chrom};
use crate::sample_values;
use crate::shared_read::{before_reading, busy};
use crate::shared_state::SharedState;
use crate::store_lock::{META_DIR, open_keyring_for_read, open_keyring_for_write};
use crate::store_meta::{StoreMeta, clear_pending_sites, load_pending_sites};

/// Attempts to read a remote store that other machines are changing.
const OPEN_ATTEMPTS: u32 = 10;

fn no_store(access: &StoreAccessArgs) -> CoreError {
    CoreError::NotFound(format!(
        "no Warptile store at {}; check the path or create one with `warptile init`",
        access.store
    ))
}

/// Opening an object store creates a missing local directory, so look first.
fn require_local_dir(access: &StoreAccessArgs) -> Result<(), CoreError> {
    match StoreUri::parse(&access.store)? {
        StoreUri::Local(path) if !path.is_dir() => Err(no_store(access)),
        StoreUri::Local(_)
        | StoreUri::Gcs { .. }
        | StoreUri::S3 { .. }
        | StoreUri::Azure { .. }
        | StoreUri::Http { .. } => Ok(()),
    }
}

/// Latest committed manifest of the store, or `None` when there is no store. Creates nothing.
///
/// # Errors
/// Returns storage and decoding errors.
pub async fn existing_manifest(
    access: &StoreAccessArgs,
) -> Result<Option<ManifestSnapshot>, CoreError> {
    if require_local_dir(access).is_err() {
        return Ok(None);
    }
    let (_store, kv) = StoreUri::parse(&access.store)?.build_store_and_kv()?;
    ManifestManager::new(kv, "").load_latest().await
}

/// Fails with [`CoreError::NotFound`] unless the store exists. Commands that change a store call
/// this before taking the write lock, which would create the directory.
///
/// # Errors
/// Returns [`CoreError::NotFound`], or storage and decoding errors.
pub async fn require_store(access: &StoreAccessArgs) -> Result<(), CoreError> {
    existing_manifest(access)
        .await?
        .map(|_| ())
        .ok_or_else(|| no_store(access))
}

/// Return tuple when opening a local Warptile store (`engine`, `sidecar_meta`, `optional_keyring`).
pub type OpenedStore = (WarptileEngine, StoreMeta, Option<Arc<FileEnvelopeKeyring>>);

/// Opens a [`WarptileEngine`], [`StoreMeta`], and persistent [`FileEnvelopeKeyring`] for a
/// mutating CLI operation (local path, `file://`, or `gs://`).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_write(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    open_store_for_write_mode(access, WriteMode::default(), None).await
}

/// Like [`open_store_for_write`], for a command that changes the callsets of few people. Pages with
/// other callsets are not read.
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_few(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    let mode = WriteMode {
        few_people: true,
        ..WriteMode::default()
    };
    open_store_for_write_mode(access, mode, None).await
}

/// What a command that changes the store does with it.
#[derive(Debug, Clone, Copy, Default)]
pub struct WriteMode {
    /// It is a bulk load.
    pub bulk_load: bool,
    /// It looks only at callsets of the people that it changes, so that others are not read. See
    /// `EngineConfig::callsets_on_demand`: before it removes something because no callset needs it, it
    /// must ask whether all pages could be read.
    pub few_people: bool,
}

/// Like [`open_store_for_write`], for a bulk load or with a storage profile override.
///
/// Finishes an interrupted erasure first, so the caller must hold the write lock.
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_write_mode(
    access: &StoreAccessArgs,
    mode: WriteMode,
    profile_override: Option<StorageProfile>,
) -> Result<OpenedStore, CoreError> {
    finish_pending_erasure(access).await?;
    open_for_write(access, mode, profile_override).await
}

/// Finishes an erasure or import that a crashed command left behind. The caller must hold the write lock.
///
/// # Errors
/// Propagates the errors of opening the store and of the erasure.
pub async fn finish_pending_erasure(access: &StoreAccessArgs) -> Result<(), CoreError> {
    let state_root = access.local_state_root()?;
    let erasure = PendingErasure::load(&state_root)?;
    let pending_sites = load_pending_sites(&state_root)?;
    let has_values = sample_values::is_pending(&state_root.join(META_DIR));
    if erasure.is_none() && pending_sites.is_none() && !has_values {
        return Ok(());
    }
    let mode = WriteMode {
        // A switch concerns all callsets that are the current ones.
        few_people: erasure.as_ref().is_none_or(|e| e.switch.is_none()),
        ..WriteMode::default()
    };
    let (mut engine, mut meta, _keyring) = open_for_write(access, mode, None).await?;
    if let Some(mut pending) = pending_sites {
        let settled_by_erasure =
            erasure.is_some() && pending.has_data_changes(engine.staged_snapshot())?;
        if !pending.is_committed_in(&engine.current_snapshot())? && !settled_by_erasure {
            let uids: Vec<_> = pending.sites.iter().map(|s| s.allele_uid).collect();
            let live = engine.alleles_with_live_calls(&uids, None)?;
            pending.sites.retain(|s| live.contains(&s.allele_uid));
        }
        if !pending.sites.is_empty() {
            meta.index_sites(pending.sites);
            meta.save_sites()?;
        }
        clear_pending_sites(&state_root)?;
    }
    if let Some(pending) = erasure {
        erasure::complete(pending, access, &mut engine, &mut meta).await?;
    }
    if has_values {
        sample_values::settle_interrupted(&mut engine, &mut meta).await?;
    }
    after_change(&mut engine, access).await;
    Ok(())
}

/// Opens or creates a store for a command that changes it. Every change of a remote store publishes
/// the shared files first.
///
/// # Errors
/// Propagates storage and catalog errors.
pub async fn open_engine(
    access: &StoreAccessArgs,
    config: EngineConfig,
) -> Result<WarptileEngine, CoreError> {
    let mut engine = WarptileEngine::open_uri(&access.store, config).await?;
    if let Some(shared) = access.shared.get() {
        engine.set_commit_guard(Arc::<SharedState>::clone(shared));
    }
    Ok(engine)
}

async fn open_for_write(
    access: &StoreAccessArgs,
    WriteMode {
        bulk_load,
        few_people,
    }: WriteMode,
    profile_override: Option<StorageProfile>,
) -> Result<OpenedStore, CoreError> {
    let state_root = access.local_state_root()?;
    let meta = StoreMeta::load_for_change(&state_root)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        durable_wal: !bulk_load,
        callsets_on_demand: few_people,
        max_wal_bytes: if bulk_load {
            u64::MAX
        } else {
            EngineConfig::default().max_wal_bytes
        },
        max_shard_entries: if bulk_load {
            usize::MAX
        } else {
            EngineConfig::default().max_shard_entries
        },
        ..EngineConfig::default()
    };
    let mut engine = open_engine(access, config).await?;
    let effective_profile = profile_override.unwrap_or_else(|| engine.storage_profile());
    let keyring = if effective_profile.is_locus_only() && access.keyring.is_none() {
        open_keyring_for_read(access)?
    } else {
        open_keyring_for_write(access)?
    };
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    Ok((engine, meta, keyring))
}

/// Opens a [`WarptileEngine`], minimal [`StoreMeta`] (`contigs.json` only; alleles, headers, and
/// samples are lazily loaded on demand), and existing [`FileEnvelopeKeyring`] (if present) for a
/// read-only CLI operation (local path, `file://`, or `gs://`).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_read(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    require_store(access).await?;
    with_shared_files(access, || open_for_read(access, false)).await
}

/// Opens a store with `open` once its shared files are on this machine, again if another machine
/// changed both in between.
async fn with_shared_files<F>(
    access: &StoreAccessArgs,
    open: impl Fn() -> F,
) -> Result<OpenedStore, CoreError>
where
    F: Future<Output = Result<OpenedStore, CoreError>>,
{
    for _ in 0..OPEN_ATTEMPTS {
        let shared = before_reading(access).await?;
        let (engine, mut meta, keyring) = open().await?;
        if shared.covers(&engine).await? {
            meta.set_names_missing(shared.names_missing());
            return Ok((engine, meta, keyring));
        }
    }
    Err(busy())
}

/// Like [`open_store_for_read`], for the callsets of a few people. The command must ask at its end
/// whether all pages that it needed could be read.
///
/// # Errors
/// Same as [`open_store_for_read`].
pub async fn open_store_for_people(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    require_store(access).await?;
    with_shared_files(access, || open_for_read(access, true)).await
}

async fn open_for_read(
    access: &StoreAccessArgs,
    few_people: bool,
) -> Result<OpenedStore, CoreError> {
    let reader = announce_reader(access)?;
    let state_root = access.local_state_root()?;
    let mut meta = StoreMeta::load_minimal(&state_root)?;
    let keyring = open_keyring_for_read(access)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        callsets_on_demand: few_people,
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_uri(&access.store, config).await?;
    engine.hold(Box::new(reader));
    erasure::ensure_none_pending(&state_root, &engine)?;
    meta.overlay_pending_sites(&state_root, &engine)?;
    sample_values::show_pending(&engine, &mut meta)?;
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    Ok((engine, meta, keyring))
}

/// Opens a read-only query handle via [`WarptileEngine::open_readonly_uri`] (skipping `cs/`
/// and `pack/`) plus minimal [`StoreMeta`] (`contigs.json` only).
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_query(access: &StoreAccessArgs) -> Result<OpenedStore, CoreError> {
    require_local_dir(access)?;
    with_shared_files(access, || open_for_query(access, None)).await
}

/// Like [`open_store_for_query`], but only for `range` of `contig`.
///
/// # Errors
/// Propagates storage, keyring, catalog, or sidecar metadata errors.
pub async fn open_store_for_region(
    access: &StoreAccessArgs,
    contig: &str,
    range: &Range<u32>,
) -> Result<OpenedStore, CoreError> {
    require_local_dir(access)?;
    with_shared_files(access, || open_for_query(access, Some((contig, range)))).await
}

async fn open_for_query(
    access: &StoreAccessArgs,
    region: Option<(&str, &Range<u32>)>,
) -> Result<OpenedStore, CoreError> {
    let reader = announce_reader(access)?;
    let state_root = access.local_state_root()?;
    let mut meta = StoreMeta::load_minimal(&state_root)?;
    let keyring = open_keyring_for_read(access)?;
    let config = EngineConfig {
        contig_kinds: meta.contigs.ploidy_kind_map(),
        ..EngineConfig::default()
    };
    let parsed_uri = warptile_catalog::StoreUri::parse(&access.store)?;
    let windows = region.and_then(|(name, range)| {
        let id = meta.contigs.id_of(name)?;
        let last = range.end.saturating_sub(1).max(range.start);
        let window = |pos| WindowId::from_linear_pos(id, pos).0;
        Some(window(range.start)..=window(last))
    });
    let opened = match windows {
        Some(windows) => WarptileEngine::open_readonly_windows(&parsed_uri, config, windows).await,
        None => WarptileEngine::open_readonly_uri(&parsed_uri, config).await,
    };
    let mut engine = opened.map_err(|e| match e {
        CoreError::NotFound(ref msg) if msg == "catalog manifest not initialized" => {
            no_store(access)
        }
        other => other,
    })?;
    engine.hold(Box::new(reader));
    erasure::ensure_none_pending(&state_root, &engine)?;
    meta.overlay_pending_sites(&state_root, &engine)?;
    sample_values::show_pending(&engine, &mut meta)?;
    if let Some(ref kr) = keyring {
        let dyn_cryptor: Arc<dyn EnvelopeCryptor> = Arc::<FileEnvelopeKeyring>::clone(kr);
        engine.set_cryptor(Some(dyn_cryptor));
    }
    Ok((engine, meta, keyring))
}

/// Coordinate system of a store that names none, and of input that names none either.
const DEFAULT_COORD_SYSTEM: &str = "GRCh38";

/// Coordinate system of the alleles in `engine`.
#[must_use]
pub fn coord_system_of(engine: &WarptileEngine) -> &str {
    engine.coord_system().unwrap_or(DEFAULT_COORD_SYSTEM)
}

/// Records the coordinate system of a store that has none yet, or checks `requested` against it.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `requested` is not the coordinate system of the store, or if an
/// older store holds alleles of another one than its first new input.
pub fn settle_coord_system(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    requested: Option<&str>,
) -> Result<(), CoreError> {
    let requested = requested
        .unwrap_or_else(|| coord_system_of(engine))
        .to_owned();
    let mut name = requested.as_str();
    if engine.coord_system().is_none() {
        // Older releases kept each spelling apart. The alleles tell which one the store has.
        let mut spellings = assembly_names(name).to_vec();
        spellings.push(name);
        let listed = meta.every_listed()?;
        let fits = |name: &&str| {
            let digest = CoordSystemDigest::from_descriptor(name);
            listed.iter().all(|allele| allele.coord_system == digest)
        };
        name = spellings.into_iter().find(fits).ok_or_else(|| {
            CoreError::Codec(format!(
                "the store holds alleles of another coordinate system than {name}; name it with \
                 --coord-system"
            ))
        })?;
    }
    let is_new = engine.coord_system().is_none();
    engine.set_coord_system(name)?;
    if is_new && ParIntervals::of_assembly(name).is_none() {
        warn!(
            coord_system = %name,
            "unknown assembly: chrX is treated as if it had no pseudoautosomal regions"
        );
    }
    Ok(())
}

/// Reads a plain, `gzip`, or `bgzip` UTF-8 text file via [`warptile_io::open_text`].
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O failure or [`CoreError::Codec`] on truncated `BGZF`.
pub fn read_open_text(path: &Path) -> Result<String, CoreError> {
    let mut reader = warptile_io::open_text(path)?;
    let mut text = String::new();
    std::io::Read::read_to_string(&mut reader, &mut text)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    Ok(text)
}

/// Parses a 3+-column 0-based half-open target BED file into [`AssumeHomRef`] (`#70`).
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O failure or [`CoreError::Codec`] on malformed BED lines or
/// if no intervals match any contig registered in `contigs`.
pub fn load_assume_hom_ref_bed(
    path: &Path,
    contigs: &ContigRegistry,
) -> Result<AssumeHomRef, CoreError> {
    let text = read_open_text(path)?;
    let bed =
        Bed::parse(&text, 0).map_err(|e| CoreError::Codec(format!("{}: {e}", path.display())))?;
    let known: BTreeMap<&str, ContigId> = contigs
        .iter()
        .map(|(id, name)| (plain_chrom(name), id))
        .collect();
    let mut intervals: BTreeMap<ContigId, Vec<(u32, u32)>> = BTreeMap::new();
    let mut total = 0_usize;
    for (chrom, start, end) in bed.intervals() {
        let Some(&contig) = known.get(chrom) else {
            continue;
        };
        let Ok(start_u32) = u32::try_from(start) else {
            return Err(CoreError::Codec(format!(
                "{}: BED start {start} exceeds u32::MAX",
                path.display()
            )));
        };
        let Ok(end_u32) = u32::try_from(end) else {
            return Err(CoreError::Codec(format!(
                "{}: BED end {end} exceeds u32::MAX",
                path.display()
            )));
        };
        intervals
            .entry(contig)
            .or_default()
            .push((start_u32, end_u32));
        total = total.saturating_add(1);
    }
    if total == 0 {
        return Err(CoreError::Codec(format!(
            "{}: no BED intervals matched any contig in this store",
            path.display()
        )));
    }
    Ok(AssumeHomRef::with_targets(intervals))
}

/// Applies `--assume-hom-ref` / `--assume-hom-ref-bed` on `engine` (`#70`).
///
/// # Errors
/// Propagates BED reading or validation errors from [`load_assume_hom_ref_bed`].
pub fn apply_assume_hom_ref(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    enabled: bool,
    bed_path: Option<&Path>,
) -> Result<(), CoreError> {
    let args = crate::args_filter::AssumeHomRefArgs {
        assume_hom_ref: enabled,
        assume_hom_ref_bed: bed_path.map(Path::to_path_buf),
        assume_hom_ref_coverage: false,
    };
    apply_assume_hom_ref_args(engine, meta, &args)
}

/// Applies `--assume-hom-ref` / `--assume-hom-ref-bed` / `--assume-hom-ref-coverage` on `engine`
/// (`#70`, `#83.5`).
///
/// # Errors
/// Propagates BED reading, `.wcov` coverage loading, or validation errors.
pub fn apply_assume_hom_ref_args(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    args: &crate::args_filter::AssumeHomRefArgs,
) -> Result<(), CoreError> {
    let active =
        args.assume_hom_ref || args.assume_hom_ref_bed.is_some() || args.assume_hom_ref_coverage;
    if !active {
        return Ok(());
    }
    let mut policy = if let Some(path) = args.assume_hom_ref_bed.as_deref() {
        load_assume_hom_ref_bed(path, &meta.contigs)?
    } else {
        AssumeHomRef::genome_wide()
    };
    if args.assume_hom_ref_coverage {
        let cov = crate::coverage_layer::Coverage::open(&meta.coverage_dir())?;
        policy = policy.with_subject_coverage(cov.into_homref_mask()?);
    }
    engine.set_assume_hom_ref(Some(policy));
    if !engine.storage_profile().has_aux_column() {
        warn!(
            "--assume-hom-ref on this storage profile cannot distinguish explicit `./.` no-calls \
             from absent sites because Band0 no-call intervals are not stored without an aux column"
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use warptile_core::{AllelePayload, AlleleUid, ContigId, LocusAnchor, VariantClass};
    use warptile_io::CohortVariantSite;

    use super::*;

    /// Settles an older store, which has one allele of the coordinate system `held`.
    async fn settle(held: &str, requested: Option<&str>) -> Result<String, CoreError> {
        let dir = tempfile::tempdir().unwrap();
        let mut meta = StoreMeta::load_for_change(&dir.path().join("meta")).unwrap();
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 5,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"C".to_vec(),
        };
        let digest = CoordSystemDigest::from_descriptor(held);
        meta.index_sites(vec![CohortVariantSite {
            contig: ContigId(1),
            pos_0based: 5,
            ref_bases: b"A".to_vec(),
            alt_bases: b"C".to_vec(),
            allele_uid: AlleleUid::compute(digest, &anchor, &payload),
            variant_class: VariantClass::Snv,
            record_id: None,
        }]);
        let uri = dir.path().join("store").display().to_string();
        let mut engine = WarptileEngine::open_uri(&uri, EngineConfig::default()).await?;
        settle_coord_system(&mut engine, &meta, requested)?;
        // Later input may use any name.
        for name in ["GRCh38", "hg38"] {
            settle_coord_system(&mut engine, &meta, Some(name))?;
        }
        Ok(coord_system_of(&engine).to_owned())
    }

    #[tokio::test]
    async fn an_older_store_keeps_the_name_that_its_alleles_contain() {
        for requested in [None, Some("hg38"), Some("GRCh38")] {
            assert_eq!(settle("hg38", requested).await.unwrap(), "hg38");
            assert_eq!(settle("GRCh38", requested).await.unwrap(), "GRCh38");
        }
        assert!(settle("hg19", None).await.is_err());
        assert!(settle("GRCh38", Some("hg19")).await.is_err());
    }

    #[tokio::test]
    async fn pending_sites_do_not_trip_on_header_only_writer_claim() {
        let dir = tempfile::tempdir().unwrap();
        let access = StoreAccessArgs {
            store: dir.path().display().to_string(),
            local_state_dir: None,
            keyring: None,
            plaintext: true,
            wait_for_writer: 0,
            shared: Arc::default(),
        };
        let (mut engine, mut meta, _) = open_store_for_write(&access).await.unwrap();
        engine.flush().await.unwrap();
        meta.save().unwrap();
        let before_seq = engine.current_snapshot().seq;

        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 123,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"T".to_vec(),
        };
        let uid = AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &anchor,
            &payload,
        );
        let site = CohortVariantSite {
            contig: ContigId(1),
            pos_0based: 123,
            ref_bases: b"A".to_vec(),
            alt_bases: b"T".to_vec(),
            allele_uid: uid,
            variant_class: VariantClass::Snv,
            record_id: None,
        };
        meta.index_sites(vec![site.clone()]);
        meta.stage_pending_sites(&engine.current_snapshot())
            .unwrap();

        // Simulate `ensure_writer()` committing a header-only claim snapshot (`seq + 1`,
        // unchanged `last_lsn`, `counts`, and `partitions`) before any callset commits.
        let (_store, kv) = StoreUri::parse(&access.store)
            .unwrap()
            .build_store_and_kv()
            .unwrap();
        let manifests = ManifestManager::new(kv, "");
        let mut claim = manifests.load_latest().await.unwrap().unwrap();
        claim.writer_epoch = claim.writer_epoch.saturating_add(1);
        claim.wal_floor_epoch = claim.writer_epoch;
        claim.wal_open = true;
        let claimed = manifests.commit(before_seq, claim).await.unwrap();
        assert_eq!(claimed.seq.0, before_seq.0 + 1);

        // Neither read nor query handles see uncommitted staged sites after the header-only claim.
        let (_re, mut rmeta, _) = open_store_for_read(&access).await.unwrap();
        rmeta.ensure_alleles_loaded().unwrap();
        assert_eq!(rmeta.sorted_sites().unwrap(), []);

        let (_qe, mut qmeta, _) = open_store_for_query(&access).await.unwrap();
        qmeta.ensure_alleles_loaded().unwrap();
        assert_eq!(qmeta.sorted_sites().unwrap(), []);

        // Crash recovery also refuses to commit the uncommitted site and clears pending_sites.
        finish_pending_erasure(&access).await.unwrap();
        assert!(load_pending_sites(dir.path()).unwrap().is_none());
        let (_ae, mut ameta, _) = open_store_for_query(&access).await.unwrap();
        ameta.ensure_alleles_loaded().unwrap();
        assert_eq!(ameta.sorted_sites().unwrap(), []);
    }
}
