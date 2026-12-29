//! `warptile migrate --to-v9`: atomic, zero-data-loss V9 catalog upgrade with rollback safety
//! (`#29`).

use std::fs::{self, OpenOptions};
use std::io::Write as _;
use std::path::Path;
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{
    CatalogAlleleRecord, CatalogSampleRecord, MigrationContig, V9MigrationMetadata,
    ensure_v9_rollback_allowed, is_already_v9, migrate_engine_to_v9, plan_v9_migration,
    plan_v9_rollback, rollback_v9_to_flat,
};
use warptile_core::{CoreError, GlobalSubjectId};

use crate::args_migrate::MigrateArgs;
use crate::cleanup;
use crate::cmd_analytics::finish;
use crate::shared_state::changing;
use crate::store_open::{open_store_for_write, require_store};

/// Executes `warptile migrate --to-v9` (or `--rollback-to-flat`) under the store write lock.
///
/// # Errors
/// Returns [`CoreError::NotFound`] if the store does not exist, or lock, I/O, encoding, or
/// verification errors. Any error before the single atomic CAS commit leaves `manifest/head`
/// untouched.
pub async fn run_migrate(args: &MigrateArgs) -> Result<serde_json::Value, CoreError> {
    require_store(&args.access).await?;
    if args.dry_run {
        return dry_run_migrate(args).await;
    }
    changing(&args.access, Box::pin(execute_migrate(args))).await
}

async fn dry_run_migrate(args: &MigrateArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, _keyring) = crate::store_open::open_store_for_read(&args.access).await?;
    let result = if args.rollback_to_flat {
        let plan = plan_v9_rollback(&engine);
        json!({
            "status": "dry_run",
            "store": args.access.store,
            "target": "flat",
            "plan": plan,
        })
    } else {
        let payload = collect_migration_metadata(&engine, &mut meta)?;
        let plan = plan_v9_migration(&engine, &payload);
        json!({
            "status": "dry_run",
            "store": args.access.store,
            "target": "v9",
            "plan": plan,
        })
    };
    Ok(finish(result, started, engine.range_fetch_stats()))
}

fn write_synced_backup(path: &Path, bytes: &[u8]) -> Result<(), CoreError> {
    if let Some(parent) = path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent).map_err(|e| {
            CoreError::Storage(format!("create backup parent {}: {e}", parent.display()))
        })?;
    }
    // M-9: Use `create_new(true)` so retries never truncate/overwrite an existing backup manifest.
    let mut f = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(path)
        .map_err(|e| {
            CoreError::Storage(format!(
                "create backup manifest {} (refusing to overwrite existing file): {e}",
                path.display()
            ))
        })?;
    f.write_all(bytes).map_err(|e| {
        CoreError::Storage(format!("write backup manifest {}: {e}", path.display()))
    })?;
    f.sync_all()
        .map_err(|e| CoreError::Storage(format!("sync backup manifest {}: {e}", path.display())))?;
    Ok(())
}

async fn execute_migrate(args: &MigrateArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;

    let pre_snap = engine.current_snapshot();
    let pre_seq = pre_snap.seq.0;
    let pre_bytes = pre_snap.encode()?;

    if args.rollback_to_flat {
        ensure_v9_rollback_allowed(&engine)?;
        if let Some(backup_path) = &args.backup_manifest {
            write_synced_backup(backup_path, &pre_bytes)?;
        }
        let post_seq = rollback_v9_to_flat(&mut engine).await?.0;
        if args.backup_manifest.is_none() {
            cleanup::after_change(&mut engine, &args.access).await;
        }
        let result = json!({
            "status": "rolled_back_to_flat",
            "store": args.access.store,
            "pre_seq": pre_seq,
            "post_seq": post_seq,
            "backup_manifest": args.backup_manifest.as_ref().map(|p| p.display().to_string()),
            "pages_preserved_for_backup": args.backup_manifest.is_some(),
        });
        return Ok(finish(result, started, engine.range_fetch_stats()));
    }

    let payload = collect_migration_metadata(&engine, &mut meta)?;
    // M-9: Skip writing backup when the store is already V9 so a retry never overwrites/creates
    // a V9 manifest where the operator expected a pre-V9 backup.
    let wrote_backup = if !is_already_v9(&pre_snap, &payload)
        && let Some(backup_path) = &args.backup_manifest
    {
        write_synced_backup(backup_path, &pre_bytes)?;
        true
    } else {
        false
    };
    let report = migrate_engine_to_v9(&mut engine, payload, !args.no_verify).await?;
    if !report.already_v9 && !wrote_backup {
        cleanup::after_change(&mut engine, &args.access).await;
    }
    let result = json!({
        "status": if report.already_v9 { "already_v9" } else { "migrated_to_v9" },
        "store": args.access.store,
        "pre_seq": report.pre_seq,
        "post_seq": report.post_seq,
        "contigs_migrated": report.contigs_migrated,
        "alleles_migrated": report.alleles_migrated,
        "samples_migrated": report.samples_migrated,
        "tile_l1_shards": report.tile_l1_shards,
        "v9_manifest_bytes": report.v9_manifest_bytes,
        "verification": report.verification,
        "backup_manifest": wrote_backup.then(|| args.backup_manifest.as_ref().map(|p| p.display().to_string())).flatten(),
        "pages_preserved_for_backup": wrote_backup,
    });
    Ok(finish(result, started, engine.range_fetch_stats()))
}

fn collect_migration_metadata(
    engine: &warptile_catalog::WarptileEngine,
    meta: &mut crate::store_meta::StoreMeta,
) -> Result<V9MigrationMetadata, CoreError> {
    meta.ensure_alleles_loaded()?;
    meta.ensure_samples_loaded()?;
    let contigs: Vec<MigrationContig> = meta
        .contigs
        .iter()
        .map(|(id, name)| MigrationContig {
            id,
            name: name.to_owned(),
            length: None,
            ploidy: meta.contigs.ploidy_kind(id),
        })
        .collect();
    let alleles: Vec<CatalogAlleleRecord> = meta
        .sorted_sites()?
        .iter()
        .map(|s| CatalogAlleleRecord {
            contig: s.contig,
            pos_0based: s.pos_0based,
            ref_bases: s.ref_bases.clone(),
            alt_bases: s.alt_bases.clone(),
            allele_uid: s.allele_uid,
            variant_class: s.variant_class,
            record_id: s.record_id.clone(),
        })
        .collect();
    let mut samples = Vec::new();
    for (id, entry) in meta.samples.iter() {
        let subject = GlobalSubjectId(id);
        let karyotype = engine.subject_karyotype(subject)?;
        samples.push(CatalogSampleRecord {
            subject,
            sample_name: entry.name().to_owned(),
            karyotype,
        });
    }
    Ok(V9MigrationMetadata {
        contigs,
        alleles,
        samples,
    })
}
