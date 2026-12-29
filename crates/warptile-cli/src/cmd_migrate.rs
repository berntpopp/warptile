//! `warptile migrate --to-v9`: atomic, zero-data-loss V9 catalog upgrade with rollback safety
//! (`#29`).

use std::fs;
use std::time::Instant;

use serde_json::json;
use warptile_catalog::{
    CatalogAlleleRecord, CatalogSampleRecord, MigrationContig, V9MigrationMetadata,
    migrate_engine_to_v9, plan_v9_migration, rollback_v9_to_flat,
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
    let payload = collect_migration_metadata(&engine, &mut meta)?;
    let plan = plan_v9_migration(&engine, &payload);
    let result = json!({
        "status": "dry_run",
        "store": args.access.store,
        "target": if args.rollback_to_flat { "flat" } else { "v9" },
        "plan": plan,
    });
    Ok(finish(result, started, engine.range_fetch_stats()))
}

async fn execute_migrate(args: &MigrateArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let (mut engine, mut meta, _keyring) = open_store_for_write(&args.access).await?;
    if args.rollback_to_flat {
        let pre_seq = engine.current_snapshot().seq.0;
        let pre_bytes = engine.current_snapshot().encode()?;
        if let Some(backup_path) = &args.backup_manifest {
            fs::write(backup_path, &pre_bytes).map_err(|e| {
                CoreError::Storage(format!(
                    "write backup manifest {}: {e}",
                    backup_path.display()
                ))
            })?;
        }
        let post_seq = rollback_v9_to_flat(&mut engine).await?.0;
        cleanup::after_change(&mut engine, &args.access).await;
        let result = json!({
            "status": "rolled_back_to_flat",
            "store": args.access.store,
            "pre_seq": pre_seq,
            "post_seq": post_seq,
            "backup_manifest": args.backup_manifest.as_ref().map(|p| p.display().to_string()),
        });
        return Ok(finish(result, started, engine.range_fetch_stats()));
    }

    let payload = collect_migration_metadata(&engine, &mut meta)?;
    let report = migrate_engine_to_v9(&mut engine, payload, !args.no_verify).await?;
    if let Some(backup_path) = &args.backup_manifest {
        fs::write(backup_path, &report.pre_manifest_bytes).map_err(|e| {
            CoreError::Storage(format!(
                "write backup manifest {}: {e}",
                backup_path.display()
            ))
        })?;
    }
    if !report.already_v9 {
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
        "backup_manifest": args.backup_manifest.as_ref().map(|p| p.display().to_string()),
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
