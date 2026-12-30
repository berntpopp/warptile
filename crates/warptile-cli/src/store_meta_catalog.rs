//! Backward-compatible bridge syncing `warptile-cli`'s [`StoreMeta`] with `warptile-catalog`'s
//! unified in-catalog metadata (`meta_catalog`, #29).
//!
//! Existing v0.2/v0.3 stores (`meta_catalog == None`) continue reading `warptile_meta/` seamlessly,
//! while unified/migrated stores resolve contigs, window-sharded alleles, and stripe-sharded
//! samples directly from the single atomic MVCC catalog root.

use warptile_catalog::{CatalogAlleleRecord, CatalogSampleRecord, WarptileEngine};
use warptile_core::{CoreError, GlobalSubjectId, WindowId};
use warptile_io::CohortVariantSite;

use crate::store_meta::StoreMeta;

/// Stages `meta`'s contigs, sites, and loaded samples into `engine`'s unified in-catalog
/// metadata so the next [`WarptileEngine::flush`] commits them atomically in `manifest/snap/{seq}`.
///
/// Preserves existing contig lengths when `meta` does not declare one, and filters out shredded
/// subjects cleanly via [`WarptileEngine::flush`].
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] if `meta` cannot load its sites/samples.
pub fn sync_store_meta_into_catalog(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    for (id, name) in meta.contigs.iter() {
        let ploidy = meta.contigs.ploidy_kind(id);
        engine.register_catalog_contig(id, name, None, ploidy)?;
    }
    meta.ensure_alleles_loaded()?;
    let alleles = meta.sorted_sites()?.iter().map(site_to_catalog_record);
    engine.register_catalog_alleles(alleles)?;

    meta.ensure_samples_loaded()?;
    for (subject_id, entry) in meta.samples.iter() {
        engine.register_catalog_sample(CatalogSampleRecord {
            subject: GlobalSubjectId(subject_id),
            sample_name: entry.name().to_owned(),
            karyotype: entry.karyotype(),
        })?;
    }
    Ok(())
}

/// Stages `meta` into `engine`'s unified catalog metadata when the store already has unified
/// metadata enabled (so every `ingest`, `replace`, `delete`, and `compact` commit keeps
/// `meta_catalog` atomically up-to-date in the same flush without leaving legacy v0.2/v0.3 stores
/// forced into V9).
///
/// # Errors
/// Propagates [`sync_store_meta_into_catalog`] errors.
pub fn sync_store_meta_if_unified(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    if engine.has_catalog_metadata() {
        sync_store_meta_into_catalog(engine, meta)?;
    }
    Ok(())
}

/// Stages removal of erased alleles from unified catalog metadata when enabled.
///
/// # Errors
/// Returns storage or decoding errors when resolving erased allele windows.
pub fn remove_erased_alleles_if_unified(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    alleles: &std::collections::BTreeSet<warptile_core::AlleleUid>,
) -> Result<(), CoreError> {
    if !engine.has_catalog_metadata() || alleles.is_empty() {
        return Ok(());
    }
    let windows = meta.region_sites()?.all_windows();
    let window_alleles = meta.window_alleles()?;
    let mut to_remove = Vec::new();
    for window in windows {
        for uid in window_alleles.of(window)? {
            if alleles.contains(&uid) {
                to_remove.push((window, uid));
            }
        }
    }
    if !to_remove.is_empty() {
        engine.remove_catalog_alleles(to_remove)?;
    }
    Ok(())
}

/// Reconciles unified in-catalog metadata (`contigs`, `WALP`, `WCSP`) with `meta` after a
/// `delete`, `replace`, or crash-recovered `erasure::complete` finishes, removing both deleted
/// samples and pruned/unlisted alleles (`candidate_alleles` no longer present in `meta`).
///
/// # Errors
/// Returns KV, storage, or commit errors.
pub async fn reconcile_after_erasure_if_unified(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    candidate_alleles: &std::collections::BTreeSet<warptile_core::AlleleUid>,
) -> Result<(), CoreError> {
    if !engine.has_catalog_metadata() {
        return Ok(());
    }
    meta.ensure_alleles_loaded()?;
    if !candidate_alleles.is_empty() {
        let live_alleles: std::collections::BTreeSet<warptile_core::AlleleUid> =
            meta.sorted_sites()?.iter().map(|s| s.allele_uid).collect();
        let mut pruned = Vec::new();
        for &uid in candidate_alleles {
            if !live_alleles.contains(&uid)
                && let Some((contig, pos, _)) = warptile_catalog::allele_linear_locus(&uid)
            {
                pruned.push((WindowId::from_linear_pos(contig, pos).0, uid));
            }
        }
        if !pruned.is_empty() {
            engine.remove_catalog_alleles(pruned)?;
        }
    }
    meta.ensure_samples_loaded()?;
    let live_subjects: std::collections::BTreeSet<u64> =
        meta.samples.iter().map(|(id, _)| id).collect();
    for stripe in engine.known_stripes() {
        let page = engine.query_catalog_samples_in_stripe(stripe).await?;
        for rec in page.entries.values() {
            if !live_subjects.contains(&rec.subject.0) {
                engine.remove_catalog_sample(rec.subject)?;
            }
        }
    }
    sync_store_meta_into_catalog(engine, meta)?;
    engine.flush().await?;
    Ok(())
}

/// Queries alleles in `window` preferring `engine`'s unified in-catalog sharded `WALP` pages when
/// present (`query_catalog_alleles_in_window_opt` returns `Some`), falling back seamlessly to
/// `meta`'s v0.2/v0.3 `alleles.wmeta` sidecar when `None`.
///
/// # Errors
/// Returns KV, storage, or decoding errors.
#[allow(dead_code)]
pub async fn resolve_window_sites_unified(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    window: WindowId,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    if let Some(recs) = engine.query_catalog_alleles_in_window_opt(window).await? {
        return Ok(recs.into_iter().map(catalog_record_to_site).collect());
    }
    let mut regions = meta.region_sites()?;
    let batch = regions.read(window, window)?;
    let block = batch.window(window)?;
    block.sites()
}

fn site_to_catalog_record(site: &CohortVariantSite) -> CatalogAlleleRecord {
    CatalogAlleleRecord {
        contig: site.contig,
        pos_0based: site.pos_0based,
        ref_bases: site.ref_bases.clone(),
        alt_bases: site.alt_bases.clone(),
        allele_uid: site.allele_uid,
        variant_class: site.variant_class,
        record_id: site.record_id.clone(),
    }
}

#[allow(dead_code)]
fn catalog_record_to_site(rec: CatalogAlleleRecord) -> CohortVariantSite {
    CohortVariantSite {
        contig: rec.contig,
        pos_0based: rec.pos_0based,
        ref_bases: rec.ref_bases,
        alt_bases: rec.alt_bases,
        allele_uid: rec.allele_uid,
        variant_class: rec.variant_class,
        record_id: rec.record_id,
        svlen: None,
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use warptile_catalog::EngineConfig;
    use warptile_core::{
        AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor, SexKaryotype,
        VariantClass,
    };

    use super::*;

    #[tokio::test]
    async fn sync_and_resolve_unified_preserves_legacy_and_unified_stores() {
        let dir = tempfile::tempdir().unwrap();
        let mut engine = WarptileEngine::open_local(dir.path(), EngineConfig::default())
            .await
            .unwrap();
        let mut meta = StoreMeta::load_for_change(dir.path()).unwrap();
        let uid = AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: 500,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            },
        );
        meta.index_sites(vec![CohortVariantSite {
            contig: ContigId(1),
            pos_0based: 500,
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
            allele_uid: uid,
            variant_class: VariantClass::Snv,
            record_id: None,
            svlen: None,
        }]);
        meta.register_sample(1, "S1", SexKaryotype::XX).unwrap();
        meta.save().unwrap();

        let win = WindowId::from_linear_pos(ContigId(1), 500).0;
        // Legacy store path (meta_catalog == None) returns None from catalog opt and falls back.
        assert!(engine.catalog_contigs_opt().await.unwrap().is_none());
        let legacy_sites = resolve_window_sites_unified(&engine, &mut meta, win)
            .await
            .unwrap();
        assert_eq!(legacy_sites.len(), 1);
        assert_eq!(legacy_sites[0].allele_uid, uid);

        // Pre-register a contig length; sync_store_meta_into_catalog passes None and must keep it.
        engine
            .register_catalog_contig(
                ContigId(1),
                "chr1",
                Some(248_956_422),
                warptile_core::ContigPloidyKind::Autosome,
            )
            .unwrap();
        engine.flush().await.unwrap();

        // Sync into unified catalog metadata, flush, and resolve via WALP pages.
        sync_store_meta_into_catalog(&mut engine, &mut meta).unwrap();
        engine.flush().await.unwrap();
        assert!(engine.catalog_meta_ref().is_some());
        let contigs = engine.catalog_contigs_opt().await.unwrap().unwrap();
        assert_eq!(contigs.entries[&ContigId(1)].length, Some(248_956_422));
        let unified_sites = resolve_window_sites_unified(&engine, &mut meta, win)
            .await
            .unwrap();
        assert_eq!(unified_sites, legacy_sites);
    }
}
