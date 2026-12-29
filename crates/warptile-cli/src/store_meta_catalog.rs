//! Backward-compatible bridge syncing `warptile-cli`'s [`StoreMeta`] with `warptile-catalog`'s
//! unified in-catalog metadata (`meta_catalog`, #29).
//!
//! Existing v0.2/v0.3 stores (`meta_catalog == None`) continue reading `warptile_meta/` seamlessly,
//! while new/migrated stores can resolve contigs, window-sharded alleles, and stripe-sharded
//! samples directly from the single atomic MVCC catalog root.

use warptile_catalog::{CatalogAlleleRecord, CatalogSampleRecord, WarptileEngine};
#[cfg(test)]
use warptile_core::WindowId;
use warptile_core::{CoreError, GlobalSubjectId};
use warptile_io::CohortVariantSite;

use crate::store_meta::StoreMeta;

/// Stages `meta`'s contigs, sites, and loaded samples into `engine`'s unified in-catalog
/// metadata so the next [`WarptileEngine::flush`] commits them atomically in `manifest/snap/{seq}`.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] if `meta` cannot load its sites/samples.
pub fn sync_store_meta_into_catalog(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(), CoreError> {
    for (id, name) in meta.contigs.iter() {
        let ploidy = meta.contigs.ploidy_kind(id);
        engine.register_catalog_contig(id, name, None, ploidy);
    }
    meta.ensure_alleles_loaded()?;
    let alleles = meta.sorted_sites()?.iter().map(site_to_catalog_record);
    engine.register_catalog_alleles(alleles);

    meta.ensure_samples_loaded()?;
    for (subject_id, entry) in meta.samples.iter() {
        engine.register_catalog_sample(CatalogSampleRecord {
            subject: GlobalSubjectId(subject_id),
            sample_name: entry.name().to_owned(),
            karyotype: entry.karyotype(),
        });
    }
    Ok(())
}

/// Queries alleles in `window` preferring `engine`'s unified in-catalog sharded `WALP` pages when
/// present, falling back seamlessly to `meta`'s v0.2/v0.3 `alleles.wmeta` sidecar.
///
/// # Errors
/// Returns KV, storage, or decoding errors.
#[cfg(test)]
pub async fn resolve_window_sites_unified(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    window: WindowId,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    if engine.catalog_meta_ref().is_some() {
        let recs = engine.query_catalog_alleles_in_window(window).await?;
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

#[cfg(test)]
fn catalog_record_to_site(rec: CatalogAlleleRecord) -> CohortVariantSite {
    CohortVariantSite {
        contig: rec.contig,
        pos_0based: rec.pos_0based,
        ref_bases: rec.ref_bases,
        alt_bases: rec.alt_bases,
        allele_uid: rec.allele_uid,
        variant_class: rec.variant_class,
        record_id: rec.record_id,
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
        }]);
        meta.register_sample(1, "S1", SexKaryotype::XX).unwrap();
        meta.save().unwrap();

        let win = WindowId::from_linear_pos(ContigId(1), 500).0;
        // Legacy store path (meta_catalog == None) resolves via alleles.wmeta.
        let legacy_sites = resolve_window_sites_unified(&engine, &mut meta, win)
            .await
            .unwrap();
        assert_eq!(legacy_sites.len(), 1);
        assert_eq!(legacy_sites[0].allele_uid, uid);

        // Sync into unified catalog metadata, flush, and resolve via WALP pages.
        sync_store_meta_into_catalog(&mut engine, &mut meta).unwrap();
        engine.flush().await.unwrap();
        assert!(engine.catalog_meta_ref().is_some());
        let unified_sites = resolve_window_sites_unified(&engine, &mut meta, win)
            .await
            .unwrap();
        assert_eq!(unified_sites, legacy_sites);
    }
}
