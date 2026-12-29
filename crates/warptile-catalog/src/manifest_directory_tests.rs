use super::*;
use crate::kv::InMemoryCatalogKv;
use warptile_core::ContigId;

#[tokio::test]
async fn two_level_directory_roundtrips_and_loads_only_touched_shard() {
    let kv = InMemoryCatalogKv::new();
    let manifests = ManifestManager::new(kv, "cat");
    let mut dir = PagedCatalogDirectory::new(ManifestDirectoryRoot::default());

    let mut updates = BTreeMap::new();
    // Populate 4 distinct L1 stripe supergroups (stripes 0, 256, 512, 768).
    for supergroup in 0_u32..4 {
        let stripe = SubjectStripeId(supergroup * 256);
        for w in 0_u32..5 {
            let page = WindowPageId::of_tile(
                WindowId {
                    contig: ContigId(1),
                    window_idx: w * 256,
                },
                stripe,
            );
            updates.insert(
                page,
                Some(format!("cat/tile/p00001_{w:08}_{supergroup}.kvp")),
            );
        }
    }
    dir.apply_tile_updates(&manifests, &updates).await.unwrap();
    assert_eq!(dir.root().tile_shards.len(), 4);
    assert_eq!(dir.root().total_tile_pages, 20);

    // Cold open on a fresh reader: 0 reads until queried.
    let mut reader = PagedCatalogDirectory::new(dir.into_root());
    assert_eq!(reader.stats().shards_read, 0);

    // Querying stripe 512 reads ONLY 1 L1 shard out of 4.
    let stripe_pages = reader
        .tile_pages_for_stripe(&manifests, SubjectStripeId(512))
        .await
        .unwrap();
    assert_eq!(stripe_pages.len(), 5);
    assert_eq!(reader.stats().shards_read, 1);

    // Mutating 1 page on stripe 512 writes ONLY 1 L1 shard (leaving the other 3 untouched).
    let mut single_update = BTreeMap::new();
    let target_page = WindowPageId::of_tile(
        WindowId {
            contig: ContigId(1),
            window_idx: 256,
        },
        SubjectStripeId(512),
    );
    single_update.insert(target_page, Some("cat/tile/updated.kvp".to_owned()));
    reader
        .apply_tile_updates(&manifests, &single_update)
        .await
        .unwrap();
    assert_eq!(reader.stats().shards_written, 1);
    assert_eq!(
        reader
            .get_tile_page(&manifests, target_page)
            .await
            .unwrap()
            .as_deref(),
        Some("cat/tile/updated.kvp")
    );
}
