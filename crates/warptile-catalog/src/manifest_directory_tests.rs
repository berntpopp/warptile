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

#[derive(Debug)]
struct CountingObjectStore {
    inner: std::sync::Arc<dyn object_store::ObjectStore>,
    fetched_paths: std::sync::Arc<std::sync::Mutex<Vec<String>>>,
}

impl std::fmt::Display for CountingObjectStore {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "CountingObjectStore({})", self.inner)
    }
}

#[async_trait::async_trait]
impl object_store::ObjectStore for CountingObjectStore {
    async fn put_opts(
        &self,
        location: &object_store::path::Path,
        payload: object_store::PutPayload,
        opts: object_store::PutOptions,
    ) -> object_store::Result<object_store::PutResult> {
        self.inner.put_opts(location, payload, opts).await
    }

    async fn put_multipart_opts(
        &self,
        location: &object_store::path::Path,
        opts: object_store::PutMultipartOptions,
    ) -> object_store::Result<Box<dyn object_store::MultipartUpload>> {
        self.inner.put_multipart_opts(location, opts).await
    }

    async fn get_opts(
        &self,
        location: &object_store::path::Path,
        options: object_store::GetOptions,
    ) -> object_store::Result<object_store::GetResult> {
        self.fetched_paths
            .lock()
            .unwrap()
            .push(location.as_ref().to_owned());
        self.inner.get_opts(location, options).await
    }

    fn delete_stream(
        &self,
        locations: futures_util::stream::BoxStream<
            'static,
            object_store::Result<object_store::path::Path>,
        >,
    ) -> futures_util::stream::BoxStream<'static, object_store::Result<object_store::path::Path>>
    {
        self.inner.delete_stream(locations)
    }

    fn list(
        &self,
        prefix: Option<&object_store::path::Path>,
    ) -> futures_util::stream::BoxStream<'static, object_store::Result<object_store::ObjectMeta>>
    {
        self.inner.list(prefix)
    }

    async fn list_with_delimiter(
        &self,
        prefix: Option<&object_store::path::Path>,
    ) -> object_store::Result<object_store::ListResult> {
        self.inner.list_with_delimiter(prefix).await
    }

    async fn copy_opts(
        &self,
        from: &object_store::path::Path,
        to: &object_store::path::Path,
        opts: object_store::CopyOptions,
    ) -> object_store::Result<()> {
        self.inner.copy_opts(from, to, opts).await
    }
}

#[tokio::test]
async fn lazy_directory_open_performs_zero_l1_object_store_gets_even_with_durable_wal() {
    use crate::{
        CallsetSubmission, CasStrategy, EngineConfig, ObjectStoreCatalogKv, WarptileEngine,
    };
    use std::sync::Arc;
    use warptile_core::{
        CallsetId, GlobalSubjectId, LocalSubjectId, ModalitySlot, PartitionKind, SubjectStripeId,
    };

    let dir = tempfile::tempdir().unwrap();
    let cfg = EngineConfig {
        durable_wal: true,
        ..EngineConfig::default()
    };
    let mut engine = WarptileEngine::open_local(dir.path(), cfg).await.unwrap();
    for i in 0_u32..3 {
        let subj = GlobalSubjectId::from_stripe_and_local(SubjectStripeId(i), LocalSubjectId(0));
        let mut sub = CallsetSubmission::new(
            CallsetId(u64::from(i) + 1),
            subj,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
        );
        sub.capsule_bytes = format!("cap-{i}").into_bytes();
        engine.ingest_callset(sub).await.unwrap();
    }
    engine.enable_two_level_directory().await.unwrap();
    engine.flush().await.unwrap();
    // Compact all stripes so wal_segments is empty (clean quiescent durable_wal store, A-M1),
    // and clean up folded WAL segments.
    for i in 0_u32..3 {
        engine
            .compact_stripe(SubjectStripeId(i), crate::CompactionOptions { force: true })
            .await
            .unwrap();
    }
    engine
        .clean_up(crate::CleanupScope {
            exclusive: true,
            dry_run: false,
        })
        .await
        .unwrap();

    let local: Arc<dyn object_store::ObjectStore> =
        Arc::new(object_store::local::LocalFileSystem::new_with_prefix(dir.path()).unwrap());
    let fetched_paths = Arc::new(std::sync::Mutex::new(Vec::<String>::new()));
    let counting: Arc<dyn object_store::ObjectStore> = Arc::new(CountingObjectStore {
        inner: local,
        fetched_paths: Arc::clone(&fetched_paths),
    });
    let kv = ObjectStoreCatalogKv::new(
        Arc::clone(&counting),
        "catalog",
        CasStrategy::VersionedCreate,
    );
    let lazy_cfg = EngineConfig {
        durable_wal: true,
        lazy_directory: true,
        ..EngineConfig::default()
    };
    let mut lazy = WarptileEngine::open_readonly(counting, kv, lazy_cfg)
        .await
        .unwrap();
    assert!(lazy.is_lazy_readonly());
    let gets = fetched_paths.lock().unwrap().clone();
    // Only root manifest pointer + root snapshot (and optional WAL tail check) may be read;
    // ZERO L1/L2 directory shards (`k646972` = "dir") or partition pages (`tile`/`cs`/`pack`/`vec`)!
    let l1_or_partition_gets: Vec<&String> = gets
        .iter()
        .filter(|p| {
            p.contains("k646972")
                || p.contains("k74696c65")
                || p.contains("k6373")
                || p.contains("k7061636b")
                || p.contains("k766563")
                || p.contains("k6d657461")
        })
        .collect();
    assert!(
        l1_or_partition_gets.is_empty(),
        "lazy_directory open must issue 0 L1/L2 or partition GETs; all gets: {gets:?}"
    );
    // Also verify total GETs is small O(1) (pointer + snapshot, never O(stripes)).
    assert!(
        gets.len() <= 4,
        "lazy_directory open must be O(1) GETs; got: {gets:?}"
    );
    // Mutations must fail closed on lazy_readonly handles (A-B2).
    assert!(lazy.flush().await.is_err());
    assert!(lazy.enable_two_level_directory().await.is_err());
}
