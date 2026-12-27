//! Stores that lose the reply to a conditional write, or the connection before or after it.

use std::fmt;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};

use async_trait::async_trait;
use bytes::Bytes;
use futures_util::stream::BoxStream;
use object_store::client::{HttpError, HttpErrorKind};
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{
    CopyOptions, GetOptions, GetResult, ListResult, MultipartUpload, ObjectMeta, ObjectStore,
    PutMultipartOptions, PutOptions, PutPayload, PutResult, Result,
};
use warptile_core::CoreError;

use crate::frame::put_create_bytes;
use crate::kv::CatalogKvStore as _;
use crate::kv_object_store::{CasStrategy, ObjectStoreCatalogKv};

#[derive(Debug)]
struct LostReply {
    inner: InMemory,
    lose: AtomicBool,
    /// Writes until the connection holds again. Every second one is applied before it breaks.
    breaks: AtomicU32,
}

impl fmt::Display for LostReply {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("LostReply")
    }
}

#[async_trait]
impl ObjectStore for LostReply {
    async fn put_opts(&self, at: &Path, data: PutPayload, opts: PutOptions) -> Result<PutResult> {
        let left = self.breaks.load(Ordering::SeqCst);
        if left > 0 {
            self.breaks.store(left - 1, Ordering::SeqCst);
            if left.is_multiple_of(2) {
                let _ = self.inner.put_opts(at, data, opts).await;
            }
            let reset = std::io::Error::from(std::io::ErrorKind::ConnectionReset);
            return Err(object_store::Error::Generic {
                store: "test",
                source: Box::new(HttpError::new(HttpErrorKind::Interrupted, reset)),
            });
        }
        let first = self.inner.put_opts(at, data.clone(), opts.clone()).await?;
        if self.lose.load(Ordering::SeqCst) {
            // The client never saw `first`, so it sends the same request again.
            return self.inner.put_opts(at, data, opts).await;
        }
        Ok(first)
    }
    async fn put_multipart_opts(
        &self,
        at: &Path,
        opts: PutMultipartOptions,
    ) -> Result<Box<dyn MultipartUpload>> {
        self.inner.put_multipart_opts(at, opts).await
    }
    async fn get_opts(&self, at: &Path, opts: GetOptions) -> Result<GetResult> {
        self.inner.get_opts(at, opts).await
    }
    fn delete_stream(
        &self,
        at: BoxStream<'static, Result<Path>>,
    ) -> BoxStream<'static, Result<Path>> {
        self.inner.delete_stream(at)
    }
    fn list(&self, prefix: Option<&Path>) -> BoxStream<'static, Result<ObjectMeta>> {
        self.inner.list(prefix)
    }
    async fn list_with_delimiter(&self, prefix: Option<&Path>) -> Result<ListResult> {
        self.inner.list_with_delimiter(prefix).await
    }
    async fn copy_opts(&self, from: &Path, to: &Path, opts: CopyOptions) -> Result<()> {
        self.inner.copy_opts(from, to, opts).await
    }
}

fn lossy() -> Arc<dyn ObjectStore> {
    Arc::new(LostReply {
        inner: InMemory::new(),
        lose: AtomicBool::new(true),
        breaks: AtomicU32::new(0),
    })
}

#[tokio::test(start_paused = true)]
async fn writes_are_repeated_after_a_broken_connection() {
    for breaks in 0..=6 {
        let store = Arc::new(LostReply {
            inner: InMemory::new(),
            lose: AtomicBool::new(false),
            breaks: AtomicU32::new(breaks),
        });
        let shared: Arc<dyn ObjectStore> = store.clone();
        let put = |text: &'static [u8]| put_create_bytes(&shared, "x", Bytes::from_static(text));
        assert_eq!(put(b"1").await.is_ok(), breaks < 6, "{breaks}");
        // The object of another writer is neither replaced nor taken for the own one.
        store.breaks.store(breaks.min(5), Ordering::SeqCst);
        assert!(matches!(
            put(b"1").await,
            Err(CoreError::CasConflict { .. })
        ));
        let at = Path::from("x");
        let kept = store.inner.get_opts(&at, GetOptions::default()).await;
        assert_eq!(kept.unwrap().bytes().await.unwrap(), "1");
    }
}

#[tokio::test]
async fn catalog_writes_survive_a_lost_reply_and_still_detect_real_conflicts() {
    let kv = ObjectStoreCatalogKv::new(lossy(), "catalog", CasStrategy::ConditionalUpdate);
    let v1 = kv
        .put_if_not_exists("k", Bytes::from_static(b"a"))
        .await
        .unwrap();
    let v2 = kv
        .compare_and_swap("k", &v1, Bytes::from_static(b"b"))
        .await
        .unwrap();
    // The version returned after a lost reply must be usable for the next swap.
    let v3 = kv
        .compare_and_swap("k", &v2, Bytes::from_static(b"c"))
        .await
        .unwrap();
    assert_eq!(v3.seq, 3);

    // A stale writer loses, even when it writes the bytes that are already stored.
    assert!(matches!(
        kv.compare_and_swap("k", &v2, Bytes::from_static(b"c"))
            .await,
        Err(CoreError::CasConflict { .. })
    ));
    assert!(matches!(
        kv.put_if_not_exists("k", Bytes::from_static(b"c")).await,
        Err(CoreError::CasConflict { .. })
    ));
}

#[tokio::test]
async fn immutable_objects_survive_a_lost_reply_but_are_never_overwritten() {
    let store = lossy();
    put_create_bytes(&store, "blob/x", Bytes::from_static(b"1"))
        .await
        .unwrap();
    assert!(matches!(
        put_create_bytes(&store, "blob/x", Bytes::from_static(b"1")).await,
        Err(CoreError::CasConflict { .. })
    ));
}
