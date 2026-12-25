//! Reads objects of a store for synchronous queries.

use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::ops::Range;
use std::path::PathBuf;
use std::sync::{Arc, mpsc};
use std::thread;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tokio::sync::mpsc as tokio_mpsc;
use warptile_core::CoreError;

use crate::frame::store_err;

fn read_all(mut file: File) -> std::io::Result<Bytes> {
    let mut out = Vec::new();
    file.read_to_end(&mut out)?;
    Ok(out.into())
}

/// Reads a range, which must lie within the file.
fn read_part(file: &mut File, range: &Range<u64>) -> std::io::Result<Bytes> {
    let length = usize::try_from(range.end.saturating_sub(range.start));
    let within = range.start < range.end && range.end <= file.metadata()?.len();
    let length = length.ok().filter(|_| within);
    let length = length.ok_or(std::io::ErrorKind::UnexpectedEof)?;
    let mut out = vec![0; length];
    file.seek(SeekFrom::Start(range.start))?;
    file.read_exact(&mut out)?;
    Ok(out.into())
}

enum FetchRequest {
    Single {
        key: String,
        reply: mpsc::SyncSender<Result<Bytes, CoreError>>,
    },
    Pair {
        key_a: String,
        key_b: String,
        reply: mpsc::SyncSender<Result<(Bytes, Bytes), CoreError>>,
    },
    Range {
        key: String,
        range: Range<u64>,
        reply: mpsc::SyncSender<Result<Bytes, CoreError>>,
    },
    Ranges {
        key: String,
        ranges: Vec<Range<u64>>,
        reply: mpsc::SyncSender<Result<Vec<Bytes>, CoreError>>,
    },
}

async fn fetch_object(store: &Arc<dyn ObjectStore>, key: &str) -> Result<Bytes, CoreError> {
    let get_res = store
        .get(&Path::from(key))
        .await
        .map_err(|e| store_err(&e))?;
    get_res.bytes().await.map_err(|e| store_err(&e))
}

async fn fetch_range(
    store: &Arc<dyn ObjectStore>,
    key: &str,
    range: Range<u64>,
) -> Result<Bytes, CoreError> {
    store
        .get_range(&Path::from(key), range)
        .await
        .map_err(|e| store_err(&e))
}

async fn fetch_ranges(
    store: &Arc<dyn ObjectStore>,
    key: &str,
    ranges: &[Range<u64>],
) -> Result<Vec<Bytes>, CoreError> {
    store
        .get_ranges(&Path::from(key), ranges)
        .await
        .map_err(|e| store_err(&e))
}

/// Dedicated background I/O bridge executing `ObjectStore::get`, `get_range`, and `get_ranges`
/// safely on its own lightweight single-threaded Tokio reactor so synchronous queries
/// (`query_locus_an`, `query_region_summary`) lazy-load `.wtl` objects concurrently on cache miss
/// without blocking or panicking inside caller `current_thread` Tokio runtimes.
pub(crate) struct Fetcher {
    tx: tokio_mpsc::UnboundedSender<FetchRequest>,
    /// Directory of a local store. Its files are read by the thread that needs them, because
    /// handing a small one from thread to thread takes longer than reading it.
    pub(crate) local_root: Option<PathBuf>,
}

impl std::fmt::Debug for Fetcher {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Fetcher").finish_non_exhaustive()
    }
}

impl Fetcher {
    pub(crate) fn new(store: Arc<dyn ObjectStore>) -> Self {
        let (tx, mut rx) = tokio_mpsc::unbounded_channel::<FetchRequest>();
        thread::spawn(move || {
            let Ok(rt) = tokio::runtime::Builder::new_current_thread()
                .enable_all()
                .build()
            else {
                return;
            };
            rt.block_on(async move {
                while let Some(req) = rx.recv().await {
                    let store = Arc::clone(&store);
                    tokio::spawn(async move {
                        match req {
                            FetchRequest::Single { key, reply } => {
                                let res = fetch_object(&store, &key).await;
                                let _ = reply.send(res);
                            }
                            FetchRequest::Pair {
                                key_a,
                                key_b,
                                reply,
                            } => {
                                let res = tokio::try_join!(
                                    fetch_object(&store, &key_a),
                                    fetch_object(&store, &key_b),
                                );
                                let _ = reply.send(res);
                            }
                            FetchRequest::Range { key, range, reply } => {
                                let res = fetch_range(&store, &key, range).await;
                                let _ = reply.send(res);
                            }
                            FetchRequest::Ranges { key, ranges, reply } => {
                                let res = fetch_ranges(&store, &key, &ranges).await;
                                let _ = reply.send(res);
                            }
                        }
                    });
                }
            });
        });
        Self {
            tx,
            local_root: None,
        }
    }

    /// Reads parts of a local file. `None` if there is any difficulty, for which the store has the
    /// errors.
    fn local<T>(&self, key: &str, read: impl FnOnce(File) -> std::io::Result<T>) -> Option<T> {
        let plain = |c: char| c.is_ascii_alphanumeric() || "/_-.".contains(c);
        if key.starts_with('/') || key.contains("..") || !key.chars().all(plain) {
            return None;
        }
        File::open(self.local_root.as_ref()?.join(key))
            .and_then(read)
            .ok()
    }

    pub(crate) fn fetch_sync(&self, key: &str) -> Result<Bytes, CoreError> {
        if let Some(found) = self.local(key, read_all) {
            return Ok(found);
        }
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Single {
                key: key.to_owned(),
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }

    pub(crate) fn fetch_pair_sync(
        &self,
        key_a: &str,
        key_b: &str,
    ) -> Result<(Bytes, Bytes), CoreError> {
        if let Some(a) = self.local(key_a, read_all)
            && let Some(b) = self.local(key_b, read_all)
        {
            return Ok((a, b));
        }
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Pair {
                key_a: key_a.to_owned(),
                key_b: key_b.to_owned(),
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }

    pub(crate) fn fetch_range_sync(
        &self,
        key: &str,
        range: Range<u64>,
    ) -> Result<Bytes, CoreError> {
        if let Some(found) = self.local(key, |mut file| read_part(&mut file, &range)) {
            return Ok(found);
        }
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Range {
                key: key.to_owned(),
                range,
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }

    pub(crate) fn fetch_ranges_sync(
        &self,
        key: &str,
        ranges: Vec<Range<u64>>,
    ) -> Result<Vec<Bytes>, CoreError> {
        let read = |mut file| ranges.iter().map(|r| read_part(&mut file, r)).collect();
        if let Some(found) = self.local(key, read) {
            return Ok(found);
        }
        let (reply_tx, reply_rx) = mpsc::sync_channel(1);
        self.tx
            .send(FetchRequest::Ranges {
                key: key.to_owned(),
                ranges,
                reply: reply_tx,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        reply_rx
            .recv()
            .map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn local_files_are_read_like_the_store_does() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path().join("store");
        std::fs::create_dir(&root).unwrap();
        std::fs::write(root.join("a.wtl"), b"0123456789").unwrap();
        std::fs::write(dir.path().join("secret"), b"x").unwrap();
        let open = || object_store::local::LocalFileSystem::new_with_prefix(&root).unwrap();
        let through_store = Fetcher::new(Arc::new(open()));
        let mut direct = Fetcher::new(Arc::new(open()));
        direct.local_root = Some(root.clone());
        for fetcher in [&through_store, &direct] {
            assert_eq!(fetcher.fetch_sync("a.wtl").unwrap(), "0123456789");
            assert_eq!(fetcher.fetch_range_sync("a.wtl", 2..5).unwrap(), "234");
            let parts = fetcher.fetch_ranges_sync("a.wtl", vec![8..10, 0..1]);
            assert_eq!(parts.unwrap(), ["89", "0"]);
            assert!(fetcher.fetch_sync("b.wtl").is_err());
            assert!(fetcher.fetch_range_sync("a.wtl", 20..21).is_err());
        }
        assert!(direct.local("a.wtl", read_all).is_some());
        let outside = dir.path().join("secret");
        for key in ["../secret", outside.to_str().unwrap()] {
            assert!(direct.local(key, read_all).is_none(), "{key}");
        }
    }
}
