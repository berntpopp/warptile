//! Reads objects of a store for synchronous queries.

use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::ops::Range;
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, mpsc};
use std::thread;

use bytes::Bytes;
use object_store::ObjectStore;
use object_store::ObjectStoreExt as _;
use object_store::path::Path;
use tokio::sync::mpsc as tokio_mpsc;
use warptile_core::CoreError;

use crate::frame::store_err;
use crate::packed::{Place, by_object};
use crate::tile_read_ahead::ReadAhead;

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

/// Ranges of an object, or `None` for all of it.
struct FetchRequest {
    object: String,
    ranges: Option<Vec<Range<u64>>>,
    reply: mpsc::SyncSender<Result<Vec<Bytes>, CoreError>>,
}

type Reply = mpsc::Receiver<Result<Vec<Bytes>, CoreError>>;

fn received(reply: &Reply) -> Result<Vec<Bytes>, CoreError> {
    let reply = reply.recv();
    reply.map_err(|_| CoreError::Storage("tile cache I/O worker dropped reply".to_owned()))?
}

fn only(read: Vec<Bytes>) -> Result<Bytes, CoreError> {
    let first = read.into_iter().next();
    first.ok_or_else(|| CoreError::Storage("nothing was read".to_owned()))
}

async fn fetch(
    store: &Arc<dyn ObjectStore>,
    object: &str,
    ranges: Option<&[Range<u64>]>,
) -> Result<Vec<Bytes>, CoreError> {
    let path = Path::from(object);
    match ranges {
        // Several ranges near each other become one request.
        Some([range]) => store.get_range(&path, range.clone()).await.map(|b| vec![b]),
        Some(ranges) => store.get_ranges(&path, ranges).await,
        None => match store.get(&path).await {
            Ok(found) => found.bytes().await.map(|b| vec![b]),
            Err(e) => Err(e),
        },
    }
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
    pub(crate) ahead: ReadAhead,
    /// Requests to the store, or reads of local files.
    requests: AtomicU64,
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
                        let ranges = req.ranges.as_deref();
                        let _ = req.reply.send(fetch(&store, &req.object, ranges).await);
                    });
                }
            });
        });
        Self {
            tx,
            local_root: None,
            ahead: ReadAhead::default(),
            requests: AtomicU64::new(0),
        }
    }

    /// Reads `ranges` of a local file, or all of it. `None` if there is any difficulty, for which the
    /// store has the errors.
    fn local(&self, object: &str, ranges: Option<&[Range<u64>]>) -> Option<Vec<Bytes>> {
        let plain = |c: char| c.is_ascii_alphanumeric() || "/_-.".contains(c);
        if object.starts_with('/') || object.contains("..") || !object.chars().all(plain) {
            return None;
        }
        let mut file = File::open(self.local_root.as_ref()?.join(object)).ok()?;
        let read = match ranges {
            Some(ranges) => ranges.iter().map(|r| read_part(&mut file, r)).collect(),
            None => read_all(file).map(|all| vec![all]),
        };
        read.ok()
    }

    fn request(&self, object: &str, ranges: Option<Vec<Range<u64>>>) -> Result<Reply, CoreError> {
        let (reply, receiver) = mpsc::sync_channel(1);
        let object = object.to_owned();
        self.tx
            .send(FetchRequest {
                object,
                ranges,
                reply,
            })
            .map_err(|_| CoreError::Storage("tile cache I/O worker shut down".to_owned()))?;
        Ok(receiver)
    }

    pub(crate) fn requests(&self) -> u64 {
        self.requests.load(Ordering::Relaxed)
    }

    /// `ranges` from a block that was read ahead or is now, see [`crate::tile_read_ahead`].
    /// `are_pieces` tells that `ranges` are not just parts of a piece, whose reader stays there.
    fn block_pieces(
        &self,
        object: &str,
        ranges: &[Range<u64>],
        are_pieces: bool,
    ) -> Option<Vec<Bytes>> {
        let start = ranges.iter().map(|r| r.start).min()?;
        let end = ranges.iter().map(|r| r.end).max()?;
        let block = if are_pieces {
            self.ahead.block_for(object, &(start..end))
        } else {
            self.ahead.block_with(object, &(start..end))
        }?;
        let read = || {
            let read = self.read(object, Some(vec![block.range.clone()]));
            read.and_then(only).ok()
        };
        block.pieces(ranges, read)
    }

    fn read(&self, object: &str, ranges: Option<Vec<Range<u64>>>) -> Result<Vec<Bytes>, CoreError> {
        self.requests.fetch_add(1, Ordering::Relaxed);
        if let Some(found) = self.local(object, ranges.as_deref()) {
            return Ok(found);
        }
        received(&self.request(object, ranges)?)
    }

    fn read_or_find(
        &self,
        object: &str,
        ranges: Option<Vec<Range<u64>>>,
        are_pieces: bool,
    ) -> Result<Vec<Bytes>, CoreError> {
        let found = ranges.as_ref();
        let found = found.and_then(|r| self.block_pieces(object, r, are_pieces));
        found.map_or_else(|| self.read(object, ranges), Ok)
    }

    /// Reads all bytes behind `key`, see [`crate::packed`].
    pub(crate) fn fetch_sync(&self, key: &str) -> Result<Bytes, CoreError> {
        let place = Place::of(key)?;
        let ranges = place.range.map(|range| vec![range]);
        only(self.read_or_find(place.object, ranges, true)?)
    }

    /// Reads the bytes behind several keys at the same time, those of one object together.
    pub(crate) fn fetch_all_sync(&self, keys: &[&str]) -> Result<Vec<Bytes>, CoreError> {
        let mut out = vec![Bytes::new(); keys.len()];
        let mut replies = Vec::new();
        for (object, places) in by_object(keys.iter().copied())? {
            let (slots, ranges): (Vec<usize>, Vec<_>) = places.into_iter().unzip();
            let ranges: Option<Vec<_>> = ranges.into_iter().collect();
            let found = ranges
                .as_ref()
                .and_then(|r| self.block_pieces(object, r, true));
            let found = found.or_else(|| {
                self.requests.fetch_add(1, Ordering::Relaxed);
                self.local(object, ranges.as_deref())
            });
            replies.push(match found {
                Some(found) => (slots, Ok(found)),
                None => (slots, Err(self.request(object, ranges)?)),
            });
        }
        for (slots, reply) in replies {
            let found = reply.or_else(|reply| received(&reply))?;
            let is_whole = found.len() < slots.len();
            for (i, slot) in slots.into_iter().enumerate() {
                // A whole object that is named twice was read once.
                let bytes = found.get(if is_whole { 0 } else { i });
                if let (Some(out), Some(bytes)) = (out.get_mut(slot), bytes) {
                    out.clone_from(bytes);
                }
            }
        }
        Ok(out)
    }

    pub(crate) fn fetch_range_sync(
        &self,
        key: &str,
        range: Range<u64>,
    ) -> Result<Bytes, CoreError> {
        only(self.fetch_ranges_sync(key, vec![range])?)
    }

    /// Reads parts of the bytes behind `key`.
    pub(crate) fn fetch_ranges_sync(
        &self,
        key: &str,
        ranges: Vec<Range<u64>>,
    ) -> Result<Vec<Bytes>, CoreError> {
        let place = Place::of(key)?;
        let ranges = ranges.into_iter().map(|range| place.within(range));
        let ranges = ranges.collect::<Result<Vec<_>, _>>()?;
        let is_piece = matches!((&ranges[..], &place.range), ([one], Some(all)) if one == all);
        self.read_or_find(place.object, Some(ranges), is_piece)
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
            let all = fetcher.fetch_all_sync(&["a.wtl", "a.wtl"]);
            assert_eq!(all.unwrap(), ["0123456789", "0123456789"]);
            assert!(fetcher.fetch_all_sync(&["a.wtl", "b.wtl"]).is_err());
            assert!(fetcher.fetch_sync("b.wtl").is_err());
            assert!(fetcher.fetch_range_sync("a.wtl", 20..21).is_err());
        }
        for fetcher in [&through_store, &direct] {
            let keys = ["a.wtl#4-3-id", "a.wtl#0-2"];
            assert_eq!(fetcher.fetch_all_sync(&keys).unwrap(), ["456", "01"]);
            assert_eq!(fetcher.fetch_sync(keys[0]).unwrap(), "456");
            assert_eq!(fetcher.fetch_range_sync(keys[0], 1..3).unwrap(), "56");
            assert!(fetcher.fetch_range_sync(keys[0], 1..4).is_err());
        }
        assert!(direct.local("a.wtl", None).is_some());
        let outside = dir.path().join("secret");
        for key in ["../secret", outside.to_str().unwrap()] {
            assert!(direct.local(key, None).is_none(), "{key}");
        }
    }
}
