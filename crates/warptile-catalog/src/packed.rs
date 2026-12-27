//! Objects that hold many tiles, sidecars, summaries or annotation tables, one after the other.
//!
//! The catalog names such a piece by a key like `data/tiles/s0000000000_gen0000000001_000001048576_1f….wtls#4096-812-9a3c5e7d1b2f4a60`:
//! the object, the offset and length within it, and for tiles an identifier that they keep when they
//! are copied to another object. The name of the object states its length. A key without `#` names a
//! whole object, as written by releases before version 7 of the manifest. See
//! `docs/spec/packed-objects-v1.md`.

use std::collections::BTreeMap;
use std::ops::Range;
use std::sync::Arc;

use bytes::Bytes;
use object_store::path::Path;
use object_store::{ObjectStore, ObjectStoreExt as _};
use tokio::task::JoinSet;
use warptile_core::CoreError;

use crate::frame::{
    MAX_CONCURRENT_IO, fresh_object_uid, len_u64, put_create_bytes, run_bounded, store_err,
};

/// When data is packed into one object, and when objects are replaced because of their content.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PackLimits {
    /// An object is complete as soon as it has this size.
    pub object_bytes: u64,
    /// Objects of which less than this share, in percent, is still used are replaced.
    pub min_used_percent: u64,
    /// Objects below a quarter of `object_bytes` that one kind and stripe may have. If there are more,
    /// they are merged.
    pub max_small: usize,
}

impl PackLimits {
    const DEFAULT: Self = Self {
        object_bytes: 16 << 20,
        min_used_percent: 50,
        max_small: 64,
    };

    /// Limits for one of `writers` that collect data at the same time.
    pub(crate) fn shared_by(self, writers: usize) -> Self {
        let writers = u64::try_from(writers.max(1)).unwrap_or(u64::MAX);
        let share = self.object_bytes.saturating_mul(4) / writers;
        Self {
            object_bytes: share.clamp(self.object_bytes / 4, self.object_bytes),
            ..self
        }
    }

    /// Whether an object of `length` bytes counts as small.
    pub(crate) const fn is_small(self, length: u64) -> bool {
        length < self.object_bytes / 4
    }
}

impl Default for PackLimits {
    /// A debug build takes `object_bytes` from `WARPTILE_TEST_PACK_BYTES`, so that tests of the program
    /// can fill several objects.
    fn default() -> Self {
        #[cfg(debug_assertions)]
        if let Ok(bytes) = std::env::var("WARPTILE_TEST_PACK_BYTES")
            && let Ok(object_bytes) = bytes.parse()
        {
            return Self {
                object_bytes,
                ..Self::DEFAULT
            };
        }
        Self::DEFAULT
    }
}

/// Uploads of one [`Packer`] at the same time.
const UPLOADS_AT_ONCE: usize = 4;

/// Where the bytes behind a key are.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Place<'a> {
    pub(crate) object: &'a str,
    /// `None` for the whole object.
    pub(crate) range: Option<Range<u64>>,
}

impl<'a> Place<'a> {
    pub(crate) fn of(key: &'a str) -> Result<Self, CoreError> {
        let Some((object, rest)) = key.split_once('#') else {
            return Ok(Self {
                object: key,
                range: None,
            });
        };
        let mut numbers = rest.splitn(3, '-').map(str::parse::<u64>);
        let range = match (numbers.next(), numbers.next()) {
            (Some(Ok(start)), Some(Ok(length))) => start.checked_add(length).map(|end| start..end),
            _ => None,
        };
        let range = range.ok_or_else(|| CoreError::Codec(format!("invalid object key {key}")))?;
        Ok(Self {
            object,
            range: Some(range),
        })
    }

    /// The part `wanted` of the piece as a range of the object.
    pub(crate) fn within(&self, wanted: Range<u64>) -> Result<Range<u64>, CoreError> {
        let Some(piece) = &self.range else {
            return Ok(wanted);
        };
        let start = piece.start.checked_add(wanted.start);
        let end = piece.start.checked_add(wanted.end);
        match (start, end) {
            (Some(start), Some(end)) if start <= end && end <= piece.end => Ok(start..end),
            _ => Err(CoreError::Codec(format!(
                "range {wanted:?} exceeds a piece of {}",
                self.object
            ))),
        }
    }
}

/// The object that has the bytes behind `key`.
pub(crate) fn object_of(key: &str) -> &str {
    key.split_once('#').map_or(key, |(object, _)| object)
}

/// Names the data behind the key of a tile, wherever it is stored.
pub(crate) fn data_id(key: &str) -> &str {
    let piece = key.split_once('#').map(|(_, piece)| piece);
    let id = piece.and_then(|piece| piece.splitn(3, '-').nth(2));
    id.unwrap_or(key)
}

/// The key of `range` of `object`.
pub(crate) fn piece_key(object: &str, range: &Range<u64>, id: &str) -> String {
    let length = range.end.saturating_sub(range.start);
    let dash = if id.is_empty() { "" } else { "-" };
    format!("{object}#{}-{length}{dash}{id}", range.start)
}

/// The length that the name of a packed object states.
pub(crate) fn stated_length(object: &str) -> Option<u64> {
    let mut parts = object.rsplit('/').next()?.rsplit('_');
    let _uid = parts.next()?;
    parts.next()?.parse().ok()
}

/// Reads the bytes behind `key`.
///
/// # Errors
/// Returns storage errors, or [`CoreError::Codec`] for an invalid key.
pub async fn read_stored(store: &Arc<dyn ObjectStore>, key: &str) -> Result<Bytes, CoreError> {
    let place = Place::of(key)?;
    let path = Path::from(place.object);
    match place.range {
        Some(range) => store.get_range(&path, range).await,
        None => match store.get(&path).await {
            Ok(found) => found.bytes().await,
            Err(e) => Err(e),
        },
    }
    .map_err(|e| store_err(&e))
}

/// Places of keys with their position in the list, by object.
pub(crate) type ByObject<'a> = BTreeMap<&'a str, Vec<(usize, Option<Range<u64>>)>>;

/// Groups `keys` by the object that has them, since one request can fetch neighbouring ranges.
pub(crate) fn by_object<'a>(
    keys: impl IntoIterator<Item = &'a str>,
) -> Result<ByObject<'a>, CoreError> {
    let mut out = ByObject::new();
    for (i, key) in keys.into_iter().enumerate() {
        let place = Place::of(key)?;
        out.entry(place.object).or_default().push((i, place.range));
    }
    Ok(out)
}

/// Reads the bytes behind each of `keys`, neighbouring ones together.
pub(crate) async fn read_all_stored(
    store: &Arc<dyn ObjectStore>,
    keys: &[&str],
) -> Result<Vec<Bytes>, CoreError> {
    let read = run_bounded(
        by_object(keys.iter().copied())?,
        MAX_CONCURRENT_IO,
        |(object, places)| async move {
            let ranges: Option<Vec<_>> = places.iter().map(|(_, range)| range.clone()).collect();
            let found = match ranges {
                Some(ranges) => {
                    let found = store.get_ranges(&Path::from(object), &ranges).await;
                    found.map_err(|e| store_err(&e))?
                }
                None => vec![read_stored(store, object).await?; places.len()],
            };
            Ok(places.into_iter().map(|(i, _)| i).zip(found))
        },
    )
    .await?;
    let mut read: Vec<(usize, Bytes)> = read.into_iter().flatten().collect();
    read.sort_unstable_by_key(|(i, _)| *i);
    Ok(read.into_iter().map(|(_, bytes)| bytes).collect())
}

/// An item and the keys of its pieces.
type Stored<T> = (T, Vec<String>);

/// Collects pieces into objects and uploads each as soon as it is large enough.
pub(crate) struct Packer<T> {
    store: Arc<dyn ObjectStore>,
    /// Start of the names of the objects.
    prefix: String,
    extension: &'static str,
    limits: PackLimits,
    buffer: Vec<u8>,
    /// Items in `buffer` and the ranges of their pieces.
    items: Vec<(T, Vec<Range<u64>>)>,
    uploads: JoinSet<Result<Vec<Stored<T>>, CoreError>>,
    stored: Vec<Stored<T>>,
}

impl<T: Send + 'static> Packer<T> {
    /// Objects get names that start with `prefix`.
    pub(crate) fn new(
        store: &Arc<dyn ObjectStore>,
        prefix: String,
        extension: &'static str,
        limits: PackLimits,
    ) -> Self {
        Self {
            store: Arc::clone(store),
            prefix,
            extension,
            limits,
            buffer: Vec::new(),
            items: Vec::new(),
            uploads: JoinSet::new(),
            stored: Vec::new(),
        }
    }

    /// Adds an item, whose `pieces` stay together.
    ///
    /// # Errors
    /// Returns the error of an earlier upload.
    pub(crate) async fn add(&mut self, item: T, pieces: &[&[u8]]) -> Result<(), CoreError> {
        let mut ranges = Vec::with_capacity(pieces.len());
        for piece in pieces {
            let start = len_u64(self.buffer.len(), "packed object length")?;
            self.buffer.extend_from_slice(piece);
            ranges.push(start..len_u64(self.buffer.len(), "packed object length")?);
        }
        self.items.push((item, ranges));
        if len_u64(self.buffer.len(), "packed object length")? >= self.limits.object_bytes {
            self.upload().await?;
        }
        Ok(())
    }

    /// Starts to upload what was collected.
    async fn upload(&mut self) -> Result<(), CoreError> {
        if self.items.is_empty() {
            return Ok(());
        }
        while self.uploads.len() >= UPLOADS_AT_ONCE {
            self.collect_upload().await?;
        }
        let bytes = Bytes::from(std::mem::take(&mut self.buffer));
        let items = std::mem::take(&mut self.items);
        let object = format!(
            "{}{:012}_{}.{}",
            self.prefix,
            bytes.len(),
            fresh_object_uid()?,
            self.extension
        );
        let store = Arc::clone(&self.store);
        self.uploads.spawn(async move {
            put_create_bytes(&store, &object, bytes).await?;
            let keys = |ranges: Vec<Range<u64>>| {
                let keys = ranges.iter().map(|range| piece_key(&object, range, ""));
                keys.collect()
            };
            let stored = items.into_iter().map(|(item, ranges)| (item, keys(ranges)));
            Ok(stored.collect())
        });
        Ok(())
    }

    async fn collect_upload(&mut self) -> Result<(), CoreError> {
        if let Some(done) = self.uploads.join_next().await {
            let done =
                done.map_err(|e| CoreError::Storage(format!("an upload was stopped: {e}")))?;
            self.stored.extend(done?);
        }
        Ok(())
    }

    /// Waits for the uploads that were started.
    ///
    /// # Errors
    /// Returns the first error of an upload.
    pub(crate) async fn wait_for_uploads(&mut self) -> Result<(), CoreError> {
        while !self.uploads.is_empty() {
            self.collect_upload().await?;
        }
        Ok(())
    }

    /// Stores the rest and returns every item with the keys of its pieces, in any order. More can be
    /// added afterwards.
    ///
    /// # Errors
    /// Returns the first error of an upload.
    pub(crate) async fn finish(&mut self) -> Result<Vec<Stored<T>>, CoreError> {
        self.upload().await?;
        self.wait_for_uploads().await?;
        Ok(std::mem::take(&mut self.stored))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use object_store::memory::InMemory;

    #[test]
    fn keys_name_object_range_and_data() {
        let whole = "data/tiles/a.wtl";
        assert_eq!(Place::of(whole).unwrap().range, None);
        assert_eq!((object_of(whole), data_id(whole)), (whole, whole));
        let key = piece_key("data/tiles/x_000000000099_ab.wtls", &(10..30), "f00d");
        assert_eq!(key, "data/tiles/x_000000000099_ab.wtls#10-20-f00d");
        let place = Place::of(&key).unwrap();
        assert_eq!(place.range, Some(10..30));
        assert_eq!(place.within(5..20).unwrap(), 15..30);
        assert!(place.within(5..21).is_err());
        assert_eq!(data_id(&key), "f00d");
        assert_eq!(stated_length(object_of(&key)), Some(99));
        let nameless = piece_key("x", &(1..2), "");
        assert_eq!(data_id(&nameless), nameless);
        for bad in ["x#", "x#1", "x#a-b", "x#18446744073709551615-1"] {
            assert!(Place::of(bad).is_err(), "{bad}");
        }
    }

    #[tokio::test]
    async fn pieces_are_found_again() {
        let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
        let limits = PackLimits {
            object_bytes: 100,
            ..PackLimits::default()
        };
        let mut packer = Packer::new(&store, "data/x/".to_owned(), "bin", limits);
        for n in 1..=50_u8 {
            let long = vec![n; usize::from(n)];
            packer.add(n, &[&long, &[n, n]]).await.unwrap();
        }
        let stored = packer.finish().await.unwrap();
        assert_eq!(stored.len(), 50);
        let mut objects = std::collections::BTreeSet::new();
        for (n, keys) in &stored {
            let keys: Vec<&str> = keys.iter().map(String::as_str).collect();
            let read = read_all_stored(&store, &keys).await.unwrap();
            assert_eq!(read, [vec![*n; usize::from(*n)], vec![*n; 2]]);
            assert_eq!(read_stored(&store, keys[1]).await.unwrap(), read[1]);
            let object = object_of(keys[0]);
            let length = store.head(&Path::from(object)).await.unwrap().size;
            assert_eq!(stated_length(object), Some(length));
            objects.insert(object.to_owned());
        }
        assert!((5..20).contains(&objects.len()), "{}", objects.len());
        assert_eq!(packer.finish().await.unwrap(), []);
    }
}
