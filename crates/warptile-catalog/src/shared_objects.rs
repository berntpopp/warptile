//! Objects beside the catalog that several machines share: single objects that are replaced only by
//! whoever read their latest version, and immutable parts of files named by their SHA-256.

use std::collections::BTreeMap;
use std::sync::Arc;

use bytes::Bytes;
use object_store::path::Path;
use object_store::{
    Error, ObjectMeta, ObjectStore, ObjectStoreExt as _, PutMode, PutPayload, UpdateVersion,
};
use warptile_core::{CoreError, crash_point};

use crate::conditional_put::put_conditional;
use crate::engine_gc::list_all;
use crate::frame::{MAX_CONCURRENT_IO, delete_objects, run_bounded, sha256_hex, store_err};
use crate::store_uri::StoreUri;

const ROOT: &str = "meta";
const PARTS: &str = "meta/files";
/// Largest part. Each is one request, which must end before the client gives up on it.
pub const MAX_PART_BYTES: usize = 8 << 20;

/// Version of an object that [`SharedObjects::swap`] can replace.
#[derive(Debug, Clone)]
pub struct ObjectVersion(UpdateVersion);

/// The shared objects of a store.
#[derive(Debug, Clone)]
pub struct SharedObjects {
    store: Arc<dyn ObjectStore>,
}

impl SharedObjects {
    /// The shared objects of the store at `uri`. Sends nothing.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the client cannot be set up.
    pub fn open(uri: &StoreUri) -> Result<Self, CoreError> {
        Ok(Self::new(uri.build_existing()?.0))
    }

    /// The shared objects in `store`.
    #[must_use]
    pub const fn new(store: Arc<dyn ObjectStore>) -> Self {
        Self { store }
    }

    fn path(name: &str) -> Path {
        Path::from(format!("{ROOT}/{name}"))
    }

    fn part(digest: &str) -> Path {
        Path::from(format!("{PARTS}/{digest}"))
    }

    /// Content and version of the object `name`, if there is one.
    ///
    /// # Errors
    /// Returns storage errors.
    pub async fn read(&self, name: &str) -> Result<Option<(Bytes, ObjectVersion)>, CoreError> {
        let found = match self.store.get(&Self::path(name)).await {
            Ok(found) => found,
            Err(Error::NotFound { .. }) => return Ok(None),
            Err(e) => return Err(store_err(&e)),
        };
        let version = ObjectVersion(UpdateVersion {
            e_tag: found.meta.e_tag.clone(),
            version: found.meta.version.clone(),
        });
        let bytes = found.bytes().await.map_err(|e| store_err(&e))?;
        Ok(Some((bytes, version)))
    }

    /// Replaces the object `name` if its version is still `expected`, or creates it if that is
    /// `None`. Returns the new version, or `None` if another process was faster.
    ///
    /// # Errors
    /// Returns storage errors, after which the object may or may not have been replaced.
    pub async fn swap(
        &self,
        name: &str,
        expected: Option<&ObjectVersion>,
        bytes: Vec<u8>,
    ) -> Result<Option<ObjectVersion>, CoreError> {
        let mode = expected.map_or(PutMode::Create, |v| PutMode::Update(v.0.clone()));
        let payload = PutPayload::from(bytes);
        match put_conditional(&self.store, &Self::path(name), payload, mode).await {
            Ok(put) => Ok(Some(ObjectVersion(put.into()))),
            Err(
                Error::AlreadyExists { .. } | Error::Precondition { .. } | Error::NotFound { .. },
            ) => Ok(None),
            Err(e) => Err(store_err(&e)),
        }
    }

    /// Stores `parts`, each under its digest.
    ///
    /// # Errors
    /// Returns storage errors.
    pub async fn put_parts(&self, parts: Vec<(String, Bytes)>) -> Result<(), CoreError> {
        run_bounded(parts, MAX_CONCURRENT_IO, |(digest, bytes)| async move {
            crash_point();
            let put = self.store.put(&Self::part(&digest), bytes.into()).await;
            put.map(|_| ()).map_err(|e| store_err(&e))
        })
        .await
        .map(|_| ())
    }

    /// Reads and verifies one part; `None` if it was removed.
    ///
    /// # Errors
    /// Returns storage errors, and [`CoreError::Codec`] if the content is not that of `digest`.
    pub async fn read_part(&self, digest: &str) -> Result<Option<Bytes>, CoreError> {
        let found = match self.store.get(&Self::part(digest)).await {
            Ok(found) => found,
            Err(Error::NotFound { .. }) => return Ok(None),
            Err(e) => return Err(store_err(&e)),
        };
        let bytes = found.bytes().await.map_err(|e| store_err(&e))?;
        if sha256_hex(&bytes) != digest {
            return Err(CoreError::Codec(format!(
                "the shared object {PARTS}/{digest} is damaged"
            )));
        }
        Ok(Some(bytes))
    }

    /// Reads parts at the same time, in the order of `digests`; `None` if one was removed.
    ///
    /// # Errors
    /// Same as [`Self::read_part`].
    pub async fn read_parts(&self, digests: &[String]) -> Result<Option<Vec<Bytes>>, CoreError> {
        let numbered = digests.iter().enumerate();
        let read = run_bounded(numbered, MAX_CONCURRENT_IO, |(n, digest)| async move {
            Ok((n, self.read_part(digest).await?))
        });
        let mut parts = read.await?;
        parts.sort_unstable_by_key(|(n, _)| *n);
        Ok(parts.into_iter().map(|(_, bytes)| bytes).collect())
    }

    /// Removes parts and returns how many there were.
    ///
    /// # Errors
    /// Returns storage errors.
    pub async fn remove_parts(
        &self,
        digests: impl IntoIterator<Item = String>,
    ) -> Result<u64, CoreError> {
        let paths: Vec<Path> = digests.into_iter().map(|d| Self::part(&d)).collect();
        delete_objects(&self.store, paths).await
    }

    /// Digests and sizes of all stored parts.
    ///
    /// # Errors
    /// Returns storage errors.
    pub async fn parts(&self) -> Result<BTreeMap<String, u64>, CoreError> {
        let listed = list_all(&self.store, &Path::from(PARTS)).await?;
        let named = |file: ObjectMeta| Some((file.location.filename()?.to_owned(), file.size));
        Ok(listed.into_iter().filter_map(named).collect())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "shared_objects_tests.rs"]
mod tests;
