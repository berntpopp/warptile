//! Store URI parsing and `object_store` construction for local filesystem (`file://` / path)
//! and Google Cloud Storage (`gs://bucket[/prefix]`) catalog backends.

use std::path::PathBuf;
use std::sync::Arc;

use object_store::ObjectStore;
use object_store::gcp::GoogleCloudStorageBuilder;
use object_store::path::Path as ObjPath;
use object_store::prefix::PrefixStore;
use sha2::{Digest as _, Sha256};
use warptile_core::CoreError;

use crate::frame::store_err;
use crate::kv::{CasStrategy, ObjectStoreCatalogKv};

/// Parsed Warptile catalog store location.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum StoreUri {
    /// Local filesystem directory path (plain path or `file://...`).
    Local(PathBuf),
    /// Google Cloud Storage bucket and optional key prefix (`gs://bucket[/prefix]`).
    Gcs {
        /// GCS bucket name.
        bucket: String,
        /// Optional trimmed prefix inside the bucket (empty if rooted at bucket root).
        prefix: String,
    },
}

impl StoreUri {
    /// Parses a local path, `file://` URL, or `gs://bucket[/prefix]` URI.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the URI is empty, has an unsupported scheme, or omits the
    /// GCS bucket name.
    pub fn parse(raw: &str) -> Result<Self, CoreError> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return Err(CoreError::Codec("store URI cannot be empty".to_owned()));
        }
        if let Some(rest) = trimmed.strip_prefix("gs://") {
            let clean = rest.trim_matches('/');
            let (bucket, prefix) = match clean.split_once('/') {
                Some((b, p)) => (b, p.trim_matches('/')),
                None => (clean, ""),
            };
            if bucket.is_empty() {
                return Err(CoreError::Codec(format!(
                    "missing bucket name in GCS URI {raw:?}"
                )));
            }
            return Ok(Self::Gcs {
                bucket: bucket.to_owned(),
                prefix: prefix.to_owned(),
            });
        }
        if let Some(rest) = trimmed.strip_prefix("file://") {
            if rest.is_empty() {
                return Err(CoreError::Codec(format!("empty file:// URI {raw:?}")));
            }
            return Ok(Self::Local(PathBuf::from(rest)));
        }
        if trimmed.contains("://") {
            return Err(CoreError::Codec(format!(
                "unsupported store URI scheme in {raw:?} (expected local path, file://, or gs://)"
            )));
        }
        Ok(Self::Local(PathBuf::from(trimmed)))
    }

    /// Returns `true` when this store points to a remote cloud object store (`gs://`).
    #[must_use]
    pub const fn is_remote(&self) -> bool {
        matches!(self, Self::Gcs { .. })
    }

    /// Returns a deterministic 16-hex-character fingerprint of this store URI (used to derive
    /// collision-free local cache/state directories for remote stores).
    #[must_use]
    pub fn fingerprint_hex(&self) -> String {
        let canonical = match self {
            Self::Local(p) => format!("local:{}", p.display()),
            Self::Gcs { bucket, prefix } => format!("gs://{bucket}/{prefix}"),
        };
        let digest = Sha256::digest(canonical.as_bytes());
        let mut out = String::with_capacity(16);
        for byte in digest.iter().take(8) {
            use std::fmt::Write as _;
            let _ = write!(out, "{byte:02x}");
        }
        out
    }

    /// Constructs the backing `(Arc<dyn ObjectStore>, ObjectStoreCatalogKv)` pair for this URI.
    ///
    /// - `Local` uses `LocalFileSystem` with [`CasStrategy::VersionedCreate`].
    /// - `Gcs` uses [`GoogleCloudStorageBuilder::from_env`] (supporting GCE metadata ADC,
    ///   `GOOGLE_APPLICATION_CREDENTIALS`, or `GOOGLE_SERVICE_ACCOUNT`) with native single-RTT
    ///   `if-generation-match` [`CasStrategy::ConditionalUpdate`].
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if initializing the object store backend fails.
    pub fn build_store_and_kv(
        &self,
    ) -> Result<(Arc<dyn ObjectStore>, ObjectStoreCatalogKv), CoreError> {
        match self {
            Self::Local(dir) => {
                let kv = ObjectStoreCatalogKv::local(dir)?;
                Ok((kv.store().clone(), kv))
            }
            Self::Gcs { .. } => self.build_existing(),
        }
    }

    /// Like [`Self::build_store_and_kv`], but never creates a local store directory.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if a local directory does not exist, or
    /// [`CoreError::Storage`] if initializing the object store backend fails.
    pub fn build_existing(
        &self,
    ) -> Result<(Arc<dyn ObjectStore>, ObjectStoreCatalogKv), CoreError> {
        match self {
            Self::Local(dir) => {
                let kv = ObjectStoreCatalogKv::local_existing(dir)?;
                Ok((kv.store().clone(), kv))
            }
            Self::Gcs { bucket, prefix } => {
                let gcs = GoogleCloudStorageBuilder::from_env()
                    .with_bucket_name(bucket)
                    .build()
                    .map_err(|e| store_err(&e))?;
                let store: Arc<dyn ObjectStore> = if prefix.is_empty() {
                    Arc::new(gcs)
                } else {
                    Arc::new(PrefixStore::new(gcs, ObjPath::from(prefix.as_str())))
                };
                let kv = ObjectStoreCatalogKv::new(
                    store.clone(),
                    "catalog",
                    CasStrategy::ConditionalUpdate,
                );
                Ok((store, kv))
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::path::PathBuf;

    use super::StoreUri;

    #[test]
    fn parses_local_file_and_gcs_uris() {
        assert_eq!(
            StoreUri::parse("/tmp/warptile").unwrap(),
            StoreUri::Local(PathBuf::from("/tmp/warptile"))
        );
        assert_eq!(
            StoreUri::parse("file:///var/data/wt").unwrap(),
            StoreUri::Local(PathBuf::from("/var/data/wt"))
        );
        assert_eq!(
            StoreUri::parse("gs://my-bucket").unwrap(),
            StoreUri::Gcs {
                bucket: "my-bucket".to_owned(),
                prefix: String::new(),
            }
        );
        assert_eq!(
            StoreUri::parse("gs://my-bucket/scratch/tier-d/").unwrap(),
            StoreUri::Gcs {
                bucket: "my-bucket".to_owned(),
                prefix: "scratch/tier-d".to_owned(),
            }
        );
        assert!(StoreUri::parse("gs://").is_err());
        assert!(StoreUri::parse("s3://unsupported/path").is_err());
        assert!(StoreUri::parse("   ").is_err());
    }

    #[test]
    fn fingerprint_is_deterministic_and_16_hex_chars() {
        let a = StoreUri::parse("gs://b/p").unwrap().fingerprint_hex();
        let b = StoreUri::parse("gs://b/p/").unwrap().fingerprint_hex();
        assert_eq!(a, b);
        assert_eq!(a.len(), 16);
    }
}
