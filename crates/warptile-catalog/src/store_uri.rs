//! Multi-cloud store URI parsing and `object_store` construction for local filesystem
//! (`file://` / path), Google Cloud Storage (`gs://`), AWS S3 / `MinIO` / Ceph RGW / Cloudflare R2
//! (`s3://`), Azure Blob / ADLS Gen2 (`az://`, `abfs://`, `abfss://`), and read-only HTTP(S)
//! (`http://`, `https://`), with optional bounded `NVMe` [`DiskCacheObjectStore`] wrapping.

use std::path::PathBuf;
use std::sync::Arc;

use object_store::ObjectStore;
use object_store::azure::MicrosoftAzureBuilder;
use object_store::gcp::GoogleCloudStorageBuilder;
use object_store::http::HttpBuilder;
use object_store::path::Path as ObjPath;
use object_store::prefix::PrefixStore;
use sha2::{Digest as _, Sha256};
use warptile_core::CoreError;

use crate::disk_cache::{DiskCacheConfig, DiskCacheObjectStore};
use crate::frame::store_err;
use crate::kv::{CasStrategy, ObjectStoreCatalogKv};
use crate::store_uri_s3::{S3ObjectStore, S3StoreConfig};

/// Optional backend overrides for cloud stores (custom S3/`MinIO`/R2 endpoints, `NVMe` disk cache).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct StoreUriOptions {
    /// Custom S3/`MinIO`/Ceph/R2 endpoint URL (overrides `AWS_ENDPOINT_URL`).
    pub endpoint: Option<String>,
    /// Cloud region override (overrides `AWS_REGION`).
    pub region: Option<String>,
    /// Permit plaintext `http://` for local S3/`MinIO` endpoints.
    pub allow_http: Option<bool>,
    /// Optional bounded local `NVMe` disk cache wrapping remote stores.
    pub disk_cache: Option<DiskCacheConfig>,
}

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
    /// Amazon S3, `MinIO`, Ceph RGW, or Cloudflare R2 (`s3://bucket[/prefix]`).
    S3 {
        /// Bucket name.
        bucket: String,
        /// Optional trimmed prefix inside the bucket.
        prefix: String,
    },
    /// Azure Blob Storage / ADLS Gen2 (`az://container[/prefix]` or `abfs[s]://container@account...`).
    Azure {
        /// Storage container / filesystem name.
        container: String,
        /// Optional Azure storage account name parsed from `abfs[s]://container@account...`.
        account: Option<String>,
        /// Optional trimmed prefix inside the container.
        prefix: String,
    },
    /// Read-only HTTP / HTTPS object store (`http://host[:port][/prefix]`, `https://...`).
    Http {
        /// Base origin URL (`scheme://host[:port]`).
        base_url: String,
        /// Optional trimmed path prefix.
        prefix: String,
    },
}

impl StoreUri {
    /// Parses a local path, `file://`, `gs://`, `s3://`, `az://`, `abfs[s]://`, or `http[s]://` URI.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the URI is empty, has an unsupported scheme, or omits the
    /// bucket/container/host.
    pub fn parse(raw: &str) -> Result<Self, CoreError> {
        let trimmed = raw.trim();
        if trimmed.is_empty() {
            return Err(CoreError::Codec("store URI cannot be empty".to_owned()));
        }
        if let Some(rest) = trimmed.strip_prefix("gs://") {
            let (bucket, prefix) = split_bucket_prefix(rest, "GCS", raw)?;
            return Ok(Self::Gcs { bucket, prefix });
        }
        if let Some(rest) = trimmed.strip_prefix("s3://") {
            let (bucket, prefix) = split_bucket_prefix(rest, "S3", raw)?;
            return Ok(Self::S3 { bucket, prefix });
        }
        if let Some(rest) = trimmed.strip_prefix("az://") {
            let (container, prefix) = split_bucket_prefix(rest, "Azure", raw)?;
            return Ok(Self::Azure {
                container,
                account: None,
                prefix,
            });
        }
        if let Some(rest) = trimmed
            .strip_prefix("abfss://")
            .or_else(|| trimmed.strip_prefix("abfs://"))
        {
            return parse_abfs_uri(rest, raw);
        }
        if trimmed.starts_with("http://") || trimmed.starts_with("https://") {
            return parse_http_uri(trimmed);
        }
        if let Some(rest) = trimmed.strip_prefix("file://") {
            if rest.is_empty() {
                return Err(CoreError::Codec(format!("empty file:// URI {raw:?}")));
            }
            return Ok(Self::Local(PathBuf::from(rest)));
        }
        if trimmed.contains("://") {
            return Err(CoreError::Codec(format!(
                "unsupported store URI scheme in {raw:?} (expected local path, file://, gs://, s3://, az://, abfs[s]://, or http[s]://)"
            )));
        }
        Ok(Self::Local(PathBuf::from(trimmed)))
    }

    /// Returns `true` when this store points to a remote cloud or HTTP object store.
    #[must_use]
    pub const fn is_remote(&self) -> bool {
        !matches!(self, Self::Local(_))
    }

    /// Returns a deterministic 16-hex-character fingerprint of this store URI (incorporating any
    /// endpoint/region/account environment defaults) to isolate cache/state directories and KMS AAD.
    #[must_use]
    pub fn fingerprint_hex(&self) -> String {
        self.fingerprint_hex_with_options(&StoreUriOptions::default())
    }

    /// Returns a deterministic 16-hex-character fingerprint incorporating explicit [`StoreUriOptions`]
    /// (`endpoint`, `region`) and cloud environment defaults so distinct endpoints/accounts hosting
    /// the same bucket name never collide in cache namespaces or KMS AAD.
    #[must_use]
    pub fn fingerprint_hex_with_options(&self, opts: &StoreUriOptions) -> String {
        let canonical = match self {
            Self::Local(p) => format!("local:{}", p.display()),
            Self::Gcs { bucket, prefix } => format!("gs://{bucket}/{prefix}"),
            Self::S3 { bucket, prefix } => {
                let ep = opts
                    .endpoint
                    .clone()
                    .or_else(|| std::env::var("AWS_ENDPOINT_URL").ok())
                    .unwrap_or_default();
                let reg = opts
                    .region
                    .clone()
                    .or_else(|| std::env::var("AWS_REGION").ok())
                    .or_else(|| std::env::var("AWS_DEFAULT_REGION").ok())
                    .unwrap_or_default();
                format!("s3://{bucket}/{prefix}|ep={ep}|reg={reg}")
            }
            Self::Azure {
                container,
                account,
                prefix,
            } => {
                let acct = account
                    .clone()
                    .or_else(|| std::env::var("AZURE_STORAGE_ACCOUNT").ok())
                    .unwrap_or_default();
                let ep = opts.endpoint.clone().unwrap_or_default();
                format!("az://{container}@{acct}/{prefix}|ep={ep}")
            }
            Self::Http { base_url, prefix } => format!("{base_url}/{prefix}"),
        };
        let digest = Sha256::digest(canonical.as_bytes());
        let mut out = String::with_capacity(16);
        for byte in digest.iter().take(8) {
            use std::fmt::Write as _;
            let _ = write!(out, "{byte:02x}");
        }
        out
    }

    /// Constructs the backing `(Arc<dyn ObjectStore>, ObjectStoreCatalogKv)` pair using default
    /// environment options.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if initializing the object store backend fails.
    pub fn build_store_and_kv(
        &self,
    ) -> Result<(Arc<dyn ObjectStore>, ObjectStoreCatalogKv), CoreError> {
        self.build_store_and_kv_with_options(&StoreUriOptions::default())
    }

    /// Constructs the backing `(Arc<dyn ObjectStore>, ObjectStoreCatalogKv)` pair with custom
    /// [`StoreUriOptions`] (custom S3/`MinIO`/R2 endpoints, region, `NVMe` disk cache).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if initializing the object store backend fails.
    pub fn build_store_and_kv_with_options(
        &self,
        opts: &StoreUriOptions,
    ) -> Result<(Arc<dyn ObjectStore>, ObjectStoreCatalogKv), CoreError> {
        match self {
            Self::Local(dir) => {
                let kv = ObjectStoreCatalogKv::local(dir)?;
                Ok((kv.store().clone(), kv))
            }
            _ => self.build_existing_with_options(opts),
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
        self.build_existing_with_options(&StoreUriOptions::default())
    }

    /// Like [`Self::build_existing`], applying [`StoreUriOptions`].
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] or [`CoreError::Storage`] on failure.
    pub fn build_existing_with_options(
        &self,
        opts: &StoreUriOptions,
    ) -> Result<(Arc<dyn ObjectStore>, ObjectStoreCatalogKv), CoreError> {
        let (raw_store, cas) = match self {
            Self::Local(dir) => {
                let kv = ObjectStoreCatalogKv::local_existing(dir)?;
                return Ok((kv.store().clone(), kv));
            }
            Self::Gcs { bucket, prefix } => {
                let gcs = GoogleCloudStorageBuilder::from_env()
                    .with_bucket_name(bucket)
                    .build()
                    .map_err(|e| store_err(&e))?;
                (wrap_prefix(gcs, prefix), CasStrategy::ConditionalUpdate)
            }
            Self::S3 { bucket, prefix } => {
                let cfg = S3StoreConfig::from_env(
                    bucket.clone(),
                    opts.endpoint.clone(),
                    opts.region.clone(),
                    opts.allow_http,
                );
                let s3 = S3ObjectStore::new(cfg).map_err(|e| store_err(&e))?;
                (wrap_prefix(s3, prefix), CasStrategy::ConditionalUpdate)
            }
            Self::Azure {
                container,
                account,
                prefix,
            } => {
                let mut builder = MicrosoftAzureBuilder::from_env().with_container_name(container);
                if let Some(acct) = account {
                    builder = builder.with_account(acct);
                }
                if let Some(ep) = &opts.endpoint {
                    builder = builder.with_endpoint(ep.clone());
                }
                let az = builder.build().map_err(|e| store_err(&e))?;
                (wrap_prefix(az, prefix), CasStrategy::ConditionalUpdate)
            }
            Self::Http { base_url, prefix } => {
                let is_plain_http = base_url.starts_with("http://");
                if is_plain_http && opts.allow_http != Some(true) {
                    return Err(CoreError::Storage(
                        "plaintext http:// store URI requires allow_http=true".to_owned(),
                    ));
                }
                let mut builder = HttpBuilder::new().with_url(base_url);
                if opts.allow_http == Some(true) {
                    builder = builder.with_client_options(
                        object_store::ClientOptions::new().with_allow_http(true),
                    );
                }
                let http = builder.build().map_err(|e| store_err(&e))?;
                (wrap_prefix(http, prefix), CasStrategy::VersionedCreate)
            }
        };

        let store = if let Some(cache_cfg) = &opts.disk_cache {
            let mut cfg = cache_cfg.clone();
            if cfg.namespace == "default" {
                cfg.namespace = self.fingerprint_hex_with_options(opts);
            }
            Arc::new(DiskCacheObjectStore::new(raw_store, cfg).map_err(|e| store_err(&e))?)
                as Arc<dyn ObjectStore>
        } else {
            raw_store
        };
        let kv = ObjectStoreCatalogKv::new(store.clone(), "catalog", cas);
        Ok((store, kv))
    }
}

fn wrap_prefix<S: ObjectStore>(store: S, prefix: &str) -> Arc<dyn ObjectStore> {
    if prefix.is_empty() {
        Arc::new(store)
    } else {
        Arc::new(PrefixStore::new(store, ObjPath::from(prefix)))
    }
}

fn split_bucket_prefix(rest: &str, label: &str, raw: &str) -> Result<(String, String), CoreError> {
    let clean = rest.trim_matches('/');
    let (bucket, prefix) = match clean.split_once('/') {
        Some((b, p)) => (b, p.trim_matches('/')),
        None => (clean, ""),
    };
    if bucket.is_empty() {
        return Err(CoreError::Codec(format!(
            "missing bucket/container name in {label} URI {raw:?}"
        )));
    }
    Ok((bucket.to_owned(), prefix.to_owned()))
}

fn parse_abfs_uri(rest: &str, raw: &str) -> Result<StoreUri, CoreError> {
    let clean = rest.trim_matches('/');
    let (authority, prefix) = match clean.split_once('/') {
        Some((a, p)) => (a, p.trim_matches('/')),
        None => (clean, ""),
    };
    let (container, account) = if let Some((c, host)) = authority.split_once('@') {
        let acct = host.split('.').next().unwrap_or(host);
        if c.is_empty() || acct.is_empty() {
            return Err(CoreError::Codec(format!("invalid ADLS URI {raw:?}")));
        }
        (c.to_owned(), Some(acct.to_owned()))
    } else {
        if authority.is_empty() {
            return Err(CoreError::Codec(format!(
                "missing container in ADLS URI {raw:?}"
            )));
        }
        (authority.to_owned(), None)
    };
    Ok(StoreUri::Azure {
        container,
        account,
        prefix: prefix.to_owned(),
    })
}

fn parse_http_uri(raw: &str) -> Result<StoreUri, CoreError> {
    let parsed = url::Url::parse(raw)
        .map_err(|e| CoreError::Codec(format!("invalid HTTP(S) store URI {raw:?}: {e}")))?;
    let host = parsed
        .host_str()
        .ok_or_else(|| CoreError::Codec(format!("missing host in HTTP(S) URI {raw:?}")))?;
    let base_url = match parsed.port() {
        Some(port) => format!("{}://{host}:{port}", parsed.scheme()),
        None => format!("{}://{host}", parsed.scheme()),
    };
    let prefix = parsed.path().trim_matches('/').to_owned();
    Ok(StoreUri::Http { base_url, prefix })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::path::PathBuf;

    use super::StoreUri;

    #[test]
    fn parses_multi_cloud_and_local_uris() {
        assert_eq!(
            StoreUri::parse("/tmp/warptile").unwrap(),
            StoreUri::Local(PathBuf::from("/tmp/warptile"))
        );
        assert_eq!(
            StoreUri::parse("file:///var/data/wt").unwrap(),
            StoreUri::Local(PathBuf::from("/var/data/wt"))
        );
        assert_eq!(
            StoreUri::parse("gs://my-bucket/scratch/tier-d/").unwrap(),
            StoreUri::Gcs {
                bucket: "my-bucket".to_owned(),
                prefix: "scratch/tier-d".to_owned(),
            }
        );
        assert_eq!(
            StoreUri::parse("s3://biobank-r2/cohort/v4/").unwrap(),
            StoreUri::S3 {
                bucket: "biobank-r2".to_owned(),
                prefix: "cohort/v4".to_owned(),
            }
        );
        assert_eq!(
            StoreUri::parse("az://genomics/store").unwrap(),
            StoreUri::Azure {
                container: "genomics".to_owned(),
                account: None,
                prefix: "store".to_owned(),
            }
        );
        assert_eq!(
            StoreUri::parse("abfss://genomics@myacct.dfs.core.windows.net/wt/").unwrap(),
            StoreUri::Azure {
                container: "genomics".to_owned(),
                account: Some("myacct".to_owned()),
                prefix: "wt".to_owned(),
            }
        );
        assert_eq!(
            StoreUri::parse("https://data.example.org:8443/public/cohort/").unwrap(),
            StoreUri::Http {
                base_url: "https://data.example.org:8443".to_owned(),
                prefix: "public/cohort".to_owned(),
            }
        );
        assert!(StoreUri::parse("gs://").is_err());
        assert!(StoreUri::parse("s3://").is_err());
        assert!(StoreUri::parse("ftp://unsupported/path").is_err());
        assert!(StoreUri::parse("   ").is_err());
    }

    #[test]
    fn fingerprint_is_deterministic_and_16_hex_chars() {
        let a = StoreUri::parse("s3://b/p").unwrap().fingerprint_hex();
        let b = StoreUri::parse("s3://b/p/").unwrap().fingerprint_hex();
        assert_eq!(a, b);
        assert_eq!(a.len(), 16);
    }
}
