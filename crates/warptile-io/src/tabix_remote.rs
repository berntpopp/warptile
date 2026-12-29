//! Remote `.tbi`/`.csi` indexed BGZF region slicing over `ObjectStore` (`gs://`, in-memory, etc.)
//! and HTTP/1.1 `Range: bytes=start-end` endpoints (#34).
//!
//! Fetches ONLY:
//! 1. The sibling `.tbi` (or fallback `.csi`) index file.
//! 2. The trailing 28-byte `BGZF_EOF` block (failing closed on truncated remote BGZF files).
//! 3. Leading BGZF blocks containing the VCF/BCF header.
//! 4. The coalesced compressed BGZF byte ranges overlapping the requested genomic regions.
//!
//! Never downloads the full remote VCF/BCF file!

use std::io::Read as _;
use std::net::TcpStream;
use std::ops::Range;
use std::sync::Arc;
use std::time::Duration;

use object_store::path::Path as ObjPath;
use object_store::{ObjectStore, ObjectStoreExt as _};
use warptile_core::CoreError;

/// Default socket timeout for HTTP/1.1 range requests.
const HTTP_TIMEOUT: Duration = Duration::from_secs(30);

type HttpResponse = (u16, Vec<(String, String)>, Vec<u8>);

/// Observability counters proving that remote region slicing fetches only index + overlapping
/// BGZF byte ranges instead of downloading the full file.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct RemoteSliceStats {
    /// Total compressed bytes of the remote VCF/BCF file.
    pub total_file_bytes: u64,
    /// Total bytes transferred across index, header, EOF probe, and chunk range reads.
    pub bytes_fetched: u64,
    /// Total remote HTTP / object-store GET requests issued.
    pub range_requests: u64,
    /// Number of coalesced compressed BGZF ranges fetched for region chunks.
    pub chunk_ranges_fetched: u64,
}

/// Abstract byte-range source for remote BGZF VCF/BCF files and their sibling `.tbi`/`.csi` index.
pub trait RemoteByteRangeSource: Send + Sync {
    /// Total byte length of the primary BGZF file.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::NotFound`] on remote failure.
    fn content_len(&self) -> Result<u64, CoreError>;

    /// Fetches byte range `range` (`[start, end)`) from the primary BGZF file.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on remote failure.
    fn fetch_range(&self, range: Range<u64>) -> Result<Vec<u8>, CoreError>;

    /// Fetches the entire sibling index object (`suffix` is `".tbi"` or `".csi"`), returning
    /// `Ok(None)` when the sibling index does not exist (`404`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on non-404 remote failure.
    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError>;

    /// Human-readable URI/path label for error messages.
    fn label(&self) -> &str;
}

/// [`RemoteByteRangeSource`] backed by any `object_store::ObjectStore` (`gs://`, `InMemory`, etc.).
pub struct ObjectStoreRangeSource {
    store: Arc<dyn ObjectStore>,
    path: ObjPath,
    label: String,
    runtime: tokio::runtime::Handle,
}

impl ObjectStoreRangeSource {
    /// Wraps `store` and `path` using the given Tokio runtime handle.
    #[must_use]
    pub fn new(
        store: Arc<dyn ObjectStore>,
        path: impl Into<ObjPath>,
        label: impl Into<String>,
        runtime: tokio::runtime::Handle,
    ) -> Self {
        Self {
            store,
            path: path.into(),
            label: label.into(),
            runtime,
        }
    }

    fn block_on<T, F: std::future::Future<Output = T>>(&self, fut: F) -> T {
        tokio::task::block_in_place(|| self.runtime.block_on(fut))
    }
}

impl RemoteByteRangeSource for ObjectStoreRangeSource {
    fn content_len(&self) -> Result<u64, CoreError> {
        let store = Arc::clone(&self.store);
        let path = self.path.clone();
        let meta = self
            .block_on(async move { store.head(&path).await })
            .map_err(|e| CoreError::Storage(format!("HEAD {}: {e}", self.label)))?;
        Ok(meta.size)
    }

    fn fetch_range(&self, range: Range<u64>) -> Result<Vec<u8>, CoreError> {
        let store = Arc::clone(&self.store);
        let path = self.path.clone();
        let bytes = self
            .block_on(async move { store.get_range(&path, range).await })
            .map_err(|e| CoreError::Storage(format!("GET range {}: {e}", self.label)))?;
        Ok(bytes.to_vec())
    }

    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
        let store = Arc::clone(&self.store);
        let sib = ObjPath::from(format!("{}{suffix}", self.path.as_ref()));
        let res = self.block_on(async move {
            match store.get(&sib).await {
                Ok(r) => r.bytes().await.map(|b| Some(b.to_vec())),
                Err(object_store::Error::NotFound { .. }) => Ok(None),
                Err(e) => Err(e),
            }
        });
        res.map_err(|e| CoreError::Storage(format!("GET {}{suffix}: {e}", self.label)))
    }

    fn label(&self) -> &str {
        &self.label
    }
}

/// Pure-Rust HTTP/1.1 `Range: bytes=start-end` client over `std::net::TcpStream` (zero extra deps).
#[derive(Debug, Clone)]
pub struct HttpRangeSource {
    host_port: String,
    host_header: String,
    path: String,
    label: String,
}

impl HttpRangeSource {
    /// Parses an `http://host[:port]/path` URL.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the URL is not valid `http://`.
    pub fn parse(url: &str) -> Result<Self, CoreError> {
        let rest = url
            .strip_prefix("http://")
            .ok_or_else(|| CoreError::Codec(format!("unsupported HTTP URL {url:?}")))?;
        let (authority, path_part) = match rest.split_once('/') {
            Some((a, p)) => (a, format!("/{p}")),
            None => (rest, "/".to_owned()),
        };
        if authority.is_empty() {
            return Err(CoreError::Codec(format!("missing host in URL {url:?}")));
        }
        let host_port = if authority.contains(':') {
            authority.to_owned()
        } else {
            format!("{authority}:80")
        };
        Ok(Self {
            host_port,
            host_header: authority.to_owned(),
            path: path_part,
            label: url.to_owned(),
        })
    }

    fn request(
        &self,
        method: &str,
        req_path: &str,
        range: Option<&Range<u64>>,
    ) -> Result<HttpResponse, CoreError> {
        use std::fmt::Write as _;
        use std::io::Write as _;
        let mut stream = TcpStream::connect(&self.host_port)
            .map_err(|e| CoreError::Storage(format!("connect {}: {e}", self.host_port)))?;
        let _ = stream.set_read_timeout(Some(HTTP_TIMEOUT));
        let _ = stream.set_write_timeout(Some(HTTP_TIMEOUT));
        let mut req = format!(
            "{method} {req_path} HTTP/1.1\r\nHost: {}\r\nConnection: close\r\n",
            self.host_header
        );
        if let Some(r) = range
            && r.start < r.end
        {
            let inclusive_end = r.end.saturating_sub(1);
            let _ = write!(req, "Range: bytes={}-{inclusive_end}\r\n", r.start);
        }
        req.push_str("\r\n");
        stream
            .write_all(req.as_bytes())
            .map_err(|e| CoreError::Storage(format!("send HTTP request {}: {e}", self.label)))?;
        let mut raw = Vec::new();
        stream
            .read_to_end(&mut raw)
            .map_err(|e| CoreError::Storage(format!("read HTTP response {}: {e}", self.label)))?;
        parse_http_response(&raw, &self.label)
    }
}

impl RemoteByteRangeSource for HttpRangeSource {
    fn content_len(&self) -> Result<u64, CoreError> {
        let (status, headers, _) = self.request("HEAD", &self.path, None)?;
        if status == 404 {
            return Err(CoreError::NotFound(self.label.clone()));
        }
        if !(200..300).contains(&status) {
            return Err(CoreError::Storage(format!(
                "HEAD {} returned HTTP {status}",
                self.label
            )));
        }
        let len_str = headers
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case("content-length"))
            .map(|(_, v)| v.as_str())
            .ok_or_else(|| {
                CoreError::Storage(format!("HEAD {} missing Content-Length", self.label))
            })?;
        len_str
            .trim()
            .parse::<u64>()
            .map_err(|_| CoreError::Storage(format!("invalid Content-Length {len_str:?}")))
    }

    fn fetch_range(&self, range: Range<u64>) -> Result<Vec<u8>, CoreError> {
        if range.start >= range.end {
            return Ok(Vec::new());
        }
        let (status, _, body) = self.request("GET", &self.path, Some(&range))?;
        if status == 404 {
            return Err(CoreError::NotFound(self.label.clone()));
        }
        if status == 206 {
            return Ok(body);
        }
        if status == 200 {
            let start = usize::try_from(range.start).unwrap_or(usize::MAX);
            let end = usize::try_from(range.end)
                .unwrap_or(body.len())
                .min(body.len());
            return Ok(body.get(start..end).unwrap_or_default().to_vec());
        }
        Err(CoreError::Storage(format!(
            "GET range {} returned HTTP {status}",
            self.label
        )))
    }

    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
        let sib_path = format!("{}{suffix}", self.path);
        let (status, _, body) = self.request("GET", &sib_path, None)?;
        if status == 404 {
            return Ok(None);
        }
        if (200..300).contains(&status) {
            return Ok(Some(body));
        }
        Err(CoreError::Storage(format!(
            "GET {}{suffix} returned HTTP {status}",
            self.label
        )))
    }

    fn label(&self) -> &str {
        &self.label
    }
}

fn parse_http_response(raw: &[u8], label: &str) -> Result<HttpResponse, CoreError> {
    let split = raw
        .windows(4)
        .position(|w| w == b"\r\n\r\n")
        .ok_or_else(|| CoreError::Storage(format!("malformed HTTP response from {label}")))?;
    let head = std::str::from_utf8(raw.get(..split).unwrap_or_default())
        .map_err(|e| CoreError::Storage(format!("non-UTF8 HTTP headers from {label}: {e}")))?;
    let mut lines = head.split("\r\n");
    let status_line = lines
        .next()
        .ok_or_else(|| CoreError::Storage(format!("empty HTTP response from {label}")))?;
    let status: u16 = status_line
        .split_ascii_whitespace()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| CoreError::Storage(format!("invalid HTTP status {status_line:?}")))?;
    let mut headers = Vec::new();
    for line in lines {
        if let Some((k, v)) = line.split_once(':') {
            headers.push((k.trim().to_owned(), v.trim().to_owned()));
        }
    }
    let body = raw.get(split + 4..).unwrap_or_default().to_vec();
    Ok((status, headers, body))
}

#[path = "tabix_remote_slice.rs"]
mod slice;
pub use slice::{RemoteSlicedBgzf, slice_remote_indexed_bgzf};

/// Returns `true` when `raw` looks like a remote URI (`http://`, `gs://`).
#[must_use]
pub fn is_remote_input_uri(raw: &str) -> bool {
    raw.starts_with("http://") || raw.starts_with("gs://")
}
