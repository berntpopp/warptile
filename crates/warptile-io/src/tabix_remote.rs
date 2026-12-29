//! Remote `.tbi`/`.csi` indexed BGZF region slicing over `ObjectStore` (`gs://`, in-memory, etc.)
//! and HTTP/1.1 `Range: bytes=start-end` endpoints (#34).
//!
//! Enforces strict range semantics:
//! - Rejects URL control/whitespace characters (header injection defense), strips `#fragment`,
//!   inserts `.tbi`/`.csi` suffixes before `?query` (supporting presigned URLs), and supports
//!   bracketed IPv6 hosts (`[::1]:port`).
//! - Parses HTTP response headers before reading the body, rejects HTTP `200` on range requests
//!   without downloading the file, validates `206 Partial Content` + exact `Content-Range` +
//!   exact byte length (preventing silent truncation), decodes `Transfer-Encoding: chunked` with
//!   strict byte caps, and falls back from `.tbi` to `.csi` on HTTP `404` or `403`.

use std::io::{BufRead as _, BufReader, Read as _};
use std::net::{TcpStream, ToSocketAddrs as _};
use std::ops::Range;
use std::sync::Arc;
use std::time::Duration;

use object_store::path::Path as ObjPath;
use object_store::{ObjectStore, ObjectStoreExt as _};
use warptile_core::CoreError;

/// Default socket timeout for HTTP/1.1 range requests.
const HTTP_TIMEOUT: Duration = Duration::from_secs(30);
/// Maximum HTTP response header block (`64 KiB`).
pub const MAX_HTTP_HEADER_BYTES: usize = 64 * 1024;
/// Maximum HTTP chunk-size or trailer line (`4 KiB`).
const MAX_HTTP_LINE_BYTES: usize = 4 * 1024;
/// Maximum companion `.tbi`/`.csi` index size (`128 MiB`).
pub const MAX_REMOTE_INDEX_BYTES: usize = 128 * 1024 * 1024;
/// Maximum single byte-range fetch (`64 MiB`).
pub const MAX_RANGE_BYTES: usize = 64 * 1024 * 1024;

type HttpHeaderResponse = (u16, Vec<(String, String)>, BufReader<TcpStream>);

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

    /// Fetches exact byte range `range` (`[start, end)`) from the primary BGZF file.
    ///
    /// Implementations MUST return exactly `end - start` bytes and fail closed on short reads.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on remote failure, unsupported range requests, or truncation.
    fn fetch_range(&self, range: Range<u64>) -> Result<Vec<u8>, CoreError>;

    /// Fetches the entire sibling index object (`suffix` is `".tbi"` or `".csi"`), returning
    /// `Ok(None)` when the sibling index does not exist (`404`/`403`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on non-404/403 remote failure or oversized index.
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
        if range.start >= range.end {
            return Ok(Vec::new());
        }
        let expected = usize::try_from(range.end - range.start).map_err(|_| {
            CoreError::Storage(format!(
                "requested range on {} exceeds addressable size",
                self.label
            ))
        })?;
        if expected > MAX_RANGE_BYTES {
            return Err(CoreError::Storage(format!(
                "requested range of {expected} bytes on {} exceeds limit {MAX_RANGE_BYTES}",
                self.label
            )));
        }
        let store = Arc::clone(&self.store);
        let path = self.path.clone();
        let bytes = self
            .block_on(async move { store.get_range(&path, range).await })
            .map_err(|e| CoreError::Storage(format!("GET range {}: {e}", self.label)))?;
        if bytes.len() != expected {
            return Err(CoreError::Storage(format!(
                "short object-store range read on {}: expected {expected} bytes, got {}",
                self.label,
                bytes.len()
            )));
        }
        Ok(bytes.to_vec())
    }

    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
        let store = Arc::clone(&self.store);
        let sib = ObjPath::from(format!("{}{suffix}", self.path.as_ref()));
        let res = self.block_on(async move {
            match store.get(&sib).await {
                Ok(r) => {
                    if r.meta.size > u64::try_from(MAX_REMOTE_INDEX_BYTES).unwrap_or(u64::MAX) {
                        return Err(object_store::Error::Generic {
                            store: "warptile",
                            source: format!(
                                "remote index size {} exceeds limit {MAX_REMOTE_INDEX_BYTES}",
                                r.meta.size
                            )
                            .into(),
                        });
                    }
                    r.bytes().await.map(|b| Some(b.to_vec()))
                }
                Err(
                    object_store::Error::NotFound { .. }
                    | object_store::Error::PermissionDenied { .. },
                ) => Ok(None),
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
    query: Option<String>,
    label: String,
}

impl HttpRangeSource {
    /// Parses an `http://host[:port]/path[?query][#fragment]` URL, rejecting CR/LF/whitespace,
    /// handling bracketed IPv6 hosts (`[::1]:port`), stripping `#fragment`, and keeping `?query`
    /// separate so `.tbi`/`.csi` suffixes insert before `?query`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the URL is malformed or contains control/whitespace bytes.
    pub fn parse(url: &str) -> Result<Self, CoreError> {
        if url
            .bytes()
            .any(|b| b.is_ascii_control() || b.is_ascii_whitespace())
        {
            return Err(CoreError::Codec(format!(
                "invalid HTTP URL {url:?}: control or whitespace characters are forbidden"
            )));
        }
        let no_frag = url.split('#').next().unwrap_or(url);
        let rest = no_frag
            .strip_prefix("http://")
            .ok_or_else(|| CoreError::Codec(format!("unsupported HTTP URL {url:?}")))?;
        let (authority, path_and_query) = match rest.split_once('/') {
            Some((a, p)) => (a, format!("/{p}")),
            None => match rest.split_once('?') {
                Some((a, q)) => (a, format!("/?{q}")),
                None => (rest, "/".to_owned()),
            },
        };
        if authority.is_empty() {
            return Err(CoreError::Codec(format!("missing host in URL {url:?}")));
        }
        let host_port = parse_authority_host_port(authority, url)?;
        let (path, query) = match path_and_query.split_once('?') {
            Some((p, q)) => (p.to_owned(), Some(q.to_owned())),
            None => (path_and_query, None),
        };
        Ok(Self {
            host_port,
            host_header: authority.to_owned(),
            path,
            query,
            label: no_frag.to_owned(),
        })
    }

    fn full_request_target(&self) -> String {
        match &self.query {
            Some(q) => format!("{}?{q}", self.path),
            None => self.path.clone(),
        }
    }

    /// Inserts `suffix` (e.g. `".tbi"` or `".csi"`) immediately after the path component,
    /// preserving any `?query` string (presigned URLs).
    #[must_use]
    pub fn sibling_request_target(&self, suffix: &str) -> String {
        match &self.query {
            Some(q) => format!("{}{suffix}?{q}", self.path),
            None => format!("{}{suffix}", self.path),
        }
    }

    fn send_request(
        &self,
        method: &str,
        req_path: &str,
        range: Option<&Range<u64>>,
    ) -> Result<HttpHeaderResponse, CoreError> {
        use std::fmt::Write as _;
        use std::io::Write as _;
        let addr = self
            .host_port
            .to_socket_addrs()
            .map_err(|e| CoreError::Storage(format!("resolve {}: {e}", self.host_port)))?
            .next()
            .ok_or_else(|| {
                CoreError::Storage(format!(
                    "no socket addresses resolved for {}",
                    self.host_port
                ))
            })?;
        let mut stream = TcpStream::connect_timeout(&addr, HTTP_TIMEOUT)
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
        let mut reader = BufReader::new(stream);
        let (status, headers) = read_http_headers(&mut reader, &self.label)?;
        Ok((status, headers, reader))
    }
}

impl RemoteByteRangeSource for HttpRangeSource {
    fn content_len(&self) -> Result<u64, CoreError> {
        let target = self.full_request_target();
        let (status, headers, _) = self.send_request("HEAD", &target, None)?;
        if status == 404 {
            return Err(CoreError::NotFound(self.label.clone()));
        }
        if !(200..300).contains(&status) {
            return Err(CoreError::Storage(format!(
                "HEAD {} returned HTTP {status}",
                self.label
            )));
        }
        let len_str = header_value(&headers, "content-length").ok_or_else(|| {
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
        let expected = usize::try_from(range.end - range.start).map_err(|_| {
            CoreError::Storage(format!("range on {} exceeds addressable size", self.label))
        })?;
        if expected > MAX_RANGE_BYTES {
            return Err(CoreError::Storage(format!(
                "requested range of {expected} bytes on {} exceeds limit {MAX_RANGE_BYTES}",
                self.label
            )));
        }
        let target = self.full_request_target();
        let (status, headers, mut reader) = self.send_request("GET", &target, Some(&range))?;
        if status == 404 {
            return Err(CoreError::NotFound(self.label.clone()));
        }
        if status == 200 {
            return Err(CoreError::Storage(format!(
                "GET range {} returned HTTP 200 (server ignored Range header; refusing full download)",
                self.label
            )));
        }
        if status != 206 {
            return Err(CoreError::Storage(format!(
                "GET range {} returned HTTP {status} (expected 206 Partial Content)",
                self.label
            )));
        }
        let cr = header_value(&headers, "content-range").ok_or_else(|| {
            CoreError::Storage(format!(
                "GET range {} returned 206 without Content-Range header",
                self.label
            ))
        })?;
        let (cr_start, cr_end_incl) = parse_content_range(cr, &self.label)?;
        if cr_start != range.start || cr_end_incl != range.end.saturating_sub(1) {
            return Err(CoreError::Storage(format!(
                "GET range {} Content-Range {cr_start}-{cr_end_incl} != requested {}-{}",
                self.label,
                range.start,
                range.end.saturating_sub(1)
            )));
        }
        let body = read_http_body(&mut reader, &headers, expected, &self.label)?;
        if body.len() != expected {
            return Err(CoreError::Storage(format!(
                "short HTTP range body from {}: expected {expected} bytes, got {}",
                self.label,
                body.len()
            )));
        }
        Ok(body)
    }

    fn fetch_sibling(&self, suffix: &str) -> Result<Option<Vec<u8>>, CoreError> {
        let sib_path = self.sibling_request_target(suffix);
        let (status, headers, mut reader) = self.send_request("GET", &sib_path, None)?;
        if status == 404 || status == 403 {
            return Ok(None);
        }
        if (200..300).contains(&status) {
            let body = read_http_body(&mut reader, &headers, MAX_REMOTE_INDEX_BYTES, &self.label)?;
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

fn parse_authority_host_port(authority: &str, url: &str) -> Result<String, CoreError> {
    if let Some(after_open) = authority.strip_prefix('[') {
        let Some((host, rest)) = after_open.split_once(']') else {
            return Err(CoreError::Codec(format!(
                "unclosed IPv6 literal in URL {url:?}"
            )));
        };
        if host.is_empty() {
            return Err(CoreError::Codec(format!(
                "empty IPv6 literal in URL {url:?}"
            )));
        }
        if rest.is_empty() {
            return Ok(format!("[{host}]:80"));
        }
        if let Some(port) = rest.strip_prefix(':')
            && port.parse::<u16>().is_ok()
        {
            return Ok(format!("[{host}]:{port}"));
        }
        return Err(CoreError::Codec(format!(
            "invalid IPv6 port in URL {url:?}"
        )));
    }
    if let Some((host, port)) = authority.rsplit_once(':') {
        if host.is_empty() || port.parse::<u16>().is_err() {
            return Err(CoreError::Codec(format!(
                "invalid host:port in URL {url:?}"
            )));
        }
        Ok(authority.to_owned())
    } else {
        Ok(format!("{authority}:80"))
    }
}

fn header_value<'a>(headers: &'a [(String, String)], name: &str) -> Option<&'a str> {
    headers
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case(name))
        .map(|(_, v)| v.as_str())
}

fn parse_content_range(value: &str, label: &str) -> Result<(u64, u64), CoreError> {
    let rest = value.trim().strip_prefix("bytes ").ok_or_else(|| {
        CoreError::Storage(format!("invalid Content-Range {value:?} from {label}"))
    })?;
    let span = rest.split('/').next().ok_or_else(|| {
        CoreError::Storage(format!("invalid Content-Range {value:?} from {label}"))
    })?;
    let (s, e) = span.split_once('-').ok_or_else(|| {
        CoreError::Storage(format!("invalid Content-Range {value:?} from {label}"))
    })?;
    let start = s
        .trim()
        .parse::<u64>()
        .map_err(|_| CoreError::Storage(format!("invalid Content-Range start in {value:?}")))?;
    let end = e
        .trim()
        .parse::<u64>()
        .map_err(|_| CoreError::Storage(format!("invalid Content-Range end in {value:?}")))?;
    if end < start {
        return Err(CoreError::Storage(format!(
            "inverted Content-Range {value:?} from {label}"
        )));
    }
    Ok((start, end))
}

fn read_line_bounded(
    reader: &mut BufReader<TcpStream>,
    max_len: usize,
    out: &mut Vec<u8>,
    label: &str,
) -> Result<usize, CoreError> {
    out.clear();
    let cap = u64::try_from(max_len.saturating_add(1)).unwrap_or(u64::MAX);
    let n = reader
        .by_ref()
        .take(cap)
        .read_until(b'\n', out)
        .map_err(|e| CoreError::Storage(format!("read HTTP line from {label}: {e}")))?;
    if n > max_len {
        return Err(CoreError::Storage(format!(
            "HTTP line from {label} exceeds limit {max_len} bytes"
        )));
    }
    Ok(n)
}

fn read_http_headers(
    reader: &mut BufReader<TcpStream>,
    label: &str,
) -> Result<(u16, Vec<(String, String)>), CoreError> {
    let mut header_bytes = Vec::new();
    let mut line = Vec::new();
    loop {
        let remaining = MAX_HTTP_HEADER_BYTES.saturating_sub(header_bytes.len());
        let n = read_line_bounded(reader, remaining, &mut line, label)?;
        if n == 0 {
            return Err(CoreError::Storage(format!(
                "unexpected EOF while reading HTTP headers from {label}"
            )));
        }
        if line == b"\r\n" || line == b"\n" {
            break;
        }
        header_bytes.extend_from_slice(&line);
    }
    let head = std::str::from_utf8(&header_bytes)
        .map_err(|e| CoreError::Storage(format!("non-UTF8 HTTP headers from {label}: {e}")))?;
    let mut lines = head.lines();
    let status_line = lines
        .next()
        .ok_or_else(|| CoreError::Storage(format!("empty HTTP response from {label}")))?;
    let status: u16 = status_line
        .split_ascii_whitespace()
        .nth(1)
        .and_then(|s| s.parse().ok())
        .ok_or_else(|| CoreError::Storage(format!("invalid HTTP status {status_line:?}")))?;
    let mut headers = Vec::new();
    for hdr in lines {
        if let Some((k, v)) = hdr.split_once(':') {
            headers.push((k.trim().to_owned(), v.trim().to_owned()));
        }
    }
    Ok((status, headers))
}

fn read_http_body(
    reader: &mut BufReader<TcpStream>,
    headers: &[(String, String)],
    max_bytes: usize,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    if let Some(te) = header_value(headers, "transfer-encoding") {
        let lower = te.to_ascii_lowercase();
        if lower.split(',').any(|tok| tok.trim() == "chunked") {
            return read_chunked_body(reader, max_bytes, label);
        }
        return Err(CoreError::Storage(format!(
            "unsupported Transfer-Encoding {te:?} from {label}"
        )));
    }
    if let Some(cl_str) = header_value(headers, "content-length") {
        let cl = cl_str
            .trim()
            .parse::<usize>()
            .map_err(|_| CoreError::Storage(format!("invalid Content-Length {cl_str:?}")))?;
        if cl > max_bytes {
            return Err(CoreError::Storage(format!(
                "HTTP Content-Length {cl} from {label} exceeds limit {max_bytes}"
            )));
        }
        let mut buf = vec![0_u8; cl];
        reader
            .read_exact(&mut buf)
            .map_err(|e| CoreError::Storage(format!("short HTTP body from {label}: {e}")))?;
        return Ok(buf);
    }
    let mut body = Vec::new();
    let cap = u64::try_from(max_bytes.saturating_add(1)).unwrap_or(u64::MAX);
    reader
        .take(cap)
        .read_to_end(&mut body)
        .map_err(|e| CoreError::Storage(format!("read HTTP body from {label}: {e}")))?;
    if body.len() > max_bytes {
        return Err(CoreError::Storage(format!(
            "HTTP response body from {label} exceeds limit {max_bytes}"
        )));
    }
    Ok(body)
}

fn read_chunked_body(
    reader: &mut BufReader<TcpStream>,
    max_bytes: usize,
    label: &str,
) -> Result<Vec<u8>, CoreError> {
    let mut out = Vec::new();
    let mut raw_line = Vec::new();
    loop {
        let n = read_line_bounded(reader, MAX_HTTP_LINE_BYTES, &mut raw_line, label)?;
        if n == 0 || !raw_line.ends_with(b"\n") {
            return Err(CoreError::Storage(format!(
                "truncated chunked HTTP body from {label}"
            )));
        }
        let line = std::str::from_utf8(&raw_line).map_err(|e| {
            CoreError::Storage(format!("non-UTF8 HTTP chunk header from {label}: {e}"))
        })?;
        let size_hex = line.split(';').next().unwrap_or("").trim();
        let chunk_len = usize::from_str_radix(size_hex, 16).map_err(|_| {
            CoreError::Storage(format!("invalid HTTP chunk size {size_hex:?} from {label}"))
        })?;
        if chunk_len == 0 {
            // Drain trailer lines up to the mandatory terminating empty CRLF line.
            let mut trailer_bytes = 0_usize;
            loop {
                let m = read_line_bounded(reader, MAX_HTTP_LINE_BYTES, &mut raw_line, label)?;
                if m == 0 {
                    return Err(CoreError::Storage(format!(
                        "unexpected EOF inside HTTP chunked trailer from {label}"
                    )));
                }
                trailer_bytes = trailer_bytes.saturating_add(m);
                if trailer_bytes > MAX_HTTP_HEADER_BYTES {
                    return Err(CoreError::Storage(format!(
                        "HTTP chunked trailers from {label} exceed limit {MAX_HTTP_HEADER_BYTES}"
                    )));
                }
                if raw_line == b"\r\n" || raw_line == b"\n" {
                    break;
                }
            }
            return Ok(out);
        }
        if out.len().saturating_add(chunk_len) > max_bytes {
            return Err(CoreError::Storage(format!(
                "chunked HTTP body from {label} exceeds limit {max_bytes}"
            )));
        }
        let prev = out.len();
        out.resize(prev + chunk_len, 0);
        if let Some(dst) = out.get_mut(prev..prev + chunk_len) {
            reader
                .read_exact(dst)
                .map_err(|e| CoreError::Storage(format!("short HTTP chunk from {label}: {e}")))?;
        }
        let mut crlf = [0_u8; 2];
        reader
            .read_exact(&mut crlf)
            .map_err(|e| CoreError::Storage(format!("missing chunk CRLF from {label}: {e}")))?;
        if crlf != *b"\r\n" {
            return Err(CoreError::Storage(format!(
                "malformed chunk delimiter from {label}"
            )));
        }
    }
}

#[path = "tabix_remote_slice.rs"]
mod slice;
pub use slice::{
    RemoteBgzfBodyStream, RemoteBgzfStream, RemoteSlicedBgzf, fetch_remote_bgzf_header,
    open_remote_indexed_bgzf, slice_remote_indexed_bgzf,
};

/// Returns `true` when `raw` looks like a remote URI (`http://`, `gs://`).
#[must_use]
pub fn is_remote_input_uri(raw: &str) -> bool {
    raw.starts_with("http://") || raw.starts_with("gs://")
}
