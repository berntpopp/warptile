//! Wire helpers for [`crate::store_uri_s3::S3ObjectStore`]: strict RFC 3986 AWS `SigV4` signing,
//! `ListObjectsV2` XML parsing & validation, RFC 3339 / HTTP-date timestamp parsing, and HTTP 206
//! `Content-Range` validation.

use std::fmt;
use std::ops::Range;
use std::time::{SystemTime, UNIX_EPOCH};

/// Configuration for [`crate::store_uri_s3::S3ObjectStore`] (AWS S3, `MinIO`, Ceph RGW, Cloudflare R2).
#[derive(Clone, PartialEq, Eq)]
pub struct S3StoreConfig {
    /// Target bucket name.
    pub bucket: String,
    /// Optional custom endpoint URL (e.g. `http://127.0.0.1:9000` for `MinIO` or R2 endpoint).
    pub endpoint: Option<String>,
    /// AWS region (defaults to `"us-east-1"` or `AWS_REGION`).
    pub region: String,
    /// Whether plaintext `http://` endpoints are permitted (required for local `MinIO` / mocks).
    pub allow_http: bool,
    /// Optional AWS access key ID (if omitted, requests are unsigned / anonymous).
    pub access_key_id: Option<String>,
    /// Optional AWS secret access key (redacted in `Debug`).
    pub secret_access_key: Option<String>,
    /// Optional temporary STS session token (redacted in `Debug`).
    pub session_token: Option<String>,
}

impl fmt::Debug for S3StoreConfig {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("S3StoreConfig")
            .field("bucket", &self.bucket)
            .field("endpoint", &self.endpoint)
            .field("region", &self.region)
            .field("allow_http", &self.allow_http)
            .field("access_key_id", &self.access_key_id)
            .field(
                "secret_access_key",
                &self.secret_access_key.as_ref().map(|_| "<redacted>"),
            )
            .field(
                "session_token",
                &self.session_token.as_ref().map(|_| "<redacted>"),
            )
            .finish()
    }
}

impl S3StoreConfig {
    /// Builds an [`S3StoreConfig`] for `bucket`, populating credentials/endpoint/region from
    /// standard environment variables (`AWS_ENDPOINT_URL`, `AWS_REGION`, `AWS_ALLOW_HTTP`,
    /// `AWS_ACCESS_KEY_ID`, `AWS_SECRET_ACCESS_KEY`, `AWS_SESSION_TOKEN`) with explicit overrides.
    #[must_use]
    pub fn from_env(
        bucket: impl Into<String>,
        endpoint: Option<String>,
        region: Option<String>,
        allow_http: Option<bool>,
    ) -> Self {
        let env_endpoint = std::env::var("AWS_ENDPOINT_URL")
            .ok()
            .filter(|s| !s.is_empty());
        let env_region = std::env::var("AWS_REGION")
            .or_else(|_| std::env::var("AWS_DEFAULT_REGION"))
            .ok()
            .filter(|s| !s.is_empty());
        let env_allow_http = std::env::var("AWS_ALLOW_HTTP")
            .is_ok_and(|v| matches!(v.to_ascii_lowercase().as_str(), "1" | "true" | "yes"));
        Self {
            bucket: bucket.into(),
            endpoint: endpoint.or(env_endpoint),
            region: region
                .or(env_region)
                .unwrap_or_else(|| "us-east-1".to_owned()),
            allow_http: allow_http.unwrap_or(env_allow_http),
            access_key_id: std::env::var("AWS_ACCESS_KEY_ID")
                .ok()
                .filter(|s| !s.is_empty()),
            secret_access_key: std::env::var("AWS_SECRET_ACCESS_KEY")
                .ok()
                .filter(|s| !s.is_empty()),
            session_token: std::env::var("AWS_SESSION_TOKEN")
                .ok()
                .filter(|s| !s.is_empty()),
        }
    }
}

use aws_lc_rs::hmac;
use chrono::{DateTime, NaiveDateTime, Utc};
use object_store::path::Path as ObjPath;
use object_store::{Attribute, AttributeValue, Attributes, ObjectMeta, Result as OsResult};
use sha2::{Digest as _, Sha256};

/// Parsed page from an S3 `ListObjectsV2` XML response.
#[derive(Debug, Clone)]
pub(crate) struct ListV2Page {
    pub(crate) objects: Vec<ObjectMeta>,
    pub(crate) common_prefixes: Vec<ObjPath>,
    pub(crate) is_truncated: bool,
    pub(crate) next_continuation_token: Option<String>,
}

/// Parsed HTTP `Content-Range: bytes start-end/total` header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ContentRange {
    pub(crate) start: u64,
    pub(crate) end_inclusive: u64,
    pub(crate) total_size: u64,
}

impl ContentRange {
    /// Expected number of bytes in this partial range (`end_inclusive - start + 1`).
    pub(crate) const fn len(self) -> u64 {
        self.end_inclusive
            .saturating_sub(self.start)
            .saturating_add(1)
    }
}

/// Strict RFC 3986 / AWS `SigV4` URI percent-encoding.
///
/// Leaves only unreserved characters (`A-Z`, `a-z`, `0-9`, `-`, `_`, `.`, `~`) unencoded; also
/// preserves `/` when `encode_slash` is `false` (for canonical URI paths).
pub(crate) fn sigv4_uri_encode(input: &str, encode_slash: bool) -> String {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(input.len());
    for byte in input.bytes() {
        let unreserved = byte.is_ascii_alphanumeric()
            || matches!(byte, b'-' | b'_' | b'.' | b'~')
            || (!encode_slash && byte == b'/');
        if unreserved {
            out.push(char::from(byte));
        } else {
            let _ = write!(out, "%{byte:02X}");
        }
    }
    out
}

/// Builds a canonical `SigV4` query string from raw `(key, value)` pairs, RFC 3986 percent-encoding
/// BOTH keys and values (including `/` as `%2F`) and sorting by `(encoded_key, encoded_value)`.
pub(crate) fn encode_canonical_query(pairs: &[(&str, &str)]) -> String {
    let mut encoded: Vec<(String, String)> = pairs
        .iter()
        .map(|(k, v)| (sigv4_uri_encode(k, true), sigv4_uri_encode(v, true)))
        .collect();
    encoded.sort();
    encoded
        .into_iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join("&")
}

/// Computes the AWS `SigV4` `Authorization` header value for explicit timestamps
/// `(amz_date, date_stamp)`, signing `extra_headers` (e.g. `x-amz-meta-*`) in canonical sorted
/// order alongside `host`, `x-amz-content-sha256`, `x-amz-date`, and optional security token.
#[expect(
    clippy::too_many_arguments,
    reason = "AWS SigV4 canonical request parameters"
)]
pub(crate) fn compute_sigv4_authorization(
    method: &str,
    canonical_uri: &str,
    canonical_query: &str,
    host: &str,
    payload_hash: &str,
    amz_date: &str,
    date_stamp: &str,
    region: &str,
    access_key_id: &str,
    secret_access_key: &str,
    session_token: Option<&str>,
    extra_headers: &[(String, String)],
) -> String {
    let mut hdrs: Vec<(String, String)> = Vec::with_capacity(4 + extra_headers.len());
    hdrs.push(("host".to_owned(), host.trim().to_owned()));
    hdrs.push((
        "x-amz-content-sha256".to_owned(),
        payload_hash.trim().to_owned(),
    ));
    hdrs.push(("x-amz-date".to_owned(), amz_date.trim().to_owned()));
    if let Some(token) = session_token {
        hdrs.push(("x-amz-security-token".to_owned(), token.trim().to_owned()));
    }
    for (k, v) in extra_headers {
        hdrs.push((k.to_ascii_lowercase(), v.trim().to_owned()));
    }
    hdrs.sort_by(|a, b| a.0.cmp(&b.0));

    let signed_headers = hdrs
        .iter()
        .map(|(k, _)| k.as_str())
        .collect::<Vec<_>>()
        .join(";");
    let mut canonical_headers = String::new();
    for (k, v) in &hdrs {
        use std::fmt::Write as _;
        let _ = writeln!(canonical_headers, "{k}:{v}");
    }
    let canonical_request = format!(
        "{method}\n{canonical_uri}\n{canonical_query}\n{canonical_headers}\n{signed_headers}\n{payload_hash}"
    );
    let scope = format!("{date_stamp}/{region}/s3/aws4_request");
    let string_to_sign = format!(
        "AWS4-HMAC-SHA256\n{amz_date}\n{scope}\n{}",
        sha256_hex(canonical_request.as_bytes())
    );
    let k_date = hmac_sha256(
        format!("AWS4{secret_access_key}").as_bytes(),
        date_stamp.as_bytes(),
    );
    let k_region = hmac_sha256(&k_date, region.as_bytes());
    let k_service = hmac_sha256(&k_region, b"s3");
    let k_signing = hmac_sha256(&k_service, b"aws4_request");
    let sig = hex_lower(&hmac_sha256(&k_signing, string_to_sign.as_bytes()));
    format!(
        "AWS4-HMAC-SHA256 Credential={access_key_id}/{scope}, SignedHeaders={signed_headers}, Signature={sig}"
    )
}

/// Extracts `Attribute::Metadata(k)` pairs from `Attributes` as lowercase `x-amz-meta-<k>` headers.
pub(crate) fn extract_meta_headers(attrs: &Attributes) -> Vec<(String, String)> {
    let mut out = Vec::new();
    for (attr, val) in attrs {
        if let Attribute::Metadata(k) = attr {
            out.push((
                format!("x-amz-meta-{}", k.to_ascii_lowercase()),
                val.as_ref().to_owned(),
            ));
        }
    }
    out
}

/// Parses `x-amz-meta-*` HTTP response headers into `object_store::Attributes`.
pub(crate) fn parse_meta_attributes(headers: &reqwest::header::HeaderMap) -> Attributes {
    let mut out = Attributes::default();
    for (name, val) in headers {
        if let Some(meta_key) = name.as_str().strip_prefix("x-amz-meta-")
            && let Ok(v_str) = val.to_str()
        {
            out.insert(
                Attribute::Metadata(meta_key.to_owned().into()),
                AttributeValue::from(v_str.to_owned()),
            );
        }
    }
    out
}

/// Parsed response headers for an S3 `GET`/`HEAD` response.
pub(crate) struct S3GetHeaders {
    pub(crate) e_tag: Option<String>,
    pub(crate) last_modified: DateTime<Utc>,
    pub(crate) content_len: Option<u64>,
    pub(crate) parsed_cr: Option<ContentRange>,
    pub(crate) attributes: Attributes,
}

/// Validates HTTP status and parses response headers for an S3 `GET`/`HEAD` response.
pub(crate) fn parse_s3_get_headers(
    method: &str,
    location: &ObjPath,
    options: &object_store::GetOptions,
    status: reqwest::StatusCode,
    headers: &reqwest::header::HeaderMap,
) -> OsResult<S3GetHeaders> {
    if status == reqwest::StatusCode::NOT_FOUND {
        return Err(object_store::Error::NotFound {
            path: location.to_string(),
            source: Box::new(std::io::Error::new(
                std::io::ErrorKind::NotFound,
                "S3 object not found",
            )),
        });
    }
    if status == reqwest::StatusCode::PRECONDITION_FAILED {
        return Err(object_store::Error::Precondition {
            path: location.to_string(),
            source: Box::new(std::io::Error::other("S3 precondition failed")),
        });
    }
    if options.range.is_some() && !options.head && status != reqwest::StatusCode::PARTIAL_CONTENT {
        return Err(s3_err(format!(
            "S3 ranged GET {location}: expected HTTP 206 Partial Content, got HTTP {status}"
        )));
    }
    if !status.is_success() {
        return Err(s3_err(format!("S3 {method} {location}: HTTP {status}")));
    }
    let e_tag = headers
        .get(reqwest::header::ETAG)
        .and_then(|v| v.to_str().ok())
        .map(str::to_owned);
    let lm_raw = headers
        .get(reqwest::header::LAST_MODIFIED)
        .and_then(|v| v.to_str().ok())
        .ok_or_else(|| {
            s3_err(format!(
                "S3 {method} {location}: missing Last-Modified header"
            ))
        })?;
    let last_modified = parse_http_last_modified(lm_raw)?;
    let content_len = headers
        .get(reqwest::header::CONTENT_LENGTH)
        .and_then(|v| v.to_str().ok())
        .and_then(|s| s.parse::<u64>().ok());
    let parsed_cr = if options.range.is_some() && !options.head {
        let cr_hdr = headers
            .get(reqwest::header::CONTENT_RANGE)
            .and_then(|v| v.to_str().ok())
            .ok_or_else(|| {
                s3_err(format!(
                    "S3 ranged GET {location}: missing Content-Range header on HTTP 206"
                ))
            })?;
        Some(parse_content_range(cr_hdr)?)
    } else {
        None
    };
    Ok(S3GetHeaders {
        e_tag,
        last_modified,
        content_len,
        parsed_cr,
        attributes: parse_meta_attributes(headers),
    })
}

/// Parses an HTTP `Content-Range: bytes start-end/total` header value.
pub(crate) fn parse_content_range(header: &str) -> OsResult<ContentRange> {
    let rest = header
        .trim()
        .strip_prefix("bytes ")
        .ok_or_else(|| s3_err(format!("unsupported Content-Range header {header:?}")))?;
    let (span, total_str) = rest
        .split_once('/')
        .ok_or_else(|| s3_err(format!("malformed Content-Range header {header:?}")))?;
    let (start_str, end_str) = span
        .split_once('-')
        .ok_or_else(|| s3_err(format!("malformed Content-Range span {header:?}")))?;
    let start: u64 = start_str
        .trim()
        .parse()
        .map_err(|_| s3_err(format!("invalid Content-Range start {header:?}")))?;
    let end_inclusive: u64 = end_str
        .trim()
        .parse()
        .map_err(|_| s3_err(format!("invalid Content-Range end {header:?}")))?;
    let total_size: u64 = total_str
        .trim()
        .parse()
        .map_err(|_| s3_err(format!("invalid Content-Range total {header:?}")))?;
    if end_inclusive < start || end_inclusive >= total_size {
        return Err(s3_err(format!(
            "inconsistent Content-Range bounds {header:?}"
        )));
    }
    Ok(ContentRange {
        start,
        end_inclusive,
        total_size,
    })
}

/// Verifies a parsed [`ContentRange`] against a requested bounded byte range and actual body len.
pub(crate) fn verify_bounded_content_range(
    cr: ContentRange,
    requested: &Range<u64>,
    body_len: usize,
) -> OsResult<()> {
    let expected_end = requested.end.saturating_sub(1);
    if cr.start != requested.start || cr.end_inclusive != expected_end {
        return Err(s3_err(format!(
            "S3 Content-Range mismatch: requested bytes={}-{expected_end}, got {}-{}",
            requested.start, cr.start, cr.end_inclusive
        )));
    }
    let body_u64 = u64::try_from(body_len).unwrap_or(u64::MAX);
    if body_u64 != cr.len() {
        return Err(s3_err(format!(
            "S3 ranged body length {body_u64} does not match Content-Range length {}",
            cr.len()
        )));
    }
    Ok(())
}

/// Parses an HTTP `Last-Modified` header (RFC 2822 / IMF-fixdate or RFC 3339).
pub(crate) fn parse_http_last_modified(raw: &str) -> OsResult<DateTime<Utc>> {
    let trimmed = raw.trim();
    if let Ok(dt) = DateTime::parse_from_rfc2822(trimmed) {
        return Ok(dt.with_timezone(&Utc));
    }
    if let Ok(dt) = DateTime::parse_from_rfc3339(trimmed) {
        return Ok(dt.with_timezone(&Utc));
    }
    if let Ok(naive) = NaiveDateTime::parse_from_str(trimmed, "%a, %d %b %Y %H:%M:%S GMT") {
        return Ok(naive.and_utc());
    }
    Err(s3_err(format!(
        "unparseable S3 Last-Modified timestamp {raw:?}"
    )))
}

/// Parses and validates an S3 `ListObjectsV2` XML response page, including `<Contents>`,
/// `<CommonPrefixes>`, `<IsTruncated>`, and `<NextContinuationToken>`.
pub(crate) fn parse_list_v2_xml(xml: &str) -> OsResult<ListV2Page> {
    if !xml.contains("<ListBucketResult") || !xml.contains("</ListBucketResult>") {
        return Err(s3_err(
            "malformed S3 ListObjectsV2 XML: missing <ListBucketResult> envelope",
        ));
    }
    let is_truncated =
        xml_tag(xml, "IsTruncated").is_some_and(|v| v.trim().eq_ignore_ascii_case("true"));
    let next_continuation_token = xml_tag(xml, "NextContinuationToken")
        .map(xml_unescape)
        .filter(|s| !s.is_empty());
    if is_truncated && next_continuation_token.is_none() {
        return Err(s3_err(
            "malformed S3 ListObjectsV2 XML: IsTruncated=true without NextContinuationToken",
        ));
    }

    let mut objects = Vec::new();
    let mut rest = xml;
    while let Some(start) = rest.find("<Contents>") {
        let after = rest.get(start + 10..).unwrap_or_default();
        let Some(end) = after.find("</Contents>") else {
            return Err(s3_err(
                "malformed S3 ListObjectsV2 XML: unclosed <Contents> element",
            ));
        };
        let block = after.get(..end).unwrap_or_default();
        let key = xml_tag(block, "Key")
            .map(xml_unescape)
            .ok_or_else(|| s3_err("malformed S3 ListObjectsV2 XML: <Contents> missing <Key>"))?;
        let size = xml_tag(block, "Size")
            .ok_or_else(|| s3_err("malformed S3 ListObjectsV2 XML: <Contents> missing <Size>"))?
            .trim()
            .parse::<u64>()
            .map_err(|_| s3_err("malformed S3 ListObjectsV2 XML: invalid <Size>"))?;
        let lm_raw = xml_tag(block, "LastModified").ok_or_else(|| {
            s3_err("malformed S3 ListObjectsV2 XML: <Contents> missing <LastModified>")
        })?;
        let last_modified = DateTime::parse_from_rfc3339(lm_raw.trim())
            .map(|dt| dt.with_timezone(&Utc))
            .map_err(|e| {
                s3_err(format!(
                    "malformed S3 ListObjectsV2 <LastModified> {lm_raw:?}: {e}"
                ))
            })?;
        let e_tag = xml_tag(block, "ETag").map(xml_unescape);
        let location = ObjPath::parse(&key)
            .map_err(|e| s3_err(format!("invalid S3 object key {key:?}: {e}")))?;
        objects.push(ObjectMeta {
            location,
            last_modified,
            size,
            e_tag,
            version: None,
        });
        rest = after.get(end + 11..).unwrap_or_default();
    }

    let mut common_prefixes = Vec::new();
    let mut cp_rest = xml;
    while let Some(start) = cp_rest.find("<CommonPrefixes>") {
        let after = cp_rest.get(start + 16..).unwrap_or_default();
        let Some(end) = after.find("</CommonPrefixes>") else {
            return Err(s3_err(
                "malformed S3 ListObjectsV2 XML: unclosed <CommonPrefixes> element",
            ));
        };
        let block = after.get(..end).unwrap_or_default();
        if let Some(p) = xml_tag(block, "Prefix") {
            let unescaped = xml_unescape(p);
            let parsed = ObjPath::parse(&unescaped)
                .map_err(|e| s3_err(format!("invalid S3 common prefix {unescaped:?}: {e}")))?;
            common_prefixes.push(parsed);
        }
        cp_rest = after.get(end + 17..).unwrap_or_default();
    }

    Ok(ListV2Page {
        objects,
        common_prefixes,
        is_truncated,
        next_continuation_token,
    })
}

fn xml_tag<'a>(block: &'a str, tag: &str) -> Option<&'a str> {
    let open = format!("<{tag}>");
    let close = format!("</{tag}>");
    let start = block.find(&open)?.saturating_add(open.len());
    let tail = block.get(start..)?;
    let end = tail.find(&close)?;
    tail.get(..end)
}

fn xml_unescape(raw: &str) -> String {
    raw.replace("&quot;", "\"")
        .replace("&apos;", "'")
        .replace("&lt;", "<")
        .replace("&gt;", ">")
        .replace("&amp;", "&")
}

pub(crate) fn s3_err(msg: impl Into<String>) -> object_store::Error {
    object_store::Error::Generic {
        store: "S3ObjectStore",
        source: Box::new(std::io::Error::other(msg.into())),
    }
}

/// Maps `reqwest` connection/timeout/request errors into `object_store::client::HttpError` so
/// `conditional_put::is_broken_connection` recognizes lost-ACK failures cleanly.
pub(crate) fn s3_transport_err(label: &str, err: &reqwest::Error) -> object_store::Error {
    let kind = if err.is_connect() {
        object_store::client::HttpErrorKind::Connect
    } else if err.is_timeout() {
        object_store::client::HttpErrorKind::Timeout
    } else if err.is_decode() {
        object_store::client::HttpErrorKind::Decode
    } else {
        object_store::client::HttpErrorKind::Request
    };
    let http_err = object_store::client::HttpError::new(
        kind,
        std::io::Error::other(format!("{label}: {err}")),
    );
    object_store::Error::Generic {
        store: "S3ObjectStore",
        source: Box::new(http_err),
    }
}

pub(crate) fn hmac_sha256(key: &[u8], data: &[u8]) -> [u8; 32] {
    let k = hmac::Key::new(hmac::HMAC_SHA256, key);
    let tag = hmac::sign(&k, data);
    let mut out = [0_u8; 32];
    if let Some(src) = tag.as_ref().get(..32) {
        out.copy_from_slice(src);
    }
    out
}

pub(crate) fn sha256_hex(data: &[u8]) -> String {
    hex_lower(&Sha256::digest(data))
}

fn hex_lower(bytes: &[u8]) -> String {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(bytes.len().saturating_mul(2));
    for b in bytes {
        let _ = write!(out, "{b:02x}");
    }
    out
}

/// Returns `(YYYYMMDDTHHMMSSZ, YYYYMMDD)` UTC timestamps.
pub(crate) fn utc_amz_timestamps() -> (String, String) {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0_u64, |d| d.as_secs());
    let days = i64::try_from(secs / 86_400).unwrap_or(0);
    let rem = secs % 86_400;
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;
    let z = days + 719_468;
    let era = if z >= 0 { z } else { z - 146_096 } / 146_097;
    let doe = u64::try_from(z - era * 146_097).unwrap_or(0);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = i64::try_from(yoe).unwrap_or(0) + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let year = y + i64::from(m <= 2);
    let date_stamp = format!("{year:04}{m:02}{d:02}");
    let amz_date = format!("{date_stamp}T{hh:02}{mm:02}{ss:02}Z");
    (amz_date, date_stamp)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
#[path = "store_uri_s3_wire_tests.rs"]
mod tests;
