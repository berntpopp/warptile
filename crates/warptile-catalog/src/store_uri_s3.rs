//! Pure-Rust `#![forbid(unsafe_code)]` AWS S3 / `MinIO` / Ceph RGW / Cloudflare R2
//! [`ObjectStore`] implementation with `SigV4` signing, conditional CAS (`If-None-Match: *` /
//! `If-Match`), and parallel `get_ranges`.

use std::fmt;
use std::ops::Range;
use std::time::{SystemTime, UNIX_EPOCH};

use async_trait::async_trait;
use aws_lc_rs::hmac;
use bytes::Bytes;
use futures_util::future::try_join_all;
use futures_util::stream::{self, BoxStream};
use object_store::path::Path as ObjPath;
use object_store::{
    Attributes, CopyOptions, GetOptions, GetRange, GetResult, GetResultPayload, ListResult,
    MultipartUpload, ObjectMeta, ObjectStore, PutMode, PutMultipartOptions, PutOptions, PutPayload,
    PutResult, Result as OsResult, UpdateVersion,
};
use reqwest::header::{AUTHORIZATION, ETAG, HOST, IF_MATCH, IF_NONE_MATCH, RANGE};
use sha2::{Digest as _, Sha256};
use url::Url;

/// Configuration for [`S3ObjectStore`] (AWS S3, `MinIO`, Ceph RGW, Cloudflare R2).
#[derive(Debug, Clone, PartialEq, Eq)]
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
    /// Optional AWS secret access key.
    pub secret_access_key: Option<String>,
    /// Optional temporary STS session token.
    pub session_token: Option<String>,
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

/// S3-compatible [`ObjectStore`] supporting AWS S3, `MinIO`, Ceph RGW, and Cloudflare R2.
#[derive(Debug)]
pub struct S3ObjectStore {
    client: reqwest::Client,
    config: S3StoreConfig,
    base_url: Url,
    path_style: bool,
}

impl fmt::Display for S3ObjectStore {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "S3ObjectStore(s3://{}, {})",
            self.config.bucket, self.base_url
        )
    }
}

impl S3ObjectStore {
    /// Builds an [`S3ObjectStore`] client from `config`.
    ///
    /// # Errors
    /// Returns `object_store::Error::Generic` if the endpoint URL is invalid or uses `http://`
    /// without `allow_http = true`.
    pub fn new(config: S3StoreConfig) -> OsResult<Self> {
        let (raw_url, path_style) = match &config.endpoint {
            Some(ep) => (ep.clone(), true),
            None => (
                format!(
                    "https://{}.s3.{}.amazonaws.com",
                    config.bucket, config.region
                ),
                false,
            ),
        };
        let base_url = Url::parse(&raw_url)
            .map_err(|e| s3_err(format!("invalid S3 endpoint {raw_url:?}: {e}")))?;
        if base_url.scheme() == "http" && !config.allow_http {
            return Err(s3_err(
                "HTTP S3 endpoint requires allow_http=true (or AWS_ALLOW_HTTP=1)",
            ));
        }
        let client = reqwest::Client::builder()
            .build()
            .map_err(|e| s3_err(format!("build S3 HTTP client: {e}")))?;
        Ok(Self {
            client,
            config,
            base_url,
            path_style,
        })
    }

    fn object_url(&self, location: &ObjPath) -> Url {
        let mut url = self.base_url.clone();
        let key = location.as_ref().trim_start_matches('/');
        let path = if self.path_style {
            let base = url.path().trim_end_matches('/');
            format!("{base}/{}/{key}", self.config.bucket)
        } else {
            format!("/{key}")
        };
        url.set_path(&path);
        url
    }

    fn bucket_url(&self) -> Url {
        let mut url = self.base_url.clone();
        if self.path_style {
            let base = url.path().trim_end_matches('/');
            url.set_path(&format!("{base}/{}", self.config.bucket));
        } else {
            url.set_path("/");
        }
        url
    }

    fn sign_request(
        &self,
        mut req: reqwest::RequestBuilder,
        method: &str,
        url: &Url,
        payload_bytes: &[u8],
    ) -> reqwest::RequestBuilder {
        let host = match url.port() {
            Some(port) => format!("{}:{port}", url.host_str().unwrap_or("localhost")),
            None => url.host_str().unwrap_or("localhost").to_owned(),
        };
        let payload_hash = sha256_hex(payload_bytes);
        req = req
            .header(HOST, &host)
            .header("x-amz-content-sha256", &payload_hash);

        let (Some(ak), Some(sk)) = (
            self.config.access_key_id.as_deref(),
            self.config.secret_access_key.as_deref(),
        ) else {
            return req;
        };
        let (amz_date, date_stamp) = utc_amz_timestamps();
        req = req.header("x-amz-date", &amz_date);
        let mut signed_headers = "host;x-amz-content-sha256;x-amz-date".to_owned();
        let mut canonical_headers =
            format!("host:{host}\nx-amz-content-sha256:{payload_hash}\nx-amz-date:{amz_date}\n");
        if let Some(token) = self.config.session_token.as_deref() {
            use std::fmt::Write as _;
            req = req.header("x-amz-security-token", token);
            signed_headers.push_str(";x-amz-security-token");
            let _ = writeln!(canonical_headers, "x-amz-security-token:{token}");
        }

        let canonical_uri = url.path();
        let canonical_query = canonical_query_string(url);
        let canonical_request = format!(
            "{method}\n{canonical_uri}\n{canonical_query}\n{canonical_headers}\n{signed_headers}\n{payload_hash}"
        );
        let scope = format!("{date_stamp}/{}/s3/aws4_request", self.config.region);
        let string_to_sign = format!(
            "AWS4-HMAC-SHA256\n{amz_date}\n{scope}\n{}",
            sha256_hex(canonical_request.as_bytes())
        );

        let k_date = hmac_sha256(format!("AWS4{sk}").as_bytes(), date_stamp.as_bytes());
        let k_region = hmac_sha256(&k_date, self.config.region.as_bytes());
        let k_service = hmac_sha256(&k_region, b"s3");
        let k_signing = hmac_sha256(&k_service, b"aws4_request");
        let sig = hex_lower(&hmac_sha256(&k_signing, string_to_sign.as_bytes()));
        let auth = format!(
            "AWS4-HMAC-SHA256 Credential={ak}/{scope}, SignedHeaders={signed_headers}, Signature={sig}"
        );
        req.header(AUTHORIZATION, auth)
    }

    async fn get_single_range(&self, location: &ObjPath, range: Range<u64>) -> OsResult<Bytes> {
        if range.start >= range.end {
            return Ok(Bytes::new());
        }
        let url = self.object_url(location);
        let range_hdr = format!("bytes={}-{}", range.start, range.end.saturating_sub(1));
        let req = self
            .sign_request(self.client.get(url.clone()), "GET", &url, &[])
            .header(RANGE, range_hdr);
        let resp = req
            .send()
            .await
            .map_err(|e| s3_err(format!("S3 GET range {location}: {e}")))?;
        let status = resp.status();
        if status == reqwest::StatusCode::NOT_FOUND {
            return Err(object_store::Error::NotFound {
                path: location.to_string(),
                source: Box::new(std::io::Error::new(
                    std::io::ErrorKind::NotFound,
                    "S3 object not found",
                )),
            });
        }
        if !status.is_success() {
            return Err(s3_err(format!("S3 GET range {location}: HTTP {status}")));
        }
        resp.bytes()
            .await
            .map_err(|e| s3_err(format!("S3 read body {location}: {e}")))
    }
}

#[async_trait]
impl ObjectStore for S3ObjectStore {
    async fn put_opts(
        &self,
        location: &ObjPath,
        payload: PutPayload,
        opts: PutOptions,
    ) -> OsResult<PutResult> {
        let url = self.object_url(location);
        let body: Bytes = payload.into();
        let mut req = self.sign_request(self.client.put(url.clone()), "PUT", &url, &body);
        match opts.mode {
            PutMode::Overwrite => {}
            PutMode::Create => {
                req = req.header(IF_NONE_MATCH, "*");
            }
            PutMode::Update(UpdateVersion { ref e_tag, .. }) => {
                if let Some(tag) = e_tag {
                    req = req.header(IF_MATCH, tag.as_str());
                }
            }
        }
        let resp = req
            .body(body)
            .send()
            .await
            .map_err(|e| s3_err(format!("S3 PUT {location}: {e}")))?;
        let status = resp.status();
        if status == reqwest::StatusCode::PRECONDITION_FAILED
            || status == reqwest::StatusCode::CONFLICT
        {
            return match opts.mode {
                PutMode::Create => Err(object_store::Error::AlreadyExists {
                    path: location.to_string(),
                    source: Box::new(std::io::Error::new(
                        std::io::ErrorKind::AlreadyExists,
                        "S3 conditional create failed",
                    )),
                }),
                _ => Err(object_store::Error::Precondition {
                    path: location.to_string(),
                    source: Box::new(std::io::Error::other("S3 conditional ETag mismatch")),
                }),
            };
        }
        if !status.is_success() {
            return Err(s3_err(format!("S3 PUT {location}: HTTP {status}")));
        }
        let e_tag = resp
            .headers()
            .get(ETAG)
            .and_then(|v| v.to_str().ok())
            .map(str::to_owned);
        Ok(PutResult {
            e_tag,
            version: None,
            extensions: http::Extensions::default(),
        })
    }

    async fn put_multipart_opts(
        &self,
        _location: &ObjPath,
        _opts: PutMultipartOptions,
    ) -> OsResult<Box<dyn MultipartUpload>> {
        Err(object_store::Error::NotImplemented {
            operation: "put_multipart_opts".to_owned(),
            implementer: "S3ObjectStore".to_owned(),
        })
    }

    async fn get_opts(&self, location: &ObjPath, options: GetOptions) -> OsResult<GetResult> {
        let url = self.object_url(location);
        let method = if options.head { "HEAD" } else { "GET" };
        let builder = if options.head {
            self.client.head(url.clone())
        } else {
            self.client.get(url.clone())
        };
        let mut req = self.sign_request(builder, method, &url, &[]);
        let requested_range = match &options.range {
            Some(GetRange::Bounded(r)) => {
                req = req.header(
                    RANGE,
                    format!("bytes={}-{}", r.start, r.end.saturating_sub(1)),
                );
                Some(r.clone())
            }
            Some(GetRange::Offset(off)) => {
                req = req.header(RANGE, format!("bytes={off}-"));
                None
            }
            Some(GetRange::Suffix(n)) => {
                req = req.header(RANGE, format!("bytes=-{n}"));
                None
            }
            None => None,
        };
        if let Some(tag) = &options.if_match {
            req = req.header(IF_MATCH, tag);
        }
        if let Some(tag) = &options.if_none_match {
            req = req.header(IF_NONE_MATCH, tag);
        }
        let resp = req
            .send()
            .await
            .map_err(|e| s3_err(format!("S3 {method} {location}: {e}")))?;
        let status = resp.status();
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
        if !status.is_success() {
            return Err(s3_err(format!("S3 {method} {location}: HTTP {status}")));
        }
        let e_tag = resp
            .headers()
            .get(ETAG)
            .and_then(|v| v.to_str().ok())
            .map(str::to_owned);
        let content_len = resp
            .headers()
            .get(reqwest::header::CONTENT_LENGTH)
            .and_then(|v| v.to_str().ok())
            .and_then(|s| s.parse::<u64>().ok());
        let body = if options.head {
            Bytes::new()
        } else {
            resp.bytes()
                .await
                .map_err(|e| s3_err(format!("S3 read {location}: {e}")))?
        };
        let body_len = u64::try_from(body.len()).unwrap_or(u64::MAX);
        let size = content_len.unwrap_or(body_len);
        let range = requested_range.unwrap_or(0..size);
        #[expect(
            clippy::default_trait_access,
            reason = "chrono DateTime type re-exported via ObjectMeta"
        )]
        let meta = ObjectMeta {
            location: location.clone(),
            last_modified: Default::default(),
            size,
            e_tag,
            version: None,
        };
        Ok(GetResult {
            payload: GetResultPayload::Stream(Box::pin(stream::once(async move { Ok(body) }))),
            meta,
            range,
            attributes: Attributes::default(),
            extensions: http::Extensions::default(),
        })
    }

    async fn get_ranges(&self, location: &ObjPath, ranges: &[Range<u64>]) -> OsResult<Vec<Bytes>> {
        let futs = ranges
            .iter()
            .cloned()
            .map(|r| self.get_single_range(location, r));
        try_join_all(futs).await
    }

    fn delete_stream(
        &self,
        locations: BoxStream<'static, OsResult<ObjPath>>,
    ) -> BoxStream<'static, OsResult<ObjPath>> {
        let client = self.client.clone();
        let config = self.config.clone();
        let base_url = self.base_url.clone();
        let path_style = self.path_style;
        Box::pin(locations.then(move |res| {
            let s3 = Self {
                client: client.clone(),
                config: config.clone(),
                base_url: base_url.clone(),
                path_style,
            };
            async move {
                let loc = res?;
                let url = s3.object_url(&loc);
                let resp = s3
                    .sign_request(s3.client.delete(url.clone()), "DELETE", &url, &[])
                    .send()
                    .await
                    .map_err(|e| s3_err(format!("S3 DELETE {loc}: {e}")))?;
                let status = resp.status();
                if status == reqwest::StatusCode::NOT_FOUND || status.is_success() {
                    Ok(loc)
                } else {
                    Err(s3_err(format!("S3 DELETE {loc}: HTTP {status}")))
                }
            }
        }))
    }

    fn list(&self, prefix: Option<&ObjPath>) -> BoxStream<'static, OsResult<ObjectMeta>> {
        let mut url = self.bucket_url();
        {
            let mut pairs = url.query_pairs_mut();
            pairs.append_pair("list-type", "2");
            if let Some(p) = prefix {
                pairs.append_pair("prefix", p.as_ref());
            }
        }
        let req = self.sign_request(self.client.get(url.clone()), "GET", &url, &[]);
        Box::pin(
            stream::once(async move {
                let resp = req
                    .send()
                    .await
                    .map_err(|e| s3_err(format!("S3 LIST: {e}")))?;
                if !resp.status().is_success() {
                    return Err(s3_err(format!("S3 LIST: HTTP {}", resp.status())));
                }
                let xml = resp
                    .text()
                    .await
                    .map_err(|e| s3_err(format!("S3 LIST body: {e}")))?;
                Ok(parse_list_v2_xml(&xml))
            })
            .flat_map_unordered(None, |res| match res {
                Ok(items) => Box::pin(stream::iter(items.into_iter().map(Ok)))
                    as BoxStream<'static, OsResult<ObjectMeta>>,
                Err(e) => Box::pin(stream::once(async move { Err(e) })),
            }),
        )
    }

    async fn list_with_delimiter(&self, prefix: Option<&ObjPath>) -> OsResult<ListResult> {
        use futures_util::TryStreamExt as _;
        let objects: Vec<ObjectMeta> = self.list(prefix).try_collect().await?;
        Ok(ListResult {
            common_prefixes: Vec::new(),
            objects,
            extensions: http::Extensions::default(),
        })
    }

    async fn copy_opts(&self, from: &ObjPath, to: &ObjPath, _options: CopyOptions) -> OsResult<()> {
        let bytes = self
            .get_opts(from, GetOptions::default())
            .await?
            .bytes()
            .await?;
        let _ = self
            .put_opts(to, PutPayload::from_bytes(bytes), PutOptions::default())
            .await?;
        Ok(())
    }
}

use futures_util::StreamExt as _;

fn parse_list_v2_xml(xml: &str) -> Vec<ObjectMeta> {
    let mut out = Vec::new();
    let mut rest = xml;
    while let Some(start) = rest.find("<Contents>") {
        let after = rest.get(start + 10..).unwrap_or_default();
        let Some(end) = after.find("</Contents>") else {
            break;
        };
        let block = after.get(..end).unwrap_or_default();
        let key = xml_tag(block, "Key");
        let size = xml_tag(block, "Size")
            .and_then(|s| s.parse::<u64>().ok())
            .unwrap_or(0);
        let e_tag = xml_tag(block, "ETag").map(str::to_owned);
        if let Some(k) = key {
            #[expect(
                clippy::default_trait_access,
                reason = "chrono DateTime type re-exported via ObjectMeta"
            )]
            out.push(ObjectMeta {
                location: ObjPath::from(k),
                last_modified: Default::default(),
                size,
                e_tag,
                version: None,
            });
        }
        rest = after.get(end + 11..).unwrap_or_default();
    }
    out
}

fn xml_tag<'a>(block: &'a str, tag: &str) -> Option<&'a str> {
    let open = format!("<{tag}>");
    let close = format!("</{tag}>");
    let start = block.find(&open)?.saturating_add(open.len());
    let tail = block.get(start..)?;
    let end = tail.find(&close)?;
    tail.get(..end)
}

fn s3_err(msg: impl Into<String>) -> object_store::Error {
    object_store::Error::Generic {
        store: "S3ObjectStore",
        source: Box::new(std::io::Error::other(msg.into())),
    }
}

fn hmac_sha256(key: &[u8], data: &[u8]) -> [u8; 32] {
    let k = hmac::Key::new(hmac::HMAC_SHA256, key);
    let tag = hmac::sign(&k, data);
    let mut out = [0_u8; 32];
    if let Some(src) = tag.as_ref().get(..32) {
        out.copy_from_slice(src);
    }
    out
}

fn sha256_hex(data: &[u8]) -> String {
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

fn canonical_query_string(url: &Url) -> String {
    let mut pairs: Vec<(String, String)> = url
        .query_pairs()
        .map(|(k, v)| (k.into_owned(), v.into_owned()))
        .collect();
    pairs.sort();
    pairs
        .into_iter()
        .map(|(k, v)| format!("{k}={v}"))
        .collect::<Vec<_>>()
        .join("&")
}

/// Returns `(YYYYMMDDTHHMMSSZ, YYYYMMDD)` UTC timestamps without external date dependencies.
fn utc_amz_timestamps() -> (String, String) {
    let secs = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .map_or(0_u64, |d| d.as_secs());
    let days = i64::try_from(secs / 86_400).unwrap_or(0);
    let rem = secs % 86_400;
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;
    // Howard Hinnant civil-from-days algorithm.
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
