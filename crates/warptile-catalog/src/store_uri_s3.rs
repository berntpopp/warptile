//! Pure-Rust `#![forbid(unsafe_code)]` AWS S3 / `MinIO` / Ceph RGW / Cloudflare R2
//! [`ObjectStore`] implementation with RFC 3986 `SigV4` signing, paginated `ListObjectsV2`,
//! HTTP 206 `Content-Range` verification, conditional CAS (`If-None-Match: *` / `If-Match`),
//! redacted credentials, no-redirect client policy, bounded retries, and parallel `get_ranges`.

use std::fmt;
use std::ops::Range;
use std::time::Duration;

use async_trait::async_trait;
use bytes::Bytes;
use futures_util::StreamExt as _;
use futures_util::future::try_join_all;
use futures_util::stream::{self, BoxStream};
use object_store::path::Path as ObjPath;
use object_store::{
    CopyMode, CopyOptions, GetOptions, GetRange, GetResult, GetResultPayload, ListResult,
    MultipartUpload, ObjectMeta, ObjectStore, PutMode, PutMultipartOptions, PutOptions, PutPayload,
    PutResult, Result as OsResult, UpdateVersion,
};
use reqwest::StatusCode;
use reqwest::header::{AUTHORIZATION, CONTENT_RANGE, ETAG, HOST, IF_MATCH, IF_NONE_MATCH, RANGE};
use url::Url;

pub use crate::store_uri_s3_wire::S3StoreConfig;
use crate::store_uri_s3_wire::{
    ListV2Page, compute_sigv4_authorization, encode_canonical_query, extract_meta_headers,
    parse_content_range, parse_list_v2_xml, parse_s3_get_headers, s3_err, s3_transport_err,
    sha256_hex, sigv4_uri_encode, utc_amz_timestamps, verify_bounded_content_range,
};

const MAX_RETRIES: u32 = 3;
const CONNECT_TIMEOUT: Duration = Duration::from_secs(10);
const REQUEST_TIMEOUT: Duration = Duration::from_secs(60);

/// S3-compatible [`ObjectStore`] supporting AWS S3, `MinIO`, Ceph RGW, and Cloudflare R2.
#[derive(Clone)]
pub struct S3ObjectStore {
    client: reqwest::Client,
    config: S3StoreConfig,
    base_url: Url,
    path_style: bool,
}

impl fmt::Debug for S3ObjectStore {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("S3ObjectStore")
            .field("config", &self.config)
            .field("base_url", &self.base_url.as_str())
            .field("path_style", &self.path_style)
            .finish_non_exhaustive()
    }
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
        // Disable redirects so SigV4 Authorization headers are never leaked across redirects.
        let client = reqwest::Client::builder()
            .redirect(reqwest::redirect::Policy::none())
            .connect_timeout(CONNECT_TIMEOUT)
            .timeout(REQUEST_TIMEOUT)
            .build()
            .map_err(|e| s3_err(format!("build S3 HTTP client: {e}")))?;
        Ok(Self {
            client,
            config,
            base_url,
            path_style,
        })
    }

    fn build_url(&self, raw_path: &str, query_pairs: &[(&str, &str)]) -> (Url, String, String) {
        let canonical_uri = sigv4_uri_encode(raw_path, false);
        let canonical_query = encode_canonical_query(query_pairs);
        let mut url = self.base_url.clone();
        url.set_path(&canonical_uri);
        if canonical_query.is_empty() {
            url.set_query(None);
        } else {
            url.set_query(Some(&canonical_query));
        }
        (url, canonical_uri, canonical_query)
    }

    fn object_url(&self, location: &ObjPath) -> (Url, String, String) {
        let key = location.as_ref().trim_start_matches('/');
        let raw_path = if self.path_style {
            let base = self.base_url.path().trim_end_matches('/');
            format!("{base}/{}/{key}", self.config.bucket)
        } else {
            format!("/{key}")
        };
        self.build_url(&raw_path, &[])
    }

    fn bucket_url(&self, query_pairs: &[(&str, &str)]) -> (Url, String, String) {
        let raw_path = if self.path_style {
            let base = self.base_url.path().trim_end_matches('/');
            format!("{base}/{}", self.config.bucket)
        } else {
            "/".to_owned()
        };
        self.build_url(&raw_path, query_pairs)
    }

    #[expect(
        clippy::too_many_arguments,
        reason = "SigV4 signer with optional signed metadata headers"
    )]
    fn sign_request(
        &self,
        mut req: reqwest::RequestBuilder,
        method: &str,
        url: &Url,
        canonical_uri: &str,
        canonical_query: &str,
        payload_bytes: &[u8],
        extra_headers: &[(String, String)],
    ) -> reqwest::RequestBuilder {
        let host = match url.port() {
            Some(port) => format!("{}:{port}", url.host_str().unwrap_or("localhost")),
            None => url.host_str().unwrap_or("localhost").to_owned(),
        };
        let payload_hash = sha256_hex(payload_bytes);
        req = req
            .header(HOST, &host)
            .header("x-amz-content-sha256", &payload_hash);
        for (k, v) in extra_headers {
            req = req.header(k.as_str(), v.as_str());
        }
        let (Some(ak), Some(sk)) = (
            self.config.access_key_id.as_deref(),
            self.config.secret_access_key.as_deref(),
        ) else {
            return req;
        };
        let (amz_date, date_stamp) = utc_amz_timestamps();
        req = req.header("x-amz-date", &amz_date);
        if let Some(token) = self.config.session_token.as_deref() {
            req = req.header("x-amz-security-token", token);
        }
        let auth = compute_sigv4_authorization(
            method,
            canonical_uri,
            canonical_query,
            &host,
            &payload_hash,
            &amz_date,
            &date_stamp,
            &self.config.region,
            ak,
            sk,
            self.config.session_token.as_deref(),
            extra_headers,
        );
        req.header(AUTHORIZATION, auth)
    }

    async fn send_with_retry<F>(&self, label: &str, mut build_req: F) -> OsResult<reqwest::Response>
    where
        F: FnMut() -> reqwest::RequestBuilder,
    {
        for attempt in 0..=MAX_RETRIES {
            match build_req().send().await {
                Ok(resp) => {
                    let s = resp.status();
                    let retryable = matches!(
                        s,
                        StatusCode::TOO_MANY_REQUESTS
                            | StatusCode::INTERNAL_SERVER_ERROR
                            | StatusCode::BAD_GATEWAY
                            | StatusCode::SERVICE_UNAVAILABLE
                            | StatusCode::GATEWAY_TIMEOUT
                            // Another request was in progress. It may have failed, so that even
                            // a conditional write is not refused yet; that would be a 412.
                            | StatusCode::CONFLICT
                    );
                    if retryable && attempt < MAX_RETRIES {
                        tokio::time::sleep(Duration::from_millis(100_u64 << attempt)).await;
                        continue;
                    }
                    return Ok(resp);
                }
                Err(err) if (err.is_connect() || err.is_timeout()) && attempt < MAX_RETRIES => {
                    tokio::time::sleep(Duration::from_millis(100_u64 << attempt)).await;
                }
                Err(err) => return Err(s3_transport_err(label, &err)),
            }
        }
        Err(s3_err(format!("{label}: exhausted retries")))
    }

    async fn get_single_range(&self, location: &ObjPath, range: Range<u64>) -> OsResult<Bytes> {
        if range.start >= range.end {
            return Ok(Bytes::new());
        }
        let (url, c_uri, c_query) = self.object_url(location);
        let range_hdr = format!("bytes={}-{}", range.start, range.end.saturating_sub(1));
        let resp = self
            .send_with_retry(&format!("S3 GET range {location}"), || {
                self.sign_request(
                    self.client.get(url.clone()),
                    "GET",
                    &url,
                    &c_uri,
                    &c_query,
                    &[],
                    &[],
                )
                .header(RANGE, &range_hdr)
            })
            .await?;
        let status = resp.status();
        if status == StatusCode::NOT_FOUND {
            return Err(object_store::Error::NotFound {
                path: location.to_string(),
                source: Box::new(std::io::Error::new(
                    std::io::ErrorKind::NotFound,
                    "S3 object not found",
                )),
            });
        }
        if status != StatusCode::PARTIAL_CONTENT {
            return Err(s3_err(format!(
                "S3 GET range {location}: expected HTTP 206 Partial Content, got HTTP {status}"
            )));
        }
        let cr_hdr = resp
            .headers()
            .get(CONTENT_RANGE)
            .and_then(|v| v.to_str().ok())
            .ok_or_else(|| {
                s3_err(format!(
                    "S3 GET range {location}: missing Content-Range header on HTTP 206"
                ))
            })?;
        let cr = parse_content_range(cr_hdr)?;
        let body = resp
            .bytes()
            .await
            .map_err(|e| s3_err(format!("S3 read body {location}: {e}")))?;
        verify_bounded_content_range(cr, &range, body.len())?;
        Ok(body)
    }

    async fn list_page(
        &self,
        prefix: Option<&str>,
        delimiter: Option<&str>,
        continuation_token: Option<&str>,
    ) -> OsResult<ListV2Page> {
        let mut params: Vec<(&str, &str)> = vec![("list-type", "2")];
        if let Some(p) = prefix.filter(|s| !s.is_empty()) {
            params.push(("prefix", p));
        }
        if let Some(d) = delimiter {
            params.push(("delimiter", d));
        }
        if let Some(tok) = continuation_token {
            params.push(("continuation-token", tok));
        }
        let (url, c_uri, c_query) = self.bucket_url(&params);
        let resp = self
            .send_with_retry("S3 LIST", || {
                self.sign_request(
                    self.client.get(url.clone()),
                    "GET",
                    &url,
                    &c_uri,
                    &c_query,
                    &[],
                    &[],
                )
            })
            .await?;
        if !resp.status().is_success() {
            return Err(s3_err(format!("S3 LIST: HTTP {}", resp.status())));
        }
        let xml = resp
            .text()
            .await
            .map_err(|e| s3_err(format!("S3 LIST body: {e}")))?;
        parse_list_v2_xml(&xml)
    }

    async fn list_all_pages(
        &self,
        prefix: Option<&ObjPath>,
        delimiter: Option<&str>,
    ) -> OsResult<(Vec<ObjectMeta>, Vec<ObjPath>)> {
        let raw_prefix: Option<String> = prefix.and_then(|p| {
            let trimmed = p.as_ref().trim_matches('/');
            if trimmed.is_empty() {
                None
            } else if delimiter.is_some() {
                Some(format!("{trimmed}/"))
            } else {
                Some(trimmed.to_owned())
            }
        });
        let mut objects = Vec::new();
        let mut common_prefixes = Vec::new();
        let mut token: Option<String> = None;
        loop {
            let page = self
                .list_page(raw_prefix.as_deref(), delimiter, token.as_deref())
                .await?;
            for meta in page.objects {
                if let Some(p) = prefix
                    && !meta.location.prefix_matches(p)
                {
                    continue;
                }
                objects.push(meta);
            }
            common_prefixes.extend(page.common_prefixes);
            if !page.is_truncated {
                break;
            }
            token = page.next_continuation_token;
        }
        Ok((objects, common_prefixes))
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
        let (url, c_uri, c_query) = self.object_url(location);
        let body: Bytes = payload.into();
        let mode_hdr: Option<(reqwest::header::HeaderName, String)> = match opts.mode {
            PutMode::Overwrite => None,
            PutMode::Create => Some((IF_NONE_MATCH, "*".to_owned())),
            PutMode::Update(UpdateVersion { ref e_tag, .. }) => {
                let tag = e_tag.as_ref().ok_or_else(|| {
                    s3_err(format!(
                        "S3 conditional PUT update for {location} requires an ETag"
                    ))
                })?;
                Some((IF_MATCH, tag.clone()))
            }
        };
        let meta_headers = extract_meta_headers(&opts.attributes);
        let resp = self
            .send_with_retry(&format!("S3 PUT {location}"), || {
                let mut req = self.sign_request(
                    self.client.put(url.clone()),
                    "PUT",
                    &url,
                    &c_uri,
                    &c_query,
                    &body,
                    &meta_headers,
                );
                if let Some((ref name, ref val)) = mode_hdr {
                    req = req.header(name.clone(), val.as_str());
                }
                req.body(body.clone())
            })
            .await?;
        let status = resp.status();
        if status == StatusCode::PRECONDITION_FAILED || status == StatusCode::CONFLICT {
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
        let (url, c_uri, c_query) = self.object_url(location);
        let method = if options.head { "HEAD" } else { "GET" };
        let range_hdr = match &options.range {
            Some(GetRange::Bounded(r)) => {
                Some(format!("bytes={}-{}", r.start, r.end.saturating_sub(1)))
            }
            Some(GetRange::Offset(off)) => Some(format!("bytes={off}-")),
            Some(GetRange::Suffix(n)) => Some(format!("bytes=-{n}")),
            None => None,
        };
        let resp = self
            .send_with_retry(&format!("S3 {method} {location}"), || {
                let builder = if options.head {
                    self.client.head(url.clone())
                } else {
                    self.client.get(url.clone())
                };
                let mut req = self.sign_request(builder, method, &url, &c_uri, &c_query, &[], &[]);
                if let Some(ref rh) = range_hdr {
                    req = req.header(RANGE, rh.as_str());
                }
                if let Some(ref tag) = options.if_match {
                    req = req.header(IF_MATCH, tag.as_str());
                }
                if let Some(ref tag) = options.if_none_match {
                    req = req.header(IF_NONE_MATCH, tag.as_str());
                }
                req
            })
            .await?;
        let hdr = parse_s3_get_headers(method, location, &options, resp.status(), resp.headers())?;
        let body = if options.head {
            Bytes::new()
        } else {
            resp.bytes()
                .await
                .map_err(|e| s3_transport_err(&format!("S3 read {location}"), &e))?
        };
        if let Some(cr) = hdr.parsed_cr {
            if let Some(GetRange::Bounded(ref req_r)) = options.range {
                verify_bounded_content_range(cr, req_r, body.len())?;
            } else {
                let body_u64 = u64::try_from(body.len()).unwrap_or(u64::MAX);
                if body_u64 != cr.len() {
                    return Err(s3_err(format!(
                        "S3 ranged GET {location}: body length {body_u64} != Content-Range {}",
                        cr.len()
                    )));
                }
            }
        }
        let body_len = u64::try_from(body.len()).unwrap_or(u64::MAX);
        let (size, range) = if let Some(cr) = hdr.parsed_cr {
            (cr.total_size, cr.start..cr.end_inclusive.saturating_add(1))
        } else {
            let sz = hdr.content_len.unwrap_or(body_len);
            (sz, 0..sz)
        };
        let meta = ObjectMeta {
            location: location.clone(),
            last_modified: hdr.last_modified,
            size,
            e_tag: hdr.e_tag,
            version: None,
        };
        Ok(GetResult {
            payload: GetResultPayload::Stream(Box::pin(stream::once(async move { Ok(body) }))),
            meta,
            range,
            attributes: hdr.attributes,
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
        let s3 = self.clone();
        Box::pin(locations.then(move |res| {
            let s3 = s3.clone();
            async move {
                let loc = res?;
                let (url, c_uri, c_query) = s3.object_url(&loc);
                let resp = s3
                    .send_with_retry(&format!("S3 DELETE {loc}"), || {
                        s3.sign_request(
                            s3.client.delete(url.clone()),
                            "DELETE",
                            &url,
                            &c_uri,
                            &c_query,
                            &[],
                            &[],
                        )
                    })
                    .await?;
                let status = resp.status();
                if status == StatusCode::NOT_FOUND || status.is_success() {
                    Ok(loc)
                } else {
                    Err(s3_err(format!("S3 DELETE {loc}: HTTP {status}")))
                }
            }
        }))
    }

    fn list(&self, prefix: Option<&ObjPath>) -> BoxStream<'static, OsResult<ObjectMeta>> {
        let s3 = self.clone();
        let owned_prefix = prefix.cloned();
        Box::pin(
            stream::once(async move {
                let (objs, _) = s3.list_all_pages(owned_prefix.as_ref(), None).await?;
                Ok(objs)
            })
            .flat_map_unordered(None, |res: OsResult<Vec<ObjectMeta>>| match res {
                Ok(items) => Box::pin(stream::iter(items.into_iter().map(Ok)))
                    as BoxStream<'static, OsResult<ObjectMeta>>,
                Err(e) => Box::pin(stream::once(async move { Err(e) })),
            }),
        )
    }

    async fn list_with_delimiter(&self, prefix: Option<&ObjPath>) -> OsResult<ListResult> {
        let (objects, common_prefixes) = self.list_all_pages(prefix, Some("/")).await?;
        Ok(ListResult {
            common_prefixes,
            objects,
            extensions: http::Extensions::default(),
        })
    }

    async fn copy_opts(&self, from: &ObjPath, to: &ObjPath, options: CopyOptions) -> OsResult<()> {
        let bytes = self
            .get_opts(from, GetOptions::default())
            .await?
            .bytes()
            .await?;
        let put_mode = match options.mode {
            CopyMode::Overwrite => PutMode::Overwrite,
            CopyMode::Create => PutMode::Create,
        };
        let _ = self
            .put_opts(
                to,
                PutPayload::from_bytes(bytes),
                PutOptions {
                    mode: put_mode,
                    ..PutOptions::default()
                },
            )
            .await?;
        Ok(())
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::io::{Read as _, Write as _};

    use super::*;

    #[tokio::test]
    async fn a_conditional_write_is_repeated_after_a_conflict_in_progress() {
        let server = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let endpoint = format!("http://{}", server.local_addr().unwrap());
        let answers = std::thread::spawn(move || {
            for status in ["409 Conflict", "200 OK"] {
                let (mut stream, _) = server.accept().unwrap();
                let (mut request, mut buf) = (Vec::new(), [0; 4096]);
                while !request.ends_with(b"payload") {
                    let n = stream.read(&mut buf).unwrap();
                    assert_ne!(n, 0);
                    request.extend(buf.iter().take(n));
                }
                let head = format!("HTTP/1.1 {status}\r\n");
                let rest = "Content-Length: 0\r\nConnection: close\r\n\r\n";
                stream.write_all((head + rest).as_bytes()).unwrap();
            }
        });
        let store = S3ObjectStore::new(S3StoreConfig {
            bucket: "b".to_owned(),
            endpoint: Some(endpoint),
            region: "us-east-1".to_owned(),
            allow_http: true,
            access_key_id: None,
            secret_access_key: None,
            session_token: None,
        })
        .unwrap();
        let options = PutOptions::from(PutMode::Create);
        let path = ObjPath::from("k");
        let written = store.put_opts(&path, "payload".into(), options);
        written.await.unwrap();
        answers.join().unwrap();
    }
}
