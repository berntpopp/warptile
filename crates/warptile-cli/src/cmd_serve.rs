//! Stateless read-only GA4GH Beacon v2 HTTP JSON server (`warptile serve --beacon-v2`).
//!
//! Serves `/api/info`, `/api/service-info`, `/api/g_variants`, `/api/individuals`, and `/healthz`
//! directly over `tokio::net::TcpListener` with bounded concurrency (`Semaphore`), per-connection
//! I/O timeouts, fail-closed bearer-token DUO RBAC, k-anonymity, authentic GA4GH VRS 2.0 allele
//! objects, optional `--reference` FASTA support, optional `NVMe` [`DiskCacheConfig`] for remote
//! cloud stores, and `< 50 ms` Axis-3 `AN` queries.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead as _, BufReader};
use std::path::Path;
use std::sync::Arc;
use std::time::Duration;

use serde_json::{Value, json};
use tokio::io::{AsyncReadExt as _, AsyncWriteExt as _};
use tokio::net::{TcpListener, TcpStream};
use tokio::sync::Semaphore;
use warptile_catalog::{
    BeaconConfig, BeaconGranularity, BeaconHttpResponse, BeaconService, BeaconVariantQuery,
    DiskCacheConfig, EngineConfig, StoreUri, StoreUriOptions, WarptileEngine,
};
use warptile_core::duo::{AccessRequest, ConsentRegistry};
use warptile_core::vrs::{grch38_refget_accession, refget_accession};
use warptile_core::{CoreError, assembly_names};

use crate::args_serve::{BeaconGranularityArg, ServeArgs};
use crate::store_open::open_store_for_query;

/// Hard cap on incoming HTTP request bytes (`64 KiB`) to prevent OOM `DoS`.
const MAX_HTTP_REQUEST_BYTES: usize = 64 * 1024;
/// Maximum concurrent client sockets served simultaneously (protects file descriptors & RAM).
const MAX_CONCURRENT_CONNECTIONS: usize = 128;
/// Maximum wall-clock time allowed for reading a request or writing a response (blocks slowloris).
const CONNECTION_IO_TIMEOUT: Duration = Duration::from_secs(10);

/// Runs `warptile serve --beacon-v2`, binding `args.bind` and serving until shutdown.
///
/// # Errors
/// Returns [`CoreError`] on misconfiguration (e.g. `--duo-registry` without `--duo-tokens`,
/// mismatched `--assembly`), store/FASTA load failure, or socket bind failure.
pub async fn run_serve(args: &ServeArgs) -> Result<Value, CoreError> {
    if !args.beacon_v2 {
        return Err(CoreError::Codec(
            "warptile serve currently requires --beacon-v2".to_owned(),
        ));
    }
    if args.duo_registry.is_some() && args.duo_tokens.is_none() {
        return Err(CoreError::Codec(
            "--duo-registry requires --duo-tokens (fail-closed: unauthenticated DUO claims are not permitted)".to_owned(),
        ));
    }

    let uri = StoreUri::parse(&args.access.store)?;
    let (engine, store_contigs) = if uri.is_remote() && args.disk_cache_dir.is_some() {
        let cache_dir = args
            .disk_cache_dir
            .clone()
            .ok_or_else(|| CoreError::Codec("missing disk_cache_dir".to_owned()))?;
        let opts = StoreUriOptions {
            disk_cache: Some(DiskCacheConfig::new(cache_dir, args.disk_cache_max_bytes)),
            ..StoreUriOptions::default()
        };
        let (store, kv) = uri.build_existing_with_options(&opts)?;
        let eng = WarptileEngine::open_existing_with(store, kv, EngineConfig::default()).await?;
        (eng, Vec::new())
    } else {
        let (eng, meta, _keyring) = open_store_for_query(&args.access).await?;
        let contigs: Vec<(warptile_core::ContigId, String)> = meta
            .contigs
            .iter()
            .map(|(id, n)| (id, n.to_owned()))
            .collect();
        (eng, contigs)
    };

    let assembly = resolve_beacon_assembly(engine.coord_system(), args.assembly.as_deref())?;
    let is_grch38 =
        assembly.eq_ignore_ascii_case("GRCh38") || assembly.eq_ignore_ascii_case("hg38");
    let mut cfg = BeaconConfig::default_human(&assembly);
    cfg.beacon_id.clone_from(&args.beacon_id);
    cfg.name.clone_from(&args.name);
    cfg.min_count_threshold = args.min_count;
    cfg.max_granularity = match args.granularity {
        BeaconGranularityArg::Boolean => BeaconGranularity::Boolean,
        BeaconGranularityArg::Count => BeaconGranularity::Count,
        BeaconGranularityArg::Aggregated => BeaconGranularity::Aggregated,
    };

    for (id, name) in store_contigs {
        let acc = is_grch38
            .then(|| grch38_refget_accession(&name).map(str::to_owned))
            .flatten();
        cfg.contigs.insert(name, (id, acc));
    }
    if let Some(ref fasta_path) = args.reference {
        load_reference_fasta_into_config(fasta_path, &mut cfg)?;
    }
    if let Some(ref duo_path) = args.duo_registry {
        let raw = fs::read(duo_path).map_err(|e| {
            CoreError::Storage(format!("read DUO registry {}: {e}", duo_path.display()))
        })?;
        let reg = if raw.starts_with(&warptile_core::duo::MAGIC_CONSENT_V1) {
            ConsentRegistry::decode_wire(&raw)?
        } else {
            ConsentRegistry::from_json_slice(&raw)?
        };
        cfg.consent_registry = Some(reg);
    }
    if let Some(ref tokens_path) = args.duo_tokens {
        let tokens = load_duo_tokens(tokens_path)?;
        if tokens.is_empty() && cfg.consent_registry.is_some() {
            return Err(CoreError::Codec(
                "--duo-tokens map cannot be empty when --duo-registry is enabled".to_owned(),
            ));
        }
        cfg.bearer_tokens = tokens;
    }

    let service = Arc::new(BeaconService::new(Arc::new(engine), cfg, None));
    let listener = TcpListener::bind(&args.bind)
        .await
        .map_err(|e| CoreError::Storage(format!("bind {}: {e}", args.bind)))?;
    let local_addr = listener
        .local_addr()
        .map_err(|e| CoreError::Storage(format!("local_addr: {e}")))?;
    tracing::info!(addr = %local_addr, assembly = %assembly, "warptile Beacon v2 server listening");

    serve_listener(listener, service).await?;
    Ok(json!({ "status": "stopped", "bind": local_addr.to_string() }))
}

/// Validates and resolves the Beacon genome assembly against the store's recorded coordinate system.
///
/// # Errors
/// Returns [`CoreError::Codec`] if an explicit `--assembly` disagrees with the store's coordinate
/// system.
pub fn resolve_beacon_assembly(
    store_coord_system: Option<&str>,
    requested: Option<&str>,
) -> Result<String, CoreError> {
    match (store_coord_system, requested) {
        (Some(store_cs), Some(req)) => {
            let alias_match = store_cs.eq_ignore_ascii_case(req)
                || assembly_names(store_cs)
                    .iter()
                    .any(|a| a.eq_ignore_ascii_case(req));
            if !alias_match {
                return Err(CoreError::Codec(format!(
                    "Beacon --assembly {req:?} disagrees with store coordinate system {store_cs:?}"
                )));
            }
            Ok(store_cs.to_owned())
        }
        (Some(store_cs), None) => Ok(store_cs.to_owned()),
        (None, Some(req)) => Ok(req.to_owned()),
        (None, None) => Ok("GRCh38".to_owned()),
    }
}

/// Loads bearer token -> DUO [`AccessRequest`] mappings from a JSON object file.
///
/// Accepts either full `AccessRequest` JSON objects or compact DUO code strings (`"HMB,IRB"`).
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on read or parse failure.
pub fn load_duo_tokens(path: &Path) -> Result<BTreeMap<String, AccessRequest>, CoreError> {
    let raw = fs::read(path)
        .map_err(|e| CoreError::Storage(format!("read DUO tokens {}: {e}", path.display())))?;
    let obj: BTreeMap<String, Value> = serde_json::from_slice(&raw)
        .map_err(|e| CoreError::Codec(format!("parse DUO tokens JSON: {e}")))?;
    let mut out = BTreeMap::new();
    for (token, val) in obj {
        if token.trim().is_empty() {
            return Err(CoreError::Codec(
                "DUO bearer token key cannot be empty".to_owned(),
            ));
        }
        let req = match val {
            Value::String(s) => AccessRequest::from_duo_codes(&s)?,
            other => serde_json::from_value::<AccessRequest>(other).map_err(|e| {
                CoreError::Codec(format!("invalid AccessRequest in DUO tokens: {e}"))
            })?,
        };
        out.insert(token, req);
    }
    Ok(out)
}

/// Loads reference FASTA sequences to compute authentic Refget `SQ.*` digests and enable exact
/// VRS 2.0 indel repeat justification.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on FASTA I/O or format errors.
pub fn load_reference_fasta_into_config(
    fasta_path: &Path,
    cfg: &mut BeaconConfig,
) -> Result<(), CoreError> {
    let file = File::open(fasta_path)
        .map_err(|e| CoreError::Storage(format!("open FASTA {}: {e}", fasta_path.display())))?;
    let reader = BufReader::new(file);
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let flush = |name: &str, seq: &[u8], cfg: &mut BeaconConfig| {
        if seq.is_empty() {
            return;
        }
        let acc = refget_accession(seq);
        let shared = Arc::new(seq.to_vec());
        if let Some((cid, existing_acc)) = cfg.contigs.get_mut(name) {
            *existing_acc = Some(acc.clone());
            cfg.reference_sequences.insert(*cid, Arc::clone(&shared));
            let target_cid = *cid;
            for (other_cid, other_acc) in cfg.contigs.values_mut() {
                if *other_cid == target_cid {
                    *other_acc = Some(acc.clone());
                }
            }
        }
    };
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| CoreError::Storage(format!("read FASTA line: {e}")))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(prev) = current_name.take() {
                flush(&prev, &current_seq, cfg);
                current_seq.clear();
            }
            let name = header.split_whitespace().next().unwrap_or_default();
            if !name.is_empty() {
                current_name = Some(name.to_owned());
            }
        } else if current_name.is_some() {
            current_seq.extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if let Some(prev) = current_name {
        flush(&prev, &current_seq, cfg);
    }
    Ok(())
}

/// Runs the bounded HTTP accept loop over an already-bound [`TcpListener`].
///
/// Transient accept errors (e.g. `EMFILE`/`ECONNRESET`) are logged with backoff instead of
/// terminating the server, and active connections are bounded by [`MAX_CONCURRENT_CONNECTIONS`].
///
/// # Errors
/// Never returns under normal operation unless the runtime shuts down.
pub async fn serve_listener(
    listener: TcpListener,
    service: Arc<BeaconService>,
) -> Result<(), CoreError> {
    let limiter = Arc::new(Semaphore::new(MAX_CONCURRENT_CONNECTIONS));
    loop {
        let Ok(permit) = Arc::clone(&limiter).acquire_owned().await else {
            return Ok(());
        };
        let (stream, _) = match listener.accept().await {
            Ok(conn) => conn,
            Err(e) => {
                drop(permit);
                tracing::warn!(error = %e, "transient Beacon accept error; backing off 50ms");
                tokio::time::sleep(Duration::from_millis(50)).await;
                continue;
            }
        };
        let svc = Arc::clone(&service);
        tokio::spawn(async move {
            let _permit = permit;
            if let Err(e) = handle_connection(stream, svc).await {
                tracing::debug!(error = %e, "Beacon connection closed with error");
            }
        });
    }
}

/// Handles one HTTP/1.1 request on `stream` with strict I/O timeouts and writes a JSON response.
///
/// # Errors
/// Returns [`CoreError::Storage`] on timeout or socket I/O error.
pub async fn handle_connection(
    mut stream: TcpStream,
    service: Arc<BeaconService>,
) -> Result<(), CoreError> {
    let mut buf = Vec::with_capacity(4096);
    let mut chunk = [0_u8; 4096];
    let header_end;
    loop {
        let n = tokio::time::timeout(CONNECTION_IO_TIMEOUT, stream.read(&mut chunk))
            .await
            .map_err(|_| CoreError::Storage("HTTP request header read timed out".to_owned()))?
            .map_err(|e| CoreError::Storage(format!("read HTTP request: {e}")))?;
        if n == 0 {
            return Ok(());
        }
        if buf.len().saturating_add(n) > MAX_HTTP_REQUEST_BYTES {
            write_http_json(
                &mut stream,
                413,
                &json!({
                    "meta": {"beaconId": service.beacon_id(), "apiVersion": "v2.0.0"},
                    "error": {"errorCode": 413, "errorMessage": "request body too large"}
                }),
                0,
            )
            .await?;
            return Ok(());
        }
        if let Some(src) = chunk.get(..n) {
            buf.extend_from_slice(src);
        }
        if let Some(pos) = find_subslice(&buf, b"\r\n\r\n") {
            header_end = pos + 4;
            break;
        }
    }

    let head_str = String::from_utf8_lossy(buf.get(..header_end).unwrap_or_default()).into_owned();
    let mut lines = head_str.lines();
    let request_line = lines.next().unwrap_or_default();
    let mut parts = request_line.split_whitespace();
    let method = parts.next().unwrap_or_default();
    let raw_target = parts.next().unwrap_or("/");

    let mut headers: BTreeMap<String, String> = BTreeMap::new();
    for line in lines {
        if let Some((k, v)) = line.split_once(':') {
            headers.insert(k.trim().to_ascii_lowercase(), v.trim().to_owned());
        }
    }

    let content_len = headers
        .get("content-length")
        .and_then(|v| v.parse::<usize>().ok())
        .unwrap_or(0);
    if header_end.saturating_add(content_len) > MAX_HTTP_REQUEST_BYTES {
        write_http_json(
            &mut stream,
            413,
            &json!({
                "meta": {"beaconId": service.beacon_id(), "apiVersion": "v2.0.0"},
                "error": {"errorCode": 413, "errorMessage": "request body too large"}
            }),
            0,
        )
        .await?;
        return Ok(());
    }
    while buf.len() < header_end.saturating_add(content_len) {
        let n = tokio::time::timeout(CONNECTION_IO_TIMEOUT, stream.read(&mut chunk))
            .await
            .map_err(|_| CoreError::Storage("HTTP request body read timed out".to_owned()))?
            .map_err(|e| CoreError::Storage(format!("read HTTP body: {e}")))?;
        if n == 0 {
            break;
        }
        if let Some(src) = chunk.get(..n) {
            buf.extend_from_slice(src);
        }
    }
    let body_bytes = buf
        .get(header_end..header_end.saturating_add(content_len).min(buf.len()))
        .unwrap_or_default();

    let bearer = headers.get("authorization").and_then(|v| {
        v.strip_prefix("Bearer ")
            .or_else(|| v.strip_prefix("bearer "))
    });
    let header_duo = headers.get("x-warptile-duo").map(String::as_str);

    let (path, query_str) = match raw_target.split_once('?') {
        Some((p, q)) => (p, q),
        None => (raw_target, ""),
    };
    let params = parse_query_params(query_str);

    let resp = dispatch_http(
        &service, method, path, &params, body_bytes, bearer, header_duo,
    );
    write_http_json(&mut stream, resp.status, &resp.body, resp.latency_us).await
}

fn dispatch_http(
    service: &BeaconService,
    method: &str,
    path: &str,
    params: &BTreeMap<String, String>,
    body: &[u8],
    bearer: Option<&str>,
    header_duo: Option<&str>,
) -> BeaconHttpResponse {
    match (method, path) {
        ("GET", "/healthz") => BeaconHttpResponse {
            status: 200,
            body: json!({ "status": "ok" }),
            latency_us: 0,
        },
        ("GET", "/api/info" | "/api" | "/") => service.handle_info(),
        ("GET", "/api/service-info") => service.handle_service_info(),
        ("GET", "/api/individuals") => {
            let duo = params.get("duoCode").map(String::as_str).or(header_duo);
            let gran = params
                .get("requestedGranularity")
                .and_then(|s| parse_granularity(s));
            service.handle_individuals(bearer, duo, gran)
        }
        ("POST", "/api/individuals") => {
            let parsed: Value = serde_json::from_slice(body).unwrap_or(Value::Null);
            let duo = parsed
                .pointer("/query/duoCode")
                .or_else(|| parsed.get("duoCode"))
                .and_then(Value::as_str)
                .or(header_duo);
            let gran = parsed
                .pointer("/query/requestedGranularity")
                .or_else(|| parsed.get("requestedGranularity"))
                .and_then(Value::as_str)
                .and_then(parse_granularity);
            service.handle_individuals(bearer, duo, gran)
        }
        ("GET", "/api/g_variants") => match parse_variant_query_params(params, header_duo) {
            Ok(q) => service.handle_g_variants(&q, bearer),
            Err(msg) => http_err(service.beacon_id(), 400, &msg),
        },
        ("POST", "/api/g_variants") => match parse_variant_query_body(body, header_duo) {
            Ok(q) => service.handle_g_variants(&q, bearer),
            Err(msg) => http_err(service.beacon_id(), 400, &msg),
        },
        _ => http_err(
            service.beacon_id(),
            404,
            &format!("unknown endpoint {method} {path}"),
        ),
    }
}

fn http_err(beacon_id: &str, status: u16, msg: &str) -> BeaconHttpResponse {
    BeaconHttpResponse {
        status,
        body: json!({
            "meta": {"beaconId": beacon_id, "apiVersion": "v2.0.0"},
            "error": {"errorCode": status, "errorMessage": msg}
        }),
        latency_us: 0,
    }
}

fn parse_variant_query_params(
    params: &BTreeMap<String, String>,
    header_duo: Option<&str>,
) -> Result<BeaconVariantQuery, String> {
    let reference_name = params
        .get("referenceName")
        .cloned()
        .ok_or_else(|| "missing referenceName parameter".to_owned())?;
    let start = params
        .get("start")
        .ok_or_else(|| "missing start parameter".to_owned())?
        .split(',')
        .next()
        .unwrap_or_default()
        .parse::<u32>()
        .map_err(|_| "invalid start coordinate".to_owned())?;
    let reference_bases = params
        .get("referenceBases")
        .cloned()
        .ok_or_else(|| "missing referenceBases parameter".to_owned())?;
    let alternate_bases = params
        .get("alternateBases")
        .cloned()
        .ok_or_else(|| "missing alternateBases parameter".to_owned())?;
    let assembly_id = params.get("assemblyId").cloned();
    let requested_granularity = params
        .get("requestedGranularity")
        .and_then(|s| parse_granularity(s));
    let duo_codes = params
        .get("duoCode")
        .cloned()
        .or_else(|| header_duo.map(str::to_owned));
    Ok(BeaconVariantQuery {
        reference_name,
        start,
        reference_bases,
        alternate_bases,
        assembly_id,
        requested_granularity,
        duo_codes,
    })
}

fn parse_variant_query_body(
    body: &[u8],
    header_duo: Option<&str>,
) -> Result<BeaconVariantQuery, String> {
    let root: Value =
        serde_json::from_slice(body).map_err(|e| format!("invalid JSON request body: {e}"))?;
    let rp = root.pointer("/query/requestParameters").unwrap_or(&root);
    let reference_name = rp
        .get("referenceName")
        .and_then(Value::as_str)
        .ok_or_else(|| "missing requestParameters.referenceName".to_owned())?
        .to_owned();
    let start = rp
        .get("start")
        .and_then(|v| {
            v.as_u64()
                .or_else(|| v.as_array().and_then(|a| a.first()).and_then(Value::as_u64))
        })
        .and_then(|n| u32::try_from(n).ok())
        .ok_or_else(|| "missing or invalid requestParameters.start".to_owned())?;
    let reference_bases = rp
        .get("referenceBases")
        .and_then(Value::as_str)
        .ok_or_else(|| "missing requestParameters.referenceBases".to_owned())?
        .to_owned();
    let alternate_bases = rp
        .get("alternateBases")
        .and_then(Value::as_str)
        .ok_or_else(|| "missing requestParameters.alternateBases".to_owned())?
        .to_owned();
    let assembly_id = rp
        .get("assemblyId")
        .and_then(Value::as_str)
        .map(str::to_owned);
    let requested_granularity = root
        .pointer("/query/requestedGranularity")
        .or_else(|| rp.get("requestedGranularity"))
        .and_then(Value::as_str)
        .and_then(parse_granularity);
    let duo_codes = root
        .pointer("/query/duoCode")
        .or_else(|| rp.get("duoCode"))
        .and_then(Value::as_str)
        .or(header_duo)
        .map(str::to_owned);
    Ok(BeaconVariantQuery {
        reference_name,
        start,
        reference_bases,
        alternate_bases,
        assembly_id,
        requested_granularity,
        duo_codes,
    })
}

fn parse_granularity(s: &str) -> Option<BeaconGranularity> {
    match s.trim().to_ascii_lowercase().as_str() {
        "boolean" => Some(BeaconGranularity::Boolean),
        "count" => Some(BeaconGranularity::Count),
        "aggregated" | "record" => Some(BeaconGranularity::Aggregated),
        _ => None,
    }
}

fn parse_query_params(query: &str) -> BTreeMap<String, String> {
    let mut out = BTreeMap::new();
    for pair in query.split('&').filter(|p| !p.is_empty()) {
        if let Some((k, v)) = pair.split_once('=') {
            out.insert(percent_decode(k), percent_decode(v));
        }
    }
    out
}

fn percent_decode(s: &str) -> String {
    let bytes = s.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0_usize;
    while i < bytes.len() {
        if bytes.get(i) == Some(&b'%')
            && let (Some(&h1), Some(&h2)) = (bytes.get(i + 1), bytes.get(i + 2))
            && let Ok(hex) = std::str::from_utf8(&[h1, h2])
            && let Ok(val) = u8::from_str_radix(hex, 16)
        {
            out.push(val);
            i += 3;
            continue;
        }
        if let Some(&b) = bytes.get(i) {
            out.push(if b == b'+' { b' ' } else { b });
        }
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack.windows(needle.len()).position(|w| w == needle)
}

async fn write_http_json(
    stream: &mut TcpStream,
    status: u16,
    body: &Value,
    latency_us: u64,
) -> Result<(), CoreError> {
    let payload = serde_json::to_vec(body)
        .map_err(|e| CoreError::Codec(format!("serialize Beacon JSON: {e}")))?;
    let reason = match status {
        200 => "OK",
        400 => "Bad Request",
        401 => "Unauthorized",
        403 => "Forbidden",
        404 => "Not Found",
        413 => "Payload Too Large",
        _ => "Internal Server Error",
    };
    let head = format!(
        "HTTP/1.1 {status} {reason}\r\n\
         Content-Type: application/json\r\n\
         Content-Length: {}\r\n\
         X-Warptile-Query-Us: {latency_us}\r\n\
         Connection: close\r\n\r\n",
        payload.len()
    );
    tokio::time::timeout(CONNECTION_IO_TIMEOUT, async {
        stream.write_all(head.as_bytes()).await?;
        stream.write_all(&payload).await?;
        stream.flush().await
    })
    .await
    .map_err(|_| CoreError::Storage("HTTP response write timed out".to_owned()))?
    .map_err(|e| CoreError::Storage(format!("write HTTP response: {e}")))
}
