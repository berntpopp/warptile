//! Stateless read-only GA4GH Beacon v2 HTTP JSON server (`warptile serve --beacon-v2`).
//!
//! Serves `/api/info`, `/api/service-info`, `/api/g_variants`, `/api/individuals`, and `/healthz`
//! directly over `tokio::net::TcpListener` with zero patient-level leakage, GA4GH VRS 2.0 allele
//! objects, DUO RBAC cohort masking, and `< 50 ms` Axis-3 `AN` queries.

use std::collections::BTreeMap;
use std::fs;
use std::sync::Arc;

use serde_json::{Value, json};
use tokio::io::{AsyncReadExt as _, AsyncWriteExt as _};
use tokio::net::{TcpListener, TcpStream};
use warptile_catalog::{
    BeaconConfig, BeaconGranularity, BeaconHttpResponse, BeaconService, BeaconVariantQuery,
};
use warptile_core::CoreError;
use warptile_core::duo::ConsentRegistry;

use crate::args_serve::{BeaconGranularityArg, ServeArgs};
use crate::store_open::open_store_for_query;

/// Hard cap on incoming HTTP request bytes (`64 KiB`) to prevent OOM `DoS`.
const MAX_HTTP_REQUEST_BYTES: usize = 64 * 1024;

/// Runs `warptile serve --beacon-v2`, binding `args.bind` and serving until Ctrl-C / shutdown.
///
/// # Errors
/// Returns [`CoreError`] if opening the store, loading the DUO registry, or binding the TCP socket fails.
pub async fn run_serve(args: &ServeArgs) -> Result<Value, CoreError> {
    if !args.beacon_v2 {
        return Err(CoreError::Codec(
            "warptile serve currently requires --beacon-v2".to_owned(),
        ));
    }
    let (engine, meta, _keyring) = open_store_for_query(&args.access).await?;
    let mut cfg = BeaconConfig::default_human(&args.assembly);
    cfg.beacon_id.clone_from(&args.beacon_id);
    cfg.name.clone_from(&args.name);
    cfg.min_count_threshold = args.min_count;
    cfg.max_granularity = match args.granularity {
        BeaconGranularityArg::Boolean => BeaconGranularity::Boolean,
        BeaconGranularityArg::Count => BeaconGranularity::Count,
        BeaconGranularityArg::Aggregated => BeaconGranularity::Aggregated,
    };
    // Overlay store contigs onto the Beacon contig registry.
    for (id, name) in meta.contigs.iter() {
        let acc =
            warptile_core::vrs::refget_accession(format!("{}:{name}", args.assembly).as_bytes());
        cfg.contigs.insert(name.to_owned(), (id, acc));
    }
    if let Some(ref duo_path) = args.duo_registry {
        let raw = fs::read(duo_path).map_err(|e| {
            CoreError::Storage(format!("read DUO registry {}: {e}", duo_path.display()))
        })?;
        let reg = if raw.starts_with(&warptile_core::duo::MAGIC_CONSENT_V1) {
            ConsentRegistry::decode_wire(&raw)?
        } else {
            serde_json::from_slice(&raw)
                .map_err(|e| CoreError::Codec(format!("parse DUO registry JSON: {e}")))?
        };
        cfg.consent_registry = Some(reg);
    }

    let service = Arc::new(BeaconService::new(Arc::new(engine), cfg, None));
    let listener = TcpListener::bind(&args.bind)
        .await
        .map_err(|e| CoreError::Storage(format!("bind {}: {e}", args.bind)))?;
    let local_addr = listener
        .local_addr()
        .map_err(|e| CoreError::Storage(format!("local_addr: {e}")))?;
    tracing::info!(addr = %local_addr, "warptile Beacon v2 server listening");

    serve_listener(listener, service).await?;
    Ok(json!({ "status": "stopped", "bind": local_addr.to_string() }))
}

/// Runs the HTTP accept loop over an already-bound [`TcpListener`] until the process terminates.
///
/// # Errors
/// Returns [`CoreError::Storage`] on fatal accept errors.
pub async fn serve_listener(
    listener: TcpListener,
    service: Arc<BeaconService>,
) -> Result<(), CoreError> {
    loop {
        let (stream, _) = listener
            .accept()
            .await
            .map_err(|e| CoreError::Storage(format!("accept connection: {e}")))?;
        let svc = Arc::clone(&service);
        tokio::spawn(async move {
            let _ = handle_connection(stream, svc).await;
        });
    }
}

/// Handles one HTTP/1.1 request on `stream` and writes a JSON response.
pub async fn handle_connection(
    mut stream: TcpStream,
    service: Arc<BeaconService>,
) -> Result<(), CoreError> {
    let mut buf = Vec::with_capacity(4096);
    let mut chunk = [0_u8; 4096];
    let header_end;
    loop {
        let n = stream
            .read(&mut chunk)
            .await
            .map_err(|e| CoreError::Storage(format!("read HTTP request: {e}")))?;
        if n == 0 {
            return Ok(());
        }
        if buf.len().saturating_add(n) > MAX_HTTP_REQUEST_BYTES {
            write_http_json(
                &mut stream,
                413,
                &json!({"error": {"errorCode": 413, "errorMessage": "request body too large"}}),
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
            &json!({"error": {"errorCode": 413, "errorMessage": "request body too large"}}),
            0,
        )
        .await?;
        return Ok(());
    }
    while buf.len() < header_end.saturating_add(content_len) {
        let n = stream
            .read(&mut chunk)
            .await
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
            Err(msg) => BeaconHttpResponse {
                status: 400,
                body: json!({"error": {"errorCode": 400, "errorMessage": msg}}),
                latency_us: 0,
            },
        },
        ("POST", "/api/g_variants") => match parse_variant_query_body(body, header_duo) {
            Ok(q) => service.handle_g_variants(&q, bearer),
            Err(msg) => BeaconHttpResponse {
                status: 400,
                body: json!({"error": {"errorCode": 400, "errorMessage": msg}}),
                latency_us: 0,
            },
        },
        _ => BeaconHttpResponse {
            status: 404,
            body: json!({"error": {"errorCode": 404, "errorMessage": format!("unknown endpoint {method} {path}")}}),
            latency_us: 0,
        },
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
    // Support both Beacon v2 nested `{ "query": { "requestParameters": { ... } } }` and flat JSON.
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
    stream
        .write_all(head.as_bytes())
        .await
        .map_err(|e| CoreError::Storage(format!("write HTTP header: {e}")))?;
    stream
        .write_all(&payload)
        .await
        .map_err(|e| CoreError::Storage(format!("write HTTP body: {e}")))?;
    stream
        .flush()
        .await
        .map_err(|e| CoreError::Storage(format!("flush HTTP response: {e}")))?;
    Ok(())
}
