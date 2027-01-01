//! HTTP query/JSON parsing and response serialization helpers for `warptile serve --beacon-v2`.

use std::collections::BTreeMap;

use serde_json::{Value, json};
use tokio::io::AsyncWriteExt as _;
use tokio::net::TcpStream;
use warptile_catalog::{BeaconGranularity, BeaconHttpResponse, BeaconVariantQuery};
use warptile_core::CoreError;

pub(super) fn http_err(beacon_id: &str, status: u16, msg: &str) -> BeaconHttpResponse {
    BeaconHttpResponse {
        status,
        body: json!({
            "meta": {"beaconId": beacon_id, "apiVersion": "v2.0.0"},
            "error": {"errorCode": status, "errorMessage": msg}
        }),
        latency_us: 0,
    }
}

pub(super) fn parse_variant_query_params(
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
    let requested_granularity =
        parse_granularity(params.get("requestedGranularity").map(String::as_str))?;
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

pub(super) fn parse_variant_query_body(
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
    let requested_granularity = parse_granularity(
        root.pointer("/query/requestedGranularity")
            .or_else(|| rp.get("requestedGranularity"))
            .and_then(Value::as_str),
    )?;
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

pub(super) fn parse_granularity(
    requested: Option<&str>,
) -> Result<Option<BeaconGranularity>, String> {
    let Some(s) = requested else {
        return Ok(None);
    };
    match s.trim().to_ascii_lowercase().as_str() {
        "boolean" => Ok(Some(BeaconGranularity::Boolean)),
        "count" => Ok(Some(BeaconGranularity::Count)),
        "aggregated" | "record" => Ok(Some(BeaconGranularity::Aggregated)),
        _ => Err(format!(
            "unknown requestedGranularity {s:?}; use boolean, count or aggregated"
        )),
    }
}

pub(super) fn parse_query_params(query: &str) -> BTreeMap<String, String> {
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

pub(super) fn find_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    haystack.windows(needle.len()).position(|w| w == needle)
}

pub(super) async fn write_http_json(
    stream: &mut TcpStream,
    deadline: tokio::time::Instant,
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
        503 => "Service Unavailable",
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
    tokio::time::timeout_at(deadline, async {
        stream.write_all(head.as_bytes()).await?;
        stream.write_all(&payload).await?;
        stream.flush().await
    })
    .await
    .map_err(|_| CoreError::Storage("HTTP response write timed out".to_owned()))?
    .map_err(|e| CoreError::Storage(format!("write HTTP response: {e}")))
}
