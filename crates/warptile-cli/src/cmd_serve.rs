//! Stateless read-only GA4GH Beacon v2 HTTP JSON server (`warptile serve --beacon-v2`).
//!
//! Serves `/api/info`, `/api/service-info`, `/api/g_variants`, `/api/individuals`, and `/healthz`
//! directly over `tokio::net::TcpListener` with bounded concurrency (`Semaphore`), per-connection
//! I/O timeouts, fail-closed bearer-token DUO RBAC, k-anonymity, authentic GA4GH VRS 2.0 allele
//! objects, optional `--reference` FASTA support, optional `NVMe` [`DiskCacheConfig`] for remote
//! cloud stores, and `< 50 ms` Axis-3 `AN` queries.

use std::collections::BTreeMap;
use std::fs::File;
use std::io::{BufRead as _, BufReader};
use std::path::Path;
use std::sync::Arc;
use std::time::Duration;

use serde_json::{Value, json};
use tokio::io::AsyncReadExt as _;
use tokio::net::{TcpListener, TcpStream};
use tokio::sync::Semaphore;
use warptile_catalog::{
    BeaconConfig, BeaconGranularity, BeaconHttpResponse, BeaconService, BeaconVariantQuery,
    DiskCacheConfig, EngineConfig, StoreUri, StoreUriOptions, WarptileEngine,
};
use warptile_core::vrs::{grch38_refget_accession, is_grch38_assembly, refget_accession};
use warptile_core::{CoreError, ParIntervals, assembly_names};
use warptile_io::canonical_human_contig_id;

#[path = "cmd_serve_http.rs"]
mod http;
#[path = "cmd_serve_live.rs"]
mod live;

use self::http::{
    find_subslice, http_err, parse_granularity, parse_query_params, parse_variant_query_body,
    parse_variant_query_params, write_http_json,
};
use self::live::{LiveBeacon, load_consent};
use crate::args_serve::{BeaconGranularityArg, ServeArgs};
use crate::store_open::open_store_for_query;

/// Hard cap on incoming HTTP request bytes (`64 KiB`) to prevent OOM `DoS`.
const MAX_HTTP_REQUEST_BYTES: usize = 64 * 1024;
/// Maximum concurrent client sockets served simultaneously (protects file descriptors & RAM).
const MAX_CONCURRENT_CONNECTIONS: usize = 128;
/// Maximum wall-clock time allowed for reading a request or writing a response (blocks slowloris).
const CONNECTION_IO_TIMEOUT: Duration = Duration::from_secs(10);
/// Maximum wall-clock time for the request headers, so that idle connections do not block others for long.
const HEADER_TIMEOUT: Duration = Duration::from_secs(3);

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
    let (engine, store_contigs) = open_beacon_engine(args, &uri).await?;

    let assembly = resolve_beacon_assembly(engine.coord_system(), args.assembly.as_deref())?;
    let mut cfg = BeaconConfig::default_human(&assembly);
    cfg.beacon_id.clone_from(&args.beacon_id);
    cfg.name.clone_from(&args.name);
    cfg.min_count_threshold = args.min_count;
    cfg.max_granularity = match args.granularity {
        BeaconGranularityArg::Boolean => BeaconGranularity::Boolean,
        BeaconGranularityArg::Count => BeaconGranularity::Count,
        BeaconGranularityArg::Aggregated => BeaconGranularity::Aggregated,
    };

    add_contigs(&mut cfg, store_contigs);
    if let Some(ref fasta_path) = args.reference {
        load_reference_fasta_into_config(fasta_path, &mut cfg)?;
        let state_root = args.access.local_state_root()?;
        crate::cmd_ingest::verify_reference_seqcol_file(&state_root, fasta_path)?;
    }
    // Fails here if a file is broken. Later such a file stops the answers, see `LiveBeacon`.
    load_consent(args, &mut cfg)?;
    let beacon = Arc::new(LiveBeacon::new(args.clone(), uri, Arc::new(engine), cfg));
    let listener = TcpListener::bind(&args.bind)
        .await
        .map_err(|e| CoreError::Storage(format!("bind {}: {e}", args.bind)))?;
    let local_addr = listener
        .local_addr()
        .map_err(|e| CoreError::Storage(format!("local_addr: {e}")))?;
    tracing::info!(addr = %local_addr, assembly = %assembly, "warptile Beacon v2 server listening");

    if !local_addr.ip().is_loopback() && args.duo_tokens.is_none() {
        tracing::warn!(
            addr = %local_addr,
            "other machines can query this Beacon without a token; use --duo-tokens or bind 127.0.0.1"
        );
    }

    serve_listener(listener, beacon).await?;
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

/// Loads reference FASTA sequences to compute authentic Refget `SQ.*` digests and enable exact
/// VRS 2.0 indel repeat justification.
///
/// For `GRCh38` Beacons, refuses any primary contig whose FASTA sequence length disagrees with
/// the official `GRCh38` primary assembly length (preventing `hg19`/`GRCh37` FASTA mismatch).
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on FASTA I/O, assembly-length mismatch,
/// or zero matching contigs.
pub fn load_reference_fasta_into_config(
    fasta_path: &Path,
    cfg: &mut BeaconConfig,
) -> Result<(), CoreError> {
    let file = File::open(fasta_path)
        .map_err(|e| CoreError::Storage(format!("open FASTA {}: {e}", fasta_path.display())))?;
    let reader = BufReader::new(file);
    let is_grch38 = is_grch38_assembly(&cfg.assembly_id);
    let grch38 = ParIntervals::grch38();
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let mut matched_contigs = 0_usize;
    let flush = |name: &str, seq: &[u8], cfg: &mut BeaconConfig| -> Result<bool, CoreError> {
        if seq.is_empty() {
            return Ok(false);
        }
        if is_grch38
            && let Some(contig) = canonical_human_contig_id(name)
            && let Some(expected_len) = grch38.contig_length(contig)
            && u32::try_from(seq.len()) != Ok(expected_len)
        {
            return Err(CoreError::Codec(format!(
                "reference FASTA contig {name:?} has length {} bp, expected official GRCh38 length {expected_len} bp (possible GRCh37/hg19 assembly mismatch)",
                seq.len()
            )));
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
            return Ok(true);
        }
        Ok(false)
    };
    for line_res in reader.lines() {
        let line = line_res.map_err(|e| CoreError::Storage(format!("read FASTA line: {e}")))?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }
        if let Some(header) = trimmed.strip_prefix('>') {
            if let Some(prev) = current_name.take() {
                if flush(&prev, &current_seq, cfg)? {
                    matched_contigs += 1;
                }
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
    if let Some(prev) = current_name
        && flush(&prev, &current_seq, cfg)?
    {
        matched_contigs += 1;
    }
    if matched_contigs == 0 {
        return Err(CoreError::Codec(format!(
            "reference FASTA {} matched 0 contigs in Beacon configuration",
            fasta_path.display()
        )));
    }
    Ok(())
}

/// Returns `true` when `vt` names a structural-variant `variantType` (e.g. `DEL`, `DUP`, `INV`,
/// `CNV`, `BND`, `INS`, `SV`), leaving linear types like `SNP`/`SNV` to normal lookup.
fn is_structural_variant_type(vt: &str) -> bool {
    let u = vt.trim().to_ascii_uppercase();
    let u = u
        .strip_prefix('<')
        .and_then(|s| s.strip_suffix('>'))
        .unwrap_or(&u);
    matches!(u, "DEL" | "DUP" | "INV" | "CNV" | "BND" | "INS" | "SV")
        || u.starts_with("CN")
        || u.starts_with("DEL:")
        || u.starts_with("DUP:")
        || u.starts_with("INS:")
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
    beacon: Arc<LiveBeacon>,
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
        let beacon = Arc::clone(&beacon);
        tokio::spawn(async move {
            let _permit = permit;
            if let Err(e) = handle_connection(stream, beacon).await {
                tracing::debug!(error = %e, "Beacon connection closed with error");
            }
        });
    }
}

/// Handles one HTTP/1.1 request on `stream` with strict I/O timeouts and writes a JSON response.
///
/// # Errors
/// Returns [`CoreError::Storage`] on timeout or socket I/O error.
#[expect(
    clippy::too_many_lines,
    reason = "HTTP/1.1 connection framing with single per-connection I/O deadline"
)]
pub async fn handle_connection(
    mut stream: TcpStream,
    beacon: Arc<LiveBeacon>,
) -> Result<(), CoreError> {
    let start = tokio::time::Instant::now();
    let deadline = start + CONNECTION_IO_TIMEOUT;
    let mut buf = Vec::with_capacity(4096);
    let mut chunk = [0_u8; 4096];
    let header_end;
    loop {
        let n = tokio::time::timeout_at(start + HEADER_TIMEOUT, stream.read(&mut chunk))
            .await
            .map_err(|_| CoreError::Storage("HTTP request header read timed out".to_owned()))?
            .map_err(|e| CoreError::Storage(format!("read HTTP request: {e}")))?;
        if n == 0 {
            return Ok(());
        }
        if buf.len().saturating_add(n) > MAX_HTTP_REQUEST_BYTES {
            write_http_json(
                &mut stream,
                deadline,
                413,
                &json!({
                    "meta": {"beaconId": beacon.service().beacon_id(), "apiVersion": "v2.0.0"},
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
            deadline,
            413,
            &json!({
                "meta": {"beaconId": beacon.service().beacon_id(), "apiVersion": "v2.0.0"},
                "error": {"errorCode": 413, "errorMessage": "request body too large"}
            }),
            0,
        )
        .await?;
        return Ok(());
    }
    while buf.len() < header_end.saturating_add(content_len) {
        let n = tokio::time::timeout_at(deadline, stream.read(&mut chunk))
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
        &beacon, method, path, &params, body_bytes, bearer, header_duo,
    )
    .await;
    write_http_json(
        &mut stream,
        deadline,
        resp.status,
        &resp.body,
        resp.latency_us,
    )
    .await
}

/// Adds the `contigs` of a store, except those that `cfg` has with the same number.
fn add_contigs(cfg: &mut BeaconConfig, contigs: Vec<(warptile_core::ContigId, String)>) {
    let is_grch38 = is_grch38_assembly(&cfg.assembly_id);
    for (id, name) in contigs {
        if cfg.contigs.get(&name).is_some_and(|known| known.0 == id) {
            continue;
        }
        let acc = is_grch38
            .then(|| grch38_refget_accession(&name).map(str::to_owned))
            .flatten();
        cfg.contigs.insert(name, (id, acc));
    }
}

/// Opens the Beacon v2 engine using V9 `lazy_directory: true` (0 L1 shard GETs on startup, `< 10 ms`
/// cold open at 1M+ samples, `#29`) through full reader + shared-file + pending-erasure guards
/// (`B2`), falling back to standard read-only query open for legacy stores or active WALs.
async fn open_beacon_engine(
    args: &ServeArgs,
    uri: &StoreUri,
) -> Result<(WarptileEngine, Vec<(warptile_core::ContigId, String)>), CoreError> {
    if uri.is_remote() && args.disk_cache_dir.is_some() {
        let cache_dir = args
            .disk_cache_dir
            .clone()
            .ok_or_else(|| CoreError::Codec("missing disk_cache_dir".to_owned()))?;
        let shared = crate::shared_read::before_reading(&args.access).await?;
        let reader = crate::cleanup::announce_reader(&args.access)?;
        let state_root = args.access.local_state_root()?;
        let meta = crate::store_meta::StoreMeta::load_minimal(&state_root)?;
        let opts = StoreUriOptions {
            disk_cache: Some(DiskCacheConfig::new(cache_dir, args.disk_cache_max_bytes)),
            ..StoreUriOptions::default()
        };
        let (store, kv) = uri.build_existing_with_options(&opts)?;
        let cfg = EngineConfig {
            contig_kinds: meta.contigs.ploidy_kind_map(),
            lazy_directory: true,
            ..EngineConfig::default()
        };
        let mut eng = WarptileEngine::open_existing_with(store, kv, cfg).await?;
        eng.hold(Box::new(reader));
        crate::erasure::ensure_none_pending(&state_root, &eng)?;
        if !shared.covers(&eng).await? {
            return Err(CoreError::Storage(
                "remote store changed while initializing disk-cached Beacon; retry startup"
                    .to_owned(),
            ));
        }
        let contigs = beacon_contigs(&eng, &meta).await?;
        return Ok((eng, contigs));
    }
    if let Some((eng, meta, _keyring)) =
        crate::cmd_migrate_export::open_v9_lazy_root_guarded(&args.access).await?
    {
        let contigs = beacon_contigs(&eng, &meta).await?;
        return Ok((eng, contigs));
    }
    let (eng, meta, _keyring) = open_store_for_query(&args.access).await?;
    let contigs = beacon_contigs(&eng, &meta).await?;
    Ok((eng, contigs))
}

async fn beacon_contigs(
    eng: &WarptileEngine,
    meta: &crate::store_meta::StoreMeta,
) -> Result<Vec<(warptile_core::ContigId, String)>, CoreError> {
    if let Some(reg) = eng.catalog_contigs_opt().await?
        && !reg.entries.is_empty()
    {
        return Ok(reg
            .entries
            .into_iter()
            .map(|(id, e)| (id, e.name))
            .collect());
    }
    Ok(meta
        .contigs
        .iter()
        .map(|(id, n)| (id, n.to_owned()))
        .collect())
}

/// Answers `query`, also on a contig that was added to the store since the start.
async fn query_variant(
    beacon: &LiveBeacon,
    service: &BeaconService,
    query: &BeaconVariantQuery,
    bearer: Option<&str>,
) -> BeaconHttpResponse {
    let answer = service.handle_g_variants_async(query, bearer).await;
    // The service checks the token first, so nobody without one gets further.
    if answer.status != 400 || service.config().contigs.contains_key(&query.reference_name) {
        return answer;
    }
    match Box::pin(beacon.with_contig(&query.reference_name)).await {
        Ok(service) => service.handle_g_variants_async(query, bearer).await,
        Err(e) => {
            tracing::error!(error = %e, "Beacon could not read the contigs of the store again");
            http_err(service.beacon_id(), 500, "internal query error")
        }
    }
}

async fn dispatch_http(
    beacon: &LiveBeacon,
    method: &str,
    path: &str,
    params: &BTreeMap<String, String>,
    body: &[u8],
    bearer: Option<&str>,
    header_duo: Option<&str>,
) -> BeaconHttpResponse {
    // `/healthz` and the description of the service do not depend on the consent files.
    let service = if matches!(path, "/api/individuals" | "/api/g_variants") {
        beacon.with_consent()
    } else {
        Some(beacon.service())
    };
    let Some(service) = service else {
        return http_err(
            beacon.service().beacon_id(),
            503,
            "the consent files of this Beacon cannot be read",
        );
    };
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
            let gran = params.get("requestedGranularity").map(String::as_str);
            match parse_granularity(gran) {
                Ok(gran) => service.handle_individuals_async(bearer, duo, gran).await,
                Err(msg) => http_err(service.beacon_id(), 400, &msg),
            }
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
                .and_then(Value::as_str);
            match parse_granularity(gran) {
                Ok(gran) => service.handle_individuals_async(bearer, duo, gran).await,
                Err(msg) => http_err(service.beacon_id(), 400, &msg),
            }
        }
        ("GET", "/api/g_variants") => {
            if let Some(vt) = params
                .get("variantType")
                .filter(|s| is_structural_variant_type(s))
            {
                return http_err(
                    service.beacon_id(),
                    400,
                    &format!(
                        "structural-variant variantType={vt:?} query is not supported by linear \
                         Beacon v2 allele lookup; refusing to return a false-negative exists:false"
                    ),
                );
            }
            match parse_variant_query_params(params, header_duo) {
                Ok(q) => query_variant(beacon, &service, &q, bearer).await,
                Err(msg) => http_err(service.beacon_id(), 400, &msg),
            }
        }
        ("POST", "/api/g_variants") => {
            if let Ok(root) = serde_json::from_slice::<Value>(body) {
                let rp = root.pointer("/query/requestParameters").unwrap_or(&root);
                if let Some(vt) = rp
                    .get("variantType")
                    .and_then(Value::as_str)
                    .filter(|s| is_structural_variant_type(s))
                {
                    return http_err(
                        service.beacon_id(),
                        400,
                        &format!(
                            "structural-variant variantType={vt:?} query is not supported by \
                             linear Beacon v2 allele lookup; refusing to return a false-negative \
                             exists:false"
                        ),
                    );
                }
            }
            match parse_variant_query_body(body, header_duo) {
                Ok(q) => query_variant(beacon, &service, &q, bearer).await,
                Err(msg) => http_err(service.beacon_id(), 400, &msg),
            }
        }
        _ => http_err(
            service.beacon_id(),
            404,
            &format!("unknown endpoint {method} {path}"),
        ),
    }
}
