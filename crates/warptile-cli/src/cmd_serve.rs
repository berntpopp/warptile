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
use tokio::io::AsyncReadExt as _;
use tokio::net::{TcpListener, TcpStream};
use tokio::sync::Semaphore;
use warptile_catalog::{
    BeaconConfig, BeaconGranularity, BeaconHttpResponse, BeaconService, DiskCacheConfig,
    EngineConfig, StoreUri, StoreUriOptions, WarptileEngine,
};
use warptile_core::duo::{AccessRequest, ConsentRegistry};
use warptile_core::vrs::{grch38_refget_accession, is_grch38_assembly, refget_accession};
use warptile_core::{CoreError, assembly_names};

#[path = "cmd_serve_http.rs"]
mod http;

use self::http::{
    find_subslice, http_err, parse_granularity, parse_query_params, parse_variant_query_body,
    parse_variant_query_params, write_http_json,
};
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
    let (engine, store_contigs) = open_beacon_engine(args, &uri).await?;

    let assembly = resolve_beacon_assembly(engine.coord_system(), args.assembly.as_deref())?;
    let is_grch38 = is_grch38_assembly(&assembly);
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
        verify_reference_seqcol_against_store(fasta_path, &engine).await?;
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

/// Official `GRCh38` primary assembly contig lengths (`NC_000001.11`..`NC_012920.1`).
/// Used to reject mismatched `GRCh37`/`hg19`/`CHM13` `--reference` FASTAs on `GRCh38` stores.
fn grch38_primary_contig_len(name: &str) -> Option<usize> {
    let bare = name
        .strip_prefix("chr")
        .or_else(|| name.strip_prefix("CHR"))
        .unwrap_or(name);
    match bare {
        "1" => Some(248_956_422),
        "2" => Some(242_193_529),
        "3" => Some(198_295_559),
        "4" => Some(190_214_555),
        "5" => Some(181_538_259),
        "6" => Some(170_805_979),
        "7" => Some(159_345_973),
        "8" => Some(145_138_636),
        "9" => Some(138_394_717),
        "10" => Some(133_797_422),
        "11" => Some(135_086_622),
        "12" => Some(133_275_309),
        "13" => Some(114_364_328),
        "14" => Some(107_043_718),
        "15" => Some(101_991_189),
        "16" => Some(90_338_345),
        "17" => Some(83_257_441),
        "18" => Some(80_373_285),
        "19" => Some(58_617_616),
        "20" => Some(64_444_167),
        "21" => Some(46_709_983),
        "22" => Some(50_818_468),
        "X" | "x" => Some(156_040_895),
        "Y" | "y" => Some(57_227_415),
        "M" | "m" | "MT" | "mt" => Some(16_569),
        _ => None,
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
    let mut current_name: Option<String> = None;
    let mut current_seq: Vec<u8> = Vec::new();
    let mut matched_contigs = 0_usize;
    let flush = |name: &str, seq: &[u8], cfg: &mut BeaconConfig| -> Result<bool, CoreError> {
        if seq.is_empty() {
            return Ok(false);
        }
        if is_grch38
            && let Some(expected_len) = grch38_primary_contig_len(name)
            && seq.len() != expected_len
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

/// Verifies `--reference` FASTA `seqcol` shared contigs against any stored catalog `SQ.*` digests,
/// emitting `tracing::warn!` on NCBI `chrY` PAR-masking differences without mutating `AlleleUid`.
async fn verify_reference_seqcol_against_store(
    fasta_path: &Path,
    engine: &WarptileEngine,
) -> Result<(), CoreError> {
    let Some(mut reg) = engine.catalog_contigs_opt().await? else {
        return Ok(());
    };
    if reg.contig_digests.is_empty() {
        return Ok(());
    }
    let file = File::open(fasta_path)
        .map_err(|e| CoreError::Storage(format!("open FASTA {}: {e}", fasta_path.display())))?;
    let incoming = warptile_core::seqcol::SeqColMetadata::from_fasta_reader(BufReader::new(file))?;
    let cmp = reg.apply_seqcol(&incoming);
    for w in &cmp.par_masking_warnings {
        tracing::warn!("{w}");
    }
    if cmp.has_hard_mismatch() {
        return Err(CoreError::Codec(format!(
            "reference FASTA {} disagrees with store seqcol on {} length and {} sequence contigs",
            fasta_path.display(),
            cmp.length_mismatches.len(),
            cmp.sequence_mismatches.len()
        )));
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
#[expect(
    clippy::too_many_lines,
    reason = "HTTP/1.1 connection framing with single per-connection I/O deadline"
)]
pub async fn handle_connection(
    mut stream: TcpStream,
    service: Arc<BeaconService>,
) -> Result<(), CoreError> {
    let deadline = tokio::time::Instant::now() + CONNECTION_IO_TIMEOUT;
    let mut buf = Vec::with_capacity(4096);
    let mut chunk = [0_u8; 4096];
    let header_end;
    loop {
        let n = tokio::time::timeout_at(deadline, stream.read(&mut chunk))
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
            deadline,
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
        &service, method, path, &params, body_bytes, bearer, header_duo,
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

async fn dispatch_http(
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
            service.handle_individuals_async(bearer, duo, gran).await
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
            service.handle_individuals_async(bearer, duo, gran).await
        }
        ("GET", "/api/g_variants") => {
            if let Some(vt) = params.get("variantType").filter(|s| !s.trim().is_empty()) {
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
                Ok(q) => service.handle_g_variants_async(&q, bearer).await,
                Err(msg) => http_err(service.beacon_id(), 400, &msg),
            }
        }
        ("POST", "/api/g_variants") => {
            if let Ok(root) = serde_json::from_slice::<Value>(body) {
                let rp = root.pointer("/query/requestParameters").unwrap_or(&root);
                if let Some(vt) = rp
                    .get("variantType")
                    .and_then(Value::as_str)
                    .filter(|s| !s.trim().is_empty())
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
                Ok(q) => service.handle_g_variants_async(&q, bearer).await,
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
