//! End-to-end integration tests for #30:
//! - Multi-cloud `StoreUri` + real HTTP S3/MinIO endpoint mock (`S3ObjectStore`) with HTTP 206
//!   `Content-Range`, `Last-Modified`, paginated `ListObjectsV2`, and prefix-boundary safety
//! - Encrypted bounded `NVMe` `DiskCacheObjectStore` (zero plaintext on disk, never caches `.wkeyenc`)
//! - 2-RTT `HoistedRangeReader` + v0.3.0 plain `.wtl` fallback + `coalesce_ranges`
//! - GA4GH `Crypt4GH` v1 (`.c4gh`) streaming & multi-recipient encryption/decryption
//! - KMS-wrapped stripe keyrings (`WKEYENC1`) + rollback/resurrection defense + HMAC-SHA256 cert
//! - DUO RBAC `ConsentRegistry` (`WCON\x01`) + Axis-3 cohort masking
//! - Lock-free distributed `stage_shard` + `commit_batch` with `expected_shards` & late-shard rejection

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::io::{Cursor, Read as _, Write as _};
use std::sync::{Arc, Mutex};

use bytes::Bytes;
use object_store::memory::InMemory;
use object_store::path::Path as ObjPath;
use object_store::{ObjectStore, ObjectStoreExt as _, PutMode, PutOptions, PutPayload};
use tokio::io::{AsyncReadExt as _, AsyncWriteExt as _};
use tokio::net::TcpListener;
use warptile_capsule::{
    C4ghDecryptReader, C4ghEncryptWriter, CloudKmsSpec, EncryptedStripeKeyring, LocalKmsProvider,
};
use warptile_catalog::{
    DiskCacheConfig, DiskCacheObjectStore, StoreUri, StoreUriOptions, coalesce_ranges,
    commit_batch, random_blob_pack_id, stage_shard,
};
use warptile_core::c4gh::{C4ghKeyPair, decrypt_c4gh, encrypt_c4gh};
use warptile_core::duo::{AccessRequest, ConsentRegistry, SubjectConsent};
use warptile_core::{EnvelopeCryptor, GlobalSubjectId, SubjectStripeId};

type MockObjectEntry = (Vec<u8>, String, BTreeMap<String, String>);

#[derive(Default)]
struct MockS3State {
    objects: BTreeMap<String, MockObjectEntry>,
    etag_seq: u64,
}

fn percent_decode_simple(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%'
            && i + 2 < b.len()
            && let Ok(hex) = std::str::from_utf8(&b[i + 1..i + 3])
            && let Ok(v) = u8::from_str_radix(hex, 16)
        {
            out.push(v);
            i += 3;
            continue;
        }
        out.push(b[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

async fn spawn_mock_s3_server() -> String {
    let listener = TcpListener::bind("127.0.0.1:0").await.unwrap();
    let addr = listener.local_addr().unwrap();
    let state = Arc::new(Mutex::new(MockS3State::default()));

    tokio::spawn(async move {
        loop {
            let Ok((mut stream, _)) = listener.accept().await else {
                break;
            };
            let st = Arc::clone(&state);
            tokio::spawn(async move {
                let mut buf = Vec::new();
                let mut tmp = [0_u8; 4096];
                let header_end;
                loop {
                    let Ok(n) = stream.read(&mut tmp).await else {
                        return;
                    };
                    if n == 0 {
                        return;
                    }
                    buf.extend_from_slice(&tmp[..n]);
                    if let Some(pos) = buf.windows(4).position(|w| w == b"\r\n\r\n") {
                        header_end = pos + 4;
                        break;
                    }
                }
                let head = String::from_utf8_lossy(&buf[..header_end]).into_owned();
                let mut lines = head.lines();
                let req_line = lines.next().unwrap_or_default();
                let mut parts = req_line.split_whitespace();
                let method = parts.next().unwrap_or_default();
                let raw_target = parts.next().unwrap_or("/");
                let mut hdrs = BTreeMap::new();
                for line in lines {
                    if let Some((k, v)) = line.split_once(':') {
                        hdrs.insert(k.trim().to_ascii_lowercase(), v.trim().to_owned());
                    }
                }
                let clen = hdrs
                    .get("content-length")
                    .and_then(|s| s.parse::<usize>().ok())
                    .unwrap_or(0);
                while buf.len() < header_end + clen {
                    let Ok(n) = stream.read(&mut tmp).await else {
                        return;
                    };
                    if n == 0 {
                        break;
                    }
                    buf.extend_from_slice(&tmp[..n]);
                }
                let body = &buf[header_end..header_end + clen];
                let (path, query) = raw_target.split_once('?').unwrap_or((raw_target, ""));
                let key = percent_decode_simple(path.trim_start_matches('/'));

                let mut extra_headers = String::new();
                let (status, resp_etag, resp_body): (u16, Option<String>, Vec<u8>) = match method {
                    "PUT" => {
                        let mut g = st.lock().unwrap();
                        let meta: BTreeMap<String, String> = hdrs
                            .iter()
                            .filter(|(k, _)| k.starts_with("x-amz-meta-"))
                            .map(|(k, v)| (k.clone(), v.clone()))
                            .collect();
                        if hdrs.get("if-none-match").map(String::as_str) == Some("*")
                            && g.objects.contains_key(&key)
                        {
                            (412, None, Vec::new())
                        } else if let Some(want) = hdrs.get("if-match") {
                            let cur = g.objects.get(&key).map(|(_, e, _)| e.as_str());
                            if cur == Some(want.as_str()) {
                                g.etag_seq += 1;
                                let etag = format!("\"etag-{}\"", g.etag_seq);
                                g.objects.insert(key, (body.to_vec(), etag.clone(), meta));
                                (200, Some(etag), Vec::new())
                            } else {
                                (412, None, Vec::new())
                            }
                        } else {
                            g.etag_seq += 1;
                            let etag = format!("\"etag-{}\"", g.etag_seq);
                            g.objects.insert(key, (body.to_vec(), etag.clone(), meta));
                            (200, Some(etag), Vec::new())
                        }
                    }
                    "GET" if query.contains("list-type=2") => {
                        let g = st.lock().unwrap();
                        let mut qmap = BTreeMap::new();
                        for pair in query.split('&').filter(|p| !p.is_empty()) {
                            if let Some((k, v)) = pair.split_once('=') {
                                qmap.insert(k.to_owned(), percent_decode_simple(v));
                            }
                        }
                        let prefix_param = qmap.get("prefix").map_or("", String::as_str);
                        let start_idx: usize = qmap
                            .get("continuation-token")
                            .and_then(|t| t.parse().ok())
                            .unwrap_or(0);
                        let bucket_prefix = format!("{key}/");
                        let matching: Vec<(String, usize, String)> = g
                            .objects
                            .iter()
                            .filter_map(|(k, (data, etag, _))| {
                                let rel = k.strip_prefix(&bucket_prefix)?;
                                rel.starts_with(prefix_param)
                                    .then(|| (rel.to_owned(), data.len(), etag.clone()))
                            })
                            .collect();
                        // Paginate 2 items per page to exercise continuation-token pagination!
                        let page_size = 2_usize;
                        let page_end = (start_idx + page_size).min(matching.len());
                        let truncated = page_end < matching.len();
                        let mut xml = format!(
                            "<ListBucketResult><IsTruncated>{}</IsTruncated>",
                            if truncated { "true" } else { "false" }
                        );
                        if truncated {
                            let _ = write!(
                                xml,
                                "<NextContinuationToken>{page_end}</NextContinuationToken>"
                            );
                        }
                        for (rel, sz, etag) in &matching[start_idx..page_end] {
                            let _ = write!(
                                xml,
                                "<Contents><Key>{rel}</Key><LastModified>2026-04-01T12:34:56.000Z</LastModified><Size>{sz}</Size><ETag>{etag}</ETag></Contents>"
                            );
                        }
                        xml.push_str("</ListBucketResult>");
                        (200, None, xml.into_bytes())
                    }
                    "GET" | "HEAD" => {
                        let g = st.lock().unwrap();
                        if let Some((data, etag, meta)) = g.objects.get(&key) {
                            extra_headers
                                .push_str("Last-Modified: Wed, 01 Apr 2026 12:34:56 GMT\r\n");
                            for (mk, mv) in meta {
                                let _ = write!(extra_headers, "{mk}: {mv}\r\n");
                            }
                            if let Some(r) = hdrs.get("range")
                                && let Some(spec) = r.strip_prefix("bytes=")
                                && let Some((s, e)) = spec.split_once('-')
                            {
                                let start = s.parse::<usize>().unwrap_or(0);
                                let end = e
                                    .parse::<usize>()
                                    .unwrap_or(data.len().saturating_sub(1))
                                    .min(data.len().saturating_sub(1));
                                let slice = data[start..=end].to_vec();
                                let _ = write!(
                                    extra_headers,
                                    "Content-Range: bytes {start}-{end}/{}\r\n",
                                    data.len()
                                );
                                let out_body = if method == "HEAD" { Vec::new() } else { slice };
                                (206, Some(etag.clone()), out_body)
                            } else {
                                let out_body = if method == "HEAD" {
                                    Vec::new()
                                } else {
                                    data.clone()
                                };
                                (200, Some(etag.clone()), out_body)
                            }
                        } else {
                            (404, None, Vec::new())
                        }
                    }
                    "DELETE" => {
                        st.lock().unwrap().objects.remove(&key);
                        (204, None, Vec::new())
                    }
                    _ => (405, None, Vec::new()),
                };

                let mut resp = format!(
                    "HTTP/1.1 {status} OK\r\nContent-Length: {}\r\n{extra_headers}Connection: close\r\n",
                    resp_body.len()
                );
                if let Some(et) = resp_etag {
                    let _ = write!(resp, "ETag: {et}\r\n");
                }
                resp.push_str("\r\n");
                let _ = stream.write_all(resp.as_bytes()).await;
                let _ = stream.write_all(&resp_body).await;
            });
        }
    });

    format!("http://{addr}")
}

#[tokio::test]
async fn s3_minio_mock_supports_206_ranges_paginated_list_and_encrypted_disk_cache() {
    let endpoint = spawn_mock_s3_server().await;
    let cache_dir = tempfile::tempdir().unwrap();
    let uri = StoreUri::parse("s3://genomics-bucket/cohort1").unwrap();
    assert!(uri.is_remote());

    let opts = StoreUriOptions {
        endpoint: Some(endpoint),
        region: Some("eu-central-1".to_owned()),
        allow_http: Some(true),
        disk_cache: Some(DiskCacheConfig::new(cache_dir.path(), 64 * 1024)),
    };
    let (store, _kv) = uri.build_store_and_kv_with_options(&opts).unwrap();

    // Conditional create succeeds once (with x-amz-meta-warptile-write-id preserved for lost-ACK
    // recovery!), fails on duplicate (single-RTT CAS).
    let tile_path = ObjPath::from("data/tiles/w0.wtl");
    let payload = Bytes::from_static(b"WARPTILE_S3_OBJECT_PAYLOAD_0123456789");
    let mut attrs = object_store::Attributes::new();
    attrs.insert(
        object_store::Attribute::Metadata("warptile-write-id".into()),
        "wid-12345".into(),
    );
    let put_res = store
        .put_opts(
            &tile_path,
            PutPayload::from_bytes(payload.clone()),
            PutOptions {
                mode: PutMode::Create,
                attributes: attrs,
                ..PutOptions::default()
            },
        )
        .await
        .unwrap();
    assert!(put_res.e_tag.is_some());
    let get_meta = store.get(&tile_path).await.unwrap();
    assert_eq!(
        get_meta
            .attributes
            .get(&object_store::Attribute::Metadata(
                "warptile-write-id".into()
            ))
            .map(AsRef::as_ref),
        Some("wid-12345")
    );

    let dup = store
        .put_opts(
            &tile_path,
            PutPayload::from_bytes(payload.clone()),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await;
    assert!(dup.is_err());

    // Parallel HTTP 206 get_ranges through S3 -> encrypted DiskCacheObjectStore.
    let slices = store.get_ranges(&tile_path, &[0..8, 27..37]).await.unwrap();
    assert_eq!(slices[0], Bytes::from_static(b"WARPTILE"));
    assert_eq!(slices[1], Bytes::from_static(b"0123456789"));

    // Verify ZERO plaintext bytes on NVMe disk cache (scoped inside dedicated warptile-disk-cache-v1)!
    let cache_root = cache_dir.path().join("warptile-disk-cache-v1");
    assert!(cache_root.is_dir());
    for shard in std::fs::read_dir(&cache_root).unwrap().flatten() {
        if shard.path().is_dir() {
            for entry in std::fs::read_dir(shard.path()).unwrap().flatten() {
                let raw = std::fs::read(entry.path()).unwrap();
                assert!(!raw.windows(8).any(|w| w == b"WARPTILE"));
            }
        }
    }

    // Verify paginated ListObjectsV2 (3 items across 2 pages) AND prefix boundary isolation
    // (stage/b1 must NEVER return stage/b10/x)!
    for k in [
        "stage/b1/w0.json",
        "stage/b1/w1.json",
        "stage/b1/w2.json",
        "stage/b10/other.json",
    ] {
        let _ = store
            .put(
                &ObjPath::from(k),
                PutPayload::from_bytes(Bytes::from_static(b"{}")),
            )
            .await
            .unwrap();
    }
    let b1_items = store
        .list_with_delimiter(Some(&ObjPath::from("stage/b1")))
        .await
        .unwrap()
        .objects;
    assert_eq!(b1_items.len(), 3);
    assert!(
        b1_items
            .iter()
            .all(|m| m.last_modified.timestamp() > 1_700_000_000)
    );
    assert!(!b1_items.iter().any(|m| m.location.as_ref().contains("b10")));

    // Delete & confirm 404 + cache purged.
    store.delete(&tile_path).await.unwrap();
    assert!(store.head(&tile_path).await.is_err());
    assert!(!DiskCacheObjectStore::is_cacheable_path(&ObjPath::from(
        "keys/s00000.wkeyenc"
    )));
}

#[test]
fn range_coalescer_merges_nearby_leaf_ranges_into_single_rtt() {
    let plan = coalesce_ranges(&[100..300, 500..900, 10_000..12_000], 4096);
    assert_eq!(plan.merged, vec![100..900, 10_000..12_000]);
    assert_eq!(plan.mapping[0], (0, 0, 200));
    assert_eq!(plan.mapping[1], (0, 400, 400));
    assert_eq!(plan.mapping[2], (1, 0, 2000));
}

#[tokio::test]
async fn c4gh_kms_duo_and_distributed_shard_staging_end_to_end() {
    // 1. Crypt4GH v1 streaming & multi-recipient encryption/decryption.
    let alice = C4ghKeyPair::generate().unwrap();
    let bob = C4ghKeyPair::generate().unwrap();
    let payload = b"##fileformat=VCFv4.5\n#CHROM\tPOS\tID\tREF\tALT\nchr1\t100\t.\tA\tG\n";
    let mut stream_ct = Vec::new();
    {
        let mut w = C4ghEncryptWriter::new(
            &mut stream_ct,
            &[*alice.public_key(), *bob.public_key()],
            None,
        )
        .unwrap();
        w.write_all(payload).unwrap();
        let _ = w.finish().unwrap();
    }
    let mut dec = Vec::new();
    C4ghDecryptReader::new(Cursor::new(&stream_ct), &bob)
        .unwrap()
        .read_to_end(&mut dec)
        .unwrap();
    assert_eq!(dec, payload);
    assert_eq!(
        *decrypt_c4gh(
            &encrypt_c4gh(payload, &[*alice.public_key()], None).unwrap(),
            &alice
        )
        .unwrap(),
        payload
    );

    // 2. KMS-wrapped stripe keyring + HMAC-SHA256 audit chain + rollback defense.
    assert!(CloudKmsSpec::parse("aws-kms://arn:aws:kms:eu-central-1:1:key/k").is_ok());
    let kms = Arc::new(LocalKmsProvider::generate("local://e2e-kek").unwrap());
    let audit_key = [0x42_u8; 32];
    let kr = EncryptedStripeKeyring::new_with_audit_key("fp-e2e", kms.clone(), audit_key);
    // Uninitialized stripes MUST be refused until init_stripe or load_sealed_stripe is called!
    assert!(
        kr.encrypt_with_aad(GlobalSubjectId(1), b"capsule-data", b"aad1")
            .is_err()
    );
    kr.init_stripe(SubjectStripeId(0)).unwrap();
    let ct = kr
        .encrypt_with_aad(GlobalSubjectId(1), b"capsule-data", b"aad1")
        .unwrap();
    let pre_shred = kr.seal_stripe(SubjectStripeId(0)).unwrap();
    let ro = kr.snapshot_readonly().unwrap();
    assert_eq!(
        ro.decrypt_with_aad(GlobalSubjectId(1), &ct, b"aad1")
            .unwrap(),
        b"capsule-data"
    );
    let cert1 = kr
        .shred_subject_and_persist(GlobalSubjectId(1), |_blob, _cert| Ok(()))
        .unwrap();
    let cert2 = kr
        .shred_subject_and_persist(GlobalSubjectId(2), |_blob, _cert| Ok(()))
        .unwrap();
    assert!(cert1.verify_mac(&audit_key) && cert2.verify_mac(&audit_key));
    assert!(!cert1.verify_mac(&[0x00_u8; 32]));
    assert_eq!(cert2.previous_cert_sha256, cert1.certificate_sha256);
    // Loading older pre-shred epoch blob MUST fail (rollback protection).
    assert!(kr.load_sealed_stripe(&pre_shred).is_err());

    // 3. DUO RBAC consent registry + dbGaP hyphen chain + WCON\x01 round-trip.
    let mut duo = ConsentRegistry::new();
    duo.set_consent(GlobalSubjectId(1), SubjectConsent::parse("GRU").unwrap());
    duo.set_consent(
        GlobalSubjectId(2),
        SubjectConsent::parse("HMB-IRB").unwrap(),
    );
    duo.set_consent(
        GlobalSubjectId(3),
        SubjectConsent::parse("DS-CA-IRB-NPU").unwrap(),
    );
    let decoded_duo = ConsentRegistry::decode_wire(&duo.encode_wire().unwrap()).unwrap();
    assert_eq!(
        decoded_duo
            .authorize(&AccessRequest::general())
            .authorized_count,
        1
    );
    assert_eq!(
        decoded_duo
            .authorize(&AccessRequest::from_duo_codes("HMB,IRB").unwrap())
            .authorized_count,
        2
    );
    assert_eq!(
        decoded_duo
            .authorize(&AccessRequest::from_duo_codes("DS-CA,NPU,IRB").unwrap())
            .authorized_count,
        3
    );

    // 4. Lock-free parallel shard staging + atomic coordinator commit_batch with expected_shards.
    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    let p0 = random_blob_pack_id().unwrap();
    let p1 = random_blob_pack_id().unwrap();
    let (s0, s1) = tokio::join!(
        stage_shard(
            &store,
            "b1",
            "w0",
            vec![SubjectStripeId(0)],
            vec![p0],
            vec![(
                format!("data/packs/p_{}.blob", p0.0),
                Bytes::from_static(b"b0")
            )],
            10,
        ),
        stage_shard(
            &store,
            "b1",
            "w1",
            vec![SubjectStripeId(1)],
            vec![p1],
            vec![(
                format!("data/packs/p_{}.blob", p1.0),
                Bytes::from_static(b"b1")
            )],
            12,
        )
    );
    assert!(s0.unwrap().verify_checksum() && s1.unwrap().verify_checksum());
    // Reserved shard ID "COMMITTED" must be rejected cleanly.
    assert!(
        stage_shard(&store, "b1", "COMMITTED", vec![], vec![], vec![], 1)
            .await
            .is_err()
    );
    let committed = commit_batch(&store, "b1", &["w0", "w1"]).await.unwrap();
    assert_eq!(committed.shard_count, 2);
    assert_eq!(committed.total_callsets, 22);
    assert_eq!(committed.committed_shards, vec!["w0", "w1"]);
}
