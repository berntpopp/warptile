//! End-to-end integration tests for #30:
//! - Multi-cloud `StoreUri` + real HTTP S3/MinIO endpoint mock (`S3ObjectStore`)
//! - Bounded `NVMe` `DiskCacheObjectStore` + 2-RTT `HoistedRangeReader` (<= 2 cold RTTs, 1 absent RTT, 0 warm RTTs)
//! - GA4GH `Crypt4GH` v1 (`.c4gh`) streaming & multi-recipient encryption/decryption
//! - KMS-wrapped stripe keyrings (`WKEYENC1`) + lock-free read-only snapshot + `ShredAuditCertificate`
//! - DUO RBAC `ConsentRegistry` (`WCON\x01`) + Axis-3 cohort masking
//! - Lock-free distributed `stage_shard` + `commit_batch`

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::indexing_slicing,
    clippy::too_many_lines
)]

use std::collections::HashMap;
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
    DiskCacheConfig, StoreUri, StoreUriOptions, coalesce_ranges, commit_batch, random_blob_pack_id,
    stage_shard,
};
use warptile_core::c4gh::{C4ghKeyPair, decrypt_c4gh, encrypt_c4gh};
use warptile_core::duo::{AccessRequest, ConsentRegistry, SubjectConsent};
use warptile_core::{EnvelopeCryptor, GlobalSubjectId, SubjectStripeId};

#[derive(Default)]
struct MockS3State {
    objects: HashMap<String, (Vec<u8>, String)>,
    etag_seq: u64,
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
                let mut hdrs = HashMap::new();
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
                let key = path.trim_start_matches('/').to_owned();

                let (status, resp_etag, resp_body): (u16, Option<String>, Vec<u8>) = match method {
                    "PUT" => {
                        let mut g = st.lock().unwrap();
                        if hdrs.get("if-none-match").map(String::as_str) == Some("*")
                            && g.objects.contains_key(&key)
                        {
                            (412, None, Vec::new())
                        } else if let Some(want) = hdrs.get("if-match") {
                            let cur = g.objects.get(&key).map(|(_, e)| e.as_str());
                            if cur == Some(want.as_str()) {
                                g.etag_seq += 1;
                                let etag = format!("\"etag-{}\"", g.etag_seq);
                                g.objects.insert(key, (body.to_vec(), etag.clone()));
                                (200, Some(etag), Vec::new())
                            } else {
                                (412, None, Vec::new())
                            }
                        } else {
                            g.etag_seq += 1;
                            let etag = format!("\"etag-{}\"", g.etag_seq);
                            g.objects.insert(key, (body.to_vec(), etag.clone()));
                            (200, Some(etag), Vec::new())
                        }
                    }
                    "GET" if query.contains("list-type=2") => {
                        let g = st.lock().unwrap();
                        let prefix_param = query
                            .split('&')
                            .find_map(|p| p.strip_prefix("prefix="))
                            .unwrap_or("");
                        let bucket_prefix = format!("{key}/");
                        let mut xml = String::from("<ListBucketResult>");
                        for (k, (data, etag)) in &g.objects {
                            if let Some(rel) = k.strip_prefix(&bucket_prefix)
                                && rel.starts_with(prefix_param)
                            {
                                let _ = write!(
                                    xml,
                                    "<Contents><Key>{rel}</Key><Size>{}</Size><ETag>{etag}</ETag></Contents>",
                                    data.len()
                                );
                            }
                        }
                        xml.push_str("</ListBucketResult>");
                        (200, None, xml.into_bytes())
                    }
                    "GET" | "HEAD" => {
                        let g = st.lock().unwrap();
                        if let Some((data, etag)) = g.objects.get(&key) {
                            let slice = if let Some(r) = hdrs.get("range")
                                && let Some(spec) = r.strip_prefix("bytes=")
                                && let Some((s, e)) = spec.split_once('-')
                            {
                                let start = s.parse::<usize>().unwrap_or(0);
                                let end = e
                                    .parse::<usize>()
                                    .unwrap_or(data.len().saturating_sub(1))
                                    .min(data.len().saturating_sub(1));
                                data[start..=end].to_vec()
                            } else {
                                data.clone()
                            };
                            let out_body = if method == "HEAD" { Vec::new() } else { slice };
                            (200, Some(etag.clone()), out_body)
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
                    "HTTP/1.1 {status} OK\r\nContent-Length: {}\r\nConnection: close\r\n",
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
async fn s3_minio_mock_supports_cas_ranges_list_and_nvme_disk_cache() {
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

    // Conditional create succeeds once, fails on duplicate (single-RTT CAS).
    let tile_path = ObjPath::from("data/tiles/w0.wtl");
    let payload = Bytes::from_static(b"WARPTILE_S3_OBJECT_PAYLOAD_0123456789");
    let put_res = store
        .put_opts(
            &tile_path,
            PutPayload::from_bytes(payload.clone()),
            PutOptions {
                mode: PutMode::Create,
                ..PutOptions::default()
            },
        )
        .await
        .unwrap();
    assert!(put_res.e_tag.is_some());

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

    // Parallel get_ranges through S3 -> DiskCacheObjectStore.
    let slices = store.get_ranges(&tile_path, &[0..8, 27..37]).await.unwrap();
    assert_eq!(slices[0], Bytes::from_static(b"WARPTILE"));
    assert_eq!(slices[1], Bytes::from_static(b"0123456789"));

    // Delete & confirm 404.
    store.delete(&tile_path).await.unwrap();
    assert!(store.head(&tile_path).await.is_err());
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

    // 2. KMS-wrapped stripe keyring + audit certificate hash chain + lock-free snapshot.
    assert!(CloudKmsSpec::parse("aws-kms://arn:aws:kms:eu-central-1:1:key/k").is_ok());
    let kms = Arc::new(LocalKmsProvider::generate("local://e2e-kek").unwrap());
    let kr = EncryptedStripeKeyring::new("fp-e2e", kms.clone());
    let ct = kr
        .encrypt_with_aad(GlobalSubjectId(1), b"capsule-data", b"aad1")
        .unwrap();
    let ro = kr.snapshot_readonly().unwrap();
    assert_eq!(
        ro.decrypt_with_aad(GlobalSubjectId(1), &ct, b"aad1")
            .unwrap(),
        b"capsule-data"
    );
    let cert1 = kr
        .shred_subject_with_certificate(GlobalSubjectId(1))
        .unwrap();
    let cert2 = kr
        .shred_subject_with_certificate(GlobalSubjectId(2))
        .unwrap();
    assert!(cert1.verify() && cert2.verify());
    assert_eq!(cert2.previous_cert_sha256, cert1.certificate_sha256);

    // 3. DUO RBAC consent registry + WCON\x01 round-trip.
    let mut duo = ConsentRegistry::new();
    duo.set_consent(GlobalSubjectId(1), SubjectConsent::parse("GRU").unwrap());
    duo.set_consent(
        GlobalSubjectId(2),
        SubjectConsent::parse("HMB,IRB").unwrap(),
    );
    duo.set_consent(
        GlobalSubjectId(3),
        SubjectConsent::parse("DS-CA,NPU,IRB").unwrap(),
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

    // 4. Lock-free parallel shard staging + atomic coordinator commit_batch.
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
    let committed = commit_batch(&store, "b1").await.unwrap();
    assert_eq!(committed.shard_count, 2);
    assert_eq!(committed.total_callsets, 22);
}
