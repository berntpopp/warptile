//! Tier D object-store cold `GetRange` latency benchmark (`warptile bench --store <URI>`).

use std::time::Instant;

use bytes::Bytes;
use object_store::path::Path as ObjPath;
use object_store::{ObjectStoreExt as _, PutMode, PutOptions, PutPayload};
use serde_json::{Value, json};
use warptile_capsule::{CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter};
use warptile_catalog::{BlobPackBuilder, StoreUri};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AssayScope, BlobPackId, CallabilityBand, CallsetId,
    CapsuleVariantRecord, ContigId, CoordSystemDigest, CoreError, GenotypeCall, GlobalSubjectId,
    LocalSubjectId, LocusAnchor, ModalitySlot, PackSlot, PartitionKind, PhaseInfo,
    ReferenceBlockInterval, SubjectStripeId, SuperTileId, WindowId,
};
use warptile_stripe::{
    CallabilityPlane, ModalitySection, SitePlane, SuperTileBuilder, SuperTileView,
};

/// Executes a real cold object-store `GetRange` / `Get` latency benchmark against `store_uri`
/// (local directory, `file://...`, or `gs://bucket/prefix`).
///
/// Writes a sealed `.blob` pack (containing 64 `.warp` capsule slots) and a binary `.wtl`
/// Super-Tile via `PutMode::Create`, then measures `iterations` uncached single-IOP `.blob`
/// `get_range` capsule reads and `.wtl` `get` + zero-copy [`SuperTileView`] opens.
///
/// # Errors
/// Returns URI parsing, object-store I/O, or wire decoding errors.
pub async fn run_object_store_bench(
    store_uri: &str,
    iterations: usize,
) -> Result<Value, CoreError> {
    let iters = iterations.max(1);
    let parsed = StoreUri::parse(store_uri)?;
    let (store, _kv) = parsed.build_store_and_kv()?;

    let run_nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(0_u128, |d| d.as_nanos());
    let blob_key = format!("bench/pack-{run_nonce:032x}.blob");
    let wtl_key = format!("bench/tile-{run_nonce:032x}.wtl");

    let capsule_bytes = build_synthetic_capsule()?;
    let mut pack_builder = BlobPackBuilder::new(BlobPackId(1));
    for slot in 0..64_u64 {
        let _ = pack_builder.append_capsule(CallsetId(slot.saturating_add(1)), &capsule_bytes)?;
    }
    let sealed_pack = pack_builder.finish(blob_key.clone())?;
    let slot_entry = sealed_pack
        .descriptor
        .entry(PackSlot(31))
        .ok_or_else(|| CoreError::Storage("missing benchmark blob slot 31".to_owned()))?;
    let range = slot_entry.byte_range()?;
    let target_len = slot_entry.length.0;
    let wtl_bytes = build_synthetic_supertile()?;

    let blob_path = ObjPath::from(blob_key);
    let wtl_path = ObjPath::from(wtl_key);

    let put_opts = PutOptions::from(PutMode::Create);
    let _ = store
        .put_opts(
            &blob_path,
            PutPayload::from(sealed_pack.bytes.clone()),
            put_opts.clone(),
        )
        .await
        .map_err(|e| CoreError::Storage(format!("put {blob_path}: {e}")))?;
    let _ = store
        .put_opts(&wtl_path, PutPayload::from(wtl_bytes.clone()), put_opts)
        .await
        .map_err(|e| CoreError::Storage(format!("put {wtl_path}: {e}")))?;

    let mut blob_latencies_ms = Vec::with_capacity(iters);
    for _ in 0..iters {
        let t0 = Instant::now();
        let slice = store
            .get_range(&blob_path, range.clone())
            .await
            .map_err(|e| CoreError::Storage(format!("get_range {blob_path}: {e}")))?;
        let reader = WarpCapsuleReader::open(&slice, None)?;
        if reader.header().callset_id != CallsetId(1) {
            return Err(CoreError::Codec(
                "unexpected benchmark capsule ID".to_owned(),
            ));
        }
        blob_latencies_ms.push(t0.elapsed().as_secs_f64() * 1_000.0);
    }

    let mut wtl_latencies_ms = Vec::with_capacity(iters);
    for _ in 0..iters {
        let t0 = Instant::now();
        let raw: Bytes = store
            .get(&wtl_path)
            .await
            .map_err(|e| CoreError::Storage(format!("get {wtl_path}: {e}")))?
            .bytes()
            .await
            .map_err(|e| CoreError::Storage(format!("read {wtl_path}: {e}")))?;
        let view = SuperTileView::open(raw)?;
        if view.allele_count() == 0 {
            return Err(CoreError::Codec("empty benchmark SuperTile".to_owned()));
        }
        wtl_latencies_ms.push(t0.elapsed().as_secs_f64() * 1_000.0);
    }

    let _ = store.delete(&blob_path).await;
    let _ = store.delete(&wtl_path).await;

    Ok(json!({
        "benchmark": "object_store_getrange",
        "store": store_uri,
        "remote": parsed.is_remote(),
        "iterations": iters,
        "blob_pack_bytes": sealed_pack.bytes.len(),
        "blob_range_bytes": target_len,
        "blob_get_range_ms": summarize_latencies(&mut blob_latencies_ms),
        "wtl_bytes": wtl_bytes.len(),
        "wtl_get_and_view_ms": summarize_latencies(&mut wtl_latencies_ms),
    }))
}

fn summarize_latencies(samples: &mut [f64]) -> Value {
    samples.sort_by(f64::total_cmp);
    let len = samples.len();
    let p50 = percentile(samples, 50);
    let p95 = percentile(samples, 95);
    let p99 = percentile(samples, 99);
    let sum: f64 = samples.iter().copied().sum();
    #[allow(clippy::cast_precision_loss)]
    let mean = if len == 0 { 0.0 } else { sum / (len as f64) };
    json!({
        "p50": p50,
        "p95": p95,
        "p99": p99,
        "mean": mean,
        "min": samples.first().copied().unwrap_or(0.0),
        "max": samples.last().copied().unwrap_or(0.0),
    })
}

fn percentile(sorted: &[f64], pct: usize) -> f64 {
    if sorted.is_empty() {
        return 0.0;
    }
    let max_idx = sorted.len().saturating_sub(1);
    let idx = max_idx.saturating_mul(pct) / 100;
    sorted.get(idx).copied().unwrap_or(0.0)
}

fn build_synthetic_capsule() -> Result<Vec<u8>, CoreError> {
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let mut data = WarpCapsuleData::new(
        CallsetId(1),
        GlobalSubjectId(1),
        ModalitySlot::HiFiWgs,
        CapsuleMode::LosslessClinical,
    );
    let contig = ContigId(1);
    for i in 0..64_u32 {
        let pos = 10_000_u32.saturating_add(i.saturating_mul(120));
        let anchor = LocusAnchor::Linear {
            contig,
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
        };
        let uid = AlleleUid::compute(coord, &anchor, &payload);
        data.records.push(CapsuleVariantRecord {
            allele_uid: uid,
            anchor,
            payload,
            flags: AlleleFlags::IS_SNV,
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::diploid(Some(0), Some(1), true),
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq: 99,
            dp: 35,
            alt_depth: Some(17),
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id: None,
            qual: Some(99.0),
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            missing: warptile_core::MissingQuality::empty(),
            ext_tags: Vec::new(),
        });
    }
    data.ref_blocks.push(ReferenceBlockInterval {
        contig,
        start_0based: 0,
        end_0based_excl: 65_536,
        band: CallabilityBand::Band3HighPass,
        min_dp: 30,
        min_gq: 99,
        attrs: warptile_core::RefBlockAttrs::default(),
    });
    WarpCapsuleWriter::write(&data, None)
}

fn build_synthetic_supertile() -> Result<Vec<u8>, CoreError> {
    let coord = CoordSystemDigest::from_descriptor("GRCh38");
    let window = WindowId {
        contig: ContigId(1),
        window_idx: 0,
    };
    let tile_id = SuperTileId {
        window,
        stripe_group: 0,
    };
    let mut builder = SuperTileBuilder::with_allele_capacity(tile_id, 128);
    let mut first_idx = None;
    for i in 0..128_u32 {
        let pos = 1_000_u32.saturating_add(i.saturating_mul(100));
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"C".to_vec(),
            alt_bases: b"T".to_vec(),
        };
        let uid = AlleleUid::compute(coord, &anchor, &payload);
        let idx = builder.add_allele(uid, pos)?;
        if first_idx.is_none() {
            first_idx = Some(idx);
        }
    }
    let mut section = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::HiFiWgs,
        CallabilityPlane::empty(window),
    );
    if let Some(allele_idx) = first_idx {
        let calls: Vec<warptile_codec::RareCarrierCall> = (0..4_u16)
            .map(|s| warptile_codec::RareCarrierCall {
                subject: LocalSubjectId(s),
                hom_alt: false,
                phased: true,
                pass: true,
                gq: 99,
            })
            .collect();
        let entry = warptile_codec::RareSiteEntry::new(allele_idx, &calls)?;
        section
            .sites
            .push(SitePlane::from_rare_entry(&entry, true)?);
    }
    let _ = builder.add_section(section, &AssayScope::FullGenome)?;
    builder.build()?.encode_wire()
}
