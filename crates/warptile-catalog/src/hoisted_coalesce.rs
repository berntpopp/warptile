//! Range coalescer and RTT-counting [`ObjectStore`] wrapper backing 2-RTT hoisted tile reads.

use std::ops::Range;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use async_trait::async_trait;
use bytes::Bytes;
use futures_util::stream::BoxStream;
use object_store::path::Path as ObjPath;
use object_store::{
    CopyOptions, GetOptions, GetResult, GetResultPayload, ListResult, MultipartUpload, ObjectMeta,
    ObjectStore, PutMultipartOptions, PutOptions, PutPayload, PutResult, Result as OsResult,
};

/// Coalesced byte-range batch mapping each original leaf request to a `(coalesced_idx, offset, len)`
/// sub-slice so nearby ranges (`gap <= coalesce_gap`) merge into a single cloud `GetRange` request.
#[derive(Debug, Clone)]
pub struct CoalescedPlan {
    /// Merged sorted non-overlapping ranges to issue in one `get_ranges` call.
    pub merged: Vec<Range<u64>>,
    /// Mapping for each input range: `(merged_index, relative_start, byte_len)`.
    pub mapping: Vec<(usize, usize, usize)>,
}

/// Coalesces `ranges` whenever the gap between consecutive ranges is `<= max_gap_bytes`.
#[must_use]
pub fn coalesce_ranges(ranges: &[Range<u64>], max_gap_bytes: u64) -> CoalescedPlan {
    if ranges.is_empty() {
        return CoalescedPlan {
            merged: Vec::new(),
            mapping: Vec::new(),
        };
    }
    let mut indexed: Vec<(usize, Range<u64>)> = ranges.iter().cloned().enumerate().collect();
    indexed.sort_by_key(|(_, r)| (r.start, r.end));

    let mut merged: Vec<Range<u64>> = Vec::new();
    let mut mapping = vec![(0_usize, 0_usize, 0_usize); ranges.len()];

    for (orig_idx, r) in indexed {
        let len = usize::try_from(r.end.saturating_sub(r.start)).unwrap_or(0);
        let prev_len = merged.len();
        if let Some(last) = merged.last_mut()
            && r.start <= last.end.saturating_add(max_gap_bytes)
        {
            let m_idx = prev_len.saturating_sub(1);
            let rel = usize::try_from(r.start.saturating_sub(last.start)).unwrap_or(0);
            last.end = last.end.max(r.end);
            if let Some(slot) = mapping.get_mut(orig_idx) {
                *slot = (m_idx, rel, len);
            }
        } else {
            let m_idx = prev_len;
            merged.push(r);
            if let Some(slot) = mapping.get_mut(orig_idx) {
                *slot = (m_idx, 0, len);
            }
        }
    }
    CoalescedPlan { merged, mapping }
}

/// Transparent [`ObjectStore`] wrapper counting exact remote RTTs (`get`, `get_range`,
/// `get_ranges`) for deterministic 2-RTT and warm-cache 0-RTT verification.
#[derive(Debug)]
pub struct CountingObjectStore {
    inner: Arc<dyn ObjectStore>,
    rtts: AtomicU64,
    bytes_read: AtomicU64,
}

impl std::fmt::Display for CountingObjectStore {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "CountingObjectStore({})", self.inner)
    }
}

impl CountingObjectStore {
    /// Wraps `inner` with atomic RTT and byte-volume counters.
    #[must_use]
    pub const fn new(inner: Arc<dyn ObjectStore>) -> Self {
        Self {
            inner,
            rtts: AtomicU64::new(0),
            bytes_read: AtomicU64::new(0),
        }
    }

    /// Total remote read round-trips issued so far.
    #[must_use]
    pub fn rtts(&self) -> u64 {
        self.rtts.load(Ordering::Relaxed)
    }

    /// Total bytes read from `inner`.
    #[must_use]
    pub fn bytes_read(&self) -> u64 {
        self.bytes_read.load(Ordering::Relaxed)
    }

    /// Resets RTT and byte counters to zero.
    pub fn reset(&self) {
        self.rtts.store(0, Ordering::Relaxed);
        self.bytes_read.store(0, Ordering::Relaxed);
    }
}

#[async_trait]
impl ObjectStore for CountingObjectStore {
    async fn put_opts(
        &self,
        location: &ObjPath,
        payload: PutPayload,
        opts: PutOptions,
    ) -> OsResult<PutResult> {
        self.inner.put_opts(location, payload, opts).await
    }

    async fn put_multipart_opts(
        &self,
        location: &ObjPath,
        opts: PutMultipartOptions,
    ) -> OsResult<Box<dyn MultipartUpload>> {
        self.inner.put_multipart_opts(location, opts).await
    }

    async fn get_opts(&self, location: &ObjPath, options: GetOptions) -> OsResult<GetResult> {
        self.rtts.fetch_add(1, Ordering::Relaxed);
        let res = self.inner.get_opts(location, options).await?;
        let meta = res.meta.clone();
        let range = res.range.clone();
        let attributes = res.attributes.clone();
        let bytes = res.bytes().await?;
        self.bytes_read
            .fetch_add(u64::try_from(bytes.len()).unwrap_or(0), Ordering::Relaxed);
        Ok(GetResult {
            payload: GetResultPayload::Stream(Box::pin(futures_util::stream::once(async move {
                Ok(bytes)
            }))),
            meta,
            range,
            attributes,
            extensions: http::Extensions::default(),
        })
    }

    async fn get_ranges(&self, location: &ObjPath, ranges: &[Range<u64>]) -> OsResult<Vec<Bytes>> {
        self.rtts.fetch_add(1, Ordering::Relaxed);
        let chunks = self.inner.get_ranges(location, ranges).await?;
        let total: u64 = chunks
            .iter()
            .map(|c| u64::try_from(c.len()).unwrap_or(0))
            .sum();
        self.bytes_read.fetch_add(total, Ordering::Relaxed);
        Ok(chunks)
    }

    fn delete_stream(
        &self,
        locations: BoxStream<'static, OsResult<ObjPath>>,
    ) -> BoxStream<'static, OsResult<ObjPath>> {
        self.inner.delete_stream(locations)
    }

    fn list(&self, prefix: Option<&ObjPath>) -> BoxStream<'static, OsResult<ObjectMeta>> {
        self.inner.list(prefix)
    }

    async fn list_with_delimiter(&self, prefix: Option<&ObjPath>) -> OsResult<ListResult> {
        self.inner.list_with_delimiter(prefix).await
    }

    async fn copy_opts(&self, from: &ObjPath, to: &ObjPath, options: CopyOptions) -> OsResult<()> {
        self.inner.copy_opts(from, to, options).await
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::sync::Arc;

    use bytes::Bytes;
    use object_store::memory::InMemory;
    use object_store::path::Path as ObjPath;
    use object_store::{ObjectStore, ObjectStoreExt as _, PutPayload};
    use warptile_codec::RoaringBitmap as Bitmap;
    use warptile_core::{
        AllelePayload, AlleleUid, AssayScope, CallabilityBand, ContigId, ContigPloidyKind,
        CoordSystemDigest, LocalSubjectId, LocusAnchor, ModalitySlot, ParIntervals,
        PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass, WindowId,
    };
    use warptile_stripe::{
        BandInterval, CallabilityPlane, CascadeConfig, KaryotypeMasks,
        LocusQuery as StripeLocusQuery, ModalitySection, SitePlane, StripeBitset, SuperTileBuilder,
        SuperTileView,
    };

    use super::CountingObjectStore;
    use crate::disk_cache::{DiskCacheConfig, DiskCacheObjectStore};
    use crate::hoisted_range::{HoistedRangeReader, encode_hoisted_tile};

    #[tokio::test]
    #[expect(
        clippy::too_many_lines,
        reason = "end-to-end 2-RTT cold / 0-RTT warm / 1-RTT absent fixture"
    )]
    async fn hoisted_2rtt_cold_1rtt_absent_0rtt_warm_disk_cache_parity() {
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let cs = CoordSystemDigest::from_descriptor("GRCh38");
        let mut builder = SuperTileBuilder::new(SuperTileId {
            window: win,
            stripe_group: 0,
        });

        let active_bm = Bitmap::from_range(0..200);
        let ivs: Vec<BandInterval> = (0..200_u16)
            .map(|s| BandInterval {
                local: LocalSubjectId(s),
                start_0based: 0,
                end_0based_excl: 65_536,
                band: CallabilityBand::Band3HighPass,
            })
            .collect();
        let cal = CallabilityPlane::build(win, &active_bm, &ivs).unwrap();
        let mut sec = ModalitySection::new(SubjectStripeId(0), ModalitySlot::HiFiWgs, cal);

        let mut target_uid = None;
        let mut target_pos = 0_u32;
        for i in 0..80_u32 {
            let pos = 100 + i * 500;
            let anchor = LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: pos,
                ref_len: 1,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            };
            let uid = AlleleUid::compute(cs, &anchor, &payload);
            let idx = builder.add_allele(uid, pos).unwrap();
            let carriers = Bitmap::from_range(0..15);
            let hom = Bitmap::from_range(0..3);
            sec.sites.push(
                SitePlane::new(
                    idx,
                    carriers.clone(),
                    hom,
                    Bitmap::new(),
                    carriers,
                    Vec::new(),
                )
                .unwrap(),
            );
            if i == 42 {
                target_uid = Some(uid);
                target_pos = pos;
            }
        }
        builder.add_section(sec, &AssayScope::FullGenome).unwrap();
        let raw_wtl = builder.build().unwrap().encode_wire().unwrap();
        let hoisted_bytes = encode_hoisted_tile(&raw_wtl).unwrap();
        let hoisted_len = u64::try_from(hoisted_bytes.len()).unwrap();

        let mem: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
        let obj_path = ObjPath::from("data/tiles/w0_hoisted.wtl");
        mem.put(
            &obj_path,
            PutPayload::from_bytes(Bytes::from(hoisted_bytes.clone())),
        )
        .await
        .unwrap();

        let counter = Arc::new(CountingObjectStore::new(mem));
        let cache_dir = tempfile::tempdir().unwrap();
        let cached = Arc::new(
            DiskCacheObjectStore::new(
                counter.clone(),
                DiskCacheConfig::new(cache_dir.path(), 1 << 20),
            )
            .unwrap(),
        );
        let reader = HoistedRangeReader::new(cached);

        let mut active = StripeBitset::new();
        for s in 0..200_u16 {
            active.set(LocalSubjectId(s));
        }
        let config = CascadeConfig {
            precedence: PrecedenceOrder::default_for_class(VariantClass::Snv),
            contig_ploidy_kind: ContigPloidyKind::Autosome,
            pos_0based: target_pos,
            par: ParIntervals::grch38(),
            karyotypes: KaryotypeMasks::default(),
            cohort_mask: StripeBitset::full(),
        };
        let query = StripeLocusQuery {
            stripe: SubjectStripeId(0),
            allele_uid: target_uid.unwrap(),
            min_band: CallabilityBand::Band2Medium,
            active_mask: Some(&active),
        };

        counter.reset();
        let cold = reader
            .query_locus_counts_2rtt(&obj_path, hoisted_len, &query, &config)
            .await
            .unwrap()
            .unwrap();
        assert!(
            counter.rtts() <= 2,
            "expected <= 2 cold RTTs, got {}",
            counter.rtts()
        );
        let full_view = SuperTileView::open(Bytes::from(raw_wtl)).unwrap();
        let expected = full_view.query_locus_counts(&query, &config).unwrap();
        assert_eq!(cold, expected);

        counter.reset();
        let warm = reader
            .query_locus_counts_2rtt(&obj_path, hoisted_len, &query, &config)
            .await
            .unwrap()
            .unwrap();
        assert_eq!(
            counter.rtts(),
            0,
            "expected 0 remote RTTs on warm DiskCache"
        );
        assert_eq!(warm, expected);

        let mem2: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
        mem2.put(
            &obj_path,
            PutPayload::from_bytes(Bytes::from(hoisted_bytes)),
        )
        .await
        .unwrap();
        let c2 = Arc::new(CountingObjectStore::new(mem2));
        let reader2 = HoistedRangeReader::new(c2.clone());
        let absent_q = StripeLocusQuery {
            stripe: SubjectStripeId(0),
            allele_uid: AlleleUid {
                coord_system: cs,
                anchor_sort_key: [0xEE; 16],
                vrs_digest: [0xEE; 24],
            },
            min_band: CallabilityBand::Band2Medium,
            active_mask: Some(&active),
        };
        let absent = reader2
            .query_locus_counts_2rtt(&obj_path, hoisted_len, &absent_q, &config)
            .await
            .unwrap();
        assert!(absent.is_none());
        assert_eq!(c2.rtts(), 1, "absent allele must take strictly 1 RTT");
    }
}
