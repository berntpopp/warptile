//! LSM delta-summaries (`WSMD`) replacing monolithic `.wsum` rewrites at million/billion scale.
//!
//! At `15,259` stripes × `47,000` windows, rewriting a monolithic `.wsum` object per window on
//! every small import causes `~3,000x` write amplification (`120–150 GB` for 1 genome) because
//! each `.wsum` carries an `n_stripes × 41 B` header digest table and every allele count.
//!
//! Instead, this module models each window's summary as an **LSM log**:
//! 1. An optional base summary (counts map + manifest generation watermarks).
//! 2. A bounded sequence of append-only, Zstd-compressed [`WindowSummaryDelta`] segments (`WSMD`),
//!    each carrying **only** the stripes touched by that commit (using compact manifest generation
//!    watermarks instead of `n_stripes × 32 B` digests) and **only** the alleles whose counts
//!    changed (`O(batch)` bytes written per commit!).
//! 3. Signed `[i64; SiteCounts::FIELDS]` deltas support additions, replacements, and GDPR
//!    deletions/erasures without full-window recomputation.
//! 4. Readers fold `base + deltas` on demand in `O(sum(|delta_i|))` time and recompute exact
//!    `hwe_mid_p`. Compaction collapses `>= max_deltas` runs into one compacted base summary.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::popgen::hwe_mid_p;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, ContigId, CoreError, SnapshotSeq, SubjectStripeId, WindowId};

use crate::compact_pages::{read_near, write_near};
use crate::frame::{decode_frame, encode_frame, len_u64, to_usize};
use crate::query_region::SiteCounts;

/// Binary frame magic for an append-only LSM window summary delta segment.
pub const MAGIC_WSUM_DELTA_V1: [u8; 8] = *b"WSMD\x01\x00\x00\x00";

/// Default maximum uncompacted delta segments per window before compaction collapses them.
pub const DEFAULT_MAX_SUMMARY_DELTAS: usize = 8;

const ZSTD_LEVEL: i32 = 3;
const MAX_DELTA_BYTES: usize = 64 << 20;

/// Reference to one immutable appended `.wsum.delta` segment stored beside [`crate::WindowSummaryRef`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SummaryDeltaRef {
    /// Object key of the binary `WSMD` delta segment.
    pub object_key: String,
    /// Compressed object length in bytes.
    pub byte_len: u64,
    /// Manifest snapshot sequence at which this delta was committed.
    pub snapshot_seq: u64,
    /// Number of stripes whose generation watermarks are recorded in this delta.
    pub stripe_count: u32,
    /// Number of allele count deltas in this segment.
    pub allele_count: u32,
}

/// Compact manifest generation watermark for a single stripe (replaces `32 B` SHA-256 stripe
/// digest + bitmask with `~3–6 B` varints).
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub struct StripeWatermark {
    /// Subject stripe identifier.
    pub stripe: SubjectStripeId,
    /// Compaction generation of `stripe` covered by this delta.
    pub generation: u64,
    /// Highest folded `MemWAL` LSN of `stripe` covered by this delta.
    pub folded_lsn: u64,
}

/// Signed count adjustment for one allele across all [`SiteCounts::FIELDS`] summary fields.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct AlleleCountDelta {
    /// Target allele.
    pub allele_uid: AlleleUid,
    /// Signed deltas corresponding 1:1 to `SiteCounts::counts()`.
    pub delta: [i64; SiteCounts::FIELDS],
}

impl AlleleCountDelta {
    /// Computes `after - before` as a signed delta for `allele_uid`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if any field exceeds `i64::MAX`.
    pub fn between(
        allele_uid: AlleleUid,
        before: &SiteCounts,
        after: &SiteCounts,
    ) -> Result<Self, CoreError> {
        Self::from_counts(allele_uid, before.counts(), after.counts())
    }

    /// Computes `after - before` for `allele_uid`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if any count exceeds `i64::MAX`.
    pub fn from_counts(
        allele_uid: AlleleUid,
        before: [u64; SiteCounts::FIELDS],
        after: [u64; SiteCounts::FIELDS],
    ) -> Result<Self, CoreError> {
        let mut delta = [0_i64; SiteCounts::FIELDS];
        for (slot, (b, a)) in delta.iter_mut().zip(before.into_iter().zip(after)) {
            let bi = i64::try_from(b).map_err(|_| CoreError::IntegerOverflow {
                context: "summary count delta (before)",
            })?;
            let ai = i64::try_from(a).map_err(|_| CoreError::IntegerOverflow {
                context: "summary count delta (after)",
            })?;
            *slot = ai.checked_sub(bi).ok_or(CoreError::IntegerOverflow {
                context: "summary count delta (diff)",
            })?;
        }
        Ok(Self { allele_uid, delta })
    }

    /// Returns `true` when every field delta is zero.
    #[must_use]
    pub fn is_zero(&self) -> bool {
        self.delta.iter().all(|&d| d == 0)
    }
}

/// Append-only incremental summary delta for one genomic window (`O(batch)` bytes).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowSummaryDelta {
    /// Genomic window covered by this delta.
    pub window: WindowId,
    /// Snapshot sequence this delta advances from (or commits at).
    pub snapshot_seq: SnapshotSeq,
    /// Manifest generation watermarks for **only** the stripes modified by this batch.
    pub watermarks: Vec<StripeWatermark>,
    /// Per-allele signed count deltas for **only** the alleles touched by this batch.
    pub allele_deltas: Vec<AlleleCountDelta>,
    /// Optional window-wide hom-ref callable delta applied to alleles not listed in
    /// `allele_deltas` (e.g. newly added samples that were hom-ref across the window).
    pub background_ref_delta: [i64; SiteCounts::FIELDS],
}

impl WindowSummaryDelta {
    /// Creates an empty delta for `window` at `snapshot_seq`.
    #[must_use]
    pub const fn new(window: WindowId, snapshot_seq: SnapshotSeq) -> Self {
        Self {
            window,
            snapshot_seq,
            watermarks: Vec::new(),
            allele_deltas: Vec::new(),
            background_ref_delta: [0; SiteCounts::FIELDS],
        }
    }

    /// Encodes the delta segment as a CRC32-verified Zstd-compressed `WSMD` binary frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(
            64 + self
                .watermarks
                .len()
                .saturating_mul(16)
                .saturating_add(self.allele_deltas.len().saturating_mul(48)),
        );
        w.write_u16(self.window.contig.0);
        w.write_u32(self.window.window_idx);
        w.write_varint_u64(self.snapshot_seq.0);

        w.write_varint_u64(len_u64(self.watermarks.len(), "delta watermarks")?);
        let (mut prev_stripe, mut prev_gen, mut prev_lsn) = (0_u64, 0_u64, 0_u64);
        for wm in &self.watermarks {
            write_near(&mut w, u64::from(wm.stripe.0), prev_stripe);
            prev_stripe = u64::from(wm.stripe.0);
            write_near(&mut w, wm.generation, prev_gen);
            prev_gen = wm.generation;
            write_near(&mut w, wm.folded_lsn, prev_lsn);
            prev_lsn = wm.folded_lsn;
        }

        for val in self.background_ref_delta {
            write_signed_varint(&mut w, val);
        }

        w.write_varint_u64(len_u64(self.allele_deltas.len(), "delta alleles")?);
        for entry in &self.allele_deltas {
            w.write_raw(&entry.allele_uid.to_bytes());
            for val in entry.delta {
                write_signed_varint(&mut w, val);
            }
        }

        let raw = w.into_bytes();
        if raw.len() > MAX_DELTA_BYTES {
            return Err(CoreError::Codec(format!(
                "window summary delta of {} bytes exceeds encode limit {MAX_DELTA_BYTES}",
                raw.len()
            )));
        }
        let packed = zstd::bulk::compress(&raw, ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress window summary delta: {e}")))?;
        let mut body = WireWriter::with_capacity(packed.len().saturating_add(8));
        body.write_u64(len_u64(raw.len(), "delta uncompressed length")?);
        body.write_raw(&packed);
        encode_frame(MAGIC_WSUM_DELTA_V1, body.as_slice())
    }

    /// Decodes a `WSMD` binary frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_WSUM_DELTA_V1, bytes)?;
        let body = decode_frame(MAGIC_WSUM_DELTA_V1, bytes)?;
        let mut outer = WireCursor::new(body);
        let raw_len = to_usize(outer.read_u64()?, "delta uncompressed length")?;
        if raw_len > MAX_DELTA_BYTES {
            return Err(CoreError::Codec(format!(
                "window summary delta of {raw_len} bytes exceeds limit {MAX_DELTA_BYTES}"
            )));
        }
        let packed = outer.read_slice(outer.remaining())?;
        let raw = zstd::bulk::decompress(packed, raw_len)
            .map_err(|e| CoreError::Codec(format!("decompress window summary delta: {e}")))?;

        let mut r = WireCursor::new(&raw);
        let window = WindowId {
            contig: ContigId(r.read_u16()?),
            window_idx: r.read_u32()?,
        };
        let snapshot_seq = SnapshotSeq(r.read_varint_u64()?);

        let wm_count = to_usize(r.read_varint_u64()?, "delta watermarks")?;
        let mut watermarks = Vec::with_capacity(wm_count.min(4096));
        let (mut stripe, mut generation, mut folded_lsn) = (0_u64, 0_u64, 0_u64);
        for _ in 0..wm_count {
            stripe = read_near(&mut r, stripe)?;
            generation = read_near(&mut r, generation)?;
            folded_lsn = read_near(&mut r, folded_lsn)?;
            let stripe_id = SubjectStripeId(
                u32::try_from(stripe)
                    .map_err(|_| CoreError::Codec("delta stripe id overflow".to_owned()))?,
            );
            watermarks.push(StripeWatermark {
                stripe: stripe_id,
                generation,
                folded_lsn,
            });
        }

        let mut background_ref_delta = [0_i64; SiteCounts::FIELDS];
        for slot in &mut background_ref_delta {
            *slot = read_signed_varint(&mut r)?;
        }

        let allele_count = to_usize(r.read_varint_u64()?, "delta alleles")?;
        let mut allele_deltas = Vec::with_capacity(allele_count.min(4096));
        for _ in 0..allele_count {
            let uid_bytes = r.read_array::<{ AlleleUid::WIRE_LEN }>()?;
            let allele_uid = AlleleUid::from_bytes(uid_bytes)?;
            let mut delta = [0_i64; SiteCounts::FIELDS];
            for slot in &mut delta {
                *slot = read_signed_varint(&mut r)?;
            }
            allele_deltas.push(AlleleCountDelta { allele_uid, delta });
        }
        if !r.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in window summary delta".to_owned(),
            ));
        }

        Ok(Self {
            window,
            snapshot_seq,
            watermarks,
            allele_deltas,
            background_ref_delta,
        })
    }
}

/// Materialized LSM window summary folding a base state plus bounded incremental delta runs.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LsmWindowSummary {
    /// Genomic window.
    pub window: WindowId,
    /// Latest manifest generation watermark per covered stripe.
    pub watermarks: BTreeMap<SubjectStripeId, (u64, u64)>,
    /// Folded exact per-allele [`SiteCounts`] with freshly computed `hwe_mid_p`.
    pub counts: BTreeMap<AlleleUid, SiteCounts>,
    /// Highest applied delta snapshot sequence (enforces monotonic replay / retry dedup).
    pub last_snapshot_seq: u64,
    /// Cumulative background reference-only callable delta across all prior deltas/checkpoints,
    /// applied as baseline whenever a new allele is introduced in a subsequent delta.
    pub cumulative_background_ref: [i64; SiteCounts::FIELDS],
    /// Number of uncompacted delta segments folded into this state.
    pub uncompacted_deltas: usize,
    /// Compaction threshold (`uncompacted_deltas >= max_deltas` triggers compaction).
    pub max_deltas: usize,
}

impl LsmWindowSummary {
    /// Creates an empty LSM window summary for `window`.
    #[must_use]
    pub const fn new(window: WindowId) -> Self {
        Self {
            window,
            watermarks: BTreeMap::new(),
            counts: BTreeMap::new(),
            last_snapshot_seq: 0,
            cumulative_background_ref: [0; SiteCounts::FIELDS],
            uncompacted_deltas: 0,
            max_deltas: DEFAULT_MAX_SUMMARY_DELTAS,
        }
    }

    /// Initializes an LSM summary from a pre-existing base allele map and stripe watermarks.
    #[must_use]
    pub fn from_base(
        window: WindowId,
        watermarks: BTreeMap<SubjectStripeId, (u64, u64)>,
        counts: BTreeMap<AlleleUid, SiteCounts>,
    ) -> Self {
        Self {
            window,
            watermarks,
            counts,
            last_snapshot_seq: 0,
            cumulative_background_ref: [0; SiteCounts::FIELDS],
            uncompacted_deltas: 0,
            max_deltas: DEFAULT_MAX_SUMMARY_DELTAS,
        }
    }

    /// Returns `true` when every stripe's `(generation, folded_lsn)` matches the current catalog
    /// watermarks.
    #[must_use]
    pub fn matches_watermarks<'a>(
        &self,
        current: impl IntoIterator<Item = (SubjectStripeId, (u64, u64))> + 'a,
    ) -> bool {
        let mut seen = 0_usize;
        for (stripe, wm) in current {
            if self.watermarks.get(&stripe).copied() != Some(wm) {
                return false;
            }
            seen = seen.saturating_add(1);
        }
        seen == self.watermarks.len()
    }

    /// Folds one [`WindowSummaryDelta`] onto this summary in place, verifying window identity,
    /// rejecting duplicate alleles within a single delta, enforcing monotonic watermarks (and
    /// deduplicating already-applied snapshot sequences), propagating cumulative background
    /// reference counts to newly introduced alleles, and preventing negative underflow.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on window mismatch, duplicate alleles, regressing watermarks,
    /// or count underflow.
    pub fn apply_delta(&mut self, delta: &WindowSummaryDelta) -> Result<(), CoreError> {
        if delta.window != self.window {
            return Err(CoreError::Codec(format!(
                "delta for window {:?} cannot apply to {:?}",
                delta.window, self.window
            )));
        }
        let mut seen_uids = std::collections::BTreeSet::new();
        for entry in &delta.allele_deltas {
            if !seen_uids.insert(entry.allele_uid) {
                return Err(CoreError::Codec(format!(
                    "duplicate allele {:?} inside single window summary delta",
                    entry.allele_uid
                )));
            }
        }
        if self.last_snapshot_seq > 0 && delta.snapshot_seq.0 <= self.last_snapshot_seq {
            if delta.watermarks.is_empty() {
                if delta.snapshot_seq.0 == self.last_snapshot_seq
                    && delta.allele_deltas.is_empty()
                    && delta.background_ref_delta.iter().all(|&d| d == 0)
                {
                    return Ok(());
                }
                return Err(CoreError::Codec(format!(
                    "non-monotonic empty-watermark delta snapshot_seq {} <= {}",
                    delta.snapshot_seq.0, self.last_snapshot_seq
                )));
            }
            let all_covered = delta.watermarks.iter().all(|wm| {
                self.watermarks
                    .get(&wm.stripe)
                    .is_some_and(|&cur| (wm.generation, wm.folded_lsn) <= cur)
            });
            if all_covered {
                return Ok(());
            }
            return Err(CoreError::Codec(format!(
                "non-monotonic delta snapshot_seq {} <= {}",
                delta.snapshot_seq.0, self.last_snapshot_seq
            )));
        }
        for wm in &delta.watermarks {
            if let Some(&cur) = self.watermarks.get(&wm.stripe)
                && (wm.generation, wm.folded_lsn) < cur
            {
                return Err(CoreError::Codec(format!(
                    "regressing stripe watermark for {:?}: ({}, {}) < ({}, {})",
                    wm.stripe, wm.generation, wm.folded_lsn, cur.0, cur.1
                )));
            }
        }
        for wm in &delta.watermarks {
            self.watermarks
                .insert(wm.stripe, (wm.generation, wm.folded_lsn));
        }

        let has_bg = delta.background_ref_delta.iter().any(|&d| d != 0);
        let zero = SiteCounts::new([0; SiteCounts::FIELDS], hwe_mid_p(0, 0, 0));
        let bg_baseline = apply_signed_delta(zero, self.cumulative_background_ref)?;
        if has_bg {
            let mut touched: BTreeMap<AlleleUid, [i64; SiteCounts::FIELDS]> = BTreeMap::new();
            for entry in &delta.allele_deltas {
                touched.insert(entry.allele_uid, entry.delta);
            }
            for (uid, site) in &mut self.counts {
                let adj = touched.remove(uid).unwrap_or(delta.background_ref_delta);
                *site = apply_signed_delta(*site, adj)?;
            }
            for (uid, adj) in touched {
                self.counts
                    .insert(uid, apply_signed_delta(bg_baseline, adj)?);
            }
        } else {
            for entry in &delta.allele_deltas {
                let current = self
                    .counts
                    .get(&entry.allele_uid)
                    .copied()
                    .unwrap_or(bg_baseline);
                let next = apply_signed_delta(current, entry.delta)?;
                self.counts.insert(entry.allele_uid, next);
            }
        }
        for (acc, d) in self
            .cumulative_background_ref
            .iter_mut()
            .zip(delta.background_ref_delta)
        {
            *acc = acc
                .checked_add(d)
                .ok_or_else(|| CoreError::Codec("background_ref_delta overflow".to_owned()))?;
        }
        self.last_snapshot_seq = self.last_snapshot_seq.max(delta.snapshot_seq.0);
        self.uncompacted_deltas = self.uncompacted_deltas.saturating_add(1);
        Ok(())
    }

    /// Returns `true` when the uncompacted delta chain reached [`Self::max_deltas`].
    #[must_use]
    pub const fn needs_compaction(&self) -> bool {
        self.uncompacted_deltas >= self.max_deltas
    }

    /// Compacts all folded deltas into a single base checkpoint [`WindowSummaryDelta`] representing
    /// the full current window counts, watermarks, and cumulative background ref baseline,
    /// resetting `uncompacted_deltas` to `0`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if any count exceeds `i64::MAX`.
    pub fn compact_to_checkpoint(
        &mut self,
        snapshot_seq: SnapshotSeq,
    ) -> Result<WindowSummaryDelta, CoreError> {
        let mut out = WindowSummaryDelta::new(self.window, snapshot_seq);
        out.background_ref_delta = self.cumulative_background_ref;
        out.watermarks = self
            .watermarks
            .iter()
            .map(|(&stripe, &(generation, folded_lsn))| StripeWatermark {
                stripe,
                generation,
                folded_lsn,
            })
            .collect();
        for (&uid, site) in &self.counts {
            let delta = AlleleCountDelta::from_counts(uid, [0; SiteCounts::FIELDS], site.counts())?;
            out.allele_deltas.push(delta);
        }
        self.uncompacted_deltas = 0;
        Ok(out)
    }
}

fn apply_signed_delta(
    current: SiteCounts,
    delta: [i64; SiteCounts::FIELDS],
) -> Result<SiteCounts, CoreError> {
    let mut next = current.counts();
    for (slot, d) in next.iter_mut().zip(delta) {
        if d >= 0 {
            *slot = slot
                .checked_add(d.cast_unsigned())
                .ok_or(CoreError::IntegerOverflow {
                    context: "LSM summary count addition",
                })?;
        } else {
            let sub = d.unsigned_abs();
            *slot = slot.checked_sub(sub).ok_or_else(|| {
                CoreError::Codec(format!("LSM summary count underflow: {slot} - {sub}"))
            })?;
        }
    }
    let tmp = SiteCounts::new(next, 0.0);
    let [hom_ref, het, hom_alt] = tmp.hwe;
    Ok(SiteCounts::new(next, hwe_mid_p(hom_ref, het, hom_alt)))
}

fn write_signed_varint(w: &mut WireWriter, value: i64) {
    let zigzag = ((value << 1) ^ (value >> 63)).cast_unsigned();
    w.write_varint_u64(zigzag);
}

fn read_signed_varint(r: &mut WireCursor<'_>) -> Result<i64, CoreError> {
    let coded = r.read_varint_u64()?;
    Ok(((coded >> 1) ^ (coded & 1).wrapping_neg()).cast_signed())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{AllelePayload, CoordSystemDigest, LocusAnchor};

    use super::*;

    fn test_uid(pos: u32) -> AlleleUid {
        AlleleUid::compute(
            CoordSystemDigest::from_descriptor("GRCh38"),
            &LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: pos,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            },
        )
    }

    #[test]
    fn delta_chain_supports_add_erase_and_compaction_with_exact_hwe() {
        let win = WindowId {
            contig: ContigId(1),
            window_idx: 0,
        };
        let a1 = test_uid(100);
        let a2 = test_uid(200);

        // Batch 1 (stripe 0): 100 diploid samples, a1 has 2 het, 98 hom-ref; a2 has 1 hom-alt, 99 hom-ref.
        let mut d1 = WindowSummaryDelta::new(win, SnapshotSeq(1));
        d1.watermarks.push(StripeWatermark {
            stripe: SubjectStripeId(0),
            generation: 1,
            folded_lsn: 10,
        });
        let c1 = SiteCounts::new([2, 2, 200, 0, 200, 0, 0, 98, 2, 0], 1.0);
        let c2 = SiteCounts::new([2, 1, 200, 0, 200, 1, 0, 99, 0, 1], 1.0);
        d1.allele_deltas
            .push(AlleleCountDelta::from_counts(a1, [0; SiteCounts::FIELDS], c1.counts()).unwrap());
        d1.allele_deltas
            .push(AlleleCountDelta::from_counts(a2, [0; SiteCounts::FIELDS], c2.counts()).unwrap());

        // Wire roundtrip.
        let encoded = d1.encode().unwrap();
        let d1_dec = WindowSummaryDelta::decode(&encoded).unwrap();
        assert_eq!(d1_dec, d1);

        // Batch 2 (stripe 1): 50 diploid samples all hom-ref at a2, 1 het at a1.
        let mut d2 = WindowSummaryDelta::new(win, SnapshotSeq(2));
        d2.watermarks.push(StripeWatermark {
            stripe: SubjectStripeId(1),
            generation: 1,
            folded_lsn: 20,
        });
        d2.background_ref_delta = [0, 0, 100, 0, 100, 0, 0, 50, 0, 0];
        d2.allele_deltas.push(AlleleCountDelta {
            allele_uid: a1,
            delta: [1, 1, 100, 0, 100, 0, 0, 49, 1, 0],
        });

        // Batch 3 (GDPR erasure of 1 het carrier of a1 from stripe 0).
        let mut d3 = WindowSummaryDelta::new(win, SnapshotSeq(3));
        d3.watermarks.push(StripeWatermark {
            stripe: SubjectStripeId(0),
            generation: 2,
            folded_lsn: 30,
        });
        d3.allele_deltas.push(AlleleCountDelta {
            allele_uid: a1,
            delta: [-1, -1, -2, 0, -2, 0, 0, 0, -1, 0],
        });

        let mut lsm = LsmWindowSummary::new(win);
        lsm.max_deltas = 3;
        lsm.apply_delta(&d1_dec).unwrap();
        lsm.apply_delta(&d2).unwrap();
        assert!(!lsm.needs_compaction());
        lsm.apply_delta(&d3).unwrap();
        assert!(lsm.needs_compaction());

        let s1 = lsm.counts.get(&a1).unwrap();
        assert_eq!(s1.ac, 2);
        assert_eq!(s1.an(), 298);
        assert_eq!(s1.hwe, [147, 2, 0]);
        assert!((s1.hwe_mid_p - hwe_mid_p(147, 2, 0)).abs() < 1e-12);

        let s2 = lsm.counts.get(&a2).unwrap();
        assert_eq!(s2.ac, 2);
        assert_eq!(s2.an(), 300);
        assert_eq!(s2.hwe, [149, 0, 1]);

        let ckpt = lsm.compact_to_checkpoint(SnapshotSeq(3)).unwrap();
        assert!(!lsm.needs_compaction());
        let mut rebuilt = LsmWindowSummary::new(win);
        rebuilt.apply_delta(&ckpt).unwrap();
        assert_eq!(rebuilt.counts, lsm.counts);
        assert_eq!(rebuilt.watermarks, lsm.watermarks);
    }
}
