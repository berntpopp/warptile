//! Thread-local exact-key cache for [`AlleleUid::compute`] eliminating redundant SHA-512 hashing.
//!
//! Multi-sample cohort ingestion and decoding visit the same genomic variants across thousands of
//! samples on each worker thread. This module caches `(coord_system, anchor, payload) -> vrs_digest`
//! using exact full-key equality checks (zero false positives) for:
//!
//! - Linear SNVs (`ref_len == 1`, single `ACGT` substitution): 2-way set-associative table of
//!   `65_536` sets (`131_072` entries, about `5 MiB` per thread, lazily allocated on first use).
//! - Short linear indels/MNVs (`ref_bases.len() + alt_bases.len() <= 32`): direct-mapped table of
//!   `16_384` entries (`~1.2 MiB` per thread).
//!
//! All other anchor/payload variants fall back directly to [`AlleleUid::compute`].

use std::cell::RefCell;

use warptile_core::{AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor};

use crate::record_codec::payload_snv_code;

const SNV_SETS: usize = 65_536;
const SNV_SET_MASK: u64 = (SNV_SETS as u64) - 1;
const INDEL_SLOTS: usize = 16_384;
const INDEL_SLOT_MASK: u64 = (INDEL_SLOTS as u64) - 1;
const MAX_INLINE_BASES: usize = 32;
const MAX_INTERNED_COORDS: usize = 255;

/// Thread-local [`AlleleUid`] cache hit/miss counters for diagnostics and benchmarking.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct UidCacheStats {
    /// Number of cache lookups satisfied without SHA-512 recomputation.
    pub hits: u64,
    /// Number of cache misses (including uncacheable anchor/payload kinds) that computed SHA-512.
    pub misses: u64,
}

#[derive(Clone, Copy, Default)]
struct SnvEntry {
    /// `0` = empty; otherwise `(coord_slot << 56) | (contig << 40) | (pos << 8) | snv_code`.
    key: u64,
    digest: [u8; 24],
}

#[derive(Clone, Copy, Default)]
struct SnvSet {
    ways: [SnvEntry; 2],
    next_victim: u8,
}

#[derive(Clone, Copy)]
struct IndelEntry {
    /// `0` = empty; `1..=255` = interned coordinate system slot.
    coord_slot: u8,
    ref_b_len: u8,
    alt_b_len: u8,
    contig: u16,
    pos_0based: u32,
    ref_len: u32,
    bases: [u8; MAX_INLINE_BASES],
    digest: [u8; 24],
}

impl Default for IndelEntry {
    fn default() -> Self {
        Self {
            coord_slot: 0,
            ref_b_len: 0,
            alt_b_len: 0,
            contig: 0,
            pos_0based: 0,
            ref_len: 0,
            bases: [0; MAX_INLINE_BASES],
            digest: [0; 24],
        }
    }
}

struct UidCache {
    coords: Vec<CoordSystemDigest>,
    snv_sets: Vec<SnvSet>,
    indels: Vec<IndelEntry>,
    stats: UidCacheStats,
}

impl UidCache {
    fn new() -> Self {
        Self {
            coords: Vec::with_capacity(4),
            snv_sets: vec![SnvSet::default(); SNV_SETS],
            indels: vec![IndelEntry::default(); INDEL_SLOTS],
            stats: UidCacheStats::default(),
        }
    }

    fn intern_coord(&mut self, coord: CoordSystemDigest) -> Option<u8> {
        for (idx, existing) in self.coords.iter().enumerate() {
            if *existing == coord {
                return u8::try_from(idx.saturating_add(1)).ok();
            }
        }
        if self.coords.len() >= MAX_INTERNED_COORDS {
            return None;
        }
        self.coords.push(coord);
        u8::try_from(self.coords.len()).ok()
    }

    fn lookup_or_compute(
        &mut self,
        coord_system: CoordSystemDigest,
        anchor: &LocusAnchor,
        payload: &AllelePayload,
    ) -> AlleleUid {
        if let LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } = *anchor
        {
            if ref_len == 1
                && let Some(code) = payload_snv_code(payload)
                && let Some(coord_slot) = self.intern_coord(coord_system)
            {
                return self.lookup_or_compute_snv(
                    coord_system,
                    coord_slot,
                    contig,
                    pos_0based,
                    code,
                    anchor,
                    payload,
                );
            }
            if let AllelePayload::LinearAlt {
                ref_bases,
                alt_bases,
            } = payload
                && ref_bases.len().saturating_add(alt_bases.len()) <= MAX_INLINE_BASES
                && let Some(coord_slot) = self.intern_coord(coord_system)
            {
                return self.lookup_or_compute_indel(
                    coord_system,
                    coord_slot,
                    contig,
                    pos_0based,
                    ref_len,
                    ref_bases,
                    alt_bases,
                    anchor,
                    payload,
                );
            }
        }
        self.stats.misses = self.stats.misses.saturating_add(1);
        AlleleUid::compute(coord_system, anchor, payload)
    }

    #[allow(clippy::too_many_arguments)]
    fn lookup_or_compute_snv(
        &mut self,
        coord_system: CoordSystemDigest,
        coord_slot: u8,
        contig: ContigId,
        pos_0based: u32,
        snv_code: u8,
        anchor: &LocusAnchor,
        payload: &AllelePayload,
    ) -> AlleleUid {
        let key = (u64::from(coord_slot) << 56)
            | (u64::from(contig.0) << 40)
            | (u64::from(pos_0based) << 8)
            | u64::from(snv_code);
        let set_idx = hash_index(key, SNV_SET_MASK);
        if let Some(set) = self.snv_sets.get_mut(set_idx) {
            if set.ways[0].key == key {
                self.stats.hits = self.stats.hits.saturating_add(1);
                set.next_victim = 1;
                return AlleleUid {
                    coord_system,
                    anchor_sort_key: anchor.sort_key(),
                    vrs_digest: set.ways[0].digest,
                };
            }
            if set.ways[1].key == key {
                self.stats.hits = self.stats.hits.saturating_add(1);
                set.next_victim = 0;
                return AlleleUid {
                    coord_system,
                    anchor_sort_key: anchor.sort_key(),
                    vrs_digest: set.ways[1].digest,
                };
            }
            self.stats.misses = self.stats.misses.saturating_add(1);
            let computed = AlleleUid::compute(coord_system, anchor, payload);
            let victim = usize::from(set.next_victim & 1);
            if let Some(slot) = set.ways.get_mut(victim) {
                *slot = SnvEntry {
                    key,
                    digest: computed.vrs_digest,
                };
            }
            set.next_victim ^= 1;
            return computed;
        }
        self.stats.misses = self.stats.misses.saturating_add(1);
        AlleleUid::compute(coord_system, anchor, payload)
    }

    #[allow(clippy::too_many_arguments)]
    fn lookup_or_compute_indel(
        &mut self,
        coord_system: CoordSystemDigest,
        coord_slot: u8,
        contig: ContigId,
        pos_0based: u32,
        ref_len: u32,
        ref_bases: &[u8],
        alt_bases: &[u8],
        anchor: &LocusAnchor,
        payload: &AllelePayload,
    ) -> AlleleUid {
        let Ok(ref_b_len) = u8::try_from(ref_bases.len()) else {
            self.stats.misses = self.stats.misses.saturating_add(1);
            return AlleleUid::compute(coord_system, anchor, payload);
        };
        let Ok(alt_b_len) = u8::try_from(alt_bases.len()) else {
            self.stats.misses = self.stats.misses.saturating_add(1);
            return AlleleUid::compute(coord_system, anchor, payload);
        };
        let slot_idx = hash_indel(
            coord_slot, contig.0, pos_0based, ref_len, ref_bases, alt_bases,
        );
        if let Some(entry) = self.indels.get_mut(slot_idx) {
            let total = ref_bases.len().saturating_add(alt_bases.len());
            if entry.coord_slot == coord_slot
                && entry.contig == contig.0
                && entry.pos_0based == pos_0based
                && entry.ref_len == ref_len
                && entry.ref_b_len == ref_b_len
                && entry.alt_b_len == alt_b_len
                && entry.bases.get(..ref_bases.len()) == Some(ref_bases)
                && entry.bases.get(ref_bases.len()..total) == Some(alt_bases)
            {
                self.stats.hits = self.stats.hits.saturating_add(1);
                return AlleleUid {
                    coord_system,
                    anchor_sort_key: anchor.sort_key(),
                    vrs_digest: entry.digest,
                };
            }
            self.stats.misses = self.stats.misses.saturating_add(1);
            let computed = AlleleUid::compute(coord_system, anchor, payload);
            entry.coord_slot = coord_slot;
            entry.ref_b_len = ref_b_len;
            entry.alt_b_len = alt_b_len;
            entry.contig = contig.0;
            entry.pos_0based = pos_0based;
            entry.ref_len = ref_len;
            if let Some(dst) = entry.bases.get_mut(..ref_bases.len()) {
                dst.copy_from_slice(ref_bases);
            }
            if let Some(dst) = entry.bases.get_mut(ref_bases.len()..total) {
                dst.copy_from_slice(alt_bases);
            }
            entry.digest = computed.vrs_digest;
            return computed;
        }
        self.stats.misses = self.stats.misses.saturating_add(1);
        AlleleUid::compute(coord_system, anchor, payload)
    }
}

fn hash_index(key: u64, mask: u64) -> usize {
    let mixed = key
        .wrapping_mul(0x9E37_79B9_7F4A_7C15)
        .rotate_right(27)
        .wrapping_mul(0xBF58_476D_1CE4_E5B9);
    usize::try_from((mixed >> 32) & mask).unwrap_or(0)
}

fn hash_indel(
    coord_slot: u8,
    contig: u16,
    pos_0based: u32,
    ref_len: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
) -> usize {
    let mut h = (u64::from(coord_slot) << 48)
        | (u64::from(contig) << 32)
        | u64::from(pos_0based) ^ (u64::from(ref_len).rotate_left(17));
    for &b in ref_bases {
        h = (h ^ u64::from(b)).wrapping_mul(0x100_0000_01B3);
    }
    h ^= 0xFF;
    for &b in alt_bases {
        h = (h ^ u64::from(b)).wrapping_mul(0x100_0000_01B3);
    }
    hash_index(h, INDEL_SLOT_MASK)
}

thread_local! {
    static UID_CACHE: RefCell<Option<Box<UidCache>>> = const { RefCell::new(None) };
}

/// Computes the canonical [`AlleleUid`] using the thread-local exact-key cache.
#[must_use]
pub(crate) fn compute_allele_uid_cached(
    coord_system: CoordSystemDigest,
    anchor: &LocusAnchor,
    payload: &AllelePayload,
) -> AlleleUid {
    UID_CACHE.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            let cache = guard.get_or_insert_with(|| Box::new(UidCache::new()));
            return cache.lookup_or_compute(coord_system, anchor, payload);
        }
        AlleleUid::compute(coord_system, anchor, payload)
    })
}

/// Returns `true` iff `uid` exactly equals `AlleleUid::compute(uid.coord_system, anchor, payload)`.
#[must_use]
pub(crate) fn is_canonical_uid_cached(
    uid: AlleleUid,
    anchor: &LocusAnchor,
    payload: &AllelePayload,
) -> bool {
    if uid.anchor_sort_key != anchor.sort_key() {
        return false;
    }
    compute_allele_uid_cached(uid.coord_system, anchor, payload).vrs_digest == uid.vrs_digest
}

/// Returns hit/miss statistics for the calling thread's [`AlleleUid`] cache.
#[must_use]
pub fn thread_uid_cache_stats() -> UidCacheStats {
    UID_CACHE.with(|cell| {
        cell.try_borrow()
            .ok()
            .and_then(|guard| guard.as_ref().map(|c| c.stats))
            .unwrap_or_default()
    })
}

/// Resets the calling thread's [`AlleleUid`] cache statistics (preserving cached entries).
pub fn reset_thread_uid_cache_stats() {
    UID_CACHE.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut()
            && let Some(cache) = guard.as_mut()
        {
            cache.stats = UidCacheStats::default();
        }
    });
}

#[cfg(test)]
mod tests {
    use warptile_core::{AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor};

    use super::{
        compute_allele_uid_cached, is_canonical_uid_cached, reset_thread_uid_cache_stats,
        thread_uid_cache_stats,
    };

    #[test]
    fn uid_cache_is_exact_and_hits_across_samples() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 12_345,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: vec![b'A'],
            alt_bases: vec![b'G'],
        };
        let exact = AlleleUid::compute(coord, &anchor, &payload);
        let _ = compute_allele_uid_cached(coord, &anchor, &payload);
        reset_thread_uid_cache_stats();

        for _ in 0..100 {
            assert_eq!(compute_allele_uid_cached(coord, &anchor, &payload), exact);
            assert!(is_canonical_uid_cached(exact, &anchor, &payload));
        }
        let stats = thread_uid_cache_stats();
        assert_eq!(stats.hits, 200);
        assert_eq!(stats.misses, 0);

        // Tampered digest or sort key must never match.
        let mut bad_digest = exact;
        bad_digest.vrs_digest[0] ^= 0x01;
        assert!(!is_canonical_uid_cached(bad_digest, &anchor, &payload));
        let mut bad_sort = exact;
        bad_sort.anchor_sort_key[0] ^= 0x01;
        assert!(!is_canonical_uid_cached(bad_sort, &anchor, &payload));

        // Short indel also caches exactly.
        let del_anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 20_000,
            ref_len: 4,
        };
        let del_payload = AllelePayload::LinearAlt {
            ref_bases: b"ACGT".to_vec(),
            alt_bases: b"A".to_vec(),
        };
        let del_exact = AlleleUid::compute(coord, &del_anchor, &del_payload);
        assert_eq!(
            compute_allele_uid_cached(coord, &del_anchor, &del_payload),
            del_exact
        );
        reset_thread_uid_cache_stats();
        assert_eq!(
            compute_allele_uid_cached(coord, &del_anchor, &del_payload),
            del_exact
        );
        assert_eq!(thread_uid_cache_stats().hits, 1);
    }
}
