//! Zero-overhead identity hasher for 64-byte [`AlleleUid`] keys whose `vrs_digest` field already
//! holds SHA-512t24u uniform random bits, avoiding SipHash-1-3 overhead on hot allele tables.

use std::collections::{HashMap, HashSet};
use std::hash::{BuildHasher, Hasher};

use crate::allele::AlleleUid;

/// Fast [`Hasher`] extracting 64 pre-mixed bits from [`AlleleUid`] payloads (or mixing shorter
/// slices via `SplitMix64`) without cryptographic `SipHash` overhead.
#[derive(Debug, Default, Clone, Copy)]
pub struct AlleleUidHasher {
    state: u64,
}

impl AlleleUidHasher {
    #[inline]
    fn mix(mut x: u64) -> u64 {
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        x ^ (x >> 31)
    }
}

impl Hasher for AlleleUidHasher {
    #[inline]
    fn finish(&self) -> u64 {
        self.state
    }

    #[inline]
    fn write(&mut self, bytes: &[u8]) {
        // `AlleleUid::hash` writes `coord_system (24 B)`, `anchor_sort_key (16 B)`,
        // then `vrs_digest (24 B)`. Taking the first 8 bytes of any >= 8-byte slice and
        // XOR-folding mixes both anchor and SHA-512t24u digest in ~2 cycles.
        if let Some(head) = bytes.get(..8)
            && let Ok(arr) = <[u8; 8]>::try_from(head)
        {
            self.state = self.state.rotate_left(17) ^ u64::from_le_bytes(arr);
            if let Some(tail) = bytes.get(bytes.len().saturating_sub(8)..)
                && let Ok(tarr) = <[u8; 8]>::try_from(tail)
            {
                self.state = self.state.rotate_left(13) ^ u64::from_le_bytes(tarr);
            }
            return;
        }
        let mut acc = self.state;
        for &b in bytes {
            acc = acc.wrapping_mul(0x0100_0000_01b3) ^ u64::from(b);
        }
        self.state = Self::mix(acc);
    }

    #[inline]
    fn write_u64(&mut self, i: u64) {
        self.state = self.state.rotate_left(19) ^ Self::mix(i);
    }
}

/// [`BuildHasher`] producing [`AlleleUidHasher`] instances.
#[derive(Debug, Default, Clone, Copy)]
pub struct AlleleUidBuildHasher;

impl BuildHasher for AlleleUidBuildHasher {
    type Hasher = AlleleUidHasher;

    #[inline]
    fn build_hasher(&self) -> Self::Hasher {
        AlleleUidHasher::default()
    }
}

/// Fast `HashMap` keyed by [`AlleleUid`] using [`AlleleUidBuildHasher`].
pub type AlleleUidHashMap<V> = HashMap<AlleleUid, V, AlleleUidBuildHasher>;

/// Fast `HashSet` of [`AlleleUid`] using [`AlleleUidBuildHasher`].
pub type AlleleUidHashSet = HashSet<AlleleUid, AlleleUidBuildHasher>;

#[cfg(test)]
mod tests {
    use std::hash::{BuildHasher as _, Hash as _};

    use super::{AlleleUidBuildHasher, AlleleUidHashMap, AlleleUidHashSet};
    use crate::{AllelePayload, AlleleUid, ContigId, CoordSystemDigest, LocusAnchor};

    #[test]
    fn allele_uid_fast_hash_is_deterministic_and_distributes() {
        let cs = CoordSystemDigest::from_descriptor("GRCh38");
        let bh = AlleleUidBuildHasher;
        let mut set = AlleleUidHashSet::default();
        let mut map = AlleleUidHashMap::default();
        for pos in 0_u32..512 {
            let uid = AlleleUid::compute(
                cs,
                &LocusAnchor::Linear {
                    contig: ContigId(1),
                    pos_0based: pos,
                    ref_len: 1,
                },
                &AllelePayload::LinearAlt {
                    ref_bases: b"A".to_vec(),
                    alt_bases: b"G".to_vec(),
                },
            );
            let h1 = bh.hash_one(uid);
            let mut h = bh.build_hasher();
            uid.hash(&mut h);
            assert_eq!(h1, std::hash::Hasher::finish(&h));
            assert!(set.insert(uid));
            map.insert(uid, pos);
        }
        assert_eq!(set.len(), 512);
        assert_eq!(map.len(), 512);
    }
}
