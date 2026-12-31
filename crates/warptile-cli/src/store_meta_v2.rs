//! Compact v2 binary sidecar codec (`alleles.wmeta`) for [`CohortVariantSite`]s. Files are now
//! written as v3, whose blocks hold the same payload, see [`crate::store_sites`].
//!
//! Layout (`MAGIC_ALLELES_WMETA_V2 = b"WMTA\x02\x00\x00\x00"`):
//! - Envelope (24 bytes): `magic[8] | entry_count(u32) | uncompressed_len(u32) |
//!   compressed_len(u32) | payload_crc32(u32)`.
//! - Body (when `entry_count > 0`): Zstd (level 3) frame decompressing to:
//!   - `coord_table_count(varint) | coord_digests[coord_table_count * 24]`
//!   - `entry_count` delta-encoded records sorted by `(contig_id, pos_0based, allele_uid)`:
//!     `contig_delta(varint) | pos_delta(varint) | flags(u8) | uid_field |
//!      ref_bases(varint_bytes) | alt_bases(varint_bytes) | [record_id(varint_bytes)]`.
//!   - `flags`:
//!     - bit 0 (`FLAG_COMPUTED_UID = 0x01`): `uid_field` is `coord_idx(varint)` and the 40-byte
//!       `anchor_sort_key + vrs_digest` is omitted and recomputed via [`AlleleUid::compute`]
//!       (in parallel with `rayon` when `entry_count >= 1024`).
//!     - bit 1 (`FLAG_HAS_RECORD_ID = 0x02`): `record_id` follows `alt_bases`.
//!     - bits 4..=7: [`VariantClass`] tag (`0..=5`).
//!   - When `FLAG_COMPUTED_UID` is cleared, `uid_field` stores the full 64-byte [`AlleleUid`]
//!     losslessly for non-canonical, structural, repeat, or custom alleles.

use rayon::prelude::*;
use warptile_catalog::allele_linear_locus;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor, VariantClass,
};
use warptile_io::CohortVariantSite;

#[cfg(test)]
use crate::store_meta_bin::ALLELES_WMETA_ZSTD_LEVEL;
use crate::store_meta_bin::{
    read_varint_bytes, variant_class_from_u8, variant_class_to_u8, write_varint_bytes,
};

/// Binary format version byte for `alleles.wmeta` v2.
pub const ALLELES_BIN_VERSION_V2: u8 = 2;

/// Magic header for compact v2 Zstd-compressed `alleles.wmeta` sidecar files.
pub const MAGIC_ALLELES_WMETA_V2: [u8; 8] =
    [b'W', b'M', b'T', b'A', ALLELES_BIN_VERSION_V2, 0, 0, 0];

const FLAG_COMPUTED_UID: u8 = 0x01;
const FLAG_HAS_RECORD_ID: u8 = 0x02;
const FLAG_HAS_SVLEN: u8 = 0x04;
const RESERVED_FLAGS_MASK: u8 = 0x08;
const VARIANT_CLASS_SHIFT: u8 = 4;
const PARALLEL_UID_THRESHOLD: usize = 1024;

enum PendingUid {
    Computed(CoordSystemDigest),
    Exact(AlleleUid),
}

/// One decoded record whose identifier is not computed yet.
pub(crate) struct PendingSite<'a> {
    contig: ContigId,
    pub(crate) pos_0based: u32,
    pub(crate) ref_bases: &'a [u8],
    pub(crate) alt_bases: &'a [u8],
    uid: PendingUid,
    variant_class: VariantClass,
    record_id: Option<&'a str>,
    pub(crate) svlen: Option<i32>,
}

impl PendingSite<'_> {
    /// The reference bases that a symbolic allele spans; `None` for other alleles.
    pub(crate) fn symbolic_span(&self) -> Option<u32> {
        let PendingUid::Exact(uid) = &self.uid else {
            return None;
        };
        let (_, _, span) = allele_linear_locus(uid)?;
        self.alt_bases.starts_with(b"<").then_some(span)
    }

    /// Whether the identifier follows from the alleles.
    pub(crate) const fn is_computed(&self) -> bool {
        matches!(self.uid, PendingUid::Computed(_))
    }

    /// Returns whether this site matches `(ref_bases, alt_bases, symbolic_span, svlen)` (`#86.3`).
    pub(crate) fn matches_key(
        &self,
        ref_bases: &[u8],
        alt_bases: &[u8],
        span: Option<u32>,
        svlen: Option<i32>,
    ) -> bool {
        self.ref_bases == ref_bases
            && self.alt_bases == alt_bases
            && self.symbolic_span() == span
            && (svlen.is_none() || self.svlen.is_none() || self.svlen == svlen)
    }
}

/// The places of an allele in `sites` (ascending by position). Without `svlen` these can be several
/// `<INS>` of one position, whose lengths differ.
pub(crate) fn find_pending_sites<'a>(
    sites: &'a [PendingSite<'_>],
    (pos, ref_bases, alt_bases, span): (u32, &'a [u8], &'a [u8], Option<u32>),
    svlen: Option<i32>,
) -> impl Iterator<Item = usize> + 'a {
    let first = sites.partition_point(|s| s.pos_0based < pos);
    let here = sites.iter().enumerate().skip(first);
    here.take_while(move |(_, s)| s.pos_0based == pos)
        .filter(move |(_, s)| s.matches_key(ref_bases, alt_bases, span, svlen))
        .map(|(at, _)| at)
}

/// Encodes `sorted_sites` (sorted by `(contig, pos_0based, allele_uid)`) into a compact v2
/// CRC32-verified, Zstd-compressed `alleles.wmeta` payload.
///
/// Canonical linear sites omit the 40-byte `anchor_sort_key + vrs_digest` and reference a
/// deduplicated `CoordSystemDigest` table at the start of the payload; non-canonical sites store
/// the full 64-byte [`AlleleUid`] losslessly.
///
/// # Errors
/// Returns [`CoreError::Codec`] if `sorted_sites` is not monotonically sorted or Zstd compression
/// fails, or [`CoreError::IntegerOverflow`] if lengths exceed `u32::MAX`.
#[cfg(test)]
pub(crate) fn encode_alleles_wmeta_v2(
    sorted_sites: &[CohortVariantSite],
) -> Result<Vec<u8>, CoreError> {
    let entry_count =
        u32::try_from(sorted_sites.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 entry_count (u32)",
        })?;
    let plain = if sorted_sites.is_empty() {
        WireWriter::with_capacity(0)
    } else {
        {
            let computed: Vec<bool> = sorted_sites.iter().map(is_canonical_linear_uid).collect();
            encode_v2_payload(sorted_sites, &computed)?
        }
    };

    let uncompressed_len = u32::try_from(plain.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta v2 uncompressed_len (u32)",
    })?;
    let payload_crc32 = plain.crc32();
    let compressed = if plain.is_empty() {
        Vec::new()
    } else {
        zstd::bulk::compress(plain.as_slice(), ALLELES_WMETA_ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress alleles.wmeta v2: {e}")))?
    };
    let compressed_len =
        u32::try_from(compressed.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 compressed_len (u32)",
        })?;

    let mut out = WireWriter::with_capacity(24_usize.saturating_add(compressed.len()));
    out.write_raw(&MAGIC_ALLELES_WMETA_V2);
    out.write_u32(entry_count);
    out.write_u32(uncompressed_len);
    out.write_u32(compressed_len);
    out.write_u32(payload_crc32);
    out.write_raw(&compressed);
    Ok(out.into_bytes())
}

/// Encodes sites as described in the module documentation. `is_computed` tells for each site
/// whether its identifier may be omitted, see [`is_canonical_linear_uid`].
pub(crate) fn encode_v2_payload(
    sorted_sites: &[CohortVariantSite],
    is_computed: &[bool],
) -> Result<WireWriter, CoreError> {
    let mut coord_table: Vec<CoordSystemDigest> = Vec::with_capacity(1);
    let mut coord_indices: Vec<Option<u64>> = Vec::with_capacity(sorted_sites.len());
    for (site, &computed) in sorted_sites.iter().zip(is_computed) {
        if computed {
            let idx = intern_coord_system(&mut coord_table, site.allele_uid.coord_system)?;
            coord_indices.push(Some(idx));
        } else {
            coord_indices.push(None);
        }
    }

    let mut plain = WireWriter::with_capacity(
        32_usize
            .saturating_add(coord_table.len().saturating_mul(24))
            .saturating_add(sorted_sites.len().saturating_mul(20)),
    );
    let coord_count = u64::try_from(coord_table.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta v2 coord_table_count (u64)",
    })?;
    plain.write_varint_u64(coord_count);
    for coord in &coord_table {
        plain.write_raw(&coord.0);
    }

    let mut prev_contig: u16 = 0;
    let mut prev_pos: u32 = 0;
    for (site, coord_idx_opt) in sorted_sites.iter().zip(coord_indices) {
        let contig_delta = site.contig.0.checked_sub(prev_contig).ok_or_else(|| {
            CoreError::Codec("alleles.wmeta v2 sites must be sorted by contig".to_owned())
        })?;
        if contig_delta > 0 {
            prev_pos = 0;
        }
        let pos_delta = site.pos_0based.checked_sub(prev_pos).ok_or_else(|| {
            CoreError::Codec("alleles.wmeta v2 sites must be sorted by pos_0based".to_owned())
        })?;

        plain.write_varint_u64(u64::from(contig_delta));
        plain.write_varint_u64(u64::from(pos_delta));

        let mut flags = variant_class_to_u8(site.variant_class) << VARIANT_CLASS_SHIFT;
        if coord_idx_opt.is_some() {
            flags |= FLAG_COMPUTED_UID;
        }
        if site.record_id.is_some() {
            flags |= FLAG_HAS_RECORD_ID;
        }
        let svlen = site.svlen.filter(|&len| len != 0);
        if svlen.is_some() {
            flags |= FLAG_HAS_SVLEN;
        }
        plain.write_u8(flags);

        if let Some(coord_idx) = coord_idx_opt {
            plain.write_varint_u64(coord_idx);
        } else {
            plain.write_raw(&site.allele_uid.to_bytes());
        }

        write_varint_bytes(&mut plain, &site.ref_bases)?;
        write_varint_bytes(&mut plain, &site.alt_bases)?;
        if let Some(ref record_id) = site.record_id {
            write_varint_bytes(&mut plain, record_id.as_bytes())?;
        }
        if let Some(len) = svlen {
            plain.write_i32(len);
        }

        prev_contig = site.contig.0;
        prev_pos = site.pos_0based;
    }

    Ok(plain)
}

/// Decodes a decompressed, CRC32-verified `alleles.wmeta` v2 payload into `CohortVariantSite`s.
///
/// Recomputes canonical linear [`AlleleUid`]s in parallel via `rayon` when `entry_count >= 1024`.
///
/// # Errors
/// Returns [`CoreError::WireEof`], [`CoreError::IntegerOverflow`], or [`CoreError::Codec`] on
/// malformed payload bytes.
pub fn decode_alleles_wmeta_v2_payload(
    plain: &[u8],
    entry_count: usize,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    let pending = decode_v2_pending(plain, entry_count)?;
    if pending.len() >= PARALLEL_UID_THRESHOLD {
        pending.par_iter().map(materialize_site).collect()
    } else {
        pending.iter().map(materialize_site).collect()
    }
}

/// Decodes the records of a v2 payload without computing identifiers.
///
/// # Errors
/// Same as [`decode_alleles_wmeta_v2_payload`].
pub(crate) fn decode_v2_pending(
    plain: &[u8],
    entry_count: usize,
) -> Result<Vec<PendingSite<'_>>, CoreError> {
    if entry_count == 0 {
        if !plain.is_empty() {
            return Err(CoreError::Codec(format!(
                "alleles.wmeta v2 has {} trailing payload bytes for 0 entries",
                plain.len()
            )));
        }
        return Ok(Vec::new());
    }

    let mut payload = WireCursor::new(plain);
    let coord_count =
        usize::try_from(payload.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 coord_table_count (usize)",
        })?;
    let mut coord_table = Vec::new();
    for _ in 0..coord_count {
        coord_table.push(CoordSystemDigest(payload.read_array::<24>()?));
    }

    let mut pending = Vec::with_capacity(entry_count.min(plain.len()));
    let mut prev_contig: u16 = 0;
    let mut prev_pos: u32 = 0;

    for _ in 0..entry_count {
        pending.push(decode_v2_pending_site(
            &mut payload,
            &coord_table,
            &mut prev_contig,
            &mut prev_pos,
        )?);
    }

    if !payload.is_eof() {
        return Err(CoreError::Codec(format!(
            "alleles.wmeta v2 has {} trailing payload bytes",
            payload.remaining()
        )));
    }
    Ok(pending)
}

fn decode_v2_pending_site<'a>(
    payload: &mut WireCursor<'a>,
    coord_table: &[CoordSystemDigest],
    prev_contig: &mut u16,
    prev_pos: &mut u32,
) -> Result<PendingSite<'a>, CoreError> {
    let contig_delta =
        u16::try_from(payload.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 contig_delta (u16)",
        })?;
    let contig_raw = prev_contig
        .checked_add(contig_delta)
        .ok_or(CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 contig_id (u16)",
        })?;
    if contig_delta > 0 {
        *prev_pos = 0;
    }
    let pos_delta =
        u32::try_from(payload.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 pos_delta (u32)",
        })?;
    let pos_0based = prev_pos
        .checked_add(pos_delta)
        .ok_or(CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 pos_0based (u32)",
        })?;

    let flags = payload.read_u8()?;
    if (flags & RESERVED_FLAGS_MASK) != 0 {
        return Err(CoreError::Codec(format!(
            "alleles.wmeta v2 unknown reserved flag bits: 0x{flags:02x}"
        )));
    }
    let variant_class = variant_class_from_u8(flags >> VARIANT_CLASS_SHIFT)?;
    let is_computed = (flags & FLAG_COMPUTED_UID) != 0;
    let has_record_id = (flags & FLAG_HAS_RECORD_ID) != 0;
    let has_svlen = (flags & FLAG_HAS_SVLEN) != 0;

    let uid = if is_computed {
        let coord_idx = usize::try_from(payload.read_varint_u64()?).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "alleles.wmeta v2 coord_idx (usize)",
            }
        })?;
        let coord = coord_table.get(coord_idx).copied().ok_or_else(|| {
            CoreError::Codec(format!(
                "alleles.wmeta v2 coord_idx {coord_idx} out of bounds (table len {})",
                coord_table.len()
            ))
        })?;
        PendingUid::Computed(coord)
    } else {
        let uid_bytes = payload.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        PendingUid::Exact(AlleleUid::from_bytes(uid_bytes)?)
    };

    let ref_bases = read_varint_bytes(payload)?;
    let alt_bases = read_varint_bytes(payload)?;
    let record_id = if has_record_id {
        let raw = read_varint_bytes(payload)?;
        let text = std::str::from_utf8(raw).map_err(|e| {
            CoreError::Codec(format!("alleles.wmeta v2 invalid UTF-8 record_id: {e}"))
        })?;
        Some(text)
    } else {
        None
    };

    let svlen = if has_svlen {
        Some(i32::from_le_bytes(payload.read_array::<4>()?))
    } else {
        None
    };

    *prev_contig = contig_raw;
    *prev_pos = pos_0based;
    Ok(PendingSite {
        contig: ContigId(contig_raw),
        pos_0based,
        ref_bases,
        alt_bases,
        uid,
        variant_class,
        record_id,
        svlen,
    })
}

/// Computes the identifier of `entry`.
pub(crate) fn materialize_site(entry: &PendingSite<'_>) -> Result<CohortVariantSite, CoreError> {
    let allele_uid = match entry.uid {
        PendingUid::Exact(allele_uid) => allele_uid,
        PendingUid::Computed(coord_system) => {
            let ref_len =
                u32::try_from(entry.ref_bases.len()).map_err(|_| CoreError::IntegerOverflow {
                    context: "alleles.wmeta v2 ref_len (u32)",
                })?;
            let anchor = LocusAnchor::Linear {
                contig: entry.contig,
                pos_0based: entry.pos_0based,
                ref_len,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: entry.ref_bases.to_vec(),
                alt_bases: entry.alt_bases.to_vec(),
            };
            AlleleUid::compute(coord_system, &anchor, &payload)
        }
    };
    Ok(CohortVariantSite {
        contig: entry.contig,
        pos_0based: entry.pos_0based,
        ref_bases: entry.ref_bases.to_vec(),
        alt_bases: entry.alt_bases.to_vec(),
        allele_uid,
        variant_class: entry.variant_class,
        record_id: entry.record_id.map(str::to_owned),
        svlen: entry.svlen,
    })
}

/// Whether the identifier of `site` can be recomputed from its position and alleles.
pub(crate) fn is_canonical_linear_uid(site: &CohortVariantSite) -> bool {
    if site.svlen.is_some_and(|len| len != 0) {
        return false;
    }
    let Ok(ref_len) = u32::try_from(site.ref_bases.len()) else {
        return false;
    };
    let anchor = LocusAnchor::Linear {
        contig: site.contig,
        pos_0based: site.pos_0based,
        ref_len,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: site.ref_bases.clone(),
        alt_bases: site.alt_bases.clone(),
    };
    AlleleUid::compute(site.allele_uid.coord_system, &anchor, &payload) == site.allele_uid
}

fn intern_coord_system(
    table: &mut Vec<CoordSystemDigest>,
    coord: CoordSystemDigest,
) -> Result<u64, CoreError> {
    if let Some(pos) = table.iter().position(|c| *c == coord) {
        return u64::try_from(pos).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta v2 coord_idx (u64)",
        });
    }
    let idx = u64::try_from(table.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta v2 coord_idx (u64)",
    })?;
    table.push(coord);
    Ok(idx)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{AllelePayload, CoordSystemDigest, LocusAnchor, SvClaim};

    use super::*;
    use crate::store_meta_bin::{
        decode_alleles_wmeta, encode_alleles_wmeta_v1, sort_and_dedup_sites,
    };

    fn canonical_site(
        coord_name: &str,
        contig: u16,
        pos_0based: u32,
        ref_b: &[u8],
        alt_b: &[u8],
        variant_class: VariantClass,
        record_id: Option<&str>,
    ) -> CohortVariantSite {
        let coord = CoordSystemDigest::from_descriptor(coord_name);
        let anchor = LocusAnchor::Linear {
            contig: ContigId(contig),
            pos_0based,
            ref_len: u32::try_from(ref_b.len()).unwrap_or(1),
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: ref_b.to_vec(),
            alt_bases: alt_b.to_vec(),
        };
        CohortVariantSite {
            contig: ContigId(contig),
            pos_0based,
            ref_bases: ref_b.to_vec(),
            alt_bases: alt_b.to_vec(),
            allele_uid: AlleleUid::compute(coord, &anchor, &payload),
            variant_class,
            record_id: record_id.map(ToOwned::to_owned),
            svlen: None,
        }
    }

    #[test]
    fn v2_mixed_canonical_and_non_canonical_roundtrip() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let sv_anchor = LocusAnchor::Linear {
            contig: ContigId(1),
            pos_0based: 500,
            ref_len: 1000,
        };
        let sv_payload = AllelePayload::StructuralClaim {
            claim: SvClaim::Abundance,
            sv_cluster_id: 42,
            length_bp: -1000,
        };
        let sv_site = CohortVariantSite {
            contig: ContigId(1),
            pos_0based: 500,
            ref_bases: b"A".to_vec(),
            alt_bases: b"<DEL>".to_vec(),
            allele_uid: AlleleUid::compute(coord, &sv_anchor, &sv_payload),
            variant_class: VariantClass::StructuralVariant,
            record_id: Some("sv_del_1".to_owned()),
            svlen: Some(-1000),
        };

        let custom_uid = AlleleUid {
            coord_system: CoordSystemDigest::from_descriptor("T2T-CHM13v2.0"),
            anchor_sort_key: [0xAB; 16],
            vrs_digest: [0xCD; 24],
        };
        let custom_site = CohortVariantSite {
            contig: ContigId(2),
            pos_0based: 999,
            ref_bases: b"G".to_vec(),
            alt_bases: b"T".to_vec(),
            allele_uid: custom_uid,
            variant_class: VariantClass::TandemRepeatVntr,
            record_id: None,
            svlen: None,
        };

        let mut sites = vec![
            canonical_site("GRCh38", 0, 100, b"A", b"G", VariantClass::Snv, Some("rs1")),
            canonical_site(
                "T2T-CHM13v2.0",
                0,
                200,
                b"AT",
                b"A",
                VariantClass::SmallIndel,
                None,
            ),
            sv_site,
            custom_site,
        ];
        sort_and_dedup_sites(&mut sites);

        let v2 = encode_alleles_wmeta_v2(&sites).unwrap();
        assert!(v2.starts_with(&MAGIC_ALLELES_WMETA_V2));
        let v1 = encode_alleles_wmeta_v1(&sites).unwrap();

        let decoded_v2 = decode_alleles_wmeta(&v2).unwrap();
        let decoded_v1 = decode_alleles_wmeta(&v1).unwrap();
        assert_eq!(decoded_v2, sites);
        let legacy_expected: Vec<CohortVariantSite> = sites
            .iter()
            .cloned()
            .map(|mut s| {
                s.svlen = None;
                s
            })
            .collect();
        assert_eq!(decoded_v1, legacy_expected);
    }

    #[test]
    fn v2_45k_sites_much_smaller_than_v1_and_parallel_lossless() {
        let count: u32 = 45_493;
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let bases = *b"ACGT";
        let mut sites = Vec::with_capacity(usize::try_from(count).unwrap_or(0));
        for idx in 0..count {
            let pos = 16_000_000_u32.saturating_add(idx.saturating_mul(750));
            let r = bases
                .get(usize::try_from(idx % 4).unwrap_or(0))
                .copied()
                .unwrap_or(b'A');
            let a = bases
                .get(usize::try_from((idx + 1) % 4).unwrap_or(1))
                .copied()
                .unwrap_or(b'C');
            let anchor = LocusAnchor::Linear {
                contig: ContigId(21),
                pos_0based: pos,
                ref_len: 1,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: vec![r],
                alt_bases: vec![a],
            };
            sites.push(CohortVariantSite {
                contig: ContigId(21),
                pos_0based: pos,
                ref_bases: vec![r],
                alt_bases: vec![a],
                allele_uid: AlleleUid::compute(coord, &anchor, &payload),
                variant_class: VariantClass::Snv,
                record_id: Some(format!("rs{}", 10_000_000_u32.saturating_add(idx))),
                svlen: None,
            });
        }
        sort_and_dedup_sites(&mut sites);

        let v1 = encode_alleles_wmeta_v1(&sites).unwrap();
        let v2 = encode_alleles_wmeta_v2(&sites).unwrap();
        let decoded_v2 = decode_alleles_wmeta(&v2).unwrap();
        assert_eq!(decoded_v2, sites);
        assert!(
            v2.len() * 3 < v1.len(),
            "expected v2 ({} B) to be >3x smaller than v1 ({} B)",
            v2.len(),
            v1.len()
        );
    }
}
