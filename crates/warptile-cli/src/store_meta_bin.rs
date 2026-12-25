//! Compact Zstd-compressed binary sidecar codec (`alleles.wmeta`) for [`CohortVariantSite`]s.
//!
//! Layout (`MAGIC_ALLELES_WMETA_V1 = b"WMTA\x01\x00\x00\x00"`):
//! - Header (24 bytes): `magic[8] | entry_count(u32) | uncompressed_len(u32) |
//!   compressed_len(u32) | payload_crc32(u32)`.
//! - Body: Zstd (level 3) frame decompressing to `entry_count` delta-encoded records sorted by
//!   `(contig_id, pos_0based, allele_uid)`:
//!   `contig_delta(varint) | pos_delta(varint) | allele_uid[64] | meta_byte(u8) |
//!    ref_bases(varint_bytes) | alt_bases(varint_bytes) | [record_id(varint_bytes)]`.

use std::collections::BTreeMap;

use serde_json::{Value, json};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CapsuleVariantRecord, ContigId, CoreError, ExtTagValue,
    LocusAnchor, SexKaryotype, SvClaim, VariantClass,
};
use warptile_io::CohortVariantSite;
use warptile_io::vcf_tags::{TAG_ORIG_REF, TAG_SYM_ALT};

use crate::store_meta::SampleEntry;
use crate::store_meta_v2::{MAGIC_ALLELES_WMETA_V2, decode_alleles_wmeta_v2_payload};
use crate::store_sites::{self, MAGIC_ALLELES_WMETA_V3};

/// Magic header for legacy v1 binary Zstd-compressed `alleles.wmeta` sidecar files.
pub const MAGIC_ALLELES_WMETA_V1: [u8; 8] = *b"WMTA\x01\x00\x00\x00";

pub(crate) const ALLELES_WMETA_ZSTD_LEVEL: i32 = 3;
const MAX_WMETA_UNCOMPRESSED_BYTES: usize = 512 * 1024 * 1024;
const HAS_RECORD_ID_FLAG: u8 = 0x80;
const VARIANT_CLASS_MASK: u8 = 0x0f;

/// Sorts and deduplicates `sites` in canonical `(contig, pos_0based, allele_uid)` order.
pub fn sort_and_dedup_sites(sites: &mut Vec<CohortVariantSite>) {
    sites.sort_by(|a, b| {
        a.contig
            .cmp(&b.contig)
            .then_with(|| a.pos_0based.cmp(&b.pos_0based))
            .then_with(|| a.allele_uid.cmp(&b.allele_uid))
    });
    sites.dedup_by(|a, b| {
        a.contig == b.contig && a.pos_0based == b.pos_0based && a.allele_uid == b.allele_uid
    });
}

/// Encodes `sorted_sites` (which MUST already be sorted by `(contig, pos_0based, allele_uid)`)
/// into the current `alleles.wmeta` format, see [`crate::store_sites`].
///
/// # Errors
/// Returns [`CoreError::Codec`] if `sorted_sites` is not monotonically sorted or Zstd compression
/// fails, or [`CoreError::IntegerOverflow`] if lengths exceed `u32::MAX`.
pub fn encode_alleles_wmeta(sorted_sites: &[CohortVariantSite]) -> Result<Vec<u8>, CoreError> {
    store_sites::encode(sorted_sites)
}

/// Encodes `sorted_sites` into the legacy v1 `alleles.wmeta` binary format (retained for
/// backward-compatibility round-trip verification).
///
/// # Errors
/// Returns [`CoreError::Codec`] if `sorted_sites` is not monotonically sorted or Zstd compression
/// fails, or [`CoreError::IntegerOverflow`] if lengths exceed `u32::MAX`.
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn encode_alleles_wmeta_v1(
    sorted_sites: &[CohortVariantSite],
) -> Result<Vec<u8>, CoreError> {
    let entry_count =
        u32::try_from(sorted_sites.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta entry_count (u32)",
        })?;
    let mut plain = WireWriter::with_capacity(sorted_sites.len().saturating_mul(80));
    let mut prev_contig: u16 = 0;
    let mut prev_pos: u32 = 0;

    for site in sorted_sites {
        let contig_delta = site.contig.0.checked_sub(prev_contig).ok_or_else(|| {
            CoreError::Codec("alleles.wmeta sites must be sorted by contig".to_owned())
        })?;
        if contig_delta > 0 {
            prev_pos = 0;
        }
        let pos_delta = site.pos_0based.checked_sub(prev_pos).ok_or_else(|| {
            CoreError::Codec("alleles.wmeta sites must be sorted by pos_0based".to_owned())
        })?;

        plain.write_varint_u64(u64::from(contig_delta));
        plain.write_varint_u64(u64::from(pos_delta));
        plain.write_raw(&site.allele_uid.to_bytes());

        let mut meta_byte = variant_class_to_u8(site.variant_class);
        if site.record_id.is_some() {
            meta_byte |= HAS_RECORD_ID_FLAG;
        }
        plain.write_u8(meta_byte);

        write_varint_bytes(&mut plain, &site.ref_bases)?;
        write_varint_bytes(&mut plain, &site.alt_bases)?;
        if let Some(ref record_id) = site.record_id {
            write_varint_bytes(&mut plain, record_id.as_bytes())?;
        }

        prev_contig = site.contig.0;
        prev_pos = site.pos_0based;
    }

    let uncompressed_len = u32::try_from(plain.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta uncompressed_len (u32)",
    })?;
    let payload_crc32 = plain.crc32();
    let compressed = if plain.is_empty() {
        Vec::new()
    } else {
        zstd::bulk::compress(plain.as_slice(), ALLELES_WMETA_ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("compress alleles.wmeta: {e}")))?
    };
    let compressed_len =
        u32::try_from(compressed.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta compressed_len (u32)",
        })?;

    let mut out = WireWriter::with_capacity(24_usize.saturating_add(compressed.len()));
    out.write_raw(&MAGIC_ALLELES_WMETA_V1);
    out.write_u32(entry_count);
    out.write_u32(uncompressed_len);
    out.write_u32(compressed_len);
    out.write_u32(payload_crc32);
    out.write_raw(&compressed);
    Ok(out.into_bytes())
}

/// Decodes a CRC32-verified, Zstd-compressed `alleles.wmeta` binary payload (v1, v2 or v3) into a
/// `(contig, pos_0based, allele_uid)`-sorted `Vec<CohortVariantSite>`.
///
/// # Errors
/// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], [`CoreError::WireEof`],
/// [`CoreError::IntegerOverflow`], or [`CoreError::Codec`] on malformed input.
pub fn decode_alleles_wmeta(bytes: &[u8]) -> Result<Vec<CohortVariantSite>, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let magic = cur.read_array::<8>()?;
    if magic == MAGIC_ALLELES_WMETA_V3 {
        return store_sites::decode(bytes);
    }
    let is_v2 = if magic == MAGIC_ALLELES_WMETA_V2 {
        true
    } else if magic == MAGIC_ALLELES_WMETA_V1 {
        false
    } else {
        return Err(CoreError::InvalidMagic {
            expected: MAGIC_ALLELES_WMETA_V3,
            actual: magic,
        });
    };
    let entry_count = usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta entry_count (usize)",
    })?;
    let uncompressed_len =
        usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta uncompressed_len (usize)",
        })?;
    let compressed_len =
        usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
            context: "alleles.wmeta compressed_len (usize)",
        })?;
    let expected_crc = cur.read_u32()?;
    let compressed = cur.read_slice(compressed_len)?;
    if !cur.is_eof() {
        return Err(CoreError::Codec(format!(
            "alleles.wmeta has {} trailing envelope bytes",
            cur.remaining()
        )));
    }
    if uncompressed_len > MAX_WMETA_UNCOMPRESSED_BYTES {
        return Err(CoreError::Codec(format!(
            "alleles.wmeta uncompressed size {uncompressed_len} exceeds safety limit {MAX_WMETA_UNCOMPRESSED_BYTES}"
        )));
    }

    let plain = if uncompressed_len == 0 {
        if entry_count != 0 {
            return Err(CoreError::Codec(
                "alleles.wmeta has non-zero entry_count with zero uncompressed_len".to_owned(),
            ));
        }
        Vec::new()
    } else {
        let decoded = zstd::bulk::decompress(compressed, uncompressed_len)
            .map_err(|e| CoreError::Codec(format!("decompress alleles.wmeta: {e}")))?;
        if decoded.len() != uncompressed_len {
            return Err(CoreError::Codec(format!(
                "alleles.wmeta decompressed size mismatch: expected {uncompressed_len}, got {}",
                decoded.len()
            )));
        }
        decoded
    };
    verify_crc32(&plain, expected_crc)?;
    if is_v2 {
        decode_alleles_wmeta_v2_payload(&plain, entry_count)
    } else {
        decode_alleles_payload(&plain, entry_count)
    }
}

fn decode_alleles_payload(
    plain: &[u8],
    entry_count: usize,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    let mut payload = WireCursor::new(plain);
    let mut sites = Vec::with_capacity(entry_count);
    let mut prev_contig: u16 = 0;
    let mut prev_pos: u32 = 0;

    for _ in 0..entry_count {
        let contig_delta =
            u16::try_from(payload.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                context: "alleles.wmeta contig_delta (u16)",
            })?;
        let contig_raw =
            prev_contig
                .checked_add(contig_delta)
                .ok_or(CoreError::IntegerOverflow {
                    context: "alleles.wmeta contig_id (u16)",
                })?;
        if contig_delta > 0 {
            prev_pos = 0;
        }
        let pos_delta =
            u32::try_from(payload.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                context: "alleles.wmeta pos_delta (u32)",
            })?;
        let pos_0based = prev_pos
            .checked_add(pos_delta)
            .ok_or(CoreError::IntegerOverflow {
                context: "alleles.wmeta pos_0based (u32)",
            })?;
        let uid_bytes = payload.read_array::<{ AlleleUid::WIRE_LEN }>()?;
        let allele_uid = AlleleUid::from_bytes(uid_bytes)?;
        let meta_byte = payload.read_u8()?;
        let variant_class = variant_class_from_u8(meta_byte & VARIANT_CLASS_MASK)?;
        let has_record_id = (meta_byte & HAS_RECORD_ID_FLAG) != 0;
        let ref_bases = read_varint_bytes(&mut payload)?.to_vec();
        let alt_bases = read_varint_bytes(&mut payload)?.to_vec();
        let record_id = if has_record_id {
            let raw = read_varint_bytes(&mut payload)?;
            let text = std::str::from_utf8(raw).map_err(|e| {
                CoreError::Codec(format!("alleles.wmeta invalid UTF-8 record_id: {e}"))
            })?;
            Some(text.to_owned())
        } else {
            None
        };

        sites.push(CohortVariantSite {
            contig: ContigId(contig_raw),
            pos_0based,
            ref_bases,
            alt_bases,
            allele_uid,
            variant_class,
            record_id,
        });
        prev_contig = contig_raw;
        prev_pos = pos_0based;
    }

    if !payload.is_eof() {
        return Err(CoreError::Codec(format!(
            "alleles.wmeta has {} trailing payload bytes",
            payload.remaining()
        )));
    }
    Ok(sites)
}

pub(crate) fn write_varint_bytes(writer: &mut WireWriter, bytes: &[u8]) -> Result<(), CoreError> {
    let len = u64::try_from(bytes.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta byte slice length (u64)",
    })?;
    writer.write_varint_u64(len);
    writer.write_raw(bytes);
    Ok(())
}

pub(crate) fn read_varint_bytes<'a>(cursor: &mut WireCursor<'a>) -> Result<&'a [u8], CoreError> {
    let len_u64 = cursor.read_varint_u64()?;
    let len = usize::try_from(len_u64).map_err(|_| CoreError::IntegerOverflow {
        context: "alleles.wmeta byte slice length (usize)",
    })?;
    cursor.read_slice(len)
}

pub(crate) const fn variant_class_to_u8(class: VariantClass) -> u8 {
    match class {
        VariantClass::Snv => 0,
        VariantClass::SmallIndel => 1,
        VariantClass::StructuralVariant => 2,
        VariantClass::TandemRepeatVntr => 3,
        VariantClass::GraphSnarlAllele => 4,
        VariantClass::CnvPloidy => 5,
    }
}

pub(crate) fn variant_class_from_u8(tag: u8) -> Result<VariantClass, CoreError> {
    match tag {
        0 => Ok(VariantClass::Snv),
        1 => Ok(VariantClass::SmallIndel),
        2 => Ok(VariantClass::StructuralVariant),
        3 => Ok(VariantClass::TandemRepeatVntr),
        4 => Ok(VariantClass::GraphSnarlAllele),
        5 => Ok(VariantClass::CnvPloidy),
        other => Err(CoreError::Codec(format!(
            "alleles.wmeta unknown VariantClass tag {other}"
        ))),
    }
}

/// Returns `true` if `rec` represents a non-star, non-pure-hom-ref record that should be indexed
/// in `alleles.wmeta`.
#[must_use]
pub fn record_is_indexable(rec: &CapsuleVariantRecord) -> bool {
    if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR) || rec.is_reference_site() {
        return false;
    }
    !(rec.gt.is_hom_ref() && rec.somatic_vaf.is_none() && rec.heteroplasmy.is_none())
}

/// Returns the `(contig, pos_0based)` key for linear or repeat-anchored records.
#[must_use]
pub const fn record_linear_key(rec: &CapsuleVariantRecord) -> Option<(ContigId, u32)> {
    match rec.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => Some((contig, pos_0based)),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => Some((contig, start_0based)),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

/// Extracts a [`CohortVariantSite`] from an indexable linear, SV, or repeat capsule record.
#[must_use]
pub fn extract_cohort_site(rec: &CapsuleVariantRecord) -> Option<CohortVariantSite> {
    let (contig, pos_0based) = record_linear_key(rec)?;
    let lookup_str = |key: &str| -> Option<&str> {
        rec.ext_tags.iter().find_map(|(k, v)| match v {
            ExtTagValue::Str(s) if k == key => Some(s.as_str()),
            _ => None,
        })
    };
    let default_ref =
        || lookup_str(TAG_ORIG_REF).map_or_else(|| b"N".to_vec(), |s| s.as_bytes().to_vec());

    let (ref_bases, alt_bases, default_class) = match &rec.payload {
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } => {
            let vc = if rec.flags.contains(AlleleFlags::IS_SV) {
                VariantClass::StructuralVariant
            } else if rec.flags.contains(AlleleFlags::IS_SNV) {
                VariantClass::Snv
            } else {
                VariantClass::SmallIndel
            };
            (ref_bases.clone(), alt_bases.clone(), vc)
        }
        AllelePayload::StructuralClaim {
            claim, length_bp, ..
        } => {
            let sym = lookup_str(TAG_SYM_ALT).unwrap_or(if *length_bp < 0 {
                "<DEL>"
            } else if *claim == SvClaim::Abundance {
                "<CNV>"
            } else {
                "<DUP>"
            });
            (
                default_ref(),
                sym.as_bytes().to_vec(),
                VariantClass::StructuralVariant,
            )
        }
        AllelePayload::NovelAssemblySeq {
            length_bp,
            inline_preview,
            ..
        } => {
            let r = default_ref();
            let alt = if !inline_preview.is_empty()
                && u32::try_from(inline_preview.len()).ok() == Some(*length_bp)
            {
                let mut joined = r.clone();
                joined.extend_from_slice(inline_preview);
                joined
            } else {
                b"<INS>".to_vec()
            };
            (r, alt, VariantClass::StructuralVariant)
        }
        AllelePayload::RepeatDiplotype {
            star_allele_tag, ..
        } => (
            default_ref(),
            star_allele_tag
                .as_deref()
                .unwrap_or("<CNV>")
                .as_bytes()
                .to_vec(),
            VariantClass::TandemRepeatVntr,
        ),
        AllelePayload::GraphWalk { .. } => return None,
    };

    Some(CohortVariantSite {
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: rec.allele_uid,
        variant_class: default_class,
        record_id: rec.record_id.clone(),
    })
}

pub(crate) fn encode_samples_json(
    samples: &BTreeMap<u64, SampleEntry>,
) -> Result<String, CoreError> {
    let items: Vec<Value> = samples
        .values()
        .map(|s| {
            let mut item = json!({
                "subject_id": s.subject_id,
                "sample_name": s.sample_name,
                "karyotype": s.karyotype,
            });
            if let (false, Some(map)) = (s.attributes.is_empty(), item.as_object_mut()) {
                map.insert("attributes".to_owned(), json!(s.attributes));
            }
            item
        })
        .collect();
    serde_json::to_string_pretty(&items)
        .map_err(|e| CoreError::Codec(format!("serialize samples.json: {e}")))
}

pub(crate) fn decode_samples_json(text: &str) -> Result<BTreeMap<u64, SampleEntry>, CoreError> {
    let items: Vec<Value> = serde_json::from_str(text)
        .map_err(|e| CoreError::Codec(format!("parse samples.json: {e}")))?;
    let mut out = BTreeMap::new();
    for item in items {
        let subject_id = item
            .get("subject_id")
            .and_then(Value::as_u64)
            .ok_or_else(|| CoreError::Codec("samples.json entry missing subject_id".to_owned()))?;
        let sample_name = item
            .get("sample_name")
            .and_then(Value::as_str)
            .unwrap_or_default()
            .to_owned();
        let karyotype: SexKaryotype = item
            .get("karyotype")
            .cloned()
            .map(serde_json::from_value)
            .transpose()
            .map_err(|e| CoreError::Codec(format!("samples.json invalid karyotype: {e}")))?
            .unwrap_or(SexKaryotype::Unknown);
        let attributes = item.get("attributes").cloned();
        let attributes = attributes.map(serde_json::from_value).transpose();
        let attributes = attributes
            .map_err(|e| CoreError::Codec(format!("samples.json invalid attributes: {e}")))?;
        out.insert(
            subject_id,
            SampleEntry {
                subject_id,
                sample_name,
                karyotype,
                attributes: attributes.unwrap_or_default(),
            },
        );
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::indexing_slicing)]
mod tests {
    use warptile_core::{AllelePayload, CoordSystemDigest, LocusAnchor};

    use super::*;

    fn make_site(
        contig: u16,
        pos_0based: u32,
        ref_b: &[u8],
        alt_b: &[u8],
        variant_class: VariantClass,
        record_id: Option<&str>,
    ) -> CohortVariantSite {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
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
        }
    }

    #[test]
    fn alleles_wmeta_empty_roundtrip() {
        let encoded = encode_alleles_wmeta(&[]).ok();
        assert!(encoded.is_some());
        let bytes = encoded.unwrap_or_default();
        assert!(bytes.starts_with(&MAGIC_ALLELES_WMETA_V3));
        let decoded = decode_alleles_wmeta(&bytes).ok();
        assert_eq!(decoded, Some(Vec::new()));

        let v1 = encode_alleles_wmeta_v1(&[]).ok().unwrap_or_default();
        assert!(v1.starts_with(&MAGIC_ALLELES_WMETA_V1));
        assert_eq!(decode_alleles_wmeta(&v1).ok(), Some(Vec::new()));
    }

    #[test]
    fn alleles_wmeta_multi_contig_multiallelic_roundtrip() {
        let mut sites = vec![
            make_site(21, 20_000_500, b"C", b"T", VariantClass::Snv, Some("rs2")),
            make_site(0, 0, b"A", b"G", VariantClass::Snv, None),
            make_site(0, 100, b"AT", b"A", VariantClass::SmallIndel, Some("")),
            make_site(
                0,
                100,
                b"A",
                b"<DEL>",
                VariantClass::StructuralVariant,
                Some("sv1"),
            ),
            make_site(
                21,
                20_000_100,
                b"G",
                b"A",
                VariantClass::TandemRepeatVntr,
                None,
            ),
            make_site(22, 50, b"T", b"C", VariantClass::CnvPloidy, Some("cnv1")),
        ];
        sort_and_dedup_sites(&mut sites);

        let bytes = encode_alleles_wmeta(&sites).ok().unwrap_or_default();
        assert!(bytes.starts_with(&MAGIC_ALLELES_WMETA_V3));
        assert_eq!(decode_alleles_wmeta(&bytes).ok(), Some(sites.clone()));

        let v1_bytes = encode_alleles_wmeta_v1(&sites).ok().unwrap_or_default();
        assert!(v1_bytes.starts_with(&MAGIC_ALLELES_WMETA_V1));
        assert_eq!(decode_alleles_wmeta(&v1_bytes).ok(), Some(sites));
    }

    #[test]
    fn alleles_wmeta_detects_corrupt_crc() {
        let mut sites = vec![make_site(
            1,
            500,
            b"A",
            b"T",
            VariantClass::Snv,
            Some("rs1"),
        )];
        sort_and_dedup_sites(&mut sites);
        let mut bytes = encode_alleles_wmeta(&sites).ok().unwrap_or_default();
        // Damage in the directory (from byte 16) or in a block (at the end) is detected.
        for at in [16, bytes.len() - 1] {
            bytes[at] ^= 0x01;
            let err = decode_alleles_wmeta(&bytes);
            assert!(matches!(err, Err(CoreError::ChecksumMismatch { .. })));
            bytes[at] ^= 0x01;
        }
    }

    #[test]
    fn alleles_wmeta_45k_sites_roundtrip_and_compression() {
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
            });
        }
        sort_and_dedup_sites(&mut sites);

        let wmeta = encode_alleles_wmeta(&sites).ok().unwrap_or_default();
        let decoded = decode_alleles_wmeta(&wmeta).ok().unwrap_or_default();
        assert_eq!(decoded.len(), sites.len());
        assert_eq!(decoded.first(), sites.first());
        assert_eq!(decoded.last(), sites.last());
        // v2 should compress 45,493 SNVs well under 700 KiB (vs ~2.2 MiB v1 / ~12 MiB legacy JSON).
        assert!(
            wmeta.len() < 700_000,
            "alleles.wmeta v2 unexpectedly large: {} bytes",
            wmeta.len()
        );
    }
}
