//! Read-only decoder for `warptile_meta/alleles.wmeta` (v4/v3/v2) and legacy `alleles.json`
//! so Python Arrow cohort scans populate real `ref`, `alt`, `record_id`, and `variant_class`
//! without loading windows outside the requested genomic region.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::path::Path;

use warptile_codec::zstd_decompress_exact;
use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor, VariantClass,
    WindowId,
};
use warptile_io::CohortVariantSite;

const MAGIC_V2: [u8; 8] = *b"WMTA\x02\x00\x00\x00";
const MAGIC_V3: [u8; 8] = *b"WMTA\x03\x00\x00\x00";
const MAGIC_V4: [u8; 8] = *b"WMTA\x04\x00\x00\x00";
const FLAG_COMPUTED_UID: u8 = 0x01;
const FLAG_HAS_RECORD_ID: u8 = 0x02;
const FLAG_HAS_SVLEN: u8 = 0x04;
const RESERVED_FLAGS_MASK: u8 = 0x08;
const DIGEST_LEN: usize = 32;
const V3_ENTRY_LEN: usize = 22;
const V4_ENTRY_LEN: usize = 38;
const MAX_BLOCK_BYTES: usize = 1 << 28;

/// Loads [`CohortVariantSite`] metadata (`ref_bases`, `alt_bases`, `variant_class`, `record_id`)
/// for `windows` from `meta_dir/alleles.wmeta` (v4/v3/v2) or `meta_dir/alleles.json`.
///
/// Missing sidecars return an empty map so minimal/in-memory test stores still scan cleanly.
pub(super) fn load_sites_for_windows(
    meta_dir: &Path,
    windows: &BTreeSet<WindowId>,
) -> Result<BTreeMap<AlleleUid, CohortVariantSite>, CoreError> {
    if windows.is_empty() {
        return Ok(BTreeMap::new());
    }
    let wmeta = meta_dir.join("alleles.wmeta");
    if wmeta.exists() {
        let mut f = File::open(&wmeta)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", wmeta.display())))?;
        let mut magic = [0_u8; 8];
        if f.read_exact(&mut magic).is_ok() {
            return match magic {
                MAGIC_V4 => load_v4(meta_dir, &wmeta, windows),
                MAGIC_V3 => load_v3(&wmeta, windows),
                MAGIC_V2 => load_v2(&wmeta, windows),
                // Without this, a scan would show blank `ref` and `alt`.
                _ => Err(CoreError::Codec(format!(
                    "{} has an unknown version; update the Python package",
                    wmeta.display()
                ))),
            };
        }
    }
    let json_path = meta_dir.join("alleles.json");
    if json_path.exists() {
        let text = std::fs::read_to_string(&json_path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", json_path.display())))?;
        let all: Vec<CohortVariantSite> = serde_json::from_str(&text)
            .map_err(|e| CoreError::Codec(format!("parse {}: {e}", json_path.display())))?;
        let mut out = BTreeMap::new();
        for s in all {
            let (w, _) = WindowId::from_linear_pos(s.contig, s.pos_0based);
            if windows.contains(&w) {
                out.insert(s.allele_uid, s);
            }
        }
        return Ok(out);
    }
    Ok(BTreeMap::new())
}

fn load_v4(
    meta_dir: &Path,
    index_path: &Path,
    windows: &BTreeSet<WindowId>,
) -> Result<BTreeMap<AlleleUid, CohortVariantSite>, CoreError> {
    const MAX_ATTEMPTS: usize = 3;
    let parts_dir = meta_dir.join("alleles");
    for attempt in 0..MAX_ATTEMPTS {
        let bytes = std::fs::read(index_path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", index_path.display())))?;
        let mut cur = WireCursor::new(&bytes);
        let _magic = cur.read_array::<8>()?;
        let list_len = usize::try_from(cur.read_u32()?).unwrap_or(0);
        let crc = cur.read_u32()?;
        let list_bytes = cur.read_slice(list_len)?;
        verify_crc32(list_bytes, crc)?;
        let count = list_len / V4_ENTRY_LEN;
        let mut parts: Vec<(WindowId, String)> = Vec::with_capacity(count);
        let mut lcur = WireCursor::new(list_bytes);
        for _ in 0..count {
            let contig = ContigId(lcur.read_u16()?);
            let first_win = lcur.read_u32()?;
            let _sites = lcur.read_u64()?;
            let _len = lcur.read_u64()?;
            let hash = lcur.read_array::<16>()?;
            let name = format!(
                "c{:05}_w{first_win:010}-{:032x}.wmeta",
                contig.0,
                u128::from_be_bytes(hash)
            );
            parts.push((
                WindowId {
                    contig,
                    window_idx: first_win,
                },
                name,
            ));
        }
        let mut needed_parts: BTreeSet<String> = BTreeSet::new();
        for &w in windows {
            let idx = parts.partition_point(|(first, _)| *first <= w);
            if let Some(prev) = idx.checked_sub(1)
                && let Some((_, name)) = parts.get(prev)
            {
                needed_parts.insert(name.clone());
            }
        }
        let mut out = BTreeMap::new();
        let mut missing_part = None;
        for name in needed_parts {
            let path = parts_dir.join(&name);
            if !path.exists() {
                missing_part = Some(path);
                break;
            }
            out.extend(load_v3(&path, windows)?);
        }
        if let Some(missing) = missing_part {
            if attempt + 1 == MAX_ATTEMPTS {
                return Err(CoreError::Storage(format!(
                    "listed site sidecar part {} is missing",
                    missing.display()
                )));
            }
            continue;
        }
        return Ok(out);
    }
    Ok(BTreeMap::new())
}

fn load_v3(
    path: &Path,
    windows: &BTreeSet<WindowId>,
) -> Result<BTreeMap<AlleleUid, CohortVariantSite>, CoreError> {
    let mut file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    let mut hdr = [0_u8; 16];
    file.read_exact(&mut hdr)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let mut hcur = WireCursor::new(&hdr);
    let _magic = hcur.read_array::<8>()?;
    let dir_len = usize::try_from(hcur.read_u32()?).unwrap_or(0);
    let dir_crc = hcur.read_u32()?;
    let mut dir_bytes = vec![0_u8; dir_len];
    file.read_exact(&mut dir_bytes)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    verify_crc32(&dir_bytes, dir_crc)?;

    let mut dcur = WireCursor::new(&dir_bytes);
    let mut offset = 16_u64.saturating_add(u64::try_from(dir_len).unwrap_or(0));
    let mut out = BTreeMap::new();
    for _ in 0..(dir_len / V3_ENTRY_LEN) {
        let contig = ContigId(dcur.read_u16()?);
        let window_idx = dcur.read_u32()?;
        let site_count = usize::try_from(dcur.read_u32()?).unwrap_or(0);
        let raw_len = usize::try_from(dcur.read_u32()?).unwrap_or(0);
        let packed_len = usize::try_from(dcur.read_u32()?).unwrap_or(0);
        let packed_crc = dcur.read_u32()?;
        let w = WindowId { contig, window_idx };
        if windows.contains(&w) && site_count > 0 && raw_len <= MAX_BLOCK_BYTES {
            file.seek(SeekFrom::Start(offset))
                .map_err(|e| CoreError::Storage(format!("seek {}: {e}", path.display())))?;
            let mut packed = vec![0_u8; packed_len];
            file.read_exact(&mut packed)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
            verify_crc32(&packed, packed_crc)?;
            let raw = zstd_decompress_exact(&packed, raw_len, MAX_BLOCK_BYTES, "alleles.wmeta v3")?;
            if let Some(payload) = raw.get(DIGEST_LEN..) {
                for site in decode_v2_payload(payload, site_count)? {
                    out.insert(site.allele_uid, site);
                }
            }
        }
        offset = offset.saturating_add(u64::try_from(packed_len).unwrap_or(0));
    }
    Ok(out)
}

fn load_v2(
    path: &Path,
    windows: &BTreeSet<WindowId>,
) -> Result<BTreeMap<AlleleUid, CohortVariantSite>, CoreError> {
    let bytes = std::fs::read(path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let mut cur = WireCursor::new(&bytes);
    let _magic = cur.read_array::<8>()?;
    let entry_count = usize::try_from(cur.read_u32()?).unwrap_or(0);
    let raw_len = usize::try_from(cur.read_u32()?).unwrap_or(0);
    let comp_len = usize::try_from(cur.read_u32()?).unwrap_or(0);
    let crc = cur.read_u32()?;
    if entry_count == 0 {
        return Ok(BTreeMap::new());
    }
    let comp = cur.read_slice(comp_len)?;
    verify_crc32(comp, crc)?;
    let raw = zstd_decompress_exact(comp, raw_len, MAX_BLOCK_BYTES, "alleles.wmeta v2")?;
    let mut out = BTreeMap::new();
    for site in decode_v2_payload(&raw, entry_count)? {
        let (w, _) = WindowId::from_linear_pos(site.contig, site.pos_0based);
        if windows.contains(&w) {
            out.insert(site.allele_uid, site);
        }
    }
    Ok(out)
}

fn decode_v2_payload(
    bytes: &[u8],
    entry_count: usize,
) -> Result<Vec<CohortVariantSite>, CoreError> {
    let mut cur = WireCursor::new(bytes);
    let coord_ct = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
    if coord_ct > cur.remaining() / 24 {
        return Err(CoreError::WireEof {
            needed: coord_ct.saturating_mul(24),
            remaining: cur.remaining(),
        });
    }
    let mut coords = Vec::with_capacity(coord_ct);
    for _ in 0..coord_ct {
        coords.push(CoordSystemDigest(cur.read_array::<24>()?));
    }
    let mut out = Vec::with_capacity(entry_count.min(cur.remaining()));
    let (mut prev_contig, mut prev_pos) = (0_u16, 0_u32);
    for _ in 0..entry_count {
        let c_delta = u16::try_from(cur.read_varint_u64()?).unwrap_or(0);
        let contig_raw = prev_contig.saturating_add(c_delta);
        if c_delta > 0 {
            prev_pos = 0;
        }
        let p_delta = u32::try_from(cur.read_varint_u64()?).unwrap_or(0);
        let pos_0based = prev_pos.saturating_add(p_delta);
        let flags = cur.read_u8()?;
        if (flags & RESERVED_FLAGS_MASK) != 0 {
            return Err(CoreError::Codec(format!(
                "alleles.wmeta v2 unknown reserved flag bits: 0x{flags:02x}"
            )));
        }
        let variant_class = variant_class_from_u8(flags >> 4)?;
        let is_computed = (flags & FLAG_COMPUTED_UID) != 0;
        let has_record_id = (flags & FLAG_HAS_RECORD_ID) != 0;
        let has_svlen = (flags & FLAG_HAS_SVLEN) != 0;
        let computed_coord = if is_computed {
            let idx = usize::try_from(cur.read_varint_u64()?).unwrap_or(usize::MAX);
            Some(coords.get(idx).copied().ok_or_else(|| {
                CoreError::Codec("alleles.wmeta coord_idx out of bounds".to_owned())
            })?)
        } else {
            None
        };
        let exact_uid = if is_computed {
            None
        } else {
            Some(AlleleUid::from_bytes(
                cur.read_array::<{ AlleleUid::WIRE_LEN }>()?,
            )?)
        };
        let ref_len = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
        let ref_bases = cur.read_slice(ref_len)?.to_vec();
        let alt_len = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
        let alt_bases = cur.read_slice(alt_len)?.to_vec();
        let record_id = if has_record_id {
            let rlen = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
            let raw = cur.read_slice(rlen)?;
            Some(String::from_utf8_lossy(raw).into_owned())
        } else {
            None
        };
        let svlen = if has_svlen {
            Some(i32::from_le_bytes(cur.read_array::<4>()?))
        } else {
            None
        };
        let contig = ContigId(contig_raw);
        let allele_uid = match (exact_uid, computed_coord) {
            (Some(u), _) => u,
            (None, Some(coord)) => {
                let anchor = LocusAnchor::Linear {
                    contig,
                    pos_0based,
                    ref_len: u32::try_from(ref_bases.len()).unwrap_or(u32::MAX),
                };
                let payload = AllelePayload::LinearAlt {
                    ref_bases: ref_bases.clone(),
                    alt_bases: alt_bases.clone(),
                };
                AlleleUid::compute(coord, &anchor, &payload)
            }
            (None, None) => continue,
        };
        prev_contig = contig_raw;
        prev_pos = pos_0based;
        out.push(CohortVariantSite {
            contig,
            pos_0based,
            record_id,
            ref_bases,
            alt_bases,
            allele_uid,
            variant_class,
            svlen,
        });
    }
    Ok(out)
}

fn variant_class_from_u8(tag: u8) -> Result<VariantClass, CoreError> {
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

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use warptile_core::wire::WireWriter;

    #[test]
    fn an_unknown_version_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        std::fs::write(dir.path().join("alleles.wmeta"), b"WMTA\x05\x00\x00\x00").unwrap();
        let (window, _) = WindowId::from_linear_pos(ContigId(1), 1);
        assert!(load_sites_for_windows(dir.path(), &BTreeSet::from([window])).is_err());
    }

    #[test]
    fn decode_v2_payload_reads_svlen_flag_and_rejects_reserved_bit() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let ins_uid = AlleleUid::compute(
            coord,
            &LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: 50_000,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"<INS>".to_vec(),
            },
        );
        let mut w = WireWriter::new();
        w.write_varint_u64(1);
        w.write_raw(&coord.0);
        // Entry 1: <INS> with exact UID + FLAG_HAS_SVLEN (0x04) = 500
        w.write_varint_u64(1); // contig delta = 1
        w.write_varint_u64(50_000); // pos delta
        w.write_u8((2 << 4) | FLAG_HAS_SVLEN); // StructuralVariant | FLAG_HAS_SVLEN
        w.write_raw(&ins_uid.to_bytes());
        w.write_varint_u64(1);
        w.write_raw(b"A");
        w.write_varint_u64(5);
        w.write_raw(b"<INS>");
        w.write_i32(500);
        // Entry 2: subsequent SNV with computed UID (verifies cursor alignment after svlen)
        w.write_varint_u64(0);
        w.write_varint_u64(100);
        w.write_u8(FLAG_COMPUTED_UID);
        w.write_varint_u64(0);
        w.write_varint_u64(1);
        w.write_raw(b"C");
        w.write_varint_u64(1);
        w.write_raw(b"T");

        let sites = decode_v2_payload(w.as_slice(), 2).unwrap();
        assert_eq!(sites.len(), 2);
        assert_eq!(sites[0].svlen, Some(500));
        assert_eq!(sites[0].alt_bases, b"<INS>");
        assert_eq!(sites[1].pos_0based, 50_100);
        assert_eq!(sites[1].ref_bases, b"C");
        assert_eq!(sites[1].alt_bases, b"T");
        assert_eq!(sites[1].svlen, None);

        // Reserved bit 0x08 must be rejected.
        let mut bad = WireWriter::new();
        bad.write_varint_u64(0);
        bad.write_varint_u64(1);
        bad.write_varint_u64(10);
        bad.write_u8(RESERVED_FLAGS_MASK);
        assert!(decode_v2_payload(bad.as_slice(), 1).is_err());
    }
}
