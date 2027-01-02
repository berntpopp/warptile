//! Read-only decoder for `warptile_meta/alleles.wmeta` (v4/v3/v2) and legacy `alleles.json`
//! so Python Arrow cohort scans populate real `ref`, `alt`, `record_id`, and `variant_class`
//! without loading windows outside the requested genomic region.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{Read as _, Seek as _, SeekFrom};
use std::path::Path;

use warptile_catalog::allele_linear_locus;
use warptile_codec::zstd_decompress_exact;
use warptile_core::wire::{WireCursor, verify_crc32};
use warptile_core::{
    AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor, VariantClass,
    WindowId,
};
use warptile_io::CohortVariantSite;

use super::RegionSpec;
use super::helpers::site_overlaps_region;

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

/// For blocks read before: count, lengths and checksum, and the last end of their alleles. No file
/// states that end, and large deletions can start anywhere before a region.
pub(super) type BlockEnds = BTreeMap<WindowId, ([u32; 4], u32)>;

/// Which sites to read, and those found.
struct Search<'a> {
    windows: &'a BTreeSet<WindowId>,
    region: Option<RegionSpec>,
    ends: &'a mut BlockEnds,
    sites: BTreeMap<AlleleUid, CohortVariantSite>,
    /// The windows hold sites, in the region or not.
    any: bool,
}

/// Loads [`CohortVariantSite`] metadata (`ref_bases`, `alt_bases`, `variant_class`, `record_id`)
/// for `windows` from `meta_dir/alleles.wmeta` (v4/v3/v2) or `meta_dir/alleles.json`, only of sites
/// that overlap `region`.
///
/// `None` if no site is known in `windows`, so minimal/in-memory test stores still scan cleanly.
pub(super) fn load_sites_for_windows(
    meta_dir: &Path,
    windows: &BTreeSet<WindowId>,
    region: Option<RegionSpec>,
    ends: &mut BlockEnds,
) -> Result<Option<BTreeMap<AlleleUid, CohortVariantSite>>, CoreError> {
    let mut search = Search {
        windows,
        region,
        ends,
        sites: BTreeMap::new(),
        any: false,
    };
    if !windows.is_empty() {
        load(meta_dir, &mut search)?;
    }
    Ok(search.any.then_some(search.sites))
}

fn load(meta_dir: &Path, search: &mut Search<'_>) -> Result<(), CoreError> {
    let wmeta = meta_dir.join("alleles.wmeta");
    if wmeta.exists() {
        let mut f = File::open(&wmeta)
            .map_err(|e| CoreError::Storage(format!("open {}: {e}", wmeta.display())))?;
        let mut magic = [0_u8; 8];
        if f.read_exact(&mut magic).is_ok() {
            return match magic {
                MAGIC_V4 => load_v4(meta_dir, &wmeta, search),
                MAGIC_V3 => load_v3(&wmeta, search),
                MAGIC_V2 => load_v2(&wmeta, search),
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
        for s in all {
            let (w, _) = WindowId::from_linear_pos(s.contig, s.pos_0based);
            if search.windows.contains(&w) {
                search.any = true;
                if search.region.is_none_or(|r| site_overlaps_region(&s, r)) {
                    search.sites.insert(s.allele_uid, s);
                }
            }
        }
    }
    Ok(())
}

fn load_v4(meta_dir: &Path, index_path: &Path, search: &mut Search<'_>) -> Result<(), CoreError> {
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
        for &w in search.windows {
            let idx = parts.partition_point(|(first, _)| *first <= w);
            if let Some(prev) = idx.checked_sub(1)
                && let Some((_, name)) = parts.get(prev)
            {
                needed_parts.insert(name.clone());
            }
        }
        search.sites.clear();
        let mut missing_part = None;
        for name in needed_parts {
            let path = parts_dir.join(&name);
            if !path.exists() {
                missing_part = Some(path);
                break;
            }
            load_v3(&path, search)?;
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
        return Ok(());
    }
    Ok(())
}

fn load_v3(path: &Path, search: &mut Search<'_>) -> Result<(), CoreError> {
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
    for _ in 0..(dir_len / V3_ENTRY_LEN) {
        let contig = ContigId(dcur.read_u16()?);
        let window_idx = dcur.read_u32()?;
        let block = [
            dcur.read_u32()?,
            dcur.read_u32()?,
            dcur.read_u32()?,
            dcur.read_u32()?,
        ];
        let [site_count, raw_len, packed_len, packed_crc] = block;
        let site_count = usize::try_from(site_count).unwrap_or(0);
        let raw_len = usize::try_from(raw_len).unwrap_or(0);
        let packed_len = usize::try_from(packed_len).unwrap_or(0);
        let w = WindowId { contig, window_idx };
        let is_wanted = search.windows.contains(&w) && site_count > 0 && raw_len <= MAX_BLOCK_BYTES;
        search.any |= is_wanted;
        let known = search.ends.get(&w).filter(|(of, _)| *of == block);
        let ends_before = known
            .zip(search.region)
            .is_some_and(|(k, r)| k.1 <= r.start_0based);
        if is_wanted && !ends_before {
            file.seek(SeekFrom::Start(offset))
                .map_err(|e| CoreError::Storage(format!("seek {}: {e}", path.display())))?;
            let mut packed = vec![0_u8; packed_len];
            file.read_exact(&mut packed)
                .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
            verify_crc32(&packed, packed_crc)?;
            let raw = zstd_decompress_exact(&packed, raw_len, MAX_BLOCK_BYTES, "alleles.wmeta v3")?;
            if let Some(payload) = raw.get(DIGEST_LEN..) {
                let (sites, end) = decode_v2_payload(payload, site_count, search.region)?;
                search.ends.insert(w, (block, end));
                let sites = sites.into_iter().map(|site| (site.allele_uid, site));
                search.sites.extend(sites);
            }
        }
        offset = offset.saturating_add(u64::try_from(packed_len).unwrap_or(0));
    }
    Ok(())
}

fn load_v2(path: &Path, search: &mut Search<'_>) -> Result<(), CoreError> {
    let bytes = std::fs::read(path)
        .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
    let mut cur = WireCursor::new(&bytes);
    let _magic = cur.read_array::<8>()?;
    let entry_count = usize::try_from(cur.read_u32()?).unwrap_or(0);
    let raw_len = usize::try_from(cur.read_u32()?).unwrap_or(0);
    let comp_len = usize::try_from(cur.read_u32()?).unwrap_or(0);
    let crc = cur.read_u32()?;
    if entry_count == 0 {
        return Ok(());
    }
    let comp = cur.read_slice(comp_len)?;
    verify_crc32(comp, crc)?;
    let raw = zstd_decompress_exact(comp, raw_len, MAX_BLOCK_BYTES, "alleles.wmeta v2")?;
    // Without a region, as `any` is about all sites of the windows.
    let (sites, _) = decode_v2_payload(&raw, entry_count, None)?;
    for site in sites {
        let (w, _) = WindowId::from_linear_pos(site.contig, site.pos_0based);
        if search.windows.contains(&w) {
            search.any = true;
            if search.region.is_none_or(|r| site_overlaps_region(&site, r)) {
                search.sites.insert(site.allele_uid, site);
            }
        }
    }
    Ok(())
}

/// The sites that overlap `region`, and the last end of all sites.
fn decode_v2_payload(
    bytes: &[u8],
    entry_count: usize,
    region: Option<RegionSpec>,
) -> Result<(Vec<CohortVariantSite>, u32), CoreError> {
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
    let mut out = Vec::new();
    let mut last_end = 0;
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
        // The identifier, or the coordinate system that it is computed with.
        let uid = if is_computed {
            let idx = usize::try_from(cur.read_varint_u64()?).unwrap_or(usize::MAX);
            Err(coords.get(idx).copied().ok_or_else(|| {
                CoreError::Codec("alleles.wmeta coord_idx out of bounds".to_owned())
            })?)
        } else {
            Ok(AlleleUid::from_bytes(
                cur.read_array::<{ AlleleUid::WIRE_LEN }>()?,
            )?)
        };
        let ref_len = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
        let ref_bases = cur.read_slice(ref_len)?;
        let alt_len = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
        let alt_bases = cur.read_slice(alt_len)?;
        let record_id = if has_record_id {
            let rlen = usize::try_from(cur.read_varint_u64()?).unwrap_or(0);
            let raw = cur.read_slice(rlen)?;
            Some(raw)
        } else {
            None
        };
        let svlen = if has_svlen {
            Some(i32::from_le_bytes(cur.read_array::<4>()?))
        } else {
            None
        };
        let contig = ContigId(contig_raw);
        prev_contig = contig_raw;
        prev_pos = pos_0based;
        // As `CohortVariantSite::end_0based_excl`. Checked before the costly parts below.
        let span = uid.as_ref().ok().and_then(allele_linear_locus);
        let span = span.map_or(1, |(_, _, span)| span.max(1));
        let ref_bp = u32::try_from(ref_len).unwrap_or(u32::MAX);
        let end = pos_0based.saturating_add(ref_bp.max(span));
        last_end = last_end.max(end);
        if region.is_some_and(|r| {
            contig != r.contig || pos_0based >= r.end_0based_excl || end <= r.start_0based
        }) {
            continue;
        }
        let allele_uid = match uid {
            Ok(uid) => uid,
            Err(coord) => {
                let anchor = LocusAnchor::Linear {
                    contig,
                    pos_0based,
                    ref_len: ref_bp,
                };
                let payload = AllelePayload::LinearAlt {
                    ref_bases: ref_bases.to_vec(),
                    alt_bases: alt_bases.to_vec(),
                };
                AlleleUid::compute(coord, &anchor, &payload)
            }
        };
        out.push(CohortVariantSite {
            contig,
            pos_0based,
            record_id: record_id.map(|raw| String::from_utf8_lossy(raw).into_owned()),
            ref_bases: ref_bases.to_vec(),
            alt_bases: alt_bases.to_vec(),
            allele_uid,
            variant_class,
            svlen,
        });
    }
    Ok((out, last_end))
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
        assert!(
            load_sites_for_windows(
                dir.path(),
                &BTreeSet::from([window]),
                None,
                &mut BlockEnds::new()
            )
            .is_err()
        );
    }

    #[test]
    fn blocks_that_end_before_a_region_are_read_once() {
        // Windows 0 to 2 with a deletion of 5000-200000, and with one base at 70000 and at 140000.
        let sites = [(5_000, 195_000), (70_000, 1), (140_000, 1)];
        let (mut directory, mut blocks) = (WireWriter::new(), Vec::new());
        for (window, (pos, span)) in (0_u32..).zip(sites) {
            let anchor = LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: pos,
                ref_len: span,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"<DEL>".to_vec(),
            };
            let coord = CoordSystemDigest::from_descriptor("GRCh38");
            let mut w = WireWriter::new();
            w.write_raw(&[0; DIGEST_LEN]);
            w.write_varint_u64(0);
            w.write_varint_u64(1);
            w.write_varint_u64(pos.into());
            w.write_u8(2 << 4);
            w.write_raw(&AlleleUid::compute(coord, &anchor, &payload).to_bytes());
            w.write_varint_u64(1);
            w.write_raw(b"A");
            w.write_varint_u64(5);
            w.write_raw(b"<DEL>");
            // A Zstd frame with one block that is not compressed.
            let raw_len = u8::try_from(w.as_slice().len()).unwrap();
            let [low, high, _, _] = ((u32::from(raw_len) << 3) | 1).to_le_bytes();
            let mut packed = WireWriter::new();
            packed.write_raw(&[0x28, 0xB5, 0x2F, 0xFD, 0x20, raw_len, low, high, 0]);
            packed.write_raw(w.as_slice());
            directory.write_u16(1);
            directory.write_u32(window);
            directory.write_u32(1);
            directory.write_u32(raw_len.into());
            directory.write_u32(u32::try_from(packed.as_slice().len()).unwrap());
            directory.write_u32(packed.crc32());
            blocks.push(packed.as_slice().to_vec());
        }
        let mut file = MAGIC_V3.to_vec();
        file.extend(
            u32::try_from(directory.as_slice().len())
                .unwrap()
                .to_le_bytes(),
        );
        file.extend(directory.crc32().to_le_bytes());
        file.extend(directory.as_slice());
        let second = file.len() + blocks[0].len();
        file.extend(blocks.concat());
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("alleles.wmeta");
        std::fs::write(&path, &file).unwrap();

        let windows = (0..3).map(|window_idx| WindowId {
            contig: ContigId(1),
            window_idx,
        });
        let windows: BTreeSet<WindowId> = windows.collect();
        let mut ends = BlockEnds::new();
        let mut starts = |start: u32| -> Result<Vec<u32>, CoreError> {
            let region = RegionSpec {
                contig: ContigId(1),
                start_0based: start,
                end_0based_excl: start + 100,
            };
            let sites = load_sites_for_windows(dir.path(), &windows, Some(region), &mut ends)?;
            let mut starts: Vec<u32> = sites.unwrap().values().map(|s| s.pos_0based).collect();
            starts.sort_unstable();
            Ok(starts)
        };
        assert_eq!(starts(139_950).unwrap(), [5_000, 140_000]);
        // From now on, reading the second block is an error.
        file[second] ^= 1;
        std::fs::write(&path, &file).unwrap();
        assert_eq!(starts(139_950).unwrap(), [5_000, 140_000]);
        assert_eq!(starts(199_999).unwrap(), [5_000]);
        // The windows hold sites, but none is here.
        assert_eq!(starts(200_000).unwrap(), [0; 0]);
        assert!(starts(69_950).is_err());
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

        let (sites, last_end) = decode_v2_payload(w.as_slice(), 2, None).unwrap();
        assert_eq!(last_end, 50_101);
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
        assert!(decode_v2_payload(bad.as_slice(), 1, None).is_err());
    }
}
