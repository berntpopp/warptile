//! Wire serialization (`.wmeth`) and `bedMethyl` parser for [`MethCatalog`].

use std::collections::BTreeMap;
use std::io::Read as _;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, GlobalSubjectId};

use super::{
    HaplotypeTrack, MAGIC_METH_V1, MAX_MOD_BPS, MethCatalog, MethModKind, MethSampleTrack, MethSite,
};

const MAX_DECOMPRESSED_BYTES: u64 = 512 * 1024 * 1024;

impl MethCatalog {
    /// Encodes the catalog into a Zstd-compressed binary `.wmeth` payload with delta-coded
    /// positions and a trailing CRC32 checksum.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on oversized or invalid inputs.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut raw = WireWriter::new();
        raw.write_u32(len_u32(self.tracks.len(), "methylation track count")?);
        for track in self.tracks.values() {
            raw.write_u64(track.subject_id.0);
            raw.write_str_u32(&track.sample_name)?;
            raw.write_u8(track.mod_kind as u8);
            raw.write_u8(track.haplotype as u8);
            raw.write_u32(len_u32(track.contigs.len(), "methylation contig count")?);
            for (contig, sites) in &track.contigs {
                raw.write_str_u32(contig)?;
                raw.write_u32(len_u32(sites.len(), "methylation site count")?);
                let mut prev = 0_u32;
                for site in sites {
                    let delta = site.pos_0based.saturating_sub(prev);
                    raw.write_varint_u64(u64::from(delta));
                    raw.write_u16(site.valid_cov);
                    raw.write_u16(site.mod_bps);
                    prev = site.pos_0based;
                }
            }
        }
        let compressed = zstd::bulk::compress(raw.as_slice(), 3)
            .map_err(|e| CoreError::Codec(format!("compress methylation catalog: {e}")))?;
        let mut framed = WireWriter::with_capacity(compressed.len().saturating_add(16));
        framed.write_raw(&MAGIC_METH_V1);
        framed.write_bytes_u32(&compressed)?;
        let crc = crc32fast::hash(framed.as_slice());
        framed.write_u32(crc);
        Ok(framed.into_bytes())
    }

    /// Decodes a `.wmeth` payload written by [`Self::encode`], verifying magic and CRC32.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::ChecksumMismatch`] on corrupt inputs.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_METH_V1, bytes)?;
        let payload_len = bytes
            .len()
            .checked_sub(4)
            .ok_or_else(|| CoreError::Codec("truncated methylation catalog".to_owned()))?;
        let (body, crc_bytes) = bytes.split_at(payload_len);
        let stored_crc = u32::from_le_bytes(
            crc_bytes
                .try_into()
                .map_err(|_| CoreError::Codec("truncated methylation CRC32".to_owned()))?,
        );
        let computed = crc32fast::hash(body);
        if stored_crc != computed {
            return Err(CoreError::ChecksumMismatch {
                expected: stored_crc,
                actual: computed,
            });
        }
        let mut outer = WireCursor::new(body);
        outer.expect_magic(MAGIC_METH_V1)?;
        let compressed = outer.read_bytes_u32()?;
        if outer.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes in methylation catalog".to_owned(),
            ));
        }
        let raw = decompress_bounded(compressed, "methylation catalog")?;
        let mut cur = WireCursor::new(&raw);
        let track_count = cur.read_u32()?;
        let mut tracks = BTreeMap::new();
        for _ in 0..track_count {
            let subject_id = GlobalSubjectId(cur.read_u64()?);
            let sample_name = cur.read_str_u32()?;
            let mod_kind = MethModKind::from_u8(cur.read_u8()?)?;
            let haplotype = HaplotypeTrack::from_u8(cur.read_u8()?)?;
            let contig_count = cur.read_u32()?;
            let mut contigs = BTreeMap::new();
            for _ in 0..contig_count {
                let contig = cur.read_str_u32()?;
                let site_count = cur.read_u32()?;
                let mut sites = Vec::with_capacity(usize::try_from(site_count).unwrap_or(0));
                let mut pos = 0_u32;
                for site_idx in 0..site_count {
                    let delta = u32::try_from(cur.read_varint_u64()?)
                        .map_err(|_| CoreError::Codec("methylation pos overflow".to_owned()))?;
                    if site_idx > 0 && delta == 0 {
                        return Err(CoreError::Codec(
                            "duplicate methylation site coordinate".to_owned(),
                        ));
                    }
                    pos = pos
                        .checked_add(delta)
                        .ok_or_else(|| CoreError::Codec("methylation pos overflow".to_owned()))?;
                    let valid_cov = cur.read_u16()?;
                    let mod_bps = cur.read_u16()?;
                    if mod_bps > MAX_MOD_BPS {
                        return Err(CoreError::Codec(
                            "methylation mod_bps out of range".to_owned(),
                        ));
                    }
                    sites.push(MethSite {
                        pos_0based: pos,
                        valid_cov,
                        mod_bps,
                    });
                }
                if contigs.insert(contig, sites).is_some() {
                    return Err(CoreError::Codec(
                        "duplicate contig in methylation track".to_owned(),
                    ));
                }
            }
            if tracks
                .insert(
                    (sample_name.clone(), mod_kind, haplotype),
                    MethSampleTrack {
                        subject_id,
                        sample_name,
                        mod_kind,
                        haplotype,
                        contigs,
                    },
                )
                .is_some()
            {
                return Err(CoreError::Codec(
                    "duplicate track key in methylation catalog".to_owned(),
                ));
            }
        }
        if cur.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes in decompressed methylation catalog".to_owned(),
            ));
        }
        Ok(Self { tracks })
    }
}

fn decompress_bounded(compressed: &[u8], label: &str) -> Result<Vec<u8>, CoreError> {
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("decompress {label}: {e}")))?;
    let mut raw = Vec::new();
    decoder
        .take(MAX_DECOMPRESSED_BYTES.saturating_add(1))
        .read_to_end(&mut raw)
        .map_err(|e| CoreError::Codec(format!("decompress {label}: {e}")))?;
    if u64::try_from(raw.len()).unwrap_or(u64::MAX) > MAX_DECOMPRESSED_BYTES {
        return Err(CoreError::Codec(format!(
            "{label} exceeds {MAX_DECOMPRESSED_BYTES} byte limit"
        )));
    }
    Ok(raw)
}

/// Parses a `modkit` / `pb-CpG-tools` `bedMethyl` file into one or two [`MethSampleTrack`]s
/// (`5mC` and/or `5hmC`) for a sample and haplotype partition.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed `bedMethyl` rows.
pub fn parse_bedmethyl(
    text: &str,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    let mut by_kind: BTreeMap<MethModKind, BTreeMap<String, Vec<MethSite>>> = BTreeMap::new();
    for (idx, line) in text.lines().enumerate() {
        let line_no = idx.saturating_add(1);
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        if cols.len() < 11 {
            return Err(CoreError::Codec(format!(
                "bedMethyl line {line_no}: expected >= 11 tab-separated columns, got {}",
                cols.len()
            )));
        }
        let chrom = cols.first().copied().unwrap_or_default();
        let pos_0based = cols
            .get(1)
            .and_then(|s| s.parse::<u32>().ok())
            .ok_or_else(|| CoreError::Codec(format!("bedMethyl line {line_no}: invalid start")))?;
        let code = cols.get(3).copied().unwrap_or_default();
        let Some(mod_kind) = MethModKind::from_bedmethyl_code(code) else {
            continue;
        };
        if only_mod.is_some_and(|wanted| wanted != mod_kind) {
            continue;
        }
        let cov_u32 = cols
            .get(9)
            .and_then(|s| s.parse::<u32>().ok())
            .or_else(|| cols.get(4).and_then(|s| s.parse::<u32>().ok()))
            .ok_or_else(|| {
                CoreError::Codec(format!("bedMethyl line {line_no}: invalid Nvalid_cov"))
            })?;
        let valid_cov = u16::try_from(cov_u32).unwrap_or(u16::MAX);
        if valid_cov < min_cov {
            continue;
        }
        let pct = cols
            .get(10)
            .and_then(|s| s.parse::<f64>().ok())
            .filter(|v| v.is_finite())
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "bedMethyl line {line_no}: invalid fraction_modified"
                ))
            })?;
        let bps_f = (pct.clamp(0.0, 100.0) * 100.0).round();
        #[expect(
            clippy::cast_possible_truncation,
            clippy::cast_sign_loss,
            reason = "clamped and rounded within 0..=10000"
        )]
        let mod_bps = (bps_f as u16).min(MAX_MOD_BPS);
        by_kind
            .entry(mod_kind)
            .or_default()
            .entry(chrom.to_owned())
            .or_default()
            .push(MethSite {
                pos_0based,
                valid_cov,
                mod_bps,
            });
    }

    let mut tracks = Vec::with_capacity(by_kind.len());
    for (mod_kind, mut contigs) in by_kind {
        for sites in contigs.values_mut() {
            sites.sort_unstable_by_key(|s| s.pos_0based);
            sites.dedup_by_key(|s| s.pos_0based);
        }
        tracks.push(MethSampleTrack {
            subject_id,
            sample_name: sample_name.to_owned(),
            mod_kind,
            haplotype,
            contigs,
        });
    }
    Ok(tracks)
}

fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::analytics_meth::{MethQueryOptions, MethRegion};

    const BED_HP1: &str = "\
chr15\t25200100\t25200101\tm\t20\t+\t25200100\t25200101\t255,0,0\t20\t95.00\t19\t1\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\tm\t22\t+\t25200120\t25200121\t255,0,0\t22\t90.91\t20\t2\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\th\t22\t+\t25200120\t25200121\t255,0,0\t22\t18.18\t4\t18\t0\t0\t0\t0\t0
";

    const BED_HP2: &str = "\
chr15\t25200100\t25200101\tm\t18\t+\t25200100\t25200101\t255,0,0\t18\t5.56\t1\t17\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\tm\t20\t+\t25200120\t25200121\t255,0,0\t20\t10.00\t2\t18\t0\t0\t0\t0\t0
";

    #[test]
    fn bedmethyl_parse_roundtrip_and_haplotype_asm() {
        let mut cat = MethCatalog::new();
        for t in parse_bedmethyl(
            BED_HP1,
            "PROBAND",
            GlobalSubjectId(1),
            HaplotypeTrack::Hap1,
            None,
            5,
        )
        .unwrap()
        {
            cat.upsert_track(t);
        }
        for t in parse_bedmethyl(
            BED_HP2,
            "PROBAND",
            GlobalSubjectId(1),
            HaplotypeTrack::Hap2,
            None,
            5,
        )
        .unwrap()
        {
            cat.upsert_track(t);
        }
        let bytes = cat.encode().unwrap();
        let decoded = MethCatalog::decode(&bytes).unwrap();
        assert_eq!(cat, decoded);

        let region = MethRegion {
            name: "SNRPN_IC".to_owned(),
            contig: "chr15".to_owned(),
            start_0based: 25_200_000,
            end_0based_excl: 25_200_200,
        };
        let rows = decoded.query_region(&region, &MethQueryOptions::default());
        assert_eq!(rows.len(), 1);
        assert!(rows[0].asm_flag);
        assert!(rows[0].hap_delta.unwrap() > 0.80);

        let hmc_rows = decoded.query_region(
            &region,
            &MethQueryOptions {
                mod_kind: MethModKind::M5hmC,
                ..MethQueryOptions::default()
            },
        );
        assert_eq!(hmc_rows.len(), 1);
        assert!((hmc_rows[0].mod_frac - 0.1818).abs() < 1e-3);

        // Corrupt CRC and truncated payload must fail closed.
        let mut flipped = bytes.clone();
        let last = flipped.len() - 1;
        flipped[last] ^= 0xFF;
        assert!(MethCatalog::decode(&flipped).is_err());
        assert!(MethCatalog::decode(&bytes[..4]).is_err());
    }
}
