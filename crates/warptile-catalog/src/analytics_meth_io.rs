//! Bounded multi-chunk wire serialization (`.wmeth`) and streaming `bedMethyl` (`modkit` +
//! `pb-CpG-tools`) parser for [`MethCatalog`].

use std::collections::BTreeMap;
use std::io::{BufRead, Cursor, Read as _};

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, GlobalSubjectId};

use super::{
    HaplotypeTrack, MAGIC_METH_V1, MAX_MOD_BPS, MethCatalog, MethModKind, MethSampleTrack, MethSite,
};

/// Maximum uncompressed size of any single `.wmeth` chunk (enforced on both encode and decode).
const MAX_CHUNK_RAW_BYTES: u64 = 64 * 1024 * 1024;
/// Maximum `CpG` sites per chunk (~16-24 MiB uncompressed, guaranteeing every chunk stays well
/// under `64 MiB` even for full 112M-site phased WGS methylation tracks).
const MAX_SITES_PER_CHUNK: usize = 2_000_000;

impl MethCatalog {
    /// Encodes the catalog into a multi-chunk Zstd-compressed binary `.wmeth` payload with
    /// delta-coded positions and trailing CRC32 checksum. Large tracks are automatically split
    /// across bounded chunks so full WGS cohorts round-trip cleanly.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on oversized or invalid inputs.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        self.encode_with_max_sites(MAX_SITES_PER_CHUNK)
    }

    pub(crate) fn encode_with_max_sites(
        &self,
        max_sites_per_chunk: usize,
    ) -> Result<Vec<u8>, CoreError> {
        let limit = max_sites_per_chunk.max(1);
        let mut chunks: Vec<Vec<u8>> = Vec::new();
        let mut current: Vec<ChunkSlice<'_>> = Vec::new();
        let mut current_sites = 0_usize;

        for track in self.tracks.values() {
            for (contig, sites) in &track.contigs {
                if sites.is_empty() {
                    continue;
                }
                for part in sites.chunks(limit) {
                    if !current.is_empty() && current_sites.saturating_add(part.len()) > limit {
                        chunks.push(encode_meth_chunk(&current)?);
                        current.clear();
                        current_sites = 0;
                    }
                    current.push(ChunkSlice {
                        subject_id: track.subject_id,
                        sample_name: &track.sample_name,
                        mod_kind: track.mod_kind,
                        haplotype: track.haplotype,
                        contig,
                        sites: part,
                    });
                    current_sites = current_sites.saturating_add(part.len());
                }
            }
        }
        if !current.is_empty() {
            chunks.push(encode_meth_chunk(&current)?);
        }

        let total_cap: usize = chunks.iter().map(|c| c.len().saturating_add(4)).sum();
        let mut framed = WireWriter::with_capacity(total_cap.saturating_add(16));
        framed.write_raw(&MAGIC_METH_V1);
        framed.write_u32(len_u32(chunks.len(), "methylation chunk count")?);
        for chunk in &chunks {
            framed.write_bytes_u32(chunk)?;
        }
        let crc = crc32fast::hash(framed.as_slice());
        framed.write_u32(crc);
        Ok(framed.into_bytes())
    }

    /// Decodes a multi-chunk `.wmeth` payload written by [`Self::encode`], verifying magic, CRC32,
    /// strict ascending `CpG` coordinates, and bounded preallocation.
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
        let chunk_count = outer.read_u32()?;
        let mut catalog = Self::new();
        for _ in 0..chunk_count {
            let compressed = outer.read_bytes_u32()?;
            let raw = decompress_bounded(compressed, "methylation catalog chunk")?;
            decode_meth_chunk(&raw, &mut catalog)?;
        }
        if outer.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes in methylation catalog".to_owned(),
            ));
        }
        Ok(catalog)
    }
}

struct ChunkSlice<'a> {
    subject_id: GlobalSubjectId,
    sample_name: &'a str,
    mod_kind: MethModKind,
    haplotype: HaplotypeTrack,
    contig: &'a str,
    sites: &'a [MethSite],
}

fn encode_meth_chunk(slices: &[ChunkSlice<'_>]) -> Result<Vec<u8>, CoreError> {
    let mut raw = WireWriter::new();
    raw.write_u32(len_u32(slices.len(), "methylation chunk slice count")?);
    for s in slices {
        raw.write_u64(s.subject_id.0);
        raw.write_str_u32(s.sample_name)?;
        raw.write_u8(s.mod_kind as u8);
        raw.write_u8(s.haplotype as u8);
        raw.write_str_u32(s.contig)?;
        raw.write_u32(len_u32(s.sites.len(), "methylation site count")?);
        let mut prev = 0_u32;
        for (i, site) in s.sites.iter().enumerate() {
            if i > 0 && site.pos_0based <= prev {
                return Err(CoreError::Codec(
                    "methylation sites must be strictly ascending".to_owned(),
                ));
            }
            let delta = site.pos_0based.saturating_sub(prev);
            raw.write_varint_u64(u64::from(delta));
            raw.write_u16(site.valid_cov);
            raw.write_u16(site.mod_bps);
            prev = site.pos_0based;
        }
    }
    if u64::try_from(raw.as_slice().len()).unwrap_or(u64::MAX) > MAX_CHUNK_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "methylation chunk exceeds {MAX_CHUNK_RAW_BYTES} byte limit"
        )));
    }
    zstd::bulk::compress(raw.as_slice(), 3)
        .map_err(|e| CoreError::Codec(format!("compress methylation catalog: {e}")))
}

fn decode_meth_chunk(raw: &[u8], catalog: &mut MethCatalog) -> Result<(), CoreError> {
    let mut cur = WireCursor::new(raw);
    let slice_count = cur.read_u32()?;
    for _ in 0..slice_count {
        let subject_id = GlobalSubjectId(cur.read_u64()?);
        let sample_name = cur.read_str_u32()?;
        let mod_kind = MethModKind::from_u8(cur.read_u8()?)?;
        let haplotype = HaplotypeTrack::from_u8(cur.read_u8()?)?;
        let contig = cur.read_str_u32()?;
        let site_count = cur.read_u32()?;
        // Each site takes at least 5 wire bytes (1 varint + 2 cov + 2 bps).
        let cap = usize::try_from(site_count)
            .unwrap_or(0)
            .min(cur.remaining() / 5);
        let mut sites = Vec::with_capacity(cap);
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
        let key = (subject_id, mod_kind, haplotype);
        let track = catalog
            .tracks
            .entry(key)
            .or_insert_with(|| MethSampleTrack {
                subject_id,
                sample_name,
                mod_kind,
                haplotype,
                contigs: BTreeMap::new(),
            });
        let dst = track.contigs.entry(contig).or_default();
        if let (Some(prev), Some(first)) = (dst.last(), sites.first())
            && first.pos_0based <= prev.pos_0based
        {
            return Err(CoreError::Codec(
                "overlapping or out-of-order methylation chunks".to_owned(),
            ));
        }
        dst.extend(sites);
    }
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in decompressed methylation chunk".to_owned(),
        ));
    }
    Ok(())
}

fn decompress_bounded(compressed: &[u8], label: &str) -> Result<Vec<u8>, CoreError> {
    let decoder = zstd::stream::read::Decoder::new(compressed)
        .map_err(|e| CoreError::Codec(format!("decompress {label}: {e}")))?;
    let mut raw = Vec::new();
    decoder
        .take(MAX_CHUNK_RAW_BYTES.saturating_add(1))
        .read_to_end(&mut raw)
        .map_err(|e| CoreError::Codec(format!("decompress {label}: {e}")))?;
    if u64::try_from(raw.len()).unwrap_or(u64::MAX) > MAX_CHUNK_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "{label} exceeds {MAX_CHUNK_RAW_BYTES} byte limit"
        )));
    }
    Ok(raw)
}

/// Parses a `modkit` (11-18 col, tab or whitespace, including `m,CG,0`) or `pb-CpG-tools` (9-col)
/// `bedMethyl` string into [`MethSampleTrack`]s.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed lines or if zero rows match.
pub fn parse_bedmethyl(
    text: &str,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    parse_bedmethyl_reader(
        Cursor::new(text.as_bytes()),
        sample_name,
        subject_id,
        haplotype,
        only_mod,
        min_cov,
        &|_| Ok(()),
    )
}

/// Streams a `modkit` or `pb-CpG-tools` `bedMethyl` file line by line without loading the whole
/// file into memory. Validates contigs via `validate_contig` and fails if 0 rows match.
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or contig validation errors.
pub fn parse_bedmethyl_reader<R: BufRead>(
    mut reader: R,
    sample_name: &str,
    subject_id: GlobalSubjectId,
    haplotype: HaplotypeTrack,
    only_mod: Option<MethModKind>,
    min_cov: u16,
    validate_contig: &dyn Fn(&str) -> Result<(), CoreError>,
) -> Result<Vec<MethSampleTrack>, CoreError> {
    let mut by_kind: BTreeMap<MethModKind, BTreeMap<String, Vec<MethSite>>> = BTreeMap::new();
    let mut buf = String::new();
    let mut line_no = 0_usize;
    let mut matched_rows = 0_usize;

    loop {
        buf.clear();
        let n = reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read bedMethyl: {e}")))?;
        if n == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let trimmed = buf.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') || trimmed.starts_with("track ") {
            continue;
        }
        let cols: Vec<&str> = trimmed.split_whitespace().collect();
        let (chrom, pos_0based, mod_kind, valid_cov, mod_bps) =
            if let Some(parsed) = parse_pbcpg_9col(&cols, line_no)? {
                parsed
            } else if cols.len() >= 11 {
                let chrom = cols.first().copied().unwrap_or_default();
                let pos_0based =
                    cols.get(1)
                        .and_then(|s| s.parse::<u32>().ok())
                        .ok_or_else(|| {
                            CoreError::Codec(format!("bedMethyl line {line_no}: invalid start"))
                        })?;
                let code = cols.get(3).copied().unwrap_or_default();
                let Some(mod_kind) = MethModKind::from_bedmethyl_code(code) else {
                    continue;
                };
                let cov_u32 = cols
                    .get(9)
                    .and_then(|s| s.parse::<u32>().ok())
                    .or_else(|| cols.get(4).and_then(|s| s.parse::<u32>().ok()))
                    .ok_or_else(|| {
                        CoreError::Codec(format!("bedMethyl line {line_no}: invalid Nvalid_cov"))
                    })?;
                let valid_cov = u16::try_from(cov_u32).unwrap_or(u16::MAX);
                let pct = cols
                    .get(10)
                    .and_then(|s| s.parse::<f64>().ok())
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| {
                        CoreError::Codec(format!(
                            "bedMethyl line {line_no}: invalid fraction_modified"
                        ))
                    })?;
                (chrom, pos_0based, mod_kind, valid_cov, pct_to_bps(pct))
            } else {
                return Err(CoreError::Codec(format!(
                    "bedMethyl line {line_no}: expected 9-col pb-CpG-tools or >=11-col modkit \
                     bedMethyl, got {} columns",
                    cols.len()
                )));
            };

        if only_mod.is_some_and(|wanted| wanted != mod_kind) {
            continue;
        }
        validate_contig(chrom)?;
        if valid_cov < min_cov {
            continue;
        }
        matched_rows = matched_rows.saturating_add(1);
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

    if matched_rows == 0 {
        return Err(CoreError::Codec(
            "bedMethyl input contained 0 matching CpG rows after filtering".to_owned(),
        ));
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

type ParsedBedRow<'a> = (&'a str, u32, MethModKind, u16, u16);

/// Parses 9-column `pb-CpG-tools` format:
/// `chrom start end mod_score haplotype cov mod_count unmod_count ...` (`5mC`).
fn parse_pbcpg_9col<'a>(
    cols: &[&'a str],
    line_no: usize,
) -> Result<Option<ParsedBedRow<'a>>, CoreError> {
    if cols.len() != 9 {
        return Ok(None);
    }
    let Some(pct) = cols
        .get(3)
        .and_then(|s| s.parse::<f64>().ok())
        .filter(|v| v.is_finite() && (0.0..=100.0).contains(v))
    else {
        return Ok(None);
    };
    let Some(cov_u32) = cols.get(5).and_then(|s| s.parse::<u32>().ok()) else {
        return Ok(None);
    };
    let chrom = cols.first().copied().unwrap_or_default();
    let pos_0based = cols
        .get(1)
        .and_then(|s| s.parse::<u32>().ok())
        .ok_or_else(|| CoreError::Codec(format!("pb-CpG-tools line {line_no}: invalid start")))?;
    let valid_cov = u16::try_from(cov_u32).unwrap_or(u16::MAX);
    Ok(Some((
        chrom,
        pos_0based,
        MethModKind::M5mC,
        valid_cov,
        pct_to_bps(pct),
    )))
}

fn pct_to_bps(pct: f64) -> u16 {
    let bps_f = (pct.clamp(0.0, 100.0) * 100.0).round();
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "clamped and rounded within 0..=10000"
    )]
    let out = (bps_f as u16).min(MAX_MOD_BPS);
    out
}

fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
mod tests {
    use super::*;
    use crate::analytics_meth::{MethQueryOptions, MethRegion};

    const BED_HP1: &str = "\
chr15 25200100 25200101 m,CG,0 20 + 25200100 25200101 255,0,0 20 95.00 19 1 0 0 0 0 0
chr15\t25200120\t25200121\tm\t22\t+\t25200120\t25200121\t255,0,0\t22\t90.91\t20\t2\t0\t0\t0\t0\t0
chr15\t25200140\t25200141\tm\t20\t+\t25200140\t25200141\t255,0,0\t20\t95.00\t19\t1\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\th,CG,0\t22\t+\t25200120\t25200121\t255,0,0\t22\t18.18\t4\t18\t0\t0\t0\t0\t0
";

    const BED_HP2: &str = "\
chr15\t25200100\t25200101\tm\t18\t+\t25200100\t25200101\t255,0,0\t18\t5.56\t1\t17\t0\t0\t0\t0\t0
chr15\t25200120\t25200121\tm\t20\t+\t25200120\t25200121\t255,0,0\t20\t10.00\t2\t18\t0\t0\t0\t0\t0
chr15\t25200140\t25200141\tm\t18\t+\t25200140\t25200141\t255,0,0\t18\t5.56\t1\t17\t0\t0\t0\t0\t0
";

    #[test]
    fn bedmethyl_formats_fisher_asm_and_wire_safety() {
        let mut cat = MethCatalog::new();
        for t in parse_bedmethyl(
            BED_HP1,
            "P",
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
            "P",
            GlobalSubjectId(1),
            HaplotypeTrack::Hap2,
            None,
            5,
        )
        .unwrap()
        {
            cat.upsert_track(t);
        }
        // A-M11: 9-col pb-CpG-tools format.
        let pbcpg = "chr15\t25200100\t25200101\t85.0\tcombined\t20\t17\t3\t0.1\n";
        let pb_tracks = parse_bedmethyl(
            pbcpg,
            "PB",
            GlobalSubjectId(2),
            HaplotypeTrack::Unphased,
            None,
            5,
        )
        .unwrap();
        assert_eq!(pb_tracks.len(), 1);
        assert_eq!(pb_tracks[0].contigs["chr15"][0].mod_bps, 8500);

        // A-M12: zero matching rows must fail closed.
        assert!(
            parse_bedmethyl(
                "# empty\n",
                "E",
                GlobalSubjectId(3),
                HaplotypeTrack::Unphased,
                None,
                5
            )
            .is_err()
        );

        let bytes = cat.encode().unwrap();
        let dec = MethCatalog::decode(&bytes).unwrap();
        assert_eq!(cat, dec);
        // Multi-chunk roundtrip (1 site per chunk -> >= 3 chunks).
        let multi_bytes = cat.encode_with_max_sites(1).unwrap();
        assert!(u32::from_le_bytes(multi_bytes[8..12].try_into().unwrap()) >= 3);
        assert_eq!(MethCatalog::decode(&multi_bytes).unwrap(), cat);

        let region = MethRegion {
            name: "SNRPN_IC".to_owned(),
            contig: "chr15".to_owned(),
            start_0based: 25_200_000,
            end_0based_excl: 25_200_200,
        };
        let rows = dec.query_region(&region, &MethQueryOptions::default());
        assert_eq!(rows.len(), 1);
        assert!(rows[0].asm_flag);
        assert_eq!(rows[0].asm_shared_cpg, 3);
        assert!(rows[0].asm_p_value.unwrap() < 1e-10);
        // A-M10: cohort size 1 < min_cohort_size -> None Z-score.
        assert_eq!(rows[0].cohort_z_score, None);

        // A-H11: 3/5 vs 1/5 reads at 1 CpG must NOT flag ASM (Fisher p > 0.5).
        let mut weak = MethCatalog::new();
        for t in parse_bedmethyl(
            "chr1\t100\t101\tm\t5\t+\t100\t101\t0,0,0\t5\t60.0\t3\t2\t0\t0\t0\t0\t0\n",
            "W",
            GlobalSubjectId(9),
            HaplotypeTrack::Hap1,
            None,
            5,
        )
        .unwrap()
        {
            weak.upsert_track(t);
        }
        for t in parse_bedmethyl(
            "chr1\t100\t101\tm\t5\t+\t100\t101\t0,0,0\t5\t20.0\t1\t4\t0\t0\t0\t0\t0\n",
            "W",
            GlobalSubjectId(9),
            HaplotypeTrack::Hap2,
            None,
            5,
        )
        .unwrap()
        {
            weak.upsert_track(t);
        }
        let wrows = weak.query_region(
            &MethRegion {
                name: "R".to_owned(),
                contig: "chr1".to_owned(),
                start_0based: 90,
                end_0based_excl: 120,
            },
            &MethQueryOptions::default(),
        );
        assert!(!wrows[0].asm_flag);
        assert!(wrows[0].asm_p_value.unwrap() > 0.5);

        let mut flipped = bytes.clone();
        let last = flipped.len() - 1;
        flipped[last] ^= 0xFF;
        assert!(MethCatalog::decode(&flipped).is_err());
        assert!(MethCatalog::decode(&bytes[..4]).is_err());
    }
}
