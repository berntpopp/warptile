//! `TRGT` / `ExpansionHunter` / `GangSTR` VCF parser and `.wtr` binary wire codec for [`TrCatalog`].

use std::collections::BTreeMap;
use std::io::Read as _;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, GlobalSubjectId};

use super::{MAGIC_TR_V1, TrCatalog, TrLocusRecord, TrSampleCall, known_pathogenic_units};

const MAX_METH_BPS: u16 = 10_000;
const MISSING_U16: u16 = u16::MAX;
const MISSING_U32: u32 = u32::MAX;
const MAX_DECOMPRESSED_BYTES: u64 = 512 * 1024 * 1024;

impl TrCatalog {
    /// Encodes the catalog into a Zstd-compressed binary `.wtr` payload with CRC32 checksum.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] on oversized or invalid inputs.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut raw = WireWriter::new();
        raw.write_u32(len_u32(self.loci.len(), "TR locus count")?);
        for locus in self.loci.values() {
            raw.write_str_u32(&locus.trid)?;
            raw.write_str_u32(&locus.contig)?;
            raw.write_u16(locus.contig_id.0);
            raw.write_u32(locus.start_0based);
            raw.write_u32(locus.end_0based_excl);
            raw.write_u32(locus.pathogenic_units.unwrap_or(MISSING_U32));
            raw.write_u16(len_u16(locus.motifs.len(), "TR motif count")?);
            for motif in &locus.motifs {
                raw.write_str_u32(motif)?;
            }
            raw.write_u32(len_u32(locus.calls.len(), "TR call count")?);
            for call in &locus.calls {
                raw.write_u64(call.subject_id.0);
                raw.write_str_u32(&call.sample_name)?;
                raw.write_u32(call.hap1_bp);
                raw.write_u32(call.hap2_bp.unwrap_or(MISSING_U32));
                raw.write_u32(call.hap1_units);
                raw.write_u32(call.hap2_units.unwrap_or(MISSING_U32));
                raw.write_u16(call.hap1_span_reads);
                raw.write_u16(call.hap2_span_reads.unwrap_or(MISSING_U16));
                raw.write_u16(call.hap1_meth_bps.unwrap_or(MISSING_U16));
                raw.write_u16(call.hap2_meth_bps.unwrap_or(MISSING_U16));
                raw.write_u8(u8::from(call.phased));
            }
        }
        let compressed = zstd::bulk::compress(raw.as_slice(), 3)
            .map_err(|e| CoreError::Codec(format!("compress TR catalog: {e}")))?;
        let mut framed = WireWriter::with_capacity(compressed.len().saturating_add(16));
        framed.write_raw(&MAGIC_TR_V1);
        framed.write_bytes_u32(&compressed)?;
        let crc = crc32fast::hash(framed.as_slice());
        framed.write_u32(crc);
        Ok(framed.into_bytes())
    }

    /// Decodes a binary `.wtr` payload written by [`Self::encode`], verifying magic and CRC32.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::ChecksumMismatch`] on corrupt inputs.
    #[expect(clippy::too_many_lines, reason = "validated binary .wtr decoder")]
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        CoreError::reject_newer(MAGIC_TR_V1, bytes)?;
        let payload_len = bytes
            .len()
            .checked_sub(4)
            .ok_or_else(|| CoreError::Codec("truncated TR catalog".to_owned()))?;
        let (body, crc_bytes) = bytes.split_at(payload_len);
        let stored_crc = u32::from_le_bytes(
            crc_bytes
                .try_into()
                .map_err(|_| CoreError::Codec("truncated TR CRC32".to_owned()))?,
        );
        let computed = crc32fast::hash(body);
        if stored_crc != computed {
            return Err(CoreError::ChecksumMismatch {
                expected: stored_crc,
                actual: computed,
            });
        }
        let mut outer = WireCursor::new(body);
        outer.expect_magic(MAGIC_TR_V1)?;
        let compressed = outer.read_bytes_u32()?;
        if outer.remaining() != 0 {
            return Err(CoreError::Codec("trailing bytes in TR catalog".to_owned()));
        }
        let raw = decompress_bounded(compressed, "TR catalog")?;
        let mut cur = WireCursor::new(&raw);
        let locus_count = cur.read_u32()?;
        let mut loci = BTreeMap::new();
        for _ in 0..locus_count {
            let trid = cur.read_str_u32()?;
            let contig = cur.read_str_u32()?;
            let contig_id = ContigId(cur.read_u16()?);
            let start_0based = cur.read_u32()?;
            let end_0based_excl = cur.read_u32()?;
            if end_0based_excl < start_0based {
                return Err(CoreError::Codec("TR locus end < start".to_owned()));
            }
            let path_raw = cur.read_u32()?;
            let pathogenic_units = (path_raw != MISSING_U32).then_some(path_raw);
            let motif_count = cur.read_u16()?;
            let mut motifs = Vec::with_capacity(usize::from(motif_count));
            for _ in 0..motif_count {
                motifs.push(cur.read_str_u32()?);
            }
            let call_count = cur.read_u32()?;
            let mut calls = Vec::with_capacity(usize::try_from(call_count).unwrap_or(0));
            for _ in 0..call_count {
                let subject_id = GlobalSubjectId(cur.read_u64()?);
                let sample_name = cur.read_str_u32()?;
                let hap1_bp = cur.read_u32()?;
                let h2_bp = cur.read_u32()?;
                let hap1_units = cur.read_u32()?;
                let h2_units = cur.read_u32()?;
                let hap1_span_reads = cur.read_u16()?;
                let h2_sd = cur.read_u16()?;
                let h1_am = cur.read_u16()?;
                let h2_am = cur.read_u16()?;
                if (h1_am != MISSING_U16 && h1_am > MAX_METH_BPS)
                    || (h2_am != MISSING_U16 && h2_am > MAX_METH_BPS)
                {
                    return Err(CoreError::Codec(
                        "TR methylation bps out of range".to_owned(),
                    ));
                }
                let phased = cur.read_u8()? != 0;
                calls.push(TrSampleCall {
                    subject_id,
                    sample_name,
                    hap1_bp,
                    hap2_bp: (h2_bp != MISSING_U32).then_some(h2_bp),
                    hap1_units,
                    hap2_units: (h2_units != MISSING_U32).then_some(h2_units),
                    hap1_span_reads,
                    hap2_span_reads: (h2_sd != MISSING_U16).then_some(h2_sd),
                    hap1_meth_bps: (h1_am != MISSING_U16).then_some(h1_am),
                    hap2_meth_bps: (h2_am != MISSING_U16).then_some(h2_am),
                    phased,
                });
            }
            if loci
                .insert(
                    trid.clone(),
                    TrLocusRecord {
                        trid,
                        contig,
                        contig_id,
                        start_0based,
                        end_0based_excl,
                        motifs,
                        pathogenic_units,
                        calls,
                    },
                )
                .is_some()
            {
                return Err(CoreError::Codec("duplicate TRID in TR catalog".to_owned()));
            }
        }
        if cur.remaining() != 0 {
            return Err(CoreError::Codec(
                "trailing bytes in decompressed TR catalog".to_owned(),
            ));
        }
        Ok(Self { loci })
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

fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

fn len_u16(len: usize, context: &'static str) -> Result<u16, CoreError> {
    u16::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Parses a `TRGT`, `ExpansionHunter`, or `GangSTR` VCF text stream into a [`TrCatalog`].
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed header or locus lines.
#[expect(
    clippy::too_many_lines,
    reason = "TRGT/ExpansionHunter/GangSTR VCF record parser"
)]
pub fn parse_trgt_vcf(
    text: &str,
    resolve_subject: &dyn Fn(&str) -> GlobalSubjectId,
    resolve_contig: &dyn Fn(&str) -> ContigId,
) -> Result<TrCatalog, CoreError> {
    let mut samples: Vec<String> = Vec::new();
    let mut catalog = TrCatalog::new();
    for (idx, line) in text.lines().enumerate() {
        let line_no = idx.saturating_add(1);
        if line.is_empty() || line.starts_with("##") {
            continue;
        }
        if let Some(header) = line.strip_prefix("#CHROM\t") {
            samples = header.split('\t').skip(8).map(ToOwned::to_owned).collect();
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.len() < 10 {
            return Err(CoreError::Codec(format!(
                "TRGT VCF line {line_no}: expected >= 10 columns, got {}",
                cols.len()
            )));
        }
        let chrom = cols.first().copied().unwrap_or_default();
        let pos_1based = cols
            .get(1)
            .and_then(|s| s.parse::<u32>().ok())
            .ok_or_else(|| CoreError::Codec(format!("TRGT VCF line {line_no}: invalid POS")))?;
        let ref_seq = cols.get(3).copied().unwrap_or_default();
        let alt_col = cols.get(4).copied().unwrap_or_default();
        let info = cols.get(7).copied().unwrap_or_default();
        let fmt = cols.get(8).copied().unwrap_or_default();

        let start_0based = pos_1based.saturating_sub(1);
        let end_0based_excl = info_value(info, "END")
            .and_then(|v| v.parse::<u32>().ok())
            .unwrap_or_else(|| {
                start_0based.saturating_add(u32::try_from(ref_seq.len().max(1)).unwrap_or(1))
            });
        let trid = info_value(info, "TRID")
            .or_else(|| info_value(info, "VARID"))
            .or_else(|| info_value(info, "REPID"))
            .map_or_else(
                || format!("{chrom}:{start_0based}-{end_0based_excl}"),
                ToOwned::to_owned,
            );
        let motifs: Vec<String> = info_value(info, "MOTIFS")
            .or_else(|| info_value(info, "MOTIF"))
            .or_else(|| info_value(info, "RU"))
            .map_or_else(
                || vec!["N".to_owned()],
                |m| {
                    m.split(',')
                        .filter(|s| !s.is_empty())
                        .map(ToOwned::to_owned)
                        .collect()
                },
            );
        let motif_bp = u32::try_from(motifs.first().map_or(1, |m| m.len().max(1))).unwrap_or(1);
        let alt_lens = allele_lengths_from_ref_alt(ref_seq, alt_col, motif_bp);
        let fmt_keys: Vec<&str> = fmt.split(':').collect();
        let idx_of = |key: &str| fmt_keys.iter().position(|&k| k == key);
        let (gt_i, len_i, mc_i, repcn_i, sd_i, meth_i) = (
            idx_of("GT"),
            idx_of("AL"),
            idx_of("MC"),
            idx_of("REPCN"),
            idx_of("SD"),
            idx_of("AM"),
        );

        let locus = catalog
            .loci
            .entry(trid.clone())
            .or_insert_with(|| TrLocusRecord {
                pathogenic_units: known_pathogenic_units(&trid),
                trid: trid.clone(),
                contig: chrom.to_owned(),
                contig_id: resolve_contig(chrom),
                start_0based,
                end_0based_excl,
                motifs: motifs.clone(),
                calls: Vec::new(),
            });

        for (sample_idx, cell) in cols.iter().skip(9).enumerate() {
            let sample_name = samples
                .get(sample_idx)
                .cloned()
                .unwrap_or_else(|| format!("SAMPLE_{sample_idx}"));
            let fields: Vec<&str> = cell.split(':').collect();
            let field = |i: Option<usize>| i.and_then(|k| fields.get(k).copied());
            let gt = field(gt_i).unwrap_or(".");
            let phased = gt.contains('|');
            let len_vals = field(len_i).map(parse_u32_pair).unwrap_or_default();
            let mc_vals = field(mc_i).map(parse_mc_pair).unwrap_or_default();
            let repcn_vals = field(repcn_i).map(parse_u32_pair).unwrap_or_default();
            let gt_lens = parse_gt_lengths(gt, &alt_lens);

            let (hap1_bp, hap2_bp, hap1_units, hap2_units) = if let Some(&h1_bp) = len_vals.first()
            {
                let h2_bp = len_vals.get(1).copied();
                let h1_u = mc_vals
                    .first()
                    .copied()
                    .or_else(|| repcn_vals.first().copied())
                    .unwrap_or_else(|| h1_bp / motif_bp);
                let h2_u = h2_bp.map(|bp| {
                    mc_vals
                        .get(1)
                        .copied()
                        .or_else(|| repcn_vals.get(1).copied())
                        .unwrap_or_else(|| bp / motif_bp)
                });
                (h1_bp, h2_bp, h1_u, h2_u)
            } else if let Some(&h1_u) = repcn_vals.first().or_else(|| mc_vals.first()) {
                let h2_u = repcn_vals.get(1).or_else(|| mc_vals.get(1)).copied();
                (
                    h1_u.saturating_mul(motif_bp),
                    h2_u.map(|u| u.saturating_mul(motif_bp)),
                    h1_u,
                    h2_u,
                )
            } else if let Some(&h1_bp) = gt_lens.first() {
                let h2_bp = gt_lens.get(1).copied();
                (
                    h1_bp,
                    h2_bp,
                    h1_bp / motif_bp,
                    h2_bp.map(|bp| bp / motif_bp),
                )
            } else {
                continue;
            };

            let sd_vals = field(sd_i).map(parse_u16_pair).unwrap_or_default();
            let hap1_span_reads = sd_vals.first().copied().unwrap_or(1);
            let hap2_span_reads = if hap2_bp.is_some() {
                Some(sd_vals.get(1).copied().unwrap_or(hap1_span_reads))
            } else {
                None
            };
            let meth_vals = field(meth_i).map(parse_meth_bps_pair).unwrap_or_default();
            let hap1_meth_bps = meth_vals.first().copied().flatten();
            let hap2_meth_bps = meth_vals.get(1).copied().flatten();

            locus.calls.push(TrSampleCall {
                subject_id: resolve_subject(&sample_name),
                sample_name,
                hap1_bp,
                hap2_bp,
                hap1_units,
                hap2_units,
                hap1_span_reads,
                hap2_span_reads,
                hap1_meth_bps,
                hap2_meth_bps,
                phased,
            });
        }
        locus
            .calls
            .sort_by(|a, b| a.sample_name.cmp(&b.sample_name));
    }
    Ok(catalog)
}

fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split(';').find_map(|item| {
        let (k, v) = item.split_once('=')?;
        (k == key).then_some(v)
    })
}

fn parse_u32_pair(raw: &str) -> Vec<u32> {
    raw.split([',', '/', '|'])
        .filter_map(|tok| tok.parse::<u32>().ok())
        .collect()
}

fn parse_mc_pair(raw: &str) -> Vec<u32> {
    raw.split([',', '/', '|'])
        .filter_map(|tok| {
            let parts: Vec<u32> = tok
                .split('_')
                .filter_map(|sub| sub.parse::<u32>().ok())
                .collect();
            (!parts.is_empty()).then(|| parts.into_iter().fold(0_u32, u32::saturating_add))
        })
        .collect()
}

fn parse_u16_pair(raw: &str) -> Vec<u16> {
    raw.split([',', '/', '|'])
        .filter_map(|tok| tok.parse::<u16>().ok())
        .collect()
}

fn parse_meth_bps_pair(raw: &str) -> Vec<Option<u16>> {
    raw.split([',', '/', '|'])
        .map(|tok| {
            let val = tok.parse::<f64>().ok().filter(|v| v.is_finite())?;
            let clamped = val.clamp(0.0, 1.0);
            let scaled = (clamped * f64::from(MAX_METH_BPS)).round();
            if scaled >= 0.0 && scaled <= f64::from(MAX_METH_BPS) {
                #[expect(
                    clippy::cast_possible_truncation,
                    clippy::cast_sign_loss,
                    reason = "clamped and rounded within 0..=10000"
                )]
                Some(scaled as u16)
            } else {
                None
            }
        })
        .collect()
}

fn allele_lengths_from_ref_alt(ref_seq: &str, alt_col: &str, motif_bp: u32) -> Vec<u32> {
    let mut lens = vec![u32::try_from(ref_seq.len()).unwrap_or(0)];
    for alt in alt_col.split(',') {
        if let Some(inner) = alt.strip_prefix("<STR").and_then(|s| s.strip_suffix('>'))
            && let Ok(units) = inner.parse::<u32>()
        {
            lens.push(units.saturating_mul(motif_bp));
        } else {
            lens.push(u32::try_from(alt.len()).unwrap_or(0));
        }
    }
    lens
}

fn parse_gt_lengths(gt: &str, allele_lens: &[u32]) -> Vec<u32> {
    gt.split(['/', '|'])
        .filter_map(|tok| {
            let idx = tok.parse::<usize>().ok()?;
            allele_lens.get(idx).copied()
        })
        .collect()
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;
    use crate::analytics_tr::TrOutlierQuery;

    const SAMPLE_TRGT: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=TRID,Number=1,Type=String,Description=\"TR ID\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##INFO=<ID=MOTIFS,Number=.,Type=String,Description=\"Motifs\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">
##FORMAT=<ID=AL,Number=.,Type=Integer,Description=\"Allele lengths\">
##FORMAT=<ID=MC,Number=.,Type=String,Description=\"Motif counts\">
##FORMAT=<ID=SD,Number=.,Type=Integer,Description=\"Spanning depth\">
##FORMAT=<ID=AM,Number=.,Type=Float,Description=\"Average methylation\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\tPROBAND
chrX\t147912051\t.\tCGG\t<STR30>,<STR260>\t.\tPASS\tTRID=FMR1_CGG;END=147912110;MOTIFS=CGG\tGT:AL:MC:SD:AM\t1|1:90,93:30,31:18,16:0.08,0.10\t1|1:87,90:29,30:14,15:0.09,0.07\t1|1:90,96:30,32:20,19:0.11,0.12\t1|1:93,93:31,31:17,15:0.10,0.09\t1|2:90,780:30,260:15,12:0.11,0.92
";

    #[test]
    fn trgt_parse_wire_roundtrip_and_outlier_detection() {
        let cat = parse_trgt_vcf(
            SAMPLE_TRGT,
            &|name| GlobalSubjectId(u64::from(crc32fast::hash(name.as_bytes()))),
            &|_| ContigId(22),
        )
        .unwrap();
        assert_eq!(cat.len(), 1);
        let bytes = cat.encode().unwrap();
        let decoded = TrCatalog::decode(&bytes).unwrap();
        assert_eq!(cat, decoded);

        let hits = decoded.query_outliers(&TrOutlierQuery {
            min_z_score: Some(5.0),
            min_span_reads: 5,
            ..TrOutlierQuery::default()
        });
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].sample_name, "PROBAND");
        assert_eq!(hits[0].max_units, 260);
        assert!(hits[0].pathogenic_flag);
        assert!(hits[0].z_score > 100.0);
        assert!((hits[0].hap2_meth.unwrap() - 0.92).abs() < 1e-3);

        // Corrupt CRC and truncated payload must fail closed.
        let mut flipped = bytes.clone();
        let last = flipped.len() - 1;
        flipped[last] ^= 0xFF;
        assert!(TrCatalog::decode(&flipped).is_err());
        assert!(TrCatalog::decode(&bytes[..4]).is_err());
    }
}
