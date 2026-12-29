//! Streaming `TRGT` / `ExpansionHunter` / `GangSTR` VCF parser and bounded multi-chunk `.wtr`
//! binary wire codec for [`TrCatalog`].

use std::collections::BTreeMap;
use std::io::{BufRead, Cursor, Read as _};

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, GlobalSubjectId};

use super::{
    MAGIC_TR_V1, TrAlleleCall, TrCatalog, TrLocusRecord, TrSampleCall, known_pathogenic_units,
};

const MAX_METH_BPS: u16 = 10_000;
const MISSING_U16: u16 = u16::MAX;
const MISSING_U32: u32 = u32::MAX;
/// Maximum uncompressed size of any single `.wtr` chunk (enforced on both encode and decode).
const MAX_CHUNK_RAW_BYTES: u64 = 64 * 1024 * 1024;
const TARGET_CHUNK_RAW_BYTES: usize = 32 * 1024 * 1024;

impl TrCatalog {
    /// Encodes the catalog into a multi-chunk Zstd-compressed binary `.wtr` payload with CRC32
    /// checksum. Every chunk is strictly bounded to `<= 64 MiB` uncompressed before writing so
    /// large WGS tandem-repeat cohorts always round-trip cleanly.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] or [`CoreError::Codec`] if a single locus exceeds
    /// the chunk limit or compression fails.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        self.encode_with_target_chunk_bytes(TARGET_CHUNK_RAW_BYTES)
    }

    pub(crate) fn encode_with_target_chunk_bytes(
        &self,
        target_chunk_bytes: usize,
    ) -> Result<Vec<u8>, CoreError> {
        let mut chunks: Vec<Vec<u8>> = Vec::new();
        let mut batch: Vec<&TrLocusRecord> = Vec::new();
        let mut est_bytes = 4_usize;

        for locus in self.loci.values() {
            let locus_est = estimate_locus_bytes(locus);
            if !batch.is_empty() && est_bytes.saturating_add(locus_est) > target_chunk_bytes {
                chunks.push(encode_tr_chunk(&batch)?);
                batch.clear();
                est_bytes = 4;
            }
            batch.push(locus);
            est_bytes = est_bytes.saturating_add(locus_est);
        }
        if !batch.is_empty() {
            chunks.push(encode_tr_chunk(&batch)?);
        }

        let total_cap: usize = chunks.iter().map(|c| c.len().saturating_add(4)).sum();
        let mut framed = WireWriter::with_capacity(total_cap.saturating_add(16));
        framed.write_raw(&MAGIC_TR_V1);
        framed.write_u32(len_u32(chunks.len(), "TR chunk count")?);
        for chunk in &chunks {
            framed.write_bytes_u32(chunk)?;
        }
        let crc = crc32fast::hash(framed.as_slice());
        framed.write_u32(crc);
        Ok(framed.into_bytes())
    }

    /// Decodes a multi-chunk binary `.wtr` payload written by [`Self::encode`], verifying magic,
    /// CRC32, bounded decompression, and bounded preallocation.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::ChecksumMismatch`] on corrupt inputs.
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
        let chunk_count = outer.read_u32()?;
        let mut loci = BTreeMap::new();
        for _ in 0..chunk_count {
            let compressed = outer.read_bytes_u32()?;
            let raw = decompress_bounded(compressed, "TR catalog chunk")?;
            decode_tr_chunk(&raw, &mut loci)?;
        }
        if outer.remaining() != 0 {
            return Err(CoreError::Codec("trailing bytes in TR catalog".to_owned()));
        }
        Ok(Self { loci })
    }
}

fn estimate_locus_bytes(locus: &TrLocusRecord) -> usize {
    let base = 32_usize
        .saturating_add(locus.trid.len())
        .saturating_add(locus.contig.len())
        .saturating_add(
            locus
                .motifs
                .iter()
                .map(|m| m.len().saturating_add(4))
                .sum::<usize>(),
        );
    let calls: usize = locus
        .calls
        .iter()
        .map(|c| {
            let allele_bytes: usize = c
                .alleles
                .iter()
                .map(|slot| {
                    slot.as_ref().map_or(1, |a| {
                        11_usize.saturating_add(a.motif_counts.len().saturating_mul(4))
                    })
                })
                .sum();
            14_usize
                .saturating_add(c.sample_name.len())
                .saturating_add(allele_bytes)
        })
        .sum();
    base.saturating_add(calls)
}

fn encode_tr_chunk(loci: &[&TrLocusRecord]) -> Result<Vec<u8>, CoreError> {
    let mut raw = WireWriter::new();
    raw.write_u32(len_u32(loci.len(), "TR chunk locus count")?);
    for locus in loci {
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
            raw.write_u8(u8::from(call.phased));
            raw.write_u8(u8::try_from(call.alleles.len()).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "TR allele ploidy",
                }
            })?);
            for slot in &call.alleles {
                if let Some(a) = slot {
                    raw.write_u8(1);
                    raw.write_u32(a.length_bp);
                    raw.write_u16(len_u16(a.motif_counts.len(), "TR motif count vec")?);
                    for &mc in &a.motif_counts {
                        raw.write_u32(mc);
                    }
                    raw.write_u16(a.span_reads.unwrap_or(MISSING_U16));
                    raw.write_u16(a.meth_bps.unwrap_or(MISSING_U16));
                } else {
                    raw.write_u8(0);
                }
            }
        }
    }
    if u64::try_from(raw.as_slice().len()).unwrap_or(u64::MAX) > MAX_CHUNK_RAW_BYTES {
        return Err(CoreError::Codec(format!(
            "TR catalog chunk exceeds {MAX_CHUNK_RAW_BYTES} byte uncompressed limit"
        )));
    }
    zstd::bulk::compress(raw.as_slice(), 3)
        .map_err(|e| CoreError::Codec(format!("compress TR catalog: {e}")))
}

fn decode_tr_chunk(
    raw: &[u8],
    loci: &mut BTreeMap<String, TrLocusRecord>,
) -> Result<(), CoreError> {
    let mut cur = WireCursor::new(raw);
    let locus_count = cur.read_u32()?;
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
        let mut motifs = Vec::with_capacity(usize::from(motif_count).min(cur.remaining() / 4));
        for _ in 0..motif_count {
            motifs.push(cur.read_str_u32()?);
        }
        let call_count = cur.read_u32()?;
        let cap = usize::try_from(call_count)
            .unwrap_or(0)
            .min(cur.remaining() / 14);
        let mut calls = Vec::with_capacity(cap);
        for _ in 0..call_count {
            let subject_id = GlobalSubjectId(cur.read_u64()?);
            let sample_name = cur.read_str_u32()?;
            let phased = cur.read_u8()? != 0;
            let ploidy = cur.read_u8()?;
            let mut alleles = Vec::with_capacity(usize::from(ploidy).min(cur.remaining()));
            for _ in 0..ploidy {
                let present = cur.read_u8()?;
                if present == 0 {
                    alleles.push(None);
                    continue;
                }
                if present != 1 {
                    return Err(CoreError::Codec(
                        "invalid TR allele presence flag".to_owned(),
                    ));
                }
                let length_bp = cur.read_u32()?;
                let mc_len = cur.read_u16()?;
                let mut motif_counts =
                    Vec::with_capacity(usize::from(mc_len).min(cur.remaining() / 4));
                for _ in 0..mc_len {
                    motif_counts.push(cur.read_u32()?);
                }
                let sd_raw = cur.read_u16()?;
                let am_raw = cur.read_u16()?;
                if am_raw != MISSING_U16 && am_raw > MAX_METH_BPS {
                    return Err(CoreError::Codec(
                        "TR methylation bps out of range".to_owned(),
                    ));
                }
                alleles.push(Some(TrAlleleCall {
                    length_bp,
                    motif_counts,
                    span_reads: (sd_raw != MISSING_U16).then_some(sd_raw),
                    meth_bps: (am_raw != MISSING_U16).then_some(am_raw),
                }));
            }
            calls.push(TrSampleCall {
                subject_id,
                sample_name,
                alleles,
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
            "trailing bytes in decompressed TR catalog chunk".to_owned(),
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

fn len_u32(len: usize, context: &'static str) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

fn len_u16(len: usize, context: &'static str) -> Result<u16, CoreError> {
    u16::try_from(len).map_err(|_| CoreError::IntegerOverflow { context })
}

/// Parses a `TRGT`, `ExpansionHunter`, or `GangSTR` VCF text slice into a [`TrCatalog`].
///
/// # Errors
/// Returns [`CoreError::Codec`] or resolver errors on malformed header, unknown contig/sample,
/// or malformed locus lines.
pub fn parse_trgt_vcf(
    text: &str,
    resolve_subject: &dyn Fn(&str) -> Result<GlobalSubjectId, CoreError>,
    resolve_contig: &dyn Fn(&str) -> Result<ContigId, CoreError>,
) -> Result<TrCatalog, CoreError> {
    parse_trgt_vcf_reader(
        Cursor::new(text.as_bytes()),
        resolve_subject,
        resolve_contig,
    )
}

/// Streams a `TRGT`, `ExpansionHunter`, or `GangSTR` VCF from `reader` line by line without
/// materializing the full file into memory.
///
/// # Errors
/// Returns I/O, [`CoreError::Codec`], or resolver errors.
#[expect(
    clippy::too_many_lines,
    reason = "streaming TRGT/ExpansionHunter/GangSTR VCF parser"
)]
pub fn parse_trgt_vcf_reader<R: BufRead>(
    mut reader: R,
    resolve_subject: &dyn Fn(&str) -> Result<GlobalSubjectId, CoreError>,
    resolve_contig: &dyn Fn(&str) -> Result<ContigId, CoreError>,
) -> Result<TrCatalog, CoreError> {
    let mut samples: Vec<(String, GlobalSubjectId)> = Vec::new();
    let mut catalog = TrCatalog::new();
    let mut buf = String::new();
    let mut line_no = 0_usize;

    loop {
        buf.clear();
        let n = reader
            .read_line(&mut buf)
            .map_err(|e| CoreError::Storage(format!("read TR VCF: {e}")))?;
        if n == 0 {
            break;
        }
        line_no = line_no.saturating_add(1);
        let line = buf.trim_end_matches(['\r', '\n']);
        if line.is_empty() || line.starts_with("##") {
            continue;
        }
        if let Some(header) = line.strip_prefix("#CHROM\t") {
            samples.clear();
            for name in header.split('\t').skip(8) {
                let sid = resolve_subject(name)?;
                samples.push((name.to_owned(), sid));
            }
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
        let contig_id = resolve_contig(chrom)?;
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
        let primary_motif = motifs.first().map_or("N", String::as_str);
        // A-M7: coordinate + motif fallback for GangSTR records lacking TRID/VARID/REPID.
        let trid = info_value(info, "TRID")
            .or_else(|| info_value(info, "VARID"))
            .or_else(|| info_value(info, "REPID"))
            .map_or_else(
                || format!("{chrom}:{start_0based}-{end_0based_excl}:{primary_motif}"),
                ToOwned::to_owned,
            );
        let motif_bp = u32::try_from(primary_motif.len().max(1)).unwrap_or(1);
        let alt_lens = allele_lengths_from_ref_alt(ref_seq, alt_col, motif_bp);
        let fmt_keys: Vec<&str> = fmt.split(':').collect();
        let idx_of = |key: &str| fmt_keys.iter().position(|&k| k == key);
        let (gt_i, len_i, mc_i, repcn_i, sd_i, adsp_i, meth_i) = (
            idx_of("GT"),
            idx_of("AL"),
            idx_of("MC"),
            idx_of("REPCN"),
            idx_of("SD"),
            idx_of("ADSP"),
            idx_of("AM"),
        );

        let locus = catalog
            .loci
            .entry(trid.clone())
            .or_insert_with(|| TrLocusRecord {
                pathogenic_units: known_pathogenic_units(&trid, &motifs),
                trid: trid.clone(),
                contig: chrom.to_owned(),
                contig_id,
                start_0based,
                end_0based_excl,
                motifs: motifs.clone(),
                calls: Vec::new(),
            });

        for (sample_idx, cell) in cols.iter().skip(9).enumerate() {
            let (sample_name, subject_id) = samples.get(sample_idx).cloned().ok_or_else(|| {
                CoreError::Codec(format!(
                    "TRGT VCF line {line_no}: sample column {sample_idx} exceeds header"
                ))
            })?;
            let fields: Vec<&str> = cell.split(':').collect();
            let field = |i: Option<usize>| i.and_then(|k| fields.get(k).copied());
            let gt = field(gt_i).unwrap_or(".");
            let phased = gt.contains('|');
            let len_vals = field(len_i).map(parse_u32_opt_pair).unwrap_or_default();
            let mc_vals = field(mc_i).map(parse_mc_opt_pair).unwrap_or_default();
            let repcn_vals = field(repcn_i).map(parse_u32_opt_pair).unwrap_or_default();
            let gt_lens = parse_gt_opt_lengths(gt, &alt_lens);
            // A-M5/M6: per-allele spanning reads from SD or ExpansionHunter ADSP (Option<u16>).
            let sd_vals = field(sd_i)
                .or_else(|| field(adsp_i))
                .map(parse_u16_opt_pair)
                .unwrap_or_default();
            let meth_vals = field(meth_i).map(parse_meth_bps_pair).unwrap_or_default();

            let ploidy = len_vals
                .len()
                .max(mc_vals.len())
                .max(repcn_vals.len())
                .max(gt_lens.len());
            if ploidy == 0 {
                continue;
            }
            let mut alleles: Vec<Option<TrAlleleCall>> = Vec::with_capacity(ploidy);
            let mut any_called = false;
            for h in 0..ploidy {
                let bp_opt = len_vals.get(h).copied().flatten();
                let mc_opt = mc_vals.get(h).and_then(Clone::clone);
                let repcn_opt = repcn_vals.get(h).copied().flatten();
                let gt_bp_opt = gt_lens.get(h).copied().flatten();
                let (length_bp, motif_counts) = if let Some(bp) = bp_opt {
                    let counts = mc_opt.unwrap_or_else(|| {
                        if locus.motifs.len() == 1 {
                            vec![repcn_opt.unwrap_or_else(|| bp / motif_bp)]
                        } else {
                            Vec::new()
                        }
                    });
                    (bp, counts)
                } else if let Some(counts) = mc_opt {
                    let bp = counts
                        .iter()
                        .zip(locus.motifs.iter())
                        .map(|(&c, m)| c.saturating_mul(u32::try_from(m.len().max(1)).unwrap_or(1)))
                        .fold(0_u32, u32::saturating_add);
                    let bp = if bp > 0 {
                        bp
                    } else {
                        counts
                            .first()
                            .copied()
                            .unwrap_or(0)
                            .saturating_mul(motif_bp)
                    };
                    (bp, counts)
                } else if let Some(u) = repcn_opt {
                    let counts = if locus.motifs.len() == 1 {
                        vec![u]
                    } else {
                        Vec::new()
                    };
                    (u.saturating_mul(motif_bp), counts)
                } else if let Some(bp) = gt_bp_opt {
                    let counts = if locus.motifs.len() == 1 {
                        vec![bp / motif_bp]
                    } else {
                        Vec::new()
                    };
                    (bp, counts)
                } else {
                    alleles.push(None);
                    continue;
                };
                any_called = true;
                alleles.push(Some(TrAlleleCall {
                    length_bp,
                    motif_counts,
                    span_reads: sd_vals.get(h).copied().flatten(),
                    meth_bps: meth_vals.get(h).copied().flatten(),
                }));
            }
            if !any_called {
                continue;
            }
            locus.calls.push(TrSampleCall {
                subject_id,
                sample_name,
                alleles,
                phased,
            });
        }
        locus.calls.sort_by_key(|c| c.subject_id);
    }
    Ok(catalog)
}

fn info_value<'a>(info: &'a str, key: &str) -> Option<&'a str> {
    info.split(';').find_map(|item| {
        let (k, v) = item.split_once('=')?;
        (k == key).then_some(v)
    })
}

fn parse_u32_opt_pair(raw: &str) -> Vec<Option<u32>> {
    raw.split([',', '/', '|'])
        .map(|tok| tok.parse::<u32>().ok())
        .collect()
}

/// Parses `FORMAT/MC` preserving missing alleles (`None`) and per-motif counts (`30_10` -> `vec![30, 10]`).
fn parse_mc_opt_pair(raw: &str) -> Vec<Option<Vec<u32>>> {
    raw.split([',', '/', '|'])
        .map(|tok| {
            let trimmed = tok.trim();
            if trimmed.is_empty() || trimmed == "." {
                return None;
            }
            let parts: Option<Vec<u32>> = trimmed
                .split('_')
                .map(|sub| sub.parse::<u32>().ok())
                .collect();
            parts.filter(|v| !v.is_empty())
        })
        .collect()
}

fn parse_u16_opt_pair(raw: &str) -> Vec<Option<u16>> {
    raw.split([',', '/', '|'])
        .map(|tok| tok.parse::<u16>().ok())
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

fn parse_gt_opt_lengths(gt: &str, allele_lens: &[u32]) -> Vec<Option<u32>> {
    gt.split(['/', '|'])
        .map(|tok| {
            let idx = tok.parse::<usize>().ok()?;
            allele_lens.get(idx).copied()
        })
        .collect()
}
