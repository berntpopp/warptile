//! Legacy `WTRG\x01` tandem-repeat catalog wire codec (read compatibility + v1 test encoder).

use std::collections::BTreeMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, GlobalSubjectId};

use super::codec::{decompress_bounded, len_u16, len_u32};
use super::{MAGIC_TR_V1, TrAlleleCall, TrCallFlags, TrCatalog, TrLocusRecord, TrSampleCall};

const MAX_BPS: u16 = 10_000;
const MISSING_U16: u16 = u16::MAX;
const MISSING_U32: u32 = u32::MAX;

pub(super) fn encode_v1_catalog(catalog: &TrCatalog) -> Result<Vec<u8>, CoreError> {
    let batch: Vec<&TrLocusRecord> = catalog.loci.values().collect();
    let chunks = if batch.is_empty() {
        Vec::new()
    } else {
        vec![encode_tr_chunk_v1(&batch)?]
    };
    let mut framed = WireWriter::new();
    framed.write_raw(&MAGIC_TR_V1);
    framed.write_u32(len_u32(chunks.len(), "TR v1 chunk count")?);
    for chunk in &chunks {
        framed.write_bytes_u32(chunk)?;
    }
    let crc = crc32fast::hash(framed.as_slice());
    framed.write_u32(crc);
    Ok(framed.into_bytes())
}

pub(super) fn decode_v1_body(body: &[u8]) -> Result<TrCatalog, CoreError> {
    let mut outer = WireCursor::new(body);
    outer.expect_magic(MAGIC_TR_V1)?;
    let chunk_count = outer.read_u32()?;
    let mut loci = BTreeMap::new();
    for _ in 0..chunk_count {
        let compressed = outer.read_bytes_u32()?;
        let raw = decompress_bounded(compressed, "TR catalog v1 chunk")?;
        decode_tr_chunk_v1(&raw, &mut loci)?;
    }
    if outer.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in TR v1 catalog".to_owned(),
        ));
    }
    Ok(TrCatalog { loci })
}

fn encode_tr_chunk_v1(loci: &[&TrLocusRecord]) -> Result<Vec<u8>, CoreError> {
    let mut raw = WireWriter::new();
    raw.write_u32(len_u32(loci.len(), "TR v1 locus count")?);
    for locus in loci {
        raw.write_str_u32(&locus.trid)?;
        raw.write_str_u32(&locus.contig)?;
        raw.write_u16(locus.contig_id.0);
        raw.write_u32(locus.start_0based);
        raw.write_u32(locus.end_0based_excl);
        raw.write_u32(locus.pathogenic_units.unwrap_or(MISSING_U32));
        raw.write_u16(len_u16(locus.motifs.len(), "TR v1 motif count")?);
        for motif in &locus.motifs {
            raw.write_str_u32(motif)?;
        }
        raw.write_u32(len_u32(locus.calls.len(), "TR v1 call count")?);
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
                    raw.write_u16(len_u16(a.motif_counts.len(), "TR v1 mc len")?);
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
    zstd::bulk::compress(raw.as_slice(), 3)
        .map_err(|e| CoreError::Codec(format!("compress TR v1 catalog: {e}")))
}

#[expect(
    clippy::too_many_lines,
    reason = "bounded wire decoder for WTRG v1 chunk"
)]
fn decode_tr_chunk_v1(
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
        let mut calls = Vec::with_capacity(
            usize::try_from(call_count)
                .unwrap_or(0)
                .min(cur.remaining() / 14),
        );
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
                if am_raw != MISSING_U16 && am_raw > MAX_BPS {
                    return Err(CoreError::Codec(
                        "TR methylation bps out of range".to_owned(),
                    ));
                }
                alleles.push(Some(TrAlleleCall {
                    length_bp,
                    motif_counts,
                    span_reads: (sd_raw != MISSING_U16).then_some(sd_raw),
                    meth_bps: (am_raw != MISSING_U16).then_some(am_raw),
                    repcn: None,
                    ci_lo: None,
                    ci_hi: None,
                    ap_bps: None,
                }));
            }
            calls.push(TrSampleCall {
                subject_id,
                sample_name,
                alleles,
                phased,
                gq: None,
                flags: TrCallFlags::PASS,
                tralala_meta: String::new(),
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
                    vntr_muts: Vec::new(),
                },
            )
            .is_some()
        {
            return Err(CoreError::Codec(
                "duplicate TRID in TR v1 catalog".to_owned(),
            ));
        }
    }
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in decompressed TR v1 chunk".to_owned(),
        ));
    }
    Ok(())
}
