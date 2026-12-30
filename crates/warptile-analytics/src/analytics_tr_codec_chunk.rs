//! `WTRG\x02` chunk-level encoder, decoder, and size estimator.

use std::collections::BTreeMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{ContigId, CoreError, EnvelopeCryptor, GlobalSubjectId};

use super::codec::{chunk_aad, len_u16, len_u32, seal_and_compress};
use super::{TrAlleleCall, TrCallFlags, TrLocusRecord, TrSampleCall, TrVntrMut};

const MAX_BPS: u16 = 10_000;
const MISSING_U16: u16 = u16::MAX;
const MISSING_U32: u32 = u32::MAX;

pub(super) fn estimate_locus_bytes(locus: &TrLocusRecord) -> usize {
    let base = 40_usize
        .saturating_add(locus.trid.len())
        .saturating_add(locus.contig.len())
        .saturating_add(
            locus
                .motifs
                .iter()
                .map(|m| m.len().saturating_add(4))
                .sum::<usize>(),
        )
        .saturating_add(
            locus
                .vntr_muts
                .iter()
                .map(|m| {
                    24_usize
                        .saturating_add(m.gt.len())
                        .saturating_add(m.filter.len())
                        .saturating_add(m.info.len())
                })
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
                        25_usize.saturating_add(a.motif_counts.len().saturating_mul(4))
                    })
                })
                .sum();
            22_usize
                .saturating_add(c.sample_name.len())
                .saturating_add(c.tralala_meta.len())
                .saturating_add(allele_bytes)
        })
        .sum();
    base.saturating_add(calls)
}

pub(super) fn encode_tr_chunk_v2(
    loci: &[&TrLocusRecord],
    chunk_idx: u32,
    aad_prefix: &[u8],
    cryptor: Option<&dyn EnvelopeCryptor>,
) -> Result<Vec<u8>, CoreError> {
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
            raw.write_u16(call.gq.unwrap_or(MISSING_U16));
            raw.write_u16(call.flags.bits());
            raw.write_str_u32(&call.tralala_meta)?;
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
                    raw.write_u32(a.repcn.unwrap_or(MISSING_U32));
                    raw.write_u32(a.ci_lo.unwrap_or(MISSING_U32));
                    raw.write_u32(a.ci_hi.unwrap_or(MISSING_U32));
                    raw.write_u16(a.ap_bps.unwrap_or(MISSING_U16));
                    raw.write_u16(a.span_reads.unwrap_or(MISSING_U16));
                    raw.write_u16(a.meth_bps.unwrap_or(MISSING_U16));
                } else {
                    raw.write_u8(0);
                }
            }
        }
        raw.write_u32(len_u32(locus.vntr_muts.len(), "TR VNTRMUT count")?);
        for m in &locus.vntr_muts {
            raw.write_u64(m.subject_id.0);
            raw.write_u32(m.pos_0based);
            raw.write_str_u32(&m.gt)?;
            raw.write_str_u32(&m.filter)?;
            raw.write_str_u32(&m.info)?;
        }
    }
    seal_and_compress(
        raw.as_slice(),
        &chunk_aad(aad_prefix, chunk_idx),
        cryptor,
        "TR v2 chunk",
    )
}

#[expect(
    clippy::too_many_lines,
    reason = "bounded wire decoder for WTRG v2 chunk"
)]
pub(super) fn decode_tr_chunk_v2(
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
                .min(cur.remaining() / 22),
        );
        for _ in 0..call_count {
            let subject_id = GlobalSubjectId(cur.read_u64()?);
            let sample_name = cur.read_str_u32()?;
            let phased = cur.read_u8()? != 0;
            let gq_raw = cur.read_u16()?;
            let gq = (gq_raw != MISSING_U16).then_some(gq_raw);
            let flags = TrCallFlags::from_bits_truncate(cur.read_u16()?);
            let tralala_meta = cur.read_str_u32()?;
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
                let repcn_raw = cur.read_u32()?;
                let ci_lo_raw = cur.read_u32()?;
                let ci_hi_raw = cur.read_u32()?;
                let ap_raw = cur.read_u16()?;
                let sd_raw = cur.read_u16()?;
                let meth_raw = cur.read_u16()?;
                if ap_raw != MISSING_U16 && ap_raw > MAX_BPS {
                    return Err(CoreError::Codec(
                        "TR allele purity bps out of range".to_owned(),
                    ));
                }
                if meth_raw != MISSING_U16 && meth_raw > MAX_BPS {
                    return Err(CoreError::Codec(
                        "TR methylation bps out of range".to_owned(),
                    ));
                }
                alleles.push(Some(TrAlleleCall {
                    length_bp,
                    motif_counts,
                    span_reads: (sd_raw != MISSING_U16).then_some(sd_raw),
                    meth_bps: (meth_raw != MISSING_U16).then_some(meth_raw),
                    repcn: (repcn_raw != MISSING_U32).then_some(repcn_raw),
                    ci_lo: (ci_lo_raw != MISSING_U32).then_some(ci_lo_raw),
                    ci_hi: (ci_hi_raw != MISSING_U32).then_some(ci_hi_raw),
                    ap_bps: (ap_raw != MISSING_U16).then_some(ap_raw),
                }));
            }
            calls.push(TrSampleCall {
                subject_id,
                sample_name,
                alleles,
                phased,
                gq,
                flags,
                tralala_meta,
            });
        }
        let vmut_count = cur.read_u32()?;
        let mut vntr_muts = Vec::with_capacity(
            usize::try_from(vmut_count)
                .unwrap_or(0)
                .min(cur.remaining() / 24),
        );
        for _ in 0..vmut_count {
            let subject_id = GlobalSubjectId(cur.read_u64()?);
            let pos_0based = cur.read_u32()?;
            let gt = cur.read_str_u32()?;
            let filter = cur.read_str_u32()?;
            let info = cur.read_str_u32()?;
            vntr_muts.push(TrVntrMut {
                subject_id,
                pos_0based,
                gt,
                filter,
                info,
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
                    vntr_muts,
                },
            )
            .is_some()
        {
            return Err(CoreError::Codec(
                "duplicate TRID in TR v2 catalog".to_owned(),
            ));
        }
    }
    if cur.remaining() != 0 {
        return Err(CoreError::Codec(
            "trailing bytes in decompressed TR v2 chunk".to_owned(),
        ));
    }
    Ok(())
}
