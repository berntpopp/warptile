//! Chunk draining, cohort site extraction, and per-sample [`SealedContigChunk`] buffering for
//! zero-recompression streaming bulk `VCF`/`BCF` ingestion.

use std::collections::BTreeMap;

use warptile_capsule::{SealedContigChunk, WarpCapsuleData, WarpCapsuleWriter};
use warptile_catalog::{CallsetSubmission, Fact, derive_callset_facts};
use warptile_core::{
    AlleleFlags, AllelePayload, CapsuleVariantRecord, ContigId, CoreError, EnvelopeCryptor,
    ExtTagValue, LocusAnchor, SubjectStripeId, SvClaim, VariantClass, WindowId,
};

use crate::vcf_export::CohortVariantSite;
use crate::vcf_tags::{TAG_ORIG_REF, TAG_SYM_ALT};

/// Per-sample accumulator of pre-sealed contig chunks and monotonic chunk ordinals.
#[derive(Debug, Default)]
pub(super) struct SampleChunkBuffer {
    pub(super) chunks: Vec<SealedContigChunk>,
    pub(super) next_chunk_ord: BTreeMap<ContigId, u16>,
}

/// Output produced when draining one sample's completed window chunk.
pub(super) type SampleChunkOut = (SubjectStripeId, usize, usize, Vec<(WindowId, Fact)>);

/// Drains `cap`'s accumulated records/blocks/spanning-deletions/witnesses for a completed window
/// batch, derives index facts, and (unless `skip_capsule_sealing` is set for locus-only
/// `StorageProfile`s) seals each contig group once into `buf` using `cap.mode`.
pub(super) fn drain_sample_chunk(
    cap: &mut WarpCapsuleData,
    buf: &mut SampleChunkBuffer,
    min_dp: u32,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
    skip_capsule_sealing: bool,
) -> Result<SampleChunkOut, CoreError> {
    let stripe = cap.subject.stripe_id()?;
    let recs = std::mem::take(&mut cap.records);
    let rbs = std::mem::take(&mut cap.ref_blocks);
    let spans = std::mem::take(&mut cap.spanning_deletions);
    let wits = std::mem::take(&mut cap.witnesses);
    let (record_count, block_count) = (recs.len(), rbs.len());
    if recs.is_empty() && rbs.is_empty() && spans.is_empty() && wits.is_empty() {
        return Ok((stripe, 0, 0, Vec::new()));
    }
    let mut sub = CallsetSubmission::new(cap.callset_id, cap.subject, cap.modality, cap.partition);
    sub.header_template_sha256 = Some(cap.header_template_sha256);
    sub.records = recs;
    sub.ref_blocks = rbs;
    sub.spanning_deletions = spans;
    sub.witnesses = wits;
    let derived = derive_callset_facts(&sub, min_dp)?;

    if !skip_capsule_sealing {
        let mut temp = WarpCapsuleData::new(cap.callset_id, cap.subject, cap.modality, cap.mode);
        temp.catalog_epoch = cap.catalog_epoch;
        temp.partition = cap.partition;
        temp.header_template_sha256 = cap.header_template_sha256;
        temp.provenance.clone_from(&cap.provenance);
        temp.records = sub.records;
        temp.ref_blocks = sub.ref_blocks;
        temp.spanning_deletions = sub.spanning_deletions;
        temp.witnesses = sub.witnesses;
        let sealed = WarpCapsuleWriter::seal_chunks_from_data(
            &temp,
            cryptor,
            raw_sections,
            &mut buf.next_chunk_ord,
        )?;
        buf.chunks.extend(sealed);
    }
    Ok((
        stripe,
        record_count,
        block_count,
        derived.into_iter().collect(),
    ))
}

/// Extracts an indexable [`CohortVariantSite`] from a capsule variant record, returning `None`
/// for spanning-deletion `*`, pure `0/0` non-fractional records, or graph-snarl anchors.
pub(super) fn extract_cohort_site(rec: &CapsuleVariantRecord) -> Option<CohortVariantSite> {
    if rec.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
        || (rec.gt.is_hom_ref() && rec.somatic_vaf.is_none() && rec.heteroplasmy.is_none())
    {
        return None;
    }
    let (contig, pos_0based) = match rec.anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => (contig, pos_0based),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => (contig, start_0based),
        LocusAnchor::GraphSnarl { .. } => return None,
    };
    let tag = |key: &str| {
        rec.ext_tags.iter().find_map(|(k, v)| match v {
            ExtTagValue::Str(s) if k == key => Some(s.as_str()),
            _ => None,
        })
    };
    let orig_ref = || tag(TAG_ORIG_REF).map_or_else(|| b"N".to_vec(), |s| s.as_bytes().to_vec());
    let (ref_bases, alt_bases, variant_class) = match &rec.payload {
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
            let sym = tag(TAG_SYM_ALT).unwrap_or(if *length_bp < 0 {
                "<DEL>"
            } else if *claim == SvClaim::Abundance {
                "<CNV>"
            } else {
                "<DUP>"
            });
            (
                orig_ref(),
                sym.as_bytes().to_vec(),
                VariantClass::StructuralVariant,
            )
        }
        AllelePayload::NovelAssemblySeq { .. } => (
            orig_ref(),
            b"<INS>".to_vec(),
            VariantClass::StructuralVariant,
        ),
        AllelePayload::RepeatDiplotype {
            star_allele_tag, ..
        } => (
            orig_ref(),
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
        variant_class,
        record_id: rec.record_id.clone(),
    })
}
