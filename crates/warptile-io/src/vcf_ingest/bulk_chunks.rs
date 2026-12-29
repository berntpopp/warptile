//! Draining of completed windows of one sample in bulk ingestion.

use std::collections::BTreeMap;

use warptile_capsule::{
    CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter, Zeroize as _,
};
use warptile_catalog::{CallsetSubmission, Fact, derive_partial_facts};
use warptile_core::{
    CapsuleVariantRecord, ContigId, CoreError, EnvelopeCryptor, SubjectStripeId, WindowId,
};

use super::held_capsules::HeldParts;

/// Numbers of the next capsule parts of one sample.
#[derive(Debug, Default)]
pub(super) struct SampleChunkBuffer {
    next_chunk_ord: BTreeMap<ContigId, u16>,
    /// Records of the window that were packed to save memory.
    packed: HeldParts,
    next_packed_ord: BTreeMap<ContigId, u16>,
}

/// A capsule like `cap` without rows.
fn without_rows(cap: &WarpCapsuleData) -> WarpCapsuleData {
    let mut data = WarpCapsuleData::new(cap.callset_id, cap.subject, cap.modality, cap.mode);
    data.catalog_epoch = cap.catalog_epoch;
    data.partition = cap.partition;
    data.header_template_sha256 = cap.header_template_sha256;
    data.provenance.clone_from(&cap.provenance);
    data
}

/// Packs the records of `cap` without loss. They take many times the memory otherwise.
pub(super) fn pack_records(
    cap: &mut WarpCapsuleData,
    buf: &mut SampleChunkBuffer,
) -> Result<(), CoreError> {
    if cap.records.is_empty() {
        return Ok(());
    }
    let mut data = without_rows(cap);
    data.mode = CapsuleMode::LosslessClinical;
    data.records = std::mem::take(&mut cap.records);
    let ords = &mut buf.next_packed_ord;
    for part in WarpCapsuleWriter::seal_chunks_from_data(&data, None, true, ords)? {
        buf.packed.add(&part)?;
    }
    Ok(())
}

/// All records of the window, in the order of the file.
fn take_records(
    cap: &mut WarpCapsuleData,
    buf: &mut SampleChunkBuffer,
) -> Result<Vec<CapsuleVariantRecord>, CoreError> {
    let last = std::mem::take(&mut cap.records);
    let packed = buf.packed.take()?;
    if packed.is_empty() {
        return Ok(last);
    }
    buf.next_packed_ord.clear();
    let mut data = without_rows(cap);
    data.mode = CapsuleMode::LosslessClinical;
    let bytes = WarpCapsuleWriter::stitch_chunks(&data, packed, None, true)?;
    let mut records = WarpCapsuleReader::open(&bytes, None)?.read_all()?.records;
    records.extend(last);
    Ok(records)
}

/// Output produced when draining one sample's completed window chunk.
pub(super) type SampleChunkOut = (SubjectStripeId, usize, usize, Vec<(WindowId, Fact)>);

/// Drains `cap`'s accumulated records/blocks/spanning-deletions/witnesses for a completed window
/// batch, derives index facts whose phase is still to be settled, and (unless `skip_capsule_sealing` is set for locus-only
/// `StorageProfile`s) seals each contig group once into `buf` using `cap.mode`.
#[allow(clippy::too_many_arguments)]
pub(super) fn drain_sample_chunk(
    cap: &mut WarpCapsuleData,
    buf: &mut SampleChunkBuffer,
    held: &mut HeldParts,
    min_dp: u32,
    min_witness_ad: u16,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
    skip_capsule_sealing: bool,
) -> Result<SampleChunkOut, CoreError> {
    let stripe = cap.subject.stripe_id()?;
    let recs = take_records(cap, buf)?;
    let rbs = std::mem::take(&mut cap.ref_blocks);
    let spans = std::mem::take(&mut cap.spanning_deletions);
    let wits = std::mem::take(&mut cap.witnesses);
    let (record_count, block_count) = (recs.len(), rbs.len());
    if recs.is_empty() && rbs.is_empty() && spans.is_empty() && wits.is_empty() {
        return Ok((stripe, 0, 0, Vec::new()));
    }
    let mut sub = CallsetSubmission::new(cap.callset_id, cap.subject, cap.modality, cap.partition);
    sub.header_template_sha256 = Some(cap.header_template_sha256);
    sub.min_witness_ad = min_witness_ad;
    sub.records = recs;
    sub.ref_blocks = rbs;
    sub.spanning_deletions = spans;
    sub.witnesses = wits;
    let derived = derive_partial_facts(&sub, min_dp)?;

    if !skip_capsule_sealing {
        if raw_sections && cryptor.is_some() {
            return Err(CoreError::Codec(
                "raw_sections cannot be combined with encryption".to_owned(),
            ));
        }
        let mut temp = without_rows(cap);
        temp.records = sub.records;
        temp.ref_blocks = sub.ref_blocks;
        temp.spanning_deletions = sub.spanning_deletions;
        temp.witnesses = sub.witnesses;
        // For encrypted stores, keep intermediate per-window parts as unencrypted raw sections
        // so spills compress structured data instead of ciphertext and final assembly compresses
        // and encrypts each joined contig chunk once (spills are protected by an ephemeral AEAD
        // key inside `HeldCapsules`).
        let defer_seal = cryptor.is_some();
        let mut sealed = WarpCapsuleWriter::seal_chunks_from_data(
            &temp,
            None,
            raw_sections || defer_seal,
            &mut buf.next_chunk_ord,
        )?;
        let mut add_res = Ok(());
        for part in &mut sealed {
            if add_res.is_ok() {
                add_res = if defer_seal {
                    held.add_raw_for_encrypted(part)
                } else {
                    held.add(part)
                };
            }
            if defer_seal {
                part.stored.zeroize();
            }
        }
        add_res?;
    }
    Ok((stripe, record_count, block_count, derived))
}
