//! Streaming `CapsuleDiffer`: signed, window-clipped delta events between capsule versions.
//!
//! Every capsule expands into a deterministic, sorted event list (allele counts,
//! window-clipped callability bands and spanning deletions, sub-threshold witnesses).
//! Events are keyed by an injective big-endian canonical encoding of their unsigned
//! content, so sorting is a total deterministic order and identical
//! `(window, allele, gt, callability, star)` entries between `v1` and `v2` cancel during
//! a single linear merge pass. Capsules read from `.warp` files are already locus-sorted,
//! so the adaptive sort runs in near-linear time and the overall cost is
//! $O(|E_{v1}| + |E_{v2}|)$.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use warptile_core::{
    CapsuleDeltaEvent, ContigId, CoreError, GlobalSubjectId, LocusAnchor, ModalitySlot,
    WINDOW_SIZE_BP, WindowId,
};

use crate::format::{GRAPH_CONTIG, WarpCapsuleData};
use crate::quantize::{record_alt_index, record_passes};

/// Stateless streaming capsule differ.
#[derive(Debug, Clone, Copy, Default)]
pub struct CapsuleDiffer;

/// One keyed event: canonical unsigned key plus the signed event.
type Keyed = (Vec<u8>, CapsuleDeltaEvent);

fn put_window(key: &mut Vec<u8>, window: WindowId) {
    key.extend_from_slice(&window.contig.0.to_be_bytes());
    key.extend_from_slice(&window.window_idx.to_be_bytes());
}

fn put_opt(key: &mut Vec<u8>, value: Option<u8>) {
    match value {
        Some(v) => key.extend_from_slice(&[1, v]),
        None => key.push(0),
    }
}

/// Returns the canonical unsigned key and the sign (`+1`/`-1`) of `event`.
///
/// Two events with equal keys differ at most in sign, so `(key, +1)` and `(key, -1)` cancel.
#[must_use]
pub fn canonical_event_key(event: &CapsuleDeltaEvent) -> (Vec<u8>, i8) {
    let mut key = Vec::with_capacity(128);
    let sign = match event {
        CapsuleDeltaEvent::AlleleCountDelta {
            window,
            allele_uid,
            subject,
            modality,
            delta_ac,
            delta_hom,
            phased,
            pass,
            gq,
            partition,
            somatic_vaf,
            heteroplasmy,
        } => {
            put_window(&mut key, *window);
            key.push(0);
            key.extend_from_slice(&allele_uid.to_bytes());
            key.extend_from_slice(&subject.0.to_be_bytes());
            key.push(modality.as_u8());
            key.extend_from_slice(&[delta_ac.unsigned_abs(), delta_hom.unsigned_abs()]);
            key.extend_from_slice(&[u8::from(*phased), u8::from(*pass), *gq]);
            key.push(crate::record_codec::partition_byte(*partition));
            put_opt(&mut key, somatic_vaf.map(|v| v.0));
            put_opt(&mut key, heteroplasmy.map(|h| h.0));
            delta_ac.signum()
        }
        CapsuleDeltaEvent::CallabilityBandDelta {
            window,
            subject,
            modality,
            start_0based,
            end_0based_excl,
            band,
            sign,
        } => {
            put_window(&mut key, *window);
            key.push(1);
            key.extend_from_slice(&start_0based.to_be_bytes());
            key.extend_from_slice(&end_0based_excl.to_be_bytes());
            key.extend_from_slice(&subject.0.to_be_bytes());
            key.extend_from_slice(&[modality.as_u8(), *band as u8]);
            sign.signum()
        }
        CapsuleDeltaEvent::SpanningDeletionDelta {
            window,
            subject,
            modality,
            start_0based,
            end_0based_excl,
            is_hom,
            origin_allele,
            sign,
        } => {
            put_window(&mut key, *window);
            key.push(2);
            key.extend_from_slice(&start_0based.to_be_bytes());
            key.extend_from_slice(&end_0based_excl.to_be_bytes());
            key.extend_from_slice(&subject.0.to_be_bytes());
            key.extend_from_slice(&[modality.as_u8(), u8::from(*is_hom)]);
            key.extend_from_slice(&origin_allele.to_bytes());
            sign.signum()
        }
        CapsuleDeltaEvent::SubthresholdWitnessDelta {
            window,
            subject,
            modality,
            witness,
            sign,
        } => {
            put_window(&mut key, *window);
            key.push(3);
            key.extend_from_slice(&witness.pos_0based.to_be_bytes());
            key.extend_from_slice(&witness.allele_uid.to_bytes());
            key.extend_from_slice(&subject.0.to_be_bytes());
            key.push(modality.as_u8());
            key.extend_from_slice(&witness.contig.0.to_be_bytes());
            key.extend_from_slice(&witness.ad_alt.to_be_bytes());
            key.extend_from_slice(&witness.dp.to_be_bytes());
            key.extend_from_slice(&witness.vaf_bps.to_be_bytes());
            sign.signum()
        }
    };
    (key, sign)
}

/// Window of a record anchor (graph snarls map onto [`GRAPH_CONTIG`] node-id windows).
fn anchor_window(anchor: &LocusAnchor) -> WindowId {
    match anchor {
        LocusAnchor::Linear {
            contig, pos_0based, ..
        } => WindowId::from_linear_pos(*contig, *pos_0based).0,
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            ..
        } => WindowId::from_linear_pos(*contig, *start_0based).0,
        LocusAnchor::GraphSnarl { start_node_id, .. } => WindowId {
            contig: GRAPH_CONTIG,
            window_idx: u32::try_from(start_node_id / u64::from(WINDOW_SIZE_BP))
                .unwrap_or(u32::MAX),
        },
    }
}

/// Clips `[start, end)` at `64 kb` window boundaries, returning `(window, start, end)` pieces.
///
/// # Errors
/// Returns [`CoreError::InvalidInterval`] if `start > end`.
pub fn clip_to_windows(
    contig: ContigId,
    start: u32,
    end: u32,
) -> Result<Vec<(WindowId, u32, u32)>, CoreError> {
    if start > end {
        return Err(CoreError::InvalidInterval { start, end });
    }
    let mut out = Vec::new();
    let mut cursor = start;
    while cursor < end {
        let (window, _) = WindowId::from_linear_pos(contig, cursor);
        let window_end = u32::try_from(window.end_pos_0based()).unwrap_or(u32::MAX);
        let piece_end = end.min(window_end);
        out.push((window, cursor, piece_end));
        cursor = piece_end;
    }
    Ok(out)
}

fn signed(value: u8, sign: i8) -> Result<i8, CoreError> {
    i8::try_from(value)
        .map(|v| v * sign)
        .map_err(|_| CoreError::IntegerOverflow {
            context: "allele dosage delta (i8)",
        })
}

/// Expands slices of records/intervals into keyed, signed events sorted by canonical key.
fn expand_parts(
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    records: &[warptile_core::CapsuleVariantRecord],
    ref_blocks: &[warptile_core::ReferenceBlockInterval],
    spanning_deletions: &[warptile_core::SpanningDeletionInterval],
    witnesses: &[warptile_core::SubthresholdWitness],
    sign: i8,
) -> Result<Vec<Keyed>, CoreError> {
    let mut events =
        Vec::with_capacity(records.len() + ref_blocks.len() + spanning_deletions.len());
    for rec in records {
        let alt = record_alt_index(rec);
        let dosage = rec.gt.alt_dosage_for(alt);
        if dosage == 0 {
            continue;
        }
        let is_diploid_hom = rec.gt.alleles.len() >= 2 && rec.gt.is_hom_alt(alt);
        events.push(CapsuleDeltaEvent::AlleleCountDelta {
            window: anchor_window(&rec.anchor),
            allele_uid: rec.allele_uid,
            subject,
            modality,
            delta_ac: signed(dosage, sign)?,
            delta_hom: sign * i8::from(is_diploid_hom),
            phased: rec.gt.phased,
            pass: record_passes(rec),
            gq: rec.gq,
            partition: rec.partition,
            somatic_vaf: rec.somatic_vaf,
            heteroplasmy: rec.heteroplasmy,
        });
    }
    for block in ref_blocks {
        for (window, start, end) in
            clip_to_windows(block.contig, block.start_0based, block.end_0based_excl)?
        {
            events.push(CapsuleDeltaEvent::CallabilityBandDelta {
                window,
                subject,
                modality,
                start_0based: start,
                end_0based_excl: end,
                band: block.band,
                sign,
            });
        }
    }
    for span in spanning_deletions {
        for (window, start, end) in
            clip_to_windows(span.contig, span.start_0based, span.end_0based_excl)?
        {
            events.push(CapsuleDeltaEvent::SpanningDeletionDelta {
                window,
                subject,
                modality,
                start_0based: start,
                end_0based_excl: end,
                is_hom: span.is_hom,
                origin_allele: span.origin_allele,
                sign,
            });
        }
    }
    for witness in witnesses {
        events.push(CapsuleDeltaEvent::SubthresholdWitnessDelta {
            window: WindowId::from_linear_pos(witness.contig, witness.pos_0based).0,
            subject,
            modality,
            witness: *witness,
            sign,
        });
    }
    let mut keyed: Vec<Keyed> = events
        .into_iter()
        .map(|e| (canonical_event_key(&e).0, e))
        .collect();
    keyed.sort_by(|a, b| a.0.cmp(&b.0));
    Ok(keyed)
}

/// Expands `data` into keyed, signed events sorted by canonical key.
fn expand(data: &WarpCapsuleData, sign: i8) -> Result<Vec<Keyed>, CoreError> {
    expand_parts(
        data.subject,
        data.modality,
        &data.records,
        &data.ref_blocks,
        &data.spanning_deletions,
        &data.witnesses,
        sign,
    )
}

/// Linearly merges sorted `-1` and `+1` keyed event streams, cancelling equal keys pairwise.
fn merge_cancel(old: Vec<Keyed>, new: Vec<Keyed>, out: &mut Vec<CapsuleDeltaEvent>) {
    let mut old_iter = old.into_iter().peekable();
    let mut new_iter = new.into_iter().peekable();
    loop {
        let order = match (old_iter.peek(), new_iter.peek()) {
            (Some(a), Some(b)) => a.0.cmp(&b.0),
            (Some(_), None) => Ordering::Less,
            (None, Some(_)) => Ordering::Greater,
            (None, None) => break,
        };
        match order {
            Ordering::Less => out.extend(old_iter.next().map(|(_, e)| e)),
            Ordering::Greater => out.extend(new_iter.next().map(|(_, e)| e)),
            Ordering::Equal => {
                old_iter.next();
                new_iter.next();
            }
        }
    }
}

impl CapsuleDiffer {
    /// Emits retraction (`-1`) events for every entry of `v1`, sorted deterministically.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for inverted intervals or
    /// [`CoreError::IntegerOverflow`] for unrepresentable dosages.
    pub fn diff_delete(v1: &WarpCapsuleData) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
        Ok(expand(v1, -1)?.into_iter().map(|(_, e)| e).collect())
    }

    /// Emits insertion (`+1`) events for every entry of `v2`, sorted deterministically.
    ///
    /// # Errors
    /// Same as [`Self::diff_delete`].
    pub fn diff_insert(v2: &WarpCapsuleData) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
        Ok(expand(v2, 1)?.into_iter().map(|(_, e)| e).collect())
    }

    /// Emits the minimal signed events transforming `v1` into `v2`.
    ///
    /// Identical entries cancel pairwise in one merge pass, so unchanged sites emit no events.
    ///
    /// # Errors
    /// Same as [`Self::diff_delete`].
    pub fn diff_replace(
        v1: &WarpCapsuleData,
        v2: &WarpCapsuleData,
    ) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
        let old = expand(v1, -1)?;
        let new = expand(v2, 1)?;
        let mut out = Vec::new();
        merge_cancel(old, new, &mut out);
        Ok(out)
    }

    /// Streams `diff_replace` across two seekable `.warp` capsules one contig group at a time.
    ///
    /// Produces the exact same deterministically sorted event vector as
    /// [`Self::diff_replace`] on [`crate::WarpCapsuleReader::read_all`] without holding both
    /// full capsules in memory simultaneously.
    ///
    /// # Errors
    /// Propagates contig read/CRC/decryption errors and [`Self::diff_replace`] errors.
    pub fn diff_readers(
        v1: &crate::WarpCapsuleReader<'_>,
        v2: &crate::WarpCapsuleReader<'_>,
    ) -> Result<Vec<CapsuleDeltaEvent>, CoreError> {
        let mut contigs = v1.list_contigs();
        contigs.extend(v2.list_contigs());
        contigs.sort_unstable();
        contigs.dedup();
        let h1 = v1.header();
        let h2 = v2.header();
        let mut out = Vec::new();
        for contig in contigs {
            let g1 = v1.read_contig(contig)?;
            let g2 = v2.read_contig(contig)?;
            let old = expand_parts(
                h1.subject,
                h1.modality,
                &g1.records,
                &g1.ref_blocks,
                &g1.spanning_deletions,
                &g1.witnesses,
                -1,
            )?;
            let new = expand_parts(
                h2.subject,
                h2.modality,
                &g2.records,
                &g2.ref_blocks,
                &g2.spanning_deletions,
                &g2.witnesses,
                1,
            )?;
            merge_cancel(old, new, &mut out);
        }
        Ok(out)
    }

    /// Sums signed multiplicities per canonical event key, dropping zero entries.
    ///
    /// Useful to verify algebraic identities such as
    /// `insert(v1) + replace(v1, v2) + delete(v2) == 0`.
    #[must_use]
    pub fn net_multiplicity<'a>(
        streams: impl IntoIterator<Item = &'a [CapsuleDeltaEvent]>,
    ) -> BTreeMap<Vec<u8>, i64> {
        let mut net: BTreeMap<Vec<u8>, i64> = BTreeMap::new();
        for stream in streams {
            for event in stream {
                let (key, sign) = canonical_event_key(event);
                *net.entry(key).or_insert(0) += i64::from(sign);
            }
        }
        net.retain(|_, v| *v != 0);
        net
    }
}

#[cfg(test)]
mod tests {
    use super::clip_to_windows;
    use warptile_core::ContigId;

    #[test]
    fn clipping_splits_at_window_boundaries() {
        let pieces = clip_to_windows(ContigId(1), 65_000, 140_000).unwrap_or_default();
        let bounds: Vec<(u32, u32)> = pieces.iter().map(|p| (p.1, p.2)).collect();
        assert_eq!(
            bounds,
            vec![(65_000, 65_536), (65_536, 131_072), (131_072, 140_000)]
        );
        assert!(clip_to_windows(ContigId(1), 5, 1).is_err());
        assert_eq!(
            clip_to_windows(ContigId(1), 5, 5).unwrap_or_default(),
            Vec::new()
        );
    }
}
