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
use std::collections::{BTreeMap, HashMap};

use warptile_core::{
    AllelePayload, AlleleUid, CapsuleDeltaEvent, CapsuleVariantRecord, ContigId, CoreError,
    GlobalSubjectId, LocusAnchor, ModalitySlot, SpanningDeletionInterval, WINDOW_SIZE_BP, WindowId,
    normalize_linear_allele,
};

use crate::format::{GRAPH_CONTIG, WarpCapsuleData};
use crate::quantize::{record_alt_index, record_passes};

/// Minimum deleted base-pair count emitting a downstream spanning deletion (`*`) interval.
pub const MIN_SPANNING_DELETION_BP: usize = 1;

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

/// Returns the canonical unsigned key and the sign (`+1`, `-1`, or `0` for `dosage == 0`
/// somatic/heteroplasmy observations) of `event`.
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
            written_first,
            pass,
            gq,
            zero_gq,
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
            key.push(u8::from(*zero_gq));
            key.push(crate::record_codec::partition_byte(*partition));
            put_opt(&mut key, written_first.map(u8::from));
            put_opt(&mut key, somatic_vaf.map(|v| v.0));
            put_opt(&mut key, heteroplasmy.map(|h| h.0));
            if *delta_ac != 0 {
                delta_ac.signum()
            } else {
                delta_hom.signum()
            }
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
            written_first,
            called_ploidy,
            sign,
        } => {
            put_window(&mut key, *window);
            key.push(2);
            key.extend_from_slice(&start_0based.to_be_bytes());
            key.extend_from_slice(&end_0based_excl.to_be_bytes());
            key.extend_from_slice(&subject.0.to_be_bytes());
            key.extend_from_slice(&[modality.as_u8(), u8::from(*is_hom)]);
            key.push(u8::from(*written_first));
            key.push(called_ploidy.map_or(0, |c| c.saturating_add(1)));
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

/// Computes a parsimony-normalized [`SpanningDeletionInterval`] for a linear `(pos, REF, ALT)`
/// deletion allele (at least one net deleted base).
///
/// Trims shared suffix and prefix bases via [`normalize_linear_allele`] before computing the
/// deleted span so redundant context padding never over-extends `[pos + 1, pos + ref_len)`, and
/// detects right-anchored `POS=1` (`pos_0based == 0`) deletions (`REF = "ACG", ALT = "G"` ->
/// `[0, 2)`).
#[must_use]
pub fn linear_spanning_deletion(
    contig: ContigId,
    pos_0based: u32,
    ref_bases: &[u8],
    alt_bases: &[u8],
    is_hom: bool,
    origin_allele: AlleleUid,
) -> Option<SpanningDeletionInterval> {
    if ref_bases.is_empty() || alt_bases == b"*" || alt_bases.first() == Some(&b'<') {
        return None;
    }
    let (norm_pos, norm_ref, norm_alt) = normalize_linear_allele(pos_0based, ref_bases, alt_bases);
    let del_bp = norm_ref.len().saturating_sub(norm_alt.len());
    if del_bp < MIN_SPANNING_DELETION_BP {
        return None;
    }
    let del_u32 = u32::try_from(del_bp).unwrap_or(u32::MAX);
    let alt_u32 = u32::try_from(norm_alt.len()).unwrap_or(u32::MAX);
    let ref_u32 = u32::try_from(norm_ref.len()).unwrap_or(u32::MAX);
    let (start_0based, end_0based_excl) = if !norm_alt.is_empty()
        && !norm_ref.starts_with(&norm_alt)
        && norm_ref.ends_with(&norm_alt)
    {
        // Right-anchored deletion (e.g., VCF POS=1 `REF=ACG, ALT=G` -> deleted `[0, 2)`).
        (norm_pos, norm_pos.saturating_add(del_u32))
    } else {
        // Standard left-anchored deletion (`norm_alt` len 1 -> `[norm_pos + 1, norm_pos + ref_len)`).
        (
            norm_pos.saturating_add(alt_u32),
            norm_pos.saturating_add(ref_u32),
        )
    };
    Some(SpanningDeletionInterval {
        contig,
        start_0based,
        end_0based_excl,
        is_hom,
        origin_allele,
        called_ploidy: None,
    })
}

/// Derives the parsimony-normalized [`SpanningDeletionInterval`] for a linear deletion record
/// when its primary ALT allele has `dosage > 0` and deletes at least one base.
#[must_use]
pub fn record_spanning_deletion(record: &CapsuleVariantRecord) -> Option<SpanningDeletionInterval> {
    let LocusAnchor::Linear {
        contig, pos_0based, ..
    } = record.anchor
    else {
        return None;
    };
    let AllelePayload::LinearAlt {
        ref_bases,
        alt_bases,
    } = &record.payload
    else {
        return None;
    };
    let alt = record_alt_index(record);
    if record.gt.alt_dosage_for(alt) == 0 {
        return None;
    }
    linear_spanning_deletion(
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        record.gt.is_hom_alt(alt),
        record.allele_uid,
    )
    .map(|span| SpanningDeletionInterval {
        called_ploidy: record
            .ploidy_override
            .map(warptile_core::PloidyException::copy_count),
        ..span
    })
}

/// Normalizes a stored `SpanningDeletionInterval` if its `origin_allele` corresponds to an
/// un-trimmed linear sequence deletion in `records_by_uid` (leaving symbolic `<DEL>` and explicit
/// synthetic intervals untouched).
fn normalize_stored_span(
    span: SpanningDeletionInterval,
    records_by_uid: &HashMap<AlleleUid, &CapsuleVariantRecord>,
) -> SpanningDeletionInterval {
    let Some(rec) = records_by_uid.get(&span.origin_allele).copied() else {
        return span;
    };
    let (
        LocusAnchor::Linear {
            contig, pos_0based, ..
        },
        AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        },
    ) = (&rec.anchor, &rec.payload)
    else {
        return span;
    };
    if *contig != span.contig || alt_bases.first() == Some(&b'<') || alt_bases == b"*" {
        return span;
    }
    let raw_ref_u32 = u32::try_from(ref_bases.len()).unwrap_or(u32::MAX);
    let was_naive_untrimmed = span.start_0based == pos_0based.saturating_add(1)
        && span.end_0based_excl == pos_0based.saturating_add(raw_ref_u32);
    if !was_naive_untrimmed {
        return span;
    }
    linear_spanning_deletion(
        span.contig,
        *pos_0based,
        ref_bases,
        alt_bases,
        span.is_hom,
        span.origin_allele,
    )
    .map_or(span, |trimmed| SpanningDeletionInterval {
        called_ploidy: span.called_ploidy,
        ..trimmed
    })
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
///
/// Note on ploidy and zero-dosage calls:
/// - `delta_hom` reflects [`warptile_core::GenotypeCall::is_hom_alt`] whenever `dosage > 0`
///   (all called haplotype copies equal `alt`, covering both diploid `1/1` homozygotes and
///   haploid `GT=1` hemizygotes consistently across `.pgen`, `SuperTile`, and catalog facts).
/// - Records with `dosage == 0` are retained (with `delta_ac: 0`, `delta_hom: 0`) whenever
///   `somatic_vaf.is_some() || heteroplasmy.is_some()` so Strelka2 `GT=./.` somatic calls and
///   `GT=0/0` `chrM` low-VAF heteroplasmy calls are never dropped.
fn expand_parts(
    subject: GlobalSubjectId,
    modality: ModalitySlot,
    records: &[CapsuleVariantRecord],
    ref_blocks: &[warptile_core::ReferenceBlockInterval],
    spanning_deletions: &[SpanningDeletionInterval],
    witnesses: &[warptile_core::SubthresholdWitness],
    sign: i8,
) -> Result<Vec<Keyed>, CoreError> {
    let mut events =
        Vec::with_capacity(records.len() + ref_blocks.len() + spanning_deletions.len());
    let mut records_by_uid: HashMap<AlleleUid, &CapsuleVariantRecord> =
        HashMap::with_capacity(records.len());
    for rec in records {
        records_by_uid.entry(rec.allele_uid).or_insert(rec);
        let alt = record_alt_index(rec);
        let dosage = rec.gt.alt_dosage_for(alt);
        let has_fractional_signal = rec.somatic_vaf.is_some() || rec.heteroplasmy.is_some();
        if dosage == 0 && !has_fractional_signal {
            continue;
        }
        let is_hom = dosage > 0 && rec.gt.is_hom_alt(alt);
        events.push(CapsuleDeltaEvent::AlleleCountDelta {
            window: anchor_window(&rec.anchor),
            allele_uid: rec.allele_uid,
            subject,
            modality,
            delta_ac: signed(dosage, sign)?,
            delta_hom: sign * i8::from(is_hom),
            phased: rec.gt.phased,
            written_first: Some(rec.gt.is_written_first(alt)),
            pass: record_passes(rec),
            gq: rec.gq,
            zero_gq: rec.gq_opt() == Some(0),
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
    for &raw_span in spanning_deletions {
        let span = normalize_stored_span(raw_span, &records_by_uid);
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
                written_first: false,
                called_ploidy: span.called_ploidy,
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
///
/// Sites-only reference blocks are rejected: the capsule does not list the sites they apply to, so
/// their deltas would claim evidence between records.
fn expand(data: &WarpCapsuleData, sign: i8) -> Result<Vec<Keyed>, CoreError> {
    if data.ref_blocks.iter().any(|b| b.attrs.sites_only) {
        return Err(CoreError::Codec(
            "a bulk-ingested capsule has sites-only reference blocks and cannot be turned into \
             callability deltas; ingest the source VCF instead"
                .to_owned(),
        ));
    }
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
