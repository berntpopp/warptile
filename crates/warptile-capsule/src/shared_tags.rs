//! Tags that many capsules of an import share, encoded once.
//!
//! The `INFO` of a source line is the same for all of its samples. Encoding it for each of them, or
//! copying it into each record first, takes most of the time of an import with many samples.

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CoreError, ExtTagValue};

use crate::wire_ext::{get_ext_value, get_str, put_ext_value, put_len, put_str};

/// Encoded tags that belong to a record besides its own `ext_tags`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SharedTags<'a> {
    /// Number of the record's own tags that precede them.
    pub at: usize,
    /// Number of tags (`0` is treated as absent).
    pub count: usize,
    /// What [`Self::encode`] or [`Self::encode_into`] wrote for them.
    pub encoded: &'a [u8],
}

impl SharedTags<'_> {
    /// Encodes `tags` into `w`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a length exceeds its wire width.
    pub fn encode_into(
        w: &mut WireWriter,
        tags: &[(String, ExtTagValue)],
    ) -> Result<(), CoreError> {
        put_tags(w, tags)
    }

    /// Encodes `tags`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if a length exceeds its wire width.
    pub fn encode(tags: &[(String, ExtTagValue)]) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        Self::encode_into(&mut w, tags)?;
        Ok(w.into_bytes())
    }

    /// The tags.
    ///
    /// # Errors
    /// Returns [`CoreError`] if [`Self::encoded`] does not hold [`Self::count`] tags.
    pub fn decode(&self) -> Result<Vec<(String, ExtTagValue)>, CoreError> {
        let mut cur = WireCursor::new(self.encoded);
        (0..self.count)
            .map(|_| Ok((get_str(&mut cur)?, get_ext_value(&mut cur)?)))
            .collect()
    }

    /// Writes `own` with these tags among them, as [`crate::wire_ext::put_ext_tags`] would.
    pub(crate) fn put_among(
        &self,
        w: &mut WireWriter,
        own: &[(String, ExtTagValue)],
    ) -> Result<(), CoreError> {
        let (before, after) = own.split_at_checked(self.at).unwrap_or((own, &[]));
        put_len(w, own.len().saturating_add(self.count))?;
        put_tags(w, before)?;
        w.write_raw(self.encoded);
        put_tags(w, after)
    }
}

/// Writes `tags` without their number.
pub(crate) fn put_tags(
    w: &mut WireWriter,
    tags: &[(String, ExtTagValue)],
) -> Result<(), CoreError> {
    for (key, value) in tags {
        put_str(w, key)?;
        put_ext_value(w, value)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use std::collections::BTreeMap;

    use warptile_core::{
        AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
        CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocusAnchor, MissingQuality,
        ModalitySlot, PartitionKind, PhaseInfo,
    };

    use super::*;
    use crate::{CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter};

    fn tag(key: &str, value: ExtTagValue) -> (String, ExtTagValue) {
        (key.to_owned(), value)
    }

    fn record(contig: u16, pos: u32, ext_tags: Vec<(String, ExtTagValue)>) -> CapsuleVariantRecord {
        let anchor = LocusAnchor::Linear {
            contig: ContigId(contig),
            pos_0based: pos,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
        };
        CapsuleVariantRecord {
            allele_uid: AlleleUid::compute(CoordSystemDigest([7; 24]), &anchor, &payload),
            anchor,
            payload,
            flags: AlleleFlags::IS_SNV,
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::diploid(Some(0), Some(1), false),
            phase: PhaseInfo::default(),
            filter: Vec::new(),
            gq: 30,
            dp: 20,
            missing: MissingQuality::empty(),
            alt_depth: None,
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: None,
            ext_tags,
        }
    }

    /// A capsule sealed with shared tags has the bytes of one whose records hold them.
    #[test]
    fn shared_tags_are_stored_like_own_tags() {
        let shared = vec![
            tag("INFO:AF", ExtTagValue::FloatVec(vec![0.5, 0.25])),
            tag("INFO:DB", ExtTagValue::Flag),
            tag("INFO:MQ", ExtTagValue::Float(60.5)),
            tag("INFO:DP", ExtTagValue::Int(-3)),
        ];
        let own = [
            vec![],
            vec![tag("FORMAT:AB", ExtTagValue::Str("0.4".to_owned()))],
            vec![
                tag("WARP:X", ExtTagValue::IntVec(vec![1, 2])),
                tag("FORMAT:AB", ExtTagValue::Str(".".to_owned())),
            ],
        ];
        // Record, place of the shared tags or none. The contigs alternate.
        let rows = [
            (0, Some(0)),
            (1, Some(0)),
            (2, Some(1)),
            (1, Some(1)),
            (2, None),
            (0, None),
        ];
        let encoded = SharedTags::encode(&shared).unwrap();
        for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
            let mut slim =
                WarpCapsuleData::new(CallsetId(5), GlobalSubjectId(6), ModalitySlot::SrsWgs, mode);
            let mut full = slim.clone();
            let mut places = Vec::new();
            for ((row, at), pos) in rows.into_iter().zip(10_u32..) {
                let contig = u16::try_from(pos % 2).unwrap();
                let mut rec = record(contig, pos, own.get(row).unwrap().clone());
                slim.records.push(rec.clone());
                if let Some(at) = at {
                    rec.ext_tags.splice(at..at, shared.clone());
                }
                full.records.push(rec);
                places.push(at.map(|at| SharedTags {
                    at,
                    count: shared.len(),
                    encoded: &encoded,
                }));
            }
            let mut ords = BTreeMap::new();
            let n = places.len();
            let chunks =
                WarpCapsuleWriter::seal_chunks_with_tags(&slim, 0..n, &places, None, &mut ords)
                    .unwrap();
            for rows in [0..n - 1, 1..n + 1] {
                let bad =
                    WarpCapsuleWriter::seal_chunks_with_tags(&slim, rows, &places, None, &mut ords);
                assert!(bad.is_err());
            }
            let bytes = WarpCapsuleWriter::stitch_chunks(&slim, chunks, None, false).unwrap();
            assert_eq!(bytes, WarpCapsuleWriter::write(&full, None).unwrap());
            if mode == CapsuleMode::LosslessClinical {
                let read = WarpCapsuleReader::open(&bytes, None).unwrap();
                let mut read = read.read_all().unwrap().records;
                read.sort_by_key(|r| crate::group_v2::anchor_pos(&r.anchor));
                assert_eq!(read, full.records);
            }
        }
        let place = SharedTags {
            at: 0,
            count: shared.len(),
            encoded: &encoded,
        };
        assert_eq!(place.decode().unwrap(), shared);
    }

    /// Empty `SharedTags { count: 0, .. }` is treated as absent and produces identical bytes.
    #[test]
    fn empty_shared_tags_count_zero_is_absent() {
        let mut data = WarpCapsuleData::new(
            CallsetId(8),
            GlobalSubjectId(9),
            ModalitySlot::SrsWgs,
            CapsuleMode::LosslessClinical,
        );
        data.records.push(record(0, 100, Vec::new()));
        data.records.push(record(
            0,
            101,
            vec![tag("FORMAT:AB", ExtTagValue::Str("0.5".to_owned()))],
        ));
        let empty = Some(SharedTags {
            at: 0,
            count: 0,
            encoded: &[],
        });
        let places = [empty, empty];
        let mut ords = BTreeMap::new();
        let chunks =
            WarpCapsuleWriter::seal_chunks_with_tags(&data, 0..2, &places, None, &mut ords)
                .unwrap();
        let bytes = WarpCapsuleWriter::stitch_chunks(&data, chunks, None, false).unwrap();
        assert_eq!(bytes, WarpCapsuleWriter::write(&data, None).unwrap());
    }
}
