//! Compact binary + Zstd auxiliary fidelity metadata (`TileAuxData`, `MAGIC_TILE_AUX_V4`)
//! stored in a companion `.wtl.col` [`DetachedColumn`] whenever a tile contains Common-plane
//! `GQ`s, non-multiple-of-5 `GQ`s, explicit `Band0` intervals, `origin_allele` spanning-deletion
//! tags, or zero-dosage/`vaf: None` somatic records.
//!
//! Decoders transparently accept compact binary `WAUX\x04\x00\x00\x00` (`MAGIC_TILE_AUX_V4`),
//! byte-shuffled columnar `WAUX\x03\x00\x00\x00` (`MAGIC_TILE_AUX_V3`), binary
//! `WAUX\x02\x00\x00\x00` (`MAGIC_TILE_AUX_V2`), and legacy JSON `WAUX\x01\x00\x00\x00`
//! (`MAGIC_TILE_AUX_V1`).

#[path = "tile_aux_wire.rs"]
mod wire;
#[path = "tile_aux_wire_v4.rs"]
mod wire_v4;

use std::cell::RefCell;
use std::collections::BTreeMap;

use croaring::Bitmap;
use serde::Deserialize;
use warptile_core::{AlleleUid, CoreError, FieldId, ModalitySlot, SubjectStripeId, WindowId};
use warptile_stripe::{ColumnValue, DetachedColumn, DetachedColumnKind};

use crate::facts::{CallFact, StarFact};
use crate::frame::{
    MAGIC_TILE_AUX_V1, MAGIC_TILE_AUX_V2, MAGIC_TILE_AUX_V3, MAGIC_TILE_AUX_V4, decode_frame,
    decode_json_frame, encode_frame, map_as_vec,
};

/// Zstd compression level for `MAGIC_TILE_AUX_V2`/`V3`/`V4` binary payloads.
const AUX_ZSTD_LEVEL: i32 = 3;

thread_local! {
    static AUX_ZSTD_COMPRESSOR: RefCell<Option<zstd::bulk::Compressor<'static>>> =
        const { RefCell::new(None) };
}

fn compress_aux_zstd_tl(plain: &[u8]) -> Result<Vec<u8>, CoreError> {
    AUX_ZSTD_COMPRESSOR.with(|cell| {
        if let Ok(mut guard) = cell.try_borrow_mut() {
            if guard.is_none() {
                let created = zstd::bulk::Compressor::new(AUX_ZSTD_LEVEL)
                    .map_err(|e| CoreError::Codec(format!("TileAuxData zstd init failed: {e}")))?;
                *guard = Some(created);
            }
            if let Some(compressor) = guard.as_mut() {
                return compressor
                    .compress(plain)
                    .map_err(|e| CoreError::Codec(format!("TileAuxData zstd compress: {e}")));
            }
        }
        zstd::bulk::compress(plain, AUX_ZSTD_LEVEL)
            .map_err(|e| CoreError::Codec(format!("TileAuxData zstd compress: {e}")))
    })
}

/// Grouped exact `(local_id, gq, raw_hom_flag)` attributes keyed by `(ModalitySlot, AlleleUid)`.
pub type ExactCallAttrMap = BTreeMap<(ModalitySlot, AlleleUid), Vec<(u16, u8, bool)>>;

/// Optional lossless fidelity metadata stored in a companion `.wtl.col` `DetachedColumn`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TileAuxData {
    /// Exact `(local_id, gq, raw_hom_flag)` tuples sorted ascending by `local_id`, grouped by
    /// `(modality, allele_uid)` (~4 bytes per call vs. ~280 bytes in ungrouped JSON).
    pub exact_call_attrs: ExactCallAttrMap,
    /// Zero-dosage fractional germline calls (e.g. `GT=0/0` `chrM` heteroplasmy).
    pub zero_dosage_calls: Vec<CallFact>,
    /// Explicit `Band0Uncallable` intervals `(modality, local, start, end)`.
    pub band0_intervals: Vec<(ModalitySlot, u16, u32, u32)>,
    /// Exact `StarFact` records preserving `origin_allele` across post-compaction `v1 -> v2` diffs.
    pub star_facts: Vec<StarFact>,
    /// Somatic `CallFact`s that have `somatic_vaf == None`, `SlotKind::Germline`, or zero dosage.
    pub extra_somatic: Vec<CallFact>,
    /// Sorted local ids of the calls whose source gives `GQ` as `0`, as opposed to no `GQ`.
    pub zero_gq: BTreeMap<(ModalitySlot, AlleleUid), Vec<u16>>,
}

/// Legacy v1 JSON serde layout preserved for backward-compatible decoding of `MAGIC_TILE_AUX_V1`.
#[derive(Debug, Deserialize)]
struct LegacyTileAuxV1 {
    #[serde(with = "map_as_vec")]
    exact_call_attrs: BTreeMap<(ModalitySlot, AlleleUid, u16), (u8, bool)>,
    zero_dosage_calls: Vec<CallFact>,
    band0_intervals: Vec<(ModalitySlot, u16, u32, u32)>,
    star_facts: Vec<StarFact>,
    extra_somatic: Vec<CallFact>,
}

/// Appends `more` to `list`, both ascending by `key`, and sorts only if they overlap.
fn extend_sorted<T, K: Ord>(list: &mut Vec<T>, more: Vec<T>, key: impl Fn(&T) -> K) {
    let in_order = match (list.last(), more.first()) {
        (Some(before), Some(after)) => key(before) < key(after),
        _ => true,
    };
    list.extend(more);
    if !in_order {
        list.sort_by_key(key);
    }
}

impl TileAuxData {
    /// Approximate heap size, for cache accounting.
    pub(crate) fn approx_bytes(&self) -> usize {
        let grouped: usize = self
            .exact_call_attrs
            .iter()
            .map(|(key, calls)| size_of_val(key).saturating_add(size_of_val(calls.as_slice())))
            .sum();
        grouped
            .saturating_add(size_of_val(self.zero_dosage_calls.as_slice()))
            .saturating_add(size_of_val(self.band0_intervals.as_slice()))
            .saturating_add(size_of_val(self.star_facts.as_slice()))
            .saturating_add(size_of_val(self.extra_somatic.as_slice()))
            .saturating_add(
                self.zero_gq
                    .values()
                    .map(|v| size_of_val(v.as_slice()))
                    .sum(),
            )
    }

    /// Returns `true` when the `.wtl` `SuperTile` alone carries 100% of facts without sidecar data.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.exact_call_attrs.is_empty()
            && self.zero_dosage_calls.is_empty()
            && self.band0_intervals.is_empty()
            && self.star_facts.is_empty()
            && self.extra_somatic.is_empty()
            && self.zero_gq.is_empty()
    }

    /// Returns `true` when this sidecar carries data required for exact `AN`/`AC` queries
    /// (`band0_intervals`, `extra_somatic`, or `zero_dosage_calls`).
    #[must_use]
    pub fn needs_aux_for_an(&self) -> bool {
        !self.band0_intervals.is_empty()
            || !self.extra_somatic.is_empty()
            || !self.zero_dosage_calls.is_empty()
    }

    /// Removes all subject-keyed auxiliary records belonging to any stripe-local subject in
    /// `shredded` and prunes `(modality, allele_uid)` groups that become empty, matching
    /// [`warptile_stripe::SuperTile::scrub_subjects`].
    pub fn scrub_subjects(&mut self, shredded: &Bitmap) {
        if shredded.is_empty() {
            return;
        }
        for entries in self.exact_call_attrs.values_mut() {
            entries.retain(|&(local, _, _)| !shredded.contains(u32::from(local)));
        }
        self.exact_call_attrs.retain(|_, v| !v.is_empty());
        self.zero_dosage_calls
            .retain(|c| !shredded.contains(u32::from(c.subject.local_id().0)));
        self.band0_intervals
            .retain(|&(_, local, _, _)| !shredded.contains(u32::from(local)));
        self.star_facts
            .retain(|s| !shredded.contains(u32::from(s.subject.local_id().0)));
        self.extra_somatic
            .retain(|c| !shredded.contains(u32::from(c.subject.local_id().0)));
        for locals in self.zero_gq.values_mut() {
            locals.retain(|local| !shredded.contains(u32::from(*local)));
        }
        self.zero_gq.retain(|_, v| !v.is_empty());
    }

    /// Adds the data of other subjects.
    pub(crate) fn unite(&mut self, other: Self) {
        for (key, more) in other.exact_call_attrs {
            extend_sorted(self.exact_call_attrs.entry(key).or_default(), more, |c| c.0);
        }
        for (key, more) in other.zero_gq {
            extend_sorted(self.zero_gq.entry(key).or_default(), more, |id| *id);
        }
        // All lists are in the order of their facts.
        extend_sorted(&mut self.zero_dosage_calls, other.zero_dosage_calls, |c| *c);
        extend_sorted(&mut self.extra_somatic, other.extra_somatic, |c| *c);
        extend_sorted(&mut self.star_facts, other.star_facts, |s| *s);
        extend_sorted(&mut self.band0_intervals, other.band0_intervals, |b| *b);
    }

    /// Adds what the tile itself does not tell about the attributes of `call`. Calls of an allele
    /// come in the order of their subjects.
    pub(crate) fn add_call(&mut self, call: &CallFact, exact: bool) {
        let (key, local) = ((call.modality, call.allele_uid), call.subject.local_id().0);
        if exact {
            self.insert_exact_call_attr(key.0, key.1, local, call.gq, call.hom);
        }
        if call.zero_gq {
            self.zero_gq.entry(key).or_default().push(local);
        }
    }

    /// Whether the source of a call gives `GQ` as `0`.
    pub(crate) fn is_zero_gq(&self, key: (ModalitySlot, AlleleUid), local: u16) -> bool {
        let locals = self.zero_gq.get(&key);
        locals.is_some_and(|l| l.binary_search(&local).is_ok())
    }

    /// Inserts an exact `(gq, raw_hom_flag)` override for `(modality, allele_uid, local)`.
    pub fn insert_exact_call_attr(
        &mut self,
        modality: ModalitySlot,
        allele_uid: AlleleUid,
        local: u16,
        gq: u8,
        hom: bool,
    ) {
        let vec = self
            .exact_call_attrs
            .entry((modality, allele_uid))
            .or_default();
        if vec.last().is_none_or(|&(prev, _, _)| prev < local) {
            vec.push((local, gq, hom));
        } else {
            match vec.binary_search_by_key(&local, |&(l, _, _)| l) {
                Ok(idx) => {
                    if let Some(slot) = vec.get_mut(idx) {
                        *slot = (local, gq, hom);
                    }
                }
                Err(idx) => vec.insert(idx, (local, gq, hom)),
            }
        }
    }

    /// Looks up an exact `(gq, raw_hom_flag)` override in $O(\log k)$ binary search.
    #[must_use]
    pub fn get_exact_call_attr(
        &self,
        modality: ModalitySlot,
        allele_uid: &AlleleUid,
        local: u16,
    ) -> Option<(u8, bool)> {
        let entries = self.exact_call_attrs.get(&(modality, *allele_uid))?;
        let idx = entries.binary_search_by_key(&local, |&(l, _, _)| l).ok()?;
        let &(_, gq, hom) = entries.get(idx)?;
        Some((gq, hom))
    }

    /// Encodes this metadata inside a genuine single-framed `.wtl.col` [`DetachedColumn`] using
    /// compact binary Zstd-compressed `MAGIC_TILE_AUX_V4`.
    ///
    /// # Errors
    /// Returns framing, compression, or column encoding errors.
    pub fn encode_as_detached_column(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
        generation: u64,
    ) -> Result<Vec<u8>, CoreError> {
        let raw_binary = wire_v4::encode_binary_v4(self)?;
        let compressed = compress_aux_zstd_tl(&raw_binary)?;
        let cell_bytes = encode_frame(MAGIC_TILE_AUX_V4, &compressed)?;
        let col = DetachedColumn::from_cells(
            FieldId::ANNOTATION_BASE,
            DetachedColumnKind::CustomBytes,
            generation.max(1),
            window,
            stripe,
            &[(0, ColumnValue::Bytes(&cell_bytes))],
        )?;
        col.encode()
    }

    /// Encodes this metadata using legacy `MAGIC_TILE_AUX_V3` framing (retained for backward
    /// compatibility and compression-ratio verification).
    ///
    /// # Errors
    /// Returns framing, compression, or column encoding errors.
    pub fn encode_as_detached_column_v3(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
        generation: u64,
    ) -> Result<Vec<u8>, CoreError> {
        let raw_binary = wire::encode_binary_v3(self)?;
        let compressed = compress_aux_zstd_tl(&raw_binary)?;
        let cell_bytes = encode_frame(MAGIC_TILE_AUX_V3, &compressed)?;
        let col = DetachedColumn::from_cells(
            FieldId::ANNOTATION_BASE,
            DetachedColumnKind::CustomBytes,
            generation.max(1),
            window,
            stripe,
            &[(0, ColumnValue::Bytes(&cell_bytes))],
        )?;
        col.encode()
    }

    /// Decodes `TileAuxData` from a `.wtl.col` [`DetachedColumn`] payload (supporting v4 compact
    /// binary+Zstd, v3 byte-shuffled columnar+Zstd, v2 binary+Zstd, and legacy v1 JSON frames).
    ///
    /// # Errors
    /// Returns column, decompression, or frame decoding errors.
    pub fn decode_from_detached_column(bytes: &[u8]) -> Result<Self, CoreError> {
        let col = DetachedColumn::decode(bytes)?;
        let Some(ColumnValue::Bytes(raw)) = col.get(0) else {
            return Err(CoreError::Codec(
                "missing auxiliary metadata cell in .wtl.col".to_owned(),
            ));
        };
        if raw.starts_with(&MAGIC_TILE_AUX_V4) {
            let compressed = decode_frame(MAGIC_TILE_AUX_V4, raw)?;
            let decompressed = zstd::stream::decode_all(compressed)
                .map_err(|e| CoreError::Codec(format!("TileAuxData v4 zstd decompress: {e}")))?;
            wire_v4::decode_binary_v4(&decompressed)
        } else if raw.starts_with(&MAGIC_TILE_AUX_V3) {
            let compressed = decode_frame(MAGIC_TILE_AUX_V3, raw)?;
            let decompressed = zstd::stream::decode_all(compressed)
                .map_err(|e| CoreError::Codec(format!("TileAuxData v3 zstd decompress: {e}")))?;
            wire::decode_binary_v3(&decompressed)
        } else if raw.starts_with(&MAGIC_TILE_AUX_V2) {
            let compressed = decode_frame(MAGIC_TILE_AUX_V2, raw)?;
            let decompressed = zstd::stream::decode_all(compressed)
                .map_err(|e| CoreError::Codec(format!("TileAuxData zstd decompress: {e}")))?;
            wire::decode_binary_v2(&decompressed)
        } else {
            CoreError::reject_newer(MAGIC_TILE_AUX_V4, raw)?;
            let legacy: LegacyTileAuxV1 = decode_json_frame(MAGIC_TILE_AUX_V1, raw)?;
            let mut out = Self {
                exact_call_attrs: BTreeMap::new(),
                zero_dosage_calls: legacy.zero_dosage_calls,
                band0_intervals: legacy.band0_intervals,
                star_facts: legacy.star_facts,
                extra_somatic: legacy.extra_somatic,
                zero_gq: BTreeMap::new(),
            };
            for ((modality, allele_uid, local), (gq, hom)) in legacy.exact_call_attrs {
                out.insert_exact_call_attr(modality, allele_uid, local, gq, hom);
            }
            Ok(out)
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use serde::Serialize;
    use warptile_core::wire::WireWriter;
    use warptile_core::{
        AllelePayload, ContigId, CoordSystemDigest, GlobalSubjectId, LocalSubjectId, LocusAnchor,
    };

    use super::*;
    use crate::facts::SlotKind;
    use crate::frame::encode_json_frame;

    #[derive(Serialize)]
    struct LegacyOut {
        #[serde(with = "map_as_vec")]
        exact_call_attrs: BTreeMap<(ModalitySlot, AlleleUid, u16), (u8, bool)>,
        zero_dosage_calls: Vec<CallFact>,
        band0_intervals: Vec<(ModalitySlot, u16, u32, u32)>,
        star_facts: Vec<StarFact>,
        extra_somatic: Vec<CallFact>,
    }

    fn test_uid(pos: u32) -> AlleleUid {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        AlleleUid::compute(
            coord,
            &LocusAnchor::Linear {
                contig: ContigId(22),
                pos_0based: pos,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"C".to_vec(),
            },
        )
    }

    #[test]
    fn tile_aux_v3_byte_shuffle_roundtrip_v1_v2_compat_and_scrub() {
        let uid = test_uid(20_000_240);
        let uid_orphan = test_uid(20_000_250);
        let mut aux = TileAuxData::default();
        for local in [1_u16, 5, 42, 4096, 65_535] {
            aux.insert_exact_call_attr(ModalitySlot::SrsWgs, uid, local, 99, local % 2 == 0);
        }
        aux.insert_exact_call_attr(ModalitySlot::HiFiWgs, uid_orphan, 42, 77, false);
        aux.band0_intervals
            .push((ModalitySlot::SrsWgs, 7, 20_000_000, 20_000_010));
        aux.band0_intervals
            .push((ModalitySlot::SrsWgs, 42, 20_000_020, 20_000_030));
        aux.star_facts.push(StarFact {
            written_first: false,
            subject: GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(42)),
            modality: ModalitySlot::SrsWgs,
            start_0based: 20_000_230,
            end_0based_excl: 20_000_260,
            is_hom: false,
            origin_allele: uid,
            called_ploidy: None,
        });
        aux.zero_dosage_calls.push(CallFact {
            written_first: false,
            allele_uid: uid,
            subject: GlobalSubjectId::from_stripe_and_local(SubjectStripeId(0), LocalSubjectId(42)),
            modality: ModalitySlot::SrsWgs,
            slot: SlotKind::Germline,
            dosage: 0,
            hom: false,
            phased: false,
            pass: true,
            gq: 30,
            zero_gq: false,
            somatic: false,
            somatic_vaf: None,
            heteroplasmy: None,
        });

        let win = WindowId::from_linear_pos(ContigId(22), 20_000_240).0;
        let stripe = SubjectStripeId(0);
        let col_bytes = aux.encode_as_detached_column(win, stripe, 1).unwrap();
        let decoded = TileAuxData::decode_from_detached_column(&col_bytes).unwrap();
        assert_eq!(decoded, aux);
        assert_eq!(
            decoded.get_exact_call_attr(ModalitySlot::SrsWgs, &uid, 42),
            Some((99, true))
        );
        assert_eq!(
            decoded.get_exact_call_attr(ModalitySlot::SrsWgs, &uid, 43),
            None
        );

        let mut scrubbed = decoded;
        let mut shred = Bitmap::new();
        shred.add(42);
        scrubbed.scrub_subjects(&shred);
        assert_eq!(
            scrubbed.get_exact_call_attr(ModalitySlot::SrsWgs, &uid, 42),
            None
        );
        assert_eq!(
            scrubbed.get_exact_call_attr(ModalitySlot::SrsWgs, &uid, 5),
            Some((99, false))
        );
        assert!(
            !scrubbed
                .exact_call_attrs
                .contains_key(&(ModalitySlot::HiFiWgs, uid_orphan))
        );
        assert_eq!(scrubbed.band0_intervals.len(), 1);
        assert_eq!(scrubbed.star_facts.len(), 0);
        assert_eq!(scrubbed.zero_dosage_calls.len(), 0);
    }

    #[test]
    #[expect(clippy::too_many_lines)]
    fn tile_aux_legacy_v1_and_v2_backward_compat() {
        let uid = test_uid(20_000_240);
        let win = WindowId::from_linear_pos(ContigId(22), 20_000_240).0;
        let stripe = SubjectStripeId(0);

        let mut flat = BTreeMap::new();
        flat.insert((ModalitySlot::SrsWgs, uid, 42), (99, true));
        let legacy_cell = encode_json_frame(
            MAGIC_TILE_AUX_V1,
            &LegacyOut {
                exact_call_attrs: flat,
                zero_dosage_calls: Vec::new(),
                band0_intervals: Vec::new(),
                star_facts: Vec::new(),
                extra_somatic: Vec::new(),
            },
        )
        .unwrap();
        let legacy_col = DetachedColumn::from_cells(
            FieldId::ANNOTATION_BASE,
            DetachedColumnKind::CustomBytes,
            1,
            win,
            stripe,
            &[(0, ColumnValue::Bytes(&legacy_cell))],
        )
        .unwrap()
        .encode()
        .unwrap();
        let from_v1 = TileAuxData::decode_from_detached_column(&legacy_col).unwrap();
        assert_eq!(
            from_v1.get_exact_call_attr(ModalitySlot::SrsWgs, &uid, 42),
            Some((99, true))
        );

        let mut v2w = WireWriter::new();
        v2w.write_u32(1);
        v2w.write_u8(ModalitySlot::SrsWgs.as_u8());
        v2w.write_raw(&uid.to_bytes());
        v2w.write_u32(1);
        v2w.write_varint_u64(42);
        v2w.write_u8(88);
        v2w.write_u8(1);
        v2w.write_u32(0);
        v2w.write_u32(0);
        let v2_zstd = compress_aux_zstd_tl(v2w.as_slice()).unwrap();
        let v2_cell = encode_frame(MAGIC_TILE_AUX_V2, &v2_zstd).unwrap();
        let v2_col = DetachedColumn::from_cells(
            FieldId::ANNOTATION_BASE,
            DetachedColumnKind::CustomBytes,
            1,
            win,
            stripe,
            &[(0, ColumnValue::Bytes(&v2_cell))],
        )
        .unwrap()
        .encode()
        .unwrap();
        let from_v2 = TileAuxData::decode_from_detached_column(&v2_col).unwrap();
        assert_eq!(
            from_v2.get_exact_call_attr(ModalitySlot::SrsWgs, &uid, 42),
            Some((88, true))
        );

        // Verify v3 backward compatibility and v4 compression win over v3.
        let uid2 = test_uid(20_000_260);
        let uid3 = test_uid(20_000_270);
        let uid4 = test_uid(20_000_280);
        let mut rich = TileAuxData::default();
        for local in 0_u16..600 {
            // Const GQ (99) + all hom == false
            rich.insert_exact_call_attr(ModalitySlot::SrsWgs, uid, local * 2, 99, false);
            // Const GQ (42) + all hom == true
            rich.insert_exact_call_attr(ModalitySlot::SrsWgs, uid2, local * 2 + 1, 42, true);
            // Mixed GQ + mixed hom (1-bit packed)
            rich.insert_exact_call_attr(
                ModalitySlot::HiFiWgs,
                uid3,
                local,
                u8::try_from(20 + (local % 79)).unwrap(),
                local % 5 == 0,
            );
        }
        for local in 0_u16..200 {
            rich.star_facts.push(StarFact {
                written_first: false,
                subject: GlobalSubjectId::from_stripe_and_local(
                    SubjectStripeId(0),
                    LocalSubjectId(local),
                ),
                modality: ModalitySlot::SrsWgs,
                start_0based: 20_000_200,
                end_0based_excl: 20_000_350,
                is_hom: local % 7 == 0,
                origin_allele: uid4,
                called_ploidy: None,
            });
        }

        let v3_col = rich.encode_as_detached_column_v3(win, stripe, 1).unwrap();
        let v4_col = rich.encode_as_detached_column(win, stripe, 1).unwrap();
        let dec_v3 = TileAuxData::decode_from_detached_column(&v3_col).unwrap();
        let dec_v4 = TileAuxData::decode_from_detached_column(&v4_col).unwrap();
        assert_eq!(dec_v3, rich);
        assert_eq!(dec_v4, rich);
        assert!(
            v4_col.len() * 2 < v3_col.len(),
            "expected WAUX v4 ({} B) to be materially smaller (< 50%) than WAUX v3 ({} B)",
            v4_col.len(),
            v3_col.len()
        );
    }
}
