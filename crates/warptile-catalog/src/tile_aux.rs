//! Compact binary + Zstd auxiliary fidelity metadata (`TileAuxData`, `MAGIC_TILE_AUX_V2`)
//! stored in a companion `.wtl.col` [`DetachedColumn`] whenever a tile contains Common-plane
//! `GQ`s, non-multiple-of-5 `GQ`s, explicit `Band0` intervals, `origin_allele` spanning-deletion
//! tags, or zero-dosage/`vaf: None` somatic records.
//!
//! Decoders transparently accept both compact binary+Zstd `WAUX\x02\x00\x00\x00` (`MAGIC_TILE_AUX_V2`)
//! and legacy JSON `WAUX\x01\x00\x00\x00` (`MAGIC_TILE_AUX_V1`).

use std::cell::RefCell;
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{AlleleUid, CoreError, FieldId, ModalitySlot, SubjectStripeId, WindowId};
use warptile_stripe::{ColumnValue, DetachedColumn, DetachedColumnKind};

use crate::facts::{CallFact, StarFact};
use crate::frame::{
    MAGIC_TILE_AUX_V1, MAGIC_TILE_AUX_V2, decode_frame, decode_json_frame, encode_frame, json_err,
    len_u32, map_as_vec,
};

/// Zstd compression level for `MAGIC_TILE_AUX_V2` binary payloads.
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

/// Rare tail sections serialized compactly alongside binary `exact_call_attrs` + `band0_intervals`.
#[derive(Debug, Serialize)]
struct AuxTailSections<'a> {
    zero_dosage_calls: &'a [CallFact],
    star_facts: &'a [StarFact],
    extra_somatic: &'a [CallFact],
}

#[derive(Debug, Deserialize)]
struct OwnedAuxTailSections {
    zero_dosage_calls: Vec<CallFact>,
    star_facts: Vec<StarFact>,
    extra_somatic: Vec<CallFact>,
}

impl TileAuxData {
    /// Returns `true` when the `.wtl` `SuperTile` alone carries 100% of facts without sidecar data.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.exact_call_attrs.is_empty()
            && self.zero_dosage_calls.is_empty()
            && self.band0_intervals.is_empty()
            && self.star_facts.is_empty()
            && self.extra_somatic.is_empty()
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
    /// Zstd-compressed binary `MAGIC_TILE_AUX_V2`.
    ///
    /// # Errors
    /// Returns framing, compression, or column encoding errors.
    pub fn encode_as_detached_column(
        &self,
        window: WindowId,
        stripe: SubjectStripeId,
        generation: u64,
    ) -> Result<Vec<u8>, CoreError> {
        let raw_binary = self.encode_binary_v2()?;
        let compressed = compress_aux_zstd_tl(&raw_binary)?;
        let cell_bytes = encode_frame(MAGIC_TILE_AUX_V2, &compressed)?;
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

    /// Decodes `TileAuxData` from a `.wtl.col` [`DetachedColumn`] payload (supporting both v2
    /// binary+Zstd and legacy v1 JSON frames).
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
        if raw.starts_with(&MAGIC_TILE_AUX_V2) {
            let compressed = decode_frame(MAGIC_TILE_AUX_V2, raw)?;
            let decompressed = zstd::stream::decode_all(compressed)
                .map_err(|e| CoreError::Codec(format!("TileAuxData zstd decompress: {e}")))?;
            Self::decode_binary_v2(&decompressed)
        } else {
            let legacy: LegacyTileAuxV1 = decode_json_frame(MAGIC_TILE_AUX_V1, raw)?;
            let mut out = Self {
                exact_call_attrs: BTreeMap::new(),
                zero_dosage_calls: legacy.zero_dosage_calls,
                band0_intervals: legacy.band0_intervals,
                star_facts: legacy.star_facts,
                extra_somatic: legacy.extra_somatic,
            };
            for ((modality, allele_uid, local), (gq, hom)) in legacy.exact_call_attrs {
                out.insert_exact_call_attr(modality, allele_uid, local, gq, hom);
            }
            Ok(out)
        }
    }

    fn encode_binary_v2(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(
            self.exact_call_attrs
                .len()
                .saturating_mul(80)
                .saturating_add(256),
        );
        w.write_u32(len_u32(self.exact_call_attrs.len(), "aux group count")?);
        for (&(modality, allele_uid), entries) in &self.exact_call_attrs {
            w.write_u8(modality.as_u8());
            w.write_raw(&allele_uid.to_bytes());
            w.write_u32(len_u32(entries.len(), "aux group entry count")?);
            let mut prev_local = 0_u16;
            for (idx, &(local, gq, hom)) in entries.iter().enumerate() {
                let delta = if idx == 0 {
                    local
                } else {
                    local.saturating_sub(prev_local)
                };
                w.write_varint_u64(u64::from(delta));
                w.write_u8(gq);
                w.write_u8(u8::from(hom));
                prev_local = local;
            }
        }
        w.write_u32(len_u32(self.band0_intervals.len(), "aux band0 count")?);
        for &(modality, local, start, end) in &self.band0_intervals {
            w.write_u8(modality.as_u8());
            w.write_u16(local);
            w.write_u32(start);
            w.write_u32(end);
        }
        let has_tail = !self.zero_dosage_calls.is_empty()
            || !self.star_facts.is_empty()
            || !self.extra_somatic.is_empty();
        if has_tail {
            let tail = serde_json::to_vec(&AuxTailSections {
                zero_dosage_calls: &self.zero_dosage_calls,
                star_facts: &self.star_facts,
                extra_somatic: &self.extra_somatic,
            })
            .map_err(|e| json_err(&e))?;
            w.write_u32(len_u32(tail.len(), "aux tail length")?);
            w.write_raw(&tail);
        } else {
            w.write_u32(0);
        }
        Ok(w.into_bytes())
    }

    fn decode_binary_v2(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let group_count =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "aux group count",
            })?;
        let mut exact_call_attrs = ExactCallAttrMap::new();
        for _ in 0..group_count {
            let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
            let uid_raw = cur.read_array::<{ AlleleUid::WIRE_LEN }>()?;
            let allele_uid = AlleleUid::from_bytes(uid_raw)?;
            let count =
                usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                    context: "aux entry count",
                })?;
            let mut entries = Vec::with_capacity(count);
            let mut prev_local = 0_u16;
            for idx in 0..count {
                let delta_u64 = cur.read_varint_u64()?;
                let delta = u16::try_from(delta_u64).map_err(|_| CoreError::IntegerOverflow {
                    context: "aux local_id delta",
                })?;
                let local = if idx == 0 {
                    delta
                } else {
                    prev_local
                        .checked_add(delta)
                        .ok_or(CoreError::IntegerOverflow {
                            context: "aux local_id decode",
                        })?
                };
                let gq = cur.read_u8()?;
                let hom = cur.read_u8()? != 0;
                entries.push((local, gq, hom));
                prev_local = local;
            }
            exact_call_attrs.insert((modality, allele_uid), entries);
        }
        let band0_count =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "aux band0 count",
            })?;
        let mut band0_intervals = Vec::with_capacity(band0_count);
        for _ in 0..band0_count {
            let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
            let local = cur.read_u16()?;
            let start = cur.read_u32()?;
            let end = cur.read_u32()?;
            band0_intervals.push((modality, local, start, end));
        }
        let tail_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "aux tail length",
            })?;
        let (zero_dosage_calls, star_facts, extra_somatic) = if tail_len > 0 {
            let tail_bytes = cur.read_slice(tail_len)?;
            let tail: OwnedAuxTailSections =
                serde_json::from_slice(tail_bytes).map_err(|e| json_err(&e))?;
            (tail.zero_dosage_calls, tail.star_facts, tail.extra_somatic)
        } else {
            (Vec::new(), Vec::new(), Vec::new())
        };
        if !cur.is_eof() {
            return Err(CoreError::Codec(format!(
                "{} trailing bytes in TileAuxData v2 payload",
                cur.remaining()
            )));
        }
        Ok(Self {
            exact_call_attrs,
            zero_dosage_calls,
            band0_intervals,
            star_facts,
            extra_somatic,
        })
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{AllelePayload, ContigId, CoordSystemDigest, LocusAnchor};

    use super::*;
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

    #[test]
    fn tile_aux_v2_binary_zstd_roundtrip_and_v1_fallback() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let uid = AlleleUid::compute(
            coord,
            &LocusAnchor::Linear {
                contig: ContigId(22),
                pos_0based: 20_000_240,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"C".to_vec(),
            },
        );
        let mut aux = TileAuxData::default();
        for local in [1_u16, 5, 42, 4096, 65_535] {
            aux.insert_exact_call_attr(ModalitySlot::SrsWgs, uid, local, 99, local % 2 == 0);
        }
        aux.band0_intervals
            .push((ModalitySlot::SrsWgs, 7, 20_000_000, 20_000_010));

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
    }
}
