//! Streaming decoder for `LFLAG_COLUMNAR_EXT_TAGS` bit-9 lanes with strict remaining-byte
//! allocation bounds and [`DecodeBudget`] enforcement against shared-block OOM amplification.

use warptile_core::wire::WireCursor;
use warptile_core::{CoreError, ExtTagValue};

use super::{
    KIND_FLAG, KIND_FLOAT, KIND_FLOAT_VEC, KIND_INT, KIND_INT_VEC, KIND_STR, TFLAG_HAS_FLOAT,
    TFLAG_HAS_FLOAT_VEC, TFLAG_HAS_INT, TFLAG_HAS_INT_VEC, TFLAG_HAS_OWN, TFLAG_HAS_SHARED,
    TFLAG_HAS_STR, TFLAG_UNIFORM_AT_ZERO,
};
use crate::decode_limit::{DecodeBudget, interned_str_bytes, tag_mem_bytes};
use crate::wire_ext::{get_bytes, get_len, get_str, zigzag_decode};

/// Streaming decoder for `LFLAG_COLUMNAR_EXT_TAGS` bit-9 lanes.
pub(crate) struct ColumnarExtTagsReader<'a> {
    keys: Vec<String>,
    strs: Vec<String>,
    shared_blocks: Vec<(Vec<(String, ExtTagValue)>, u64)>,
    shared_ids: Option<WireCursor<'a>>,
    shared_ats: Option<WireCursor<'a>>,
    own_counts: Option<WireCursor<'a>>,
    key_ids: WireCursor<'a>,
    kinds: WireCursor<'a>,
    ints: WireCursor<'a>,
    floats: WireCursor<'a>,
    str_idxs: WireCursor<'a>,
    int_vecs: WireCursor<'a>,
    float_vecs: WireCursor<'a>,
}

impl<'a> ColumnarExtTagsReader<'a> {
    /// Opens a columnar `ext_tags` lane slice, strictly bounding every table/block length against
    /// remaining wire bytes and charging interned tables + shared blocks to `budget` before
    /// allocating/cloning (H-1).
    pub(crate) fn open(bytes: &'a [u8], budget: &mut DecodeBudget) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let tflags = cur.read_u8()?;
        let n_keys = get_len(&mut cur, 1)?;
        let mut keys = Vec::with_capacity(n_keys);
        for _ in 0..n_keys {
            let k = get_str(&mut cur)?;
            budget.charge_copied_exact(interned_str_bytes(&k))?;
            keys.push(k);
        }
        let strs = if tflags & TFLAG_HAS_STR != 0 {
            let n_strs = get_len(&mut cur, 1)?;
            let mut v = Vec::with_capacity(n_strs);
            for _ in 0..n_strs {
                let s = get_str(&mut cur)?;
                budget.charge_copied_exact(interned_str_bytes(&s))?;
                v.push(s);
            }
            v
        } else {
            Vec::new()
        };
        let (shared_lens, shared_ids, shared_ats) = if tflags & TFLAG_HAS_SHARED != 0 {
            let n_shared = get_len(&mut cur, 1)?;
            let mut lens = Vec::with_capacity(n_shared);
            for _ in 0..n_shared {
                lens.push(get_len(&mut cur, 0)?);
            }
            let ids = WireCursor::new(get_bytes(&mut cur)?);
            let ats = if tflags & TFLAG_UNIFORM_AT_ZERO != 0 {
                None
            } else {
                Some(WireCursor::new(get_bytes(&mut cur)?))
            };
            (lens, Some(ids), ats)
        } else {
            (Vec::new(), None, None)
        };
        let opt_lane = |c: &mut WireCursor<'a>, flag: u8| -> Result<WireCursor<'a>, CoreError> {
            Ok(WireCursor::new(if tflags & flag != 0 {
                get_bytes(c)?
            } else {
                &[]
            }))
        };
        let own_counts = (tflags & TFLAG_HAS_OWN != 0)
            .then(|| get_bytes(&mut cur).map(WireCursor::new))
            .transpose()?;
        let key_ids = WireCursor::new(get_bytes(&mut cur)?);
        let kinds = WireCursor::new(get_bytes(&mut cur)?);
        let ints = opt_lane(&mut cur, TFLAG_HAS_INT)?;
        let floats = opt_lane(&mut cur, TFLAG_HAS_FLOAT)?;
        let str_idxs = opt_lane(&mut cur, TFLAG_HAS_STR)?;
        let int_vecs = opt_lane(&mut cur, TFLAG_HAS_INT_VEC)?;
        let float_vecs = opt_lane(&mut cur, TFLAG_HAS_FLOAT_VEC)?;
        if !cur.is_eof() {
            return Err(CoreError::Codec(
                "trailing bytes in columnar ext_tags container".to_owned(),
            ));
        }
        let mut reader = Self {
            keys,
            strs,
            shared_blocks: Vec::with_capacity(shared_lens.len()),
            shared_ids,
            shared_ats,
            own_counts,
            key_ids,
            kinds,
            ints,
            floats,
            str_idxs,
            int_vecs,
            float_vecs,
        };
        for len in shared_lens {
            if len > reader.kinds.remaining() || len > reader.key_ids.remaining() {
                return Err(CoreError::WireEof {
                    needed: len,
                    remaining: reader.kinds.remaining().min(reader.key_ids.remaining()),
                });
            }
            let mut block = Vec::with_capacity(len);
            let mut block_bytes = 0_u64;
            for _ in 0..len {
                let (k, v) = reader.read_one_tag(budget)?;
                block_bytes = block_bytes.saturating_add(tag_mem_bytes(&k, &v));
                block.push((k, v));
            }
            reader.shared_blocks.push((block, block_bytes));
        }
        Ok(reader)
    }

    fn read_one_tag(
        &mut self,
        budget: &mut DecodeBudget,
    ) -> Result<(String, ExtTagValue), CoreError> {
        let key_idx = usize::try_from(self.key_ids.read_varint_u64()?).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "ext_tag key index",
            }
        })?;
        let key_str = self
            .keys
            .get(key_idx)
            .ok_or_else(|| CoreError::Codec(format!("ext_tag key index {key_idx} out of range")))?
            .as_str();
        let kind = self.kinds.read_u8()?;
        let (extra_bytes, val_kind) = match kind {
            KIND_FLAG => (0_u64, PendingVal::Flag),
            KIND_INT => (
                0_u64,
                PendingVal::Int(zigzag_decode(self.ints.read_varint_u64()?)),
            ),
            KIND_FLOAT => (
                0_u64,
                PendingVal::Float(f64::from_le_bytes(self.floats.read_array::<8>()?)),
            ),
            KIND_STR => {
                let sid = usize::try_from(self.str_idxs.read_varint_u64()?).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "ext_tag str index",
                    }
                })?;
                let s_len = self
                    .strs
                    .get(sid)
                    .ok_or_else(|| {
                        CoreError::Codec(format!("ext_tag str index {sid} out of range"))
                    })?
                    .len();
                (
                    u64::try_from(s_len).unwrap_or(u64::MAX),
                    PendingVal::Str(sid),
                )
            }
            KIND_INT_VEC => {
                let n = get_len(&mut self.int_vecs, 1)?;
                let eb = u64::try_from(n).unwrap_or(u64::MAX).saturating_mul(8);
                (eb, PendingVal::IntVec(n))
            }
            KIND_FLOAT_VEC => {
                let n = get_len(&mut self.float_vecs, 4)?;
                let eb = u64::try_from(n).unwrap_or(u64::MAX).saturating_mul(4);
                (eb, PendingVal::FloatVec(n))
            }
            other => {
                return Err(CoreError::Codec(format!(
                    "unknown columnar ext_tag value kind {other}"
                )));
            }
        };
        let charge = tag_mem_bytes(key_str, &ExtTagValue::Flag).saturating_add(extra_bytes);
        budget.charge_copied_exact(charge)?;
        let key = key_str.to_owned();
        let val = match val_kind {
            PendingVal::Flag => ExtTagValue::Flag,
            PendingVal::Int(v) => ExtTagValue::Int(v),
            PendingVal::Float(v) => ExtTagValue::Float(v),
            PendingVal::Str(sid) => {
                let s = self
                    .strs
                    .get(sid)
                    .ok_or_else(|| {
                        CoreError::Codec(format!("ext_tag str index {sid} out of range"))
                    })?
                    .clone();
                ExtTagValue::Str(s)
            }
            PendingVal::IntVec(n) => {
                let mut v = Vec::with_capacity(n);
                for _ in 0..n {
                    v.push(zigzag_decode(self.int_vecs.read_varint_u64()?));
                }
                ExtTagValue::IntVec(v)
            }
            PendingVal::FloatVec(n) => {
                let mut v = Vec::with_capacity(n);
                for _ in 0..n {
                    v.push(f32::from_le_bytes(self.float_vecs.read_array::<4>()?));
                }
                ExtTagValue::FloatVec(v)
            }
        };
        Ok((key, val))
    }

    fn skip_one_tag(&mut self) -> Result<(), CoreError> {
        let _ = self.key_ids.read_varint_u64()?;
        match self.kinds.read_u8()? {
            KIND_FLAG => Ok(()),
            KIND_INT => self.ints.read_varint_u64().map(|_| ()),
            KIND_FLOAT => self.floats.read_array::<8>().map(|_| ()),
            KIND_STR => self.str_idxs.read_varint_u64().map(|_| ()),
            KIND_INT_VEC => {
                let n = get_len(&mut self.int_vecs, 1)?;
                for _ in 0..n {
                    let _ = self.int_vecs.read_varint_u64()?;
                }
                Ok(())
            }
            KIND_FLOAT_VEC => {
                let n = get_len(&mut self.float_vecs, 4)?;
                let bytes = n.checked_mul(4).ok_or(CoreError::IntegerOverflow {
                    context: "ext_tag float vec skip",
                })?;
                self.float_vecs.read_slice(bytes).map(|_| ())
            }
            other => Err(CoreError::Codec(format!(
                "unknown columnar ext_tag value kind {other}"
            ))),
        }
    }

    fn read_shared_id(&mut self) -> Result<usize, CoreError> {
        match self.shared_ids.as_mut() {
            Some(c) => {
                usize::try_from(c.read_varint_u64()?).map_err(|_| CoreError::IntegerOverflow {
                    context: "ext_tag shared_id",
                })
            }
            None => Ok(0),
        }
    }

    /// Reads the next record's complete `ext_tags` in exact original order, bounding
    /// allocations against remaining lane bytes and charging copied tag blocks to `budget`
    /// before cloning (H-1).
    pub(crate) fn next_record(
        &mut self,
        budget: &mut DecodeBudget,
    ) -> Result<Vec<(String, ExtTagValue)>, CoreError> {
        let shared_id = self.read_shared_id()?;
        let shared_at = if shared_id > 0 {
            self.shared_ats.as_mut().map_or(Ok(0), |c| get_len(c, 0))?
        } else {
            0
        };
        let own_len = self.own_counts.as_mut().map_or(Ok(0), |c| get_len(c, 0))?;
        if own_len > self.kinds.remaining() || own_len > self.key_ids.remaining() {
            return Err(CoreError::WireEof {
                needed: own_len,
                remaining: self.kinds.remaining().min(self.key_ids.remaining()),
            });
        }
        if shared_id > 0 && shared_at > own_len {
            return Err(CoreError::Codec(format!(
                "ext_tag shared_at {shared_at} exceeds own tag count {own_len}"
            )));
        }
        let (shared_len, shared_bytes) = if shared_id > 0 {
            let (block, bytes) = self.shared_blocks.get(shared_id - 1).ok_or_else(|| {
                CoreError::Codec(format!("ext_tag shared_id {shared_id} out of range"))
            })?;
            (block.len(), *bytes)
        } else {
            (0, 0)
        };
        if shared_bytes > 0 {
            budget.charge_copied_exact(shared_bytes)?;
        }
        let mut out = Vec::with_capacity(own_len.saturating_add(shared_len));
        for _ in 0..shared_at {
            out.push(self.read_one_tag(budget)?);
        }
        if shared_id > 0
            && let Some((block, _)) = self.shared_blocks.get(shared_id - 1)
        {
            out.extend(block.iter().cloned());
        }
        for _ in shared_at..own_len {
            out.push(self.read_one_tag(budget)?);
        }
        Ok(out)
    }

    /// Skips the next record's `ext_tags` without allocating strings or vectors.
    pub(crate) fn skip_record(&mut self) -> Result<(), CoreError> {
        let shared_id = self.read_shared_id()?;
        if shared_id > 0
            && let Some(c) = self.shared_ats.as_mut()
        {
            let _ = get_len(c, 0)?;
        }
        let own_len = self.own_counts.as_mut().map_or(Ok(0), |c| get_len(c, 0))?;
        if own_len > self.kinds.remaining() || own_len > self.key_ids.remaining() {
            return Err(CoreError::WireEof {
                needed: own_len,
                remaining: self.kinds.remaining().min(self.key_ids.remaining()),
            });
        }
        for _ in 0..own_len {
            self.skip_one_tag()?;
        }
        Ok(())
    }

    /// Verifies that every sub-lane has been completely consumed.
    pub(crate) fn is_eof(&self) -> bool {
        self.shared_ids.as_ref().is_none_or(WireCursor::is_eof)
            && self.shared_ats.as_ref().is_none_or(WireCursor::is_eof)
            && self.own_counts.as_ref().is_none_or(WireCursor::is_eof)
            && self.key_ids.is_eof()
            && self.kinds.is_eof()
            && self.ints.is_eof()
            && self.floats.is_eof()
            && self.str_idxs.is_eof()
            && self.int_vecs.is_eof()
            && self.float_vecs.is_eof()
    }
}

enum PendingVal {
    Flag,
    Int(i64),
    Float(f64),
    Str(usize),
    IntVec(usize),
    FloatVec(usize),
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::too_many_lines)]
mod tests {
    use warptile_core::wire::WireWriter;
    use warptile_core::{
        AlleleFlags, AllelePayload, AlleleUid, CallsetId, CapsuleVariantRecord, ContigId,
        CoordSystemDigest, GenotypeCall, GlobalSubjectId, LocusAnchor, MissingQuality,
        ModalitySlot, PartitionKind, PhaseInfo,
    };

    use super::*;
    use crate::group_v2::decode_group_v2;
    use crate::group_v2_calls::decode_calls;
    use crate::wire_ext::{put_bytes, put_len, put_str};
    use crate::{CapsuleMode, WarpCapsuleData, WarpCapsuleReader, WarpCapsuleWriter};

    #[test]
    fn hostile_shared_block_len_is_rejected_before_allocation() {
        let mut w = WireWriter::new();
        w.write_u8(TFLAG_HAS_SHARED | TFLAG_UNIFORM_AT_ZERO);
        put_len(&mut w, 1).unwrap();
        put_str(&mut w, "INFO:X").unwrap();
        put_len(&mut w, 1).unwrap();
        // Hostile 2 GiB tag count in shared_lens with 0 bytes in kinds/key_ids!
        w.write_varint_u64(1 << 31);
        put_bytes(&mut w, &[1]).unwrap(); // shared_ids
        put_bytes(&mut w, &[]).unwrap(); // key_ids
        put_bytes(&mut w, &[]).unwrap(); // kinds
        let mut budget = DecodeBudget::new(None);
        budget.begin_group(w.len());
        let err = ColumnarExtTagsReader::open(w.as_slice(), &mut budget)
            .err()
            .unwrap();
        assert!(matches!(err, CoreError::WireEof { .. }), "got {err:?}");
    }

    #[test]
    fn hostile_own_len_and_shared_block_amplification_respect_budget() {
        // 1. Hostile own_len (1 << 30) with empty kinds/key_ids rejects before allocation.
        let mut w = WireWriter::new();
        w.write_u8(TFLAG_HAS_OWN);
        put_len(&mut w, 0).unwrap();
        let mut own = WireWriter::new();
        own.write_varint_u64(1 << 30);
        put_bytes(&mut w, own.as_slice()).unwrap();
        put_bytes(&mut w, &[]).unwrap();
        put_bytes(&mut w, &[]).unwrap();
        let mut budget = DecodeBudget::new(None);
        budget.begin_group(w.len());
        let mut reader = ColumnarExtTagsReader::open(w.as_slice(), &mut budget).unwrap();
        assert!(matches!(
            reader.next_record(&mut budget),
            Err(CoreError::WireEof { .. })
        ));

        // 2. Hostile long string referenced 200 times inside one shared block trips DecodeBudget
        //    during open() itself BEFORE next_record() ever runs (H-1).
        let mut bomb = WireWriter::new();
        bomb.write_u8(TFLAG_HAS_SHARED | TFLAG_UNIFORM_AT_ZERO | TFLAG_HAS_STR);
        put_len(&mut bomb, 1).unwrap();
        put_str(&mut bomb, "INFO:BOMB").unwrap();
        put_len(&mut bomb, 1).unwrap();
        put_str(&mut bomb, &"Z".repeat(65_536)).unwrap();
        put_len(&mut bomb, 1).unwrap(); // 1 shared block
        put_len(&mut bomb, 200).unwrap(); // 200 tags referencing the 64 KiB string = 12.8 MiB
        put_bytes(&mut bomb, &[1]).unwrap(); // shared_ids
        put_bytes(&mut bomb, &[0_u8; 200]).unwrap(); // key_ids
        put_bytes(&mut bomb, &[KIND_STR; 200]).unwrap(); // kinds
        put_bytes(&mut bomb, &[0_u8; 200]).unwrap(); // str_idxs
        let mut tight = DecodeBudget::new(Some(256 * 1024));
        tight.begin_group(bomb.len());
        assert!(
            ColumnarExtTagsReader::open(bomb.as_slice(), &mut tight).is_err(),
            "shared-block string amplification must trip DecodeBudget inside open()"
        );

        // 3. Valid columnar group (16x 8 KiB string = ~130 KiB, ratio ~15x <= 32x so
        //    LFLAG_COLUMNAR_EXT_TAGS stays enabled) fails on BOTH decode_group_v2 (read_contig)
        //    AND decode_calls (read_stored_calls) under a 64 KiB DecodeBudget (H-1).
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let anchor = LocusAnchor::Linear {
            contig: ContigId(0),
            pos_0based: 100,
            ref_len: 1,
        };
        let payload = AllelePayload::LinearAlt {
            ref_bases: b"A".to_vec(),
            alt_bases: b"G".to_vec(),
        };
        let big_rec = CapsuleVariantRecord {
            allele_uid: AlleleUid::compute(coord, &anchor, &payload),
            anchor,
            payload,
            flags: AlleleFlags::empty(),
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall {
                alleles: vec![Some(0), Some(1)],
                phased: false,
            },
            phase: PhaseInfo::default(),
            filter: vec!["PASS".to_owned()],
            gq: 50,
            dp: 30,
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
            missing: MissingQuality::empty(),
            ext_tags: (0..12)
                .map(|i| (format!("INFO:T{i}"), ExtTagValue::Str("X".repeat(8192))))
                .collect(),
        };
        let big_refs = [&big_rec];
        let big_input = crate::group::GroupInput {
            records: big_refs.to_vec(),
            ref_blocks: Vec::new(),
            spanning: Vec::new(),
            witnesses: Vec::new(),
            packed: Vec::new(),
            shared: Vec::new(),
        };
        let group =
            crate::group_v2::encode_group_v2(&big_input, CapsuleMode::LosslessClinical).unwrap();
        assert!(
            group.len() < 16_384,
            "16x repeated 8 KiB string must stay columnar-compressed (got {} B)",
            group.len()
        );
        let mut b1 = DecodeBudget::new(Some(64 * 1024));
        b1.begin_group(group.len());
        assert!(
            decode_group_v2(&group, ContigId(0), CapsuleMode::LosslessClinical, &mut b1).is_err(),
            "decode_group_v2 must reject oversized columnar ext_tags under tight budget"
        );
        let mut b2 = DecodeBudget::new(Some(64 * 1024));
        assert!(
            decode_calls(
                &group,
                ContigId(0),
                CapsuleMode::LosslessClinical,
                &[100],
                &mut b2
            )
            .is_err(),
            "decode_calls must reject oversized columnar ext_tags under tight budget (H-1)"
        );
    }

    #[test]
    fn h2_default_options_roundtrip_100k_records_with_long_repeated_info_string() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let big_info = "C".repeat(2048);
        let mut cap = WarpCapsuleData::new(
            CallsetId(1),
            GlobalSubjectId(1),
            ModalitySlot::from_u8(0).unwrap(),
            CapsuleMode::LosslessClinical,
        );
        cap.records.reserve(100_000);
        for pos in 0_u32..100_000 {
            let anchor = LocusAnchor::Linear {
                contig: ContigId(0),
                pos_0based: pos.saturating_mul(2),
                ref_len: 1,
            };
            let payload = AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            };
            cap.records.push(CapsuleVariantRecord {
                allele_uid: AlleleUid::compute(coord, &anchor, &payload),
                anchor,
                payload,
                flags: AlleleFlags::empty(),
                partition: PartitionKind::GermlineDiploid,
                gt: GenotypeCall {
                    alleles: vec![Some(0), Some(1)],
                    phased: false,
                },
                phase: PhaseInfo::default(),
                filter: vec!["PASS".to_owned()],
                gq: 50,
                dp: 30,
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
                missing: MissingQuality::empty(),
                ext_tags: vec![("INFO:CSQ".to_owned(), ExtTagValue::Str(big_info.clone()))],
            });
        }
        let encoded = WarpCapsuleWriter::write(&cap, None).unwrap();
        // Default reader (CapsuleOpenOptions::default() — NO override!) MUST decode cleanly!
        let reader = WarpCapsuleReader::open(&encoded, None).unwrap();
        let decoded = reader.read_contig(ContigId(0)).unwrap();
        assert_eq!(decoded.records.len(), 100_000);
        assert_eq!(decoded.records[0].ext_tags, cap.records[0].ext_tags);
        assert_eq!(
            decoded.records[99_999].ext_tags,
            cap.records[99_999].ext_tags
        );
    }
}
