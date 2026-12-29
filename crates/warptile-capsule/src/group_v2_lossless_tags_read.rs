//! Streaming decoder for `LFLAG_COLUMNAR_EXT_TAGS` bit-9 lanes with strict remaining-byte
//! allocation bounds and [`DecodeBudget`] enforcement against shared-block OOM amplification.

use std::mem::size_of;

use warptile_core::wire::WireCursor;
use warptile_core::{CoreError, ExtTagValue};

use super::{
    KIND_FLAG, KIND_FLOAT, KIND_FLOAT_VEC, KIND_INT, KIND_INT_VEC, KIND_STR, TFLAG_HAS_FLOAT,
    TFLAG_HAS_FLOAT_VEC, TFLAG_HAS_INT, TFLAG_HAS_INT_VEC, TFLAG_HAS_OWN, TFLAG_HAS_SHARED,
    TFLAG_HAS_STR, TFLAG_UNIFORM_AT_ZERO,
};
use crate::decode_limit::DecodeBudget;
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

fn tag_mem_bytes(key: &str, val: &ExtTagValue) -> u64 {
    let base = u64::try_from(size_of::<(String, ExtTagValue)>())
        .unwrap_or(64)
        .saturating_add(u64::try_from(key.len()).unwrap_or(u64::MAX));
    let extra = match val {
        ExtTagValue::Str(s) => u64::try_from(s.len()).unwrap_or(u64::MAX),
        ExtTagValue::IntVec(v) => u64::try_from(v.len()).unwrap_or(u64::MAX).saturating_mul(8),
        ExtTagValue::FloatVec(v) => u64::try_from(v.len()).unwrap_or(u64::MAX).saturating_mul(4),
        ExtTagValue::Flag | ExtTagValue::Int(_) | ExtTagValue::Float(_) => 0,
    };
    base.saturating_add(extra)
}

impl<'a> ColumnarExtTagsReader<'a> {
    /// Opens a columnar `ext_tags` lane slice, strictly bounding every table/block length against
    /// remaining wire bytes before allocating.
    pub(crate) fn open(bytes: &'a [u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        let tflags = cur.read_u8()?;
        let n_keys = get_len(&mut cur, 1)?;
        let mut keys = Vec::with_capacity(n_keys);
        for _ in 0..n_keys {
            keys.push(get_str(&mut cur)?);
        }
        let strs = if tflags & TFLAG_HAS_STR != 0 {
            let n_strs = get_len(&mut cur, 1)?;
            let mut v = Vec::with_capacity(n_strs);
            for _ in 0..n_strs {
                v.push(get_str(&mut cur)?);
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
                let (k, v) = reader.read_one_tag(None)?;
                block_bytes = block_bytes.saturating_add(tag_mem_bytes(&k, &v));
                block.push((k, v));
            }
            reader.shared_blocks.push((block, block_bytes));
        }
        Ok(reader)
    }

    fn read_one_tag(
        &mut self,
        budget: Option<&mut DecodeBudget>,
    ) -> Result<(String, ExtTagValue), CoreError> {
        let key_idx = usize::try_from(self.key_ids.read_varint_u64()?).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "ext_tag key index",
            }
        })?;
        let key = self
            .keys
            .get(key_idx)
            .ok_or_else(|| CoreError::Codec(format!("ext_tag key index {key_idx} out of range")))?
            .clone();
        let kind = self.kinds.read_u8()?;
        let val = match kind {
            KIND_FLAG => ExtTagValue::Flag,
            KIND_INT => ExtTagValue::Int(zigzag_decode(self.ints.read_varint_u64()?)),
            KIND_FLOAT => ExtTagValue::Float(f64::from_le_bytes(self.floats.read_array::<8>()?)),
            KIND_STR => {
                let sid = usize::try_from(self.str_idxs.read_varint_u64()?).map_err(|_| {
                    CoreError::IntegerOverflow {
                        context: "ext_tag str index",
                    }
                })?;
                let s = self
                    .strs
                    .get(sid)
                    .ok_or_else(|| {
                        CoreError::Codec(format!("ext_tag str index {sid} out of range"))
                    })?
                    .clone();
                ExtTagValue::Str(s)
            }
            KIND_INT_VEC => {
                let n = get_len(&mut self.int_vecs, 1)?;
                let mut v = Vec::with_capacity(n);
                for _ in 0..n {
                    v.push(zigzag_decode(self.int_vecs.read_varint_u64()?));
                }
                ExtTagValue::IntVec(v)
            }
            KIND_FLOAT_VEC => {
                let n = get_len(&mut self.float_vecs, 4)?;
                let mut v = Vec::with_capacity(n);
                for _ in 0..n {
                    v.push(f32::from_le_bytes(self.float_vecs.read_array::<4>()?));
                }
                ExtTagValue::FloatVec(v)
            }
            other => {
                return Err(CoreError::Codec(format!(
                    "unknown columnar ext_tag value kind {other}"
                )));
            }
        };
        if let Some(b) = budget {
            b.charge_copied_bytes(tag_mem_bytes(&key, &val))?;
        }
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
    /// allocations against remaining lane bytes and charging copied tag blocks to `budget`.
    pub(crate) fn next_record(
        &mut self,
        mut budget: Option<&mut DecodeBudget>,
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
        if shared_bytes > 0
            && let Some(b) = budget.as_deref_mut()
        {
            b.charge_copied_bytes(shared_bytes)?;
        }
        let mut out = Vec::with_capacity(own_len.saturating_add(shared_len));
        for _ in 0..shared_at {
            out.push(self.read_one_tag(budget.as_deref_mut())?);
        }
        if shared_id > 0
            && let Some((block, _)) = self.shared_blocks.get(shared_id - 1)
        {
            out.extend(block.iter().cloned());
        }
        for _ in shared_at..own_len {
            out.push(self.read_one_tag(budget.as_deref_mut())?);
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

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::wire::WireWriter;

    use super::*;
    use crate::wire_ext::{put_bytes, put_len, put_str};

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
        let err = ColumnarExtTagsReader::open(w.as_slice()).err().unwrap();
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
        let mut reader = ColumnarExtTagsReader::open(w.as_slice()).unwrap();
        assert!(matches!(
            reader.next_record(None),
            Err(CoreError::WireEof { .. })
        ));

        // 2. Tiny shared-tag payload repeated across many records trips DecodeBudget!
        let mut w = WireWriter::new();
        w.write_u8(TFLAG_HAS_SHARED | TFLAG_UNIFORM_AT_ZERO | TFLAG_HAS_STR);
        put_len(&mut w, 1).unwrap();
        put_str(&mut w, "INFO:BIG").unwrap();
        put_len(&mut w, 1).unwrap();
        put_str(&mut w, &"A".repeat(2048)).unwrap();
        put_len(&mut w, 1).unwrap();
        put_len(&mut w, 1).unwrap();
        put_bytes(&mut w, &[1, 1, 1, 1]).unwrap(); // 4 records referencing block 1
        put_bytes(&mut w, &[0]).unwrap(); // key_ids for block 1
        put_bytes(&mut w, &[KIND_STR]).unwrap(); // kinds for block 1
        put_bytes(&mut w, &[0]).unwrap(); // str_idxs for block 1
        let mut reader = ColumnarExtTagsReader::open(w.as_slice()).unwrap();
        let mut budget = DecodeBudget::new(Some(3000));
        budget.begin_group(w.len());
        assert!(reader.next_record(Some(&mut budget)).is_ok());
        assert!(
            reader.next_record(Some(&mut budget)).is_err(),
            "repeated cloning of large shared tag block must trip DecodeBudget"
        );
    }
}
