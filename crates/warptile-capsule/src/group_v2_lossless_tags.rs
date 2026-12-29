//! Typed columnar + per-group deduplicated `ext_tags` / `INFO` codec for `LosslessClinical`
//! contig groups (`LFLAG_COLUMNAR_EXT_TAGS`, Issue #50).
//!
//! Layout inside the bit-9 optional lane:
//! - `tflags: u8` (`HAS_SHARED | UNIFORM_AT_ZERO | HAS_OWN | HAS_INT | HAS_FLOAT | HAS_STR |
//!   HAS_INT_VEC | HAS_FLOAT_VEC`)
//! - `key_table`: `n_keys (varint) | key_str...` (interned once per contig group)
//! - `str_table` (if `HAS_STR`): `n_strs (varint) | val_str...`
//! - `shared_lens` (if `HAS_SHARED`): `n_shared (varint) | tag_count (varint)...`
//! - `shared_ids` (if `HAS_SHARED`): length-prefixed varint lane (`0` = none, `1..=n_shared` = idx)
//! - `shared_ats` (if `HAS_SHARED && !UNIFORM_AT_ZERO`): length-prefixed varint lane
//! - `own_counts` (if `HAS_OWN`): length-prefixed varint lane
//! - `key_ids`: length-prefixed varint lane (shared table entries, then all own entries)
//! - `kinds`: length-prefixed raw byte lane (`0=Flag, 1=Int, 2=Float, 3=Str, 4=IntVec, 5=FloatVec`)
//! - Homogeneous typed value lanes (present only when the corresponding `tflags` bit is set):
//!   - `ints`: length-prefixed `ZigZag` varints
//!   - `floats`: length-prefixed `f64` LE bytes
//!   - `str_idxs`: length-prefixed varint indices into `str_table`
//!   - `int_vecs`: length-prefixed `len (varint)` + `ZigZag` elements
//!   - `float_vecs`: length-prefixed `len (varint)` + `f32` LE elements

use std::collections::HashMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{CapsuleVariantRecord, CoreError, ExtTagValue};

use crate::shared_tags::SharedTags;
use crate::wire_ext::{
    get_bytes, get_len, get_str, len_u64, put_bytes, put_len, put_str, zigzag_decode, zigzag_encode,
};

const TFLAG_HAS_SHARED: u8 = 0x01;
const TFLAG_UNIFORM_AT_ZERO: u8 = 0x02;
const TFLAG_HAS_OWN: u8 = 0x04;
const TFLAG_HAS_INT: u8 = 0x08;
const TFLAG_HAS_FLOAT: u8 = 0x10;
const TFLAG_HAS_STR: u8 = 0x20;
const TFLAG_HAS_INT_VEC: u8 = 0x40;
const TFLAG_HAS_FLOAT_VEC: u8 = 0x80;

const KIND_FLAG: u8 = 0;
const KIND_INT: u8 = 1;
const KIND_FLOAT: u8 = 2;
const KIND_STR: u8 = 3;
const KIND_INT_VEC: u8 = 4;
const KIND_FLOAT_VEC: u8 = 5;

fn is_info_key(key: &str) -> bool {
    key.starts_with("INFO:")
}

#[derive(Default)]
struct ColumnarTagBuilder {
    keys: Vec<String>,
    key_map: HashMap<String, u64>,
    strs: Vec<String>,
    str_map: HashMap<String, u64>,
    shared_map: HashMap<Vec<u8>, u64>,
    shared_blocks: Vec<Vec<(String, ExtTagValue)>>,
    key_ids: WireWriter,
    kinds: Vec<u8>,
    ints: WireWriter,
    floats: WireWriter,
    str_idxs: WireWriter,
    int_vecs: WireWriter,
    float_vecs: WireWriter,
}

impl ColumnarTagBuilder {
    fn intern_key(&mut self, key: &str) -> Result<u64, CoreError> {
        if let Some(&id) = self.key_map.get(key) {
            return Ok(id);
        }
        let id = len_u64(self.keys.len())?;
        self.keys.push(key.to_owned());
        self.key_map.insert(key.to_owned(), id);
        Ok(id)
    }

    fn intern_str(&mut self, val: &str) -> Result<u64, CoreError> {
        if let Some(&id) = self.str_map.get(val) {
            return Ok(id);
        }
        let id = len_u64(self.strs.len())?;
        self.strs.push(val.to_owned());
        self.str_map.insert(val.to_owned(), id);
        Ok(id)
    }

    fn intern_shared(
        &mut self,
        encoded_key: &[u8],
        tags: impl FnOnce() -> Result<Vec<(String, ExtTagValue)>, CoreError>,
    ) -> Result<u64, CoreError> {
        if let Some(&id) = self.shared_map.get(encoded_key) {
            return Ok(id);
        }
        let decoded = tags()?;
        let id = len_u64(self.shared_blocks.len().saturating_add(1))?;
        self.shared_blocks.push(decoded);
        self.shared_map.insert(encoded_key.to_vec(), id);
        Ok(id)
    }

    fn push_tag(&mut self, key: &str, value: &ExtTagValue) -> Result<(), CoreError> {
        let kid = self.intern_key(key)?;
        self.key_ids.write_varint_u64(kid);
        match value {
            ExtTagValue::Flag => self.kinds.push(KIND_FLAG),
            ExtTagValue::Int(v) => {
                self.kinds.push(KIND_INT);
                self.ints.write_varint_u64(zigzag_encode(*v));
            }
            ExtTagValue::Float(v) => {
                self.kinds.push(KIND_FLOAT);
                self.floats.write_raw(&v.to_le_bytes());
            }
            ExtTagValue::Str(s) => {
                self.kinds.push(KIND_STR);
                let sid = self.intern_str(s)?;
                self.str_idxs.write_varint_u64(sid);
            }
            ExtTagValue::IntVec(vs) => {
                self.kinds.push(KIND_INT_VEC);
                put_len(&mut self.int_vecs, vs.len())?;
                for &v in vs {
                    self.int_vecs.write_varint_u64(zigzag_encode(v));
                }
            }
            ExtTagValue::FloatVec(vs) => {
                self.kinds.push(KIND_FLOAT_VEC);
                put_len(&mut self.float_vecs, vs.len())?;
                for &v in vs {
                    self.float_vecs.write_raw(&v.to_le_bytes());
                }
            }
        }
        Ok(())
    }
}

/// Finds the first contiguous run of `INFO:*` tags in `tags`: `(start, end)`.
fn first_info_run(tags: &[(String, ExtTagValue)]) -> Option<(usize, usize)> {
    let start = tags.iter().position(|(k, _)| is_info_key(k))?;
    let tail = tags.get(start..).unwrap_or_default();
    let len = tail.iter().take_while(|(k, _)| is_info_key(k)).count();
    Some((start, start.saturating_add(len)))
}

/// Checks if `shared` can be used directly as the record's canonical `INFO:*` run without splicing.
fn can_use_shared_directly(
    own: &[(String, ExtTagValue)],
    shared: SharedTags<'_>,
    all_info_cache: &mut HashMap<*const u8, bool>,
) -> Result<bool, CoreError> {
    if shared.at > own.len() {
        return Ok(false);
    }
    if own
        .get(..shared.at)
        .unwrap_or_default()
        .iter()
        .any(|(k, _)| is_info_key(k))
    {
        return Ok(false);
    }
    if own.get(shared.at).is_some_and(|(k, _)| is_info_key(k)) {
        return Ok(false);
    }
    let ptr = shared.encoded.as_ptr();
    if let Some(&is_all) = all_info_cache.get(&ptr) {
        return Ok(is_all);
    }
    let decoded = shared.decode()?;
    let is_all = !decoded.is_empty() && decoded.iter().all(|(k, _)| is_info_key(k));
    all_info_cache.insert(ptr, is_all);
    Ok(is_all)
}

enum RecordOwn<'a> {
    Borrowed(&'a [(String, ExtTagValue)]),
    Split(&'a [(String, ExtTagValue)], &'a [(String, ExtTagValue)]),
    Owned(Vec<(String, ExtTagValue)>),
}

impl RecordOwn<'_> {
    fn len(&self) -> usize {
        match self {
            Self::Borrowed(s) => s.len(),
            Self::Split(a, b) => a.len().saturating_add(b.len()),
            Self::Owned(v) => v.len(),
        }
    }

    fn push_into(&self, builder: &mut ColumnarTagBuilder) -> Result<(), CoreError> {
        match self {
            Self::Borrowed(s) => {
                for (k, v) in *s {
                    builder.push_tag(k, v)?;
                }
            }
            Self::Split(a, b) => {
                for (k, v) in a.iter().chain(b.iter()) {
                    builder.push_tag(k, v)?;
                }
            }
            Self::Owned(v) => {
                for (k, v) in v {
                    builder.push_tag(k, v)?;
                }
            }
        }
        Ok(())
    }
}

/// Encodes all records' `ext_tags` (for records that have at least one tag) into typed columnar
/// lanes with per-group key interning and `INFO:*` shared-block deduplication.
#[allow(clippy::too_many_lines)]
pub(crate) fn encode_columnar_ext_tags<'a>(
    w: &mut WireWriter,
    records: &[&'a CapsuleVariantRecord],
    shared_slots: &[Option<SharedTags<'a>>],
) -> Result<(), CoreError> {
    let mut builder = ColumnarTagBuilder::default();
    let mut shared_ids: Vec<u64> = Vec::new();
    let mut shared_ats: Vec<usize> = Vec::new();
    let mut own_records: Vec<RecordOwn<'a>> = Vec::new();
    let mut all_info_cache: HashMap<*const u8, bool> = HashMap::new();

    for (idx, rec) in records.iter().enumerate() {
        let shared = shared_slots
            .get(idx)
            .copied()
            .flatten()
            .filter(|s| s.count > 0);
        if shared.is_none() && rec.ext_tags.is_empty() {
            continue;
        }
        if let Some(sh) = shared {
            if can_use_shared_directly(&rec.ext_tags, sh, &mut all_info_cache)? {
                let sid = builder.intern_shared(sh.encoded, || sh.decode())?;
                shared_ids.push(sid);
                shared_ats.push(sh.at);
                own_records.push(RecordOwn::Borrowed(&rec.ext_tags));
                continue;
            }
            let mut combined = Vec::with_capacity(rec.ext_tags.len().saturating_add(sh.count));
            let (before, after) = rec
                .ext_tags
                .split_at_checked(sh.at)
                .unwrap_or((&rec.ext_tags, &[]));
            combined.extend_from_slice(before);
            combined.extend(sh.decode()?);
            combined.extend_from_slice(after);
            if let Some((s, e)) = first_info_run(&combined) {
                let info_slice = combined.get(s..e).unwrap_or_default();
                let mut scratch = WireWriter::with_capacity(info_slice.len().saturating_mul(16));
                SharedTags::encode_into(&mut scratch, info_slice)?;
                let sid = builder.intern_shared(scratch.as_slice(), || Ok(info_slice.to_vec()))?;
                shared_ids.push(sid);
                shared_ats.push(s);
                combined.drain(s..e);
                own_records.push(RecordOwn::Owned(combined));
            } else {
                shared_ids.push(0);
                own_records.push(RecordOwn::Owned(combined));
            }
        } else if let Some((s, e)) = first_info_run(&rec.ext_tags) {
            let info_slice = rec.ext_tags.get(s..e).unwrap_or_default();
            let mut scratch = WireWriter::with_capacity(info_slice.len().saturating_mul(16));
            SharedTags::encode_into(&mut scratch, info_slice)?;
            let sid = builder.intern_shared(scratch.as_slice(), || Ok(info_slice.to_vec()))?;
            shared_ids.push(sid);
            shared_ats.push(s);
            let before = rec.ext_tags.get(..s).unwrap_or_default();
            let after = rec.ext_tags.get(e..).unwrap_or_default();
            own_records.push(RecordOwn::Split(before, after));
        } else {
            shared_ids.push(0);
            own_records.push(RecordOwn::Borrowed(&rec.ext_tags));
        }
    }

    // Encode shared blocks first into the shared columnar descriptor & value lanes.
    let shared_blocks = std::mem::take(&mut builder.shared_blocks);
    let mut shared_lens = Vec::with_capacity(shared_blocks.len());
    for block in &shared_blocks {
        shared_lens.push(block.len());
        for (k, v) in block {
            builder.push_tag(k, v)?;
        }
    }
    let has_own = own_records.iter().any(|r| r.len() > 0);
    for own in &own_records {
        own.push_into(&mut builder)?;
    }

    let has_shared = !shared_lens.is_empty();
    let uniform_at_zero = shared_ats.iter().all(|&at| at == 0);
    let mut tflags = 0_u8;
    if has_shared {
        tflags |= TFLAG_HAS_SHARED;
    }
    if uniform_at_zero {
        tflags |= TFLAG_UNIFORM_AT_ZERO;
    }
    if has_own {
        tflags |= TFLAG_HAS_OWN;
    }
    if !builder.ints.is_empty() {
        tflags |= TFLAG_HAS_INT;
    }
    if !builder.floats.is_empty() {
        tflags |= TFLAG_HAS_FLOAT;
    }
    if !builder.str_idxs.is_empty() {
        tflags |= TFLAG_HAS_STR;
    }
    if !builder.int_vecs.is_empty() {
        tflags |= TFLAG_HAS_INT_VEC;
    }
    if !builder.float_vecs.is_empty() {
        tflags |= TFLAG_HAS_FLOAT_VEC;
    }

    let mut sub = WireWriter::new();
    sub.write_u8(tflags);
    put_len(&mut sub, builder.keys.len())?;
    for key in &builder.keys {
        put_str(&mut sub, key)?;
    }
    if tflags & TFLAG_HAS_STR != 0 {
        put_len(&mut sub, builder.strs.len())?;
        for s in &builder.strs {
            put_str(&mut sub, s)?;
        }
    }
    if has_shared {
        put_len(&mut sub, shared_lens.len())?;
        for len in shared_lens {
            put_len(&mut sub, len)?;
        }
        let mut sid_w = WireWriter::new();
        for sid in shared_ids {
            sid_w.write_varint_u64(sid);
        }
        put_bytes(&mut sub, sid_w.as_slice())?;
        if !uniform_at_zero {
            let mut at_w = WireWriter::new();
            for at in shared_ats {
                put_len(&mut at_w, at)?;
            }
            put_bytes(&mut sub, at_w.as_slice())?;
        }
    }
    if has_own {
        let mut own_w = WireWriter::new();
        for own in &own_records {
            put_len(&mut own_w, own.len())?;
        }
        put_bytes(&mut sub, own_w.as_slice())?;
    }
    put_bytes(&mut sub, builder.key_ids.as_slice())?;
    put_bytes(&mut sub, &builder.kinds)?;
    for (flag, bytes) in [
        (TFLAG_HAS_INT, builder.ints.as_slice()),
        (TFLAG_HAS_FLOAT, builder.floats.as_slice()),
        (TFLAG_HAS_STR, builder.str_idxs.as_slice()),
        (TFLAG_HAS_INT_VEC, builder.int_vecs.as_slice()),
        (TFLAG_HAS_FLOAT_VEC, builder.float_vecs.as_slice()),
    ] {
        if tflags & flag != 0 {
            put_bytes(&mut sub, bytes)?;
        }
    }
    put_bytes(w, sub.as_slice())
}

/// Streaming decoder for `LFLAG_COLUMNAR_EXT_TAGS` bit-9 lanes.
pub(crate) struct ColumnarExtTagsReader<'a> {
    keys: Vec<String>,
    strs: Vec<String>,
    shared_blocks: Vec<Vec<(String, ExtTagValue)>>,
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
    /// Opens a columnar `ext_tags` lane slice.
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
            let mut block = Vec::with_capacity(len);
            for _ in 0..len {
                block.push(reader.read_one_tag()?);
            }
            reader.shared_blocks.push(block);
        }
        Ok(reader)
    }

    fn read_one_tag(&mut self) -> Result<(String, ExtTagValue), CoreError> {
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

    /// Reads the next record's complete `ext_tags` in exact original order.
    pub(crate) fn next_record(&mut self) -> Result<Vec<(String, ExtTagValue)>, CoreError> {
        let shared_id = self.read_shared_id()?;
        let shared_at = if shared_id > 0 {
            self.shared_ats.as_mut().map_or(Ok(0), |c| get_len(c, 0))?
        } else {
            0
        };
        let own_len = self.own_counts.as_mut().map_or(Ok(0), |c| get_len(c, 0))?;
        if shared_id > 0 && shared_at > own_len {
            return Err(CoreError::Codec(format!(
                "ext_tag shared_at {shared_at} exceeds own tag count {own_len}"
            )));
        }
        let shared_len = if shared_id > 0 {
            self.shared_blocks
                .get(shared_id - 1)
                .ok_or_else(|| {
                    CoreError::Codec(format!("ext_tag shared_id {shared_id} out of range"))
                })?
                .len()
        } else {
            0
        };
        let mut out = Vec::with_capacity(own_len.saturating_add(shared_len));
        for _ in 0..shared_at {
            out.push(self.read_one_tag()?);
        }
        if shared_id > 0
            && let Some(block) = self.shared_blocks.get(shared_id - 1)
        {
            out.extend(block.iter().cloned());
        }
        for _ in shared_at..own_len {
            out.push(self.read_one_tag()?);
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
