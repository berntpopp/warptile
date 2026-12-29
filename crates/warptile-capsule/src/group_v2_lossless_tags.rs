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

#[path = "group_v2_lossless_tags_read.rs"]
mod read;
pub(crate) use self::read::ColumnarExtTagsReader;

use std::collections::HashMap;

use warptile_core::wire::WireWriter;
use warptile_core::{CapsuleVariantRecord, CoreError, ExtTagValue};

use crate::decode_limit::{interned_str_bytes, tag_mem_bytes};
use crate::shared_tags::{SharedTags, put_tags};
use crate::wire_ext::{len_u64, put_bytes, put_ext_tags, put_len, put_str, zigzag_encode};

pub(super) const TFLAG_HAS_SHARED: u8 = 0x01;
pub(super) const TFLAG_UNIFORM_AT_ZERO: u8 = 0x02;
pub(super) const TFLAG_HAS_OWN: u8 = 0x04;
pub(super) const TFLAG_HAS_INT: u8 = 0x08;
pub(super) const TFLAG_HAS_FLOAT: u8 = 0x10;
pub(super) const TFLAG_HAS_STR: u8 = 0x20;
pub(super) const TFLAG_HAS_INT_VEC: u8 = 0x40;
pub(super) const TFLAG_HAS_FLOAT_VEC: u8 = 0x80;

pub(super) const KIND_FLAG: u8 = 0;
pub(super) const KIND_INT: u8 = 1;
pub(super) const KIND_FLOAT: u8 = 2;
pub(super) const KIND_STR: u8 = 3;
pub(super) const KIND_INT_VEC: u8 = 4;
pub(super) const KIND_FLOAT_VEC: u8 = 5;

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
/// lanes with per-group key interning and `INFO:*` shared-block deduplication, returning the exact
/// copied memory bytes that [`ColumnarExtTagsReader`] will charge to `DecodeBudget` (H-2).
#[allow(clippy::too_many_lines)]
pub(crate) fn encode_columnar_ext_tags<'a>(
    w: &mut WireWriter,
    records: &[&'a CapsuleVariantRecord],
    shared_slots: &[Option<SharedTags<'a>>],
) -> Result<u64, CoreError> {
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

    // Encode shared blocks first into the shared columnar descriptor & value lanes,
    // tracking exact DecodeBudget bytes charged on open() + every next_record() (H-2).
    let shared_blocks = std::mem::take(&mut builder.shared_blocks);
    let mut shared_lens = Vec::with_capacity(shared_blocks.len());
    let mut shared_block_bytes = Vec::with_capacity(shared_blocks.len());
    let mut charged_bytes = 0_u64;
    for block in &shared_blocks {
        shared_lens.push(block.len());
        let mut blk_b = 0_u64;
        for (k, v) in block {
            builder.push_tag(k, v)?;
            blk_b = blk_b.saturating_add(tag_mem_bytes(k, v));
        }
        charged_bytes = charged_bytes.saturating_add(blk_b);
        shared_block_bytes.push(blk_b);
    }
    for &sid in &shared_ids {
        if let Some(idx) = usize::try_from(sid).ok().and_then(|s| s.checked_sub(1))
            && let Some(&blk_b) = shared_block_bytes.get(idx)
        {
            charged_bytes = charged_bytes.saturating_add(blk_b);
        }
    }
    let has_own = own_records.iter().any(|r| r.len() > 0);
    for own in &own_records {
        match own {
            RecordOwn::Borrowed(slice) => {
                for (k, v) in *slice {
                    charged_bytes = charged_bytes.saturating_add(tag_mem_bytes(k, v));
                }
            }
            RecordOwn::Split(a, b) => {
                for (k, v) in a.iter().chain(b.iter()) {
                    charged_bytes = charged_bytes.saturating_add(tag_mem_bytes(k, v));
                }
            }
            RecordOwn::Owned(v) => {
                for (k, val) in v {
                    charged_bytes = charged_bytes.saturating_add(tag_mem_bytes(k, val));
                }
            }
        }
        own.push_into(&mut builder)?;
    }
    for key in &builder.keys {
        charged_bytes = charged_bytes.saturating_add(interned_str_bytes(key));
    }
    for s in &builder.strs {
        charged_bytes = charged_bytes.saturating_add(interned_str_bytes(s));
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
    put_bytes(w, sub.as_slice())?;
    Ok(charged_bytes)
}

/// Encodes the bit-9 `ext_tags` lane in legacy row-wise format (zero shared-table amplification;
/// used as automatic fallback when columnar deduplication would exceed default `COPY_RATIO`, H-2).
pub(crate) fn encode_rowwise_ext_tags(
    w: &mut WireWriter,
    records: &[&CapsuleVariantRecord],
    shared: &[Option<SharedTags<'_>>],
) -> Result<(), CoreError> {
    let mut sub = WireWriter::new();
    let mut shared_it = shared.iter();
    for rec in records {
        let st = shared_it.next().copied().flatten().filter(|s| s.count > 0);
        if let Some(st) = st {
            let own = &rec.ext_tags;
            let at = st.at.min(own.len());
            let (before, after) = own.split_at(at);
            put_len(&mut sub, own.len().saturating_add(st.count))?;
            put_tags(&mut sub, before)?;
            sub.write_raw(st.encoded);
            put_tags(&mut sub, after)?;
        } else if !rec.ext_tags.is_empty() {
            put_ext_tags(&mut sub, &rec.ext_tags)?;
        }
    }
    put_bytes(w, sub.as_slice())
}
