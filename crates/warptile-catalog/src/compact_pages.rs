//! Compact catalog pages: callsets, karyotypes and `.blob` packs in columns of varints, compressed
//! with Zstd. See `docs/spec/catalog-pages-v2.md`.

use std::collections::BTreeMap;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    BlobPackId, ByteLen, ByteOffset, CAPSULES_PER_BLOB_PACK, CallsetDomain, CallsetId, CoreError,
    GlobalSubjectId, ModalitySlot, PackSlot, PartitionKind, SexKaryotype,
};

use crate::blob_pack::{BlobPackDescriptor, BlobSlotEntry, CapsuleLocation};
use crate::callset_page::{CALLSETS_PER_PAGE, CS_BUCKET_SHIFT, CallsetPage, Run, STRIPE_SHIFT};
use crate::callset_stored::{SubjectPage, SubjectRun};
use crate::frame::{decode_frame, encode_frame, len_u64, to_usize};
use crate::karyotype_block::KaryotypeBlock;
use crate::manifest::CallsetDescriptor;
use crate::model::CallsetStatus;

/// Magic of a compact catalog page.
pub const MAGIC_KV_PARTITION_V2: [u8; 8] = *b"WKVP\x02\x00\x00\x00";

const ZSTD_LEVEL: i32 = 6;
const KIND_CALLSETS: u8 = 1;
const KIND_KARYOTYPES: u8 = 2;
const KIND_PACKS: u8 = 3;
const KIND_SUBJECTS: u8 = 4;
pub(crate) const KIND_TILES: u8 = 5;
pub(crate) const KIND_ANNOTATIONS: u8 = 6;

const FLAG_SOMATIC: u8 = 1 << 3;
const FLAG_LOCATION: u8 = 1 << 4;
const DOMAIN_SHIFT: u8 = 5;
const DOMAIN_MASK: u8 = 0b11;
const MODALITY_BITS: u8 = FLAG_SOMATIC - 1;

pub(crate) fn seal(w: &WireWriter) -> Result<Vec<u8>, CoreError> {
    let packed = zstd::bulk::compress(w.as_slice(), ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("compress a catalog page: {e}")))?;
    encode_frame(MAGIC_KV_PARTITION_V2, &packed)
}

pub(crate) fn open(bytes: &[u8]) -> Result<Vec<u8>, CoreError> {
    let body = decode_frame(MAGIC_KV_PARTITION_V2, bytes)?;
    zstd::stream::decode_all(body)
        .map_err(|e| CoreError::Codec(format!("decompress a catalog page: {e}")))
}

pub(crate) fn expect_kind(r: &mut WireCursor<'_>, kind: u8) -> Result<(), CoreError> {
    let found = r.read_u8()?;
    if found == kind {
        return Ok(());
    }
    Err(damaged(&format!("kind {found} instead of {kind}")))
}

pub(crate) fn finish(r: &WireCursor<'_>) -> Result<(), CoreError> {
    if r.is_eof() {
        return Ok(());
    }
    Err(damaged("trailing bytes"))
}

pub(crate) fn damaged(what: &str) -> CoreError {
    CoreError::Codec(format!("catalog page: {what}"))
}

/// Writes how far `value` is from `expected`, in few bytes if it is near.
pub(crate) fn write_near(w: &mut WireWriter, value: u64, expected: u64) {
    let distance = value.wrapping_sub(expected).cast_signed();
    w.write_varint_u64(((distance << 1) ^ (distance >> 63)).cast_unsigned());
}

pub(crate) fn read_near(r: &mut WireCursor<'_>, expected: u64) -> Result<u64, CoreError> {
    let coded = r.read_varint_u64()?;
    let distance = (coded >> 1) ^ (coded & 1).wrapping_neg();
    Ok(expected.wrapping_add(distance))
}

/// Reads one value per run or entry.
fn column<T>(
    count: usize,
    mut read: impl FnMut() -> Result<T, CoreError>,
) -> Result<Vec<T>, CoreError> {
    // Not reserved from a count that a damaged file could state.
    let mut out = Vec::new();
    for _ in 0..count {
        out.push(read()?);
    }
    Ok(out)
}

const fn status_code(status: CallsetStatus) -> u8 {
    match status {
        CallsetStatus::Active => 0,
        CallsetStatus::Replaced { .. } => 1,
        CallsetStatus::Kept => 2,
        CallsetStatus::Deleted => 3,
        CallsetStatus::Shredded => 4,
    }
}

/// Number of the capsule if the packs were full.
fn linear(place: CapsuleLocation) -> Result<u64, CoreError> {
    let first = place.pack.0.checked_mul(u64::from(CAPSULES_PER_BLOB_PACK));
    first
        .and_then(|n| n.checked_add(u64::from(place.slot.0)))
        .ok_or(CoreError::IntegerOverflow {
            context: "capsule number",
        })
}

/// Encodes the runs of page `id`.
pub(crate) fn encode_callsets(id: u64, page: &CallsetPage) -> Result<Vec<u8>, CoreError> {
    let runs: Vec<(u16, &Run)> = page.runs().collect();
    let mut headers: BTreeMap<[u8; 32], u64> = BTreeMap::new();
    for (_, run) in &runs {
        if let Some(header) = run.first.header_template_sha256 {
            headers.entry(header).or_default();
        }
    }
    let mut w = WireWriter::new();
    w.write_u8(KIND_CALLSETS);
    w.write_varint_u64(id);
    w.write_varint_u64(len_u64(headers.len(), "headers of a page")?);
    for ((header, number), n) in headers.iter_mut().zip(1_u64..) {
        w.write_raw(header);
        *number = n;
    }
    w.write_varint_u64(len_u64(runs.len(), "runs of a page")?);
    let mut end = 0;
    for (place, run) in &runs {
        w.write_varint_u64(u64::from(*place).saturating_sub(end));
        end = u64::from(*place).saturating_add(u64::from(run.len));
    }
    for (_, run) in &runs {
        w.write_varint_u64(u64::from(run.len));
    }
    let mut expected = 0;
    for (_, run) in &runs {
        write_near(&mut w, run.first.subject.0, expected);
        expected = run.first.subject.0.wrapping_add(u64::from(run.len));
    }
    for (_, Run { first, .. }) in &runs {
        let mut flags = first.modality.as_u8() & MODALITY_BITS;
        if first.partition == PartitionKind::SomaticDisjoint {
            flags |= FLAG_SOMATIC;
        }
        if first.location.is_some() {
            flags |= FLAG_LOCATION;
        }
        flags |= (first.domain.as_u8() & DOMAIN_MASK) << DOMAIN_SHIFT;
        w.write_u8(flags);
    }
    for (_, run) in &runs {
        w.write_u8(status_code(run.first.status));
    }
    for (_, Run { first, .. }) in &runs {
        let header = first.header_template_sha256.and_then(|h| headers.get(&h));
        w.write_varint_u64(header.copied().unwrap_or(0));
    }
    for (_, run) in &runs {
        w.write_varint_u64(u64::from(run.first.ingest_rules));
    }
    let mut expected = 0;
    for (_, run) in &runs {
        if let Some(place) = run.first.location {
            let number = linear(place)?;
            write_near(&mut w, number, expected);
            expected = number.wrapping_add(u64::from(run.len));
        }
    }
    for (_, Run { first, .. }) in &runs {
        if let CallsetStatus::Replaced { by } = first.status {
            write_near(&mut w, by.0, first.callset_id.0);
        }
    }
    seal(&w)
}

impl CallsetPage {
    /// Decodes page `id`.
    pub(crate) fn decode(id: u64, bytes: &[u8]) -> Result<Self, CoreError> {
        let body = open(bytes)?;
        let r = &mut WireCursor::new(&body);
        expect_kind(r, KIND_CALLSETS)?;
        if r.read_varint_u64()? != id {
            return Err(damaged("it belongs to other callsets"));
        }
        let mut out = Self::default();
        let base = id
            .checked_mul(1 << CS_BUCKET_SHIFT)
            .ok_or_else(|| damaged("callset number"))?;
        let headers = to_usize(r.read_varint_u64()?, "headers of a page")?;
        let headers = column(headers, || r.read_array::<32>())?;
        let n = to_usize(r.read_varint_u64()?, "runs of a page")?;
        let gaps = column(n, || r.read_varint_u64())?;
        let lens = column(n, || r.read_varint_u64())?;
        let mut places = Vec::new();
        let mut end = 0_u64;
        for (gap, len) in gaps.iter().zip(&lens) {
            let place = end.saturating_add(*gap);
            end = place.saturating_add(*len);
            if *len == 0 || end > u64::from(CALLSETS_PER_PAGE) {
                return Err(damaged("callsets outside of it"));
            }
            places.push(u16::try_from(place).map_err(|_| damaged("callsets outside of it"))?);
        }
        let mut expected = 0;
        let mut subjects = Vec::new();
        for len in &lens {
            let subject = read_near(r, expected)?;
            expected = subject.wrapping_add(*len);
            subjects.push(subject);
        }
        let flags = column(n, || r.read_u8())?;
        let statuses = column(n, || r.read_u8())?;
        let header_of = column(n, || r.read_varint_u64())?;
        let rules = column(n, || r.read_varint_u64())?;
        let per_pack = u64::from(CAPSULES_PER_BLOB_PACK);
        let mut expected = 0;
        let mut locations = Vec::new();
        for (flags, len) in flags.iter().zip(&lens) {
            if flags & FLAG_LOCATION == 0 {
                locations.push(None);
                continue;
            }
            let number = read_near(r, expected)?;
            expected = number.wrapping_add(*len);
            locations.push(Some(CapsuleLocation {
                pack: BlobPackId(number / per_pack),
                slot: PackSlot(u8::try_from(number % per_pack).unwrap_or(0)),
            }));
        }
        let columns = places.iter().zip(&lens).zip(&subjects).zip(&flags);
        let columns = columns.zip(&statuses).zip(&header_of).zip(&rules);
        for (((((((place, len), subject), flags), status), header), rules), location) in
            columns.zip(&locations)
        {
            let id = base.saturating_add(u64::from(*place));
            let header = usize::try_from(*header).ok();
            let header = match header.map(|n| n.checked_sub(1)) {
                Some(None) => None,
                Some(Some(n)) => Some(*headers.get(n).ok_or_else(|| damaged("unknown header"))?),
                None => return Err(damaged("unknown header")),
            };
            let status = match status {
                0 => CallsetStatus::Active,
                1 => CallsetStatus::Replaced {
                    by: CallsetId(read_near(r, id)?),
                },
                2 => CallsetStatus::Kept,
                3 => CallsetStatus::Deleted,
                4 => CallsetStatus::Shredded,
                other => return Err(damaged(&format!("unknown status {other}"))),
            };
            let run = Run {
                len: u32::try_from(*len).map_err(|_| damaged("length of a run"))?,
                first: CallsetDescriptor {
                    callset_id: CallsetId(id),
                    subject: GlobalSubjectId(*subject),
                    modality: ModalitySlot::from_u8(flags & MODALITY_BITS)?,
                    partition: if flags & FLAG_SOMATIC == 0 {
                        PartitionKind::GermlineDiploid
                    } else {
                        PartitionKind::SomaticDisjoint
                    },
                    location: *location,
                    status,
                    header_template_sha256: header,
                    ingest_rules: u16::try_from(*rules).map_err(|_| damaged("ingest rules"))?,
                    domain: CallsetDomain::from_u8((flags >> DOMAIN_SHIFT) & DOMAIN_MASK)?,
                },
            };
            out.put(*place, run);
        }
        finish(r)?;
        Ok(out)
    }
}

/// Encodes where the callsets of the subjects of `stripe` are.
pub(crate) fn encode_subjects(stripe: u64, runs: &[SubjectRun]) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_u8(KIND_SUBJECTS);
    w.write_varint_u64(stripe);
    w.write_varint_u64(len_u64(runs.len(), "runs of a page")?);
    let mut before = stripe << STRIPE_SHIFT;
    for run in runs {
        // Runs ascend by subject.
        w.write_varint_u64(run.subject.saturating_sub(before));
        before = run.subject;
    }
    for run in runs {
        w.write_varint_u64(u64::from(run.len));
    }
    let mut expected = 0;
    for run in runs {
        write_near(&mut w, run.callset, expected);
        expected = run.callset.wrapping_add(u64::from(run.len));
    }
    seal(&w)
}

/// Decodes what [`encode_subjects`] wrote.
pub(crate) fn decode_subjects(stripe: u64, bytes: &[u8]) -> Result<SubjectPage, CoreError> {
    let body = open(bytes)?;
    let r = &mut WireCursor::new(&body);
    expect_kind(r, KIND_SUBJECTS)?;
    if r.read_varint_u64()? != stripe {
        return Err(damaged("it belongs to other subjects"));
    }
    let n = to_usize(r.read_varint_u64()?, "runs of a page")?;
    let gaps = column(n, || r.read_varint_u64())?;
    let lens = column(n, || r.read_varint_u64())?;
    let first = stripe
        .checked_mul(1 << STRIPE_SHIFT)
        .ok_or_else(|| damaged("subject"))?;
    let (mut subject, mut expected) = (first, 0);
    let mut runs = Vec::new();
    for (gap, len) in gaps.into_iter().zip(lens) {
        subject = subject.saturating_add(gap);
        let end = subject.saturating_add(len).saturating_sub(first);
        if len == 0 || end > 1 << STRIPE_SHIFT {
            return Err(damaged("subjects outside of it"));
        }
        let callset = read_near(r, expected)?;
        expected = callset.wrapping_add(len);
        runs.push(SubjectRun {
            subject,
            callset,
            len: u32::try_from(len).map_err(|_| damaged("length of a run"))?,
        });
    }
    finish(r)?;
    Ok(SubjectPage::new(runs))
}

/// By code.
const KARYOTYPES: [SexKaryotype; 6] = [
    SexKaryotype::Unknown,
    SexKaryotype::XX,
    SexKaryotype::XY,
    SexKaryotype::XO,
    SexKaryotype::XXY,
    SexKaryotype::XYY,
];

/// Encodes the known karyotypes of a stripe, one byte per subject before compression.
pub(crate) fn encode_karyotypes(known: &KaryotypeBlock) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_u8(KIND_KARYOTYPES);
    let known = known.as_slice();
    w.write_varint_u64(len_u64(known.len(), "karyotypes of a stripe")?);
    for karyotype in known {
        let code = (0_u8..).zip(KARYOTYPES).find(|(_, k)| k == karyotype);
        w.write_u8(code.map_or(0, |(code, _)| code));
    }
    seal(&w)
}

/// Reads what [`encode_karyotypes`] wrote.
pub(crate) fn decode_karyotypes(bytes: &[u8]) -> Result<KaryotypeBlock, CoreError> {
    let body = open(bytes)?;
    let r = &mut WireCursor::new(&body);
    expect_kind(r, KIND_KARYOTYPES)?;
    let len = to_usize(r.read_varint_u64()?, "karyotypes of a stripe")?;
    if len > usize::from(u16::MAX) + 1 {
        return Err(damaged("subject outside of the stripe"));
    }
    let codes = r.read_slice(len)?.iter();
    let known = codes.map(|code| KARYOTYPES.get(usize::from(*code)).copied());
    let known: Option<Vec<SexKaryotype>> = known.collect();
    finish(r)?;
    Ok(KaryotypeBlock::new(
        known.ok_or_else(|| damaged("unknown karyotype"))?,
    ))
}

/// Encodes the descriptors of sealed packs.
pub(crate) fn encode_packs(packs: &[&BlobPackDescriptor]) -> Result<Vec<u8>, CoreError> {
    let mut w = WireWriter::new();
    w.write_u8(KIND_PACKS);
    w.write_varint_u64(len_u64(packs.len(), "packs of a page")?);
    let mut expected = 0;
    for pack in packs {
        write_near(&mut w, pack.pack_id.0, expected);
        expected = pack.pack_id.0.wrapping_add(1);
    }
    for pack in packs {
        w.write_str_u32(&pack.object_key)?;
    }
    for p in packs {
        w.write_varint_u64(p.byte_len);
    }
    for pack in packs {
        w.write_varint_u64(len_u64(pack.slots.len(), "slots of a pack")?);
    }
    let slots = || packs.iter().flat_map(|pack| &pack.slots);
    let mut expected = 0;
    for slot in slots() {
        write_near(&mut w, slot.callset_id.0, expected);
        expected = slot.callset_id.0.wrapping_add(1);
    }
    for pack in packs {
        let mut expected = 0;
        for slot in &pack.slots {
            write_near(&mut w, slot.offset.0, expected);
            expected = slot.offset.0.wrapping_add(u64::from(slot.length.0));
        }
    }
    for slot in slots() {
        w.write_varint_u64(u64::from(slot.length.0));
    }
    for slot in slots() {
        w.write_u32(slot.crc32);
    }
    seal(&w)
}

/// Reads what [`encode_packs`] wrote.
pub(crate) fn decode_packs(bytes: &[u8]) -> Result<Vec<BlobPackDescriptor>, CoreError> {
    let body = open(bytes)?;
    let r = &mut WireCursor::new(&body);
    expect_kind(r, KIND_PACKS)?;
    let n = to_usize(r.read_varint_u64()?, "packs of a page")?;
    let mut expected = 0;
    let ids = column(n, || {
        let id = read_near(r, expected)?;
        expected = id.wrapping_add(1);
        Ok(id)
    })?;
    let keys = column(n, || r.read_str_u32())?;
    let byte_lens = column(n, || r.read_varint_u64())?;
    let counts = column(n, || to_usize(r.read_varint_u64()?, "slots of a pack"))?;
    let total = counts.iter().fold(0_usize, |sum, n| sum.saturating_add(*n));
    let mut expected = 0;
    let callsets = column(total, || {
        let id = read_near(r, expected)?;
        expected = id.wrapping_add(1);
        Ok(id)
    })?;
    // Distances, which the lengths turn into offsets.
    let gaps = column(total, || read_near(r, 0))?;
    let lengths = column(total, || {
        u32::try_from(r.read_varint_u64()?).map_err(|_| damaged("length of a capsule"))
    })?;
    let sums = column(total, || r.read_u32())?;
    finish(r)?;
    let mut slots = callsets.iter().zip(&gaps).zip(&lengths).zip(&sums);
    let mut out = Vec::new();
    let packs = ids.iter().zip(keys).zip(&byte_lens).zip(&counts);
    for (((id, object_key), byte_len), count) in packs {
        let mut end = 0_u64;
        let of_pack = slots.by_ref().take(*count);
        let of_pack = of_pack.map(|(((callset, gap), length), crc32)| {
            let offset = end.wrapping_add(*gap);
            end = offset.wrapping_add(u64::from(*length));
            BlobSlotEntry {
                callset_id: CallsetId(*callset),
                offset: ByteOffset(offset),
                length: ByteLen(*length),
                crc32: *crc32,
            }
        });
        out.push(BlobPackDescriptor {
            pack_id: BlobPackId(*id),
            object_key,
            byte_len: *byte_len,
            slots: of_pack.collect(),
        });
    }
    Ok(out)
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "compact_pages_tests.rs"]
mod tests;
