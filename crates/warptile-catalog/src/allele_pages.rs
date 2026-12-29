//! Window-sharded binary allele metadata pages (`WALP`) and stripe-sharded sample metadata pages
//! (`WCSP`) for unified in-catalog metadata (`warptile-catalog` without `warptile-cli`).
//!
//! Replacing monolithic `alleles.wmeta` reloads, each allele page covers at most `256` genomic
//! windows (`WindowPageId::of_annotation(window)`), and each sample page covers one subject stripe
//! (`65,536` humans). Both use Zstd-compressed CRC32-verified binary frames stored in the catalog
//! KV store and indexed via 2-level directory shards.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, ContigId, CoreError, GlobalSubjectId, LocalSubjectId, SexKaryotype, SubjectStripeId,
    VariantClass, WindowId,
};

use crate::compact_pages::{read_near, write_near};
use crate::frame::{decode_frame, encode_frame, len_u64, to_usize};

/// Binary frame magic for window-sharded catalog allele metadata pages.
pub const MAGIC_ALLELE_PAGE_V1: [u8; 8] = *b"WALP\x01\x00\x00\x00";
/// Binary frame magic for stripe-sharded catalog sample metadata pages.
pub const MAGIC_SAMPLE_PAGE_V1: [u8; 8] = *b"WCSP\x01\x00\x00\x00";

const ZSTD_LEVEL: i32 = 3;
/// Maximum uncompressed byte size of a single `WALP` or `WCSP` page (`64 MiB`).
pub const MAX_PAGE_BYTES: usize = 64 << 20;

/// Canonical variant allele descriptor persisted inside the unified catalog.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogAlleleRecord {
    /// Contig identifier.
    pub contig: ContigId,
    /// 0-based start coordinate.
    pub pos_0based: u32,
    /// `REF` allele bases.
    pub ref_bases: Vec<u8>,
    /// `ALT` allele bases.
    pub alt_bases: Vec<u8>,
    /// Content-addressed allele identifier.
    pub allele_uid: AlleleUid,
    /// Variant class (`Snv`, `Indel`, `Sv`, etc.).
    pub variant_class: VariantClass,
    /// Optional VCF `ID` (e.g. rsID).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub record_id: Option<String>,
}

impl CatalogAlleleRecord {
    /// Genomic window owning this allele's anchor position.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        WindowId::from_linear_pos(self.contig, self.pos_0based).0
    }

    /// Canonical sort key `(contig, pos_0based, allele_uid)`.
    #[must_use]
    pub const fn sort_key(&self) -> (ContigId, u32, AlleleUid) {
        (self.contig, self.pos_0based, self.allele_uid)
    }
}

/// Window-sharded page of [`CatalogAlleleRecord`]s covering one `256`-window page group.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AlleleMetadataPage {
    /// Records grouped by [`WindowId`] and kept sorted/deduplicated by `(pos_0based, allele_uid)`.
    pub by_window: BTreeMap<WindowId, Vec<CatalogAlleleRecord>>,
}

impl AlleleMetadataPage {
    /// Inserts `records`, deduplicating by [`AlleleUid`] within each window in `O(n log n)`.
    /// Returns the net number of newly added alleles.
    pub fn upsert_many(&mut self, records: impl IntoIterator<Item = CatalogAlleleRecord>) -> u64 {
        let mut grouped: BTreeMap<WindowId, Vec<CatalogAlleleRecord>> = BTreeMap::new();
        for rec in records {
            grouped.entry(rec.window()).or_default().push(rec);
        }
        let mut added = 0_u64;
        for (win, incoming) in grouped {
            let list = self.by_window.entry(win).or_default();
            let mut seen: BTreeSet<AlleleUid> = list.iter().map(|r| r.allele_uid).collect();
            for rec in incoming {
                if seen.insert(rec.allele_uid) {
                    list.push(rec);
                    added = added.saturating_add(1);
                }
            }
            list.sort_unstable_by_key(CatalogAlleleRecord::sort_key);
        }
        added
    }

    /// Removes alleles in `removed` (grouped by window), returning the number removed.
    pub fn remove_many(&mut self, removed: &BTreeMap<WindowId, BTreeSet<AlleleUid>>) -> u64 {
        let mut count = 0_u64;
        for (win, uids) in removed {
            if let Some(list) = self.by_window.get_mut(win) {
                let before = list.len();
                list.retain(|rec| !uids.contains(&rec.allele_uid));
                count = count.saturating_add(
                    u64::try_from(before.saturating_sub(list.len())).unwrap_or(u64::MAX),
                );
                if list.is_empty() {
                    self.by_window.remove(win);
                }
            }
        }
        count
    }

    /// Splits this page into one or more sub-pages whose uncompressed wire size each fits within
    /// `max_raw_bytes` in `O(n)` time (tracking conservative per-record wire size incrementally and
    /// verifying `encode_raw()` once per finished chunk).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if a single allele record alone exceeds `max_raw_bytes`.
    pub fn split_to_budget(&self, max_raw_bytes: usize) -> Result<Vec<Self>, CoreError> {
        let limit = max_raw_bytes.min(MAX_PAGE_BYTES);
        if self.is_empty() {
            return Ok(Vec::new());
        }
        if self.encode_raw()?.len() <= limit {
            return Ok(vec![self.clone()]);
        }
        let mut chunks = Vec::new();
        let mut current = Self::default();
        // Upper bound on outer header: window-count varint (<= 10 bytes).
        let mut running_bytes = 10_usize;
        for (&win, recs) in &self.by_window {
            if recs.is_empty() {
                continue;
            }
            let mut win_started = false;
            for rec in recs {
                // Conservative upper bound on one record's wire bytes:
                // pos zigzag varint (<=10) + ref len (4) + ref + alt len (4) + alt + uid (64)
                // + class (1) + record_id flag (1) + optional record_id len (4) + record_id.
                let rec_wire_bound = 10_usize
                    .saturating_add(4)
                    .saturating_add(rec.ref_bases.len())
                    .saturating_add(4)
                    .saturating_add(rec.alt_bases.len())
                    .saturating_add(AlleleUid::WIRE_LEN)
                    .saturating_add(2)
                    .saturating_add(
                        rec.record_id
                            .as_ref()
                            .map_or(0, |s| 4_usize.saturating_add(s.len())),
                    );
                // Window header bound: contig zigzag (<=10) + win_idx zigzag (<=10) + rec count (<=10).
                let header_extra: usize = if win_started { 0 } else { 30 };
                let needed = header_extra.saturating_add(rec_wire_bound);
                if !current.is_empty() && running_bytes.saturating_add(needed) > limit {
                    let exact = current.encode_raw()?.len();
                    if exact > limit {
                        return Err(CoreError::Codec(format!(
                            "allele sub-page ({exact} bytes) exceeded budget {limit}"
                        )));
                    }
                    chunks.push(std::mem::take(&mut current));
                    running_bytes = 10;
                    win_started = false;
                }
                let add = if win_started {
                    rec_wire_bound
                } else {
                    win_started = true;
                    30_usize.saturating_add(rec_wire_bound)
                };
                if current.is_empty() && 10_usize.saturating_add(add) > limit {
                    let mut single = Self::default();
                    single.by_window.entry(win).or_default().push(rec.clone());
                    let single_len = single.encode_raw()?.len();
                    if single_len > limit {
                        return Err(CoreError::Codec(format!(
                            "single allele record ({single_len} bytes) exceeds page budget {limit}"
                        )));
                    }
                    chunks.push(single);
                    running_bytes = 10;
                    win_started = false;
                    continue;
                }
                current.by_window.entry(win).or_default().push(rec.clone());
                running_bytes = running_bytes.saturating_add(add);
            }
        }
        if !current.is_empty() {
            let exact = current.encode_raw()?.len();
            if exact > limit {
                return Err(CoreError::Codec(format!(
                    "allele sub-page ({exact} bytes) exceeded budget {limit}"
                )));
            }
            chunks.push(current);
        }
        Ok(chunks)
    }

    /// Total number of allele records in this page.
    #[must_use]
    pub fn len(&self) -> usize {
        self.by_window.values().map(Vec::len).sum()
    }

    /// Returns `true` when this page contains no alleles.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.by_window.values().all(Vec::is_empty)
    }

    /// Encodes the page into a CRC32-verified Zstd-compressed `WALP` frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on failure.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let raw = self.encode_raw()?;
        compress_page(MAGIC_ALLELE_PAGE_V1, &raw)
    }

    fn encode_raw(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(self.len().saturating_mul(48).max(64));
        let non_empty: Vec<(&WindowId, &Vec<CatalogAlleleRecord>)> = self
            .by_window
            .iter()
            .filter(|(_, recs)| !recs.is_empty())
            .collect();
        w.write_varint_u64(len_u64(non_empty.len(), "allele page windows")?);
        let (mut prev_contig, mut prev_win) = (0_u64, 0_u64);
        for (win, recs) in non_empty {
            write_near(&mut w, u64::from(win.contig.0), prev_contig);
            prev_contig = u64::from(win.contig.0);
            write_near(&mut w, u64::from(win.window_idx), prev_win);
            prev_win = u64::from(win.window_idx);
            w.write_varint_u64(len_u64(recs.len(), "window alleles")?);
            let mut prev_pos = 0_u64;
            for rec in recs {
                write_near(&mut w, u64::from(rec.pos_0based), prev_pos);
                prev_pos = u64::from(rec.pos_0based);
                w.write_bytes_u32(&rec.ref_bases)?;
                w.write_bytes_u32(&rec.alt_bases)?;
                w.write_raw(&rec.allele_uid.to_bytes());
                w.write_u8(variant_class_code(rec.variant_class));
                match &rec.record_id {
                    Some(id) => {
                        w.write_u8(1);
                        w.write_str_u32(id)?;
                    }
                    None => w.write_u8(0),
                }
            }
        }
        Ok(w.into_bytes())
    }

    /// Decodes a `WALP` frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let raw = decompress_page(MAGIC_ALLELE_PAGE_V1, bytes)?;
        let mut r = WireCursor::new(&raw);
        let win_count = to_usize(r.read_varint_u64()?, "allele page windows")?;
        let mut by_window = BTreeMap::new();
        let (mut contig, mut win_idx) = (0_u64, 0_u64);
        for _ in 0..win_count {
            contig = read_near(&mut r, contig)?;
            win_idx = read_near(&mut r, win_idx)?;
            let window = WindowId {
                contig: ContigId(
                    u16::try_from(contig)
                        .map_err(|_| CoreError::Codec("allele page contig overflow".to_owned()))?,
                ),
                window_idx: u32::try_from(win_idx)
                    .map_err(|_| CoreError::Codec("allele page window overflow".to_owned()))?,
            };
            let rec_count = to_usize(r.read_varint_u64()?, "window alleles")?;
            let mut recs = Vec::with_capacity(rec_count.min(4096));
            let mut pos = 0_u64;
            for _ in 0..rec_count {
                pos = read_near(&mut r, pos)?;
                let pos_0based = u32::try_from(pos)
                    .map_err(|_| CoreError::Codec("allele page pos overflow".to_owned()))?;
                let ref_bases = r.read_bytes_u32()?.to_vec();
                let alt_bases = r.read_bytes_u32()?.to_vec();
                let uid_bytes = r.read_array::<{ AlleleUid::WIRE_LEN }>()?;
                let allele_uid = AlleleUid::from_bytes(uid_bytes)?;
                let variant_class = variant_class_from_code(r.read_u8()?)?;
                let record_id = match r.read_u8()? {
                    0 => None,
                    1 => Some(r.read_str_u32()?),
                    other => {
                        return Err(CoreError::Codec(format!(
                            "invalid allele record_id flag {other}"
                        )));
                    }
                };
                recs.push(CatalogAlleleRecord {
                    contig: window.contig,
                    pos_0based,
                    ref_bases,
                    alt_bases,
                    allele_uid,
                    variant_class,
                    record_id,
                });
            }
            by_window.insert(window, recs);
        }
        if !r.is_eof() {
            return Err(CoreError::Codec("trailing bytes in allele page".to_owned()));
        }
        Ok(Self { by_window })
    }
}

/// Sample metadata entry stored inside a stripe-sharded [`SampleMetadataPage`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CatalogSampleRecord {
    /// Subject global identifier.
    pub subject: GlobalSubjectId,
    /// Human-readable sample identifier (or anonymized cohort ID).
    pub sample_name: String,
    /// Subject sex karyotype.
    pub karyotype: SexKaryotype,
}

/// Stripe-sharded page of [`CatalogSampleRecord`]s (one page per `SubjectStripeId`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SampleMetadataPage {
    /// Entries keyed by `LocalSubjectId` within the stripe.
    pub entries: BTreeMap<LocalSubjectId, CatalogSampleRecord>,
}

impl SampleMetadataPage {
    /// Inserts or replaces a sample record. Returns `true` if this was a newly inserted subject.
    pub fn upsert(&mut self, record: CatalogSampleRecord) -> bool {
        let local = record.subject.local_id();
        self.entries.insert(local, record).is_none()
    }

    /// Removes a subject entry (e.g. GDPR erasure). Returns `true` if an entry was removed.
    pub fn remove(&mut self, local: LocalSubjectId) -> bool {
        self.entries.remove(&local).is_some()
    }

    /// Encodes this stripe's sample metadata into a Zstd-compressed CRC32 `WCSP` frame.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on failure.
    pub fn encode(&self, stripe: SubjectStripeId) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::with_capacity(self.entries.len().saturating_mul(24).max(64));
        w.write_u32(stripe.0);
        w.write_varint_u64(len_u64(self.entries.len(), "sample page entries")?);
        let mut prev_local = 0_u64;
        for (&local, rec) in &self.entries {
            write_near(&mut w, u64::from(local.0), prev_local);
            prev_local = u64::from(local.0);
            w.write_str_u32(&rec.sample_name)?;
            w.write_u8(karyotype_code(rec.karyotype));
        }
        compress_page(MAGIC_SAMPLE_PAGE_V1, w.as_slice())
    }

    /// Decodes a `WCSP` frame produced by [`Self::encode`].
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode(bytes: &[u8]) -> Result<(SubjectStripeId, Self), CoreError> {
        let raw = decompress_page(MAGIC_SAMPLE_PAGE_V1, bytes)?;
        let mut r = WireCursor::new(&raw);
        let stripe = SubjectStripeId(r.read_u32()?);
        let count = to_usize(r.read_varint_u64()?, "sample page entries")?;
        let mut entries = BTreeMap::new();
        let mut local_u64 = 0_u64;
        for _ in 0..count {
            local_u64 = read_near(&mut r, local_u64)?;
            let local = LocalSubjectId(
                u16::try_from(local_u64)
                    .map_err(|_| CoreError::Codec("sample page local id overflow".to_owned()))?,
            );
            let sample_name = r.read_str_u32()?;
            let karyotype = karyotype_from_code(r.read_u8()?)?;
            let subject = GlobalSubjectId::from_stripe_and_local(stripe, local);
            entries.insert(
                local,
                CatalogSampleRecord {
                    subject,
                    sample_name,
                    karyotype,
                },
            );
        }
        if !r.is_eof() {
            return Err(CoreError::Codec("trailing bytes in sample page".to_owned()));
        }
        Ok((stripe, Self { entries }))
    }
}

const fn variant_class_code(class: VariantClass) -> u8 {
    match class {
        VariantClass::Snv => 0,
        VariantClass::SmallIndel => 1,
        VariantClass::StructuralVariant => 2,
        VariantClass::TandemRepeatVntr => 3,
        VariantClass::GraphSnarlAllele => 4,
        VariantClass::CnvPloidy => 5,
    }
}

fn variant_class_from_code(code: u8) -> Result<VariantClass, CoreError> {
    match code {
        0 => Ok(VariantClass::Snv),
        1 => Ok(VariantClass::SmallIndel),
        2 => Ok(VariantClass::StructuralVariant),
        3 => Ok(VariantClass::TandemRepeatVntr),
        4 => Ok(VariantClass::GraphSnarlAllele),
        5 => Ok(VariantClass::CnvPloidy),
        other => Err(CoreError::Codec(format!("unknown variant class {other}"))),
    }
}

const fn karyotype_code(k: SexKaryotype) -> u8 {
    match k {
        SexKaryotype::Unknown => 0,
        SexKaryotype::XX => 1,
        SexKaryotype::XY => 2,
        SexKaryotype::XO => 3,
        SexKaryotype::XXY => 4,
        SexKaryotype::XYY => 5,
    }
}

fn karyotype_from_code(code: u8) -> Result<SexKaryotype, CoreError> {
    match code {
        0 => Ok(SexKaryotype::Unknown),
        1 => Ok(SexKaryotype::XX),
        2 => Ok(SexKaryotype::XY),
        3 => Ok(SexKaryotype::XO),
        4 => Ok(SexKaryotype::XXY),
        5 => Ok(SexKaryotype::XYY),
        other => Err(CoreError::Codec(format!("unknown karyotype code {other}"))),
    }
}

fn compress_page(magic: [u8; 8], raw: &[u8]) -> Result<Vec<u8>, CoreError> {
    if raw.len() > MAX_PAGE_BYTES {
        return Err(CoreError::Codec(format!(
            "metadata page of {} bytes exceeds encode limit {MAX_PAGE_BYTES}",
            raw.len()
        )));
    }
    let packed = zstd::bulk::compress(raw, ZSTD_LEVEL)
        .map_err(|e| CoreError::Codec(format!("compress catalog metadata page: {e}")))?;
    let mut body = WireWriter::with_capacity(packed.len().saturating_add(8));
    body.write_u64(len_u64(raw.len(), "metadata page length")?);
    body.write_raw(&packed);
    encode_frame(magic, body.as_slice())
}

fn decompress_page(magic: [u8; 8], bytes: &[u8]) -> Result<Vec<u8>, CoreError> {
    CoreError::reject_newer(magic, bytes)?;
    let body = decode_frame(magic, bytes)?;
    let mut r = WireCursor::new(body);
    let raw_len = to_usize(r.read_u64()?, "metadata page length")?;
    if raw_len > MAX_PAGE_BYTES {
        return Err(CoreError::Codec(format!(
            "metadata page of {raw_len} bytes exceeds limit {MAX_PAGE_BYTES}"
        )));
    }
    let packed = r.read_slice(r.remaining())?;
    zstd::bulk::decompress(packed, raw_len)
        .map_err(|e| CoreError::Codec(format!("decompress catalog metadata page: {e}")))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use warptile_core::{AllelePayload, CoordSystemDigest, LocusAnchor};

    use super::*;

    #[test]
    fn allele_and_sample_pages_roundtrip() {
        let coord = CoordSystemDigest::from_descriptor("GRCh38");
        let uid = AlleleUid::compute(
            coord,
            &LocusAnchor::Linear {
                contig: ContigId(1),
                pos_0based: 10_000,
                ref_len: 1,
            },
            &AllelePayload::LinearAlt {
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
            },
        );
        let mut page = AlleleMetadataPage::default();
        assert_eq!(
            page.upsert_many([CatalogAlleleRecord {
                contig: ContigId(1),
                pos_0based: 10_000,
                ref_bases: b"A".to_vec(),
                alt_bases: b"G".to_vec(),
                allele_uid: uid,
                variant_class: VariantClass::Snv,
                record_id: Some("rs123".to_owned()),
            }]),
            1
        );
        let raw = page.encode().unwrap();
        let decoded = AlleleMetadataPage::decode(&raw).unwrap();
        assert_eq!(decoded, page);

        let stripe = SubjectStripeId(3);
        let mut sp = SampleMetadataPage::default();
        assert!(sp.upsert(CatalogSampleRecord {
            subject: GlobalSubjectId::from_stripe_and_local(stripe, LocalSubjectId(42)),
            sample_name: "SAMPLE_0042".to_owned(),
            karyotype: SexKaryotype::XX,
        }));
        let raw_sp = sp.encode(stripe).unwrap();
        let (dec_stripe, dec_sp) = SampleMetadataPage::decode(&raw_sp).unwrap();
        assert_eq!(dec_stripe, stripe);
        assert_eq!(dec_sp, sp);
    }
}
