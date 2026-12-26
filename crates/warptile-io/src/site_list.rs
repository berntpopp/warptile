//! Source lines of one bulk load, stored once for all of its samples.
//!
//! The capsules of the load refer to the lines by number ([`warptile_capsule::SiteCalls`]), which
//! is how the export of one sample can write every line of the source file.
//!
//! Layout, integers little-endian (`MAGIC_SITE_LIST_V1 = b"WSLT\x01\x00\x00\x00"`):
//! - `magic[8] | header_len(u32) | header_crc32(u32) | header | blocks`
//! - Header: `list_id(u64) | lines(u32) | callsets(varint)`, then per callset the varint difference
//!   to the previous identifier, ascending.
//! - Block: `lines(u32) | raw_len(u32) | packed_len(u32) | packed_crc32(u32) | packed`. The packed
//!   bytes are a Zstd frame of `numbers_len(u32) | numbers | text`.
//! - Numbers of a line: `flags(u8)`, then the contig (`u16`, if `0x40`), the varint difference to
//!   the previous `POS` in the block (`0` before the first line and after a contig change), the
//!   varint number of `ALT`s, `QUAL` (`f32`, if `0x08`), and varint `INFO/END` (if `0x20`).
//!   Flag `0x02` says that the usual hom-ref genotype of the line is `0|0` instead of `0/0`.
//! - Text of a line: `REF`, each `ALT`, `ID` (if `0x04`), and `FILTER` (if `0x10`), each ended by a
//!   line feed. An erased `ALT` is empty.
//! - An erased line has only the flag `0x01`. It keeps its number, so other lines keep theirs.

use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;

use warptile_capsule::{SiteCalls, WarpCapsuleData};
use warptile_core::wire::{WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallsetId, ContigId, CoordSystemDigest, CoreError,
    LocusAnchor, VariantClass, normalize_linear_allele,
};

use crate::stored_callset::ListedPositions;
use crate::vcf_export::CohortVariantSite;
use crate::vcf_ingest::compute_linear_allele_flags;

/// Magic of a stored site list.
pub const MAGIC_SITE_LIST_V1: [u8; 8] = *b"WSLT\x01\x00\x00\x00";

const BLOCK_LINES: u32 = 4_096;
const BLOCK_TEXT_BYTES: usize = 1 << 20;
const MAX_BLOCK_BYTES: u32 = 1 << 30;
const ZSTD_LEVEL: i32 = 9;

const FLAG_ERASED: u8 = 0x01;
const FLAG_PHASED_REF: u8 = 0x02;
const FLAG_ID: u8 = 0x04;
const FLAG_QUAL: u8 = 0x08;
const FLAG_FILTER: u8 = 0x10;
const FLAG_END: u8 = 0x20;
const FLAG_CONTIG: u8 = 0x40;

/// Fixed columns of one source line.
#[derive(Debug, Clone, PartialEq)]
pub struct ListedSite {
    /// Contig identifier.
    pub contig: ContigId,
    /// Zero-based `POS`.
    pub pos_0based: u32,
    /// `ID` column, `None` when missing.
    pub record_id: Option<String>,
    /// `REF` in upper case.
    pub ref_bases: String,
    /// Every `ALT`, with `<NON_REF>`/`<*>` last; `None` for an erased one. Empty for `ALT=.`.
    pub alts: Vec<Option<String>>,
    /// `QUAL` column.
    pub qual: Option<f32>,
    /// `FILTER` column, `;`-separated; `None` when missing.
    pub filter: Option<String>,
    /// `INFO/END`.
    pub end: Option<u32>,
    /// The usual hom-ref genotype of the line is `0|0` instead of `0/0`.
    pub phased_ref: bool,
}

/// Allele as compared when erasing: trimmed position, `REF`, and `ALT`.
type AlleleKey = (ContigId, u32, Vec<u8>, Vec<u8>);

fn allele_key(contig: ContigId, pos: u32, ref_bases: &[u8], alt: &[u8]) -> AlleleKey {
    if alt.starts_with(b"<") {
        return (contig, pos, ref_bases.to_vec(), alt.to_vec());
    }
    let (pos, ref_bases, alt) = normalize_linear_allele(pos, ref_bases, alt);
    (contig, pos, ref_bases, alt)
}

fn to_u32(len: usize) -> Result<u32, CoreError> {
    u32::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "site list length (u32)",
    })
}

fn to_usize(len: u32) -> Result<usize, CoreError> {
    usize::try_from(len).map_err(|_| CoreError::IntegerOverflow {
        context: "site list length (usize)",
    })
}

/// The allele `alt` of the line `site`.
fn linear_site(
    site: &ListedSite,
    alt: &str,
    coord_system: CoordSystemDigest,
) -> Result<CohortVariantSite, CoreError> {
    let (contig, pos_0based, ref_bases, alt_bases) = allele_key(
        site.contig,
        site.pos_0based,
        site.ref_bases.as_bytes(),
        &alt_bytes(alt),
    );
    let flags = compute_linear_allele_flags(pos_0based, &ref_bases, &alt_bases, alt);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: to_u32(ref_bases.len())?,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_bases.clone(),
        alt_bases: alt_bases.clone(),
    };
    Ok(CohortVariantSite {
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: AlleleUid::compute(coord_system, &anchor, &payload),
        variant_class: if flags.contains(AlleleFlags::IS_SV) {
            VariantClass::StructuralVariant
        } else if flags.contains(AlleleFlags::IS_SNV) {
            VariantClass::Snv
        } else {
            VariantClass::SmallIndel
        },
        record_id: site.record_id.clone(),
    })
}

/// Collects the lines of a file in order, holding them compressed.
#[derive(Debug)]
pub struct SiteListBuilder {
    list_id: u64,
    lines: u32,
    blocks: WireWriter,
    open: OpenBlock,
}

#[derive(Debug, Default)]
struct OpenBlock {
    lines: u32,
    numbers: WireWriter,
    text: Vec<u8>,
    at: Option<(ContigId, u32)>,
}

impl SiteListBuilder {
    /// Starts an empty list.
    #[must_use]
    pub fn new(list_id: u64) -> Self {
        Self {
            list_id,
            lines: 0,
            blocks: WireWriter::new(),
            open: OpenBlock::default(),
        }
    }

    /// Identifier of the list.
    #[must_use]
    pub const fn list_id(&self) -> u64 {
        self.list_id
    }

    /// Number of lines added so far.
    #[must_use]
    pub const fn lines(&self) -> u32 {
        self.lines
    }

    /// Adds a line, `None` for an erased one, and returns its number.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] beyond `u32::MAX` lines and compression errors.
    pub fn push(&mut self, site: Option<&ListedSite>) -> Result<u32, CoreError> {
        let line = self.lines;
        self.lines = line.checked_add(1).ok_or(CoreError::IntegerOverflow {
            context: "site list lines (u32)",
        })?;
        self.open.add(site)?;
        if self.open.lines >= BLOCK_LINES || self.open.text.len() >= BLOCK_TEXT_BYTES {
            self.close_block()?;
        }
        Ok(line)
    }

    fn close_block(&mut self) -> Result<(), CoreError> {
        let block = std::mem::take(&mut self.open);
        if block.lines == 0 {
            return Ok(());
        }
        let mut raw = WireWriter::with_capacity(block.numbers.len() + block.text.len() + 4);
        raw.write_bytes_u32(block.numbers.as_slice())?;
        raw.write_raw(&block.text);
        let mut packed = WireWriter::new();
        packed.write_raw(
            &zstd::bulk::compress(raw.as_slice(), ZSTD_LEVEL)
                .map_err(|e| CoreError::Codec(format!("compress site list: {e}")))?,
        );
        self.blocks.write_u32(block.lines);
        self.blocks.write_u32(to_u32(raw.len())?);
        self.blocks.write_u32(to_u32(packed.len())?);
        self.blocks.write_u32(packed.crc32());
        self.blocks.write_raw(packed.as_slice());
        Ok(())
    }

    /// Ends the list and returns its stored form. `callsets` are the callsets that refer to it.
    ///
    /// # Errors
    /// Returns compression and overflow errors.
    pub fn finish(mut self, callsets: &BTreeSet<CallsetId>) -> Result<Vec<u8>, CoreError> {
        self.close_block()?;
        let mut header = WireWriter::new();
        header.write_u64(self.list_id);
        header.write_u32(self.lines);
        header.write_varint_u64(u64::from(to_u32(callsets.len())?));
        let mut previous = 0;
        for callset in callsets {
            header.write_varint_u64(callset.0 - previous);
            previous = callset.0;
        }
        let mut out = WireWriter::with_capacity(16 + header.len() + self.blocks.len());
        out.write_raw(&MAGIC_SITE_LIST_V1);
        out.write_u32(to_u32(header.len())?);
        out.write_u32(header.crc32());
        out.write_raw(header.as_slice());
        out.write_raw(self.blocks.as_slice());
        Ok(out.into_bytes())
    }
}

impl OpenBlock {
    fn add(&mut self, site: Option<&ListedSite>) -> Result<(), CoreError> {
        self.lines += 1;
        let Some(site) = site else {
            self.numbers.write_u8(FLAG_ERASED);
            return Ok(());
        };
        let previous = self.at.filter(|(contig, _)| *contig == site.contig);
        let mut flags = 0;
        for (flag, set) in [
            (FLAG_PHASED_REF, site.phased_ref),
            (FLAG_ID, site.record_id.is_some()),
            (FLAG_QUAL, site.qual.is_some()),
            (FLAG_FILTER, site.filter.is_some()),
            (FLAG_END, site.end.is_some()),
            (FLAG_CONTIG, previous.is_none()),
        ] {
            if set {
                flags |= flag;
            }
        }
        self.numbers.write_u8(flags);
        if previous.is_none() {
            self.numbers.write_u16(site.contig.0);
        }
        let delta = site
            .pos_0based
            .checked_sub(previous.map_or(0, |(_, pos)| pos))
            .ok_or_else(|| CoreError::Codec("site list lines are not sorted".to_owned()))?;
        self.at = Some((site.contig, site.pos_0based));
        self.numbers.write_varint_u64(u64::from(delta));
        self.numbers
            .write_varint_u64(u64::from(to_u32(site.alts.len())?));
        if let Some(qual) = site.qual {
            self.numbers.write_f32(qual);
        }
        if let Some(end) = site.end {
            self.numbers.write_varint_u64(u64::from(end));
        }
        let alts = site.alts.iter().map(|a| a.as_deref().unwrap_or_default());
        let texts = std::iter::once(site.ref_bases.as_str())
            .chain(alts)
            .chain(site.record_id.as_deref())
            .chain(site.filter.as_deref());
        for text in texts {
            self.text.extend_from_slice(text.as_bytes());
            self.text.push(b'\n');
        }
        Ok(())
    }
}

/// A stored site list, decoded block by block.
#[derive(Debug, Clone)]
pub struct SiteList<'a> {
    bytes: &'a [u8],
    list_id: u64,
    lines: u32,
    callsets: BTreeSet<CallsetId>,
    blocks: Vec<BlockEntry>,
}

#[derive(Debug, Clone)]
struct BlockEntry {
    lines: u32,
    raw_len: u32,
    crc32: u32,
    packed: Range<usize>,
}

impl<'a> SiteList<'a> {
    /// Reads the header and locates the blocks.
    ///
    /// # Errors
    /// Returns magic, checksum, or truncation errors.
    pub fn open(bytes: &'a [u8]) -> Result<Self, CoreError> {
        let mut cur = WireCursor::new(bytes);
        cur.expect_magic(MAGIC_SITE_LIST_V1)?;
        let header_len = to_usize(cur.read_u32()?)?;
        let crc = cur.read_u32()?;
        let header = cur.read_slice(header_len)?;
        verify_crc32(header, crc)?;
        let mut head = WireCursor::new(header);
        let list_id = head.read_u64()?;
        let lines = head.read_u32()?;
        let mut callsets = BTreeSet::new();
        let mut callset = 0_u64;
        for _ in 0..head.read_varint_u64()? {
            callset = callset.saturating_add(head.read_varint_u64()?);
            callsets.insert(CallsetId(callset));
        }
        let mut blocks = Vec::new();
        let mut total = 0_u64;
        while !cur.is_eof() {
            let (lines, raw_len) = (cur.read_u32()?, cur.read_u32()?);
            let (packed_len, crc32) = (to_usize(cur.read_u32()?)?, cur.read_u32()?);
            let start = cur.position();
            cur.read_slice(packed_len)?;
            total += u64::from(lines);
            blocks.push(BlockEntry {
                lines,
                raw_len,
                crc32,
                packed: start..cur.position(),
            });
        }
        if total != u64::from(lines) || blocks.iter().any(|b| b.raw_len > MAX_BLOCK_BYTES) {
            return Err(CoreError::Codec(
                "site list blocks disagree with its header".to_owned(),
            ));
        }
        Ok(Self {
            bytes,
            list_id,
            lines,
            callsets,
            blocks,
        })
    }

    /// Identifier of the list.
    #[must_use]
    pub const fn list_id(&self) -> u64 {
        self.list_id
    }

    /// Number of lines, erased ones included.
    #[must_use]
    pub const fn lines(&self) -> u32 {
        self.lines
    }

    /// Callsets that refer to the list.
    #[must_use]
    pub const fn callsets(&self) -> &BTreeSet<CallsetId> {
        &self.callsets
    }

    /// Decodes the lines in order, one block at a time. Erased lines are `None`.
    pub fn blocks(&self) -> impl Iterator<Item = Result<Vec<Option<ListedSite>>, CoreError>> + '_ {
        self.blocks.iter().map(|block| self.decode_block(block))
    }

    fn decode_block(&self, block: &BlockEntry) -> Result<Vec<Option<ListedSite>>, CoreError> {
        let packed = self.bytes.get(block.packed.clone()).unwrap_or_default();
        verify_crc32(packed, block.crc32)?;
        let raw = zstd::bulk::decompress(packed, to_usize(block.raw_len)?)
            .map_err(|e| CoreError::Codec(format!("decompress site list: {e}")))?;
        if raw.len() != to_usize(block.raw_len)? {
            return Err(CoreError::Codec(
                "site list block has the wrong length".to_owned(),
            ));
        }
        let mut cur = WireCursor::new(&raw);
        let mut numbers = WireCursor::new(cur.read_bytes_u32()?);
        let text = std::str::from_utf8(cur.read_slice(cur.remaining())?)
            .map_err(|e| CoreError::Codec(format!("site list text: {e}")))?;
        let mut texts = text.split_terminator('\n');
        let mut at = None;
        let mut sites = Vec::new();
        for _ in 0..block.lines {
            let site = decode_line(&mut numbers, &mut texts, at)?;
            if let Some(site) = &site {
                at = Some((site.contig, site.pos_0based));
            }
            sites.push(site);
        }
        if !numbers.is_eof() || texts.next().is_some() {
            return Err(CoreError::Codec("site list has excess data".to_owned()));
        }
        Ok(sites)
    }

    /// Copy of `data`, a capsule of this list, whose hom-ref runs are replaced by one block per
    /// line, as [`warptile_capsule::CapsuleDiffer`] needs them.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the list does not belong to the capsule, and decoding errors.
    pub fn expand_runs(&self, data: &WarpCapsuleData) -> Result<WarpCapsuleData, CoreError> {
        self.check_owner(data)?;
        let mut out = data.clone();
        out.site_calls = None;
        out.ref_blocks = ListedPositions::of(self)?.expand(&data.ref_blocks);
        Ok(out)
    }

    /// Sites whose `ALT=*` the capsule `data` of this list calls, or of all `ALT=*` without `data`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the list does not belong to the capsule, and decoding errors.
    pub fn star_sites(
        &self,
        data: Option<&WarpCapsuleData>,
    ) -> Result<BTreeSet<(ContigId, u32)>, CoreError> {
        let mut called = BTreeMap::new();
        if let Some(data) = data {
            for call in self.check_owner(data)?.calls() {
                let call = call?;
                called.insert(call.line, call.gt);
            }
        }
        let mut out = BTreeSet::new();
        let mut line = 0_u32;
        for block in self.blocks() {
            for slot in block? {
                if let Some(site) = slot {
                    let gt = called.get(&line);
                    let calls = |n: u16| gt.is_some_and(|gt| gt.alleles.contains(&Some(n)));
                    let mut alts = (1_u16..).zip(&site.alts);
                    if alts.any(|(n, a)| a.as_deref() == Some("*") && (data.is_none() || calls(n)))
                    {
                        out.insert((site.contig, site.pos_0based));
                    }
                }
                line = line.saturating_add(1);
            }
        }
        Ok(out)
    }

    /// The alleles that the lines name with bases, as the ingest listed them. Symbolic alleles are
    /// left out, because their identity needs `INFO` fields that a list does not have.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn linear_sites(
        &self,
        coord_system: CoordSystemDigest,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        Ok(self
            .sites_by_line(coord_system)?
            .into_iter()
            .flatten()
            .collect())
    }

    /// Like [`Self::linear_sites`], for each line. An erased line has none.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn sites_by_line(
        &self,
        coord_system: CoordSystemDigest,
    ) -> Result<Vec<Vec<CohortVariantSite>>, CoreError> {
        let mut out = Vec::new();
        for block in self.blocks() {
            for line in block? {
                let mut sites = Vec::new();
                if let Some(site) = line {
                    for alt in site.alts.iter().flatten() {
                        if alt != "*" && alt.bytes().all(|b| b.is_ascii_alphabetic()) {
                            sites.push(linear_site(&site, alt, coord_system)?);
                        }
                    }
                }
                out.push(sites);
            }
        }
        Ok(out)
    }

    /// Checks that the capsule `data` refers to this list and returns its calls.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if it does not.
    pub fn check_owner<'d>(&self, data: &'d WarpCapsuleData) -> Result<&'d SiteCalls, CoreError> {
        data.site_calls
            .as_ref()
            .filter(|c| (c.list_id(), c.lines()) == (self.list_id, self.lines))
            .filter(|_| self.callsets.contains(&data.callset_id))
            .ok_or_else(|| {
                CoreError::Codec(format!(
                    "site list {} does not belong to callset {}",
                    self.list_id, data.callset_id.0
                ))
            })
    }

    /// Stored form without the alleles `gone`; `None` if the list has none of them.
    ///
    /// A line left without any `ALT` of its own is erased: a remaining `*` or `<NON_REF>` names no
    /// variant, and the line would show where the erased allele was.
    ///
    /// # Errors
    /// Returns decoding and compression errors.
    pub fn without_alleles(
        &self,
        gone: &[CohortVariantSite],
        gone_stars: &BTreeSet<(ContigId, u32)>,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let gone: BTreeSet<AlleleKey> = gone
            .iter()
            .map(|s| allele_key(s.contig, s.pos_0based, &s.ref_bases, &s.alt_bases))
            .collect();
        let mut out = SiteListBuilder::new(self.list_id);
        let mut changed = false;
        for block in self.blocks() {
            for mut slot in block? {
                if let Some(site) = &mut slot {
                    let mut hit = false;
                    for alt in &mut site.alts {
                        let bases = alt.as_deref().unwrap_or_default();
                        let is_gone = if bases == "*" {
                            gone_stars.contains(&(site.contig, site.pos_0based))
                        } else {
                            !bases.is_empty()
                                && gone.contains(&allele_key(
                                    site.contig,
                                    site.pos_0based,
                                    site.ref_bases.as_bytes(),
                                    &alt_bytes(bases),
                                ))
                        };
                        if is_gone {
                            *alt = None;
                            hit = true;
                        }
                    }
                    changed |= hit;
                    let left = |a: &&String| !matches!(a.as_str(), "<*>" | "<NON_REF>");
                    let mut left = site.alts.iter().flatten().filter(left);
                    if hit && left.clone().all(|a| a == "*") {
                        // `ID` and `END` described the erased allele.
                        (site.record_id, site.end) = (None, None);
                        if left.next().is_none() {
                            slot = None;
                        }
                    }
                }
                out.push(slot.as_ref())?;
            }
        }
        changed.then(|| out.finish(&self.callsets)).transpose()
    }
}

/// `ALT` in the case the site index uses.
fn alt_bytes(alt: &str) -> Vec<u8> {
    crate::vcf_ingest::normalize_alt_bytes(alt)
}

fn decode_line<'t>(
    numbers: &mut WireCursor<'_>,
    texts: &mut impl Iterator<Item = &'t str>,
    at: Option<(ContigId, u32)>,
) -> Result<Option<ListedSite>, CoreError> {
    let flags = numbers.read_u8()?;
    if flags == FLAG_ERASED {
        return Ok(None);
    }
    if flags & (0x80 | FLAG_ERASED) != 0 {
        return Err(CoreError::Codec(format!(
            "unknown site list flags {flags:#04x}"
        )));
    }
    let (contig, previous) = if flags & FLAG_CONTIG != 0 {
        (ContigId(numbers.read_u16()?), 0)
    } else {
        at.ok_or_else(|| CoreError::Codec("site list line without contig".to_owned()))?
    };
    let overflow = |_| CoreError::IntegerOverflow {
        context: "site list number (u32)",
    };
    let delta = u32::try_from(numbers.read_varint_u64()?).map_err(overflow)?;
    let alt_count = numbers.read_varint_u64()?;
    let qual = (flags & FLAG_QUAL != 0)
        .then(|| numbers.read_f32())
        .transpose()?;
    let end = if flags & FLAG_END != 0 {
        Some(u32::try_from(numbers.read_varint_u64()?).map_err(overflow)?)
    } else {
        None
    };
    let mut text = || {
        texts
            .next()
            .map(str::to_owned)
            .ok_or_else(|| CoreError::Codec("site list text is truncated".to_owned()))
    };
    let ref_bases = text()?;
    let mut alts = Vec::new();
    for _ in 0..alt_count {
        alts.push(Some(text()?).filter(|a| !a.is_empty()));
    }
    Ok(Some(ListedSite {
        contig,
        pos_0based: previous.saturating_add(delta),
        ref_bases,
        alts,
        record_id: (flags & FLAG_ID != 0).then(&mut text).transpose()?,
        qual,
        filter: (flags & FLAG_FILTER != 0).then(&mut text).transpose()?,
        end,
        phased_ref: flags & FLAG_PHASED_REF != 0,
    }))
}

#[cfg(test)]
#[path = "site_list_tests.rs"]
mod tests;
