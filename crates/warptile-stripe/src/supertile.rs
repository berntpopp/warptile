//! `.wtl` v1 Super-Tile reader, `SoA` allele index, section-offset directory, and locus `AN`
//! query bridge.
//!
//! Layout: 64-byte header (CRC32 over bytes `0..28`) | 32-byte `WTOC` section-offset table of
//! contents | boundary surrogate directory | `SoA` allele directory (with hoisted uniform
//! `coord_system`) | fixed-stride `(stripe, modality)` section-offset directory + section
//! payloads | optional disjoint somatic partition | body CRC32 (over bytes `64..len-4`).

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};
use warptile_core::wire::{MAGIC_WTL_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallabilityBand, ContigId, CoordSystemDigest, CoreError,
    ModalitySlot, SubjectStripeId, SuperTileId,
};

use crate::bitset::StripeBitset;
use crate::boundary::BoundaryIndex;
use crate::cascade::{
    CascadeConfig, CascadeCounts, CascadeResult, ModalityCallabilityInputs, validate_precedence,
};
use crate::cascade_full::evaluate_borrowed_full;
use crate::cascade_kernel::{BorrowedModalityInputs, evaluate_borrowed_counts};
use crate::inferred_stars::settle_and_borrow;
use crate::planes::PlaneKind;
use crate::section::{ModalitySection, SparseSectionScratch};
use crate::section_phase::SectionPhase;
use crate::somatic::SomaticPlane;
pub use crate::supertile_builder::SuperTileBuilder;
use crate::wirefmt::to_usize;

/// Fixed header length in bytes.
pub const WTL_HEADER_LEN: usize = 64;
/// Header flag: somatic partition present.
pub const FLAG_SOMATIC: u16 = 1 << 0;
/// Header flag: `chrM` heteroplasmy planes present.
pub const FLAG_HETEROPLASMY: u16 = 1 << 1;
/// Header flag: every germline section begins with a 32-byte `WSEC` sub-TOC.
pub const FLAG_SECTION_SUBTOC: u16 = 1 << 2;
/// Header flag: a `WPHS` phase block follows the payload of some germline sections.
pub const FLAG_PHASE: u16 = 1 << 3;
/// Header flag: the ploidy list of some germline sections also has the called ploidy of inferred
/// `*`.
pub const FLAG_STAR_PLOIDY: u16 = 1 << 4;
/// Header flag: the ploidy list of some germline sections also has subjects whose call on the record
/// of an allele is less complete than their call at its position.
pub const FLAG_OWN_CALLS: u16 = 1 << 5;
/// Header flag: some blocks of common sites store haplotypes, which the phase block leaves out.
pub const FLAG_HAPLOTYPES: u16 = 1 << 6;
/// Header flag: phased sites are stored in `WSYL` 64-site biological haplotype syllable blocks
/// (bit 7 is reserved for hoisted catalog metadata).
pub const FLAG_WSYL: u16 = 1 << 8;

pub(crate) const TOC_TAG: [u8; 4] = *b"WTOC";
pub(crate) const TOC_WIRE_LEN: usize = 32;
pub(crate) const SECTION_DIR_ENTRY_LEN: usize = 16;
pub(crate) const TOC_UNIFORM_COORD: u16 = 1 << 0;
pub(crate) const TOC_POS_SORTED: u16 = 1 << 1;
pub(crate) const TOC_VRS_SORTED: u16 = 1 << 2;
/// The allele directory has the packed form.
pub(crate) const TOC_PACKED_ALLELES: u16 = 1 << 3;
/// Flags of a tile with a packed allele directory.
pub(crate) const TOC_PACKED_FLAGS: u16 = TOC_PACKED_ALLELES | TOC_UNIFORM_COORD | TOC_POS_SORTED;

/// Parsed 64-byte Super-Tile header.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SuperTileHeader {
    /// Contig.
    pub contig: ContigId,
    /// Flags (`FLAG_SOMATIC`, `FLAG_HETEROPLASMY`).
    pub flags: u16,
    /// Window index.
    pub window_idx: u32,
    /// Stripe group (`stripe / 256`).
    pub stripe_group: u32,
    /// Distinct active stripes.
    pub stripe_count: u16,
    /// Boundary surrogate count.
    pub boundary_surrogate_count: u16,
    /// Unique alleles indexed in this window.
    pub allele_count: u32,
}

impl SuperTileHeader {
    /// Encodes exactly 64 bytes.
    #[must_use]
    pub fn encode(&self) -> Vec<u8> {
        let mut w = WireWriter::with_capacity(WTL_HEADER_LEN);
        w.write_raw(&MAGIC_WTL_V1);
        w.write_u16(self.contig.0);
        w.write_u16(self.flags);
        w.write_u32(self.window_idx);
        w.write_u32(self.stripe_group);
        w.write_u16(self.stripe_count);
        w.write_u16(self.boundary_surrogate_count);
        w.write_u32(self.allele_count);
        let crc = w.crc32();
        w.write_u32(crc);
        w.write_raw(&[0_u8; 32]);
        w.into_bytes()
    }

    /// Decodes and CRC-verifies a header from the first 64 bytes of `bytes`.
    ///
    /// # Errors
    /// Returns wire, magic, checksum, or flag errors.
    pub fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let head = bytes.get(..WTL_HEADER_LEN).ok_or(CoreError::WireEof {
            needed: WTL_HEADER_LEN,
            remaining: bytes.len(),
        })?;
        let mut cur = WireCursor::new(head);
        cur.expect_magic(MAGIC_WTL_V1)?;
        let header = Self {
            contig: ContigId(cur.read_u16()?),
            flags: cur.read_u16()?,
            window_idx: cur.read_u32()?,
            stripe_group: cur.read_u32()?,
            stripe_count: cur.read_u16()?,
            boundary_surrogate_count: cur.read_u16()?,
            allele_count: cur.read_u32()?,
        };
        let crc = cur.read_u32()?;
        verify_crc32(head.get(..28).unwrap_or_default(), crc)?;
        if cur.read_array::<32>()? != [0_u8; 32] {
            return Err(CoreError::Codec(
                "non-zero reserved header bytes".to_owned(),
            ));
        }
        if header.flags
            & !(FLAG_SOMATIC
                | FLAG_HETEROPLASMY
                | FLAG_SECTION_SUBTOC
                | FLAG_PHASE
                | FLAG_STAR_PLOIDY
                | FLAG_OWN_CALLS
                | FLAG_HAPLOTYPES
                | FLAG_WSYL)
            != 0
        {
            return Err(CoreError::Codec(format!(
                "unknown header flags {:#06x}",
                header.flags
            )));
        }
        Ok(header)
    }
}

/// Byte-offset directory entry for one sparse `(stripe, modality)` germline section inside `.wtl`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SectionDirEntry {
    /// Subject stripe.
    pub stripe: SubjectStripeId,
    /// Modality slot.
    pub modality: ModalitySlot,
    /// Byte offset from the start of the `.wtl` file (`bytes[0]`).
    pub file_offset: u32,
    /// Byte length of the serialized [`ModalitySection`].
    pub byte_len: u32,
}

/// Allele directory entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TileAllele {
    /// Allele identifier.
    pub uid: AlleleUid,
    /// Zero-based anchor position inside the window.
    pub pos_0based: u32,
}

/// Structure-of-Arrays (`SoA`) locus index over a Super-Tile's alleles for cache-line binary
/// search.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct AlleleSoaIndex {
    /// Hoisted coordinate-system digest when uniform across all alleles in the window.
    pub shared_coord: Option<CoordSystemDigest>,
    /// Sorted `pos_0based` keys (`4 B` per allele).
    pub pos_key: Vec<u32>,
    /// `24-byte` VRS digests aligned with `pos_key`.
    pub vrs_digest: Vec<[u8; 24]>,
    /// Directory index (`0..allele_count`) aligned with `pos_key` and `vrs_digest`.
    pub allele_idx: Vec<u32>,
}

impl AlleleSoaIndex {
    pub(crate) fn build(alleles: &[TileAllele]) -> Self {
        if alleles.is_empty() {
            return Self::default();
        }
        let first_coord = alleles.first().map(|a| a.uid.coord_system);
        let shared_coord = first_coord.filter(|c| alleles.iter().all(|a| a.uid.coord_system == *c));
        let mut order: Vec<u32> = (0..alleles.len())
            .filter_map(|i| u32::try_from(i).ok())
            .collect();
        order.sort_by(|&a, &b| {
            let lhs = alleles.get(usize::try_from(a).unwrap_or(0));
            let rhs = alleles.get(usize::try_from(b).unwrap_or(0));
            match (lhs, rhs) {
                (Some(l), Some(r)) => {
                    (l.pos_0based, l.uid.vrs_digest, a).cmp(&(r.pos_0based, r.uid.vrs_digest, b))
                }
                _ => a.cmp(&b),
            }
        });
        let mut pos_key = Vec::with_capacity(order.len());
        let mut vrs_digest = Vec::with_capacity(order.len());
        for &idx in &order {
            if let Some(entry) = alleles.get(usize::try_from(idx).unwrap_or(0)) {
                pos_key.push(entry.pos_0based);
                vrs_digest.push(entry.uid.vrs_digest);
            }
        }
        Self {
            shared_coord,
            pos_key,
            vrs_digest,
            allele_idx: order,
        }
    }
}

/// Count of Common vs Rare site planes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct PlaneCensus {
    /// Germline sections.
    pub sections: u64,
    /// Sites with `k_stripe >= 512`.
    pub common_sites: u64,
    /// Sites with `k_stripe < 512`.
    pub rare_sites: u64,
}

/// Locus query parameters for [`SuperTile::query_locus_an`] and
/// [`crate::supertile_view::SuperTileView::query_locus_an`].
#[derive(Debug, Clone, Copy)]
pub struct LocusQuery<'a> {
    /// Stripe to aggregate.
    pub stripe: SubjectStripeId,
    /// Allele to aggregate.
    pub allele_uid: AlleleUid,
    /// Minimum reference band counted as `SampleRefPass`.
    pub min_band: CallabilityBand,
    /// Optional MVCC liveness mask (deleted / replaced subjects cleared).
    pub active_mask: Option<&'a StripeBitset>,
}

/// One decoded or built `.wtl` Super-Tile.
#[derive(Debug, Clone)]
pub struct SuperTile {
    pub(crate) id: SuperTileId,
    pub(crate) boundary: BoundaryIndex,
    pub(crate) alleles: Vec<TileAllele>,
    pub(crate) uid_to_idx: AlleleUidHashMap<u32>,
    pub(crate) soa: AlleleSoaIndex,
    pub(crate) sections: BTreeMap<(SubjectStripeId, ModalitySlot), ModalitySection>,
    pub(crate) somatic: Vec<SomaticPlane>,
}

impl PartialEq for SuperTile {
    fn eq(&self, other: &Self) -> bool {
        self.id == other.id
            && self.boundary == other.boundary
            && self.alleles == other.alleles
            && self.sections == other.sections
            && self.somatic == other.somatic
    }
}

impl Eq for SuperTile {}

impl SuperTile {
    /// Super-Tile identifier.
    #[must_use]
    pub const fn id(&self) -> SuperTileId {
        self.id
    }

    /// Boundary-crossing surrogate directory.
    #[must_use]
    pub const fn boundary(&self) -> &BoundaryIndex {
        &self.boundary
    }

    /// Allele directory.
    #[must_use]
    pub fn alleles(&self) -> &[TileAllele] {
        &self.alleles
    }

    /// Structure-of-Arrays (`SoA`) locus index (`pos_key`, `vrs_digest`, hoisted `shared_coord`).
    #[must_use]
    pub const fn allele_soa(&self) -> &AlleleSoaIndex {
        &self.soa
    }

    /// $O(1)$ directory index lookup of `uid`.
    #[must_use]
    pub fn allele_index(&self, uid: &AlleleUid) -> Option<u32> {
        self.uid_to_idx.get(uid).copied()
    }

    /// $O(\log A)$ `SoA` binary-search lookup of all `(allele_idx, TileAllele)` entries anchored
    /// at `pos_0based`.
    #[must_use]
    pub fn alleles_at_pos(&self, pos_0based: u32) -> Vec<(u32, TileAllele)> {
        let lo = self.soa.pos_key.partition_point(|&p| p < pos_0based);
        let hi = self.soa.pos_key.partition_point(|&p| p <= pos_0based);
        self.soa
            .allele_idx
            .get(lo..hi)
            .unwrap_or_default()
            .iter()
            .filter_map(|&idx| {
                let entry = *self.alleles.get(usize::try_from(idx).ok()?)?;
                Some((idx, entry))
            })
            .collect()
    }

    /// $O(\log A)$ `SoA` lookup by `(pos_0based, vrs_digest)`.
    #[must_use]
    pub fn lookup_by_pos_and_digest(&self, pos_0based: u32, vrs_digest: &[u8; 24]) -> Option<u32> {
        let lo = self.soa.pos_key.partition_point(|&p| p < pos_0based);
        let hi = self.soa.pos_key.partition_point(|&p| p <= pos_0based);
        let digests = self.soa.vrs_digest.get(lo..hi)?;
        let idxs = self.soa.allele_idx.get(lo..hi)?;
        let rel = digests.binary_search(vrs_digest).ok()?;
        idxs.get(rel).copied()
    }

    /// Germline section for `(stripe, modality)`.
    #[must_use]
    pub fn section(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Option<&ModalitySection> {
        self.sections.get(&(stripe, modality))
    }

    /// All germline sections in deterministic order.
    pub fn sections(&self) -> impl Iterator<Item = &ModalitySection> {
        self.sections.values()
    }

    /// [`Self::sections`] without the rest.
    pub fn into_sections(self) -> impl Iterator<Item = ModalitySection> {
        self.sections.into_values()
    }

    /// Germline sections of `stripe`.
    pub fn sections_for(&self, stripe: SubjectStripeId) -> impl Iterator<Item = &ModalitySection> {
        self.sections
            .range((stripe, ModalitySlot::HiFiWgs)..=(stripe, ModalitySlot::GraphGiraffe))
            .map(|(_, s)| s)
    }

    /// Somatic planes (physically disjoint from germline sections).
    #[must_use]
    pub fn somatic(&self) -> &[SomaticPlane] {
        &self.somatic
    }

    /// Somatic planes of `(stripe, uid)`.
    #[must_use]
    pub fn somatic_for(&self, stripe: SubjectStripeId, uid: &AlleleUid) -> Vec<&SomaticPlane> {
        let Some(idx) = self.allele_index(uid) else {
            return Vec::new();
        };
        self.somatic
            .iter()
            .filter(|p| p.stripe() == stripe && p.allele_idx() == idx)
            .collect()
    }

    /// Common / Rare census over every site plane.
    #[must_use]
    pub fn census(&self) -> PlaneCensus {
        let mut census = PlaneCensus::default();
        for section in self.sections.values() {
            census.sections += 1;
            for site in &section.sites {
                match site.kind() {
                    PlaneKind::Common => census.common_sites += 1,
                    PlaneKind::Rare => census.rare_sites += 1,
                }
            }
        }
        census
    }

    /// Computes the header for this tile.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if counts exceed their header widths.
    pub fn header(&self) -> Result<SuperTileHeader, CoreError> {
        let stripes: BTreeSet<SubjectStripeId> = self
            .sections
            .keys()
            .map(|(s, _)| *s)
            .chain(self.somatic.iter().map(SomaticPlane::stripe))
            .collect();
        let mut flags = FLAG_SECTION_SUBTOC;
        if !self.somatic.is_empty() {
            flags |= FLAG_SOMATIC;
        }
        if self.sections.values().any(|s| !s.heteroplasmy.is_empty()) {
            flags |= FLAG_HETEROPLASMY;
        }
        if self
            .sections
            .values()
            .any(|s| s.phase != SectionPhase::Unknown)
        {
            flags |= FLAG_PHASE;
        }
        if self.sections.values().any(|s| !s.star_ploidy.is_empty()) {
            flags |= FLAG_STAR_PLOIDY;
        }
        if self.sections.values().any(|s| !s.own_calls.is_empty()) {
            flags |= FLAG_OWN_CALLS;
        }
        let none = warptile_codec::RoaringBitmap::new();
        let mut sections = self.sections.values();
        if sections.any(|s| !s.haplotypes(&none).is_empty()) {
            flags |= FLAG_HAPLOTYPES | FLAG_WSYL;
        }
        let overflow = |context| CoreError::IntegerOverflow { context };
        Ok(SuperTileHeader {
            contig: self.id.window.contig,
            flags,
            window_idx: self.id.window.window_idx,
            stripe_group: self.id.stripe_group,
            stripe_count: u16::try_from(stripes.len()).map_err(|_| overflow("stripe count"))?,
            boundary_surrogate_count: u16::try_from(self.boundary.len())
                .map_err(|_| overflow("boundary surrogate count"))?,
            allele_count: u32::try_from(self.alleles.len())
                .map_err(|_| overflow("allele count"))?,
        })
    }

    fn prepare_query_sections<'a>(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
        scratch: &'a mut [SparseSectionScratch; 8],
    ) -> Result<
        (
            u32,
            Box<StripeBitset>,
            [BorrowedModalityInputs<'a>; 8],
            usize,
        ),
        CoreError,
    > {
        if query.stripe.stripe_group() != self.id.stripe_group {
            return Err(CoreError::Codec(format!(
                "stripe {} outside Super-Tile group",
                query.stripe.0
            )));
        }
        validate_precedence(config)?;
        let idx = self
            .allele_index(&query.allele_uid)
            .ok_or_else(|| CoreError::NotFound("allele not indexed in Super-Tile".to_owned()))?;
        let pos = self
            .alleles
            .get(to_usize(idx, "allele index")?)
            .map(|a| a.pos_0based)
            .ok_or_else(|| CoreError::NotFound("allele directory entry".to_owned()))?;
        let mut cohort = Box::new(config.cohort_mask.clone());
        if let Some(active) = query.active_mask {
            cohort.and_inplace(active);
        }
        let mut count = 0_usize;
        for section in self.sections_for(query.stripe) {
            if let Some(slot) = scratch.get_mut(count) {
                section.populate_sparse_at(idx, pos, query.min_band, slot)?;
                count += 1;
            }
        }
        let (borrowed, b_len) = settle_and_borrow(scratch.get_mut(..count).unwrap_or_default());
        Ok((pos, cohort, borrowed, b_len))
    }

    /// Evaluates zero-allocation register-fused [`CascadeCounts`] at `query`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown alleles or [`CoreError::Codec`] on bad stripes.
    pub fn query_locus_counts(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeCounts, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) =
            self.prepare_query_sections(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_counts(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
        ))
    }

    /// Bridges stored planes and `config` into an exact per-stripe [`CascadeResult`] (skipping the
    /// $O(M^2)$ concordance matrix; see [`Self::query_locus_an_with_concordance`]).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown alleles or [`CoreError::Codec`] on bad stripes.
    pub fn query_locus_an(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) =
            self.prepare_query_sections(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_full(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
            false,
        ))
    }

    /// Same as [`Self::query_locus_an`], also computing the pairwise concordance matrix.
    ///
    /// # Errors
    /// Same as [`Self::query_locus_an`].
    pub fn query_locus_an_with_concordance(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) =
            self.prepare_query_sections(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_full(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
            true,
        ))
    }

    /// Materializes [`ModalityCallabilityInputs`] for `query` across all present modalities of
    /// `query.stripe`.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown alleles or [`CoreError::Codec`] on bad stripes.
    pub fn modality_inputs_for(
        &self,
        query: &LocusQuery<'_>,
    ) -> Result<(u32, Vec<ModalityCallabilityInputs>), CoreError> {
        if query.stripe.stripe_group() != self.id.stripe_group {
            return Err(CoreError::Codec(format!(
                "stripe {} outside Super-Tile group",
                query.stripe.0
            )));
        }
        let idx = self
            .allele_index(&query.allele_uid)
            .ok_or_else(|| CoreError::NotFound("allele not indexed in Super-Tile".to_owned()))?;
        let pos = self
            .alleles
            .get(to_usize(idx, "allele index")?)
            .map(|a| a.pos_0based)
            .ok_or_else(|| CoreError::NotFound("allele directory entry".to_owned()))?;
        let mut inputs = Vec::new();
        for section in self.sections_for(query.stripe) {
            inputs.push(section.inputs_at(idx, pos, query.min_band)?);
        }
        Ok((pos, inputs))
    }
}
