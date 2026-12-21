//! `.wtl` v1 Super-Tile builder, reader, binary codec, and locus `AN` query bridge.
//!
//! Layout: 64-byte header (CRC32 over bytes `0..28`) | boundary surrogate directory |
//! allele directory | length-prefixed sparse `(stripe, modality)` germline sections |
//! optional disjoint somatic partition | body CRC32 (over everything after the header).

use std::collections::{BTreeMap, BTreeSet};

use warptile_core::wire::{MAGIC_WTL_V1, WireCursor, WireWriter, verify_crc32};
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoreError, ModalitySlot, SubjectStripeId,
    SuperTileId, WindowId,
};

use crate::bitset::StripeBitset;
use crate::boundary::BoundaryIndex;
use crate::cascade::{CascadeConfig, CascadeResult, ModalityCallabilityInputs, evaluate_with};
use crate::planes::PlaneKind;
use crate::section::ModalitySection;
use crate::somatic::{MAGIC_SOMATIC_V1, SomaticPlane};
use crate::wirefmt::{expect_eof, read_count, read_uid, to_usize, write_count, write_uid};

/// Fixed header length in bytes.
pub const WTL_HEADER_LEN: usize = 64;
/// Header flag: somatic partition present.
pub const FLAG_SOMATIC: u16 = 1 << 0;
/// Header flag: `chrM` heteroplasmy planes present.
pub const FLAG_HETEROPLASMY: u16 = 1 << 1;

/// Parsed 64-byte Super-Tile header.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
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
        if header.flags & !(FLAG_SOMATIC | FLAG_HETEROPLASMY) != 0 {
            return Err(CoreError::Codec(format!(
                "unknown header flags {:#06x}",
                header.flags
            )));
        }
        Ok(header)
    }
}

/// Allele directory entry.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TileAllele {
    /// Allele identifier.
    pub uid: AlleleUid,
    /// Zero-based anchor position inside the window.
    pub pos_0based: u32,
}

/// Count of Common vs Rare site planes.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct PlaneCensus {
    /// Germline sections.
    pub sections: u64,
    /// Sites with `k_stripe >= 512`.
    pub common_sites: u64,
    /// Sites with `k_stripe < 512`.
    pub rare_sites: u64,
}

/// Locus query parameters for [`SuperTile::query_locus_an`].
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
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SuperTile {
    id: SuperTileId,
    boundary: BoundaryIndex,
    alleles: Vec<TileAllele>,
    sections: BTreeMap<(SubjectStripeId, ModalitySlot), ModalitySection>,
    somatic: Vec<SomaticPlane>,
}

/// Clips an `AssayScope` to `window` as `[start, end)` pairs.
fn clip_scope(scope: &AssayScope, window: WindowId) -> Vec<(u32, u32)> {
    let ws = window.start_pos_0based();
    let we = window.end_pos_0based();
    let clamp = |v: u64| u32::try_from(v).unwrap_or(u32::MAX);
    match scope {
        AssayScope::Empty => Vec::new(),
        AssayScope::FullGenome => vec![(clamp(ws), clamp(we))],
        AssayScope::Intervals(list) => list
            .iter()
            .filter(|(c, s, e)| *c == window.contig && u64::from(*s) < we && u64::from(*e) > ws)
            .map(|&(_, s, e)| (clamp(u64::from(s).max(ws)), clamp(u64::from(e).min(we))))
            .filter(|(s, e)| s < e)
            .collect(),
    }
}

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

    /// Directory index of `uid`.
    #[must_use]
    pub fn allele_index(&self, uid: &AlleleUid) -> Option<u32> {
        let pos = self.alleles.iter().position(|a| a.uid == *uid)?;
        u32::try_from(pos).ok()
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
        let mut flags = 0;
        if !self.somatic.is_empty() {
            flags |= FLAG_SOMATIC;
        }
        if self.sections.values().any(|s| !s.heteroplasmy.is_empty()) {
            flags |= FLAG_HETEROPLASMY;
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

    /// Serializes the full `.wtl` v1 wire form.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized content.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let header = self.header()?;
        let with_het = header.flags & FLAG_HETEROPLASMY != 0;
        let mut body = WireWriter::new();
        self.boundary.encode_into(&mut body)?;
        for allele in &self.alleles {
            write_uid(&mut body, allele.uid);
            body.write_u32(allele.pos_0based);
        }
        write_count(&mut body, self.sections.len(), "section count")?;
        for section in self.sections.values() {
            let mut sw = WireWriter::new();
            section.encode_into(&mut sw, with_het)?;
            body.write_bytes_u32(sw.as_slice())?;
        }
        if !self.somatic.is_empty() {
            body.write_raw(&MAGIC_SOMATIC_V1);
            write_count(&mut body, self.somatic.len(), "somatic plane count")?;
            for plane in &self.somatic {
                plane.encode_into(&mut body)?;
            }
        }
        let crc = body.crc32();
        let mut out = header.encode();
        out.extend_from_slice(body.as_slice());
        out.extend_from_slice(&crc.to_le_bytes());
        Ok(out)
    }

    /// Parses and fully verifies a `.wtl` v1 Super-Tile.
    ///
    /// # Errors
    /// Returns wire, magic, checksum, or structural validation errors.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        let header = SuperTileHeader::decode(bytes)?;
        let rest = bytes.get(WTL_HEADER_LEN..).unwrap_or_default();
        let body = crate::wirefmt::split_verified(rest)?;
        let mut cur = WireCursor::new(body);
        let window = WindowId {
            contig: header.contig,
            window_idx: header.window_idx,
        };
        let mut builder = SuperTileBuilder::new(SuperTileId {
            window,
            stripe_group: header.stripe_group,
        });
        builder.set_boundary(BoundaryIndex::decode_from(&mut cur)?)?;
        let allele_count = to_usize(header.allele_count, "allele count")?;
        for _ in 0..allele_count {
            let uid = read_uid(&mut cur)?;
            let before = builder.tile.alleles.len();
            builder.add_allele(uid, cur.read_u32()?)?;
            if builder.tile.alleles.len() == before {
                return Err(CoreError::Codec(
                    "duplicate allele directory entry".to_owned(),
                ));
            }
        }
        let with_het = header.flags & FLAG_HETEROPLASMY != 0;
        let section_count = read_count(&mut cur, 4, "section count")?;
        for _ in 0..section_count {
            let mut sc = WireCursor::new(cur.read_bytes_u32()?);
            let section = ModalitySection::decode_from(&mut sc, with_het)?;
            expect_eof(&sc, "ModalitySection")?;
            builder.insert_section(section)?;
        }
        if header.flags & FLAG_SOMATIC != 0 {
            cur.expect_magic(MAGIC_SOMATIC_V1)?;
            let count = read_count(&mut cur, 13, "somatic plane count")?;
            for _ in 0..count {
                builder.add_somatic(SomaticPlane::decode_from(&mut cur)?)?;
            }
        }
        expect_eof(&cur, "SuperTile body")?;
        let tile = builder.build()?;
        if tile.header()? != header {
            return Err(CoreError::Codec(
                "header does not match decoded body".to_owned(),
            ));
        }
        Ok(tile)
    }

    /// Bridges stored planes and `config` into an exact per-stripe [`CascadeResult`].
    ///
    /// The locus position is taken from the allele directory; `query.active_mask` (MVCC
    /// liveness) is intersected with `config.cohort_mask`. Somatic planes are never read.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown alleles, [`CoreError::Codec`] for stripes
    /// outside this tile's group, or cascade errors.
    pub fn query_locus_an(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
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
        let mut cohort = Box::new(config.cohort_mask.clone());
        if let Some(active) = query.active_mask {
            cohort.and_inplace(active);
        }
        let mut inputs: Vec<ModalityCallabilityInputs> = Vec::new();
        for section in self.sections_for(query.stripe) {
            inputs.push(ModalityCallabilityInputs::new(section.modality));
            if let Some(slot) = inputs.last_mut() {
                section.populate_inputs_at(idx, pos, query.min_band, slot)?;
            }
        }
        evaluate_with(config, pos, &cohort, &inputs)
    }
}

/// Incremental, validating Super-Tile builder.
#[derive(Debug, Clone)]
pub struct SuperTileBuilder {
    tile: SuperTile,
}

impl SuperTileBuilder {
    /// Starts an empty tile.
    #[must_use]
    pub fn new(id: SuperTileId) -> Self {
        Self {
            tile: SuperTile {
                id,
                boundary: BoundaryIndex::empty(id.window),
                alleles: Vec::new(),
                sections: BTreeMap::new(),
                somatic: Vec::new(),
            },
        }
    }

    /// Installs the boundary surrogate directory.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if its window differs from the tile window.
    pub fn set_boundary(&mut self, boundary: BoundaryIndex) -> Result<&mut Self, CoreError> {
        if boundary.window() != self.tile.id.window {
            return Err(CoreError::Codec(
                "boundary index window mismatch".to_owned(),
            ));
        }
        self.tile.boundary = boundary;
        Ok(self)
    }

    /// Adds (or finds) an allele and returns its directory index.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside the window.
    pub fn add_allele(&mut self, uid: AlleleUid, pos_0based: u32) -> Result<u32, CoreError> {
        if let Some(idx) = self.tile.allele_index(&uid) {
            return Ok(idx);
        }
        let window = self.tile.id.window;
        let pos = u64::from(pos_0based);
        if pos < window.start_pos_0based() || pos >= window.end_pos_0based() {
            return Err(CoreError::InvalidInterval {
                start: pos_0based,
                end: pos_0based.saturating_add(1),
            });
        }
        let idx = crate::wirefmt::len_u32(self.tile.alleles.len(), "allele count")?;
        self.tile.alleles.push(TileAllele { uid, pos_0based });
        Ok(idx)
    }

    /// Adds a germline section if `scope` overlaps the window; otherwise writes nothing
    /// (`0` bytes) and returns `Ok(false)`.
    ///
    /// # Errors
    /// Returns validation errors (stripe group, duplicates, unknown alleles).
    pub fn add_section(
        &mut self,
        mut section: ModalitySection,
        scope: &AssayScope,
    ) -> Result<bool, CoreError> {
        let clipped = clip_scope(scope, self.tile.id.window);
        if clipped.is_empty() {
            return Ok(false);
        }
        section.scope = clipped;
        self.insert_section(section)?;
        Ok(true)
    }

    fn insert_section(&mut self, section: ModalitySection) -> Result<(), CoreError> {
        if section.stripe.stripe_group() != self.tile.id.stripe_group {
            return Err(CoreError::Codec(
                "section stripe outside Super-Tile group".to_owned(),
            ));
        }
        if section.scope.is_empty() {
            return Err(CoreError::Codec(
                "section outside AssayScope must not be stored".to_owned(),
            ));
        }
        section.validate(self.tile.id.window, self.tile.alleles.len())?;
        let key = (section.stripe, section.modality);
        if self.tile.sections.contains_key(&key) {
            return Err(CoreError::Codec(
                "duplicate (stripe, modality) section".to_owned(),
            ));
        }
        self.tile.sections.insert(key, section);
        Ok(())
    }

    /// Adds a somatic plane to the disjoint partition.
    ///
    /// # Errors
    /// Returns validation errors (stripe group, unknown allele, duplicates).
    pub fn add_somatic(&mut self, plane: SomaticPlane) -> Result<(), CoreError> {
        if plane.stripe().stripe_group() != self.tile.id.stripe_group {
            return Err(CoreError::Codec(
                "somatic stripe outside Super-Tile group".to_owned(),
            ));
        }
        if to_usize(plane.allele_idx(), "allele index")? >= self.tile.alleles.len() {
            return Err(CoreError::Codec(
                "somatic plane references unknown allele".to_owned(),
            ));
        }
        let duplicate = self.tile.somatic.iter().any(|p| {
            p.stripe() == plane.stripe()
                && p.modality() == plane.modality()
                && p.allele_idx() == plane.allele_idx()
        });
        if duplicate {
            return Err(CoreError::Codec("duplicate somatic plane".to_owned()));
        }
        self.tile.somatic.push(plane);
        Ok(())
    }

    /// Finalizes the tile.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if header counts overflow.
    pub fn build(self) -> Result<SuperTile, CoreError> {
        self.tile.header()?;
        Ok(self.tile)
    }
}
