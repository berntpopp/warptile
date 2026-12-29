//! $O(1)$-indexed [`SuperTileBuilder`], `.wtl` wire serializer/deserializer, and on-wire
//! Structure-of-Arrays (`SoA`) allele encoder.

use std::collections::{BTreeMap, HashSet};

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AlleleUidBuildHasher, AlleleUidHashMap, AssayScope, CoreError, ModalitySlot,
    SubjectStripeId, SuperTileId, WindowId,
};

use crate::allele_directory::encode_packed;
use crate::boundary::BoundaryIndex;
use crate::section::ModalitySection;
use crate::somatic::{MAGIC_SOMATIC_V1, SomaticPlane};
use crate::supertile::{
    AlleleSoaIndex, FLAG_HETEROPLASMY, FLAG_SOMATIC, SECTION_DIR_ENTRY_LEN, SuperTile,
    TOC_PACKED_FLAGS, TOC_POS_SORTED, TOC_TAG, TOC_UNIFORM_COORD, TOC_VRS_SORTED, TOC_WIRE_LEN,
    TileAllele, WTL_HEADER_LEN,
};
use crate::supertile_view::SuperTileView;
use crate::wirefmt::{expect_eof, len_u32, read_count, to_usize, write_count};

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

/// Encodes the allele directory, packed if possible, and its `WTOC` flags.
fn encode_alleles(alleles: &[TileAllele], window: WindowId) -> (Vec<u8>, u16) {
    let packed = encode_packed(alleles, window).map(|bytes| (bytes, TOC_PACKED_FLAGS));
    packed.unwrap_or_else(|| encode_soa_alleles(alleles))
}

pub(crate) fn encode_soa_alleles(alleles: &[TileAllele]) -> (Vec<u8>, u16) {
    if alleles.is_empty() {
        return (
            Vec::new(),
            TOC_UNIFORM_COORD | TOC_POS_SORTED | TOC_VRS_SORTED,
        );
    }
    let first_coord = alleles.first().map(|a| a.uid.coord_system.0);
    let is_uniform = first_coord.is_some_and(|c| alleles.iter().all(|a| a.uid.coord_system.0 == c));
    let is_pos_sorted = alleles
        .windows(2)
        .all(|pair| matches!(pair, [a, b] if a.pos_0based <= b.pos_0based));
    let vrs_key = |a: &TileAllele| {
        (
            a.uid.vrs_digest,
            a.uid.anchor_sort_key,
            a.uid.coord_system.0,
        )
    };
    let is_vrs_sorted = alleles
        .windows(2)
        .all(|pair| matches!(pair, [a, b] if vrs_key(a) < vrs_key(b)));

    let mut flags = 0_u16;
    if is_uniform {
        flags |= TOC_UNIFORM_COORD;
    }
    if is_pos_sorted {
        flags |= TOC_POS_SORTED;
    }
    if is_vrs_sorted {
        flags |= TOC_VRS_SORTED;
    }

    let n = alleles.len();
    let cap = (if is_uniform { 24 } else { 24 * n }) + (4 + 24 + 16 + 8) * n;
    let mut w = WireWriter::with_capacity(cap);
    if is_uniform {
        if let Some(coord) = first_coord {
            w.write_raw(&coord);
        }
    } else {
        for a in alleles {
            w.write_raw(&a.uid.coord_system.0);
        }
    }
    for a in alleles {
        w.write_u32(a.pos_0based);
    }
    for a in alleles {
        w.write_raw(&a.uid.vrs_digest);
    }
    for a in alleles {
        w.write_raw(&a.uid.anchor_sort_key);
    }
    if !is_pos_sorted {
        let mut perm: Vec<u32> = (0..n).filter_map(|i| u32::try_from(i).ok()).collect();
        perm.sort_by_key(|&i| {
            let pos = alleles
                .get(usize::try_from(i).unwrap_or(0))
                .map_or(0, |a| a.pos_0based);
            (pos, i)
        });
        for idx in perm {
            w.write_u32(idx);
        }
    }
    if !is_vrs_sorted {
        let mut perm: Vec<u32> = (0..n).filter_map(|i| u32::try_from(i).ok()).collect();
        perm.sort_by(|&lhs, &rhs| {
            let a = alleles.get(usize::try_from(lhs).unwrap_or(0));
            let b = alleles.get(usize::try_from(rhs).unwrap_or(0));
            match (a, b) {
                (Some(la), Some(rb)) => vrs_key(la).cmp(&vrs_key(rb)),
                _ => lhs.cmp(&rhs),
            }
        });
        for idx in perm {
            w.write_u32(idx);
        }
    }
    (w.into_bytes(), flags)
}

impl SuperTile {
    /// Serializes the `.wtl` wire form including the `WTOC` section-offset directory and `SoA`
    /// allele directory.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized content.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let header = self.header()?;
        let with_het = header.flags & FLAG_HETEROPLASMY != 0;

        let mut bw = WireWriter::new();
        self.boundary.encode_into(&mut bw)?;
        let (allele_bytes, toc_flags) = encode_alleles(&self.alleles, self.id.window);
        let allele_map: AlleleUidHashMap<(u32, u32)> = self
            .alleles
            .iter()
            .enumerate()
            .filter_map(|(i, a)| Some((a.uid, (u32::try_from(i).ok()?, a.pos_0based))))
            .collect();
        let section_count_u16 =
            u16::try_from(self.sections.len()).map_err(|_| CoreError::IntegerOverflow {
                context: "section count",
            })?;

        let boundary_offset = len_u32(WTL_HEADER_LEN + TOC_WIRE_LEN, "boundary offset")?;
        let boundary_len = len_u32(bw.len(), "boundary len")?;
        let allele_dir_offset =
            boundary_offset
                .checked_add(boundary_len)
                .ok_or(CoreError::IntegerOverflow {
                    context: "allele dir offset",
                })?;
        let allele_dir_len = len_u32(allele_bytes.len(), "allele dir len")?;
        let section_dir_offset =
            allele_dir_offset
                .checked_add(allele_dir_len)
                .ok_or(CoreError::IntegerOverflow {
                    context: "section dir offset",
                })?;
        let section_dir_bytes_len = len_u32(
            self.sections.len().saturating_mul(SECTION_DIR_ENTRY_LEN),
            "section dir len",
        )?;
        let sections_data_start = section_dir_offset
            .checked_add(section_dir_bytes_len)
            .ok_or(CoreError::IntegerOverflow {
                context: "sections payload start",
            })?;

        let mut section_dir_w =
            WireWriter::with_capacity(self.sections.len().saturating_mul(SECTION_DIR_ENTRY_LEN));
        let mut section_payload_w = WireWriter::new();
        for section in self.sections.values() {
            let rel = len_u32(section_payload_w.len(), "section offset")?;
            let file_off =
                sections_data_start
                    .checked_add(rel)
                    .ok_or(CoreError::IntegerOverflow {
                        context: "section file offset",
                    })?;
            let before = section_payload_w.len();
            section.encode_with_alleles_subtoc(
                &mut section_payload_w,
                with_het,
                Some(&allele_map),
            )?;
            let byte_len = len_u32(section_payload_w.len() - before, "section byte len")?;
            section_dir_w.write_u32(section.stripe.0);
            section_dir_w.write_u8(section.modality.as_u8());
            section_dir_w.write_raw(&[0_u8; 3]);
            section_dir_w.write_u32(file_off);
            section_dir_w.write_u32(byte_len);
        }

        let somatic_offset = if self.somatic.is_empty() {
            0_u32
        } else {
            sections_data_start
                .checked_add(len_u32(section_payload_w.len(), "sections payload len")?)
                .ok_or(CoreError::IntegerOverflow {
                    context: "somatic offset",
                })?
        };

        let mut body = WireWriter::new();
        body.write_raw(&TOC_TAG);
        body.write_u16(toc_flags);
        body.write_u16(section_count_u16);
        body.write_u32(boundary_offset);
        body.write_u32(boundary_len);
        body.write_u32(allele_dir_offset);
        body.write_u32(allele_dir_len);
        body.write_u32(section_dir_offset);
        body.write_u32(somatic_offset);
        body.write_raw(bw.as_slice());
        body.write_raw(&allele_bytes);
        body.write_raw(section_dir_w.as_slice());
        body.write_raw(section_payload_w.as_slice());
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

    /// Parses and fully verifies a `.wtl` Super-Tile in $O(A + S)$ time.
    ///
    /// # Errors
    /// Returns wire, magic, checksum, or structural validation errors.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        Self::decode_sections(bytes, |view, stripe, modality| {
            view.decode_section_with_phase(stripe, modality)
        })
    }

    /// Same as [`Self::decode_wire`] without decoding the haplotype order, which takes longer than
    /// the rest. The tile can be scrubbed and written again, see [`SectionPhase::Stored`].
    ///
    /// [`SectionPhase::Stored`]: crate::SectionPhase::Stored
    ///
    /// # Errors
    /// Same as [`Self::decode_wire`].
    pub fn decode_for_rewrite(bytes: &[u8]) -> Result<Self, CoreError> {
        Self::decode_sections(bytes, |view, stripe, modality| {
            view.decode_section_for_rewrite(stripe, modality)
        })
    }

    /// Same as [`Self::decode_wire`] without the haplotype order. The tile can be read and united with
    /// others, but not written again.
    ///
    /// # Errors
    /// Same as [`Self::decode_wire`].
    pub fn decode_without_phase(bytes: &[u8]) -> Result<Self, CoreError> {
        Self::decode_sections(bytes, |view, stripe, modality| {
            view.decode_section(stripe, modality)
        })
    }

    fn decode_sections<'a>(
        bytes: &'a [u8],
        decode: impl Fn(
            &SuperTileView<&'a [u8]>,
            SubjectStripeId,
            ModalitySlot,
        ) -> Result<Option<ModalitySection>, CoreError>,
    ) -> Result<Self, CoreError> {
        let view = SuperTileView::open(bytes)?;
        let header = view.header();
        let mut builder = SuperTileBuilder::with_allele_capacity(
            view.id(),
            to_usize(header.allele_count, "allele count")?,
        );
        builder.set_boundary(view.decode_boundary()?)?;
        for idx in 0..header.allele_count {
            let entry = view
                .allele(idx)?
                .ok_or_else(|| CoreError::Codec("missing SoA allele entry".to_owned()))?;
            let before = builder.tile.alleles.len();
            builder.add_allele(entry.uid, entry.pos_0based)?;
            if builder.tile.alleles.len() == before {
                return Err(CoreError::Codec(
                    "duplicate allele directory entry".to_owned(),
                ));
            }
        }
        for entry in view.section_directory()? {
            let section = decode(&view, entry.stripe, entry.modality)?
                .ok_or_else(|| CoreError::Codec("missing section payload".to_owned()))?;
            builder.insert_section(section)?;
        }
        if header.flags & FLAG_SOMATIC != 0 {
            let mut cur = WireCursor::new(view.somatic_slice()?);
            cur.expect_magic(MAGIC_SOMATIC_V1)?;
            let count = read_count(&mut cur, 13, "somatic plane count")?;
            for _ in 0..count {
                builder.add_somatic(SomaticPlane::decode_from(&mut cur)?)?;
            }
            expect_eof(&cur, "SuperTile somatic partition")?;
        }
        let tile = builder.build()?;
        let mut expected = tile.header()?;
        if header.flags & crate::supertile::FLAG_SECTION_SUBTOC == 0 {
            expected.flags &= !crate::supertile::FLAG_SECTION_SUBTOC;
        }
        // Tells how it was written, not what is in it. Older tiles have carriers and order bits.
        let layout_flags = crate::supertile::FLAG_HAPLOTYPES | crate::supertile::FLAG_WSYL;
        expected.flags &= !layout_flags;
        expected.flags |= header.flags & layout_flags;
        if expected != header {
            return Err(CoreError::Codec(
                "header does not match decoded body".to_owned(),
            ));
        }
        Ok(tile)
    }
}

/// Incremental, $O(1)$-indexed Super-Tile builder.
#[derive(Debug, Clone)]
pub struct SuperTileBuilder {
    pub(crate) tile: SuperTile,
    somatic_seen: HashSet<(SubjectStripeId, ModalitySlot, u32)>,
}

impl SuperTileBuilder {
    /// Starts an empty tile.
    #[must_use]
    pub fn new(id: SuperTileId) -> Self {
        Self::with_allele_capacity(id, 0)
    }

    /// Starts an empty tile with pre-allocated capacity for `allele_capacity` alleles.
    #[must_use]
    pub fn with_allele_capacity(id: SuperTileId, allele_capacity: usize) -> Self {
        Self {
            tile: SuperTile {
                id,
                boundary: BoundaryIndex::empty(id.window),
                alleles: Vec::with_capacity(allele_capacity),
                uid_to_idx: AlleleUidHashMap::with_capacity_and_hasher(
                    allele_capacity,
                    AlleleUidBuildHasher,
                ),
                soa: AlleleSoaIndex::default(),
                sections: BTreeMap::new(),
                somatic: Vec::new(),
            },
            somatic_seen: HashSet::new(),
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

    /// Adds (or finds in $O(1)$) an allele and returns its directory index.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `pos_0based` lies outside the window.
    pub fn add_allele(&mut self, uid: AlleleUid, pos_0based: u32) -> Result<u32, CoreError> {
        if let Some(&idx) = self.tile.uid_to_idx.get(&uid) {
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
        let idx = len_u32(self.tile.alleles.len(), "allele count")?;
        self.tile.alleles.push(TileAllele { uid, pos_0based });
        self.tile.uid_to_idx.insert(uid, idx);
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

    pub(crate) fn insert_section(&mut self, section: ModalitySection) -> Result<(), CoreError> {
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

    /// Adds a somatic plane to the disjoint partition ($O(1)$ duplicate detection).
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
        let key = (plane.stripe(), plane.modality(), plane.allele_idx());
        if !self.somatic_seen.insert(key) {
            return Err(CoreError::Codec("duplicate somatic plane".to_owned()));
        }
        self.tile.somatic.push(plane);
        Ok(())
    }

    /// Finalizes the tile and builds its [`AlleleSoaIndex`].
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] if header counts overflow.
    pub fn build(mut self) -> Result<SuperTile, CoreError> {
        self.tile.header()?;
        self.tile.soa = AlleleSoaIndex::build(&self.tile.alleles);
        Ok(self.tile)
    }
}
