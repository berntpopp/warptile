//! Zero-copy `Bytes` / slice-backed `.wtl` reader ([`SuperTileView`]) for microsecond lazy
//! single-locus queries without eagerly decoding all alleles or modality sections.

use std::cmp::Ordering;

use bytes::Bytes;
use warptile_core::wire::WireCursor;
use warptile_core::{
    AlleleUid, CoordSystemDigest, CoreError, ModalitySlot, SubjectStripeId, SuperTileId, WindowId,
};

use crate::allele_directory::AlleleDirectory;
use crate::bitset::StripeBitset;
use crate::boundary::BoundaryIndex;
use crate::cascade::{CascadeConfig, CascadeCounts, CascadeResult, validate_precedence};
use crate::cascade_full::evaluate_borrowed_full;
use crate::cascade_kernel::{BorrowedModalityInputs, evaluate_borrowed_counts};
use crate::inferred_stars::settle_and_borrow;
use crate::section::SparseSectionScratch;
use crate::section_wire::decode_sparse_inputs_from_wire;
use crate::supertile::{
    FLAG_SOMATIC, LocusQuery, SECTION_DIR_ENTRY_LEN, SectionDirEntry, SuperTileHeader, TileAllele,
};
use crate::supertile_toc::{ParsedToc, parse_toc_and_soa};
use crate::wirefmt::{expect_eof, to_usize};

/// Zero-copy view over a `.wtl` Super-Tile buffer (`&[u8]`, `Vec<u8>`, `Arc<[u8]>`, or [`Bytes`]).
///
/// Opening a view validates header/TOC framing without decoding any section; only a packed allele
/// directory is unpacked. Point queries (`allele_index`, `alleles_at_pos`, `query_locus_counts`,
/// `query_locus_an`) binary-search the allele directory and the fixed-stride section directory.
#[derive(Debug, Clone)]
pub struct SuperTileView<B> {
    buffer: B,
    header: SuperTileHeader,
    toc: ParsedToc,
    alleles: AlleleDirectory,
}

impl<B: AsRef<[u8]>> SuperTileView<B> {
    /// Opens a zero-copy `.wtl` view, verifying both header and full body CRC32 checksums.
    ///
    /// # Errors
    /// Returns wire, magic, checksum, or directory bounds errors.
    pub fn open(buffer: B) -> Result<Self, CoreError> {
        let bytes = buffer.as_ref();
        let header = SuperTileHeader::decode(bytes)?;
        let (toc, alleles) = parse_toc_and_soa(bytes, &header, true)?;
        let view = Self {
            buffer,
            header,
            toc,
            alleles,
        };
        view.validate_section_dir()?;
        Ok(view)
    }

    /// Opens a zero-copy `.wtl` view over an already CRC-verified buffer (e.g. a cached [`Bytes`]
    /// or `mmap` page), verifying the 64-byte header CRC32 and `WTOC` structural bounds in $O(1)$.
    ///
    /// # Errors
    /// Returns wire, magic, header checksum, or directory bounds errors.
    pub fn open_trusted(buffer: B) -> Result<Self, CoreError> {
        let bytes = buffer.as_ref();
        let header = SuperTileHeader::decode(bytes)?;
        let (toc, alleles) = parse_toc_and_soa(bytes, &header, false)?;
        Ok(Self {
            buffer,
            header,
            toc,
            alleles,
        })
    }

    /// Unwraps the backing byte container.
    #[must_use]
    pub fn into_inner(self) -> B {
        self.buffer
    }

    /// Raw `.wtl` byte slice.
    #[must_use]
    pub fn as_bytes(&self) -> &[u8] {
        self.buffer.as_ref()
    }

    /// Parsed 64-byte header.
    #[must_use]
    pub const fn header(&self) -> SuperTileHeader {
        self.header
    }

    /// Super-Tile window.
    #[must_use]
    pub const fn window(&self) -> WindowId {
        WindowId {
            contig: self.header.contig,
            window_idx: self.header.window_idx,
        }
    }

    /// Super-Tile identifier.
    #[must_use]
    pub const fn id(&self) -> SuperTileId {
        SuperTileId {
            window: self.window(),
            stripe_group: self.header.stripe_group,
        }
    }

    /// Number of unique alleles indexed in this tile.
    #[must_use]
    pub const fn allele_count(&self) -> u32 {
        self.header.allele_count
    }

    /// Number of sparse `(stripe, modality)` germline sections stored in this tile.
    #[must_use]
    pub const fn section_count(&self) -> usize {
        self.toc.section_count
    }

    /// Hoisted coordinate-system digest when uniform across all alleles in the window.
    #[must_use]
    pub fn shared_coord_system(&self) -> Option<CoordSystemDigest> {
        self.alleles.shared_coord(self.as_bytes())
    }

    /// Position of `allele_idx`.
    #[must_use]
    pub fn allele_pos(&self, allele_idx: u32) -> Option<u32> {
        self.alleles.allele_pos(self.as_bytes(), allele_idx)
    }

    /// Identifier and position of `allele_idx`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the on-wire `SoA` entry is corrupt.
    pub fn allele(&self, allele_idx: u32) -> Result<Option<TileAllele>, CoreError> {
        self.alleles.allele(self.as_bytes(), allele_idx)
    }

    /// $O(\log A)$ search for `uid`.
    #[must_use]
    pub fn allele_index(&self, uid: &AlleleUid) -> Option<u32> {
        self.alleles.allele_index(self.as_bytes(), uid)
    }

    /// $O(\log A)$ lookup of all `(allele_idx, TileAllele)` entries anchored at `pos_0based`.
    ///
    /// # Errors
    /// Propagates [`Self::allele`] errors on corrupt `SoA` columns.
    pub fn alleles_at_pos(&self, pos_0based: u32) -> Result<Vec<(u32, TileAllele)>, CoreError> {
        self.alleles
            .alleles_between(self.as_bytes(), pos_0based, pos_0based)
    }

    /// $O(\log A + k)$ lookup of all `(allele_idx, TileAllele)` entries anchored in the half-open
    /// range `[start_0based, end_0based_excl)` in ascending position order.
    ///
    /// # Errors
    /// Propagates [`Self::allele`] errors on corrupt `SoA` columns.
    pub fn alleles_in_range(
        &self,
        start_0based: u32,
        end_0based_excl: u32,
    ) -> Result<Vec<(u32, TileAllele)>, CoreError> {
        if start_0based >= end_0based_excl {
            return Ok(Vec::new());
        }
        self.alleles
            .alleles_between(self.as_bytes(), start_0based, end_0based_excl - 1)
    }

    fn read_dir_entry_unchecked(&self, rank: usize) -> Result<SectionDirEntry, CoreError> {
        let off = self
            .toc
            .section_dir_offset
            .saturating_add(rank.saturating_mul(SECTION_DIR_ENTRY_LEN));
        let rec = self
            .as_bytes()
            .get(off..off.saturating_add(SECTION_DIR_ENTRY_LEN))
            .ok_or_else(|| CoreError::Codec("section directory truncated".to_owned()))?;
        let mut cur = WireCursor::new(rec);
        let stripe = SubjectStripeId(cur.read_u32()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        if cur.read_array::<3>()? != [0_u8; 3] {
            return Err(CoreError::Codec(
                "non-zero reserved bytes in section directory".to_owned(),
            ));
        }
        let file_offset = cur.read_u32()?;
        let byte_len = cur.read_u32()?;
        Ok(SectionDirEntry {
            stripe,
            modality,
            file_offset,
            byte_len,
        })
    }

    fn validate_section_dir(&self) -> Result<(), CoreError> {
        let data_start = self
            .toc
            .section_dir_offset
            .saturating_add(self.toc.section_count.saturating_mul(SECTION_DIR_ENTRY_LEN));
        let data_end = if self.header.flags & FLAG_SOMATIC != 0 {
            self.toc.somatic_offset
        } else {
            self.toc.body_end
        };
        let mut expected_off = data_start;
        let mut prev_key: Option<(u32, u8)> = None;
        for rank in 0..self.toc.section_count {
            let entry = self.read_dir_entry_unchecked(rank)?;
            let key = (entry.stripe.0, entry.modality.as_u8());
            if prev_key.is_some_and(|p| key <= p) {
                return Err(CoreError::Codec(
                    "section directory keys not strictly ascending".to_owned(),
                ));
            }
            prev_key = Some(key);
            let f_off = to_usize(entry.file_offset, "section file offset")?;
            let b_len = to_usize(entry.byte_len, "section byte len")?;
            if f_off != expected_off {
                return Err(CoreError::Codec(
                    "section payloads not contiguous".to_owned(),
                ));
            }
            expected_off = f_off.checked_add(b_len).ok_or(CoreError::IntegerOverflow {
                context: "section payload end",
            })?;
        }
        if expected_off != data_end {
            return Err(CoreError::Codec(
                "section directory end mismatch".to_owned(),
            ));
        }
        Ok(())
    }

    /// Reads the full section-offset directory.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if any directory entry is malformed.
    pub fn section_directory(&self) -> Result<Vec<SectionDirEntry>, CoreError> {
        (0..self.toc.section_count)
            .map(|i| self.read_dir_entry_unchecked(i))
            .collect()
    }

    /// $O(\log S)$ lookup of one `(stripe, modality)` directory entry.
    #[must_use]
    pub fn section_entry(
        &self,
        stripe: SubjectStripeId,
        modality: ModalitySlot,
    ) -> Option<SectionDirEntry> {
        let target = (stripe.0, modality.as_u8());
        let mut lo = 0_usize;
        let mut hi = self.toc.section_count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let entry = self.read_dir_entry_unchecked(mid).ok()?;
            match (entry.stripe.0, entry.modality.as_u8()).cmp(&target) {
                Ordering::Less => lo = mid + 1,
                Ordering::Greater => hi = mid,
                Ordering::Equal => return Some(entry),
            }
        }
        None
    }

    /// $O(\log S)$ zero-copy raw byte slice of one `(stripe, modality)` section.
    #[must_use]
    pub fn section_slice(&self, stripe: SubjectStripeId, modality: ModalitySlot) -> Option<&[u8]> {
        let entry = self.section_entry(stripe, modality)?;
        let start = usize::try_from(entry.file_offset).ok()?;
        let end = start.checked_add(usize::try_from(entry.byte_len).ok()?)?;
        (end <= self.toc.body_end)
            .then(|| self.as_bytes().get(start..end))
            .flatten()
    }

    /// Lazily decodes the [`BoundaryIndex`] surrogate directory on demand.
    ///
    /// # Errors
    /// Returns wire or validation errors if the boundary directory is malformed.
    pub fn decode_boundary(&self) -> Result<BoundaryIndex, CoreError> {
        let end = self
            .toc
            .boundary_offset
            .saturating_add(self.toc.boundary_len);
        let slice = self
            .as_bytes()
            .get(self.toc.boundary_offset..end)
            .ok_or_else(|| CoreError::Codec("boundary slice out of bounds".to_owned()))?;
        let mut cur = WireCursor::new(slice);
        let boundary = BoundaryIndex::decode_from(&mut cur)?;
        expect_eof(&cur, "BoundaryIndex")?;
        Ok(boundary)
    }

    pub(crate) fn somatic_slice(&self) -> Result<&[u8], CoreError> {
        if self.header.flags & FLAG_SOMATIC == 0 {
            return Ok(&[]);
        }
        self.as_bytes()
            .get(self.toc.somatic_offset..self.toc.body_end)
            .ok_or_else(|| CoreError::Codec("somatic slice out of bounds".to_owned()))
    }

    fn first_section_rank_for(&self, stripe: SubjectStripeId) -> Result<usize, CoreError> {
        let mut lo = 0_usize;
        let mut hi = self.toc.section_count;
        while lo < hi {
            let mid = lo + (hi - lo) / 2;
            let entry = self.read_dir_entry_unchecked(mid)?;
            if entry.stripe.0 < stripe.0 {
                lo = mid + 1;
            } else {
                hi = mid;
            }
        }
        Ok(lo)
    }

    fn prepare_lazy_query<'a>(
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
        if query.stripe.stripe_group() != self.header.stripe_group {
            return Err(CoreError::Codec(format!(
                "stripe {} outside Super-Tile group",
                query.stripe.0
            )));
        }
        validate_precedence(config)?;
        let allele_idx = self
            .allele_index(&query.allele_uid)
            .ok_or_else(|| CoreError::NotFound("allele not indexed in Super-Tile".to_owned()))?;
        let pos = self
            .allele_pos(allele_idx)
            .ok_or_else(|| CoreError::NotFound("allele directory entry".to_owned()))?;
        let mut cohort = Box::new(config.cohort_mask.clone());
        if let Some(active) = query.active_mask {
            cohort.and_inplace(active);
        }

        let start_rank = self.first_section_rank_for(query.stripe)?;
        let window = self.window();
        let mut count = 0_usize;
        let mut rank = start_rank;
        while rank < self.toc.section_count && count < 8 {
            let entry = self.read_dir_entry_unchecked(rank)?;
            if entry.stripe != query.stripe {
                break;
            }
            let s_off = to_usize(entry.file_offset, "section file offset")?;
            let s_end = s_off
                .checked_add(to_usize(entry.byte_len, "section byte len")?)
                .ok_or(CoreError::IntegerOverflow {
                    context: "section slice end",
                })?;
            let slice = self
                .as_bytes()
                .get(s_off..s_end)
                .ok_or_else(|| CoreError::Codec("section slice out of bounds".to_owned()))?;
            let (body, _) = self.split_section(slice)?;
            if let Some(dst) = scratch.get_mut(count) {
                decode_sparse_inputs_from_wire(
                    body,
                    query.stripe,
                    window,
                    allele_idx,
                    pos,
                    query.min_band,
                    dst,
                )?;
                count += 1;
            }
            rank += 1;
        }

        let (borrowed, b_len) = settle_and_borrow(scratch.get_mut(..count).unwrap_or_default());
        Ok((pos, cohort, borrowed, b_len))
    }

    /// Lazy zero-copy single-locus scalar cascade returning [`CascadeCounts`] without decoding
    /// unrelated alleles, stripes, `4 kb` BSI sub-blocks, or genotype mini-blocks.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown alleles, [`CoreError::Codec`] for stripes
    /// outside this tile's group, or wire/cascade errors.
    pub fn query_locus_counts(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeCounts, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) = self.prepare_lazy_query(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_counts(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
        ))
    }

    /// Lazy zero-copy single-locus cascade returning effective carrier/claim bitsets and counts
    /// (skipping the $O(M^2)$ concordance matrix; see [`Self::query_locus_an_with_concordance`]).
    ///
    /// # Errors
    /// Same as [`Self::query_locus_counts`].
    pub fn query_locus_an(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) = self.prepare_lazy_query(query, config, &mut scratch)?;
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
    /// Same as [`Self::query_locus_counts`].
    pub fn query_locus_an_with_concordance(
        &self,
        query: &LocusQuery<'_>,
        config: &CascadeConfig,
    ) -> Result<CascadeResult, CoreError> {
        let mut scratch: [SparseSectionScratch; 8] = Default::default();
        let (pos, cohort, borrowed, len) = self.prepare_lazy_query(query, config, &mut scratch)?;
        Ok(evaluate_borrowed_full(
            config,
            pos,
            &cohort,
            borrowed.get(..len).unwrap_or_default(),
            true,
        ))
    }
}

impl SuperTileView<Bytes> {
    /// Returns a zero-copy reference-counted [`Bytes`] sub-slice for one `(stripe, modality)`
    /// section.
    #[must_use]
    pub fn section_bytes(&self, stripe: SubjectStripeId, modality: ModalitySlot) -> Option<Bytes> {
        let entry = self.section_entry(stripe, modality)?;
        let start = usize::try_from(entry.file_offset).ok()?;
        let end = start.checked_add(usize::try_from(entry.byte_len).ok()?)?;
        (end <= self.toc.body_end && end <= self.buffer.len())
            .then(|| self.buffer.slice(start..end))
    }
}
