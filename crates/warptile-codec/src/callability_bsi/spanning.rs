//! `SpanningDeletionPlane`: per-offset `star_het` / `star_hom` bitmaps of subjects whose
//! upstream deletion spans a window offset (`*` allele), stored as `4 kb` checkpoints plus
//! sparse `XOR` transitions, and vectorized Roaring `AN` / `*` locus summaries.
//!
//! Plane `0` is `star_het` (`*/x`) and plane `1` is `star_hom` (`*/*`); the two are disjoint.
//! Two overlapping heterozygous deletions in one subject must lie on different haplotypes
//! (a single haplotype cannot carry overlapping deletions), so their overlap is `*/*`.

use std::collections::BTreeMap;

use croaring::Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    CallabilityBand, ContigPloidyKind, CoreError, LocalSubjectId, LocusAnSummary, ParIntervals,
    PloidyException, STRIPE_WIDTH, SexKaryotype, SpanningDeletionInterval, WINDOW_SIZE_BP,
    WindowId, expected_ploidy,
};

use super::timeline::{
    PlaneTransition, SUBBLOCK_SIZE_BP, SUBBLOCKS_PER_WINDOW, SubjectSegments, Timeline,
    apply_transitions, decode_transitions, empty_planes, encode_transitions, subblock_of,
    xor_planes,
};
use super::{ComplementBsiWindow, clip_interval_to_window, resolve_segments, spanning_wire};
use crate::wire_ext::{codec_err, expect_tag, read_subject_bitmap, write_bitmap, write_tag};

const SDP_TAG: [u8; 4] = *b"WSDP";
const STATE_HET: u8 = 1;
const STATE_HOM: u8 = 2;

/// Builder collecting per-subject spanning-deletion intervals for one window.
#[derive(Debug, Clone)]
pub struct SpanningDeletionBuilder {
    window: WindowId,
    pieces: BTreeMap<u16, Vec<(u32, u32, u8)>>,
}

impl SpanningDeletionBuilder {
    /// Creates a builder for `window`.
    #[must_use]
    pub fn new(window: WindowId) -> Self {
        Self {
            window,
            pieces: BTreeMap::new(),
        }
    }

    /// Adds a window-relative `[start, end)` span.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for ranges outside `[0, 65_536]`.
    pub fn add_offsets(
        &mut self,
        subject: LocalSubjectId,
        start: u32,
        end: u32,
        is_hom: bool,
    ) -> Result<(), CoreError> {
        if start > end || end > WINDOW_SIZE_BP {
            return Err(CoreError::InvalidInterval { start, end });
        }
        if start < end {
            let state = if is_hom { STATE_HOM } else { STATE_HET };
            self.pieces
                .entry(subject.0)
                .or_default()
                .push((start, end, state));
        }
        Ok(())
    }

    /// Adds a genomic spanning-deletion interval; returns `false` if it misses the window.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] for `start > end`.
    pub fn add_interval(
        &mut self,
        subject: LocalSubjectId,
        interval: &SpanningDeletionInterval,
    ) -> Result<bool, CoreError> {
        if interval.contig != self.window.contig {
            return Ok(false);
        }
        match clip_interval_to_window(self.window, interval.start_0based, interval.end_0based_excl)?
        {
            Some((s, e)) => {
                self.add_offsets(subject, s, e, interval.is_hom)?;
                Ok(true)
            }
            None => Ok(false),
        }
    }

    /// Builds the plane.
    ///
    /// # Errors
    /// Returns an error if internal timeline invariants are violated.
    pub fn build(self) -> Result<SpanningDeletionPlane, CoreError> {
        let mut segments = SubjectSegments::new();
        for (subject, pieces) in &self.pieces {
            let segs = resolve_segments(pieces, |counts| {
                let het = counts.get(usize::from(STATE_HET)).copied().unwrap_or(0);
                let hom = counts.get(usize::from(STATE_HOM)).copied().unwrap_or(0);
                if hom > 0 || het >= 2 {
                    STATE_HOM
                } else if het == 1 {
                    STATE_HET
                } else {
                    0
                }
            });
            if !segs.is_empty() {
                segments.insert(*subject, segs);
            }
        }
        let timeline = Timeline::build(&segments)?;
        Ok(SpanningDeletionPlane {
            checkpoints: timeline.checkpoints,
            transitions: timeline.transitions,
        })
    }
}

/// Decoded spanning-deletion plane for one `64 kb` window.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SpanningDeletionPlane {
    pub(super) checkpoints: Vec<[Bitmap; 2]>,
    pub(super) transitions: Vec<Vec<PlaneTransition>>,
}

impl Default for SpanningDeletionPlane {
    fn default() -> Self {
        let timeline = Timeline::default();
        Self {
            checkpoints: timeline.checkpoints,
            transitions: timeline.transitions,
        }
    }
}

impl SpanningDeletionPlane {
    /// Returns `true` if no subject has a spanning deletion anywhere in the window.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.checkpoints
            .iter()
            .all(|planes| planes.iter().all(Bitmap::is_empty))
            && self.transitions.iter().all(Vec::is_empty)
    }

    /// Returns `(star_het, star_hom)` at window offset `offset`.
    #[must_use]
    pub fn star_at(&self, offset: u16) -> (Bitmap, Bitmap) {
        let idx = subblock_of(offset);
        let mut state = self
            .checkpoints
            .get(idx)
            .cloned()
            .unwrap_or_else(empty_planes);
        if let Some(transitions) = self.transitions.get(idx) {
            apply_transitions(&mut state, transitions, offset);
        }
        let [het, hom] = state;
        (het, hom)
    }

    /// Returns the `*/x` subjects at `offset`.
    #[must_use]
    pub fn star_het_at(&self, offset: u16) -> Bitmap {
        self.star_at(offset).0
    }

    /// Returns the `*/*` subjects at `offset`.
    #[must_use]
    pub fn star_hom_at(&self, offset: u16) -> Bitmap {
        self.star_at(offset).1
    }

    /// Borrows the `[star_het, star_hom]` checkpoint and ascending `XOR` transitions of
    /// `sub_block`, so forward scans need not rebuild the state at every locus.
    #[must_use]
    pub fn sub_block(&self, sub_block: usize) -> Option<(&[Bitmap; 2], &[PlaneTransition])> {
        let planes = self.checkpoints.get(sub_block)?;
        let transitions = self
            .transitions
            .get(sub_block)
            .map_or(&[][..], Vec::as_slice);
        Some((planes, transitions))
    }

    /// Returns the number of `XOR` transitions stored for `sub_block`.
    #[must_use]
    pub fn transition_count(&self, sub_block: usize) -> usize {
        self.transitions.get(sub_block).map_or(0, Vec::len)
    }

    /// Removes `shredded` subjects in place from all checkpoints and `XOR` transitions.
    pub fn scrub_subjects(&mut self, shredded: &Bitmap) {
        if shredded.is_empty() || self.is_empty() {
            return;
        }
        for [het, hom] in &mut self.checkpoints {
            het.andnot_inplace(shredded);
            hom.andnot_inplace(shredded);
        }
        for block_transitions in &mut self.transitions {
            for t in block_transitions.iter_mut() {
                t.delta[0].andnot_inplace(shredded);
                t.delta[1].andnot_inplace(shredded);
            }
            block_transitions.retain(|t| !t.delta[0].is_empty() || !t.delta[1].is_empty());
        }
    }

    /// Serializes the plane; an empty plane produces zero bytes.
    ///
    /// # Errors
    /// Returns a framing error if any length overflows.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        if self.is_empty() {
            return Ok(Vec::new());
        }
        spanning_wire::encode(self)
    }

    /// Serializes the plane in the older `WSDP` form, which [`Self::decode_wire`] still reads.
    ///
    /// # Errors
    /// Returns a framing error if any length overflows.
    pub fn encode_wire_v1(&self) -> Result<Vec<u8>, CoreError> {
        if self.is_empty() {
            return Ok(Vec::new());
        }
        let mut w = WireWriter::new();
        write_tag(&mut w, SDP_TAG);
        let mut start = 0_u32;
        for (planes, transitions) in self.checkpoints.iter().zip(self.transitions.iter()) {
            for plane in planes {
                write_bitmap(&mut w, plane)?;
            }
            encode_transitions(&mut w, transitions, start)?;
            start += SUBBLOCK_SIZE_BP;
        }
        Ok(w.into_bytes())
    }

    /// Parses a plane written by [`Self::encode_wire`] or [`Self::encode_wire_v1`] (empty input = empty plane).
    ///
    /// # Errors
    /// Returns a wire or codec error for malformed input or overlapping `het`/`hom` states.
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.is_empty() {
            return Ok(Self::default());
        }
        let mut cur = WireCursor::new(bytes);
        if bytes.starts_with(&spanning_wire::SD2_TAG) {
            cur.read_array::<4>()?;
            return spanning_wire::decode(&mut cur);
        }
        expect_tag(&mut cur, SDP_TAG)?;
        let mut checkpoints = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        let mut transitions = Vec::with_capacity(SUBBLOCKS_PER_WINDOW);
        let mut start = 0_u32;
        for _ in 0..SUBBLOCKS_PER_WINDOW {
            let het = read_subject_bitmap(&mut cur, STRIPE_WIDTH)?;
            let hom = read_subject_bitmap(&mut cur, STRIPE_WIDTH)?;
            let checkpoint = [het, hom];
            let block_transitions = decode_transitions(&mut cur, start, STRIPE_WIDTH)?;
            ensure_disjoint_states(&checkpoint, &block_transitions)?;
            checkpoints.push(checkpoint);
            transitions.push(block_transitions);
            start += SUBBLOCK_SIZE_BP;
        }
        if !cur.is_eof() {
            return Err(codec_err("trailing bytes after spanning-deletion plane"));
        }
        let plane = Self {
            checkpoints,
            transitions,
        };
        if plane.is_empty() {
            return Err(codec_err("non-canonical empty spanning-deletion plane"));
        }
        Ok(plane)
    }
}

/// Rejects a sub-block in which any subject is ever `*/x` and `*/*` at once.
///
/// A subject in both planes would contribute more `*` copies than its ploidy and make the
/// star-free `AN` negative, so every state reachable through the transitions is checked.
fn ensure_disjoint_states(
    checkpoint: &[Bitmap; 2],
    transitions: &[PlaneTransition],
) -> Result<(), CoreError> {
    let overlap = |[het, hom]: &[Bitmap; 2]| het.intersect(hom);
    let mut state = checkpoint.clone();
    let mut bad = overlap(&state);
    for t in transitions {
        xor_planes(&mut state, &t.delta);
        bad |= overlap(&state);
    }
    if bad {
        return Err(codec_err("star_het and star_hom states overlap"));
    }
    Ok(())
}

/// Builds the summary from allele totals.
///
/// Decoder and builder keep the star planes disjoint, which implies `star <= total`; the
/// saturation only keeps a future violation from wrapping to a huge `AN`.
fn summary_from_totals(total: u64, star: u64, callable_subjects: u64) -> LocusAnSummary {
    debug_assert!(star <= total, "star alleles exceed AN");
    LocusAnSummary {
        an_non_star: total.saturating_sub(star),
        star_ac: star.min(total),
        an_total_with_star: total,
        callable_subjects,
    }
}

/// Precomputed Roaring ploidy masks for vectorized `O(containers)` `AN` and `*` evaluation.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LocusPloidyMasks {
    /// Every subject has ploidy `2` (standard autosome with no CNV/Flagger exceptions).
    UniformDiploid,
    /// Every subject has ploidy `1` (mitochondrial contig with no exceptions).
    UniformHaploid,
    /// Disjoint `ploidy == 1` and `ploidy == 2` bitmaps (`ploidy == 0` implicit as neither),
    /// plus optional `(subject, ploidy)` pairs for polysomic (`ploidy >= 3`) overrides.
    Masked {
        /// Subjects contributing `1` allele copy.
        haploid: Bitmap,
        /// Subjects contributing `2` allele copies.
        diploid: Bitmap,
        /// Disjoint subjects contributing `>= 3` allele copies.
        extra: Vec<(u16, u8)>,
    },
}

impl LocusPloidyMasks {
    /// Uniform diploid (`p = 2`) autosome fast path.
    #[must_use]
    pub const fn autosome() -> Self {
        Self::UniformDiploid
    }

    /// Uniform haploid (`p = 1`) mitochondrial fast path.
    #[must_use]
    pub const fn mitochondrial() -> Self {
        Self::UniformHaploid
    }

    /// Builds disjoint `haploid` (`p = 1`) and `diploid` (`p = 2`) masks (`diploid` wins on overlap).
    #[must_use]
    pub fn from_masks(mut haploid: Bitmap, diploid: Bitmap) -> Self {
        haploid.andnot_inplace(&diploid);
        Self::Masked {
            haploid,
            diploid,
            extra: Vec::new(),
        }
    }

    /// Builds locus ploidy masks from sex-karyotype bitmaps, PAR intervals, and `PloidyException`s.
    #[must_use]
    pub fn from_karyotypes(
        kind: ContigPloidyKind,
        pos_0based: u32,
        par: &ParIntervals,
        karyotypes: &[(SexKaryotype, &Bitmap)],
        exceptions: &[(LocalSubjectId, PloidyException)],
    ) -> Self {
        if exceptions.is_empty() {
            match kind {
                ContigPloidyKind::Autosome => return Self::UniformDiploid,
                ContigPloidyKind::Mitochondrial => return Self::UniformHaploid,
                ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => {}
            }
        }
        let mut haploid = Bitmap::new();
        let mut diploid = Bitmap::new();
        match kind {
            ContigPloidyKind::Autosome => diploid = Bitmap::from_range(0..STRIPE_WIDTH),
            ContigPloidyKind::Mitochondrial => haploid = Bitmap::from_range(0..STRIPE_WIDTH),
            ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => {
                for &(kt, members) in karyotypes {
                    match expected_ploidy(kt, kind, pos_0based, par) {
                        1 => haploid.or_inplace(members),
                        2 => diploid.or_inplace(members),
                        _ => {}
                    }
                }
                haploid.andnot_inplace(&diploid);
            }
        }
        for &(subject, exc) in exceptions {
            let raw = u32::from(subject.0);
            haploid.remove(raw);
            diploid.remove(raw);
            match exc {
                PloidyException::ZeroCopy => {}
                PloidyException::Haploid => {
                    haploid.add(raw);
                }
                PloidyException::Diploid => {
                    diploid.add(raw);
                }
            }
        }
        Self::Masked {
            haploid,
            diploid,
            extra: Vec::new(),
        }
    }

    /// Compiles an arbitrary per-subject ploidy oracle over `subjects` into reusable Roaring masks.
    #[must_use]
    pub fn from_fn(subjects: &Bitmap, ploidy: impl Fn(LocalSubjectId) -> u8) -> Self {
        let mut hap_ids = Vec::new();
        let mut dip_ids = Vec::new();
        let mut extra = Vec::new();
        for raw in subjects.iter() {
            let Ok(id) = u16::try_from(raw) else { continue };
            match ploidy(LocalSubjectId(id)) {
                0 => {}
                1 => hap_ids.push(raw),
                2 => dip_ids.push(raw),
                p => extra.push((id, p)),
            }
        }
        Self::Masked {
            haploid: Bitmap::of(&hap_ids),
            diploid: Bitmap::of(&dip_ids),
            extra,
        }
    }

    pub(super) fn sum_over(&self, callable: &Bitmap) -> u64 {
        match self {
            Self::UniformDiploid => callable.cardinality() * 2,
            Self::UniformHaploid => callable.cardinality(),
            Self::Masked {
                haploid,
                diploid,
                extra,
            } => {
                let mut total =
                    callable.and_cardinality(haploid) + 2 * callable.and_cardinality(diploid);
                for &(id, p) in extra {
                    if callable.contains(u32::from(id)) {
                        total += u64::from(p);
                    }
                }
                total
            }
        }
    }
}

/// Computes the joint `AN` / `*` summary at `offset` via vectorized Roaring `and_cardinality`
/// set intersections over `(callable, star_het, star_hom, ploidy_masks)`.
#[must_use]
pub fn locus_an_summary_masked(
    bsi: &ComplementBsiWindow,
    spanning: Option<&SpanningDeletionPlane>,
    offset: u16,
    min_band: CallabilityBand,
    active_mask: &Bitmap,
    ploidy_masks: &LocusPloidyMasks,
) -> LocusAnSummary {
    let callable = bsi.callable_bitmap_at(offset, min_band, active_mask);
    let callable_subjects = callable.cardinality();
    if callable_subjects == 0 {
        return LocusAnSummary::default();
    }

    let (total, star) = match ploidy_masks {
        LocusPloidyMasks::UniformDiploid => {
            let total = callable_subjects * 2;
            let star = spanning.map_or(0, |plane| {
                let (het, hom) = plane.star_at(offset);
                2 * callable.and_cardinality(&hom) + callable.and_cardinality(&het)
            });
            (total, star)
        }
        LocusPloidyMasks::UniformHaploid => {
            let total = callable_subjects;
            let star = spanning.map_or(0, |plane| {
                let (het, hom) = plane.star_at(offset);
                callable.and_cardinality(&hom) + callable.and_cardinality(&het)
            });
            (total, star)
        }
        LocusPloidyMasks::Masked {
            haploid,
            diploid,
            extra,
        } => {
            let mut total =
                callable.and_cardinality(haploid) + 2 * callable.and_cardinality(diploid);
            let mut star = 0_u64;
            if let Some(plane) = spanning {
                let (het, hom) = plane.star_at(offset);
                let has_hom = !hom.is_empty();
                let has_het = !het.is_empty();
                if has_hom || has_het {
                    let star_hom = if has_hom {
                        callable.and(&hom)
                    } else {
                        Bitmap::new()
                    };
                    let star_het = if has_het {
                        callable.and(&het)
                    } else {
                        Bitmap::new()
                    };
                    if has_hom {
                        star += star_hom.and_cardinality(haploid)
                            + 2 * star_hom.and_cardinality(diploid);
                    }
                    if has_het {
                        star +=
                            star_het.and_cardinality(haploid) + star_het.and_cardinality(diploid);
                    }
                    for &(id, p) in extra {
                        let raw = u32::from(id);
                        if callable.contains(raw) {
                            total += u64::from(p);
                            if star_hom.contains(raw) {
                                star += u64::from(p);
                            } else if star_het.contains(raw) {
                                star += 1;
                            }
                        }
                    }
                } else {
                    for &(id, p) in extra {
                        if callable.contains(u32::from(id)) {
                            total += u64::from(p);
                        }
                    }
                }
            } else {
                for &(id, p) in extra {
                    if callable.contains(u32::from(id)) {
                        total += u64::from(p);
                    }
                }
            }
            (total, star)
        }
    };

    summary_from_totals(total, star, callable_subjects)
}

/// Computes the joint `AN` / `*` summary at `offset` for one stripe window.
///
/// Intersects `callable` with `(star_het, star_hom)` using vectorized Roaring set operations
/// rather than per-subject `.contains()` probes. For zero-loop mask queries across multiple
/// offsets, prefer [`LocusPloidyMasks`] with [`locus_an_summary_masked`].
#[must_use]
pub fn locus_an_summary(
    bsi: &ComplementBsiWindow,
    spanning: Option<&SpanningDeletionPlane>,
    offset: u16,
    min_band: CallabilityBand,
    active_mask: &Bitmap,
    ploidy: impl Fn(LocalSubjectId) -> u8,
) -> LocusAnSummary {
    let callable = bsi.callable_bitmap_at(offset, min_band, active_mask);
    let callable_subjects = callable.cardinality();
    if callable_subjects == 0 {
        return LocusAnSummary::default();
    }
    let total: u64 = callable
        .iter()
        .filter_map(|raw| u16::try_from(raw).ok())
        .map(|id| u64::from(ploidy(LocalSubjectId(id))))
        .sum();
    let star = spanning.map_or(0, |plane| {
        let (het, hom) = plane.star_at(offset);
        let hom_star: u64 = if hom.is_empty() {
            0
        } else {
            callable
                .and(&hom)
                .iter()
                .filter_map(|raw| u16::try_from(raw).ok())
                .map(|id| u64::from(ploidy(LocalSubjectId(id))))
                .sum()
        };
        let het_star: u64 = if het.is_empty() {
            0
        } else {
            callable
                .and(&het)
                .iter()
                .filter_map(|raw| u16::try_from(raw).ok())
                .map(|id| u64::from(ploidy(LocalSubjectId(id))).min(1))
                .sum()
        };
        hom_star + het_star
    });
    summary_from_totals(total, star, callable_subjects)
}
