//! One sparse `(SubjectStripeId, ModalitySlot)` germline section of a `.wtl` Super-Tile.

use croaring::Bitmap;
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, CallabilityBand, ContigId, CoreError, LocalSubjectId, LogHeteroplasmy, ModalitySlot,
    PloidyException, SubjectStripeId, SubthresholdWitness, WindowId,
};

use crate::bitset::StripeBitset;
use crate::callability::CallabilityPlane;
use crate::cascade::ModalityCallabilityInputs;
use crate::planes::{SitePlane, decode_sites, encode_sites};
use crate::wirefmt::{
    check_local_bitmap, read_bitmap, read_count, read_uid, write_bitmap, write_count, write_uid,
};

/// Spanning-deletion (`*`) carriers at one locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StarEntry {
    /// Zero-based locus.
    pub pos_0based: u32,
    /// `*/x` carriers.
    pub star_het: Bitmap,
    /// `*/*` carriers.
    pub star_hom: Bitmap,
}

/// Sparse per-subject ploidy override over `[start, end)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PloidyExceptionEntry {
    /// Subject.
    pub local: LocalSubjectId,
    /// Zero-based inclusive start.
    pub start_0based: u32,
    /// Zero-based exclusive end.
    pub end_0based_excl: u32,
    /// Override.
    pub exception: PloidyException,
}

/// Sub-threshold `ALT` witness (`GT == 0/0`, `AD_alt >= 2` or `VAF >= 3%`) for one subject.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct WitnessEntry {
    /// Subject.
    pub local: LocalSubjectId,
    /// Witness record.
    pub witness: SubthresholdWitness,
}

/// Targeted-assay resolution pass mask at one probed locus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TargetedResolution {
    /// Zero-based probed locus.
    pub pos_0based: u32,
    /// Subjects whose probe resolved.
    pub resolved: Bitmap,
}

/// `chrM` heteroplasmy level for one subject and allele.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct HeteroplasmyEntry {
    /// Allele directory index.
    pub allele_idx: u32,
    /// Subject.
    pub local: LocalSubjectId,
    /// Log-scaled heteroplasmy.
    pub level: LogHeteroplasmy,
}

/// Germline section for one stripe and modality.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ModalitySection {
    /// Stripe.
    pub stripe: SubjectStripeId,
    /// Modality.
    pub modality: ModalitySlot,
    /// Window-clipped `AssayScope` intervals (`[start, end)`), filled by the builder.
    pub scope: Vec<(u32, u32)>,
    /// Window offsets failing technology mappability / site QC.
    pub site_qc_fail: Bitmap,
    /// `BSI` callability plane (also defines the assayed subjects).
    pub callability: CallabilityPlane,
    /// Common / Rare genotype planes.
    pub sites: Vec<SitePlane>,
    /// Spanning-deletion planes.
    pub stars: Vec<StarEntry>,
    /// Sparse ploidy exceptions.
    pub ploidy: Vec<PloidyExceptionEntry>,
    /// Sub-threshold witnesses.
    pub witnesses: Vec<WitnessEntry>,
    /// Targeted resolution masks.
    pub targeted: Vec<TargetedResolution>,
    /// Optional `chrM` heteroplasmy entries.
    pub heteroplasmy: Vec<HeteroplasmyEntry>,
}

fn ploidy_from_u8(value: u8) -> Result<PloidyException, CoreError> {
    match value {
        0 => Ok(PloidyException::ZeroCopy),
        1 => Ok(PloidyException::Haploid),
        2 => Ok(PloidyException::Diploid),
        other => Err(CoreError::Codec(format!(
            "invalid ploidy exception {other}"
        ))),
    }
}

impl ModalitySection {
    /// Creates an empty section around a callability plane.
    #[must_use]
    pub fn new(
        stripe: SubjectStripeId,
        modality: ModalitySlot,
        callability: CallabilityPlane,
    ) -> Self {
        Self {
            stripe,
            modality,
            scope: Vec::new(),
            site_qc_fail: Bitmap::new(),
            callability,
            sites: Vec::new(),
            stars: Vec::new(),
            ploidy: Vec::new(),
            witnesses: Vec::new(),
            targeted: Vec::new(),
            heteroplasmy: Vec::new(),
        }
    }

    /// Returns `true` if the clipped `AssayScope` covers `pos_0based`.
    #[must_use]
    pub fn scope_contains(&self, pos_0based: u32) -> bool {
        self.scope
            .iter()
            .any(|&(s, e)| pos_0based >= s && pos_0based < e)
    }

    /// Site plane for `allele_idx`.
    #[must_use]
    pub fn site(&self, allele_idx: u32) -> Option<&SitePlane> {
        self.sites.iter().find(|s| s.allele_idx() == allele_idx)
    }

    /// Populates `out` in place with cascade inputs for `allele_idx` at `pos_0based`.
    ///
    /// Expects `out` to start freshly initialized for `self.modality`.
    ///
    /// # Errors
    /// Propagates bitmap conversion or position errors.
    pub fn populate_inputs_at(
        &self,
        allele_idx: u32,
        pos_0based: u32,
        min_band: CallabilityBand,
        out: &mut ModalityCallabilityInputs,
    ) -> Result<(), CoreError> {
        out.modality = self.modality;
        if !self.scope_contains(pos_0based) {
            return Ok(());
        }
        let window = self.callability.window();
        let offset = u64::from(pos_0based).saturating_sub(window.start_pos_0based());
        let offset = u32::try_from(offset).unwrap_or(u32::MAX);
        out.assay_scope_mask
            .fill_from_roaring(self.callability.active())?;
        self.callability
            .fill_ref_pass_mask(pos_0based, min_band, &mut out.sample_ref_pass_mask)?;
        out.tech_mappability_and_site_pass = !self.site_qc_fail.contains(offset);
        if let Some(t) = self.targeted.iter().find(|t| t.pos_0based == pos_0based) {
            let mut mask = StripeBitset::new();
            mask.fill_from_roaring(&t.resolved)?;
            out.is_targeted_resolution_pass = Some(mask);
        }
        if let Some(site) = self.site(allele_idx) {
            out.hom_alt_carriers.fill_from_roaring(site.hom_alt())?;
            out.het_carriers.fill_from_roaring(&site.het())?;
        }
        if let Some(star) = self.stars.iter().find(|s| s.pos_0based == pos_0based) {
            out.star_het.fill_from_roaring(&star.star_het)?;
            out.star_hom.fill_from_roaring(&star.star_hom)?;
        }
        for p in self
            .ploidy
            .iter()
            .filter(|p| pos_0based >= p.start_0based && pos_0based < p.end_0based_excl)
        {
            match p.exception {
                PloidyException::ZeroCopy => out.ploidy_zero.set(p.local),
                PloidyException::Haploid => out.ploidy_haploid.set(p.local),
                PloidyException::Diploid => out.ploidy_diploid.set(p.local),
            }
        }
        Ok(())
    }

    /// Builds cascade inputs for `allele_idx` at `pos_0based`.
    ///
    /// # Errors
    /// Propagates bitmap conversion or position errors.
    pub fn inputs_at(
        &self,
        allele_idx: u32,
        pos_0based: u32,
        min_band: CallabilityBand,
    ) -> Result<ModalityCallabilityInputs, CoreError> {
        let mut inputs = ModalityCallabilityInputs::new(self.modality);
        self.populate_inputs_at(allele_idx, pos_0based, min_band, &mut inputs)?;
        Ok(inputs)
    }

    /// Appends the section wire form (heteroplasmy only when `with_heteroplasmy`).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads.
    pub fn encode_into(
        &self,
        w: &mut WireWriter,
        with_heteroplasmy: bool,
    ) -> Result<(), CoreError> {
        w.write_u32(self.stripe.0);
        w.write_u8(self.modality.as_u8());
        write_count(w, self.scope.len(), "scope count")?;
        for &(s, e) in &self.scope {
            w.write_u32(s);
            w.write_u32(e);
        }
        write_bitmap(w, &self.site_qc_fail)?;
        self.callability.encode_into(w)?;
        encode_sites(&self.sites, w)?;
        write_count(w, self.stars.len(), "star count")?;
        for star in &self.stars {
            w.write_u32(star.pos_0based);
            write_bitmap(w, &star.star_het)?;
            write_bitmap(w, &star.star_hom)?;
        }
        write_count(w, self.ploidy.len(), "ploidy exception count")?;
        for p in &self.ploidy {
            w.write_u16(p.local.0);
            w.write_u32(p.start_0based);
            w.write_u32(p.end_0based_excl);
            w.write_u8(p.exception.copy_count());
        }
        self.encode_witnesses(w)?;
        write_count(w, self.targeted.len(), "targeted count")?;
        for t in &self.targeted {
            w.write_u32(t.pos_0based);
            write_bitmap(w, &t.resolved)?;
        }
        if with_heteroplasmy {
            write_count(w, self.heteroplasmy.len(), "heteroplasmy count")?;
            for h in &self.heteroplasmy {
                w.write_u32(h.allele_idx);
                w.write_u16(h.local.0);
                w.write_u8(h.level.0);
            }
        }
        Ok(())
    }

    fn encode_witnesses(&self, w: &mut WireWriter) -> Result<(), CoreError> {
        write_count(w, self.witnesses.len(), "witness count")?;
        for entry in &self.witnesses {
            let wit = &entry.witness;
            w.write_u16(entry.local.0);
            write_uid(w, wit.allele_uid);
            w.write_u16(wit.contig.0);
            w.write_u32(wit.pos_0based);
            w.write_u16(wit.ad_alt);
            w.write_u16(wit.dp);
            w.write_u16(wit.vaf_bps);
        }
        Ok(())
    }

    fn decode_witnesses(cur: &mut WireCursor<'_>) -> Result<Vec<WitnessEntry>, CoreError> {
        let count = read_count(cur, 78, "witness count")?;
        let mut out = Vec::with_capacity(count);
        for _ in 0..count {
            let local = LocalSubjectId(cur.read_u16()?);
            let allele_uid: AlleleUid = read_uid(cur)?;
            let witness = SubthresholdWitness {
                allele_uid,
                contig: ContigId(cur.read_u16()?),
                pos_0based: cur.read_u32()?,
                ad_alt: cur.read_u16()?,
                dp: cur.read_u16()?,
                vaf_bps: cur.read_u16()?,
            };
            out.push(WitnessEntry { local, witness });
        }
        Ok(out)
    }

    /// Decodes a section written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns wire or validation errors.
    pub fn decode_from(
        cur: &mut WireCursor<'_>,
        with_heteroplasmy: bool,
    ) -> Result<Self, CoreError> {
        let stripe = SubjectStripeId(cur.read_u32()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let scope_count = read_count(cur, 8, "scope count")?;
        let scope = (0..scope_count)
            .map(|_| Ok((cur.read_u32()?, cur.read_u32()?)))
            .collect::<Result<Vec<_>, CoreError>>()?;
        let site_qc_fail = read_bitmap(cur)?;
        let callability = CallabilityPlane::decode_from(cur)?;
        let mut section = Self::new(stripe, modality, callability);
        section.scope = scope;
        section.site_qc_fail = site_qc_fail;
        section.sites = decode_sites(cur)?;
        let star_count = read_count(cur, 12, "star count")?;
        for _ in 0..star_count {
            let pos_0based = cur.read_u32()?;
            let star_het = read_bitmap(cur)?;
            let star_hom = read_bitmap(cur)?;
            check_local_bitmap(&star_het, "star_het")?;
            check_local_bitmap(&star_hom, "star_hom")?;
            section.stars.push(StarEntry {
                pos_0based,
                star_het,
                star_hom,
            });
        }
        let ploidy_count = read_count(cur, 11, "ploidy exception count")?;
        for _ in 0..ploidy_count {
            section.ploidy.push(PloidyExceptionEntry {
                local: LocalSubjectId(cur.read_u16()?),
                start_0based: cur.read_u32()?,
                end_0based_excl: cur.read_u32()?,
                exception: ploidy_from_u8(cur.read_u8()?)?,
            });
        }
        section.witnesses = Self::decode_witnesses(cur)?;
        let targeted_count = read_count(cur, 8, "targeted count")?;
        for _ in 0..targeted_count {
            let pos_0based = cur.read_u32()?;
            let resolved = read_bitmap(cur)?;
            check_local_bitmap(&resolved, "targeted resolution")?;
            section.targeted.push(TargetedResolution {
                pos_0based,
                resolved,
            });
        }
        if with_heteroplasmy {
            let count = read_count(cur, 7, "heteroplasmy count")?;
            for _ in 0..count {
                section.heteroplasmy.push(HeteroplasmyEntry {
                    allele_idx: cur.read_u32()?,
                    local: LocalSubjectId(cur.read_u16()?),
                    level: LogHeteroplasmy(cur.read_u8()?),
                });
            }
        }
        Ok(section)
    }

    /// Validates internal consistency against the host `window` and allele count.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::InvalidInterval`] on violations.
    pub fn validate(&self, window: WindowId, allele_count: usize) -> Result<(), CoreError> {
        if self.callability.window() != window {
            return Err(CoreError::Codec(
                "callability plane window mismatch".to_owned(),
            ));
        }
        let in_range = |idx: u32| usize::try_from(idx).is_ok_and(|i| i < allele_count);
        if let Some(site) = self.sites.iter().find(|s| !in_range(s.allele_idx())) {
            return Err(CoreError::Codec(format!(
                "site references unknown allele {}",
                site.allele_idx()
            )));
        }
        if self.heteroplasmy.iter().any(|h| !in_range(h.allele_idx)) {
            return Err(CoreError::Codec(
                "heteroplasmy references unknown allele".to_owned(),
            ));
        }
        let mut idxs: Vec<u32> = self.sites.iter().map(SitePlane::allele_idx).collect();
        idxs.sort_unstable();
        if idxs.windows(2).any(|p| matches!(p, [a, b] if a == b)) {
            return Err(CoreError::Codec(
                "duplicate site plane for allele".to_owned(),
            ));
        }
        if let Some(max) = self.site_qc_fail.maximum()
            && max > u32::from(u16::MAX)
        {
            return Err(CoreError::Codec("site QC offset beyond window".to_owned()));
        }
        if let Some(p) = self
            .ploidy
            .iter()
            .find(|p| p.end_0based_excl <= p.start_0based)
        {
            return Err(CoreError::InvalidInterval {
                start: p.start_0based,
                end: p.end_0based_excl,
            });
        }
        Ok(())
    }
}
