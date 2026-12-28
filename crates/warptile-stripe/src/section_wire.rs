//! Wire codec, compact `allele_idx: u32` [`WitnessPlane`] serialization, and lazy zero-copy
//! section extraction for [`ModalitySection`].

use std::collections::HashSet;

use croaring::{Bitmap, Portable};
use warptile_codec::{SpanningDeletionPlane, WitnessEntry as CodecWitnessEntry, WitnessPlane};
use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleUid, AlleleUidHashMap, CallabilityBand, ContigId, CoreError, LocalSubjectId,
    LogHeteroplasmy, ModalitySlot, PloidyException, SubjectStripeId, SubthresholdWitness, WindowId,
};

use crate::bitset::StripeBitset;
use crate::callability::{CallabilityPlane, decode_lazy_callability_at};
use crate::planes::{
    DecodedHaplotypes, Haplotypes, decode_sites, encode_sites, lookup_site_carriers_in_wire,
};
use crate::ploidy_wire::{PloidyItem, add_own_record, read_ploidy, write_ploidy};
use crate::section::{
    HeteroplasmyEntry, ModalitySection, SparseSectionScratch, StarEntry, TargetedResolution,
    WitnessEntry,
};
use crate::section_phase::SectionPhase;
use crate::wirefmt::{
    check_local_bitmap, expect_eof, len_u32, read_bitmap, read_bool, read_count, read_uid,
    to_usize, write_bitmap, write_count, write_uid,
};

/// Restricts what is decoded of a section.
pub(crate) struct SectionPart<'a> {
    /// Ascending. The callability holds only here.
    pub(crate) positions: &'a [u32],
    /// Ascending. Other sites can be missing.
    pub(crate) alleles: Option<&'a [u32]>,
}

impl ModalitySection {
    /// Appends the section wire form (heteroplasmy only when `with_heteroplasmy`).
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] on oversized payloads, and [`CoreError::Codec`] for
    /// a section with phase, which only a tile can store.
    pub fn encode_into(
        &self,
        w: &mut WireWriter,
        with_heteroplasmy: bool,
    ) -> Result<(), CoreError> {
        if self.phase != SectionPhase::Unknown {
            return Err(CoreError::Codec(
                "the plain section form has no phase".to_owned(),
            ));
        }
        self.encode_with_alleles(w, with_heteroplasmy, None)
    }

    pub(crate) fn encode_with_alleles_subtoc(
        &self,
        w: &mut WireWriter,
        with_heteroplasmy: bool,
        allele_map: Option<&AlleleUidHashMap<(u32, u32)>>,
    ) -> Result<(), CoreError> {
        let mut body = WireWriter::new();
        body.write_u32(self.stripe.0);
        body.write_u8(self.modality.as_u8());
        write_count(&mut body, self.scope.len(), "scope count")?;
        for &(s, e) in &self.scope {
            body.write_u32(s);
            body.write_u32(e);
        }
        write_bitmap(&mut body, &self.site_qc_fail)?;
        write_count(&mut body, self.targeted.len(), "targeted count")?;
        for t in &self.targeted {
            body.write_u32(t.pos_0based);
            write_bitmap(&mut body, &t.resolved)?;
        }

        let subtoc_len = crate::range_read::SECTION_SUBTOC_LEN;
        let callability_off = len_u32(subtoc_len + body.len(), "WSEC callability_off")?;
        let none = Bitmap::new();
        let haplotypes = self.haplotypes(&none);
        // The parts of a large section take about equally long. They are independent of each other.
        let encode_cal = || {
            let mut part = WireWriter::new();
            self.callability.encode_into(&mut part).map(|()| part)
        };
        let encode_sites_part = || {
            let mut part = WireWriter::new();
            let active = self.callability.active();
            encode_sites(&self.sites, active, &haplotypes, &mut part).map(|()| part)
        };
        let encode_phase_part = || {
            let mut part = WireWriter::new();
            self.encode_phase(&haplotypes, &mut part).map(|()| part)
        };
        let (callability, (sites, phase)) = if rayon::current_thread_index().is_none() {
            rayon::join(encode_cal, || {
                rayon::join(encode_sites_part, encode_phase_part)
            })
        } else {
            (encode_cal(), (encode_sites_part(), encode_phase_part()))
        };
        let (callability, sites, phase) = (callability?, sites?, phase?);
        let cal_start = body.len();
        body.write_raw(callability.as_slice());
        let callability_len = len_u32(body.len() - cal_start, "WSEC callability_len")?;

        let sites_off = len_u32(subtoc_len + body.len(), "WSEC sites_off")?;
        let sites_start = body.len();
        body.write_bytes_u32(sites.as_slice())?;
        let sites_len = len_u32(body.len() - sites_start, "WSEC sites_len")?;

        let tail_off = len_u32(subtoc_len + body.len(), "WSEC tail_off")?;
        let tail_start = body.len();
        let sdp_bytes = self.spanning_deletions.encode_wire()?;
        body.write_bytes_u32(&sdp_bytes)?;
        write_count(&mut body, self.stars.len(), "star count")?;
        for star in &self.stars {
            body.write_u32(star.pos_0based);
            write_bitmap(&mut body, &star.star_het)?;
            write_bitmap(&mut body, &star.star_hom)?;
        }
        write_ploidy(&mut body, &self.ploidy, &self.star_ploidy, &self.own_calls)?;
        self.encode_witnesses(&mut body, allele_map)?;
        if with_heteroplasmy {
            write_count(&mut body, self.heteroplasmy.len(), "heteroplasmy count")?;
            for h in &self.heteroplasmy {
                body.write_u32(h.allele_idx);
                body.write_u16(h.local.0);
                body.write_u8(h.level.0);
            }
        }
        let tail_len = len_u32(body.len() - tail_start, "WSEC tail_len")?;

        let subtoc = crate::range_read::SectionSubToc {
            version: crate::range_read::SECTION_SUBTOC_VERSION,
            callability_off,
            callability_len,
            sites_off,
            sites_len,
            tail_off,
            tail_len,
        };
        w.write_raw(&subtoc.encode());
        w.write_raw(body.as_slice());
        w.write_raw(phase.as_slice());
        Ok(())
    }

    pub(crate) fn encode_with_alleles(
        &self,
        w: &mut WireWriter,
        with_heteroplasmy: bool,
        allele_map: Option<&AlleleUidHashMap<(u32, u32)>>,
    ) -> Result<(), CoreError> {
        w.write_u32(self.stripe.0);
        w.write_u8(self.modality.as_u8());
        write_count(w, self.scope.len(), "scope count")?;
        for &(s, e) in &self.scope {
            w.write_u32(s);
            w.write_u32(e);
        }
        write_bitmap(w, &self.site_qc_fail)?;
        write_count(w, self.targeted.len(), "targeted count")?;
        for t in &self.targeted {
            w.write_u32(t.pos_0based);
            write_bitmap(w, &t.resolved)?;
        }
        self.callability.encode_into(w)?;

        let mut sites_w = WireWriter::new();
        let active = self.callability.active();
        encode_sites(&self.sites, active, &Haplotypes::new(), &mut sites_w)?;
        w.write_bytes_u32(sites_w.as_slice())?;

        let sdp_bytes = self.spanning_deletions.encode_wire()?;
        w.write_bytes_u32(&sdp_bytes)?;
        write_count(w, self.stars.len(), "star count")?;
        for star in &self.stars {
            w.write_u32(star.pos_0based);
            write_bitmap(w, &star.star_het)?;
            write_bitmap(w, &star.star_hom)?;
        }
        write_ploidy(w, &self.ploidy, &self.star_ploidy, &self.own_calls)?;
        self.encode_witnesses(w, allele_map)?;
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

    fn encode_witnesses(
        &self,
        w: &mut WireWriter,
        allele_map: Option<&AlleleUidHashMap<(u32, u32)>>,
    ) -> Result<(), CoreError> {
        let host_contig = self.callability.window().contig;
        let mut compact: Vec<(usize, CodecWitnessEntry)> = Vec::new();
        let mut fallback: Vec<(usize, &WitnessEntry)> = Vec::new();
        let mut seen_keys: HashSet<(u32, LocalSubjectId)> = HashSet::new();

        for (pos_idx, entry) in self.witnesses.iter().enumerate() {
            let wit = &entry.witness;
            if let Some(map) = allele_map
                && let Some(&(allele_idx, tile_pos)) = map.get(&wit.allele_uid)
                && wit.contig == host_contig
                && wit.pos_0based == tile_pos
                && wit.vaf_bps <= warptile_codec::VAF_BPS_SCALE
                && SubthresholdWitness::qualifies(wit.ad_alt, wit.vaf_bps)
                && seen_keys.insert((allele_idx, entry.local))
            {
                compact.push((
                    pos_idx,
                    CodecWitnessEntry {
                        site_key: allele_idx,
                        subject: entry.local,
                        ad_alt: wit.ad_alt,
                        dp: wit.dp,
                        vaf_bps: wit.vaf_bps,
                    },
                ));
            } else {
                fallback.push((pos_idx, entry));
            }
        }

        let is_canonical_compact = fallback.is_empty()
            && compact.windows(2).all(|pair| {
                matches!(
                    pair,
                    [(_, a), (_, b)] if (a.site_key, a.subject) < (b.site_key, b.subject)
                )
            });

        w.write_u8(u8::from(is_canonical_compact));
        if compact.is_empty() {
            w.write_bytes_u32(&[])?;
        } else {
            let plane = WitnessPlane::build(compact.iter().map(|(_, c)| *c))?;
            w.write_bytes_u32(&plane.encode_wire()?)?;
        }
        write_count(w, fallback.len(), "fallback witness count")?;
        for (_, entry) in &fallback {
            let wit = &entry.witness;
            w.write_u16(entry.local.0);
            write_uid(w, wit.allele_uid);
            w.write_u16(wit.contig.0);
            w.write_u32(wit.pos_0based);
            w.write_u16(wit.ad_alt);
            w.write_u16(wit.dp);
            w.write_u16(wit.vaf_bps);
        }
        if !is_canonical_compact {
            let mut sorted_compact = compact;
            sorted_compact.sort_by_key(|(_, c)| (c.site_key, c.subject));
            for (orig_idx, _) in sorted_compact {
                w.write_u32(len_u32(orig_idx, "witness rank")?);
            }
            for (orig_idx, _) in fallback {
                w.write_u32(len_u32(orig_idx, "witness rank")?);
            }
        }
        Ok(())
    }

    fn decode_witnesses<F>(
        cur: &mut WireCursor<'_>,
        host_contig: ContigId,
        mut resolve_allele: F,
    ) -> Result<Vec<WitnessEntry>, CoreError>
    where
        F: FnMut(u32) -> Option<(AlleleUid, u32)>,
    {
        let is_canonical = read_bool(cur)?;
        let plane_bytes = cur.read_bytes_u32()?;
        let mut decoded_compact: Vec<WitnessEntry> = Vec::new();
        if !plane_bytes.is_empty() {
            let plane = WitnessPlane::decode_wire(plane_bytes)?;
            decoded_compact.reserve(plane.len());
            for c in plane.entries() {
                let (allele_uid, pos_0based) = resolve_allele(c.site_key).ok_or_else(|| {
                    CoreError::Codec(format!(
                        "witness references unknown allele_idx {}",
                        c.site_key
                    ))
                })?;
                decoded_compact.push(WitnessEntry {
                    local: c.subject,
                    witness: SubthresholdWitness {
                        allele_uid,
                        contig: host_contig,
                        pos_0based,
                        ad_alt: c.ad_alt,
                        dp: c.dp,
                        vaf_bps: c.vaf_bps,
                    },
                });
            }
        }
        let fb_count = read_count(cur, 78, "fallback witness count")?;
        let mut decoded_fb: Vec<WitnessEntry> = Vec::with_capacity(fb_count);
        for _ in 0..fb_count {
            let local = LocalSubjectId(cur.read_u16()?);
            let allele_uid = read_uid(cur)?;
            let witness = SubthresholdWitness {
                allele_uid,
                contig: ContigId(cur.read_u16()?),
                pos_0based: cur.read_u32()?,
                ad_alt: cur.read_u16()?,
                dp: cur.read_u16()?,
                vaf_bps: cur.read_u16()?,
            };
            decoded_fb.push(WitnessEntry { local, witness });
        }
        if is_canonical {
            if !decoded_fb.is_empty() {
                return Err(CoreError::Codec(
                    "canonical witness flag set with non-empty fallback".to_owned(),
                ));
            }
            return Ok(decoded_compact);
        }
        let total = decoded_compact.len().saturating_add(decoded_fb.len());
        let mut slots: Vec<Option<WitnessEntry>> = vec![None; total];
        for item in decoded_compact.into_iter().chain(decoded_fb) {
            let dst_idx = to_usize(cur.read_u32()?, "witness rank")?;
            let slot = slots
                .get_mut(dst_idx)
                .ok_or_else(|| CoreError::Codec("witness rank out of bounds".to_owned()))?;
            if slot.is_some() {
                return Err(CoreError::Codec("duplicate witness rank".to_owned()));
            }
            *slot = Some(item);
        }
        slots
            .into_iter()
            .collect::<Option<Vec<_>>>()
            .ok_or_else(|| CoreError::Codec("incomplete witness permutation".to_owned()))
    }

    /// Decodes a section written by [`Self::encode_into`].
    ///
    /// # Errors
    /// Returns wire or validation errors.
    pub fn decode_from(
        cur: &mut WireCursor<'_>,
        with_heteroplasmy: bool,
    ) -> Result<Self, CoreError> {
        Self::decode_with_alleles(cur, with_heteroplasmy, None, |_| None)
            .map(|(section, _)| section)
    }

    pub(crate) fn decode_with_alleles<F>(
        cur: &mut WireCursor<'_>,
        with_heteroplasmy: bool,
        part: Option<&SectionPart<'_>>,
        resolve_allele: F,
    ) -> Result<(Self, DecodedHaplotypes), CoreError>
    where
        F: FnMut(u32) -> Option<(AlleleUid, u32)>,
    {
        let stripe = SubjectStripeId(cur.read_u32()?);
        let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
        let scope_count = read_count(cur, 8, "scope count")?;
        let scope = (0..scope_count)
            .map(|_| Ok((cur.read_u32()?, cur.read_u32()?)))
            .collect::<Result<Vec<_>, CoreError>>()?;
        let site_qc_fail = read_bitmap(cur)?;
        let targeted_count = read_count(cur, 8, "targeted count")?;
        let mut targeted = Vec::with_capacity(targeted_count);
        for _ in 0..targeted_count {
            let pos_0based = cur.read_u32()?;
            let resolved = read_bitmap(cur)?;
            check_local_bitmap(&resolved, "targeted resolution")?;
            targeted.push(TargetedResolution {
                pos_0based,
                resolved,
            });
        }
        let callability = match part {
            Some(part) => CallabilityPlane::decode_at(cur, part.positions)?,
            None => CallabilityPlane::decode_from(cur)?,
        };
        let host_contig = callability.window().contig;
        let mut section = Self::new(stripe, modality, callability);
        section.scope = scope;
        section.site_qc_fail = site_qc_fail;
        section.targeted = targeted;

        let mut sites_cur = WireCursor::new(cur.read_bytes_u32()?);
        let (sites, haplotypes) = decode_sites(&mut sites_cur, part.and_then(|p| p.alleles))?;
        section.sites = sites;
        expect_eof(&sites_cur, "ModalitySection sites")?;

        let sdp_raw = cur.read_bytes_u32()?;
        section.spanning_deletions = SpanningDeletionPlane::decode_wire(sdp_raw)?;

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
        read_ploidy(cur, |item| match item {
            PloidyItem::All(entry) => section.ploidy.push(entry),
            PloidyItem::InferredStar(entry) => section.star_ploidy.push(entry),
            PloidyItem::OwnRecord {
                allele_idx,
                single,
                subjects,
            } => add_own_record(&mut section.own_calls, allele_idx, single, &subjects),
        })?;
        section.witnesses = Self::decode_witnesses(cur, host_contig, resolve_allele)?;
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
        Ok((section, haplotypes))
    }
}

/// Zero-copy lazy extraction of one `(stripe, modality)` section's cascade inputs at
/// `(allele_idx, pos_0based)` directly from its `.wtl` wire slice.
pub(crate) fn decode_sparse_inputs_from_wire(
    section_bytes: &[u8],
    expected_stripe: SubjectStripeId,
    expected_window: WindowId,
    allele_idx: u32,
    pos_0based: u32,
    min_band: CallabilityBand,
    out: &mut SparseSectionScratch,
) -> Result<(), CoreError> {
    let mut cur = WireCursor::new(section_bytes);
    let stripe = SubjectStripeId(cur.read_u32()?);
    if stripe != expected_stripe {
        return Err(CoreError::Codec(
            "section directory stripe mismatch".to_owned(),
        ));
    }
    let modality = ModalitySlot::from_u8(cur.read_u8()?)?;
    *out = SparseSectionScratch {
        modality: Some(modality),
        tech_pass: true,
        ..SparseSectionScratch::default()
    };

    let scope_count = read_count(&mut cur, 8, "scope count")?;
    let mut in_scope = false;
    for _ in 0..scope_count {
        let s = cur.read_u32()?;
        let e = cur.read_u32()?;
        if pos_0based >= s && pos_0based < e {
            in_scope = true;
        }
    }
    if !in_scope {
        return Ok(());
    }

    let offset = u64::from(pos_0based).saturating_sub(expected_window.start_pos_0based());
    let offset_u32 = u32::try_from(offset).unwrap_or(u32::MAX);

    let qc_raw = cur.read_bytes_u32()?;
    if qc_raw.is_empty() {
        return Err(CoreError::Codec(
            "empty portable Roaring payload".to_owned(),
        ));
    }
    if qc_raw != crate::callability::EMPTY_PORTABLE_ROARING {
        let site_qc_fail = Bitmap::try_deserialize::<Portable>(qc_raw)
            .ok_or_else(|| CoreError::Codec("corrupt portable Roaring bitmap".to_owned()))?;
        if site_qc_fail.contains(offset_u32) {
            out.tech_pass = false;
            return Ok(());
        }
    }

    let targeted_count = read_count(&mut cur, 8, "targeted count")?;
    for _ in 0..targeted_count {
        let t_pos = cur.read_u32()?;
        let raw_bmp = cur.read_bytes_u32()?;
        if t_pos == pos_0based {
            let resolved = Bitmap::try_deserialize::<Portable>(raw_bmp)
                .ok_or_else(|| CoreError::Codec("corrupt targeted Roaring bitmap".to_owned()))?;
            check_local_bitmap(&resolved, "targeted resolution")?;
            let mut mask = Box::new(StripeBitset::new());
            mask.fill_from_roaring(&resolved)?;
            out.targeted_res = Some(mask);
        }
    }
    if modality.is_targeted() && out.targeted_res.is_none() {
        return Ok(());
    }

    decode_wire_callability(&mut cur, expected_window, pos_0based, min_band, out)?;

    let sites_slice = cur.read_bytes_u32()?;
    let mut sites_cur = WireCursor::new(sites_slice);
    let mut het = Box::new(StripeBitset::new());
    let mut hom = Box::new(StripeBitset::new());
    if lookup_site_carriers_in_wire(&mut sites_cur, allele_idx, &mut het, &mut hom)? {
        if !het.is_empty() {
            out.het = Some(het);
        }
        if !hom.is_empty() {
            out.hom = Some(hom);
        }
    }

    decode_wire_stars_and_ploidy(&mut cur, offset_u32, (allele_idx, pos_0based), out)
}

fn decode_wire_callability(
    cur: &mut WireCursor<'_>,
    window: WindowId,
    pos: u32,
    min_band: CallabilityBand,
    out: &mut SparseSectionScratch,
) -> Result<(), CoreError> {
    let (mut scope, mut ref_pass, mut called) = (
        Box::new(StripeBitset::new()),
        Box::new(StripeBitset::new()),
        Box::new(StripeBitset::new()),
    );
    let low = CallabilityBand::Band1Low;
    match min_band {
        CallabilityBand::Band0Uncallable => {
            decode_lazy_callability_at(cur, window, pos, low, &mut scope, &mut called)?;
            ref_pass.clone_from(&scope);
        }
        CallabilityBand::Band1Low => {
            decode_lazy_callability_at(cur, window, pos, low, &mut scope, &mut ref_pass)?;
            called.clone_from(&ref_pass);
        }
        CallabilityBand::Band2Medium | CallabilityBand::Band3HighPass => {
            decode_lazy_callability_at(
                &mut cur.clone(),
                window,
                pos,
                low,
                &mut scope,
                &mut called,
            )?;
            scope.clear_all();
            decode_lazy_callability_at(cur, window, pos, min_band, &mut scope, &mut ref_pass)?;
        }
    }
    out.called = Some(called);
    out.scope_mask = Some(scope);
    out.ref_pass_mask = Some(ref_pass);
    Ok(())
}

pub(crate) fn decode_wire_stars_and_ploidy(
    cur: &mut WireCursor<'_>,
    offset_u32: u32,
    (target, pos_0based): (u32, u32),
    out: &mut SparseSectionScratch,
) -> Result<(), CoreError> {
    let sdp_raw = cur.read_bytes_u32()?;
    if !sdp_raw.is_empty()
        && let Ok(off16) = u16::try_from(offset_u32)
    {
        let sdp = SpanningDeletionPlane::decode_wire(sdp_raw)?;
        let (s_het, s_hom) = sdp.star_at(off16);
        out.set_inferred_stars(&s_het, &s_hom)?;
    }

    let star_count = read_count(cur, 12, "star count")?;
    for _ in 0..star_count {
        let s_pos = cur.read_u32()?;
        let het_raw = cur.read_bytes_u32()?;
        let hom_raw = cur.read_bytes_u32()?;
        if s_pos == pos_0based {
            let s_het = Bitmap::try_deserialize::<Portable>(het_raw)
                .ok_or_else(|| CoreError::Codec("corrupt star_het bitmap".to_owned()))?;
            let s_hom = Bitmap::try_deserialize::<Portable>(hom_raw)
                .ok_or_else(|| CoreError::Codec("corrupt star_hom bitmap".to_owned()))?;
            if !s_het.is_empty() {
                out.star_het
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .or_from_roaring(&s_het)?;
            }
            if !s_hom.is_empty() {
                out.star_hom
                    .get_or_insert_with(|| Box::new(StripeBitset::new()))
                    .or_from_roaring(&s_hom)?;
            }
        }
    }

    let mut own = Vec::new();
    read_ploidy(cur, |item| {
        let p = match item {
            PloidyItem::All(p) => p,
            PloidyItem::OwnRecord {
                allele_idx,
                single,
                subjects,
            } if allele_idx == target => {
                return add_own_record(&mut own, allele_idx, single, &subjects);
            }
            _ => return,
        };
        if pos_0based < p.start_0based || pos_0based >= p.end_0based_excl {
            return;
        }
        out.has_ploidy_exc = true;
        let plane = match p.exception {
            PloidyException::ZeroCopy => &mut out.ploidy_zero,
            PloidyException::Haploid => &mut out.ploidy_haploid,
            PloidyException::Diploid => &mut out.ploidy_diploid,
        };
        plane
            .get_or_insert_with(|| Box::new(StripeBitset::new()))
            .set(p.local);
    })?;
    own.iter().try_for_each(|o| o.apply_sparse(out))
}
