//! Conversion of one sample's call at one site into capsule records, reference blocks, spanning
//! deletions, and sub-threshold witnesses.

use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, CallabilityBand, CapsuleVariantRecord, ContigPloidyKind,
    CoreError, ExtTagValue, GenotypeCall, LocusAnchor, LogHeteroplasmy, LogMicroVaf, PartitionKind,
    PloidyException, RefBlockAttrs, ReferenceBlockInterval,
};

use super::VcfIngestOptions;
use super::bulk_runs::{BlockMerge, CallabilityRun, RefEvidence};
use super::fields::{SampleFields, SiteProjection, fraction_for_alt};
use super::notes::SvCallMetric;
use super::own_calls::OwnCall;
use super::site::{PrecomputedAlt, SiteContext};
use super::sv::{build_witness, compute_spanning_deletion, compute_vaf_bps};
use crate::vcf_tags::{TAG_GVCF_ALT, TAG_LINE_ID, TAG_ORIG_REF, TAG_SOURCE_ALLELE, TAG_SYM_ALT};

/// Destination of one sample's converted calls.
pub(super) struct SampleSink<'a> {
    pub(super) capsule: &'a mut WarpCapsuleData,
    pub(super) run: &'a mut CallabilityRun,
}

/// How calls are stored.
#[derive(Clone, Copy)]
pub(super) struct EmitMode<'a> {
    pub(super) options: &'a VcfIngestOptions,
    /// Store plain hom-ref calls as reference blocks instead of per-site records.
    pub(super) collapse_hom_ref: bool,
    /// Alleles of the line whose record the sample needs, whatever it calls.
    pub(super) kept: &'a [OwnCall],
}

/// Number of called copies when the genotype must override the karyotype-derived ploidy.
///
/// # Errors
/// Returns [`CoreError::Codec`] for more than two called copies, which a tile cannot represent.
pub(super) fn ploidy_override(
    site: &SiteContext,
    called: u8,
) -> Result<Option<PloidyException>, CoreError> {
    ploidy_exception(site.contig_kind, called)
}

/// Same as [`ploidy_override`] for a contig of the ploidy `kind`.
pub(crate) fn ploidy_exception(
    kind: ContigPloidyKind,
    called: u8,
) -> Result<Option<PloidyException>, CoreError> {
    let exception = match called {
        0 => return Ok(None),
        1 => PloidyException::Haploid,
        2 => PloidyException::Diploid,
        n => {
            return Err(CoreError::Codec(format!(
                "genotype calls {n} alleles; ploidy above 2 is not supported"
            )));
        }
    };
    let implied = match kind {
        ContigPloidyKind::Autosome => called == 2,
        ContigPloidyKind::Mitochondrial => called == 1,
        ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => false,
    };
    Ok((!implied).then_some(exception))
}

/// Quality of `fields` as reference evidence at `site`.
pub(super) fn ref_evidence(
    site: &SiteContext,
    fields: &SampleFields,
    options: &VcfIngestOptions,
) -> Result<RefEvidence, CoreError> {
    let dp = fields.min_depth();
    let ploidy = ploidy_override(site, fields.gt.called_ploidy())?;
    Ok(RefEvidence::new(fields.gq, dp, ploidy, options).with_genotype(&fields.gt))
}

pub(super) fn apply_site_to_sample(
    site: &SiteContext,
    fields: &SampleFields,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    if site.is_reference_only() {
        return emit_reference_site(site, fields, mode, sink);
    }
    let is_somatic = mode.options.partition == PartitionKind::SomaticDisjoint
        || site.info_somatic
        || fields.somatic_flag;
    let partition = if is_somatic {
        PartitionKind::SomaticDisjoint
    } else {
        PartitionKind::GermlineDiploid
    };
    if mode.collapse_hom_ref && mode.kept.is_empty() {
        if can_skip_missing_germline(site, fields, partition) {
            sink.run
                .no_call(site, is_phased_no_call(&fields.gt), sink.capsule);
            return Ok(());
        }
        if can_collapse_pure_hom_ref(site, fields, mode.options, partition) {
            let evidence = ref_evidence(site, fields, mode.options)?;
            sink.run.push_call(site, evidence, sink.capsule, |_| false);
            return Ok(());
        }
    }
    emit_call_records(site, fields, mode, partition, sink)
}

/// Stores the per-allele records of a call plus its evidence at positions no record marks.
fn emit_call_records(
    site: &SiteContext,
    fields: &SampleFields,
    mode: EmitMode<'_>,
    partition: PartitionKind,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let germline = partition == PartitionKind::GermlineDiploid;
    let called = fields.gt.called_ploidy();
    if germline && called > 0 {
        // Kept hom-ref records say "called reference" themselves.
        if !(fields.gt.is_called_ref_only() && keeps_every_record(mode)) {
            let evidence = ref_evidence(site, fields, mode.options)?;
            let carries_alt = |pos| {
                site.precomputed_alts.iter().any(|a| {
                    a.pos_0based == pos
                        && !a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
                        && fields.gt.alt_dosage_for(a.alt_idx_1based) > 0
                })
            };
            let has_star_record = site.precomputed_alts.iter().any(|a| {
                a.pos_0based == site.pos_0based
                    && a.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
                    && fields.gt.alt_dosage_for(a.alt_idx_1based) > 0
            });
            let push = |sink: &mut SampleSink<'_>| {
                sink.run
                    .push_call(site, evidence, sink.capsule, carries_alt);
            };
            if keeps_every_record(mode) || has_star_record {
                push_listed(sink, push);
            } else {
                push(sink);
            }
        }
    } else if germline {
        let push = |sink: &mut SampleSink<'_>| {
            sink.run
                .no_call(site, is_phased_no_call(&fields.gt), sink.capsule);
        };
        if keeps_every_record(mode) {
            push_listed(sink, push);
        } else {
            push(sink);
        }
    } else {
        sink.run.stop();
    }
    let deletions = sink.capsule.spanning_deletions.len();
    let mut projection = None;
    for alt in &site.precomputed_alts {
        let dosage = fields.gt.alt_dosage_for(alt.alt_idx_1based);
        record_carrier_sv_metrics(mode, alt, dosage, fields, sink.capsule);
        emit_alt_record(
            site,
            fields,
            &mut projection,
            mode,
            alt,
            partition,
            sink.capsule,
        )?;
    }
    sink.run.note_deletions(sink.capsule, deletions);
    Ok(())
}

/// `true` for `.|.`.
fn is_phased_no_call(gt: &GenotypeCall) -> bool {
    gt.phased && gt.alleles.len() > 1 && gt.called_ploidy() == 0
}

/// Marks the blocks that `push` adds as made of a line whose records are kept too, so exports do not
/// write them. They never continue a block of the source, nor does a later one continue them.
fn push_listed<T>(sink: &mut SampleSink<'_>, push: impl FnOnce(&mut SampleSink<'_>) -> T) -> T {
    sink.run.stop();
    let before = sink.capsule.ref_blocks.len();
    let out = push(sink);
    for block in sink.capsule.ref_blocks.iter_mut().skip(before) {
        block.attrs.listed = true;
    }
    sink.run.stop();
    out
}

/// Whether every line of the source is kept as records.
const fn keeps_every_record(mode: EmitMode<'_>) -> bool {
    !mode.collapse_hom_ref && matches!(mode.options.mode, CapsuleMode::LosslessClinical)
}

/// Whether touching same-band gVCF reference blocks may coalesce into a single interval.
const fn coalesce_ref_blocks(mode: EmitMode<'_>) -> bool {
    mode.collapse_hom_ref
        || mode.options.storage_profile.is_locus_only()
        || matches!(mode.options.mode, CapsuleMode::QuantizedBiobank)
}

/// Stores the call of a line without `ALT` as a reference block. If every record is kept, one with
/// the columns of the line is added, and the block is marked as made of it.
fn emit_reference_site(
    site: &SiteContext,
    fields: &SampleFields,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let keeps_line = keeps_every_record(mode) && !site.is_block_record();
    if !keeps_line {
        return emit_pure_ref_block(site, fields, mode, sink);
    }
    push_listed(sink, |sink| emit_pure_ref_block(site, fields, mode, sink))?;
    let anchor = LocusAnchor::Linear {
        contig: site.contig,
        pos_0based: site.pos_0based,
        ref_len: u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: site.ref_bases.clone(),
        alt_bases: site.ref_bases.clone(),
    };
    let line = PrecomputedAlt {
        alt_str: String::new(),
        alt_idx_1based: 1,
        is_sym_sv: false,
        allele_uid: AlleleUid::compute(mode.options.coord_system, &anchor, &payload),
        anchor,
        payload,
        flags: AlleleFlags::empty(),
        pos_0based: site.pos_0based,
        source_tag: None,
    };
    let partition = mode.options.partition;
    let mut projection = None;
    emit_alt_record(
        site,
        fields,
        &mut projection,
        mode,
        &line,
        partition,
        sink.capsule,
    )?;
    if let Some(record) = sink.capsule.records.last_mut() {
        record.ploidy_override = usual_block_ploidy(site, record.ploidy_override);
    }
    Ok(())
}

/// Callers write diploid `0/0` blocks on sex chromosomes whatever the karyotype, so only a shorter
/// genotype overrides it.
fn usual_block_ploidy(
    site: &SiteContext,
    called: Option<PloidyException>,
) -> Option<PloidyException> {
    called.filter(|&p| p == PloidyException::Haploid || site.is_mito)
}

fn emit_pure_ref_block(
    site: &SiteContext,
    fields: &SampleFields,
    mode: EmitMode<'_>,
    sink: &mut SampleSink<'_>,
) -> Result<(), CoreError> {
    let merge = BlockMerge {
        coalesce_blocks: coalesce_ref_blocks(mode),
        ignore_missing: mode.options.storage_profile.is_gt_only(),
    };
    let end_0based_excl = site.ref_block_end(fields.ref_block_len)?;
    if !fields.gt.is_called_ref_only() {
        let is_gt_only = mode.options.storage_profile.is_gt_only();
        let gq = fields.gq.filter(|_| !is_gt_only);
        let min_dp = fields.min_depth().filter(|_| !is_gt_only);
        // Kept in the capsule so an export reproduces the no-call block.
        let block = ReferenceBlockInterval {
            contig: site.contig,
            start_0based: site.pos_0based,
            end_0based_excl,
            band: CallabilityBand::Band0Uncallable,
            min_dp: min_dp.unwrap_or(0),
            min_gq: gq.unwrap_or(0),
            attrs: RefBlockAttrs {
                missing: warptile_core::MissingQuality::of(gq, min_dp),
                phased: is_phased_no_call(&fields.gt),
                ..RefBlockAttrs::default()
            },
        };
        sink.run
            .push_uncallable_block(site, block, merge, sink.capsule);
        return Ok(());
    }
    let ploidy = usual_block_ploidy(site, ploidy_override(site, fields.gt.called_ploidy())?);
    let evidence = RefEvidence::new(fields.gq, fields.min_depth(), ploidy, mode.options)
        .with_genotype(&fields.gt);
    sink.run
        .push_block(site, end_0based_excl, evidence, merge, sink.capsule);
    Ok(())
}

fn can_skip_missing_germline(
    site: &SiteContext,
    fields: &SampleFields,
    partition: PartitionKind,
) -> bool {
    fields.gt.called_ploidy() == 0
        && partition == PartitionKind::GermlineDiploid
        && !has_extra_signal(site, fields)
}

/// Methylation or mitochondrial heteroplasmy, which only a record can carry.
fn has_extra_signal(site: &SiteContext, fields: &SampleFields) -> bool {
    fields.m5mc.or(site.info_m5mc).is_some()
        || fields.m5hmc.or(site.info_m5hmc).is_some()
        || (site.is_mito && !(fields.heteroplasmy.is_empty() && fields.vaf.is_empty()))
}

fn can_collapse_pure_hom_ref(
    site: &SiteContext,
    fields: &SampleFields,
    options: &VcfIngestOptions,
    partition: PartitionKind,
) -> bool {
    if !fields.gt.is_called_ref_only()
        || partition != PartitionKind::GermlineDiploid
        || has_extra_signal(site, fields)
    {
        return false;
    }
    if options.storage_profile.is_gt_only() {
        return true;
    }
    let min_witness_ad = options.effective_min_witness_ad();
    for alt in &site.precomputed_alts {
        let depth = fields.alt_depth(alt.alt_idx_1based).unwrap_or(0);
        if is_witness_depth(depth, fields.dp, min_witness_ad) || (site.is_mito && depth > 0) {
            return false;
        }
    }
    true
}

/// Alternate-read support strong enough to keep a hom-ref witness (`>= min_witness_ad` reads AND
/// `>= 2` reads or `>= 3%` VAF).
pub(super) fn is_witness_depth(alt_depth: u32, dp: Option<u32>, min_witness_ad: u16) -> bool {
    let ad_u16 = u16::try_from(alt_depth).unwrap_or(u16::MAX);
    warptile_core::SubthresholdWitness::qualifies_with_min_ad(
        ad_u16,
        compute_vaf_bps(alt_depth, dp.unwrap_or(0)),
        min_witness_ad,
    )
}

fn build_record_ext_tags(
    site: &SiteContext,
    fields: &SampleFields,
    alt: &PrecomputedAlt,
    raw: &[(String, ExtTagValue)],
) -> Vec<(String, ExtTagValue)> {
    let mut ext_tags = site.info_ext_tags.clone();
    ext_tags.extend(raw.iter().cloned());
    ext_tags.extend(fields.ext_tags.iter().cloned());
    if let Some(line_id) = site.line_tag {
        ext_tags.push((TAG_LINE_ID.to_owned(), ExtTagValue::Int(line_id)));
    }
    if let Some(gvcf_tok) = &site.gvcf_non_ref {
        ext_tags.push((TAG_GVCF_ALT.to_owned(), ExtTagValue::Str(gvcf_tok.clone())));
    }
    if let Some(source) = &alt.source_tag {
        ext_tags.push((
            TAG_SOURCE_ALLELE.to_owned(),
            ExtTagValue::Str(source.clone()),
        ));
    }
    if alt.is_sym_sv {
        ext_tags.push((
            TAG_SYM_ALT.to_owned(),
            ExtTagValue::Str(alt.alt_str.clone()),
        ));
        if let Ok(orig_ref) = std::str::from_utf8(&site.ref_bases) {
            ext_tags.push((
                TAG_ORIG_REF.to_owned(),
                ExtTagValue::Str(orig_ref.to_owned()),
            ));
        }
    }
    ext_tags
}

fn emit_alt_record(
    site: &SiteContext,
    fields: &SampleFields,
    projection: &mut Option<SiteProjection>,
    mode: EmitMode<'_>,
    alt: &PrecomputedAlt,
    partition: PartitionKind,
    capsule: &mut WarpCapsuleData,
) -> Result<(), CoreError> {
    let is_gt_only = mode.options.storage_profile.is_gt_only();
    let alt_idx = alt.alt_idx_1based;
    let raw_alt_depth = fields.alt_depth(alt_idx);
    let alt_depth = raw_alt_depth.filter(|_| !is_gt_only);
    let dosage = fields.gt.alt_dosage_for(alt_idx);
    let ref_only = fields.gt.is_called_ref_only();
    let dp = fields.dp.filter(|_| !is_gt_only);
    let depth = dp.unwrap_or(0);
    let gq = fields.gq.filter(|_| !is_gt_only);

    // The same holds for a call of other alleles, such as `0/2` for the first one.
    let lacks_allele = ref_only
        || (partition == PartitionKind::GermlineDiploid
            && dosage == 0
            && fields.gt.called_ploidy() > 0);
    let min_witness_ad = mode.options.effective_min_witness_ad();
    if !is_gt_only
        && lacks_allele
        && !alt.flags.contains(AlleleFlags::IS_SPANNING_DEL_STAR)
        && let Some(ad_alt) = alt_depth
        && let Some(witness) = build_witness(
            alt.allele_uid,
            site.contig,
            alt.pos_0based,
            ad_alt,
            depth,
            min_witness_ad,
        )
    {
        capsule.witnesses.push(witness);
    }
    if dosage > 0
        && partition == PartitionKind::GermlineDiploid
        && let Some(span) = compute_spanning_deletion(
            site,
            alt,
            fields.gt.is_hom_alt(alt_idx),
            fields.gt.called_ploidy(),
        )
    {
        capsule.spanning_deletions.push(span);
    }

    let derived_vaf = fraction_for_alt(&fields.vaf, alt_idx)
        .or_else(|| depth_fraction(raw_alt_depth, fields.dp.unwrap_or(0)));
    let somatic_vaf = derived_vaf
        .filter(|_| partition == PartitionKind::SomaticDisjoint)
        .map(LogMicroVaf::from_fraction);
    let heteroplasmy = fraction_for_alt(&fields.heteroplasmy, alt_idx)
        .or(derived_vaf)
        .filter(|&f| site.is_mito && f > 0.0)
        .map(LogHeteroplasmy::from_fraction);

    // On locus-only profiles (`locus-bcf`), witnesses are already pushed to `capsule.witnesses`;
    // never construct a discarded `CapsuleVariantRecord` or call `fields.project_site()` for a
    // hom-ref witness (#69).
    let emit_hom_ref_witness_record = !mode.options.storage_profile.is_locus_only()
        && ref_only
        && alt_depth.is_some_and(|ad| is_witness_depth(ad, dp, min_witness_ad));
    let should_emit = keeps_every_record(mode)
        || dosage > 0
        || mode.kept.iter().any(|o| o.alt == alt_idx)
        || somatic_vaf.is_some()
        || heteroplasmy.is_some()
        || emit_hom_ref_witness_record
        || fields.m5mc.or(site.info_m5mc).is_some()
        || fields.m5hmc.or(site.info_m5hmc).is_some();
    if !should_emit {
        return Ok(());
    }
    if projection.is_none() {
        *projection = Some(fields.project_site(site.effective_total_alts)?);
    }
    let (local_alleles, raw) = match projection.as_ref() {
        Some(proj) => (proj.local.clone(), proj.raw.as_slice()),
        None => (None, &[][..]),
    };
    let ploidy_override = if partition == PartitionKind::GermlineDiploid {
        ploidy_override(site, fields.gt.called_ploidy())?
    } else {
        None
    };
    capsule.records.push(CapsuleVariantRecord {
        allele_uid: alt.allele_uid,
        anchor: alt.anchor.clone(),
        payload: alt.payload.clone(),
        flags: alt.flags,
        partition,
        gt: fields.gt.clone(),
        phase: fields.phase.clone(),
        filter: site.filter.clone(),
        gq: gq.unwrap_or(0),
        dp: depth,
        alt_depth,
        somatic_vaf,
        heteroplasmy,
        local_alleles,
        source_alt_index: alt_idx,
        record_id: site.record_id.clone(),
        qual: site.qual,
        m5mc: fields.m5mc.or(site.info_m5mc),
        m5hmc: fields.m5hmc.or(site.info_m5hmc),
        ploidy_override,
        missing: warptile_core::MissingQuality::of(gq, dp),
        ext_tags: build_record_ext_tags(site, fields, alt, raw),
    });
    Ok(())
}

fn record_carrier_sv_metrics(
    mode: EmitMode<'_>,
    alt: &PrecomputedAlt,
    dosage: u8,
    fields: &SampleFields,
    capsule: &WarpCapsuleData,
) {
    if dosage > 0 && fields.sv_metrics.any_present() {
        mode.options.notes.record_sv_metric(SvCallMetric {
            allele_uid: alt.allele_uid,
            callset: capsule.callset_id,
            metrics: fields.sv_metrics,
        });
    }
}

fn depth_fraction(alt_depth: Option<u32>, dp: u32) -> Option<f64> {
    (dp > 0).then(|| alt_depth.map(|ad| f64::from(ad) / f64::from(dp)))?
}
