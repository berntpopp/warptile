//! Export of one bulk-loaded sample at every line of its source file.
//!
//! The lines come from the shared [`SiteList`], the genotypes from the capsule's
//! [`warptile_capsule::SiteCalls`], and the other fields of a call from its records. A call without
//! records has only its genotype: its quality is not known for the single line, so it is missing.

use std::collections::BTreeMap;
use std::iter::Peekable;
use std::vec::IntoIter;

use noodles::vcf;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::{AlternateBases, Filters, Ids, Info, RecordBuf};
use warptile_capsule::{SiteCall, WarpCapsuleData};
use warptile_core::{
    CapsuleVariantRecord, ContigId, CoreError, GenotypeCall, ReferenceBlockInterval,
};

use super::VcfExportOptions;
use super::alleles::AltMap;
use super::blocks::ref_block_to_record_buf;
use super::record::{
    HeaderContigNames, build_variant_info, end_info_value, is_quantized, is_vcf45, linear_locus_of,
    to_noodles_pos, variant_group_to_record_buf,
};
use super::sample::{FormatFields, SampleContext, build_variant_sample, push_quality_and_depth};
use super::source_form::source_form;
use crate::contig::ContigRegistry;
use crate::site_list::{ListedSite, SiteList};
use crate::vcf_tags::call_to_noodles_gt;

/// Records and reference blocks of a capsule that were not written yet, by contig.
struct Pending {
    records: BTreeMap<ContigId, Peekable<IntoIter<CapsuleVariantRecord>>>,
    blocks: BTreeMap<ContigId, Peekable<IntoIter<ReferenceBlockInterval>>>,
}

fn by_contig<T>(
    items: impl IntoIterator<Item = (ContigId, T)>,
) -> BTreeMap<ContigId, Peekable<IntoIter<T>>> {
    let mut grouped: BTreeMap<ContigId, Vec<T>> = BTreeMap::new();
    for (contig, item) in items {
        grouped.entry(contig).or_default().push(item);
    }
    let queue = |(contig, items): (ContigId, Vec<T>)| (contig, items.into_iter().peekable());
    grouped.into_iter().map(queue).collect()
}

impl Pending {
    fn new(data: &WarpCapsuleData) -> Self {
        let data = source_form(data).into_owned();
        let located = |r: CapsuleVariantRecord| Some((linear_locus_of(&r.anchor)?.0, r));
        let mut blocks = data.ref_blocks;
        // Blocks made of calls are in the site calls.
        blocks.retain(|b| !b.attrs.listed);
        blocks.sort_by_key(|b| (b.contig, b.start_0based));
        Self {
            records: by_contig(data.records.into_iter().filter_map(located)),
            blocks: by_contig(blocks.into_iter().map(|b| (b.contig, b))),
        }
    }

    /// Takes the blocks that come before a line at `(contig, pos)`.
    fn blocks_before(&mut self, contig: ContigId, pos: u32) -> Vec<ReferenceBlockInterval> {
        let later = self.blocks.split_off(&contig);
        let earlier = std::mem::replace(&mut self.blocks, later);
        let mut out: Vec<_> = earlier.into_values().flatten().collect();
        if let Some(queue) = self.blocks.get_mut(&contig) {
            while let Some(block) = queue.next_if(|b| b.start_0based < pos) {
                out.push(block);
            }
        }
        out
    }

    /// Takes the records of `call`, whose line is `site` unless that was erased.
    fn records_of(
        &mut self,
        call: &SiteCall,
        site: Option<&ListedSite>,
        contig: Option<ContigId>,
    ) -> Result<Vec<CapsuleVariantRecord>, CoreError> {
        let mismatch = || {
            CoreError::Codec(format!(
                "capsule records do not match line {} of the site list",
                call.line
            ))
        };
        let mut out = Vec::with_capacity(call.records.len());
        for &alt in &call.records {
            // The contig of an erased line is that of its neighbours, or the next one.
            let next = match contig {
                Some(contig) => self.records.range_mut(contig..),
                None => self.records.range_mut(..),
            }
            .find_map(|(_, queue)| queue.next())
            .ok_or_else(mismatch)?;
            if let Some(site) = site {
                let (contig, pos, _) = linear_locus_of(&next.anchor).ok_or_else(mismatch)?;
                let len = u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX);
                let here = site.pos_0based..site.pos_0based.saturating_add(len.max(1));
                if contig != site.contig || !here.contains(&pos) {
                    return Err(mismatch());
                }
            }
            out.push(CapsuleVariantRecord {
                source_alt_index: alt,
                gt: call.gt.clone(),
                ..next
            });
        }
        Ok(out)
    }
}

/// Passes the records of the export to `sink` in file order, some at a time.
pub(super) fn for_each_listed_record(
    data: &WarpCapsuleData,
    list: &SiteList<'_>,
    header: &vcf::Header,
    contigs: &ContigRegistry,
    options: VcfExportOptions,
    sink: &mut dyn FnMut(&[RecordBuf]) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let calls = list.check_owner(data)?;
    let mut calls = calls.calls().peekable();
    let mut pending = Pending::new(data);
    let writer = LineWriter {
        header,
        names: HeaderContigNames::new(header, contigs),
        options,
        is_vcf45: is_vcf45(header),
        has_sample: !header.sample_names().is_empty(),
        quantized: is_quantized(data),
    };
    let mut contig = None;
    let mut line = 0_u32;
    let mut out = Vec::new();
    for block in list.blocks() {
        for site in block? {
            let call = match calls.peek() {
                Some(Ok(call)) if call.line != line => None,
                _ => calls.next().transpose()?,
            };
            line = line.saturating_add(1);
            contig = site.as_ref().map(|s| s.contig).or(contig);
            let site = site.filter(|s| !s.is_position_only());
            let recs = match &call {
                Some(call) => pending.records_of(call, site.as_ref(), contig)?,
                None => Vec::new(),
            };
            let recs: Vec<&CapsuleVariantRecord> = recs.iter().collect();
            let site = site.map(|site| with_own_star(site, call.as_ref(), &recs));
            if let Some(site) = &site {
                for block in pending.blocks_before(site.contig, site.pos_0based) {
                    out.push(writer.block(&block)?);
                }
                out.push(writer.line(site, call.as_ref().map(|c| &c.gt), &recs)?);
            } else if !recs.is_empty() {
                // The allele was erased with another subject, but this sample's own call remains.
                out.push(variant_group_to_record_buf(
                    &recs,
                    header,
                    &writer.names,
                    options,
                    writer.has_sample.then_some(writer.quantized),
                )?);
            }
        }
        sink(&out)?;
        out.clear();
    }
    for block in std::mem::take(&mut pending.blocks).into_values().flatten() {
        out.push(writer.block(&block)?);
    }
    if pending.records.values().any(|r| r.len() > 0) {
        return Err(CoreError::Codec(
            "capsule has records that belong to no line of the site list".to_owned(),
        ));
    }
    sink(&out)
}

/// Restores an erased `*` that the sample calls itself, which happens if a no-call at the same
/// position overrode it in the tiles. Alleles with a record are only erased when nobody calls them.
fn with_own_star(
    mut site: ListedSite,
    call: Option<&SiteCall>,
    recs: &[&CapsuleVariantRecord],
) -> ListedSite {
    let called = call.iter().flat_map(|c| c.gt.alleles.iter().flatten());
    for &n in called.filter(|&&n| recs.iter().all(|r| r.source_alt_index != n)) {
        let slot = usize::from(n).checked_sub(1);
        if let Some(alt @ None) = slot.and_then(|n| site.alts.get_mut(n)) {
            *alt = Some("*".to_owned());
        }
    }
    site
}

struct LineWriter<'a> {
    header: &'a vcf::Header,
    names: HeaderContigNames<'a>,
    options: VcfExportOptions,
    is_vcf45: bool,
    has_sample: bool,
    quantized: bool,
}

impl LineWriter<'_> {
    fn block(&self, block: &ReferenceBlockInterval) -> Result<RecordBuf, CoreError> {
        ref_block_to_record_buf(
            block,
            self.header,
            &self.names,
            self.is_vcf45,
            self.has_sample,
        )
    }

    /// One source line. `gt` is `None` for the usual hom-ref genotype.
    fn line(
        &self,
        site: &ListedSite,
        gt: Option<&GenotypeCall>,
        recs: &[&CapsuleVariantRecord],
    ) -> Result<RecordBuf, CoreError> {
        let kept = (1_u16..).zip(&site.alts).filter(|(_, alt)| alt.is_some());
        let alt_map = AltMap::of_sources(kept.map(|(n, _)| n).collect());
        let alts: Vec<Option<String>> = site.alts.iter().flatten().cloned().map(Some).collect();
        let total_alts = u16::try_from(alts.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "VCF ALT count (u16)",
        })?;
        let mut builder = RecordBuf::builder()
            .set_reference_sequence_name(self.names.name(site.contig))
            .set_variant_start(to_noodles_pos(site.pos_0based)?)
            .set_reference_bases(site.ref_bases.clone())
            .set_alternate_bases(AlternateBases::from(alts));
        if let Some(id) = &site.record_id {
            builder = builder.set_ids(id.split(';').map(str::to_owned).collect::<Ids>());
        }
        if let Some(qual) = site.qual {
            builder = builder.set_quality_score(qual);
        }
        if let Some(filter) = &site.filter {
            let filters: Filters = filter.split(';').map(str::to_owned).collect();
            builder = builder.set_filters(filters);
        }
        let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX);
        let mut info = recs.first().map_or_else(Info::default, |primary| {
            build_variant_info(primary, site.pos_0based, ref_len, self.header, &alt_map)
        });
        if let Some(end) = site.end
            && info.get("END").is_none()
        {
            info.insert("END".to_owned(), Some(end_info_value(end, self.header)));
        }
        builder = builder.set_info(info);
        if !self.has_sample {
            return Ok(builder.build());
        }
        let samples = if let Some(primary) = recs.first() {
            let ctx = SampleContext {
                header: self.header,
                options: self.options,
                alts: &alt_map,
                total_alts,
                lists_all_alts: true,
                quantized: self.quantized,
            };
            build_variant_sample(recs, primary, &ctx)?
        } else {
            let usual = GenotypeCall::hom_ref(site.phased_ref);
            let gt = alt_map.genotype(gt.unwrap_or(&usual))?;
            let mut fields = FormatFields::default();
            fields.set("GT", Some(SampleValue::Genotype(call_to_noodles_gt(&gt))));
            push_quality_and_depth(self.header, None, ("DP", None), &mut fields);
            fields.into_samples()
        };
        Ok(builder.set_samples(samples).build())
    }
}
