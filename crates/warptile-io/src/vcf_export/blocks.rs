//! `GVCF` reference-block reconstruction from stored callability intervals.

use noodles::vcf;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::{AlternateBases, Info, RecordBuf};
use warptile_core::{
    CallabilityBand, CoreError, GenotypeCall, OneCopy, PloidyException, ReferenceBlockInterval,
};

use super::record::{HeaderContigNames, to_noodles_pos};
use super::sample::{FormatFields, push_quality_and_depth};
use crate::vcf_tags::call_to_noodles_gt;

pub(super) fn ref_block_to_record_buf(
    block: &ReferenceBlockInterval,
    header: &vcf::Header,
    contigs: &HeaderContigNames<'_>,
    is_vcf45: bool,
    has_sample: bool,
) -> Result<RecordBuf, CoreError> {
    let chrom = contigs.name(block.contig);
    let pos = to_noodles_pos(block.start_0based)?;
    let block_len = block
        .end_0based_excl
        .saturating_sub(block.start_0based)
        .max(1);
    let mut info = Info::default();
    if !is_vcf45 {
        info.insert(
            "END".to_owned(),
            Some(InfoValue::Integer(
                i32::try_from(block.end_0based_excl).unwrap_or(i32::MAX),
            )),
        );
    }

    let gvcf_sym = if !is_vcf45
        && (header.alternative_alleles().contains_key("NON_REF")
            || header.alternative_alleles().contains_key("<NON_REF>"))
    {
        "<NON_REF>"
    } else {
        "<*>"
    };

    // The interval stores neither the source REF base nor its FILTER, so both stay unknown.
    let mut builder = RecordBuf::builder()
        .set_reference_sequence_name(chrom)
        .set_variant_start(pos)
        .set_reference_bases("N")
        .set_alternate_bases(AlternateBases::from(vec![Some(gvcf_sym.to_owned())]))
        .set_info(info);
    if has_sample {
        let gt = block_genotype(block, contigs.is_mitochondrial(block.contig));
        let mut fields = FormatFields::default();
        fields.set("GT", Some(SampleValue::Genotype(call_to_noodles_gt(&gt))));
        // The block keeps the minimum depth, so it belongs in MIN_DP when the header has it.
        let depth_key = if header.formats().contains_key("MIN_DP") {
            "MIN_DP"
        } else {
            "DP"
        };
        push_quality_and_depth(
            header,
            block.min_gq_opt(),
            (depth_key, block.min_dp_opt()),
            &mut fields,
        );
        if is_vcf45 {
            let len = i32::try_from(block_len).unwrap_or(i32::MAX);
            fields.set("LEN", Some(SampleValue::Integer(len)));
        }
        builder = builder.set_samples(fields.into_samples());
    }
    Ok(builder.build())
}

/// The genotype `block` stands for, with as many copies as the source called.
fn block_genotype(block: &ReferenceBlockInterval, is_mito: bool) -> GenotypeCall {
    let attrs = &block.attrs;
    let called = block.band != CallabilityBand::Band0Uncallable;
    let copies = attrs
        .ploidy
        .map_or(if is_mito { 1 } else { 2 }, PloidyException::copy_count);
    match (copies, attrs.one_copy) {
        (1, OneCopy::Half) if called => {
            let (first, second) = if attrs.called_first {
                (Some(0), None)
            } else {
                (None, Some(0))
            };
            GenotypeCall::diploid(first, second, attrs.phased)
        }
        (1, _) => GenotypeCall::haploid(called.then_some(0)),
        (2, _) if called => GenotypeCall::hom_ref(attrs.phased),
        _ => GenotypeCall::diploid(None, None, attrs.phased),
    }
}
