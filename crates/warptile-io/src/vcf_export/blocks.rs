//! `GVCF` reference-block reconstruction from stored callability intervals.

use noodles::vcf;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::samples::Keys as SampleKeys;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::{AlternateBases, Info, RecordBuf, Samples};
use warptile_core::{CallabilityBand, CoreError, GenotypeCall, ReferenceBlockInterval};

use super::record::{HeaderContigNames, to_noodles_pos};
use super::sample::push_quality_and_depth;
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
        let called = block.band != CallabilityBand::Band0Uncallable;
        let gt = if called {
            GenotypeCall::hom_ref(false)
        } else {
            GenotypeCall::diploid(None, None, false)
        };
        let mut keys = vec!["GT".to_owned()];
        let mut vals = vec![Some(SampleValue::Genotype(call_to_noodles_gt(&gt)))];
        // The block keeps the minimum depth, so it belongs in MIN_DP when the header has it.
        let depth_key = if header.formats().contains_key("MIN_DP") {
            "MIN_DP"
        } else {
            "DP"
        };
        let gq = u32::from(block.min_gq);
        push_quality_and_depth(header, gq, depth_key, block.min_dp, &mut keys, &mut vals);
        if block.band == CallabilityBand::Band1Low && block.min_gq == 0 {
            // A low band with GQ 0 is a stored zero; a missing GQ is classed as high.
            if let Some(slot) = keys
                .iter()
                .position(|k| k == "GQ")
                .and_then(|i| vals.get_mut(i))
            {
                *slot = Some(SampleValue::Integer(0));
            }
        }
        if is_vcf45 {
            keys.push("LEN".to_owned());
            vals.push(Some(SampleValue::Integer(
                i32::try_from(block_len).unwrap_or(i32::MAX),
            )));
        }
        let sample_keys: SampleKeys = keys.into_iter().collect();
        builder = builder.set_samples(Samples::new(sample_keys, vec![vals]));
    }
    Ok(builder.build())
}
