//! Single-callset `RecordBuf` reconstruction and `BCF` header definition completion.

use std::collections::BTreeMap;

use noodles::core::Position;
use noodles::vcf;
use noodles::vcf::header::FileFormat;
use noodles::vcf::header::record::value::Map;
use noodles::vcf::header::record::value::map::format::{
    Number as FormatNumber, Type as FormatType,
};
use noodles::vcf::header::record::value::map::info::{Number as InfoNumber, Type as InfoType};
use noodles::vcf::header::record::value::map::{Contig, Filter, Format, Info as HeaderInfo};
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::Keys as SampleKeys;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array as SampleArray;
use noodles::vcf::variant::record_buf::{AlternateBases, Filters, Ids, Info, RecordBuf, Samples};
use warptile_capsule::WarpCapsuleData;
use warptile_core::{
    AllelePayload, CallabilityBand, CapsuleVariantRecord, ContigId, CoreError, LocusAnchor,
    PartitionKind, ReferenceBlockInterval,
};

use super::{AdPlMode, VcfExportOptions};
use crate::contig::ContigRegistry;
use crate::vcf_tags::{
    FORMAT_EXT_PREFIX, INFO_EXT_PREFIX, call_to_noodles_gt, ext_to_info_val, ext_to_sample_val,
    f64_to_f32,
};

enum ExportEvent<'a> {
    VariantGroup(Vec<&'a CapsuleVariantRecord>),
    RefBlock(&'a ReferenceBlockInterval),
}

pub(super) fn build_capsule_record_bufs(
    data: &WarpCapsuleData,
    header: &vcf::Header,
    contigs: &ContigRegistry,
    options: VcfExportOptions,
) -> Result<Vec<RecordBuf>, CoreError> {
    type SiteGroupKey = (ContigId, u32, Vec<u8>);
    let mut grouped: BTreeMap<SiteGroupKey, Vec<&CapsuleVariantRecord>> = BTreeMap::new();
    for rec in &data.records {
        let LocusAnchor::Linear {
            contig, pos_0based, ..
        } = rec.anchor
        else {
            continue;
        };
        let ref_bases = match &rec.payload {
            AllelePayload::LinearAlt { ref_bases, .. } => ref_bases.clone(),
            _ => b"N".to_vec(),
        };
        grouped
            .entry((contig, pos_0based, ref_bases))
            .or_default()
            .push(rec);
    }

    let mut timeline: Vec<(ContigId, u32, u8, ExportEvent<'_>)> = Vec::new();
    for ((contig, pos, _), mut recs) in grouped {
        recs.sort_by_key(|r| r.source_alt_index);
        timeline.push((contig, pos, 0, ExportEvent::VariantGroup(recs)));
    }
    for block in &data.ref_blocks {
        timeline.push((
            block.contig,
            block.start_0based,
            1,
            ExportEvent::RefBlock(block),
        ));
    }
    timeline.sort_by_key(|(contig, pos, ord, _)| (*contig, *pos, *ord));

    let is_vcf45 =
        header.file_format() >= FileFormat::new(4, 5) || header.formats().contains_key("LEN");
    let has_sample = !header.sample_names().is_empty();
    let mut out = Vec::with_capacity(timeline.len());
    for (_, _, _, event) in timeline {
        let rec_buf = match event {
            ExportEvent::VariantGroup(recs) => {
                variant_group_to_record_buf(&recs, header, contigs, options, has_sample)?
            }
            ExportEvent::RefBlock(block) => {
                ref_block_to_record_buf(block, contigs, is_vcf45, has_sample)?
            }
        };
        out.push(rec_buf);
    }
    Ok(out)
}

fn variant_group_to_record_buf(
    recs: &[&CapsuleVariantRecord],
    header: &vcf::Header,
    contigs: &ContigRegistry,
    options: VcfExportOptions,
    has_sample: bool,
) -> Result<RecordBuf, CoreError> {
    let primary = recs
        .first()
        .copied()
        .ok_or_else(|| CoreError::Codec("empty variant record group".to_owned()))?;
    let LocusAnchor::Linear {
        contig, pos_0based, ..
    } = primary.anchor
    else {
        return Err(CoreError::InvalidAllele(
            "expected linear anchor for VCF export".to_owned(),
        ));
    };
    let chrom = contigs.name_or_fallback(contig);
    let pos = to_noodles_pos(pos_0based)?;
    let (ref_str, alts) = collect_ref_and_alts(recs)?;
    let total_alts = u16::try_from(alts.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "VCF ALT count (u16)",
    })?;

    let mut builder = RecordBuf::builder()
        .set_reference_sequence_name(chrom)
        .set_variant_start(pos)
        .set_reference_bases(ref_str)
        .set_alternate_bases(AlternateBases::from(alts));

    if let Some(id_str) = &primary.record_id
        && !id_str.is_empty()
    {
        let ids: Ids = id_str.split(';').map(str::to_owned).collect();
        builder = builder.set_ids(ids);
    }
    if let Some(q) = primary.qual {
        builder = builder.set_quality_score(q);
    }
    if !primary.filter.is_empty() {
        let filters: Filters = primary.filter.iter().cloned().collect();
        builder = builder.set_filters(filters);
    }

    builder = builder.set_info(build_variant_info(primary));
    if has_sample {
        let samples = build_variant_sample(primary, total_alts, header, options)?;
        builder = builder.set_samples(samples);
    }
    Ok(builder.build())
}

fn collect_ref_and_alts(
    recs: &[&CapsuleVariantRecord],
) -> Result<(String, Vec<Option<String>>), CoreError> {
    let mut ref_str = String::from("N");
    let mut alts = Vec::with_capacity(recs.len());
    for (idx, rec) in recs.iter().enumerate() {
        if let AllelePayload::LinearAlt {
            ref_bases,
            alt_bases,
        } = &rec.payload
        {
            if idx == 0 {
                ref_str = String::from_utf8(ref_bases.clone())
                    .map_err(|e| CoreError::Codec(format!("non-UTF8 REF: {e}")))?;
            }
            let alt = String::from_utf8(alt_bases.clone())
                .map_err(|e| CoreError::Codec(format!("non-UTF8 ALT: {e}")))?;
            alts.push(Some(alt));
        }
    }
    Ok((ref_str, alts))
}

fn build_variant_info(rec: &CapsuleVariantRecord) -> Info {
    let mut info = Info::default();
    if rec.partition == PartitionKind::SomaticDisjoint {
        info.insert("SOMATIC".to_owned(), Some(InfoValue::Flag));
    }
    for (raw_key, val) in &rec.ext_tags {
        if let Some(info_key) = raw_key.strip_prefix(INFO_EXT_PREFIX) {
            info.insert(info_key.to_owned(), Some(ext_to_info_val(val)));
        } else if !raw_key.starts_with(FORMAT_EXT_PREFIX) {
            info.insert(raw_key.clone(), Some(ext_to_info_val(val)));
        }
    }
    info
}

fn build_variant_sample(
    rec: &CapsuleVariantRecord,
    total_alts: u16,
    header: &vcf::Header,
    options: VcfExportOptions,
) -> Result<Samples, CoreError> {
    let mut keys: Vec<String> = Vec::new();
    let mut vals: Vec<Option<SampleValue>> = Vec::new();

    keys.push("GT".to_owned());
    vals.push(Some(SampleValue::Genotype(call_to_noodles_gt(&rec.gt))));
    keys.push("GQ".to_owned());
    vals.push(Some(SampleValue::Integer(i32::from(rec.gq))));
    keys.push("DP".to_owned());
    vals.push(Some(SampleValue::Integer(
        i32::try_from(rec.dp).unwrap_or(i32::MAX),
    )));

    if let Some(proj) = &rec.local_alleles {
        append_ad_pl_fields(proj, total_alts, header, options, &mut keys, &mut vals)?;
    }
    append_phase_and_extra_sample_fields(rec, &mut keys, &mut vals);
    let sample_keys: SampleKeys = keys.into_iter().collect();
    Ok(Samples::new(sample_keys, vec![vals]))
}

fn append_ad_pl_fields(
    proj: &warptile_core::LocalAlleleProjection,
    total_alts: u16,
    header: &vcf::Header,
    options: VcfExportOptions,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) -> Result<(), CoreError> {
    let header_has_local = header.formats().contains_key("LAA")
        || header.formats().contains_key("LAD")
        || header.formats().contains_key("LPL");
    let header_has_global =
        header.formats().contains_key("AD") || header.formats().contains_key("PL");
    let emit_local = match options.ad_pl_mode {
        AdPlMode::LocalVcf45 => true,
        AdPlMode::GlobalAdPl => false,
        AdPlMode::Auto => header_has_local,
    };
    let emit_global = match options.ad_pl_mode {
        AdPlMode::GlobalAdPl => true,
        AdPlMode::LocalVcf45 => false,
        AdPlMode::Auto => header_has_global || !header_has_local,
    };
    if emit_global {
        let (ad, pl) = proj.reconstruct_global(total_alts)?;
        if !ad.is_empty() {
            keys.push("AD".to_owned());
            vals.push(Some(int_vec_sample_val(&ad)));
        }
        if !pl.is_empty() {
            keys.push("PL".to_owned());
            vals.push(Some(u16_vec_sample_val(&pl)));
        }
    }
    if emit_local {
        if !proj.laa.is_empty() {
            keys.push("LAA".to_owned());
            vals.push(Some(u16_vec_sample_val(&proj.laa)));
        }
        if !proj.lad.is_empty() {
            keys.push("LAD".to_owned());
            vals.push(Some(int_vec_sample_val(&proj.lad)));
        }
        if !proj.lpl.is_empty() {
            keys.push("LPL".to_owned());
            vals.push(Some(u16_vec_sample_val(&proj.lpl)));
        }
    }
    Ok(())
}

fn int_vec_sample_val(xs: &[u32]) -> SampleValue {
    SampleValue::Array(SampleArray::Integer(
        xs.iter()
            .map(|&v| Some(i32::try_from(v).unwrap_or(i32::MAX)))
            .collect(),
    ))
}

fn u16_vec_sample_val(xs: &[u16]) -> SampleValue {
    SampleValue::Array(SampleArray::Integer(
        xs.iter().map(|&v| Some(i32::from(v))).collect(),
    ))
}

fn append_phase_and_extra_sample_fields(
    rec: &CapsuleVariantRecord,
    keys: &mut Vec<String>,
    vals: &mut Vec<Option<SampleValue>>,
) {
    if let Some(ps) = rec.phase.phase_set {
        keys.push("PS".to_owned());
        vals.push(Some(SampleValue::Integer(
            i32::try_from(ps).unwrap_or(i32::MAX),
        )));
    }
    if !rec.phase.psl.is_empty() {
        keys.push("PSL".to_owned());
        vals.push(Some(SampleValue::Array(SampleArray::String(
            rec.phase.psl.iter().map(|v| Some(v.to_string())).collect(),
        ))));
    }
    if !rec.phase.pso.is_empty() {
        keys.push("PSO".to_owned());
        vals.push(Some(int_vec_sample_val(&rec.phase.pso)));
    }
    if let Some(m) = rec.m5mc {
        keys.push("M5mC".to_owned());
        vals.push(Some(SampleValue::Integer(i32::from(m))));
    }
    if let Some(m) = rec.m5hmc {
        keys.push("M5hmC".to_owned());
        vals.push(Some(SampleValue::Integer(i32::from(m))));
    }
    if let Some(vaf) = rec.somatic_vaf {
        keys.push("VAF".to_owned());
        vals.push(Some(SampleValue::Float(f64_to_f32(vaf.to_fraction()))));
    }
    if let Some(hf) = rec.heteroplasmy {
        keys.push("HF".to_owned());
        vals.push(Some(SampleValue::Float(f64_to_f32(hf.to_fraction()))));
    }
    for (raw_key, val) in &rec.ext_tags {
        if let Some(fmt_key) = raw_key.strip_prefix(FORMAT_EXT_PREFIX) {
            keys.push(fmt_key.to_owned());
            vals.push(Some(ext_to_sample_val(val)));
        }
    }
}

fn ref_block_to_record_buf(
    block: &ReferenceBlockInterval,
    contigs: &ContigRegistry,
    is_vcf45: bool,
    has_sample: bool,
) -> Result<RecordBuf, CoreError> {
    let chrom = contigs.name_or_fallback(block.contig);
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

    let mut builder = RecordBuf::builder()
        .set_reference_sequence_name(chrom)
        .set_variant_start(pos)
        .set_reference_bases("N")
        .set_alternate_bases(AlternateBases::from(vec![Some("<*>".to_owned())]))
        .set_info(info);
    if block.band != CallabilityBand::Band0Uncallable {
        builder = builder.set_filters(Filters::pass());
    }
    if has_sample {
        let gt = if block.band == CallabilityBand::Band0Uncallable
            && block.min_gq == 0
            && block.min_dp == 0
        {
            warptile_core::GenotypeCall::diploid(None, None, false)
        } else {
            warptile_core::GenotypeCall::hom_ref(false)
        };
        let mut keys = vec!["GT".to_owned(), "GQ".to_owned(), "DP".to_owned()];
        let mut vals = vec![
            Some(SampleValue::Genotype(call_to_noodles_gt(&gt))),
            Some(SampleValue::Integer(i32::from(block.min_gq))),
            Some(SampleValue::Integer(
                i32::try_from(block.min_dp).unwrap_or(i32::MAX),
            )),
        ];
        if is_vcf45 {
            keys.push("LEN".to_owned());
            vals.push(Some(SampleValue::Integer(
                i32::try_from(block_len).unwrap_or(i32::MAX),
            )));
        } else {
            keys.push("MIN_DP".to_owned());
            vals.push(Some(SampleValue::Integer(
                i32::try_from(block.min_dp).unwrap_or(i32::MAX),
            )));
        }
        let sample_keys: SampleKeys = keys.into_iter().collect();
        builder = builder.set_samples(Samples::new(sample_keys, vec![vals]));
    }
    Ok(builder.build())
}

pub(super) fn ensure_bcf_header_definitions(header: &mut vcf::Header, records: &[RecordBuf]) {
    for rec in records {
        let chrom = rec.reference_sequence_name();
        if !header.contigs().contains_key(chrom) {
            header
                .contigs_mut()
                .insert(chrom.to_owned(), Map::<Contig>::new());
        }
        for filter in rec.filters().as_ref() {
            if filter != "PASS" && !header.filters().contains_key(filter) {
                header
                    .filters_mut()
                    .insert(filter.clone(), Map::<Filter>::new("Filter"));
            }
        }
        for (key, opt_val) in rec.info().keys().zip(rec.info().values()) {
            if !header.infos().contains_key(key) {
                let map = opt_val.map_or_else(
                    || Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::String, "Info"),
                    infer_info_header_map,
                );
                header.infos_mut().insert(key.clone(), map);
            }
        }
        for sample in rec.samples().values() {
            for (key, opt_val) in sample.keys().as_ref().iter().zip(sample.values().iter()) {
                if !header.formats().contains_key(key) {
                    let map = opt_val.as_ref().map_or_else(
                        || Map::<Format>::new(FormatNumber::Count(1), FormatType::String, "Format"),
                        infer_format_header_map,
                    );
                    header.formats_mut().insert(key.clone(), map);
                }
            }
        }
    }
}

fn infer_info_header_map(val: &InfoValue) -> Map<HeaderInfo> {
    match val {
        InfoValue::Integer(_) => {
            Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::Integer, "Info integer")
        }
        InfoValue::Float(_) => {
            Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::Float, "Info float")
        }
        InfoValue::Flag => Map::<HeaderInfo>::new(InfoNumber::Count(0), InfoType::Flag, "Flag"),
        InfoValue::Character(_) => {
            Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::Character, "Info char")
        }
        InfoValue::String(_) => {
            Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::String, "Info string")
        }
        InfoValue::Array(arr) => {
            let ty = match arr {
                InfoArray::Integer(_) => InfoType::Integer,
                InfoArray::Float(_) => InfoType::Float,
                InfoArray::Character(_) => InfoType::Character,
                InfoArray::String(_) => InfoType::String,
            };
            Map::<HeaderInfo>::new(InfoNumber::Unknown, ty, "Info array")
        }
    }
}

fn infer_format_header_map(val: &SampleValue) -> Map<Format> {
    match val {
        SampleValue::Integer(_) => Map::<Format>::new(
            FormatNumber::Count(1),
            FormatType::Integer,
            "Format integer",
        ),
        SampleValue::Float(_) => {
            Map::<Format>::new(FormatNumber::Count(1), FormatType::Float, "Format float")
        }
        SampleValue::Character(_) => {
            Map::<Format>::new(FormatNumber::Count(1), FormatType::Character, "Format char")
        }
        SampleValue::String(_) | SampleValue::Genotype(_) => {
            Map::<Format>::new(FormatNumber::Count(1), FormatType::String, "Format string")
        }
        SampleValue::Array(arr) => {
            let ty = match arr {
                SampleArray::Integer(_) => FormatType::Integer,
                SampleArray::Float(_) => FormatType::Float,
                SampleArray::Character(_) => FormatType::Character,
                SampleArray::String(_) => FormatType::String,
            };
            Map::<Format>::new(FormatNumber::Unknown, ty, "Format array")
        }
    }
}

pub(super) fn to_noodles_pos(pos_0based: u32) -> Result<Position, CoreError> {
    let pos_1based = usize::try_from(pos_0based)
        .ok()
        .and_then(|p| p.checked_add(1))
        .ok_or(CoreError::IntegerOverflow {
            context: "VCF 1-based position",
        })?;
    Position::try_from(pos_1based)
        .map_err(|e| CoreError::Codec(format!("invalid VCF position {pos_1based}: {e}")))
}
