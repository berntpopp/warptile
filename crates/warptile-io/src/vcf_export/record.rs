//! Single-callset `RecordBuf` reconstruction (`LinearAlt`, `StructuralClaim`,
//! `NovelAssemblySeq`, co-listed `<NON_REF>`/`<*>`) and `BCF` header definition completion.

use std::collections::BTreeMap;

use noodles::core::Position;
use noodles::vcf;
use noodles::vcf::header::FileFormat;
use noodles::vcf::header::record::value::Map;
use noodles::vcf::header::record::value::map::format::Type as FormatType;
use noodles::vcf::header::record::value::map::info::{Number as InfoNumber, Type as InfoType};
use noodles::vcf::header::record::value::map::{Contig, Filter, Info as HeaderInfo};
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array;
use noodles::vcf::variant::record_buf::{AlternateBases, Filters, Ids, Info, RecordBuf};
use warptile_capsule::{CapsuleMode, WarpCapsuleData};
use warptile_core::{
    AllelePayload, CapsuleVariantRecord, ContigId, CoreError, ExtTagValue, LocusAnchor,
    PartitionKind, ReferenceBlockInterval, SvClaim,
};

use super::VcfExportOptions;
use super::alleles::{AlleleArity, AltMap};
use super::blocks::ref_block_to_record_buf;
use super::sample::{
    SampleContext, build_variant_sample, default_format_header_map, header_for_records,
};
use super::source_form::source_form;
use crate::contig::ContigRegistry;
use crate::vcf_tags::{
    FORMAT_EXT_PREFIX, INFO_EXT_PREFIX, INTERNAL_EXT_PREFIX, TAG_GVCF_ALT, TAG_LINE_ID,
    TAG_ORIG_REF, TAG_SYM_ALT, ext_to_info_val, typed_info_list,
};

#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord)]
enum GroupIdentity {
    // Ingest tags every line at a locus except the first, so untagged records sort first.
    ImplicitLinearRef(Vec<u8>),
    Standalone(usize),
    ExplicitLine(i64),
}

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
    type SiteGroupKey = (ContigId, u32, GroupIdentity);
    let data = &*source_form(data);
    let mut grouped: BTreeMap<SiteGroupKey, Vec<&CapsuleVariantRecord>> = BTreeMap::new();
    for (rec_idx, rec) in data.records.iter().enumerate() {
        let Some((contig, pos_0based, _)) = linear_locus_of(&rec.anchor) else {
            continue;
        };
        let identity = if let Some(line_id) = lookup_ext_int(rec, TAG_LINE_ID) {
            GroupIdentity::ExplicitLine(line_id)
        } else if let AllelePayload::LinearAlt { ref_bases, .. } = &rec.payload {
            let candidate = GroupIdentity::ImplicitLinearRef(ref_bases.clone());
            let same_line = grouped
                .get(&(contig, pos_0based, candidate.clone()))
                .is_none_or(|line| line.iter().all(|prev| from_same_line(prev, rec)));
            if same_line {
                candidate
            } else {
                GroupIdentity::Standalone(rec_idx)
            }
        } else {
            GroupIdentity::Standalone(rec_idx)
        };
        grouped
            .entry((contig, pos_0based, identity))
            .or_default()
            .push(rec);
    }

    let mut timeline: Vec<(ContigId, u32, u8, ExportEvent<'_>)> = Vec::new();
    for ((contig, pos, _), mut recs) in grouped {
        recs.sort_by_key(|r| r.source_alt_index);
        timeline.push((contig, pos, 0, ExportEvent::VariantGroup(recs)));
    }
    // Blocks made of calls stand for lines that are there as records.
    let lines = data.site_calls.is_none();
    let blocks = data.ref_blocks.iter();
    for block in blocks.filter(|b| !(lines && b.attrs.listed)) {
        timeline.push((
            block.contig,
            block.start_0based,
            1,
            ExportEvent::RefBlock(block),
        ));
    }
    timeline.sort_by_key(|(contig, pos, ord, _)| (*contig, *pos, *ord));

    let header = header_for_records(header, data);
    let header = header.as_ref();
    let is_vcf45 = is_vcf45(header);
    let has_sample = !header.sample_names().is_empty();
    let names = HeaderContigNames::new(header, contigs);
    let mut out = Vec::with_capacity(timeline.len());
    for (_, _, _, event) in timeline {
        let rec_buf = match event {
            ExportEvent::VariantGroup(recs) => {
                let sample = has_sample.then(|| is_quantized(data));
                variant_group_to_record_buf(&recs, header, &names, options, sample)?
            }
            ExportEvent::RefBlock(block) => {
                ref_block_to_record_buf(block, header, &names, is_vcf45, has_sample)?
            }
        };
        out.push(rec_buf);
    }
    Ok(out)
}

/// Whether `data` holds rounded or capped quality values.
pub(super) fn is_quantized(data: &WarpCapsuleData) -> bool {
    data.mode == CapsuleMode::QuantizedBiobank
}

/// Whether reference blocks are written with `FORMAT/LEN`.
pub(super) fn is_vcf45(header: &vcf::Header) -> bool {
    header.file_format() >= FileFormat::new(4, 5) || header.formats().contains_key("LEN")
}

/// Contig spelling of the exported header (`1` vs `chr1`), falling back to the registry name.
pub(super) struct HeaderContigNames<'a> {
    by_id: BTreeMap<ContigId, &'a str>,
    registry: &'a ContigRegistry,
}

impl<'a> HeaderContigNames<'a> {
    pub(super) fn new(header: &'a vcf::Header, registry: &'a ContigRegistry) -> Self {
        let by_id = header
            .contigs()
            .keys()
            .filter_map(|name| Some((registry.id_of(name)?, name.as_str())))
            .collect();
        Self { by_id, registry }
    }

    pub(super) fn name(&self, contig: ContigId) -> String {
        self.by_id.get(&contig).map_or_else(
            || self.registry.name_or_fallback(contig),
            |name| (*name).to_owned(),
        )
    }

    pub(super) fn is_mitochondrial(&self, contig: ContigId) -> bool {
        self.registry.is_mitochondrial(contig)
    }
}

/// Whether two untagged records at one locus with the same `REF` came from one source line.
///
/// Lossless records of a line repeat its genotype under different `ALT` indices. Quantized records
/// renumber the genotype per record (own allele `1`, companion allele `2`), so the two records of
/// a `1/2` call mirror each other. Anything else came from separate lines.
fn from_same_line(a: &CapsuleVariantRecord, b: &CapsuleVariantRecord) -> bool {
    if a.source_alt_index != b.source_alt_index {
        return a.gt == b.gt;
    }
    let mirrored = a.gt.alleles.iter().map(|&slot| match slot {
        Some(1) => Some(2),
        Some(2) => Some(1),
        other => other,
    });
    a.gt.alleles.contains(&Some(2))
        && a.gt.phased == b.gt.phased
        && mirrored.eq(b.gt.alleles.iter().copied())
}

pub(super) fn linear_locus_of(anchor: &LocusAnchor) -> Option<(ContigId, u32, u32)> {
    match *anchor {
        LocusAnchor::Linear {
            contig,
            pos_0based,
            ref_len,
        } => Some((contig, pos_0based, ref_len)),
        LocusAnchor::RegionRepeat {
            contig,
            start_0based,
            end_0based,
            ..
        } => Some((
            contig,
            start_0based,
            end_0based.saturating_sub(start_0based).max(1),
        )),
        LocusAnchor::GraphSnarl { .. } => None,
    }
}

/// One line of `recs`, with a sample column if `sample_quantized` tells whether its values are
/// quantized.
pub(super) fn variant_group_to_record_buf(
    recs: &[&CapsuleVariantRecord],
    header: &vcf::Header,
    contigs: &HeaderContigNames<'_>,
    options: VcfExportOptions,
    sample_quantized: Option<bool>,
) -> Result<RecordBuf, CoreError> {
    let primary = recs
        .first()
        .copied()
        .ok_or_else(|| CoreError::Codec("empty variant record group".to_owned()))?;
    let (contig, pos_0based, ref_len) = linear_locus_of(&primary.anchor).ok_or_else(|| {
        CoreError::InvalidAllele("expected linear anchor for VCF export".to_owned())
    })?;
    let chrom = contigs.name(contig);
    let pos = to_noodles_pos(pos_0based)?;
    let (ref_str, alts, has_gvcf_alt) = collect_ref_and_alts(recs, primary)?;
    let total_alts = u16::try_from(alts.len()).map_err(|_| CoreError::IntegerOverflow {
        context: "VCF ALT count (u16)",
    })?;
    let alt_map = if primary.is_reference_site() {
        AltMap::of_sources(Vec::new())
    } else {
        AltMap::new(recs, has_gvcf_alt)
    };
    if alt_map.len() != alts.len() {
        return Err(CoreError::Codec(
            "VCF ALT list and allele map disagree".to_owned(),
        ));
    }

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

    builder = builder.set_info(build_variant_info(
        primary, pos_0based, ref_len, header, &alt_map,
    ));
    if let Some(quantized) = sample_quantized {
        let samples = build_variant_sample(
            recs,
            primary,
            &SampleContext {
                header,
                options,
                alts: &alt_map,
                total_alts,
                lists_all_alts: false,
                quantized,
            },
        )?;
        builder = builder.set_samples(samples);
    }
    Ok(builder.build())
}

fn collect_ref_and_alts(
    recs: &[&CapsuleVariantRecord],
    primary: &CapsuleVariantRecord,
) -> Result<(String, Vec<Option<String>>, bool), CoreError> {
    let ref_str = match &primary.payload {
        AllelePayload::LinearAlt { ref_bases, .. } => String::from_utf8(ref_bases.clone())
            .map_err(|e| CoreError::Codec(format!("non-UTF8 REF: {e}")))?,
        _ => lookup_ext_str(primary, TAG_ORIG_REF).map_or_else(|| "N".to_owned(), str::to_owned),
    };

    let mut alts = Vec::with_capacity(recs.len().saturating_add(1));
    let mut gvcf_trailing: Option<String> = None;
    for rec in recs.iter().filter(|r| !r.is_reference_site()) {
        if gvcf_trailing.is_none()
            && let Some(tok) = lookup_ext_str(rec, TAG_GVCF_ALT)
        {
            gvcf_trailing = Some(tok.to_owned());
        }
        let alt_str = match &rec.payload {
            AllelePayload::LinearAlt { alt_bases, .. } => String::from_utf8(alt_bases.clone())
                .map_err(|e| CoreError::Codec(format!("non-UTF8 ALT: {e}")))?,
            AllelePayload::StructuralClaim {
                claim, length_bp, ..
            } => lookup_ext_str(rec, TAG_SYM_ALT).map_or_else(
                || {
                    if *length_bp < 0 {
                        "<DEL>".to_owned()
                    } else if *claim == SvClaim::Abundance {
                        "<CNV>".to_owned()
                    } else {
                        "<DUP>".to_owned()
                    }
                },
                str::to_owned,
            ),
            AllelePayload::NovelAssemblySeq {
                length_bp,
                inline_preview,
                ..
            } => {
                if !inline_preview.is_empty()
                    && u32::try_from(inline_preview.len()).ok() == Some(*length_bp)
                {
                    let inserted = String::from_utf8(inline_preview.clone())
                        .map_err(|e| CoreError::Codec(format!("non-UTF8 novel sequence: {e}")))?;
                    format!("{ref_str}{inserted}")
                } else {
                    "<INS>".to_owned()
                }
            }
            AllelePayload::RepeatDiplotype {
                star_allele_tag, ..
            } => star_allele_tag
                .clone()
                .unwrap_or_else(|| "<CNV>".to_owned()),
            AllelePayload::GraphWalk { .. } => "<ALT>".to_owned(),
        };
        alts.push(Some(alt_str));
    }

    let has_gvcf_alt = gvcf_trailing.is_some();
    if let Some(tok) = gvcf_trailing {
        alts.push(Some(tok));
    }
    Ok((ref_str, alts, has_gvcf_alt))
}

pub(super) fn build_variant_info(
    rec: &CapsuleVariantRecord,
    pos_0based: u32,
    ref_len: u32,
    header: &vcf::Header,
    alts: &AltMap,
) -> Info {
    let mut info = Info::default();
    if rec.partition == PartitionKind::SomaticDisjoint {
        info.insert("SOMATIC".to_owned(), Some(InfoValue::Flag));
    }
    for (raw_key, val) in &rec.ext_tags {
        if raw_key.starts_with(INTERNAL_EXT_PREFIX) || raw_key.starts_with(FORMAT_EXT_PREFIX) {
            continue;
        }
        let info_key = raw_key.strip_prefix(INFO_EXT_PREFIX).unwrap_or(raw_key);
        let coerced = coerce_info_value_for_header(info_key, ext_to_info_val(val), header);
        let arity = match header.infos().get(info_key).map(Map::number) {
            Some(InfoNumber::AlternateBases) => Some(AlleleArity::Alt),
            Some(InfoNumber::ReferenceAlternateBases) => Some(AlleleArity::RefAlt),
            Some(InfoNumber::Samples) => Some(AlleleArity::Genotype),
            _ => None,
        };
        let value = match arity {
            Some(arity) => select_info_array(coerced, arity, alts),
            None => Some(coerced),
        };
        if let Some(value) = value {
            info.insert(info_key.to_owned(), Some(value));
        }
    }

    match &rec.payload {
        AllelePayload::StructuralClaim { length_bp, .. } => {
            if info.get("END").is_none() && ref_len > 1 {
                let end_1based =
                    i32::try_from(pos_0based.saturating_add(ref_len)).unwrap_or(i32::MAX);
                info.insert(
                    "END".to_owned(),
                    Some(coerce_info_value_for_header(
                        "END",
                        InfoValue::Integer(end_1based),
                        header,
                    )),
                );
            }
            if info.get("SVLEN").is_none() && *length_bp != 0 {
                info.insert(
                    "SVLEN".to_owned(),
                    Some(svlen_info_value(*length_bp, header)),
                );
            }
        }
        AllelePayload::NovelAssemblySeq {
            length_bp,
            inline_preview,
            ..
        } => {
            let is_symbolic_ins = inline_preview.is_empty()
                || u32::try_from(inline_preview.len()).ok() != Some(*length_bp);
            if is_symbolic_ins && info.get("SVTYPE").is_none() {
                info.insert(
                    "SVTYPE".to_owned(),
                    Some(coerce_info_value_for_header(
                        "SVTYPE",
                        InfoValue::String("INS".to_owned()),
                        header,
                    )),
                );
            }
            if info.get("END").is_none() {
                let end_1based =
                    i32::try_from(pos_0based.saturating_add(ref_len.max(1))).unwrap_or(i32::MAX);
                info.insert(
                    "END".to_owned(),
                    Some(coerce_info_value_for_header(
                        "END",
                        InfoValue::Integer(end_1based),
                        header,
                    )),
                );
            }
            if info.get("SVLEN").is_none() {
                let svlen_i32 = i32::try_from(*length_bp).unwrap_or(i32::MAX);
                info.insert(
                    "SVLEN".to_owned(),
                    Some(svlen_info_value(svlen_i32, header)),
                );
            }
        }
        _ => {}
    }
    info
}

/// Reduces an allele-indexed `INFO` value to the exported alleles (`None` = not representable).
fn select_info_array(value: InfoValue, arity: AlleleArity, alts: &AltMap) -> Option<InfoValue> {
    let InfoValue::Array(array) = value else {
        return alts.select(&[value], arity, 2)?.into_iter().next();
    };
    Some(InfoValue::Array(match array {
        InfoArray::Integer(v) => InfoArray::Integer(alts.select(&v, arity, 2)?),
        InfoArray::Float(v) => InfoArray::Float(alts.select(&v, arity, 2)?),
        InfoArray::Character(v) => InfoArray::Character(alts.select(&v, arity, 2)?),
        InfoArray::String(v) => InfoArray::String(alts.select(&v, arity, 2)?),
    }))
}

fn svlen_info_value(svlen: i32, header: &vcf::Header) -> InfoValue {
    if header.infos().contains_key("SVLEN") {
        return coerce_info_value_for_header("SVLEN", InfoValue::Integer(svlen), header);
    }
    if header.file_format() >= FileFormat::new(4, 4) {
        InfoValue::Array(InfoArray::Integer(vec![Some(svlen)]))
    } else {
        InfoValue::Integer(svlen)
    }
}

pub(super) fn end_info_value(end: u32, header: &vcf::Header) -> InfoValue {
    let end = InfoValue::Integer(i32::try_from(end).unwrap_or(i32::MAX));
    coerce_info_value_for_header("END", end, header)
}

fn coerce_info_value_for_header(key: &str, val: InfoValue, header: &vcf::Header) -> InfoValue {
    let Some(hdr_info) = header.infos().get(key) else {
        return val;
    };
    let val = typed_info_list(val, hdr_info.ty());
    match hdr_info.number() {
        InfoNumber::Count(0) => InfoValue::Flag,
        InfoNumber::Count(1) => match val {
            InfoValue::Array(InfoArray::Integer(xs)) if xs.len() == 1 => xs
                .first()
                .copied()
                .flatten()
                .map_or(InfoValue::Integer(0), InfoValue::Integer),
            InfoValue::Array(InfoArray::Float(xs)) if xs.len() == 1 => xs
                .first()
                .copied()
                .flatten()
                .map_or(InfoValue::Float(0.0), InfoValue::Float),
            InfoValue::Array(InfoArray::String(xs)) if xs.len() == 1 => xs
                .first()
                .cloned()
                .flatten()
                .map_or_else(|| InfoValue::String(String::new()), InfoValue::String),
            other => other,
        },
        _ => match val {
            InfoValue::Integer(n) => InfoValue::Array(InfoArray::Integer(vec![Some(n)])),
            InfoValue::Float(f) => InfoValue::Array(InfoArray::Float(vec![Some(f)])),
            InfoValue::Character(c) => InfoValue::Array(InfoArray::Character(vec![Some(c)])),
            InfoValue::String(s) => InfoValue::Array(InfoArray::String(
                s.split(',').map(|item| Some(item.to_owned())).collect(),
            )),
            other => other,
        },
    }
}

fn lookup_ext_str<'a>(rec: &'a CapsuleVariantRecord, key: &str) -> Option<&'a str> {
    rec.ext_tags.iter().find_map(|(k, v)| {
        if k == key
            && let ExtTagValue::Str(s) = v
        {
            Some(s.as_str())
        } else {
            None
        }
    })
}

fn lookup_ext_int(rec: &CapsuleVariantRecord, key: &str) -> Option<i64> {
    rec.ext_tags.iter().find_map(|(k, v)| {
        if k == key
            && let ExtTagValue::Int(n) = v
        {
            Some(*n)
        } else {
            None
        }
    })
}

pub(super) fn ensure_header_definitions(header: &mut vcf::Header, records: &[RecordBuf]) {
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
        let fmt = header.file_format();
        for (key, opt_val) in rec.info().keys().zip(rec.info().values()) {
            if !header.infos().contains_key(key) {
                let map = default_info_header_map(key, fmt, opt_val);
                header.infos_mut().insert(key.clone(), map);
            }
        }
        for sample in rec.samples().values() {
            for (key, opt_val) in sample.keys().as_ref().iter().zip(sample.values().iter()) {
                let is_float = matches!(
                    opt_val,
                    Some(SampleValue::Float(_) | SampleValue::Array(Array::Float(_)))
                );
                let is_integer = matches!(
                    opt_val,
                    Some(SampleValue::Integer(_) | SampleValue::Array(Array::Integer(_)))
                );
                if let Some(map) = header.formats_mut().get_mut(key) {
                    if is_float {
                        *map.type_mut() = FormatType::Float;
                    } else if is_integer && map.ty() != FormatType::Float {
                        *map.type_mut() = FormatType::Integer;
                    }
                } else {
                    header.formats_mut().insert(
                        key.clone(),
                        default_format_header_map(key, opt_val.as_ref()),
                    );
                }
            }
        }
    }
}

fn default_info_header_map(
    key: &str,
    file_format: FileFormat,
    opt_val: Option<&InfoValue>,
) -> Map<HeaderInfo> {
    match key {
        "END" | "DP" => {
            Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::Integer, "Info integer")
        }
        "SVTYPE" => Map::<HeaderInfo>::new(
            InfoNumber::Count(1),
            InfoType::String,
            "Type of structural variant",
        ),
        "SVLEN" => {
            let num = if file_format >= FileFormat::new(4, 4) {
                InfoNumber::AlternateBases
            } else {
                InfoNumber::Unknown
            };
            Map::<HeaderInfo>::new(num, InfoType::Integer, "Length of structural variant")
        }
        "SVCLAIM" => Map::<HeaderInfo>::new(
            InfoNumber::AlternateBases,
            InfoType::String,
            "Structural variant claim",
        ),
        "SOMATIC" => {
            Map::<HeaderInfo>::new(InfoNumber::Count(0), InfoType::Flag, "Somatic mutation")
        }
        _ => opt_val.map_or_else(
            || Map::<HeaderInfo>::new(InfoNumber::Count(1), InfoType::String, "Info"),
            infer_info_header_map,
        ),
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
