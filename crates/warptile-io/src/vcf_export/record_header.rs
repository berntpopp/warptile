//! VCF header definition synthesis and 1-based position conversion for capsule export.

use noodles::core::Position;
use noodles::vcf;
use noodles::vcf::header::FileFormat;
use noodles::vcf::header::record::value::Map;
use noodles::vcf::header::record::value::map::format::Type as FormatType;
use noodles::vcf::header::record::value::map::info::{Number as InfoNumber, Type as InfoType};
use noodles::vcf::header::record::value::map::{Contig, Filter, Info as HeaderInfo};
use noodles::vcf::variant::record_buf::RecordBuf;
use noodles::vcf::variant::record_buf::info::field::Value as InfoValue;
use noodles::vcf::variant::record_buf::info::field::value::Array as InfoArray;
use noodles::vcf::variant::record_buf::samples::sample::Value as SampleValue;
use noodles::vcf::variant::record_buf::samples::sample::value::Array;
use warptile_core::CoreError;

use super::super::sample::default_format_header_map;

pub(in crate::vcf_export) fn ensure_header_definitions(
    header: &mut vcf::Header,
    records: &[RecordBuf],
) {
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

pub(in crate::vcf_export) fn to_noodles_pos(pos_0based: u32) -> Result<Position, CoreError> {
    let pos_1based = usize::try_from(pos_0based)
        .ok()
        .and_then(|p| p.checked_add(1))
        .ok_or(CoreError::IntegerOverflow {
            context: "VCF 1-based position",
        })?;
    Position::try_from(pos_1based)
        .map_err(|e| CoreError::Codec(format!("invalid VCF position {pos_1based}: {e}")))
}
