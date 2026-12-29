//! How the lines of annotation files are read: `VCF` with VEP's `CSQ` (`vep` in gnomAD) or `SnpEff`'s
//! `ANN`, tables, and the other outputs of VEP.

use tracing::warn;
use warptile_io::ContigRegistry;

use crate::annotation_event::Event;
use crate::annotation_input::{AnnotationInput, Collected, Columns, InputOptions};
use crate::annotation_terms::{Definitions, entries, info_text, vep_numbers, vep_spelling};
use crate::annotation_vep::{VepJson, VepTable};

/// Built-in VCF fixed-column field names exposed via `--fields` and `--text-fields`.
const VCF_QUAL_FIELD: &str = "VCF_QUAL";
const VCF_FILTER_FIELD: &str = "VCF_FILTER";

/// The part of `text`, the value of numeric `field` in `INFO` with header `Number={number}`,
/// for alternate allele `nth` of `alts`.
///
/// - `Number=A`: exact per-alt indexing (`values.len() == alts`).
/// - `Number=R`: exact ref+alt indexing (`values.len() == alts + 1`, skipping ref at index 0).
/// - `Number=.`, `1`, fixed `N`, or other non-`A`/`R` values: returns the full string so
///   [`NumberRule::read`](crate::annotation_rules::NumberRule::read) aggregates across `&`, `,`,
///   and `;`-separated multi-transcript scores (such as `SnpSift` `dbNSFP`).
fn value_of_alt<'a>(
    field: &str,
    number: &str,
    text: &'a str,
    [nth, alts]: [usize; 2],
) -> Result<&'a str, String> {
    if text.is_empty() || text == "." {
        return Ok("");
    }
    let skipped = match number {
        "A" => 0,
        "R" => 1,
        _ => return Ok(text),
    };
    let values: Vec<&str> = text.split(',').collect();
    let expected = alts.saturating_add(skipped);
    values
        .get(nth.saturating_add(skipped))
        .copied()
        .filter(|_| values.len() == expected)
        .ok_or_else(|| {
            format!(
                "{field} has {} values for {alts} alternate alleles (Number={number})",
                values.len()
            )
        })
}

/// How the alleles of a `VCF` record are read, or of a line of VEP that stands for one.
pub struct RecordFields {
    pub columns: Columns,
    /// Name and `Number` of each numeric field.
    pub fields: Vec<(String, String)>,
    /// Name and `Number` of each text field.
    pub text_fields: Vec<(String, String)>,
}

/// A record with the entries of its transcripts.
pub struct Record<'r, 'a> {
    /// Contig, position, `REF`, `ALT`.
    pub site: [&'a str; 4],
    pub transcripts: &'r [Vec<&'a str>],
    /// Whether to leave out the alternate alleles that no transcript names, as other lines have them.
    pub only_named: bool,
}

impl RecordFields {
    /// Adds the alternate alleles of a record to `input`. `value_of` reads `INFO`.
    pub fn read<'a>(
        &self,
        record: &Record<'_, 'a>,
        value_of: &impl Fn(&str) -> Option<&'a str>,
        contigs: &ContigRegistry,
        input: &mut AnnotationInput,
    ) -> Result<(), String> {
        let columns = &self.columns;
        let ([chrom, pos, reference, alts], transcripts) = (record.site, record.transcripts);
        let contig = contigs.id_of(chrom);
        let alts: Vec<&str> = alts.split(',').collect();
        let spelled = vep_spelling(reference, &alts);
        let number = |t: &Vec<&str>| t.get(columns.allele_number?)?.parse::<usize>().ok();
        let largest = transcripts.iter().filter_map(number).max();
        let ordinals = vep_numbers(&alts, largest);
        for (i, alt) in alts.iter().enumerate() {
            if matches!(*alt, "*" | "." | "<*>" | "<NON_REF>") {
                continue;
            }
            let mut is_named = transcripts.is_empty();
            let mut collected = Collected::new(self.fields.len());
            let ordinal = ordinals.get(i).map(ToString::to_string);
            for entry in transcripts {
                let get = |c: Option<usize>| c.and_then(|c| entry.get(c)).copied();
                let applies = alts.len() == 1
                    || match get(columns.allele_number) {
                        Some(number) if !number.is_empty() => ordinal.as_deref() == Some(number),
                        _ => get(columns.allele)
                            .is_some_and(|a| a == *alt || Some(&a) == spelled.get(i)),
                    };
                if applies {
                    is_named = true;
                    collected.add(entry, columns)?;
                }
            }
            for ((value, (field, number)), (column, rule)) in collected
                .values
                .iter_mut()
                .zip(&self.fields)
                .zip(&columns.values)
            {
                if column.is_none()
                    && let Some(text) = value_of(field)
                {
                    *value = rule.read(value_of_alt(field, number, text, [i, alts.len()])?);
                }
            }
            for (field, ((name, number), (column, rule))) in
                self.text_fields.iter().zip(&columns.texts).enumerate()
            {
                if column.is_none()
                    && let Some(text) = value_of(name)
                {
                    let text = info_text(name, number, text, [i, alts.len()])?;
                    let terms = rule.terms(text).into_iter();
                    collected.texts.extend(terms.map(|term| (field, term)));
                }
            }
            if record.only_named && !is_named {
                continue;
            }
            if alt.starts_with('<') && !is_named {
                // VEP writes `deletion` for `<DEL>`, which can stand for two alleles.
                input.symbolic = input.symbolic.saturating_add(1);
                continue;
            }
            input.push(
                contig,
                [pos, reference, alt],
                Some(Event::of(value_of, i)),
                collected,
            )?;
        }
        Ok(())
    }
}

/// How the lines of a file are read.
pub enum Source {
    Vcf {
        /// `INFO` key of the transcripts, or `INFO` without any.
        key: &'static str,
        /// Number of fields of each of its entries.
        entry_fields: usize,
        record: RecordFields,
    },
    Table {
        columns: Columns,
        /// Contig, position, `REF`, `ALT`.
        site: [usize; 4],
    },
    /// The output of VEP with `--tab`.
    VepTable(VepTable),
    /// The output of VEP with `--json`.
    VepJson(VepJson),
}

impl Source {
    /// Reads the line with the column names.
    pub fn new(
        line: &str,
        definitions: &Definitions,
        options: InputOptions,
    ) -> Result<Self, String> {
        if line.starts_with('{') {
            return Ok(Self::VepJson(VepJson::new(options)));
        }
        let names: Vec<&str> = line.trim_start_matches('#').split('\t').collect();
        if line.starts_with("#Uploaded_variation") {
            return Ok(Self::VepTable(VepTable::new(&names, options)?));
        }
        let find = |name: &str| names.iter().position(|n| n.eq_ignore_ascii_case(name));
        let site = [find("CHROM"), find("POS"), find("REF"), find("ALT")];
        let [Some(chrom), Some(pos), Some(reference), Some(alt)] = site else {
            return Err("the columns CHROM, POS, REF and ALT are needed".to_owned());
        };
        let is_vcf = line.starts_with("#CHROM") && find("INFO").is_some();
        let in_info = |name: &String| is_vcf && definitions.info.contains_key(name);
        let in_numeric_vcf = |name: &String| in_info(name) || (is_vcf && name == VCF_QUAL_FIELD);
        let in_text_vcf = |name: &String| in_info(name) || (is_vcf && name == VCF_FILTER_FIELD);
        let (key, columns) = match &definitions.transcripts {
            _ if !is_vcf => {
                let spelling = ["", "", "CONSEQUENCE", "IMPACT", "GENE", "GENE_ID", "LOF"];
                (None, Columns::new(&names, options, spelling, is_vcf))
            }
            Some((key, names)) => {
                let names: Vec<&str> = names.iter().map(String::as_str).collect();
                let spelling = if *key == "ANN" {
                    [
                        "Allele",
                        "",
                        "Annotation",
                        "Annotation_Impact",
                        "Gene_Name",
                        "Gene_ID",
                        "",
                    ]
                } else {
                    [
                        "Allele",
                        "ALLELE_NUM",
                        "Consequence",
                        "IMPACT",
                        "SYMBOL",
                        "Gene",
                        "LoF",
                    ]
                };
                (Some(*key), Columns::new(&names, options, spelling, is_vcf))
            }
            // Such as the sites-only VCFs of ClinVar, gnomAD, or CADD.
            None if (!options.text_fields.is_empty() || !options.fields.is_empty())
                && options.fields.iter().all(in_numeric_vcf)
                && options.text_fields.iter().all(in_text_vcf) =>
            {
                warn!("no CSQ or ANN field is defined, so no genes and effects are imported");
                (Some("INFO"), Columns::new(&[], options, [""; 7], is_vcf))
            }
            None => {
                return Err(
                    "no CSQ (VEP) or ANN (SnpEff) field is defined in the header, so the file holds \
                     no annotation; `vep` needs the option --vcf"
                        .to_owned(),
                );
            }
        };
        let (fields, text_fields) = build_vcf_fields(is_vcf, definitions, options, &columns)?;
        if let (Some(flag), None) = (options.transcript_flag, columns.flag) {
            return Err(format!("the file has no transcript field {flag:?}"));
        }
        Ok(match key {
            Some(key) => Self::Vcf {
                key,
                entry_fields: definitions.transcripts.as_ref().map_or(0, |(_, n)| n.len()),
                record: RecordFields {
                    columns,
                    fields,
                    text_fields,
                },
            },
            None => Self::Table {
                columns,
                site: [chrom, pos, reference, alt],
            },
        })
    }

    /// What the file is made of: `CSQ`, `vep`, `ANN`, `INFO`, `table`, `vep --tab` or `vep --json`.
    pub const fn format(&self) -> &'static str {
        match self {
            Self::Vcf { key, .. } => key,
            Self::Table { .. } => "table",
            Self::VepTable(_) => "vep --tab",
            Self::VepJson(_) => "vep --json",
        }
    }

    /// Adds the alleles of a line to `input`.
    pub fn parse(
        &self,
        line: &str,
        contigs: &ContigRegistry,
        n_fields: usize,
        input: &mut AnnotationInput,
    ) -> Result<(), String> {
        if line.is_empty() {
            return Ok(());
        }
        match self {
            Self::Table { columns, site } => {
                let cells: Vec<&str> = line.split('\t').collect();
                let [Some(chrom), Some(pos), Some(reference), Some(alt)] =
                    site.map(|c| cells.get(c).copied())
                else {
                    return Err("too few columns".to_owned());
                };
                let mut collected = Collected::new(n_fields);
                collected.add(&cells, columns)?;
                input.push(contigs.id_of(chrom), [pos, reference, alt], None, collected)
            }
            Self::Vcf {
                key,
                entry_fields,
                record: fields,
            } => {
                // Genotypes after INFO are not looked at.
                let mut cells = line.splitn(9, '\t');
                let mut next = || cells.next().ok_or("fewer than eight columns");
                let (chrom, pos, _, reference) = (next()?, next()?, next()?, next()?);
                let (alts, qual, filter, info) = (next()?, next()?, next()?, next()?);
                let info: Vec<(&str, &str)> = info
                    .split(';')
                    .filter_map(|item| item.split_once('='))
                    .collect();
                let value_of = |name: &str| {
                    info.iter()
                        .find(|(k, _)| *k == name)
                        .map(|(_, v)| *v)
                        .or(match name {
                            VCF_QUAL_FIELD => Some(qual),
                            VCF_FILTER_FIELD => Some(filter),
                            _ => None,
                        })
                };
                let transcripts = if *entry_fields > 0 {
                    entries(value_of(key).unwrap_or(""), *entry_fields)
                } else {
                    Vec::new()
                };
                let record = Record {
                    site: [chrom, pos, reference, alts],
                    transcripts: &transcripts,
                    only_named: false,
                };
                fields.read(&record, &value_of, contigs, input)
            }
            Self::VepTable(table) => table.parse(line, contigs, input),
            Self::VepJson(json) => json.parse(line, contigs, input),
        }
    }
}

type FieldMetadata = (Vec<(String, String)>, Vec<(String, String)>);

fn build_vcf_fields(
    is_vcf: bool,
    definitions: &Definitions,
    options: InputOptions,
    columns: &Columns,
) -> Result<FieldMetadata, String> {
    let in_info = |name: &String| is_vcf && definitions.info.contains_key(name);
    for (field, (column, _)) in options.fields.iter().zip(&columns.values) {
        if column.is_none() && !(in_info(field) || (is_vcf && field == VCF_QUAL_FIELD)) {
            return Err(format!("the file has no field {field:?}"));
        }
    }
    for (field, (column, _)) in options.text_fields.iter().zip(&columns.texts) {
        if column.is_none() && !(in_info(field) || (is_vcf && field == VCF_FILTER_FIELD)) {
            return Err(format!("the file has no field {field:?}"));
        }
    }
    let fields = options
        .fields
        .iter()
        .map(|field| {
            let number = definitions.info.get(field).cloned().unwrap_or_else(|| {
                if field == VCF_QUAL_FIELD {
                    "1".to_owned()
                } else {
                    String::new()
                }
            });
            (field.clone(), number)
        })
        .collect();
    let mut text_fields = Vec::with_capacity(options.text_fields.len());
    for (field, (column, _)) in options.text_fields.iter().zip(&columns.texts) {
        let number = definitions.info.get(field).cloned().unwrap_or_else(|| {
            if field == VCF_FILTER_FIELD {
                "1".to_owned()
            } else {
                String::new()
            }
        });
        if column.is_none() && number == "0" {
            return Err(format!("{field:?} is a flag of INFO and has no text"));
        }
        text_fields.push((field.clone(), number));
    }
    Ok((fields, text_fields))
}
