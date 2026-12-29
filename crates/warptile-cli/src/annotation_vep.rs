//! The outputs of VEP and vep-rs with `--tab` and `--json`.

use std::borrow::Cow;
use std::sync::atomic::{AtomicBool, Ordering};

use serde_json::{Map, Value};
use warptile_io::ContigRegistry;

use crate::annotation_formats::{NumericField, Record, RecordFields};
use crate::annotation_input::{AnnotationInput, Columns, InputOptions};

/// What `CSQ` calls the fields that every import reads.
pub const CSQ_FIELDS: [&str; 7] = [
    "Allele",
    "ALLELE_NUM",
    "Consequence",
    "IMPACT",
    "SYMBOL",
    "Gene",
    "LoF",
];

/// Columns of the table that state the allele. `Allele` is one of [`CSQ_FIELDS`].
pub const SITE_FIELDS: [&str; 3] = ["Uploaded_variation", "Location", "UPLOADED_ALLELE"];

fn record_fields(columns: Columns, options: InputOptions) -> RecordFields {
    let fields = options.fields.iter();
    let texts = options.text_fields.iter();
    RecordFields {
        columns,
        fields: fields
            .map(|name| NumericField::new(name.clone(), String::new()))
            .collect(),
        text_fields: texts.map(|name| (name.clone(), String::new())).collect(),
    }
}

/// Text as `CSQ` has it, so that it is divided into the same terms.
fn as_in_csq(text: Cow<'_, str>) -> Cow<'_, str> {
    if text.contains([',', '|', ' ']) {
        text.replace([',', '|'], "&").replace(' ', "_").into()
    } else {
        text
    }
}

fn borrowed<'t>(entry: &'t [Cow<'_, str>]) -> Vec<&'t str> {
    entry.iter().map(AsRef::as_ref).collect()
}

/// The table that `--tab` writes, with a line per allele and transcript.
pub struct VepTable {
    /// `Uploaded_variation`.
    name: usize,
    location: usize,
    allele: usize,
    /// `UPLOADED_ALLELE`.
    alleles: Option<usize>,
    record: RecordFields,
}

/// The position of `REF/ALT` in a `VCF`, given the span that VEP states and the spelling of one of
/// the alternate alleles there. VEP leaves out bases that all alleles begin with. What remains of `REF`
/// has to fill the span, or has no base, and the span is that of the bases beside the insertion.
fn position_of(alleles: &str, [start, end]: [u32; 2], spelled: &str) -> Option<u32> {
    let (reference, alts) = alleles.split_once('/')?;
    let alts = || alts.split('/').filter(|alt| !alt.starts_with('*'));
    (0..=reference.len()).find_map(|left_out| {
        let (shared, rest) = reference.split_at_checked(left_out)?;
        let is_spelled = |alt: &str| {
            let rest = alt.strip_prefix(shared).unwrap_or("");
            spelled == if rest.is_empty() { "-" } else { rest }
        };
        let last = rest.len().checked_sub(1).unwrap_or(1);
        let fits = end.checked_sub(start) == u32::try_from(last).ok();
        let is_right = fits && alts().all(|alt| alt.starts_with(shared)) && alts().any(is_spelled);
        let first = start.checked_add(u32::from(rest.is_empty()))?;
        let pos = first.checked_sub(u32::try_from(left_out).ok()?);
        pos.filter(|_| is_right)
    })
}

/// An allele that VEP shortened, so that its position is not that of the `VCF`.
fn is_shortened(alleles: &str) -> bool {
    let first = alleles.chars().next();
    let mut each = alleles.split('/');
    let reference = each.next().unwrap_or("");
    let is_other = |a: &str| a.len() != reference.len() && !a.starts_with(first.unwrap_or('-'));
    let is_sequence = |a: &&str| a.bytes().all(|b| b.is_ascii_alphabetic() || b == b'-');
    alleles.split('/').any(|a| a == "-") || each.filter(is_sequence).any(is_other)
}

impl VepTable {
    /// Reads the names of the columns.
    pub fn new(names: &[&str], options: InputOptions) -> Result<Self, String> {
        let find = |name: &str| names.iter().position(|n| n.eq_ignore_ascii_case(name));
        let needed = ["Uploaded_variation", "Location", "Allele"];
        let [Some(name), Some(location), Some(allele)] = needed.map(find) else {
            return Err(format!("the columns {} are needed", needed.join(", ")));
        };
        if find("Extra").is_some() {
            return Err(
                "this is the default output of `vep`; run it with --json, --vcf or --tab"
                    .to_owned(),
            );
        }
        let mut asked = options.fields.iter().chain(options.text_fields);
        if let Some(field) = asked.find(|field| find(field).is_none()) {
            return Err(format!("the file has no field {field:?}"));
        }
        if let Some(flag) = options.transcript_flag.filter(|flag| find(flag).is_none()) {
            return Err(format!("the file has no transcript field {flag:?}"));
        }
        Ok(Self {
            name,
            location,
            allele,
            alleles: find("UPLOADED_ALLELE"),
            record: record_fields(Columns::new(names, options, CSQ_FIELDS, true), options),
        })
    }

    /// The position, `REF` and `ALT` of the `VCF` that VEP read. `None` if a line with
    /// `UPLOADED_ALLELE` does not state them, as of structural variants with an identifier.
    fn site<'a>(
        &self,
        cells: &[&'a str],
        contig: &str,
        range: [&str; 2],
    ) -> Result<Option<(u32, &'a str)>, String> {
        let cell = |at: usize| cells.get(at).copied().unwrap_or("");
        let uploaded = self.alleles.map(cell);
        if let Some(alleles) = uploaded.filter(|a| a.contains('/')) {
            let [start, end] = range.map(str::parse);
            let (Ok(start), Ok(end)) = (start, end) else {
                return Err(format!("invalid Location {range:?}"));
            };
            let pos = position_of(alleles, [start, end], cell(self.allele));
            return Ok(pos.map(|pos| (pos, alleles)));
        }
        // `21_15120_TCC/T`, if the record had no identifier.
        let name = cell(self.name);
        let named = || {
            let (pos, alleles) = name
                .strip_prefix(contig)?
                .strip_prefix('_')?
                .split_once('_')?;
            let is_whole = alleles.contains('/') && !is_shortened(alleles);
            Some((pos.parse().ok().filter(|_| is_whole)?, alleles))
        };
        match named() {
            None if uploaded.is_none() => Err(format!(
                "{name:?} does not state position and alleles as in the VCF; run `vep` with \
                 --uploaded_allele, or with --json or --vcf"
            )),
            site => Ok(site),
        }
    }

    /// Adds the allele of a line to `input`.
    pub fn parse(
        &self,
        line: &str,
        contigs: &ContigRegistry,
        input: &mut AnnotationInput,
    ) -> Result<(), String> {
        let cells: Vec<&str> = line.split('\t').collect();
        let location = cells.get(self.location).and_then(|l| l.rsplit_once(':'));
        let (contig, range) = location.ok_or("no Location")?;
        let (start, end) = range.split_once('-').unwrap_or((range, range));
        let Some((pos, alleles)) = self.site(&cells, contig, [start, end])? else {
            input.symbolic = input.symbolic.saturating_add(1);
            return Ok(());
        };
        let (reference, alts) = alleles.split_once('/').unwrap_or_default();
        let alts = alts.replace('/', ",");
        let entry: Vec<Cow<str>> = cells.iter().map(|c| as_in_csq((*c).into())).collect();
        let record = Record {
            site: [contig, &pos.to_string(), reference, &alts],
            transcripts: &[borrowed(&entry)],
            only_named: true,
        };
        let value_of = |name: &str| (name == "END").then_some(end);
        self.record.read(&record, &value_of, contigs, input)
    }
}

/// Name of a field.
struct Name {
    given: String,
    lower_case: String,
    /// Whether any record had it.
    is_known: AtomicBool,
}

/// The lines that `--json` writes, one per record.
pub struct VepJson {
    /// The entries that [`Columns`] refers to.
    names: Vec<Name>,
    record: RecordFields,
}

/// Lists of a record with an entry per allele and feature.
const FEATURES: [&str; 4] = [
    "transcript_consequences",
    "regulatory_feature_consequences",
    "motif_feature_consequences",
    "intergenic_consequences",
];

fn text_of(value: &Value) -> Cow<'_, str> {
    match value {
        Value::String(text) => as_in_csq(text.into()),
        Value::Array(terms) => {
            let terms: Vec<Cow<str>> = terms.iter().map(text_of).collect();
            terms.join("&").into()
        }
        Value::Number(number) => number.to_string().into(),
        _ => "".into(),
    }
}

/// The field that `CSQ` calls `name`, which is in lower case here.
fn field_of<'a>(entry: &'a Map<String, Value>, name: &str) -> Cow<'a, str> {
    let known = match name {
        "allele" => "variant_allele",
        "consequence" => "consequence_terms",
        "symbol" => "gene_symbol",
        "gene" => "gene_id",
        "ensp" => "protein_id",
        name => name,
    };
    if let Some(value) = entry.get(known) {
        return if known == "canonical" {
            "YES".into()
        } else {
            text_of(value)
        };
    }
    if matches!(name, "sift" | "polyphen") {
        let part = |part: &str| entry.get(&format!("{name}_{part}")).map(text_of);
        let (word, score) = (part("prediction"), part("score"));
        return match (word, score) {
            (Some(word), Some(score)) => format!("{word}({score})").into(),
            (word, score) => word.or(score).unwrap_or_default(),
        };
    }
    // Plugins write other cases, and objects such as {"spliceai": {"DS_AG": 0.1}} for
    // SpliceAI_pred_DS_AG.
    let is_member = |object: &str, key: &str| {
        let key = key.to_ascii_lowercase();
        let part = name
            .strip_suffix(&*key)
            .and_then(|rest| rest.strip_suffix('_'));
        name == key || part.is_some_and(|rest| rest.starts_with(&*object.to_ascii_lowercase()))
    };
    let found = entry.iter().find_map(|(key, value)| match value {
        Value::Object(members) => members
            .iter()
            .find(|(k, _)| is_member(key, k))
            .map(|(_, v)| v),
        _ => key.eq_ignore_ascii_case(name).then_some(value),
    });
    found.map(text_of).unwrap_or_default()
}

impl VepJson {
    pub fn new(options: InputOptions) -> Self {
        let mut names = CSQ_FIELDS.to_vec();
        names.extend(
            options
                .fields
                .iter()
                .chain(options.text_fields)
                .map(String::as_str),
        );
        names.extend(options.transcript_flag);
        Self {
            record: record_fields(Columns::new(&names, options, CSQ_FIELDS, true), options),
            names: names
                .into_iter()
                .map(|name| Name {
                    given: name.to_owned(),
                    lower_case: name.to_ascii_lowercase(),
                    is_known: AtomicBool::new(false),
                })
                .collect(),
        }
    }

    /// Fields that were asked for and are in no record that was read.
    pub fn missing(&self) -> Vec<&str> {
        let asked = self.names.iter().skip(CSQ_FIELDS.len());
        let missing = asked.filter(|name| !name.is_known.load(Ordering::Relaxed));
        missing.map(|name| name.given.as_str()).collect()
    }

    /// Adds the alleles of a line to `input`.
    pub fn parse(
        &self,
        line: &str,
        contigs: &ContigRegistry,
        input: &mut AnnotationInput,
    ) -> Result<(), String> {
        let line: Map<String, Value> = serde_json::from_str(line).map_err(|e| e.to_string())?;
        // The `VCF` record as VEP read it, so the alleles are the exact ones.
        let read = line.get("input").and_then(Value::as_str).unwrap_or("");
        let cells: Vec<&str> = if read.contains('\t') {
            read.split('\t').collect()
        } else {
            read.split_ascii_whitespace().collect()
        };
        let [chrom, pos, _, reference, alts, ..] = *cells else {
            return Err("`input` is not a record of a VCF, which `vep` has to read".to_owned());
        };
        let entries = FEATURES
            .iter()
            .filter_map(|list| line.get(*list)?.as_array())
            .flatten();
        let entries = entries.filter_map(Value::as_object).map(|entry| {
            let field = |name: &Name| {
                let text = field_of(entry, &name.lower_case);
                if !text.is_empty() && !name.is_known.load(Ordering::Relaxed) {
                    name.is_known.store(true, Ordering::Relaxed);
                }
                text
            };
            self.names.iter().map(field).collect()
        });
        let entries: Vec<Vec<Cow<str>>> = entries.collect();
        let transcripts: Vec<Vec<&str>> = entries.iter().map(|entry| borrowed(entry)).collect();
        let info = cells.get(7).copied().unwrap_or("");
        let value_of = |name: &str| {
            let mut items = info.split(';').filter_map(|item| item.split_once('='));
            items.find(|(key, _)| *key == name).map(|(_, value)| value)
        };
        let record = Record {
            site: [chrom, pos, reference, alts],
            transcripts: &transcripts,
            only_named: false,
        };
        self.record.read(&record, &value_of, contigs, input)
    }
}

#[cfg(test)]
mod tests {
    use super::position_of;

    #[test]
    fn positions_follow_from_the_span() {
        let position = |alleles, start, end, spelled| position_of(alleles, [start, end], spelled);
        assert_eq!(position("G/A", 100, 100, "A"), Some(100));
        assert_eq!(position("AA/GG", 100, 101, "GG"), Some(100));
        // Insertions: the bases on both sides.
        assert_eq!(position("G/GGATC", 100, 101, "GATC"), Some(100));
        assert_eq!(position("AC/ACT", 101, 102, "T"), Some(100));
        assert_eq!(position("TTAT/T", 101, 103, "-"), Some(100));
        assert_eq!(position("ACACA/AC", 102, 104, "-"), Some(100));
        assert_eq!(position("ACACA/AC", 101, 104, "C"), Some(100));
        assert_eq!(position("TCC/T/TTTCC", 101, 102, "TTCC"), Some(100));
        assert_eq!(position("ATG/A/GTG", 100, 102, "GTG"), Some(100));
        // Two bases that remain are no insertion.
        assert_eq!(position("AAA/A", 101, 102, "-"), Some(100));
        assert_eq!(position("G/A", 100, 100, "T"), None);
        assert_eq!(position("G/A", 100, 101, "A"), None);
    }
}
