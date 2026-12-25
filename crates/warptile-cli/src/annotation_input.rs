//! Reads annotated alleles: `VCF` with VEP's `CSQ` or `SnpEff`'s `ANN`, or a table.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::hash::Hash;
use std::io::BufRead;
use std::path::Path;

use warptile_core::{ContigId, CoreError, WindowId, normalize_linear_allele};
use warptile_io::{ContigRegistry, open_text};

use crate::annotation_layer::{Effect, Gene, GeneEffect, Impact, LofConfidence};

/// Alleles held in memory before they are matched with the store.
const MAX_HELD: usize = 1 << 16;

/// What to read besides genes and effects.
#[derive(Debug, Clone, Copy)]
pub struct InputOptions<'a> {
    /// Numeric fields of the transcripts (`CSQ`), of `INFO`, or of a table.
    pub fields: &'a [String],
    /// Use only transcripts with a value in this field, such as `MANE_SELECT`.
    pub transcript_flag: Option<&'a str>,
}

/// An annotated allele.
#[derive(Debug, Clone, PartialEq)]
pub struct AnnotatedAllele {
    pub pos_0based: u32,
    pub ref_bases: Vec<u8>,
    pub alt_bases: Vec<u8>,
    pub effects: Vec<GeneEffect>,
    /// One per field; `NaN` if missing.
    pub values: Vec<f32>,
}

/// Content of an annotation file.
#[derive(Debug, Default)]
pub struct AnnotationInput {
    /// Alleles by window, in input order, until the caller of [`read_annotations`] takes them.
    pub windows: BTreeMap<WindowId, Vec<AnnotatedAllele>>,
    held: usize,
    pub genes: Interner<Gene>,
    pub effects: Interner<Effect>,
    /// Header lines that name the annotator and its databases.
    pub versions: Vec<String>,
    pub alleles: u64,
    /// Alleles on contigs that the store does not know.
    pub unknown_contig: u64,
    /// Symbolic alleles and breakends, which cannot be matched by their bases, and telomeres.
    pub symbolic: u64,
}

/// Distinct values and their indices.
#[derive(Debug)]
pub struct Interner<T> {
    pub values: Vec<T>,
    index: HashMap<T, u32>,
}

impl<T> Default for Interner<T> {
    fn default() -> Self {
        Self {
            values: Vec::new(),
            index: HashMap::new(),
        }
    }
}

impl<T: Clone + Eq + Hash> Interner<T> {
    /// The value with `index`.
    pub fn get(&self, index: u32) -> Option<&T> {
        self.values.get(usize::try_from(index).ok()?)
    }

    /// Index of `value`, which is added if it is new.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] past `u32::MAX` values.
    pub fn index_of(&mut self, value: T) -> Result<u32, CoreError> {
        if let Some(&index) = self.index.get(&value) {
            return Ok(index);
        }
        let index = u32::try_from(self.values.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "annotation dictionary",
        })?;
        self.values.push(value.clone());
        self.index.insert(value, index);
        Ok(index)
    }
}

/// Fields of one transcript entry, as positions in it.
#[derive(Debug, Clone, Default)]
struct Columns {
    allele: Option<usize>,
    allele_number: Option<usize>,
    terms: Option<usize>,
    impact: Option<usize>,
    symbol: Option<usize>,
    gene_id: Option<usize>,
    lof: Option<usize>,
    flag: Option<usize>,
    /// Per requested field, its position in an entry; `None` for a field of `INFO`.
    values: Vec<Option<usize>>,
}

impl Columns {
    fn new(names: &[&str], options: InputOptions, spelling: [&str; 7]) -> Self {
        let find = |name: &str| names.iter().position(|n| n.eq_ignore_ascii_case(name));
        let [allele, allele_number, terms, impact, symbol, gene_id, lof] = spelling.map(find);
        Self {
            allele,
            allele_number,
            terms,
            impact,
            symbol,
            gene_id,
            lof,
            flag: options.transcript_flag.and_then(find),
            values: options.fields.iter().map(|f| find(f)).collect(),
        }
    }
}

/// Effects of one allele per gene, collected over transcripts.
#[derive(Default)]
struct Collected<'a> {
    genes: BTreeMap<(&'a str, &'a str), (Impact, LofConfidence, BTreeSet<&'a str>)>,
    values: Vec<f32>,
}

impl<'a> Collected<'a> {
    fn new(fields: usize) -> Self {
        Self {
            genes: BTreeMap::new(),
            values: vec![f32::NAN; fields],
        }
    }

    /// Adds one transcript, or one row of a table.
    fn add(&mut self, entry: &[&'a str], columns: &Columns) -> Result<(), String> {
        let get = |column: Option<usize>| {
            let text = column.and_then(|c| entry.get(c)).copied().unwrap_or("");
            if text == "." || text == "-" { "" } else { text }
        };
        if columns.flag.is_some() && get(columns.flag).is_empty() {
            return Ok(());
        }
        let id = get(columns.gene_id);
        let symbol = Some(get(columns.symbol)).filter(|s| !s.is_empty());
        let impact = get(columns.impact);
        let impact = Impact::parse(impact).ok_or_else(|| format!("unknown impact {impact:?}"))?;
        let lof = match get(columns.lof) {
            "HC" => LofConfidence::High,
            "" => LofConfidence::None,
            _ => LofConfidence::Low,
        };
        let gene = self.genes.entry((symbol.unwrap_or(id), id)).or_default();
        gene.0 = gene.0.max(impact);
        gene.1 = gene.1.max(lof);
        gene.2
            .extend(get(columns.terms).split('&').filter(|t| !t.is_empty()));
        for (value, column) in self.values.iter_mut().zip(&columns.values) {
            *value = value.max(largest_number(get(*column)));
        }
        Ok(())
    }

    fn intern(
        self,
        genes: &mut Interner<Gene>,
        effects: &mut Interner<Effect>,
    ) -> Result<(Vec<GeneEffect>, Vec<f32>), CoreError> {
        let mut out = Vec::with_capacity(self.genes.len());
        for ((symbol, id), (impact, lof, terms)) in self.genes {
            if id.is_empty() && symbol.is_empty() && impact == Impact::Unknown && terms.is_empty() {
                continue;
            }
            let terms: Vec<&str> = terms.into_iter().collect();
            out.push(GeneEffect {
                gene: genes.index_of(Gene {
                    symbol: symbol.to_owned(),
                    id: id.to_owned(),
                })?,
                effect: effects.index_of(Effect {
                    impact,
                    lof,
                    terms: terms.join("&"),
                })?,
            });
        }
        Ok((out, self.values))
    }
}

/// Largest of the numbers in `text`, which annotators separate by `&` when a value differs between
/// transcripts or records; `NaN` without any.
fn largest_number(text: &str) -> f32 {
    let numbers = text.split('&').filter_map(|t| t.parse::<f32>().ok());
    numbers.fold(f32::NAN, f32::max)
}

/// Adds the content of `path` to `input` and returns its format: `CSQ`, `ANN` or `table`. Calls
/// `take`, which empties [`AnnotationInput::windows`], after every [`MAX_HELD`] alleles and at the end.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] on input without
/// annotation, on a requested field that it lacks, and on malformed lines.
pub fn read_annotations(
    path: &Path,
    contigs: &ContigRegistry,
    options: InputOptions,
    input: &mut AnnotationInput,
    mut take: impl FnMut(&mut AnnotationInput) -> Result<(), CoreError>,
) -> Result<&'static str, CoreError> {
    let mut reader = open_text(path)?;
    let mut source: Option<Source> = None;
    let mut definitions = Definitions::default();
    let mut line = String::new();
    let mut number = 0_u64;
    loop {
        line.clear();
        let read = reader
            .read_line(&mut line)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        if read == 0 {
            break;
        }
        number = number.saturating_add(1);
        let text = line.trim_end_matches(['\n', '\r']);
        let result = if let Some(source) = &source {
            source.parse(text, contigs, options.fields.len(), input)
        } else if text.starts_with("##") {
            definitions.read(text, &mut input.versions);
            Ok(())
        } else {
            Source::new(text, &definitions, options).map(|new| source = Some(new))
        };
        result.map_err(|e| CoreError::Codec(format!("{} line {number}: {e}", path.display())))?;
        if input.held >= MAX_HELD {
            take(input)?;
            input.held = 0;
        }
    }
    take(input)?;
    input.held = 0;
    match source {
        Some(Source::Vcf { key, .. }) => Ok(key),
        Some(Source::Table { .. }) => Ok("table"),
        None => Err(CoreError::Codec(format!("{} is empty", path.display()))),
    }
}

/// What the meta-information lines of a `VCF` define.
#[derive(Default)]
struct Definitions {
    /// Entry fields of `CSQ` or `ANN`.
    transcripts: Option<(&'static str, Vec<String>)>,
    info: BTreeSet<String>,
}

impl Definitions {
    fn read(&mut self, line: &str, versions: &mut Vec<String>) {
        if ["##VEP", "##vep-rs", "##SnpEffVersion", "##SnpEffCmd"]
            .iter()
            .any(|p| line.starts_with(p))
        {
            versions.push(line.to_owned());
        }
        let Some(info) = line.strip_prefix("##INFO=<ID=") else {
            return;
        };
        let id = info.split(',').next().unwrap_or("");
        self.info.insert(id.to_owned());
        let names = |text: &str| -> Vec<String> {
            let text = text.trim_matches(['"', '>', '\'', ' ']);
            text.split('|').map(|n| n.trim().to_owned()).collect()
        };
        if id == "CSQ"
            && let Some((_, format)) = info.split_once("Format:")
        {
            self.transcripts = Some(("CSQ", names(format)));
        } else if id == "ANN"
            && self.transcripts.is_none()
            && let Some((_, format)) = info.split_once('\'')
        {
            self.transcripts = Some(("ANN", names(format)));
        }
    }
}

enum Source {
    Vcf {
        /// `INFO` key of the transcripts.
        key: &'static str,
        columns: Columns,
        fields: Vec<String>,
    },
    Table {
        columns: Columns,
        /// Contig, position, `REF`, `ALT`.
        site: [usize; 4],
    },
}

impl Source {
    /// Reads the line with the column names.
    fn new(line: &str, definitions: &Definitions, options: InputOptions) -> Result<Self, String> {
        let names: Vec<&str> = line.trim_start_matches('#').split('\t').collect();
        let find = |name: &str| names.iter().position(|n| n.eq_ignore_ascii_case(name));
        let site = [find("CHROM"), find("POS"), find("REF"), find("ALT")];
        let [Some(chrom), Some(pos), Some(reference), Some(alt)] = site else {
            return Err(
                if line.starts_with("#Uploaded_variation") || line.starts_with('{') {
                    "this output of `vep` does not state REF and ALT; run it with --vcf"
                } else {
                    "the columns CHROM, POS, REF and ALT are needed"
                }
                .to_owned(),
            );
        };
        let is_vcf = line.starts_with("#CHROM") && find("INFO").is_some();
        let (columns, source) = if is_vcf {
            let (key, names) = definitions.transcripts.as_ref().ok_or(
                "no CSQ (VEP) or ANN (SnpEff) field is defined in the header, so the file holds no \
                 annotation; `vep` needs the option --vcf",
            )?;
            let names: Vec<&str> = names.iter().map(String::as_str).collect();
            let spelling = if *key == "CSQ" {
                [
                    "Allele",
                    "ALLELE_NUM",
                    "Consequence",
                    "IMPACT",
                    "SYMBOL",
                    "Gene",
                    "LoF",
                ]
            } else {
                [
                    "Allele",
                    "",
                    "Annotation",
                    "Annotation_Impact",
                    "Gene_Name",
                    "Gene_ID",
                    "",
                ]
            };
            let columns = Columns::new(&names, options, spelling);
            let source = Self::Vcf {
                key,
                columns: columns.clone(),
                fields: options.fields.to_vec(),
            };
            (columns, source)
        } else {
            let spelling = ["", "", "CONSEQUENCE", "IMPACT", "GENE", "GENE_ID", "LOF"];
            let columns = Columns::new(&names, options, spelling);
            let source = Self::Table {
                columns: columns.clone(),
                site: [chrom, pos, reference, alt],
            };
            (columns, source)
        };
        for (field, column) in options.fields.iter().zip(&columns.values) {
            if column.is_none() && !(is_vcf && definitions.info.contains(field)) {
                return Err(format!("the file has no field {field:?}"));
            }
        }
        if let (Some(flag), None) = (options.transcript_flag, columns.flag) {
            return Err(format!("the file has no transcript field {flag:?}"));
        }
        Ok(source)
    }

    fn parse(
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
                input.push(contigs.id_of(chrom), [pos, reference, alt], collected)
            }
            Self::Vcf {
                key,
                columns,
                fields,
            } => {
                // Genotypes after INFO are not looked at.
                let mut cells = line.splitn(9, '\t');
                let mut next = || cells.next().ok_or("fewer than eight columns");
                let (chrom, pos, _, reference) = (next()?, next()?, next()?, next()?);
                let (alts, _, _, info) = (next()?, next()?, next()?, next()?);
                let contig = contigs.id_of(chrom);
                let info: Vec<(&str, &str)> = info
                    .split(';')
                    .filter_map(|item| item.split_once('='))
                    .collect();
                let value_of = |name: &str| info.iter().find(|(k, _)| *k == name).map(|(_, v)| *v);
                let transcripts: Vec<Vec<&str>> = value_of(key)
                    .unwrap_or("")
                    .split(',')
                    .filter(|t| !t.is_empty())
                    .map(|t| t.split('|').collect())
                    .collect();
                let alts: Vec<&str> = alts.split(',').collect();
                let spelled = vep_spelling(reference, &alts);
                let number = |t: &Vec<&str>| t.get(columns.allele_number?)?.parse::<usize>().ok();
                let largest = transcripts.iter().filter_map(number).max();
                let ordinals = vep_numbers(&alts, largest);
                for (i, alt) in alts.iter().enumerate() {
                    if matches!(*alt, "*" | "." | "<*>" | "<NON_REF>") {
                        continue;
                    }
                    let mut collected = Collected::new(n_fields);
                    let ordinal = ordinals.get(i).map(ToString::to_string);
                    for entry in &transcripts {
                        let get = |c: Option<usize>| c.and_then(|c| entry.get(c)).copied();
                        let applies = alts.len() == 1
                            || match get(columns.allele_number) {
                                Some(number) if !number.is_empty() => {
                                    ordinal.as_deref() == Some(number)
                                }
                                _ => get(columns.allele)
                                    .is_some_and(|a| a == *alt || Some(&a) == spelled.get(i)),
                            };
                        if applies {
                            collected.add(entry, columns)?;
                        }
                    }
                    for ((value, field), column) in
                        collected.values.iter_mut().zip(fields).zip(&columns.values)
                    {
                        if column.is_none() {
                            let per_alt: Vec<&str> =
                                value_of(field).unwrap_or("").split(',').collect();
                            let own = if per_alt.len() == alts.len() {
                                i
                            } else if per_alt.len() == 1 {
                                0
                            } else {
                                return Err(format!(
                                    "{field} has {} values for {} alternate alleles",
                                    per_alt.len(),
                                    alts.len()
                                ));
                            };
                            *value = largest_number(per_alt.get(own).copied().unwrap_or(""));
                        }
                    }
                    input.push(contig, [pos, reference, alt], collected)?;
                }
                Ok(())
            }
        }
    }
}

/// The `ALLELE_NUM` of each allele of a record, given the largest one in it. VEP counts an allele
/// that is listed twice once, but with `--minimal` it numbers all by position.
fn vep_numbers(alts: &[&str], largest: Option<usize>) -> Vec<usize> {
    let mut distinct: Vec<&str> = Vec::new();
    let mut out = Vec::with_capacity(alts.len());
    for alt in alts {
        let known = distinct.iter().position(|d| d.eq_ignore_ascii_case(alt));
        let before = known.unwrap_or(distinct.len());
        if known.is_none() {
            distinct.push(alt);
        }
        out.push(before.saturating_add(1));
    }
    if largest > Some(distinct.len()) {
        return (1..=alts.len()).collect();
    }
    out
}

/// How VEP names each allele of a record: without the first base if any allele is an insertion or
/// deletion and all share that base.
fn vep_spelling<'a>(reference: &str, alts: &[&'a str]) -> Vec<&'a str> {
    let indel = alts
        .iter()
        .any(|a| !a.starts_with(['<', '*']) && a.len() != reference.len());
    let first = reference.get(..1).unwrap_or("");
    let shared = alts
        .iter()
        .all(|a| a.starts_with(['<', '*']) || a.starts_with(first));
    alts.iter()
        .map(|a| {
            if !(indel && shared) || a.starts_with(['<', '*']) {
                return *a;
            }
            Some(a.get(1..).unwrap_or(""))
                .filter(|rest| !rest.is_empty())
                .unwrap_or("-")
        })
        .collect()
}

impl AnnotationInput {
    fn push(
        &mut self,
        contig: Option<ContigId>,
        [pos, reference, alt]: [&str; 3],
        collected: Collected<'_>,
    ) -> Result<(), String> {
        self.alleles = self.alleles.saturating_add(1);
        let position = pos.parse::<u32>();
        let position = position.map_err(|_| format!("invalid position {pos:?}"))?;
        let Some(contig) = contig else {
            self.unknown_contig = self.unknown_contig.saturating_add(1);
            return Ok(());
        };
        let is_sequence = |t: &str| !t.is_empty() && t.bytes().all(|b| b.is_ascii_alphabetic());
        // Position 0 is the telomere, at which the store holds no alleles.
        let position = position
            .checked_sub(1)
            .filter(|_| is_sequence(reference) && is_sequence(alt));
        let Some(position) = position else {
            self.symbolic = self.symbolic.saturating_add(1);
            return Ok(());
        };
        let (pos_0based, ref_bases, alt_bases) =
            normalize_linear_allele(position, reference.as_bytes(), alt.as_bytes());
        let (effects, values) = collected
            .intern(&mut self.genes, &mut self.effects)
            .map_err(|e| e.to_string())?;
        self.held = self.held.saturating_add(1);
        let window = WindowId::from_linear_pos(contig, pos_0based).0;
        self.windows
            .entry(window)
            .or_default()
            .push(AnnotatedAllele {
                pos_0based,
                ref_bases,
                alt_bases,
                effects,
                values,
            });
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_alleles_have_one_number() {
        assert_eq!(vep_numbers(&["G", "T", "*", "A"], Some(4)), [1, 2, 3, 4]);
        assert_eq!(vep_numbers(&["G", "g", "T", "G"], Some(2)), [1, 1, 2, 1]);
        assert_eq!(vep_numbers(&["T", "T", "AG"], Some(3)), [1, 2, 3]);
    }
}
