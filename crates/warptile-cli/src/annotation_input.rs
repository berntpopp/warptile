//! Reads annotated alleles: `VCF` with VEP's `CSQ` (`vep` in gnomAD) or `SnpEff`'s `ANN`, or a table.

use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use rayon::prelude::*;
use tracing::warn;
use warptile_core::{ContigId, CoreError, WindowId, normalize_linear_allele};
use warptile_io::{ContigRegistry, normalize_alt_bytes};

use crate::annotation_event::Event;
pub use crate::annotation_interner::Interner;
use crate::annotation_layer::{Effect, Gene, GeneEffect, Impact, LofConfidence};
use crate::annotation_rules::NumberRule;
use crate::annotation_terms::{
    Definitions, Origin, TermRule, entries, info_text, vep_numbers, vep_spelling,
};

/// What to read besides genes and effects.
#[derive(Debug, Clone, Copy)]
pub struct InputOptions<'a> {
    /// Numeric fields of the transcripts (`CSQ`), of `INFO`, or of a table.
    pub fields: &'a [String],
    /// Which number counts, per numeric field.
    pub rules: &'a [NumberRule],
    /// Text fields of the same places.
    pub text_fields: &'a [String],
    /// Use only transcripts with a value in this field, such as `MANE_SELECT`.
    pub transcript_flag: Option<&'a str>,
}

/// An annotated allele.
#[derive(Debug, Clone, PartialEq)]
pub struct AnnotatedAllele {
    pub pos_0based: u32,
    pub ref_bases: Vec<u8>,
    pub alt_bases: Vec<u8>,
    /// The reference bases that a symbolic allele spans.
    pub span: Option<u32>,
    pub effects: Vec<GeneEffect>,
    /// One per field, `NaN` if missing: first those of the allele as such, then those of each entry of
    /// `effects`.
    pub numbers: Vec<f32>,
    pub texts: Vec<AlleleText>,
}

/// A value of a text field.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlleleText {
    /// Position in [`InputOptions::text_fields`].
    pub field: usize,
    /// Index of the gene that the value is about; `None` if it is stated for the allele as such.
    pub gene: Option<u32>,
    pub value: Arc<str>,
}

/// Content of an annotation file.
#[derive(Debug, Default)]
pub struct AnnotationInput {
    /// Alleles by window, in input order, until the caller of
    /// [`read_annotations`](crate::annotation_read::read_annotations) takes them.
    pub windows: BTreeMap<WindowId, Vec<AnnotatedAllele>>,
    pub genes: Interner<Gene>,
    pub effects: Interner<Effect>,
    /// Header lines that name the annotator and its databases.
    pub versions: Vec<String>,
    pub alleles: u64,
    /// Alleles on contigs that the store does not know.
    pub unknown_contig: u64,
    /// Symbolic alleles of tables, which do not state their end, and those that no transcript of a
    /// record with several alleles names; also telomeres.
    pub symbolic: u64,
}

/// Fields of one transcript entry, as positions in it.
#[derive(Debug, Clone, Default)]
pub struct Columns {
    allele: Option<usize>,
    allele_number: Option<usize>,
    terms: Option<usize>,
    impact: Option<usize>,
    symbol: Option<usize>,
    gene_id: Option<usize>,
    lof: Option<usize>,
    flag: Option<usize>,
    /// Per requested field, its position in an entry; `None` for a field of `INFO`.
    values: Vec<(Option<usize>, NumberRule)>,
    /// The same for the text fields, and how to divide them.
    texts: Vec<(Option<usize>, TermRule)>,
}

impl Columns {
    fn new(names: &[&str], options: InputOptions, spelling: [&str; 7], is_vcf: bool) -> Self {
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
            values: options
                .fields
                .iter()
                .zip(options.rules)
                .map(|(name, rule)| (find(name), *rule))
                .collect(),
            texts: options
                .text_fields
                .iter()
                .map(|name| {
                    let column = find(name);
                    let origin = match column {
                        _ if !is_vcf => Origin::Table,
                        Some(_) => Origin::Transcript,
                        None => Origin::Info,
                    };
                    (column, TermRule::new(name, origin))
                })
                .collect(),
        }
    }

    /// Whether entries name the gene that they are about.
    const fn have_genes(&self) -> bool {
        self.symbol.is_some() || self.gene_id.is_some()
    }
}

/// Values of the text fields, with the position of the field.
type Texts<'a> = BTreeSet<(usize, Cow<'a, str>)>;

/// What the transcripts of one gene say about an allele.
#[derive(Default)]
struct OfGene<'a> {
    impact: Impact,
    lof: LofConfidence,
    terms: BTreeSet<&'a str>,
    texts: Texts<'a>,
    /// One per numeric field; `NaN` if missing.
    values: Vec<f32>,
}

/// The contents of [`AnnotatedAllele::effects`], [`AnnotatedAllele::numbers`] and
/// [`AnnotatedAllele::texts`].
type Interned = (Vec<GeneEffect>, Vec<f32>, Vec<AlleleText>);

/// What is said about one allele, collected over transcripts.
#[derive(Default)]
struct Collected<'a> {
    /// By symbol and stable identifier.
    genes: BTreeMap<(&'a str, &'a str), OfGene<'a>>,
    /// Numbers that are not about one gene.
    values: Vec<f32>,
    /// The same for texts.
    texts: Texts<'a>,
}

impl<'a> Collected<'a> {
    fn new(fields: usize) -> Self {
        Self {
            values: vec![f32::NAN; fields],
            ..Self::default()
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
            "LC" => LofConfidence::Low,
            // Also LOFTEE's `OS`, a splice change that it does not call a loss of function.
            _ => LofConfidence::None,
        };
        let gene = self.genes.entry((symbol.unwrap_or(id), id)).or_default();
        gene.impact = gene.impact.max(impact);
        gene.lof = gene.lof.max(lof);
        // Tables of VEP have commas. No term of the Sequence Ontology has one.
        let terms = get(columns.terms).split(['&', ',']).map(str::trim);
        gene.terms.extend(terms.filter(|t| !t.is_empty()));
        // An entry without a gene, such as one of a regulatory region, is not about the other genes.
        let (texts, values) = if columns.have_genes() {
            gene.values.resize(columns.values.len(), f32::NAN);
            (&mut gene.texts, &mut gene.values)
        } else {
            (&mut self.texts, &mut self.values)
        };
        for (field, (column, rule)) in columns.texts.iter().enumerate() {
            let terms = rule.terms(get(*column));
            texts.extend(terms.into_iter().map(|term| (field, term)));
        }
        for (value, (column, rule)) in values.iter_mut().zip(&columns.values) {
            *value = rule.pick(*value, rule.read(get(*column)));
        }
        Ok(())
    }

    fn intern(
        self,
        genes: &mut Interner<Gene>,
        effects: &mut Interner<Effect>,
    ) -> Result<Interned, CoreError> {
        let mut numbers = self.values;
        let n_fields = numbers.len();
        let text = |gene, (field, value): (usize, Cow<'a, str>)| AlleleText {
            field,
            gene,
            value: Arc::from(value),
        };
        let mut texts: Vec<AlleleText> = self.texts.into_iter().map(|t| text(None, t)).collect();
        let mut out = Vec::with_capacity(self.genes.len());
        for ((symbol, id), of_gene) in self.genes {
            let is_unnamed = id.is_empty() && symbol.is_empty();
            let OfGene { impact, lof, .. } = of_gene;
            let says_nothing = impact == Impact::Unknown
                && of_gene.terms.is_empty()
                && of_gene.texts.is_empty()
                && of_gene.values.iter().all(|v| v.is_nan());
            if is_unnamed && says_nothing {
                continue;
            }
            let terms: Vec<&str> = of_gene.terms.into_iter().collect();
            let gene = genes.index_of(Gene {
                symbol: symbol.to_owned(),
                id: id.to_owned(),
            })?;
            let missing = n_fields.saturating_sub(of_gene.values.len());
            numbers.extend(of_gene.values);
            numbers.extend(std::iter::repeat_n(f32::NAN, missing));
            texts.extend(of_gene.texts.into_iter().map(|t| text(Some(gene), t)));
            out.push(GeneEffect {
                gene,
                effect: effects.index_of(Effect {
                    impact,
                    lof,
                    terms: terms.join("&"),
                })?,
            });
        }
        Ok((out, numbers, texts))
    }
}

/// The part of `text`, the value of `field` in `INFO`, for alternate allele `nth` of `alts`: its own or
/// the one of all.
fn value_of_alt<'a>(
    field: &str,
    text: &'a str,
    [nth, alts]: [usize; 2],
) -> Result<&'a str, String> {
    let values: Vec<&str> = text.split(',').collect();
    let own = match values.len() {
        n if n == alts => nth,
        1 => 0,
        n => {
            return Err(format!(
                "{field} has {n} values for {alts} alternate alleles"
            ));
        }
    };
    Ok(values.get(own).copied().unwrap_or(""))
}

/// How the lines of a file are read.
pub(crate) enum Source {
    Vcf {
        /// `INFO` key of the transcripts, or `INFO` without any.
        key: &'static str,
        /// Number of fields of each of its entries.
        entry_fields: usize,
        columns: Columns,
        fields: Vec<String>,
        /// Name and `Number` of each text field.
        text_fields: Vec<(String, String)>,
    },
    Table {
        columns: Columns,
        /// Contig, position, `REF`, `ALT`.
        site: [usize; 4],
    },
}

impl Source {
    /// Reads the line with the column names.
    pub fn new(
        line: &str,
        definitions: &Definitions,
        options: InputOptions,
    ) -> Result<Self, String> {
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
        let in_info = |name: &String| is_vcf && definitions.info.contains_key(name);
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
            // Such as the file of ClinVar.
            None if !options.text_fields.is_empty() && options.text_fields.iter().all(in_info) => {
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
        let numbers = columns.values.iter().map(|(column, _)| *column);
        let numbers = options.fields.iter().zip(numbers);
        let texts = columns.texts.iter().map(|(column, _)| *column);
        for (field, column) in numbers.chain(options.text_fields.iter().zip(texts)) {
            if column.is_none() && !in_info(field) {
                return Err(format!("the file has no field {field:?}"));
            }
        }
        let mut text_fields = Vec::with_capacity(options.text_fields.len());
        for (field, (column, _)) in options.text_fields.iter().zip(&columns.texts) {
            let number = definitions.info.get(field).cloned().unwrap_or_default();
            if column.is_none() && number == "0" {
                return Err(format!("{field:?} is a flag of INFO and has no text"));
            }
            text_fields.push((field.clone(), number));
        }
        if let (Some(flag), None) = (options.transcript_flag, columns.flag) {
            return Err(format!("the file has no transcript field {flag:?}"));
        }
        Ok(match key {
            Some(key) => Self::Vcf {
                key,
                entry_fields: definitions.transcripts.as_ref().map_or(0, |(_, n)| n.len()),
                columns,
                fields: options.fields.to_vec(),
                text_fields,
            },
            None => Self::Table {
                columns,
                site: [chrom, pos, reference, alt],
            },
        })
    }

    /// What the file is made of: `CSQ`, `vep`, `ANN`, `INFO` or `table`.
    pub const fn format(&self) -> &'static str {
        match self {
            Self::Vcf { key, .. } => key,
            Self::Table { .. } => "table",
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
                columns,
                fields,
                text_fields,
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
                let transcripts = entries(value_of(key).unwrap_or(""), *entry_fields);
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
                            is_named = true;
                            collected.add(entry, columns)?;
                        }
                    }
                    for ((value, field), (column, rule)) in
                        collected.values.iter_mut().zip(fields).zip(&columns.values)
                    {
                        if column.is_none() {
                            let text = value_of(field).unwrap_or("");
                            *value = rule.read(value_of_alt(field, text, [i, alts.len()])?);
                        }
                    }
                    for (field, ((name, number), (column, rule))) in
                        text_fields.iter().zip(&columns.texts).enumerate()
                    {
                        if column.is_none()
                            && let Some(text) = value_of(name)
                        {
                            let text = info_text(name, number, text, [i, alts.len()])?;
                            let terms = rule.terms(text).into_iter();
                            collected.texts.extend(terms.map(|term| (field, term)));
                        }
                    }
                    if alt.starts_with('<') && !is_named {
                        // VEP writes `deletion` for `<DEL>`, which can stand for two alleles.
                        input.symbolic = input.symbolic.saturating_add(1);
                        continue;
                    }
                    input.push(
                        contig,
                        [pos, reference, alt],
                        Some(Event::of(&value_of, i)),
                        collected,
                    )?;
                }
                Ok(())
            }
        }
    }
}

impl AnnotationInput {
    /// Adds what was read from the parts of the text that follows, as if it had been read into
    /// `self`.
    ///
    /// # Errors
    /// Returns [`CoreError::IntegerOverflow`] past `u32::MAX` different genes or effects.
    pub fn append(&mut self, mut parts: Vec<Self>) -> Result<(), CoreError> {
        let mut numbers = Vec::with_capacity(parts.len());
        for part in &mut parts {
            let genes = std::mem::take(&mut part.genes).values.into_iter();
            let genes = genes.map(|gene| self.genes.index_of(gene));
            let genes: Vec<u32> = genes.collect::<Result<_, _>>()?;
            let effects = std::mem::take(&mut part.effects).values.into_iter();
            let effects = effects.map(|effect| self.effects.index_of(effect));
            numbers.push((genes, effects.collect::<Result<Vec<u32>, _>>()?));
        }
        let parts_with_numbers = parts.par_iter_mut().zip(&numbers);
        parts_with_numbers.for_each(|(part, (genes, effects))| part.renumber(genes, effects));
        for part in parts {
            for (window, mut alleles) in part.windows {
                self.windows.entry(window).or_default().append(&mut alleles);
            }
            self.versions.extend(part.versions);
            self.alleles = self.alleles.saturating_add(part.alleles);
            self.unknown_contig = self.unknown_contig.saturating_add(part.unknown_contig);
            self.symbolic = self.symbolic.saturating_add(part.symbolic);
        }
        Ok(())
    }

    /// Replaces the indices of genes and effects in the alleles by those of the tables.
    fn renumber(&mut self, genes: &[u32], effects: &[u32]) {
        let renumber = |index: &mut u32, known: &[u32]| {
            let new = usize::try_from(*index).ok().and_then(|i| known.get(i));
            *index = new.copied().unwrap_or(u32::MAX);
        };
        for allele in self.windows.values_mut().flatten() {
            for entry in &mut allele.effects {
                renumber(&mut entry.gene, genes);
                renumber(&mut entry.effect, effects);
            }
            let genes_of_texts = allele.texts.iter_mut().filter_map(|t| t.gene.as_mut());
            genes_of_texts.for_each(|gene| renumber(gene, genes));
        }
    }

    fn push(
        &mut self,
        contig: Option<ContigId>,
        [pos, reference, alt]: [&str; 3],
        event: Option<Event<'_>>,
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
            .filter(|_| is_sequence(reference) && (is_sequence(alt) || event.is_some()));
        let Some(position) = position else {
            self.symbolic = self.symbolic.saturating_add(1);
            return Ok(());
        };
        let (pos_0based, ref_bases, alt_bases) = if is_sequence(alt) {
            normalize_linear_allele(position, reference.as_bytes(), alt.as_bytes())
        } else {
            let ref_bases = reference.to_ascii_uppercase().into_bytes();
            (position, ref_bases, normalize_alt_bytes(alt))
        };
        let event = event.filter(|_| alt.starts_with('<'));
        let span = event.map(|event| event.span(contig, position, &ref_bases, alt));
        let (effects, numbers, texts) = collected
            .intern(&mut self.genes, &mut self.effects)
            .map_err(|e| e.to_string())?;
        let window = WindowId::from_linear_pos(contig, pos_0based).0;
        self.windows
            .entry(window)
            .or_default()
            .push(AnnotatedAllele {
                pos_0based,
                ref_bases,
                alt_bases,
                span,
                effects,
                numbers,
                texts,
            });
        Ok(())
    }
}
