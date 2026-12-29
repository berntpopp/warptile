//! How the text of an annotation file is divided into terms, what its header says about fields, and
//! how VEP names alleles.

use std::borrow::Cow;
use std::collections::BTreeMap;

/// What the meta-information lines of a `VCF` define.
#[derive(Default)]
pub struct Definitions {
    /// `INFO` key and entry fields of `CSQ`, of `vep`, as gnomAD names it, or of `ANN`.
    pub transcripts: Option<(&'static str, Vec<String>)>,
    /// `Number` of each `INFO` field.
    pub info: BTreeMap<String, String>,
}

impl Definitions {
    /// Reads a line that begins with `##`.
    pub fn read(&mut self, line: &str, versions: &mut Vec<String>) {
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
        let number = info.split(',').find_map(|p| p.strip_prefix("Number="));
        self.info
            .insert(id.to_owned(), number.unwrap_or(".").to_owned());
        let names = |text: &str| -> Vec<String> {
            let text = text.trim_matches(['"', '>', '\'', ' ']);
            text.split('|').map(|n| n.trim().to_owned()).collect()
        };
        if id == "CSQ"
            && let Some((_, format)) = info.split_once("Format:")
        {
            self.transcripts = Some(("CSQ", names(format)));
        } else if id == "vep"
            && !matches!(self.transcripts, Some(("CSQ", _)))
            && let Some((_, format)) = info.split_once("Format:")
        {
            self.transcripts = Some(("vep", names(format)));
        } else if id == "ANN"
            && self.transcripts.is_none()
            && let Some((_, format)) = info.split_once('\'')
        {
            self.transcripts = Some(("ANN", names(format)));
        }
    }
}

/// Entries of a transcript field, which have `fields` fields each. In files such as those of gnomAD
/// or `vep-rs --plugin dbNSFP` / `--custom`, fields (including the trailing column) can contain
/// commas, which do not end the entry.
pub fn entries(text: &str, fields: usize) -> Vec<Vec<&str>> {
    if text.is_empty() || fields == 0 {
        return Vec::new();
    }
    let plain = || {
        text.split(',')
            .filter(|t| !t.is_empty())
            .map(|entry| entry.split('|').collect::<Vec<&str>>())
            .collect::<Vec<_>>()
    };
    let pipes_per_entry = fields.saturating_sub(1);
    if pipes_per_entry == 0 {
        return plain();
    }
    let count_pipes = |entry: &str| entry.bytes().filter(|b| *b == b'|').count();
    if text
        .split(',')
        .filter(|t| !t.is_empty())
        .all(|entry| count_pipes(entry) == pipes_per_entry)
    {
        return plain();
    }
    let mut joined = Vec::new();
    let mut rest = text;
    while !rest.is_empty() {
        // Scan forward to the (F - 1)-th pipe (end of penultimate field of this transcript)
        // and the F-th pipe (end of the next transcript's Allele field).
        let mut pipe_count = 0_usize;
        let mut last_pipe_of_entry = None;
        let mut first_pipe_of_next = None;
        for (idx, byte) in rest.bytes().enumerate() {
            if byte == b'|' {
                pipe_count = pipe_count.saturating_add(1);
                if pipe_count == pipes_per_entry {
                    last_pipe_of_entry = Some(idx);
                } else if pipe_count == fields {
                    first_pipe_of_next = Some(idx);
                    break;
                }
            }
        }
        let Some(p_last) = last_pipe_of_entry else {
            return plain();
        };
        let Some(p_next) = first_pipe_of_next else {
            joined.push(rest.split('|').collect());
            break;
        };
        // Walk backward from the F-th pipe to the last comma after the (F - 1)-th pipe.
        // Because Allele never contains a comma, that comma is the exact transcript boundary.
        let between_start = p_last.saturating_add(1);
        let Some(between) = rest.get(between_start..p_next) else {
            return plain();
        };
        let Some(rel_comma) = between.rfind(',') else {
            return plain();
        };
        let split_at = between_start.saturating_add(rel_comma);
        let Some(entry) = rest.get(..split_at) else {
            return plain();
        };
        joined.push(entry.split('|').collect());
        rest = rest.get(split_at.saturating_add(1)..).unwrap_or("");
    }
    joined
}

/// Where a text stands.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Origin {
    /// `CSQ` or `ANN`.
    Transcript,
    /// A field of `INFO`.
    Info,
    /// A column of a table.
    Table,
}

/// What the name of a field says about its text.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Plain,
    /// `ClinVar` separates by `|`, and has `_` for a space.
    ClinVar,
    /// A classification of `ClinVar`, which also uses `/` and `,`.
    Significance,
    /// `SIFT` and `PolyPhen` of VEP: a word and a score in parentheses.
    Prediction,
    /// `VCF` `FILTER` column, which separates filter codes by `;`.
    Filter,
}

/// How to divide the text of a field into terms.
#[derive(Debug, Clone, Copy)]
pub struct TermRule {
    origin: Origin,
    kind: Kind,
}

impl TermRule {
    /// The rule for the field `name`.
    pub fn new(name: &str, origin: Origin) -> Self {
        let name = name.to_ascii_uppercase();
        // Annotators put the name of the source before that of the field, as in ClinVar_CLNSIG.
        let last = name.rsplit(|c: char| !c.is_ascii_alphanumeric()).next();
        let last = last.unwrap_or("");
        let kind = if name == "VCF_FILTER" {
            Kind::Filter
        } else if last == "CLNSIG"
            || matches!(&*name, "CLIN_SIG" | "ONC" | "SCI")
            || name.ends_with("_CLIN_SIG")
        {
            Kind::Significance
        } else if last.starts_with("CLN") {
            Kind::ClinVar
        } else if matches!(&*name, "SIFT" | "POLYPHEN") {
            Kind::Prediction
        } else {
            Kind::Plain
        };
        Self { origin, kind }
    }

    /// Whether `c`, which `next` follows, stands between two terms.
    fn separates(self, c: char, next: Option<char>) -> bool {
        match (self.kind, self.origin) {
            (Kind::Filter, _) => c == ';',
            (Kind::Significance, _) => matches!(c, '&' | '|' | '/' | ',' | ';'),
            (Kind::ClinVar, _) if c == '|' => true,
            (_, Origin::Transcript | Origin::Table) => c == '&',
            // The comma of a text such as "Deafness,_autosomal_recessive" is not that of a list.
            (_, Origin::Info) => c == ',' && next != Some('_'),
        }
    }

    /// The terms of `text`; none if it is missing. Escapes are decoded after the division, so that an
    /// escaped separator stays part of its term.
    pub fn terms<'a>(self, text: &'a str) -> Vec<Cow<'a, str>> {
        let mut out = Vec::new();
        if text == "-" {
            return out;
        }
        let mut push = |term: Option<&'a str>| {
            let term = self.clean(term.unwrap_or(""));
            if !matches!(term, "" | ".") {
                out.push(if self.origin == Origin::Table {
                    Cow::Borrowed(term)
                } else {
                    percent_decode(term)
                });
            }
        };
        let mut start = 0;
        for (i, c) in text.char_indices() {
            let end = i.saturating_add(c.len_utf8());
            let next = text.get(end..).and_then(|rest| rest.chars().next());
            if self.separates(c, next) {
                push(text.get(start..i));
                start = end;
            }
        }
        push(text.get(start..));
        out
    }

    fn clean(self, term: &str) -> &str {
        let term = term.trim();
        match self.kind {
            Kind::Plain | Kind::Filter => term,
            Kind::ClinVar | Kind::Significance => term.trim_start_matches('_'),
            Kind::Prediction => {
                let score = term.strip_suffix(')').and_then(|t| t.split_once('('));
                let score = score.filter(|(_, score)| score.parse::<f32>().is_ok());
                score.map_or(term, |(word, _)| word)
            }
        }
    }
}

/// Decodes the escapes that the `VCF` specification defines; other percent signs are kept.
fn percent_decode(text: &str) -> Cow<'_, str> {
    if !text.contains('%') {
        return Cow::Borrowed(text);
    }
    let mut parts = text.split('%');
    let mut out = parts.next().unwrap_or("").to_owned();
    for part in parts {
        let code = part.get(..2).map(str::to_ascii_uppercase);
        let decoded = match code.as_deref() {
            Some("3A") => ':',
            Some("3B") => ';',
            Some("3D") => '=',
            Some("25") => '%',
            Some("2C") => ',',
            Some("0D") => '\r',
            Some("0A") => '\n',
            Some("09") => '\t',
            _ => {
                out.push('%');
                out.push_str(part);
                continue;
            }
        };
        out.push(decoded);
        out.push_str(part.get(2..).unwrap_or(""));
    }
    Cow::Owned(out)
}

/// The part of an `INFO` value that is about the allele at `index` of `alleles` alternate ones, given
/// the `Number` of the field.
///
/// # Errors
/// Returns a message if the number of values does not fit, or if the header does not say which allele
/// a value is about.
pub fn info_text<'a>(
    field: &str,
    number: &str,
    text: &'a str,
    [index, alleles]: [usize; 2],
) -> Result<&'a str, String> {
    if text == "." {
        return Ok("");
    }
    let skipped = match number {
        "A" => 0,
        "R" => 1,
        _ if number.parse::<u32>().is_ok() || alleles == 1 => return Ok(text),
        _ => {
            let listed = text.replace(",_", "").contains(',');
            if listed {
                return Err(format!(
                    "the header does not say which of the {alleles} alternate alleles each value of \
                     {field} is about (Number={number}); split the records, for example with \
                     `bcftools norm -m-`"
                ));
            }
            return Ok(text);
        }
    };
    let values: Vec<&str> = text.split(',').collect();
    let value = values.get(index.saturating_add(skipped)).copied();
    value
        .filter(|_| values.len() == alleles.saturating_add(skipped))
        .ok_or_else(|| {
            format!(
                "{field} has {} values for {alleles} alternate alleles (Number={number})",
                values.len()
            )
        })
}

/// The `ALLELE_NUM` of each allele of a record, given the largest one in it. VEP counts an allele
/// that is listed twice once, but with `--minimal` it numbers all by position.
pub fn vep_numbers(alts: &[&str], largest: Option<usize>) -> Vec<usize> {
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
pub fn vep_spelling<'a>(reference: &str, alts: &[&'a str]) -> Vec<&'a str> {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn repeated_alleles_have_one_number() {
        assert_eq!(vep_numbers(&["G", "T", "*", "A"], Some(4)), [1, 2, 3, 4]);
        assert_eq!(vep_numbers(&["G", "g", "T", "G"], Some(2)), [1, 1, 2, 1]);
        assert_eq!(vep_numbers(&["T", "T", "AG"], Some(3)), [1, 2, 3]);
    }

    #[test]
    fn commas_within_fields_do_not_end_an_entry() {
        let joined = |text| {
            let entries = entries(text, 3).into_iter();
            entries.map(|e| e.join("|")).collect::<Vec<_>>()
        };
        assert_eq!(joined("A|x|y,T||"), ["A|x|y", "T||"]);
        assert_eq!(joined("A|x:1,z|y,T||"), ["A|x:1,z|y", "T||"]);
        assert_eq!(
            joined("A|x|y,z,T|a,b,c|,G||"),
            ["A|x|y,z", "T|a,b,c|", "G||"]
        );
        assert_eq!(joined("A|x|y,z"), ["A|x|y,z"]);
        assert_eq!(joined(""), Vec::<String>::new());
        // The number of fields decides, so this is one entry with a comma in its second field.
        assert_eq!(joined("A|x,T|y"), ["A|x,T|y"]);
        // Entries with another number of fields than the header says are taken as they are.
        assert_eq!(joined("A|x,T"), ["A|x", "T"]);
        assert_eq!(joined("A|x|y|z,T|y|z|a"), ["A|x|y|z", "T|y|z|a"]);
        // Trailing column commas (e.g. vep-rs --plugin dbNSFP / --custom) do not swallow Allele.
        assert_eq!(
            joined("G|missense|.,0.027,G|synonymous|0.1"),
            ["G|missense|.,0.027", "G|synonymous|0.1"]
        );
        assert_eq!(
            joined("G|missense|.,0.027,0.85,T|stop_gained|0.9,.,0.95"),
            ["G|missense|.,0.027,0.85", "T|stop_gained|0.9,.,0.95"]
        );
        assert_eq!(
            joined("G|missense|,T|synonymous|.,0.1"),
            ["G|missense|", "T|synonymous|.,0.1"]
        );
        assert_eq!(joined("G|missense|.,0.027"), ["G|missense|.,0.027"]);
        assert_eq!(entries("A|x|y", 0), Vec::<Vec<&str>>::new());
        assert_eq!(entries("A,B", 1), vec![vec!["A"], vec!["B"]]);
    }

    #[test]
    fn vcf_filter_splits_on_semicolon() {
        assert_eq!(terms("VCF_FILTER", Origin::Info, "PASS"), ["PASS"]);
        assert_eq!(
            terms("VCF_FILTER", Origin::Info, "RF;AC0;InbreedingCoeff"),
            ["RF", "AC0", "InbreedingCoeff"]
        );
        assert_eq!(terms("VCF_FILTER", Origin::Info, "."), Vec::<String>::new());
        assert_eq!(terms("VCF_FILTER", Origin::Info, ""), Vec::<String>::new());
    }

    fn terms(name: &str, origin: Origin, text: &str) -> Vec<String> {
        let terms = TermRule::new(name, origin).terms(text);
        terms.into_iter().map(Cow::into_owned).collect()
    }

    #[test]
    fn classifications_are_divided_into_their_terms() {
        use Origin::{Info, Table, Transcript};
        let both = ["Pathogenic", "Likely_pathogenic"];
        assert_eq!(terms("CLNSIG", Info, "Pathogenic/Likely_pathogenic"), both);
        assert_eq!(terms("CLNSIG", Table, "Pathogenic|Likely_pathogenic"), both);
        assert_eq!(
            terms("ClinVar_CLNSIG", Transcript, "Pathogenic/Likely_pathogenic"),
            both
        );
        assert_eq!(
            terms("CLNSIG", Info, "Pathogenic,_low_penetrance|drug_response"),
            ["Pathogenic", "low_penetrance", "drug_response"]
        );
        assert_eq!(
            terms("CLIN_SIG", Transcript, "benign/likely_benign&not_provided"),
            ["benign", "likely_benign", "not_provided"]
        );
        let conflict = "Conflicting_interpretations_of_pathogenicity";
        assert_eq!(terms("CLNSIG", Info, conflict), [conflict]);
        for missing in ["", ".", "-", ".|."] {
            assert!(terms("CLNSIG", Info, missing).is_empty(), "{missing}");
        }
    }

    #[test]
    fn other_fields_are_divided_only_where_the_format_does() {
        use Origin::{Info, Table, Transcript};
        assert_eq!(terms("EXON", Transcript, "3/10"), ["3/10"]);
        assert_eq!(
            terms("Existing_variation", Transcript, "rs1&COSV2"),
            ["rs1", "COSV2"]
        );
        assert_eq!(terms("RS", Info, "1,2"), ["1", "2"]);
        assert_eq!(terms("X", Info, "a|b/c&d"), ["a|b/c&d"]);
        assert_eq!(terms("X", Table, "a, b&c%3D"), ["a, b", "c%3D"]);
        assert_eq!(
            terms("CLNDN", Info, "Deafness,_autosomal_recessive|not_provided"),
            ["Deafness,_autosomal_recessive", "not_provided"]
        );
        assert_eq!(terms("SIFT", Transcript, "tolerated(0.2)"), ["tolerated"]);
        assert_eq!(terms("SIFT", Transcript, "0.2"), ["0.2"]);
        assert_eq!(terms("PolyPhen", Transcript, "a(b)"), ["a(b)"]);
    }

    #[test]
    fn escapes_are_decoded_once_and_after_the_division() {
        let info = |text| terms("X", Origin::Info, text);
        assert_eq!(info("p.Leu5%3D"), ["p.Leu5="]);
        assert_eq!(info("a%2Cb,c%3bd"), ["a,b", "c;d"]);
        assert_eq!(info("50%25,%253D"), ["50%", "%3D"]);
        assert_eq!(info("%,%4,%41,%é"), ["%", "%4", "%41", "%é"]);
        let significance = terms("CLNSIG", Origin::Info, "a%2Cb");
        assert_eq!(significance, ["a,b"]);
    }

    #[test]
    fn values_reach_the_allele_that_the_header_names() {
        let text = |number, text, i, n| info_text("X", number, text, [i, n]);
        assert_eq!(text("A", "a,b", 1, 2), Ok("b"));
        assert_eq!(text("R", "r,a,b", 0, 2), Ok("a"));
        assert_eq!(text("A", ".", 1, 2), Ok(""));
        assert_eq!(text(".", "a,b", 0, 1), Ok("a,b"));
        assert_eq!(text(".", "a,_b", 1, 2), Ok("a,_b"));
        assert_eq!(text("2", "a,b", 1, 2), Ok("a,b"));
        for number in ["A", "R", ".", "G"] {
            let count = if number == "." { 2 } else { 3 };
            let error = text(number, "a,b", 0, count);
            assert!(error.is_err_and(|e| e.contains('X')), "{number}");
        }
    }
}
