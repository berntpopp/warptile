//! Reads `VCF` headers whose definitions differ from those of the specification.
//!
//! From version 4.3 on, the parser refuses a definition of a reserved key with another type or number,
//! such as `GQ` as `Float`, and it knows no numbers newer than itself. Real files have both. The values
//! are read by their key, so that such a definition does no harm.

use std::borrow::Cow;

use noodles::vcf;
use noodles::vcf::header::parser::Entry;
use noodles::vcf::header::{FileFormat, StringMaps};
use warptile_core::CoreError;

/// The last version whose reserved keys may have any definition.
const LENIENT: FileFormat = FileFormat::new(4, 2);

/// Parses the header `text`. Its version stays the one it names.
///
/// # Errors
/// Returns [`CoreError::Codec`] with the number and the text of the line that cannot be read.
pub(crate) fn parse_header(text: &str) -> Result<vcf::Header, CoreError> {
    if let Ok(header) = text.parse() {
        return Ok(header);
    }
    let changed = with_known_numbers(text);
    let parser = || {
        let option = vcf::header::parser::FileFormatOption::FileFormat(LENIENT);
        let builder = vcf::header::Parser::builder();
        builder.set_file_format_option(option).build()
    };
    let mut lines = parser();
    for (number, line) in (1_u64..).zip(changed.lines()) {
        lines.parse_partial(line.as_bytes()).map_err(|e| {
            let shown: String = line.chars().take(200).collect();
            let error = with_sources(&e);
            CoreError::Codec(format!("VCF header line {number}: {error}: {shown}"))
        })?;
    }
    let failed = |e: &dyn std::error::Error| {
        CoreError::Codec(format!("VCF header parse: {}", with_sources(e)))
    };
    let mut header = lines.finish().map_err(|e| failed(&e))?;
    let first = text.lines().next().unwrap_or_default();
    let mut version = vcf::header::Parser::default();
    if let Ok(Entry::FileFormat(version)) = version.parse_partial(first.as_bytes()) {
        *header.file_format_mut() = version;
    }
    Ok(header)
}

/// The dictionaries of a `BCF` file with the header `text`.
///
/// # Errors
/// Returns [`CoreError::Codec`] for a malformed header.
pub(crate) fn parse_string_maps(text: &str) -> Result<StringMaps, CoreError> {
    if let Ok(maps) = text.parse() {
        return Ok(maps);
    }
    let changed = with_known_numbers(text);
    let rest = changed.split_once('\n').map_or("", |(_, rest)| rest);
    format!("##fileformat=VCFv4.2\n{rest}")
        .parse()
        .map_err(|e| CoreError::Codec(format!("BCF string maps: {}", with_sources(&e))))
}

/// `text` with `.` for every `Number` that the parser does not know.
fn with_known_numbers(text: &str) -> Cow<'_, str> {
    const KEY: &str = ",Number=";
    let is_known =
        |number: &str| matches!(number, "." | "A" | "R" | "G") || number.parse::<usize>().is_ok();
    let changed = |line: &str| {
        // A description may have the key as well, but comes after it.
        let start = line.find(KEY)?.checked_add(KEY.len())?;
        let (before, after) = line.split_at_checked(start)?;
        let (number, _) = after.split_once(',')?;
        let is_definition = line.starts_with("##FORMAT=<") || line.starts_with("##INFO=<");
        let rest = after.strip_prefix(number)?;
        (is_definition && !is_known(number)).then(|| format!("{before}.{rest}"))
    };
    if text.lines().all(|line| changed(line).is_none()) {
        return text.into();
    }
    let lines = text
        .lines()
        .map(|line| changed(line).unwrap_or_else(|| line.to_owned()) + "\n");
    lines.collect::<String>().into()
}

/// The message of `error` with those of its causes.
fn with_sources(error: &dyn std::error::Error) -> String {
    let causes = std::iter::successors(Some(error), |e| e.source());
    causes
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(": ")
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    const COLUMNS: &str = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n";

    #[test]
    fn unusual_definitions_are_accepted() {
        let definitions = [
            "FORMAT=<ID=GQ,Number=1,Type=Float",
            "FORMAT=<ID=AD,Number=.,Type=Integer",
            "FORMAT=<ID=PL,Number=.,Type=Integer",
            "FORMAT=<ID=PS,Number=1,Type=String",
            "FORMAT=<ID=PSL,Number=P,Type=String",
            "INFO=<ID=AF,Number=.,Type=Float",
            "INFO=<ID=AC,Number=1,Type=Integer",
            "INFO=<ID=MQ,Number=1,Type=Integer",
            "INFO=<ID=SVLEN,Number=1,Type=Integer",
        ];
        for minor in 1..=5 {
            for definition in definitions {
                let line = format!("##{definition},Description=\"has ,Number=P, inside\">");
                let text = format!("##fileformat=VCFv4.{minor}\n{line}\n{COLUMNS}");
                let header = parse_header(&text).unwrap();
                assert_eq!(header.file_format(), FileFormat::new(4, minor));
                assert_eq!(header.infos().len() + header.formats().len(), 1);
                assert_eq!(header.sample_names().len(), 1);
                let maps = parse_string_maps(&text).unwrap();
                assert!(maps.strings().get_index(1).is_some(), "{line}");
            }
        }
    }

    #[test]
    fn a_bad_line_is_named() {
        let text = format!("##fileformat=VCFv4.3\n##source=x\n##FORMAT=<ID=GQ>\n{COLUMNS}");
        let error = parse_header(&text).unwrap_err().to_string();
        assert!(
            error.contains("line 3") && error.contains("<ID=GQ>"),
            "{error}"
        );
        let error = parse_header("##fileformat=VCFv4.3\n").unwrap_err();
        assert!(error.to_string().contains("header"), "{error}");
        assert!(parse_header("").is_err());
    }
}
