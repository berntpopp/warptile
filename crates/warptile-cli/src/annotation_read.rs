//! Reads the lines of an annotation file in blocks, which are parsed in parallel.

use std::io::{BufRead, Read as _};
use std::path::Path;

use rayon::prelude::*;
use tracing::warn;
use warptile_core::CoreError;
use warptile_io::ContigRegistry;

use crate::annotation_formats::Source;
use crate::annotation_input::{AnnotationInput, InputOptions};
use crate::annotation_terms::Definitions;

/// Bytes of text that a thread parses at a time, and a line more.
const BLOCK_BYTES: u64 = 1 << 20;

/// A file and how many of its lines were read.
struct Lines<'a> {
    path: &'a Path,
    reader: Box<dyn BufRead + Send>,
    number: u64,
    /// The first line of a file without column names, which is still to be parsed.
    pending: Vec<u8>,
}

/// A text and what it is called in messages.
pub type NamedText<'a> = (&'a Path, Box<dyn BufRead + Send>);

/// What a block says, and its number of lines.
type Parsed = Result<(AnnotationInput, u64), (u64, String)>;

/// A mistake in line `nth` after `number` lines.
fn mistake(path: &Path, number: u64, nth: u64, message: &str) -> CoreError {
    let number = number.saturating_add(nth);
    CoreError::Codec(format!("{} line {number}: {message}", path.display()))
}

impl Lines<'_> {
    fn storage(&self, error: &std::io::Error) -> CoreError {
        CoreError::Storage(format!("read {}: {error}", self.path.display()))
    }

    /// Reads up to the line with the column names, `None` in an empty file.
    fn header(
        &mut self,
        options: InputOptions,
        versions: &mut Vec<String>,
    ) -> Result<Option<Source>, CoreError> {
        let mut definitions = Definitions::default();
        let mut line = String::new();
        loop {
            line.clear();
            let read = self.reader.read_line(&mut line);
            if read.map_err(|e| self.storage(&e))? == 0 {
                return Ok(None);
            }
            let text = line.trim_end_matches(['\n', '\r']);
            if !text.starts_with("##") {
                let source = Source::new(text, &definitions, options);
                let source = source.map_err(|e| mistake(self.path, self.number, 1, &e))?;
                if matches!(source, Source::VepJson(_)) {
                    self.pending = std::mem::take(&mut line).into_bytes();
                } else {
                    self.number = self.number.saturating_add(1);
                }
                return Ok(Some(source));
            }
            definitions.read(text, versions);
            self.number = self.number.saturating_add(1);
        }
    }

    /// The next blocks of whole lines, one per thread; none at the end.
    fn blocks(&mut self) -> Result<Vec<Vec<u8>>, CoreError> {
        let mut out = Vec::new();
        for _ in 0..rayon::current_num_threads() {
            let mut block = std::mem::take(&mut self.pending);
            let mut start = self.reader.by_ref().take(BLOCK_BYTES);
            let read = start.read_to_end(&mut block);
            let read = read.and_then(|_| self.reader.read_until(b'\n', &mut block));
            read.map_err(|e| self.storage(&e))?;
            if block.is_empty() {
                break;
            }
            out.push(block);
        }
        Ok(out)
    }
}

/// Reads the lines of one block. Mistakes come with the number of the line in it.
fn parse(block: &[u8], source: &Source, contigs: &ContigRegistry, n_fields: usize) -> Parsed {
    let mut out = AnnotationInput::default();
    let mut number = 0_u64;
    for line in block.split_inclusive(|b| *b == b'\n') {
        number = number.saturating_add(1);
        let line = std::str::from_utf8(line).map_err(|e| e.to_string());
        let line = line.map(|line| line.trim_end_matches(['\n', '\r']));
        let read = line.and_then(|line| source.parse(line, contigs, n_fields, &mut out));
        read.map_err(|e| (number, e))?;
    }
    Ok((out, number))
}

/// Adds the content of `reader`, which is called `path` in messages, to `input` and returns its format, [`Source::format`].
/// Calls `take`, which empties [`AnnotationInput::windows`], after every few blocks. The result does
/// not depend on the number of threads.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors and [`CoreError::Codec`] on input without
/// annotation, on a requested field that it lacks, and on malformed lines.
pub fn read_annotations(
    (path, reader): NamedText,
    contigs: &ContigRegistry,
    options: InputOptions,
    input: &mut AnnotationInput,
    mut take: impl FnMut(&mut AnnotationInput) -> Result<(), CoreError> + Send,
) -> Result<&'static str, CoreError> {
    let mut lines = Lines {
        path,
        reader,
        number: 0,
        pending: Vec::new(),
    };
    let source = lines.header(options, &mut input.versions)?;
    let source = source.ok_or_else(|| CoreError::Codec(format!("{} is empty", path.display())))?;
    let mut number = lines.number;
    let mut merge = |parsed: Vec<Parsed>| {
        let mut parts = Vec::with_capacity(parsed.len());
        for part in parsed {
            let (part, count) = part.map_err(|(nth, e)| mistake(path, number, nth, &e))?;
            number = number.saturating_add(count);
            parts.push(part);
        }
        input.append(parts)?;
        take(input)
    };
    // Three batches are in work at a time: one is read, one parsed and one merged.
    let (mut blocks, mut parsed) = (lines.blocks()?, Vec::new());
    while !(blocks.is_empty() && parsed.is_empty()) {
        let parse = |block: &Vec<u8>| parse(block, &source, contigs, options.fields.len());
        let parse = || blocks.par_iter().map(parse).collect();
        let (merged, (now, next)) = rayon::join(
            || merge(std::mem::take(&mut parsed)),
            || rayon::join(parse, || lines.blocks()),
        );
        merged?;
        parsed = now;
        blocks = next?;
    }
    if let Source::VepJson(json) = &source
        && let missing = json.missing()
        && !missing.is_empty()
    {
        warn!("{} has no value of {}", path.display(), missing.join(", "));
    }
    Ok(source.format())
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::fmt::Write as _;

    use super::*;
    use crate::annotation_rules::NumberRule;

    /// All that is read from `path` with some threads, as text.
    fn read(path: &Path, threads: usize) -> Result<String, String> {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
        let contigs = ContigRegistry::grch38_default();
        let fields = ["AF".to_owned()];
        let options = InputOptions {
            fields: &fields,
            rules: &[NumberRule::Largest],
            text_fields: &[],
            transcript_flag: None,
        };
        pool.build().unwrap().install(|| {
            let mut input = AnnotationInput::default();
            let mut taken = std::collections::BTreeMap::new();
            let file = (path, warptile_io::open_text(path).unwrap());
            let result = read_annotations(file, &contigs, options, &mut input, |input| {
                for (window, mut alleles) in std::mem::take(&mut input.windows) {
                    let known: &mut Vec<_> = taken.entry(window).or_default();
                    known.append(&mut alleles);
                }
                Ok(())
            });
            result.map_err(|e| e.to_string())?;
            let (genes, effects) = (&input.genes.values, &input.effects.values);
            Ok(format!("{} {genes:?} {effects:?} {taken:?}", input.alleles))
        })
    }

    #[test]
    fn threads_do_not_change_what_is_read() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("effects.vcf");
        let mut text = "##fileformat=VCFv4.2\n\
             ##INFO=<ID=AF,Number=A,Type=Float,Description=\"Frequency\">\n##INFO=<ID=CSQ,Number=.,Type=String,Description=\"\
             Format: Allele|Consequence|IMPACT|SYMBOL|Gene\">\n\
             #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            .to_owned();
        for n in 0..60_000_u32 {
            // New genes appear everywhere in the file.
            let gene = n.wrapping_mul(2_654_435_761) % (1 + n / 20);
            let effect = ["missense_variant|MODERATE", "stop_gained|HIGH"];
            let effect = effect.get(usize::from(n % 7 == 0)).unwrap();
            let pos = 1_000_000 + n * 3;
            writeln!(
                text,
                "chr1\t{pos}\t.\tA\tG\t.\t.\tAF=0.{n};CSQ=G|{effect}|G{gene}|ENSG{gene:011}"
            )
            .unwrap();
        }
        assert!(u64::try_from(text.len()).unwrap() > 4 * BLOCK_BYTES);
        std::fs::write(&path, &text).unwrap();
        let alone = read(&path, 1).unwrap();
        assert!(alone.starts_with("60000 "));
        assert_eq!(alone, read(&path, 3).unwrap());

        // Mistakes are found at the same line.
        let damaged = text.replacen("chr1\t1150000\t", "chr1\tx\t", 1);
        assert_ne!(damaged, text);
        std::fs::write(&path, damaged).unwrap();
        let mistake = read(&path, 1).unwrap_err();
        assert!(mistake.contains("line 50005:"), "{mistake}");
        assert_eq!(mistake, read(&path, 3).unwrap_err());
    }
}
