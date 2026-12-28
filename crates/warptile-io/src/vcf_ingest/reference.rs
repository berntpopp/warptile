//! The reference genome of an ingest: checks `REF` and moves indels in repeats to the left, like
//! `bcftools norm -f`.

use std::fs::File;
use std::path::{Path, PathBuf};

use noodles::core::{Position, Region};
use noodles::fasta::io::indexed_reader::{Builder, IndexedReader};
use noodles::fasta::{fai, io::BufReader};
use warptile_catalog::frame::sha256_hex;
use warptile_core::CoreError;

use crate::contig::canonical_human_contig_id;

/// Most bases that an allele is moved. `bcftools norm` sorts its output over this distance too.
pub(super) const MAX_SHIFT: usize = 1000;

/// A `FASTA` file with its `.fai` index.
#[derive(Debug, Clone)]
pub struct ReferenceGenome {
    path: PathBuf,
    index: fai::Index,
    digest: String,
}

impl ReferenceGenome {
    /// Opens a `FASTA` file that can be compressed with `bgzip`.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if the file or an index (`.fai`, and `.gzi` if compressed) is
    /// missing or cannot be read.
    pub fn open(path: &Path) -> Result<Self, CoreError> {
        let beside = |extension: &str| {
            let mut name = path.as_os_str().to_owned();
            name.push(extension);
            PathBuf::from(name)
        };
        let failed = |path: &Path, e: &dyn std::fmt::Display| {
            CoreError::Storage(format!("read {}: {e}", path.display()))
        };
        File::open(path).map_err(|e| failed(path, &e))?;
        let index = beside(".fai");
        let is_compressed = path.extension().is_some_and(|e| e == "gz" || e == "bgz");
        for needed in [Some(&index), is_compressed.then(|| beside(".gzi")).as_ref()] {
            if let Some(missing) = needed.filter(|path| !path.exists()) {
                return Err(CoreError::Storage(format!(
                    "{} is missing; make it with `samtools faidx {}`",
                    missing.display(),
                    path.display()
                )));
            }
        }
        let bytes = std::fs::read(&index).map_err(|e| failed(&index, &e))?;
        let genome = Self {
            path: path.to_owned(),
            index: fai::fs::read(&index).map_err(|e| failed(&index, &e))?,
            digest: sha256_hex(&bytes),
        };
        genome.reader()?;
        Ok(genome)
    }

    /// SHA-256 of the `.fai` index, which tells genomes apart by the names and lengths of their
    /// contigs without reading all bases.
    #[must_use]
    pub fn index_digest(&self) -> &str {
        &self.digest
    }

    fn failed(&self, e: &dyn std::fmt::Display) -> CoreError {
        CoreError::Storage(format!("read {}: {e}", self.path.display()))
    }

    pub(super) fn reader(&self) -> Result<GenomeReader<'_>, CoreError> {
        let builder = Builder::default().set_index(self.index.clone());
        let reader = builder.build_from_path(&self.path);
        Ok(GenomeReader {
            genome: self,
            reader: reader.map_err(|e| self.failed(&e))?,
        })
    }
}

/// Reads parts of a [`ReferenceGenome`].
pub(super) struct GenomeReader<'g> {
    genome: &'g ReferenceGenome,
    reader: IndexedReader<BufReader<File>>,
}

/// Bases of a contig in upper case, from the 0-based position `start` on.
#[derive(Default)]
pub(super) struct Bases {
    start: usize,
    text: Vec<u8>,
    /// Length of the whole contig.
    length: usize,
}

impl GenomeReader<'_> {
    /// Reads `contig`, which can have the other usual name (`1` or `chr1`), from `start` to `end` or
    /// to its end.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for an unknown contig, and [`CoreError::Storage`] if the file
    /// cannot be read or does not fit its index.
    pub(super) fn bases(
        &mut self,
        contig: &str,
        start: usize,
        end: usize,
    ) -> Result<Bases, CoreError> {
        let genome = self.genome;
        let records = genome.index.as_ref();
        let known = canonical_human_contig_id(contig);
        let is_alias = |name: &[u8]| {
            let name = std::str::from_utf8(name).ok();
            known.is_some() && name.and_then(canonical_human_contig_id) == known
        };
        let named = records.iter().find(|r| r.name() == contig.as_bytes());
        let record = named.or_else(|| records.iter().find(|r| is_alias(r.name())));
        let record = record.ok_or_else(|| {
            let path = genome.path.display();
            CoreError::Codec(format!("contig '{contig}' is not in {path}"))
        })?;
        let length = usize::try_from(record.length()).unwrap_or(usize::MAX);
        let end = end.min(length);
        let first = Position::new(start.saturating_add(1));
        let (Some(first), Some(last)) = (first, Position::new(end).filter(|_| start < end)) else {
            return Ok(Bases {
                length,
                ..Bases::default()
            });
        };
        let region = Region::new(record.name(), first..=last);
        let found = self.reader.query(&region);
        let found = found.map_err(|e| genome.failed(&e))?;
        let bases = found.sequence().as_ref().to_ascii_uppercase();
        if bases.len() != end - start || !bases.iter().all(u8::is_ascii_alphabetic) {
            return Err(genome.failed(&"the .fai index does not fit the file"));
        }
        Ok(Bases {
            start,
            text: bases,
            length,
        })
    }
}

/// The base that stands for an ambiguity code in `VCF`: the first one that it can be.
const fn plain(base: u8) -> u8 {
    match base {
        b'M' | b'R' | b'W' | b'D' | b'H' | b'V' => b'A',
        b'S' | b'Y' | b'B' => b'C',
        b'K' => b'G',
        other => other,
    }
}

/// Columns of a line that tell its alleles.
pub(super) struct Site<'l> {
    /// 0-based `POS`.
    pub(super) pos: usize,
    pub(super) reference: &'l str,
    pub(super) alts: &'l str,
}

/// What [`Site::align`] did.
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Aligned {
    /// Every allele is where it belongs.
    Same,
    /// An allele could be moved, but not in this line: it also has an allele that is not a sequence,
    /// or the repeat is longer than [`MAX_SHIFT`].
    Kept,
    /// 0-based position, `REF` and `ALT` of the line instead.
    Moved(usize, String, String),
}

fn is_sequence(allele: &str) -> bool {
    !allele.is_empty() && allele.bytes().all(|b| b.is_ascii_alphabetic())
}

impl Site<'_> {
    /// Compares `REF` with the genome.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if they differ.
    pub(super) fn check(&self, genome: &Bases) -> Result<(), CoreError> {
        let from = self.pos.checked_sub(genome.start);
        let end = self.pos.saturating_add(self.reference.len());
        let here = from.and_then(|from| genome.text.get(from..end.checked_sub(genome.start)?));
        let Some(here) = here else {
            return Err(CoreError::Codec(format!(
                "REF ends at {end}, behind the end of the contig in the reference genome ({})",
                genome.length
            )));
        };
        // Structural variants often have no base.
        if self.reference == "N" && !self.alts.split(',').any(is_sequence) {
            return Ok(());
        }
        let agrees = |(given, base): (u8, &u8)| {
            let given = given.to_ascii_uppercase();
            given == *base || (plain(*base) != *base && (given == plain(*base) || given == b'N'))
        };
        if self.reference.bytes().zip(here).all(agrees) {
            return Ok(());
        }
        let short = |bases: &[u8]| {
            let text = String::from_utf8_lossy(bases.get(..50).unwrap_or(bases)).into_owned();
            text + if bases.len() > 50 { "..." } else { "" }
        };
        Err(CoreError::Codec(format!(
            "REF '{}' differs from the reference genome, which has '{}' at {}; is the file from \
             another assembly?",
            short(self.reference.as_bytes()),
            short(here),
            self.pos.saturating_add(1)
        )))
    }

    /// Moves every indel of the line as far to the left as the repeat it is in goes. The line then
    /// starts at the leftmost of its alleles, and trimming gives each of them its own position.
    pub(super) fn align(&self, genome: &Bases) -> Aligned {
        let before = self.pos.checked_sub(genome.start);
        let before = before.and_then(|end| genome.text.get(..end));
        let before = before.unwrap_or_default();
        let reference = self.reference.to_ascii_uppercase();
        let alts = || self.alts.split(',');
        let mut shift = Some(0);
        for alt in alts().filter(|alt| is_sequence(alt)) {
            // Only indels can be moved.
            if alt.len() != reference.len() {
                let own = shift_of(reference.as_bytes(), &alt.to_ascii_uppercase(), before);
                shift = shift.zip(own).map(|(a, b)| a.max(b));
            }
        }
        let shift = match shift {
            Some(0) => return Aligned::Same,
            Some(shift) if alts().all(is_sequence) => shift,
            _ => return Aligned::Kept,
        };
        let added = before.iter().skip(before.len().saturating_sub(shift));
        let added: String = added.map(|b| char::from(plain(*b))).collect();
        let mut alleles = vec![format!("{added}{reference}")];
        alleles.extend(alts().map(|alt| added.clone() + &alt.to_ascii_uppercase()));
        // The start stays: without it, the longest move could not be found again by trimming.
        while alleles.iter().all(|a| a.len() > 1) && {
            let mut last = alleles.iter().map(|a| a.as_bytes().last());
            let first = last.next();
            last.all(|base| Some(base) == first)
        } {
            for allele in &mut alleles {
                allele.pop();
            }
        }
        let alts = alleles.split_off(1).join(",");
        let reference = alleles.pop().unwrap_or_default();
        Aligned::Moved(self.pos.saturating_sub(shift), reference, alts)
    }
}

/// How far the indel between `reference` and `alt` can be moved into the bases `before` it; `None`
/// if that is more than [`MAX_SHIFT`].
fn shift_of(reference: &[u8], alt: &str, before: &[u8]) -> Option<usize> {
    let alt = alt.as_bytes();
    let (short, long) = if reference.len() < alt.len() {
        (reference, alt)
    } else {
        (alt, reference)
    };
    let same = short.iter().rev().zip(long.iter().rev());
    let same = same.take_while(|(a, b)| a == b).count();
    // Without the bases they share at the end, one base of the shorter allele is left. Else the last
    // bases differ.
    let Some((anchor, _)) = short.split_first().filter(|_| same >= short.len()) else {
        return Some(0);
    };
    let long = long.get(..=long.len().checked_sub(short.len())?)?;
    // One base after the other moves from the end of the longer allele to its start.
    let before = |back: usize| Some(plain(*before.get(before.len().checked_sub(back)?)?));
    let mut shift = 0_usize;
    loop {
        let first = if shift == 0 {
            Some(*anchor)
        } else {
            before(shift)
        };
        let last = match long.len().checked_sub(shift.saturating_add(1)) {
            Some(at) => long.get(at).copied(),
            None => before(shift.saturating_add(1).saturating_sub(long.len())),
        };
        // Unknown bases are not a repeat.
        let goes_on = first == last && first.is_some_and(|b| b"ACGT".contains(&b));
        if !goes_on || before(shift.saturating_add(1)).is_none() {
            return Some(shift);
        }
        if shift == MAX_SHIFT {
            return None;
        }
        shift = shift.saturating_add(1);
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing, clippy::string_slice)]
#[path = "reference_tests.rs"]
mod tests;
