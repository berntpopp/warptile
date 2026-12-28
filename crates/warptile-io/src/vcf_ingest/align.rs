//! Lines with aligned indels, in the order of their new positions.

use std::ops::Range;

use rayon::prelude::*;
use warptile_core::CoreError;

use super::notes::IngestNotes;
use super::reference::{
    Aligned, BLOCK_BYTES, Bases, GenomeReader, MAX_SHIFT, ReferenceGenome, Site,
};
use super::site::unsorted;
use super::source::{LineBatch, NumberedLine, VariantSource, at_line, last_split};

/// A line and its place in the sorted file.
struct PlacedLine {
    /// Number of the contig in the order of the file.
    contig: u64,
    /// 0-based.
    pos: usize,
    line: NumberedLine<'static>,
}

/// Passes on the lines of a source after moving their indels.
pub(super) struct Aligner<'g> {
    genome: GenomeReader<'g>,
    notes: &'g IngestNotes,
    /// The last batch of the source.
    input: LineBatch,
    /// Lines that a later one can still precede, in order.
    held: Vec<PlacedLine>,
    /// Name, number and last `POS` of the current contig.
    contig: String,
    number: u64,
    last: usize,
    at_end: bool,
}

/// `CHROM`, the alleles, and the rest of a line from `QUAL` on; `None` if it is malformed, which
/// the parser reports.
fn site_of(line: &str) -> Option<(&str, &str, Site<'_>, &str)> {
    let mut columns = line.splitn(6, '\t');
    let contig = columns.next()?;
    let pos: u32 = columns.next()?.parse().ok()?;
    let id = columns.next()?;
    let site = Site {
        pos: usize::try_from(pos.checked_sub(1)?).ok()?,
        reference: columns.next()?,
        alts: columns.next()?,
    };
    let is_valid = !contig.is_empty()
        && !site.reference.is_empty()
        && site.reference.bytes().all(|b| b.is_ascii_alphabetic());
    let rest = columns.next()?;
    is_valid.then_some((contig, id, site, rest))
}

/// `rest` of a line, from `QUAL` on, with the new `END` in `INFO` if it has one.
fn with_end(rest: &str, end: usize) -> String {
    let mut columns: Vec<String> = rest.splitn(4, '\t').map(str::to_owned).collect();
    if let Some(info) = columns.get_mut(2) {
        let fields = info.split(';').map(|field| {
            let is_end = field.starts_with("END=");
            if is_end {
                format!("END={end}")
            } else {
                field.to_owned()
            }
        });
        *info = fields.collect::<Vec<_>>().join(";");
    }
    columns.join("\t")
}

impl PlacedLine {
    /// Checks the line and moves its indels.
    fn align(&mut self, genome: &Bases, notes: &IngestNotes) -> Result<(), CoreError> {
        let Some((contig, id, site, rest)) = site_of(&self.line.text) else {
            return Ok(());
        };
        site.check(genome)?;
        match site.align(genome) {
            Aligned::Same => {}
            Aligned::Kept => notes.add_unaligned(),
            Aligned::Moved(pos, reference, alts) => {
                let rest = with_end(rest, pos.saturating_add(reference.len()));
                let first = pos.saturating_add(1);
                let text = format!("{contig}\t{first}\t{id}\t{reference}\t{alts}\t{rest}");
                self.line.text = text.into();
                self.pos = pos;
                notes.add_aligned();
            }
        }
        Ok(())
    }
}

impl<'g> Aligner<'g> {
    /// # Errors
    /// Kept fallible for caller compatibility; reading validates on demand via the shared cache.
    #[allow(clippy::unnecessary_wraps)]
    pub(super) fn new(
        genome: &'g ReferenceGenome,
        notes: &'g IngestNotes,
    ) -> Result<Self, CoreError> {
        Ok(Self {
            genome: genome.reader(),
            notes,
            input: LineBatch::default(),
            held: Vec::new(),
            contig: String::new(),
            number: 0,
            last: 0,
            at_end: false,
        })
    }

    /// Like [`VariantSource::next_batch`].
    ///
    /// # Errors
    /// Same as [`VariantSource::next_batch`], and [`CoreError::Codec`] for a `REF` that differs from
    /// the genome or lines that are not sorted.
    pub(super) fn next_batch(
        &mut self,
        source: &mut VariantSource<'_>,
        batch: &mut LineBatch,
    ) -> Result<bool, CoreError> {
        while !self.at_end {
            self.at_end = !source.next_batch(&mut self.input)?;
            let lines = self.input.take_lines()?;
            let mut lines = self.place(lines, source.unit())?;
            self.held.append(&mut lines);
            self.held
                .par_sort_by_key(|l| (l.contig, l.pos, l.line.number));
            // No later line comes before this position.
            let safe = self.last.saturating_sub(MAX_SHIFT);
            let is_safe = |l: &PlacedLine| (l.contig, l.pos) <= (self.number, safe);
            let count = if self.at_end {
                self.held.len()
            } else {
                let count = self.held.partition_point(is_safe);
                let safe = self.held.iter().take(count);
                let safe: Vec<&[u8]> = safe.map(|l| l.line.text.as_bytes()).collect();
                last_split(&safe).unwrap_or(0)
            };
            if count > 0 {
                let rest = self.held.split_off(count);
                let ready = std::mem::replace(&mut self.held, rest);
                *batch = LineBatch::of_lines(ready.into_iter().map(|l| l.line).collect());
                return Ok(true);
            }
        }
        Ok(false)
    }

    /// Aligns the next lines of the file.
    fn place(
        &mut self,
        lines: Vec<NumberedLine<'static>>,
        unit: &str,
    ) -> Result<Vec<PlacedLine>, CoreError> {
        struct AlignPart {
            contig: String,
            lines: Range<usize>,
            block: Option<usize>,
            start: usize,
            end: usize,
        }

        let mut out: Vec<PlacedLine> = Vec::with_capacity(lines.len());
        // Group consecutive sites whose `[need_start, need_end)` fits in one shared `BLOCK_BYTES`
        // block (zero-copy `Arc<Bases>`), isolating block-boundary straddlers into tiny slices.
        let mut parts: Vec<AlignPart> = Vec::new();
        for line in lines {
            if let Some((contig, _, site, _)) = site_of(&line.text) {
                if contig != self.contig {
                    contig.clone_into(&mut self.contig);
                    self.number = self.number.saturating_add(1);
                    self.last = 0;
                }
                if site.pos < self.last {
                    let (pos, last) = (site.pos.saturating_add(1), self.last.saturating_add(1));
                    let error = unsorted(&format!("POS {pos} follows POS {last}"));
                    return Err(at_line(error, unit, line.number));
                }
                self.last = site.pos;
                let need_start = site.pos.saturating_sub(MAX_SHIFT.saturating_add(1));
                let need_end = site.pos.saturating_add(site.reference.len());
                let first_blk = need_start / BLOCK_BYTES;
                let last_blk = need_end.saturating_sub(1) / BLOCK_BYTES;
                let single_blk = (first_blk == last_blk).then_some(first_blk);
                let merged = single_blk.and_then(|blk| {
                    parts
                        .last_mut()
                        .filter(|p| p.contig == contig && p.block == Some(blk))
                });
                match merged {
                    Some(part) => {
                        part.lines.end = out.len().saturating_add(1);
                        part.start = part.start.min(need_start);
                        part.end = part.end.max(need_end);
                    }
                    None => parts.push(AlignPart {
                        contig: contig.to_owned(),
                        lines: out.len()..out.len().saturating_add(1),
                        block: single_blk,
                        start: need_start,
                        end: need_end,
                    }),
                }
            }
            out.push(PlacedLine {
                contig: self.number,
                pos: self.last,
                line,
            });
        }
        for part_spec in parts {
            let part = out.get_mut(part_spec.lines).unwrap_or_default();
            let Some(first) = part.first() else { continue };
            let number = first.line.number;
            let genome = self
                .genome
                .bases_view(&part_spec.contig, part_spec.start, part_spec.end);
            let genome = genome.map_err(|e| match e {
                CoreError::Codec(_) => at_line(e, unit, number),
                other => other,
            })?;
            let aligned = part.par_iter_mut().map(|line| {
                let number = line.line.number;
                let done = line.align(&genome, self.notes);
                done.map_err(|e| at_line(e, unit, number))
            });
            // The first error of the file, not of the fastest thread.
            aligned
                .collect::<Vec<_>>()
                .into_iter()
                .collect::<Result<(), _>>()?;
        }
        Ok(out)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic, clippy::indexing_slicing)]
mod tests {
    use std::fmt::Write as _;

    use super::*;

    /// A deletion at the end of every repeat of 800 bases, with SNVs in between: every deletion
    /// moves in front of many lines, also of earlier batches.
    #[test]
    fn moved_lines_are_sorted_across_batches() {
        const PART: usize = 1000;
        let part = format!("{}{}", "CG".repeat(100), "A".repeat(800));
        let sequence = part.repeat(60);
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("g.fa");
        let (one, all) = (sequence.len(), 2 * sequence.len());
        std::fs::write(&path, format!(">chr1\n{sequence}\n>chr2\n{sequence}\n")).unwrap();
        let index = format!(
            "chr1\t{one}\t6\t{one}\t{}\nchr2\t{one}\t{}\t{one}\t{}\n",
            one + 1,
            one + 13,
            one + 1
        );
        std::fs::write(dir.path().join("g.fa.fai"), index).unwrap();
        let genome = ReferenceGenome::open(&path).unwrap();

        // Long lines, so that there are several batches.
        let filter = "x".repeat(200);
        let mut text =
            String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        let mut expected = Vec::new();
        for contig in ["chr1", "chr2"] {
            for (at, base) in sequence.bytes().enumerate() {
                let (pos, base) = (at + 1, char::from(base));
                writeln!(text, "{contig}\t{pos}\t.\t{base}\tT\t.\t{filter}\t.").unwrap();
                expected.push((contig, pos, 0));
                if pos % PART == PART - 1 {
                    writeln!(
                        text,
                        "{contig}\t{pos}\t.\tAA\tA\t.\t{filter}\tEND={}",
                        pos + 1
                    )
                    .unwrap();
                    expected.push((contig, pos + 1 - 800, 1));
                }
            }
        }
        expected.sort_unstable();
        let mut source = VariantSource::from_vcf(text.as_bytes()).unwrap();
        let notes = IngestNotes::default();
        let mut aligner = Aligner::new(&genome, &notes).unwrap();
        let mut batch = LineBatch::default();
        let (mut found, mut batches) = (Vec::new(), 0);
        while aligner.next_batch(&mut source, &mut batch).unwrap() {
            batches += 1;
            batch
                .with_lines(|lines| {
                    for line in lines {
                        let columns: Vec<&str> = line.text.split('\t').collect();
                        let [contig, pos, _, reference, _, _, _, info] = columns[..] else {
                            panic!("{}", line.text)
                        };
                        let pos: usize = pos.parse().unwrap();
                        let is_deletion = reference.len() == 2;
                        assert_eq!(is_deletion, info == format!("END={}", pos + 1));
                        let contig = if contig == "chr1" { "chr1" } else { "chr2" };
                        found.push((contig, pos, i32::from(is_deletion)));
                    }
                    Ok(())
                })
                .unwrap();
        }
        assert!(batches > 2, "{batches}");
        assert_eq!(found.len(), all + 120);
        assert_eq!(notes.aligned_lines(), 120);
        assert!(found.iter().eq(&expected));
    }

    #[test]
    fn end_is_replaced_and_other_fields_stay() {
        let rest = "30\tPASS\tXEND=5;END=9;AC=1\tGT\t0/1";
        assert_eq!(with_end(rest, 4), "30\tPASS\tXEND=5;END=4;AC=1\tGT\t0/1");
        assert_eq!(with_end(".\t.\t.", 4), ".\t.\t.");
    }

    #[test]
    fn sparse_sites_across_large_gap_align_in_subchunks() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("sparse.fa");
        // Multi-megabase contig with homopolymers separated by >2 MiB blocks and one straddling a
        // 2 MiB block boundary.
        let mut seq = vec![b'C'; BLOCK_BYTES * 2 + 100_000];
        seq[10..20].fill(b'A');
        // Straddles the BLOCK_BYTES boundary so left-shift crosses from block 1 into block 0.
        seq[BLOCK_BYTES - 10..BLOCK_BYTES + 10].fill(b'A');
        seq[BLOCK_BYTES * 2 + 50_010..BLOCK_BYTES * 2 + 50_020].fill(b'A');
        let seq_str = std::str::from_utf8(&seq).unwrap();
        std::fs::write(&path, format!(">chr1\n{seq_str}\n")).unwrap();
        let len = seq.len();
        std::fs::write(
            dir.path().join("sparse.fa.fai"),
            format!("chr1\t{len}\t6\t{len}\t{}\n", len + 1),
        )
        .unwrap();
        let genome = ReferenceGenome::open(&path).unwrap();
        let vcf = format!(
            "\
##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t19\t.\tAA\tA\t.\t.\t.
chr1\t{}\t.\tAA\tA\t.\t.\t.
chr1\t{}\t.\tAA\tA\t.\t.\t.
",
            BLOCK_BYTES + 9,
            BLOCK_BYTES * 2 + 50_019,
        );
        let mut source = VariantSource::from_vcf(vcf.as_bytes()).unwrap();
        let notes = IngestNotes::default();
        let mut aligner = Aligner::new(&genome, &notes).unwrap();
        let mut batch = LineBatch::default();
        let mut positions = Vec::new();
        while aligner.next_batch(&mut source, &mut batch).unwrap() {
            batch
                .with_lines(|lines| {
                    for line in lines {
                        let pos: usize = line.text.split('\t').nth(1).unwrap().parse().unwrap();
                        positions.push(pos);
                    }
                    Ok(())
                })
                .unwrap();
        }
        assert_eq!(positions, [10, BLOCK_BYTES - 10, BLOCK_BYTES * 2 + 50_010]);
        assert_eq!(notes.aligned_lines(), 3);
    }
}
