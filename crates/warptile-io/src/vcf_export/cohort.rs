//! Streaming multi-sample cohort `VCF`/`BCF` writer over resolved [`GenotypeCell`]s.
//!
//! Genotypes keep the separator and the allele order of the source call. Stores written before tiles
//! kept phase give unphased genotypes in ascending order. Haploid calls (`1`) and half-calls (`./1`)
//! are written as they were called, see [`call_width`]; an uncalled subject is missing (`./.`), never `0/0`.

use std::io::Write;

use rayon::prelude::*;
use warptile_catalog::{GenotypeCell, LocusQueryResult, allele_linear_locus};
use warptile_core::{
    ContigId, ContigPloidyKind, CoreError, OneCopy, ParIntervals, SexKaryotype, expected_ploidy,
};

use super::CohortVariantSite;
use super::cohort_encode::{encode_bcf, encode_text, header_text};
use super::output::{FileIndex, IndexFormat, Output};
use crate::contig::ContigRegistry;

/// Allele code of an uncalled copy (`.`).
pub(super) const ALLELE_MISSING: i16 = -1;
/// Padding after the last copy of a sample with lower ploidy than the record maximum.
pub(super) const ALLELE_END: i16 = -2;

/// Byte format of a cohort export.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CohortVcfFormat {
    /// Plain-text `VCF`.
    Vcf,
    /// `BGZF`-compressed `VCF`.
    VcfGz,
    /// `BCFv2.2`.
    Bcf,
}

/// One output sample column.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CohortSample {
    /// Column name.
    pub name: String,
    /// Karyotype deciding the expected ploidy on sex chromosomes.
    pub karyotype: SexKaryotype,
}

/// Header-level settings of a cohort export.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CohortVcfOptions {
    /// Byte format.
    pub format: CohortVcfFormat,
    /// Write `FORMAT` columns; otherwise one summary row per allele without samples.
    pub genotypes: bool,
    /// Write `FORMAT/GQ` for carriers (`false` when the store has no genotype qualities).
    pub quality: bool,
}

/// Allele counts of one output record.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub(super) struct Counts {
    pub(super) an: u64,
    pub(super) star: u64,
    /// `(copies, homozygous subjects)` per `ALT`.
    pub(super) alts: Vec<(u64, u64)>,
    /// Whether every carrier passed; `None` without carriers.
    pub(super) pass: Option<bool>,
}

impl From<&LocusQueryResult> for Counts {
    fn from(res: &LocusQueryResult) -> Self {
        Self {
            an: res.an.an_total_with_star,
            star: res.an.star_ac,
            alts: vec![(res.ac, res.hom_alt_subjects)],
            pass: (res.ac > 0).then_some(res.ac_pass == res.ac),
        }
    }
}

/// Fully resolved output record.
pub(super) struct Record<'a> {
    pub(super) contig_index: usize,
    pub(super) contig: &'a str,
    pub(super) pos_0based: u32,
    pub(super) id: Option<&'a str>,
    pub(super) ref_bases: &'a [u8],
    pub(super) alts: Vec<&'a [u8]>,
    pub(super) end: Option<u32>,
    pub(super) counts: Counts,
    pub(super) calls: Option<Calls>,
}

/// Per-sample values of one record.
#[derive(Debug, Default)]
pub(super) struct Calls {
    /// Allele slots per sample.
    pub(super) width: usize,
    /// Row-major allele codes (`samples * width`).
    pub(super) alleles: Vec<i16>,
    /// Whether each sample's genotype is phased.
    pub(super) phased: Vec<bool>,
    /// `GQ` per sample (`0` = missing); empty when the column is not written.
    pub(super) gq: Vec<Option<u8>>,
    /// Encoded `BCF` codes that take the place of `alleles` and `phased`, unless empty.
    pub(super) packed: Vec<u8>,
}

/// Bytes and the number of records in them.
pub(super) type EncodedRecords = (Vec<u8>, u64);

/// Streaming cohort `VCF`/`BCF` writer; see the module documentation for genotype semantics.
pub struct CohortVcfWriter<W: Write> {
    sink: Output<W>,
    pub(super) layout: Layout,
    pub(super) records: u64,
}

/// Everything record encoding needs besides the output stream.
pub(super) struct Layout {
    contigs: Vec<(ContigId, String, ContigPloidyKind)>,
    pub(super) samples: Vec<CohortSample>,
    pub(super) options: CohortVcfOptions,
    par: ParIntervals,
}

impl<W: Write> CohortVcfWriter<W> {
    /// Writes the header for the contigs of `sites` and the given samples. `par` are the
    /// pseudoautosomal regions of the store.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on write failure.
    pub fn create(
        writer: W,
        contigs: &ContigRegistry,
        sites: &[CohortVariantSite],
        samples: Vec<CohortSample>,
        options: CohortVcfOptions,
        par: ParIntervals,
    ) -> Result<Self, CoreError> {
        let mut used: Vec<ContigId> = sites.iter().map(|s| s.contig).collect();
        used.sort_unstable();
        used.dedup();
        let used: Vec<(ContigId, String, ContigPloidyKind)> = used
            .into_iter()
            .map(|id| (id, contigs.name_or_fallback(id), contigs.ploidy_kind(id)))
            .collect();
        let names = used.iter().map(|(_, name, _)| name.as_str());
        let header = header_text(names, &samples, options);
        let mut sink = Output::new(writer, options.format);
        if options.format == CohortVcfFormat::Bcf {
            let len = u32::try_from(header.len().saturating_add(1)).map_err(|_| {
                CoreError::IntegerOverflow {
                    context: "BCF header length (u32)",
                }
            })?;
            sink.put(b"BCF\x02\x02")?;
            sink.put(&len.to_le_bytes())?;
            sink.put(header.as_bytes())?;
            sink.put(&[0])?;
        } else {
            sink.put(header.as_bytes())?;
        }
        Ok(Self {
            sink,
            layout: Layout {
                contigs: used,
                samples,
                options,
                par,
            },
            records: 0,
        })
    }

    /// Also makes an index of the records of `sites`, all that will be written. Plain text gets none.
    #[must_use]
    pub fn with_index(mut self, sites: &[CohortVariantSite]) -> Self {
        let end = sites.iter().map(site_end).max();
        self.sink.start_index(end.unwrap_or(0));
        self
    }

    /// Also makes an index in an explicit [`IndexFormat`] (`Auto`, `Tbi`, or `Csi`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] when `Tbi` is incompatible with `BCF` or `> 512 Mb` sites.
    pub fn with_index_format(
        mut self,
        sites: &[CohortVariantSite],
        index_format: IndexFormat,
    ) -> Result<Self, CoreError> {
        let end = sites.iter().map(site_end).max().unwrap_or(0);
        self.sink.start_index_with_format(end, index_format)?;
        Ok(self)
    }

    /// Writes consecutive sites with their genotype rows (`rows[i][column]` for `sites[i]`).
    ///
    /// With genotypes enabled, sites sharing `(contig, POS, REF)` become one multi-allelic record,
    /// so a caller must not split such a run over two calls.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on mismatched dimensions or [`CoreError::Storage`] on write
    /// failure.
    pub fn write_sites(
        &mut self,
        sites: &[CohortVariantSite],
        rows: &[Vec<GenotypeCell>],
    ) -> Result<(), CoreError> {
        if rows.len() != sites.len() || rows.iter().any(|r| r.len() != self.layout.samples.len()) {
            return Err(CoreError::Codec(
                "cohort export: genotype rows do not match sites and samples".to_owned(),
            ));
        }
        for (first, records) in self.layout.encode_sites(sites, rows)? {
            self.put(sites.get(first), &records)?;
        }
        Ok(())
    }

    /// Writes the records of `site` and those that share its position and `REF`.
    pub(super) fn put(
        &mut self,
        site: Option<&CohortVariantSite>,
        (bytes, n): &EncodedRecords,
    ) -> Result<(), CoreError> {
        let from = self.sink.position();
        self.sink.put(bytes)?;
        self.records = self.records.saturating_add(*n);
        if let Some(site) = site {
            let (_, contig) = self.layout.contig_of(site)?;
            let span = (site.pos_0based, site_end(site));
            self.sink.index_records(contig, span, *n, from);
        }
        Ok(())
    }

    /// Writes one summary row from a locus query result.
    pub(super) fn write_summary(
        &mut self,
        site: &CohortVariantSite,
        result: &LocusQueryResult,
    ) -> Result<(), CoreError> {
        let record = self
            .layout
            .record(&[site], Counts::from(result), None, false)?;
        let bytes = self.layout.encode(&record)?;
        self.put(Some(site), &(bytes, 1))
    }

    /// Flushes buffers (and the `BGZF` end marker) and returns the writer and the record count.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] on write failure.
    pub fn finish(self) -> Result<(W, u64), CoreError> {
        let (inner, records, _) = self.finish_with_index()?;
        Ok((inner, records))
    }

    /// As [`Self::finish`], with the index that [`Self::with_index`] asked for. There is none if the
    /// records are not sorted.
    ///
    /// # Errors
    /// As [`Self::finish`].
    pub fn finish_with_index(self) -> Result<(W, u64, Option<FileIndex>), CoreError> {
        let contigs = self.layout.contigs.iter();
        let (mut inner, index) = self
            .sink
            .finish(contigs.map(|(_, name, _)| name.as_str()))?;
        inner.flush().map_err(|e| write_err(&e))?;
        Ok((inner, self.records, index))
    }
}

impl Layout {
    pub(super) fn kind_of(&self, site: &CohortVariantSite) -> ContigPloidyKind {
        self.contigs
            .iter()
            .find(|(id, _, _)| *id == site.contig)
            .map_or(ContigPloidyKind::Autosome, |(_, _, kind)| *kind)
    }

    /// Index of the contig of `site` in the header, and its name.
    fn contig_of(&self, site: &CohortVariantSite) -> Result<(usize, &str), CoreError> {
        let mut contigs = self.contigs.iter().enumerate();
        contigs
            .find(|(_, (id, _, _))| *id == site.contig)
            .map(|(i, (_, name, _))| (i, name.as_str()))
            .ok_or_else(|| CoreError::NotFound(format!("contig {} in header", site.contig.0)))
    }

    pub(super) fn encode(&self, record: &Record<'_>) -> Result<Vec<u8>, CoreError> {
        if self.options.format == CohortVcfFormat::Bcf {
            encode_bcf(record, self.samples.len())
        } else {
            encode_text(record)
        }
    }

    /// Encodes consecutive sites with their rows into records, each with the index of its first
    /// site and the number of records in its bytes.
    pub(super) fn encode_sites(
        &self,
        sites: &[CohortVariantSite],
        rows: &[Vec<GenotypeCell>],
    ) -> Result<Vec<(usize, EncodedRecords)>, CoreError> {
        let groups = if self.options.genotypes {
            group_sites(sites)
        } else {
            (0..sites.len()).map(|i| vec![i]).collect()
        };
        groups
            .par_iter()
            .map(|group| {
                let first = group.first().copied().unwrap_or(0);
                Ok((first, self.encode_group(sites, rows, group)?))
            })
            .collect()
    }

    fn encode_group(
        &self,
        sites: &[CohortVariantSite],
        rows: &[Vec<GenotypeCell>],
        group: &[usize],
    ) -> Result<(Vec<u8>, u64), CoreError> {
        let members: Vec<(&CohortVariantSite, &[GenotypeCell])> = group
            .iter()
            .filter_map(|&i| Some((sites.get(i)?, rows.get(i)?.as_slice())))
            .collect();
        if let Some(bytes) = self.encode_joint(&members)? {
            return Ok((bytes, 1));
        }
        // A subject carries more copies than its ploidy, or two alleles on one haplotype: they came
        // from separate source lines and cannot share one genotype.
        let mut out = Vec::new();
        for member in &members {
            let bytes = self
                .encode_joint(std::slice::from_ref(member))?
                .ok_or_else(|| {
                    CoreError::Codec(format!(
                        "allele copies exceed ploidy at contig {} position {}",
                        member.0.contig.0,
                        member.0.pos_0based.saturating_add(1)
                    ))
                })?;
            out.extend_from_slice(&bytes);
        }
        Ok((out, u64::try_from(members.len()).unwrap_or(u64::MAX)))
    }

    fn encode_joint(
        &self,
        members: &[(&CohortVariantSite, &[GenotypeCell])],
    ) -> Result<Option<Vec<u8>>, CoreError> {
        let Some((first, _)) = members.first() else {
            return Ok(Some(Vec::new()));
        };
        let kind = self.kind_of(first);
        let mut counts = Counts {
            alts: vec![(0, 0); members.len()],
            ..Counts::default()
        };
        let star_code = i16::try_from(members.len().saturating_add(1)).map_err(|_| {
            CoreError::IntegerOverflow {
                context: "cohort ALT count (i16)",
            }
        })?;
        // Allele codes of all samples in a row, and where each sample ends.
        let mut codes: Vec<i16> = Vec::with_capacity(self.samples.len().saturating_mul(2));
        let mut ends: Vec<usize> = Vec::with_capacity(self.samples.len());
        let with_gq = self.options.genotypes && self.options.quality;
        let mut gq = Vec::new();
        let mut separators = Vec::new();
        let mut width = 1_usize;
        for (column, sample) in self.samples.iter().enumerate() {
            let cells = members.iter().filter_map(|(_, row)| row.get(column));
            let (mut star, mut copies, mut quality) = (0_u8, 0_u8, None);
            let shape = |c: &GenotypeCell| (c.ploidy, c.phase.one_copy());
            let (ploidy, written) = cells
                .clone()
                .next_back()
                .map_or((0, OneCopy::Unknown), shape);
            // Records of one position can call a sample on different numbers of copies.
            if cells.clone().any(|c| c.ploidy != ploidy) {
                return Ok(None);
            }
            for cell in cells.clone() {
                star = star.max(cell.star);
                copies = copies.saturating_add(cell.dosage);
                quality = quality.max(cell.gq);
                if cell.dosage > 0 {
                    counts.pass = Some(counts.pass.unwrap_or(true) && cell.pass);
                }
            }
            if copies > ploidy {
                return Ok(None);
            }
            let star = star.min(ploidy - copies);
            let expected = call_width(
                (sample.karyotype, kind),
                first.pos_0based,
                (ploidy, written),
                &self.par,
            );
            counts.an = counts.an.saturating_add(u64::from(ploidy));
            counts.star = counts.star.saturating_add(u64::from(star));
            for (slot, cell) in counts.alts.iter_mut().zip(cells.clone()) {
                slot.0 = slot.0.saturating_add(u64::from(cell.dosage));
                slot.1 = slot.1.saturating_add(u64::from(cell.dosage >= 2));
            }
            if !self.options.genotypes {
                continue;
            }
            let Some((phased, first)) = joint_phase(&cells, star_code) else {
                return Ok(None);
            };
            // Only a call of several copies can be phased.
            let expected = expected.max(if phased && ploidy == 0 { 2 } else { 0 });
            let start = codes.len();
            let mut push = |code: i16, copies: u8| {
                codes.extend(std::iter::repeat_n(code, usize::from(copies)));
            };
            push(ALLELE_MISSING, expected.saturating_sub(ploidy));
            push(0, ploidy - copies - star);
            for (code, cell) in (1_i16..).zip(cells) {
                push(code, cell.dosage);
            }
            push(star_code, star);
            if let Some(code) = first
                && let Some(call) = codes.get_mut(start..)
                && let Some(at) = call.iter().position(|&c| c == code)
                && let Some(head) = call.get_mut(..=at)
            {
                head.rotate_right(1);
            }
            separators.push(phased);
            width = width.max(codes.len().saturating_sub(start));
            ends.push(codes.len());
            if with_gq {
                gq.push(quality);
            }
        }
        let calls = self.options.genotypes.then(|| Calls {
            width,
            alleles: pad_calls(codes, &ends, width),
            phased: separators,
            gq,
            packed: Vec::new(),
        });
        let sites: Vec<&CohortVariantSite> = members.iter().map(|(site, _)| *site).collect();
        let star_alt = self.options.genotypes && counts.star > 0;
        let record = self.record(&sites, counts, calls, star_alt)?;
        self.encode(&record).map(Some)
    }

    pub(super) fn record<'a>(
        &'a self,
        sites: &[&'a CohortVariantSite],
        mut counts: Counts,
        calls: Option<Calls>,
        star_alt: bool,
    ) -> Result<Record<'a>, CoreError> {
        let first = *sites
            .first()
            .ok_or_else(|| CoreError::Codec("empty cohort record".to_owned()))?;
        let (contig_index, contig) = self.contig_of(first)?;
        let mut alts: Vec<&[u8]> = sites.iter().map(|s| s.alt_bases.as_slice()).collect();
        if star_alt {
            alts.push(b"*");
            counts.alts.push((counts.star, 0));
            if let (Some(slot), Some(calls)) = (counts.alts.last_mut(), &calls) {
                let code = i16::try_from(alts.len()).unwrap_or(i16::MAX);
                slot.1 = calls
                    .alleles
                    .chunks(calls.width)
                    .map(|c| c.iter().filter(|&&a| a != ALLELE_END))
                    .filter(|c| c.clone().next().is_some() && c.clone().all(|&a| a == code))
                    .fold(0_u64, |n, _| n.saturating_add(1));
            }
        }
        Ok(Record {
            contig_index,
            contig,
            pos_0based: first.pos_0based,
            id: sites
                .iter()
                .find_map(|s| s.record_id.as_deref().filter(|id| !id.is_empty())),
            ref_bases: &first.ref_bases,
            alts,
            end: symbolic_end(first),
            counts,
            calls,
        })
    }
}

/// End of a symbolic allele that spans more than its `REF` base.
fn symbolic_end(site: &CohortVariantSite) -> Option<u32> {
    (site.alt_bases.starts_with(b"<"))
        .then(|| allele_linear_locus(&site.allele_uid))
        .flatten()
        .filter(|&(_, _, ref_len)| ref_len > 1)
        .map(|(_, pos, ref_len)| pos.saturating_add(ref_len))
}

/// Position after the last one that a record of `site` spans.
fn site_end(site: &CohortVariantSite) -> u32 {
    let ref_len = u32::try_from(site.ref_bases.len()).unwrap_or(u32::MAX);
    let end = site.pos_0based.saturating_add(ref_len);
    end.max(symbolic_end(site).unwrap_or(0))
}

/// Fills the calls of `codes`, which stop at `ends`, up to `width`.
fn pad_calls(codes: Vec<i16>, ends: &[usize], width: usize) -> Vec<i16> {
    if codes.len() == ends.len().saturating_mul(width) {
        return codes;
    }
    let mut out = Vec::with_capacity(ends.len().saturating_mul(width));
    let mut start = 0;
    for (row, &end) in (1_usize..).zip(ends) {
        out.extend_from_slice(codes.get(start..end).unwrap_or_default());
        out.resize(row.saturating_mul(width), ALLELE_END);
        start = end;
    }
    out
}

/// Separator of a sample's genotype and the allele code it starts with, if that is not the first one
/// in ascending order. `None` when the cells put two alleles on the same haplotype, or when only one
/// of two carried alleles is phased.
fn joint_phase<'a>(
    cells: &(impl Iterator<Item = &'a GenotypeCell> + Clone),
    star_code: i16,
) -> Option<(bool, Option<i16>)> {
    let carried = (1_i16..).zip(cells.clone()).filter(|(_, c)| c.dosage > 0);
    let Some((_, one)) = carried.clone().next() else {
        let any = |f: fn(&GenotypeCell) -> bool| cells.clone().any(f);
        let first = if any(|c| c.phase.is_star_first()) {
            Some(star_code)
        } else {
            any(|c| c.phase.is_called_first()).then_some(0)
        };
        return Some((any(|c| c.phase.is_phased()), first));
    };
    let phased = one.phase.is_phased();
    if carried.clone().any(|(_, c)| c.phase.is_phased() != phased) {
        return None;
    }
    let mut firsts = carried.clone().filter(|(_, c)| c.phase.is_allele_first());
    let first = firsts.next().map(|(code, _)| code);
    let diploid_pair = one.ploidy == 2 && carried.count() == 2;
    if phased && (firsts.next().is_some() || (diploid_pair && first.is_none())) {
        return None;
    }
    let star = one.phase.is_star_first().then_some(star_code);
    Some((phased, first.or(star)))
}

pub(super) fn write_err(e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("write cohort export: {e}"))
}

/// Copies a genotype with `ploidy` called ones is written with. A store records whether a single
/// called copy was a haploid call or half of a diploid one. Only where it does not, as in older
/// stores, does the karyotype decide.
#[must_use]
pub fn call_width(
    (karyotype, kind): (SexKaryotype, ContigPloidyKind),
    pos_0based: u32,
    (ploidy, written): (u8, OneCopy),
    par: &ParIntervals,
) -> u8 {
    match (ploidy, written) {
        (1, OneCopy::Haploid) => return 1,
        (1, OneCopy::Half) => return 2,
        _ => {}
    }
    let expected = expected_ploidy(karyotype, kind, pos_0based, par);
    // Outside the PAR one called copy of a subject of unknown sex is a haploid call.
    let haploid = ploidy == 1
        && karyotype == SexKaryotype::Unknown
        && kind == ContigPloidyKind::ChrX
        && !par.is_x_par(pos_0based);
    let expected = if haploid { 1 } else { expected };
    expected.max(ploidy).max(1)
}

/// Splits `sites` into batches of about `size` that never divide a position.
pub fn site_batches(
    sites: &[CohortVariantSite],
    size: usize,
) -> impl Iterator<Item = &[CohortVariantSite]> {
    let size = size.max(1);
    let mut rest = sites;
    std::iter::from_fn(move || {
        let mut end = size.min(rest.len());
        while let (Some(last), Some(next)) = (rest.get(end.checked_sub(1)?), rest.get(end))
            && (last.contig, last.pos_0based) == (next.contig, next.pos_0based)
        {
            end += 1;
        }
        let (batch, tail) = rest.split_at(end);
        rest = tail;
        Some(batch)
    })
}

/// Groups indices of adjacent sites sharing `(contig, POS, REF)`; symbolic alleles stay alone.
fn group_sites(sites: &[CohortVariantSite]) -> Vec<Vec<usize>> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    // First group of the current (contig, POS) run.
    let mut run_start = 0_usize;
    for (i, site) in sites.iter().enumerate() {
        let same_locus = i
            .checked_sub(1)
            .and_then(|p| sites.get(p))
            .is_some_and(|p| (p.contig, p.pos_0based) == (site.contig, site.pos_0based));
        if !same_locus {
            run_start = groups.len();
        }
        let plain = is_sequence(&site.alt_bases);
        let home = groups.iter_mut().skip(run_start).find(|group| {
            plain
                && group.iter().all(|&j| {
                    sites.get(j).is_some_and(|other| {
                        is_sequence(&other.alt_bases)
                            && other.ref_bases == site.ref_bases
                            && other.alt_bases != site.alt_bases
                    })
                })
        });
        match home {
            Some(group) => group.push(i),
            None => groups.push(vec![i]),
        }
    }
    groups
}

fn is_sequence(alt: &[u8]) -> bool {
    !alt.is_empty() && alt.iter().all(u8::is_ascii_alphabetic)
}
