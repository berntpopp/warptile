//! Counts of values that ingest could not store as written, for the caller to report.

use std::sync::Mutex;
use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;
use warptile_core::{AlleleUid, AlleleUidHashMap, CallsetId, ContigId};

use super::bulk::ParsedLine;
use super::cells::Cells;
use super::genotype::Gt;

/// Per-sample structural variant `FORMAT` quality metrics (`CN`, `QS`, `NP`, `PE`/`PR`, `SR`).
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct SvFormatMetrics {
    /// Copy number (`FORMAT/CN`).
    pub cn: Option<f32>,
    /// Quality score (`FORMAT/QS`).
    pub qs: Option<f32>,
    /// Number of points / targets / exons (`FORMAT/NP`).
    pub np: Option<u32>,
    /// Paired-end discordant read-pair support (`FORMAT/PE`, or Manta `FORMAT/PR` alt count).
    pub pe: Option<u32>,
    /// Split-read support (`FORMAT/SR`, alt count if `ref,alt` pair).
    pub sr: Option<u32>,
}

impl SvFormatMetrics {
    /// `true` if at least one SV `FORMAT` metric is populated.
    #[must_use]
    pub const fn any_present(self) -> bool {
        self.cn.is_some()
            || self.qs.is_some()
            || self.np.is_some()
            || self.pe.is_some()
            || self.sr.is_some()
    }
}

/// Carrier-level SV `FORMAT` metrics emitted during ingest.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SvCallMetric {
    /// Canonical allele identifier.
    pub allele_uid: AlleleUid,
    /// Callset of the carrier, as numbered by the options of the ingest.
    pub callset: CallsetId,
    /// Parsed SV `FORMAT` metrics for this carrier call.
    pub metrics: SvFormatMetrics,
}

/// Counters filled while a file is read.
#[derive(Debug, Default)]
pub struct IngestNotes {
    capped_gq: AtomicU64,
    conflicting_calls: AtomicU64,
    aligned_lines: AtomicU64,
    unaligned_lines: AtomicU64,
    data_lines: AtomicU64,
    called_genotypes: AtomicU64,
    called_from_cn: AtomicU64,
    gvcf_non_ref_lines: AtomicU64,
    uncalled_with_evidence: AtomicU64,
    sv_metrics: Mutex<Vec<SvCallMetric>>,
    /// Unit and number of each line with a symbolic allele whose `END` is before `POS`.
    reversed_ends: Mutex<Vec<(&'static str, u64)>>,
}

impl IngestNotes {
    /// Calls with `GQ` above 255. All but a tag of lossless capsules have 255 instead.
    #[must_use]
    pub fn capped_gq(&self) -> u64 {
        self.capped_gq.load(Ordering::Relaxed)
    }

    /// Calls of a sample for an allele that an earlier line calls differently. The copies of both
    /// lines are added up, up to the ploidy.
    #[must_use]
    pub fn conflicting_calls(&self) -> u64 {
        self.conflicting_calls.load(Ordering::Relaxed)
    }

    /// Lines with an indel that was moved to the left.
    #[must_use]
    pub fn aligned_lines(&self) -> u64 {
        self.aligned_lines.load(Ordering::Relaxed)
    }

    /// Lines with an indel that could be moved but was not, because of another allele of the line
    /// or the length of the repeat.
    #[must_use]
    pub fn unaligned_lines(&self) -> u64 {
        self.unaligned_lines.load(Ordering::Relaxed)
    }

    /// Data lines read from the input file.
    #[must_use]
    pub fn data_lines(&self) -> u64 {
        self.data_lines.load(Ordering::Relaxed)
    }

    /// Sample genotypes with at least one called allele (not `./.` or `.|.`).
    #[must_use]
    pub fn called_genotypes(&self) -> u64 {
        self.called_genotypes.load(Ordering::Relaxed)
    }

    /// No-calls of `<DEL>` and `<DUP>` that got a genotype from `FORMAT/CN`.
    #[must_use]
    pub fn called_from_cn(&self) -> u64 {
        self.called_from_cn.load(Ordering::Relaxed)
    }

    /// Data lines whose `ALT` column included a `gVCF` `<NON_REF>` or `<*>` symbolic allele.
    #[must_use]
    pub fn gvcf_non_ref_lines(&self) -> u64 {
        self.gvcf_non_ref_lines.load(Ordering::Relaxed)
    }

    /// Data lines with zero called genotypes that still carry depth, `GQ`, or `PL`/`LPL` evidence.
    #[must_use]
    pub fn uncalled_with_evidence(&self) -> u64 {
        self.uncalled_with_evidence.load(Ordering::Relaxed)
    }

    pub(super) fn record_batch(
        &self,
        data_lines: u64,
        called_genotypes: u64,
        gvcf_non_ref_lines: u64,
        uncalled_with_evidence: u64,
    ) {
        if data_lines > 0 {
            self.data_lines.fetch_add(data_lines, Ordering::Relaxed);
        }
        if called_genotypes > 0 {
            self.called_genotypes
                .fetch_add(called_genotypes, Ordering::Relaxed);
        }
        if gvcf_non_ref_lines > 0 {
            self.gvcf_non_ref_lines
                .fetch_add(gvcf_non_ref_lines, Ordering::Relaxed);
        }
        if uncalled_with_evidence > 0 {
            self.uncalled_with_evidence
                .fetch_add(uncalled_with_evidence, Ordering::Relaxed);
        }
    }

    pub(super) fn add_aligned(&self) {
        self.aligned_lines.fetch_add(1, Ordering::Relaxed);
    }

    pub(super) fn add_unaligned(&self) {
        self.unaligned_lines.fetch_add(1, Ordering::Relaxed);
    }

    pub(super) fn add_capped_gq(&self) {
        self.capped_gq.fetch_add(1, Ordering::Relaxed);
    }

    pub(super) fn add_called_from_cn(&self) {
        self.called_from_cn.fetch_add(1, Ordering::Relaxed);
    }

    pub(super) fn add_called_genotypes(&self, count: u64) {
        if count > 0 {
            self.called_genotypes.fetch_add(count, Ordering::Relaxed);
        }
    }

    pub(super) fn record_sv_metric(&self, entry: SvCallMetric) {
        let mut guard = self
            .sv_metrics
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        guard.push(entry);
    }

    pub(super) fn add_reversed_end(&self, unit: &'static str, line: u64) {
        let lines = self.reversed_ends.lock();
        let mut lines = lines.unwrap_or_else(std::sync::PoisonError::into_inner);
        lines.push((unit, line));
    }

    /// Takes out what and which number each line is that has a symbolic allele with `END` before `POS`.
    #[must_use]
    pub fn take_reversed_ends(&self) -> Vec<(&'static str, u64)> {
        let lines = self.reversed_ends.lock();
        let mut lines = lines.unwrap_or_else(std::sync::PoisonError::into_inner);
        std::mem::take(&mut *lines)
    }

    /// Drains and returns all collected carrier SV `FORMAT` metrics.
    #[must_use]
    pub fn take_sv_metrics(&self) -> Vec<SvCallMetric> {
        let mut guard = self
            .sv_metrics
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        std::mem::take(&mut *guard)
    }
}

/// What one genotype says about one allele.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct AlleleCall {
    called: usize,
    copies: usize,
    /// Haplotypes with the allele, one bit each, if the genotype is phased.
    haplotypes: Option<u8>,
}

impl AlleleCall {
    /// What a plain hom-ref genotype says about any other allele.
    fn of_hom_ref(gt: Gt) -> Self {
        Self {
            called: 2,
            copies: 0,
            haplotypes: gt.is_phased().then_some(0),
        }
    }

    /// What the genotype `gt` of `sample` says about allele `alt` of `line`.
    fn of(line: &ParsedLine<'_>, (sample, gt): (usize, Gt), alt: u16) -> Self {
        if gt.ref_copies() == Some(2) {
            return Self::of_hom_ref(gt);
        }
        // The lines are parsed afterwards, which reports malformed genotypes with their place.
        let Some(gt) = gt.call().or_else(|| line.genotype(sample)) else {
            return Self::default();
        };
        let own: Vec<bool> = gt
            .alleles
            .iter()
            .map(|a| a.map(|n| line.site.stored_allele(n)) == Some(alt))
            .collect();
        let bits = own.iter().rev();
        let bits = bits.fold(0_u8, |bits, own| (bits << 1) | u8::from(*own));
        Self {
            called: gt.alleles.iter().flatten().count(),
            copies: own.iter().filter(|own| **own).count(),
            haplotypes: (gt.phased && own.len() > 1).then_some(bits),
        }
    }

    fn all(line: &ParsedLine<'_>, alt: u16, samples: usize) -> Vec<Self> {
        let list = match &line.samples.cells {
            Cells::All(cells) => {
                let gts = cells.iter().map(|cell| cell.gt).enumerate();
                return gts.map(|gt| Self::of(line, gt, alt)).collect();
            }
            Cells::Listed(list) => list,
        };
        let mut calls = vec![Self::of_hom_ref(list.usual); samples];
        for cell in list.all_cells().iter() {
            let index = usize::try_from(cell.sample).unwrap_or(usize::MAX);
            if let Some(call) = calls.get_mut(index) {
                *call = Self::of(line, (index, cell.gt), alt);
            }
        }
        calls
    }

    fn contradicts(self, other: Self) -> bool {
        let phases = self.haplotypes.zip(other.haplotypes);
        self.called > 0
            && other.called > 0
            && (self.copies != other.copies || phases.is_some_and(|(a, b)| a != b))
    }
}

/// Where an allele that comes again was before.
enum Earlier<'l, 't> {
    Line((&'l ParsedLine<'t>, u16)),
    Calls(Vec<AlleleCall>),
}

/// Finds alleles that several lines of a file describe.
#[derive(Debug, Default)]
pub(super) struct RepeatedAlleles {
    /// Calls of the last lines of the previous batch, which the next lines may repeat.
    open: AlleleUidHashMap<Vec<AlleleCall>>,
}

impl RepeatedAlleles {
    /// Counts the contradicting calls among `lines`, the next ones of the file, and those before.
    pub(super) fn check(&mut self, lines: &[ParsedLine<'_>], samples: usize, notes: &IngestNotes) {
        let mut seen: AlleleUidHashMap<(&ParsedLine<'_>, u16)> = AlleleUidHashMap::default();
        let mut repeats = Vec::new();
        for line in lines {
            for alt in &line.site.precomputed_alts {
                let index = alt.alt_idx_1based;
                let earlier = match seen.insert(alt.allele_uid, (line, index)) {
                    Some(earlier) => Earlier::Line(earlier),
                    None => match self.open.remove(&alt.allele_uid) {
                        Some(calls) => Earlier::Calls(calls),
                        None => continue,
                    },
                };
                repeats.push(((line, index), earlier));
            }
        }
        if !repeats.is_empty() {
            let count_one =
                |((line, index), earlier): ((&ParsedLine<'_>, u16), Earlier<'_, '_>)| {
                    let earlier = match earlier {
                        Earlier::Line((line, index)) => AlleleCall::all(line, index, samples),
                        Earlier::Calls(calls) => calls,
                    };
                    let calls = AlleleCall::all(line, index, samples);
                    let pairs = calls.iter().zip(&earlier);
                    pairs.filter(|(a, b)| a.contradicts(**b)).count()
                };
            let count: usize = if repeats.len() < 16 || rayon::current_thread_index().is_some() {
                repeats.into_iter().map(count_one).sum()
            } else {
                repeats.into_par_iter().map(count_one).sum()
            };
            let count = u64::try_from(count).unwrap_or(u64::MAX);
            notes.conflicting_calls.fetch_add(count, Ordering::Relaxed);
        }
        // Alleles left of the last `POS` cannot come again.
        let Some(last) = lines.last().map(|l| (l.site.contig, l.site.pos_0based)) else {
            return;
        };
        let reaches = |contig: ContigId, pos: u32| contig == last.0 && pos >= last.1;
        self.open.clear();
        for (uid, (line, index)) in seen {
            let alts = line.site.precomputed_alts.iter();
            if alts
                .filter(|a| a.alt_idx_1based == index)
                .any(|a| reaches(line.site.contig, a.pos_0based))
            {
                self.open.insert(uid, AlleleCall::all(line, index, samples));
            }
        }
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::sync::Arc;

    use warptile_capsule::HeaderTemplateStore;

    use super::IngestNotes;
    use crate::contig::ContigRegistry;
    use crate::vcf_ingest::{VcfIngestOptions, ingest_vcf_str};

    fn ingest_notes(vcf: &str) -> Arc<IngestNotes> {
        let opts = VcfIngestOptions::default();
        let mut headers = HeaderTemplateStore::default();
        let mut contigs = ContigRegistry::new();
        ingest_vcf_str(vcf, &opts, &mut headers, &mut contigs, None).unwrap();
        opts.notes
    }

    #[test]
    fn batch_notes_count_called_combine_gvcfs_and_empty_vcfs() {
        let called = concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
            "chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT:DP\t0/1:30\t0/0:25\n",
            "chr1\t200\t.\tC\tT\t.\tPASS\t.\tGT:DP\t./.:.\t1/1:20\n",
        );
        let n = ingest_notes(called);
        assert_eq!(n.data_lines(), 2);
        assert_eq!(n.called_genotypes(), 3);
        assert_eq!(n.gvcf_non_ref_lines(), 0);
        assert_eq!(n.uncalled_with_evidence(), 0);

        let combine_gvcfs = concat!(
            "##fileformat=VCFv4.2\n",
            "##ALT=<ID=NON_REF,Description=\"Any non-ref allele\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
            "chr1\t100\t.\tA\tG,<NON_REF>\t.\t.\t.\tGT:DP:GQ:PL\t./.:30:99:0,99,990,99,990,990\t./.:25:60:0,60,600,60,600,600\n",
            "chr1\t200\t.\tC\t<NON_REF>\t.\t.\tEND=250\tGT:DP:GQ:PL\t.|.:20:50:0,50,500\t./.:18:45:0,45,450\n",
        );
        let n = ingest_notes(combine_gvcfs);
        assert_eq!(n.data_lines(), 2);
        assert_eq!(n.called_genotypes(), 0);
        assert_eq!(n.gvcf_non_ref_lines(), 2);
        assert_eq!(n.uncalled_with_evidence(), 2);

        let empty = concat!(
            "##fileformat=VCFv4.2\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        );
        let n = ingest_notes(empty);
        assert_eq!(n.data_lines(), 0);
        assert_eq!(n.called_genotypes(), 0);
        assert_eq!(n.gvcf_non_ref_lines(), 0);
        assert_eq!(n.uncalled_with_evidence(), 0);
    }
}
