//! Counts of values that ingest could not store as written, for the caller to report.

use std::sync::atomic::{AtomicU64, Ordering};

use rayon::prelude::*;
use warptile_core::{AlleleUidHashMap, ContigId};

use super::bulk::ParsedLine;
use super::bulk_parse::parse_gt_str;

/// Counters filled while a file is read.
#[derive(Debug, Default)]
pub struct IngestNotes {
    capped_gq: AtomicU64,
    conflicting_calls: AtomicU64,
}

impl IngestNotes {
    /// Calls with `GQ` above 255, which is stored as 255.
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

    pub(super) fn add_capped_gq(&self) {
        self.capped_gq.fetch_add(1, Ordering::Relaxed);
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
    fn of(line: &ParsedLine<'_>, sample: usize, alt: u16) -> Option<Self> {
        let text = line.gt_text(sample)?;
        if matches!(text, "0|0" | "0/0") {
            return Some(Self {
                called: 2,
                copies: 0,
                haplotypes: (text == "0|0").then_some(0),
            });
        }
        // The lines are parsed afterwards, which reports malformed genotypes with their place.
        let Ok(gt) = parse_gt_str(text) else {
            return Some(Self::default());
        };
        let own: Vec<bool> = gt
            .alleles
            .iter()
            .map(|a| a.map(|n| line.site.stored_allele(n)) == Some(alt))
            .collect();
        let bits = own.iter().rev();
        let bits = bits.fold(0_u8, |bits, own| (bits << 1) | u8::from(*own));
        Some(Self {
            called: gt.alleles.iter().flatten().count(),
            copies: own.iter().filter(|own| **own).count(),
            haplotypes: (gt.phased && own.len() > 1).then_some(bits),
        })
    }

    fn all(line: &ParsedLine<'_>, alt: u16, samples: usize) -> Vec<Self> {
        let calls = (0..samples).map_while(|sample| Self::of(line, sample, alt));
        calls.collect()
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
        let count: usize = repeats
            .into_par_iter()
            .map(|((line, index), earlier)| {
                let earlier = match earlier {
                    Earlier::Line((line, index)) => AlleleCall::all(line, index, samples),
                    Earlier::Calls(calls) => calls,
                };
                let calls = AlleleCall::all(line, index, samples);
                let pairs = calls.iter().zip(&earlier);
                pairs.filter(|(a, b)| a.contradicts(**b)).count()
            })
            .sum();
        let count = u64::try_from(count).unwrap_or(u64::MAX);
        notes.conflicting_calls.fetch_add(count, Ordering::Relaxed);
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
