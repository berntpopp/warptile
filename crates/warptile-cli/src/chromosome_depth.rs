//! Mean depth of sequencing of the autosomes, chrX and chrY.

use std::collections::BTreeMap;

use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use warptile_capsule::{CapsuleContigData, WarpCapsuleReader};
use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{
    CallsetId, ContigId, ContigPloidyKind, CoreError, EnvelopeCryptor, GlobalSubjectId,
    LocusAnchor, ModalitySlot, ParIntervals, PartitionKind,
};
use warptile_io::ContigRegistry;

/// Bases with at least one read.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct Covered {
    pub bases: u64,
    /// Sum of the depths of these bases.
    pub depths: f64,
}

/// Covered bases outside the pseudoautosomal regions.
#[derive(Debug, Clone, Copy, Default, PartialEq, Serialize, Deserialize)]
pub struct ChromosomeDepth {
    pub autosomes: Covered,
    pub x: Covered,
    pub y: Covered,
    /// Whether the depths are only the lower limits of classes.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub limits: bool,
}

/// What the contigs are.
#[derive(Debug, Default)]
pub struct Chromosomes {
    kinds: BTreeMap<ContigId, ContigPloidyKind>,
    par: ParIntervals,
}

/// Number of calls by depth.
#[derive(Debug, Clone, Default)]
pub struct Calls(BTreeMap<u32, u64>);

/// Depths of the genotypes of a subject outside the pseudoautosomal regions.
#[derive(Debug, Clone, Default)]
pub struct CalledDepth {
    /// From the reference blocks of a gVCF. Each counts with its lowest depth.
    pub blocks: ChromosomeDepth,
    /// Alternative alleles on the autosomes and chrX.
    pub variants: [Calls; 2],
    /// Those on chrY by [`Y_PIECE`].
    pub y_variants: BTreeMap<u32, Calls>,
}

/// Autosomes whose genotypes are read for their depth: 8, 9 and 10, of which nobody has a third
/// copy in all cells. Three are enough for a mean.
const SKIPPED_AUTOSOMES: usize = 7;
const READ_AUTOSOMES: usize = 3;
/// Bases of a piece of chrY. In men of the 1000 Genomes Project, more than half of the variants of chrY are
/// in two repeats, the centromere and Yq12, with up to four times the depth of an autosome.
const Y_PIECE: u32 = 1_000_000;

impl Covered {
    fn add(&mut self, bases: u32, depth: f64) {
        if depth > 0.0 {
            self.bases = self.bases.saturating_add(bases.into());
            self.depths += f64::from(bases) * depth;
        }
    }

    fn merge(&mut self, other: Self) {
        self.bases = self.bases.saturating_add(other.bases);
        self.depths += other.depths;
    }

    pub fn mean(&self) -> Option<f64> {
        let bases = u32::try_from(self.bases / 16).ok()?;
        let few = u32::try_from(self.bases % 16).unwrap_or(0);
        (self.bases > 0).then(|| self.depths / (f64::from(bases) * 16.0 + f64::from(few)))
    }
}

impl ChromosomeDepth {
    fn merge(&mut self, other: &Self) {
        self.autosomes.merge(other.autosomes);
        self.x.merge(other.x);
        self.y.merge(other.y);
    }
}

impl Calls {
    fn merge(&mut self, other: Self) {
        for (depth, more) in other.0 {
            let count = self.0.entry(depth).or_default();
            *count = count.saturating_add(more);
        }
    }

    /// Median depth of at least `fewest` calls. Errors in repeats have so many reads that they
    /// would dominate a mean.
    pub fn median(&self, fewest: u64) -> Option<f64> {
        let calls: u64 = self.0.values().sum();
        let mut seen = 0_u64;
        let mut depths = self.0.iter().filter(|_| calls >= fewest.max(1));
        let middle = depths.find(|(_, count)| {
            seen = seen.saturating_add(**count);
            seen >= calls.div_ceil(2)
        });
        middle.map(|(depth, _)| f64::from(*depth))
    }
}

/// Bases of `start..end` outside the ascending `regions`.
fn outside(start: u32, end: u32, regions: &[(u32, u32)]) -> u32 {
    let shared = regions.iter().map(|&(from, to)| {
        let (from, to) = (from.max(start), to.min(end));
        to.saturating_sub(from)
    });
    end.saturating_sub(start).saturating_sub(shared.sum())
}

impl CalledDepth {
    /// The median of the medians of the pieces of chrY, if it has at least `fewest` calls.
    pub fn y_median(&self, fewest: u64) -> Option<f64> {
        let pieces = self.y_variants.values();
        let calls: u64 = pieces.clone().flat_map(|calls| calls.0.values()).sum();
        let mut medians: Vec<f64> = pieces.filter_map(|calls| calls.median(1)).collect();
        medians.sort_by(f64::total_cmp);
        let middle = medians.get(medians.len().saturating_sub(1) / 2).copied();
        middle.filter(|_| calls >= fewest)
    }
}

impl Chromosomes {
    /// The numbered contigs count as autosomes, or all without a sex if none has a number. Decoys
    /// and unplaced sequences can have any depth.
    pub fn new(engine: &WarptileEngine, contigs: &ContigRegistry) -> Self {
        let manifest = engine.staged_snapshot();
        let numbered = |name: &str| {
            let name = name.strip_prefix("chr").unwrap_or(name);
            name.parse::<u16>().is_ok()
        };
        let any = contigs.iter().any(|(_, name)| numbered(name));
        let known = contigs.iter().filter_map(|(id, name)| {
            let kind = manifest.contig_kind(id);
            let kept = match kind {
                ContigPloidyKind::Autosome => numbered(name) || !any,
                ContigPloidyKind::ChrX | ContigPloidyKind::ChrY => true,
                ContigPloidyKind::Mitochondrial => false,
            };
            kept.then_some((id, kind))
        });
        Self {
            kinds: known.collect(),
            par: manifest.par.clone(),
        }
    }

    pub fn add(
        &self,
        out: &mut ChromosomeDepth,
        contig: ContigId,
        (start, end): (u32, u32),
        depth: f64,
    ) {
        match self.kinds.get(&contig) {
            Some(ContigPloidyKind::Autosome) => {
                out.autosomes.add(end.saturating_sub(start), depth);
            }
            Some(ContigPloidyKind::ChrX) => {
                out.x.add(outside(start, end, &self.par.x_par), depth);
            }
            Some(ContigPloidyKind::ChrY) => {
                out.y.add(outside(start, end, &self.par.y_par), depth);
            }
            _ => {}
        }
    }

    fn add_calls(&self, out: &mut CalledDepth, data: &CapsuleContigData) {
        for block in &data.ref_blocks {
            // Other blocks say nothing about the bases between the lines of the source.
            if !block.attrs.sites_only
                && let Some(depth) = block.min_dp_opt()
            {
                let range = (block.start_0based, block.end_0based_excl);
                self.add(&mut out.blocks, data.contig, range, depth.into());
            }
        }
        let CalledDepth {
            variants: [autosomes, x],
            y_variants,
            ..
        } = out;
        let shared: &[(u32, u32)] = match self.kinds.get(&data.contig) {
            Some(ContigPloidyKind::Autosome) => &[],
            Some(ContigPloidyKind::ChrX) => &self.par.x_par,
            Some(ContigPloidyKind::ChrY) => &self.par.y_par,
            _ => return,
        };
        for record in &data.records {
            if let LocusAnchor::Linear { pos_0based, .. } = &record.anchor
                && let Some(depth) = record.dp_opt()
                && !shared.iter().any(|(s, e)| (s..e).contains(&pos_0based))
            {
                let calls = match self.kinds.get(&data.contig) {
                    Some(ContigPloidyKind::ChrX) => &mut *x,
                    Some(ContigPloidyKind::ChrY) => {
                        y_variants.entry(pos_0based / Y_PIECE).or_default()
                    }
                    _ => &mut *autosomes,
                };
                let count = calls.0.entry(depth).or_default();
                *count = count.saturating_add(1);
            }
        }
    }

    /// Contigs of a capsule to read.
    fn chosen(&self, present: &[ContigId]) -> Vec<ContigId> {
        let of = |wanted: fn(ContigPloidyKind) -> bool| {
            let found = present.iter().copied();
            found.filter(move |c| self.kinds.get(c).copied().is_some_and(wanted))
        };
        let autosomes = of(|k| k == ContigPloidyKind::Autosome);
        let mut autosomes: Vec<ContigId> = autosomes.collect();
        if autosomes.len() >= SKIPPED_AUTOSOMES.saturating_add(READ_AUTOSOMES) {
            autosomes.drain(..SKIPPED_AUTOSOMES);
            autosomes.truncate(READ_AUTOSOMES);
        }
        autosomes.extend(of(|k| k != ContigPloidyKind::Autosome));
        autosomes
    }

    fn read_capsule(
        &self,
        bytes: &[u8],
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<CalledDepth, CoreError> {
        let reader = WarpCapsuleReader::open(bytes, cryptor)?;
        let mut out = CalledDepth::default();
        for contig in self.chosen(&reader.list_contigs()) {
            self.add_calls(&mut out, &reader.read_contig(contig)?);
        }
        Ok(out)
    }

    /// Depths of the stored germline genotypes, by subject. Empty for stores without capsules.
    ///
    /// # Errors
    /// Returns read, decryption and decoding errors.
    pub async fn of_genotypes(
        &self,
        engine: &WarptileEngine,
        cryptor: Option<&dyn EnvelopeCryptor>,
        modality: Option<ModalitySlot>,
    ) -> Result<BTreeMap<GlobalSubjectId, CalledDepth>, CoreError> {
        let shredded = &engine.staged_snapshot().shredded_subjects;
        // Without `.warp` capsules no depth is stored, whether a callset has another capsule or not.
        let has_depth = !engine.storage_profile().is_locus_only();
        let callsets = engine.callsets().filter(|(_, c)| {
            has_depth
                && c.status == CallsetStatus::Active
                && c.location.is_some()
                && c.partition == PartitionKind::GermlineDiploid
                && modality.is_none_or(|m| m == c.modality)
                && !shredded.contains(&c.subject)
        });
        let callsets: Vec<(CallsetId, GlobalSubjectId)> =
            callsets.map(|(id, c)| (id, c.subject)).collect();
        let mut out: BTreeMap<GlobalSubjectId, CalledDepth> = BTreeMap::new();
        for batch in callsets.chunks(rayon::current_num_threads().max(1)) {
            let mut capsules = Vec::with_capacity(batch.len());
            for (callset, _) in batch {
                capsules.push(engine.read_callset_capsule(*callset).await?);
            }
            let depths = capsules.par_iter().map(|c| self.read_capsule(c, cryptor));
            let depths: Vec<CalledDepth> = depths.collect::<Result<_, _>>()?;
            for ((_, subject), depth) in batch.iter().zip(depths) {
                let sum = out.entry(*subject).or_default();
                sum.blocks.merge(&depth.blocks);
                for (sum, more) in sum.variants.iter_mut().zip(depth.variants) {
                    sum.merge(more);
                }
                for (piece, more) in depth.y_variants {
                    sum.y_variants.entry(piece).or_default().merge(more);
                }
            }
        }
        Ok(out)
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn shared_regions_do_not_count() {
        assert_eq!(outside(5, 20, &[(0, 10), (15, 30)]), 5);
        assert_eq!(outside(5, 8, &[(0, 10)]), 0);
        assert_eq!(outside(5, 8, &[]), 3);
    }

    #[test]
    fn a_few_calls_with_many_reads_do_not_change_the_median() {
        let calls = Calls(BTreeMap::from([(14, 3), (16, 4), (900, 3)]));
        assert_eq!(calls.median(10), Some(16.0));
        assert_eq!(calls.median(11), None);
        assert_eq!(Calls::default().median(0), None);
    }

    #[test]
    fn repeats_of_chr_y_do_not_look_like_a_second_one() {
        // Calls and their median depth in pieces of chrY of NA19661, whose autosomes have 32.
        let pieces = [
            (3, 38, 14),
            (4, 26, 10),
            (7, 28, 10),
            (10, 302, 25),
            (11, 1248, 44),
            (14, 26, 11),
            (18, 9, 4),
            (26, 277, 46),
            (56, 955, 117),
        ];
        let y_variants = pieces.map(|(at, calls, depth)| (at, Calls([(depth, calls)].into())));
        let called = CalledDepth {
            y_variants: y_variants.into(),
            ..CalledDepth::default()
        };
        assert_eq!(called.y_median(100), Some(14.0));
        assert_eq!(called.y_median(10_000), None);
        assert_eq!(CalledDepth::default().y_median(0), None);
    }

    #[test]
    fn bases_without_reads_do_not_count() {
        let mut covered = Covered::default();
        assert_eq!(covered.mean(), None);
        covered.add(100, 0.0);
        covered.add(30, 10.0);
        covered.add(10, 30.0);
        assert_eq!(covered.mean(), Some(15.0));
    }
}
