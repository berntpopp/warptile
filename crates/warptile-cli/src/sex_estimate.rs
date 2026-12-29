//! Estimates the sex and the number of sex chromosomes from genotypes and depth.

use warptile_analytics::SexGenotypes;

use crate::chromosome_depth::{CalledDepth, ChromosomeDepth};

/// Below the first inbreeding coefficient of chrX there are two copies, above the second one, as in
/// `plink --check-sex`.
const X_INBREEDING: [f64; 2] = [0.2, 0.8];
/// The same for heterozygous per homozygous carrier, for cohorts too small for frequencies.
const X_HET_RATIO: [f64; 2] = [0.1, 0.4];
/// Subjects from which on the frequencies are good enough.
const COHORT: usize = 20;
/// Genotypes needed for a statement.
const FEW_GENOTYPES: u32 = 100;
/// Parts of chrX of 5 Mb over which they must spread to show a single copy, see
/// [`SexGenotypes::x_parts`]. In one region, both copies of a woman are often the same: of the 1,604 women
/// of the 1000 Genomes Project, 11 % look like men by 250 kb, and 0.6 % by 6 Mb.
const FEW_X_PARTS: f64 = 3.0;
const FEW_Y_SITES: u32 = 20;
/// Depth of chrX per depth of the autosomes, up to and from which there are so many copies.
const X_DEPTH: [(f64, f64, u8); 3] = [(0.35, 0.58, 1), (0.8, 1.2, 2), (1.35, 1.7, 3)];
/// Reads of chrY per read of chrX, if chrX had the depth of the autosomes. Without chrY about 0.005,
/// from similar sequences, and with one 0.06.
const Y_READS: [f64; 2] = [0.012, 0.025];
/// Depth of chrY per depth of the autosomes, below which not every cell has one, and from which on
/// there are two.
const Y_DEPTH: [f64; 2] = [0.3, 0.7];
/// Part of the positions of chrY with a genotype in somebody without and with one.
///
/// Callers find genotypes in the similar sequences too, at up to half of the positions.
const Y_CALLED: [f64; 2] = [0.2, 0.75];
/// Somebody must have at most this part of the genotypes that somebody else has.
const Y_LOWEST: f64 = 0.6;
/// Bases that make up most of chrX, so that chrY would have been sequenced too.
const WHOLE_X: u64 = 50_000_000;
/// Fewest bases of a depth from blocks or a coverage file, and fewest calls.
const FEW_BASES: u64 = 10_000;
const FEW_CALLS: u64 = 100;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Sex {
    Male,
    Female,
    Unclear,
}

impl Sex {
    pub const fn label(self) -> &'static str {
        match self {
            Self::Male => "male",
            Self::Female => "female",
            Self::Unclear => "unclear",
        }
    }
}

/// Depths relative to that of the autosomes.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RelativeDepth {
    /// `coverage`, `gvcf` or `variants`.
    pub source: &'static str,
    /// Unknown if only classes of depths are known.
    pub x: Option<f64>,
    /// Of the bases with reads or of the variants, which exist without chrY too.
    pub y: Option<f64>,
    /// In the unit of [`Y_READS`].
    pub y_reads: Option<f64>,
    whole_x: bool,
}

impl RelativeDepth {
    fn of_coverage(depth: &ChromosomeDepth) -> Option<Self> {
        let enough = depth.autosomes.bases >= FEW_BASES && depth.x.bases >= FEW_BASES;
        let autosomes = depth.autosomes.mean().filter(|_| enough)?;
        let exact = !depth.limits;
        let x = depth.x.mean()? / autosomes;
        Some(Self {
            source: "coverage",
            x: exact.then_some(x),
            y: exact.then(|| depth.y.mean().unwrap_or(0.0) / autosomes),
            // Without exact depths, as for one copy of chrX.
            y_reads: Some(depth.y.depths / depth.x.depths * if exact { x } else { 0.5 }),
            whole_x: exact && depth.x.bases >= WHOLE_X,
        })
    }

    /// The calls of variants have an exact depth, but those on chrY of somebody without one are
    /// errors. The blocks of a gVCF cover chrY, but have only their lowest depth, which is too low
    /// by an amount that depends on their length.
    fn of_genotypes(called: &CalledDepth) -> Option<Self> {
        let blocks = &called.blocks;
        let [autosomes, x] = &called.variants;
        let autosomes = autosomes.median(FEW_CALLS).filter(|d| *d > 0.0)?;
        let x = x.median(FEW_CALLS)? / autosomes;
        let y = called.y_median(FEW_CALLS).map(|y| y / autosomes);
        let has_blocks = blocks.x.bases >= FEW_BASES;
        Some(Self {
            source: if has_blocks { "gvcf" } else { "variants" },
            x: Some(x),
            y: y.filter(|_| has_blocks),
            y_reads: has_blocks.then(|| blocks.y.depths / blocks.x.depths * x),
            whole_x: blocks.x.bases >= WHOLE_X,
        })
    }

    /// From a coverage file, or else from the genotypes.
    pub fn best(coverage: Option<&ChromosomeDepth>, called: Option<&CalledDepth>) -> Option<Self> {
        coverage
            .and_then(Self::of_coverage)
            .or_else(|| Self::of_genotypes(called?))
    }

    fn x_copies(&self) -> Option<u8> {
        let x = self.x?;
        let found = X_DEPTH
            .iter()
            .find(|(low, high, _)| (*low..=*high).contains(&x));
        found.map(|f| f.2)
    }

    /// Copies of chrY, of which the second shows in the depth alone.
    fn y_copies(&self) -> Option<u8> {
        if !beyond(self.y_reads?, Y_READS)? {
            return Some(0);
        }
        match self.y {
            // A part of the cells lost it.
            Some(y) if y < Y_DEPTH[0] => None,
            Some(y) if y >= Y_DEPTH[1] => Some(2),
            _ => Some(1),
        }
    }
}

/// `Some(true)` above both limits, `Some(false)` below both.
fn beyond(value: f64, [low, high]: [f64; 2]) -> Option<bool> {
    if value >= high {
        Some(true)
    } else {
        (value <= low).then_some(false)
    }
}

/// What is known about the cohort.
#[derive(Debug, Clone, Copy)]
pub struct Cohort {
    pub samples: usize,
    pub y_sites: u32,
    /// Outlier-resistant lower and upper tail chrY call rates across the cohort (2nd lowest/highest
    /// when `samples >= 40`, min/max otherwise, `#72.3` M3).
    pub y_called: (f64, f64),
    /// Outlier-resistant lower and upper tail chrY non-ref alt-carrying site counts (`#72.3`).
    pub y_alt: (u32, u32),
    /// Whether chrX genotypes independently show at least one diploid female sample (`#72.3` M3).
    pub has_x_female: bool,
    /// Whether chrX genotypes independently show both haploid-X and diploid-X clusters (`#72.3` H4).
    pub has_two_x_clusters: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Estimate {
    pub sex: Sex,
    /// `None` if the evidence does not decide it.
    pub karyotype: Option<&'static str>,
}

impl Cohort {
    /// Whether the genotypes on chrX show a single copy.
    fn one_x(&self, genotypes: &SexGenotypes) -> Option<bool> {
        let one = self.looks_like_one_x(genotypes)?;
        (!one || genotypes.x_parts >= FEW_X_PARTS).then_some(one)
    }

    /// Whether the genotypes on chrX look like one copy (before the multi-region check).
    pub fn looks_like_one_x(&self, genotypes: &SexGenotypes) -> Option<bool> {
        if genotypes.x_called < FEW_GENOTYPES {
            return None;
        }
        if self.samples >= COHORT {
            let f = genotypes.x_inbreeding()?;
            if let Some(one) = beyond(f, X_INBREEDING) {
                return Some(one);
            }
            // On `bcftools merge -0` / sex-imbalanced WES cohorts, female `X_F` can be moderately
            // inflated (`0.20..0.50`) despite unambiguous diploid heterozygosity (`X_HET_PER_HOMALT
            // >= 0.50`, ~16x higher than males, `#72.3`). Keep higher-F or low-het ambiguous cases
            // as `None` so mosaic/contaminated samples remain unclear.
            if f < 0.5 && het_ratio(genotypes).is_some_and(|r| r >= 0.5) {
                return Some(false);
            }
            return None;
        }
        let ratio = het_ratio(genotypes)?;
        beyond(ratio, X_HET_RATIO).map(|two| !two)
    }

    /// Whether the genotypes on chrX would show a single copy if they were not all in one region.
    pub fn is_one_region_of_x(&self, genotypes: &SexGenotypes) -> bool {
        self.looks_like_one_x(genotypes) == Some(true) && genotypes.x_parts < FEW_X_PARTS
    }

    /// Returns `true` when chrY call rate is uniformly high across a cohort that includes diploid
    /// chrX females (e.g. `0/0`-padded females from `bcftools merge -0` or `--assume-hom-ref`,
    /// `#72.3` M3). An all-male cohort has `has_x_female == false` and is NOT flagged as padded.
    pub fn y_called_is_uniformly_high(&self) -> bool {
        let [_, most] = Y_CALLED;
        let (lowest, highest) = self.y_called;
        self.samples >= COHORT
            && self.y_sites >= FEW_Y_SITES
            && self.has_x_female
            && highest >= most
            && lowest > Y_LOWEST * highest
    }

    /// Whether the genotypes on chrY show a copy. Uses chrY call rate when bimodal, or uses high
    /// `y_alt` as positive Y-presence evidence ONLY when `y_called` is uniformly `0/0`-padded and
    /// chrX confirms two sex clusters (`#72.3` H4). Low `y_alt` never asserts absence of chrY
    /// (protecting reference-close male Y haplogroups).
    fn has_y(&self, genotypes: &SexGenotypes) -> Option<bool> {
        let [_, most] = Y_CALLED;
        let (lowest, highest) = self.y_called;
        if self.samples < COHORT || self.y_sites < FEW_Y_SITES {
            return None;
        }
        if highest >= most && lowest <= Y_LOWEST * highest {
            return beyond(part(genotypes.y_called, self.y_sites)?, Y_CALLED);
        }
        if self.y_called_is_uniformly_high() && self.has_two_x_clusters {
            let (low_alt, high_alt) = self.y_alt;
            if high_alt >= 10 && f64::from(low_alt) <= 0.25 * f64::from(high_alt) {
                let frac = f64::from(genotypes.y_alt) / f64::from(high_alt);
                if frac >= 0.50 {
                    return Some(true);
                }
            }
        }
        None
    }

    pub fn estimate(&self, genotypes: &SexGenotypes, depth: Option<&RelativeDepth>) -> Estimate {
        let unclear = |sex| Estimate {
            sex,
            karyotype: None,
        };
        let one_x = self.one_x(genotypes);
        let x_by_depth = depth.and_then(RelativeDepth::x_copies);
        let y_by_depth = depth.and_then(RelativeDepth::y_copies);
        // Many heterozygous genotypes on a single chrX come from another person's DNA, or, in a
        // woman, from cells that still have the second one.
        if x_by_depth == Some(1) && one_x == Some(false) {
            return unclear(if y_by_depth == Some(0) {
                Sex::Female
            } else {
                Sex::Unclear
            });
        }
        let has_y = match (y_by_depth.map(|n| n > 0), self.has_y(genotypes)) {
            (Some(a), Some(b)) if a != b => return unclear(Sex::Unclear),
            (a, b) => a.or(b),
        };
        // Genotypes with one copy tell only what the caller of the variants assumed.
        let assumed = genotypes.x_haploid >= genotypes.x_called.div_ceil(2);
        // Without data of chrY, a woman who lost one chrX in many cells, as in cell lines, and a man with
        // two (XXY) show in genotypes that do not fit the depth.
        let is_mixed = genotypes.x_called >= FEW_GENOTYPES
            && match x_by_depth {
                Some(1) => self.looks_like_one_x(genotypes).is_none(),
                Some(_) => one_x == Some(true) || assumed,
                None => false,
            };
        if has_y.is_none() && is_mixed {
            return unclear(Sex::Unclear);
        }
        // Haploid non-PAR chrX genotypes (`0`/`1`) without depth or chrY still provide strong male
        // evidence on WES kits lacking chrY targets when `one_x == Some(true)` across >= 3 5-Mb
        // regions (`#67.2`); only inconclusive/weak haploid calls remain unclear.
        if assumed && one_x != Some(true) && has_y.is_none() && x_by_depth.is_none() {
            return unclear(Sex::Unclear);
        }
        let x = x_by_depth.or_else(|| {
            // A depth between those of one and two copies: a part of the cells lost one.
            let by_genotypes = one_x.map(|one| if one { 1 } else { 2 });
            by_genotypes.filter(|_| depth.is_none_or(|d| d.x.is_none()))
        });
        let whole = depth.is_some_and(|d| d.whole_x);
        // One chrX and no chrY: X0, or a target region or genotyping array without chrY.
        let x_alone = has_y == Some(false) && x.map_or(one_x == Some(true), |n| n == 1);
        let sex = match (has_y, x, one_x) {
            _ if x_alone && !whole => Sex::Unclear,
            (Some(true), _, _) | (None, Some(1), _) | (None, None, Some(true)) => Sex::Male,
            (Some(false), _, _) | (None, Some(_), _) | (None, None, Some(false)) => Sex::Female,
            (None, None, None) => Sex::Unclear,
        };
        // An amount of chrY between none and one says that a part of the cells lost it.
        let y_unclear = depth.is_some_and(|d| d.y_reads.is_some()) && y_by_depth.is_none();
        let y = y_by_depth.unwrap_or_else(|| u8::from(sex == Sex::Male));
        let karyotype = match (x, y) {
            _ if y_unclear || sex == Sex::Unclear => None,
            (Some(1), 0) => Some("X0"),
            (Some(1), 1) => Some("XY"),
            (Some(1), 2) => Some("XYY"),
            (Some(2), 0) => Some("XX"),
            (Some(2), 1) => Some("XXY"),
            (Some(3), 0) => Some("XXX"),
            _ => None,
        };
        Estimate { sex, karyotype }
    }
}

/// Heterozygous per homozygous carrier on chrX.
pub fn het_ratio(genotypes: &SexGenotypes) -> Option<f64> {
    let carried = genotypes.x_het.saturating_add(genotypes.x_hom_alt);
    (carried >= FEW_GENOTYPES)
        .then(|| f64::from(genotypes.x_het) / f64::from(genotypes.x_hom_alt.max(1)))
}

pub fn part(count: u32, of: u32) -> Option<f64> {
    (of > 0).then(|| f64::from(count) / f64::from(of))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 1,000 positions of chrX and 100 of chrY.
    fn genotypes(x_het: u32, x_expected_hom: f64, y_called: u32) -> SexGenotypes {
        SexGenotypes {
            x_called: 1_000,
            x_het,
            x_hom_alt: 200,
            x_haploid: 0,
            x_expected_hom,
            x_parts: 30.0,
            y_called,
            y_alt: 0,
        }
    }

    fn cohort(samples: usize, y_called: (f64, f64)) -> Cohort {
        Cohort {
            samples,
            y_sites: 100,
            y_called,
            y_alt: (0, 0),
            has_x_female: true,
            has_two_x_clusters: true,
        }
    }

    #[test]
    fn errors_on_y_do_not_make_women_men() {
        let woman = genotypes(300, 700.0, 95);
        // All have as many genotypes on chrY, or there are too few to compare with.
        for cohort in [cohort(50, (0.9, 1.0)), cohort(5, (0.0, 1.0))] {
            let found = cohort.estimate(&woman, None);
            assert_eq!((found.sex, found.karyotype), (Sex::Female, Some("XX")));
        }
        let found = cohort(50, (0.4, 1.0)).estimate(&woman, None);
        assert_eq!((found.sex, found.karyotype), (Sex::Male, Some("XXY")));
    }

    #[test]
    fn one_x_without_y_needs_depth() {
        let found = cohort(50, (0.0, 1.0)).estimate(&genotypes(0, 700.0, 0), None);
        assert_eq!((found.sex, found.karyotype), (Sex::Unclear, None));
    }

    #[test]
    fn a_single_region_of_x_does_not_make_women_men() {
        let cohort = cohort(50, (0.0, 0.0));
        let mut same = genotypes(0, 700.0, 0);
        assert_eq!(cohort.estimate(&same, None).sex, Sex::Male);
        same.x_parts = 1.4;
        assert_eq!(cohort.estimate(&same, None).sex, Sex::Unclear);
        assert!(cohort.is_one_region_of_x(&same));
        // Two different copies are two wherever they are.
        let mut differ = genotypes(300, 700.0, 0);
        differ.x_parts = 1.0;
        assert_eq!(cohort.estimate(&differ, None).sex, Sex::Female);
        assert!(!cohort.is_one_region_of_x(&differ));
    }

    #[test]
    fn genotypes_that_do_not_fit_the_depth_need_chr_y() {
        // As in the calls of the 1000 Genomes Project: HG00361, a woman whose cells lost one chrX (F 0.5 and
        // half of the depth), and HG01683, a man with two (F 1 and the depth of two).
        let cohort = cohort(50, (0.0, 0.0));
        let depth = |x, y_reads| RelativeDepth {
            source: "variants",
            x: Some(x),
            y: None,
            y_reads,
            whole_x: false,
        };
        let (lost, two) = (genotypes(150, 700.0, 0), genotypes(0, 700.0, 0));
        let sex = |of, depth| cohort.estimate(of, Some(&depth)).sex;
        assert_eq!(sex(&lost, depth(0.55, None)), Sex::Unclear);
        assert_eq!(sex(&two, depth(1.0, None)), Sex::Unclear);
        let found = cohort.estimate(&two, Some(&depth(1.0, Some(0.06))));
        assert_eq!((found.sex, found.karyotype), (Sex::Male, Some("XXY")));
        assert_eq!(sex(&two, depth(0.5, None)), Sex::Male);
        assert_eq!(
            sex(&genotypes(300, 700.0, 0), depth(1.0, None)),
            Sex::Female
        );
    }

    #[test]
    fn haploid_x_calls_classify_males_without_y_or_depth_when_evidence_is_strong() {
        // WES kits without chrY targets or depth: strong haploid chrX evidence across >= 3 5-Mb
        // regions calls male (`#67.2`), whereas weak/single-region haploid evidence stays unclear.
        let mut strong = genotypes(0, 700.0, 50);
        strong.x_haploid = 900;
        let found = cohort(50, (0.4, 0.6)).estimate(&strong, None);
        assert_eq!((found.sex, found.karyotype), (Sex::Male, Some("XY")));

        let mut single_region = strong;
        single_region.x_parts = 1.5;
        assert_eq!(
            cohort(50, (0.4, 0.6)).estimate(&single_region, None).sex,
            Sex::Unclear
        );
    }

    #[test]
    fn merged_zero_padded_females_with_high_het_ratio_are_classified_female() {
        // Simulates `#72.3`: `bcftools merge -0` gives Y_CALLED=1.0 for both sexes, Y_ALT=0 for
        // females vs Y_ALT=40 for males, and females with a raised X_F and X_HET_PER_HOMALT.
        let mut c = cohort(100, (1.0, 1.0));
        c.y_alt = (0, 40);
        assert!(c.y_called_is_uniformly_high());
        let female = SexGenotypes {
            x_called: 1_000,
            x_het: 192,
            x_hom_alt: 200,
            x_haploid: 0,
            x_expected_hom: 700.0, // F = (808 - 700) / 300 = 0.36
            x_parts: 30.0,
            y_called: 100,
            y_alt: 1,
        };
        let found = c.estimate(&female, None);
        assert_eq!((found.sex, found.karyotype), (Sex::Female, Some("XX")));

        let male = SexGenotypes {
            x_called: 1_000,
            x_het: 10,
            x_hom_alt: 200,
            x_haploid: 0,
            x_expected_hom: 700.0,
            x_parts: 30.0,
            y_called: 100,
            y_alt: 38,
        };
        let found_m = c.estimate(&male, None);
        assert_eq!((found_m.sex, found_m.karyotype), (Sex::Male, Some("XY")));

        // H4a: Reference-close male (`y_alt = 2`, < 20% of high_alt=40) must NOT be asserted
        // `has_y = Some(false)` — remains Male/XY from haploid chrX!
        let ref_close_male = SexGenotypes { y_alt: 2, ..male };
        let ref_close_est = c.estimate(&ref_close_male, None);
        assert_eq!(
            (ref_close_est.sex, ref_close_est.karyotype),
            (Sex::Male, Some("XY"))
        );

        // H4b: All-female padded cohort with noisy chrY alt calls (`has_two_x_clusters == false`)
        // must NOT assert `has_y = Some(true)`!
        let all_female = Cohort {
            has_x_female: true,
            has_two_x_clusters: false,
            ..c
        };
        let noisy_female = SexGenotypes {
            y_alt: 35,
            ..female
        };
        let noisy_est = all_female.estimate(&noisy_female, None);
        assert_eq!(
            (noisy_est.sex, noisy_est.karyotype),
            (Sex::Female, Some("XX"))
        );

        // M3: All-male cohort (`has_x_female == false`) must NOT be flagged as 0/0-padded.
        let all_male = Cohort {
            has_x_female: false,
            has_two_x_clusters: false,
            ..c
        };
        assert!(!all_male.y_called_is_uniformly_high());
    }
}
