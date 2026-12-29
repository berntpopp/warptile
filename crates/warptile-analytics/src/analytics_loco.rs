//! Prediction of traits from the alleles of all chromosomes but one (LOCO).
//!
//! Many small effects, ancestry and distant relatives make people alike in a trait, which a test of
//! one allele takes for an effect of that allele. As in REGENIE (Mbatchou et al. 2021), a ridge
//! regression in two steps predicts the trait from common alleles, and the test accounts for the
//! prediction without the chromosome of the allele. [`crate::analytics_ridge`] has the regressions.
//! They read genotypes as bit planes, so that nothing has to be converted or written.

use std::fs;
use std::path::Path;

use serde::{Deserialize, Serialize};
use warptile_catalog::engine::WarptileEngine;
use warptile_core::{ContigId, CoreError, GlobalSubjectId, ModalitySlot};

use crate::analytics_covariates::GwasCovariates;
use crate::analytics_depth::DepthFilter;
use crate::analytics_folds::{Cohort, Folds};
use crate::analytics_loco_memory::{
    Size, as_u64, estimate_relatives_memory_bytes, half_of_free_memory, relatives_budget_for,
};
use crate::analytics_loco_sites::Sites;
use crate::analytics_ridge::predict;
use crate::analytics_sites::SubjectIndex;

/// Binary wire magic for persisted Step-1 LOCO prediction files (`--save-loco` / `--load-loco`).
const MAGIC_LOCO_V1: [u8; 8] = *b"WLOC\x01\x00\x00\x00";

/// Which sites predict.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LocoOptions {
    /// Smallest frequency of the rarer allele.
    pub min_maf: f64,
    /// Smallest part of the subjects with a genotype.
    pub min_call_rate: f64,
    /// Target maximum number of usable common autosome sites (`0` means all usable sites).
    /// Selected via proportional usable-site thinning across autosomes (`#67.1`).
    pub max_sites: usize,
    /// Most bytes of memory; `None` for half of what is free. The result does not depend on it: what
    /// does not fit is read twice, or written to the directory for temporary files.
    pub memory: Option<u64>,
}

impl Default for LocoOptions {
    fn default() -> Self {
        Self {
            min_maf: 0.05,
            min_call_rate: 0.95,
            max_sites: 100_000,
            memory: None,
        }
    }
}

impl LocoOptions {
    /// Estimates peak memory for `--related` mixed-model kinship clan factors, accounting for
    /// per-thread males-only subset refits on `chrY` (`#41`).
    #[must_use]
    pub fn relatives_memory_estimate(
        base_factor_bytes: u64,
        traits: usize,
        threads: usize,
        has_chry: bool,
    ) -> u64 {
        estimate_relatives_memory_bytes(base_factor_bytes, traits, threads, has_chry)
    }

    /// Computes the effective per-clan memory budget when `chrY` is present in a `--related` scan
    /// so primary factors leave headroom for per-thread `chrY` subset refits (`#41`).
    #[must_use]
    pub fn relatives_budget(free_bytes: u64, threads: usize, has_chry: bool) -> u64 {
        relatives_budget_for(free_bytes, threads, has_chry)
    }
}

/// Persisted payload for `--save-loco` / `--load-loco` Step-1 reuse across `gwas` & `gene-test`.
#[derive(Serialize, Deserialize)]
struct PersistedLoco {
    trait_names: Vec<String>,
    subject_ids: Vec<u64>,
    sites: usize,
    usable_sites: Option<usize>,
    explained: Vec<f64>,
    contigs: Vec<u16>,
    /// Per trait, per contig, per subject (`f32` bits to preserve `NaN` bit-identically in JSON).
    parts_bits: Vec<Vec<Vec<u32>>>,
}

/// Predictions of [`crate::AnalyticsEngine::loco_prediction`].
#[derive(Debug, Clone)]
pub struct LocoPrediction {
    /// Sites that predict.
    pub sites: usize,
    /// Sites within the limits on frequency and call rate; `None` if not all were looked at.
    pub usable_sites: Option<usize>,
    /// Per trait, the part of its variance (after covariates) that all chromosomes together predict.
    /// It is a little too high, because the second step of the fit to other people saw predictions
    /// that knew everybody: 0.02 for random traits of 4,000 people.
    pub explained: Vec<f64>,
    contigs: Vec<ContigId>,
    /// Per trait, contig and subject, the part of the prediction that comes from the contig; `NaN`
    /// for subjects who took no part.
    parts: Vec<Vec<Vec<f32>>>,
}

impl LocoPrediction {
    /// Autosomes whose sites predict.
    #[must_use]
    pub fn chromosomes(&self) -> usize {
        self.contigs.len()
    }

    /// Persists Step-1 LOCO predictions to `path` (`MAGIC_LOCO_V1` + CRC32 + Zstd) so subsequent
    /// `gwas` / `gene-test` runs can reuse them via `--load-loco` (`#25`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on write or encoding failure.
    pub fn save_to_path(
        &self,
        path: &Path,
        trait_names: &[String],
        subjects: &[GlobalSubjectId],
    ) -> Result<(), CoreError> {
        let payload = PersistedLoco {
            trait_names: trait_names.to_vec(),
            subject_ids: subjects.iter().map(|s| s.0).collect(),
            sites: self.sites,
            usable_sites: self.usable_sites,
            explained: self.explained.clone(),
            contigs: self.contigs.iter().map(|c| c.0).collect(),
            parts_bits: self
                .parts
                .iter()
                .map(|t| {
                    t.iter()
                        .map(|c| c.iter().map(|v| v.to_bits()).collect())
                        .collect()
                })
                .collect(),
        };
        let raw = serde_json::to_vec(&payload)
            .map_err(|e| CoreError::Codec(format!("encode LOCO payload: {e}")))?;
        let compressed = zstd::bulk::compress(&raw, 3)
            .map_err(|e| CoreError::Codec(format!("compress LOCO payload: {e}")))?;
        let crc = crc32fast::hash(&compressed);
        let raw_len = u64::try_from(raw.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "LOCO payload length",
        })?;
        let mut frame = Vec::with_capacity(8 + 8 + 4 + compressed.len());
        frame.extend_from_slice(&MAGIC_LOCO_V1);
        frame.extend_from_slice(&raw_len.to_le_bytes());
        frame.extend_from_slice(&crc.to_le_bytes());
        frame.extend_from_slice(&compressed);
        fs::write(path, &frame)
            .map_err(|e| CoreError::Storage(format!("write LOCO file {}: {e}", path.display())))
    }

    /// Loads previously saved Step-1 LOCO predictions from `path`, validating CRC32 integrity,
    /// trait names, and live subject ordering (`#25`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on I/O, corruption, or cohort/trait
    /// mismatch.
    pub fn load_from_path(
        path: &Path,
        expected_traits: &[String],
        expected_subjects: &[GlobalSubjectId],
    ) -> Result<Self, CoreError> {
        let frame = fs::read(path)
            .map_err(|e| CoreError::Storage(format!("read LOCO file {}: {e}", path.display())))?;
        let header_len = 8 + 8 + 4;
        if frame.len() < header_len || frame.get(..8) != Some(MAGIC_LOCO_V1.as_slice()) {
            return Err(CoreError::Codec(format!(
                "{}: invalid LOCO file magic or truncated header",
                path.display()
            )));
        }
        let raw_len_bytes: [u8; 8] = frame
            .get(8..16)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| CoreError::Codec("truncated LOCO length".to_owned()))?;
        let crc_bytes: [u8; 4] = frame
            .get(16..20)
            .and_then(|s| s.try_into().ok())
            .ok_or_else(|| CoreError::Codec("truncated LOCO CRC32".to_owned()))?;
        let raw_len = usize::try_from(u64::from_le_bytes(raw_len_bytes))
            .map_err(|_| CoreError::Codec("LOCO payload exceeds addressable memory".to_owned()))?;
        let compressed = frame.get(header_len..).unwrap_or_default();
        if crc32fast::hash(compressed) != u32::from_le_bytes(crc_bytes) {
            return Err(CoreError::Codec(format!(
                "{}: LOCO file CRC32 checksum mismatch",
                path.display()
            )));
        }
        let raw = zstd::bulk::decompress(compressed, raw_len)
            .map_err(|e| CoreError::Codec(format!("decompress LOCO file: {e}")))?;
        let payload: PersistedLoco = serde_json::from_slice(&raw)
            .map_err(|e| CoreError::Codec(format!("decode LOCO payload: {e}")))?;
        if payload.trait_names != expected_traits {
            return Err(CoreError::Codec(format!(
                "LOCO file traits {:?} do not match requested traits {:?}",
                payload.trait_names, expected_traits
            )));
        }
        let expected_ids: Vec<u64> = expected_subjects.iter().map(|s| s.0).collect();
        if payload.subject_ids != expected_ids {
            return Err(CoreError::Codec(format!(
                "LOCO file subjects ({}) do not match current store live subjects ({})",
                payload.subject_ids.len(),
                expected_ids.len()
            )));
        }
        let parts = payload
            .parts_bits
            .into_iter()
            .map(|t| {
                t.into_iter()
                    .map(|c| c.into_iter().map(f32::from_bits).collect())
                    .collect()
            })
            .collect();
        Ok(Self {
            sites: payload.sites,
            usable_sites: payload.usable_sites,
            explained: payload.explained,
            contigs: payload.contigs.into_iter().map(ContigId).collect(),
            parts,
        })
    }

    /// Prediction of a trait by subject without the alleles of `contig`; `None` for subjects who took
    /// no part. Only differences between subjects matter.
    #[must_use]
    pub fn without(&self, contig: ContigId, nth: usize) -> Vec<Option<f64>> {
        let empty = Vec::new();
        let parts = self.parts.get(nth).unwrap_or(&empty);
        let mut out = vec![0.0; parts.first().map_or(0, Vec::len)];
        let others = self
            .contigs
            .iter()
            .zip(parts)
            .filter(|(c, _)| **c != contig);
        for (_, part) in others {
            for (sum, x) in out.iter_mut().zip(part) {
                *sum += f64::from(*x);
            }
        }
        out.into_iter()
            .map(|x| (!x.is_nan()).then_some(x))
            .collect()
    }

    /// The quantitative traits `columns` less what the other chromosomes than `contig` predict.
    #[must_use]
    pub fn remove_from(
        &self,
        columns: &[Vec<Option<f64>>],
        contig: ContigId,
    ) -> Vec<Vec<Option<f64>>> {
        let columns = columns.iter().enumerate();
        columns
            .map(|(nth, column)| {
                let values = column.iter().zip(self.without(contig, nth));
                values
                    .map(|(y, x)| Some((*y)? - x.unwrap_or(0.0)))
                    .collect()
            })
            .collect()
    }
}

/// Implementation of [`crate::AnalyticsEngine::loco_prediction`].
pub(crate) fn loco_prediction(
    engine: &WarptileEngine,
    phenotypes: &[Vec<Option<f64>>],
    covariates: Option<&GwasCovariates>,
    options: &LocoOptions,
    modality: Option<ModalitySlot>,
    depth: Option<DepthFilter>,
) -> Result<LocoPrediction, CoreError> {
    let live = SubjectIndex::live(engine, modality)?;
    let none = GwasCovariates::default();
    let covariates = &covariates.unwrap_or(&none).columns;
    let has = |c: &[Option<f64>], s: usize| matches!(c.get(s), Some(Some(_)));
    let taking_part: Vec<bool> = (0..live.subjects.len())
        .map(|s| covariates.iter().all(|c| has(c, s)) && phenotypes.iter().any(|y| has(y, s)))
        .collect();
    let folds = Folds::new(&taking_part).ok_or_else(|| {
        CoreError::Codec("a LOCO prediction needs more people with a trait".to_owned())
    })?;
    // Index only participating subjects and decode common alleles directly into bit planes.
    let active: Vec<_> = live
        .subjects
        .into_iter()
        .zip(&taking_part)
        .filter_map(|(subject, part)| part.then_some(subject))
        .collect();
    let mut index = SubjectIndex::new(active)?;
    index.accept_planes();
    if let Some(depth) = depth {
        index.require_depth(depth);
    }
    let cohort = Cohort::new(folds, phenotypes, covariates);
    let memory = options.memory.unwrap_or_else(half_of_free_memory);
    let mut size = Size {
        people: as_u64(cohort.folds.subjects()),
        slots: as_u64(cohort.folds.n_slots()),
        covariates: as_u64(cohort.covariates),
        traits: as_u64(phenotypes.len()),
        contigs: 22,
    };
    let for_genotypes = size.for_genotypes(memory);
    let folds = &cohort.folds;
    let mut sites = Sites::find(engine, &index, folds, options, modality, for_genotypes)?;
    let contigs = sites.contigs();
    if contigs.len() < 2 {
        return Err(CoreError::Codec(format!(
            "a LOCO prediction needs sites on at least two autosomes with a frequency of the \
             rarer allele of {} or more, a call rate of {} or more and one alternative allele",
            options.min_maf, options.min_call_rate
        )));
    }
    size.contigs = as_u64(contigs.len());
    let count = as_u64(sites.count());
    let plan = size.plan(count, sites.held(), memory).or_else(|| {
        sites.forget();
        size.plan(count, 0, memory)
    });
    let plan = plan.ok_or_else(|| size.too_little(count, memory))?;
    let read = |contig: usize, wanted: &_| sites.genotypes(folds, contig, wanted);
    let predicted = predict(&cohort, &sites.counts(), read, plan)?;
    Ok(LocoPrediction {
        sites: sites.count(),
        usable_sites: sites.usable,
        explained: predicted.iter().map(|p| p.explained).collect(),
        contigs,
        parts: predicted.into_iter().map(|p| p.parts).collect(),
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn a_contig_does_not_take_part_in_its_own_prediction() {
        let loco = LocoPrediction {
            sites: 3,
            usable_sites: Some(3),
            explained: vec![0.5],
            contigs: [1, 2, 5].map(ContigId).to_vec(),
            parts: vec![vec![
                vec![0.5, f32::NAN, 1.0],
                vec![0.25, f32::NAN, 2.0],
                vec![-2.0, f32::NAN, 4.0],
            ]],
        };
        let without = |contig| loco.without(ContigId(contig), 0);
        assert_eq!(without(1), [Some(-1.75), None, Some(6.0)]);
        assert_eq!(without(5), [Some(0.75), None, Some(3.0)]);
        // Such as the X chromosome.
        assert_eq!(without(23), [Some(-1.25), None, Some(7.0)]);
        let trait_values = [vec![Some(1.0), Some(2.0), None]];
        let left = loco.remove_from(&trait_values, ContigId(2));
        assert_eq!(left, [[Some(2.5), Some(2.0), None]]);
    }

    #[test]
    fn loco_prediction_persists_and_validates_roundtrip() {
        let loco = LocoPrediction {
            sites: 42,
            usable_sites: Some(100),
            explained: vec![0.35],
            contigs: vec![ContigId(1), ContigId(2)],
            parts: vec![vec![vec![0.1, f32::NAN, -0.25], vec![0.3, f32::NAN, 0.75]]],
        };
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("step1.wloc");
        let traits = vec!["bmi".to_owned()];
        let subjects = vec![GlobalSubjectId(1), GlobalSubjectId(2), GlobalSubjectId(3)];
        loco.save_to_path(&path, &traits, &subjects).unwrap();

        let loaded = LocoPrediction::load_from_path(&path, &traits, &subjects).unwrap();
        assert_eq!(loaded.sites, 42);
        assert_eq!(loaded.usable_sites, Some(100));
        assert_eq!(loaded.without(ContigId(1), 0), loco.without(ContigId(1), 0));
        assert_eq!(loaded.without(ContigId(2), 0), loco.without(ContigId(2), 0));

        // Mismatched trait or subject list must fail closed.
        assert!(LocoPrediction::load_from_path(&path, &["other".to_owned()], &subjects).is_err());
        let fewer = subjects.get(..2).unwrap_or_default();
        assert!(LocoPrediction::load_from_path(&path, &traits, fewer).is_err());
    }
}
