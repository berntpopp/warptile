//! Leave-one-chromosome-out (LOCO) predictions of traits from genome-wide autosomal genotypes,
//! with constant-RAM out-of-core streaming (`#25`), usable-site thinning (`#67.1`), `chrY`-aware
//! relative memory budgets (`#41`), and streamed fixed-width binary `WLOC v1` persistence
//! (`docs/spec/wloc-v1.md`).

use std::path::Path;

use warptile_catalog::engine::WarptileEngine;
use warptile_core::{ContigId, CoreError, GlobalSubjectId, ModalitySlot};

use crate::analytics_covariates::GwasCovariates;
use crate::analytics_depth::DepthFilter;
use crate::analytics_folds::{Cohort, Folds};
use crate::analytics_loco_memory::{
    Size, as_u64, estimate_relatives_memory_bytes, half_of_free_memory, relatives_budget_for,
};
use crate::analytics_loco_sites::Sites;
use crate::analytics_ridge::{SITES_PER_BLOCK, predict};
use crate::analytics_sites::SubjectIndex;

#[path = "analytics_loco_wire.rs"]
mod wire;

/// Options of [`crate::AnalyticsEngine::loco_prediction`].
#[derive(Debug, Clone, Copy)]
pub struct LocoOptions {
    /// Sites are thinned to about this many across the autosomes; 0 keeps all of them.
    pub max_sites: usize,
    /// Minimum frequency of the rarer allele among the subjects with a trait.
    pub min_maf: f64,
    /// Minimum share of the subjects with a trait that have a genotype.
    pub min_call_rate: f64,
    /// Bytes of memory that the prediction may use; `None` takes half of what is free.
    pub memory: Option<u64>,
}

impl Default for LocoOptions {
    fn default() -> Self {
        Self {
            max_sites: 100_000,
            min_maf: 0.05,
            min_call_rate: 0.95,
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

/// Predictions of [`crate::AnalyticsEngine::loco_prediction`].
#[derive(Debug, Clone)]
pub struct LocoPrediction {
    /// Sites that predict.
    pub sites: usize,
    /// Sites within the limits on frequency and call rate; `None` if sites were thinned.
    pub usable_sites: Option<usize>,
    /// Total usable autosomal predictor sites discovered prior to thinning (`M7`).
    pub total_usable_sites: usize,
    /// Effective Level-0 ridge block size used (`< DEFAULT_BLOCK_SIZE` when RAM-adapted, `M6`).
    pub block_size: usize,
    /// Per trait, the part of its variance (after covariates) that all chromosomes together predict.
    pub explained: Vec<f64>,
    pub(super) contigs: Vec<ContigId>,
    /// Per trait, contig and subject, the part of the prediction that comes from the contig; `NaN`
    /// for subjects who took no part.
    pub(super) parts: Vec<Vec<Vec<f32>>>,
}

impl LocoPrediction {
    /// Default Level-0 ridge block size (`SITES_PER_BLOCK = 1,000`).
    pub const DEFAULT_BLOCK_SIZE: usize = SITES_PER_BLOCK;

    /// Computes a deterministic SHA-256 context digest binding phenotype values, covariate values,
    /// `LocoOptions`, modality, depth filter presence, and store snapshot state (`H2`).
    #[must_use]
    #[allow(clippy::too_many_arguments)]
    pub fn context_digest(
        engine: &WarptileEngine,
        trait_names: &[String],
        phenotypes: &[Vec<Option<f64>>],
        covariates: Option<&GwasCovariates>,
        options: &LocoOptions,
        modality: Option<ModalitySlot>,
        has_depth_filter: bool,
        extra_tag: &[u8],
    ) -> [u8; 32] {
        wire::compute_loco_context_digest(
            engine,
            trait_names,
            phenotypes,
            covariates,
            options,
            modality,
            has_depth_filter,
            extra_tag,
        )
    }

    /// Autosomes whose sites predict.
    #[must_use]
    pub fn chromosomes(&self) -> usize {
        self.contigs.len()
    }

    /// Atomically persists Step-1 LOCO predictions to `path` in streamed fixed-width binary
    /// `WLOC v1` format (`0600` permissions, header-inclusive CRC32, SHA-256 context digest,
    /// `docs/spec/wloc-v1.md`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on write, dimension, or encoding
    /// failure.
    pub fn save_to_path(
        &self,
        path: &Path,
        trait_names: &[String],
        subjects: &[GlobalSubjectId],
        context_digest: [u8; 32],
    ) -> Result<(), CoreError> {
        wire::save_wloc_v1(self, path, trait_names, subjects, context_digest)
    }

    /// Loads previously saved Step-1 LOCO predictions from `path`, validating header magic/version,
    /// header-inclusive CRC32, bounded `raw_len`, SHA-256 `context_digest`, trait names, subject
    /// IDs, and exact tensor dimensions.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on I/O, corruption, shape, or
    /// context mismatch.
    pub fn load_from_path(
        path: &Path,
        expected_traits: &[String],
        expected_subjects: &[GlobalSubjectId],
        expected_context_digest: [u8; 32],
    ) -> Result<Self, CoreError> {
        wire::load_wloc_v1(
            path,
            expected_traits,
            expected_subjects,
            expected_context_digest,
        )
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
        total_usable_sites: sites.total_usable,
        block_size: plan.block_size,
        explained: predicted.iter().map(|p| p.explained).collect(),
        contigs,
        parts: predicted.into_iter().map(|p| p.parts).collect(),
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use std::fs;

    use super::*;

    #[test]
    fn a_contig_does_not_take_part_in_its_own_prediction() {
        let loco = LocoPrediction {
            sites: 3,
            usable_sites: Some(3),
            total_usable_sites: 3,
            block_size: LocoPrediction::DEFAULT_BLOCK_SIZE,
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
        assert_eq!(without(2), [Some(-1.5), None, Some(5.0)]);
        assert_eq!(without(5), [Some(0.75), None, Some(3.0)]);
        assert_eq!(without(3), [Some(-1.25), None, Some(7.0)]);
    }

    #[test]
    fn wloc_v1_golden_header_roundtrip_and_tamper_rejection() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("step1.wloc");
        let loco = LocoPrediction {
            sites: 42,
            usable_sites: Some(100),
            total_usable_sites: 100,
            block_size: 500,
            explained: vec![0.125, 0.25],
            contigs: [1, 2].map(ContigId).to_vec(),
            parts: vec![
                vec![vec![0.5, f32::NAN, 1.25], vec![-0.5, f32::NAN, 0.75]],
                vec![vec![1.0, 2.0, 3.0], vec![4.0, 5.0, 6.0]],
            ],
        };
        let traits = vec!["height".to_owned(), "bmi".to_owned()];
        let subjects = vec![
            GlobalSubjectId(10),
            GlobalSubjectId(20),
            GlobalSubjectId(30),
        ];
        let digest = [0xAB_u8; 32];
        loco.save_to_path(&path, &traits, &subjects, digest)
            .unwrap();

        let bytes = fs::read(&path).unwrap();
        assert_eq!(&bytes[0..8], &wire::MAGIC_LOCO_V1);
        assert_eq!(u32::from_le_bytes(bytes[8..12].try_into().unwrap()), 1);
        assert_eq!(u32::from_le_bytes(bytes[12..16].try_into().unwrap()), 0);
        assert_eq!(&bytes[24..56], &digest);
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt as _;
            let mode = fs::metadata(&path).unwrap().permissions().mode() & 0o777;
            assert_eq!(mode, 0o600);
        }

        let loaded = LocoPrediction::load_from_path(&path, &traits, &subjects, digest).unwrap();
        assert_eq!(loaded.sites, 42);
        assert_eq!(loaded.usable_sites, Some(100));
        assert_eq!(loaded.total_usable_sites, 100);
        assert_eq!(loaded.block_size, 500);
        assert_eq!(loaded.explained, vec![0.125, 0.25]);
        assert_eq!(loaded.without(ContigId(1), 0), loco.without(ContigId(1), 0));
        assert_eq!(loaded.without(ContigId(2), 1), loco.without(ContigId(2), 1));

        assert!(LocoPrediction::load_from_path(&path, &traits, &subjects, [0xCD_u8; 32]).is_err());

        let mut tampered_len = bytes.clone();
        tampered_len[16..24].copy_from_slice(&u64::MAX.to_le_bytes());
        let bad_len_path = dir.path().join("bad_len.wloc");
        fs::write(&bad_len_path, &tampered_len).unwrap();
        assert!(LocoPrediction::load_from_path(&bad_len_path, &traits, &subjects, digest).is_err());

        let mut capped = bytes;
        let oversized =
            wire::expected_payload_bytes(&traits, wire::MAX_WLOC_CONTIGS, subjects.len() as u64)
                .unwrap()
                + 1;
        capped[16..24].copy_from_slice(&oversized.to_le_bytes());
        let mut h = crc32fast::Hasher::new();
        h.update(&capped[..56]);
        h.update(&capped[60..]);
        capped[56..60].copy_from_slice(&h.finalize().to_le_bytes());
        let capped_path = dir.path().join("capped.wloc");
        fs::write(&capped_path, &capped).unwrap();
        assert!(LocoPrediction::load_from_path(&capped_path, &traits, &subjects, digest).is_err());

        assert!(
            LocoPrediction::load_from_path(&path, &["height".to_owned()], &subjects, digest)
                .is_err()
        );
        assert!(LocoPrediction::load_from_path(&path, &traits, &subjects[..2], digest).is_err());
    }
}
