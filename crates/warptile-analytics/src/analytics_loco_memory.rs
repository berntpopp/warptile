//! What [`crate::analytics_loco`] holds in memory, what it streams out-of-core (`#25`), and
//! accurate relative-clan memory estimates including `chrY` per-thread refits (`#41`).

use std::fs::read_to_string;

use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_ridge::{SHARES, SITES_PER_BLOCK};
use crate::analytics_ridge_combine::SLOTS_AT_ONCE;

/// Used where the free memory is unknown.
const FALLBACK: u64 = 4 << 30;
/// Matrices of the products of all predictors kept in RAM when not spilling per-fold Grams:
/// 5 folds + 1 sum.
const PRODUCTS_IN_RAM: u64 = 6;
/// Matrices kept in RAM when spilling per-fold Level-1 Grams to a temporary file (`#25`):
/// 1 accumulated sum + 1 working fold/Cholesky buffer.
const PRODUCTS_SPILLED: u64 = 2;
/// Smallest adaptive Level-0 site block size when memory is tight at `N >= 10^6` (`#25`).
pub(crate) const MIN_BLOCK_SITES: usize = 128;
/// Candidate Level-0 block sizes tried in descending order until one fits the memory budget.
const BLOCK_SIZE_CANDIDATES: [usize; 4] = [SITES_PER_BLOCK, 500, 256, MIN_BLOCK_SITES];

/// Parses reclaimable file page-cache bytes (`inactive_file` on cgroup v2, `total_inactive_file`
/// on cgroup v1) from a cgroup `memory.stat` file.
fn parse_cgroup_inactive_file(stat_text: &str, key: &str) -> u64 {
    stat_text
        .lines()
        .find_map(|line| {
            let mut parts = line.split_whitespace();
            let name = parts.next()?;
            let value = parts.next()?;
            (name == key).then(|| value.parse::<u64>().ok()).flatten()
        })
        .unwrap_or(0)
}

/// Computes remaining cgroup memory headroom, excluding reclaimable file cache.
fn cgroup_free_bytes(
    max_text: &str,
    current_text: Option<&str>,
    stat_text: Option<&str>,
    stat_key: &str,
) -> Option<u64> {
    let max = max_text.trim().parse::<u64>().ok()?;
    let current = current_text
        .and_then(|text| text.trim().parse::<u64>().ok())
        .unwrap_or(0);
    let inactive_file = stat_text.map_or(0, |text| parse_cgroup_inactive_file(text, stat_key));
    let used = current.saturating_sub(inactive_file);
    Some(max.saturating_sub(used))
}

/// Half of the memory that is free, on the machine or under the limit of its container.
#[must_use]
pub fn half_of_free_memory() -> u64 {
    let number = |text: &str| text.trim().parse::<u64>().ok();
    let system = read_to_string("/proc/meminfo").ok().and_then(|text| {
        let line = text.lines().find_map(|l| l.strip_prefix("MemAvailable:"));
        number(line?.trim_end_matches("kB")).map(|kb| kb.saturating_mul(1024))
    });
    // The remaining headroom under a container limit (cgroup v2, then v1).
    let cgroup_free = |max_path: &str, current_path: &str, stat_path: &str, stat_key: &str| {
        let max_text = read_to_string(max_path).ok()?;
        let current_text = read_to_string(current_path).ok();
        let stat_text = read_to_string(stat_path).ok();
        cgroup_free_bytes(
            &max_text,
            current_text.as_deref(),
            stat_text.as_deref(),
            stat_key,
        )
    };
    let limits = [
        cgroup_free(
            "/sys/fs/cgroup/memory.max",
            "/sys/fs/cgroup/memory.current",
            "/sys/fs/cgroup/memory.stat",
            "inactive_file",
        ),
        cgroup_free(
            "/sys/fs/cgroup/memory/memory.limit_in_bytes",
            "/sys/fs/cgroup/memory/memory.usage_in_bytes",
            "/sys/fs/cgroup/memory/memory.stat",
            "total_inactive_file",
        ),
    ]
    .into_iter()
    .flatten();
    system
        .into_iter()
        .chain(limits)
        .min()
        .map_or(FALLBACK, |free| free / 2)
}

/// Estimates peak memory for `--related` mixed-model kinship clan factors, explicitly accounting
/// for per-thread males-only subset refits on `chrY` (`#41`).
///
/// On `chrY`, female subjects (~50% of a balanced cohort) have zero copies (`absent`), causing each
/// rayon worker thread to fit and cache a subset `Relatives` factor in its thread-local
/// `NullCache`. Accounting for `threads` concurrent `chrY` refit caches prevents OOM on cohorts
/// with large kinship clans.
#[must_use]
pub(crate) fn estimate_relatives_memory_bytes(
    base_factor_bytes: u64,
    traits: usize,
    threads: usize,
    has_chry: bool,
) -> u64 {
    let t = as_u64(traits.max(1));
    // Full-cohort factor + temporary Factor::diagonal() buffer = 2x per trait.
    let base = base_factor_bytes.saturating_mul(2).saturating_mul(t);
    if !has_chry {
        return base;
    }
    // Each worker thread caches one males-only chrY subset factor (~0.5x full factor) plus a
    // temporary diagonal workspace (~0.5x full factor) during construction = ~1x per thread/trait.
    let chry_extra = base_factor_bytes
        .saturating_mul(as_u64(threads.max(1)))
        .saturating_mul(t);
    base.saturating_add(chry_extra)
}

/// Returns the effective per-clan memory budget when `chrY` is present in a `--related` scan so
/// primary factors leave headroom for per-thread `chrY` subset refits (`#41`).
#[must_use]
pub(crate) fn relatives_budget_for(free_bytes: u64, threads: usize, has_chry: bool) -> u64 {
    if !has_chry {
        return free_bytes;
    }
    let divisor = 2_u64.saturating_add(as_u64(threads.max(1)));
    free_bytes.saturating_mul(2) / divisor
}

/// How a prediction is calculated. The result does not depend on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Plan {
    /// Whether the predictions of the first step are streamed to a Zstd-compressed temporary file.
    pub(crate) to_file: bool,
    /// Blocks of sites processed concurrently in Level 0.
    pub(crate) blocks: usize,
    /// Traits processed concurrently in Level 1.
    pub(crate) traits: usize,
    /// Shrinkage/fold fits solved concurrently per trait in Level 1.
    pub(crate) fits: usize,
    /// Maximum sites per Level-0 ridge block (`<= SITES_PER_BLOCK`); adapts downward when RAM is
    /// tight at `N >= 10^6` (`#25`).
    pub(crate) block_size: usize,
    /// Whether per-fold Level-1 Gram matrices (`Sigma_{W,f}`) are spilled to a temporary file so
    /// Level-1 RAM stays `O((RJ)^2)` with only 2 matrices live instead of 6 (`#25`).
    pub(crate) spill_grams: bool,
}

/// Size of the task. All results are in bytes.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Size {
    pub(crate) people: u64,
    /// People and what is left empty at the end of the folds.
    pub(crate) slots: u64,
    pub(crate) covariates: u64,
    pub(crate) traits: u64,
    pub(crate) contigs: u64,
}

impl Size {
    /// People, covariates and traits, and the result.
    const fn base(&self) -> u64 {
        let values = self.covariates.saturating_add(self.traits);
        let parts = self.contigs.saturating_mul(self.traits);
        let of_one = values
            .saturating_mul(8)
            .saturating_add(parts.saturating_mul(4));
        self.slots.saturating_mul(of_one)
    }

    /// Genotypes of a site, some of them missing.
    pub(crate) const fn site(&self) -> u64 {
        self.slots.div_ceil(8).saturating_mul(3)
    }

    /// Blocks have about the same size, so that a contig has at most one more than it needs.
    const fn blocks_for(&self, sites: u64, block_size: usize) -> u64 {
        let denom = if block_size == 0 {
            1
        } else {
            as_u64(block_size)
        };
        let blocks = sites.div_ceil(denom);
        blocks.saturating_add(self.contigs)
    }

    /// In-memory predictions of one block of sites (all slots).
    const fn predictions_in_ram(&self) -> u64 {
        let columns = self.traits.saturating_mul(as_u64(SHARES.len()));
        self.slots.saturating_mul(4).saturating_mul(columns)
    }

    /// Streaming chunk buffer of one block when `to_file == true` (bounded by `SLOTS_AT_ONCE`,
    /// completely independent of `N`).
    fn predictions_streaming(&self) -> u64 {
        let columns = self.traits.saturating_mul(as_u64(SHARES.len()));
        self.slots
            .min(as_u64(SLOTS_AT_ONCE))
            .saturating_mul(4)
            .saturating_mul(columns)
    }

    /// One block of the first step: genotypes, block Gram/solve matrices, and prediction buffer.
    fn block_for(&self, block_size: usize, to_file: bool) -> u64 {
        let sites = as_u64(block_size);
        let matrices = sites.saturating_mul(sites).saturating_mul(8 * 13);
        let genotypes = sites.saturating_mul(self.site());
        let preds = if to_file {
            self.predictions_streaming()
        } else {
            self.predictions_in_ram()
        };
        matrices.saturating_add(genotypes).saturating_add(preds)
    }

    const fn predictors_for(&self, sites: u64, block_size: usize) -> u64 {
        self.blocks_for(sites, block_size)
            .saturating_mul(as_u64(SHARES.len()))
    }

    /// Products of the predictors of a trait, and the trait, with each other (`(RJ+1)^2 * 8`).
    const fn products_for(&self, sites: u64, block_size: usize) -> u64 {
        let width = self.predictors_for(sites, block_size).saturating_add(1);
        width.saturating_mul(width).saturating_mul(8)
    }

    /// What all fits of a trait share in the second step.
    fn trait_in_second_step(&self, sites: u64, block_size: usize, spill_grams: bool) -> u64 {
        let slots = self.slots.min(as_u64(SLOTS_AT_ONCE));
        let columns = self
            .predictors_for(sites, block_size)
            .saturating_mul(slots)
            .saturating_mul(4);
        let mats = if spill_grams {
            PRODUCTS_SPILLED
        } else {
            PRODUCTS_IN_RAM
        };
        let products = self.products_for(sites, block_size).saturating_mul(mats);
        products.saturating_add(columns)
    }

    /// The least working memory needed (with adaptive block size and out-of-core streaming).
    fn least_for(&self, sites: u64, block_size: usize) -> u64 {
        let first = self.block_for(block_size, true);
        let second = self
            .trait_in_second_step(sites, block_size, true)
            .saturating_add(self.products_for(sites, block_size));
        self.base().saturating_add(first.max(second))
    }

    /// Minimum memory across all valid adaptive block sizes.
    fn least(&self, sites: u64) -> u64 {
        BLOCK_SIZE_CANDIDATES
            .into_iter()
            .map(|bs| self.least_for(sites, bs))
            .min()
            .unwrap_or(u64::MAX)
    }

    /// Memory for the genotypes of all sites, so that they do not have to be read again.
    pub(crate) fn for_genotypes(&self, memory: u64) -> u64 {
        let left = memory.saturating_sub(self.base());
        left.saturating_sub(self.block_for(SITES_PER_BLOCK, false))
            .min(left / 2)
    }

    /// `None` if `memory` is too little while `held` bytes of it are taken by genotypes.
    pub(crate) fn plan(&self, sites: u64, held: u64, memory: u64) -> Option<Plan> {
        let threads = as_u64(rayon::current_num_threads()).max(1);
        for block_size in BLOCK_SIZE_CANDIDATES {
            if self.least_for(sites, block_size).saturating_add(held) > memory {
                continue;
            }
            let left = memory.saturating_sub(self.base()).saturating_sub(held);
            let product = self.products_for(sites, block_size);
            let in_ram_second = self.trait_in_second_step(sites, block_size, false);
            let spill_grams = in_ram_second.saturating_add(product) > left;
            let of_trait = self.trait_in_second_step(sites, block_size, spill_grams);
            let predictions = self
                .blocks_for(sites, block_size)
                .saturating_mul(self.predictions_in_ram());
            let block_ram = self.block_for(block_size, false);
            let largest_ram = block_ram.max(of_trait.saturating_add(product));
            let to_file = predictions.saturating_add(largest_ram) > left;
            let block_bytes = self.block_for(block_size, to_file);
            let left = left.saturating_sub(if to_file { 0 } else { predictions });
            let traits = left / of_trait.saturating_add(product).max(1);
            let traits = traits.clamp(1, threads);
            let fits = if spill_grams {
                1
            } else {
                ((left / traits).saturating_sub(of_trait) / product.max(1)).clamp(1, threads)
            };
            let number = |x: u64| usize::try_from(x).unwrap_or(1);
            return Some(Plan {
                to_file,
                blocks: number((left / block_bytes.max(1)).clamp(1, threads)),
                traits: number(traits),
                fits: number(fits),
                block_size,
                spill_grams,
            });
        }
        None
    }

    /// Tells how much memory is missing, and how many sites need no more than there is.
    pub(crate) fn too_little(&self, sites: u64, memory: u64) -> CoreError {
        let (mut fit, mut too_many) = (0_u64, sites);
        while fit.saturating_add(1) < too_many {
            let middle = fit.midpoint(too_many);
            if self.least(middle) <= memory {
                fit = middle;
            } else {
                too_many = middle;
            }
        }
        let fit = fit / 1_000 * 1_000;
        let gigabytes =
            |bytes: u64| usize_to_f64(usize::try_from(bytes).unwrap_or(usize::MAX)) / 1e9;
        let advice = if fit == 0 {
            "fewer sites do not help".to_owned()
        } else {
            format!("{fit} sites fit")
        };
        CoreError::Codec(format!(
            "a LOCO prediction from {sites} sites for {} people and {} trait{} needs {:.2} GB of \
             memory, and it may use {:.2} GB: {advice}",
            self.people,
            self.traits,
            if self.traits == 1 { "" } else { "s" },
            gigabytes(self.least(sites)),
            gigabytes(memory),
        ))
    }
}

pub(crate) const fn as_u64(x: usize) -> u64 {
    x as u64
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    fn size(people: u64, traits: u64) -> Size {
        Size {
            people,
            slots: people,
            covariates: 12,
            traits,
            contigs: 22,
        }
    }

    #[test]
    fn a_million_people_fit_into_sub_512mb_out_of_core() {
        let one_trait = size(1_000_000, 1);
        // Out-of-core streaming ridge + adaptive block size fits 1M subjects in < 512 MB (#25)!
        let plan = one_trait.plan(100_000, 0, 512_000_000).unwrap();
        assert!(plan.to_file);
        assert!(plan.block_size <= SITES_PER_BLOCK);
        // Multi-trait 1M subjects also fits cleanly in 8 GB.
        let ten_traits = size(1_000_000, 10);
        let plan10 = ten_traits.plan(100_000, 0, 8_000_000_000).unwrap();
        assert!(plan10.to_file);
        assert!(ten_traits.for_genotypes(8_000_000_000) < ten_traits.site() * 100_000);
        assert_eq!(ten_traits.plan(100_000, 7_000_000_000, 8_000_000_000), None);
    }

    #[test]
    fn a_small_task_has_everything_in_memory() {
        let size = size(4_000, 10);
        let held = size.site() * 100_000;
        assert!(held < size.for_genotypes(8_000_000_000));
        let plan = size.plan(100_000, held, 8_000_000_000).unwrap();
        assert!(!plan.to_file);
        assert!(!plan.spill_grams);
        assert_eq!(plan.block_size, SITES_PER_BLOCK);
    }

    #[test]
    fn the_number_of_sites_that_is_named_fits() {
        let size = size(4_000, 1);
        let memory = 500_000_000;
        assert_eq!(size.plan(1_600_000, 0, memory), None);
        let error = size.too_little(1_600_000, memory).to_string();
        let fit = error.rsplit(": ").next().unwrap();
        let fit: u64 = fit.split(' ').next().unwrap().parse().unwrap();
        assert!(size.plan(fit, 0, memory).is_some());
        assert!(size.plan(fit + 10_000, 0, memory).is_none());
        let error = size.too_little(10, 1_000).to_string();
        assert!(error.ends_with("fewer sites do not help"), "{error}");
    }

    #[test]
    fn chry_relatives_memory_estimate_includes_per_thread_subset_refits() {
        let factor = 50_000_000_u64;
        let without_y = estimate_relatives_memory_bytes(factor, 2, 8, false);
        let with_y = estimate_relatives_memory_bytes(factor, 2, 8, true);
        assert_eq!(without_y, 200_000_000);
        assert_eq!(with_y, 1_000_000_000);
        assert!(with_y > without_y);
        // Budget shrinks proportionally when chrY is included.
        let free = 2_000_000_000_u64;
        assert_eq!(relatives_budget_for(free, 8, false), free);
        assert_eq!(relatives_budget_for(free, 8, true), free * 2 / 10);
    }

    #[test]
    fn cgroup_free_memory_excludes_reclaimable_page_cache() {
        let gib: u64 = 1 << 30;
        let v2_stat = "\
anon 1073741824
file 6442450944
inactive_anon 0
active_anon 1073741824
inactive_file 5368709120
active_file 1073741824
";
        assert_eq!(
            parse_cgroup_inactive_file(v2_stat, "inactive_file"),
            5 * gib
        );
        assert_eq!(
            cgroup_free_bytes(
                &(8 * gib).to_string(),
                Some(&(7 * gib).to_string()),
                Some(v2_stat),
                "inactive_file",
            ),
            Some(6 * gib)
        );
        let v1_stat = "\
inactive_file 1073741824
total_cache 6442450944
total_inactive_file 5368709120
";
        assert_eq!(
            cgroup_free_bytes(
                &(8 * gib).to_string(),
                Some(&(7 * gib).to_string()),
                Some(v1_stat),
                "total_inactive_file",
            ),
            Some(6 * gib)
        );
        assert_eq!(
            cgroup_free_bytes("max\n", Some("1000"), Some(v2_stat), "inactive_file"),
            None
        );
        assert_eq!(
            cgroup_free_bytes(
                &(8 * gib).to_string(),
                Some(&(7 * gib).to_string()),
                None,
                "inactive_file",
            ),
            Some(gib)
        );
    }
}
