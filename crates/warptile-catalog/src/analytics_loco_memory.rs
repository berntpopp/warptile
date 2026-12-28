//! What [`crate::analytics_loco`] holds in memory, and what it does if that is too much.

use std::fs::read_to_string;

use warptile_core::CoreError;

use crate::analytics::usize_to_f64;
use crate::analytics_ridge::{SHARES, SITES_PER_BLOCK};
use crate::analytics_ridge_combine::SLOTS_AT_ONCE;

/// Used where the free memory is unknown.
const FALLBACK: u64 = 4 << 30;
/// Matrices of the products of all predictors that one fit of the second step needs besides its own:
/// one for each fold and their sum.
const PRODUCTS: u64 = 6;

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

/// Half of the memory that is free.
pub(crate) fn half_of_free_memory() -> u64 {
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

/// How a prediction is calculated. The result does not depend on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct Plan {
    /// Whether the predictions of the first step are in a temporary file.
    pub(crate) to_file: bool,
    /// Blocks of sites at a time.
    pub(crate) blocks: usize,
    /// Traits at a time in the second step, and fits of each.
    pub(crate) traits: usize,
    pub(crate) fits: usize,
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
    const fn blocks(&self, sites: u64) -> u64 {
        let blocks = sites.div_ceil(as_u64(SITES_PER_BLOCK));
        blocks.saturating_add(self.contigs)
    }

    /// Predictions of a block of sites.
    const fn predictions(&self) -> u64 {
        let columns = self.traits.saturating_mul(as_u64(SHARES.len()));
        self.slots.saturating_mul(4).saturating_mul(columns)
    }

    /// One block of the first step: genotypes, 13 matrices and predictions.
    const fn block(&self) -> u64 {
        let sites = as_u64(SITES_PER_BLOCK);
        let matrices = sites.saturating_mul(sites).saturating_mul(8 * 13);
        let genotypes = sites.saturating_mul(self.site());
        let own = matrices.saturating_add(genotypes);
        own.saturating_add(self.predictions())
    }

    const fn predictors(&self, sites: u64) -> u64 {
        self.blocks(sites).saturating_mul(as_u64(SHARES.len()))
    }

    /// Products of the predictors of a trait, and the trait, with each other.
    const fn products(&self, sites: u64) -> u64 {
        let width = self.predictors(sites).saturating_add(1);
        width.saturating_mul(width).saturating_mul(8)
    }

    /// What all fits of a trait share in the second step.
    fn trait_in_second_step(&self, sites: u64) -> u64 {
        let slots = self.slots.min(as_u64(SLOTS_AT_ONCE));
        let columns = self
            .predictors(sites)
            .saturating_mul(slots)
            .saturating_mul(4);
        let products = self.products(sites).saturating_mul(PRODUCTS);
        products.saturating_add(columns)
    }

    /// The least that is needed.
    fn least(&self, sites: u64) -> u64 {
        let second = self.trait_in_second_step(sites);
        let second = second.saturating_add(self.products(sites));
        self.base().saturating_add(self.block().max(second))
    }

    /// Memory for the genotypes of all sites, so that they do not have to be read again.
    pub(crate) fn for_genotypes(&self, memory: u64) -> u64 {
        let left = memory.saturating_sub(self.base());
        left.saturating_sub(self.block()).min(left / 2)
    }

    /// `None` if `memory` is too little while `held` bytes of it are taken by genotypes.
    pub(crate) fn plan(&self, sites: u64, held: u64, memory: u64) -> Option<Plan> {
        if self.least(sites).saturating_add(held) > memory {
            return None;
        }
        let threads = as_u64(rayon::current_num_threads()).max(1);
        let left = memory.saturating_sub(self.base()).saturating_sub(held);
        let of_trait = self.trait_in_second_step(sites);
        let product = self.products(sites);
        let predictions = self.blocks(sites).saturating_mul(self.predictions());
        let largest = self.block().max(of_trait.saturating_add(product));
        let to_file = predictions.saturating_add(largest) > left;
        let left = left.saturating_sub(if to_file { 0 } else { predictions });
        let traits = left / of_trait.saturating_add(product).max(1);
        let traits = traits.clamp(1, threads);
        let fits = (left / traits).saturating_sub(of_trait) / product.max(1);
        let number = |x: u64| usize::try_from(x).unwrap_or(1);
        Some(Plan {
            to_file,
            blocks: number((left / self.block().max(1)).clamp(1, threads)),
            traits: number(traits),
            fits: number(fits.clamp(1, threads)),
        })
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
    fn a_million_people_fit_into_eight_gigabytes() {
        let size = size(1_000_000, 10);
        let plan = size.plan(100_000, 0, 8_000_000_000).unwrap();
        assert!(plan.to_file);
        // 37 GB of genotypes.
        assert!(size.for_genotypes(8_000_000_000) < size.site() * 100_000);
        assert_eq!(size.plan(100_000, 7_000_000_000, 8_000_000_000), None);
    }

    #[test]
    fn a_small_task_has_everything_in_memory() {
        let size = size(4_000, 10);
        let held = size.site() * 100_000;
        assert!(held < size.for_genotypes(8_000_000_000));
        let plan = size.plan(100_000, held, 8_000_000_000).unwrap();
        assert!(!plan.to_file);
    }

    #[test]
    fn the_number_of_sites_that_is_named_fits() {
        let size = size(4_000, 1);
        let memory = 2_000_000_000;
        assert_eq!(size.plan(1_600_000, 0, memory), None);
        let error = size.too_little(1_600_000, memory).to_string();
        let fit = error.rsplit(": ").next().unwrap();
        let fit: u64 = fit.split(' ').next().unwrap().parse().unwrap();
        assert!(size.plan(fit, 0, memory).is_some());
        assert!(size.plan(fit + 2_000, 0, memory).is_none());
        let error = size.too_little(10, 1_000).to_string();
        assert!(error.ends_with("fewer sites do not help"), "{error}");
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
        // 8 GiB limit, 7 GiB current (5 GiB warm page cache + 2 GiB active) -> 6 GiB free.
        assert_eq!(
            cgroup_free_bytes(
                &(8 * gib).to_string(),
                Some(&(7 * gib).to_string()),
                Some(v2_stat),
                "inactive_file",
            ),
            Some(6 * gib)
        );
        // Cgroup v1 uses `total_inactive_file` and must not confuse it with `inactive_file`.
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
        // Unlimited cgroup v2 (`max`) returns `None`.
        assert_eq!(
            cgroup_free_bytes("max\n", Some("1000"), Some(v2_stat), "inactive_file"),
            None
        );
        // Missing `memory.stat` falls back cleanly to `limit - current`.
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
