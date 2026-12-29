//! Numbers about all tests of `warptile gwas`, also those that `--max-p` leaves out of the table.

use std::sync::atomic::{AtomicU64, Ordering};

use serde_json::{Value, json};
use warptile_analytics::GwasSite;

use crate::traits::normal_quantile;

/// Equal parts of the range of p-values.
const PARTS: u32 = 1 << 16;
/// Median of the chi-squared distribution with one degree of freedom.
const MEDIAN_CHI_SQUARED: f64 = 0.454_936_423_119_572_7;

/// The p-values of one trait, counted by size.
struct PValues {
    counts: Vec<AtomicU64>,
    undefined: AtomicU64,
}

/// Which results are written, and what is known about all of them.
pub struct TestSummary<'a> {
    traits: &'a [String],
    max_p: f64,
    found: Vec<PValues>,
}

impl PValues {
    fn new() -> Self {
        Self {
            counts: (0..PARTS).map(|_| AtomicU64::new(0)).collect(),
            undefined: AtomicU64::new(0),
        }
    }

    fn add(&self, p: Option<f64>) {
        let counter = p.and_then(|p| {
            #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
            let part = (p * f64::from(PARTS)) as usize;
            self.counts.get(part).or(self.counts.last())
        });
        let counter = counter.unwrap_or(&self.undefined);
        counter.fetch_add(1, Ordering::Relaxed);
    }

    fn tests(&self) -> u64 {
        self.counts.iter().map(|n| n.load(Ordering::Relaxed)).sum()
    }

    /// Median, exact to a part of the range.
    fn median(&self) -> Option<f64> {
        #[allow(clippy::cast_precision_loss)]
        let half = self.tests() as f64 / 2.0;
        let mut below = 0.0;
        for (part, count) in (0_u32..).zip(&self.counts) {
            #[allow(clippy::cast_precision_loss)]
            let count = count.load(Ordering::Relaxed) as f64;
            if count > 0.0 && below + count >= half {
                let within = (half - below) / count;
                return Some((f64::from(part) + within) / f64::from(PARTS));
            }
            below += count;
        }
        None
    }

    /// Median of the test statistic over what it is without any effect.
    fn inflation(&self) -> Option<f64> {
        let z = normal_quantile(self.median()? / 2.0);
        Some(z * z / MEDIAN_CHI_SQUARED)
    }
}

impl<'a> TestSummary<'a> {
    pub fn new(traits: &'a [String], max_p: f64) -> Self {
        Self {
            traits,
            max_p,
            found: traits.iter().map(|_| PValues::new()).collect(),
        }
    }

    pub fn add(&self, sites: &[GwasSite]) {
        for site in sites {
            for (found, result) in self.found.iter().zip(&site.traits) {
                found.add(result.p_value);
            }
        }
    }

    pub fn is_written(&self, p: Option<f64>) -> bool {
        p.is_some_and(|p| p <= self.max_p)
    }

    /// For the status of the command.
    pub fn describe(&self) -> Value {
        let of_trait = |(name, found): (&String, &PValues)| {
            json!({
                "trait": name,
                "tests": found.tests(),
                "undefined": found.undefined.load(Ordering::Relaxed),
                "lambda_gc": found.inflation(),
            })
        };
        let all: Vec<Value> = self.traits.iter().zip(&self.found).map(of_trait).collect();
        json!(all)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn inflation_is_that_of_the_median() {
        let found = PValues::new();
        assert_eq!(found.inflation(), None);
        for i in 0..100_001_u32 {
            found.add(Some(f64::from(i) / 100_000.0));
        }
        found.add(None);
        assert_eq!(found.tests(), 100_001);
        assert!((found.inflation().unwrap_or(0.0) - 1.0).abs() < 1e-4);
        // The median of these is 0.25, whose statistic is 1.150349^2.
        let found = PValues::new();
        for i in 0..100_001_u32 {
            found.add(Some(f64::from(i) / 200_000.0));
        }
        let expected = 1.150_349_38_f64.powi(2) / 0.454_936_42;
        assert!((found.inflation().unwrap_or(0.0) - expected).abs() < 1e-4);
    }
}
