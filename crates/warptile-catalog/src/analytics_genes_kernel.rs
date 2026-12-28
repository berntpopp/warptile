//! SKAT and SKAT-O of the markers of a gene.

use super::{Fitted, GeneTestOptions, Marker};
use crate::analytics_case_control::TraitKind;
use crate::analytics_kernel::{Excess, Kernel};
use crate::analytics_linalg::dot;

impl Fitted<'_> {
    /// The weighted scores of the markers and their covariance, corrected if `calibrate`.
    pub(super) fn kernel(
        &self,
        markers: &[&Marker],
        weights: &[f64],
        calibrate: bool,
    ) -> Option<Kernel> {
        let scale: Vec<f64> = markers
            .iter()
            .zip(weights)
            .map(|(m, w)| w * m.correction.sqrt())
            .collect();
        let mut covariance: Vec<Vec<f64>> = markers
            .iter()
            .zip(&scale)
            .enumerate()
            .map(|(i, (a, x))| {
                let earlier = markers.iter().zip(&scale).take(i.saturating_add(1));
                earlier
                    .map(|(b, y)| -x * y * dot(&a.explained, &b.explained))
                    .collect()
            })
            .collect();
        // Only subjects with a dosage in both columns add to the product of two columns.
        let mut entries: Vec<(usize, usize, f64)> = Vec::new();
        for (column, (marker, x)) in markers.iter().zip(&scale).enumerate() {
            entries.extend(marker.entries.iter().map(|&(s, d)| (s, column, d * x)));
        }
        entries.sort_unstable_by_key(|e| (e.0, e.1));
        let mut excess = Excess::default();
        for subject in entries.chunk_by(|a, b| a.0 == b.0) {
            let id = subject.first()?.0;
            let null = self.null();
            let (weight, precision) = (*null.weight.get(id)?, null.precision(id)?);
            if calibrate {
                let a: f64 = subject.iter().map(|e| e.2 * e.2).sum();
                let b = subject.iter().map(|e| e.2).sum::<f64>().powi(2);
                let cumulant = match self.of.kind {
                    TraitKind::CaseControl => weight * 6.0_f64.mul_add(-weight, 1.0),
                    TraitKind::Quantitative => self.kurtosis * precision * precision,
                };
                excess.aa += cumulant * a * a;
                excess.ab += cumulant * a * b;
                excess.bb += cumulant * b * b;
            }
            for (i, (_, column, a)) in subject.iter().enumerate() {
                let line = covariance.get_mut(*column)?;
                for (_, other, b) in subject.iter().take(i.saturating_add(1)) {
                    *line.get_mut(*other)? += precision * a * b;
                }
            }
        }
        self.null().add_relatives(&entries, &mut covariance);
        let size = self.dispersion.sqrt().recip();
        let scores = markers.iter().zip(weights).map(|(m, w)| w * m.score * size);
        Some(Kernel {
            scores: scores.collect(),
            covariance,
            excess,
        })
    }

    /// The p-values of SKAT and, if wanted, SKAT-O.
    pub(super) fn skat(
        &self,
        markers: &[&Marker],
        weights: &[f64],
        options: &GeneTestOptions,
    ) -> (Option<f64>, Option<f64>) {
        if let ([marker], TraitKind::CaseControl) = (markers, self.of.kind) {
            let p = Some(marker.p);
            return (p, p.filter(|_| options.skat_o));
        }
        let Some(mut kernel) = self.kernel(markers, weights, options.calibrate) else {
            return (None, None);
        };
        let skat = kernel.skat();
        if !options.skat_o {
            return (skat, None);
        }
        // The sum of the scores is that of a marker with the weighted sum of the dosages, whose
        // variance Firth's test corrects like those of the others.
        if options.calibrate && self.of.kind == TraitKind::CaseControl {
            let mut sums: Vec<(usize, f64)> = Vec::new();
            for (marker, weight) in markers.iter().zip(weights) {
                sums.extend(marker.entries.iter().map(|&(s, d)| (s, d * weight)));
            }
            sums.sort_unstable_by_key(|entry| entry.0);
            let sums = sums.chunk_by(|a, b| a.0 == b.0);
            let sums = sums.filter_map(|own| Some((own.first()?.0, own.iter().map(|e| e.1).sum())));
            if let Some(sum) = self.marker(sums.collect(), 0.0, true) {
                kernel.raise_to(sum.variance * sum.correction);
            }
        }
        (skat, kernel.skat_o())
    }
}
