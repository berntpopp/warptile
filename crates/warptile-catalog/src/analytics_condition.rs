//! Dosages of single alleles, as covariates of an association test.

use std::collections::BTreeSet;

use warptile_core::{AlleleUid, CoreError, ModalitySlot, PrecedenceOrder, VariantClass, WindowId};

use crate::analytics_depth::DepthFilter;
use crate::analytics_dosages::DosageSource;
use crate::analytics_sites::{SubjectIndex, for_each_site};
use crate::engine::WarptileEngine;
use crate::facts::allele_linear_locus;
use crate::query_window::RegionRequest;

impl WarptileEngine {
    /// Copies of each allele in every live subject, or imputed dosages if there are any, `None` without a
    /// genotype. Genotypes that do not pass the depth filter are missing.
    ///
    /// # Errors
    /// Returns `.wtl` storage or decoding errors, and [`CoreError::NotFound`] for an allele without data.
    pub fn dosages(
        &self,
        alleles: &[AlleleUid],
        modality: Option<ModalitySlot>,
        (depth, source): (Option<DepthFilter>, Option<DosageSource>),
    ) -> Result<Vec<Vec<Option<f64>>>, CoreError> {
        let mut index = SubjectIndex::live(self, modality)?;
        if let Some(depth) = depth {
            index.require_depth(depth);
        }
        if let Some(source) = source {
            index.use_dosages(source)?;
        }
        let ctx = self.query_context();
        let of_allele = |uid: &AlleleUid| {
            let unknown = || CoreError::NotFound("an allele to condition on".to_owned());
            let (contig, pos, _) = allele_linear_locus(uid).ok_or_else(unknown)?;
            let window = WindowId::from_linear_pos(contig, pos).0;
            let wanted = BTreeSet::from([*uid]);
            let request = RegionRequest {
                contig,
                range: pos..pos.saturating_add(1),
                order: PrecedenceOrder::default_for_class(VariantClass::Snv),
                only: modality,
                alleles: Some(&wanted),
            };
            let mut out = None;
            for_each_site(ctx, &index, window, &request, |site| {
                if site.uid != Some(*uid) || !site.known {
                    return Ok(());
                }
                let mut column = vec![Some(0.0); index.subjects.len()];
                let mut set = |subject: u32, value| {
                    let slot = usize::try_from(subject).ok();
                    if let Some(slot) = slot.and_then(|nth| column.get_mut(nth)) {
                        *slot = value;
                    }
                };
                for &(subject, copies) in &site.carriers {
                    set(subject, Some(f64::from(copies)));
                }
                for d in &site.differences {
                    set(d.subject, Some(d.copies + d.more));
                }
                for &subject in site.missing.iter().chain(&site.absent) {
                    set(subject, None);
                }
                out = Some(column);
                Ok(())
            })?;
            out.ok_or_else(unknown)
        };
        alleles.iter().map(of_allele).collect()
    }
}
