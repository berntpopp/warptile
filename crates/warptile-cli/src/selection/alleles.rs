//! All alleles of a store for which an expression holds, for commands that then read genotypes.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

use rayon::prelude::*;
use tracing::warn;
use warptile_analytics::{GwasRegion, allele_window};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, VariantClass, WindowId};

use super::window::WindowSelection;
use super::{Scope, Selection, Tested, WindowInput};
use crate::annotation_layer::{AnnotationLayer, LayerWindow};
use crate::args_filter::FilterArgs;
use crate::store_meta::StoreMeta;
use crate::store_meta_v2::materialize_site;

/// Windows evaluated together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;

/// Alleles by the window that has their genotypes.
#[derive(Debug, Default)]
pub struct SelectedAlleles {
    windows: BTreeMap<WindowId, BTreeSet<AlleleUid>>,
    /// Genes for which the expression holds, by index in the annotation, if there are any.
    genes: HashMap<AlleleUid, Vec<u32>>,
    unknown: HashSet<AlleleUid>,
    samples_without_coverage: Option<usize>,
}

impl SelectedAlleles {
    /// Selects with the expression of `args`, if there is one, and the annotation `name`, among the
    /// alleles of `region`. `tested` are the people of an association test.
    ///
    /// # Errors
    /// Same as [`Selection::open`], and storage and decoding errors.
    pub fn find(
        args: &FilterArgs,
        name: Option<&str>,
        region: GwasRegion,
        tested: Option<&Tested>,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<Option<Self>, CoreError> {
        let Some((selection, mut layer)) = Selection::open(args, name, tested, engine, meta)?
        else {
            return Ok(None);
        };
        let is_wanted = |window, longest_ref| touches(region, window, longest_ref);
        Self::of(&selection, layer.as_mut(), is_wanted, engine, meta).map(Some)
    }

    /// Evaluates `selection` for every allele of the store in the windows that `is_wanted` accepts,
    /// which is asked with the length of the longest `REF`. `layer` is its annotation.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn of(
        selection: &Selection,
        mut layer: Option<&mut AnnotationLayer>,
        is_wanted: impl Fn(WindowId, u64) -> bool,
        engine: &WarptileEngine,
        meta: &mut StoreMeta,
    ) -> Result<Self, CoreError> {
        let contigs = meta.contigs.clone();
        let mut sites = meta.region_sites()?;
        let admitted = selection.windows(&mut sites, &contigs)?;
        let listed = sites.longest_refs().into_iter();
        let listed = listed.filter(|(window, longest_ref)| {
            admitted.contains(window) && is_wanted(*window, *longest_ref)
        });
        let windows: Vec<WindowId> = listed.map(|(window, _)| window).collect();
        let everything = Scope {
            windows: windows.clone(),
            range: 0..u32::MAX,
            class: VariantClass::Snv,
        };
        let known = layer.as_deref_mut();
        selection.prepare(engine, &contigs, &mut sites, known, &[everything])?;
        let mut out = Self {
            samples_without_coverage: selection.without_coverage,
            ..Self::default()
        };
        let mut unreadable = 0_u64;
        let batch = rayon::current_num_threads().saturating_mul(WINDOWS_PER_THREAD);
        for windows in windows.chunks(batch.max(1)) {
            let wanted: HashSet<WindowId> = windows.iter().copied().collect();
            let sites = sites.read_where(|window| wanted.contains(&window))?;
            let annotation = match &mut layer {
                Some(layer) => layer.load_where(|window| wanted.contains(&window))?,
                None => Vec::new(),
            };
            let annotation: HashMap<WindowId, LayerWindow> = annotation.into_iter().collect();
            let parts = windows.par_iter().map(|&window| {
                let sites = sites.window(window)?;
                let input = WindowInput {
                    window,
                    class: VariantClass::Snv,
                    range: &(0..u32::MAX),
                    sites: &sites,
                    annotation: annotation.get(&window),
                };
                let found = selection.select(engine, &contigs, &input)?;
                let is_unreadable = found.counts.as_ref().is_some_and(|c| c.unreadable_summary);
                let mut part = Part {
                    unreadable: u64::from(is_unreadable),
                    ..Part::default()
                };
                part.add(&input, &found)?;
                Ok(part)
            });
            for part in parts.collect::<Result<Vec<Part>, CoreError>>()? {
                unreadable += part.unreadable;
                for (window, uid, genes) in part.selected {
                    out.windows.entry(window).or_default().insert(uid);
                    if !genes.is_empty() {
                        out.genes.entry(uid).or_default().extend(genes);
                    }
                }
                out.unknown.extend(part.unknown);
            }
        }
        if unreadable > 0 {
            warn!(
                "{unreadable} stored window summaries are missing or damaged; their counts were \
                 computed from the genotypes instead, which is slower. `warptile compact` writes \
                 them again"
            );
        }
        Ok(out)
    }

    pub fn contains(&self, uid: &AlleleUid) -> bool {
        let find = |window| self.windows.get(&window)?.get(uid);
        allele_window(uid).map_or_else(
            || self.windows.values().any(|alleles| alleles.contains(uid)),
            |window| find(window).is_some(),
        )
    }

    pub fn is_unknown(&self, uid: &AlleleUid) -> bool {
        self.unknown.contains(uid)
    }

    /// The selected alleles whose genotypes are in `window`.
    pub fn in_window(&self, window: WindowId) -> Option<&BTreeSet<AlleleUid>> {
        self.windows.get(&window)
    }

    /// The selected alleles by window.
    pub const fn by_window(&self) -> &BTreeMap<WindowId, BTreeSet<AlleleUid>> {
        &self.windows
    }

    /// The selected alleles by window, ascending.
    pub fn windows(&self) -> impl Iterator<Item = (WindowId, &BTreeSet<AlleleUid>)> {
        self.windows
            .iter()
            .map(|(window, alleles)| (*window, alleles))
    }

    /// The genes of the annotation for which the expression holds for an allele.
    pub fn genes_of(&self, uid: &AlleleUid) -> &[u32] {
        self.genes.get(uid).map(Vec::as_slice).unwrap_or_default()
    }

    /// Whether the expression holds for an allele and this gene of the annotation.
    pub fn holds_for(&self, uid: &AlleleUid, gene: u32) -> bool {
        self.genes
            .get(uid)
            .is_some_and(|genes| genes.contains(&gene))
    }

    /// Adds to a status how many of the alleles that a command looked at were selected, and for how
    /// many the expression is unknown.
    pub fn describe<'a>(
        &self,
        status: &mut serde_json::Value,
        alleles: impl Iterator<Item = &'a AlleleUid>,
    ) {
        let (mut selected, mut unknown) = (0_u64, 0_u64);
        for uid in alleles {
            selected += u64::from(self.contains(uid));
            unknown += u64::from(self.is_unknown(uid));
        }
        super::describe(status, selected, unknown, self.samples_without_coverage);
    }

    /// All alleles that are selected or for which the expression is unknown.
    pub fn alleles(&self) -> impl Iterator<Item = &AlleleUid> {
        self.windows.values().flatten().chain(&self.unknown)
    }
}

/// Whether alleles of a window can lie in `region`. Shared bases of `REF` and `ALT` can move an allele
/// up by the length of its `REF`.
pub fn touches(region: GwasRegion, window: WindowId, longest_ref: u64) -> bool {
    let range = region.start_0based.map_or(0, u64::from)
        ..region.end_0based_excl.map_or(u64::MAX, u64::from);
    region.contig.is_none_or(|contig| contig == window.contig)
        && window.start_pos_0based() < range.end
        && window.end_pos_0based().saturating_add(longest_ref) > range.start
}

/// Results of one window.
#[derive(Default)]
struct Part {
    selected: Vec<(WindowId, AlleleUid, Vec<u32>)>,
    unknown: Vec<AlleleUid>,
    unreadable: u64,
}

impl Part {
    fn add(&mut self, input: &WindowInput<'_>, found: &WindowSelection) -> Result<(), CoreError> {
        let (selected, unknown) = (&found.selected, &found.unknown);
        let (sites, annotation, listed_in) = (input.sites, input.annotation, input.window);
        if selected.is_empty() && unknown.is_empty() {
            return Ok(());
        }
        let labels = sites.labels()?;
        let located = annotation.map(|a| a.locate(sites)).transpose()?;
        let genes_of = |site: usize, entries: &[usize]| -> Option<Vec<u32>> {
            let at = (*located.as_ref()?.get(site)?)?;
            let row = annotation?.rows.get(at)?.as_ref()?;
            let genes = entries.iter().filter_map(|i| Some(row.get(*i)?.gene));
            Some(genes.collect())
        };
        for found in selected {
            let Some(label) = labels.get(found.site) else {
                continue;
            };
            let uid = materialize_site(label)?.allele_uid;
            // Alleles without a position on a chromosome are kept where they are listed.
            let window = allele_window(&uid).unwrap_or(listed_in);
            let genes = genes_of(found.site, &found.entries).unwrap_or_default();
            self.selected.push((window, uid, genes));
        }
        for label in unknown.iter().filter_map(|site| labels.get(*site)) {
            self.unknown.push(materialize_site(label)?.allele_uid);
        }
        Ok(())
    }
}
