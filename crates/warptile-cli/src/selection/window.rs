//! Evaluation for the alleles of one window.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::ops::Range;

use tracing::debug;
use warptile_catalog::{SiteCounts, WarptileEngine, allele_linear_locus};
use warptile_core::{AlleleUid, CoreError, VariantClass, WindowId};
use warptile_io::ContigRegistry;

use super::Selection;
use crate::annotation_layer::LayerWindow;
use crate::annotation_text::TextField;
use crate::filter::{Outcomes, SampleCount, SiteValues, StoredCounts};
use crate::store_meta_v2::{PendingSite, materialize_site};
use crate::store_sites::SiteBlock;

/// An allele for which the expression holds.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Selected {
    /// Index of the allele in the window.
    pub site: usize,
    /// Indices of the entries of its annotation for which it holds.
    pub entries: Vec<usize>,
}

/// What is known about a window without its genotypes.
#[derive(Clone, Copy)]
pub struct WindowInput<'a> {
    pub window: WindowId,
    pub class: VariantClass,
    /// 0-based positions to look at.
    pub range: &'a Range<u32>,
    pub sites: &'a SiteBlock,
    /// Annotation of the window, if there is any.
    pub annotation: Option<&'a LayerWindow>,
}

/// Result for a window.
#[derive(Debug, Default)]
pub struct WindowSelection {
    /// Ascending by site.
    pub selected: Vec<Selected>,
    /// Alleles for which the expression is unknown.
    pub unknown: u64,
    /// The stored counts, if the expression needed them.
    pub counts: Option<WindowCounts>,
}

/// Counts over all samples for the alleles of a window, by index.
#[derive(Debug)]
pub struct WindowCounts {
    rows: Vec<Option<SiteCounts>>,
    pub unreadable_summary: bool,
}

impl WindowCounts {
    pub fn get(&self, site: usize) -> Option<&SiteCounts> {
        self.rows.get(site)?.as_ref()
    }
}

impl WindowInput<'_> {
    /// Reads the stored counts, or counts genotypes if they do not cover the sites.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn counts(&self, engine: &WarptileEngine) -> Result<WindowCounts, CoreError> {
        let stored = engine.window_summary(self.window, self.class);
        let unreadable_summary = stored.is_err();
        if let Err(e) = &stored {
            let start = self.window.start_pos_0based();
            debug!("stored summary of a window at {start}: {e}");
        }
        if let Ok(Some(summary)) = stored
            && summary.covers(self.sites.digest())
        {
            let distinct = summary.distinct();
            let rows = summary.rows().iter().map(|row| {
                let row = usize::try_from(*row).ok()?;
                distinct.get(row).copied()
            });
            return Ok(WindowCounts {
                rows: rows.collect(),
                unreadable_summary,
            });
        }
        let sites = self.sites.sites()?;
        // An allele can be stored in another window than its record if that has shared bases.
        let mut wanted: BTreeMap<WindowId, Vec<AlleleUid>> = BTreeMap::new();
        for site in &sites {
            wanted
                .entry(own_window(&site.allele_uid).unwrap_or(self.window))
                .or_default()
                .push(site.allele_uid);
        }
        let mut counts: HashMap<AlleleUid, SiteCounts> = HashMap::with_capacity(sites.len());
        for (window, alleles) in wanted {
            let everywhere = 0..u32::MAX;
            for row in engine.query_window_summary(window, &everywhere, self.class, &alleles)? {
                counts.insert(row.allele_uid, row.site_counts());
            }
        }
        Ok(WindowCounts {
            rows: sites
                .iter()
                .map(|s| counts.get(&s.allele_uid).copied())
                .collect(),
            unreadable_summary,
        })
    }
}

/// Window in which the genotypes of an allele are.
fn own_window(uid: &AlleleUid) -> Option<WindowId> {
    let (contig, pos, _) = allele_linear_locus(uid)?;
    Some(WindowId::from_linear_pos(contig, pos).0)
}

#[derive(Clone, Copy)]
struct Site<'a> {
    chrom: &'a str,
    label: &'a PendingSite<'a>,
    counts: &'a LazyCounts<'a>,
    index: usize,
    annotation: Option<(&'a LayerWindow, usize)>,
    text_fields: &'a [TextField],
    /// Position of the gene in the row of the annotation.
    entry: Option<usize>,
}

/// Counts that are read when an expression first asks for them.
struct LazyCounts<'a> {
    engine: &'a WarptileEngine,
    input: &'a WindowInput<'a>,
    read: OnceCell<Result<WindowCounts, CoreError>>,
}

impl LazyCounts<'_> {
    /// `None` also stands for an error, which the caller finds in `read` afterwards.
    fn get(&self, site: usize) -> Option<&SiteCounts> {
        let read = self.read.get_or_init(|| self.input.counts(self.engine));
        read.as_ref().ok()?.get(site)
    }
}

impl SiteValues for Site<'_> {
    fn chrom(&self) -> &str {
        self.chrom
    }

    fn pos(&self) -> u32 {
        self.label.pos_0based.saturating_add(1)
    }

    fn reference(&self) -> &str {
        std::str::from_utf8(self.label.ref_bases).unwrap_or_default()
    }

    fn alternate(&self) -> &str {
        std::str::from_utf8(self.label.alt_bases).unwrap_or_default()
    }

    fn counts(&self) -> StoredCounts {
        self.counts
            .get(self.index)
            .map_or_else(StoredCounts::default, |c| StoredCounts {
                ac: c.ac,
                an: c.an(),
                carriers: c.carrier_subjects,
                hets: c.carrier_subjects.saturating_sub(c.hom_alt_subjects),
                homs: c.hom_alt_subjects,
            })
    }

    fn hwe(&self) -> f64 {
        let known = self.counts.get(self.index).filter(|c| c.hwe != [0; 3]);
        known.map_or(f64::NAN, |c| c.hwe_mid_p)
    }

    fn number(&self, field: usize) -> f32 {
        let value = self
            .annotation
            .and_then(|(window, site)| window.values.get(field)?.get(site).copied());
        value.unwrap_or(f32::NAN)
    }

    fn texts(&self, field: usize) -> Vec<&str> {
        let Some((window, site)) = self.annotation else {
            return Vec::new();
        };
        let dictionary = window.text.dictionary(self.text_fields, field);
        let indices = window.text.indices(field, site, self.entry);
        let values = indices.map(|i| dictionary.get(usize::try_from(i).ok()?));
        values.flatten().map(|value| &**value).collect()
    }
}

/// Truth for an allele from the truths for its genes.
struct Verdict {
    selected: Vec<usize>,
    /// Holds for at least one gene; there may be no entries.
    is_true: bool,
    is_unknown: bool,
    /// Genotypes can change the result.
    is_open: bool,
}

impl Selection {
    fn verdict(&self, site: &Site<'_>, counts: Option<&[SampleCount]>) -> Verdict {
        let row = site
            .annotation
            .and_then(|(window, index)| window.rows.get(index)?.as_ref());
        let entries = row.map(Vec::as_slice).unwrap_or_default();
        let mut out = Verdict {
            selected: Vec::new(),
            is_true: false,
            is_unknown: false,
            is_open: false,
        };
        let mut add = |entry: Option<usize>, truth: Outcomes| {
            if truth.is_true() {
                out.is_true = true;
                out.selected.extend(entry);
            } else if !truth.is_decided() {
                out.is_open = true;
            } else if truth == Outcomes::UNKNOWN {
                out.is_unknown = true;
            }
        };
        if entries.is_empty() {
            add(None, self.filter.evaluate(site, None, counts));
        }
        for (index, entry) in entries.iter().enumerate() {
            let gene = Some((entry.gene, entry.effect));
            let site = Site {
                entry: Some(index),
                ..*site
            };
            add(Some(index), self.filter.evaluate(&site, gene, counts));
        }
        out
    }

    /// Evaluates the expression for all alleles of a window.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn select(
        &self,
        engine: &WarptileEngine,
        contigs: &ContigRegistry,
        input: &WindowInput<'_>,
    ) -> Result<WindowSelection, CoreError> {
        let mut out = WindowSelection::default();
        let labels = input.sites.labels()?;
        let chrom = contigs.name_or_fallback(input.window.contig);
        let counts = LazyCounts {
            engine,
            input,
            read: OnceCell::new(),
        };
        let located = input.annotation.map(|a| a.locate(input.sites));
        let located = located.transpose()?.unwrap_or_default();
        let site = |index: usize, label| Site {
            chrom: &chrom,
            label,
            counts: &counts,
            index,
            text_fields: &self.text_fields,
            entry: None,
            annotation: input.annotation.zip(located.get(index).copied().flatten()),
        };
        let mut settle = |site: usize, verdict: Verdict| {
            if verdict.is_true {
                out.selected.push(Selected {
                    site,
                    entries: verdict.selected,
                });
            } else {
                out.unknown += u64::from(verdict.is_unknown);
            }
        };
        let mut open: Vec<(usize, &PendingSite<'_>)> = Vec::new();
        let here = labels.iter().enumerate();
        for (index, label) in here.filter(|(_, l)| input.range.contains(&l.pos_0based)) {
            let verdict = self.verdict(&site(index, label), None);
            if verdict.is_open {
                open.push((index, label));
            } else {
                settle(index, verdict);
            }
        }
        if !open.is_empty() {
            let found = self.genotypes(engine, input, &open)?;
            for ((index, label), counts) in open.into_iter().zip(&found) {
                settle(index, self.verdict(&site(index, label), Some(counts)));
            }
            out.selected.sort_unstable_by_key(|s| s.site);
        }
        out.counts = counts.read.into_inner().transpose()?;
        Ok(out)
    }

    /// Counts the samples that each condition asks for, for some alleles of a window.
    fn genotypes(
        &self,
        engine: &WarptileEngine,
        input: &WindowInput<'_>,
        open: &[(usize, &PendingSite<'_>)],
    ) -> Result<Vec<Vec<SampleCount>>, CoreError> {
        let Some((plan, tests)) = &self.plan else {
            return Ok(vec![Vec::new(); open.len()]);
        };
        let uids = open
            .iter()
            .map(|(_, label)| materialize_site(label).map(|site| site.allele_uid));
        let uids: Vec<AlleleUid> = uids.collect::<Result<_, _>>()?;
        let mut wanted: BTreeMap<WindowId, BTreeSet<AlleleUid>> = BTreeMap::new();
        for uid in &uids {
            let window = own_window(uid).unwrap_or(input.window);
            wanted.entry(window).or_default().insert(*uid);
        }
        let mut found: HashMap<AlleleUid, Vec<SampleCount>> = HashMap::with_capacity(uids.len());
        for (window, alleles) in wanted {
            for row in engine.group_genotypes(plan, window, &alleles, tests, input.class)? {
                let counts = row.counts.iter().map(|c| SampleCount {
                    holds: c.count,
                    with_locus: c.with_copy,
                });
                found.insert(row.allele_uid, counts.collect());
            }
        }
        let counts = uids.iter().map(|uid| {
            found.get(uid).cloned().ok_or_else(|| {
                CoreError::NotFound(
                    "the filter asks for genotypes of an allele without a position on a chromosome"
                        .to_owned(),
                )
            })
        });
        counts.collect()
    }
}
