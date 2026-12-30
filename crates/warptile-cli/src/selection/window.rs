//! Evaluation for the alleles of one window.

use std::cell::OnceCell;
use std::collections::{BTreeMap, HashMap};
use std::ops::Range;

use tracing::debug;
use warptile_analytics::{OpenSubjects, allele_window};
use warptile_catalog::{SiteCounts, WarptileEngine};
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot, VariantClass, WindowId};
use warptile_io::{ContigRegistry, SvFormatMetrics};

use super::other_reads::OtherReads;
use super::sv_metrics::SvMetricStore;
use super::{Counted, Selection};
use crate::annotation_layer::LayerWindow;
use crate::annotation_text::TextField;
use crate::filter::{AlleleBounds, Outcomes, SampleCount, SiteValues, StoredCounts};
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

/// Counts of an allele that the sites alone do not decide.
pub(super) struct CountedAllele {
    pub uid: AlleleUid,
    pub counts: Vec<SampleCount>,
    /// Carriers whose reads matter. They are left out if the result does not depend on them, as the
    /// following are.
    pub open: Vec<OpenCall>,
    /// The same for subjects without the allele of whom a capsule can have the line.
    pub open_others: Vec<OpenSubjects>,
    /// Genotypes without the allele whose reads matter but are not known.
    pub unknown: u64,
    /// The same for each test.
    unknown_by_test: Vec<u32>,
}

/// A genotype whose reads matter.
pub(super) struct OpenCall {
    pub test: usize,
    pub case: u16,
    pub subject: GlobalSubjectId,
    pub modality: ModalitySlot,
}

/// Result for a window.
#[derive(Debug, Default)]
pub struct WindowSelection {
    /// Ascending by site.
    pub selected: Vec<Selected>,
    /// Indices of the alleles for which the expression is unknown.
    pub unknown: Vec<usize>,
    /// The stored counts, if the expression needed them.
    pub counts: Option<WindowCounts>,
}

/// Counts over all samples for the alleles of a window, by index.
#[derive(Debug)]
pub struct WindowCounts {
    pub(super) rows: Vec<Option<SiteCounts>>,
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
        let stored = self.stored_counts(engine);
        let unreadable_summary = stored.is_err();
        if let Ok(Some(counts)) = stored {
            return Ok(counts);
        }
        self.counted(engine, unreadable_summary)
    }

    fn stored_counts(&self, engine: &WarptileEngine) -> Result<Option<WindowCounts>, CoreError> {
        let (digest, alleles) = (self.sites.digest(), || self.sites.alleles());
        let stored = engine.window_summary_of(self.window, self.class, digest, alleles);
        if let Err(e) = &stored {
            let start = self.window.start_pos_0based();
            debug!("stored summary of a window at {start}: {e}");
        }
        Ok(stored?.map(|summary| {
            let distinct = summary.distinct();
            let rows = summary.rows().iter().map(|row| {
                let row = usize::try_from(*row).ok()?;
                distinct.get(row).copied()
            });
            WindowCounts {
                rows: rows.collect(),
                unreadable_summary: false,
            }
        }))
    }

    /// Counts genotypes.
    fn counted(
        &self,
        engine: &WarptileEngine,
        unreadable_summary: bool,
    ) -> Result<WindowCounts, CoreError> {
        let sites = self.sites.sites()?;
        // An allele can be stored in another window than its record if that has shared bases.
        let mut wanted: BTreeMap<WindowId, Vec<AlleleUid>> = BTreeMap::new();
        for site in &sites {
            wanted
                .entry(allele_window(&site.allele_uid).unwrap_or(self.window))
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

#[derive(Clone, Copy)]
struct Site<'a> {
    chrom: &'a str,
    label: &'a PendingSite<'a>,
    counts: &'a LazyCounts<'a>,
    index: usize,
    /// By sample test, see [`Groups::excluded`](super::groups::Groups::excluded).
    excluded: &'a [Option<u64>],
    annotation: Option<(&'a LayerWindow, usize)>,
    text_fields: &'a [TextField],
    /// Position of the gene in the row of the annotation.
    entry: Option<usize>,
    /// Carrier-level SV `FORMAT` metrics, if loaded for this filter.
    sv_metrics: Option<&'a SvMetricStore>,
}

/// Hets and homs by index of the allele.
type HetsAndHoms = HashMap<usize, (u64, u64)>;

/// Counts that are read when an expression first asks for them.
struct LazyCounts<'a> {
    engine: &'a WarptileEngine,
    input: &'a WindowInput<'a>,
    /// The stored ones, if there are any.
    stored: OnceCell<Result<Option<WindowCounts>, CoreError>>,
    /// The others.
    read: OnceCell<Result<WindowCounts, CoreError>>,
    /// Counts of the genotypes of `zygosity`.
    zygosity: Option<&'a Counted>,
    labels: &'a [PendingSite<'a>],
    /// Hets and homs of the alleles for which the stored counts do not tell, by index.
    counted: OnceCell<Result<HetsAndHoms, CoreError>>,
}

/// Hets and homs if all carriers have two called copies, as only those count for the equilibrium.
fn diploid_carriers(counts: &SiteCounts) -> Option<(u64, u64)> {
    let [_, hets, homs] = counts.hwe;
    (hets.saturating_add(homs) == counts.carrier_subjects).then_some((hets, homs))
}

impl LazyCounts<'_> {
    /// `None` also stands for an error, which the caller finds in `read` afterwards.
    fn get(&self, site: usize) -> Option<&SiteCounts> {
        let stored = self.stored();
        if let Ok(Some(counts)) = stored {
            return counts.get(site);
        }
        let count = || self.input.counted(self.engine, stored.is_err());
        let read = self.read.get_or_init(count);
        read.as_ref().ok()?.get(site)
    }

    fn stored(&self) -> &Result<Option<WindowCounts>, CoreError> {
        self.stored
            .get_or_init(|| self.input.stored_counts(self.engine))
    }

    /// Zeros also stand for an error, as for [`Self::get`].
    fn hets_and_homs(&self, site: usize) -> (u64, u64) {
        let Some(counts) = self.get(site) else {
            return (0, 0);
        };
        diploid_carriers(counts).unwrap_or_else(|| {
            let counted = self.counted.get_or_init(|| self.count_genotypes());
            let counted = counted.as_ref().ok().and_then(|c| c.get(&site));
            counted.copied().unwrap_or_default()
        })
    }

    fn count_genotypes(&self) -> Result<HetsAndHoms, CoreError> {
        let Some(zygosity) = self.zygosity else {
            return Ok(HashMap::new());
        };
        let unclear = |site: usize| {
            self.get(site)
                .is_some_and(|c| diploid_carriers(c).is_none())
        };
        let sites = self.labels.iter().enumerate().filter(|(i, _)| unclear(*i));
        let sites: Vec<_> = sites.collect();
        let found = count_samples(zygosity, self.engine, self.input, &sites, None)?;
        let found = sites.iter().zip(found).filter_map(|((site, _), counted)| {
            let mut counts = counted.counts.iter().map(|c| u64::from(c.holds));
            Some((*site, (counts.next()?, counts.next()?)))
        });
        Ok(found.collect())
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
            })
    }

    fn hets_and_homs(&self) -> (u64, u64) {
        self.counts.hets_and_homs(self.index)
    }

    fn hwe(&self) -> f64 {
        let known = self.counts.get(self.index).filter(|c| c.hwe != [0; 3]);
        known.map_or(f64::NAN, |c| c.hwe_mid_p)
    }

    fn bounds(&self, test: usize) -> Option<AlleleBounds> {
        let excluded = (*self.excluded.get(test)?)?;
        let counts = self.counts.stored().as_ref().ok()?.as_ref()?;
        let counts = counts.get(self.index)?;
        Some(AlleleBounds::without(excluded, counts.ac, counts.an()))
    }

    fn number(&self, field: usize) -> f32 {
        self.annotation.map_or(f32::NAN, |(window, site)| {
            window.number(field, site, self.entry)
        })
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

    fn symbolic_span(&self) -> Option<u32> {
        self.label.symbolic_span()
    }

    fn sv_metrics(&self) -> &[SvFormatMetrics] {
        let Some(store) = self.sv_metrics.filter(|s| !s.is_empty()) else {
            return &[];
        };
        materialize_site(self.label)
            .ok()
            .map_or(&[], |site| store.get(&site.allele_uid))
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

    /// Evaluates the expression for all alleles of a window. An expression that asks for reads needs
    /// [`Self::prepare`] first.
    ///
    /// # Errors
    /// Returns storage and decoding errors.
    pub fn select(
        &self,
        engine: &WarptileEngine,
        contigs: &ContigRegistry,
        input: &WindowInput<'_>,
    ) -> Result<WindowSelection, CoreError> {
        self.evaluate(engine, contigs, input, None)
    }

    /// Counts the genotypes for the alleles of a window that need this.
    pub(super) fn count(
        &self,
        engine: &WarptileEngine,
        contigs: &ContigRegistry,
        input: &WindowInput<'_>,
        others: Option<&OtherReads>,
    ) -> Result<Vec<CountedAllele>, CoreError> {
        let mut out = Vec::new();
        self.evaluate(engine, contigs, input, Some((&mut out, others)))?;
        Ok(out)
    }

    /// With `counted`, the counts go there and may still be open.
    fn evaluate(
        &self,
        engine: &WarptileEngine,
        contigs: &ContigRegistry,
        input: &WindowInput<'_>,
        counted: Option<(&mut Vec<CountedAllele>, Option<&OtherReads>)>,
    ) -> Result<WindowSelection, CoreError> {
        let mut out = WindowSelection::default();
        let labels = input.sites.labels()?;
        let chrom = contigs.name_or_fallback(input.window.contig);
        let counts = LazyCounts {
            engine,
            input,
            stored: OnceCell::new(),
            read: OnceCell::new(),
            zygosity: self.zygosity.as_ref(),
            labels: &labels,
            counted: OnceCell::new(),
        };
        let located = input.annotation.map(|a| a.locate(input.sites));
        let located = located.transpose()?.unwrap_or_default();
        let site = |index: usize, label| Site {
            chrom: &chrom,
            label,
            counts: &counts,
            index,
            excluded: &self.excluded,
            text_fields: &self.text_fields,
            entry: None,
            annotation: input.annotation.zip(located.get(index).copied().flatten()),
            sv_metrics: self.sv_metrics.as_ref(),
        };
        let mut settle = |site: usize, verdict: Verdict| {
            if verdict.is_true {
                out.selected.push(Selected {
                    site,
                    entries: verdict.selected,
                });
            } else if verdict.is_unknown {
                out.unknown.push(site);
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
            let mut found = match (&self.plan, self.settled.get()) {
                (Some(_), Some(settled)) if counted.is_none() => settled_counts(settled, &open)?,
                (Some(plan), _) => {
                    let others = counted.as_ref().and_then(|(_, others)| *others);
                    let others = others.map(|others| (others, &self.filter));
                    count_samples(plan, engine, input, &open, others)?
                }
                (None, _) => Vec::new(),
            };
            for ((index, label), found) in open.into_iter().zip(&mut found) {
                let site = site(index, label);
                let verdict = self.verdict(&site, Some(&found.counts));
                if found.unknown > 0 && !self.depends_on_unknown(&site, found) {
                    found.unknown = 0;
                }
                if !verdict.is_open {
                    (found.open, found.open_others) = (Vec::new(), Vec::new());
                } else if counted.is_none() {
                    return Err(CoreError::Codec(
                        "the reads that a filter asks for were not prepared".to_owned(),
                    ));
                }
                settle(index, verdict);
            }
            if let Some((counted, _)) = counted {
                *counted = found;
            }
            out.selected.sort_unstable_by_key(|s| s.site);
        }
        counts.counted.into_inner().transpose()?;
        out.counts = match counts.read.into_inner() {
            Some(counted) => Some(counted?),
            // An unreadable summary would have been replaced if it were needed.
            None => counts.stored.into_inner().and_then(Result::ok).flatten(),
        };
        Ok(out)
    }
}

impl Selection {
    /// Whether the result could be another one if the reads that are not known were.
    fn depends_on_unknown(&self, site: &Site<'_>, found: &CountedAllele) -> bool {
        let counts = found.counts.iter().zip(&found.unknown_by_test);
        let counts = counts.map(|(count, unknown)| SampleCount {
            open: count.open.saturating_add(*unknown),
            ..*count
        });
        self.verdict(site, Some(&counts.collect::<Vec<_>>()))
            .is_open
    }
}

#[path = "window_counts.rs"]
mod counts;
pub(super) use counts::count_samples;
use counts::settled_counts;
