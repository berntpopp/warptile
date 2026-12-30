//! Tabular TSV formatting and per-gene test execution for `warptile gene-test`.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::sync::Arc;

use rayon::prelude::*;
use warptile_analytics::{
    AnalyticsEngine, GeneAllele, GenePlan, GeneTest, GeneTestOptions, cauchy_combination,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, WindowId};

use super::Gathered;
use crate::cmd_gene_extra::{ExtraGeneData, SummaryExporter};
use crate::gene_priors::{BufferedGeneRow, GeneRowSpool};
use crate::gene_sets::{Pick, Sets, batch_size};

pub(super) struct Table<'a> {
    pub(super) sets: Sets<'a>,
    pub(super) masks: &'a [&'a str],
    pub(super) max_af: &'a [f64],
    pub(super) traits: &'a [String],
    pub(super) case_control: bool,
    pub(super) options: GeneTestOptions,
    pub(super) extra: &'a ExtraGeneData,
    pub(super) with_priors: bool,
}

impl Table<'_> {
    pub(super) fn header(&self) -> String {
        let start = if self.case_control {
            "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tMAX_AF\tTRAIT\tALLELES\tCOLLAPSED\t\
             LOW_CALL_RATE\tN_CASES\tCARRIERS_CASES\tN_CONTROLS\tCARRIERS_CONTROLS\tBETA\tSE\t\
             P_BURDEN\tP_SKAT\tP_ACATV\tP"
        } else {
            "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tMAX_AF\tTRAIT\tALLELES\tCOLLAPSED\t\
             LOW_CALL_RATE\tN\tCARRIERS\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP"
        };
        let more = match (self.options.skat_o, self.options.sbat) {
            (_, true) => "\tP_SKATO\tP_SBAT\tP_GENE",
            (true, false) => "\tP_SKATO",
            (false, false) => "",
        };
        let staar = if self.options.staar_o {
            "\tP_STAAR_O"
        } else {
            ""
        };
        let priors = if self.with_priors {
            "\tPRIOR_W\tQ_BH\tQ_WBH"
        } else {
            ""
        };
        format!("{start}{more}{staar}{priors}\n")
    }

    /// Reads the genotypes window by window and tests each gene after its last window, so that only
    /// unfinished genes are held. All windows are on one contig. Returns the number of genes.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn run(
        &self,
        engine: &WarptileEngine,
        plan: &GenePlan,
        picks: &[(WindowId, Vec<Pick>)],
        contig_name: impl Fn(WindowId) -> String + Sync,
        allele_labels: Option<&crate::store_meta::WindowAlleles<'_>>,
        mut exporter: Option<&mut SummaryExporter>,
        mut spool: Option<&mut GeneRowSpool>,
        write: &mut impl FnMut(&str) -> Result<(), CoreError>,
    ) -> Result<usize, CoreError> {
        let mut last_window = HashMap::new();
        for (id, picks) in picks {
            for pick in picks {
                last_window.insert(pick.set, *id);
            }
        }
        let highest = self.max_af.iter().copied().fold(0.0, f64::max);
        let export_all_af = exporter.is_some();
        let mut unfinished: BTreeMap<_, Gathered> = BTreeMap::new();
        let mut ref_alt_cache: BTreeMap<AlleleUid, (String, String, Option<i32>)> = BTreeMap::new();
        for picks in picks.chunks(batch_size()) {
            let read = picks
                .par_iter()
                .map(|(id, picks)| {
                    let wanted: BTreeSet<AlleleUid> = picks.iter().map(|p| p.uid).collect();
                    let mut alleles = engine.gene_alleles(plan, *id, &wanted)?;
                    if !export_all_af {
                        alleles.retain(|a| a.frequency(plan) <= highest);
                    }
                    let alleles = alleles.into_iter().map(|a| (a.allele_uid, Arc::new(a)));
                    Ok(alleles.collect::<BTreeMap<_, _>>())
                })
                .collect::<Result<Vec<_>, CoreError>>()?;
            if let Some(labels) = allele_labels {
                for (id, _) in picks {
                    let block = labels.labels_of(*id)?;
                    for site in block.sites()? {
                        ref_alt_cache.entry(site.allele_uid).or_insert_with(|| {
                            (
                                String::from_utf8_lossy(&site.ref_bases).into_owned(),
                                String::from_utf8_lossy(&site.alt_bases).into_owned(),
                                site.svlen,
                            )
                        });
                    }
                }
            }
            for ((_, picks), alleles) in picks.iter().zip(read) {
                for pick in picks {
                    let gene = unfinished.entry(pick.set).or_default();
                    if let Some(allele) = alleles.get(&pick.uid) {
                        gene.alleles.push((Arc::clone(allele), pick.masks));
                    }
                }
            }
            let Some((now, _)) = picks.last() else {
                continue;
            };
            let mut complete: Vec<_> = Vec::new();
            for key in unfinished.keys() {
                if let Some(id) = last_window.get(key).filter(|id| *id <= now) {
                    complete.push((*id, *key));
                }
            }
            complete.sort_unstable();
            let complete: Vec<(WindowId, u32, Gathered)> = complete
                .into_iter()
                .filter_map(|(id, key)| Some((id, key, unfinished.remove(&key)?)))
                .collect();
            if let Some(spool) = spool.as_deref_mut() {
                let rows: Vec<Vec<BufferedGeneRow>> = complete
                    .par_iter()
                    .map(|(id, gene, gathered)| {
                        self.rows_buffered(plan, &contig_name(*id), *gene, gathered)
                    })
                    .collect();
                for group in rows {
                    spool.push_batch(group)?;
                }
            } else {
                let lines: Vec<String> = complete
                    .par_iter()
                    .map(|(id, gene, gathered)| {
                        self.lines(plan, &contig_name(*id), *gene, gathered)
                    })
                    .collect();
                for text in &lines {
                    write(text)?;
                }
            }
            if let Some(exp) = exporter.as_deref_mut() {
                for (id, gene, gathered) in &complete {
                    self.export_gene(
                        plan,
                        &contig_name(*id),
                        *gene,
                        gathered,
                        &ref_alt_cache,
                        exp,
                    )?;
                }
            }
        }
        Ok(last_window.len())
    }

    fn tracks_for(&self, gene: u32, genotypes: &[&GeneAllele]) -> Vec<Vec<Option<f64>>> {
        let n_tracks = self.extra.track_names.len();
        if n_tracks == 0 {
            return Vec::new();
        }
        (0..n_tracks)
            .map(|t_idx| {
                genotypes
                    .iter()
                    .map(|a| {
                        self.extra
                            .scores
                            .get(&(gene, a.allele_uid))
                            .and_then(|v| v.get(t_idx).copied().flatten())
                    })
                    .collect()
            })
            .collect()
    }

    fn export_gene(
        &self,
        plan: &GenePlan,
        contig: &str,
        gene: u32,
        gathered: &Gathered,
        ref_alt: &BTreeMap<AlleleUid, (String, String, Option<i32>)>,
        exporter: &mut SummaryExporter,
    ) -> Result<(), CoreError> {
        let mut alleles = gathered.alleles.iter().collect::<Vec<_>>();
        alleles.sort_unstable_by_key(|(a, _)| (a.pos_0based, a.allele_uid));
        let Some((name, id)) = self.sets.name(gene) else {
            return Ok(());
        };
        let genotypes: Vec<&GeneAllele> = alleles.iter().map(|(a, _)| a.as_ref()).collect();
        let labels: Vec<(&str, &str, &str)> = genotypes
            .iter()
            .map(|a| {
                let (r, alt) = ref_alt
                    .get(&a.allele_uid)
                    .map_or((".", "."), |(r, alt, _)| (r.as_str(), alt.as_str()));
                (contig, r, alt)
            })
            .collect();
        let svlens: Vec<Option<i32>> = genotypes
            .iter()
            .map(|a| ref_alt.get(&a.allele_uid).and_then(|(_, _, len)| *len))
            .collect();
        let tracks = self.tracks_for(gene, &genotypes);
        // Do NOT filter exported summary variants by small-cohort `--max-af` (`#35 Part B M10`):
        // pooled meta-AF filtering happens in `warptile meta-gene`.
        for (bit, mask) in (0_u32..).zip(self.masks) {
            let members: Vec<usize> = alleles
                .iter()
                .enumerate()
                .filter(|(_, (_, masks))| masks >> bit & 1 == 1)
                .map(|(i, _)| i)
                .collect();
            if members.is_empty() {
                continue;
            }
            for (t_idx, trait_name) in self.traits.iter().enumerate() {
                exporter.write_set(
                    plan,
                    t_idx,
                    &genotypes,
                    &members,
                    &labels,
                    &svlens,
                    (name, id, mask, trait_name),
                    false,
                    &tracks,
                    &self.options,
                )?;
            }
        }
        Ok(())
    }

    fn rows_buffered(
        &self,
        plan: &GenePlan,
        contig: &str,
        gene: u32,
        gathered: &Gathered,
    ) -> Vec<BufferedGeneRow> {
        let mut alleles = gathered.alleles.iter().collect::<Vec<_>>();
        alleles.sort_unstable_by_key(|(a, _)| (a.pos_0based, a.allele_uid));
        let (Some((first, _)), Some((last, _))) = (alleles.first(), alleles.last()) else {
            return Vec::new();
        };
        let Some((name, id)) = self.sets.name(gene) else {
            return Vec::new();
        };
        let gene_id_index = match &self.sets {
            Sets::Genes(header, _) if header.gene(gene).is_some() => Some(gene),
            _ => None,
        };
        let place = format!(
            "{contig}\t{}\t{}\t{}\t{id}",
            u64::from(first.pos_0based).saturating_add(1),
            u64::from(last.pos_0based).saturating_add(1),
            name,
        );
        let mut sets = Vec::new();
        for (bit, mask) in (0_u32..).zip(self.masks) {
            for &max_af in self.max_af {
                let members = alleles.iter().enumerate().filter(|(_, (allele, masks))| {
                    masks >> bit & 1 == 1 && allele.frequency(plan) <= max_af
                });
                sets.push((mask, max_af, members.map(|(i, _)| i).collect::<Vec<_>>()));
            }
        }
        let genotypes: Vec<&GeneAllele> = alleles.iter().map(|(a, _)| a.as_ref()).collect();
        let members: Vec<Vec<usize>> = sets.iter().map(|s| s.2.clone()).collect();
        let tracks = self.tracks_for(gene, &genotypes);
        let per_trait: Vec<Vec<BufferedGeneRow>> = (0..self.traits.len())
            .into_par_iter()
            .map(|i| {
                let mut rows = Vec::new();
                let Some(trait_name) = self.traits.get(i) else {
                    return rows;
                };
                let (results, sbat) = plan.test_sets_with_annotations(
                    i,
                    &genotypes,
                    &members,
                    &tracks,
                    &self.extra.track_scales,
                    &self.options,
                );
                for ((mask, max_af, _), result) in sets.iter().zip(&results) {
                    if result.alleles == 0 && result.low_call_rate == 0 {
                        continue;
                    }
                    let mut line = format!("{place}\t{mask}\t{max_af}\t{trait_name}");
                    self.push_result(&mut line, result);
                    rows.push(BufferedGeneRow {
                        line,
                        group: (trait_name.clone(), (**mask).to_owned(), format!("{max_af}")),
                        gene_id_index,
                        gene_symbol: name.to_owned(),
                        gene_id: id.to_owned(),
                        p_value: result.p,
                    });
                }
                let together = |p: fn(&GeneTest) -> Option<f64>| {
                    cauchy_combination(results.iter().filter_map(p).map(|p| (p, 1.0)))
                };
                let p = together(|r| r.p);
                if sets.len() > 1 && p.is_some() {
                    let mut line = format!("{place}\tALL\tNA\t{trait_name}");
                    let blank = if self.case_control { 12 } else { 10 };
                    line.push_str(&"\tNA".repeat(blank));
                    push_number(&mut line, p, true);
                    let skat_o = together(|r| r.p_skato);
                    if self.options.skat_o {
                        push_number(&mut line, skat_o, true);
                    }
                    if self.options.sbat {
                        let burden = together(|r| r.p_burden);
                        let tests = [burden, together(|r| r.p_acatv), skat_o, sbat];
                        let tests = tests.into_iter().flatten().map(|p| (p, 1.0));
                        push_number(&mut line, sbat, true);
                        push_number(&mut line, cauchy_combination(tests), true);
                    }
                    if self.options.staar_o {
                        push_number(&mut line, together(|r| r.p_staar_o), true);
                    }
                    rows.push(BufferedGeneRow {
                        line,
                        group: (trait_name.clone(), "ALL".to_owned(), "NA".to_owned()),
                        gene_id_index,
                        gene_symbol: name.to_owned(),
                        gene_id: id.to_owned(),
                        p_value: p,
                    });
                }
                rows
            })
            .collect();
        per_trait.into_iter().flatten().collect()
    }

    fn lines(&self, plan: &GenePlan, contig: &str, gene: u32, gathered: &Gathered) -> String {
        let mut text = String::new();
        for row in self.rows_buffered(plan, contig, gene, gathered) {
            text.push_str(&row.line);
            text.push('\n');
        }
        text
    }

    fn push_result(&self, text: &mut String, result: &GeneTest) {
        let mut counts = vec![result.alleles, result.collapsed, result.low_call_rate];
        counts.extend([result.cases.n, result.cases.carriers]);
        if self.case_control {
            counts.extend([result.controls.n, result.controls.carriers]);
        }
        for count in counts {
            let _ = write!(text, "\t{count}");
        }
        push_number(text, result.beta, false);
        push_number(text, result.se, false);
        for p in [result.p_burden, result.p_skat, result.p_acatv, result.p] {
            push_number(text, p, true);
        }
        if self.options.skat_o {
            push_number(text, result.p_skato, true);
        }
        if self.options.sbat {
            text.push_str("\tNA\tNA");
        }
        if self.options.staar_o {
            push_number(text, result.p_staar_o, true);
        }
    }
}

fn push_number(text: &mut String, value: Option<f64>, scientific: bool) {
    let _ = match value {
        Some(value) if scientific => write!(text, "\t{value:.6e}"),
        Some(value) => write!(text, "\t{value:.6}"),
        None => write!(text, "\tNA"),
    };
}
