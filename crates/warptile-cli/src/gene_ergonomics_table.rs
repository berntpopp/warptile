//! Single-pass `warptile gene-test` table runner when one or more masks are excluded from
//! `MASK = ALL` omnibus `--gene-p` combinations (`--control-mask` / `--exclude-from-gene-p`, `#76`).

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::sync::Arc;

use rayon::prelude::*;
use warptile_analytics::{
    AnalyticsEngine, GeneAllele, GenePlan, GeneTest, GeneTestOptions, cauchy_combination,
};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError, WindowId};

use crate::cmd_gene_extra::{ExtraGeneData, SummaryExporter};
use crate::gene_priors::{BufferedGeneRow, GeneRowSpool};
use crate::gene_sets::{Pick, Sets, batch_size};
use crate::store_meta::WindowAlleles;

/// Configuration for single-pass gene-test execution when one or more masks are excluded from
/// `MASK = ALL` omnibus `--gene-p` combinations.
pub struct ExcludedTableConfig<'a> {
    pub sets: Sets<'a>,
    pub masks: &'a [&'a str],
    pub excluded_masks: &'a BTreeSet<String>,
    pub export_control_masks: bool,
    pub max_af: &'a [f64],
    pub traits: &'a [String],
    pub case_control: bool,
    pub options: GeneTestOptions,
    pub extra: &'a ExtraGeneData,
}

#[derive(Default)]
struct GatheredAlleles {
    alleles: Vec<(Arc<GeneAllele>, u64)>,
}

/// Runs one contig slice of `gene-test` in a single tile pass while strictly excluding
/// `config.excluded_masks` from `MASK = ALL` (including `P`, `P_SKATO`, `P_SBAT`, `P_GENE`, and
/// `P_STAAR_O`).
///
/// # Errors
/// Propagates tile query, allele label, summary export, and output write errors.
#[allow(clippy::too_many_arguments)]
pub fn run_table_excluding_masks(
    config: &ExcludedTableConfig<'_>,
    engine: &WarptileEngine,
    plan: &GenePlan,
    picks: &[(WindowId, Vec<Pick>)],
    contig_name: impl Fn(WindowId) -> String + Sync,
    allele_labels: Option<&WindowAlleles<'_>>,
    mut exporter: Option<&mut SummaryExporter>,
    mut spool: Option<&mut GeneRowSpool>,
    write: &mut impl FnMut(&str) -> Result<(), CoreError>,
) -> Result<usize, CoreError> {
    let mut last_window = HashMap::new();
    for (id, win_picks) in picks {
        for pick in win_picks {
            last_window.insert(pick.set, *id);
        }
    }
    let highest = config.max_af.iter().copied().fold(0.0, f64::max);
    let export_all_af = exporter.is_some();
    let mut unfinished: BTreeMap<u32, GatheredAlleles> = BTreeMap::new();
    let mut ref_alt_cache: BTreeMap<AlleleUid, (String, String, Option<i32>)> = BTreeMap::new();
    for chunk in picks.chunks(batch_size()) {
        let read = chunk
            .par_iter()
            .map(|(id, win_picks)| {
                let wanted: BTreeSet<AlleleUid> = win_picks.iter().map(|p| p.uid).collect();
                let mut alleles = engine.gene_alleles(plan, *id, &wanted)?;
                if !export_all_af {
                    alleles.retain(|a| a.frequency(plan) <= highest);
                }
                Ok(alleles
                    .into_iter()
                    .map(|a| (a.allele_uid, Arc::new(a)))
                    .collect::<BTreeMap<_, _>>())
            })
            .collect::<Result<Vec<_>, CoreError>>()?;
        if let Some(labels) = allele_labels {
            for (id, _) in chunk {
                for site in labels.labels_of(*id)?.sites()? {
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
        for ((_, win_picks), alleles) in chunk.iter().zip(read) {
            for pick in win_picks {
                if let Some(allele) = alleles.get(&pick.uid) {
                    unfinished
                        .entry(pick.set)
                        .or_default()
                        .alleles
                        .push((Arc::clone(allele), pick.masks));
                }
            }
        }
        let Some((now, _)) = chunk.last() else {
            continue;
        };
        let mut complete: Vec<(WindowId, u32)> = unfinished
            .keys()
            .filter_map(|key| Some((*last_window.get(key).filter(|id| *id <= now)?, *key)))
            .collect();
        complete.sort_unstable();
        let complete: Vec<(WindowId, u32, GatheredAlleles)> = complete
            .into_iter()
            .filter_map(|(id, key)| Some((id, key, unfinished.remove(&key)?)))
            .collect();
        if let Some(spool) = spool.as_deref_mut() {
            let rows: Vec<Vec<BufferedGeneRow>> = complete
                .par_iter()
                .map(|(id, gene, g)| collect_gene_rows(config, plan, &contig_name(*id), *gene, g))
                .collect();
            for group in rows {
                spool.push_batch(group)?;
            }
        } else {
            let lines: Vec<String> = complete
                .par_iter()
                .map(|(id, gene, g)| format_gene_lines(config, plan, &contig_name(*id), *gene, g))
                .collect();
            for text in &lines {
                write(text)?;
            }
        }
        if let Some(exp) = exporter.as_deref_mut() {
            for (id, gene, gathered) in &complete {
                export_gene_sets(
                    config,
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

fn tracks_for(
    extra: &ExtraGeneData,
    gene: u32,
    genotypes: &[&GeneAllele],
) -> Vec<Vec<Option<f64>>> {
    (0..extra.track_names.len())
        .map(|t_idx| {
            genotypes
                .iter()
                .map(|a| {
                    extra
                        .scores
                        .get(&(gene, a.allele_uid))
                        .and_then(|v| v.get(t_idx).copied().flatten())
                })
                .collect()
        })
        .collect()
}

fn export_gene_sets(
    config: &ExcludedTableConfig<'_>,
    plan: &GenePlan,
    chrom: &str,
    gene: u32,
    gathered: &GatheredAlleles,
    ref_alt: &BTreeMap<AlleleUid, (String, String, Option<i32>)>,
    exporter: &mut SummaryExporter,
) -> Result<(), CoreError> {
    let mut alleles: Vec<&(Arc<GeneAllele>, u64)> = gathered.alleles.iter().collect();
    alleles.sort_unstable_by_key(|(a, _)| (a.pos_0based, a.allele_uid));
    let Some((name, id)) = config.sets.name(gene) else {
        return Ok(());
    };
    let genotypes: Vec<&GeneAllele> = alleles.iter().map(|(a, _)| a.as_ref()).collect();
    let labels: Vec<(&str, &str, &str)> = genotypes
        .iter()
        .map(|a| {
            let (r, alt) = ref_alt
                .get(&a.allele_uid)
                .map_or((".", "."), |(r, alt, _)| (r.as_str(), alt.as_str()));
            (chrom, r, alt)
        })
        .collect();
    let svlens: Vec<Option<i32>> = genotypes
        .iter()
        .map(|a| ref_alt.get(&a.allele_uid).and_then(|(_, _, len)| *len))
        .collect();
    let tracks = tracks_for(config.extra, gene, &genotypes);
    for (bit, &mask) in (0_u32..64).zip(config.masks) {
        let is_control = config.excluded_masks.contains(mask);
        if is_control && !config.export_control_masks {
            continue;
        }
        let members: Vec<usize> = alleles
            .iter()
            .enumerate()
            .filter(|(_, (_, m))| m >> bit & 1 == 1)
            .map(|(i, _)| i)
            .collect();
        if members.is_empty() {
            continue;
        }
        for (t_idx, trait_name) in config.traits.iter().enumerate() {
            exporter.write_set(
                plan,
                t_idx,
                &genotypes,
                &members,
                &labels,
                &svlens,
                (name, id, mask, trait_name),
                is_control,
                &tracks,
                &config.options,
            )?;
        }
    }
    Ok(())
}

fn format_place(
    contig: &str,
    name: &str,
    id: &str,
    alleles: &[&(Arc<GeneAllele>, u64)],
) -> Option<String> {
    let (Some((first, _)), Some((last, _))) = (alleles.first(), alleles.last()) else {
        return None;
    };
    Some(format!(
        "{contig}\t{}\t{}\t{name}\t{id}",
        u64::from(first.pos_0based).saturating_add(1),
        u64::from(last.pos_0based).saturating_add(1),
    ))
}

fn format_gene_lines(
    config: &ExcludedTableConfig<'_>,
    plan: &GenePlan,
    chrom: &str,
    gene: u32,
    gathered: &GatheredAlleles,
) -> String {
    let mut text = String::new();
    for row in collect_gene_rows(config, plan, chrom, gene, gathered) {
        text.push_str(&row.line);
        text.push('\n');
    }
    text
}

#[allow(clippy::too_many_lines)]
fn collect_gene_rows(
    config: &ExcludedTableConfig<'_>,
    plan: &GenePlan,
    chrom: &str,
    gene: u32,
    gathered: &GatheredAlleles,
) -> Vec<BufferedGeneRow> {
    let mut alleles: Vec<&(Arc<GeneAllele>, u64)> = gathered.alleles.iter().collect();
    alleles.sort_unstable_by_key(|(a, _)| (a.pos_0based, a.allele_uid));
    let Some((name, id)) = config.sets.name(gene).filter(|_| !alleles.is_empty()) else {
        return Vec::new();
    };
    let gene_id_index = match &config.sets {
        Sets::Genes(header, _) if header.gene(gene).is_some() => Some(gene),
        _ => None,
    };
    let (mut func_bits, mut ctrl_bits) = (0_u64, 0_u64);
    for (bit, &mask) in (0_u32..64).zip(config.masks) {
        if config.excluded_masks.contains(mask) {
            ctrl_bits |= 1_u64 << bit;
        } else {
            func_bits |= 1_u64 << bit;
        }
    }
    let filter_by = |bits: u64| -> Vec<&(Arc<GeneAllele>, u64)> {
        alleles
            .iter()
            .copied()
            .filter(|(_, m)| m & bits != 0)
            .collect()
    };
    let (func_alleles, ctrl_alleles) = (filter_by(func_bits), filter_by(ctrl_bits));
    let func_place = format_place(chrom, name, id, &func_alleles);
    let ctrl_place = format_place(chrom, name, id, &ctrl_alleles);

    let (mut func_members, mut ctrl_members, mut order) = (Vec::new(), Vec::new(), Vec::new());
    for (bit, &mask) in (0_u32..64).zip(config.masks) {
        let is_excl = config.excluded_masks.contains(mask);
        let (pool, target) = if is_excl {
            (&ctrl_alleles, &mut ctrl_members)
        } else {
            (&func_alleles, &mut func_members)
        };
        for &max_af in config.max_af {
            let members: Vec<usize> = pool
                .iter()
                .enumerate()
                .filter(|(_, (a, m))| m >> bit & 1 == 1 && a.frequency(plan) <= max_af)
                .map(|(i, _)| i)
                .collect();
            let slot = target.len();
            target.push(members);
            order.push((mask, max_af, is_excl, slot));
        }
    }

    let func_gt: Vec<&GeneAllele> = func_alleles.iter().map(|(a, _)| a.as_ref()).collect();
    let ctrl_gt: Vec<&GeneAllele> = ctrl_alleles.iter().map(|(a, _)| a.as_ref()).collect();
    let func_tracks = tracks_for(config.extra, gene, &func_gt);
    let ctrl_tracks = tracks_for(config.extra, gene, &ctrl_gt);
    let ctrl_opts = GeneTestOptions {
        sbat: false,
        ..config.options
    };

    let per_trait: Vec<Vec<BufferedGeneRow>> = (0..config.traits.len())
        .into_par_iter()
        .map(|t_idx| {
            let mut rows = Vec::new();
            let Some(trait_name) = config.traits.get(t_idx) else {
                return rows;
            };
            let (func_res, func_sbat) = if func_members.is_empty() || func_gt.is_empty() {
                (vec![GeneTest::default(); func_members.len()], None)
            } else {
                plan.test_sets_with_annotations(
                    t_idx,
                    &func_gt,
                    &func_members,
                    &func_tracks,
                    &config.extra.track_scales,
                    &config.options,
                )
            };
            let (ctrl_res, _) = if ctrl_members.is_empty() || ctrl_gt.is_empty() {
                (vec![GeneTest::default(); ctrl_members.len()], None)
            } else {
                plan.test_sets_with_annotations(
                    t_idx,
                    &ctrl_gt,
                    &ctrl_members,
                    &ctrl_tracks,
                    &config.extra.track_scales,
                    &ctrl_opts,
                )
            };
            for &(mask, max_af, is_excl, slot) in &order {
                let (res_opt, place_opt) = if is_excl {
                    (ctrl_res.get(slot), ctrl_place.as_deref())
                } else {
                    (func_res.get(slot), func_place.as_deref())
                };
                let (Some(res), Some(place)) = (res_opt, place_opt) else {
                    continue;
                };
                if res.alleles == 0 && res.low_call_rate == 0 {
                    continue;
                }
                let mut line = format!("{place}\t{mask}\t{max_af}\t{trait_name}");
                push_result(&mut line, config.case_control, config.options, res);
                rows.push(BufferedGeneRow {
                    line,
                    group: (trait_name.clone(), mask.to_owned(), format!("{max_af}")),
                    gene_id_index,
                    gene_symbol: name.to_owned(),
                    gene_id: id.to_owned(),
                    p_value: res.p,
                });
            }
            let together = |p: fn(&GeneTest) -> Option<f64>| {
                cauchy_combination(func_res.iter().filter_map(p).map(|p| (p, 1.0)))
            };
            let p = together(|r| r.p);
            if func_members.len() > 1
                && p.is_some()
                && let Some(place) = func_place.as_deref()
            {
                let mut line = format!("{place}\tALL\tNA\t{trait_name}");
                line.push_str(&"\tNA".repeat(if config.case_control { 12 } else { 10 }));
                push_number(&mut line, p, true);
                let skat_o = together(|r| r.p_skato);
                if config.options.skat_o {
                    push_number(&mut line, skat_o, true);
                }
                if config.options.sbat {
                    let tests = [
                        together(|r| r.p_burden),
                        together(|r| r.p_acatv),
                        skat_o,
                        func_sbat,
                    ];
                    push_number(&mut line, func_sbat, true);
                    push_number(
                        &mut line,
                        cauchy_combination(tests.into_iter().flatten().map(|v| (v, 1.0))),
                        true,
                    );
                }
                if config.options.staar_o {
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

fn push_result(text: &mut String, case_control: bool, options: GeneTestOptions, result: &GeneTest) {
    let mut counts = vec![result.alleles, result.collapsed, result.low_call_rate];
    counts.extend([result.cases.n, result.cases.carriers]);
    if case_control {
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
    if options.skat_o {
        push_number(text, result.p_skato, true);
    }
    if options.sbat {
        text.push_str("\tNA\tNA");
    }
    if options.staar_o {
        push_number(text, result.p_staar_o, true);
    }
}

fn push_number(text: &mut String, value: Option<f64>, scientific: bool) {
    let _ = match value {
        Some(value) if scientific => write!(text, "\t{value:.6e}"),
        Some(value) => write!(text, "\t{value:.6}"),
        None => write!(text, "\tNA"),
    };
}
