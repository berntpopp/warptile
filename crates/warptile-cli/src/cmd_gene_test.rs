//! `warptile gene-test`: tests of all rare alleles of a gene together.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::Write as _;
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use serde_json::json;
use warptile_catalog::{
    GeneAllele, GenePlan, GeneTest, GeneTestOptions, GwasRegion, WarptileEngine,
    cauchy_combination, relatives_memory_budget,
};
use warptile_core::{AlleleUid, ContigId, CoreError, ModalitySlot, WindowId};

use crate::args_analytics::GeneTestArgs;
use crate::cmd_analytics::{finish, region, set};
use crate::cmd_gene_extra::{ExtraGeneData, SummaryExporter, peak_rss_mib};
use crate::cmd_read::apply_min_gq;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::dosage_use::warn_if_unused;
use crate::gene_alleles::TestedAlleles;
use crate::gene_sets::{Pick, Sets, batch_size};
use crate::gwas_models::Described;
use crate::loco_traits::LocoTraits;
use crate::output::OutputFile;
use crate::selection::{describe_rejected, reject_genotypes};
use crate::traits::Traits;

/// Genotypes read so far of a gene.
#[derive(Default)]
struct Gathered {
    alleles: Vec<(Arc<GeneAllele>, u64)>,
}

/// Executes `warptile gene-test`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] on unknown contigs, genes and annotations, [`CoreError::Codec`] on
/// malformed masks and traits, or propagates query and write errors.
pub async fn run_gene_test(args: &GeneTestArgs) -> Result<serde_json::Value, CoreError> {
    let started = Instant::now();
    let mut options = options(args)?;
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.traits.min_gq.as_deref())?;
    warn_about_basis(&engine, args.traits.min_gq.is_some());
    warn_if_unused(&meta, "gene-test counts")?;
    let modality = args.modality.map(ModalitySlot::from);
    let groups = &args.filter.group;
    let mut traits = Traits::load(&args.traits, groups, &engine, &mut meta, modality)?;
    let region = region((&args.contig, None, None), &meta)?;
    let call_filter = setup_call_filter(args, region, &mut engine, &mut meta)?;
    let tested = traits.tested(&args.traits, modality);
    let alleles = TestedAlleles::find(args, region, &tested, &engine, &mut meta)?;
    // Auto-enable STAAR-O when scored BED enhancer masks are provided (`#35 Part B M5`).
    if alleles.extra.has_bed_scores && !options.recessive_compound_het {
        options.staar_o = true;
    }
    let names: Vec<&str> = alleles.masks.iter().map(String::as_str).collect();
    let depth = traits.depth_filter(&args.traits, &engine, &meta, modality)?;
    let loco = LocoTraits::new(&engine, &args.loco, &traits, modality, depth.as_ref())?;
    if let Some(f) = call_filter.filter(|_| args.loco.loco) {
        f.reset_for_region(&mut engine, region)?;
    }
    let relatives_budget = relatives_memory_budget();
    let mut first: Option<Described> = None;
    let mut plan = |contig: Option<ContigId>| {
        build_gene_plan(
            &engine,
            &traits,
            &loco,
            modality,
            depth.as_ref(),
            relatives_budget,
            contig,
            &mut first,
        )
    };

    let table = Table {
        sets: alleles.sets()?,
        masks: &names,
        max_af: &args.max_af,
        traits: &traits.names,
        case_control: args.traits.case_control,
        options,
        extra: &alleles.extra,
    };
    let mut exporter = args
        .export_summary
        .as_deref()
        .map(|prefix| {
            SummaryExporter::create(
                prefix,
                &alleles.extra.track_names,
                &alleles.extra.track_scales,
                args.export_min_mac,
            )
        })
        .transpose()?;
    let allele_labels = if exporter.is_some() {
        meta.region_sites()?;
        Some(meta.window_alleles()?)
    } else {
        None
    };
    let tested_sets = run_gene_table(
        args,
        region,
        &engine,
        &meta,
        &table,
        &alleles.picks,
        allele_labels.as_ref(),
        exporter.as_mut(),
        &mut plan,
    )?;
    let exported_summary = exporter.map(SummaryExporter::commit).transpose()?;
    let loco_desc = loco.describe();
    if let Some((relatives, constant)) = first {
        if let Some(relatives) = relatives {
            traits.report_relatives(&relatives);
        }
        traits.report_constant(&constant);
    }
    Ok(finalize_gene_test_result(
        args,
        &engine,
        &traits,
        &alleles,
        &names,
        options,
        tested_sets,
        region,
        exported_summary,
        loco_desc,
        started,
    ))
}

#[allow(clippy::too_many_arguments)]
fn run_gene_table(
    args: &GeneTestArgs,
    region: GwasRegion,
    engine: &WarptileEngine,
    meta: &crate::store_meta::StoreMeta,
    table: &Table<'_>,
    all_picks: &[(WindowId, Vec<Pick>)],
    allele_labels: Option<&crate::store_meta::WindowAlleles>,
    mut exporter: Option<&mut SummaryExporter>,
    plan: &mut impl FnMut(Option<ContigId>) -> Result<GenePlan, CoreError>,
) -> Result<usize, CoreError> {
    let mut file = OutputFile::create(&args.out)?;
    let mut write = |text: &str| {
        file.write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", args.out.display())))
    };
    write(&table.header())?;
    let name = |id: WindowId| meta.contigs.name_or_fallback(id.contig);
    let one = if args.loco.loco {
        None
    } else {
        Some(plan(None)?)
    };
    if let Some(exp) = exporter.as_deref_mut() {
        let meta_plan = if one.is_none() {
            Some(plan(region.contig)?)
        } else {
            None
        };
        if let Some(p) = one.as_ref().or(meta_plan.as_ref()) {
            exp.write_trait_metadata(engine, p, table.traits, region.contig, &meta.contigs)?;
        }
    }
    let mut tested_sets = 0_usize;
    for picks in all_picks.chunk_by(|a, b| a.0.contig == b.0.contig) {
        let contig = picks.first().map(|(id, _)| id.contig);
        let of_contig = if one.is_none() {
            Some(plan(contig)?)
        } else {
            None
        };
        if let Some(plan) = one.as_ref().or(of_contig.as_ref()) {
            let sets = table.run(
                engine,
                plan,
                picks,
                name,
                allele_labels,
                exporter.as_deref_mut(),
                &mut write,
            )?;
            tested_sets = tested_sets.saturating_add(sets);
        }
    }
    file.commit()?;
    Ok(tested_sets)
}

#[allow(clippy::too_many_arguments)]
fn finalize_gene_test_result(
    args: &GeneTestArgs,
    engine: &WarptileEngine,
    traits: &Traits,
    alleles: &TestedAlleles,
    names: &[&str],
    options: GeneTestOptions,
    tested_sets: usize,
    region: GwasRegion,
    exported_summary: Option<(String, String, usize)>,
    loco_desc: Option<serde_json::Value>,
    started: Instant,
) -> serde_json::Value {
    let kind = match (&args.regions, &args.set_list) {
        (Some(_), _) => "regions",
        (None, Some(_)) => "sets",
        (None, None) => "genes",
    };
    let mut result = json!({
        kind: tested_sets,
        "masks": names,
        "alleles_in_masks": alleles.picks.iter().map(|(_, p)| p.len()).sum::<usize>(),
        "options": options,
        "out": args.out.display().to_string(),
    });
    if let Some(rss_mib) = peak_rss_mib() {
        set(&mut result, "peak_rss_mib", json!(rss_mib));
    }
    if let Some((sum_path, cov_path, blocks)) = exported_summary {
        set(
            &mut result,
            "export_summary",
            json!({
                "sumstats": sum_path,
                "covariance": cov_path,
                "blocks": blocks,
            }),
        );
    }
    if let Some(loco) = loco_desc {
        set(&mut result, "loco", loco);
    }
    describe_rejected(&mut result, engine);
    traits.describe(&mut result);
    alleles.describe(&mut result, region);
    state_basis(engine, &mut result);
    finish(result, started, engine.range_fetch_stats())
}

#[allow(clippy::too_many_arguments)]
fn build_gene_plan(
    engine: &WarptileEngine,
    traits: &Traits,
    loco: &LocoTraits<'_>,
    modality: Option<ModalitySlot>,
    depth: Option<&warptile_catalog::DepthFilter>,
    relatives_budget: u64,
    contig: Option<ContigId>,
    first: &mut Option<Described>,
) -> Result<GenePlan, CoreError> {
    let (columns, own) = loco.of(contig);
    let mut plan = engine.gene_plan(
        traits.kind,
        &columns,
        traits.covariates.as_ref(),
        &own,
        modality,
    )?;
    let reports = traits
        .related
        .as_ref()
        .map(|p| plan.correct_for_relatives_with_budget(p, relatives_budget))
        .transpose()?;
    first.get_or_insert_with(|| (reports, plan.constant_covariates.clone()));
    if let Some(depth) = depth {
        plan.require_depth(depth.clone());
    }
    Ok(plan)
}

fn setup_call_filter(
    args: &GeneTestArgs,
    region: warptile_catalog::GwasRegion,
    engine: &mut WarptileEngine,
    meta: &mut crate::store_meta::StoreMeta,
) -> Result<Option<crate::selection::CallFilterScope>, CoreError> {
    let Some(text) = args.traits.genotypes.as_deref() else {
        return Ok(None);
    };
    let read = if args.loco.loco {
        warptile_catalog::GwasRegion::default()
    } else {
        region
    };
    reject_genotypes(text, &args.filter, read, engine, meta).map(Some)
}

fn options(args: &GeneTestArgs) -> Result<GeneTestOptions, CoreError> {
    let positive = |v: &f64| v.is_finite() && *v > 0.0;
    let &[a, b] = args.weights.as_slice() else {
        return Err(CoreError::Codec("--weights takes two numbers".to_owned()));
    };
    if ![a, b].iter().all(positive) {
        return Err(CoreError::Codec("--weights must be positive".to_owned()));
    }
    if args.max_af.is_empty() || !args.max_af.iter().all(|v| positive(v) && *v <= 0.5) {
        return Err(CoreError::Codec(
            "--max-af must be above 0 and at most 0.5".to_owned(),
        ));
    }
    let rates = [args.min_call_rate, args.max_call_rate_difference];
    if !rates.iter().all(|r| (0.0..=1.0).contains(r)) {
        return Err(CoreError::Codec(
            "--min-call-rate and --max-call-rate-difference must be between 0 and 1".to_owned(),
        ));
    }
    let staar_o = !args.staar_weights.is_empty();
    Ok(GeneTestOptions {
        weights: [a, b],
        min_call_rate: args.min_call_rate,
        max_call_rate_difference: args.max_call_rate_difference,
        skat_o: args.skat_o || args.gene_p,
        sbat: args.gene_p,
        spa: args.spa,
        recessive_compound_het: args.recessive_compound_het,
        staar_o,
        ..GeneTestOptions::default()
    })
}

struct Table<'a> {
    sets: Sets<'a>,
    masks: &'a [&'a str],
    max_af: &'a [f64],
    traits: &'a [String],
    case_control: bool,
    options: GeneTestOptions,
    extra: &'a ExtraGeneData,
}

impl Table<'_> {
    fn header(&self) -> String {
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
        format!("{start}{more}{staar}\n")
    }

    /// Reads the genotypes window by window and tests each gene after its last window, so that only
    /// unfinished genes are held. All windows are on one contig. Returns the number of genes.
    #[allow(clippy::too_many_arguments)]
    fn run(
        &self,
        engine: &WarptileEngine,
        plan: &GenePlan,
        picks: &[(WindowId, Vec<Pick>)],
        contig_name: impl Fn(WindowId) -> String + Sync,
        allele_labels: Option<&crate::store_meta::WindowAlleles<'_>>,
        mut exporter: Option<&mut SummaryExporter>,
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
        let mut ref_alt_cache: BTreeMap<AlleleUid, (String, String)> = BTreeMap::new();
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
            let lines: Vec<String> = complete
                .par_iter()
                .map(|(id, gene, gathered)| self.lines(plan, &contig_name(*id), *gene, gathered))
                .collect();
            for text in &lines {
                write(text)?;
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
        ref_alt: &BTreeMap<AlleleUid, (String, String)>,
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
                    .map_or((".", "."), |(r, alt)| (r.as_str(), alt.as_str()));
                (contig, r, alt)
            })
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
                    (name, id, mask, trait_name),
                    &tracks,
                    &self.options,
                )?;
            }
        }
        Ok(())
    }

    fn lines(&self, plan: &GenePlan, contig: &str, gene: u32, gathered: &Gathered) -> String {
        let mut text = String::new();
        let mut alleles = gathered.alleles.iter().collect::<Vec<_>>();
        alleles.sort_unstable_by_key(|(a, _)| (a.pos_0based, a.allele_uid));
        let (Some((first, _)), Some((last, _))) = (alleles.first(), alleles.last()) else {
            return text;
        };
        let Some((name, id)) = self.sets.name(gene) else {
            return text;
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
        for (i, trait_name) in self.traits.iter().enumerate() {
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
                let _ = write!(text, "{place}\t{mask}\t{max_af}\t{trait_name}");
                self.push_result(&mut text, result);
            }
            let together = |p: fn(&GeneTest) -> Option<f64>| {
                cauchy_combination(results.iter().filter_map(p).map(|p| (p, 1.0)))
            };
            let p = together(|r| r.p);
            if sets.len() > 1 && p.is_some() {
                let _ = write!(text, "{place}\tALL\tNA\t{trait_name}");
                let blank = if self.case_control { 12 } else { 10 };
                text.push_str(&"\tNA".repeat(blank));
                push_number(&mut text, p, true);
                let skat_o = together(|r| r.p_skato);
                if self.options.skat_o {
                    push_number(&mut text, skat_o, true);
                }
                if self.options.sbat {
                    let burden = together(|r| r.p_burden);
                    let tests = [burden, together(|r| r.p_acatv), skat_o, sbat];
                    let tests = tests.into_iter().flatten().map(|p| (p, 1.0));
                    push_number(&mut text, sbat, true);
                    push_number(&mut text, cauchy_combination(tests), true);
                }
                if self.options.staar_o {
                    push_number(&mut text, together(|r| r.p_staar_o), true);
                }
                text.push('\n');
            }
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
        text.push('\n');
    }
}

fn push_number(text: &mut String, value: Option<f64>, scientific: bool) {
    let _ = match value {
        Some(value) if scientific => write!(text, "\t{value:.6e}"),
        Some(value) => write!(text, "\t{value:.6}"),
        None => write!(text, "\tNA"),
    };
}
