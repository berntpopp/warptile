//! `warptile gene-test`: tests of all rare alleles of a gene together.

use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::fmt::Write as _;
use std::io::Write as _;
use std::sync::Arc;
use std::time::Instant;

use rayon::prelude::*;
use serde_json::json;
use warptile_catalog::{
    GeneAllele, GenePlan, GeneTest, GeneTestOptions, TraitKind, WarptileEngine,
    allele_linear_locus, cauchy_combination,
};
use warptile_core::{AlleleUid, CoreError, ModalitySlot, WindowId};

use crate::annotation_layer::{AnnotationLayer, LayerWindow};
use crate::args_analytics::GeneTestArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_read::apply_min_gq;
use crate::cmd_write::open_store_for_query;
use crate::count_basis::{state_basis, warn_about_basis};
use crate::gene_masks::{Mask, RareIn};
use crate::output::OutputFile;
use crate::selection::{SelectedAlleles, Selection as AlleleFilter};
use crate::store_meta_v2::materialize_site;
use crate::traits::Traits;

const DEFAULT_MASKS: [&str; 2] = ["high=HIGH", "high_moderate=HIGH,MODERATE"];
/// Name of the only mask if there is just an expression.
const WHERE_MASK: &str = "where";
/// One bit per mask.
const MAX_MASKS: usize = 64;
/// Windows whose annotation or genotypes are read together, per worker thread.
const WINDOWS_PER_THREAD: usize = 16;

/// An allele that passes a mask.
struct Pick {
    /// Index in the annotation.
    gene: u32,
    uid: AlleleUid,
    masks: u64,
}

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
    let options = options(args)?;
    let (mut engine, mut meta, _keyring) = open_store_for_query(&args.access).await?;
    apply_min_gq(&mut engine, args.traits.min_gq.as_deref())?;
    warn_about_basis(&engine, args.traits.min_gq.is_some());
    let mut layer = AnnotationLayer::require(&meta.annotations_dir(), &args.annotation)?;
    let filter = AlleleFilter::new(&args.filter, &engine, &mut meta, Some(&layer.header))?;
    let selected = filter.map(|f| SelectedAlleles::of(&f, Some(&mut layer), &engine, &mut meta));
    let selected = selected.transpose()?;
    let masks = masks(args, &layer)?;
    let rare_in = args.rare_in.iter();
    let rare_in = rare_in.map(|text| RareIn::parse(text, &layer.header));
    let selection = Selection {
        masks: &masks,
        selected: selected.as_ref(),
        rare_in: rare_in.collect::<Result<_, _>>()?,
        genes: selected_genes(&layer, &args.genes)?,
    };
    let contig = match &args.contig {
        Some(name) => Some(
            meta.contigs
                .id_of(name)
                .ok_or_else(|| CoreError::NotFound(format!("contig {name}")))?,
        ),
        None => None,
    };
    let mut windows: Vec<WindowId> = layer.windows().map(|(id, _)| id).collect();
    windows.retain(|id| contig.is_none_or(|c| c == id.contig));
    let picks = selection.pick(&mut layer, &windows)?;

    let modality = args.modality.map(ModalitySlot::from);
    let mut traits = Traits::load(&args.traits, &engine, &mut meta, modality)?;
    let kind = if args.traits.case_control {
        TraitKind::CaseControl
    } else {
        TraitKind::Quantitative
    };
    let covariates = traits.covariates.as_ref();
    let mut plan = engine.gene_plan(kind, &traits.columns, covariates, modality)?;
    if let Some(pairs) = &traits.related {
        let reports = plan.correct_for_relatives(pairs)?;
        traits.report_relatives(&reports);
    }
    traits.report_constant(&plan.constant_covariates);
    if let Some(filter) = traits.depth_filter(&args.traits, &engine, &meta, modality)? {
        plan.require_depth(filter);
    }

    let table = Table {
        layer: &layer,
        masks: &masks,
        max_af: &args.max_af,
        traits: &traits.names,
        case_control: args.traits.case_control,
        plan: &plan,
        options,
    };
    let mut file = OutputFile::create(&args.out)?;
    let mut write = |text: &str| {
        file.write_all(text.as_bytes())
            .map_err(|e| CoreError::Storage(format!("write {}: {e}", args.out.display())))
    };
    write(table.header())?;
    let name = |id: WindowId| meta.contigs.name_or_fallback(id.contig);
    let genes = table.run(&engine, &picks, name, &mut write)?;
    file.commit()?;

    let mut result = json!({
        "genes": genes,
        "annotation": args.annotation,
        "masks": masks.iter().map(|m| m.name.as_str()).collect::<Vec<_>>(),
        "alleles_in_masks": picks.iter().map(|(_, p)| p.len()).sum::<usize>(),
        "options": options,
        "out": args.out.display().to_string(),
    });
    traits.describe(&mut result);
    if let Some(selected) = &selected {
        let is_here = |uid: &&AlleleUid| {
            let locus = allele_linear_locus(uid);
            contig.is_none() || locus.map(|(contig, _, _)| contig) == contig
        };
        selected.describe(&mut result, selected.alleles().filter(is_here));
    }
    set(
        &mut result,
        "annotation_origin",
        layer.header.origin.clone(),
    );
    state_basis(&engine, &mut result);
    Ok(finish(result, started, engine.range_fetch_stats()))
}

/// The masks to test. Without any, those by impact, or one with everything that `--where` selects.
fn masks(args: &GeneTestArgs, layer: &AnnotationLayer) -> Result<Vec<Mask>, CoreError> {
    let masks = if args.masks.is_empty() && args.filter.expression.is_some() {
        Vec::new()
    } else if args.masks.is_empty() {
        DEFAULT_MASKS.map(str::to_owned).to_vec()
    } else {
        args.masks.clone()
    };
    let parse = |text: &String| Mask::parse(text, &layer.header);
    let mut masks: Vec<Mask> = masks.iter().map(parse).collect::<Result<_, _>>()?;
    if masks.is_empty() {
        masks.push(Mask::everything(WHERE_MASK));
    }
    let names: BTreeSet<&str> = masks.iter().map(|m| m.name.as_str()).collect();
    if masks.len() > MAX_MASKS || names.len() < masks.len() {
        return Err(CoreError::Codec(format!(
            "at most {MAX_MASKS} masks with different names are possible"
        )));
    }
    Ok(masks)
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
    Ok(GeneTestOptions {
        weights: [a, b],
        min_call_rate: args.min_call_rate,
        max_call_rate_difference: args.max_call_rate_difference,
        ..GeneTestOptions::default()
    })
}

/// Indices of the genes with these symbols or identifiers; `None` for all.
fn selected_genes(
    layer: &AnnotationLayer,
    wanted: &[String],
) -> Result<Option<BTreeSet<u32>>, CoreError> {
    if wanted.is_empty() {
        return Ok(None);
    }
    let mut out = BTreeSet::new();
    for name in wanted {
        let genes = (0_u32..).zip(&layer.header.genes);
        let same = genes.filter(|(_, g)| g.symbol == *name || g.id == *name);
        let before = out.len();
        out.extend(same.map(|(i, _)| i));
        if out.len() == before {
            return Err(CoreError::NotFound(format!(
                "gene {name:?} in the annotation"
            )));
        }
    }
    Ok(Some(out))
}

struct Selection<'a> {
    masks: &'a [Mask],
    selected: Option<&'a SelectedAlleles>,
    rare_in: Vec<RareIn>,
    genes: Option<BTreeSet<u32>>,
}

impl Selection<'_> {
    /// Alleles that pass a mask, by window.
    fn pick(
        &self,
        layer: &mut AnnotationLayer,
        windows: &[WindowId],
    ) -> Result<Vec<(WindowId, Vec<Pick>)>, CoreError> {
        let mut out = Vec::new();
        for ids in windows.chunks(batch_size()) {
            let (Some(&first), Some(&last)) = (ids.first(), ids.last()) else {
                continue;
            };
            let loaded = layer.load(first, last)?;
            let picked = loaded
                .par_iter()
                .map(|(id, window)| Ok((*id, self.pick_in(layer, window)?)))
                .collect::<Result<Vec<_>, CoreError>>()?;
            out.extend(picked.into_iter().filter(|(_, picks)| !picks.is_empty()));
        }
        Ok(out)
    }

    fn pick_in(
        &self,
        layer: &AnnotationLayer,
        window: &LayerWindow,
    ) -> Result<Vec<Pick>, CoreError> {
        let mut out = Vec::new();
        let labels = window.sites.labels()?;
        for (site, (label, row)) in labels.iter().zip(&window.rows).enumerate() {
            let value = |field: usize| {
                let cell = window.values.get(field).and_then(|c| c.get(site));
                cell.copied().unwrap_or(f32::NAN)
            };
            let mut uid = None;
            for entry in row.iter().flatten() {
                let wanted = self.genes.as_ref().is_none_or(|g| g.contains(&entry.gene));
                let (Some(gene), Some(effect)) = layer.header.resolve(*entry) else {
                    continue;
                };
                if !wanted || gene.symbol.is_empty() {
                    continue;
                }
                let masks = self.masks.iter().zip(0_u32..);
                let masks = masks.filter(|(mask, _)| mask.admits(effect, value));
                let masks = masks.fold(0_u64, |bits, (_, i)| bits | 1_u64 << i);
                if masks == 0 || !self.rare_in.iter().all(|r| r.admits(value)) {
                    continue;
                }
                let uid = match uid {
                    Some(uid) => uid,
                    None => *uid.insert(materialize_site(label)?.allele_uid),
                };
                if self
                    .selected
                    .is_some_and(|s| !s.holds_for(&uid, entry.gene))
                {
                    continue;
                }
                out.push(Pick {
                    gene: entry.gene,
                    uid,
                    masks,
                });
            }
        }
        Ok(out)
    }
}

fn batch_size() -> usize {
    rayon::current_num_threads()
        .saturating_mul(WINDOWS_PER_THREAD)
        .max(1)
}

struct Table<'a> {
    layer: &'a AnnotationLayer,
    masks: &'a [Mask],
    max_af: &'a [f64],
    traits: &'a [String],
    case_control: bool,
    plan: &'a GenePlan,
    options: GeneTestOptions,
}

impl Table<'_> {
    const fn header(&self) -> &'static str {
        if self.case_control {
            "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tMAX_AF\tTRAIT\tALLELES\tCOLLAPSED\t\
             LOW_CALL_RATE\tN_CASES\tCARRIERS_CASES\tN_CONTROLS\tCARRIERS_CONTROLS\tBETA\tSE\t\
             P_BURDEN\tP_SKAT\tP_ACATV\tP\n"
        } else {
            "CHROM\tSTART\tEND\tGENE\tGENE_ID\tMASK\tMAX_AF\tTRAIT\tALLELES\tCOLLAPSED\t\
             LOW_CALL_RATE\tN\tCARRIERS\tBETA\tSE\tP_BURDEN\tP_SKAT\tP_ACATV\tP\n"
        }
    }

    /// Reads the genotypes window by window and tests each gene after its last window, so that only
    /// unfinished genes are held. Returns the number of genes.
    fn run(
        &self,
        engine: &WarptileEngine,
        picks: &[(WindowId, Vec<Pick>)],
        contig_name: impl Fn(WindowId) -> String + Sync,
        write: &mut impl FnMut(&str) -> Result<(), CoreError>,
    ) -> Result<usize, CoreError> {
        // A symbol can name genes on two contigs, such as those of the pseudoautosomal regions.
        let mut last_window = HashMap::new();
        for (id, picks) in picks {
            for pick in picks {
                last_window.insert((id.contig, pick.gene), *id);
            }
        }
        let highest = self.max_af.iter().copied().fold(0.0, f64::max);
        let mut unfinished: BTreeMap<_, Gathered> = BTreeMap::new();
        for picks in picks.chunks(batch_size()) {
            let read = picks
                .par_iter()
                .map(|(id, picks)| {
                    let wanted: BTreeSet<AlleleUid> = picks.iter().map(|p| p.uid).collect();
                    let mut alleles = engine.gene_alleles(self.plan, *id, &wanted)?;
                    alleles.retain(|a| a.frequency(self.plan) <= highest);
                    let alleles = alleles.into_iter().map(|a| (a.allele_uid, Arc::new(a)));
                    Ok(alleles.collect::<BTreeMap<_, _>>())
                })
                .collect::<Result<Vec<_>, CoreError>>()?;
            for ((id, picks), alleles) in picks.iter().zip(read) {
                for pick in picks {
                    let gene = unfinished.entry((id.contig, pick.gene)).or_default();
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
            // The order must not depend on the size of a batch.
            complete.sort_unstable();
            let complete: Vec<(WindowId, u32, Gathered)> = complete
                .into_iter()
                .filter_map(|(id, key)| Some((id, key.1, unfinished.remove(&key)?)))
                .collect();
            let lines: Vec<String> = complete
                .par_iter()
                .map(|(id, gene, gathered)| self.lines(&contig_name(*id), *gene, gathered))
                .collect();
            for text in &lines {
                write(text)?;
            }
        }
        Ok(last_window.len())
    }

    fn lines(&self, contig: &str, gene: u32, gathered: &Gathered) -> String {
        let mut text = String::new();
        let mut alleles = gathered.alleles.iter().collect::<Vec<_>>();
        alleles.sort_unstable_by_key(|(a, _)| (a.pos_0based, a.allele_uid));
        let (Some((first, _)), Some((last, _))) = (alleles.first(), alleles.last()) else {
            return text;
        };
        let Some(name) = self.layer.header.gene(gene) else {
            return text;
        };
        let id = if name.id.is_empty() { "." } else { &name.id };
        let place = format!(
            "{contig}\t{}\t{}\t{}\t{id}",
            u64::from(first.pos_0based).saturating_add(1),
            u64::from(last.pos_0based).saturating_add(1),
            name.symbol,
        );
        let mut sets = Vec::new();
        for (bit, mask) in (0_u32..).zip(self.masks) {
            for &max_af in self.max_af {
                let members = alleles.iter().enumerate().filter(|(_, (allele, masks))| {
                    masks >> bit & 1 == 1 && allele.frequency(self.plan) <= max_af
                });
                sets.push((mask, max_af, members.map(|(i, _)| i).collect::<Vec<_>>()));
            }
        }
        let genotypes: Vec<&GeneAllele> = alleles.iter().map(|(a, _)| a.as_ref()).collect();
        let members: Vec<Vec<usize>> = sets.iter().map(|s| s.2.clone()).collect();
        for (i, trait_name) in self.traits.iter().enumerate() {
            let results = self.plan.test_sets(i, &genotypes, &members, &self.options);
            let mut ps = Vec::new();
            for ((mask, max_af, _), result) in sets.iter().zip(&results) {
                if result.alleles == 0 && result.low_call_rate == 0 {
                    continue;
                }
                ps.extend(result.p.map(|p| (p, 1.0)));
                let _ = write!(text, "{place}\t{}\t{max_af}\t{trait_name}", mask.name);
                self.push_result(&mut text, result);
            }
            if sets.len() > 1 && !ps.is_empty() {
                let _ = write!(text, "{place}\tALL\tNA\t{trait_name}");
                let blank = if self.case_control { 12 } else { 10 };
                text.push_str(&"\tNA".repeat(blank));
                push_number(&mut text, cauchy_combination(ps), true);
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
            // Formatting into a `String` cannot fail.
            let _ = write!(text, "\t{count}");
        }
        push_number(text, result.beta, false);
        push_number(text, result.se, false);
        for p in [result.p_burden, result.p_skat, result.p_acatv, result.p] {
            push_number(text, p, true);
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
