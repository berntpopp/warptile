//! `warptile heteroplasmy`: fractions of mitochondrial alleles in children and their mothers.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::time::Instant;
use warptile_analytics::AnalyticsEngine;

use serde_json::{Value, json};
use tracing::warn;
use warptile_analytics::{NewAllele, PairFractions, Trio};
use warptile_capsule::{CallReads, ReadCount, ReadShare};
use warptile_catalog::{PersonCall, WarptileEngine};
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, LogHeteroplasmy, WindowId};

use crate::args_trios::HeteroplasmyArgs;
use crate::cmd_analytics::{finish, set};
use crate::cmd_relatedness::{name_of, write_file};
use crate::count_basis::{state_basis, warn_about_basis};
use crate::families::Families;
use crate::selection::{SelectedAlleles, Selection, chosen_samples};
use crate::store_meta::StoreMeta;
use crate::store_open::open_store_for_read;
use crate::store_sites::RegionSites;
use crate::trio_reads::{ReadAllele, Reads, TrioReads, count_text};

/// More than half a step of the stored fractions, which are rounded. An allele can have as much more than
/// its stored fraction says.
const ROUNDING: f64 = 0.02;

/// Executes `warptile heteroplasmy`.
///
/// # Errors
/// Returns [`CoreError::Codec`] on a wrong expression, a malformed pedigree and a store without a child
/// and its mother, [`CoreError::NotFound`] on an unknown annotation, or propagates query and write
/// errors.
pub async fn run_heteroplasmy(args: &HeteroplasmyArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    if !(0.0..=1.0).contains(&args.min_fraction) {
        return Err(CoreError::Codec(
            "--min-fraction must be between 0 and 1".to_owned(),
        ));
    }
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    warn_about_basis(&engine, true);
    meta.ensure_samples_loaded()?;
    let (pairs, mut status) = mothers(args, &engine, &mut meta)?;
    let name = args.annotation.as_deref();
    let opened = Selection::open(&args.filter, name, None, &engine, &mut meta)?;
    let selected = opened.map(|(selection, mut layer)| {
        SelectedAlleles::of(&selection, layer.as_mut(), |_, _| true, &engine, &mut meta)
    });
    let selected = selected.transpose()?;
    let alleles = selected.as_ref().map(SelectedAlleles::by_window);
    let least = args.min_fraction * (1.0 - ROUNDING);
    let found = engine.mitochondrial_fractions(&pairs, alleles, least)?;
    let table = table(&engine, &mut meta, &pairs, &found, args.min_fraction)?;
    write_file(&args.out, &table.text)?;
    set(&mut status, "children_with_mother", json!(pairs.len()));
    set(&mut status, "lines", json!(table.lines));
    set(&mut status, "unknown_fractions", json!(table.unknown));
    if engine.storage_profile().is_gt_only() {
        warn!(
            "the profile locus-gt keeps fractions only for genotypes with the allele: a small fraction in \
             the mother or child of a genotype without it is NA or not listed"
        );
    } else if table.unknown > 0 {
        warn!(
            "{} genotypes have no fraction (NA): the person has no genotype there, or the file had neither \
             AD nor a fraction above 0",
            table.unknown
        );
    }
    if let Some(selected) = &selected {
        selected.describe(&mut status, selected.alleles());
    }
    set(&mut status, "out", json!(args.out.display().to_string()));
    state_basis(&engine, &mut status);
    Ok(finish(status, started, engine.range_fetch_stats()))
}

type Pair = [GlobalSubjectId; 2];

/// Each child with its mother, ascending.
fn mothers(
    args: &HeteroplasmyArgs,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<(Vec<Pair>, Value), CoreError> {
    let families = Families::read(args.trios.pedigree.as_deref(), engine, meta)?;
    let wanted = chosen_samples(&args.trios.samples, &args.filter.group, engine, meta)?;
    let status = families.describe(&engine.live_subjects(None)?);
    let pairs = families.parents.iter();
    let pairs = pairs.filter_map(|(child, [_, mother])| Some([*child, (*mother)?]));
    let is_wanted = |[child, _]: &Pair| {
        wanted
            .as_ref()
            .is_none_or(|w| w.binary_search(child).is_ok())
    };
    let mut pairs: Vec<Pair> = pairs.filter(is_wanted).collect();
    pairs.sort_unstable();
    if pairs.is_empty() {
        return Err(CoreError::Codec(
            "no child has its mother in the store: name her with --pedigree, or in the column mother of \
             the sample table"
                .to_owned(),
        ));
    }
    Ok((pairs, status))
}

struct Table {
    text: String,
    lines: usize,
    /// Fractions that are not known.
    unknown: usize,
}

fn table(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    pairs: &[Pair],
    found: &[PairFractions],
    least: f64,
) -> Result<Table, CoreError> {
    let mut out = Table {
        text: "CHROM\tPOS\tREF\tALT\tCHILD\tMOTHER\tCHILD_FRACTION\tMOTHER_FRACTION\tCHILD_HAS_ALLELE\t\
               MOTHER_HAS_ALLELE\tCHILD_DP\tMOTHER_DP\n"
            .to_owned(),
        lines: 0,
        unknown: 0,
    };
    let mut reads = TrioReads::new(engine, &meta.site_lists())?;
    // Reads are looked up for trios. There is no genotype for the father, so nothing is read for him.
    let trios = pairs.iter().map(|[child, mother]| Trio {
        child: *child,
        father: *mother,
        mother: *mother,
    });
    let trios: Vec<Trio> = trios.collect();
    let names = pairs
        .iter()
        .map(|pair| pair.map(|person| name_of(meta, person)).join("\t"));
    let names: Vec<String> = names.collect();
    let contigs = meta.contigs.clone();
    let mut sites = meta.region_sites()?;
    for found in found.chunk_by(|a, b| a.window == b.window) {
        let Some(window) = found.first().map(|first| first.window) else {
            continue;
        };
        let known = bases(&mut sites, window, found)?;
        let mut alleles = Vec::new();
        for pair in found {
            let (ref_bases, alt_bases) = known.get(&pair.allele_uid).cloned().unwrap_or_default();
            let [child, mother] = pair.calls;
            alleles.push(ReadAllele {
                allele: NewAllele {
                    pos_0based: pair.pos_0based,
                    allele_uid: pair.allele_uid,
                    trio: pair.pair,
                    sources: [false, true],
                    calls: [child, PersonCall::default(), mother],
                    ac: 0,
                    an: 0,
                },
                ref_bases,
                alt_bases,
                reads: [Reads::Unknown; 3],
            });
        }
        reads.read_tiles(window, &trios, &mut alleles)?;
        reads.read_capsules(window.contig, &trios, &mut alleles)?;
        let contig = contigs.name_or_fallback(window.contig);
        for (pair, allele) in found.iter().zip(&alleles) {
            let [child, _, mother] = &allele.reads;
            let [of_child, of_mother] = pair.fractions;
            let fractions = [(of_child, child), (of_mother, mother)];
            let best = fractions.map(|(stored, reads)| exact(stored, reads).or(stored));
            if !best.into_iter().flatten().any(|fraction| fraction >= least) {
                continue;
            }
            out.lines = out.lines.saturating_add(1);
            let fractions = fractions.map(|(stored, reads)| fraction(stored, reads));
            let is_unknown = |text: &&String| *text == "NA";
            out.unknown = out
                .unknown
                .saturating_add(fractions.iter().filter(is_unknown).count());
            let nth = usize::try_from(pair.pair).ok();
            let names = nth.and_then(|nth| names.get(nth));
            // Formatting into a `String` cannot fail.
            let _ = writeln!(
                out.text,
                "{contig}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                pair.pos_0based.saturating_add(1),
                String::from_utf8_lossy(&allele.ref_bases),
                String::from_utf8_lossy(&allele.alt_bases),
                names.map_or(".", String::as_str),
                fractions.join("\t"),
                pair.calls.map(has_allele).join("\t"),
                count_text(child.depth()),
                count_text(mother.depth()),
            );
        }
    }
    Ok(out)
}

type Bases = (Vec<u8>, Vec<u8>);

/// `REF` and `ALT` of the alleles of `found`, which are in `window`.
fn bases(
    sites: &mut RegionSites<'_>,
    window: WindowId,
    found: &[PairFractions],
) -> Result<BTreeMap<AlleleUid, Bases>, CoreError> {
    let labels = sites.read_where(|other| other == window)?;
    let positions: BTreeSet<u32> = found.iter().map(|pair| pair.pos_0based).collect();
    let known = labels.window(window)?.sites_at(&positions)?;
    let known = known.into_iter();
    Ok(known
        .map(|site| (site.allele_uid, (site.ref_bases, site.alt_bases)))
        .collect())
}

/// The quotient of the reads, if no fraction was stored (e.g. a hom-ref call with low-level alt
/// reads) or the stored fraction, which is rounded, comes from them.
fn exact(stored: Option<f64>, reads: &Reads) -> Option<f64> {
    let Reads::Counted(CallReads {
        share: Some(ReadShare::Exact(share)),
        ..
    }) = reads
    else {
        return None;
    };
    let is_same = match stored {
        Some(stored) => {
            LogHeteroplasmy::from_fraction(stored) == LogHeteroplasmy::from_fraction(*share)
        }
        None => *share > 0.0,
    };
    is_same.then_some(*share)
}

/// Text of a fraction. An import keeps a fraction whenever a file has one above 0, or reads of the
/// allele, so that without it `AD` was 0 if it is known.
fn fraction(stored: Option<f64>, reads: &Reads) -> String {
    let count = match reads {
        Reads::Few => Some(ReadCount::Exact(0)),
        Reads::Counted(reads) => reads.allele,
        Reads::Unknown => None,
    };
    match (exact(stored, reads).or(stored), count) {
        (Some(fraction), _) => format!("{fraction:.4}"),
        (None, Some(ReadCount::Exact(0))) => "0".to_owned(),
        _ => "NA".to_owned(),
    }
}

/// Whether the genotype has the allele.
const fn has_allele(call: PersonCall) -> &'static str {
    match call {
        PersonCall {
            copies: Some(_), ..
        } => "yes",
        PersonCall {
            modality: Some(_), ..
        } => "no",
        _ => "NA",
    }
}

#[cfg(test)]
mod tests {
    use warptile_capsule::{CallReads, ReadCount, ReadShare};

    use super::{exact, fraction};
    use crate::trio_reads::Reads;

    #[test]
    fn hom_ref_with_low_level_alt_reads_reports_exact_fraction() {
        let low_alt = Reads::Counted(CallReads {
            depth: Some(ReadCount::Exact(1000)),
            allele: Some(ReadCount::Exact(5)),
            share: Some(ReadShare::Exact(0.005)),
        });
        assert_eq!(exact(None, &low_alt), Some(0.005));
        assert_eq!(fraction(None, &low_alt), "0.0050");

        let zero_alt = Reads::Counted(CallReads {
            depth: Some(ReadCount::Exact(1000)),
            allele: Some(ReadCount::Exact(0)),
            share: Some(ReadShare::Exact(0.0)),
        });
        assert_eq!(exact(None, &zero_alt), None);
        assert_eq!(fraction(None, &zero_alt), "0");
    }
}
