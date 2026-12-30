//! `warptile tr trios`: CI-separated tandem-repeat de novo expansion calling.

use std::collections::BTreeSet;
use std::fmt::Write as _;
use std::path::PathBuf;
use std::time::Instant;

use clap::Args;
use serde_json::{Value, json};
use warptile_analytics::{TrTrioOptions, Trio, TrioPlan};
use warptile_core::{ContigPloidyKind, CoreError, GlobalSubjectId, ParIntervals};

use crate::args::StoreAccessArgs;
use crate::cmd_analytics::finish;
use crate::cmd_relatedness::{name_of, write_file};
use crate::families::Families;
use crate::sample_lookup::SampleLookup;
use crate::store_open::open_store_for_read;

use super::{load_tr_catalog, parse_region_1based};

/// Arguments for `warptile tr trios`.
#[derive(Debug, Args)]
pub struct TrTriosArgs {
    /// Store location and keyring options.
    #[command(flatten)]
    pub access: StoreAccessArgs,
    /// Optional pedigree TSV/PED file (`child`, `father`, `mother`); defaults to sample table parents.
    #[arg(long)]
    pub pedigree: Option<PathBuf>,
    /// Optional comma-separated child sample names to restrict to.
    #[arg(long, value_delimiter = ',')]
    pub samples: Vec<String>,
    /// Restrict to exact `TRID` locus identifier.
    #[arg(long)]
    pub trid: Option<String>,
    /// Genomic interval (`chrX:147911000-147913000`, `chrX:147912051`, or `chrX`, 1-based inclusive).
    #[arg(long)]
    pub region: Option<String>,
    /// Minimum CI-separated repeat-unit jump (`child.ci_lo >= parent.ci_hi + min_jump`).
    #[arg(long, default_value_t = 3)]
    pub min_jump: u32,
    /// Minimum genotype quality (`FORMAT/GQ`) required on child and transmitting parent(s).
    #[arg(long, default_value_t = 20)]
    pub min_gq: u16,
    /// Minimum spanning read support (`FORMAT/SD` or `FORMAT/ADSP`).
    #[arg(long, default_value_t = 0)]
    pub min_sd: u16,
    /// TSV output file path (or `-` for stdout).
    #[arg(long, visible_alias = "output")]
    pub out: PathBuf,
}

/// Executes `warptile tr trios`.
#[expect(
    clippy::too_many_lines,
    reason = "loads pedigree/trios, scans TR catalog with TrioPlan::sources, formats TSV"
)]
pub(super) async fn run_trios(args: &TrTriosArgs) -> Result<Value, CoreError> {
    let started = Instant::now();
    let (engine, mut meta, keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let live_vec = engine.live_subjects(None)?;
    let live: BTreeSet<GlobalSubjectId> = live_vec.iter().copied().collect();
    let families = Families::read(args.pedigree.as_deref(), &engine, &meta)?;

    let wanted_children: Option<BTreeSet<GlobalSubjectId>> = if args.samples.is_empty() {
        None
    } else {
        let lookup = SampleLookup::new(&meta, &live_vec);
        let mut set = BTreeSet::new();
        for name in &args.samples {
            let sid = lookup
                .resolve(name)
                .map_err(CoreError::Codec)?
                .filter(|s| live.contains(s))
                .ok_or_else(|| {
                    CoreError::NotFound(format!("--samples: sample {name:?} is not in the store"))
                })?;
            set.insert(sid);
        }
        Some(set)
    };

    let mut trios: Vec<Trio> = families
        .parents
        .into_iter()
        .filter_map(|(child, [father, mother])| {
            Some(Trio {
                child,
                father: father?,
                mother: mother?,
            })
        })
        .filter(|t| {
            wanted_children
                .as_ref()
                .is_none_or(|w| w.contains(&t.child))
        })
        .collect();
    trios.sort_unstable_by_key(|t| t.child);
    if trios.is_empty() {
        return Err(CoreError::Codec(
            "no child has both parents in the store: name them with --pedigree, or in the columns \
             father and mother of the sample table"
                .to_owned(),
        ));
    }

    let plan = TrioPlan::new(&engine, trios)?;
    let (contig_id, start_0based, end_0based_excl) = match &args.region {
        Some(spec) => {
            let (cid, _, s, e) = parse_region_1based(spec, &meta.contigs)?;
            (Some(cid), Some(s), Some(e))
        }
        None => (None, None, None),
    };
    let mut catalog = load_tr_catalog(&meta, contig_id, args.trid.as_deref(), keyring.as_deref())?;
    catalog.hydrate_sample_names(|sid| Some(name_of(&meta, sid)));

    let kinds = meta.contigs.ploidy_kind_map();
    let par = ParIntervals::grch38();
    let opts = TrTrioOptions {
        trid: args.trid.clone(),
        contig_id,
        start_0based,
        end_0based_excl,
        min_jump: args.min_jump,
        min_gq: args.min_gq,
        min_span_reads: args.min_sd,
        live_subjects: Some(live),
    };
    let hits = catalog.find_trio_expansions(
        &plan,
        &opts,
        |cid| {
            kinds
                .get(&cid)
                .copied()
                .unwrap_or(ContigPloidyKind::Autosome)
        },
        |cid, start, _end| match kinds
            .get(&cid)
            .copied()
            .unwrap_or(ContigPloidyKind::Autosome)
        {
            ContigPloidyKind::ChrX => par.is_x_par(start),
            ContigPloidyKind::ChrY => par.is_y_par(start),
            _ => false,
        },
    );

    let mut tsv = String::from(
        "TRID\tCHROM\tSTART\tEND\tMOTIF\tCHILD\tFATHER\tMOTHER\tCHILD_UNITS\tCHILD_CI_LO\t\
         CHILD_CI_HI\tCHILD_GQ\tFATHER_MAX_CI_HI\tMOTHER_MAX_CI_HI\tPARENT_MAX_CI_HI\t\
         JUMP_UNITS\tSOURCES\n",
    );
    for h in &hits {
        let fmt_u32 = |v: Option<u32>| v.map_or_else(|| ".".to_owned(), |x| x.to_string());
        let gq = h.child_gq.map_or_else(|| ".".to_owned(), |x| x.to_string());
        let src = match h.sources {
            [true, true] => "both",
            [true, false] => "father",
            [false, true] => "mother",
            [false, false] => "none",
        };
        let _ = writeln!(
            tsv,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{gq}\t{}\t{}\t{}\t{}\t{src}",
            h.trid,
            h.contig,
            h.start_0based,
            h.end_0based_excl,
            h.motif,
            h.child_name,
            h.father_name,
            h.mother_name,
            h.child_units,
            h.child_ci_lo,
            h.child_ci_hi,
            fmt_u32(h.father_max_ci_hi),
            fmt_u32(h.mother_max_ci_hi),
            h.parent_max_ci_hi,
            h.jump_units,
        );
    }
    write_file(&args.out, &tsv)?;
    Ok(finish(
        json!({
            "trios": plan.trios().len(),
            "hits": hits.len(),
            "min_jump": args.min_jump,
            "min_gq": args.min_gq,
            "out": args.out.display().to_string(),
        }),
        started,
        engine.range_fetch_stats(),
    ))
}
