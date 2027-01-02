//! Command-line interface for Warptile (`warptile`).
#![forbid(unsafe_code)]

mod analytics_input;
mod annotation_effects;
mod annotation_event;
mod annotation_formats;
mod annotation_gene_table;
mod annotation_input;
mod annotation_interner;
mod annotation_layer;
mod annotation_merge;
mod annotation_numbers;
mod annotation_parquet;
mod annotation_read;
mod annotation_rules;
mod annotation_run;
mod annotation_source;
mod annotation_terms;
mod annotation_text;
mod annotation_vep;
mod args;
mod args_analytics;
mod args_ancestry;
mod args_annotate;
mod args_catalog;
mod args_compound;
mod args_export;
mod args_filter;
mod args_gene_ergonomics;
mod args_gene_priors;
mod args_migrate;
mod args_pca;
mod args_qc;
mod args_relatedness;
mod args_roh;
mod args_samples;
mod args_serve;
mod args_sex;
mod args_somatic;
mod args_sql;
mod args_stats;
mod args_store;
mod args_trios;
mod bed_qc;
mod bigwig;
mod carriers_json;
mod chromosome_depth;
mod cleanup;
mod cmd_analytics;
mod cmd_ancestry;
mod cmd_annotate;
mod cmd_bench;
mod cmd_callsets;
mod cmd_clump;
mod cmd_compare;
mod cmd_compound_het;
mod cmd_coverage;
mod cmd_de_novo;
mod cmd_diagnose;
mod cmd_export;
mod cmd_export_arrow;
mod cmd_export_vcz;
mod cmd_export_vrs;
mod cmd_fields;
mod cmd_gbz;
mod cmd_gene_extra;
mod cmd_gene_test;
mod cmd_heteroplasmy;
mod cmd_ingest;
mod cmd_ingest_chrom;
mod cmd_ingest_dosage;
mod cmd_ingest_multi;
mod cmd_ld;
mod cmd_meta;
mod cmd_meth;
mod cmd_migrate;
mod cmd_migrate_export;
mod cmd_paf;
mod cmd_pca;
mod cmd_pon;
mod cmd_qc;
mod cmd_read;
mod cmd_regions;
mod cmd_relatedness;
mod cmd_replace;
mod cmd_roh;
mod cmd_samples;
mod cmd_serve;
mod cmd_sex;
mod cmd_somatic;
mod cmd_sql;
mod cmd_stats;
mod cmd_stats_io;
mod cmd_tr;
mod cmd_upd;
mod cmd_versions;
mod cmd_write;
mod cohort_names;
mod cohort_scan;
mod compound_pairs;
mod compound_phase;
mod compound_table;
mod count_basis;
mod coverage_input;
mod coverage_layer;
mod dosage_import;
mod dosage_layer;
mod dosage_use;
mod erasure;
mod families;
mod field_catalog;
mod field_sections;
mod field_stats;
mod filter;
mod gene_alleles;
mod gene_ergonomics;
mod gene_files;
mod gene_identity;
mod gene_masks;
mod gene_priors;
mod gene_sets;
mod gwas_models;
mod gwas_summary;
mod gwas_table;
mod import_log;
mod ingest_plan;
mod ingest_versions;
mod layer_file;
mod listed_alleles;
mod loco_traits;
mod named_sites;
mod output;
mod pca_loadings;
mod pedigree;
mod region_set;
mod relatives_input;
mod run_record;
mod sample_columns;
mod sample_lookup;
mod sample_shard;
mod sample_table;
mod sample_values;
mod samples_json;
mod saved_groups;
mod selection;
mod sex_estimate;
mod shared_check;
mod shared_files;
mod shared_read;
mod shared_redact;
mod shared_state;
mod site_lists;
mod slot_capsule;
mod slot_view;
mod store_lock;
mod store_lock_cluster;
mod store_meta;
mod store_meta_bin;
mod store_meta_catalog;
mod store_meta_v2;
mod store_open;
mod store_prune;
mod store_sites;
mod subject_table;
mod summary_tsv;
mod tags;
mod text_table;
mod traits;
mod trio_people;
mod trio_reads;
mod versions;

#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

use std::process::ExitCode;

use clap::{CommandFactory as _, FromArgMatches as _};
use tracing_subscriber::EnvFilter;
use warptile_core::CoreError;

use crate::args::{Cli, Command};
use crate::run_record::RunRecord;

/// Stack of a thread of the pool. A task that waits for parts of its work does other tasks meanwhile, on the
/// same stack, so that up to one task per thread lies on it, such as the tiles of an import. With the
/// default of 2 MiB, 32 threads exceeded it. Only what is used takes memory.
const STACK_PER_THREAD: usize = 256 << 10;
const LEAST_STACK: usize = 8 << 20;

/// Effective thread count: honors `RAYON_NUM_THREADS` when set to a positive integer, otherwise
/// defaults to [`std::thread::available_parallelism`].
fn effective_threads() -> usize {
    let asked = std::env::var("RAYON_NUM_THREADS")
        .ok()
        .and_then(|n| n.parse::<usize>().ok())
        .filter(|&n| n > 0);
    asked.unwrap_or_else(|| std::thread::available_parallelism().map_or(1, usize::from))
}

/// Sets up the threads of the pool.
fn start_pool(threads: usize) {
    let pool = rayon::ThreadPoolBuilder::new();
    let stack = threads.saturating_mul(STACK_PER_THREAD);
    // It fails only if the pool is there already, which then stays as it is.
    let _ = pool
        .num_threads(threads)
        .stack_size(stack.max(LEAST_STACK))
        .build_global();
}

fn main() -> ExitCode {
    let threads = effective_threads();
    start_pool(threads);
    let runtime = match tokio::runtime::Builder::new_multi_thread()
        .worker_threads(threads.min(4))
        .enable_all()
        .build()
    {
        Ok(rt) => rt,
        Err(err) => {
            eprintln!("warptile: failed to start async runtime: {err}");
            return ExitCode::FAILURE;
        }
    };
    runtime.block_on(async_main())
}

async fn async_main() -> ExitCode {
    let definition = Cli::command();
    let matches = definition.clone().get_matches();
    let cli = match Cli::from_arg_matches(&matches) {
        Ok(cli) => cli,
        Err(err) => err.exit(),
    };
    init_tracing(cli.verbose);
    // `--output -` owns standard output, so the JSON status moves to standard error.
    let status_to_stderr = match &cli.command {
        Command::Export(args) => output::is_stdout(&args.output),
        Command::Relatedness(args) => output::is_stdout(&args.out),
        Command::Ld(args) => {
            output::is_stdout(&args.out)
                || args
                    .matrix
                    .export_matrix
                    .as_deref()
                    .is_some_and(output::is_stdout)
        }
        Command::Stats(args) => args.out.as_deref().is_some_and(output::is_stdout),
        Command::Qc(args) => {
            args.out.as_deref().is_some_and(output::is_stdout)
                || args.site_out.as_deref().is_some_and(output::is_stdout)
                || args.trio_out.as_deref().is_some_and(output::is_stdout)
        }
        Command::Pca(args) => output::is_stdout(&args.out),
        Command::Ancestry(args) => output::is_stdout(&args.out),
        Command::SexCheck(args) => output::is_stdout(&args.out),
        Command::GeneTest(args) => output::is_stdout(&args.out),
        Command::MetaGene(args) => output::is_stdout(&args.out),
        Command::CompoundHet(args) => output::is_stdout(&args.out),
        Command::DeNovo(args) => output::is_stdout(&args.out),
        Command::Roh(args) => output::is_stdout(&args.out),
        Command::Upd(args) => output::is_stdout(&args.out),
        Command::Heteroplasmy(args) => output::is_stdout(&args.out),
        Command::Diagnose(args) => output::is_stdout(&args.out),
        Command::Tr(args) => match &args.command {
            cmd_tr::TrCommand::Query(q) => output::is_stdout(&q.out),
            cmd_tr::TrCommand::Stats(s) => output::is_stdout(&s.out),
            cmd_tr::TrCommand::Trios(t) => output::is_stdout(&t.out),
            cmd_tr::TrCommand::Ingest(_) => false,
        },
        Command::Meth(args) => match &args.command {
            cmd_meth::MethCommand::Query(q) => output::is_stdout(&q.out),
            cmd_meth::MethCommand::Assoc(a) => output::is_stdout(&a.out),
            cmd_meth::MethCommand::Ingest(_) => false,
        },
        Command::Samples(args) => args.out.as_deref().is_some_and(output::is_stdout),
        Command::Coverage(args) => args.out.as_deref().is_some_and(output::is_stdout),
        Command::Callsets(args) => args.out.as_deref().is_some_and(output::is_stdout),
        Command::Gwas(args) => args.out.as_deref().is_some_and(output::is_stdout),
        Command::Query(args) => args.out.as_deref().is_some_and(output::is_stdout),
        Command::Sql(args) => args.out.as_deref().is_some_and(output::is_stdout),
        _ => false,
    };

    // Its answer can be long and is written by the command.
    let is_written = match &cli.command {
        Command::Query(args) => {
            matches!(cmd_read::query_mode(args), Ok(args::QueryModeArg::Carriers))
        }
        Command::Sql(args) => args.out.is_none(),
        _ => false,
    };

    let record = cli.run_record.clone();
    let record = record.map(|path| RunRecord::start(path, &definition, &matches));
    let result = match record.transpose() {
        Ok(record) => Box::pin(dispatch(cli.command)).await.and_then(|status| {
            record.map_or(Ok(()), |r| r.finish(&status))?;
            Ok(status)
        }),
        Err(err) => Err(err),
    };
    match result {
        Ok(_) if is_written => ExitCode::SUCCESS,
        // Tables for a person at a terminal.
        Ok(serde_json::Value::String(text)) => text_table::print(&text),
        Ok(value) => match serde_json::to_string_pretty(&value) {
            Ok(text) if status_to_stderr => {
                eprintln!("{text}");
                ExitCode::SUCCESS
            }
            Ok(text) => text_table::print(&format!("{text}\n")),
            Err(err) => {
                eprintln!("warptile: failed to format JSON output: {err}");
                ExitCode::FAILURE
            }
        },
        Err(err) => {
            eprintln!("warptile error: {err}");
            ExitCode::FAILURE
        }
    }
}

async fn dispatch(command: Command) -> Result<serde_json::Value, CoreError> {
    match command {
        Command::Init(args) => cmd_write::run_init(&args).await,
        Command::Ingest(args) => Box::pin(cmd_write::run_ingest(&args)).await,
        Command::Replace(args) => cmd_replace::run_replace(&args).await,
        Command::Delete(args) => cmd_write::run_delete(&args).await,
        Command::Query(args) => cmd_read::run_query(&args).await,
        Command::An(args) => cmd_read::run_an(&args).await,
        Command::Annotate(args) => cmd_annotate::run_annotate(&args).await,
        Command::Export(args) => Box::pin(cmd_export::run_export(&args)).await,
        Command::Cleanup(args) => cleanup::run_cleanup(&args).await,
        Command::Compact(args) => cmd_write::run_compact(&args).await,
        Command::Inspect(args) => cmd_read::run_inspect(&args).await,
        Command::Bench(args) => cmd_read::run_bench(&args).await,
        Command::Prs(args) => cmd_analytics::run_prs(&args).await,
        Command::Gwas(mut args) => {
            args.loco.context_min_depth = args.traits.min_depth;
            args.loco.context_coverage_dir = args.access.local_state_root().ok().map(|root| {
                root.join(store_lock::META_DIR)
                    .join(store_meta::COVERAGE_DIR)
            });
            args.loco
                .context_genotypes
                .clone_from(&args.traits.genotypes);
            args.loco.context_define.clone_from(&args.filter.define);
            args.loco
                .context_definition_files
                .clone_from(&args.filter.definitions);
            cmd_analytics::run_gwas(&args).await
        }
        Command::Samples(args) => cmd_samples::run_samples(&args).await,
        Command::Callsets(args) => Box::pin(cmd_callsets::run_callsets(&args)).await,
        Command::Coverage(args) => cmd_coverage::run_coverage(&args).await,
        Command::Fields(args) => cmd_fields::run_fields(&args).await,
        Command::Regions(args) => cmd_regions::run_regions(&args).await,
        Command::Relatedness(args) => cmd_relatedness::run_relatedness(&args).await,
        Command::Ld(args) => cmd_ld::run_ld(&args).await,
        Command::Pca(args) => cmd_pca::run_pca(&args).await,
        Command::Ancestry(args) => cmd_ancestry::run_ancestry(&args).await,
        Command::SexCheck(args) => cmd_sex::run_sex_check(&args).await,
        Command::GeneTest(mut args) => {
            args.loco.context_min_depth = args.traits.min_depth;
            args.loco.context_coverage_dir = args.access.local_state_root().ok().map(|root| {
                root.join(store_lock::META_DIR)
                    .join(store_meta::COVERAGE_DIR)
            });
            args.loco
                .context_genotypes
                .clone_from(&args.traits.genotypes);
            args.loco.context_define.clone_from(&args.filter.define);
            args.loco
                .context_definition_files
                .clone_from(&args.filter.definitions);
            cmd_gene_test::run_gene_test(&mut args).await
        }
        Command::MetaGene(args) => cmd_meta::run_meta_gene(&args),
        Command::CompoundHet(args) => cmd_compound_het::run_compound_het(&args).await,
        Command::DeNovo(args) => cmd_de_novo::run_de_novo(&args).await,
        Command::Roh(args) => cmd_roh::run_roh(&args).await,
        Command::Upd(args) => cmd_upd::run_upd(&args).await,
        Command::Heteroplasmy(args) => cmd_heteroplasmy::run_heteroplasmy(&args).await,
        Command::Tr(args) => cmd_tr::run_tr(&args).await,
        Command::Meth(args) => cmd_meth::run_meth(&args).await,
        Command::Diagnose(args) => cmd_diagnose::run_diagnose(&args).await,
        Command::Serve(args) => cmd_serve::run_serve(&args).await,
        Command::Gbz(args) => cmd_gbz::run_gbz(&args),
        Command::Pon(args) => cmd_pon::run_pon(&args),
        Command::Somatic(args) => cmd_somatic::run_somatic(&args),
        Command::Stats(args) => cmd_stats::run_stats(&args).await,
        Command::Qc(args) => cmd_qc::run_qc(&args).await,
        Command::Migrate(args) => cmd_migrate::run_migrate(&args).await,
        Command::Sql(args) => cmd_sql::run_sql(&args).await,
    }
}

fn init_tracing(verbosity: u8) {
    let default_level = match verbosity {
        0 => "warn",
        1 => "info",
        2 => "debug",
        _ => "trace",
    };
    let filter =
        EnvFilter::try_from_default_env().unwrap_or_else(|_| EnvFilter::new(default_level));
    let _ = tracing_subscriber::fmt()
        .with_env_filter(filter)
        .with_writer(std::io::stderr)
        .try_init();
}
