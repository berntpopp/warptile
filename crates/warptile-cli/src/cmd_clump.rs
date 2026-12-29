//! `warptile ld --clump`: groups of associated alleles.

use std::collections::{BTreeMap, HashMap};
use std::fmt::Write as _;
use std::io::{BufRead as _, BufReader};
use std::path::Path;
use warptile_analytics::AnalyticsEngine;

use serde_json::json;
use tracing::warn;
use warptile_analytics::{ClumpRule, SitePlan};
use warptile_catalog::WarptileEngine;
use warptile_core::{AlleleUid, CoreError};

use crate::analytics_input::find_named;
use crate::args_pca::{ClumpArgs, LdArgs};
use crate::cmd_analytics::set;
use crate::cmd_ld::for_each_name;
use crate::cmd_relatedness::write_file;
use crate::count_basis::state_basis;
use crate::pca_loadings::by_window;
use crate::store_meta::StoreMeta;

const HEADER: &str = "CHROM\tPOS\tREF\tALT\tP\tMEMBERS\tMEMBER_ALLELES\n";

fn rule(args: &ClumpArgs) -> Result<ClumpRule, CoreError> {
    let parts = [args.clump_p1, args.clump_p2, args.clump_r2];
    let bases = (args.clump_kb * 1_000.0).round();
    let is_wrong = parts.iter().any(|v| !(0.0..=1.0).contains(v)) || !(0.0..=1e9).contains(&bases);
    if is_wrong || args.clump_p1 > args.clump_p2 {
        return Err(CoreError::Codec(
            "--clump-p1, --clump-p2 and --clump-r2 are numbers from 0 to 1, the first not above the \
             second, and --clump-kb from 0 to 1000000"
                .to_owned(),
        ));
    }
    #[expect(
        clippy::cast_possible_truncation,
        clippy::cast_sign_loss,
        reason = "checked above"
    )]
    let bases = bases as u32;
    Ok(ClumpRule {
        index_p: args.clump_p1,
        bases,
        min_r2: args.clump_r2,
    })
}

/// Alleles of a table with their p-values.
type Associated = Vec<([String; 4], f64)>;

/// Reads the lines of a table with a p-value up to `most`.
fn read_table(path: &Path, wanted: Option<&str>, most: f64) -> Result<Associated, CoreError> {
    let bad = |what: &str| CoreError::Codec(format!("{}: {what}", path.display()));
    let unread = |e: std::io::Error| CoreError::Storage(format!("read {}: {e}", path.display()));
    let mut lines = BufReader::new(std::fs::File::open(path).map_err(unread)?).lines();
    let header = lines
        .next()
        .transpose()
        .map_err(unread)?
        .unwrap_or_default();
    let header: Vec<&str> = header.trim_start_matches('#').split('\t').collect();
    let column = |name: &str| header.iter().position(|column| *column == name);
    let needed = |name: &str| column(name).ok_or_else(|| bad(&format!("no column {name}")));
    let columns = [
        needed("CHROM")?,
        needed("POS")?,
        needed("REF")?,
        needed("ALT")?,
    ];
    let (p_column, trait_column) = (needed("P")?, column("TRAIT"));
    let mut only: Option<String> = wanted.map(ToOwned::to_owned);
    let mut out = Associated::new();
    let mut is_known = false;
    for (nth, line) in lines.enumerate() {
        let line = line.map_err(unread)?;
        let fields: Vec<&str> = line.split('\t').collect();
        let field = |column: usize| {
            let line = nth.saturating_add(2);
            let field = fields.get(column).copied();
            field.ok_or_else(|| bad(&format!("line {line} has too few columns")))
        };
        if let Some(column) = trait_column {
            let own = field(column)?;
            match &only {
                Some(only) if only == own => {}
                Some(_) if wanted.is_some() => continue,
                Some(_) => return Err(bad("several traits: choose one with --trait")),
                None => only = Some(own.to_owned()),
            }
        }
        is_known = true;
        // Alleles that could not be tested have no p-value.
        let Some(p) = field(p_column)?.parse::<f64>().ok().filter(|p| *p <= most) else {
            continue;
        };
        let [chrom, pos, reference, alt] = columns.map(field);
        let allele = [chrom?, pos?, reference?, alt?].map(ToOwned::to_owned);
        out.push((allele, p));
    }
    match wanted {
        Some(name) if !is_known || trait_column.is_none() => {
            Err(bad(&format!("no trait {name:?}")))
        }
        _ => Ok(out),
    }
}

/// Groups the alleles of `table` and writes a line for each group.
///
/// # Errors
/// Returns [`CoreError::Codec`] on wrong options or a malformed table, [`CoreError::NotFound`] if the
/// store does not have an allele, and query and write errors.
pub fn run_clump(
    table: &Path,
    args: &LdArgs,
    mut plan: SitePlan,
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
) -> Result<serde_json::Value, CoreError> {
    let rule = rule(&args.clumping)?;
    let listed = read_table(
        table,
        args.clumping.trait_name.as_deref(),
        args.clumping.clump_p2,
    )?;
    let as_listed: Vec<[&str; 4]> = listed
        .iter()
        .map(|(allele, _)| allele.each_ref().map(String::as_str))
        .collect();
    let mut p_values: BTreeMap<AlleleUid, f64> = BTreeMap::new();
    for ((name, (_, p)), (uid, is_known)) in as_listed
        .iter()
        .zip(&listed)
        .zip(find_named(&as_listed, meta)?)
    {
        let uid = uid.filter(|_| is_known);
        let uid = uid.ok_or_else(|| CoreError::NotFound(format!("allele {}", name.join(":"))))?;
        p_values.insert(uid, *p);
    }
    let alleles = by_window(p_values.keys());
    plan.keep_alleles(alleles.clone());
    plan.share_positions();
    let samples = plan.subjects().len();
    let (clumps, found) = engine.clump(plan, &p_values, &rule)?;
    let left_out = p_values.len().saturating_sub(found);
    if left_out > 0 {
        warn!("{left_out} alleles outside of the autosomes or of --contig are in no group");
    }
    let mut names: HashMap<AlleleUid, String> = HashMap::with_capacity(p_values.len());
    for_each_name(&alleles, meta, |uid, name| {
        names.insert(*uid, name.to_owned());
    })?;
    let name = |uid: &AlleleUid| names.get(uid).map_or("", String::as_str);
    let mut text = String::from(HEADER);
    for clump in &clumps {
        let members: Vec<String> = clump
            .members
            .iter()
            .map(|uid| name(uid).replace('\t', ":"))
            .collect();
        let list = if members.is_empty() {
            ".".to_owned()
        } else {
            members.join(",")
        };
        let p = p_values.get(&clump.index).copied().unwrap_or(1.0);
        // Formatting into a `String` cannot fail.
        let _ = writeln!(
            text,
            "{}\t{p:e}\t{}\t{list}",
            name(&clump.index),
            members.len()
        );
    }
    write_file(&args.out, &text)?;
    let mut result = json!({
        "samples": samples,
        "alleles": found,
        "alleles_left_out": left_out,
        "clumps": clumps.len(),
        "out": args.out.display().to_string(),
    });
    set(&mut result, "clump_r2", json!(rule.min_r2));
    state_basis(engine, &mut result);
    Ok(result)
}
