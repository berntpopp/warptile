//! Per-allele cohort summary table written by `warptile query --mode summary --out`.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::fs::File;
use std::io::{BufWriter, Write as _};
use std::path::Path;

use warptile_catalog::RegionSiteSummary;
use warptile_core::{ContigId, CoreError};

use crate::store_meta::StoreMeta;

/// Column names. `AN` is the VCF allele number, which includes `*` alleles; `AN_NON_STAR` and
/// `STAR_AC` split it.
const HEADER: &str = "CHROM\tPOS\tREF\tALT\tAC\tAN\tAF\tCARRIERS\tHOM_ALT\tHWE_MID_P\tINBREEDING_F\tAN_NON_STAR\tSTAR_AC\n";

/// Bound on the formatted count columns kept for reuse.
const MAX_CACHED_TAILS: usize = 65_536;

/// Alleles left out of the table because the store holds no `REF`/`ALT` for them.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct UnresolvedAlleles {
    /// Every allele without `REF`/`ALT`.
    pub total: u64,
    /// Those among them with at least one carrier.
    pub carried: u64,
}

/// Writes one row per allele of `rows`, which must be sorted by position.
///
/// `HWE_MID_P` and `INBREEDING_F` are `NA` when no subject qualifies for the test.
///
/// # Errors
/// Returns [`CoreError::Storage`] when the file cannot be written.
pub fn write_region_summary_tsv(
    out_path: &Path,
    contig: ContigId,
    meta: &StoreMeta,
    rows: &[RegionSiteSummary],
) -> Result<UnresolvedAlleles, CoreError> {
    let io_err =
        |e: std::io::Error| CoreError::Storage(format!("write {}: {e}", out_path.display()));
    let mut writer = BufWriter::with_capacity(1 << 20, File::create(out_path).map_err(io_err)?);
    writer.write_all(HEADER.as_bytes()).map_err(io_err)?;
    let chrom = meta.contigs.name_or_fallback(contig);
    let mut unresolved = UnresolvedAlleles::default();
    let mut line = String::new();
    // Most alleles are rare, so the same counts recur many times.
    let mut tails: HashMap<[u64; 9], String> = HashMap::new();
    // Sites and rows are both sorted by position, so one forward pass pairs them.
    let mut sites = meta.sites_from(contig, rows.first().map_or(0, |r| r.pos_0based));
    for row in rows {
        while let Some((first, rest)) = sites.split_first()
            && first.contig == contig
            && first.pos_0based < row.pos_0based
        {
            sites = rest;
        }
        let site = sites
            .iter()
            .take_while(|s| s.contig == contig && s.pos_0based == row.pos_0based)
            .find(|s| s.allele_uid == row.allele_uid);
        let Some(site) = site else {
            unresolved.total += 1;
            unresolved.carried += u64::from(row.ac > 0);
            continue;
        };
        line.clear();
        line.push_str(&chrom);
        push_uint(&mut line, u64::from(row.pos_0based) + 1);
        line.push('\t');
        line.push_str(&String::from_utf8_lossy(&site.ref_bases));
        line.push('\t');
        line.push_str(&String::from_utf8_lossy(&site.alt_bases));
        if tails.len() >= MAX_CACHED_TAILS {
            tails.clear();
        }
        let tail = tails
            .entry(count_key(row))
            .or_insert_with(|| count_columns(row));
        line.push_str(tail);
        line.push('\n');
        writer.write_all(line.as_bytes()).map_err(io_err)?;
    }
    writer.flush().map_err(io_err)?;
    Ok(unresolved)
}

/// Every count of `row`; the statistics are functions of them.
const fn count_key(row: &RegionSiteSummary) -> [u64; 9] {
    [
        row.ac,
        row.an_total_with_star,
        row.carrier_subjects,
        row.hom_alt_subjects,
        row.hwe_hom_ref,
        row.hwe_het,
        row.hwe_hom_alt,
        row.an_non_star,
        row.star_ac,
    ]
}

/// The columns from `AC` onwards, each preceded by a tab.
fn count_columns(row: &RegionSiteSummary) -> String {
    let mut out = String::with_capacity(80);
    push_uint(&mut out, row.ac);
    push_uint(&mut out, row.an_total_with_star);
    // Formatting into a `String` cannot fail.
    let _ = write!(out, "\t{:.6}", frequency(row));
    push_uint(&mut out, row.carrier_subjects);
    push_uint(&mut out, row.hom_alt_subjects);
    if row.hwe_hom_ref + row.hwe_het + row.hwe_hom_alt == 0 {
        out.push_str("\tNA");
    } else {
        let _ = write!(out, "\t{:.6e}", row.hwe_mid_p);
    }
    match row.inbreeding_f {
        Some(f) => {
            let _ = write!(out, "\t{f:.6}");
        }
        None => out.push_str("\tNA"),
    }
    push_uint(&mut out, row.an_non_star);
    push_uint(&mut out, row.star_ac);
    out
}

fn frequency(row: &RegionSiteSummary) -> f64 {
    if row.an_total_with_star == 0 {
        return 0.0;
    }
    count_to_f64(row.ac) / count_to_f64(row.an_total_with_star)
}

/// Exact for every count below 2^53.
fn count_to_f64(value: u64) -> f64 {
    let hi = u32::try_from(value >> 32).unwrap_or(u32::MAX);
    let lo = u32::try_from(value & u64::from(u32::MAX)).unwrap_or(u32::MAX);
    f64::from(hi) * 4_294_967_296.0 + f64::from(lo)
}

/// Appends a tab and `value` in decimal.
fn push_uint(line: &mut String, value: u64) {
    line.push('\t');
    let _ = write!(line, "{value}");
}
