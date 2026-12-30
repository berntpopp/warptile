//! `warptile export --format vrs` / `--format vrs-jsonl`: GA4GH `VRS` 2.0 identifiers (`Allele`
//! and paired `BND` `Adjacency`) for the alleles of a store.

use std::collections::{BTreeMap, BTreeSet};
use std::io::{BufRead as _, Write as _};
use std::path::Path;

use rayon::prelude::*;
use serde_json::json;
use tracing::warn;
use warptile_catalog::allele_linear_locus;
use warptile_core::vrs::{VrsAdjacency, VrsAllele, VrsState, refget_accession};
use warptile_core::{ContigId, CoreError};
use warptile_io::{CohortVariantSite, encode_uid_hex, open_text};

use crate::args_export::{ExportArgs, ExportFormatArg};
use crate::cohort_scan::select_sites;
use crate::compound_pairs::is_symbolic_del;
use crate::output::OutputFile;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

const HEADER: &str = "CHROM\tPOS\tREF\tALT\tALLELE_UID\tVRS_ALLELE_ID\tREFGET_ACCESSION\tVRS_START\t\
     VRS_END\tVRS_SEQUENCE\tVRS_LENGTH\tVRS_REPEAT_UNIT\n";
/// Alleles formatted together.
const SITES_PER_CHUNK: usize = 4096;

/// Counts of alleles without an identifier, plus emitted `Adjacency` and precise `<DEL>` counts.
#[derive(Default)]
struct Tally {
    /// The reference has other bases at the position.
    mismatched: usize,
    /// Symbolic or BND alleles not resolved to a VRS `Allele` or `Adjacency`.
    symbolic: usize,
    /// Symbolic `<DEL>` alleles resolved via `--precise-symbolic`.
    precise_symbolic_del: usize,
    /// Paired `BND` `Adjacency` objects emitted (JSONL only).
    adjacencies: usize,
}

/// Writes VRS 2.0 TSV (`--format vrs`) or JSON Lines (`--format vrs-jsonl`), in reference contig
/// order.
///
/// # Errors
/// Returns [`CoreError::Codec`] without a reference or if it does not fit the store, and read and
/// write errors.
pub fn export_vrs(
    meta: &StoreMeta,
    args: &ExportArgs,
    selected: Option<&SelectedAlleles>,
) -> Result<serde_json::Value, CoreError> {
    let reference = args.reference.as_deref().ok_or_else(|| {
        CoreError::Codec(
            "--format vrs / vrs-jsonl needs --reference with the genome in FASTA format".to_owned(),
        )
    })?;
    let jsonl = args.format == ExportFormatArg::VrsJsonl;
    let sites = select_sites(meta, &args.regions, selected)?;
    let contigs: BTreeSet<ContigId> = sites.iter().map(|s| s.contig).collect();

    let accessions = if jsonl {
        prepass_accessions(reference)?
    } else {
        BTreeMap::new()
    };

    let mut file = OutputFile::create(&args.output)?;
    let failed = |e| CoreError::Storage(format!("write {}: {e}", args.output.display()));
    if !jsonl {
        file.write_all(HEADER.as_bytes()).map_err(failed)?;
    }
    let mut tally = Tally::default();
    let mut written = 0_usize;
    let mut found = BTreeSet::new();
    let mut seen_adjacencies = BTreeSet::new();
    for_each_sequence(reference, |name, sequence| {
        let Some(contig) = meta.contigs.id_of(name).filter(|c| contigs.contains(c)) else {
            return Ok(());
        };
        if !found.insert(contig) {
            return Err(CoreError::Codec(format!(
                "{}: contig {name} occurs twice",
                reference.display()
            )));
        }
        let first = sites.partition_point(|s| s.contig < contig);
        let last = sites.partition_point(|s| s.contig <= contig);
        let here = sites.get(first..last).unwrap_or_default();
        let accession = accessions
            .get(name)
            .cloned()
            .unwrap_or_else(|| refget_accession(sequence));
        let chrom = meta.contigs.name_or_fallback(contig);
        if jsonl {
            let text = jsonl_lines(
                &accession,
                sequence,
                here,
                args.precise_symbolic,
                &accessions,
                &mut seen_adjacencies,
                &mut tally,
            );
            file.write_all(text.as_bytes()).map_err(failed)?;
        } else {
            let parts: Vec<(String, Tally)> = here
                .par_chunks(SITES_PER_CHUNK)
                .map(|chunk| tsv_lines(&chrom, &accession, sequence, chunk, args.precise_symbolic))
                .collect();
            for (text, part) in parts {
                file.write_all(text.as_bytes()).map_err(failed)?;
                tally.mismatched = tally.mismatched.saturating_add(part.mismatched);
                tally.symbolic = tally.symbolic.saturating_add(part.symbolic);
                tally.precise_symbolic_del = tally
                    .precise_symbolic_del
                    .saturating_add(part.precise_symbolic_del);
            }
        }
        written = written.saturating_add(here.len());
        Ok(())
    })?;
    let identified = written
        .saturating_sub(tally.mismatched)
        .saturating_sub(tally.symbolic);
    if tally.mismatched > identified.saturating_add(tally.adjacencies) || written == 0 {
        return Err(CoreError::Codec(format!(
            "{} does not fit the store: REF differs from it for {} alleles, and {} of {} alleles \
             are on its contigs",
            reference.display(),
            tally.mismatched,
            written,
            sites.len()
        )));
    }
    file.commit()?;
    Ok(build_export_status(
        args,
        jsonl,
        written,
        identified,
        sites.len(),
        &tally,
    ))
}

fn build_export_status(
    args: &ExportArgs,
    jsonl: bool,
    written: usize,
    identified: usize,
    total_sites: usize,
    tally: &Tally,
) -> serde_json::Value {
    if tally.mismatched > 0 {
        warn!(
            "REF of {} alleles differs from the reference; they have no identifier",
            tally.mismatched
        );
    }
    if tally.precise_symbolic_del > 0 {
        warn!(
            "--precise-symbolic emitted {} VRS 2.0 Allele IDs for symbolic <DEL> sites; \
             cohort site metadata does not store VCF INFO/IMPRECISE or CIPOS/CIEND, so ensure \
             imprecise calls are filtered before ingest or with --where",
            tally.precise_symbolic_del
        );
    }
    let mut status = json!({
        "status": "exported",
        "format": if jsonl { "vrs-jsonl" } else { "vrs" },
        "vrs_version": "2.0",
        "alleles": written,
        "identified": identified,
        "ref_differs": tally.mismatched,
        "symbolic": tally.symbolic,
        "on_contigs_without_sequence": total_sites.saturating_sub(written),
        "output": args.output.display().to_string(),
    });
    if let Some(obj) = status.as_object_mut() {
        if args.precise_symbolic {
            obj.insert(
                "precise_symbolic_del".to_owned(),
                json!(tally.precise_symbolic_del),
            );
        }
        if jsonl {
            obj.insert("adjacencies".to_owned(), json!(tally.adjacencies));
        }
    }
    status
}

/// Streaming `SQ.*` pre-pass for `--format vrs-jsonl` so cross-contig `BND` mates resolve their
/// Refget accessions without holding contig sequences in memory.
fn prepass_accessions(reference: &Path) -> Result<BTreeMap<String, String>, CoreError> {
    let mut map = BTreeMap::new();
    for_each_sequence(reference, |name, sequence| {
        map.insert(name.to_owned(), refget_accession(sequence));
        Ok(())
    })?;
    Ok(map)
}

fn resolve_site_allele(
    sequence: &[u8],
    site: &CohortVariantSite,
    reference: &[u8],
    alt: &[u8],
    precise_symbolic: bool,
    tally: &mut Tally,
) -> Option<VrsAllele> {
    let is_sequence = |t: &[u8]| !t.is_empty() && t.iter().all(u8::is_ascii_alphabetic);
    let start = usize::try_from(site.pos_0based).unwrap_or(usize::MAX);
    if is_sequence(reference) && is_sequence(alt) {
        let allele = VrsAllele::new(sequence, start, reference, alt);
        tally.mismatched = tally
            .mismatched
            .saturating_add(usize::from(allele.is_none()));
        return allele;
    }
    if precise_symbolic
        && is_sequence(reference)
        && is_symbolic_del(alt)
        && let Some((_, _, span)) = allele_linear_locus(&site.allele_uid)
        && let Ok(span_usize) = usize::try_from(span)
        && span_usize > reference.len()
    {
        let allele = VrsAllele::from_precise_deletion(sequence, start, reference, span_usize);
        if allele.is_some() {
            tally.precise_symbolic_del = tally.precise_symbolic_del.saturating_add(1);
        } else {
            tally.mismatched = tally.mismatched.saturating_add(1);
        }
        return allele;
    }
    tally.symbolic = tally.symbolic.saturating_add(1);
    None
}

fn tsv_lines(
    chrom: &str,
    accession: &str,
    sequence: &[u8],
    sites: &[CohortVariantSite],
    precise_symbolic: bool,
) -> (String, Tally) {
    use std::fmt::Write as _;
    let mut text = String::new();
    let mut tally = Tally::default();
    for site in sites {
        let reference = site.ref_bases.to_ascii_uppercase();
        let alt = site.alt_bases.to_ascii_uppercase();
        // Formatting into a `String` cannot fail.
        let _ = write!(
            text,
            "{chrom}\t{}\t{}\t{}\t{}\t",
            u64::from(site.pos_0based) + 1,
            String::from_utf8_lossy(&site.ref_bases),
            String::from_utf8_lossy(&site.alt_bases),
            encode_uid_hex(&site.allele_uid)
        );
        let Some(allele) = resolve_site_allele(
            sequence,
            site,
            &reference,
            &alt,
            precise_symbolic,
            &mut tally,
        ) else {
            text.push_str("NA\tNA\tNA\tNA\tNA\tNA\tNA\n");
            continue;
        };
        let id = allele.identifier(accession);
        let _ = write!(
            text,
            "{id}\t{accession}\t{}\t{}\t",
            allele.start, allele.end
        );
        let _ = match &allele.state {
            VrsState::Literal(bases) => {
                writeln!(text, "{}\tNA\tNA", String::from_utf8_lossy(bases))
            }
            VrsState::ReferenceLength { length, unit } => writeln!(text, "NA\t{length}\t{unit}"),
        };
    }
    (text, tally)
}

fn jsonl_lines(
    accession: &str,
    sequence: &[u8],
    sites: &[CohortVariantSite],
    precise_symbolic: bool,
    accessions: &BTreeMap<String, String>,
    seen_adjacencies: &mut BTreeSet<String>,
    tally: &mut Tally,
) -> String {
    let mut text = String::new();
    for site in sites {
        let reference = site.ref_bases.to_ascii_uppercase();
        let alt_upper = site.alt_bases.to_ascii_uppercase();
        if (site.alt_bases.contains(&b'[') || site.alt_bases.contains(&b']'))
            && let Some(adj) = VrsAdjacency::from_vcf_bnd(
                accession,
                site.pos_0based,
                &reference,
                &site.alt_bases,
                |mate| accessions.get(mate).cloned(),
            )
        {
            let id = adj.identifier();
            if seen_adjacencies.insert(id) {
                text.push_str(&adj.to_vrs2_json().to_string());
                text.push('\n');
                tally.adjacencies = tally.adjacencies.saturating_add(1);
            }
            continue;
        }
        if let Some(allele) = resolve_site_allele(
            sequence,
            site,
            &reference,
            &alt_upper,
            precise_symbolic,
            tally,
        ) {
            text.push_str(&allele.to_vrs2_json(accession).to_string());
            text.push('\n');
        }
    }
    text
}

/// Calls `visit` with the name and the bases in upper case of each sequence of a FASTA file, one at
/// a time.
fn for_each_sequence(
    path: &Path,
    mut visit: impl FnMut(&str, &[u8]) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut reader = open_text(path)?;
    let mut name: Option<String> = None;
    let mut sequence: Vec<u8> = Vec::new();
    let mut line: Vec<u8> = Vec::new();
    loop {
        line.clear();
        let read = reader.read_until(b'\n', &mut line);
        let read = read.map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        let text = line.trim_ascii_end();
        if read > 0 && !text.starts_with(b">") {
            if name.is_none() && !text.is_empty() {
                return Err(CoreError::Codec(format!(
                    "{} is not a FASTA file",
                    path.display()
                )));
            }
            sequence.extend(text.iter().map(u8::to_ascii_uppercase));
            continue;
        }
        if let Some(name) = &name {
            visit(name, &sequence)?;
        }
        if read == 0 {
            return Ok(());
        }
        sequence.clear();
        let words = text.get(1..).unwrap_or_default();
        let word = words.split(u8::is_ascii_whitespace).next();
        name = word.map(|w| String::from_utf8_lossy(w).into_owned());
    }
}
