//! `warptile export --format vrs`: GA4GH `VRS` identifiers of the alleles of a store.

use std::collections::BTreeSet;
use std::io::{BufRead as _, Write as _};
use std::path::Path;

use rayon::prelude::*;
use serde_json::json;
use tracing::warn;
use warptile_core::vrs::{VrsAllele, VrsState, refget_accession};
use warptile_core::{ContigId, CoreError};
use warptile_io::{CohortVariantSite, encode_uid_hex, open_text};

use crate::args_export::ExportArgs;
use crate::cohort_scan::select_sites;
use crate::output::OutputFile;
use crate::selection::SelectedAlleles;
use crate::store_meta::StoreMeta;

const HEADER: &str = "CHROM\tPOS\tREF\tALT\tALLELE_UID\tVRS_ALLELE_ID\tREFGET_ACCESSION\tVRS_START\t\
     VRS_END\tVRS_SEQUENCE\tVRS_LENGTH\tVRS_REPEAT_UNIT\n";
/// Alleles formatted together.
const SITES_PER_CHUNK: usize = 4096;

/// Counts of alleles without an identifier.
#[derive(Default)]
struct Without {
    /// The reference has other bases at the position.
    mismatched: usize,
    /// Symbolic alleles.
    symbolic: usize,
}

/// Writes one line per allele, in the order of the contigs in the reference.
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
            "--format vrs needs --reference with the genome in FASTA format".to_owned(),
        )
    })?;
    let sites = select_sites(meta, &args.regions, selected)?;
    let contigs: BTreeSet<ContigId> = sites.iter().map(|s| s.contig).collect();
    let mut file = OutputFile::create(&args.output)?;
    let failed = |e| CoreError::Storage(format!("write {}: {e}", args.output.display()));
    file.write_all(HEADER.as_bytes()).map_err(failed)?;
    let mut without = Without::default();
    let mut written = 0_usize;
    let mut found = BTreeSet::new();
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
        let accession = refget_accession(sequence);
        let chrom = meta.contigs.name_or_fallback(contig);
        let parts = here.par_chunks(SITES_PER_CHUNK);
        let parts: Vec<(String, Without)> = parts
            .map(|sites| lines(&chrom, &accession, sequence, sites))
            .collect();
        for (text, part) in parts {
            file.write_all(text.as_bytes()).map_err(failed)?;
            without.mismatched = without.mismatched.saturating_add(part.mismatched);
            without.symbolic = without.symbolic.saturating_add(part.symbolic);
        }
        written = written.saturating_add(here.len());
        Ok(())
    })?;
    let identified = written
        .saturating_sub(without.mismatched)
        .saturating_sub(without.symbolic);
    if without.mismatched > identified || written == 0 {
        return Err(CoreError::Codec(format!(
            "{} does not fit the store: REF differs from it for {} alleles, and {} of {} alleles are \
             on its contigs",
            reference.display(),
            without.mismatched,
            written,
            sites.len()
        )));
    }
    if without.mismatched > 0 {
        warn!(
            "REF of {} alleles differs from the reference; they have no identifier",
            without.mismatched
        );
    }
    file.commit()?;
    Ok(json!({
        "status": "exported",
        "format": "vrs",
        "vrs_version": "2.0",
        "alleles": written,
        "identified": identified,
        "ref_differs": without.mismatched,
        "symbolic": without.symbolic,
        "on_contigs_without_sequence": sites.len().saturating_sub(written),
        "output": args.output.display().to_string(),
    }))
}

fn lines(
    chrom: &str,
    accession: &str,
    sequence: &[u8],
    sites: &[CohortVariantSite],
) -> (String, Without) {
    use std::fmt::Write as _;
    let mut text = String::new();
    let mut without = Without::default();
    for site in sites {
        let alleles = [&site.ref_bases, &site.alt_bases].map(|a| a.to_ascii_uppercase());
        let [reference, alt] = &alleles;
        // Formatting into a `String` cannot fail.
        let _ = write!(
            text,
            "{chrom}\t{}\t{}\t{}\t{}\t",
            u64::from(site.pos_0based) + 1,
            String::from_utf8_lossy(&site.ref_bases),
            String::from_utf8_lossy(&site.alt_bases),
            encode_uid_hex(&site.allele_uid)
        );
        let is_sequence = |t: &Vec<u8>| !t.is_empty() && t.iter().all(u8::is_ascii_alphabetic);
        let start = usize::try_from(site.pos_0based).unwrap_or(usize::MAX);
        let allele = if alleles.iter().all(is_sequence) {
            let allele = VrsAllele::new(sequence, start, reference, alt);
            without.mismatched = without
                .mismatched
                .saturating_add(usize::from(allele.is_none()));
            allele
        } else {
            without.symbolic = without.symbolic.saturating_add(1);
            None
        };
        let Some(allele) = allele else {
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
    (text, without)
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
