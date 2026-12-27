//! `warptile callsets --compare`: how the genotypes of two stored callsets differ.

use std::collections::BTreeSet;
use std::io::Write as _;

use serde_json::{Value, json};
use warptile_catalog::WarptileEngine;
use warptile_core::{
    CallsetId, CapsuleVariantRecord, ContigId, CoreError, GenotypeCall, VariantClass,
};
use warptile_io::{CohortVariantSite, ContigCalls, StoredCall};

use crate::args::technology_name;
use crate::args_catalog::CallsetsArgs;
use crate::output::OutputFile;
use crate::sample_columns::Sample;
use crate::slot_view::{self, Copies};
use crate::store_meta::StoreMeta;
use crate::store_meta_bin::extract_cohort_site;
use crate::store_open::open_store_for_read;
use crate::versions::CapsuleSource;

const HEADER: &str = "CHROM\tPOS\tREF\tALT\tCLASS\tDIFFERENCE\tGT_1\tGT_2\n";

/// Alleles by class.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
struct Counts {
    snv: u64,
    indel: u64,
    other: u64,
}

impl Counts {
    const fn add(&mut self, class: VariantClass) {
        let count = match class {
            VariantClass::Snv => &mut self.snv,
            VariantClass::SmallIndel => &mut self.indel,
            _ => &mut self.other,
        };
        *count = count.saturating_add(1);
    }

    fn report(self) -> Value {
        json!({
            "snv": self.snv,
            "indel": self.indel,
            "other": self.other,
            "all": self.snv.saturating_add(self.indel).saturating_add(self.other),
        })
    }
}

/// Outcome for one allele that at least one of the callsets carries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Outcome {
    OnlyFirst,
    OnlySecond,
    Different,
    Equal,
}

impl Outcome {
    fn of(copies: [Option<Copies>; 2]) -> Self {
        match copies {
            [Some(a), Some(b)] if a == b => Self::Equal,
            [Some(_), Some(_)] => Self::Different,
            [Some(_), None] => Self::OnlyFirst,
            _ => Self::OnlySecond,
        }
    }
}

/// Compares the callsets `ids` contig by contig, so that memory is bounded by the largest contig.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for callsets whose genotypes are not stored, and read, decoding and write errors.
pub async fn run_compare(args: &CallsetsArgs, ids: &[u64]) -> Result<Value, CoreError> {
    let &[first, second] = ids else {
        return Err(CoreError::Codec("--compare needs two callsets".to_owned()));
    };
    let (engine, mut meta, _keyring) = open_store_for_read(&args.access).await?;
    meta.ensure_samples_loaded()?;
    let ids = [first, second].map(CallsetId);
    let mut out = args.out.as_deref().map(OutputFile::create).transpose()?;
    if let Some(out) = &mut out {
        out.write_all(HEADER.as_bytes())
            .map_err(|e| write_failed(&e))?;
    }
    let mut report = Report {
        counts: [Counts::default(); 4],
        out,
    };
    let [id_1, id_2] = ids;
    if engine.storage_profile().is_locus_only() {
        // They tell the bases of the alleles of a callset that only the tiles have.
        meta.ensure_alleles_loaded()?;
        let contigs = &meta.contigs;
        slot_view::compare(&engine, &meta, ids, |allele| {
            let name = contigs.name_or_fallback(allele.site.contig);
            let outcome = Outcome::of(allele.copies);
            report.add(&name, allele.site, outcome, allele.genotypes)
        })
        .await?;
    } else {
        let mut capsules = CapsuleSource::new(&engine, &meta);
        let (capsule_1, capsule_2) = (capsules.open(id_1).await?, capsules.open(id_2).await?);
        let (stored_1, stored_2) = (capsule_1.read()?, capsule_2.read()?);
        let mut contigs: BTreeSet<ContigId> =
            stored_1.reader().list_contigs().into_iter().collect();
        contigs.extend(stored_2.reader().list_contigs());
        for contig in contigs {
            let calls_1 = stored_1.index(stored_1.contig(contig)?)?;
            let calls_2 = stored_2.index(stored_2.contig(contig)?)?;
            let name = meta.contigs.name_or_fallback(contig);
            compare_contig(&calls_1, &calls_2, |site, outcome, genotypes| {
                report.add(&name, site, outcome, genotypes)
            })?;
        }
    }
    if let Some(out) = report.out {
        out.commit()?;
    }
    let [only_1, only_2, different, equal] = report.counts.map(Counts::report);
    Ok(json!({
        "callset_1": describe(&engine, &meta, id_1)?,
        "callset_2": describe(&engine, &meta, id_2)?,
        "only_in_1": only_1,
        "only_in_2": only_2,
        "different_genotype": different,
        "equal": equal,
    }))
}

/// Counts of the alleles, and the table of differences.
struct Report {
    counts: [Counts; 4],
    out: Option<OutputFile>,
}

impl Report {
    fn add(
        &mut self,
        contig: &str,
        site: &CohortVariantSite,
        outcome: Outcome,
        [gt_1, gt_2]: [String; 2],
    ) -> Result<(), CoreError> {
        let [first, second, different, equal] = &mut self.counts;
        let (count, word) = match outcome {
            Outcome::OnlyFirst => (first, "only_1"),
            Outcome::OnlySecond => (second, "only_2"),
            Outcome::Different => (different, "genotype"),
            Outcome::Equal => (equal, ""),
        };
        count.add(site.variant_class);
        let Some(out) = self.out.as_mut().filter(|_| outcome != Outcome::Equal) else {
            return Ok(());
        };
        writeln!(
            out,
            "{contig}\t{}\t{}\t{}\t{}\t{word}\t{gt_1}\t{gt_2}",
            u64::from(site.pos_0based) + 1,
            String::from_utf8_lossy(&site.ref_bases),
            String::from_utf8_lossy(&site.alt_bases),
            match site.variant_class {
                VariantClass::Snv => "snv",
                VariantClass::SmallIndel => "indel",
                _ => "other",
            },
        )
        .map_err(|e| write_failed(&e))
    }
}

fn write_failed(e: &std::io::Error) -> CoreError {
    CoreError::Storage(format!("write the differences: {e}"))
}

fn describe(engine: &WarptileEngine, meta: &StoreMeta, id: CallsetId) -> Result<Value, CoreError> {
    let desc = engine.callset(id);
    let import = meta.import_log().by_callset()?.remove(&id);
    let sample = desc.as_ref().and_then(|c| meta.samples.get(c.subject.0));
    Ok(json!({
        "callset_id": id.0,
        "sample": sample.map(Sample::name),
        "technology": desc.map(|c| technology_name(c.modality)),
        "label": import.as_ref().and_then(|i| i.label.clone()),
        "file": import.map(|i| i.file),
    }))
}

/// Reports every carried allele of either callset in order of position.
fn compare_contig(
    calls_1: &ContigCalls,
    calls_2: &ContigCalls,
    mut report: impl FnMut(&CohortVariantSite, Outcome, [String; 2]) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let (carried_1, carried_2) = (calls_1.carried(), calls_2.carried());
    let keys: BTreeSet<_> = carried_1.keys().chain(carried_2.keys()).copied().collect();
    for key in keys {
        let (record_1, record_2) = (carried_1.get(&key).copied(), carried_2.get(&key).copied());
        let mut records = record_1.into_iter().chain(record_2);
        let Some(site) = records.find_map(extract_cohort_site) else {
            continue;
        };
        let (pos, uid) = key;
        let sides = [
            (calls_1.call(&uid, pos), record_1),
            (calls_2.call(&uid, pos), record_2),
        ];
        let outcome = Outcome::of(sides.map(|(call, record)| state(call, record)));
        let genotypes = sides.map(|(call, record)| genotype(call, record));
        report(&site, outcome, genotypes)?;
    }
    Ok(())
}

/// Copies of the allele among the called ones; `None` without the allele. Phase and what else the
/// person has at the position do not count.
fn state(call: StoredCall, record: Option<&CapsuleVariantRecord>) -> Option<Copies> {
    match (call, record) {
        (StoredCall::Carrier { dosage, hom, .. }, Some(record)) => {
            Some((dosage, hom, record.gt.called_ploidy()))
        }
        _ => None,
    }
}

/// Genotype with the allele as `1` and any other `ALT` as `2`.
fn genotype(call: StoredCall, record: Option<&CapsuleVariantRecord>) -> String {
    match (call, record) {
        (StoredCall::Carrier { .. }, Some(record)) => {
            relative_genotype(&record.gt, record.source_alt_index.max(1))
        }
        (StoredCall::NotCarrier, _) => "ref".to_owned(),
        (StoredCall::NoCall, _) => "missing".to_owned(),
        _ => "NA".to_owned(),
    }
}

fn relative_genotype(gt: &GenotypeCall, alt: u16) -> String {
    let alleles = gt.alleles.iter().map(|allele| match *allele {
        None => ".",
        Some(0) => "0",
        Some(a) if a == alt => "1",
        Some(_) => "2",
    });
    let separator = if gt.phased { "|" } else { "/" };
    alleles.collect::<Vec<_>>().join(separator)
}
