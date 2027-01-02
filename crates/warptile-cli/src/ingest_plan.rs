//! Checks made before an ingest writes anything: sample map, identifiers, and karyotypes.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use warptile_catalog::{CallsetStatus, WarptileEngine};
use warptile_core::{
    CallsetDomain, CallsetId, CoreError, GlobalSubjectId, ModalitySlot, PartitionKind,
    SexKaryotype, StorageProfile,
};
use warptile_io::sample_count;

use crate::args::IngestArgs;
use crate::dosage_layer::Person;
use crate::store_meta::StoreMeta;

const MAP_COLUMNS: [&str; 3] = ["sample", "subject_id", "sex"];

/// One callset an ingest is about to create.
#[derive(Debug, Clone)]
pub struct PlannedCallset {
    /// `VCF` sample name.
    pub sample: String,
    /// New callset.
    pub callset: CallsetId,
    /// Target subject.
    pub subject: GlobalSubjectId,
}

impl PlannedCallset {
    /// Whose dosages those of this callset are.
    pub const fn person(&self) -> Person {
        Person {
            subject: self.subject,
            callset: self.callset,
        }
    }
}

/// Parsed `--samples` table.
#[derive(Debug, Clone, Default)]
pub struct SampleMap {
    rows: BTreeMap<String, (GlobalSubjectId, SexKaryotype)>,
}

impl SampleMap {
    /// Reads a tab-separated file whose header names the columns `sample`, `subject_id` and `sex`
    /// (`M`, `F` or `unknown`).
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] when the file is unreadable and [`CoreError::Codec`] for a
    /// missing column, bad value, or repeated sample or subject.
    pub fn read(path: &Path) -> Result<Self, CoreError> {
        let text = std::fs::read_to_string(path)
            .map_err(|e| CoreError::Storage(format!("read {}: {e}", path.display())))?;
        Self::parse(&text).map_err(|e| match e {
            CoreError::Codec(msg) => CoreError::Codec(format!("{}: {msg}", path.display())),
            other => other,
        })
    }

    fn parse(text: &str) -> Result<Self, CoreError> {
        let mut lines = text
            .lines()
            .enumerate()
            .filter(|(_, line)| !line.trim().is_empty());
        let header: Vec<&str> = lines
            .next()
            .map(|(_, l)| {
                l.trim_start_matches('#')
                    .split('\t')
                    .map(str::trim)
                    .collect()
            })
            .unwrap_or_default();
        let mut columns = [0_usize; 3];
        for (slot, name) in columns.iter_mut().zip(MAP_COLUMNS) {
            *slot = header.iter().position(|h| *h == name).ok_or_else(|| {
                CoreError::Codec(format!(
                    "sample map needs a header line with the tab-separated columns {}; {name:?} is missing",
                    MAP_COLUMNS.join(", ")
                ))
            })?;
        }
        let mut rows = BTreeMap::new();
        let mut subjects = BTreeSet::new();
        for (idx, line) in lines {
            let bad = |what: String| CoreError::Codec(format!("line {}: {what}", idx + 1));
            let fields: Vec<&str> = line.split('\t').map(str::trim).collect();
            let [sample, subject, sex] = columns.map(|c| fields.get(c).copied().unwrap_or(""));
            if sample.is_empty() {
                return Err(bad("empty sample name".to_owned()));
            }
            let subject = subject
                .parse()
                .map(GlobalSubjectId)
                .map_err(|_| bad(format!("invalid subject_id {subject:?}")))?;
            let karyotype = match sex {
                "M" | "m" => SexKaryotype::XY,
                "F" | "f" => SexKaryotype::XX,
                s if s.eq_ignore_ascii_case("unknown") => SexKaryotype::Unknown,
                other => {
                    return Err(bad(format!(
                        "invalid sex {other:?} (expected M, F or unknown)"
                    )));
                }
            };
            if !subjects.insert(subject) {
                return Err(bad(format!("subject {} is listed twice", subject.0)));
            }
            if rows
                .insert(sample.to_owned(), (subject, karyotype))
                .is_some()
            {
                return Err(bad(format!("sample {sample:?} is listed twice")));
            }
        }
        Ok(Self { rows })
    }

    /// Subject per sample name, for the parsers.
    #[must_use]
    pub fn subjects(&self) -> BTreeMap<String, GlobalSubjectId> {
        self.rows
            .iter()
            .map(|(name, &(subject, _))| (name.clone(), subject))
            .collect()
    }

    /// Sex karyotype per sample name, for ploidy-aware BGEN/PGEN ingestion.
    #[must_use]
    pub fn karyotypes(&self) -> BTreeMap<String, SexKaryotype> {
        self.rows
            .iter()
            .map(|(name, &(_, karyotype))| (name.clone(), karyotype))
            .collect()
    }

    /// Fails unless the table and the input have the same samples.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] naming the others.
    pub fn check_matches(&self, planned: &[PlannedCallset]) -> Result<(), CoreError> {
        let present: BTreeSet<&str> = planned.iter().map(|p| p.sample.as_str()).collect();
        let absent: Vec<&str> = self
            .rows
            .keys()
            .map(String::as_str)
            .filter(|name| !present.contains(name))
            .collect();
        if !absent.is_empty() {
            return Err(CoreError::Codec(format!(
                "--samples lists samples that are not in the input: {}",
                absent.join(", ")
            )));
        }
        let unmapped: Vec<&str> = present
            .into_iter()
            .filter(|name| !self.rows.contains_key(*name))
            .collect();
        if !unmapped.is_empty() {
            return Err(CoreError::Codec(format!(
                "input samples without a --samples row: {}",
                unmapped.join(", ")
            )));
        }
        Ok(())
    }
}

/// Returns the next unused `GlobalSubjectId` (`max(callsets, shredded) + 1`, or `1` if empty).
pub(crate) fn next_subject_id(engine: &WarptileEngine) -> u64 {
    let max_callset = engine
        .callsets()
        .map(|(_, c)| c.subject.0)
        .max()
        .unwrap_or(0);
    let max_shredded = engine
        .staged_snapshot()
        .shredded_subjects
        .iter()
        .next_back()
        .map_or(0, |s| s.0);
    max_callset.max(max_shredded).saturating_add(1)
}

/// Immediately prunes superseded generation blobs when `--prune-superseded` is set (`#83.2`).
pub(crate) async fn maybe_prune_superseded(
    engine: &mut WarptileEngine,
    prune: bool,
    report: &mut serde_json::Value,
) -> Result<(), CoreError> {
    if !prune {
        return Ok(());
    }
    let deleted_files = engine.clean_up_superseded().await?;
    if let Some(obj) = report.as_object_mut() {
        obj.insert("pruned_superseded_files".to_owned(), deleted_files.into());
    }
    Ok(())
}

/// Refuses to ingest duplicate copies of active sample names under new auto-incremented subject
/// IDs when neither `--subject-id` nor `--samples` was explicitly provided (`#83.1`).
///
/// # Errors
/// Returns [`CoreError::Storage`] naming the colliding sample and its existing subject ID.
pub fn check_duplicate_active_sample_names(
    engine: &WarptileEngine,
    meta: &mut StoreMeta,
    planned: &[PlannedCallset],
    explicit_subject_id: bool,
    map: Option<&SampleMap>,
) -> Result<(), CoreError> {
    if explicit_subject_id || map.is_some() {
        return Ok(());
    }
    let incoming: BTreeSet<&str> = planned
        .iter()
        .map(|p| p.sample.as_str())
        .filter(|s| !s.is_empty())
        .collect();
    if incoming.is_empty() {
        return Ok(());
    }
    meta.samples.load_names(&incoming)?;
    let mut active_by_name: BTreeMap<&str, u64> = BTreeMap::new();
    for (sid, entry) in meta.samples.iter() {
        let name = entry.name();
        if !incoming.contains(name) || active_by_name.contains_key(name) {
            continue;
        }
        let has_active = engine
            .callsets_for_subject(GlobalSubjectId(sid))
            .into_iter()
            .any(|id| {
                engine
                    .callset(id)
                    .is_some_and(|c| c.status == CallsetStatus::Active)
            });
        if has_active {
            active_by_name.insert(name, sid);
        }
    }
    for p in planned {
        if let Some(&existing_sid) = active_by_name.get(p.sample.as_str())
            && existing_sid != p.subject.0
        {
            return Err(CoreError::Storage(format!(
                "active sample {:?} already exists as subject {existing_sid}; refusing to ingest a \
                 duplicate copy under new subject {} (pass --subject-id {existing_sid} or \
                 --samples to attach another modality, or use replace / --keep-current / \
                 --make-current); nothing was ingested",
                p.sample, p.subject.0
            )));
        }
    }
    Ok(())
}

/// Fails if any planned callset could not be stored, so that no part of the batch is.
///
/// # Errors
/// Returns [`CoreError::CryptoShredded`] for an erased subject and [`CoreError::Storage`] or
/// [`CoreError::Codec`] for used, repeated or unmapped identifiers.
pub fn check_new_callsets(
    engine: &WarptileEngine,
    map: Option<&SampleMap>,
    planned: &[PlannedCallset],
    modality: ModalitySlot,
    partition: PartitionKind,
) -> Result<(), CoreError> {
    check_new_callsets_in_domain(
        engine,
        map,
        planned,
        modality,
        partition,
        CallsetDomain::All,
    )
}

/// Fails if any planned callset could not be stored in `(modality, partition, domain)`, so that
/// no part of the batch is.
///
/// # Errors
/// Returns [`CoreError::CryptoShredded`] for an erased subject and [`CoreError::Storage`] or
/// [`CoreError::Codec`] for used, repeated or unmapped identifiers.
pub fn check_new_callsets_in_domain(
    engine: &WarptileEngine,
    map: Option<&SampleMap>,
    planned: &[PlannedCallset],
    modality: ModalitySlot,
    partition: PartitionKind,
    domain: CallsetDomain,
) -> Result<(), CoreError> {
    if let Some(map) = map {
        map.check_matches(planned)?;
    }
    check_identifiers(engine, planned)?;
    for p in planned {
        let stored = engine.callsets_for_subject(p.subject).into_iter();
        let active = stored.filter(|id| {
            engine.callset(*id).is_some_and(|c| {
                c.status == CallsetStatus::Active
                    && c.modality == modality
                    && c.partition == partition
                    && c.domain == domain
            })
        });
        if let Some(active) = active.max() {
            return Err(CoreError::Storage(format!(
                "active {partition:?} callset {} already exists for subject {} (sample {}) modality {modality:?} domain {domain:?}; use replace, or ingest with --keep-current or --make-current to store both; nothing was ingested",
                active.0, p.subject.0, p.sample
            )));
        }
    }
    Ok(())
}

/// Fails if a planned callset has an identifier that is used already, or the subject of another one
/// or an erased one.
///
/// # Errors
/// Same as [`check_new_callsets`].
pub fn check_identifiers(
    engine: &WarptileEngine,
    planned: &[PlannedCallset],
) -> Result<(), CoreError> {
    let mut callsets = BTreeSet::new();
    let mut subjects = BTreeSet::new();
    for p in planned {
        if engine
            .staged_snapshot()
            .shredded_subjects
            .contains(&p.subject)
        {
            return Err(CoreError::CryptoShredded(p.subject));
        }
        p.subject.stripe_id()?;
        if engine.callset(p.callset).is_some() || !callsets.insert(p.callset) {
            return Err(CoreError::Storage(format!(
                "callset {} (sample {}) is already registered; nothing was ingested{}",
                p.callset.0,
                p.sample,
                partly_stored(engine, planned)
            )));
        }
        if !subjects.insert(p.subject) {
            return Err(CoreError::Storage(format!(
                "subject {} is assigned to more than one input sample; nothing was ingested",
                p.subject.0
            )));
        }
    }
    Ok(())
}

/// Tells which part of a multi-sample input an interrupted ingest already stored.
fn partly_stored(engine: &WarptileEngine, planned: &[PlannedCallset]) -> String {
    let stored = |p: &&PlannedCallset| {
        engine
            .callset(p.callset)
            .is_some_and(|c| c.status == CallsetStatus::Active && c.subject == p.subject)
    };
    let count = planned.iter().filter(stored).count();
    match planned.iter().find(|p| !stored(p)) {
        Some(missing) if count > 0 => format!(
            "; {count} of its {} samples are already stored, the first one missing is {} (callset {}): \
             ingest a file with only the missing samples, or start again with a new store",
            planned.len(),
            missing.sample,
            missing.callset.0
        ),
        _ => String::new(),
    }
}

/// Registers the planned samples in `meta` and their karyotypes in `engine`. An unknown karyotype
/// never overwrites one registered by an earlier ingest.
///
/// # Errors
/// Returns the errors of [`WarptileEngine::register_subject_karyotype`].
pub fn register_samples(
    engine: &mut WarptileEngine,
    meta: &mut StoreMeta,
    map: Option<&SampleMap>,
    default_karyotype: SexKaryotype,
    planned: &[PlannedCallset],
) -> Result<(), CoreError> {
    meta.samples
        .load_subjects(planned.iter().map(|p| p.subject.0))?;
    for p in planned {
        let given = map
            .and_then(|m| m.rows.get(&p.sample))
            .map_or(default_karyotype, |&(_, karyotype)| karyotype);
        let known = engine.subject_karyotype(p.subject)?;
        let karyotype = if given == SexKaryotype::Unknown {
            known
        } else {
            given
        };
        if karyotype != known {
            engine.register_subject_karyotype(p.subject, karyotype)?;
        }
        meta.register_sample(p.subject.0, &p.sample, karyotype)?;
    }
    Ok(())
}

/// Fails (or warns when `allow_empty` is set) if a non-empty germline file with samples has zero
/// called genotypes (all `./.` / `.|.`), such as GATK4 `CombineGVCFs` output.
///
/// # Errors
/// Returns [`CoreError::Codec`] when all genotypes are uncalled and `allow_empty` is `false`.
pub(crate) fn check_empty_genotypes(
    path: &Path,
    sample_count: usize,
    partition: PartitionKind,
    notes: &warptile_io::IngestNotes,
    allow_empty: bool,
) -> Result<bool, CoreError> {
    if sample_count == 0
        || notes.data_lines() == 0
        || notes.called_genotypes() > 0
        || partition == PartitionKind::SomaticDisjoint
    {
        return Ok(false);
    }
    let lines = notes.data_lines();
    let gvcf_hint = notes.gvcf_non_ref_lines() > 0 || notes.uncalled_with_evidence() > 0;
    let detail = if gvcf_hint {
        "GATK4 CombineGVCFs strips GT to ./. even when DP/GQ/PL are present; ingest \
         pre-CombineGVCFs HaplotypeCaller -ERC GVCF files (individually or via --input-list), \
         run GenotypeGVCFs first, or pass --allow-empty-genotypes"
    } else {
        "pass --allow-empty-genotypes to ingest uncalled genotypes anyway"
    };
    let msg = format!(
        "{}: all genotypes across {lines} data lines are uncalled (./. or .|.); {detail}",
        path.display()
    );
    if allow_empty {
        eprintln!("warptile warning: {msg}");
        Ok(true)
    } else {
        Err(CoreError::Codec(msg))
    }
}

/// People of a file up to which a store without capsules takes them one after the other.
const FEW_PEOPLE: u64 = 16;

/// Whether the people of the file are imported together, as with `--bulk-load`. Stores without
/// capsules give the same answers either way, so that the faster way is taken: one after the other
/// for a few people, whose tiles are written later.
pub(crate) fn takes_all_at_once(
    engine: &WarptileEngine,
    args: &IngestArgs,
    profile: StorageProfile,
) -> Result<bool, CoreError> {
    let input = args.input_path()?;
    if args.bulk_load || !profile.is_locus_only() {
        return Ok(args.bulk_load);
    }
    let people = sample_count(input)?;
    let stored = engine.partitions().callsets.len();
    Ok(people > FEW_PEOPLE && people.saturating_mul(100) >= stored)
}

/// `report` with the list of callsets that an import of one person after the other gives.
pub(crate) fn with_callsets(
    mut report: serde_json::Value,
    planned: &[PlannedCallset],
) -> serde_json::Value {
    let callset = |p: &PlannedCallset| serde_json::json!({"callset_id": p.callset.0, "subject_id": p.subject.0, "sample_name": p.sample});
    if let Some(report) = report.as_object_mut() {
        report.insert("callsets".to_owned(), planned.iter().map(callset).collect());
    }
    report
}

/// Warns if symbolic alleles of `file` end before they start.
pub(crate) fn warn_about_reversed_ends(file: &std::path::Path, notes: &warptile_io::IngestNotes) {
    let lines = notes.take_reversed_ends();
    if let Some((unit, first)) = lines.first() {
        eprintln!(
            "warning: {}: {} symbolic alleles have END before POS, the first in {unit} {first}; their length is taken from SVLEN or REF instead",
            file.display(),
            lines.len()
        );
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn sample_map_reads_named_columns_and_rejects_bad_rows() {
        let map = SampleMap::parse("#sex\tsample\tsubject_id\nM\ta\t7\nunknown\tb\t3\nF\tc\t4\n")
            .unwrap();
        assert_eq!(
            map.rows.get("a"),
            Some(&(GlobalSubjectId(7), SexKaryotype::XY))
        );
        assert_eq!(
            map.rows.get("c"),
            Some(&(GlobalSubjectId(4), SexKaryotype::XX))
        );
        for bad in [
            "",
            "sample\tsubject_id\na\t1\n",
            "sample\tsubject_id\tsex\na\t1\tmale?\n",
            "sample\tsubject_id\tsex\na\tx\tM\n",
            "sample\tsubject_id\tsex\na\t1\tM\na\t2\tM\n",
            "sample\tsubject_id\tsex\na\t1\tM\nb\t1\tM\n",
        ] {
            assert!(SampleMap::parse(bad).is_err(), "{bad:?}");
        }
    }

    #[test]
    fn empty_genotypes_check_rejects_combine_gvcfs_unless_allowed() {
        use warptile_capsule::HeaderTemplateStore;
        use warptile_io::{ContigRegistry, VcfIngestOptions, ingest_vcf_str};

        let gvcf = concat!(
            "##fileformat=VCFv4.2\n",
            "##ALT=<ID=NON_REF,Description=\"Any non-ref allele\">\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"DP\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">\n",
            "##FORMAT=<ID=PL,Number=G,Type=Integer,Description=\"PL\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
            "chr1\t100\t.\tA\tG,<NON_REF>\t.\t.\t.\tGT:DP:GQ:PL\t./.:20:50:0,50,500,50,500,500\n",
        );
        let opts = VcfIngestOptions::default();
        let mut headers = HeaderTemplateStore::default();
        let mut contigs = ContigRegistry::new();
        ingest_vcf_str(gvcf, &opts, &mut headers, &mut contigs, None).unwrap();

        let p = Path::new("cohort.g.vcf.gz");
        let err = check_empty_genotypes(p, 1, PartitionKind::GermlineDiploid, &opts.notes, false)
            .unwrap_err()
            .to_string();
        assert!(err.contains("cohort.g.vcf.gz"), "{err}");
        assert!(err.contains("CombineGVCFs"), "{err}");
        assert!(err.contains("--input-list"), "{err}");
        assert!(err.contains("--allow-empty-genotypes"), "{err}");

        assert!(
            check_empty_genotypes(p, 1, PartitionKind::GermlineDiploid, &opts.notes, true).unwrap()
        );
        assert!(
            !check_empty_genotypes(p, 0, PartitionKind::GermlineDiploid, &opts.notes, false)
                .unwrap()
        );
        assert!(
            !check_empty_genotypes(p, 1, PartitionKind::SomaticDisjoint, &opts.notes, false)
                .unwrap()
        );
    }
}
