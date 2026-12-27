//! Queries about stored callsets that are not current, in stores that keep only the tiles of the
//! current ones: their facts are loaded into an engine in memory, which then answers like a store in
//! which they are the current ones.

use std::collections::BTreeMap;

use warptile_catalog::{
    BandFact, CallFact, CallsetStatus, CallsetSubmission, CohortColumns, EngineConfig, Fact,
    FactOwner, GenotypeCell, SlotKind, WarptileEngine,
};
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, ContigId, CoreError, GlobalSubjectId, OneCopy,
    PartitionKind,
};
use warptile_io::CohortVariantSite;

use crate::cohort_scan::{count_every_call, site_query};
use crate::slot_capsule::{Lists, SlotCapsule, owner_of};
use crate::store_meta::StoreMeta;

/// Sites that are compared at once.
const BATCH_SITES: usize = 8_192;

/// The genotypes of the callset `id`, current or not.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for a callset whose genotypes are not stored, and read errors.
async fn load(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    id: CallsetId,
) -> Result<SlotCapsule, CoreError> {
    let mut lists = Lists::new(engine, meta.name_lists());
    let desc = engine.callset(id);
    let desc = desc.ok_or_else(|| CoreError::NotFound(format!("callset {}", id.0)))?;
    if desc.location.is_some() {
        return SlotCapsule::read(engine, &mut lists, id).await;
    }
    if desc.status == CallsetStatus::Active {
        return SlotCapsule::of_facts(meta, &mut lists, &engine.facts_of_current(id)?, (&[], None));
    }
    Err(CoreError::NotFound(format!(
        "genotypes of callset {}: a store with this profile keeps those of current callsets, and of \
         others only if they were stored beside or set aside for the current one",
        id.0
    )))
}

/// An empty engine that counts like `engine`.
async fn engine_like(engine: &WarptileEngine) -> Result<WarptileEngine, CoreError> {
    let snapshot = engine.staged_snapshot();
    let mut out = WarptileEngine::init_in_memory(EngineConfig {
        epoch: snapshot.epoch,
        par: engine.par_intervals().clone(),
        contig_kinds: snapshot.contig_kinds.clone(),
        policy: snapshot.policy,
        storage_profile: engine.storage_profile(),
        durable_wal: false,
        ..EngineConfig::default()
    })
    .await?;
    count_every_call(&mut out);
    Ok(out)
}

/// Makes `capsule` the current callset of `subject` in `view`, as a callset with number `id`.
async fn add(
    view: &mut WarptileEngine,
    capsule: &SlotCapsule,
    id: CallsetId,
    owner: FactOwner,
) -> Result<(), CoreError> {
    let partition = match owner.slot {
        SlotKind::Germline => PartitionKind::GermlineDiploid,
        SlotKind::Somatic => PartitionKind::SomaticDisjoint,
    };
    let mut submission = CallsetSubmission::new(id, owner.subject, owner.modality, partition);
    // Not empty, because the engine does not keep a callset without one. Nobody reads it.
    submission.capsule_bytes = vec![0];
    view.keep_callset(&submission).await?;
    view.use_callset_facts(id, &capsule.facts(owner)?, None)
        .await?;
    Ok(())
}

/// An engine and metadata in which `id` is the only callset, for its export.
///
/// # Errors
/// Returns the errors of [`load`] and of the engine.
pub async fn alone(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    id: CallsetId,
) -> Result<(WarptileEngine, StoreMeta), CoreError> {
    let capsule = load(engine, meta, id).await?;
    let owner = owner_of(engine, id)?;
    let mut view = engine_like(engine).await?;
    let karyotype = engine.subject_karyotype(owner.subject)?;
    view.register_subject_karyotype(owner.subject, karyotype)?;
    add(&mut view, &capsule, id, owner).await?;
    let mut only = meta.clone();
    only.set_sites(capsule.all_sites());
    Ok((view, only))
}

/// What a callset has of an allele that it carries: copies, whether all copies have it, and the called
/// ones.
pub type Copies = (u8, bool, u8);

/// An allele that one of two callsets carries, with what each has of it and its genotype as text.
pub struct ComparedAllele<'a> {
    pub site: &'a CohortVariantSite,
    pub copies: [Option<Copies>; 2],
    pub genotypes: [String; 2],
}

/// One side of a comparison.
struct Side {
    subject: GlobalSubjectId,
    calls: BTreeMap<AlleleUid, CallFact>,
    /// Where the file has a missing genotype.
    missing: Vec<(ContigId, BandFact)>,
}

impl Side {
    fn new(capsule: &SlotCapsule, owner: FactOwner) -> Result<Self, CoreError> {
        let mut calls = BTreeMap::new();
        let mut missing = Vec::new();
        for (window, fact) in capsule.facts(owner)? {
            match fact {
                Fact::Call(call) => {
                    calls.insert(call.allele_uid, call);
                }
                Fact::Band(band) if band.band == CallabilityBand::Band0Uncallable => {
                    missing.push((window.contig, band));
                }
                _ => {}
            }
        }
        Ok(Self {
            subject: owner.subject,
            calls,
            missing,
        })
    }

    fn is_missing(&self, contig: ContigId, pos: u32) -> bool {
        let after = self
            .missing
            .partition_point(|(c, b)| (*c, b.start_0based) <= (contig, pos));
        let last = after.checked_sub(1).and_then(|i| self.missing.get(i));
        last.is_some_and(|(c, b)| *c == contig && pos < b.end_0based_excl)
    }

    /// What the callset has of the allele of `site`. `others` are the copies of other alleles.
    fn describe(
        &self,
        site: &CohortVariantSite,
        cell: GenotypeCell,
        others: u8,
    ) -> (Option<Copies>, String) {
        if let Some(call) = self.calls.get(&site.allele_uid) {
            if call.somatic || cell.dosage == 0 {
                let copies = (call.dosage, call.hom, 0);
                let text = match (call.dosage, call.hom) {
                    (0, _) => "0/0",
                    (_, true) => "1/1",
                    _ => "0/1",
                };
                return (Some(copies), text.to_owned());
            }
            let copies = (cell.dosage, call.hom, cell.ploidy);
            return (Some(copies), genotype(cell, others));
        }
        let pos = site_query(site).pos_0based;
        let text = if cell.ploidy > 0 {
            "ref"
        } else if self.is_missing(site.contig, pos) {
            "missing"
        } else {
            "NA"
        };
        (None, text.to_owned())
    }
}

/// Genotype with the allele as `1` and any other `ALT` as `2`.
fn genotype(cell: GenotypeCell, others: u8) -> String {
    let others = others.min(cell.ploidy.saturating_sub(cell.dosage));
    let refs = cell
        .ploidy
        .saturating_sub(cell.dosage)
        .saturating_sub(others);
    let mut copies = Vec::new();
    for (text, count) in [("0", refs), ("1", cell.dosage), ("2", others)] {
        copies.extend((0..count).map(|_| text));
    }
    if cell.phase.one_copy() == OneCopy::Half {
        copies.push(".");
        if !cell.phase.is_allele_first() {
            copies.reverse();
        }
    } else {
        let first = cell.phase.is_allele_first();
        copies.sort_by_key(|text| (*text == "1") != first);
    }
    copies.join(if cell.phase.is_phased() { "|" } else { "/" })
}

/// Hands every allele that one of the callsets `ids` carries to `visit`, in order of position.
///
/// # Errors
/// Returns the errors of [`load`], of the scan, and of `visit`.
pub async fn compare(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    ids: [CallsetId; 2],
    mut visit: impl FnMut(ComparedAllele<'_>) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let mut view = engine_like(engine).await?;
    let mut sides = Vec::new();
    let mut carried = Vec::new();
    for (number, id) in (1_u64..).zip(ids) {
        let capsule = load(engine, meta, id).await?;
        let stored = owner_of(engine, id)?;
        // Both may be of one person and technology.
        let owner = FactOwner {
            subject: GlobalSubjectId(number),
            ..stored
        };
        let karyotype = engine.subject_karyotype(stored.subject)?;
        view.register_subject_karyotype(owner.subject, karyotype)?;
        add(&mut view, &capsule, CallsetId(number), owner).await?;
        carried.extend(capsule.carried(engine, id)?);
        sides.push(Side::new(&capsule, owner)?);
    }
    crate::store_meta_bin::sort_and_dedup_sites(&mut carried);
    let subjects: Vec<GlobalSubjectId> = sides.iter().map(|s| s.subject).collect();
    let columns = CohortColumns::new(&subjects)?;
    let mut rest = carried.as_slice();
    while !rest.is_empty() {
        let mut end = BATCH_SITES.min(rest.len());
        while let (Some(last), Some(next)) = (rest.get(end.saturating_sub(1)), rest.get(end))
            && (last.contig, last.pos_0based) == (next.contig, next.pos_0based)
        {
            end = end.saturating_add(1);
        }
        let (batch, tail) = rest.split_at(end);
        rest = tail;
        let loci: Vec<_> = batch.iter().map(site_query).collect();
        let rows = view.scan_genotypes(&loci, &columns)?;
        let places: Vec<_> = loci.iter().map(|q| (q.contig, q.pos_0based)).collect();
        let mut at: BTreeMap<_, Vec<&Vec<GenotypeCell>>> = BTreeMap::new();
        for (place, row) in places.iter().zip(&rows) {
            at.entry(*place).or_default().push(row);
        }
        for ((site, place), row) in batch.iter().zip(&places).zip(&rows) {
            let mut described = sides.iter().enumerate().map(|(column, side)| {
                let cell = row.get(column).copied().unwrap_or_default();
                let rows = at.get(place).into_iter().flatten();
                let cells = rows.filter_map(|row| row.get(column));
                let carried = cells.fold(0_u8, |sum, c| sum.saturating_add(c.dosage));
                let others = carried
                    .saturating_sub(cell.dosage)
                    .saturating_add(cell.star);
                side.describe(site, cell, others)
            });
            let (Some(first), Some(second)) = (described.next(), described.next()) else {
                continue;
            };
            visit(ComparedAllele {
                site,
                copies: [first.0, second.0],
                genotypes: [first.1, second.1],
            })?;
        }
    }
    Ok(())
}
