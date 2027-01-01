//! Which alleles the site index lists after a change of current callsets, in stores without `.warp`
//! capsules.
//!
//! The index lists what the files of the current callsets name, carried or not. The tiles tell who
//! carries an allele, but not whose file named one that nobody carries. So before a callset is set
//! aside, its capsule gets every allele that the index loses with it. Making it the current one again
//! brings all of them back. Files with several persons share a site list for this.
//!
//! An allele leaves the index if no other current file names it. For files that have a capsule or a
//! list this is known. For the others it is assumed that they may name it if one of their persons has
//! a genotype at the position.

use std::collections::{BTreeMap, BTreeSet, HashSet};

use tracing::warn;
use warptile_catalog::{
    CallsetStatus, CohortColumns, Fact, LocusQuery, WarptileEngine, allele_linear_locus,
};
use warptile_core::{
    AlleleUid, CallabilityBand, CallsetId, ContigId, CoreError, GlobalSubjectId, PartitionKind,
};
use warptile_io::{CohortVariantSite, SiteList};

use crate::cohort_scan::{count_every_call, site_query};
use crate::site_lists::SiteLists;
use crate::slot_capsule::{Lists, SlotCapsule, encode_list, shared_list};
use crate::store_meta::StoreMeta;

/// Files whose names are read. More are treated like files with unknown names.
const MAX_FILES: usize = 64;
/// Facts to have in memory, assuming one per site and person.
const FACTS_AT_ONCE: usize = 1 << 21;
/// Subjects and sites of one scan.
const SCAN_SUBJECTS: usize = 1_024;
const SCAN_SITES: usize = 4_096;

/// SHA-256 and sites of a file.
pub type InFile<'a> = (&'a str, &'a [CohortVariantSite]);

/// What has to be stored when callsets are set aside.
#[derive(Debug, Default)]
pub struct AsidePlan {
    /// Alleles that leave the site index unless a new current callset names them.
    pub going: BTreeSet<AlleleUid>,
    /// New site lists.
    lists: Vec<Vec<u8>>,
    /// Site list of a callset, and what else its capsule has to name.
    names: BTreeMap<CallsetId, (Option<u64>, Vec<CohortVariantSite>)>,
    /// Capsules that were made ahead.
    ready: BTreeMap<CallsetId, Vec<u8>>,
}

impl AsidePlan {
    /// Stores the new site lists. Call this before the engine changes anything.
    ///
    /// # Errors
    /// Returns write errors.
    pub fn save_lists(&self, meta: &StoreMeta) -> Result<(), CoreError> {
        let lists = meta.name_lists();
        self.lists
            .iter()
            .try_for_each(|list| lists.save(Some(list)))
    }

    /// The capsule that the current callset `id` needs to be set aside; `None` if it has one.
    ///
    /// # Errors
    /// Returns storage and encoding errors.
    pub fn capsule(
        &mut self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
        lists: &mut Lists,
        id: CallsetId,
    ) -> Result<Option<Vec<u8>>, CoreError> {
        if self.names.contains_key(&id) {
            // A change of one person leaves the tiles of the others as they are, and reading them for
            // several persons takes little longer than for one.
            let several = (FACTS_AT_ONCE / meta.sorted_sites()?.len().max(1)).clamp(1, 32);
            let next = self.names.range(id..).take(several);
            let next: Vec<CallsetId> = next.map(|(id, _)| *id).collect();
            for (id, facts) in next.iter().zip(engine.facts_of_several(&next)?) {
                let (list, named) = self.names.remove(id).unwrap_or_default();
                let capsule = SlotCapsule::of_facts(meta, lists, &facts, (&named, list))?;
                self.ready.insert(*id, capsule.encode()?);
            }
        }
        Ok(self.ready.remove(&id))
    }
}

/// The site list with the names of a file.
#[derive(Debug)]
struct FileList {
    id: u64,
    sha256: String,
    callsets: BTreeSet<CallsetId>,
    alleles: HashSet<AlleleUid>,
}

/// Site lists that capsules refer to. A list says nothing about a callset of another file, whose
/// number may have been used again after a crash.
struct Known<'a> {
    engine: &'a WarptileEngine,
    meta: &'a StoreMeta,
    files: BTreeMap<CallsetId, String>,
    lists: Vec<FileList>,
    read: Lists,
}

fn has_capsule(engine: &WarptileEngine, id: CallsetId) -> bool {
    engine.callset(id).is_some_and(|c| c.location.is_some())
}

/// Every current callset of a person who was not erased.
fn current_callsets(engine: &WarptileEngine) -> Vec<CallsetId> {
    let shredded = &engine.staged_snapshot().shredded_subjects;
    let current = engine
        .callsets()
        .filter(|(_, c)| c.status == CallsetStatus::Active && !shredded.contains(&c.subject));
    current.map(|(id, _)| id).collect()
}

impl<'a> Known<'a> {
    async fn new(engine: &'a WarptileEngine, meta: &'a StoreMeta) -> Result<Self, CoreError> {
        let imports = meta.import_log().by_callset()?;
        let files: BTreeMap<CallsetId, String> = imports
            .into_iter()
            .filter_map(|(id, import)| Some((id, import.source()?)))
            .collect();
        let mut read = Lists::new(engine, meta.name_lists());
        let mut lists = Vec::new();
        for (id, bytes) in meta.name_lists().read_all()? {
            let list = SiteList::open(&bytes)?;
            let mut sha256 = None;
            for callset in list.callsets().iter().filter(|c| has_capsule(engine, **c)) {
                // The capsule of an erased person cannot be read.
                if shared_list(engine, *callset)
                    .await
                    .is_ok_and(|l| l == Some(id))
                {
                    sha256 = files.get(callset).cloned();
                    break;
                }
            }
            if let Some(sha256) = sha256 {
                lists.push(FileList {
                    id,
                    sha256,
                    callsets: list.callsets().clone(),
                    alleles: read.get(id)?.alleles().collect(),
                });
            }
        }
        Ok(Self {
            engine,
            meta,
            files,
            lists,
            read,
        })
    }

    /// The site list of the file of the callset `id`.
    fn list_of(&self, id: CallsetId) -> Option<&FileList> {
        let file = self.files.get(&id)?;
        let mut lists = self.lists.iter();
        lists.find(|l| l.sha256 == *file && l.callsets.contains(&id))
    }

    /// The alleles that the files of `callsets` name, and the callsets for which that is not known.
    async fn names(
        &mut self,
        callsets: &[CallsetId],
    ) -> Result<(HashSet<AlleleUid>, Vec<CallsetId>), CoreError> {
        let mut names = HashSet::new();
        let mut unknown = Vec::new();
        let mut lists = BTreeSet::new();
        // Callsets of one file name the same alleles.
        let mut files = BTreeSet::new();
        for &id in callsets {
            if let Some(list) = self.list_of(id) {
                if lists.insert(list.id) {
                    names.extend(list.alleles.iter().copied());
                }
                continue;
            }
            let file = self.files.get(&id).cloned();
            if file.as_ref().is_some_and(|file| files.contains(file)) {
                continue;
            }
            if !has_capsule(self.engine, id) || files.len() >= MAX_FILES {
                unknown.push(id);
                continue;
            }
            match SlotCapsule::read(self.engine, &mut self.read, id).await {
                Ok(capsule) => {
                    names.extend(capsule.all_sites().into_iter().map(|s| s.allele_uid));
                    files.extend(file);
                }
                Err(e) => {
                    warn!("callset {} could not be read: {e}", id.0);
                    unknown.push(id);
                }
            }
        }
        unknown.retain(|id| self.files.get(id).is_none_or(|file| !files.contains(file)));
        Ok((names, unknown))
    }
}

/// Calls `found` with the place of a site and of a callset for each genotype that one of the current
/// `callsets` has at one of the `sites`. A site without a position counts as called.
fn for_each_call(
    engine: &WarptileEngine,
    sites: &[(usize, &CohortVariantSite)],
    callsets: &[CallsetId],
    mut found: impl FnMut(usize, usize),
) -> Result<(), CoreError> {
    let mut loci: Vec<(usize, LocusQuery)> = Vec::with_capacity(sites.len());
    for &(place, site) in sites {
        if allele_linear_locus(&site.allele_uid).is_some() {
            loci.push((place, site_query(site)));
        } else {
            (0..callsets.len()).for_each(|callset| found(place, callset));
        }
    }
    let mut current: BTreeMap<GlobalSubjectId, u32> = BTreeMap::new();
    for (_, c) in engine.callsets() {
        if c.status == CallsetStatus::Active {
            *current.entry(c.subject).or_default() += 1;
        }
    }
    let (mut scanned, mut subjects) = (Vec::new(), Vec::new());
    for (place, id) in callsets.iter().enumerate() {
        let Some(desc) = engine.callset(*id) else {
            continue;
        };
        if desc.partition == PartitionKind::GermlineDiploid
            && current.get(&desc.subject) == Some(&1)
        {
            scanned.push(place);
            subjects.push(desc.subject);
            continue;
        }
        // A scan would mix the genotypes of several technologies.
        let covered = covered_by(engine, *id)?;
        for (site, query) in &loci {
            if covers(&covered, (query.contig, query.pos_0based)) {
                found(*site, place);
            }
        }
    }
    for (places, subjects) in scanned
        .chunks(SCAN_SUBJECTS)
        .zip(subjects.chunks(SCAN_SUBJECTS))
    {
        let columns = CohortColumns::new(subjects)?;
        for batch in loci.chunks(SCAN_SITES) {
            let queries: Vec<LocusQuery> = batch.iter().map(|(_, q)| q.clone()).collect();
            let rows = engine.scan_genotypes(&queries, &columns)?;
            for ((site, _), row) in batch.iter().zip(rows) {
                for (cell, callset) in row.iter().zip(places) {
                    if cell.ploidy > 0 {
                        found(*site, *callset);
                    }
                }
            }
        }
    }
    Ok(())
}

type Interval = (ContigId, u32, u32);

/// Where the current callset `id` has genotypes, as ascending intervals.
fn covered_by(engine: &WarptileEngine, id: CallsetId) -> Result<Vec<Interval>, CoreError> {
    let mut out = Vec::new();
    for (window, fact) in engine.facts_of_current(id)? {
        let (start, end) = match fact {
            Fact::Band(b) if b.band != CallabilityBand::Band0Uncallable => {
                (b.start_0based, b.end_0based_excl)
            }
            Fact::Star(s) => (s.start_0based, s.end_0based_excl),
            Fact::Call(c) => match allele_linear_locus(&c.allele_uid) {
                Some((_, pos, _)) => (pos, pos.saturating_add(1)),
                None => continue,
            },
            _ => continue,
        };
        out.push((window.contig, start, end));
    }
    out.sort_unstable();
    out.dedup_by(|next, last| {
        let joined = next.0 == last.0 && next.1 <= last.2;
        if joined {
            last.2 = last.2.max(next.2);
        }
        joined
    });
    Ok(out)
}

fn covers(intervals: &[Interval], (contig, pos): (ContigId, u32)) -> bool {
    let after = intervals.partition_point(|&(c, start, _)| (c, start) <= (contig, pos));
    let last = after.checked_sub(1).and_then(|i| intervals.get(i));
    last.is_some_and(|&(c, _, end)| c == contig && pos < end)
}

/// Plans the site index for when the current callsets `former` are set aside. All that the capsules
/// need beyond the genotypes is part of the plan. `in_file` is a file that is being read, of which an
/// interrupted command may have stored some callsets. If some of `former` are from it, older
/// [rules](warptile_catalog::INGEST_RULES_VERSION) read them.
///
/// # Errors
/// Returns read and decoding errors.
pub async fn plan_aside(
    engine: &mut WarptileEngine,
    meta: &StoreMeta,
    former: &BTreeSet<CallsetId>,
    in_file: Option<InFile<'_>>,
) -> Result<AsidePlan, CoreError> {
    remove_orphaned_lists(engine, meta).await?;
    count_every_call(engine);
    let plan = plan_with_every_call(engine, meta, former, in_file).await;
    engine.set_query_override(None);
    plan
}

async fn plan_with_every_call(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    former: &BTreeSet<CallsetId>,
    in_file: Option<InFile<'_>>,
) -> Result<AsidePlan, CoreError> {
    let mut plan = AsidePlan::default();
    if former.is_empty() {
        return Ok(plan);
    }
    let mut known = Known::new(engine, meta).await?;
    let current = current_callsets(engine);
    if let Some((sha256, sites)) = in_file {
        // Those of `former` were read by older rules and need a list that is stored.
        let of_file = |id: &CallsetId| {
            !former.contains(id) && known.files.get(id).is_some_and(|f| f == sha256)
        };
        known.lists.push(FileList {
            id: 0,
            sha256: sha256.to_owned(),
            callsets: current.iter().copied().filter(of_file).collect(),
            alleles: sites.iter().map(|s| s.allele_uid).collect(),
        });
    }
    let all: Vec<CallsetId> = former.iter().copied().collect();
    let (with_capsule, without_capsule): (Vec<CallsetId>, Vec<CallsetId>) =
        all.iter().partition(|id| has_capsule(engine, **id));
    add_file_lists(&mut known, &mut plan, &current, &without_capsule)?;

    let others: Vec<CallsetId> = current
        .iter()
        .filter(|id| !former.contains(id))
        .copied()
        .collect();
    let (named, unknown) = known.names(&others).await?;
    let sites = meta.sorted_sites()?.iter().enumerate();
    let mut left: Vec<(usize, &CohortVariantSite)> = sites
        .filter(|(_, s)| !named.contains(&s.allele_uid))
        .collect();
    if !unknown.is_empty() {
        let mut stays = HashSet::new();
        for_each_call(engine, &left, &unknown, |site, _| {
            stays.insert(site);
        })?;
        left.retain(|(place, _)| !stays.contains(place));
        // Where nobody has a genotype, any file can have named the allele.
        let (named, _) = known.names(&with_capsule).await?;
        let mut leaves = HashSet::new();
        for_each_call(engine, &left, &all, |site, _| {
            leaves.insert(site);
        })?;
        left.retain(|(place, s)| leaves.contains(place) || named.contains(&s.allele_uid));
    }
    // Site lists have neither `END` nor `SVLEN`, so they cannot name symbolic alleles.
    let symbolic = left.iter().filter(|(_, s)| s.alt_bases.starts_with(b"<"));
    let symbolic: Vec<(usize, &CohortVariantSite)> = symbolic.copied().collect();
    let mut stays = HashSet::new();
    for_each_call(engine, &symbolic, &others, |site, _| {
        stays.insert(site);
    })?;
    left.retain(|(place, _)| !stays.contains(place));
    plan.going = left.iter().map(|(_, s)| s.allele_uid).collect();

    // Carried alleles are in the capsules anyway.
    let going: Vec<AlleleUid> = plan.going.iter().copied().collect();
    let carried = engine.alleles_with_live_calls(&going, None)?;
    left.retain(|(_, s)| !carried.contains(&s.allele_uid));
    share_names(&known, &mut plan, &without_capsule, &left)?;
    Ok(plan)
}

/// Makes site lists for files with several stored callsets that have none yet, if one of `former` was
/// read from it.
fn add_file_lists(
    known: &mut Known<'_>,
    plan: &mut AsidePlan,
    current: &[CallsetId],
    former: &[CallsetId],
) -> Result<(), CoreError> {
    let (engine, meta) = (known.engine, known.meta);
    let mut next_id = meta.name_lists().next_id()?;
    let files = former.iter().filter(|id| known.list_of(**id).is_none());
    let files: BTreeSet<String> = files
        .filter_map(|id| known.files.get(id).cloned())
        .collect();
    let set_aside = engine.callsets_set_aside();
    for sha256 in files {
        let of_file = |id: &CallsetId| known.files.get(id) == Some(&sha256);
        let mut callsets: BTreeSet<CallsetId> = set_aside.iter().copied().filter(of_file).collect();
        let members: Vec<CallsetId> = current.iter().copied().filter(of_file).collect();
        callsets.extend(&members);
        if callsets.len() < 2 {
            continue;
        }
        let named: Vec<&CohortVariantSite> = if members.len() == current.len() {
            meta.sorted_sites()?.iter().collect()
        } else {
            let sites: Vec<(usize, &CohortVariantSite)> =
                meta.sorted_sites()?.iter().enumerate().collect();
            let mut called = HashSet::new();
            for_each_call(engine, &sites, &members, |site, _| {
                called.insert(site);
            })?;
            let sites = sites
                .into_iter()
                .filter(|(place, _)| called.contains(place));
            sites.map(|(_, site)| site).collect()
        };
        let bytes = encode_list(next_id, named, &callsets)?;
        known.lists.push(FileList {
            id: next_id,
            sha256,
            callsets,
            alleles: {
                let listed = known.read.decode(&bytes)?;
                listed.alleles().collect()
            },
        });
        plan.lists.push(bytes);
        next_id = next_id.saturating_add(1);
    }
    Ok(())
}

/// Assigns the uncarried alleles `left`, which leave the index, to the capsules of `former`: to one of
/// a file, unless its site list has them.
fn share_names(
    known: &Known<'_>,
    plan: &mut AsidePlan,
    former: &[CallsetId],
    left: &[(usize, &CohortVariantSite)],
) -> Result<(), CoreError> {
    // Callsets that share a list, by the first of them.
    let mut first_of: BTreeMap<u64, usize> = BTreeMap::new();
    let mut group = Vec::with_capacity(former.len());
    for (place, id) in former.iter().enumerate() {
        let list = known.list_of(*id).map(|l| l.id);
        group.push(list.map_or(place, |list| *first_of.entry(list).or_insert(place)));
        plan.names.insert(*id, (list, Vec::new()));
    }
    let mut names: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); former.len()];
    let mut nobody: BTreeSet<usize> = left.iter().map(|(place, _)| *place).collect();
    let several = group.iter().any(|first| *first != 0);
    if several {
        for_each_call(known.engine, left, former, |site, callset| {
            nobody.remove(&site);
            if let Some(names) = group.get(callset).and_then(|first| names.get_mut(*first)) {
                names.insert(site);
            }
        })?;
    }
    if let Some(first) = names.first_mut() {
        first.append(&mut nobody);
    }
    let all = known.meta.sorted_sites()?;
    for (id, places) in former.iter().zip(names) {
        let listed = known.list_of(*id).map(|l| &l.alleles);
        let sites = places.iter().filter_map(|p| all.get(*p));
        let sites = sites.filter(|s| listed.is_none_or(|l| !l.contains(&s.allele_uid)));
        if let Some((_, named)) = plan.names.get_mut(id) {
            named.extend(sites.cloned());
        }
    }
    Ok(())
}

/// Those of `alleles` that a current callset names whose capsule or site list tells it, except the
/// files of `except`.
///
/// # Errors
/// Returns read and decoding errors.
pub async fn named_for_certain(
    engine: &WarptileEngine,
    meta: &StoreMeta,
    alleles: &BTreeSet<AlleleUid>,
    except: &BTreeSet<CallsetId>,
) -> Result<BTreeSet<AlleleUid>, CoreError> {
    let mut known = Known::new(engine, meta).await?;
    let mut current = current_callsets(engine);
    current.retain(|id| !except.contains(id));
    let (names, _) = known.names(&current).await?;
    Ok(alleles
        .iter()
        .copied()
        .filter(|uid| names.contains(uid))
        .collect())
}

/// Removes site lists that no capsule refers to. An interrupted command can leave one behind, whose
/// callset numbers are used again. No change may be pending.
///
/// # Errors
/// Returns read and removal errors.
async fn remove_orphaned_lists(engine: &WarptileEngine, meta: &StoreMeta) -> Result<(), CoreError> {
    let lists: SiteLists = meta.name_lists();
    let all: Vec<u64> = lists.read_all()?.into_iter().map(|(id, _)| id).collect();
    if all.is_empty() {
        return Ok(());
    }
    let mut used = BTreeSet::new();
    let stored = engine.callsets().filter(|(_, c)| c.location.is_some());
    for (id, _) in stored {
        if used.len() == all.len() {
            return Ok(());
        }
        match shared_list(engine, id).await {
            Ok(list) => used.extend(list),
            Err(CoreError::CryptoShredded(_)) => {}
            // It may refer to any of them.
            Err(_) => return Ok(()),
        }
    }
    for id in all.into_iter().filter(|id| !used.contains(id)) {
        lists.remove(id)?;
    }
    Ok(())
}
