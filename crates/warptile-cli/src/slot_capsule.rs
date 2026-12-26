//! Capsules of callsets in stores that keep only the tiles of the current ones (`locus-bcf` and
//! `locus-gt`).
//!
//! Such a capsule has exactly what the tiles had: the facts of the slot, the alleles they name, and
//! the alleles that the file names without a carrier, as far as the store knows them. It is written
//! when a callset is stored beside the current one or set aside. For the layout see
//! `docs/spec/callset-versions-v1.md`.

use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_catalog::{
    AlleleNumbers, CallsetSubmission, Fact, FactOwner, SlotKind, WarptileEngine, WindowFact,
    allele_linear_locus, decode_stored_facts, encode_stored_facts, is_explicit_star,
};
use warptile_core::wire::{MAGIC_WARPENC_V1, WireCursor, WireWriter};
use warptile_core::{AlleleUid, AlleleUidHashMap, CallsetId, CoordSystemDigest, CoreError};
use warptile_io::{CohortVariantSite, ListedSite, SiteList, SiteListBuilder};

use crate::site_lists::SiteLists;
use crate::store_meta::StoreMeta;
use crate::store_meta_bin::{decode_alleles_wmeta, encode_alleles_wmeta, sort_and_dedup_sites};
use crate::store_open::coord_system_of;

const MAGIC: [u8; 8] = *b"WFCT\x01\x00\x00\x00";

/// A site list that names `sites`, one per line.
///
/// # Errors
/// Returns encoding errors.
pub fn encode_list<'s>(
    id: u64,
    sites: impl IntoIterator<Item = &'s CohortVariantSite>,
    callsets: &BTreeSet<CallsetId>,
) -> Result<Vec<u8>, CoreError> {
    let mut list = SiteListBuilder::new(id);
    let text = |bases: &[u8]| String::from_utf8_lossy(bases).into_owned();
    for site in sites {
        list.push(Some(&ListedSite {
            contig: site.contig,
            pos_0based: site.pos_0based,
            record_id: site.record_id.clone(),
            ref_bases: text(&site.ref_bases),
            alts: vec![Some(text(&site.alt_bases))],
            qual: None,
            filter: None,
            end: None,
            phased_ref: false,
        }))?;
    }
    list.finish(callsets)
}

/// The sites of a list of [`encode_list`].
#[derive(Debug)]
pub struct Listed {
    /// By line; `None` for an erased line and for an allele that a list cannot name.
    sites: Vec<Option<CohortVariantSite>>,
    lines: AlleleUidHashMap<u32>,
}

impl Listed {
    /// # Errors
    /// Returns decoding errors.
    fn new(list: &SiteList<'_>, coord_system: CoordSystemDigest) -> Result<Self, CoreError> {
        let sites = list.sites_by_line(coord_system)?.into_iter();
        let sites: Vec<Option<CohortVariantSite>> = sites.map(|mut line| line.pop()).collect();
        let numbered = (0_u32..).zip(&sites);
        let lines = numbered.filter_map(|(line, s)| Some((s.as_ref()?.allele_uid, line)));
        let lines = lines.collect();
        Ok(Self { sites, lines })
    }

    fn names(&self, uid: &AlleleUid) -> bool {
        self.lines.contains_key(uid)
    }

    pub fn alleles(&self) -> impl Iterator<Item = AlleleUid> + '_ {
        self.sites.iter().flatten().map(|s| s.allele_uid)
    }

    fn site(&self, line: u32) -> Option<&CohortVariantSite> {
        let line = usize::try_from(line).ok()?;
        self.sites.get(line)?.as_ref()
    }
}

/// The site lists of a store, each read once. Make a new one after lists were changed.
#[derive(Debug)]
pub struct Lists {
    files: SiteLists,
    coord_system: CoordSystemDigest,
    read: BTreeMap<u64, Rc<Listed>>,
}

impl Lists {
    pub fn new(engine: &WarptileEngine, files: SiteLists) -> Self {
        Self {
            files,
            coord_system: CoordSystemDigest::from_descriptor(coord_system_of(engine)),
            read: BTreeMap::new(),
        }
    }

    /// The list `id`.
    ///
    /// # Errors
    /// Returns read and decoding errors.
    pub fn get(&mut self, id: u64) -> Result<Rc<Listed>, CoreError> {
        if let Some(list) = self.read.get(&id) {
            return Ok(Rc::clone(list));
        }
        let list = self.decode(&self.files.read(id)?)?;
        self.read.insert(id, Rc::clone(&list));
        Ok(list)
    }

    /// The sites of the encoded list `bytes`.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn decode(&self, bytes: &[u8]) -> Result<Rc<Listed>, CoreError> {
        Listed::new(&SiteList::open(bytes)?, self.coord_system).map(Rc::new)
    }
}

/// Where a capsule has the names of its file.
#[derive(Debug, Clone)]
enum Names {
    /// Encoded site list of its own.
    Own(Vec<u8>),
    /// Site list that it shares with the other callsets of the file.
    Shared(u64),
}

/// Facts of one callset with the sites of its alleles.
#[derive(Debug)]
pub struct SlotCapsule {
    names: Names,
    listed: Rc<Listed>,
    /// Lines of the first `alleles`.
    lines: Vec<u32>,
    /// Sites of the file that no line names.
    unlisted: Vec<CohortVariantSite>,
    /// Alleles by the number that `facts` use.
    alleles: Vec<AlleleUid>,
    facts: Vec<u8>,
}

/// The allele that a fact names, if any.
fn allele_of(fact: &Fact) -> Option<AlleleUid> {
    match fact {
        Fact::Call(call) => Some(call.allele_uid),
        Fact::Star(star) if !is_explicit_star(star) => Some(star.origin_allele),
        Fact::Witness(witness) => Some(witness.allele_uid),
        Fact::Own(own) => Some(own.allele_uid),
        _ => None,
    }
}

/// Those of the sorted `sites` that name one of `alleles`.
fn sites_of(
    sites: &[CohortVariantSite],
    alleles: impl IntoIterator<Item = AlleleUid>,
) -> Vec<CohortVariantSite> {
    let key = |s: &CohortVariantSite| (s.contig, s.pos_0based, s.allele_uid);
    let mut out = Vec::new();
    let mut missing = BTreeSet::new();
    for uid in alleles {
        let place = allele_linear_locus(&uid)
            .and_then(|(contig, pos, _)| sites.binary_search_by_key(&(contig, pos, uid), key).ok())
            .and_then(|place| sites.get(place));
        match place {
            Some(site) => out.push(site.clone()),
            None => {
                missing.insert(uid);
            }
        }
    }
    if !missing.is_empty() {
        // The position in the file can be another one than that of the allele.
        let elsewhere = sites.iter().filter(|s| missing.contains(&s.allele_uid));
        out.extend(elsewhere.cloned());
    }
    out
}

impl SlotCapsule {
    /// A capsule with `facts`. `known` are sorted sites, among them those of the alleles. `named` are
    /// the other alleles that the file has, except those that the site list `shared` has.
    fn new(
        lists: &mut Lists,
        facts: &BTreeSet<WindowFact>,
        known: &[CohortVariantSite],
        named: &[CohortVariantSite],
        shared: Option<u64>,
    ) -> Result<Self, CoreError> {
        let alleles: BTreeSet<AlleleUid> = facts.iter().filter_map(|(_, f)| allele_of(f)).collect();
        let (source, listed) = if let Some(id) = shared {
            (Names::Shared(id), lists.get(id)?)
        } else {
            let mut sites = sites_of(known, alleles.iter().copied());
            sites.extend(named.iter().cloned());
            sort_and_dedup_sites(&mut sites);
            let list = encode_list(0, &sites, &BTreeSet::new())?;
            let listed = lists.decode(&list)?;
            (Names::Own(list), listed)
        };
        let lines = alleles.iter().filter_map(|uid| listed.lines.get(uid));
        let mut lines: Vec<u32> = lines.copied().collect();
        lines.sort_unstable();
        let others = alleles.iter().copied().filter(|uid| !listed.names(uid));
        let mut unlisted = sites_of(known, others);
        let named = named.iter().filter(|s| !listed.names(&s.allele_uid));
        unlisted.extend(named.cloned());
        sort_and_dedup_sites(&mut unlisted);

        let by_line = lines.iter().filter_map(|line| listed.site(*line));
        let mut numbers = AlleleNumbers::new(by_line.map(|s| s.allele_uid))?;
        let facts = encode_stored_facts(facts, &mut numbers)?;
        Ok(Self {
            names: source,
            listed,
            lines,
            unlisted,
            alleles: numbers.alleles().to_vec(),
            facts,
        })
    }

    /// The current callset `id` as the tiles have it. `named` are alleles of its file that nobody
    /// needs to carry.
    ///
    /// # Errors
    /// Returns storage and encoding errors.
    pub fn of_current(
        engine: &WarptileEngine,
        meta: &StoreMeta,
        lists: &mut Lists,
        id: CallsetId,
        (named, shared): (&[CohortVariantSite], Option<u64>),
    ) -> Result<Self, CoreError> {
        let facts = engine.facts_of_current(id)?;
        Self::new(lists, &facts, &meta.sites, named, shared)
    }

    /// A callset as the tiles would have it if it were current. `in_file` are the sorted sites of its
    /// file, which the site list `shared` can have.
    ///
    /// # Errors
    /// Returns validation and encoding errors.
    pub fn of_submission(
        engine: &WarptileEngine,
        lists: &mut Lists,
        submission: &CallsetSubmission,
        in_file: &[CohortVariantSite],
        shared: Option<u64>,
    ) -> Result<Self, CoreError> {
        let facts = engine.facts_of_submission(submission)?;
        Self::new(lists, &facts, in_file, in_file, shared)
    }

    /// Reads the capsule of the stored callset `id`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for damaged data and without the key of an encrypted capsule, and
    /// otherwise the errors of [`WarptileEngine::read_callset_capsule`] and of the site list.
    pub async fn read(
        engine: &WarptileEngine,
        lists: &mut Lists,
        id: CallsetId,
    ) -> Result<Self, CoreError> {
        Self::decode(&stored_bytes(engine, id).await?, lists)
    }

    /// The stored form.
    ///
    /// # Errors
    /// Returns encoding errors.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        match &self.names {
            Names::Own(list) => {
                w.write_u8(0);
                w.write_bytes_u32(list)?;
            }
            Names::Shared(id) => {
                w.write_u8(1);
                w.write_u64(*id);
            }
        }
        w.write_bytes_u32(&encode_alleles_wmeta(&self.unlisted)?)?;
        let mut lines = WireWriter::new();
        let mut last = 0;
        for line in &self.lines {
            lines.write_varint_u64(u64::from(line.wrapping_sub(last)));
            last = *line;
        }
        w.write_varint_u64(len(self.lines.len())?);
        w.write_bytes_u32(&pack(lines.as_slice())?)?;
        let others = self.alleles.get(self.lines.len()..).unwrap_or_default();
        w.write_varint_u64(len(others.len())?);
        for uid in others {
            w.write_raw(&uid.to_bytes());
        }
        w.write_raw(&self.facts);
        encode_frame(MAGIC, w.as_slice())
    }

    fn decode(bytes: &[u8], lists: &mut Lists) -> Result<Self, CoreError> {
        let mut r = WireCursor::new(decode_frame(MAGIC, bytes)?);
        let names = names_of(&mut r)?;
        let listed = match &names {
            Names::Own(list) => lists.decode(list)?,
            Names::Shared(id) => lists.get(*id)?,
        };
        let unlisted = decode_alleles_wmeta(r.read_bytes_u32()?)?;
        let count = usize::try_from(r.read_varint_u64()?).map_err(|_| damaged("lines"))?;
        if count > listed.sites.len() {
            return Err(damaged("lines"));
        }
        // A varint of a `u32` takes at most five bytes.
        let packed = zstd::bulk::decompress(r.read_bytes_u32()?, count.saturating_mul(5));
        let packed = packed.map_err(|e| CoreError::Codec(format!("lines of a capsule: {e}")))?;
        let mut deltas = WireCursor::new(&packed);
        let (mut lines, mut alleles) = (Vec::with_capacity(count), Vec::with_capacity(count));
        let mut line = 0_u32;
        for _ in 0..count {
            let delta = u32::try_from(deltas.read_varint_u64()?).ok();
            line = delta
                .and_then(|delta| line.checked_add(delta))
                .ok_or_else(|| damaged("lines"))?;
            let site = listed.site(line);
            alleles.push(site.ok_or_else(|| damaged("site list"))?.allele_uid);
            lines.push(line);
        }
        for _ in 0..r.read_varint_u64()? {
            alleles.push(AlleleUid::from_bytes(r.read_array()?)?);
        }
        Ok(Self {
            names,
            listed,
            lines,
            unlisted,
            alleles,
            facts: r.read_slice(r.remaining())?.to_vec(),
        })
    }

    /// The facts, as those of `owner`.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn facts(&self, owner: FactOwner) -> Result<BTreeSet<WindowFact>, CoreError> {
        decode_stored_facts(&self.facts, owner, &self.alleles)
    }

    /// The facts, as those of the callset `id` of the store.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset and decoding errors.
    pub fn facts_of(
        &self,
        engine: &WarptileEngine,
        id: CallsetId,
    ) -> Result<BTreeSet<WindowFact>, CoreError> {
        self.facts(owner_of(engine, id)?)
    }

    /// Every allele that a fact names.
    pub fn alleles(&self) -> &[AlleleUid] {
        &self.alleles
    }

    /// Sites of the alleles that the callset carries.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for an unknown callset and decoding errors.
    pub fn carried(
        &self,
        engine: &WarptileEngine,
        id: CallsetId,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        let facts = self.facts_of(engine, id)?;
        let calls = facts.iter().filter_map(|(_, fact)| match fact {
            Fact::Call(call) => Some(call.allele_uid),
            _ => None,
        });
        let carried: BTreeSet<AlleleUid> = calls.collect();
        let sites = self.lines.iter().filter_map(|line| self.listed.site(*line));
        let sites = sites.chain(&self.unlisted);
        let sites = sites.filter(|s| carried.contains(&s.allele_uid));
        Ok(sites.cloned().collect())
    }

    /// Every site that the file names, as far as it is known.
    pub fn all_sites(&self) -> Vec<CohortVariantSite> {
        let listed = self.listed.sites.iter().flatten();
        let mut out: Vec<CohortVariantSite> = listed.chain(&self.unlisted).cloned().collect();
        sort_and_dedup_sites(&mut out);
        out
    }
}

/// The site list that the capsule of the callset `id` shares with others of its file.
///
/// # Errors
/// Like [`SlotCapsule::read`].
pub async fn shared_list(engine: &WarptileEngine, id: CallsetId) -> Result<Option<u64>, CoreError> {
    let bytes = stored_bytes(engine, id).await?;
    match names_of(&mut WireCursor::new(decode_frame(MAGIC, &bytes)?))? {
        Names::Own(_) => Ok(None),
        Names::Shared(id) => Ok(Some(id)),
    }
}

async fn stored_bytes(engine: &WarptileEngine, id: CallsetId) -> Result<Vec<u8>, CoreError> {
    let bytes = engine.read_callset_capsule(id).await?;
    if bytes.starts_with(&MAGIC_WARPENC_V1) {
        return Err(CoreError::Codec(format!(
            "the genotypes of callset {} are encrypted; give the --keyring of the store",
            id.0
        )));
    }
    Ok(bytes.to_vec())
}

fn names_of(r: &mut WireCursor<'_>) -> Result<Names, CoreError> {
    match r.read_u8()? {
        0 => Ok(Names::Own(r.read_bytes_u32()?.to_vec())),
        1 => Ok(Names::Shared(r.read_u64()?)),
        _ => Err(damaged("kind of site list")),
    }
}

fn damaged(what: &str) -> CoreError {
    CoreError::Codec(format!("a stored callset has a wrong {what}"))
}

fn len(count: usize) -> Result<u64, CoreError> {
    u64::try_from(count).map_err(|_| damaged("length"))
}

fn pack(bytes: &[u8]) -> Result<Vec<u8>, CoreError> {
    zstd::bulk::compress(bytes, 9).map_err(|e| CoreError::Codec(format!("compress lines: {e}")))
}

/// Subject, modality and slot of the callset `id`.
///
/// # Errors
/// Returns [`CoreError::NotFound`] for an unknown callset.
pub fn owner_of(engine: &WarptileEngine, id: CallsetId) -> Result<FactOwner, CoreError> {
    let desc = engine.callset(id);
    let desc = desc.ok_or_else(|| CoreError::NotFound(format!("callset {}", id.0)))?;
    Ok(FactOwner {
        subject: desc.subject,
        modality: desc.modality,
        slot: SlotKind::of(desc.partition),
    })
}
