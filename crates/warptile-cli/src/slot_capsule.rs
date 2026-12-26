//! Capsules of callsets in stores that keep only the tiles of the current ones (`locus-bcf` and
//! `locus-gt`).
//!
//! Such a capsule has exactly what the tiles had: the facts of the slot, the alleles they name, and
//! the alleles that the file names without a carrier, as far as the store knows them. It is written
//! when a callset is stored beside the current one or set aside. For the layout see
//! `docs/spec/callset-versions-v1.md`.

use std::collections::BTreeSet;

use warptile_catalog::frame::{decode_frame, encode_frame};
use warptile_catalog::{
    AlleleNumbers, CallsetSubmission, Fact, FactOwner, SlotKind, WarptileEngine, WindowFact,
    allele_linear_locus, decode_stored_facts, encode_stored_facts, is_explicit_star,
};
use warptile_core::wire::{MAGIC_WARPENC_V1, WireCursor, WireWriter};
use warptile_core::{AlleleUid, CallsetId, CoordSystemDigest, CoreError};
use warptile_io::CohortVariantSite;

use crate::store_meta::StoreMeta;
use crate::store_meta_bin::{decode_alleles_wmeta, encode_alleles_wmeta, sort_and_dedup_sites};
use crate::store_open::coord_system_of;

const MAGIC: [u8; 8] = *b"WFCT\x01\x00\x00\x00";

/// Facts of one callset with the sites of its alleles.
#[derive(Debug)]
pub struct SlotCapsule {
    /// Sites of the alleles that facts name.
    sites: Vec<CohortVariantSite>,
    /// Further alleles that the file names.
    named: Vec<CohortVariantSite>,
    /// Site list with the alleles of the whole file.
    list: Option<u64>,
    /// Alleles by the number that `facts` use. The first ones are those of `sites`.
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

/// Those of `sites`, which are sorted, that have one of the `alleles`.
fn sites_of(sites: &[CohortVariantSite], alleles: &BTreeSet<AlleleUid>) -> Vec<CohortVariantSite> {
    let key = |s: &CohortVariantSite| (s.contig, s.pos_0based, s.allele_uid);
    let mut out = Vec::with_capacity(alleles.len());
    let mut missing = BTreeSet::new();
    for uid in alleles {
        let place = allele_linear_locus(uid)
            .and_then(|(contig, pos, _)| sites.binary_search_by_key(&(contig, pos, *uid), key).ok())
            .and_then(|place| sites.get(place));
        match place {
            Some(site) => out.push(site.clone()),
            None => {
                missing.insert(*uid);
            }
        }
    }
    if !missing.is_empty() {
        // The position in the file can be another one than that of the allele.
        let elsewhere = sites.iter().filter(|s| missing.contains(&s.allele_uid));
        out.extend(elsewhere.cloned());
    }
    sort_and_dedup_sites(&mut out);
    out
}

impl SlotCapsule {
    /// A capsule with `facts`. `known` are sorted sites, among them those of the alleles; `named` are
    /// alleles that the file has and nobody needs to carry, and `list` is a site list with more.
    ///
    /// # Errors
    /// Returns encoding errors.
    fn new(
        facts: &BTreeSet<WindowFact>,
        known: &[CohortVariantSite],
        named: Vec<CohortVariantSite>,
        list: Option<u64>,
    ) -> Result<Self, CoreError> {
        let alleles: BTreeSet<AlleleUid> = facts.iter().filter_map(|(_, f)| allele_of(f)).collect();
        let sites = sites_of(known, &alleles);
        let mut numbers = AlleleNumbers::new(sites.iter().map(|s| s.allele_uid))?;
        let facts = encode_stored_facts(facts, &mut numbers)?;
        let mut named = named;
        named.retain(|s| !alleles.contains(&s.allele_uid));
        sort_and_dedup_sites(&mut named);
        Ok(Self {
            sites,
            named,
            list,
            alleles: numbers.alleles().to_vec(),
            facts,
        })
    }

    /// The current callset `id` as the tiles have it.
    ///
    /// # Errors
    /// Returns storage and encoding errors.
    pub fn of_current(
        engine: &WarptileEngine,
        meta: &StoreMeta,
        id: CallsetId,
        named: Vec<CohortVariantSite>,
        list: Option<u64>,
    ) -> Result<Self, CoreError> {
        Self::new(&engine.facts_of_current(id)?, &meta.sites, named, list)
    }

    /// A callset as the tiles would have it if it were current. `in_file` are the sorted sites of its
    /// file, and `named` those of them that `list` does not have.
    ///
    /// # Errors
    /// Returns validation and encoding errors.
    pub fn of_submission(
        engine: &WarptileEngine,
        submission: &CallsetSubmission,
        in_file: &[CohortVariantSite],
        named: Vec<CohortVariantSite>,
        list: Option<u64>,
    ) -> Result<Self, CoreError> {
        Self::new(
            &engine.facts_of_submission(submission)?,
            in_file,
            named,
            list,
        )
    }

    /// Reads the capsule of the stored callset `id`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for damaged data and without the key of an encrypted capsule, and
    /// otherwise the errors of [`WarptileEngine::read_callset_capsule`].
    pub async fn read(engine: &WarptileEngine, id: CallsetId) -> Result<Self, CoreError> {
        let bytes = engine.read_callset_capsule(id).await?;
        if bytes.starts_with(&MAGIC_WARPENC_V1) {
            return Err(CoreError::Codec(format!(
                "the genotypes of callset {} are encrypted; give the --keyring of the store",
                id.0
            )));
        }
        Self::decode(&bytes)
    }

    /// The stored form.
    ///
    /// # Errors
    /// Returns encoding errors.
    pub fn encode(&self) -> Result<Vec<u8>, CoreError> {
        let mut w = WireWriter::new();
        w.write_u8(u8::from(self.list.is_some()));
        w.write_u64(self.list.unwrap_or(0));
        w.write_bytes_u32(&encode_alleles_wmeta(&self.sites)?)?;
        w.write_bytes_u32(&encode_alleles_wmeta(&self.named)?)?;
        let others = self.alleles.get(self.sites.len()..).unwrap_or_default();
        w.write_varint_u64(u64::try_from(others.len()).unwrap_or(u64::MAX));
        for uid in others {
            w.write_raw(&uid.to_bytes());
        }
        w.write_raw(&self.facts);
        encode_frame(MAGIC, w.as_slice())
    }

    fn decode(bytes: &[u8]) -> Result<Self, CoreError> {
        let mut r = WireCursor::new(decode_frame(MAGIC, bytes)?);
        let has_list = r.read_u8()? != 0;
        let list = r.read_u64()?;
        let sites = decode_alleles_wmeta(r.read_bytes_u32()?)?;
        let named = decode_alleles_wmeta(r.read_bytes_u32()?)?;
        let mut alleles: Vec<AlleleUid> = sites.iter().map(|s| s.allele_uid).collect();
        for _ in 0..r.read_varint_u64()? {
            alleles.push(AlleleUid::from_bytes(r.read_array()?)?);
        }
        Ok(Self {
            sites,
            named,
            list: has_list.then_some(list),
            alleles,
            facts: r.read_slice(r.remaining())?.to_vec(),
        })
    }

    /// Site list of the file, if it has one.
    pub const fn list(&self) -> Option<u64> {
        self.list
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
        let sites = self.sites.iter();
        let sites = sites.filter(|s| carried.contains(&s.allele_uid));
        Ok(sites.cloned().collect())
    }

    /// Every site that the file names, as far as it is known.
    ///
    /// # Errors
    /// Returns read and decoding errors of the site list.
    pub fn all_sites(
        &self,
        engine: &WarptileEngine,
        meta: &StoreMeta,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        let mut out = self.sites.clone();
        out.extend(self.named.iter().cloned());
        if let Some(list) = self.list {
            let coord_system = CoordSystemDigest::from_descriptor(coord_system_of(engine));
            let known: BTreeSet<AlleleUid> = out.iter().map(|s| s.allele_uid).collect();
            let listed = meta.site_lists().linear_sites(list, coord_system)?;
            out.extend(
                listed
                    .into_iter()
                    .filter(|s| !known.contains(&s.allele_uid)),
            );
        }
        sort_and_dedup_sites(&mut out);
        Ok(out)
    }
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
