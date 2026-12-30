//! Which genotypes of a site list have reads in the file, and the alleles that the lines name.
//!
//! A call without an allele is not stored line by line. If it has two or more reads of that allele, or
//! 3 % of its reads, a witness says so. Only with [`SiteReads`] does the lack of one mean anything.

use std::io::Read;
use std::ops::Range;
use std::sync::Arc;

use warptile_core::wire::{WireCursor, WireWriter};
use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, ContigId, CoordSystemDigest, CoreError, LocusAnchor,
    VariantClass,
};

use super::{
    BlockEntry, FLAG_CONTIG, FLAG_ERASED, ListedSite, SiteList, allele_key, alt_bytes, to_u32,
};
use crate::vcf_export::CohortVariantSite;
use crate::vcf_ingest::compute_linear_allele_flags;

/// Bases before a range from which a line can name an allele in it, with common bases in front.
const LONGEST_SHIFT: u32 = 10_000;
/// Decompressed bytes in which the first position of a block is looked for.
const START_BYTES: u64 = 4_096;

/// The samples for which a line lacks reads, although they have a genotype there. All other samples with
/// a genotype have `AD` for every allele of the line. In the numbers of a line:
/// - varint count and per sample the varint difference to the previous one: samples without `AD`;
/// - varint `0` if only the `AD` is recorded, else count + 1 and samples in the same way: those with
///   `AD`, but with a `DP` of 0 or without one.
///
/// Samples are counted from 0 in the order of the callsets of the list.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct SiteReads {
    /// Samples without `AD`, ascending.
    pub without_depths: Vec<u32>,
    /// Samples with `AD` that lack a `DP` above 0, ascending. `None` if this is not recorded, as for most
    /// samples of the line.
    pub without_total: Option<Vec<u32>>,
}

fn write_samples(out: &mut WireWriter, samples: &[u32]) -> Result<(), CoreError> {
    let mut previous = 0;
    for &sample in samples {
        let gap = sample.checked_sub(previous);
        let gap = gap.ok_or_else(|| CoreError::Codec("samples are not sorted".to_owned()))?;
        out.write_varint_u64(gap.into());
        previous = sample;
    }
    Ok(())
}

fn read_samples(cur: &mut WireCursor<'_>, count: u64) -> Result<Vec<u32>, CoreError> {
    let mut samples = Vec::new();
    let mut sample = 0_u32;
    for _ in 0..count {
        let gap = u32::try_from(cur.read_varint_u64()?).ok();
        let next = gap.and_then(|gap| sample.checked_add(gap));
        sample = next.ok_or(CoreError::IntegerOverflow {
            context: "site list sample (u32)",
        })?;
        samples.push(sample);
    }
    Ok(samples)
}

impl SiteReads {
    pub(super) fn encode(&self, out: &mut WireWriter) -> Result<(), CoreError> {
        out.write_varint_u64(to_u32(self.without_depths.len())?.into());
        write_samples(out, &self.without_depths)?;
        let Some(samples) = &self.without_total else {
            out.write_varint_u64(0);
            return Ok(());
        };
        out.write_varint_u64(u64::from(to_u32(samples.len())?).saturating_add(1));
        write_samples(out, samples)
    }

    pub(super) fn decode(cur: &mut WireCursor<'_>) -> Result<Self, CoreError> {
        let count = cur.read_varint_u64()?;
        let without_depths = read_samples(cur, count)?;
        let count = cur.read_varint_u64()?.checked_sub(1);
        let without_total = count.map(|count| read_samples(cur, count)).transpose()?;
        Ok(Self {
            without_depths,
            without_total,
        })
    }
}

/// What a line that names an allele says about reads.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct AlleleReads {
    /// The allele.
    pub allele_uid: AlleleUid,
    /// `None` if the list does not record it.
    pub reads: Option<Arc<SiteReads>>,
}

impl SiteList<'_> {
    /// First position of each block, `None` where it is not found at once.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn block_starts(&self) -> Result<Vec<Option<(ContigId, u32)>>, CoreError> {
        self.blocks.iter().map(|b| self.block_start(b)).collect()
    }

    fn block_start(&self, block: &BlockEntry) -> Result<Option<(ContigId, u32)>, CoreError> {
        let failed = |e: std::io::Error| CoreError::Codec(format!("decompress site list: {e}"));
        let packed = self.bytes.get(block.packed.clone()).unwrap_or_default();
        let mut raw = Vec::new();
        let decoder = zstd::stream::read::Decoder::with_buffer(packed).map_err(failed)?;
        let mut decoder = decoder.take(START_BYTES);
        decoder.read_to_end(&mut raw).map_err(failed)?;
        let mut cur = WireCursor::new(&raw);
        cur.read_u32()?;
        while !cur.is_eof() {
            let flags = cur.read_u8()?;
            if flags == FLAG_ERASED {
                continue;
            }
            if flags & FLAG_CONTIG == 0 {
                break;
            }
            let contig = ContigId(cur.read_u16()?);
            return Ok(u32::try_from(cur.read_varint_u64()?)
                .ok()
                .map(|pos| (contig, pos)));
        }
        Ok(None)
    }

    /// What the lines say about the reads of alleles with bases in `range`. `starts` are the
    /// [`Self::block_starts`]. Alleles can be repeated, and there can be others outside of `range`.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn reads_in(
        &self,
        starts: &[Option<(ContigId, u32)>],
        contig: ContigId,
        range: &Range<u32>,
        coord_system: CoordSystemDigest,
    ) -> Result<Vec<AlleleReads>, CoreError> {
        let from = range.start.saturating_sub(LONGEST_SHIFT);
        let mut out = Vec::new();
        for (nth, block) in self.blocks.iter().enumerate() {
            // The block ends where a later one of the same contig starts.
            let start = starts.get(nth).copied().flatten();
            let next = starts.get(nth.saturating_add(1)).copied().flatten();
            let is_later = start.is_some_and(|(c, pos)| c == contig && pos >= range.end);
            let is_earlier = start.zip(next).is_some_and(|((first, _), (last, pos))| {
                first == last && (first != contig || pos < from)
            });
            if is_later || is_earlier {
                continue;
            }
            for mut site in self.decode_block(block)?.into_iter().flatten() {
                if site.contig != contig || !(from..range.end).contains(&site.pos_0based) {
                    continue;
                }
                let reads = site.reads.take().map(Arc::new);
                for alt in linear_alts(&site) {
                    out.push(AlleleReads {
                        allele_uid: linear_site(&site, alt, coord_system)?.allele_uid,
                        reads: reads.clone(),
                    });
                }
            }
        }
        Ok(out)
    }

    /// The alleles that the lines name with bases, as the ingest listed them. Symbolic alleles are
    /// left out, because their identity needs `INFO` fields that a list does not have.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn linear_sites(
        &self,
        coord_system: CoordSystemDigest,
    ) -> Result<Vec<CohortVariantSite>, CoreError> {
        let lines = self.sites_by_line(coord_system)?.into_iter();
        Ok(lines.flatten().collect())
    }

    /// Like [`Self::linear_sites`], for each line. An erased line has none.
    ///
    /// # Errors
    /// Returns decoding errors.
    pub fn sites_by_line(
        &self,
        coord_system: CoordSystemDigest,
    ) -> Result<Vec<Vec<CohortVariantSite>>, CoreError> {
        let mut out = Vec::new();
        for block in self.blocks() {
            for site in block? {
                let site = site.iter();
                let alts = site.flat_map(|site| linear_alts(site).map(move |alt| (site, alt)));
                let sites = alts.map(|(site, alt)| linear_site(site, alt, coord_system));
                out.push(sites.collect::<Result<_, _>>()?);
            }
        }
        Ok(out)
    }
}

/// The alleles of a line that have bases.
fn linear_alts(site: &ListedSite) -> impl Iterator<Item = &String> {
    let has_bases = |alt: &&String| alt.bytes().all(|b| b.is_ascii_alphabetic());
    site.alts.iter().flatten().filter(has_bases)
}

fn linear_site(
    site: &ListedSite,
    alt: &str,
    coord_system: CoordSystemDigest,
) -> Result<CohortVariantSite, CoreError> {
    let (contig, pos_0based, ref_bases, alt_bases) = allele_key(
        site.contig,
        site.pos_0based,
        site.ref_bases.as_bytes(),
        &alt_bytes(alt),
    );
    let flags = compute_linear_allele_flags(pos_0based, &ref_bases, &alt_bases, alt);
    let anchor = LocusAnchor::Linear {
        contig,
        pos_0based,
        ref_len: to_u32(ref_bases.len())?,
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_bases.clone(),
        alt_bases: alt_bases.clone(),
    };
    Ok(CohortVariantSite {
        contig,
        pos_0based,
        ref_bases,
        alt_bases,
        allele_uid: AlleleUid::compute(coord_system, &anchor, &payload),
        variant_class: if flags.contains(AlleleFlags::IS_SV) {
            VariantClass::StructuralVariant
        } else if flags.contains(AlleleFlags::IS_SNV) {
            VariantClass::Snv
        } else {
            VariantClass::SmallIndel
        },
        record_id: site.record_id.clone(),
        svlen: None,
    })
}
