//! Per-sample reference-block run state.
//!
//! Touching blocks of equal quality are merged. Streaming bulk ingest also bridges the gap between
//! consecutive record sites a sample is called at. Such a block is flagged
//! [`RefBlockAttrs::sites_only`]: it says nothing about the bases between the records, and readers
//! intersect it with the positions the file covered.

use warptile_capsule::WarpCapsuleData;
use warptile_core::{
    CallabilityBand, ContigId, GenotypeCall, MissingQuality, OneCopy, PloidyException,
    RefBlockAttrs, ReferenceBlockInterval, StorageProfile, WINDOW_SIZE_BP,
};

use super::VcfIngestOptions;
use super::site::SiteContext;

/// Quality, ploidy and phase of one called-reference observation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct RefEvidence {
    band: CallabilityBand,
    min_dp: u32,
    min_gq: u8,
    missing: MissingQuality,
    ploidy: Option<PloidyException>,
    phased: bool,
    /// The genotype is `0/.`.
    called_first: bool,
    one_copy: OneCopy,
}

impl RefEvidence {
    pub(super) fn new(
        gq: Option<u8>,
        dp: Option<u32>,
        ploidy: Option<PloidyException>,
        options: &VcfIngestOptions,
    ) -> Self {
        let band = CallabilityBand::from_call(gq, dp, options.min_dp);
        Self {
            band: normalize_band_for_profile(band, options.storage_profile),
            min_dp: dp.unwrap_or(0),
            min_gq: gq.unwrap_or(0),
            missing: MissingQuality::of(gq, dp),
            ploidy,
            phased: false,
            called_first: false,
            one_copy: OneCopy::Unknown,
        }
    }

    /// Adds what `gt` says about phase and about the way it is written.
    pub(super) fn with_genotype(self, gt: &GenotypeCall) -> Self {
        Self {
            called_first: gt.is_called_first(),
            one_copy: gt.one_copy(),
            ..self.with_phased(gt.phased)
        }
    }

    pub(super) const fn with_phased(self, phased: bool) -> Self {
        Self { phased, ..self }
    }

    pub(super) const fn with_one_copy(self, one_copy: OneCopy) -> Self {
        Self { one_copy, ..self }
    }

    /// `true` for evidence of the highest band.
    pub(super) const fn is_high_pass(self) -> bool {
        matches!(self.band, CallabilityBand::Band3HighPass)
    }

    pub(super) fn block(
        self,
        contig: ContigId,
        start_0based: u32,
        end_0based_excl: u32,
    ) -> ReferenceBlockInterval {
        ReferenceBlockInterval {
            contig,
            start_0based,
            end_0based_excl,
            band: self.band,
            min_dp: self.min_dp,
            min_gq: self.min_gq,
            attrs: RefBlockAttrs {
                missing: self.missing,
                ploidy: self.ploidy,
                sites_only: false,
                listed: false,
                phased: self.phased,
                called_first: self.called_first,
                one_copy: self.one_copy,
            },
        }
    }
}

/// Collapses all callable bands to [`CallabilityBand::Band3HighPass`] in
/// [`StorageProfile::LocusGt`] mode, which stores no qualities.
pub(super) const fn normalize_band_for_profile(
    band: CallabilityBand,
    profile: StorageProfile,
) -> CallabilityBand {
    if profile.is_gt_only() && !matches!(band, CallabilityBand::Band0Uncallable) {
        CallabilityBand::Band3HighPass
    } else {
        band
    }
}

/// Controls whether adjacent reference blocks may coalesce into one interval.
#[derive(Debug, Clone, Copy, Default)]
pub(super) struct BlockMerge {
    /// Coalesce touching `<NON_REF>`/`END` gVCF reference blocks of equal band.
    pub(super) coalesce_blocks: bool,
    /// Ignore [`MissingQuality`] differences (`LocusGt` stores no quality fields).
    pub(super) ignore_missing: bool,
}

/// State of the last reference block written for one sample.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
enum RunState {
    /// The next observation starts a new block.
    #[default]
    Stopped,
    /// The last block ends in a called reference block: only touching observations may extend it.
    Contiguous,
    /// The last block ends in an uncallable reference block (`./.`): only touching no-call blocks
    /// may extend it when coalescing is enabled.
    Uncallable,
    /// The last block ends at the record site with this ordinal and may bridge to the next one.
    Sites(u32),
}

#[derive(Debug, Clone, Copy, Default)]
pub(super) struct CallabilityRun {
    /// Whether gaps between consecutive record sites may be bridged.
    pub(super) bridge: bool,
    /// Whether the lines are numbered in a site list, so that blocks made of calls are marked.
    listed: bool,
    state: RunState,
    /// Contig and exclusive end of the sample's furthest reaching deletion so far.
    deleted_until: Option<(ContigId, u32)>,
}

impl CallabilityRun {
    pub(super) const fn bridging(listed: bool) -> Self {
        Self {
            bridge: true,
            listed,
            state: RunState::Stopped,
            deleted_until: None,
        }
    }

    /// Marks a block made of calls, see [`RefBlockAttrs::listed`].
    pub(super) const fn marked(self, mut block: ReferenceBlockInterval) -> ReferenceBlockInterval {
        block.attrs.listed = self.listed;
        block
    }

    pub(super) const fn stop(&mut self) {
        self.state = RunState::Stopped;
    }

    /// Notes the deletions `capsule` gained since it held `before` of them.
    pub(super) fn note_deletions(&mut self, capsule: &WarpCapsuleData, before: usize) {
        for del in capsule.spanning_deletions.iter().skip(before) {
            self.note_deletion(del.contig, del.end_0based_excl);
        }
    }

    /// Notes a deletion of the sample that ends at `end`.
    pub(super) fn note_deletion(&mut self, contig: ContigId, end: u32) {
        let end = match self.deleted_until {
            Some((old, until)) if old == contig => until.max(end),
            _ => end,
        };
        self.deleted_until = Some((contig, end));
    }

    /// Records a no-call. Inside a deletion of the same sample it is stored as an uncallable block,
    /// because no `*` may be inferred where the file says that the genotype is unknown. Right of
    /// `POS`, that deletion may still follow on a later line. A phased
    /// no-call (`.|.`) is always stored, because nothing else tells it from `./.`.
    pub(super) fn no_call(
        &mut self,
        site: &SiteContext,
        phased: bool,
        capsule: &mut WarpCapsuleData,
    ) {
        self.stop();
        let end = match self.deleted_until {
            Some((contig, end)) if contig == site.contig => end,
            _ => 0,
        };
        let is_kept = |pos: u32| phased || pos < end || pos > site.pos_0based;
        for &pos in site.call_positions.iter().filter(|p| is_kept(**p)) {
            let block = uncallable_block(site.contig, pos, pos.saturating_add(1), phased);
            capsule.ref_blocks.push(self.marked(block));
        }
    }

    /// Records a called genotype at every call position of `site`.
    ///
    /// Where `carries_alt` holds, the call itself makes the position callable: an open run
    /// continues through it, but no block is started for it.
    pub(super) fn push_call(
        &mut self,
        site: &SiteContext,
        evidence: RefEvidence,
        capsule: &mut WarpCapsuleData,
        carries_alt: impl Fn(u32) -> bool,
    ) {
        for &pos in &site.call_positions {
            if pos == site.pos_0based {
                self.push_site(site, evidence, capsule, !carries_alt(pos));
                continue;
            }
            // Trimmed positions right of `POS` can interleave with later lines, so they stay
            // separate blocks.
            self.stop();
            if !carries_alt(pos) {
                let end = pos.saturating_add(1);
                capsule
                    .ref_blocks
                    .push(self.marked(evidence.block(site.contig, pos, end)));
            }
        }
    }

    fn push_site(
        &mut self,
        site: &SiteContext,
        evidence: RefEvidence,
        capsule: &mut WarpCapsuleData,
        start_block: bool,
    ) {
        if (start_block || self.bridge) && self.try_extend(site, evidence, start_block, capsule) {
            if self.state != RunState::Contiguous {
                self.state = RunState::Sites(site.site_ordinal);
            }
        } else if start_block {
            let end = site.pos_0based.saturating_add(1);
            capsule
                .ref_blocks
                .push(self.marked(evidence.block(site.contig, site.pos_0based, end)));
            self.state = RunState::Sites(site.site_ordinal);
        } else {
            self.stop();
        }
    }

    /// Whether a bridged gap after `block` would give an unusual ploidy to bases that a deletion of
    /// the sample covers. The `*` there has the ploidy of the deletion.
    fn hides_star_ploidy(&self, block: &ReferenceBlockInterval) -> bool {
        block.attrs.ploidy.is_some()
            && self
                .deleted_until
                .is_some_and(|(contig, end)| contig == block.contig && end > block.end_0based_excl)
    }

    /// Extends a run that ends at a record site through every site up to `site`, all known to
    /// continue it. Returns `false`, changing nothing, when the run ends in a reference block or in a
    /// deletion that matters for the ploidy.
    pub(super) fn jump(
        &mut self,
        site: &SiteContext,
        gap: bool,
        capsule: &mut WarpCapsuleData,
    ) -> bool {
        let (RunState::Sites(_), Some(prev)) = (self.state, capsule.ref_blocks.last_mut()) else {
            return false;
        };
        if gap && self.hides_star_ploidy(prev) {
            return false;
        }
        prev.end_0based_excl = site.pos_0based.saturating_add(1);
        prev.attrs.sites_only |= gap;
        self.state = RunState::Sites(site.site_ordinal);
        true
    }

    /// Records a reference block `[POS, end)`.
    pub(super) fn push_block(
        &mut self,
        site: &SiteContext,
        end: u32,
        evidence: RefEvidence,
        merge: BlockMerge,
        capsule: &mut WarpCapsuleData,
    ) {
        let is_block_record = site.is_block_record();
        let listed = self.listed && !is_block_record;
        let can_continue = matches!(self.state, RunState::Contiguous | RunState::Sites(_));
        if (!is_block_record || merge.coalesce_blocks)
            && can_continue
            && let Some(prev) = capsule.ref_blocks.last_mut()
            && matches_evidence(prev, site, evidence, merge.ignore_missing)
            && matches_phase(prev, evidence)
            && !prev.attrs.sites_only
            && prev.attrs.listed == listed
            && if is_block_record {
                prev.end_0based_excl == site.pos_0based
            } else {
                prev.end_0based_excl >= site.pos_0based
            }
        {
            widen(prev, end, evidence);
        } else {
            let mut block = evidence.block(site.contig, site.pos_0based, end);
            block.attrs.listed = listed;
            capsule.ref_blocks.push(block);
        }
        self.state = RunState::Contiguous;
    }

    /// Records an uncallable reference block (`./.` or `.|.`).
    pub(super) fn push_uncallable_block(
        &mut self,
        site: &SiteContext,
        mut block: ReferenceBlockInterval,
        merge: BlockMerge,
        capsule: &mut WarpCapsuleData,
    ) {
        let is_block_record = site.is_block_record();
        let listed = self.listed && !is_block_record;
        block.attrs.listed = listed;
        if merge.coalesce_blocks
            && self.state == RunState::Uncallable
            && let Some(prev) = capsule.ref_blocks.last_mut()
            && prev.band == CallabilityBand::Band0Uncallable
            && prev.contig == block.contig
            && prev.end_0based_excl == block.start_0based
            && !prev.attrs.sites_only
            && prev.attrs.listed == listed
            && prev.attrs.phased == block.attrs.phased
            && prev.attrs.ploidy == block.attrs.ploidy
            && prev.attrs.one_copy == block.attrs.one_copy
            && prev.attrs.called_first == block.attrs.called_first
            && (merge.ignore_missing || prev.attrs.missing == block.attrs.missing)
        {
            prev.end_0based_excl = prev.end_0based_excl.max(block.end_0based_excl);
            prev.min_dp = prev.min_dp.min(block.min_dp);
            prev.min_gq = prev.min_gq.min(block.min_gq);
        } else {
            capsule.ref_blocks.push(block);
        }
        self.state = RunState::Uncallable;
    }

    /// The phase of a call that carries an allele is kept with the allele, so only a call of `REF`
    /// must have the phase of the run. How a single copy is written is kept in the run for both.
    fn try_extend(
        self,
        site: &SiteContext,
        evidence: RefEvidence,
        is_ref: bool,
        capsule: &mut WarpCapsuleData,
    ) -> bool {
        let Some(prev) = capsule.ref_blocks.last_mut() else {
            return false;
        };
        if !matches!(self.state, RunState::Contiguous | RunState::Sites(_))
            || prev.attrs.listed != self.listed
            || !matches_evidence(prev, site, evidence, false)
            || prev.attrs.one_copy != evidence.one_copy
            || (is_ref && !matches_phase(prev, evidence))
        {
            return false;
        }
        let gap = site.pos_0based > prev.end_0based_excl;
        if gap {
            let consecutive = matches!(self.state, RunState::Sites(last)
                if last == site.site_ordinal || last.saturating_add(1) == site.site_ordinal);
            let window = |pos: u32| pos / WINDOW_SIZE_BP;
            if !self.bridge
                || !consecutive
                || self.hides_star_ploidy(prev)
                || prev.end_0based_excl < site.bridge_floor
                || window(prev.end_0based_excl.saturating_sub(1)) != window(site.pos_0based)
            {
                return false;
            }
            prev.attrs.sites_only = true;
        }
        widen(prev, site.pos_0based.saturating_add(1), evidence);
        true
    }
}

/// Block without any evidence.
fn uncallable_block(
    contig: ContigId,
    start_0based: u32,
    end_0based_excl: u32,
    phased: bool,
) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig,
        start_0based,
        end_0based_excl,
        band: CallabilityBand::Band0Uncallable,
        min_dp: 0,
        min_gq: 0,
        attrs: RefBlockAttrs {
            missing: MissingQuality::of(None, None),
            phased,
            ..RefBlockAttrs::default()
        },
    }
}

fn matches_phase(prev: &ReferenceBlockInterval, evidence: RefEvidence) -> bool {
    prev.attrs.phased == evidence.phased
        && prev.attrs.called_first == evidence.called_first
        && prev.attrs.one_copy == evidence.one_copy
}

fn widen(prev: &mut ReferenceBlockInterval, end: u32, evidence: RefEvidence) {
    prev.end_0based_excl = prev.end_0based_excl.max(end);
    prev.min_dp = prev.min_dp.min(evidence.min_dp);
    prev.min_gq = prev.min_gq.min(evidence.min_gq);
}

fn matches_evidence(
    prev: &ReferenceBlockInterval,
    site: &SiteContext,
    evidence: RefEvidence,
    ignore_missing: bool,
) -> bool {
    prev.contig == site.contig
        && prev.start_0based <= site.pos_0based
        && prev.band == evidence.band
        && (ignore_missing || prev.attrs.missing == evidence.missing)
        && prev.attrs.ploidy == evidence.ploidy
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used, clippy::indexing_slicing)]

    use std::io::Cursor;

    use warptile_capsule::{CapsuleMode, HeaderTemplateStore, WarpCapsuleData, WarpCapsuleReader};
    use warptile_core::{
        CallabilityBand, CallsetId, GlobalSubjectId, ModalitySlot, StorageProfile,
    };

    use super::super::site::{IngestStreamState, stage_line};
    use super::super::{
        StreamingBulkConfig, VcfIngestOptions, ingest_vcf_str, ingest_vcf_str_collapsing,
        stream_vcf_reader_bulk_collapsing,
    };
    use super::{BlockMerge, CallabilityRun, RefEvidence};
    use crate::contig::ContigRegistry;

    const GVCF_HEADER: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=100000>
##ALT=<ID=NON_REF,Description=\"Non-ref\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Quality\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1
";

    #[test]
    fn coalesces_adjacent_same_band_gvcf_blocks_and_preserves_min_gq() {
        let gvcf = format!(
            "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t0/0:32:39
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=140\tGT:DP:GQ\t0/0:28:36
chr1\t141\t.\tG\t<NON_REF>\t.\t.\tEND=160\tGT:DP:GQ\t0/0:35:33
"
        );
        let opts = VcfIngestOptions::default();
        let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let collapsed =
            ingest_vcf_str_collapsing(&gvcf, &opts, &mut hs, &mut contigs, None).unwrap();
        let blocks = &collapsed[0].data.ref_blocks;
        assert_eq!(blocks.len(), 1);
        assert_eq!(blocks[0].start_0based, 99);
        assert_eq!(blocks[0].end_0based_excl, 160);
        assert_eq!(blocks[0].band, CallabilityBand::Band3HighPass);
        assert_eq!(blocks[0].min_dp, 28);
        assert_eq!(blocks[0].min_gq, 33);

        // Strict lossless ClinicalDual (!collapse_hom_ref) preserves separate MIN_DP/GQ blocks.
        let (mut hs2, mut contigs2) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let lossless = ingest_vcf_str(&gvcf, &opts, &mut hs2, &mut contigs2, None).unwrap();
        let lossless_blocks = &lossless[0].data.ref_blocks;
        assert_eq!(lossless_blocks.len(), 3);
        assert_eq!(lossless_blocks[0].min_gq, 39);
        assert_eq!(lossless_blocks[1].min_gq, 36);
        assert_eq!(lossless_blocks[2].min_gq, 33);

        // QuantizedBiobank coalesces even without collapse_hom_ref.
        let q_opts = VcfIngestOptions {
            mode: CapsuleMode::QuantizedBiobank,
            ..opts
        };
        let (mut hs3, mut contigs3) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let quant = ingest_vcf_str(&gvcf, &q_opts, &mut hs3, &mut contigs3, None).unwrap();
        assert_eq!(quant[0].data.ref_blocks.len(), 1);
        assert_eq!(quant[0].data.ref_blocks[0].min_gq, 33);
    }

    #[test]
    fn different_bands_gaps_and_intervening_calls_do_not_merge() {
        let gvcf = format!(
            "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t0/0:30:40
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=140\tGT:DP:GQ\t0/0:30:10
chr1\t145\t.\tG\t<NON_REF>\t.\t.\tEND=160\tGT:DP:GQ\t0/0:30:10
chr1\t161\t.\tT\tA,<NON_REF>\t99\tPASS\t.\tGT:DP:GQ\t0/1:30:50
chr1\t162\t.\tA\t<NON_REF>\t.\t.\tEND=180\tGT:DP:GQ\t0/0:30:40
"
        );
        let opts = VcfIngestOptions::default();
        let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let collapsed =
            ingest_vcf_str_collapsing(&gvcf, &opts, &mut hs, &mut contigs, None).unwrap();
        let blocks = &collapsed[0].data.ref_blocks;
        assert_eq!(blocks.len(), 4);
        let got: Vec<_> = blocks
            .iter()
            .map(|b| (b.start_0based, b.end_0based_excl, b.band))
            .collect();
        assert_eq!(
            got,
            [
                (99, 120, CallabilityBand::Band3HighPass),
                (120, 140, CallabilityBand::Band1Low),
                (144, 160, CallabilityBand::Band1Low),
                (161, 180, CallabilityBand::Band3HighPass),
            ]
        );

        // Explicit `run.stop()` prevents merging even touching same-band blocks.
        let mut st = IngestStreamState::default();
        let mut ctg = ContigRegistry::new();
        let s1 = stage_line(
            "chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT\t0/0",
            &mut st,
            &mut ctg,
        )
        .unwrap()
        .site;
        let s2 = stage_line(
            "chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=140\tGT\t0/0",
            &mut st,
            &mut ctg,
        )
        .unwrap()
        .site;
        let ev = RefEvidence::new(Some(40), Some(30), None, &opts);
        let merge = BlockMerge {
            coalesce_blocks: true,
            ignore_missing: false,
        };
        let mut cap = WarpCapsuleData::new(
            CallsetId(1),
            GlobalSubjectId(1),
            ModalitySlot::HiFiWgs,
            CapsuleMode::LosslessClinical,
        );
        let mut run = CallabilityRun::default();
        run.push_block(&s1, 120, ev, merge, &mut cap);
        run.stop();
        run.push_block(&s2, 140, ev, merge, &mut cap);
        assert_eq!(cap.ref_blocks.len(), 2);
    }

    #[test]
    fn coalesces_touching_uncallable_and_site_listed_gvcf_blocks() {
        let gvcf = format!(
            "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t./.:0:0
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=150\tGT:DP:GQ\t./.:0:0
chr1\t151\t.\tG\t<NON_REF>\t.\t.\tEND=170\tGT:DP:GQ\t0/0:30:40
chr1\t171\t.\tT\t<NON_REF>\t.\t.\tEND=200\tGT:DP:GQ\t0/0:25:35
"
        );
        let opts = VcfIngestOptions::default();
        let (mut hs, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let cfg = StreamingBulkConfig {
            site_list: Some(7),
            ..StreamingBulkConfig::default()
        };
        let streamed = stream_vcf_reader_bulk_collapsing(
            Cursor::new(gvcf.as_bytes()),
            &opts,
            &mut hs,
            &mut contigs,
            None,
            cfg,
            |_| Ok(()),
        )
        .unwrap();
        let data = WarpCapsuleReader::open(&streamed.capsules[0].capsule_bytes, None)
            .unwrap()
            .read_all()
            .unwrap();
        assert_eq!(data.ref_blocks.len(), 2);
        assert_eq!(
            (
                data.ref_blocks[0].start_0based,
                data.ref_blocks[0].end_0based_excl,
                data.ref_blocks[0].band,
            ),
            (99, 150, CallabilityBand::Band0Uncallable)
        );
        assert_eq!(
            (
                data.ref_blocks[1].start_0based,
                data.ref_blocks[1].end_0based_excl,
                data.ref_blocks[1].band,
            ),
            (150, 200, CallabilityBand::Band3HighPass)
        );

        // LocusGt ignores missing quality differences when coalescing.
        let mixed = format!(
            "{GVCF_HEADER}\
chr1\t100\t.\tA\t<NON_REF>\t.\t.\tEND=120\tGT:DP:GQ\t0/0:30:40
chr1\t121\t.\tC\t<NON_REF>\t.\t.\tEND=150\tGT:DP:GQ\t0/0:.:.
"
        );
        let gt_opts = VcfIngestOptions {
            storage_profile: StorageProfile::LocusGt,
            ..opts
        };
        let (mut hs2, mut contigs2) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let gt_out = ingest_vcf_str(&mixed, &gt_opts, &mut hs2, &mut contigs2, None).unwrap();
        assert_eq!(gt_out[0].data.ref_blocks.len(), 1);
        assert_eq!(
            (
                gt_out[0].data.ref_blocks[0].start_0based,
                gt_out[0].data.ref_blocks[0].end_0based_excl
            ),
            (99, 150)
        );
    }
}
