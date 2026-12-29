//! Concrete `PAF`/`GAF` *de novo* assembly capsule with `ragc`-style Zstd contig blocks.
//!
//! [`PafGafAssemblyCapsule`] stores haplotype contigs as independently Zstd-compressed
//! blocks, keeps `cg:Z:` alignments against named reference contigs, and projects the
//! CIGAR operations into linear [`CapsuleVariantRecord`]s:
//!
//! - `X` (and mismatching `M` bases) become SNVs.
//! - `I` becomes a left-anchored insertion, or a content-addressed `NovelAssemblySeq`
//!   (VRS `sha512t24u` digest) when the insertion is `>= 50 bp`.
//! - `D` becomes a left-anchored deletion (symbolic `<DEL>` when `>= 50 bp`) and, for
//!   deletions, a [`SpanningDeletionInterval`] over the deleted bases.
//!
//! The capsule is haploid: projected calls carry `GT = 1` with a `Haploid` ploidy override,
//! and spanning deletions are flagged `is_hom` because the sole haplotype carries `*`.

use std::collections::BTreeMap;

use warptile_core::{
    AlleleFlags, AllelePayload, AlleleUid, AssemblyCapsule, CallabilityBand, CapsuleVariantRecord,
    CompressedContigBlock, ContigId, CoordSystemDigest, CoreError, ExtTagValue, FlaggerState,
    GenotypeCall, HaploidQvInterval, LocusAnchor, PartitionKind, PhaseInfo, PloidyException,
    ReferenceBlockInterval, SpanningDeletionInterval, sha512t24u,
};

use crate::cigar::{AlignmentFormat, AssemblyAlignment, CigarOp, parse_alignment_line};
use crate::format::{MAX_ASSEMBLY_CONTIG_BYTES, ZSTD_LEVEL};
use crate::section::{compress_zstd_tl, decompress_zstd_bounded};

/// Minimum insertion/deletion length treated as a structural variant.
pub const SV_MIN_LEN: u32 = 50;
/// Minimum deletion length emitting a spanning deletion interval.
pub const SPANNING_DEL_MIN_LEN: u32 = 1;
/// Bases of a novel insertion kept inline as a diagnostic preview.
pub const NOVEL_PREVIEW_LEN: usize = 16;

/// Maps a `Flagger`/`Merqury` interval to a 4-band callability tier.
#[must_use]
pub const fn qv_interval_band(interval: &HaploidQvInterval) -> CallabilityBand {
    if !matches!(interval.flagger_state, FlaggerState::Callable) {
        return CallabilityBand::Band0Uncallable;
    }
    match interval.merqury_qv {
        0 => CallabilityBand::Band0Uncallable,
        1..=29 => CallabilityBand::Band1Low,
        30..=39 => CallabilityBand::Band2Medium,
        _ => CallabilityBand::Band3HighPass,
    }
}

/// Returns the uppercase Watson-Crick reverse-complement of `seq` (preserving IUPAC/other bytes).
#[must_use]
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|b| match b.to_ascii_uppercase() {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            other => other,
        })
        .collect()
}

/// Haploid `PAF`/`GAF` assembly capsule implementing [`AssemblyCapsule`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PafGafAssemblyCapsule {
    haplotype: String,
    coord_system: CoordSystemDigest,
    blocks: Vec<CompressedContigBlock>,
    reference_ids: BTreeMap<String, ContigId>,
    reference_seqs: BTreeMap<ContigId, Vec<u8>>,
    alignments: Vec<AssemblyAlignment>,
    qv_intervals: Vec<HaploidQvInterval>,
}

/// Mutable state while projecting one alignment.
struct Projection<'a> {
    capsule: &'a PafGafAssemblyCapsule,
    aln: &'a AssemblyAlignment,
    contig: ContigId,
    reference: &'a [u8],
    query: Vec<u8>,
    records: Vec<CapsuleVariantRecord>,
    spans: Vec<SpanningDeletionInterval>,
}

impl PafGafAssemblyCapsule {
    /// Builds a capsule from `(contig_name, sequence)` pairs, Zstd-compressing each contig.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on compression failure or duplicate contig names.
    pub fn from_contig_sequences(
        haplotype: &str,
        coord_system: CoordSystemDigest,
        contigs: &[(String, Vec<u8>)],
    ) -> Result<Self, CoreError> {
        let mut blocks: Vec<CompressedContigBlock> = Vec::with_capacity(contigs.len());
        for (name, seq) in contigs {
            if blocks.iter().any(|b| &b.contig_name == name) {
                return Err(CoreError::Codec(format!(
                    "duplicate assembly contig {name}"
                )));
            }
            let zstd_payload = compress_zstd_tl(seq, ZSTD_LEVEL)?;
            blocks.push(CompressedContigBlock {
                contig_name: name.clone(),
                uncompressed_len: crate::wire_ext::len_u64(seq.len())?,
                zstd_payload,
            });
        }
        Self::from_compressed_blocks(haplotype, coord_system, blocks)
    }

    /// Builds a capsule from pre-compressed [`CompressedContigBlock`]s (rejecting duplicates).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if two blocks share the same `contig_name`.
    pub fn from_compressed_blocks(
        haplotype: &str,
        coord_system: CoordSystemDigest,
        blocks: Vec<CompressedContigBlock>,
    ) -> Result<Self, CoreError> {
        for (idx, block) in blocks.iter().enumerate() {
            if blocks
                .get(..idx)
                .is_some_and(|head| head.iter().any(|b| b.contig_name == block.contig_name))
            {
                return Err(CoreError::Codec(format!(
                    "duplicate assembly contig {}",
                    block.contig_name
                )));
            }
        }
        Ok(Self {
            haplotype: haplotype.to_owned(),
            coord_system,
            blocks,
            reference_ids: BTreeMap::new(),
            reference_seqs: BTreeMap::new(),
            alignments: Vec::new(),
            qv_intervals: Vec::new(),
        })
    }

    /// Registers a reference contig (name, compact id, uppercase-normalized bases).
    pub fn add_reference_sequence(&mut self, name: &str, contig: ContigId, seq: &[u8]) {
        self.reference_ids.insert(name.to_owned(), contig);
        self.reference_seqs.insert(contig, seq.to_ascii_uppercase());
    }

    /// Adds a validated alignment whose query and target contigs are registered.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] for unknown contigs or validation errors.
    pub fn add_alignment(&mut self, aln: AssemblyAlignment) -> Result<(), CoreError> {
        aln.validate()?;
        let block = self.block(&aln.query_name)?;
        if u64::from(aln.query_end) > block.uncompressed_len {
            return Err(CoreError::InvalidInterval {
                start: aln.query_start,
                end: aln.query_end,
            });
        }
        let contig = self.reference_id(&aln.target_name)?;
        let ref_len = self.reference_seqs.get(&contig).map_or(0, Vec::len);
        if usize::try_from(aln.target_end).map_or(true, |end| end > ref_len) {
            return Err(CoreError::InvalidInterval {
                start: aln.target_start,
                end: aln.target_end,
            });
        }
        self.alignments.push(aln);
        Ok(())
    }

    /// Parses and adds one `PAF`/`GAF` line carrying a `cg:Z:` tag.
    ///
    /// # Errors
    /// Propagates parsing and [`Self::add_alignment`] errors.
    pub fn add_alignment_line(
        &mut self,
        line: &str,
        format: AlignmentFormat,
    ) -> Result<(), CoreError> {
        self.add_alignment(parse_alignment_line(line, format)?)
    }

    /// Adds one haploid `Flagger`/`Merqury` QV interval.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidInterval`] if `start > end`.
    pub fn add_qv_interval(&mut self, interval: HaploidQvInterval) -> Result<(), CoreError> {
        if interval.start_0based > interval.end_0based_excl {
            return Err(CoreError::InvalidInterval {
                start: interval.start_0based,
                end: interval.end_0based_excl,
            });
        }
        self.qv_intervals.push(interval);
        Ok(())
    }

    /// Returns the registered alignments.
    #[must_use]
    pub fn alignments(&self) -> &[AssemblyAlignment] {
        &self.alignments
    }

    /// Decompresses one assembly contig using bounded streaming Zstd decompression.
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] or [`CoreError::Codec`].
    pub fn contig_sequence(&self, name: &str) -> Result<Vec<u8>, CoreError> {
        let block = self.block(name)?;
        decompress_zstd_bounded(
            &block.zstd_payload,
            block.uncompressed_len,
            MAX_ASSEMBLY_CONTIG_BYTES,
            "assembly contig",
        )
    }

    /// Converts the QV intervals into reference callability blocks (sorted by locus).
    ///
    /// # Errors
    /// Returns [`CoreError::NotFound`] if an interval names an unregistered reference contig.
    pub fn to_reference_blocks(&self) -> Result<Vec<ReferenceBlockInterval>, CoreError> {
        let mut out = Vec::with_capacity(self.qv_intervals.len());
        for iv in &self.qv_intervals {
            out.push(ReferenceBlockInterval {
                contig: self.reference_id(&iv.contig_name)?,
                start_0based: iv.start_0based,
                end_0based_excl: iv.end_0based_excl,
                band: qv_interval_band(iv),
                min_dp: 1,
                min_gq: iv.merqury_qv,
                attrs: warptile_core::RefBlockAttrs {
                    ploidy: Some(PloidyException::Haploid),
                    ..warptile_core::RefBlockAttrs::default()
                },
            });
        }
        out.sort_by_key(|b| (b.contig, b.start_0based, b.end_0based_excl));
        Ok(out)
    }

    fn block(&self, name: &str) -> Result<&CompressedContigBlock, CoreError> {
        self.blocks
            .iter()
            .find(|b| b.contig_name == name)
            .ok_or_else(|| CoreError::NotFound(format!("assembly contig {name}")))
    }

    fn reference_id(&self, name: &str) -> Result<ContigId, CoreError> {
        self.reference_ids
            .get(name)
            .copied()
            .ok_or_else(|| CoreError::NotFound(format!("reference contig {name}")))
    }

    /// Returns `(gq, filter)` derived from QV intervals overlapping `pos` on `contig_name`.
    fn qv_annotation(&self, contig_name: &str, pos: u32) -> (u8, Vec<String>) {
        let hit = self.qv_intervals.iter().find(|iv| {
            iv.contig_name == contig_name && pos >= iv.start_0based && pos < iv.end_0based_excl
        });
        match hit {
            None if self.qv_intervals.is_empty() => (0, vec!["PASS".to_owned()]),
            None => (0, vec!["FlaggerUnassessed".to_owned()]),
            Some(iv) => {
                let label = match iv.flagger_state {
                    FlaggerState::Callable => "PASS",
                    FlaggerState::Collapsed => "FlaggerCollapsed",
                    FlaggerState::Duplicated => "FlaggerDuplicated",
                    FlaggerState::Erroneous => "FlaggerErroneous",
                };
                (iv.merqury_qv, vec![label.to_owned()])
            }
        }
    }

    fn project_one(
        &self,
        aln: &AssemblyAlignment,
    ) -> Result<(Vec<CapsuleVariantRecord>, Vec<SpanningDeletionInterval>), CoreError> {
        let contig = self.reference_id(&aln.target_name)?;
        let reference = self
            .reference_seqs
            .get(&contig)
            .ok_or_else(|| CoreError::NotFound(format!("reference bases {}", aln.target_name)))?;
        let full = self.contig_sequence(&aln.query_name)?;
        let qs = crate::format::to_usize(u64::from(aln.query_start), "query start")?;
        let qe = crate::format::to_usize(u64::from(aln.query_end), "query end")?;
        let slice = full.get(qs..qe).ok_or(CoreError::InvalidInterval {
            start: aln.query_start,
            end: aln.query_end,
        })?;
        let query = if aln.reverse {
            reverse_complement(slice)
        } else {
            slice.to_ascii_uppercase()
        };
        let mut p = Projection {
            capsule: self,
            aln,
            contig,
            reference,
            query,
            records: Vec::new(),
            spans: Vec::new(),
        };
        p.run()?;
        Ok((p.records, p.spans))
    }
}

fn bases(seq: &[u8], start: u32, len: u32) -> Result<&[u8], CoreError> {
    let s = usize::try_from(start).map_err(|_| CoreError::IntegerOverflow { context: "pos" })?;
    let n = usize::try_from(len).map_err(|_| CoreError::IntegerOverflow { context: "len" })?;
    seq.get(s..s.saturating_add(n))
        .ok_or(CoreError::InvalidInterval {
            start,
            end: start.saturating_add(len),
        })
}

fn first_base(seq: &[u8], pos: u32) -> Result<u8, CoreError> {
    Ok(bases(seq, pos, 1)?.first().copied().unwrap_or(b'N'))
}

impl Projection<'_> {
    fn run(&mut self) -> Result<(), CoreError> {
        let (mut tpos, mut qpos) = (self.aln.target_start, 0_u32);
        for &op in &self.aln.cigar {
            match op {
                CigarOp::SeqMatch(_) | CigarOp::SoftClip(_) | CigarOp::HardClip(_) => {}
                CigarOp::Match(len) | CigarOp::Mismatch(len) => {
                    let check = matches!(op, CigarOp::Match(_));
                    for step in 0..len {
                        let ref_base = first_base(self.reference, tpos + step)?;
                        let alt_base = first_base(&self.query, qpos + step)?;
                        if !check || ref_base != alt_base {
                            self.emit_snv(tpos + step, qpos + step, ref_base, alt_base)?;
                        }
                    }
                }
                CigarOp::Ins(len) => self.emit_insertion(tpos, qpos, len)?,
                CigarOp::Del(len) => self.emit_deletion(tpos, qpos, len)?,
            }
            tpos += op.target_len();
            qpos += op.query_len();
        }
        Ok(())
    }

    fn push(
        &mut self,
        pos: u32,
        ref_len: u32,
        q: u32,
        q_len: u32,
        payload: AllelePayload,
        flags: AlleleFlags,
    ) {
        let anchor = LocusAnchor::Linear {
            contig: self.contig,
            pos_0based: pos,
            ref_len,
        };
        let allele_uid = AlleleUid::compute(self.capsule.coord_system, &anchor, &payload);
        let (gq, filter) = self.capsule.qv_annotation(&self.aln.target_name, pos);
        let query_pos = if self.aln.reverse {
            // `self.query[q .. q + q_len]` corresponds to `[query_end - q - q_len, query_end - q)`
            // on the forward assembly contig (`op.query_len() - 1` shift vs single-base SNVs).
            self.aln
                .query_end
                .saturating_sub(q)
                .saturating_sub(q_len.max(1))
        } else {
            self.aln.query_start.saturating_add(q)
        };
        self.records.push(CapsuleVariantRecord {
            allele_uid,
            anchor,
            payload,
            flags,
            partition: PartitionKind::GermlineDiploid,
            gt: GenotypeCall::haploid(Some(1)),
            phase: PhaseInfo::default(),
            filter,
            gq,
            dp: 1,
            alt_depth: Some(1),
            somatic_vaf: None,
            heteroplasmy: None,
            local_alleles: None,
            source_alt_index: 1,
            record_id: None,
            qual: None,
            m5mc: None,
            m5hmc: None,
            ploidy_override: Some(PloidyException::Haploid),
            missing: warptile_core::MissingQuality::empty(),
            ext_tags: vec![
                (
                    "ASM_CONTIG".to_owned(),
                    ExtTagValue::Str(self.aln.query_name.clone()),
                ),
                ("ASM_POS".to_owned(), ExtTagValue::Int(i64::from(query_pos))),
                (
                    "ASM_HAP".to_owned(),
                    ExtTagValue::Str(self.capsule.haplotype.clone()),
                ),
            ],
        });
    }

    fn emit_snv(&mut self, t: u32, q: u32, r: u8, a: u8) -> Result<(), CoreError> {
        if r == a {
            return Err(CoreError::InvalidAllele(format!(
                "CIGAR X at {t} has identical bases"
            )));
        }
        let payload = AllelePayload::LinearAlt {
            ref_bases: vec![r],
            alt_bases: vec![a],
        };
        self.push(t, 1, q, 1, payload, AlleleFlags::IS_SNV);
        Ok(())
    }

    /// Left anchor position/base (`t - 1`), or the first base when at the contig start.
    fn anchor(&self, t: u32) -> Result<(u32, u8), CoreError> {
        let pos = t.saturating_sub(1);
        let base = first_base(self.reference, pos)?;
        Ok((pos, base))
    }

    fn emit_insertion(&mut self, t: u32, q: u32, n: u32) -> Result<(), CoreError> {
        let inserted = bases(&self.query, q, n)?.to_vec();
        let (pos, base) = self.anchor(t)?;
        let (payload, flags) = if n >= SV_MIN_LEN {
            let preview_len = inserted.len().min(NOVEL_PREVIEW_LEN);
            let payload = AllelePayload::NovelAssemblySeq {
                seq_vrs_digest: sha512t24u(&inserted),
                length_bp: n,
                inline_preview: inserted.get(..preview_len).unwrap_or_default().to_vec(),
            };
            (payload, AlleleFlags::IS_NOVEL_SEQ | AlleleFlags::IS_SV)
        } else {
            let mut alt = Vec::with_capacity(inserted.len().saturating_add(1));
            if t == 0 {
                // VCFv4.5: position-0 insertion anchors on the immediately following base.
                alt.extend_from_slice(&inserted);
                alt.push(base);
            } else {
                alt.push(base);
                alt.extend_from_slice(&inserted);
            }
            let payload = AllelePayload::LinearAlt {
                ref_bases: vec![base],
                alt_bases: alt,
            };
            (payload, AlleleFlags::empty())
        };
        self.push(pos, 1, q, n, payload, flags);
        Ok(())
    }

    fn emit_deletion(&mut self, t: u32, q: u32, n: u32) -> Result<(), CoreError> {
        let deleted = bases(self.reference, t, n)?.to_vec();
        let (pos, base, ref_len, right_anchor) = if t == 0 {
            let right_pos = n;
            let right = first_base(self.reference, right_pos).ok();
            match right {
                Some(rb) => (0, rb, n.saturating_add(1), true),
                None => (0, deleted.first().copied().unwrap_or(b'N'), n, false),
            }
        } else {
            let (anchor_pos, anchor_base) = self.anchor(t)?;
            (anchor_pos, anchor_base, n.saturating_add(1), false)
        };
        let (payload, flags) = if n >= SV_MIN_LEN {
            let payload = AllelePayload::LinearAlt {
                ref_bases: vec![base],
                alt_bases: b"<DEL>".to_vec(),
            };
            (payload, AlleleFlags::IS_SV)
        } else if t == 0 && right_anchor {
            let mut ref_bases = deleted;
            ref_bases.push(base);
            let payload = AllelePayload::LinearAlt {
                ref_bases,
                alt_bases: vec![base],
            };
            (payload, AlleleFlags::empty())
        } else if t == 0 {
            let payload = AllelePayload::LinearAlt {
                ref_bases: deleted,
                alt_bases: Vec::new(),
            };
            (payload, AlleleFlags::empty())
        } else {
            let mut ref_bases = vec![base];
            ref_bases.extend_from_slice(&deleted);
            let payload = AllelePayload::LinearAlt {
                ref_bases,
                alt_bases: vec![base],
            };
            (payload, AlleleFlags::empty())
        };
        self.push(pos, ref_len, q, 0, payload, flags);
        if n >= SPANNING_DEL_MIN_LEN {
            let origin_allele =
                self.records.last().map(|r| r.allele_uid).ok_or_else(|| {
                    CoreError::InvalidAllele("deletion record missing".to_owned())
                })?;
            self.spans.push(SpanningDeletionInterval {
                contig: self.contig,
                start_0based: t,
                end_0based_excl: t.saturating_add(n),
                is_hom: true,
                origin_allele,
                called_ploidy: None,
            });
        }
        Ok(())
    }
}

impl AssemblyCapsule for PafGafAssemblyCapsule {
    fn haplotype_name(&self) -> &str {
        &self.haplotype
    }

    fn contig_blocks(&self) -> &[CompressedContigBlock] {
        &self.blocks
    }

    fn project_variants(
        &self,
    ) -> Result<(Vec<CapsuleVariantRecord>, Vec<SpanningDeletionInterval>), CoreError> {
        let mut records = Vec::new();
        let mut spans = Vec::new();
        for aln in &self.alignments {
            let (mut r, mut s) = self.project_one(aln)?;
            records.append(&mut r);
            spans.append(&mut s);
        }
        records.sort_by(|a, b| {
            (a.anchor.sort_key(), a.allele_uid).cmp(&(b.anchor.sort_key(), b.allele_uid))
        });
        spans.sort_by_key(|s| (s.contig, s.start_0based, s.end_0based_excl, s.origin_allele));
        Ok((records, spans))
    }

    fn flagger_qv_intervals(&self) -> &[HaploidQvInterval] {
        &self.qv_intervals
    }
}
