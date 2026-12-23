//! Window-chunked streaming bulk `VCF`/`BCF` ingestion capping peak RAM at
//! `O(chunk_windows * samples)` instead of `O(whole_chromosome * samples)`.
//!
//! Each completed window batch seals per-contig chunks once via
//! [`WarpCapsuleWriter::seal_chunks_from_data`] and stitches them verbatim at EOF via
//! [`WarpCapsuleWriter::stitch_chunks`] with zero decompression, zero re-compression, and zero
//! re-encryption.

use std::collections::{BTreeMap, BTreeSet};
use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use noodles::{bcf, bgzf, vcf};
use rayon::prelude::*;
use warptile_capsule::{
    CallsetProvenanceDiff, HeaderTemplateStore, WarpCapsuleData, WarpCapsuleWriter,
};
use warptile_catalog::Fact;
use warptile_core::{
    AlleleUidHashSet, CallsetId, CoreError, EnvelopeCryptor, GlobalSubjectId, ModalitySlot,
    PartitionKind, SubjectStripeId, WindowId,
};

use super::bulk::{
    LINE_BATCH_SIZE, SampleCallabilityRun, VcfLineBatch, parse_bulk_batch, process_batch,
    read_vcf_line_batch,
};
use super::bulk_chunks::{
    SampleChunkBuffer, SampleChunkOut, drain_sample_chunk, extract_cohort_site,
};
use super::io_helpers::{
    init_sample_capsules, is_bgzf_bcf, read_bcf_header_with_raw, read_bounded_header_string,
};
use super::record::ingest_record_buf;
use super::site::IngestStreamState;
use super::{MAX_VCF_HEADER_BYTES, VcfIngestOptions};
use crate::contig::ContigRegistry;
use crate::vcf_export::CohortVariantSite;

/// Configuration for window-chunked streaming bulk `VCF`/`BCF` ingestion.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StreamingBulkConfig {
    /// Completed `64 kb` windows accumulated per [`WindowFactChunk`]. Defaults to `4` (`256 kb`).
    pub chunk_windows: usize,
    /// Emit unencrypted `.warp` capsules with `MODE_FLAG_RAW_SECTIONS` so outer `.blob` v2
    /// shared-dictionary packing avoids double compression. Automatically forced to `false`
    /// whenever an [`EnvelopeCryptor`] is supplied. Defaults to `true`.
    pub raw_sections_for_pack: bool,
}

impl Default for StreamingBulkConfig {
    fn default() -> Self {
        Self {
            chunk_windows: 4,
            raw_sections_for_pack: true,
        }
    }
}

/// Header-derived per-sample callset metadata produced before the first data chunk.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StreamedCallsetMeta {
    /// Original `VCF` sample column name (empty for sites-only inputs).
    pub sample_name: String,
    /// Immutable callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Sequencing/assay modality slot.
    pub modality: ModalitySlot,
    /// Germline vs. somatic callset partition.
    pub partition: PartitionKind,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
}

impl StreamedCallsetMeta {
    /// Converts into the 5-tuple accepted by `WarptileEngine::begin_bulk_window_ingest`.
    #[must_use]
    pub const fn as_meta_tuple(
        &self,
    ) -> (
        CallsetId,
        GlobalSubjectId,
        ModalitySlot,
        PartitionKind,
        Option<[u8; 32]>,
    ) {
        (
            self.callset_id,
            self.subject,
            self.modality,
            self.partition,
            Some(self.header_template_sha256),
        )
    }
}

/// Finalized single-file per-human `.warp` v1 capsule payload emitted at end-of-stream.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct StreamedCapsule {
    /// Original `VCF` sample column name (empty for sites-only inputs).
    pub sample_name: String,
    /// Immutable callset identifier.
    pub callset_id: CallsetId,
    /// Pseudonymized subject identifier.
    pub subject: GlobalSubjectId,
    /// Serialized immutable `.warp` v1 capsule bytes.
    pub capsule_bytes: Vec<u8>,
    /// SHA-256 digest of the deduplicated `VcfHeaderTemplate`.
    pub header_template_sha256: [u8; 32],
    /// Per-callset header provenance diff.
    pub provenance: CallsetProvenanceDiff,
}

impl StreamedCapsule {
    /// Converts into the 3-tuple accepted by `BulkWindowIngestSession::finish_with_capsules`.
    #[must_use]
    pub fn into_payload_tuple(self) -> (CallsetId, GlobalSubjectId, Vec<u8>) {
        (self.callset_id, self.subject, self.capsule_bytes)
    }
}

/// One completed batch of `64 kb` genomic windows emitted during streaming bulk ingestion.
#[derive(Debug, Clone)]
pub struct WindowFactChunk {
    /// Zero-based sequential chunk index (`0, 1, 2, ...`).
    pub chunk_index: usize,
    /// Completed genomic windows covered by this chunk (ascending).
    pub windows: Vec<WindowId>,
    /// Derived facts partitioned by `(SubjectStripeId, WindowId)` for immediate compaction.
    pub facts_by_stripe_window: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    /// Number of variant records processed in this chunk across all samples.
    pub record_count: usize,
    /// Number of coalesced reference blocks emitted in this chunk across all samples.
    pub ref_block_count: usize,
    /// Populated on chunk `0` with header-derived callset metadata.
    pub callsets_meta: Option<Vec<StreamedCallsetMeta>>,
}

/// Final summary and `.warp` capsule payloads returned by [`stream_vcf_bulk_collapsing`].
#[derive(Debug, Clone)]
pub struct StreamingBulkOutput {
    /// Header-derived metadata for every sample callset in VCF column order.
    pub callsets_meta: Vec<StreamedCallsetMeta>,
    /// Finalized single-file `.warp` v1 capsule payloads (one per sample, in VCF column order).
    pub capsules: Vec<StreamedCapsule>,
    /// Deduplicated cohort variant sites collected via [`AlleleUidHashSet`].
    pub unique_sites: Vec<CohortVariantSite>,
    /// Total number of [`WindowFactChunk`] callbacks emitted.
    pub chunks_emitted: usize,
    /// Total variant records across all samples and windows.
    pub total_records: usize,
    /// Total coalesced reference blocks across all samples and windows.
    pub total_ref_blocks: usize,
}

struct StreamChunkState {
    capsules: Vec<(String, WarpCapsuleData)>,
    chunk_buffers: Vec<SampleChunkBuffer>,
    run_states: Vec<SampleCallabilityRun>,
    callsets_meta: Vec<StreamedCallsetMeta>,
    seen_alleles: AlleleUidHashSet,
    unique_sites: Vec<CohortVariantSite>,
    spillover: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    active_windows: BTreeSet<WindowId>,
    current_window: Option<WindowId>,
    chunk_windows: usize,
    raw_sections: bool,
    min_dp: u32,
    chunks_emitted: usize,
    total_records: usize,
    total_ref_blocks: usize,
}

impl StreamChunkState {
    fn new(
        capsules: Vec<(String, WarpCapsuleData)>,
        cfg: StreamingBulkConfig,
        min_dp: u32,
        encrypted: bool,
    ) -> Self {
        let n = capsules.len();
        let callsets_meta = capsules
            .iter()
            .map(|(name, d)| StreamedCallsetMeta {
                sample_name: name.clone(),
                callset_id: d.callset_id,
                subject: d.subject,
                modality: d.modality,
                partition: d.partition,
                header_template_sha256: d.header_template_sha256,
            })
            .collect();
        let chunk_buffers = (0..n).map(|_| SampleChunkBuffer::default()).collect();
        Self {
            capsules,
            chunk_buffers,
            run_states: vec![SampleCallabilityRun::default(); n],
            callsets_meta,
            seen_alleles: AlleleUidHashSet::default(),
            unique_sites: Vec::new(),
            spillover: BTreeMap::new(),
            active_windows: BTreeSet::new(),
            current_window: None,
            chunk_windows: cfg.chunk_windows.max(1),
            raw_sections: cfg.raw_sections_for_pack && !encrypted,
            min_dp,
            chunks_emitted: 0,
            total_records: 0,
            total_ref_blocks: 0,
        }
    }

    fn needs_flush_before(&self, next: WindowId) -> Option<bool> {
        let prev = self.current_window?;
        if prev.contig != next.contig {
            return Some(true);
        }
        (prev != next
            && !self.active_windows.contains(&next)
            && self.active_windows.len() >= self.chunk_windows)
            .then_some(false)
    }

    fn flush_chunk<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
        &mut self,
        contig_end: bool,
        cryptor: Option<&dyn EnvelopeCryptor>,
        on_chunk: &mut F,
    ) -> Result<(), CoreError> {
        if self.active_windows.is_empty() && (!contig_end || self.spillover.is_empty()) {
            return Ok(());
        }
        for (_, cap) in &self.capsules {
            for rec in &cap.records {
                if self.seen_alleles.contains(&rec.allele_uid) {
                    continue;
                }
                if let Some(site) = extract_cohort_site(rec) {
                    self.seen_alleles.insert(rec.allele_uid);
                    self.unique_sites.push(site);
                }
            }
        }
        let min_dp = self.min_dp;
        let raw_sections = self.raw_sections;
        let outs: Vec<SampleChunkOut> = if self.capsules.len() <= 1 {
            self.capsules
                .iter_mut()
                .zip(&mut self.chunk_buffers)
                .map(|((_, c), b)| drain_sample_chunk(c, b, min_dp, cryptor, raw_sections))
                .collect::<Result<_, _>>()?
        } else {
            self.capsules
                .par_iter_mut()
                .zip(&mut self.chunk_buffers)
                .map(|((_, c), b)| drain_sample_chunk(c, b, min_dp, cryptor, raw_sections))
                .collect::<Result<_, _>>()?
        };
        for run in &mut self.run_states {
            run.band = None;
        }
        let ctg = self.active_windows.iter().next().map(|w| w.contig);
        let max_idx = self.active_windows.iter().map(|w| w.window_idx).max();
        let mut by_key: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>> = BTreeMap::new();
        let (mut record_count, mut block_count) = (0_usize, 0_usize);
        for (stripe, rec_n, blk_n, facts) in outs {
            record_count = record_count.saturating_add(rec_n);
            block_count = block_count.saturating_add(blk_n);
            for (win, fact) in facts {
                let spill = !contig_end
                    && ctg == Some(win.contig)
                    && max_idx.is_some_and(|m| win.window_idx > m);
                let dst = if spill {
                    &mut self.spillover
                } else {
                    &mut by_key
                };
                dst.entry((stripe, win)).or_default().push(fact);
            }
        }
        let ready: Vec<_> = self
            .spillover
            .keys()
            .copied()
            .filter(|(_, w)| {
                if contig_end {
                    ctg.is_none_or(|c| w.contig == c)
                } else {
                    ctg == Some(w.contig) && max_idx.is_some_and(|m| w.window_idx <= m)
                }
            })
            .collect();
        for key in ready {
            if let Some(mut facts) = self.spillover.remove(&key) {
                let entry = by_key.entry(key).or_default();
                if entry.len() < facts.len() {
                    std::mem::swap(entry, &mut facts);
                }
                entry.extend(facts);
            }
        }
        let mut wins = std::mem::take(&mut self.active_windows);
        wins.extend(by_key.keys().map(|&(_, w)| w));
        let chunk_index = self.chunks_emitted;
        self.chunks_emitted = self.chunks_emitted.saturating_add(1);
        self.total_records = self.total_records.saturating_add(record_count);
        self.total_ref_blocks = self.total_ref_blocks.saturating_add(block_count);
        on_chunk(WindowFactChunk {
            chunk_index,
            windows: wins.into_iter().collect(),
            facts_by_stripe_window: by_key,
            record_count,
            ref_block_count: block_count,
            callsets_meta: (chunk_index == 0).then(|| self.callsets_meta.clone()),
        })
    }

    fn finalize(
        mut self,
        cryptor: Option<&dyn EnvelopeCryptor>,
    ) -> Result<StreamingBulkOutput, CoreError> {
        self.unique_sites
            .sort_by_key(|s| (s.contig, s.pos_0based, s.allele_uid));
        self.unique_sites.dedup_by_key(|s| s.allele_uid);
        let raw_sections = self.raw_sections;
        let pairs: Vec<_> = self.capsules.into_iter().zip(self.chunk_buffers).collect();
        let capsules: Vec<StreamedCapsule> = if pairs.len() <= 1 {
            pairs
                .into_iter()
                .map(|((n, t), b)| assemble_capsule(n, &t, b, cryptor, raw_sections))
                .collect::<Result<_, _>>()?
        } else {
            pairs
                .into_par_iter()
                .map(|((n, t), b)| assemble_capsule(n, &t, b, cryptor, raw_sections))
                .collect::<Result<_, _>>()?
        };
        Ok(StreamingBulkOutput {
            callsets_meta: self.callsets_meta,
            capsules,
            unique_sites: self.unique_sites,
            chunks_emitted: self.chunks_emitted,
            total_records: self.total_records,
            total_ref_blocks: self.total_ref_blocks,
        })
    }
}

fn assemble_capsule(
    sample_name: String,
    tpl: &WarpCapsuleData,
    buf: SampleChunkBuffer,
    cryptor: Option<&dyn EnvelopeCryptor>,
    raw_sections: bool,
) -> Result<StreamedCapsule, CoreError> {
    let capsule_bytes = WarpCapsuleWriter::stitch_chunks(tpl, buf.chunks, cryptor, raw_sections)?;
    Ok(StreamedCapsule {
        sample_name,
        callset_id: tpl.callset_id,
        subject: tpl.subject,
        capsule_bytes,
        header_template_sha256: tpl.header_template_sha256,
        provenance: tpl.provenance.clone(),
    })
}

/// Auto-detects plain `VCF`, `BGZF`-compressed `VCF` (`.vcf.gz`, via
/// `noodles::bgzf::io::MultithreadedReader`), or `BCFv2.2` (`.bcf`), streams records in `64 kb`
/// window chunks while collapsing pure `0/0` calls, invokes `on_window_chunk` for each completed
/// window batch, and returns finalized `.warp` capsules plus deduplicated `unique_sites`.
///
/// # Errors
/// Returns [`CoreError::Storage`] on I/O errors, [`CoreError::Codec`] on parse/codec failures,
/// or any error returned by `on_window_chunk`.
pub fn stream_vcf_bulk_collapsing<F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    path: &Path,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    on_window_chunk: F,
) -> Result<StreamingBulkOutput, CoreError> {
    let mut probe = [0_u8; 4];
    let n = File::open(path)
        .and_then(|mut f| f.read(&mut probe))
        .map_err(|e| CoreError::Storage(format!("probe {}: {e}", path.display())))?;
    let is_gzip = n >= 2 && probe.first() == Some(&0x1f) && probe.get(1) == Some(&0x8b);
    let ext_bcf = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case("bcf"));
    let file = File::open(path)
        .map_err(|e| CoreError::Storage(format!("open {}: {e}", path.display())))?;
    if ext_bcf || (is_gzip && is_bgzf_bcf(path)?) {
        return stream_bcf_bulk(
            file,
            options,
            headers,
            contigs,
            cryptor,
            config,
            on_window_chunk,
        );
    }
    let reader: Box<dyn BufRead> = if is_gzip {
        Box::new(BufReader::with_capacity(
            256 * 1024,
            bgzf::io::MultithreadedReader::new(file),
        ))
    } else {
        Box::new(BufReader::with_capacity(256 * 1024, file))
    };
    stream_vcf_reader_bulk_collapsing(
        reader,
        options,
        headers,
        contigs,
        cryptor,
        config,
        on_window_chunk,
    )
}

/// Streams a `VCFv4.2`–`v4.5` / `GVCF` `BufRead` source in `64 kb` window chunks while collapsing
/// pure `0/0` calls, invoking `on_window_chunk` for each completed chunk.
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on read/parse/codec errors, or
/// propagates errors returned by `on_window_chunk`.
pub fn stream_vcf_reader_bulk_collapsing<
    R: BufRead,
    F: FnMut(WindowFactChunk) -> Result<(), CoreError>,
>(
    reader: R,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    mut on_window_chunk: F,
) -> Result<StreamingBulkOutput, CoreError> {
    let mut vcf_reader = vcf::io::Reader::new(reader);
    let raw_header = read_bounded_header_string(
        vcf_reader.header_reader(),
        MAX_VCF_HEADER_BYTES,
        "VCF header",
    )?;
    let header: vcf::Header = raw_header
        .parse()
        .map_err(|e| CoreError::Codec(format!("VCF header: {e}")))?;
    contigs.register_vcf_header(&header)?;
    let capsules = init_sample_capsules(&raw_header, &header, options, headers)?;
    let mut state = StreamChunkState::new(capsules, config, options.min_dp, cryptor.is_some());
    let mut stream_state = IngestStreamState::default();
    let mut inner = vcf_reader.into_inner();
    let mut raw_batch = VcfLineBatch::with_capacity(LINE_BATCH_SIZE);

    while read_vcf_line_batch(&mut inner, &mut raw_batch)? {
        let parsed = parse_bulk_batch(
            raw_batch.as_slice(),
            options,
            &mut stream_state,
            contigs,
            state.capsules.len(),
        )?;
        let mut start = 0_usize;
        for (idx, line) in parsed.iter().enumerate() {
            let win = WindowId::from_linear_pos(line.site.contig, line.site.pos_0based).0;
            if let Some(contig_end) = state.needs_flush_before(win) {
                if let Some(sub) = parsed.get(start..idx)
                    && !sub.is_empty()
                {
                    process_batch(sub, options, &mut state.capsules, &mut state.run_states)?;
                }
                state.flush_chunk(contig_end, cryptor, &mut on_window_chunk)?;
                start = idx;
            }
            state.active_windows.insert(win);
            state.current_window = Some(win);
        }
        if let Some(tail) = parsed.get(start..)
            && !tail.is_empty()
        {
            process_batch(tail, options, &mut state.capsules, &mut state.run_states)?;
        }
    }
    state.flush_chunk(true, cryptor, &mut on_window_chunk)?;
    state.finalize(cryptor)
}

fn stream_bcf_bulk<R: Read, F: FnMut(WindowFactChunk) -> Result<(), CoreError>>(
    reader: R,
    options: &VcfIngestOptions,
    headers: &mut HeaderTemplateStore,
    contigs: &mut ContigRegistry,
    cryptor: Option<&dyn EnvelopeCryptor>,
    config: StreamingBulkConfig,
    mut on_window_chunk: F,
) -> Result<StreamingBulkOutput, CoreError> {
    let mut bcf_reader = bcf::io::Reader::new(reader);
    let (raw_header, header) = read_bcf_header_with_raw(&mut bcf_reader)?;
    contigs.register_vcf_header(&header)?;
    let capsules = init_sample_capsules(&raw_header, &header, options, headers)?;
    let mut state = StreamChunkState::new(capsules, config, options.min_dp, cryptor.is_some());
    let mut stream_state = IngestStreamState::default();
    for result in bcf_reader.record_bufs(&header) {
        let record = result.map_err(|e| CoreError::Codec(format!("BCF parse: {e}")))?;
        let contig_id = contigs.register(record.reference_sequence_name())?;
        let pos_1 = record
            .variant_start()
            .map(usize::from)
            .ok_or_else(|| CoreError::Codec("BCF POS".to_owned()))?;
        let pos_0 = u32::try_from(pos_1.saturating_sub(1))
            .map_err(|_| CoreError::IntegerOverflow { context: "BCF POS" })?;
        let win = WindowId::from_linear_pos(contig_id, pos_0).0;
        if let Some(contig_end) = state.needs_flush_before(win) {
            state.flush_chunk(contig_end, cryptor, &mut on_window_chunk)?;
        }
        state.active_windows.insert(win);
        state.current_window = Some(win);
        ingest_record_buf(
            &record,
            options,
            true,
            &mut stream_state,
            contigs,
            &mut state.capsules,
        )?;
    }
    state.flush_chunk(true, cryptor, &mut on_window_chunk)?;
    state.finalize(cryptor)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf_ingest::{ingest_vcf_or_bcf_path_collapsing, into_callset_submission};
    use std::io::Write;
    use tempfile::TempDir;
    use warptile_capsule::WarpCapsuleReader;
    use warptile_catalog::{EngineConfig, LocusQuery, WarptileEngine};
    use warptile_core::{SexKaryotype, VariantClass};

    #[tokio::test]
    async fn streaming_vcf_and_bgzf_match_monolithic_bulk_exactly() -> Result<(), CoreError> {
        let vcf = concat!(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=500000>\n##contig=<ID=chr2,length=500000>\n",
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"G\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"D\">\n",
            "##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"Q\">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"A\">\n",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS0\tS1\tS2\tS3\n",
            "chr1\t1000\trs1\tA\tG\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:45:15,15\t0/0:30:40:30,0\t1/1:32:50:0,32\t./.:0:0:0,0\n",
            "chr1\t65531\tdel1\tACGTACGTACGTACGTACGTACGTAC\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:28:42:14,14\t0/0:30:40:30,0\t0/0:30:40:30,0\t1/1:30:48:0,30\n",
            "chr1\t65541\trs2\tC\tT\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:27,3\t0/1:30:45:15,15\t0/0:30:40:30,0\t0/0:30:40:30,0\n",
            "chr1\t70000\trs3\tG\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:30,0\t1/1:35:50:0,35\t0/1:30:44:15,15\t0/0:30:40:30,0\n",
            "chr1\t132000\trs4\tT\tC\t90\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:50:0,30\t0/0:30:40:30,0\t0/1:30:45:15,15\t0/1:30:42:15,15\n",
            "chr1\t200000\trs5\tA\tT\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:30,0\t0/1:30:45:15,15\t0/0:30:40:30,0\t1/1:30:50:0,30\n",
            "chr2\t2000\trs6\tC\tG\t90\tPASS\t.\tGT:DP:GQ:AD\t0/1:30:45:15,15\t0/1:30:45:15,15\t0/0:30:40:30,0\t0/0:30:40:30,0\n",
            "chr2\t72000\trs7\tG\tT\t90\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:40:30,0\t0/0:30:40:30,0\t1/1:30:50:0,30\t0/1:30:44:15,15\n",
            "chr2\t135000\trs8\tT\tA\t90\tPASS\t.\tGT:DP:GQ:AD\t1/1:30:50:0,30\t0/0:30:40:30,0\t0/0:30:40:30,0\t0/1:30:45:15,15\n",
        );
        let io_e = |e: std::io::Error| CoreError::Storage(e.to_string());
        let dir = TempDir::new().map_err(io_e)?;
        let (plain, gz) = (dir.path().join("c.vcf"), dir.path().join("c.vcf.gz"));
        std::fs::write(&plain, vcf).map_err(io_e)?;
        let mut w = bgzf::io::Writer::new(File::create(&gz).map_err(io_e)?);
        w.write_all(vcf.as_bytes()).map_err(io_e)?;
        let _ = w.finish().map_err(io_e)?;

        let opts = VcfIngestOptions::default();
        let (mut mh, mut mc) = (HeaderTemplateStore::new(), ContigRegistry::new());
        let mono_in = ingest_vcf_or_bcf_path_collapsing(&plain, &opts, &mut mh, &mut mc, None)?;
        let mono_data: Vec<_> = mono_in.iter().map(|c| c.data.clone()).collect();
        let cfg = EngineConfig {
            durable_wal: false,
            ..EngineConfig::default()
        };
        let mut mono = WarptileEngine::init_in_memory(cfg.clone()).await?;
        let subs = mono_in.into_iter().map(into_callset_submission).collect();
        let _ = mono.ingest_bulk_and_compact(subs, SexKaryotype::XX).await?;

        for (path, cw, raw_pack) in [(&plain, 1_usize, true), (&gz, 2_usize, false)] {
            let mut sh = HeaderTemplateStore::new();
            let mut sc = ContigRegistry::new();
            let mut chunks = Vec::new();
            let scfg = StreamingBulkConfig {
                chunk_windows: cw,
                raw_sections_for_pack: raw_pack,
            };
            let out = stream_vcf_bulk_collapsing(path, &opts, &mut sh, &mut sc, None, scfg, |c| {
                chunks.push(c);
                Ok(())
            })?;
            assert!(out.chunks_emitted >= 4 && out.unique_sites.len() == 9);
            for (streamed, expected) in out.capsules.iter().zip(&mono_data) {
                let reader = WarpCapsuleReader::open(&streamed.capsule_bytes, None)?;
                assert_eq!(reader.header().is_raw_sections(), raw_pack);
                assert_eq!(reader.read_all()?, *expected);
            }

            let mut eng = WarptileEngine::init_in_memory(cfg.clone()).await?;
            let meta = out
                .callsets_meta
                .iter()
                .map(StreamedCallsetMeta::as_meta_tuple);
            let mut sess = eng.begin_bulk_window_ingest(meta, SexKaryotype::XX)?;
            for ch in chunks {
                sess.record_counts(ch.record_count, ch.ref_block_count);
                let _ = sess
                    .compact_and_upload_window_chunk(&mut eng, ch.facts_by_stripe_window)
                    .await?;
            }
            let caps = out
                .capsules
                .into_iter()
                .map(StreamedCapsule::into_payload_tuple);
            let _ = sess.finish_with_capsules(&mut eng, caps).await?;
            assert_eq!(
                eng.current_snapshot().counts,
                mono.current_snapshot().counts
            );
            for s in &out.unique_sites {
                let q = LocusQuery::at(s.contig, s.pos_0based, s.variant_class)
                    .with_allele(s.allele_uid);
                assert_eq!(eng.query_locus_an(&q)?, mono.query_locus_an(&q)?);
                assert_eq!(eng.query_carriers(&q)?, mono.query_carriers(&q)?);
            }
            for (name, end) in [("chr1", 262_144_u32), ("chr2", 196_608_u32)] {
                let c = sc.register(name)?;
                let got = eng.query_region_summary(c, 0, end, VariantClass::Snv)?;
                let exp = mono.query_region_summary(c, 0, end, VariantClass::Snv)?;
                assert_eq!(got, exp);
            }
        }
        Ok(())
    }
}
