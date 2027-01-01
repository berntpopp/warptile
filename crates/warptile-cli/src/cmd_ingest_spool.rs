//! Spooled bulk ingest and streaming configuration helpers for `cmd_ingest`.

use std::collections::{BTreeMap, BTreeSet};
use std::path::Path;

use rayon::prelude::*;
use warptile_catalog::{
    BulkCallsetMeta, BulkWindowIngestSession, Fact, WarptileEngine, WindowFact,
    derive_callset_facts,
};
use warptile_core::{
    CoreError, EnvelopeCryptor, SexKaryotype, StorageProfile, SubjectStripeId, WindowId,
};
use warptile_io::{
    IngestedCallset, SpooledCallsets, StreamingBulkConfig, into_callset_submission, is_stdin_path,
};

use super::{
    MAX_WAITING_BYTES, MAX_WAVE_RECORDS, ResolvedIngestParams, callset_batch, callset_receipt,
    commit_bulk_session,
};
use crate::ingest_plan::PlannedCallset;

pub(super) async fn ingest_spooled_bulk(
    engine: &mut WarptileEngine,
    callsets: &mut SpooledCallsets,
    (planned, header_digests): (&[PlannedCallset], &[[u8; 32]]),
    cap_cryptor: Option<&dyn EnvelopeCryptor>,
    params: ResolvedIngestParams,
    min_witness_ad: u16,
) -> Result<(u64, Vec<serde_json::Value>), CoreError> {
    let headers = header_digests.iter().copied().map(Some);
    let mut bulk = SpooledBulk::begin(engine, planned, headers, params, min_witness_ad)?;
    let batch_size = (MAX_WAVE_RECORDS / callsets.avg_records_per_callset().max(1))
        .clamp(1, callset_batch().min(64));
    while !callsets.is_empty() {
        let batch = callsets.next_callset_batch(batch_size, cap_cryptor)?;
        if batch.is_empty() {
            break;
        }
        bulk.add(engine, batch).await?;
    }
    bulk.finish(engine).await
}

/// Bulk import of whole callsets, whose facts become tiles without a detour through the log.
pub(crate) struct SpooledBulk {
    session: BulkWindowIngestSession,
    params: ResolvedIngestParams,
    min_witness_ad: u16,
    per_callset: Vec<serde_json::Value>,
    window_facts: BTreeMap<(SubjectStripeId, WindowId), Vec<Fact>>,
    waiting_bytes: usize,
}

impl SpooledBulk {
    pub(crate) fn begin(
        engine: &mut WarptileEngine,
        planned: &[PlannedCallset],
        headers: impl IntoIterator<Item = Option<[u8; 32]>>,
        params: ResolvedIngestParams,
        min_witness_ad: u16,
    ) -> Result<Self, CoreError> {
        let (m, part, dom) = (params.modality, params.partition, params.domain);
        let metas = planned.iter().zip(headers).map(|(p, header)| {
            BulkCallsetMeta::from((p.callset, p.subject, m, part, header)).with_domain(dom)
        });
        Ok(Self {
            session: engine.begin_bulk_window_ingest(metas, SexKaryotype::Unknown)?,
            params,
            min_witness_ad,
            per_callset: Vec::with_capacity(planned.len()),
            window_facts: BTreeMap::new(),
            waiting_bytes: 0,
        })
    }

    pub(crate) async fn add(
        &mut self,
        engine: &mut WarptileEngine,
        batch: Vec<IngestedCallset>,
    ) -> Result<(), CoreError> {
        let (params, min_witness_ad) = (self.params, self.min_witness_ad);
        let (skip_caps, min_dp) = (
            params.storage_profile.is_locus_only(),
            engine.staged_snapshot().policy.min_dp,
        );
        let prepared: Vec<(_, _, BTreeSet<WindowFact>, _, _)> = batch
            .into_par_iter()
            .map(|item| {
                let counts = (item.data.records.len(), item.data.ref_blocks.len());
                let (cid, sid) = (item.data.callset_id, item.data.subject);
                let stripe = sid.stripe_id()?;
                let mut receipt = callset_receipt(&item, 0);
                let mut sub = into_callset_submission(item);
                sub.min_witness_ad = min_witness_ad;
                sub.domain = params.domain;
                let facts = derive_callset_facts(&sub, min_dp)?;
                if let Some(obj) = receipt.as_object_mut() {
                    obj.insert("added_events".to_owned(), facts.len().into());
                }
                Ok((
                    stripe,
                    (!skip_caps).then_some((cid, sid, sub.capsule_bytes)),
                    facts,
                    counts,
                    receipt,
                ))
            })
            .collect::<Result<_, CoreError>>()?;

        let mut capsules = Vec::with_capacity(if skip_caps { 0 } else { prepared.len() });
        for (stripe, capsule, facts, counts, receipt) in prepared {
            self.session.record_counts(counts.0, counts.1);
            capsules.extend(capsule);
            self.per_callset.push(receipt);
            self.waiting_bytes = self
                .waiting_bytes
                .saturating_add(facts.len().saturating_mul(size_of::<Fact>()));
            for (window, fact) in facts {
                let waiting = self.window_facts.entry((stripe, window));
                waiting.or_default().push(fact);
            }
        }
        if !capsules.is_empty() {
            self.session
                .seal_and_upload_capsule_chunk(engine, capsules)
                .await?;
        }
        if self.waiting_bytes >= MAX_WAITING_BYTES {
            // shortcut: wave flushes re-merge staged windows; route dual-axis bulk to stream_vcf_bulk for >10k-sample multi-window cohorts
            self.waiting_bytes = 0;
            let chunk = std::mem::take(&mut self.window_facts);
            self.session
                .compact_and_upload_window_chunk(engine, chunk)
                .await?;
        }
        Ok(())
    }

    /// Commits; returns the sequence number and a receipt per callset.
    pub(crate) async fn finish(
        mut self,
        engine: &mut WarptileEngine,
    ) -> Result<(u64, Vec<serde_json::Value>), CoreError> {
        if !self.window_facts.is_empty() {
            self.session
                .compact_and_upload_window_chunk(engine, self.window_facts)
                .await?;
        }
        let profile = self.params.storage_profile;
        let report = commit_bulk_session(self.session, engine, profile).await?;
        Ok((report.committed_seq, self.per_callset))
    }
}

pub(super) async fn stream_ingested_callsets(
    engine: &mut WarptileEngine,
    ingested: Vec<IngestedCallset>,
    params: ResolvedIngestParams,
    min_witness_ad: u16,
) -> Result<Vec<serde_json::Value>, CoreError> {
    let (mut per_callset, skip_caps) = (
        Vec::with_capacity(ingested.len()),
        params.storage_profile.is_locus_only(),
    );
    for item in ingested {
        let mut entry = callset_receipt(&item, 0);
        let mut sub = into_callset_submission(item);
        sub.min_witness_ad = min_witness_ad;
        sub.domain = params.domain;
        if skip_caps {
            sub.capsule_bytes.clear();
        }
        let added = engine.ingest_callset(sub).await?.added_events;
        if let Some(obj) = entry.as_object_mut() {
            obj.insert("added_events".to_owned(), added.into());
        }
        per_callset.push(entry);
    }
    Ok(per_callset)
}

pub(super) fn build_bulk_stream_cfg(
    input_path: &Path,
    storage_profile: StorageProfile,
    list_id: Option<u64>,
) -> Result<(usize, StreamingBulkConfig), CoreError> {
    let sample_count = if is_stdin_path(input_path) {
        1
    } else {
        usize::try_from(warptile_io::sample_count(input_path)?).unwrap_or(usize::MAX)
    };
    let cfg = StreamingBulkConfig {
        chunk_windows: (64_000_usize / sample_count.max(1)).clamp(1, 256),
        storage_profile,
        columnar: sample_count > 1 && !is_stdin_path(input_path),
        site_list: list_id,
        max_waiting_bytes: MAX_WAITING_BYTES,
        ..StreamingBulkConfig::default()
    };
    Ok((sample_count, cfg))
}
