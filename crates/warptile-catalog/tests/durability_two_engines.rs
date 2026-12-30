//! Randomised test of two engines on one store against a single-writer model: whatever a client was
//! told succeeded is there, whatever it was told is gone stays gone, and every engine is always
//! consistent in itself. Operations of the two engines interleave at every store request.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

use crate::durability;

use std::collections::BTreeMap;
use std::fmt;
use std::sync::{Arc, Mutex};

use async_trait::async_trait;
use durability::{CHR1, POS, ac, assert_capsule, cfg, snv, sub, subj};
use futures_util::stream::BoxStream;
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{
    CopyOptions, GetOptions, GetResult, ListResult, MultipartUpload, ObjectMeta, ObjectStore,
    PutMultipartOptions, PutOptions, PutPayload, PutResult, Result,
};
use warptile_catalog::{
    CallsetStatus, CasStrategy, CompactionOptions, LocusQuery, ObjectStoreCatalogKv, PackLimits,
    WarptileEngine,
};
use warptile_core::{CallsetId, CoreError, SexKaryotype, SubjectStripeId, VariantClass};

/// Yields a random number of times around every request, so that two joined futures interleave.
#[derive(Debug)]
struct YieldingStore {
    inner: InMemory,
    rng: Mutex<fastrand::Rng>,
}

impl fmt::Display for YieldingStore {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("YieldingStore")
    }
}

impl YieldingStore {
    async fn pause(&self) {
        let yields = self.rng.lock().unwrap().u32(0..6);
        for _ in 0..yields {
            tokio::task::yield_now().await;
        }
    }
}

#[async_trait]
impl ObjectStore for YieldingStore {
    async fn put_opts(&self, at: &Path, body: PutPayload, opts: PutOptions) -> Result<PutResult> {
        self.pause().await;
        let result = self.inner.put_opts(at, body, opts).await;
        self.pause().await;
        result
    }
    async fn put_multipart_opts(
        &self,
        at: &Path,
        opts: PutMultipartOptions,
    ) -> Result<Box<dyn MultipartUpload>> {
        self.inner.put_multipart_opts(at, opts).await
    }
    async fn get_opts(&self, at: &Path, opts: GetOptions) -> Result<GetResult> {
        self.pause().await;
        self.inner.get_opts(at, opts).await
    }
    fn delete_stream(
        &self,
        locations: BoxStream<'static, Result<Path>>,
    ) -> BoxStream<'static, Result<Path>> {
        self.inner.delete_stream(locations)
    }
    fn list(&self, prefix: Option<&Path>) -> BoxStream<'static, Result<ObjectMeta>> {
        self.inner.list(prefix)
    }
    async fn list_with_delimiter(&self, prefix: Option<&Path>) -> Result<ListResult> {
        self.pause().await;
        let result = self.inner.list_with_delimiter(prefix).await;
        self.pause().await;
        result
    }
    async fn copy_opts(&self, from: &Path, to: &Path, options: CopyOptions) -> Result<()> {
        self.inner.copy_opts(from, to, options).await
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Told {
    Present,
    Absent,
    /// The change failed or is not flushed yet.
    Unknown,
}

type Model = Mutex<BTreeMap<u64, Told>>;

struct Client {
    engine: WarptileEngine,
    durable: bool,
    /// Changes that become acknowledged with the next successful flush.
    pending: Vec<(u64, Told)>,
}

/// The other engine compacted tiles of the snapshot this engine still reads, and deleted them.
fn is_outdated(error: &CoreError) -> bool {
    error.to_string().contains("not found")
}

fn active_ids(engine: &WarptileEngine) -> Vec<u64> {
    engine
        .callsets()
        .filter(|(_, d)| d.status == CallsetStatus::Active)
        .map(|(id, _)| id.0)
        .collect()
}

async fn open(store: &Arc<dyn ObjectStore>, durable: bool) -> WarptileEngine {
    let kv =
        ObjectStoreCatalogKv::new(Arc::clone(store), "catalog", CasStrategy::ConditionalUpdate);
    let config = warptile_catalog::EngineConfig {
        // Engines without a log also rebase upon the pages of the other one.
        callsets_on_demand: !durable,
        // Objects hold few tiles and are replaced often.
        pack_limits: PackLimits {
            object_bytes: 4_000,
            min_used_percent: 80,
            max_small: 1,
        },
        ..cfg(durable)
    };
    WarptileEngine::open_with(Arc::clone(store), kv, config)
        .await
        .unwrap()
}

impl Client {
    fn note(model: &Model, id: u64, then: Told, acknowledged: bool) {
        let mut model = model.lock().unwrap();
        if acknowledged {
            model.insert(id, then);
        } else if model.get(&id) != Some(&Told::Absent) {
            model.insert(id, Told::Unknown);
        }
    }

    fn flushed(&mut self, model: &Model) {
        for (id, then) in std::mem::take(&mut self.pending) {
            Self::note(model, id, then, true);
        }
    }

    /// One random operation on the stored callsets of one slot.
    async fn version_step(
        &mut self,
        rng: &mut fastrand::Rng,
        model: &Model,
        new_id: u64,
    ) -> std::result::Result<(), CoreError> {
        let known: Vec<_> = self.engine.callsets().map(|(_, d)| d.clone()).collect();
        if known.is_empty() {
            return Ok(());
        }
        let desc = &known[rng.usize(0..known.len())];
        let id = desc.callset_id.0;
        let changes = match (rng.u32(0..3), desc.status) {
            (0, _) => {
                self.engine.keep_callset(&sub(new_id, desc.subject)).await?;
                vec![(new_id, Told::Absent)]
            }
            (1, CallsetStatus::Active) => {
                model.lock().unwrap().insert(id, Told::Unknown);
                self.engine.set_aside_callset(desc.callset_id).await?;
                vec![(id, Told::Absent)]
            }
            (1, CallsetStatus::Kept) => {
                let rivals = known
                    .iter()
                    .filter(|d| d.subject == desc.subject && d.status == CallsetStatus::Active);
                let mut changes: Vec<_> = rivals.map(|d| (d.callset_id.0, Told::Absent)).collect();
                changes.push((id, Told::Present));
                for (id, _) in &changes {
                    model.lock().unwrap().insert(*id, Told::Unknown);
                }
                self.engine.use_callset(&sub(id, desc.subject)).await?;
                changes
            }
            (_, CallsetStatus::Kept) => {
                self.engine.purge_callset(desc.callset_id).await?;
                // Its commit contains everything before it.
                self.flushed(model);
                vec![(id, Told::Absent)]
            }
            _ => Vec::new(),
        };
        for (id, told) in changes {
            if self.durable {
                Self::note(model, id, told, true);
            } else {
                self.pending.push((id, told));
            }
        }
        Ok(())
    }

    /// One random operation. Returns the number of conflicts (0 or 1).
    async fn step(
        &mut self,
        rng: &mut fastrand::Rng,
        model: &Model,
        store: &Arc<dyn ObjectStore>,
        new_id: u64,
    ) -> u32 {
        let stripe = rng.u32(0..2);
        let active = active_ids(&self.engine);
        let force = CompactionOptions { force: true };
        let result: std::result::Result<(), CoreError> = match rng.u32(0..24) {
            0..=9 => {
                let s = sub(new_id, subj(stripe, new_id as u16));
                Self::note(model, new_id, Told::Present, false);
                let r = self.engine.ingest_callset(s).await.map(|_| ());
                if r.is_ok() {
                    if self.durable {
                        Self::note(model, new_id, Told::Present, true);
                    } else {
                        self.pending.push((new_id, Told::Present));
                    }
                }
                r
            }
            10..=11 if !active.is_empty() => {
                let id = active[rng.usize(0..active.len())];
                Self::note(model, id, Told::Absent, false);
                self.engine
                    .delete_callset(CallsetId(id))
                    .map(|()| self.pending.push((id, Told::Absent)))
            }
            12 => {
                let s = sub(new_id, subj(stripe, new_id as u16));
                Self::note(model, new_id, Told::Present, false);
                let bulk = self
                    .engine
                    .ingest_bulk_and_compact(vec![s], SexKaryotype::XX);
                let r = bulk.await.map(|_| ());
                if r.is_ok() {
                    self.pending.push((new_id, Told::Present));
                    self.flushed(model);
                }
                r
            }
            13..=14 => {
                let r = self.engine.compact_stripe(SubjectStripeId(stripe), force);
                let r = r.await;
                // A stripe without changes is not compacted, and then nothing is committed.
                if matches!(r, Ok(Some(_))) {
                    self.flushed(model);
                }
                r.map(|_| ())
            }
            15 => self.engine.gc_unreferenced_objects().await.map(|_| ()),
            16 => {
                self.engine = open(store, self.durable).await;
                self.pending.clear();
                Ok(())
            }
            17..=18 => {
                let r = self.engine.repack().await;
                // Without objects to replace, nothing is committed.
                if matches!(r, Ok(1..)) {
                    self.flushed(model);
                }
                r.map(|_| ())
            }
            20..=23 => self.version_step(rng, model, new_id).await,
            _ => {
                let r = self.engine.flush().await.map(|_| ());
                if r.is_ok() {
                    self.flushed(model);
                }
                r
            }
        };
        let Err(error) = result else { return 0 };
        assert!(
            matches!(error, CoreError::CasConflict { .. })
                || error.to_string().contains("Reopen")
                || is_outdated(&error),
            "only conflicts may fail: {error}"
        );
        self.engine = open(store, self.durable).await;
        self.pending.clear();
        1
    }

    async fn check(&self, at: &str, may_be_outdated: bool) {
        let active = active_ids(&self.engine);
        // The other engine may have deleted a page that this one had not read yet. No commit is
        // possible then.
        match self.engine.partitions().callsets.ensure_read() {
            Err(error) if may_be_outdated && is_outdated(&error) => return,
            other => other.unwrap(),
        }
        let query = LocusQuery::at(CHR1, POS, VariantClass::Snv).with_allele(snv());
        match self.engine.query_locus_an(&query) {
            Err(error) if may_be_outdated && is_outdated(&error) => return,
            other => other.unwrap(),
        };
        assert_eq!(ac(&self.engine), active.len() as u64, "{at}");
        for id in active {
            // The other engine erased another capsule of the same pack.
            if may_be_outdated
                && let Err(error) = self.engine.read_callset_capsule(CallsetId(id)).await
                && is_outdated(&error)
            {
                return;
            }
            assert_capsule(&self.engine, id).await;
        }
    }
}

async fn run(seed: u64, durable: [bool; 2]) -> u32 {
    let store: Arc<dyn ObjectStore> = Arc::new(YieldingStore {
        inner: InMemory::new(),
        rng: Mutex::new(fastrand::Rng::with_seed(seed)),
    });
    let model = Model::default();
    let mut rngs = [1, 2].map(|i| fastrand::Rng::with_seed(seed.wrapping_mul(31) + i));
    let mut clients = Vec::new();
    for durable in durable {
        clients.push(Client {
            engine: open(&store, durable).await,
            durable,
            pending: Vec::new(),
        });
    }
    let [a, b] = &mut clients[..] else {
        unreachable!()
    };
    let [rng_a, rng_b] = &mut rngs;
    let mut conflicts = 0;
    for round in 0..60_u64 {
        let (x, y) = tokio::join!(
            a.step(rng_a, &model, &store, round * 2),
            b.step(rng_b, &model, &store, round * 2 + 1)
        );
        conflicts += x + y;
        if round % 10 == 9 {
            let at = format!("seed {seed} {durable:?} round {round}");
            a.check(&at, true).await;
            b.check(&at, true).await;
            let reader = Client {
                engine: open(&store, durable[0]).await,
                durable: durable[0],
                pending: Vec::new(),
            };
            reader.check(&at, false).await;
            let active = active_ids(&reader.engine);
            for (id, told) in model.lock().unwrap().iter() {
                match told {
                    Told::Present => assert!(active.contains(id), "{at}: lost callset {id}"),
                    Told::Absent => assert!(!active.contains(id), "{at}: {id} came back"),
                    Told::Unknown => {}
                }
            }
        }
    }
    conflicts
}

#[tokio::test]
async fn two_engines_never_lose_an_acknowledged_change() {
    for durable in [[true, true], [false, false], [true, false]] {
        let mut conflicts = 0;
        for seed in 0..15 {
            conflicts += Box::pin(run(seed, durable)).await;
        }
        println!("{durable:?}: {conflicts} conflicts");
        assert!(conflicts > 0, "the engines must actually compete");
    }
}
