//! Fault injection: a store that fails, or loses the process, at every single write in turn.
//! After each fault the catalog must reopen with every acknowledged change and nothing else.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing,
    clippy::cast_possible_truncation
)]

mod durability;
#[path = "durability/erasure.rs"]
mod erasure;

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::sync::Arc;
use std::sync::atomic::{AtomicU64, Ordering};

use async_trait::async_trait;
use durability::{ac, assert_capsule, cfg, import, sub, subj};
use futures_util::stream::{BoxStream, StreamExt as _, TryStreamExt as _};
use object_store::memory::InMemory;
use object_store::path::Path;
use object_store::{
    CopyOptions, GetOptions, GetResult, ListResult, MultipartUpload, ObjectMeta, ObjectStore,
    ObjectStoreExt as _, PutMultipartOptions, PutOptions, PutPayload, PutResult, Result,
};
use warptile_catalog::tile_parts::TilePartLimits;
use warptile_catalog::{
    CallsetStatus, CasStrategy, CleanupScope, CompactionOptions, EngineConfig,
    ObjectStoreCatalogKv, PackLimits, WarptileEngine,
};
use warptile_core::{CallsetId, CoreError, GlobalSubjectId, SexKaryotype, SubjectStripeId};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Fault {
    /// The process dies just before write `n`.
    CrashBefore,
    /// Write `n` is stored, but its response is lost and the process dies.
    CrashAfter,
    /// Write `n` fails; everything afterwards works.
    FailOnce,
    /// Write `n` is stored but reported as failed; everything afterwards works.
    LostResponse,
}

#[derive(Debug)]
struct FaultyStore {
    inner: Arc<InMemory>,
    fault: Fault,
    at: u64,
    writes: Arc<AtomicU64>,
}

impl fmt::Display for FaultyStore {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "FaultyStore({:?} at {})", self.fault, self.at)
    }
}

fn injected() -> object_store::Error {
    object_store::Error::Generic {
        store: "faulty",
        source: "injected fault".into(),
    }
}

/// What happens to one write: is it stored, and is it reported as stored?
fn outcome(writes: &AtomicU64, fault: Fault, at: u64) -> (bool, bool) {
    let n = writes.fetch_add(1, Ordering::SeqCst);
    match n.cmp(&at) {
        std::cmp::Ordering::Less => (true, true),
        std::cmp::Ordering::Equal => (
            matches!(fault, Fault::CrashAfter | Fault::LostResponse),
            false,
        ),
        std::cmp::Ordering::Greater => {
            let alive = matches!(fault, Fault::FailOnce | Fault::LostResponse);
            (alive, alive)
        }
    }
}

impl FaultyStore {
    fn check_alive(&self) -> Result<()> {
        let crashed = matches!(self.fault, Fault::CrashBefore | Fault::CrashAfter)
            && self.writes.load(Ordering::SeqCst) > self.at;
        if crashed { Err(injected()) } else { Ok(()) }
    }
}

#[async_trait]
impl ObjectStore for FaultyStore {
    async fn put_opts(&self, at: &Path, body: PutPayload, opts: PutOptions) -> Result<PutResult> {
        let (stored, reported) = outcome(&self.writes, self.fault, self.at);
        if !stored {
            return Err(injected());
        }
        let result = self.inner.put_opts(at, body, opts).await;
        if reported { result } else { Err(injected()) }
    }
    async fn put_multipart_opts(
        &self,
        _: &Path,
        _: PutMultipartOptions,
    ) -> Result<Box<dyn MultipartUpload>> {
        panic!("multipart uploads would bypass the fault injection")
    }
    async fn get_opts(&self, at: &Path, opts: GetOptions) -> Result<GetResult> {
        self.check_alive()?;
        self.inner.get_opts(at, opts).await
    }
    fn delete_stream(
        &self,
        locations: BoxStream<'static, Result<Path>>,
    ) -> BoxStream<'static, Result<Path>> {
        let (inner, writes) = (Arc::clone(&self.inner), Arc::clone(&self.writes));
        let (fault, at) = (self.fault, self.at);
        locations
            .then(move |path| {
                let (inner, writes) = (Arc::clone(&inner), Arc::clone(&writes));
                async move {
                    let path = path?;
                    let (stored, reported) = outcome(&writes, fault, at);
                    if stored {
                        inner.delete(&path).await?;
                    }
                    if reported { Ok(path) } else { Err(injected()) }
                }
            })
            .boxed()
    }
    fn list(&self, prefix: Option<&Path>) -> BoxStream<'static, Result<ObjectMeta>> {
        self.inner.list(prefix)
    }
    async fn list_with_delimiter(&self, prefix: Option<&Path>) -> Result<ListResult> {
        self.check_alive()?;
        self.inner.list_with_delimiter(prefix).await
    }
    async fn copy_opts(&self, _: &Path, _: &Path, _: CopyOptions) -> Result<()> {
        panic!("copies would bypass the fault injection")
    }
}

async fn open(
    store: Arc<dyn ObjectStore>,
    strategy: CasStrategy,
) -> std::result::Result<WarptileEngine, CoreError> {
    let kv = ObjectStoreCatalogKv::new(Arc::clone(&store), "catalog", strategy);
    let config = EngineConfig {
        many_changes: BATCH.len(),
        tile_part_limits: TilePartLimits {
            min_bytes: 0,
            max_parts: 3,
            growth: 2,
        },
        pack_limits: PackLimits {
            object_bytes: 4_000,
            min_used_percent: 80,
            max_small: 1,
        },
        // Both ways to read callsets must survive the faults.
        callsets_on_demand: strategy == CasStrategy::VersionedCreate,
        ..cfg(true)
    };
    WarptileEngine::open_with(store, kv, config).await
}

/// What the client was told about one callset.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Told {
    Present,
    Absent,
    /// The call failed, so either outcome is allowed after a restart.
    Unknown,
}

#[derive(Debug, Default)]
struct Client {
    told: BTreeMap<u64, Told>,
    /// Outcome of the shred of callset 5: not called, failed, or acknowledged.
    shred: Option<bool>,
    /// Outcome of erasing the stored version [`VERSION`]: not called, failed, or acknowledged.
    purge: Option<bool>,
    /// Exactly one of callset 6 and [`VERSION`] is the current one, whichever calls failed.
    one_current: bool,
    /// Tiles that had parts when a person was erased and when others were replaced.
    divided: [u64; 2],
    /// Bytes copied because objects were small or had unused parts.
    repacked: [u64; 2],
}

/// Second callset of the slot of callset 6.
const VERSION: u64 = 140;

/// Callsets of two stripes that are replaced in one step, each with its replacement.
const BATCH: [(u64, u64); 2] = [(8, 150), (9, 151)];

impl Client {
    fn note(&mut self, ids: &[u64], ok: bool, then: Told) {
        for &id in ids {
            self.told.insert(id, if ok { then } else { Told::Unknown });
        }
    }

    /// Checks `engine` against what the client was told; unknown outcomes may go either way, but
    /// an active callset must have its genotype and its own capsule.
    async fn check(&self, engine: &WarptileEngine, at: &str) {
        let mut active = 0;
        for (CallsetId(id), desc) in engine.callsets() {
            assert!(self.told.contains_key(&id), "{at}: unknown callset {id}");
            if desc.status == CallsetStatus::Active {
                active += 1;
                assert_capsule(engine, id).await;
            }
        }
        assert_eq!(ac(engine), active, "{at}: AC vs active callsets");
        if self.one_current {
            let current = [6, VERSION].map(|id| {
                let desc = engine.callset(CallsetId(id));
                desc.is_some_and(|d| d.status == CallsetStatus::Active)
            });
            assert!(current[0] != current[1], "{at}: one current callset");
        }
        let is_active = |id| {
            let desc = engine.callset(CallsetId(id));
            desc.is_some_and(|d| d.status == CallsetStatus::Active)
        };
        let replaced = BATCH.map(|(old, new)| (is_active(old), is_active(new)));
        assert_eq!(replaced[0], replaced[1], "{at}: all of a batch or nothing");
        assert!(replaced[0].0 != replaced[0].1, "{at}: one current callset");
        for (&id, &told) in &self.told {
            let is_active = engine
                .callset(CallsetId(id))
                .is_some_and(|d| d.status == CallsetStatus::Active);
            match told {
                Told::Present => assert!(is_active, "{at}: lost callset {id}"),
                Told::Absent => assert!(!is_active, "{at}: callset {id} came back"),
                Told::Unknown => {}
            }
        }
    }
}

fn victim() -> GlobalSubjectId {
    subj(1, 5)
}

fn subject_of(id: u64) -> GlobalSubjectId {
    subj((id % 2) as u32, id as u16)
}

/// No other engine uses the store.
const ALL: CleanupScope = CleanupScope {
    exclusive: true,
    dry_run: false,
};

/// Callsets already stored, two short of filling pack 0.
const PRELOADED: u64 = 62;

async fn preloaded(strategy: CasStrategy) -> InMemory {
    let inner = Arc::new(InMemory::new());
    let mut e = open(inner.clone(), strategy).await.unwrap();
    e.register_subject_karyotype(victim(), SexKaryotype::XXY)
        .unwrap();
    for id in 0..PRELOADED {
        e.ingest_callset(sub(id, subject_of(id))).await.unwrap();
        if id == 40 {
            e.compact_stripe(SubjectStripeId(0), CompactionOptions { force: true })
                .await
                .unwrap();
        }
    }
    drop(e);
    inner.fork()
}

/// Reopens the store if `error` demands it. After any other error the engine must stay usable.
async fn recover(
    engine: &mut WarptileEngine,
    error: &CoreError,
    store: &Arc<dyn ObjectStore>,
    s: CasStrategy,
) {
    if error.to_string().contains("Reopen")
        && let Ok(fresh) = open(Arc::clone(store), s).await
    {
        *engine = fresh;
    }
}

/// A failed ingest must leave the engine as it was, so the same call can simply be repeated.
async fn ingest_with_retry(e: &mut WarptileEngine, id: u64) -> std::result::Result<(), CoreError> {
    let Err(first) = e.ingest_callset(sub(id, subject_of(id))).await else {
        return Ok(());
    };
    assert!(e.callset(CallsetId(id)).is_none(), "{id} was rolled back");
    if first.to_string().contains("Reopen") {
        return Err(first);
    }
    e.ingest_callset(sub(id, subject_of(id))).await.map(|_| ())
}

/// Stores a second version of callset 6, uses it, sets it aside, uses the first one, erases it.
async fn version_step(
    e: &mut WarptileEngine,
    client: &mut Client,
    step: u64,
) -> std::result::Result<(), CoreError> {
    let mut first = sub(6, subject_of(6));
    let mut version = sub(VERSION, subject_of(6));
    match step {
        12 => {
            client.one_current = true;
            let r = e.keep_callset(&version).await.map(|_| ());
            client.note(&[VERSION], true, Told::Absent);
            r
        }
        13 | 15 => {
            let (new, old) = if step == 13 {
                (&mut version, 6)
            } else {
                (&mut first, VERSION)
            };
            new.capsule_bytes.clear();
            let r = e.use_callset(new).await.map(|_| ());
            client.note(&[new.callset_id.0], r.is_ok(), Told::Present);
            client.note(&[old], r.is_ok(), Told::Absent);
            client.one_current |= r.is_ok();
            r
        }
        14 => {
            client.one_current = false;
            let r = e.set_aside_callset(CallsetId(VERSION)).await;
            client.note(&[VERSION], r.is_ok(), Told::Absent);
            r
        }
        _ => {
            let r = e.purge_callset(CallsetId(VERSION)).await.map(|_| ());
            client.purge = Some(r.is_ok());
            r
        }
    }
}

/// Replaces the callsets of [`BATCH`] in one compaction.
async fn batch_step(
    e: &mut WarptileEngine,
    client: &mut Client,
) -> std::result::Result<(), CoreError> {
    let mut plans = Vec::new();
    for (old, new) in BATCH {
        plans.push(e.plan_replacement(CallsetId(old), sub(new, subject_of(old)), None)?);
    }
    let r = e.change_callsets(plans).await.map(|_| ());
    for (old, new) in BATCH {
        client.note(&[old], r.is_ok(), Told::Absent);
        client.note(&[new], r.is_ok(), Told::Present);
    }
    r
}

/// Runs every kind of mutation, recording what was acknowledged.
async fn workload(client: &mut Client, faulty: &Arc<FaultyStore>, s: CasStrategy) {
    const FORCE: CompactionOptions = CompactionOptions { force: true };
    let store: &Arc<dyn ObjectStore> = &(Arc::clone(faulty) as Arc<dyn ObjectStore>);
    let Ok(mut e) = open(Arc::clone(store), s).await else {
        return;
    };
    let steps = (0..10)
        .chain([20, 21, 24, 10, 11, 22, 23, 25])
        .chain(12..20);
    for step in steps {
        let divided = e.current_snapshot().counts.divided_tiles;
        match step {
            10 => client.divided[0] = divided,
            17 => client.divided[1] = divided,
            _ => {}
        }
        let result = match step {
            // Fills and seals pack 0, then opens pack 1.
            0..=3 => {
                let id = 100 + step;
                let r = ingest_with_retry(&mut e, id).await;
                client.note(&[id], r.is_ok(), Told::Present);
                r
            }
            4 => {
                client.note(&[3], false, Told::Absent);
                let r = match e.delete_callset(CallsetId(3)) {
                    Ok(()) => e.flush().await.map(|_| ()),
                    Err(err) => Err(err),
                };
                client.note(&[3], r.is_ok(), Told::Absent);
                r
            }
            5 | 9 => e
                .compact_stripe(SubjectStripeId(step as u32 % 2), FORCE)
                .await
                .map(|_| ()),
            6 => {
                let r = e
                    .replace_callset(CallsetId(4), sub(110, subject_of(4)))
                    .await
                    .map(|_| ());
                client.note(&[4], r.is_ok(), Told::Absent);
                client.note(&[110], r.is_ok(), Told::Present);
                r
            }
            7 => {
                let batch = vec![sub(120, subj(0, 120)), sub(121, subj(1, 121))];
                let r = e.ingest_bulk_and_compact(batch, SexKaryotype::XX).await;
                client.note(&[120, 121], r.is_ok(), Told::Present);
                r.map(|_| ())
            }
            8 => {
                let r = ingest_with_retry(&mut e, 130).await;
                client.note(&[130], r.is_ok(), Told::Present);
                r
            }
            10 => {
                let r = e.shred_and_scrub_subject(victim()).await;
                client.shred = Some(r.is_ok());
                client.note(&[5], r.is_ok(), Told::Absent);
                r.map(|_| ())
            }
            11 => e.gc_unreferenced_objects().await.map(|_| ()),
            17 => batch_step(&mut e, client).await,
            // Each adds a part to the tile of stripe 1.
            20..=23 => {
                let ids = [2 * step + 121, 2 * step + 221];
                let people = ids.map(|id| sub(id, subject_of(id)));
                let r = import(&mut e, &people[..=usize::from(step == 20)]).await;
                let ids = &ids[..=usize::from(step == 20)];
                client.note(ids, r.is_ok(), Told::Present);
                r
            }
            24 | 25 => {
                let r = e.repack().await;
                client.repacked[(step - 24) as usize] = *r.as_ref().unwrap_or(&0);
                r.map(|_| ())
            }
            18 => e.clean_up_superseded().await.map(|_| ()),
            19 => e.clean_up(ALL).await.map(|_| ()),
            _ => version_step(&mut e, client, step).await,
        };
        if let Err(error) = result {
            recover(&mut e, &error, store, s).await;
        }
    }
    if faulty.check_alive().is_err() {
        return;
    }
    let active = e
        .callsets()
        .filter(|(_, d)| d.status == CallsetStatus::Active)
        .count();
    assert_eq!(ac(&e), active as u64, "live engine: AC vs active callsets");
}

async fn dump(store: &InMemory) -> Vec<(String, Vec<u8>)> {
    let metas: Vec<ObjectMeta> = store.list(None).try_collect().await.unwrap();
    let mut out = Vec::new();
    for meta in metas {
        let body = store.get(&meta.location).await.unwrap().bytes().await;
        out.push((meta.location.to_string(), body.unwrap().to_vec()));
    }
    out
}

/// Runs the workload with `fault` at write `at`; returns the number of writes it attempted.
async fn run_case(base: &InMemory, s: CasStrategy, fault: Fault, at: u64) -> u64 {
    let label = format!("{s:?} {fault:?} at write {at}");
    let inner = Arc::new(base.fork());
    let writes = Arc::new(AtomicU64::new(0));
    let faulty = Arc::new(FaultyStore {
        inner: Arc::clone(&inner),
        fault,
        at,
        writes: Arc::clone(&writes),
    });
    let mut client = Client::default();
    client.note(&(0..PRELOADED).collect::<Vec<_>>(), true, Told::Present);
    Box::pin(workload(&mut client, &faulty, s)).await;

    let healthy: Arc<dyn ObjectStore> = inner.clone();
    let e = open(Arc::clone(&healthy), s)
        .await
        .unwrap_or_else(|err| panic!("{label}: reopen failed: {err}"));
    client.check(&e, &label).await;
    e.clean_up(ALL).await.unwrap();
    assert_eq!(e.clean_up(ALL).await.unwrap().total().files, 0, "{label}");
    drop(e);
    let mut e = open(Arc::clone(&healthy), s).await.unwrap();
    client.check(&e, &label).await;
    if client.shred == Some(true) {
        erasure::assert_erased(&dump(&inner).await, victim(), 5, "XXY");
    }

    if client.purge == Some(true) {
        erasure::assert_capsule_erased(&dump(&inner).await, VERSION);
    }

    // Writing on must work, and must not surface damage that recovery left behind.
    e.ingest_callset(sub(500, subj(0, 500))).await.unwrap();
    client.note(&[500], true, Told::Present);
    if client.shred == Some(false) {
        e.shred_and_scrub_subject(victim()).await.unwrap();
        client.note(&[5], true, Told::Absent);
        erasure::assert_erased(&dump(&inner).await, victim(), 5, "XXY");
    }
    if client.purge == Some(false)
        && e.callset(CallsetId(VERSION))
            .is_some_and(|d| d.status != CallsetStatus::Active)
    {
        e.purge_callset(CallsetId(VERSION)).await.unwrap();
        erasure::assert_capsule_erased(&dump(&inner).await, VERSION);
    }
    for stripe in [0, 1] {
        e.compact_stripe(SubjectStripeId(stripe), CompactionOptions { force: true })
            .await
            .unwrap();
    }
    client.check(&e, &label).await;
    let r = open(healthy, s).await.unwrap();
    client.check(&r, &label).await;
    let ids: BTreeSet<_> = r.callsets().map(|(id, _)| id).collect();
    assert!(ids.contains(&CallsetId(500)), "{label}");
    if at == u64::MAX {
        let divided = client.divided;
        assert!(divided.iter().all(|&n| n > 0), "no parts: {divided:?}");
        let repacked = client.repacked;
        assert!(repacked.iter().all(|&n| n > 0), "not copied: {repacked:?}");
    }
    writes.load(Ordering::SeqCst)
}

async fn every_write_index(strategy: CasStrategy, fault: Fault) {
    let base = preloaded(strategy).await;
    let total = run_case(&base, strategy, fault, u64::MAX).await;
    println!("{strategy:?} {fault:?}: {total} writes");
    assert!(total > 50, "the workload must exercise the store: {total}");
    for at in 0..total {
        run_case(&base, strategy, fault, at).await;
    }
}

#[tokio::test]
async fn crash_before_every_write() {
    every_write_index(CasStrategy::ConditionalUpdate, Fault::CrashBefore).await;
    every_write_index(CasStrategy::VersionedCreate, Fault::CrashBefore).await;
}

#[tokio::test]
async fn crash_after_every_write() {
    every_write_index(CasStrategy::ConditionalUpdate, Fault::CrashAfter).await;
}

#[tokio::test]
async fn one_failure_at_every_write() {
    every_write_index(CasStrategy::ConditionalUpdate, Fault::FailOnce).await;
}

#[tokio::test]
async fn one_lost_response_at_every_write() {
    every_write_index(CasStrategy::ConditionalUpdate, Fault::LostResponse).await;
    every_write_index(CasStrategy::VersionedCreate, Fault::LostResponse).await;
}
