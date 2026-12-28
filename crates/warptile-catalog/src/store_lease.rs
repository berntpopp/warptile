//! The write lease of a store that several machines change.
//!
//! One object names the process that may write. It renews the object at regular intervals; another
//! process may take over when it has seen the same content for the time that the object states. No
//! clock is compared with that of another machine. The lease keeps writers from wasting work; what
//! protects the store from one that slept through its time are the conditional writes of the shared
//! state and of the manifest, which each fail for it.

use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, RecvTimeoutError, Sender, channel};
use std::thread::JoinHandle;
use std::time::{Duration, Instant};

use serde::{Deserialize, Serialize};
use warptile_core::CoreError;

use crate::frame::{decode_json_frame, encode_json_frame, fresh_object_uid};
use crate::shared_objects::{ObjectVersion, SharedObjects};

const OBJECT: &str = "lease";
const MAGIC: [u8; 8] = *b"WLSE\x01\x00\x00\x00";
/// Renewals in the time after which a lease ends.
const RENEWALS: u32 = 3;
/// A command that ends does not wait longer than this to give its lease back.
const RELEASE_TIMEOUT: Duration = Duration::from_secs(20);

/// Content of the object.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
struct Record {
    /// Random name of the holder; empty if there is none.
    owner: String,
    /// Without a renewal for this time, the lease has ended.
    ttl_ms: u64,
    renewals: u64,
}

/// How long a lease lasts without renewal, and how long to wait for one of another process.
#[derive(Debug, Clone, Copy)]
pub struct LeaseTimes {
    /// Time after which others may take the lease of a process that does not renew it.
    pub ttl: Duration,
    /// Time to wait for the lease.
    pub wait: Duration,
}

/// A held lease. It is renewed on a thread of its own, so that long computations do not lose it,
/// and given back when this is dropped.
#[derive(Debug)]
pub struct StoreLease {
    lost: Arc<AtomicBool>,
    /// Dropped to end the thread.
    stop: Option<Sender<()>>,
    thread: Option<JoinHandle<()>>,
}

fn millis(time: Duration) -> u64 {
    u64::try_from(time.as_millis()).unwrap_or(u64::MAX)
}

impl StoreLease {
    /// Random name for the holder of a lease.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] without random numbers.
    pub fn new_owner() -> Result<String, CoreError> {
        fresh_object_uid()
    }

    /// Takes the lease as `owner`, waiting for another holder. That of a holder among `ended` is
    /// taken at once: the caller knows that these processes have ended. `connect` is called again on
    /// the thread that renews the lease, as a client works only on the thread that made it.
    /// `on_wait` is called once if there is something to wait for.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if another process holds the lease longer than
    /// [`LeaseTimes::wait`], and storage errors.
    pub async fn acquire(
        connect: impl Fn() -> Result<SharedObjects, CoreError> + Send + 'static,
        owner: String,
        ended: &[String],
        times: LeaseTimes,
        on_wait: impl FnOnce(),
    ) -> Result<Self, CoreError> {
        let objects = connect()?;
        let record = Record {
            owner,
            ttl_ms: millis(times.ttl),
            renewals: 0,
        };
        let started = Instant::now();
        let mut on_wait = Some(on_wait);
        // What the object says, and since when.
        let mut seen: Option<(Record, Instant)> = None;
        let (version, acquired_at) = loop {
            let found = objects.read(OBJECT).await?;
            let (current, version) = match &found {
                Some((bytes, version)) => (
                    Some(decode_json_frame::<Record>(MAGIC, bytes)?),
                    Some(version),
                ),
                None => (None, None),
            };
            let is_free = current.as_ref().is_none_or(|holder| {
                let ttl = Duration::from_millis(holder.ttl_ms);
                holder.owner.is_empty()
                    || holder.owner == record.owner
                    || ended.contains(&holder.owner)
                    || seen
                        .as_ref()
                        .is_some_and(|(known, since)| known == holder && since.elapsed() >= ttl)
            });
            if is_free {
                let bytes = encode_json_frame(MAGIC, &record)?;
                if let Some(version) = objects.swap(OBJECT, version, bytes).await? {
                    break (version, Instant::now());
                }
            }
            if let Some(current) = current
                && seen.as_ref().is_none_or(|(known, _)| *known != current)
            {
                seen = Some((current, Instant::now()));
            }
            if started.elapsed() >= times.wait {
                return Err(CoreError::Storage(format!(
                    "another machine or process has been changing this store for {} seconds; try \
                     again when its command has finished",
                    started.elapsed().as_secs()
                )));
            }
            if let Some(on_wait) = on_wait.take() {
                on_wait();
            }
            tokio::time::sleep(poll_interval(times)).await;
        };
        let lost = Arc::new(AtomicBool::new(false));
        let (stop, stopped) = channel();
        let is_lost = Arc::clone(&lost);
        let thread = std::thread::Builder::new()
            .name("lease".to_owned())
            .spawn(move || {
                renew(
                    &connect,
                    record,
                    version,
                    times.ttl,
                    RELEASE_TIMEOUT,
                    acquired_at,
                    &stopped,
                    &is_lost,
                );
            })
            .map_err(|e| CoreError::Storage(format!("start the lease thread: {e}")))?;
        Ok(Self {
            lost,
            stop: Some(stop),
            thread: Some(thread),
        })
    }

    /// Whether another process took the lease over, so that nothing may be written any more.
    #[must_use]
    pub fn is_lost(&self) -> bool {
        self.lost.load(Ordering::Acquire)
    }
}

impl Drop for StoreLease {
    fn drop(&mut self) {
        drop(self.stop.take());
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

/// Time between two looks at the lease of another process.
fn poll_interval(times: LeaseTimes) -> Duration {
    let interval = times.ttl / 20;
    interval.clamp(Duration::from_millis(50), Duration::from_secs(3))
}

/// Renews the lease until `stopped` is disconnected, and gives it back then.
#[expect(
    clippy::too_many_arguments,
    reason = "internal lease renewal loop parameters"
)]
fn renew(
    connect: &impl Fn() -> Result<SharedObjects, CoreError>,
    mut record: Record,
    mut version: ObjectVersion,
    ttl: Duration,
    io_timeout: Duration,
    mut last_renewed: Instant,
    stopped: &Receiver<()>,
    lost: &AtomicBool,
) {
    let runtime = tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build();
    let Ok(runtime) = runtime else {
        lost.store(true, Ordering::Release);
        return;
    };
    let _entered = runtime.enter();
    let Ok(objects) = connect() else {
        lost.store(true, Ordering::Release);
        return;
    };
    let write = |record: &Record, version: &ObjectVersion, timeout: Duration| {
        let bytes = encode_json_frame(MAGIC, record)?;
        runtime.block_on(async {
            let swap = objects.swap(OBJECT, Some(version), bytes);
            let swapped = tokio::time::timeout(timeout, swap).await;
            swapped
                .map_err(|_| CoreError::Storage("the lease was not renewed in time".to_owned()))?
        })
    };
    let renew_timeout = io_timeout.min(ttl);
    let mut confirmed_renewals = record.renewals;
    while stopped.recv_timeout(ttl / RENEWALS) == Err(RecvTimeoutError::Timeout) {
        record.renewals = record.renewals.saturating_add(1);
        match write(&record, &version, renew_timeout) {
            Ok(Some(renewed)) => {
                version = renewed;
                confirmed_renewals = record.renewals;
                last_renewed = Instant::now();
            }
            Ok(None) => {
                // A request that was given up on may have renewed it after all.
                let found = runtime
                    .block_on(async {
                        tokio::time::timeout(io_timeout, objects.read(OBJECT)).await
                    })
                    .ok()
                    .and_then(Result::ok)
                    .flatten();
                let own = found.and_then(|(bytes, current)| {
                    let decoded = decode_json_frame::<Record>(MAGIC, &bytes).ok()?;
                    (decoded.owner == record.owner).then_some((decoded.renewals, current))
                });
                let Some((seen_renewals, current)) = own else {
                    lost.store(true, Ordering::Release);
                    return;
                };
                version = current;
                if seen_renewals > confirmed_renewals {
                    confirmed_renewals = seen_renewals;
                    last_renewed = Instant::now();
                } else if last_renewed.elapsed() >= ttl {
                    lost.store(true, Ordering::Release);
                    return;
                }
            }
            // The next attempt decides, unless the unrenewed window already exceeded `ttl`.
            Err(_) => {
                if last_renewed.elapsed() >= ttl {
                    lost.store(true, Ordering::Release);
                    return;
                }
            }
        }
    }
    record.owner.clear();
    let _ = write(&record, &version, io_timeout);
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "store_lease_tests.rs"]
mod tests;

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod renew_tests {
    use std::fmt;
    use std::sync::atomic::AtomicU32;

    use async_trait::async_trait;
    use futures_util::stream::BoxStream;
    use object_store::memory::InMemory;
    use object_store::path::Path;
    use object_store::{
        CopyOptions, GetOptions, GetResult, ListResult, MultipartUpload, ObjectMeta, ObjectStore,
        PutMultipartOptions, PutOptions, PutPayload, PutResult,
    };

    use super::*;

    #[derive(Debug)]
    struct FaultyLeaseStore {
        inner: InMemory,
        fail_puts: AtomicBool,
        hang_gets: AtomicBool,
    }

    impl FaultyLeaseStore {
        fn new() -> Self {
            Self {
                inner: InMemory::new(),
                fail_puts: AtomicBool::new(false),
                hang_gets: AtomicBool::new(false),
            }
        }
    }

    impl fmt::Display for FaultyLeaseStore {
        fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
            f.write_str("FaultyLeaseStore")
        }
    }

    #[async_trait]
    impl ObjectStore for FaultyLeaseStore {
        async fn put_opts(
            &self,
            at: &Path,
            data: PutPayload,
            opts: PutOptions,
        ) -> object_store::Result<PutResult> {
            if self.fail_puts.load(Ordering::Acquire) {
                return Err(object_store::Error::Generic {
                    store: "test",
                    source: Box::new(std::io::Error::other("simulated renewal failure")),
                });
            }
            self.inner.put_opts(at, data, opts).await
        }

        async fn put_multipart_opts(
            &self,
            at: &Path,
            opts: PutMultipartOptions,
        ) -> object_store::Result<Box<dyn MultipartUpload>> {
            self.inner.put_multipart_opts(at, opts).await
        }

        async fn get_opts(&self, at: &Path, opts: GetOptions) -> object_store::Result<GetResult> {
            if self.hang_gets.load(Ordering::Acquire) {
                std::future::pending::<()>().await;
            }
            self.inner.get_opts(at, opts).await
        }

        fn delete_stream(
            &self,
            at: BoxStream<'static, object_store::Result<Path>>,
        ) -> BoxStream<'static, object_store::Result<Path>> {
            self.inner.delete_stream(at)
        }

        fn list(
            &self,
            prefix: Option<&Path>,
        ) -> BoxStream<'static, object_store::Result<ObjectMeta>> {
            self.inner.list(prefix)
        }

        async fn list_with_delimiter(
            &self,
            prefix: Option<&Path>,
        ) -> object_store::Result<ListResult> {
            self.inner.list_with_delimiter(prefix).await
        }

        async fn copy_opts(
            &self,
            from: &Path,
            to: &Path,
            opts: CopyOptions,
        ) -> object_store::Result<()> {
            self.inner.copy_opts(from, to, opts).await
        }
    }

    #[tokio::test(flavor = "multi_thread")]
    async fn connect_failure_on_renew_thread_marks_lease_lost() {
        let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
        let calls = Arc::new(AtomicU32::new(0));
        let connect = {
            let store = Arc::clone(&store);
            let calls = Arc::clone(&calls);
            move || {
                if calls.fetch_add(1, Ordering::AcqRel) == 0 {
                    Ok(SharedObjects::new(Arc::clone(&store)))
                } else {
                    Err(CoreError::Storage("renew connect failed".to_owned()))
                }
            }
        };
        let lease = StoreLease::acquire(
            connect,
            "a".to_owned(),
            &[],
            LeaseTimes {
                ttl: Duration::from_millis(300),
                wait: Duration::ZERO,
            },
            || {},
        )
        .await
        .unwrap();
        let deadline = Instant::now() + Duration::from_secs(2);
        while !lease.is_lost() && Instant::now() < deadline {
            tokio::time::sleep(Duration::from_millis(10)).await;
        }
        assert!(lease.is_lost());
    }

    #[tokio::test(flavor = "multi_thread")]
    async fn sustained_renewal_errors_past_ttl_mark_lease_lost() {
        let backing = Arc::new(FaultyLeaseStore::new());
        let store: Arc<dyn ObjectStore> = backing.clone();
        let connect = {
            let store = Arc::clone(&store);
            move || Ok(SharedObjects::new(Arc::clone(&store)))
        };
        let lease = StoreLease::acquire(
            connect,
            "a".to_owned(),
            &[],
            LeaseTimes {
                ttl: Duration::from_millis(200),
                wait: Duration::ZERO,
            },
            || {},
        )
        .await
        .unwrap();
        backing.fail_puts.store(true, Ordering::Release);
        let deadline = Instant::now() + Duration::from_secs(2);
        while !lease.is_lost() && Instant::now() < deadline {
            tokio::time::sleep(Duration::from_millis(20)).await;
        }
        assert!(lease.is_lost());
    }

    #[tokio::test(flavor = "multi_thread")]
    async fn hung_read_after_swap_none_times_out_and_does_not_wedge_drop() {
        let backing = Arc::new(FaultyLeaseStore::new());
        let store: Arc<dyn ObjectStore> = backing.clone();
        let objects = SharedObjects::new(Arc::clone(&store));
        let rec = Record {
            owner: "a".to_owned(),
            ttl_ms: 150,
            renewals: 0,
        };
        let bytes = encode_json_frame(MAGIC, &rec).unwrap();
        let version = objects.swap(OBJECT, None, bytes).await.unwrap().unwrap();

        // Advance the object externally so renew's conditional swap returns Ok(None), then hang reads.
        let other = Record {
            owner: "b".to_owned(),
            ttl_ms: 150,
            renewals: 0,
        };
        let other_bytes = encode_json_frame(MAGIC, &other).unwrap();
        assert!(
            objects
                .swap(OBJECT, Some(&version), other_bytes)
                .await
                .unwrap()
                .is_some()
        );
        backing.hang_gets.store(true, Ordering::Release);

        let lost = Arc::new(AtomicBool::new(false));
        let (stop, stopped) = channel();
        let is_lost = Arc::clone(&lost);
        let connect = move || Ok(SharedObjects::new(Arc::clone(&store)));
        let thread = std::thread::spawn(move || {
            renew(
                &connect,
                rec,
                version,
                Duration::from_millis(90),
                Duration::from_millis(80),
                Instant::now(),
                &stopped,
                &is_lost,
            );
        });
        let started = Instant::now();
        thread.join().unwrap();
        drop(stop);
        assert!(lost.load(Ordering::Acquire));
        assert!(
            started.elapsed() < Duration::from_secs(2),
            "hung read wedged lease thread for {:?}",
            started.elapsed()
        );
    }
}
