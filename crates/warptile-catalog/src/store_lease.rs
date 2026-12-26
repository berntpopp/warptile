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
        let version = loop {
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
                    break version;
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
            .spawn(move || renew(&connect, record, version, times.ttl, &stopped, &is_lost))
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
fn renew(
    connect: &impl Fn() -> Result<SharedObjects, CoreError>,
    mut record: Record,
    mut version: ObjectVersion,
    ttl: Duration,
    stopped: &Receiver<()>,
    lost: &AtomicBool,
) {
    let runtime = tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build();
    let Ok(runtime) = runtime else { return };
    let _entered = runtime.enter();
    let Ok(objects) = connect() else { return };
    let write = |record: &Record, version: &ObjectVersion| {
        let bytes = encode_json_frame(MAGIC, record)?;
        runtime.block_on(async {
            let swap = objects.swap(OBJECT, Some(version), bytes);
            let swapped = tokio::time::timeout(RELEASE_TIMEOUT, swap).await;
            swapped
                .map_err(|_| CoreError::Storage("the lease was not renewed in time".to_owned()))?
        })
    };
    while stopped.recv_timeout(ttl / RENEWALS) == Err(RecvTimeoutError::Timeout) {
        record.renewals = record.renewals.saturating_add(1);
        match write(&record, &version) {
            Ok(Some(renewed)) => version = renewed,
            Ok(None) => {
                // A request that was given up on may have renewed it after all.
                let found = runtime.block_on(objects.read(OBJECT)).ok().flatten();
                let own = found.filter(|(bytes, _)| {
                    decode_json_frame::<Record>(MAGIC, bytes).is_ok_and(|r| r.owner == record.owner)
                });
                let Some((_, current)) = own else {
                    lost.store(true, Ordering::Release);
                    return;
                };
                version = current;
            }
            // The next attempt decides: the lease is ours as long as nobody replaced it.
            Err(_) => {}
        }
    }
    record.owner.clear();
    let _ = write(&record, &version);
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "store_lease_tests.rs"]
mod tests;
