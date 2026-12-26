use object_store::ObjectStore;
use object_store::memory::InMemory;

use super::*;

fn times(ttl_ms: u64, wait_ms: u64) -> LeaseTimes {
    LeaseTimes {
        ttl: Duration::from_millis(ttl_ms),
        wait: Duration::from_millis(wait_ms),
    }
}

async fn take(
    store: &Arc<dyn ObjectStore>,
    owner: &str,
    ended: &[String],
    times: LeaseTimes,
) -> Result<StoreLease, CoreError> {
    let store = Arc::clone(store);
    let connect = move || Ok(SharedObjects::new(Arc::clone(&store)));
    StoreLease::acquire(connect, owner.to_owned(), ended, times, || {}).await
}

/// The lease that a killed process leaves behind.
async fn abandoned(store: &Arc<dyn ObjectStore>, owner: &str, ttl_ms: u64) {
    let record = Record {
        owner: owner.to_owned(),
        ttl_ms,
        renewals: 4,
    };
    let bytes = encode_json_frame(MAGIC, &record).unwrap();
    let objects = SharedObjects::new(Arc::clone(store));
    assert!(objects.swap(OBJECT, None, bytes).await.unwrap().is_some());
}

#[tokio::test(flavor = "multi_thread")]
async fn a_second_writer_waits_for_a_limited_time() {
    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    let first = take(&store, "a", &[], times(300, 0)).await.unwrap();
    // Longer than the lease lasts without its renewals.
    let refused = take(&store, "b", &[], times(300, 900)).await.unwrap_err();
    assert!(refused.to_string().contains("try again"), "{refused}");
    assert!(!first.is_lost());
    drop(first);
    take(&store, "b", &[], times(300, 0)).await.unwrap();
}

#[tokio::test(flavor = "multi_thread")]
async fn the_lease_of_a_dead_process_is_taken_after_its_time() {
    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    abandoned(&store, "dead", 400).await;
    let started = Instant::now();
    let _held = take(&store, "b", &[], times(400, 5_000)).await.unwrap();
    assert!(started.elapsed() >= Duration::from_millis(400));
}

#[tokio::test(flavor = "multi_thread")]
async fn the_lease_of_an_ended_process_is_taken_at_once() {
    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    abandoned(&store, "dead", 60_000).await;
    let ended = ["dead".to_owned()];
    let _held = take(&store, "b", &ended, times(60_000, 0)).await.unwrap();
}

#[tokio::test(flavor = "multi_thread")]
async fn a_holder_notices_that_another_one_took_over() {
    let store: Arc<dyn ObjectStore> = Arc::new(InMemory::new());
    let slept = take(&store, "a", &[], times(300, 0)).await.unwrap();
    let ended = ["a".to_owned()];
    let next = take(&store, "b", &ended, times(300, 0)).await.unwrap();
    tokio::time::sleep(Duration::from_millis(500)).await;
    assert!(slept.is_lost());
    assert!(!next.is_lost());
}
