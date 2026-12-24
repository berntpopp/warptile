//! Crash injection for durability tests.

/// Marks a point at which a crash must leave recoverable data. A debug build started with
/// `WARPTILE_TEST_CRASH_AT=n` aborts at the `n`-th point it reaches; a release build does nothing.
#[cfg(debug_assertions)]
pub fn crash_point() {
    use std::sync::OnceLock;
    use std::sync::atomic::{AtomicU64, Ordering};
    static LEFT: OnceLock<Option<AtomicU64>> = OnceLock::new();
    let left = LEFT.get_or_init(|| {
        let at = std::env::var("WARPTILE_TEST_CRASH_AT").ok()?;
        at.parse().ok().map(AtomicU64::new)
    });
    if left
        .as_ref()
        .is_some_and(|n| n.fetch_sub(1, Ordering::SeqCst) == 1)
    {
        std::process::abort();
    }
}

/// Does nothing in a release build.
#[cfg(not(debug_assertions))]
pub const fn crash_point() {}
