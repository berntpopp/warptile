//! Parallel work whose results are taken in order.

use std::collections::BTreeMap;
use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};
use std::time::Duration;

use rayon::Yield;

/// Initial and maximum pause before a waiting thread checks again for parallel Rayon work.
const INITIAL_WAIT: Duration = Duration::from_millis(1);
const MAX_WAIT: Duration = Duration::from_millis(16);

/// Default items that may be started ahead of the oldest unfinished one.
fn default_ahead(threads: usize) -> usize {
    threads.saturating_add(threads.min(16)).max(4)
}

/// What the threads share.
struct Progress<R, E> {
    /// The next item to start.
    next: usize,
    /// The next result to take.
    taken: usize,
    /// Results that wait for an earlier one.
    ready: BTreeMap<usize, R>,
    /// Whether a thread is taking results.
    is_taking: bool,
    error: Option<E>,
    /// Whether a thread panicked.
    is_broken: bool,
}

/// Lets the other threads end if this one panics, instead of waiting for its result.
struct Alarm<'a, R, E> {
    progress: &'a Mutex<Progress<R, E>>,
    moved: &'a Condvar,
}

impl<R, E> Drop for Alarm<'_, R, E> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            lock(self.progress).is_broken = true;
            self.moved.notify_all();
        }
    }
}

/// Runs `map` for every item on all threads and hands the results to `take` in the order of `items`,
/// one at a time but on any thread, so that what `take` adds up does not depend on scheduling.
///
/// No thread waits for others at fixed points. Only if one item takes much longer than those after
/// it, the threads wait for it, so that only a bounded number of results are held.
///
/// # Errors
/// Returns the first error of `map` or `take`. Items after it can have been started.
pub fn map_in_order<T: Sync, R: Send, E: Send>(
    items: &[T],
    map: impl Fn(&T) -> Result<R, E> + Sync,
    take: impl FnMut(R) -> Result<(), E> + Send,
) -> Result<(), E> {
    map_few_in_order(items, usize::MAX, map, take)
}

/// [`map_in_order`] that holds at most `most` results, for results that take much memory.
/// Like [`map_in_order`], with an explicit bound on in-flight items ahead of the oldest pending one.
///
/// # Errors
/// Returns the first error of `map` or `take`. Items after it can have been started.
pub fn map_few_in_order<T: Sync, R: Send, E: Send>(
    items: &[T],
    most: usize,
    map: impl Fn(&T) -> Result<R, E> + Sync,
    take: impl FnMut(R) -> Result<(), E> + Send,
) -> Result<(), E> {
    let progress = Mutex::new(Progress {
        next: 0,
        taken: 0,
        ready: BTreeMap::new(),
        is_taking: false,
        error: None,
        is_broken: false,
    });
    let take = Mutex::new(take);
    let moved = Condvar::new();
    let ahead = default_ahead(rayon::current_num_threads()).min(most.max(1));
    rayon::broadcast(|_| {
        let _alarm = Alarm {
            progress: &progress,
            moved: &moved,
        };
        let mut wait = INITIAL_WAIT;
        let mut now = lock(&progress);
        loop {
            if now.error.is_some() || now.is_broken {
                return;
            }
            let nth = now.taken;
            if !now.is_taking
                && let Some(result) = now.ready.remove(&nth)
            {
                wait = INITIAL_WAIT;
                now.is_taking = true;
                drop(now);
                let taken = lock(&take)(result);
                now = lock(&progress);
                now.is_taking = false;
                now.taken = nth.saturating_add(1);
                now.fail(taken);
                if now.error.is_some() || now.next == items.len() {
                    moved.notify_all();
                } else {
                    moved.notify_one();
                }
            } else if let Some(item) = items.get(now.next) {
                if !now.can_start(ahead) {
                    let prev_taken = now.taken;
                    drop(now);
                    // `take` or nested `map` can have parallel work for waiting threads to steal.
                    let helped = matches!(rayon::yield_now(), Some(Yield::Executed));
                    now = lock(&progress);
                    if helped || now.taken != prev_taken {
                        wait = INITIAL_WAIT;
                    }
                    if !helped
                        && !now.can_start(ahead)
                        && now.error.is_none()
                        && !now.is_broken
                        && now.next < items.len()
                        && (now.is_taking || !now.ready.contains_key(&now.taken))
                    {
                        let (guard, timed_out) = moved
                            .wait_timeout(now, wait)
                            .unwrap_or_else(PoisonError::into_inner);
                        now = guard;
                        wait = if timed_out.timed_out() && now.taken == prev_taken {
                            wait.saturating_mul(2).min(MAX_WAIT)
                        } else {
                            INITIAL_WAIT
                        };
                    }
                    continue;
                }
                wait = INITIAL_WAIT;
                let nth = now.next;
                now.next = nth.saturating_add(1);
                drop(now);
                let result = map(item);
                now = lock(&progress);
                match result {
                    Ok(result) => {
                        now.ready.insert(nth, result);
                    }
                    Err(error) => {
                        now.fail(Err(error));
                        moved.notify_all();
                    }
                }
            } else {
                // Whoever finishes one of the last items or takes a result looks for more to take.
                return;
            }
        }
    });
    let progress = progress.into_inner();
    let progress = progress.unwrap_or_else(PoisonError::into_inner);
    progress.error.map_or(Ok(()), Err)
}

impl<R, E> Progress<R, E> {
    fn can_start(&self, ahead: usize) -> bool {
        self.next < self.taken.saturating_add(ahead)
    }

    /// Keeps the first error.
    fn fail(&mut self, result: Result<(), E>) {
        if let (Err(error), None) = (result, &self.error) {
            self.error = Some(error);
        }
    }
}

fn lock<T>(of: &Mutex<T>) -> MutexGuard<'_, T> {
    of.lock().unwrap_or_else(PoisonError::into_inner)
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::panic)]
mod tests {
    use std::collections::BTreeSet;
    use std::panic::{AssertUnwindSafe, catch_unwind};
    use std::sync::atomic::{AtomicUsize, Ordering};

    use rayon::prelude::*;

    use super::*;

    fn on_threads<T: Send>(threads: usize, run: impl FnOnce() -> T + Send) -> T {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads);
        pool.build().unwrap().install(run)
    }

    #[test]
    fn results_come_in_order_and_few_are_held() {
        let items: Vec<usize> = (0..500).collect();
        for threads in [1, 2, 7] {
            let held = AtomicUsize::new(0);
            let mut taken = Vec::new();
            on_threads(threads, || {
                map_in_order(
                    &items,
                    |&item| {
                        if item % 97 == 0 {
                            std::thread::sleep(Duration::from_millis(3));
                        }
                        let now = held.fetch_add(1, Ordering::Relaxed);
                        assert!(now < default_ahead(threads), "{now}");
                        Ok::<_, ()>(item)
                    },
                    |item| {
                        held.fetch_sub(1, Ordering::Relaxed);
                        taken.push(item);
                        Ok(())
                    },
                )
            })
            .unwrap();
            assert_eq!(taken, items, "{threads}");
        }
        // Tight bound (`most = 1`) must also wake all sleepers without deadlock.
        let few: Vec<usize> = (0..40).collect();
        let mut taken = Vec::new();
        on_threads(4, || {
            map_few_in_order(
                &few,
                1,
                |&item| Ok::<_, ()>(item),
                |item| {
                    taken.push(item);
                    Ok(())
                },
            )
        })
        .unwrap();
        assert_eq!(taken, few);
        map_in_order(&[], |(): &()| Ok::<_, ()>(()), |()| Err(())).unwrap();
    }

    #[test]
    fn waiting_threads_help_with_taking() {
        let items: Vec<usize> = (0..60).collect();
        let helpers = Mutex::new(BTreeSet::new());
        let taken = on_threads(4, || {
            map_in_order(
                &items,
                |&item| Ok::<_, ()>(item),
                |_| {
                    (0..64).into_par_iter().with_max_len(1).for_each(|_| {
                        std::thread::sleep(Duration::from_micros(100));
                        lock(&helpers).insert(rayon::current_thread_index());
                    });
                    Ok(())
                },
            )
        });
        assert_eq!(taken, Ok(()));
        assert!(lock(&helpers).len() > 1);
    }

    #[test]
    fn errors_end_the_work() {
        let items: Vec<usize> = (0..10_000).collect();
        for of_map in [true, false] {
            let fail = |here, item| {
                if here && item == 40 {
                    Err(item)
                } else {
                    Ok(item)
                }
            };
            let started = AtomicUsize::new(0);
            let found = on_threads(3, || {
                map_in_order(
                    &items,
                    |&item| {
                        started.fetch_add(1, Ordering::Relaxed);
                        fail(of_map, item)
                    },
                    |item| fail(!of_map, item).map(|_| ()),
                )
            });
            assert_eq!(found, Err(40));
            assert!(started.into_inner() < 100);
        }
    }

    #[test]
    fn a_panic_does_not_leave_the_others_waiting() {
        let items: Vec<usize> = (0..10_000).collect();
        for of_map in [true, false] {
            let run = || {
                map_in_order(
                    &items,
                    |&item| {
                        assert!(!of_map || item != 40);
                        Ok::<_, ()>(())
                    },
                    |()| {
                        assert!(of_map);
                        Ok(())
                    },
                )
            };
            let found = catch_unwind(AssertUnwindSafe(|| on_threads(3, run)));
            assert!(found.is_err(), "{of_map}");
        }
    }
}
