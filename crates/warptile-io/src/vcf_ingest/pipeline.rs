//! Threads around the parser: one reads lines ahead of it, one lets it run ahead of the consumer
//! of its output. Both queues are bounded.

use std::panic::resume_unwind;
use std::sync::mpsc::{channel, sync_channel};
use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};
use std::thread;

use warptile_core::CoreError;

use super::VcfIngestOptions;
use super::align::Aligner;
use super::source::{LineBatch, NumberedLine, VariantSource};

/// Batches of lines read ahead of the parser.
const LINES_AHEAD: usize = 4;

/// Passes all line batches of `source` to `parse`, reading the next ones meanwhile. With a reference
/// genome in the `options`, indels are aligned before.
///
/// # Errors
/// Returns the first error of the source or of `parse`, in input order.
pub(super) fn for_each_batch(
    mut source: VariantSource<'_>,
    options: &VcfIngestOptions,
    mut parse: impl FnMut(&[NumberedLine<'_>]) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    let genome = options.reference.as_deref();
    let aligner = genome.map(|genome| Aligner::new(genome, &options.notes));
    let mut aligner = aligner.transpose()?;
    thread::scope(|scope| {
        let (full_tx, full_rx) = sync_channel(LINES_AHEAD);
        let (used_tx, used_rx) = channel::<LineBatch>();
        scope.spawn(move || {
            loop {
                let mut batch = used_rx.try_recv().unwrap_or_default();
                let next = match &mut aligner {
                    Some(aligner) => aligner.next_batch(&mut source, &mut batch),
                    None => source.next_batch(&mut batch),
                };
                let item = match next {
                    Ok(true) => Ok(batch),
                    Ok(false) => return,
                    Err(e) => Err(e),
                };
                let failed = item.is_err();
                // The parser is gone after an error of its own.
                if full_tx.send(item).is_err() || failed {
                    return;
                }
            }
        });
        let mut clipper = super::region::RegionClipper::default();
        for item in full_rx {
            let mut batch = item?;
            batch.with_filtered_lines(&options.regions, &mut clipper, |lines| {
                if lines.is_empty() {
                    Ok(())
                } else {
                    parse(lines)
                }
            })?;
            // Without a reader there is nobody to reuse the buffers.
            let _ = used_tx.send(batch);
        }
        if !options.regions.is_empty() {
            let mut tail = Vec::new();
            clipper.finish(&mut tail);
            if !tail.is_empty() {
                parse(&tail)?;
            }
        }
        Ok(())
    })
}

/// Items that wait for the consumer.
struct Waiting<T> {
    items: Vec<T>,
    /// Bytes of `items`, and of the items the consumer works on.
    bytes: usize,
    in_use: usize,
    /// One side is gone.
    closed: bool,
}

struct Queue<T> {
    waiting: Mutex<Waiting<T>>,
    changed: Condvar,
}

impl<T> Queue<T> {
    fn new() -> Self {
        let waiting = Waiting {
            items: Vec::new(),
            bytes: 0,
            in_use: 0,
            closed: false,
        };
        Self {
            waiting: Mutex::new(waiting),
            changed: Condvar::new(),
        }
    }

    fn lock(&self) -> MutexGuard<'_, Waiting<T>> {
        self.waiting.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Waits until `is_done`.
    fn wait_until(&self, is_done: impl Fn(&Waiting<T>) -> bool) -> MutexGuard<'_, Waiting<T>> {
        self.changed
            .wait_while(self.lock(), |w| !is_done(w))
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// Adds an item. Returns once it is taken, or all items together have at most `limit` bytes;
    /// `false` if there is no consumer any more.
    fn send(&self, item: T, bytes: usize, limit: usize) -> bool {
        let mut waiting = self.lock();
        waiting.items.push(item);
        waiting.bytes = waiting.bytes.saturating_add(bytes);
        drop(waiting);
        self.changed.notify_all();
        let fits = |w: &Waiting<T>| w.bytes.saturating_add(w.in_use) <= limit;
        let waiting = self.wait_until(|w| w.closed || w.items.is_empty() || fits(w));
        !waiting.closed
    }

    /// All items that wait, at least one, or none if the producer is done.
    fn take(&self) -> Vec<T> {
        self.lock().in_use = 0;
        self.changed.notify_all();
        let mut waiting = self.wait_until(|w| w.closed || !w.items.is_empty());
        waiting.in_use = std::mem::take(&mut waiting.bytes);
        let items = std::mem::take(&mut waiting.items);
        drop(waiting);
        self.changed.notify_all();
        items
    }
}

/// Closes the queue at the end of its scope, also after an error or a panic.
struct CloseAtEnd<'a, T>(&'a Queue<T>);

impl<T> Drop for CloseAtEnd<'_, T> {
    fn drop(&mut self) {
        self.0.lock().closed = true;
        self.0.changed.notify_all();
    }
}

/// Runs `produce` on its own thread and passes the items it sends to `consume` on this one. Items
/// that were sent while `consume` was busy arrive together. `limit` has the bytes that all items
/// may take, and how to tell the bytes of one; `produce` waits for `consume` when it has sent an
/// item beyond that.
///
/// # Errors
/// Returns the first error of `consume`, or else the error of `produce`.
pub(super) fn produce_ahead<T: Send, R: Send>(
    produce: impl FnOnce(&mut dyn FnMut(T) -> Result<(), CoreError>) -> Result<R, CoreError> + Send,
    (limit, bytes_of): (usize, impl Fn(&T) -> usize + Sync),
    mut consume: impl FnMut(Vec<T>) -> Result<(), CoreError>,
) -> Result<R, CoreError> {
    let queue = Queue::new();
    thread::scope(|scope| {
        let _closed = CloseAtEnd(&queue);
        let producer = scope.spawn(|| {
            let _closed = CloseAtEnd(&queue);
            produce(&mut |item| {
                let bytes = bytes_of(&item);
                if queue.send(item, bytes, limit) {
                    Ok(())
                } else {
                    Err(CoreError::Codec("ingest was stopped".to_owned()))
                }
            })
        });
        loop {
            let items = queue.take();
            if items.is_empty() {
                break;
            }
            consume(items)?;
        }
        producer.join().unwrap_or_else(|panic| resume_unwind(panic))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::fmt::Write as _;
    use std::sync::atomic::{AtomicU32, Ordering};
    use std::time::Duration;

    use super::*;

    fn source(lines: usize) -> VariantSource<'static> {
        let mut text = String::from(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n",
        );
        for pos in 1..=lines {
            writeln!(text, "chr1\t{pos}\t.\tA\tC\t.\t.\t.").unwrap();
        }
        VariantSource::from_vcf(std::io::Cursor::new(text)).unwrap()
    }

    #[test]
    fn batches_arrive_in_order_and_errors_stop_the_reader() {
        let mut next = 4;
        let options = VcfIngestOptions::default();
        for_each_batch(source(500_000), &options, |lines| {
            for line in lines {
                assert_eq!(line.number, next);
                assert!(line.text.starts_with(&format!("chr1\t{}\t", next - 3)));
                next += 1;
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(next, 500_004);
        let mut seen = 0;
        let err = for_each_batch(source(500_000), &options, |_| {
            seen += 1;
            Err(CoreError::Codec("stop".to_owned()))
        });
        assert!(err.unwrap_err().to_string().contains("stop"));
        assert_eq!(seen, 1);
    }

    #[test]
    fn the_first_error_wins() {
        let items = |fail: bool| {
            move |send: &mut dyn FnMut(u32) -> Result<(), CoreError>| {
                for i in 0..10 {
                    send(i)?;
                }
                if fail {
                    return Err(CoreError::Codec("producer".to_owned()));
                }
                Ok("done")
            }
        };
        let one = (0, |_: &u32| 1);
        let mut sum = 0;
        let add = |i: Vec<u32>| {
            assert_eq!(i.len(), 1);
            sum += i.iter().sum::<u32>();
            Ok(())
        };
        assert_eq!(produce_ahead(items(false), one, add).unwrap(), "done");
        assert_eq!(sum, 45);
        let err = produce_ahead(items(true), one, |_| Ok(())).unwrap_err();
        assert!(err.to_string().contains("producer"));
        let stop = |i: Vec<u32>| match i.as_slice() {
            [3] => Err(CoreError::Codec("consumer".to_owned())),
            _ => Ok(()),
        };
        let err = produce_ahead(items(true), one, stop).unwrap_err();
        assert!(err.to_string().contains("consumer"));
    }

    /// Items of 10 bytes with a limit of 35: the consumer has one, two wait, and the fourth is sent
    /// but keeps the producer waiting.
    #[test]
    fn waiting_items_arrive_together_up_to_the_limit() {
        let sent = AtomicU32::new(0);
        let produce = |send: &mut dyn FnMut(u32) -> Result<(), CoreError>| {
            for i in 0..10 {
                sent.store(i + 1, Ordering::SeqCst);
                send(i)?;
            }
            Ok(())
        };
        let mut seen: Vec<u32> = Vec::new();
        let consume = |items: Vec<u32>| {
            let next = seen.last().map_or(0, |last| last + 1);
            assert_eq!(items.first(), Some(&next));
            assert!(items.len() <= 4);
            seen.extend(&items);
            let in_use = u32::try_from(items.len()).unwrap();
            // With `in_use` items of 10 bytes, the producer stops at the first one above 35.
            let last = (seen.len().try_into().unwrap_or(0_u32) + (4 - in_use).max(1)).min(10);
            while sent.load(Ordering::SeqCst) < last {
                thread::yield_now();
            }
            thread::sleep(Duration::from_millis(5));
            assert_eq!(sent.load(Ordering::SeqCst), last);
            Ok(())
        };
        produce_ahead(produce, (35, |_: &u32| 10), consume).unwrap();
        assert_eq!(seen, (0..10).collect::<Vec<_>>());
    }
}
