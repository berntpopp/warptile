//! Threads around the parser: one reads lines ahead of it, one lets it run ahead of the consumer
//! of its output. Both queues are bounded.

use std::panic::resume_unwind;
use std::sync::mpsc::{channel, sync_channel};
use std::thread;

use warptile_core::CoreError;

use super::source::{LineBatch, VariantSource};

/// Batches of lines read ahead of the parser.
const LINES_AHEAD: usize = 4;

/// Passes all line batches of `source` to `parse`, reading the next ones meanwhile.
///
/// # Errors
/// Returns the first error of the source or of `parse`, in input order.
pub(super) fn for_each_batch(
    mut source: VariantSource<'_>,
    mut parse: impl FnMut(&LineBatch) -> Result<(), CoreError>,
) -> Result<(), CoreError> {
    thread::scope(|scope| {
        let (full_tx, full_rx) = sync_channel(LINES_AHEAD);
        let (used_tx, used_rx) = channel::<LineBatch>();
        scope.spawn(move || {
            loop {
                let mut batch = used_rx.try_recv().unwrap_or_else(|_| LineBatch::new());
                let item = match source.next_batch(&mut batch) {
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
        for item in full_rx {
            let batch = item?;
            parse(&batch)?;
            // Without a reader there is nobody to reuse the buffers.
            let _ = used_tx.send(batch);
        }
        Ok(())
    })
}

/// Runs `produce` on its own thread and passes the items it sends to `consume` on this one.
///
/// # Errors
/// Returns the first error of `consume`, or else the error of `produce`.
pub(super) fn produce_ahead<T: Send, R: Send>(
    produce: impl FnOnce(&mut dyn FnMut(T) -> Result<(), CoreError>) -> Result<R, CoreError> + Send,
    mut consume: impl FnMut(T) -> Result<(), CoreError>,
) -> Result<R, CoreError> {
    thread::scope(|scope| {
        let (tx, rx) = sync_channel(0);
        let producer = scope.spawn(move || {
            produce(&mut |item| {
                tx.send(item)
                    .map_err(|_| CoreError::Codec("ingest was stopped".to_owned()))
            })
        });
        for item in rx {
            consume(item)?;
        }
        producer.join().unwrap_or_else(|panic| resume_unwind(panic))
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use std::fmt::Write as _;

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
        for_each_batch(source(5_000), |batch| {
            for line in batch.lines() {
                assert_eq!(line.number, next);
                assert!(line.text.starts_with(&format!("chr1\t{}\t", next - 3)));
                next += 1;
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(next, 5_004);
        let mut seen = 0;
        let err = for_each_batch(source(5_000), |_| {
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
        let mut sum = 0;
        let add = |i| {
            sum += i;
            Ok(())
        };
        assert_eq!(produce_ahead(items(false), add).unwrap(), "done");
        assert_eq!(sum, 45);
        let err = produce_ahead(items(true), |_| Ok(())).unwrap_err();
        assert!(err.to_string().contains("producer"));
        let stop = |i| match i {
            3 => Err(CoreError::Codec("consumer".to_owned())),
            _ => Ok(()),
        };
        let err = produce_ahead(items(true), stop).unwrap_err();
        assert!(err.to_string().contains("consumer"));
    }
}
