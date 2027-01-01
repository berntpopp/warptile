//! Limits for `S3` requests that make no progress, whatever time a large object takes.

use std::convert::Infallible;
use std::pin::{Pin, pin};
use std::sync::Arc;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::task::{Context, Poll};
use std::time::Duration;

use bytes::Bytes;
use http_body::{Frame, SizeHint};

/// Bytes that are handed over at a time.
const UPLOAD_PART: usize = 64 << 10;

/// How long a request may make no progress. A whole request has no limit, as a large object takes long
/// on a slow link.
#[derive(Debug, Clone, Copy)]
pub(crate) struct IdleLimits {
    /// Until the answer comes, and between two parts of its body.
    pub(crate) answer: Duration,
    /// Until the system takes more of an upload, or the answer to it comes. Longer, because the
    /// system still sends what it has taken.
    pub(crate) upload: Duration,
}

pub(crate) const IDLE_LIMITS: IdleLimits = IdleLimits {
    answer: Duration::from_secs(60),
    upload: Duration::from_secs(300),
};

/// The result of `request`, or `None` if `sent` stays the same for `idle` before there is one.
pub(crate) async fn unless_idle<T>(
    idle: Duration,
    sent: &AtomicUsize,
    request: impl Future<Output = T>,
) -> Option<T> {
    let mut request = pin!(request);
    loop {
        let before = sent.load(Ordering::Relaxed);
        match tokio::time::timeout(idle, &mut request).await {
            Ok(done) => return Some(done),
            Err(_) if sent.load(Ordering::Relaxed) == before => return None,
            Err(_) => {}
        }
    }
}

/// The body of an upload, in parts, which counts the bytes that were taken from it.
pub(crate) struct UploadBody {
    rest: Bytes,
    sent: Arc<AtomicUsize>,
}

impl UploadBody {
    pub(crate) fn new(body: Bytes, sent: &Arc<AtomicUsize>) -> Self {
        Self {
            rest: body,
            sent: Arc::clone(sent),
        }
    }
}

impl http_body::Body for UploadBody {
    type Data = Bytes;
    type Error = Infallible;

    fn poll_frame(
        mut self: Pin<&mut Self>,
        _cx: &mut Context<'_>,
    ) -> Poll<Option<Result<Frame<Bytes>, Infallible>>> {
        if self.rest.is_empty() {
            return Poll::Ready(None);
        }
        let size = self.rest.len().min(UPLOAD_PART);
        let part = self.rest.split_to(size);
        self.sent.fetch_add(size, Ordering::Relaxed);
        Poll::Ready(Some(Ok(Frame::data(part))))
    }

    fn is_end_stream(&self) -> bool {
        self.rest.is_empty()
    }

    fn size_hint(&self) -> SizeHint {
        // S3 needs the length of the body.
        SizeHint::with_exact(u64::try_from(self.rest.len()).unwrap_or(u64::MAX))
    }
}
