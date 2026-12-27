//! Conditional object writes that recognise their own success after a lost acknowledgement.
//!
//! A remote store can apply a conditional write and fail to deliver the reply. The HTTP client then
//! retries, and the retry is refused because the first attempt already changed the object. Taken at
//! face value, that refusal reports a committed write as a conflict. Every write therefore carries
//! a random identifier in its object metadata: after a refusal the object is looked up, and the
//! write succeeded exactly when the stored identifier is ours. Comparing contents instead would
//! let two writers that wrote equal bytes both believe they had won.
//!
//! The client does not repeat a conditional write whose connection broke, since it cannot know
//! whether the write was applied. With the identifier this is known, so it is repeated here.

use std::sync::Arc;
use std::time::Duration;

use object_store::client::{HttpError, HttpErrorKind};
use object_store::path::Path;
use object_store::{
    Attribute, AttributeValue, Error, GetOptions, ObjectStore, PutMode, PutOptions, PutPayload,
    PutResult,
};

use warptile_core::crash_point;

use crate::frame::fresh_object_uid;

const WRITE_ID: Attribute = Attribute::Metadata(std::borrow::Cow::Borrowed("warptile-write-id"));

/// Pauses before a write whose connection broke is repeated.
const PAUSES: [Duration; 5] = [
    Duration::from_millis(100),
    Duration::from_millis(500),
    Duration::from_secs(2),
    Duration::from_secs(5),
    Duration::from_secs(10),
];

/// Writes `payload` to `path` under the precondition `mode`.
///
/// # Errors
/// Returns the store's own error; `AlreadyExists` or `Precondition` mean another writer won.
pub(crate) async fn put_conditional(
    store: &Arc<dyn ObjectStore>,
    path: &Path,
    payload: PutPayload,
    mode: PutMode,
) -> Result<PutResult, Error> {
    let id = fresh_object_uid().map_err(|e| Error::Generic {
        store: "warptile",
        source: Box::new(e),
    })?;
    let mut tagged = PutOptions::from(mode.clone());
    tagged
        .attributes
        .insert(WRITE_ID, AttributeValue::from(id.clone()));
    crash_point();
    let mut written = store.put_opts(path, payload.clone(), tagged.clone()).await;
    for pause in PAUSES {
        if !written.as_ref().is_err_and(is_broken_connection) {
            break;
        }
        tokio::time::sleep(pause).await;
        written = store.put_opts(path, payload.clone(), tagged.clone()).await;
    }
    match written {
        // Local file systems store no metadata; they also cannot lose an acknowledgement.
        Err(Error::NotImplemented { .. } | Error::NotSupported { .. }) => {
            store.put_opts(path, payload, PutOptions::from(mode)).await
        }
        Err(refused @ (Error::AlreadyExists { .. } | Error::Precondition { .. })) => {
            own_write(store, path, &id).await?.ok_or(refused)
        }
        // The last attempt may have been applied as well.
        Err(broken) if is_broken_connection(&broken) => {
            let own = own_write(store, path, &id).await;
            own.ok().flatten().ok_or(broken)
        }
        other => other,
    }
}

/// Whether a request ended without an answer, so that it may have been applied or not.
fn is_broken_connection(error: &Error) -> bool {
    let first: &(dyn std::error::Error + 'static) = error;
    std::iter::successors(Some(first), |e| e.source())
        .filter_map(|e| e.downcast_ref::<HttpError>())
        .any(|e| e.kind() != HttpErrorKind::InvalidRequest)
}

/// Returns the stored version of `path` if it was written with identifier `id`.
async fn own_write(
    store: &Arc<dyn ObjectStore>,
    path: &Path,
    id: &str,
) -> Result<Option<PutResult>, Error> {
    let head = GetOptions {
        head: true,
        ..GetOptions::default()
    };
    let found = match store.get_opts(path, head).await {
        Ok(found) => found,
        Err(Error::NotFound { .. }) => return Ok(None),
        Err(e) => return Err(e),
    };
    let ours = found
        .attributes
        .get(&WRITE_ID)
        .is_some_and(|stored| stored.as_ref() == id);
    Ok(ours.then(|| PutResult {
        e_tag: found.meta.e_tag,
        version: found.meta.version,
        extensions: found.extensions,
    }))
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
#[path = "conditional_put_tests.rs"]
mod tests;
