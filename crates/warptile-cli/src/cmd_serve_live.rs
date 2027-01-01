//! What a running Beacon takes over without a restart: changed consent files and added contigs.

use std::collections::BTreeMap;
use std::fs::{self, File, Metadata};
use std::path::Path;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};
use std::time::{Duration, Instant};

use serde_json::Value;
use warptile_catalog::{BeaconConfig, BeaconService, StoreUri, WarptileEngine};
use warptile_core::duo::{AccessRequest, ConsentRegistry, MAGIC_CONSENT_V1};
use warptile_core::{CoreError, SnapshotSeq};

use super::{add_contigs, open_beacon_engine};
use crate::args_serve::ServeArgs;

/// Two writes within one tick of the clock of the file system leave the same times. So a file counts as
/// known only if it was read this long after it was first seen like this. Measured with the clock of this
/// process, as that of a network file system can be wrong.
const SETTLE: Duration = Duration::from_secs(2);

/// When to read the consent files.
#[derive(Default)]
struct ConsentWatch {
    files: Vec<Option<Stamp>>,
    /// When `files` were first like this.
    since: Option<Instant>,
    looked: Option<Instant>,
    is_settled: bool,
}

impl ConsentWatch {
    /// Whether the files, which are like `files` at `now`, have to be read.
    fn must_read(&mut self, files: Vec<Option<Stamp>>, now: Instant) -> bool {
        self.looked = Some(now);
        if self.files != files {
            self.files = files;
            self.since = None;
            self.is_settled = false;
        }
        let since = *self.since.get_or_insert(now);
        let was_settled = self.is_settled;
        // Without the time of the last change of a file, it is always read.
        self.is_settled = cfg!(unix) && now.duration_since(since) >= SETTLE;
        !was_settled
    }
}

/// The service of a store with the consent files and contigs as they are now.
pub struct LiveBeacon {
    args: ServeArgs,
    uri: StoreUri,
    state: Mutex<State>,
    /// Locked while the consent files are read.
    consent: Mutex<ConsentWatch>,
    /// Snapshot whose contigs are known. Locked while the store is opened again.
    contigs_of: tokio::sync::Mutex<Option<SnapshotSeq>>,
}

struct State {
    engine: Arc<WarptileEngine>,
    service: Arc<BeaconService>,
    /// Why there is no valid consent at present.
    error: Option<String>,
}

impl LiveBeacon {
    pub fn new(
        args: ServeArgs,
        uri: StoreUri,
        engine: Arc<WarptileEngine>,
        config: BeaconConfig,
    ) -> Self {
        let service = Arc::new(BeaconService::new(Arc::clone(&engine), config, None));
        Self {
            args,
            uri,
            state: Mutex::new(State {
                engine,
                service,
                error: None,
            }),
            consent: Mutex::default(),
            contigs_of: tokio::sync::Mutex::new(None),
        }
    }

    /// The service as it was last used.
    pub fn service(&self) -> Arc<BeaconService> {
        Arc::clone(&self.state().service)
    }

    fn state(&self) -> MutexGuard<'_, State> {
        self.state.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The service with valid consent rules. Reads the consent files again if they may have changed.
    /// `None` without valid files, as the rules from before may permit people who have withdrawn.
    pub fn with_consent(&self) -> Option<Arc<BeaconService>> {
        let arrived = Instant::now();
        // The files can be large, so that other requests get a thread meanwhile.
        tokio::task::block_in_place(|| self.read_changed_consent(arrived));
        let state = self.state();
        state.error.is_none().then(|| Arc::clone(&state.service))
    }

    fn read_changed_consent(&self, arrived: Instant) {
        let mut watch = self.consent.lock().unwrap_or_else(PoisonError::into_inner);
        let now = Instant::now();
        // Another request has looked while this one waited.
        if watch.looked.is_some_and(|at| at > arrived) {
            return;
        }
        // Before reading, so that a change meanwhile is seen next time.
        if !watch.must_read(consent_files(&self.args), now) {
            return;
        }
        let mut config = self.service().config().clone();
        let read = load_consent(&self.args, &mut config);
        let mut state = self.state();
        match read {
            Ok(()) => {
                if state.error.take().is_some() {
                    tracing::warn!("the consent files are valid again, the Beacon answers");
                }
                // Contigs may have been added meanwhile.
                config.contigs.clone_from(&state.service.config().contigs);
                state.service = Arc::new(state.service.with_config(config));
            }
            Err(e) => {
                // It may work next time with the same file.
                watch.is_settled &= !matches!(e, CoreError::Storage(_));
                let error = e.to_string();
                if state.error.as_ref() != Some(&error) {
                    tracing::error!(%error, "no answers until the consent files are valid");
                }
                state.error = Some(error);
            }
        }
    }

    /// The service after opening the store again if `name` may have been added to it.
    pub async fn with_contig(&self, name: &str) -> Result<Arc<BeaconService>, CoreError> {
        let mut contigs_of = self.contigs_of.lock().await;
        let (engine, service) = {
            let state = self.state();
            (Arc::clone(&state.engine), Arc::clone(&state.service))
        };
        // At most once per change of the store, or unknown names would keep the server busy.
        let latest = engine.latest_manifest_seq().await?;
        if service.config().contigs.contains_key(name) || latest == *contigs_of {
            return Ok(service);
        }
        let (engine, contigs) = open_beacon_engine(&self.args, &self.uri).await?;
        *contigs_of = latest;
        let engine = Arc::new(engine);
        let mut state = self.state();
        let mut config = state.service.config().clone();
        add_contigs(&mut config, contigs);
        state.service = Arc::new(BeaconService::new(Arc::clone(&engine), config, None));
        state.engine = engine;
        Ok(Arc::clone(&state.service))
    }
}

/// Device, inode, size, and the seconds and nanoseconds of the last change. Programs such as `cp -p` set
/// the time of the content, but not that of the last change (`ctime`).
type Stamp = (u64, u64, u64, i64, i64);

/// The consent files as they are on disk, `None` for one that cannot be opened.
fn consent_files(args: &ServeArgs) -> Vec<Option<Stamp>> {
    let paths = args.duo_registry.iter().chain(&args.duo_tokens);
    let files = paths.map(|path| Some(stamp(&File::open(path).ok()?.metadata().ok()?)));
    files.collect()
}

#[cfg(unix)]
fn stamp(meta: &Metadata) -> Stamp {
    use std::os::unix::fs::MetadataExt as _;
    (
        meta.dev(),
        meta.ino(),
        meta.size(),
        meta.ctime(),
        meta.ctime_nsec(),
    )
}

#[cfg(not(unix))]
fn stamp(meta: &Metadata) -> Stamp {
    (0, 0, meta.len(), 0, 0)
}

/// Reads the consent files of `args` into `config`.
///
/// # Errors
/// Returns [`CoreError`] if a file cannot be read or is invalid. `config` must not be used then.
pub fn load_consent(args: &ServeArgs, config: &mut BeaconConfig) -> Result<(), CoreError> {
    // The short file first, as each request tries again while one cannot be read.
    if let Some(path) = &args.duo_tokens {
        config.bearer_tokens = load_duo_tokens(path)?;
        // Without any token, the service would ask for none.
        if config.bearer_tokens.is_empty() {
            return Err(CoreError::Codec(
                "--duo-tokens map cannot be empty".to_owned(),
            ));
        }
    }
    if let Some(path) = &args.duo_registry {
        let raw = fs::read(path).map_err(|e| {
            CoreError::Storage(format!("read DUO registry {}: {e}", path.display()))
        })?;
        config.consent_registry = Some(if raw.starts_with(&MAGIC_CONSENT_V1) {
            ConsentRegistry::decode_wire(&raw)?
        } else {
            ConsentRegistry::from_json_slice(&raw)?
        });
    }
    Ok(())
}

/// Loads bearer token -> DUO [`AccessRequest`] mappings from a JSON object file.
///
/// Accepts either full `AccessRequest` JSON objects or compact DUO code strings (`"HMB,IRB"`).
///
/// # Errors
/// Returns [`CoreError::Storage`] or [`CoreError::Codec`] on read or parse failure.
fn load_duo_tokens(path: &Path) -> Result<BTreeMap<String, AccessRequest>, CoreError> {
    let raw = fs::read(path)
        .map_err(|e| CoreError::Storage(format!("read DUO tokens {}: {e}", path.display())))?;
    let obj: BTreeMap<String, Value> = serde_json::from_slice(&raw)
        .map_err(|e| CoreError::Codec(format!("parse DUO tokens JSON: {e}")))?;
    let mut out = BTreeMap::new();
    for (token, val) in obj {
        if token.trim().is_empty() {
            return Err(CoreError::Codec(
                "DUO bearer token key cannot be empty".to_owned(),
            ));
        }
        let req = match val {
            Value::String(s) => AccessRequest::from_duo_codes(&s)?,
            other => serde_json::from_value::<AccessRequest>(other).map_err(|e| {
                CoreError::Codec(format!("invalid AccessRequest in DUO tokens: {e}"))
            })?,
        };
        out.insert(token, req);
    }
    Ok(out)
}

#[cfg(all(test, unix))]
mod tests {
    use super::*;

    #[test]
    fn consent_files_are_known_two_seconds_after_their_last_change() {
        let mut watch = ConsentWatch::default();
        let start = Instant::now();
        let mut must_read = |ctime, seconds| {
            let file = Some((1, 1, 1, ctime, 0));
            watch.must_read(vec![file, None], start + Duration::from_secs(seconds))
        };
        // The third read is the first one that no write in the same tick can follow.
        assert_eq!(
            [0, 1, 2, 3, 9].map(|s| must_read(50, s)),
            [true, true, true, false, false]
        );
        // Any other time counts as a change, also an earlier one.
        assert_eq!(
            [10, 11, 12, 13].map(|s| must_read(40, s)),
            [true, true, true, false]
        );
    }
}
