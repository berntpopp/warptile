//! What a running Beacon takes over without a restart: changed consent files and added contigs.

use std::collections::BTreeMap;
use std::fs::{self, File};
use std::path::Path;
use std::sync::{Arc, Mutex, PoisonError};

use serde_json::Value;
use warptile_catalog::{BeaconConfig, BeaconService, StoreUri, WarptileEngine};
use warptile_core::duo::{AccessRequest, ConsentRegistry, MAGIC_CONSENT_V1};
use warptile_core::{CoreError, SnapshotSeq};

use super::{add_contigs, open_beacon_engine};
use crate::args_serve::ServeArgs;
use crate::shared_files::FileId;

/// The service of a store with the consent files and contigs as they are now.
pub struct LiveBeacon {
    args: ServeArgs,
    uri: StoreUri,
    state: Mutex<State>,
    /// Snapshot whose contigs are known. Locked while the store is opened again.
    contigs_of: tokio::sync::Mutex<Option<SnapshotSeq>>,
}

struct State {
    engine: Arc<WarptileEngine>,
    service: Arc<BeaconService>,
    /// The consent files that `service` applies, `None` if they have to be read.
    consent: Option<Vec<FileId>>,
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
                consent: None,
                error: None,
            }),
            contigs_of: tokio::sync::Mutex::new(None),
        }
    }

    /// The service, and whether its consent rules are valid. Reads the consent files again if they have
    /// changed. Without valid files, nothing that needs consent may be answered: the rules from before may
    /// permit people who have withdrawn.
    pub fn current(&self) -> (Arc<BeaconService>, bool) {
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        // Before reading, so that a change meanwhile is seen next time.
        let files = consent_files(&self.args);
        if files.is_none() || files != state.consent {
            let mut config = state.service.config().clone();
            match load_consent(&self.args, &mut config) {
                Ok(()) => {
                    if state.error.take().is_some() {
                        tracing::warn!("the consent files are valid again, the Beacon answers");
                    }
                    state.service = Arc::new(state.service.with_config(config));
                    state.consent = files;
                }
                Err(e) => {
                    let error = e.to_string();
                    if state.error.as_ref() != Some(&error) {
                        tracing::error!(%error, "no answers until the consent files are valid");
                    }
                    state.error = Some(error);
                    state.consent = None;
                }
            }
        }
        (Arc::clone(&state.service), state.error.is_none())
    }

    /// The service after opening the store again if `name` may have been added to it.
    pub async fn with_contig(&self, name: &str) -> Result<Arc<BeaconService>, CoreError> {
        let mut contigs_of = self.contigs_of.lock().await;
        let (engine, service) = {
            let state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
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
        let mut state = self.state.lock().unwrap_or_else(PoisonError::into_inner);
        let mut config = state.service.config().clone();
        add_contigs(&mut config, contigs);
        state.service = Arc::new(BeaconService::new(Arc::clone(&engine), config, None));
        state.engine = engine;
        Ok(Arc::clone(&state.service))
    }
}

/// The consent files as they are on disk, `None` if one cannot be opened.
fn consent_files(args: &ServeArgs) -> Option<Vec<FileId>> {
    let paths = args.duo_registry.iter().chain(&args.duo_tokens);
    paths
        .map(|path| Some(FileId::of(&File::open(path).ok()?.metadata().ok()?)))
        .collect()
}

/// Reads the consent files of `args` into `config`.
///
/// # Errors
/// Returns [`CoreError`] if a file cannot be read or is invalid. `config` must not be used then.
pub fn load_consent(args: &ServeArgs, config: &mut BeaconConfig) -> Result<(), CoreError> {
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
    if let Some(path) = &args.duo_tokens {
        config.bearer_tokens = load_duo_tokens(path)?;
        // Without any token, the service would ask for none.
        if config.bearer_tokens.is_empty() {
            return Err(CoreError::Codec(
                "--duo-tokens map cannot be empty".to_owned(),
            ));
        }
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
