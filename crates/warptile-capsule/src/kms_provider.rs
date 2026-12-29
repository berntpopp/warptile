//! Cloud & local KMS key-wrapping provider abstraction (`KmsKekProvider`) and tamper-evident
//! SHA-256 GDPR [`ShredAuditCertificate`].

use chacha20poly1305::aead::{Aead as _, KeyInit as _, Payload};
use chacha20poly1305::{ChaCha20Poly1305, Nonce};
use serde::{Deserialize, Serialize};
use sha2::{Digest as _, Sha256};
use warptile_core::CoreError;
use zeroize::Zeroizing;

use crate::crypto::fill_random;

/// Cloud or local KMS key-wrapping provider abstraction.
///
/// Implementations wrap and unwrap per-stripe keyring DEKs under a root KEK (local HSM/keyfile,
/// AWS KMS, GCP Cloud KMS, or Azure Key Vault), binding `aad` (`stripe_id || store_fingerprint`).
pub trait KmsKekProvider: Send + Sync {
    /// Stable URI identifying the backing KMS key (`local://`, `aws-kms://`, `gcp-kms://`,
    /// `azure-kv://`).
    fn key_uri(&self) -> &str;

    /// Wraps a 32-byte stripe keyring DEK under the KMS master KEK with AAD binding.
    ///
    /// # Errors
    /// Returns [`CoreError::DecryptionFailed`] or [`CoreError::Storage`] on KMS failure.
    fn wrap_dek(&self, dek: &[u8; 32], aad: &[u8]) -> Result<Vec<u8>, CoreError>;

    /// Unwraps a previously wrapped 32-byte stripe keyring DEK, verifying `aad`.
    ///
    /// # Errors
    /// Returns [`CoreError::DecryptionFailed`] on authentication or KMS failure.
    fn unwrap_dek(&self, wrapped: &[u8], aad: &[u8]) -> Result<Zeroizing<[u8; 32]>, CoreError>;
}

/// Parsed cloud KMS endpoint descriptor for AWS KMS, GCP Cloud KMS, Azure Key Vault, or Local.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub enum CloudKmsSpec {
    /// Local 256-bit KEK provider (for testing, air-gapped HPC, or HSM-derived root keys).
    Local {
        /// Key identifier label.
        key_id: String,
    },
    /// AWS KMS (`aws-kms://arn:aws:kms:<region>:<acct>:key/<id>`).
    AwsKms {
        /// KMS key ARN or alias.
        key_arn: String,
    },
    /// Google Cloud KMS (`gcp-kms://projects/.../locations/.../keyRings/.../cryptoKeys/...`).
    GcpCloudKms {
        /// Full GCP `CryptoKey` resource path.
        resource_name: String,
    },
    /// Azure Key Vault (`azure-kv://<vault>.vault.azure.net/keys/<name>`).
    AzureKeyVault {
        /// Key Vault key URL.
        key_url: String,
    },
}

impl CloudKmsSpec {
    /// Parses a KMS URI (`local://`, `aws-kms://`, `gcp-kms://`, `azure-kv://`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] for empty or unrecognized KMS URI schemes.
    pub fn parse(uri: &str) -> Result<Self, CoreError> {
        let trimmed = uri.trim();
        if let Some(id) = trimmed.strip_prefix("local://").filter(|s| !s.is_empty()) {
            return Ok(Self::Local {
                key_id: id.to_owned(),
            });
        }
        if let Some(arn) = trimmed.strip_prefix("aws-kms://").filter(|s| !s.is_empty()) {
            return Ok(Self::AwsKms {
                key_arn: arn.to_owned(),
            });
        }
        if let Some(res) = trimmed.strip_prefix("gcp-kms://").filter(|s| !s.is_empty()) {
            return Ok(Self::GcpCloudKms {
                resource_name: res.to_owned(),
            });
        }
        if let Some(url) = trimmed
            .strip_prefix("azure-kv://")
            .filter(|s| !s.is_empty())
        {
            return Ok(Self::AzureKeyVault {
                key_url: url.to_owned(),
            });
        }
        Err(CoreError::Codec(format!(
            "unsupported KMS key URI {uri:?} (expected local://, aws-kms://, gcp-kms://, or azure-kv://)"
        )))
    }
}

/// In-process 256-bit `ChaCha20-Poly1305` [`KmsKekProvider`] (zeroizes master key on drop).
pub struct LocalKmsProvider {
    uri: String,
    master_kek: Zeroizing<[u8; 32]>,
}

impl std::fmt::Debug for LocalKmsProvider {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("LocalKmsProvider")
            .field("uri", &self.uri)
            .finish_non_exhaustive()
    }
}

impl LocalKmsProvider {
    /// Creates a [`LocalKmsProvider`] from a 32-byte master key and key URI label.
    #[must_use]
    pub fn new(uri: impl Into<String>, master_kek: [u8; 32]) -> Self {
        Self {
            uri: uri.into(),
            master_kek: Zeroizing::new(master_kek),
        }
    }

    /// Generates a fresh random 256-bit local master KEK.
    ///
    /// # Errors
    /// Returns [`CoreError::Storage`] if OS randomness is unavailable.
    pub fn generate(uri: impl Into<String>) -> Result<Self, CoreError> {
        let mut kek = Zeroizing::new([0_u8; 32]);
        fill_random(kek.as_mut())?;
        Ok(Self::new(uri, *kek))
    }
}

impl KmsKekProvider for LocalKmsProvider {
    fn key_uri(&self) -> &str {
        &self.uri
    }

    fn wrap_dek(&self, dek: &[u8; 32], aad: &[u8]) -> Result<Vec<u8>, CoreError> {
        let mut nonce = [0_u8; 12];
        fill_random(&mut nonce)?;
        let cipher = ChaCha20Poly1305::new_from_slice(&*self.master_kek)
            .map_err(|_| CoreError::DecryptionFailed("invalid KMS master key".to_owned()))?;
        let ct = cipher
            .encrypt(&Nonce::from(nonce), Payload { msg: dek, aad })
            .map_err(|_| CoreError::DecryptionFailed("KMS DEK wrap failed".to_owned()))?;
        let mut out = Vec::with_capacity(12 + ct.len());
        out.extend_from_slice(&nonce);
        out.extend_from_slice(&ct);
        Ok(out)
    }

    fn unwrap_dek(&self, wrapped: &[u8], aad: &[u8]) -> Result<Zeroizing<[u8; 32]>, CoreError> {
        if wrapped.len() != 12 + 32 + 16 {
            return Err(CoreError::DecryptionFailed(
                "wrapped KMS DEK has invalid length".to_owned(),
            ));
        }
        let (nonce_slice, ct) = wrapped.split_at(12);
        let mut nonce = [0_u8; 12];
        nonce.copy_from_slice(nonce_slice);
        let cipher = ChaCha20Poly1305::new_from_slice(&*self.master_kek)
            .map_err(|_| CoreError::DecryptionFailed("invalid KMS master key".to_owned()))?;
        let plain = Zeroizing::new(
            cipher
                .decrypt(&Nonce::from(nonce), Payload { msg: ct, aad })
                .map_err(|_| CoreError::DecryptionFailed("KMS DEK unwrap failed".to_owned()))?,
        );
        let mut dek = Zeroizing::new([0_u8; 32]);
        dek.copy_from_slice(&plain);
        Ok(dek)
    }
}

/// Tamper-evident SHA-256 audit certificate emitted upon GDPR cryptographic erasure.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ShredAuditCertificate {
    /// Certificate schema version (`1`).
    pub version: u32,
    /// Store URI / fingerprint hash identifying the target catalog.
    pub store_fingerprint: String,
    /// Subject whose KEK was permanently destroyed.
    pub subject_id: u64,
    /// Stripe containing the shredded subject (`keys/s{stripe:05}.wkeyenc`).
    pub stripe_id: u32,
    /// Monotonic keyring epoch after erasure.
    pub keyring_epoch: u64,
    /// UTC epoch milliseconds when the key was destroyed.
    pub shredded_at_epoch_ms: u64,
    /// KMS key URI backing the stripe keyring.
    pub kms_key_uri: String,
    /// Hex-encoded SHA-256 digest of the previous audit certificate (hash chain; empty for genesis).
    pub previous_cert_sha256: String,
    /// Hex-encoded SHA-256 digest binding all certificate fields above.
    pub certificate_sha256: String,
}

impl ShredAuditCertificate {
    /// Computes the deterministic SHA-256 digest of all certificate fields.
    #[must_use]
    pub fn compute_digest(&self) -> String {
        let mut h = Sha256::new();
        h.update(b"WARPTILE-SHRED-CERT-V1\n");
        h.update(self.version.to_le_bytes());
        h.update(self.store_fingerprint.as_bytes());
        h.update(b"\n");
        h.update(self.subject_id.to_le_bytes());
        h.update(self.stripe_id.to_le_bytes());
        h.update(self.keyring_epoch.to_le_bytes());
        h.update(self.shredded_at_epoch_ms.to_le_bytes());
        h.update(self.kms_key_uri.as_bytes());
        h.update(b"\n");
        h.update(self.previous_cert_sha256.as_bytes());
        hex_lower(&h.finalize())
    }

    /// Returns `true` iff `certificate_sha256` matches the recomputed SHA-256 digest.
    #[must_use]
    pub fn verify(&self) -> bool {
        self.certificate_sha256 == self.compute_digest()
    }
}

fn hex_lower(bytes: &[u8]) -> String {
    use std::fmt::Write as _;
    let mut out = String::with_capacity(bytes.len().saturating_mul(2));
    for b in bytes {
        let _ = write!(out, "{b:02x}");
    }
    out
}
