//! GA4GH Data Use Ontology (`DUO`) / dbGaP Consent RBAC registry (`WCON\x01`).
//!
//! Compiles per-subject DUO consent codes (`GRU`, `HMB`, `DS-*`, `POA`, `NPU`, `IRB`, `GSO`,
//! `COL`, `PUB`, `GS-*`) directly into per-stripe subject masks so Axis-3 `AN`/`AC` queries and
//! stateless Beacon v2 endpoints enforce strict deny-by-default data-use compliance without
//! patient-level leakage.

use std::collections::{BTreeMap, BTreeSet};

use serde::{Deserialize, Serialize};

use crate::error::CoreError;
use crate::ids::{GlobalSubjectId, LocalSubjectId, SubjectStripeId};
use crate::wire::{WireCursor, WireWriter};

/// Binary magic header for serialized [`ConsentRegistry`] blobs (`WCON\x01`).
pub const MAGIC_CONSENT_V1: [u8; 8] = *b"WCON\x01\x00\x00\x00";

/// Standard GA4GH Data Use Ontology (`DUO`) permission or modifier code.
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(tag = "code", content = "value")]
pub enum DuoCode {
    /// `DUO:0000042` — General Research Use (`GRU`).
    Gru,
    /// `DUO:0000006` — Health or Medical or Biomedical Research (`HMB`).
    Hmb,
    /// `DUO:0000007` — Disease-Specific Research (`DS-<disease>`, e.g. `DS-CA`, `DS-MONDO:0005015`).
    Ds(String),
    /// `DUO:0000011` — Population Origins or Ancestry Research Only (`POA`).
    Poa,
    /// `DUO:0000018` — Not-for-Profit Use Only (`NPU`).
    Npu,
    /// `DUO:0000021` — Ethics Approval Required (`IRB`).
    Irb,
    /// `DUO:0000024` — Genetic Studies Only (`GSO`).
    Gso,
    /// `DUO:0000020` — Collaboration Required (`COL`).
    Col,
    /// `DUO:0000019` — Publication Required (`PUB`).
    Pub,
    /// `DUO:0000022` — Geographical Restriction (`GS-<iso-region>`, e.g. `GS-EU`, `GS-DE`).
    Gs(String),
}

impl DuoCode {
    /// Parses a short DUO/dbGaP code string (e.g. `"GRU"`, `"HMB"`, `"DS-CA"`, `"NPU"`, `"IRB"`,
    /// `"DUO:0000042"`, `"GS-EU"`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if the code string is unrecognized or missing its qualifier.
    pub fn parse(raw: &str) -> Result<Self, CoreError> {
        let trimmed = raw.trim();
        let upper = trimmed.to_ascii_uppercase();
        match upper.as_str() {
            "GRU" | "DUO:0000042" => Ok(Self::Gru),
            "HMB" | "DUO:0000006" => Ok(Self::Hmb),
            "POA" | "DUO:0000011" => Ok(Self::Poa),
            "NPU" | "DUO:0000018" => Ok(Self::Npu),
            "IRB" | "DUO:0000021" => Ok(Self::Irb),
            "GSO" | "DUO:0000024" => Ok(Self::Gso),
            "COL" | "DUO:0000020" => Ok(Self::Col),
            "PUB" | "DUO:0000019" => Ok(Self::Pub),
            _ => {
                if let Some(disease) = upper
                    .strip_prefix("DS-")
                    .or_else(|| upper.strip_prefix("DS:"))
                    .filter(|s| !s.is_empty())
                {
                    return Ok(Self::Ds(disease.to_owned()));
                }
                if let Some(geo) = upper
                    .strip_prefix("GS-")
                    .or_else(|| upper.strip_prefix("GS:"))
                    .filter(|s| !s.is_empty())
                {
                    return Ok(Self::Gs(geo.to_owned()));
                }
                Err(CoreError::Codec(format!("unrecognized DUO code {raw:?}")))
            }
        }
    }

    /// Returns the canonical short DUO representation (e.g. `"GRU"`, `"DS-CA"`, `"NPU"`).
    #[must_use]
    pub fn canonical_label(&self) -> String {
        match self {
            Self::Gru => "GRU".to_owned(),
            Self::Hmb => "HMB".to_owned(),
            Self::Ds(d) => format!("DS-{d}"),
            Self::Poa => "POA".to_owned(),
            Self::Npu => "NPU".to_owned(),
            Self::Irb => "IRB".to_owned(),
            Self::Gso => "GSO".to_owned(),
            Self::Col => "COL".to_owned(),
            Self::Pub => "PUB".to_owned(),
            Self::Gs(g) => format!("GS-{g}"),
        }
    }

    /// Returns the official GA4GH DUO ontology CURIE (e.g. `"DUO:0000042"`).
    #[must_use]
    pub const fn curie(&self) -> &'static str {
        match self {
            Self::Gru => "DUO:0000042",
            Self::Hmb => "DUO:0000006",
            Self::Ds(_) => "DUO:0000007",
            Self::Poa => "DUO:0000011",
            Self::Npu => "DUO:0000018",
            Self::Irb => "DUO:0000021",
            Self::Gso => "DUO:0000024",
            Self::Col => "DUO:0000020",
            Self::Pub => "DUO:0000019",
            Self::Gs(_) => "DUO:0000022",
        }
    }

    /// Returns `true` if this code is a primary research-scope permission (`GRU`, `HMB`, `DS-*`, `POA`).
    #[must_use]
    pub const fn is_primary(&self) -> bool {
        matches!(self, Self::Gru | Self::Hmb | Self::Ds(_) | Self::Poa)
    }
}

/// Consent policy attached to one subject (one primary scope + zero or more mandatory modifiers).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SubjectConsent {
    /// Primary research-use category (`GRU`, `HMB`, `DS-*`, or `POA`).
    pub primary: DuoCode,
    /// Mandatory modifiers (`NPU`, `IRB`, `GSO`, `COL`, `PUB`, `GS-*`).
    pub modifiers: BTreeSet<DuoCode>,
}

impl SubjectConsent {
    /// Parses a comma- or plus-separated DUO consent group string such as `"GRU"`,
    /// `"HMB-IRB-NPU"`, or `"DS-CA,IRB,NPU"`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no valid primary DUO code is present or any token is invalid.
    pub fn parse(spec: &str) -> Result<Self, CoreError> {
        let mut primary: Option<DuoCode> = None;
        let mut modifiers = BTreeSet::new();
        for token in spec
            .split([',', '+', ';', ' '])
            .map(str::trim)
            .filter(|t| !t.is_empty())
        {
            let code = DuoCode::parse(token)?;
            if code.is_primary() {
                if primary.is_some() {
                    return Err(CoreError::Codec(format!(
                        "multiple primary DUO codes in consent spec {spec:?}"
                    )));
                }
                primary = Some(code);
            } else {
                modifiers.insert(code);
            }
        }
        let primary = primary.ok_or_else(|| {
            CoreError::Codec(format!(
                "missing primary DUO code (GRU/HMB/DS-*/POA) in {spec:?}"
            ))
        })?;
        Ok(Self { primary, modifiers })
    }

    /// Evaluates whether `request` is authorized to include this subject.
    #[must_use]
    pub fn permits(&self, request: &AccessRequest) -> bool {
        let primary_ok = match &self.primary {
            DuoCode::Gru => true,
            DuoCode::Hmb => matches!(
                request.purpose,
                ResearchPurpose::HealthBiomedical | ResearchPurpose::DiseaseSpecific
            ),
            DuoCode::Ds(disease) => {
                request.purpose == ResearchPurpose::DiseaseSpecific
                    && request
                        .disease_codes
                        .iter()
                        .any(|d| d.eq_ignore_ascii_case(disease))
            }
            DuoCode::Poa => request.purpose == ResearchPurpose::PopulationAncestry,
            _ => false,
        };
        if !primary_ok {
            return false;
        }
        for modifier in &self.modifiers {
            let ok = match modifier {
                DuoCode::Npu => request.non_profit,
                DuoCode::Irb => request.irb_approved,
                DuoCode::Gso => request.genetic_studies_only,
                DuoCode::Col => request.collaboration_approved,
                DuoCode::Pub => request.publication_agreed,
                DuoCode::Gs(region) => request
                    .geography
                    .as_deref()
                    .is_some_and(|g| g.eq_ignore_ascii_case(region)),
                _ => true,
            };
            if !ok {
                return false;
            }
        }
        true
    }
}

/// Primary research purpose declared by a caller/researcher.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ResearchPurpose {
    /// General research use (can only access `GRU` subjects).
    General,
    /// Health, medical, or biomedical research (can access `GRU` + `HMB`).
    HealthBiomedical,
    /// Disease-specific research (can access `GRU` + `HMB` + matching `DS-*`).
    DiseaseSpecific,
    /// Population origins / ancestry research (can access `GRU` + `POA`).
    PopulationAncestry,
}

/// Caller's attested DUO access claims evaluated against [`ConsentRegistry`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent GA4GH DUO modifier attestations"
)]
pub struct AccessRequest {
    /// Caller's research purpose.
    pub purpose: ResearchPurpose,
    /// Approved disease codes (e.g. `["CA", "MONDO:0005015"]`) for `DS-*` access.
    #[serde(default)]
    pub disease_codes: BTreeSet<String>,
    /// Caller is a non-profit organization (`NPU`).
    #[serde(default)]
    pub non_profit: bool,
    /// Caller holds valid IRB / ethics committee approval (`IRB`).
    #[serde(default)]
    pub irb_approved: bool,
    /// Study is restricted to genetic research (`GSO`).
    #[serde(default = "default_true")]
    pub genetic_studies_only: bool,
    /// Data-generator collaboration approved (`COL`).
    #[serde(default)]
    pub collaboration_approved: bool,
    /// Caller agrees to make results publicly available (`PUB`).
    #[serde(default)]
    pub publication_agreed: bool,
    /// Caller's jurisdiction / region code (e.g. `"EU"`, `"DE"`) for `GS-*`.
    #[serde(default)]
    pub geography: Option<String>,
}

const fn default_true() -> bool {
    true
}

impl AccessRequest {
    /// General-research request with no extra attestations (lowest privilege: `GRU` only).
    #[must_use]
    pub fn general() -> Self {
        Self {
            purpose: ResearchPurpose::General,
            disease_codes: BTreeSet::new(),
            non_profit: false,
            irb_approved: false,
            genetic_studies_only: true,
            collaboration_approved: false,
            publication_agreed: false,
            geography: None,
        }
    }

    /// Parses a compact DUO claim header/flag string like `"HMB,IRB,NPU"` or `"DS-CA,IRB"`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on unrecognized DUO tokens.
    pub fn from_duo_codes(spec: &str) -> Result<Self, CoreError> {
        let mut req = Self::general();
        for token in spec
            .split([',', '+', ';', ' '])
            .map(str::trim)
            .filter(|t| !t.is_empty())
        {
            match DuoCode::parse(token)? {
                DuoCode::Gru => req.purpose = ResearchPurpose::General,
                DuoCode::Hmb => req.purpose = ResearchPurpose::HealthBiomedical,
                DuoCode::Ds(d) => {
                    req.purpose = ResearchPurpose::DiseaseSpecific;
                    req.disease_codes.insert(d);
                }
                DuoCode::Poa => req.purpose = ResearchPurpose::PopulationAncestry,
                DuoCode::Npu => req.non_profit = true,
                DuoCode::Irb => req.irb_approved = true,
                DuoCode::Gso => req.genetic_studies_only = true,
                DuoCode::Col => req.collaboration_approved = true,
                DuoCode::Pub => req.publication_agreed = true,
                DuoCode::Gs(g) => req.geography = Some(g),
            }
        }
        Ok(req)
    }
}

/// Compiled authorization verdict over a [`ConsentRegistry`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConsentMask {
    /// Authorized local subjects grouped by stripe (ready to populate `CascadeConfig::cohort_mask`).
    pub by_stripe: BTreeMap<SubjectStripeId, Vec<LocalSubjectId>>,
    /// Total authorized subjects.
    pub authorized_count: u64,
    /// Total registered subjects in the registry.
    pub total_registered: u64,
    /// `true` whenever at least one registered subject is excluded (signals callers to bypass
    /// precomputed whole-cohort `.wsum` summaries and evaluate the masked Axis-3 cascade!).
    pub is_restricted: bool,
}

/// Per-store GA4GH DUO consent registry mapping subjects to [`SubjectConsent`].
///
/// Strict deny-by-default: any subject absent from the registry is excluded when DUO enforcement
/// is enabled.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConsentRegistry {
    entries: BTreeMap<GlobalSubjectId, SubjectConsent>,
}

impl ConsentRegistry {
    /// Creates an empty consent registry.
    #[must_use]
    pub const fn new() -> Self {
        Self {
            entries: BTreeMap::new(),
        }
    }

    /// Registers or updates `subject`'s DUO consent policy.
    pub fn set_consent(&mut self, subject: GlobalSubjectId, consent: SubjectConsent) {
        self.entries.insert(subject, consent);
    }

    /// Revokes / removes `subject` from the registry (immediately denying future access).
    pub fn revoke(&mut self, subject: GlobalSubjectId) -> bool {
        self.entries.remove(&subject).is_some()
    }

    /// Returns `subject`'s consent policy, if registered.
    #[must_use]
    pub fn get(&self, subject: GlobalSubjectId) -> Option<&SubjectConsent> {
        self.entries.get(&subject)
    }

    /// Total number of subjects with consent entries.
    #[must_use]
    pub fn len(&self) -> usize {
        self.entries.len()
    }

    /// Returns `true` when no subjects are registered.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Evaluates `request` against all registered subjects and compiles a per-stripe
    /// [`ConsentMask`].
    #[must_use]
    pub fn authorize(&self, request: &AccessRequest) -> ConsentMask {
        let mut by_stripe: BTreeMap<SubjectStripeId, Vec<LocalSubjectId>> = BTreeMap::new();
        let mut authorized_count = 0_u64;
        for (&subject, consent) in &self.entries {
            if consent.permits(request)
                && let Ok(stripe) = subject.stripe_id()
            {
                let local = subject.local_id();
                by_stripe.entry(stripe).or_default().push(local);
                authorized_count = authorized_count.saturating_add(1);
            }
        }
        let total_registered = u64::try_from(self.entries.len()).unwrap_or(u64::MAX);
        ConsentMask {
            by_stripe,
            authorized_count,
            total_registered,
            is_restricted: authorized_count < total_registered,
        }
    }

    /// Encodes the registry in `WCON\x01` binary wire format (magic + u32 JSON length + UTF-8 JSON + CRC32).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] or [`CoreError::IntegerOverflow`] on serialization failure.
    pub fn encode_wire(&self) -> Result<Vec<u8>, CoreError> {
        let json = serde_json::to_vec(self)
            .map_err(|e| CoreError::Codec(format!("encode WCON consent registry: {e}")))?;
        let json_len = u32::try_from(json.len()).map_err(|_| CoreError::IntegerOverflow {
            context: "WCON consent payload length",
        })?;
        let mut w = WireWriter::with_capacity(16 + json.len());
        w.write_raw(&MAGIC_CONSENT_V1);
        w.write_u32(json_len);
        w.write_raw(&json);
        let crc = w.crc32();
        w.write_u32(crc);
        Ok(w.into_bytes())
    }

    /// Decodes a `WCON\x01` binary consent registry, verifying magic and CRC32 checksum.
    ///
    /// # Errors
    /// Returns [`CoreError::InvalidMagic`], [`CoreError::ChecksumMismatch`], or [`CoreError::Codec`].
    pub fn decode_wire(bytes: &[u8]) -> Result<Self, CoreError> {
        if bytes.len() < 16 {
            return Err(CoreError::WireEof {
                needed: 16,
                remaining: bytes.len(),
            });
        }
        let body_len = bytes.len() - 4;
        let (body, crc_slice) = bytes.split_at(body_len);
        let expected_crc = {
            let mut arr = [0_u8; 4];
            arr.copy_from_slice(crc_slice);
            u32::from_le_bytes(arr)
        };
        let actual_crc = crc32fast::hash(body);
        if actual_crc != expected_crc {
            return Err(CoreError::ChecksumMismatch {
                expected: expected_crc,
                actual: actual_crc,
            });
        }
        let mut cur = WireCursor::new(body);
        cur.expect_magic(MAGIC_CONSENT_V1)?;
        let json_len =
            usize::try_from(cur.read_u32()?).map_err(|_| CoreError::IntegerOverflow {
                context: "WCON JSON length",
            })?;
        let json = cur.read_slice(json_len)?;
        serde_json::from_slice(json)
            .map_err(|e| CoreError::Codec(format!("decode WCON consent registry: {e}")))
    }
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;

    #[test]
    fn duo_rbac_enforces_primary_and_modifier_codes() {
        let mut reg = ConsentRegistry::new();
        reg.set_consent(GlobalSubjectId(1), SubjectConsent::parse("GRU").unwrap());
        reg.set_consent(
            GlobalSubjectId(2),
            SubjectConsent::parse("HMB,IRB").unwrap(),
        );
        reg.set_consent(
            GlobalSubjectId(3),
            SubjectConsent::parse("DS-CA,NPU,IRB,GS-EU").unwrap(),
        );

        // Unprivileged general researcher gets only subject 1 (GRU).
        let gru_mask = reg.authorize(&AccessRequest::general());
        assert_eq!(gru_mask.authorized_count, 1);
        assert!(gru_mask.is_restricted);

        // HMB + IRB gets subjects 1 & 2, still excludes DS-CA subject 3.
        let hmb_req = AccessRequest::from_duo_codes("HMB,IRB").unwrap();
        let hmb_mask = reg.authorize(&hmb_req);
        assert_eq!(hmb_mask.authorized_count, 2);
        assert!(hmb_mask.is_restricted);

        // Disease-specific CA + NPU + IRB + EU gets all 3 subjects.
        let ds_req = AccessRequest::from_duo_codes("DS-CA,NPU,IRB,GS-EU").unwrap();
        let ds_mask = reg.authorize(&ds_req);
        assert_eq!(ds_mask.authorized_count, 3);
        assert!(!ds_mask.is_restricted);

        // Wrong geography (US) excludes subject 3.
        let wrong_geo = AccessRequest::from_duo_codes("DS-CA,NPU,IRB,GS-US").unwrap();
        assert_eq!(reg.authorize(&wrong_geo).authorized_count, 2);

        // WCON\x01 wire round-trip.
        let wire = reg.encode_wire().unwrap();
        assert_eq!(ConsentRegistry::decode_wire(&wire).unwrap(), reg);
    }
}
