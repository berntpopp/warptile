//! GA4GH Data Use Ontology (`DUO`) / dbGaP Consent RBAC registry (`WCON\x01`).
//!
//! Compiles per-subject DUO consent codes (`GRU`, `HMB`, `DS-*`, `POA`, `NPU`, `NCU`, `NPUNCU`,
//! `IRB`, `GSO`, `MOR`, `COL`, `PUB`, `GS-*`) directly into per-stripe subject masks so Axis-3
//! `AN`/`AC` queries and stateless Beacon v2 endpoints enforce strict deny-by-default data-use
//! compliance without patient-level leakage.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

pub use crate::duo_registry::{ConsentMask, ConsentRegistry};
use crate::error::CoreError;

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
    /// `DUO:0000045` — Not-for-Profit Organization Use Only (`NPU`).
    Npu,
    /// `DUO:0000046` — Non-Commercial Use Only (`NCU`).
    Ncu,
    /// `DUO:0000018` — Not-for-Profit, Non-Commercial Use Only (`NPUNCU`).
    NpuNcu,
    /// `DUO:0000021` — Ethics Approval Required (`IRB`).
    Irb,
    /// `DUO:0000016` — Genetic Studies Only (`GSO`).
    Gso,
    /// `DUO:0000024` — Publication Moratorium (`MOR`, fail-closed unless explicitly lifted).
    Mor,
    /// `DUO:0000020` — Collaboration Required (`COL`).
    Col,
    /// `DUO:0000019` — Publication Required (`PUB`).
    Pub,
    /// `DUO:0000022` — Geographical Restriction (`GS-<iso-region>`, e.g. `GS-EU`, `GS-DE`).
    Gs(String),
}

impl DuoCode {
    /// Parses a single DUO/dbGaP code token (`GRU`, `HMB`, `DS-CA`, `NPU`, `NCU`, `NPUNCU`,
    /// `IRB`, `GSO`, `MOR`, `COL`, `PUB`, `GS-EU`, or official `DUO:0000xxx` CURIEs).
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
            "NPU" | "DUO:0000045" => Ok(Self::Npu),
            "NCU" | "DUO:0000046" => Ok(Self::Ncu),
            "NPUNCU" | "DUO:0000018" => Ok(Self::NpuNcu),
            "IRB" | "DUO:0000021" => Ok(Self::Irb),
            "GSO" | "DUO:0000016" => Ok(Self::Gso),
            "MOR" | "DUO:0000024" => Ok(Self::Mor),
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

    /// Returns the canonical short DUO representation (e.g. `"GRU"`, `"DS-CA"`, `"NPUNCU"`).
    #[must_use]
    pub fn canonical_label(&self) -> String {
        match self {
            Self::Gru => "GRU".to_owned(),
            Self::Hmb => "HMB".to_owned(),
            Self::Ds(d) => format!("DS-{d}"),
            Self::Poa => "POA".to_owned(),
            Self::Npu => "NPU".to_owned(),
            Self::Ncu => "NCU".to_owned(),
            Self::NpuNcu => "NPUNCU".to_owned(),
            Self::Irb => "IRB".to_owned(),
            Self::Gso => "GSO".to_owned(),
            Self::Mor => "MOR".to_owned(),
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
            Self::Npu => "DUO:0000045",
            Self::Ncu => "DUO:0000046",
            Self::NpuNcu => "DUO:0000018",
            Self::Irb => "DUO:0000021",
            Self::Gso => "DUO:0000016",
            Self::Mor => "DUO:0000024",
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

/// Splits comma/plus/semicolon/whitespace-separated tokens AND dbGaP hyphen-chained modifier
/// suffixes such as `"HMB-IRB-NPU"` or `"DS-CA-IRB-NPU"` into individual [`DuoCode`]s.
fn parse_duo_spec_tokens(spec: &str) -> Result<Vec<DuoCode>, CoreError> {
    let mut codes = Vec::new();
    for raw_tok in spec
        .split([',', '+', ';', ' '])
        .map(str::trim)
        .filter(|t| !t.is_empty())
    {
        let upper = raw_tok.to_ascii_uppercase();
        if let Ok(single) = DuoCode::parse(&upper) {
            // Check if a hyphenated `DS-...` or `GS-...` actually carries trailing dbGaP modifiers
            // like `DS-CA-IRB-NPU` or `HMB-IRB-NPU`.
            if let Some(expanded) = try_expand_dbgap_chain(&upper)? {
                codes.extend(expanded);
            } else {
                codes.push(single);
            }
            continue;
        }
        if let Some(expanded) = try_expand_dbgap_chain(&upper)? {
            codes.extend(expanded);
        } else {
            return Err(CoreError::Codec(format!(
                "unrecognized DUO code token {raw_tok:?}"
            )));
        }
    }
    Ok(codes)
}

fn is_known_suffix_modifier(tok: &str) -> bool {
    matches!(
        tok,
        "NPU" | "NCU" | "NPUNCU" | "IRB" | "GSO" | "MOR" | "COL" | "PUB"
    )
}

fn try_expand_dbgap_chain(upper: &str) -> Result<Option<Vec<DuoCode>>, CoreError> {
    if !upper.contains('-') {
        return Ok(None);
    }
    let parts: Vec<&str> = upper.split('-').collect();
    if parts.len() < 2 {
        return Ok(None);
    }
    // Peel known trailing modifier segments (`-IRB`, `-NPU`, `-NCU`, `-NPUNCU`, `-GSO`, `-MOR`, `-COL`, `-PUB`, `-GS-<reg>`).
    let mut mods = Vec::new();
    let mut end = parts.len();
    while end > 1 {
        let last = parts.get(end - 1).copied().unwrap_or_default();
        if is_known_suffix_modifier(last) {
            mods.push(DuoCode::parse(last)?);
            end -= 1;
        } else if end > 2 && parts.get(end - 2).copied() == Some("GS") && !last.is_empty() {
            mods.push(DuoCode::Gs(last.to_owned()));
            end -= 2;
        } else {
            break;
        }
    }
    if mods.is_empty() {
        return Ok(None);
    }
    let head = parts.get(..end).unwrap_or_default().join("-");
    let primary = DuoCode::parse(&head)?;
    mods.reverse();
    let mut out = Vec::with_capacity(1 + mods.len());
    out.push(primary);
    out.extend(mods);
    Ok(Some(out))
}

/// Consent policy attached to one subject (one primary scope + zero or more mandatory modifiers).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SubjectConsent {
    /// Primary research-use category (`GRU`, `HMB`, `DS-*`, or `POA`).
    pub primary: DuoCode,
    /// Mandatory modifiers (`NPU`, `NCU`, `NPUNCU`, `IRB`, `GSO`, `MOR`, `COL`, `PUB`, `GS-*`).
    pub modifiers: BTreeSet<DuoCode>,
}

impl SubjectConsent {
    /// Parses a DUO / dbGaP consent group string (`"GRU"`, `"HMB-IRB-NPU"`, `"DS-CA-IRB-NPU"`,
    /// `"DS-CA,NPUNCU,IRB"`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] if no valid primary DUO code is present or any token is invalid.
    pub fn parse(spec: &str) -> Result<Self, CoreError> {
        let mut primary: Option<DuoCode> = None;
        let mut modifiers = BTreeSet::new();
        for code in parse_duo_spec_tokens(spec)? {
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
        let consent = Self { primary, modifiers };
        consent.validate()?;
        Ok(consent)
    }

    /// Validates structural invariants (primary must be primary; modifiers must not contain
    /// primary codes or empty qualifiers).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on invalid consent policy structure.
    pub fn validate(&self) -> Result<(), CoreError> {
        if !self.primary.is_primary() {
            return Err(CoreError::Codec(format!(
                "consent primary {:?} is not a primary DUO scope",
                self.primary
            )));
        }
        if let DuoCode::Ds(ref d) = self.primary
            && d.trim().is_empty()
        {
            return Err(CoreError::Codec(
                "empty disease qualifier in DS consent".to_owned(),
            ));
        }
        for m in &self.modifiers {
            if m.is_primary() {
                return Err(CoreError::Codec(format!(
                    "primary DUO code {m:?} is not permitted in modifiers"
                )));
            }
            if let DuoCode::Gs(g) = m
                && g.trim().is_empty()
            {
                return Err(CoreError::Codec(
                    "empty geography qualifier in GS modifier".to_owned(),
                ));
            }
        }
        Ok(())
    }

    /// Evaluates whether `request` is authorized to include this subject (strict fail-closed).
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
                DuoCode::Ncu => request.non_commercial,
                DuoCode::NpuNcu => request.non_profit && request.non_commercial,
                DuoCode::Irb => request.irb_approved,
                DuoCode::Gso => request.genetic_studies_only,
                DuoCode::Mor => request.moratorium_lifted,
                DuoCode::Col => request.collaboration_approved,
                DuoCode::Pub => request.publication_agreed,
                DuoCode::Gs(region) => request
                    .geography
                    .as_deref()
                    .is_some_and(|g| g.eq_ignore_ascii_case(region)),
                // Fail closed on any unexpected/primary code inside modifiers!
                DuoCode::Gru | DuoCode::Hmb | DuoCode::Ds(_) | DuoCode::Poa => false,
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
///
/// All privilege/attestation booleans default strictly to `false` (fail-closed).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[expect(
    clippy::struct_excessive_bools,
    reason = "independent GA4GH DUO modifier attestations"
)]
pub struct AccessRequest {
    /// Caller's verified research purpose.
    pub purpose: ResearchPurpose,
    /// Approved disease codes (e.g. `["CA", "MONDO:0005015"]`) for `DS-*` access.
    #[serde(default)]
    pub disease_codes: BTreeSet<String>,
    /// Caller is a not-for-profit organization (`NPU`, `DUO:0000045`).
    #[serde(default)]
    pub non_profit: bool,
    /// Caller's use is strictly non-commercial (`NCU`, `DUO:0000046`; `NPUNCU` requires both).
    #[serde(default)]
    pub non_commercial: bool,
    /// Caller holds valid IRB / ethics committee approval (`IRB`, `DUO:0000021`).
    #[serde(default)]
    pub irb_approved: bool,
    /// Study is restricted to genetic research (`GSO`, `DUO:0000016`, defaults `false`).
    #[serde(default)]
    pub genetic_studies_only: bool,
    /// Publication moratorium (`MOR`, `DUO:0000024`) has expired or been explicitly waived.
    #[serde(default)]
    pub moratorium_lifted: bool,
    /// Data-generator collaboration approved (`COL`, `DUO:0000020`).
    #[serde(default)]
    pub collaboration_approved: bool,
    /// Caller agrees to make results publicly available (`PUB`, `DUO:0000019`).
    #[serde(default)]
    pub publication_agreed: bool,
    /// Caller's jurisdiction / region code (e.g. `"EU"`, `"DE"`) for `GS-*`.
    #[serde(default)]
    pub geography: Option<String>,
}

impl AccessRequest {
    /// General-research request with zero extra attestations (lowest privilege: `GRU` only).
    #[must_use]
    pub const fn general() -> Self {
        Self {
            purpose: ResearchPurpose::General,
            disease_codes: BTreeSet::new(),
            non_profit: false,
            non_commercial: false,
            irb_approved: false,
            genetic_studies_only: false,
            moratorium_lifted: false,
            collaboration_approved: false,
            publication_agreed: false,
            geography: None,
        }
    }

    /// Parses a DUO/dbGaP claim string (`"HMB-IRB-NPU"`, `"DS-CA,NPUNCU,IRB"`).
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on unrecognized DUO tokens.
    pub fn from_duo_codes(spec: &str) -> Result<Self, CoreError> {
        let mut req = Self::general();
        for code in parse_duo_spec_tokens(spec)? {
            match code {
                DuoCode::Gru => req.purpose = ResearchPurpose::General,
                DuoCode::Hmb => req.purpose = ResearchPurpose::HealthBiomedical,
                DuoCode::Ds(d) => {
                    req.purpose = ResearchPurpose::DiseaseSpecific;
                    req.disease_codes.insert(d);
                }
                DuoCode::Poa => req.purpose = ResearchPurpose::PopulationAncestry,
                DuoCode::Npu => req.non_profit = true,
                DuoCode::Ncu => req.non_commercial = true,
                DuoCode::NpuNcu => {
                    req.non_profit = true;
                    req.non_commercial = true;
                }
                DuoCode::Irb => req.irb_approved = true,
                DuoCode::Gso => req.genetic_studies_only = true,
                DuoCode::Mor => req.moratorium_lifted = true,
                DuoCode::Col => req.collaboration_approved = true,
                DuoCode::Pub => req.publication_agreed = true,
                DuoCode::Gs(g) => req.geography = Some(g),
            }
        }
        Ok(req)
    }

    /// Returns the strict intersection of `self` (verified identity claims) with `requested`
    /// (caller-supplied narrowing filter): can NEVER escalate purpose, add unverified disease
    /// codes, or enable unverified boolean attestations.
    #[must_use]
    pub fn narrow(&self, requested: &Self) -> Self {
        let purpose = match (self.purpose, requested.purpose) {
            (ResearchPurpose::PopulationAncestry, ResearchPurpose::PopulationAncestry) => {
                ResearchPurpose::PopulationAncestry
            }
            (ResearchPurpose::General | ResearchPurpose::PopulationAncestry, _)
            | (_, ResearchPurpose::General | ResearchPurpose::PopulationAncestry) => {
                ResearchPurpose::General
            }
            (ResearchPurpose::HealthBiomedical, _) | (_, ResearchPurpose::HealthBiomedical) => {
                ResearchPurpose::HealthBiomedical
            }
            (ResearchPurpose::DiseaseSpecific, ResearchPurpose::DiseaseSpecific) => {
                ResearchPurpose::DiseaseSpecific
            }
        };
        let disease_codes = self
            .disease_codes
            .iter()
            .filter(|d| {
                requested
                    .disease_codes
                    .iter()
                    .any(|r| r.eq_ignore_ascii_case(d))
            })
            .cloned()
            .collect();
        let geography = match (&self.geography, &requested.geography) {
            (Some(a), Some(b)) if a.eq_ignore_ascii_case(b) => Some(a.clone()),
            _ => None,
        };
        Self {
            purpose,
            disease_codes,
            non_profit: self.non_profit && requested.non_profit,
            non_commercial: self.non_commercial && requested.non_commercial,
            irb_approved: self.irb_approved && requested.irb_approved,
            genetic_studies_only: self.genetic_studies_only && requested.genetic_studies_only,
            moratorium_lifted: self.moratorium_lifted && requested.moratorium_lifted,
            collaboration_approved: self.collaboration_approved && requested.collaboration_approved,
            publication_agreed: self.publication_agreed && requested.publication_agreed,
            geography,
        }
    }
}
