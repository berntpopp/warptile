//! Codec of `samples.json`, the sample table of a store.

use std::borrow::Cow;
use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use warptile_core::{CoreError, SexKaryotype};

use crate::store_meta::SampleEntry;

/// One entry of `samples.json`.
#[derive(Serialize, Deserialize)]
struct StoredSample<'a> {
    #[serde(default, skip_serializing_if = "is_empty")]
    attributes: Option<Cow<'a, BTreeMap<String, String>>>,
    #[serde(default)]
    karyotype: Option<SexKaryotype>,
    #[serde(default)]
    sample_name: Cow<'a, str>,
    subject_id: u64,
}

#[allow(clippy::ref_option)] // The signature that serde asks for.
fn is_empty(attributes: &Option<Cow<'_, BTreeMap<String, String>>>) -> bool {
    attributes.as_ref().is_none_or(|a| a.is_empty())
}

pub(crate) fn encode_samples_json(
    samples: &BTreeMap<u64, SampleEntry>,
) -> Result<String, CoreError> {
    let stored = samples.values().map(|s| StoredSample {
        attributes: Some(Cow::Borrowed(&s.attributes)),
        karyotype: Some(s.karyotype),
        sample_name: Cow::Borrowed(&s.sample_name),
        subject_id: s.subject_id,
    });
    serde_json::to_string_pretty(&stored.collect::<Vec<_>>())
        .map_err(|e| CoreError::Codec(format!("serialize samples.json: {e}")))
}

pub(crate) fn decode_samples_json(text: &str) -> Result<BTreeMap<u64, SampleEntry>, CoreError> {
    let stored: Vec<StoredSample<'_>> = serde_json::from_str(text)
        .map_err(|e| CoreError::Codec(format!("parse samples.json: {e}")))?;
    let samples = stored.into_iter().map(|s| {
        let entry = SampleEntry {
            subject_id: s.subject_id,
            sample_name: s.sample_name.into_owned(),
            karyotype: s.karyotype.unwrap_or(SexKaryotype::Unknown),
            attributes: s.attributes.map(Cow::into_owned).unwrap_or_default(),
        };
        (s.subject_id, entry)
    });
    Ok(samples.collect())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn samples_are_written_and_read_as_before() {
        let text = r#"[
  {
    "attributes": {
      "batch": "a\"b"
    },
    "karyotype": "XX",
    "sample_name": "N\u00e4me",
    "subject_id": 4
  },
  {
    "karyotype": "Unknown",
    "sample_name": "x",
    "subject_id": 9
  }
]"#;
        let samples = decode_samples_json(text).unwrap();
        assert_eq!(samples[&4].sample_name, "N\u{e4}me");
        assert_eq!(samples[&4].attributes["batch"], "a\"b");
        assert_eq!(samples[&4].karyotype, SexKaryotype::XX);
        let written = encode_samples_json(&samples).unwrap();
        assert_eq!(written, text.replace("\\u00e4", "\u{e4}"));
        let short = decode_samples_json(r#"[{"subject_id": 3, "other": 1}]"#).unwrap();
        assert_eq!(short[&3].sample_name, "");
        assert!(decode_samples_json(r#"[{"sample_name": "x"}]"#).is_err());
    }
}
