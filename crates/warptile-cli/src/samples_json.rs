//! Decoder of `samples.json` as written before the samples were divided, see
//! [`crate::sample_table`].

use std::borrow::Cow;
use std::collections::BTreeMap;

use serde::Deserialize;
use warptile_core::{CoreError, SexKaryotype};

/// One entry of `samples.json`.
#[derive(Deserialize)]
struct StoredSample<'a> {
    #[serde(default)]
    attributes: Option<Cow<'a, BTreeMap<String, String>>>,
    #[serde(default)]
    karyotype: Option<SexKaryotype>,
    #[serde(default)]
    sample_name: Cow<'a, str>,
    subject_id: u64,
}

/// A sample as in the file.
#[derive(Debug)]
pub(crate) struct OldSample {
    pub(crate) subject_id: u64,
    pub(crate) name: String,
    pub(crate) karyotype: SexKaryotype,
    pub(crate) attributes: BTreeMap<String, String>,
}

/// Reads all samples.
pub(crate) fn decode_samples_json(text: &str) -> Result<Vec<OldSample>, CoreError> {
    let stored: Vec<StoredSample<'_>> = serde_json::from_str(text)
        .map_err(|e| CoreError::Codec(format!("parse samples.json: {e}")))?;
    let samples = stored.into_iter().map(|s| OldSample {
        subject_id: s.subject_id,
        name: s.sample_name.into_owned(),
        karyotype: s.karyotype.unwrap_or(SexKaryotype::Unknown),
        attributes: s.attributes.map(Cow::into_owned).unwrap_or_default(),
    });
    Ok(samples.collect())
}

#[cfg(test)]
#[allow(clippy::unwrap_used, clippy::indexing_slicing)]
mod tests {
    use super::*;

    #[test]
    fn samples_are_read_as_before() {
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
        assert_eq!(samples[0].name, "N\u{e4}me");
        assert_eq!(samples[0].attributes["batch"], "a\"b");
        assert_eq!(samples[0].karyotype, SexKaryotype::XX);
        let short = decode_samples_json(r#"[{"subject_id": 3, "other": 1}]"#).unwrap();
        assert_eq!((short[0].subject_id, &*short[0].name), (3, ""));
        assert!(decode_samples_json(r#"[{"sample_name": "x"}]"#).is_err());
    }
}
