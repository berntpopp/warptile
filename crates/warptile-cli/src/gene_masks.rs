//! Which alleles `warptile gene-test` tests together.

use warptile_core::CoreError;

use crate::annotation_layer::{Effect, Impact, LayerHeader, LofConfidence};

/// A named set of effects.
#[derive(Debug, Clone, PartialEq)]
pub struct Mask {
    pub name: String,
    /// Any of these, each of which holds if all its conditions do.
    terms: Vec<Vec<Condition>>,
}

#[derive(Debug, Clone, PartialEq)]
enum Condition {
    Impact(Impact),
    Lof(LofConfidence),
    Consequence(String),
    AtLeast(usize, f32),
    AtMost(usize, f32),
}

/// Limit on a number of the annotation, which alleles without the number pass.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RareIn {
    field: usize,
    limit: f32,
}

fn problem(text: &str, what: &str) -> CoreError {
    CoreError::Codec(format!("{text:?}: {what}"))
}

fn field(header: &LayerHeader, name: &str) -> Result<usize, CoreError> {
    let known = || header.fields.join(", ");
    let position = header.fields.iter().position(|f| f == name);
    position.ok_or_else(|| {
        let known = known();
        problem(
            name,
            &format!("the annotation has no such field, but: {known}"),
        )
    })
}

fn number(text: &str) -> Result<f32, CoreError> {
    let value = text.trim().parse::<f32>().ok().filter(|v| v.is_finite());
    value.ok_or_else(|| problem(text, "not a number"))
}

/// # Errors
/// Returns [`CoreError::Codec`] for a name that cannot be in the table of results.
pub fn check_mask_name(name: &str) -> Result<(), CoreError> {
    if name.is_empty() || name == "ALL" || name.contains(char::is_whitespace) {
        return Err(problem(name, "not usable as the name of a mask"));
    }
    Ok(())
}

/// Splits `NAME=TERM[,TERM...]` and validates the mask name.
///
/// # Errors
/// Returns [`CoreError::Codec`] on malformed specs or unusable mask names.
pub fn split_mask_spec(text: &str) -> Result<(&str, &str), CoreError> {
    let (name, terms) = text
        .split_once('=')
        .filter(|(name, terms)| !name.contains(['>', '<']) && !terms.is_empty())
        .ok_or_else(|| problem(text, "a mask is written as NAME=TERM[,TERM...]"))?;
    check_mask_name(name)?;
    Ok((name, terms))
}

impl Mask {
    /// A mask that all effects pass.
    pub fn everything(name: &str) -> Self {
        Self {
            name: name.to_owned(),
            terms: vec![Vec::new()],
        }
    }

    /// Reads `NAME=TERM[,TERM...]`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed text and on fields and consequences that the
    /// annotation does not have, which are probably misspelt.
    pub fn parse(text: &str, header: &LayerHeader) -> Result<Self, CoreError> {
        let (name, terms) = split_mask_spec(text)?;
        let terms = terms.split(',').map(|term| {
            let conditions = term.split('+').map(|c| Condition::parse(c.trim(), header));
            conditions.collect()
        });
        Ok(Self {
            name: name.to_owned(),
            terms: terms.collect::<Result<_, _>>()?,
        })
    }

    /// Whether an effect passes; `value` gives the numbers of the allele for the gene of the effect, `NaN` if missing.
    pub fn admits(&self, effect: &Effect, value: impl Fn(usize) -> f32) -> bool {
        let holds = |condition: &Condition| match condition {
            Condition::Impact(impact) => effect.impact == *impact,
            Condition::Lof(lof) => effect.lof == *lof,
            Condition::Consequence(term) => effect.terms.split('&').any(|t| t == term),
            // A comparison with NaN is false.
            Condition::AtLeast(field, limit) => value(*field) >= *limit,
            Condition::AtMost(field, limit) => value(*field) <= *limit,
        };
        self.terms.iter().any(|term| term.iter().all(holds))
    }
}

impl Condition {
    fn parse(text: &str, header: &LayerHeader) -> Result<Self, CoreError> {
        if let Some((name, limit)) = text.split_once(">=") {
            return Ok(Self::AtLeast(field(header, name.trim())?, number(limit)?));
        }
        if let Some((name, limit)) = text.split_once("<=") {
            return Ok(Self::AtMost(field(header, name.trim())?, number(limit)?));
        }
        let lof = match text {
            "HC" => Some(LofConfidence::High),
            "LC" => Some(LofConfidence::Low),
            _ => None,
        };
        if let Some(lof) = lof {
            // Without this, the mask would lack all loss-of-function alleles unnoticed.
            if header.effects.iter().all(|e| e.lof == LofConfidence::None) {
                return Err(problem(
                    text,
                    "the annotation has no loss-of-function confidence (LOFTEE); use HIGH instead",
                ));
            }
            return Ok(Self::Lof(lof));
        }
        if let Some(impact) = Impact::parse(text).filter(|i| *i != Impact::Unknown) {
            return Ok(Self::Impact(impact));
        }
        let mut terms = header.effects.iter().flat_map(|e| e.terms.split('&'));
        if text.is_empty() || !terms.any(|t| t == text) {
            return Err(problem(
                text,
                "neither an impact (HIGH, MODERATE, LOW, MODIFIER), a loss-of-function confidence \
                 (HC, LC), FIELD>=NUMBER, FIELD<=NUMBER, nor a consequence in the annotation",
            ));
        }
        Ok(Self::Consequence(text.to_owned()))
    }
}

impl RareIn {
    /// Reads `FIELD=LIMIT`.
    ///
    /// # Errors
    /// Returns [`CoreError::Codec`] on malformed text and unknown fields.
    pub fn parse(text: &str, header: &LayerHeader) -> Result<Self, CoreError> {
        let parts = text.split_once('=');
        let (name, limit) = parts.ok_or_else(|| problem(text, "is not FIELD=LIMIT"))?;
        Ok(Self {
            field: field(header, name)?,
            limit: number(limit)?,
        })
    }

    pub fn admits(&self, value: impl Fn(usize) -> f32) -> bool {
        let value = value(self.field);
        value.is_nan() || value <= self.limit
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    fn header() -> LayerHeader {
        let effect = |terms: &str| Effect {
            terms: terms.to_owned(),
            ..Effect::default()
        };
        LayerHeader {
            effects: vec![
                effect("missense_variant&splice_region_variant"),
                Effect {
                    lof: LofConfidence::High,
                    ..Effect::default()
                },
            ],
            fields: vec!["AF".to_owned(), "CADD".to_owned()],
            ..LayerHeader::default()
        }
    }

    #[test]
    fn terms_are_alternatives_and_plus_joins_conditions() {
        let mask = Mask::parse("m=HC,missense_variant+CADD>=20", &header()).unwrap();
        let effect = |lof, terms: &str| Effect {
            impact: Impact::Moderate,
            lof,
            terms: terms.to_owned(),
        };
        let missense = effect(LofConfidence::None, "intron_variant&missense_variant");
        assert!(mask.admits(&missense, |_| 20.0));
        assert!(!mask.admits(&missense, |_| 19.9));
        assert!(!mask.admits(&missense, |_| f32::NAN));
        assert!(mask.admits(&effect(LofConfidence::High, "stop_gained"), |_| f32::NAN));
        assert!(!mask.admits(&effect(LofConfidence::Low, "missense"), |_| 30.0));
        let mask = Mask::parse("m=MODERATE+AF<=0.1", &header()).unwrap();
        assert!(mask.admits(&missense, |f| if f == 0 { 0.1 } else { 9.0 }));
        assert!(!mask.admits(&missense, |_| f32::NAN));
    }

    #[test]
    fn misspelt_masks_are_refused() {
        for text in [
            "HIGH",
            "=HIGH",
            "m=",
            "ALL=HIGH",
            "m=high",
            "m=HIGH,",
            "m=REVEL>=1",
            "m=CADD>=x",
            "m=stop_gained",
            "CADD>=20",
        ] {
            assert!(Mask::parse(text, &header()).is_err(), "{text}");
        }
        let mut without_loftee = header();
        without_loftee.effects.truncate(1);
        assert!(Mask::parse("m=HIGH,HC", &without_loftee).is_err());
    }

    #[test]
    fn alleles_without_a_population_frequency_are_rare() {
        let rare = RareIn::parse("AF=0.001", &header()).unwrap();
        assert!(rare.admits(|_| f32::NAN));
        assert!(rare.admits(|_| 0.001));
        assert!(!rare.admits(|_| 0.002));
        assert!(RareIn::parse("AF", &header()).is_err());
        assert!(RareIn::parse("X=1", &header()).is_err());
    }
}
