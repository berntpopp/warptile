//! The answer of `warptile query --mode carriers`. A common allele of a large cohort has many
//! millions of carriers, so it is written while it is formatted.

use std::io::{BufWriter, ErrorKind, Write};

use serde::{Serialize, Serializer};
use serde_json::{Value, json};
use warptile_catalog::CarrierCall;
use warptile_core::{AlleleUid, CoreError, GlobalSubjectId, ModalitySlot};

use warptile_io::encode_uid_hex;

// Fields are in alphabetical order, like those of all other answers.

#[derive(Serialize)]
struct Answer<'a> {
    contig: &'a str,
    mode: &'static str,
    pos_0based: u32,
    range_bytes_fetched: u64,
    range_requests: u64,
    results: Vec<OfAllele<'a>>,
}

#[derive(Serialize)]
struct OfAllele<'a> {
    allele_uid: String,
    carrier_count: usize,
    #[serde(serialize_with = "one_by_one")]
    carriers: &'a [CarrierCall],
}

#[derive(Serialize)]
struct Carrier {
    dosage: u8,
    gq: u8,
    hom: bool,
    modality: ModalitySlot,
    pass: bool,
    phased: bool,
    ploidy: u8,
    star_dosage: u8,
    subject: GlobalSubjectId,
}

fn one_by_one<S: Serializer>(carriers: &&[CarrierCall], to: S) -> Result<S::Ok, S::Error> {
    to.collect_seq(carriers.iter().map(|c| Carrier {
        dosage: c.dosage,
        gq: c.gq,
        hom: c.hom,
        modality: c.modality,
        pass: c.pass,
        phased: c.phased,
        ploidy: c.ploidy,
        star_dosage: c.star_dosage,
        subject: c.subject,
    }))
}

/// Writes the carriers of the alleles at `pos` of `contig` to `out`, with the numbers of ranges and
/// bytes that were read for them. Returns the answer without the list of carriers.
///
/// # Errors
/// Returns [`CoreError::Storage`] on write errors, unless the reader has stopped early.
pub fn write(
    out: impl Write,
    (contig, pos): (&str, u32),
    found: &[(AlleleUid, Vec<CarrierCall>)],
    (range_requests, range_bytes_fetched): (u64, u64),
) -> Result<Value, CoreError> {
    let results = found.iter().map(|(uid, carriers)| OfAllele {
        allele_uid: encode_uid_hex(uid),
        carrier_count: carriers.len(),
        carriers,
    });
    let answer = Answer {
        contig,
        mode: "carriers",
        pos_0based: pos,
        range_bytes_fetched,
        range_requests,
        results: results.collect(),
    };
    let mut out = BufWriter::with_capacity(1 << 16, out);
    let written = serde_json::to_writer_pretty(&mut out, &answer).map_err(std::io::Error::from);
    let written = written.and_then(|()| out.write_all(b"\n"));
    match written.and_then(|()| out.flush()) {
        Err(e) if e.kind() != ErrorKind::BrokenPipe => {
            return Err(CoreError::Storage(format!("write the carriers: {e}")));
        }
        _ => {}
    }
    let counts = answer.results.iter();
    let counts =
        counts.map(|r| json!({ "allele_uid": r.allele_uid, "carrier_count": r.carrier_count }));
    Ok(json!({
        "mode": answer.mode,
        "contig": contig,
        "pos_0based": pos,
        "results": counts.collect::<Vec<_>>(),
        "range_requests": range_requests,
        "range_bytes_fetched": range_bytes_fetched,
    }))
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]

    use super::*;

    #[test]
    fn the_text_is_that_of_the_whole_value() {
        let uid = AlleleUid::from_bytes([0; AlleleUid::WIRE_LEN]).unwrap();
        let call = |subject, dosage| CarrierCall {
            subject: GlobalSubjectId(subject),
            modality: ModalitySlot::ALL.into_iter().next().unwrap(),
            dosage,
            hom: dosage == 2,
            phased: false,
            pass: true,
            gq: 40,
            ploidy: 2,
            star_dosage: 0,
        };
        let found = [(uid, vec![call(1, 1), call(1 << 40, 2)]), (uid, Vec::new())];
        let mut text = Vec::new();
        write(&mut text, ("chr1", 9), &found, (3, 4)).unwrap();
        let results = found.iter().map(|(uid, carriers)| {
            json!({
                "allele_uid": encode_uid_hex(uid),
                "carrier_count": carriers.len(),
                "carriers": carriers,
            })
        });
        let value = json!({
            "mode": "carriers",
            "contig": "chr1",
            "pos_0based": 9,
            "results": results.collect::<Vec<_>>(),
            "range_requests": 3,
            "range_bytes_fetched": 4,
        });
        let expected = serde_json::to_string_pretty(&value).unwrap() + "\n";
        assert_eq!(String::from_utf8(text).unwrap(), expected);
    }
}
