#![allow(clippy::unwrap_used)]

use warptile_capsule::{HeaderTemplateStore, WarpCapsuleReader};
use warptile_core::{AllelePayload, CoordSystemDigest};

use super::*;
use crate::contig::ContigRegistry;
use crate::vcf_ingest::{IngestedCallset, VcfIngestOptions, ingest_vcf_str};

const TEXT: &str = "\
##fileformat=VCFv4.2
##contig=<ID=chr1,length=248956422>
##contig=<ID=chr2,length=242193529>
##contig=<ID=chrM,length=16569>
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End\">
##FILTER=<ID=q10,Description=\"Low\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description=\"GQ\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS
chr1\t100\t.\tA\tG,T\t.\tPASS\t.\tGT:GQ\t1/2:33
chr1\t200\t.\tC\tT\t.\tq10\t.\tGT:GQ\t1/1:0
chr1\t300\t.\tC\tT\t.\tPASS\t.\tGT\t./.
chr1\t400\t.\tC\tT\t.\tPASS\t.\tGT\t0/0
chr1\t500\t.\tCAAA\tC\t.\tPASS\t.\tGT\t0/1
chr2\t1\t.\tG\t<*>\t.\t.\tEND=90\tGT:GQ\t0/0:20
chr2\t91\t.\tG\t<*>\t.\t.\tEND=95\tGT:GQ\t./.:0
";

fn allele(contig: u16, pos: u32, ref_bases: &str, alt: &str) -> AlleleUid {
    let anchor = LocusAnchor::Linear {
        contig: ContigId(contig),
        pos_0based: pos - 1,
        ref_len: u32::try_from(ref_bases.len()).unwrap(),
    };
    let payload = AllelePayload::LinearAlt {
        ref_bases: ref_bases.into(),
        alt_bases: alt.into(),
    };
    let system = CoordSystemDigest::from_descriptor("GRCh38");
    AlleleUid::compute(system, &anchor, &payload)
}

fn callset(mode: CapsuleMode, text: &str) -> IngestedCallset {
    let options = VcfIngestOptions {
        coord_system: CoordSystemDigest::from_descriptor("GRCh38"),
        mode,
        ..VcfIngestOptions::default()
    };
    let (mut headers, mut contigs) = (HeaderTemplateStore::new(), ContigRegistry::grch38_default());
    let all = ingest_vcf_str(text, &options, &mut headers, &mut contigs, None);
    all.unwrap().remove(0)
}

#[test]
fn chosen_alleles_are_looked_up_in_their_contigs_only() {
    let callset = callset(CapsuleMode::LosslessClinical, TEXT);
    let reader = WarpCapsuleReader::open(&callset.capsule_bytes, None).unwrap();
    let stored = StoredCallset::new(reader, None).unwrap();
    let carrier = |dosage, hom, gq, pass| StoredCall::Carrier {
        dosage,
        hom,
        gq,
        pass,
    };
    let asked = [
        (allele(1, 100, "A", "G"), carrier(1, false, Some(33), true)),
        (allele(1, 100, "A", "T"), carrier(1, false, Some(33), true)),
        (allele(1, 100, "A", "C"), StoredCall::NotCarrier),
        (allele(1, 200, "C", "T"), carrier(2, true, Some(0), false)),
        (allele(1, 300, "C", "T"), StoredCall::NoCall),
        (allele(1, 400, "C", "T"), StoredCall::NotCarrier),
        (allele(1, 401, "C", "T"), StoredCall::NotCovered),
        // Inside the deletion.
        (allele(1, 502, "A", "T"), StoredCall::NotCarrier),
    ];
    let (alleles, expected): (Vec<_>, Vec<_>) = asked.into_iter().unzip();
    assert_eq!(stored.calls(&alleles).unwrap(), expected);
    assert_eq!(stored.reader().groups_decoded(), 1, "chr2 is not needed");

    let asked = [
        (allele(2, 90, "G", "T"), StoredCall::NotCarrier),
        (allele(2, 91, "G", "T"), StoredCall::NoCall),
        (allele(2, 96, "G", "T"), StoredCall::NotCovered),
        (allele(3, 96, "G", "T"), StoredCall::NotCovered),
    ];
    let (alleles, expected): (Vec<_>, Vec<_>) = asked.into_iter().unzip();
    assert_eq!(stored.calls(&alleles).unwrap(), expected);
}

/// Facts of `callset` as an ingest derives them, and as its capsule gives them back.
fn facts_twice(callset: IngestedCallset) -> [BTreeSet<warptile_catalog::WindowFact>; 2] {
    let kinds = ContigRegistry::grch38_default().ploidy_kind_map();
    let bytes = callset.capsule_bytes.clone();
    let reader = WarpCapsuleReader::open(&bytes, None).unwrap();
    let stored = StoredCallset::new(reader, None).unwrap();
    let again = stored.submission(&kinds).unwrap();
    let direct = crate::vcf_ingest::into_callset_submission(callset);
    [direct, again].map(|sub| derive_callset_facts(&sub, 10).unwrap())
}

#[test]
fn a_capsule_gives_the_facts_of_its_ingest() {
    let [direct, again] = facts_twice(callset(CapsuleMode::LosslessClinical, TEXT));
    assert!(!direct.is_empty());
    assert_eq!(direct, again);

    // With qualities that the steps of the quantized form hold, only the depth is rounded. Copies of
    // sex chromosomes and single copies are restored from the genotype.
    let sexes = TEXT.replace(":33", ":30").replace("1/1:0", "1:20")
        + "chrX\t100\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0/1:50\n\
           chrX\t200\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t1:50\n\
           chrY\t200\t.\tA\tG\t.\tPASS\t.\tGT:GQ\t0:50\n";
    let [direct, again] = facts_twice(callset(CapsuleMode::QuantizedBiobank, &sexes));
    let is_ploidy = |f: &&warptile_catalog::WindowFact| matches!(f.1, Fact::Ploidy(_));
    assert_eq!(direct.iter().filter(is_ploidy).count(), 4);
    assert_eq!(direct, again);
}

#[test]
fn a_rounded_capsule_without_allele_fractions_is_refused() {
    let text = format!("{TEXT}chrM\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n");
    let callset = callset(CapsuleMode::QuantizedBiobank, &text);
    let reader = WarpCapsuleReader::open(&callset.capsule_bytes, None).unwrap();
    let stored = StoredCallset::new(reader, None).unwrap();
    let kinds = ContigRegistry::grch38_default().ploidy_kind_map();
    let error = stored.submission(&kinds).unwrap_err().to_string();
    assert!(error.contains("mitochondrial"), "{error}");
}

#[test]
fn intervals_give_the_largest_mark() {
    let marks = Intervals::new(vec![
        (0, 100, false),
        (10, 20, true),
        (30, 40, true),
        (30, 31, false),
    ]);
    let at = |pos| marks.at(pos);
    assert_eq!(
        [at(5), at(15), at(20), at(30)],
        [Some(false), Some(true), Some(false), Some(true)]
    );
    assert_eq!([at(99), at(100)], [Some(false), None]);
}
