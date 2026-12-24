//! Contract 2: `GQ`, `DP`, and `AD` missing in the source stay missing through a capsule, and
//! reference blocks keep their called ploidy and evidence scope.
#![allow(clippy::unwrap_used, clippy::indexing_slicing)]

mod common;

use common::{basic_record, empty_capsule};
use warptile_capsule::{CapsuleMode, WarpCapsuleReader, WarpCapsuleWriter};
use warptile_core::{
    CallabilityBand, ContigId, GenotypeCall, MissingQuality, OneCopy, PloidyException,
    RefBlockAttrs, ReferenceBlockInterval,
};

fn block(start: u32, attrs: RefBlockAttrs) -> ReferenceBlockInterval {
    ReferenceBlockInterval {
        contig: ContigId(1),
        start_0based: start,
        end_0based_excl: start + 10,
        band: CallabilityBand::Band3HighPass,
        min_dp: 0,
        min_gq: 0,
        attrs,
    }
}

#[test]
fn missing_quality_and_block_attributes_survive_both_modes() {
    let mut data = empty_capsule(CapsuleMode::LosslessClinical);
    let het = || GenotypeCall::diploid(Some(0), Some(1), false);
    let flags = [
        MissingQuality::empty(),
        MissingQuality::GQ,
        MissingQuality::DP,
        MissingQuality::GQ | MissingQuality::DP,
    ];
    for (i, missing) in (0_u32..).zip(flags) {
        let mut rec = basic_record(1, 100 + i, b"A", b"C", het());
        rec.gq = 0;
        rec.dp = 0;
        rec.alt_depth = None;
        rec.missing = missing;
        data.records.push(rec);
    }
    let all_attrs = [
        RefBlockAttrs::default(),
        RefBlockAttrs {
            phased: false,
            called_first: false,
            missing: MissingQuality::GQ | MissingQuality::DP,
            ploidy: Some(PloidyException::Haploid),
            sites_only: true,
            listed: true,
            one_copy: OneCopy::Half,
        },
        RefBlockAttrs {
            phased: false,
            called_first: false,
            missing: MissingQuality::DP,
            ploidy: Some(PloidyException::ZeroCopy),
            sites_only: false,
            listed: false,
            one_copy: OneCopy::Haploid,
        },
    ];
    for (i, attrs) in (0_u32..).zip(all_attrs) {
        data.ref_blocks.push(block(1_000 + i * 20, attrs));
    }
    for mode in [CapsuleMode::LosslessClinical, CapsuleMode::QuantizedBiobank] {
        data.mode = mode;
        let bytes = WarpCapsuleWriter::write(&data, None).unwrap();
        let back = WarpCapsuleReader::open(&bytes, None)
            .unwrap()
            .read_contig(ContigId(1))
            .unwrap();
        let got: Vec<_> = back.records.iter().map(|r| r.missing).collect();
        assert_eq!(got, flags, "{mode:?}");
        assert_eq!(back.records[0].gq_opt(), Some(0), "{mode:?}");
        assert_eq!(back.records[1].gq_opt(), None, "{mode:?}");
        assert!(
            back.records.iter().all(|r| r.alt_depth.is_none()),
            "{mode:?}"
        );
        let got: Vec<_> = back.ref_blocks.iter().map(|b| b.attrs).collect();
        assert_eq!(got, all_attrs, "{mode:?}");
    }
}
