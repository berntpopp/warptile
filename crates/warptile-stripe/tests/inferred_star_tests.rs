//! An explicit genotype in any modality beats a `*` inferred from an upstream deletion.

use warptile_codec::RoaringBitmap as Bitmap;
use warptile_core::{
    AlleleUid, AssayScope, CallabilityBand, ContigId, CoordSystemDigest, LocalSubjectId,
    ModalitySlot, PrecedenceOrder, SubjectStripeId, SuperTileId, VariantClass, WindowId,
};
use warptile_stripe::{
    BandInterval, CallabilityPlane, CascadeConfig, CascadeCounts, LocusQuery, ModalitySection,
    SitePlane, SpanningDeletionBuilder, StarEntry, SuperTile, SuperTileBuilder, SuperTileView,
    evaluate_stripe_cascade_counts,
};

type TestResult = Result<(), Box<dyn std::error::Error>>;

const WIN: WindowId = WindowId {
    contig: ContigId(1),
    window_idx: 0,
};
const SITE: u32 = 105;
const UID: AlleleUid = AlleleUid {
    coord_system: CoordSystemDigest([1; 24]),
    anchor_sort_key: [2; 16],
    vrs_digest: [3; 24],
};

fn called(
    subjects: &[(u16, CallabilityBand)],
) -> Result<CallabilityPlane, warptile_core::CoreError> {
    let active = subjects.iter().map(|&(s, _)| u32::from(s)).collect();
    let intervals: Vec<BandInterval> = subjects
        .iter()
        .map(|&(s, band)| BandInterval {
            local: LocalSubjectId(s),
            start_0based: SITE,
            end_0based_excl: SITE + 1,
            band,
        })
        .collect();
    CallabilityPlane::build(WIN, &active, &intervals)
}

/// All short-read subjects but 5 carry an inferred `*` at the site:
///
/// | id | explicit genotype                     | AC | AN | `*` |
/// |----|---------------------------------------|----|----|-----|
/// | 0  | 1/1                                   | 2  | 2  | 0   |
/// | 1  | 0/0                                   | 0  | 2  | 0   |
/// | 2  | none, one inferred `*`                | 0  | 2  | 1   |
/// | 3  | 0/1 in the exome only (lower ranked)  | 1  | 2  | 0   |
/// | 4  | 0/0 of low quality                    | 0  | 2  | 0   |
/// | 5  | explicit */*                          | 0  | 2  | 2   |
fn tile() -> Result<SuperTile, Box<dyn std::error::Error>> {
    use CallabilityBand::{Band0Uncallable, Band1Low, Band3HighPass};
    let mut builder = SuperTileBuilder::new(SuperTileId {
        window: WIN,
        stripe_group: 0,
    });
    let idx = builder.add_allele(UID, SITE)?;
    let site = |het: &[u32], hom: &[u32]| {
        let (het, hom) = (Bitmap::of(het), Bitmap::of(hom));
        let all = het.or(&hom);
        let gq = vec![15; usize::try_from(all.cardinality()).unwrap_or(0)];
        SitePlane::new(idx, all.clone(), hom, Bitmap::new(), all, gq)
    };
    let mut stars = SpanningDeletionBuilder::new(WIN);
    for s in 0..5 {
        stars.add_offsets(LocalSubjectId(s), 100, 120, false)?;
    }
    let wgs = [
        (0, Band3HighPass),
        (1, Band3HighPass),
        (2, Band0Uncallable),
        (3, Band0Uncallable),
        (4, Band1Low),
        (5, Band0Uncallable),
    ];
    let mut section = ModalitySection::new(SubjectStripeId(0), ModalitySlot::SrsWgs, called(&wgs)?)
        .with_spanning_deletions(stars.build()?);
    section.sites.push(site(&[], &[0])?);
    section.stars.push(StarEntry {
        pos_0based: SITE,
        star_het: Bitmap::new(),
        star_hom: Bitmap::of(&[5]),
    });
    builder.add_section(section, &AssayScope::FullGenome)?;
    let mut exome = ModalitySection::new(
        SubjectStripeId(0),
        ModalitySlot::SrsWes,
        called(&[(3, Band3HighPass)])?,
    );
    exome.sites.push(site(&[3], &[])?);
    builder.add_section(exome, &AssayScope::FullGenome)?;
    Ok(builder.build()?)
}

/// `[AC, AN, STAR_AC, callable subjects]` per quality floor. Subject 4 leaves the count once its
/// quality fails; it never turns into a `*`.
const EXPECTED: [(CallabilityBand, [u64; 4]); 2] = [
    (CallabilityBand::Band1Low, [3, 12, 3, 6]),
    (CallabilityBand::Band2Medium, [3, 10, 3, 5]),
];

const fn query(min_band: CallabilityBand) -> LocusQuery<'static> {
    LocusQuery {
        stripe: SubjectStripeId(0),
        allele_uid: UID,
        min_band,
        active_mask: None,
    }
}

const fn summary(c: &CascadeCounts) -> [u64; 4] {
    [c.ac, c.an_total_with_star, c.star_ac, c.callable_subjects]
}

fn config() -> CascadeConfig {
    CascadeConfig::autosomal(PrecedenceOrder::default_for_class(VariantClass::Snv), SITE)
}

#[test]
fn tile_and_view_kernels_prefer_explicit_genotypes() -> TestResult {
    let tile = tile()?;
    let wire = tile.encode_wire()?;
    let view = SuperTileView::open(wire.as_slice())?;
    let config = config();
    for (min_band, expected) in EXPECTED {
        let query = query(min_band);
        assert_eq!(
            summary(&tile.query_locus_counts(&query, &config)?),
            expected
        );
        assert_eq!(
            summary(&view.query_locus_counts(&query, &config)?),
            expected
        );
    }
    Ok(())
}

#[test]
fn full_view_result_prefers_explicit_genotypes() -> TestResult {
    let wire = tile()?.encode_wire()?;
    let view = SuperTileView::open(wire.as_slice())?;
    let full = view.query_locus_an(&query(CallabilityBand::Band1Low), &config())?;
    assert_eq!([full.ac, full.an_total_with_star, full.star_ac], [3, 12, 3]);
    Ok(())
}

#[test]
fn cascade_inputs_prefer_explicit_genotypes() -> TestResult {
    let tile = tile()?;
    for (min_band, expected) in EXPECTED {
        let mut inputs = Vec::new();
        for section in tile.sections() {
            inputs.push(section.inputs_at(0, SITE, min_band)?);
        }
        assert_eq!(
            summary(&evaluate_stripe_cascade_counts(&config(), &inputs)?),
            expected
        );
    }
    Ok(())
}
