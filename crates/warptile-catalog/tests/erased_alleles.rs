//! What is left of an allele once its only carrier is erased, while the file of somebody else has
//! its line without a genotype, at a position that a reference block calls.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

mod durability;

use std::collections::BTreeSet;
use std::path::Path;

use durability::{CHR1, POS, snv, sub, subj};
use warptile_catalog::memwal::decode_segment;
use warptile_catalog::{
    CallsetSubmission, CompactionOptions, EngineConfig, LocusQuery, WarptileEngine,
};
use warptile_core::{
    CallabilityBand, GenotypeCall, GlobalSubjectId, RefBlockAttrs, ReferenceBlockInterval,
    StorageProfile, VariantClass,
};
use warptile_stripe::SuperTile;

/// A callset whose record of the allele has no genotype.
fn uncalled(id: u64, subject: GlobalSubjectId) -> CallsetSubmission {
    let mut out = sub(id, subject);
    let record = out.records.first_mut().unwrap();
    record.gt = GenotypeCall::diploid(None, None, false);
    record.gq = 0;
    out.ref_blocks.push(ReferenceBlockInterval {
        contig: CHR1,
        start_0based: POS - 5,
        end_0based_excl: POS + 10,
        band: CallabilityBand::Band2Medium,
        min_dp: 30,
        min_gq: 50,
        attrs: RefBlockAttrs::default(),
    });
    out
}

/// `(AC, AN)` of the allele, and `AN` of the position.
fn counts(engine: &WarptileEngine) -> (u64, u64, u64) {
    let any = LocusQuery::at(CHR1, POS, VariantClass::Snv);
    let named = engine
        .query_locus_an(&any.clone().with_allele(snv()))
        .unwrap();
    let position = engine.query_locus_an(&any).unwrap();
    (named.ac, named.an.an_non_star, position.an.an_non_star)
}

/// Files of `store` that name the allele.
fn files_naming_it(store: &Path) -> Vec<String> {
    let digest = snv().vrs_digest;
    let mut out = Vec::new();
    for entry in std::fs::read_dir(store).unwrap() {
        let path = entry.unwrap().path();
        if path.is_dir() {
            out.extend(files_naming_it(&path));
            continue;
        }
        let bytes = std::fs::read(&path).unwrap();
        let extension = path.extension().and_then(|e| e.to_str());
        let names_it = match extension {
            Some("wtl") => {
                let tile = SuperTile::decode_wire(&bytes).unwrap();
                tile.allele_index(&snv()).is_some()
            }
            Some("wal") => {
                let entries = decode_segment(&bytes).unwrap();
                format!("{entries:?}").contains(&format!("{:?}", snv().vrs_digest))
            }
            _ => bytes.windows(digest.len()).any(|w| w == digest),
        };
        if names_it {
            out.push(path.display().to_string());
        }
    }
    out
}

async fn compact_all(engine: &mut WarptileEngine) {
    for id in engine.known_stripes() {
        let force = CompactionOptions { force: true };
        engine.compact_stripe(id, force).await.unwrap();
    }
}

#[tokio::test]
async fn others_keep_their_missing_genotype_until_the_allele_is_forgotten() {
    let erased = subj(0, 0);
    let gone = BTreeSet::from([snv()]);
    for profile in [StorageProfile::ClinicalDual, StorageProfile::LocusBcf] {
        let config = EngineConfig {
            storage_profile: profile,
            ..EngineConfig::default()
        };
        let open = |dir: &Path| {
            let (dir, config) = (dir.to_path_buf(), config.clone());
            async move { WarptileEngine::open_local(&dir, config).await.unwrap() }
        };
        for (stripe, compacted, carried) in [
            (0, true, false),
            (0, false, false),
            (1, true, false),
            (1, false, false),
            (0, true, true),
            (1, false, true),
        ] {
            let context = format!("{profile:?} {stripe} {compacted} {carried}");
            let mut others = vec![uncalled(2, subj(stripe, 1))];
            if carried {
                others.push(sub(3, subj(2, 7)));
            }
            // The reference is a store that never held the erased person.
            let dirs = [(); 2].map(|()| tempfile::tempdir().unwrap());
            let mut reference = open(dirs[0].path()).await;
            let mut engine = open(dirs[1].path()).await;
            engine.ingest_callset(sub(1, erased)).await.unwrap();
            for other in others {
                reference.ingest_callset(other.clone()).await.unwrap();
                engine.ingest_callset(other).await.unwrap();
            }
            if compacted {
                compact_all(&mut engine).await;
            }
            let want = counts(&reference);
            let carriers = u64::from(carried);
            let expected = (carriers, 2 * carriers, 2 + 2 * carriers);
            assert_eq!(want, expected, "{context}");
            let before = (carriers + 1, 2 * carriers + 2, 2 * carriers + 4);
            assert_eq!(counts(&engine), before, "{context}");

            engine.shred_and_scrub_subject(erased).await.unwrap();
            assert_eq!(counts(&engine), want, "{context}: erased");
            drop(engine);
            let mut engine = open(dirs[1].path()).await;
            assert_eq!(counts(&engine), want, "{context}: reopened");

            assert!(!files_naming_it(dirs[1].path()).is_empty(), "{context}");
            let forgot = engine.forget_alleles(&gone).await.unwrap();
            assert_eq!(forgot, !carried, "{context}");
            let want = if carried {
                want
            } else {
                compact_all(&mut reference).await;
                assert!(!files_naming_it(dirs[0].path()).is_empty(), "{context}");
                engine.erase_history().await.unwrap();
                assert_eq!(files_naming_it(dirs[1].path()), [""; 0], "{context}");
                // Like any allele that no file has.
                (0, 2, 2)
            };
            assert_eq!(counts(&engine), want, "{context}: forgotten");
            drop(engine);
            let mut engine = open(dirs[1].path()).await;
            assert!(!engine.forget_alleles(&gone).await.unwrap(), "{context}");
            assert_eq!(counts(&engine), want, "{context}: reopened again");
            compact_all(&mut engine).await;
            assert_eq!(counts(&engine), want, "{context}: compacted");
        }
    }
}
