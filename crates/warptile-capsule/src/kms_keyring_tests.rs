use std::sync::Arc;

use warptile_core::{CoreError, EnvelopeCryptor, GlobalSubjectId, SubjectStripeId};

use super::{CloudKmsSpec, EncryptedStripeKeyring, LocalKmsProvider, stripe_keyring_object_key};

#[test]
fn kms_stripe_keyring_seals_reloads_shreds_and_enforces_monotonicity() {
    let kms = Arc::new(LocalKmsProvider::generate("local://unit-test-kek").unwrap());
    let audit_key = [0x5A_u8; 32];
    let kr = EncryptedStripeKeyring::new_with_audit_key("store-fp-abc", kms.clone(), audit_key);
    let s1 = GlobalSubjectId(42);
    let s2 = GlobalSubjectId(43);

    // Encrypting on an unloaded/uninitialized stripe must fail closed!
    assert!(kr.encrypt_with_aad(s1, b"nope", b"cs1").is_err());
    kr.init_stripe(SubjectStripeId(0)).unwrap();

    let ct1 = kr
        .encrypt_with_aad(s1, b"clinical-payload-1", b"cs1")
        .unwrap();
    let ct2 = kr
        .encrypt_with_aad(s2, b"clinical-payload-2", b"cs2")
        .unwrap();
    assert_eq!(
        kr.decrypt_with_aad(s1, &ct1, b"cs1").unwrap(),
        b"clinical-payload-1"
    );

    let ro = kr.snapshot_readonly().unwrap();
    assert_eq!(
        ro.decrypt_with_aad(s1, &ct1, b"cs1").unwrap(),
        b"clinical-payload-1"
    );
    assert!(ro.encrypt_with_aad(s1, b"x", b"").is_err());

    assert_eq!(
        stripe_keyring_object_key(SubjectStripeId(0)),
        "keys/s00000.wkeyenc"
    );
    let pre_shred_blob = kr.seal_stripe(SubjectStripeId(0)).unwrap();

    let kr2 = EncryptedStripeKeyring::new_with_audit_key("store-fp-abc", kms.clone(), audit_key);
    // Shredding an unloaded stripe must fail instead of fabricating epoch 0.
    assert!(kr2.shred_subject_with_certificate(s1).is_err());

    kr2.load_sealed_stripe(&pre_shred_blob).unwrap();
    assert_eq!(
        kr2.decrypt_with_aad(s2, &ct2, b"cs2").unwrap(),
        b"clinical-payload-2"
    );

    // Persistence failure must leave in-memory keyring untouched and emit no certificate.
    let fail = kr2.shred_subject_and_persist(s1, |_, _| {
        Err(CoreError::Storage("simulated S3 outage".to_owned()))
    });
    assert!(fail.is_err());
    assert!(!kr2.is_shredded(s1));

    // Successful durable persistence commits state and returns HMAC-authenticated certificate.
    let mut persisted_blob = Vec::new();
    let cert = kr2
        .shred_subject_and_persist(s1, |blob, c| {
            assert!(c.verify_mac(&audit_key));
            persisted_blob = blob.to_vec();
            Ok(())
        })
        .unwrap();
    assert!(cert.verify());
    assert!(kr2.verify_shred_certificate(&cert));
    assert!(!cert.verify_mac(&[0x99_u8; 32]));
    assert!(kr2.is_shredded(s1));
    assert!(kr2.decrypt_with_aad(s1, &ct1, b"cs1").is_err());

    // Rollback to pre-shred epoch blob MUST be rejected!
    assert!(kr2.load_sealed_stripe(&pre_shred_blob).is_err());
    // Reloading the persisted post-shred blob at equal epoch succeeds.
    kr2.load_sealed_stripe(&persisted_blob).unwrap();

    // Resurrection (even at a HIGHER epoch) must be rejected!
    let kr_resurrect = EncryptedStripeKeyring::new("store-fp-abc", kms.clone()).unwrap();
    kr_resurrect.load_sealed_stripe(&pre_shred_blob).unwrap();
    kr_resurrect.ensure_subject(GlobalSubjectId(44)).unwrap();
    kr_resurrect.ensure_subject(GlobalSubjectId(45)).unwrap();
    let higher_epoch_active_s1 = kr_resurrect.seal_stripe(SubjectStripeId(0)).unwrap();
    assert!(matches!(
        kr2.load_sealed_stripe(&higher_epoch_active_s1),
        Err(CoreError::CryptoShredded(id)) if id == s1
    ));

    // Divergent blob at the SAME epoch must be rejected!
    let kr_div = EncryptedStripeKeyring::new("store-fp-abc", kms.clone()).unwrap();
    kr_div.load_sealed_stripe(&pre_shred_blob).unwrap();
    kr_div.ensure_subject(GlobalSubjectId(99)).unwrap();
    let same_epoch_div = kr_div.seal_stripe(SubjectStripeId(0)).unwrap();
    assert!(kr2.load_sealed_stripe(&same_epoch_div).is_err());

    // Reserved system subject (GlobalSubjectId(u64::MAX), used by meta_catalog WCSP encryption)
    // must provision, encrypt, seal, reload, and decrypt without stripe_id u32 overflow.
    let sys_subj = GlobalSubjectId(u64::MAX);
    kr_div.init_stripe(super::SYSTEM_KEYRING_STRIPE).unwrap();
    assert_eq!(kr_div.provision_subjects_batch(&[sys_subj]).unwrap(), 1);
    assert_eq!(kr_div.provision_subjects_batch(&[sys_subj]).unwrap(), 0);
    let ct_sys = kr_div
        .encrypt_with_aad(sys_subj, b"wcsp-page-bytes", b"wcsp:s0")
        .unwrap();
    let sealed_sys = kr_div.seal_stripe(super::SYSTEM_KEYRING_STRIPE).unwrap();
    let kr_sys = EncryptedStripeKeyring::new("store-fp-abc", kms).unwrap();
    assert_eq!(
        kr_sys.load_sealed_stripe(&sealed_sys).unwrap(),
        super::SYSTEM_KEYRING_STRIPE
    );
    assert_eq!(
        kr_sys
            .decrypt_with_aad(sys_subj, &ct_sys, b"wcsp:s0")
            .unwrap(),
        b"wcsp-page-bytes"
    );

    assert!(matches!(
        CloudKmsSpec::parse("aws-kms://arn:aws:kms:eu-central-1:123:key/abc").unwrap(),
        CloudKmsSpec::AwsKms { .. }
    ));
}
