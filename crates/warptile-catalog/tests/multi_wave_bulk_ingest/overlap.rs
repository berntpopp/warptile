use super::*;

#[tokio::test]
async fn overlapping_subject_chunks_in_same_session_fallback_cleanly() -> Result<(), CoreError> {
    let mut split = WarptileEngine::init_in_memory(test_cfg()).await?;
    let mut mono = WarptileEngine::init_in_memory(test_cfg()).await?;

    let sub = make_sub(CallsetId(1), subj(0, 0), ModalitySlot::SrsWgs, 0);
    let min_dp = split.current_snapshot().policy.min_dp;
    let all_facts = derive_callset_facts(&sub, min_dp)?;
    let (mut first_half, mut second_half) = (BTreeMap::new(), BTreeMap::new());
    for (idx, (win, fact)) in all_facts.into_iter().enumerate() {
        let target = if idx % 2 == 0 {
            &mut first_half
        } else {
            &mut second_half
        };
        target
            .entry((SubjectStripeId(0), win))
            .or_insert_with(Vec::new)
            .push(fact);
    }

    let mut session = split.begin_bulk_window_ingest([meta_tuple(&sub)], SexKaryotype::XX)?;
    session.enable_wave_spool(None);
    let _ = session
        .compact_and_upload_window_chunk(&mut split, first_half)
        .await?;
    let _ = session
        .compact_and_upload_window_chunk(&mut split, second_half)
        .await?;
    let _ = session
        .finish_with_capsules(
            &mut split,
            [(sub.callset_id, sub.subject, sub.capsule_bytes.clone())],
        )
        .await?;
    let _ = mono
        .ingest_bulk_and_compact(vec![sub], SexKaryotype::XX)
        .await?;

    assert_exact_parity(
        &split,
        &mono,
        &[CallsetId(1)],
        &[SubjectStripeId(0)],
        "overlap fallback",
    )
    .await
}
