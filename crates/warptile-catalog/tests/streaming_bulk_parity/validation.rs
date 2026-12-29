use super::*;

#[tokio::test]
async fn streaming_bulk_incremental_over_compacted_and_wal_with_disk_reopen()
-> Result<(), CoreError> {
    let stream_dir = TempDir::new().map_err(|e| CoreError::Storage(e.to_string()))?;
    let seq_dir = TempDir::new().map_err(|e| CoreError::Storage(e.to_string()))?;
    let mut stream = WarptileEngine::open_local(stream_dir.path(), test_cfg()).await?;
    let mut seq = WarptileEngine::open_local(seq_dir.path(), test_cfg()).await?;

    let (mut wave1, mut active_ids) = (Vec::new(), Vec::new());
    for i in 0_u16..20 {
        let cid = CallsetId(u64::from(i) + 1);
        let s = subj(u32::from(i % 2), i);
        wave1.push(make_multi_contig_sub(
            cid,
            s,
            ModalitySlot::SrsWgs,
            usize::from(i),
        ));
        active_ids.push(cid);
    }
    ingest_sequential_and_compact(&mut stream, wave1.clone(), SexKaryotype::XX).await?;
    ingest_sequential_and_compact(&mut seq, wave1, SexKaryotype::XX).await?;
    for i in 20_u16..22 {
        let cid = CallsetId(u64::from(i) + 1);
        let sub = make_multi_contig_sub(cid, subj(0, i), ModalitySlot::SrsWgs, usize::from(i));
        let _ = stream.ingest_callset(sub.clone()).await?;
        let _ = seq.ingest_callset(sub).await?;
        active_ids.push(cid);
    }
    stream.delete_callset(CallsetId(1))?;
    seq.delete_callset(CallsetId(1))?;
    active_ids.retain(|id| *id != CallsetId(1));

    let mut wave2 = Vec::with_capacity(80);
    let mut next_cid = 100_u64;
    let mut push_sub = |s: GlobalSubjectId, slot: ModalitySlot, idx: usize| {
        let cid = CallsetId(next_cid);
        next_cid = next_cid.saturating_add(1);
        wave2.push(make_multi_contig_sub(cid, s, slot, idx));
        active_ids.push(cid);
    };
    for local in 2_u16..12 {
        push_sub(
            subj(u32::from(local % 2), local),
            ModalitySlot::SrsWes,
            usize::from(local) + 50,
        );
    }
    for i in 0_u16..70 {
        push_sub(
            subj(u32::from(i % 3), 100 + i),
            ModalitySlot::SrsWgs,
            usize::from(i) + 100,
        );
    }
    let rep = ingest_streaming_with_chunks(&mut stream, wave2.clone(), SexKaryotype::XX, 2).await?;
    assert_eq!((rep.callset_count, rep.compacted_stripes), (80, 3));
    ingest_sequential_and_compact(&mut seq, wave2, SexKaryotype::XX).await?;

    let stripes = [SubjectStripeId(0), SubjectStripeId(1), SubjectStripeId(2)];
    assert_engines_exact_parity(&stream, &seq, &active_ids, &stripes, "inc vs seq").await?;
    let reopened = WarptileEngine::open_local(stream_dir.path(), test_cfg()).await?;
    assert_engines_exact_parity(&reopened, &seq, &active_ids, &stripes, "reopen vs seq").await?;
    Ok(())
}

#[tokio::test]
async fn streaming_bulk_validation_rejects_errors_cleanly() -> Result<(), CoreError> {
    let mut engine = WarptileEngine::init_in_memory(test_cfg()).await?;
    let empty = engine
        .begin_bulk_window_ingest(std::iter::empty::<MetaTuple>(), SexKaryotype::Unknown)?
        .finish(&mut engine)
        .await?;
    assert_eq!(empty.callset_count, 0);

    let m = |cid, s| {
        (
            CallsetId(cid),
            s,
            ModalitySlot::SrsWgs,
            PartitionKind::GermlineDiploid,
            None,
        )
    };
    let dup =
        engine.begin_bulk_window_ingest([m(1, subj(0, 1)), m(1, subj(0, 2))], SexKaryotype::XX);
    assert!(matches!(dup, Err(CoreError::Storage(_))));
    let _ = engine.shred_subject(subj(0, 9))?;
    let shredded = engine.begin_bulk_window_ingest([m(9, subj(0, 9))], SexKaryotype::XX);
    assert!(matches!(shredded, Err(CoreError::CryptoShredded(_))));
    let missing = engine.begin_bulk_window_ingest([m(2, subj(0, 2))], SexKaryotype::XX)?;
    assert!(matches!(
        missing.finish(&mut engine).await,
        Err(CoreError::Storage(_))
    ));

    let mut sess = engine.begin_bulk_window_ingest([m(3, subj(0, 3))], SexKaryotype::XX)?;
    let foreign = make_multi_contig_sub(CallsetId(99), subj(5, 1), ModalitySlot::SrsWgs, 0);
    let facts: Vec<Fact> = derive_callset_facts(&foreign, 1)?
        .into_iter()
        .map(|(_, f)| f)
        .collect();
    let win = WindowId::from_linear_pos(CHR1, 0).0;
    let bad = BTreeMap::from([((SubjectStripeId(5), win), facts)]);
    assert!(matches!(
        sess.compact_and_upload_window_chunk(&mut engine, bad).await,
        Err(CoreError::Codec(_))
    ));
    Ok(())
}
