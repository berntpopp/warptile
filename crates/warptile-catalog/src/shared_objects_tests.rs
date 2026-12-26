use object_store::memory::InMemory;

use super::*;

#[tokio::test]
async fn an_object_is_replaced_only_from_its_latest_version() {
    let objects = SharedObjects::new(Arc::new(InMemory::new()));
    assert!(objects.read("HEAD").await.unwrap().is_none());
    let first = objects.swap("HEAD", None, b"1".to_vec()).await.unwrap();
    assert!(first.is_some());
    let again = objects.swap("HEAD", None, b"2".to_vec()).await.unwrap();
    assert!(again.is_none());
    let second = objects.swap("HEAD", first.as_ref(), b"2".to_vec()).await;
    assert!(second.unwrap().is_some());
    let outdated = objects.swap("HEAD", first.as_ref(), b"3".to_vec()).await;
    assert!(outdated.unwrap().is_none());
    let (bytes, _) = objects.read("HEAD").await.unwrap().unwrap();
    assert_eq!(bytes.as_ref(), b"2");
}

#[tokio::test]
async fn parts_are_verified_listed_and_removed() {
    let store = Arc::new(InMemory::new());
    let objects = SharedObjects::new(store.clone());
    let digest = sha256_hex(b"content");
    let part = (digest.clone(), Bytes::from_static(b"content"));
    objects.put_parts(vec![part]).await.unwrap();
    let read = objects.read_part(&digest).await.unwrap().unwrap();
    assert_eq!(read.as_ref(), b"content");
    assert_eq!(objects.parts().await.unwrap(), [(digest.clone(), 7)].into());

    let path = SharedObjects::part(&digest);
    store.put(&path, PutPayload::from("other")).await.unwrap();
    assert!(objects.read_part(&digest).await.is_err());
    let gone = objects.remove_parts([digest.clone()]).await.unwrap();
    assert_eq!(gone, 1);
    assert!(objects.read_part(&digest).await.unwrap().is_none());
}
