//! Requests against a server in the same process.

#![allow(clippy::unwrap_used)]

use std::io::{Read as _, Write as _};

use object_store::ObjectStoreExt as _;

use super::*;

#[tokio::test]
async fn a_conditional_write_is_repeated_after_a_conflict_in_progress() {
    let server = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let endpoint = format!("http://{}", server.local_addr().unwrap());
    let answers = std::thread::spawn(move || {
        for status in ["409 Conflict", "200 OK"] {
            let (mut stream, _) = server.accept().unwrap();
            let (mut request, mut buf) = (Vec::new(), [0; 4096]);
            while !request.ends_with(b"payload") {
                let n = stream.read(&mut buf).unwrap();
                assert_ne!(n, 0);
                request.extend(buf.iter().take(n));
            }
            let head = format!("HTTP/1.1 {status}\r\n");
            let rest = "Content-Length: 0\r\nConnection: close\r\n\r\n";
            stream.write_all((head + rest).as_bytes()).unwrap();
        }
    });
    let store = S3ObjectStore::new(S3StoreConfig {
        bucket: "b".to_owned(),
        endpoint: Some(endpoint),
        region: "us-east-1".to_owned(),
        allow_http: true,
        access_key_id: None,
        secret_access_key: None,
        session_token: None,
    })
    .unwrap();
    let options = PutOptions::from(PutMode::Create);
    let path = ObjPath::from("k");
    let written = store.put_opts(&path, "payload".into(), options);
    written.await.unwrap();
    answers.join().unwrap();
}

fn store_at(server: &std::net::TcpListener) -> S3ObjectStore {
    let config = S3StoreConfig {
        bucket: "b".to_owned(),
        endpoint: Some(format!("http://{}", server.local_addr().unwrap())),
        region: "us-east-1".to_owned(),
        allow_http: true,
        access_key_id: None,
        secret_access_key: None,
        session_token: None,
    };
    let limits = IdleLimits {
        answer: Duration::from_millis(1500),
        upload: Duration::from_millis(1500),
    };
    S3ObjectStore::with_limits(config, limits).unwrap()
}

#[tokio::test]
async fn a_large_object_may_take_longer_than_the_idle_limit() {
    const STEP: Duration = Duration::from_millis(200);
    // What the system has taken of an upload does not count as progress, so it must be little.
    let socket = tokio::net::TcpSocket::new_v4().unwrap();
    socket.set_recv_buffer_size(64 << 10).unwrap();
    socket.bind("127.0.0.1:0".parse().unwrap()).unwrap();
    let server = socket.listen(8).unwrap().into_std().unwrap();
    server.set_nonblocking(false).unwrap();
    let store = store_at(&server);
    let sent = 32 << 20;
    let answers = std::thread::spawn(move || {
        let (mut stream, _) = server.accept().unwrap();
        let (mut body, mut buf) = (None, vec![0; 1 << 20]);
        let mut head = Vec::new();
        while body.is_none_or(|n| n < sent) {
            let n = stream.read(&mut buf).unwrap();
            assert_ne!(n, 0);
            if let Some(body) = &mut body {
                *body += n;
                std::thread::sleep(STEP * u32::try_from(n).unwrap() / (2 << 20));
            } else {
                head.extend(buf.iter().take(n));
                let end = head.windows(4).position(|w| w == b"\r\n\r\n");
                body = end.map(|end| head.len() - end - 4);
            }
        }
        let head = String::from_utf8_lossy(&head).to_lowercase();
        assert!(head.starts_with("put "));
        assert!(head.contains(&format!("content-length: {sent}\r\n")));
        let end = "Content-Length: 0\r\nConnection: close\r\n\r\n";
        write!(stream, "HTTP/1.1 200 OK\r\n{end}").unwrap();

        let (mut stream, _) = server.accept().unwrap();
        assert_ne!(stream.read(&mut buf).unwrap(), 0);
        assert!(buf.starts_with(b"GET "));
        write!(
            stream,
            "HTTP/1.1 200 OK\r\nContent-Length: 10\r\nLast-Modified: Fri, 01 Jan 2027 00:00:00 GMT\r\n\r\n"
        )
        .unwrap();
        for _ in 0..10 {
            std::thread::sleep(STEP);
            stream.write_all(b"x").unwrap();
        }
    });
    let path = ObjPath::from("k");
    let payload = PutPayload::from(vec![7; sent]);
    store.put(&path, payload).await.unwrap();
    let read = store.get(&path).await.unwrap().bytes().await.unwrap();
    assert_eq!(read.as_ref(), b"xxxxxxxxxx");
    answers.join().unwrap();
}

#[tokio::test]
async fn a_server_that_does_not_answer_is_given_up() {
    let server = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
    let store = store_at(&server);
    let path = ObjPath::from("k");
    let error = store.put(&path, "payload".into()).await.unwrap_err();
    assert!(error.to_string().contains("no progress"), "{error}");
    store.get(&path).await.unwrap_err();
}
