use super::{
    compute_sigv4_authorization, encode_canonical_query, parse_content_range,
    parse_http_last_modified, parse_list_v2_xml, sha256_hex, sigv4_uri_encode,
    verify_bounded_content_range,
};

#[test]
fn sigv4_rfc3986_encoding_and_canonical_query_match_aws_spec() {
    assert_eq!(sigv4_uri_encode("data/wal", true), "data%2Fwal");
    assert_eq!(
        sigv4_uri_encode("/bucket/a+b=c:d@e", false),
        "/bucket/a%2Bb%3Dc%3Ad%40e"
    );
    let q = encode_canonical_query(&[("prefix", "data/wal"), ("list-type", "2")]);
    assert_eq!(q, "list-type=2&prefix=data%2Fwal");

    // AWS SigV4 official S3 GetBucket (List Objects) test vector:
    // https://docs.aws.amazon.com/AmazonS3/latest/API/sig-v4-header-based-auth.html
    let empty_hash = sha256_hex(b"");
    assert_eq!(
        empty_hash,
        "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855"
    );
    let auth = compute_sigv4_authorization(
        "GET",
        "/",
        &encode_canonical_query(&[("max-keys", "2"), ("prefix", "J")]),
        "examplebucket.s3.amazonaws.com",
        &empty_hash,
        "20130524T000000Z",
        "20130524",
        "us-east-1",
        "AKIAIOSFODNN7EXAMPLE",
        "wJalrXUtnFEMI/K7MDENG/bPxRfiCYEXAMPLEKEY",
        None,
        &[],
    );
    assert_eq!(
        auth,
        "AWS4-HMAC-SHA256 Credential=AKIAIOSFODNN7EXAMPLE/20130524/us-east-1/s3/aws4_request, SignedHeaders=host;x-amz-content-sha256;x-amz-date, Signature=34b48302e7b5fa45bde8084f4b7868a86f0a534bc59db6670ed5711ef69dc6f7"
    );
}

#[test]
fn parses_valid_list_v2_xml_and_rejects_malformed_or_missing_timestamps() {
    let xml = r"<ListBucketResult><IsTruncated>true</IsTruncated><NextContinuationToken>tok+1==</NextContinuationToken><Contents><Key>stage/b1/w0.json</Key><LastModified>2026-04-01T12:34:56.000Z</LastModified><ETag>&quot;abc&quot;</ETag><Size>42</Size></Contents><CommonPrefixes><Prefix>stage/b1/sub/</Prefix></CommonPrefixes></ListBucketResult>";
    let page = parse_list_v2_xml(xml).unwrap();
    assert!(page.is_truncated);
    assert_eq!(page.next_continuation_token.as_deref(), Some("tok+1=="));
    assert_eq!(page.objects.len(), 1);
    assert_eq!(page.objects[0].size, 42);
    assert_eq!(page.objects[0].last_modified.timestamp(), 1_775_046_896);
    assert_eq!(page.common_prefixes.len(), 1);

    assert!(parse_list_v2_xml("<Error>Denied</Error>").is_err());
    assert!(
        parse_list_v2_xml(
            "<ListBucketResult><Contents><Key>a</Key><Size>1</Size></Contents></ListBucketResult>"
        )
        .is_err()
    );
}

#[test]
fn parses_content_range_and_http_last_modified() {
    let cr = parse_content_range("bytes 10-19/100").unwrap();
    assert_eq!(cr.total_size, 100);
    verify_bounded_content_range(cr, &(10..20), 10).unwrap();
    assert!(verify_bounded_content_range(cr, &(10..20), 9).is_err());
    assert!(verify_bounded_content_range(cr, &(0..10), 10).is_err());

    let lm = parse_http_last_modified("Wed, 01 Apr 2026 12:34:56 GMT").unwrap();
    assert_eq!(lm.timestamp(), 1_775_046_896);
    assert!(parse_http_last_modified("not-a-date").is_err());
}
