use super::*;

#[test]
fn url_helpers() {
    assert!(is_url("http://example.com/a.bam"));
    assert!(is_url("https://example.com/a.bam?sig=1"));
    assert!(is_url("s3://bucket/dir/a.bam"));
    assert!(is_url("gs://bucket/dir/a.bam"));
    assert!(is_url("htsget://example.com/reads/a?format=BAM"));
    assert!(!is_url("file:///tmp/a.bam"));
    assert!(!is_url("C:\\data\\a.bam"));
    assert!(!is_url("/data/a.bam"));
    assert!(!is_url("-"));

    assert_eq!(append_ext("https://h/a.bam", ".bai"), "https://h/a.bam.bai");
    assert_eq!(
        append_ext("https://h/a.bam?x=1", ".bai"),
        "https://h/a.bam.bai?x=1"
    );
    assert_eq!(
        replace_ext("https://h/dir/a.bam", ".bai").as_deref(),
        Some("https://h/dir/a.bai")
    );
    assert_eq!(
        replace_ext("https://h/dir/a.bam?x=1", ".csi").as_deref(),
        Some("https://h/dir/a.csi?x=1")
    );
    assert_eq!(replace_ext("https://h/noext", ".bai"), None);

    assert_eq!(parse_content_range_total("bytes 0-99/1234"), Some(1234));
    assert_eq!(parse_content_range_total("bytes */0"), Some(0));
    assert_eq!(parse_content_range_total("bytes 0-9/*"), None);
}

#[test]
fn json_parser_handles_valid_and_rejects_invalid() {
    use json::Json;
    let v = json::parse(
        r#" { "s": "hi\n\"\\\/\u0041\uD83D\uDE00", "n": 42, "f": -3.5e2, "b": true, "z": null, "a": [1, {"k": "v"}] } "#,
    )
    .unwrap();
    assert_eq!(v.get("s").and_then(Json::as_str), Some("hi\n\"\\/A😀"));
    assert_eq!(v.get("n").and_then(Json::as_u64), Some(42));
    assert_eq!(v.get("b"), Some(&Json::Bool(true)));
    assert_eq!(v.get("z"), Some(&Json::Null));
    let arr = v.get("a").and_then(Json::as_arr).unwrap();
    assert_eq!(arr.len(), 2);
    assert_eq!(arr[1].get("k").and_then(Json::as_str), Some("v"));

    for bad in [
        "",
        "{",
        "[1,]",
        "\"unterm",
        "{\"a\":1} trailing",
        "\"\\uD800\"",
    ] {
        assert!(json::parse(bad).is_err(), "expected error for {bad:?}");
    }
}

#[cfg(feature = "remote")]
#[test]
fn s3_sigv4_and_url_helpers() {
    assert_eq!(
        s3::parse_s3_url("s3://my-bucket/dir/a.bam?versionId=1").unwrap(),
        ("my-bucket", "dir/a.bam", Some("versionId=1"))
    );
    assert!(s3::parse_s3_url("s3://only-bucket").is_err());
    assert!(s3::parse_s3_url("s3://only-bucket/").is_err());
    assert_eq!(
        s3::format_amz_date(1_369_353_600),
        ("20130524".to_string(), "20130524T000000Z".to_string())
    );
    assert_eq!(
        s3::format_amz_date(0),
        ("19700101".to_string(), "19700101T000000Z".to_string())
    );

    // Matches AWS SigV4 GET without Range (verified independently via HMAC-SHA256).
    let creds = s3::Credentials {
        access_key: "AKIAIOSFODNN7EXAMPLE".to_string(),
        secret_key: "wJalrXUtnFEMI/K7MDENG/bPxRfiCYEXAMPLEKEY".to_string(),
        session_token: Some("tok".to_string()),
    };
    let hdrs = s3::sign_get_headers(
        "https://examplebucket.s3.us-east-1.amazonaws.com/test.txt",
        "/test.txt",
        Some("b=2&a=1"),
        "us-east-1",
        &creds,
        Some("requester"),
        1_369_353_600,
    );
    let auth = &hdrs.iter().find(|(k, _)| k == "Authorization").unwrap().1;
    assert_eq!(
        auth,
        "AWS4-HMAC-SHA256 Credential=AKIAIOSFODNN7EXAMPLE/20130524/us-east-1/s3/aws4_request, SignedHeaders=host;x-amz-content-sha256;x-amz-date;x-amz-request-payer;x-amz-security-token, Signature=cd467f183077b251f6b53e32f6a649726f8eaa092c289f713afbe09d1492bf8b"
    );

    assert_eq!(
        gcs::parse_gs_url("gs://bkt/a/b.bam").unwrap(),
        ("bkt", "a/b.bam")
    );
    assert!(gcs::parse_gs_url("gs://bkt").is_err());
    assert!(gcs::parse_gs_url("gs://bkt/").is_err());
}

#[cfg(feature = "remote")]
mod http_tests {
    use std::collections::HashMap;
    use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
    use std::net::TcpListener;
    use std::sync::Arc;
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::thread;

    use super::super::*;

    struct Server {
        base: String,
        bytes_sent: Arc<AtomicUsize>,
        stop: Arc<AtomicBool>,
        handle: Option<thread::JoinHandle<()>>,
    }

    #[derive(Clone)]
    enum Route {
        Data(Vec<u8>),
        NoRange(Vec<u8>),
        Redirect(String),
        Flaky {
            data: Vec<u8>,
            attempts: Arc<AtomicUsize>,
            fail_first: usize,
        },
    }

    impl Server {
        fn start(routes: HashMap<String, Route>) -> Self {
            let listener = TcpListener::bind("127.0.0.1:0").expect("bind loopback");
            let addr = listener.local_addr().unwrap();
            let bytes_sent = Arc::new(AtomicUsize::new(0));
            let stop = Arc::new(AtomicBool::new(false));
            let bs = Arc::clone(&bytes_sent);
            let st = Arc::clone(&stop);
            let routes = Arc::new(routes);
            let handle = thread::spawn(move || {
                while !st.load(Ordering::Relaxed) {
                    let Ok((mut conn, _)) = listener.accept() else {
                        break;
                    };
                    if st.load(Ordering::Relaxed) {
                        break;
                    }
                    let routes = Arc::clone(&routes);
                    let bs = Arc::clone(&bs);
                    thread::spawn(move || handle_conn(&mut conn, &routes, &bs));
                }
            });
            Self {
                base: format!("http://{addr}"),
                bytes_sent,
                stop,
                handle: Some(handle),
            }
        }
    }

    impl Drop for Server {
        fn drop(&mut self) {
            self.stop.store(true, Ordering::Relaxed);
            let addr = self.base.trim_start_matches("http://");
            let _ = std::net::TcpStream::connect(addr);
            if let Some(h) = self.handle.take() {
                let _ = h.join();
            }
        }
    }

    fn handle_conn(
        conn: &mut std::net::TcpStream,
        routes: &HashMap<String, Route>,
        bytes_sent: &AtomicUsize,
    ) {
        let mut reader = BufReader::new(conn.try_clone().unwrap());
        let mut req_line = String::new();
        if reader.read_line(&mut req_line).is_err() || req_line.is_empty() {
            return;
        }
        let path = req_line
            .split_whitespace()
            .nth(1)
            .unwrap_or("/")
            .to_string();
        let mut range_hdr: Option<String> = None;
        loop {
            let mut line = String::new();
            if reader.read_line(&mut line).is_err() || line.trim().is_empty() {
                break;
            }
            if let Some((k, v)) = line.split_once(':')
                && k.eq_ignore_ascii_case("range")
            {
                range_hdr = Some(v.trim().to_string());
            }
        }
        let send = |conn: &mut std::net::TcpStream, head: &str, body: &[u8]| {
            let _ = conn.write_all(head.as_bytes());
            let _ = conn.write_all(body);
            bytes_sent.fetch_add(body.len(), Ordering::Relaxed);
        };
        match routes.get(&path) {
            None => send(
                conn,
                "HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n",
                &[],
            ),
            Some(Route::Redirect(loc)) => {
                let h = format!(
                    "HTTP/1.1 302 Found\r\nLocation: {loc}\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
                );
                send(conn, &h, &[]);
            }
            Some(Route::NoRange(data)) => {
                let h = format!(
                    "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                    data.len()
                );
                send(conn, &h, data);
            }
            Some(Route::Flaky {
                data,
                attempts,
                fail_first,
            }) => {
                if attempts.fetch_add(1, Ordering::SeqCst) < *fail_first {
                    send(
                        conn,
                        "HTTP/1.1 503 Service Unavailable\r\nContent-Length: 0\r\nConnection: close\r\n\r\n",
                        &[],
                    );
                } else {
                    serve_range(conn, data, range_hdr.as_deref(), bytes_sent);
                }
            }
            Some(Route::Data(data)) => serve_range(conn, data, range_hdr.as_deref(), bytes_sent),
        }
    }

    fn serve_range(
        conn: &mut std::net::TcpStream,
        data: &[u8],
        range: Option<&str>,
        bytes_sent: &AtomicUsize,
    ) {
        if let Some(r) = range
            && let Some(spec) = r.strip_prefix("bytes=")
            && let Some((s, e)) = spec.split_once('-')
            && let Ok(start) = s.parse::<usize>()
        {
            let total = data.len();
            if start >= total {
                let h = format!(
                    "HTTP/1.1 416 Range Not Satisfiable\r\nContent-Range: bytes */{total}\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
                );
                let _ = conn.write_all(h.as_bytes());
                return;
            }
            let end = e.parse::<usize>().unwrap_or(total - 1).min(total - 1);
            let slice = &data[start..=end];
            let h = format!(
                "HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end}/{total}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
                slice.len()
            );
            let _ = conn.write_all(h.as_bytes());
            let _ = conn.write_all(slice);
            bytes_sent.fetch_add(slice.len(), Ordering::Relaxed);
            return;
        }
        let h = format!(
            "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n",
            data.len()
        );
        let _ = conn.write_all(h.as_bytes());
        let _ = conn.write_all(data);
        bytes_sent.fetch_add(data.len(), Ordering::Relaxed);
    }

    #[test]
    fn range_seek_and_byte_budget() {
        let data: Vec<u8> = (0u32..(2 * 1024 * 1024)).map(|i| (i % 251) as u8).collect();
        let mut routes = HashMap::new();
        routes.insert("/big".into(), Route::Data(data.clone()));
        routes.insert("/empty".into(), Route::Data(Vec::new()));
        routes.insert("/redir".into(), Route::Redirect("/big".into()));
        routes.insert(
            "/flaky".into(),
            Route::Flaky {
                data: b"recovered".to_vec(),
                attempts: Arc::new(AtomicUsize::new(0)),
                fail_first: 2,
            },
        );
        routes.insert(
            "/stream".into(),
            Route::NoRange(b"hello streaming world".to_vec()),
        );
        let srv = Server::start(routes);

        // Read 1 KiB at start and 1 KiB near end of 2 MiB file: must transfer << 2 MiB.
        let mut r = RemoteReader::open(format!("{}/big", srv.base)).unwrap();
        let mut buf = [0u8; 1024];
        r.read_exact(&mut buf).unwrap();
        assert_eq!(&buf[..], &data[..1024]);
        r.seek(SeekFrom::Start(1_800_000)).unwrap();
        r.read_exact(&mut buf).unwrap();
        assert_eq!(&buf[..], &data[1_800_000..1_801_024]);
        let end_pos = r.seek(SeekFrom::End(-16)).unwrap();
        assert_eq!(end_pos, (data.len() - 16) as u64);
        let mut tail = [0u8; 16];
        r.read_exact(&mut tail).unwrap();
        assert_eq!(&tail[..], &data[data.len() - 16..]);
        let sent = srv.bytes_sent.load(Ordering::Relaxed);
        assert!(
            sent < 700_000,
            "expected partial transfer, got {sent} bytes"
        );

        // Lazy probe + SeekFrom::End on empty file (416).
        let mut empty = RemoteReader::open_lazy(format!("{}/empty", srv.base)).unwrap();
        assert_eq!(empty.seek(SeekFrom::End(0)).unwrap(), 0);
        assert_eq!(empty.read(&mut buf).unwrap(), 0);

        // 404 surfaces at open time.
        let err = RemoteReader::open(format!("{}/nope", srv.base))
            .err()
            .unwrap();
        assert_eq!(err.kind(), io::ErrorKind::NotFound);

        // 302 redirect.
        let mut rr = RemoteReader::open(format!("{}/redir", srv.base)).unwrap();
        rr.read_exact(&mut tail).unwrap();
        assert_eq!(&tail[..], &data[..16]);

        // 503 retry recovery.
        assert_eq!(
            read_bytes(&format!("{}/flaky", srv.base), 1024).unwrap(),
            b"recovered"
        );

        // read_bytes size cap.
        let cap_err = read_bytes(&format!("{}/big", srv.base), 100).unwrap_err();
        assert_eq!(cap_err.kind(), io::ErrorKind::InvalidData);

        // Non-Range server falls back to streaming and rejects seeks (including SeekFrom::End).
        let mut sr = RemoteReader::open(format!("{}/stream", srv.base)).unwrap();
        assert_eq!(
            sr.seek(SeekFrom::Start(5)).unwrap_err().kind(),
            io::ErrorKind::Unsupported
        );
        assert_eq!(
            sr.seek(SeekFrom::End(-1)).unwrap_err().kind(),
            io::ErrorKind::Unsupported
        );
        let mut all = Vec::new();
        sr.read_to_end(&mut all).unwrap();
        assert_eq!(all, b"hello streaming world");
    }

    #[test]
    fn remote_reader_rejects_shifted_range_etag_change_midread_416_and_htsget_200_on_range() {
        use std::io::{Read, Seek, SeekFrom, Write};
        use std::net::TcpListener;
        use std::sync::Arc;
        use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};

        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let stop_bg = Arc::clone(&stop);
        let etag_calls = Arc::new(AtomicUsize::new(0));
        let etag_bg = Arc::clone(&etag_calls);
        let r416_calls = Arc::new(AtomicUsize::new(0));
        let r416_bg = Arc::clone(&r416_calls);

        let handle = std::thread::spawn(move || {
            for stream in listener.incoming() {
                if stop_bg.load(Ordering::SeqCst) {
                    break;
                }
                let Ok(mut s) = stream else { break };
                let mut buf = [0u8; 4096];
                let Ok(n) = s.read(&mut buf) else { continue };
                if n == 0 {
                    continue;
                }
                let req = String::from_utf8_lossy(&buf[..n]);
                let path = req
                    .lines()
                    .next()
                    .unwrap_or("")
                    .split_whitespace()
                    .nth(1)
                    .unwrap_or("/");
                match path {
                    "/shifted" => {
                        // Requested bytes=0-..., server replies with mismatched start offset 5.
                        let _ = s.write_all(
                            b"HTTP/1.1 206 Partial Content\r\n\
                              Content-Range: bytes 5-14/100\r\n\
                              Content-Length: 10\r\n\r\n0123456789",
                        );
                    }
                    "/trunc206" => {
                        // Claims 100 bytes in Content-Range/Content-Length but closes after 4 bytes.
                        let _ = s.write_all(
                            b"HTTP/1.1 206 Partial Content\r\n\
                              Content-Range: bytes 0-99/100\r\n\
                              Content-Length: 100\r\n\r\nabcd",
                        );
                    }
                    "/etag_flip" => {
                        let c = etag_bg.fetch_add(1, Ordering::SeqCst);
                        if c == 0 {
                            let _ = s.write_all(
                                b"HTTP/1.1 206 Partial Content\r\n\
                                  Content-Range: bytes 0-9/100\r\n\
                                  Content-Length: 10\r\n\
                                  ETag: \"v1\"\r\n\r\n0123456789",
                            );
                        } else {
                            let _ = s.write_all(
                                b"HTTP/1.1 206 Partial Content\r\n\
                                  Content-Range: bytes 10-19/100\r\n\
                                  Content-Length: 10\r\n\
                                  ETag: \"v2\"\r\n\r\nabcdefghij",
                            );
                        }
                    }
                    "/mid416" => {
                        let c = r416_bg.fetch_add(1, Ordering::SeqCst);
                        if c == 0 {
                            let _ = s.write_all(
                                b"HTTP/1.1 206 Partial Content\r\n\
                                  Content-Range: bytes 0-9/100\r\n\
                                  Content-Length: 10\r\n\r\n0123456789",
                            );
                        } else {
                            let _ = s.write_all(
                                b"HTTP/1.1 416 Range Not Satisfiable\r\n\
                                  Content-Range: bytes */10\r\n\
                                  Content-Length: 0\r\n\r\n",
                            );
                        }
                    }
                    "/htsget_ticket" => {
                        let body = format!(
                            r#"{{"htsget":{{"format":"BAM","urls":[{{"url":"http://{addr}/htsget_block","headers":{{"Range":"bytes=0-3"}}}}]}}}}"#
                        );
                        let hdr =
                            format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n\r\n", body.len());
                        let _ = s.write_all(hdr.as_bytes());
                        let _ = s.write_all(body.as_bytes());
                    }
                    "/htsget_block" => {
                        // Ignores Range header and responds 200 OK with the whole file.
                        let _ = s.write_all(
                            b"HTTP/1.1 200 OK\r\nContent-Length: 16\r\n\r\nENTIRE_FILE_BODY",
                        );
                    }
                    "/htsget_zero_ok_ticket" => {
                        let body = format!(
                            r#"{{"htsget":{{"format":"BAM","urls":[{{"url":"http://{addr}/htsget_zero_ok_block","headers":{{"Range":"bytes=0-3"}}}}]}}}}"#
                        );
                        let hdr =
                            format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n\r\n", body.len());
                        let _ = s.write_all(hdr.as_bytes());
                        let _ = s.write_all(body.as_bytes());
                    }
                    "/htsget_zero_ok_block" => {
                        // 200 OK on Range: bytes=0-3 with matching Content-Length: 4 is valid.
                        let _ = s.write_all(b"HTTP/1.1 200 OK\r\nContent-Length: 4\r\n\r\nABCD");
                    }
                    "/htsget_shifted_ticket" => {
                        let body = format!(
                            r#"{{"htsget":{{"format":"BAM","urls":[{{"url":"http://{addr}/htsget_shifted_block","headers":{{"Range":"bytes=4-7"}}}}]}}}}"#
                        );
                        let hdr =
                            format!("HTTP/1.1 200 OK\r\nContent-Length: {}\r\n\r\n", body.len());
                        let _ = s.write_all(hdr.as_bytes());
                        let _ = s.write_all(body.as_bytes());
                    }
                    "/htsget_shifted_block" => {
                        let _ = s.write_all(
                            b"HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 0-3/100\r\nContent-Length: 4\r\n\r\nABCD",
                        );
                    }
                    "/weak_etag" => {
                        let c = etag_bg.fetch_add(1, Ordering::SeqCst);
                        if c == 0 {
                            let _ = s.write_all(
                                b"HTTP/1.1 206 Partial Content\r\n\
                                  Content-Range: bytes 0-3/8\r\n\
                                  Content-Length: 4\r\n\
                                  ETag: W/\"same\"\r\n\r\n0123",
                            );
                        } else {
                            let _ = s.write_all(
                                b"HTTP/1.1 206 Partial Content\r\n\
                                  Content-Range: bytes 4-7/8\r\n\
                                  Content-Length: 4\r\n\
                                  ETag: \"same\"\r\n\r\n4567",
                            );
                        }
                    }
                    "/short200" => {
                        let _ = s.write_all(b"HTTP/1.1 200 OK\r\nContent-Length: 20\r\n\r\nshort");
                    }
                    "/unknown_416" => {
                        let c = r416_bg.fetch_add(1, Ordering::SeqCst);
                        if c == 0 {
                            let _ = s.write_all(
                                b"HTTP/1.1 206 Partial Content\r\n\
                                  Content-Range: bytes 0-3/*\r\n\
                                  Content-Length: 4\r\n\r\n0123",
                            );
                        } else {
                            let _ = s.write_all(
                                b"HTTP/1.1 416 Range Not Satisfiable\r\n\
                                  Content-Range: bytes */100\r\n\
                                  Content-Length: 0\r\n\r\n",
                            );
                        }
                    }
                    _ => {
                        let _ = s.write_all(b"HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\n\r\n");
                    }
                }
            }
        });

        let base = format!("http://{addr}");

        // Shifted Content-Range start must error with InvalidData.
        let e = RemoteReader::open(format!("{base}/shifted"))
            .err()
            .expect("shifted range must fail");
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);

        // Truncated 206 body must error.
        let e = RemoteReader::open(format!("{base}/trunc206"))
            .err()
            .expect("truncated 206 must fail");
        assert!(
            e.kind() == io::ErrorKind::UnexpectedEof || e.kind() == io::ErrorKind::Other,
            "unexpected kind: {:?}",
            e.kind()
        );

        // ETag change between Range fetches must error with InvalidData.
        let mut r = RemoteReader::open(format!("{base}/etag_flip")).unwrap();
        let mut b10 = [0u8; 10];
        r.read_exact(&mut b10).unwrap();
        let e = r.read_exact(&mut b10).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);

        // Weak W/ ETag matches equivalent strong ETag.
        etag_calls.store(0, Ordering::SeqCst);
        let mut r = RemoteReader::open(format!("{base}/weak_etag")).unwrap();
        let mut b8 = Vec::new();
        r.read_to_end(&mut b8).unwrap();
        assert_eq!(b8, b"01234567");

        // Mid-read 416 at offset < known_len must error with UnexpectedEof.
        let mut r = RemoteReader::open(format!("{base}/mid416")).unwrap();
        r.read_exact(&mut b10).unwrap();
        let e = r.read_exact(&mut b10).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::UnexpectedEof);

        // Unknown-length 206 followed by 416 reporting total > offset must error with UnexpectedEof.
        r416_calls.store(0, Ordering::SeqCst);
        let mut r = RemoteReader::open(format!("{base}/unknown_416")).unwrap();
        let mut b4 = [0u8; 4];
        r.read_exact(&mut b4).unwrap();
        let e = r.read_exact(&mut b4).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::UnexpectedEof);

        // 200 streaming fallback with short Content-Length must error.
        let mut r = RemoteReader::open(format!("{base}/short200")).unwrap();
        let mut buf = Vec::new();
        let e = r.read_to_end(&mut buf).unwrap_err();
        assert!(
            e.kind() == io::ErrorKind::UnexpectedEof || e.kind() == io::ErrorKind::Other,
            "unexpected kind: {:?}",
            e.kind()
        );

        // htsget block server returning 200 OK on a Range request must error with InvalidData.
        // SAFETY: test runs single-threaded for HTSGET_INSECURE.
        unsafe { std::env::set_var("HTSGET_INSECURE", "1") };
        let mut hr = RemoteReader::open(format!("htsget://{addr}/htsget_ticket")).unwrap();
        let mut out = Vec::new();
        let e = hr.read_to_end(&mut out).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);
        assert_eq!(
            hr.seek(SeekFrom::End(-1)).unwrap_err().kind(),
            io::ErrorKind::Unsupported
        );

        // htsget 200 OK on bytes=0-3 with exact Content-Length: 4 is accepted, and empty-buffer
        // read does not falsely fail ExactLengthReader.
        let mut hr_ok =
            RemoteReader::open(format!("htsget://{addr}/htsget_zero_ok_ticket")).unwrap();
        assert_eq!(hr_ok.read(&mut []).unwrap(), 0);
        let mut ok_out = Vec::new();
        hr_ok.read_to_end(&mut ok_out).unwrap();
        assert_eq!(ok_out, b"ABCD");

        // htsget 206 with mismatched Content-Range start must fail.
        let mut hr_shift =
            RemoteReader::open(format!("htsget://{addr}/htsget_shifted_ticket")).unwrap();
        let mut shift_out = Vec::new();
        let e = hr_shift.read_to_end(&mut shift_out).unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);

        stop.store(true, Ordering::SeqCst);
        let _ = std::net::TcpStream::connect(addr);
        let _ = handle.join();
    }

    #[test]
    fn s3_canonical_query_and_htsget_region_urls() {
        // S3 canonical_query must not double-encode already percent-encoded values.
        assert_eq!(
            s3::canonical_query(Some("versionId=a%2Fb&list-type=2")),
            "list-type=2&versionId=a%2Fb"
        );
        // htsget URL rewriting preserves unrelated params and replaces region/class.
        assert_eq!(
            crate::region::htsget_header_url("htsget://srv/reads/1?format=BAM&start=10"),
            "htsget://srv/reads/1?format=BAM&class=header"
        );
        assert_eq!(
            crate::region::htsget_region_url(
                "htsget://srv/reads/1?format=BAM&class=header",
                "chr1:alt",
                Some(99),
                Some(200)
            ),
            "htsget://srv/reads/1?format=BAM&referenceName=chr1%3Aalt&start=99&end=200"
        );
    }

    #[test]
    fn s3_url_style_percent_decode_and_307_host_guard() {
        // percent_decode_once must reject signed hex like %+A or %-1.
        assert_eq!(
            s3::canonical_query(Some("versionId=a%2Fb&bad=%+A&bad2=%-1")),
            "bad=%25%2BA&bad2=%25-1&versionId=a%2Fb"
        );

        // Region token check before trusting x-amz-bucket-region for re-signing.
        assert!(is_valid_aws_region("us-east-1"));
        assert!(is_valid_aws_region("eu-west-1"));
        assert!(!is_valid_aws_region(""));
        assert!(!is_valid_aws_region("evil.com/x"));
        assert!(!is_valid_aws_region("us-east-1@evil"));

        // Endpoint path prefix + AWS_S3_FORCE_PATH_STYLE=0 keeps dotted buckets path-style.
        // SAFETY: isolated env check for s3::resolve_get.
        unsafe {
            std::env::set_var("AWS_ENDPOINT_URL_S3", "http://127.0.0.1:9000/pfx");
            std::env::set_var("AWS_S3_FORCE_PATH_STYLE", "0");
            std::env::set_var("AWS_NO_SIGN_REQUEST", "1");
        }
        let (virt_url, _) = s3::resolve_get("s3://plainbkt/dir/a.bam").unwrap();
        assert_eq!(virt_url, "http://plainbkt.127.0.0.1:9000/pfx/dir/a.bam");
        let (dotted_url, _) = s3::resolve_get("s3://my.dotted.bkt/dir/a.bam").unwrap();
        assert_eq!(
            dotted_url,
            "http://127.0.0.1:9000/pfx/my.dotted.bkt/dir/a.bam"
        );

        // Non-AWS 307 redirect must NOT be followed unsigned (never returns 403 from target).
        let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let addr = listener.local_addr().unwrap();
        let stop = Arc::new(AtomicBool::new(false));
        let stop_bg = Arc::clone(&stop);
        let handle = std::thread::spawn(move || {
            for stream in listener.incoming() {
                if stop_bg.load(Ordering::SeqCst) {
                    break;
                }
                let Ok(mut s) = stream else { break };
                let mut buf = [0u8; 4096];
                let Ok(n) = s.read(&mut buf) else { continue };
                if n == 0 {
                    continue;
                }
                let req = String::from_utf8_lossy(&buf[..n]);
                let path = req
                    .lines()
                    .next()
                    .unwrap_or("")
                    .split_whitespace()
                    .nth(1)
                    .unwrap_or("/");
                if path.contains("redir_target") {
                    let _ = s.write_all(b"HTTP/1.1 403 Forbidden\r\nContent-Length: 0\r\n\r\n");
                } else {
                    let hdr = format!(
                        "HTTP/1.1 307 Temporary Redirect\r\nLocation: http://{addr}/redir_target\r\nContent-Length: 0\r\n\r\n"
                    );
                    let _ = s.write_all(hdr.as_bytes());
                }
            }
        });

        unsafe {
            std::env::set_var("AWS_ENDPOINT_URL_S3", format!("http://{addr}/pfx"));
            std::env::set_var("AWS_S3_FORCE_PATH_STYLE", "1");
        }
        let err = RemoteReader::open("s3://testbkt/obj.bam")
            .err()
            .expect("307 on non-AWS endpoint must fail cleanly");
        assert!(
            err.to_string().contains("307"),
            "expected HTTP 307 error, got: {err}"
        );
        unsafe {
            std::env::remove_var("AWS_ENDPOINT_URL_S3");
            std::env::remove_var("AWS_S3_FORCE_PATH_STYLE");
            std::env::remove_var("AWS_NO_SIGN_REQUEST");
        }
        stop.store(true, Ordering::SeqCst);
        let _ = std::net::TcpStream::connect(addr);
        let _ = handle.join();
    }
}
