#!/usr/bin/env python3
"""In-memory stand-in for the Google Cloud Storage calls Warptile makes.

Covers the XML API requests sent by the `object_store` crate (PUT, GET, HEAD,
DELETE, ListObjectsV2, multipart upload, copy) and the JSON batch delete, with
generation preconditions. It is a test double written from the public API
documentation, not Google's implementation: passing against it does not replace
a run against a real bucket.

Fault injection (seeded):
  --fail-rate P   answer 503 without applying the request
  --lose-rate P   apply a write, then answer 503 (a lost acknowledgement)
  --break-rate P  close the connection of a request, half of them before it is applied

GET /_stats returns numbers of requests and bytes as JSON, GET /_objects object sizes.
GET /_copy?from=PREFIX&to=PREFIX copies objects,
GET /_grep?text=TEXT names those that contain a text.
"""
import argparse
import email.utils
import hashlib
import json
import random
import re
import sys
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from urllib.parse import parse_qs, unquote, urlsplit
from xml.sax.saxutils import escape

LOCK = threading.RLock()
OBJECTS = {}  # (bucket, key) -> (bytes, generation, mtime, metadata headers)
UPLOADS = {}  # upload id -> (bucket, key, {part number: bytes})
STATS = {}
STATE = {"generation": 1_700_000_000_000_000, "upload": 0}
ARGS = None
RNG = random.Random()


def etag(data):
    return '"%s"' % hashlib.md5(data).hexdigest()


def count(name, by=1):
    STATS[name] = STATS.get(name, 0) + by


def store(bucket, key, data, meta=None):
    STATE["generation"] += 1
    OBJECTS[(bucket, key)] = (data, STATE["generation"], time.time(), meta or {})
    return {"ETag": etag(data), "x-goog-generation": str(STATE["generation"])}


class Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    disable_nagle_algorithm = True

    def log_message(self, *_):
        pass

    def reply(self, status, body=b"", headers=None, length=None):
        self.send_response(status)
        for name, value in (headers or {}).items():
            self.send_header(name, value)
        self.send_header("Content-Length", str(len(body) if length is None else length))
        self.end_headers()
        if self.command != "HEAD":
            if not self.path.startswith("/_"):
                with LOCK:
                    count("sent_bytes", len(body))
            self.wfile.write(body)

    def error(self, status, code):
        self.reply(status, f"<Error><Code>{code}</Code></Error>".encode())

    def precondition_ok(self, bucket, key):
        want = self.headers.get("x-goog-if-generation-match")
        if want is None:
            return True
        current = OBJECTS.get((bucket, key))
        return int(want) == (current[1] if current else 0)

    def handle_any(self):
        url = urlsplit(self.path)
        query = parse_qs(url.query, keep_blank_values=True)
        body = self.rfile.read(int(self.headers.get("Content-Length") or 0))
        if url.path == "/_stats":
            return self.reply(200, json.dumps(STATS).encode())
        if url.path == "/_objects":
            with LOCK:
                sizes = {f"{b}/{k}": len(v[0]) for (b, k), v in OBJECTS.items()}
            return self.reply(200, json.dumps(sizes).encode())
        if url.path == "/_grep":
            text = query["text"][0].encode()
            with LOCK:
                found = {f"{b}/{k}": 0 for (b, k), v in OBJECTS.items() if text in v[0]}
            return self.reply(200, json.dumps(found).encode())
        if url.path == "/_copy":
            old, new = query["from"][0], query["to"][0]
            with LOCK:
                for (bucket, key), value in list(OBJECTS.items()):
                    if f"{bucket}/{key}".startswith(old):
                        name = new + f"{bucket}/{key}"[len(old):]
                        OBJECTS[tuple(name.split("/", 1))] = value
            return self.reply(200)
        if ARGS.latency_ms:
            time.sleep(ARGS.latency_ms / 1000)
        if ARGS.bandwidth_kbps and body:
            time.sleep(len(body) / (ARGS.bandwidth_kbps * 1024.0))
        if ARGS.chunk_delay_ms and body:
            chunks = max(1, (len(body) + 65535) // 65536)
            time.sleep((chunks * ARGS.chunk_delay_ms) / 1000.0)
        with LOCK:
            count(self.command)
            count("received_bytes", len(body))
            write = self.command != "GET" and self.command != "HEAD"
            broken = RNG.random() < ARGS.break_rate
            if broken and RNG.random() < 0.5:
                count("injected_break")
                self.close_connection = True
                return None
            draw = RNG.random()
            if draw < ARGS.fail_rate:
                count("injected_fail")
                return self.error(503, "ServiceUnavailable")
            lose = write and draw < ARGS.fail_rate + ARGS.lose_rate
            if url.path == "/batch/storage/v1":
                answer = self.batch_delete(body)
            else:
                bucket, _, key = url.path.lstrip("/").partition("/")
                answer = self.dispatch(unquote(bucket), unquote(key), query, body)
            if lose:
                count("injected_lost_ack")
                answer = (503, b"<Error><Code>ServiceUnavailable</Code></Error>")
        if broken:
            count("injected_break")
            self.close_connection = True
            return None
        return self.reply(*answer)

    do_GET = do_HEAD = do_PUT = do_POST = do_DELETE = handle_any

    def dispatch(self, bucket, key, query, body):
        if self.command in ("GET", "HEAD"):
            return self.read(bucket, key, query) if key else self.listing(bucket, query)
        if self.command == "DELETE":
            if "uploadId" in query:
                UPLOADS.pop(query["uploadId"][0], None)
                return (204,)
            return (204,) if OBJECTS.pop((bucket, key), None) else (404,)
        if self.command == "POST" and "uploads" in query:
            STATE["upload"] += 1
            upload = f"u{STATE['upload']}"
            UPLOADS[upload] = (bucket, key, {})
            return (200, (
                f"<InitiateMultipartUploadResult><Bucket>{escape(bucket)}</Bucket>"
                f"<Key>{escape(key)}</Key><UploadId>{upload}</UploadId>"
                "</InitiateMultipartUploadResult>").encode())
        if "uploadId" in query:
            return self.multipart(query, body)
        if self.command != "PUT":
            return (400, b"unsupported")
        if not self.precondition_ok(bucket, key):
            count("precondition_failed")
            return (412, b"<Error><Code>PreconditionFailed</Code></Error>")
        source = self.headers.get("x-goog-copy-source")
        if source is not None:
            src_bucket, _, src_key = unquote(source).lstrip("/").partition("/")
            found = OBJECTS.get((src_bucket, src_key))
            if found is None:
                return (404,)
            body = found[0]
        meta = {k: v for k, v in self.headers.items() if k.lower().startswith("x-goog-meta-")}
        return (200, b"", store(bucket, key, body, meta))

    def multipart(self, query, body):
        upload = query["uploadId"][0]
        if upload not in UPLOADS:
            return (404, b"<Error><Code>NoSuchUpload</Code></Error>")
        bucket, key, parts = UPLOADS[upload]
        if self.command == "PUT":
            parts[int(query["partNumber"][0])] = body
            return (200, b"", {"ETag": etag(body)})
        listed = [int(n) for n in re.findall(rb"<PartNumber>(\d+)</PartNumber>", body)]
        if listed != sorted(parts):
            return (400, b"<Error><Code>InvalidPart</Code></Error>")
        if any(len(parts[n]) < 5 * 1024 * 1024 for n in listed[:-1]):
            return (400, b"<Error><Code>EntityTooSmall</Code></Error>")
        if not self.precondition_ok(bucket, key):
            return (412, b"<Error><Code>PreconditionFailed</Code></Error>")
        del UPLOADS[upload]
        headers = store(bucket, key, b"".join(parts[n] for n in listed))
        return (200, (
            "<CompleteMultipartUploadResult><ETag>"
            f"{escape(headers['ETag'])}</ETag></CompleteMultipartUploadResult>").encode(), headers)

    def read(self, bucket, key, query):
        found = OBJECTS.get((bucket, key))
        if found is None or query.get("generation", [str(found[1])])[0] != str(found[1]):
            return (404, b"<Error><Code>NoSuchKey</Code></Error>")
        data, generation, mtime, meta = found
        headers = {
            **meta,
            "ETag": etag(data),
            "x-goog-generation": str(generation),
            "Last-Modified": email.utils.formatdate(mtime, usegmt=True),
        }
        wanted = self.headers.get("Range")
        if wanted is None:
            return (200, data, headers)
        first, last = re.fullmatch(r"bytes=(\d*)-(\d*)", wanted).groups()
        size = len(data)
        if first:
            start, end = int(first), min(int(last) + 1 if last else size, size)
        else:
            start, end = max(size - int(last), 0), size
        if start >= size:
            return (416, b"<Error><Code>InvalidRange</Code></Error>")
        headers["Content-Range"] = f"bytes {start}-{end - 1}/{size}"
        return (206, data[start:end], headers)

    def listing(self, bucket, query):
        prefix = query.get("prefix", [""])[0]
        delimiter = query.get("delimiter", [""])[0]
        after = query.get("continuation-token", query.get("start-after", [""]))[0]
        limit = min(int(query.get("max-keys", [ARGS.page_size])[0]), ARGS.page_size)
        out, seen, used, last, more = [], set(), 0, "", False
        for key in sorted(k for b, k in OBJECTS if b == bucket and k.startswith(prefix)):
            cut = key.find(delimiter, len(prefix)) if delimiter else -1
            name = key if cut < 0 else key[:cut + len(delimiter)]
            if name <= after or name in seen:
                continue
            if used == limit:
                more = True
                break
            used, last = used + 1, name
            if cut >= 0:
                seen.add(name)
                out.append(f"<CommonPrefixes><Prefix>{escape(name)}</Prefix></CommonPrefixes>")
                continue
            data, _, mtime, _ = OBJECTS[(bucket, key)]
            stamp = time.strftime("%Y-%m-%dT%H:%M:%S.000Z", time.gmtime(mtime))
            out.append(
                f"<Contents><Key>{escape(key)}</Key><LastModified>{stamp}</LastModified>"
                f"<ETag>{escape(etag(data))}</ETag><Size>{len(data)}</Size></Contents>")
        token = f"<NextContinuationToken>{escape(last)}</NextContinuationToken>" if more else ""
        return (200, f"<ListBucketResult>{''.join(out)}{token}</ListBucketResult>".encode())

    def batch_delete(self, body):
        parts = re.findall(
            rb"Content-ID: <([^>]+)>.*?DELETE /storage/v1/b/([^/]+)/o/(\S+) HTTP",
            body, re.S | re.I)
        out = []
        for content_id, bucket, key in parts:
            gone = OBJECTS.pop((unquote(bucket.decode()), unquote(key.decode())), None)
            status = "204 No Content" if gone else "404 Not Found"
            out.append(
                f"--b\r\nContent-Type: application/http\r\nContent-ID: <response-"
                f"{content_id.decode()}>\r\n\r\nHTTP/1.1 {status}\r\nContent-Length: 0\r\n\r\n\r\n")
        return (200, ("".join(out) + "--b--\r\n").encode(),
                {"Content-Type": "multipart/mixed; boundary=b"})


class Server(ThreadingHTTPServer):
    daemon_threads = True

    def handle_error(self, request, client_address):
        # A client killed on purpose resets its connection; anything else is a bug to show.
        if not isinstance(sys.exc_info()[1], ConnectionError):
            super().handle_error(request, client_address)


def main():
    global ARGS
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--port", type=int, default=4443)
    parser.add_argument("--fail-rate", type=float, default=0.0)
    parser.add_argument("--lose-rate", type=float, default=0.0)
    parser.add_argument("--break-rate", type=float, default=0.0)
    parser.add_argument("--latency-ms", type=float, default=0.0)
    parser.add_argument("--bandwidth-kbps", type=float, default=0.0)
    parser.add_argument("--chunk-delay-ms", type=float, default=0.0)
    parser.add_argument("--page-size", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=1)
    ARGS = parser.parse_args()
    RNG.seed(ARGS.seed)
    Server(("127.0.0.1", ARGS.port), Handler).serve_forever()


if __name__ == "__main__":
    main()
