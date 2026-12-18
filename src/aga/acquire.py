"""Stage 1: acquisition.

What it does: copies each declared source into the private raw S3 bucket and writes a
manifest entry recording exactly what was fetched.

Why this way: raw bytes are never kept on the laptop (it is nearly full) and never enter
git. HTTP sources are downloaded to a scratch file with resume, hashed, uploaded and the
scratch file deleted. Sources already on S3 are copied server-side and then streamed
once through the hasher.

Assumptions: a URL keeps serving the same bytes. Where the publisher states a size or
md5 we compare and abort on mismatch; where they do not (Yap, Open Targets, HGNC) our
own sha256 only proves later reads see the same bytes we fetched today.

How it can mislead: a matching checksum says nothing about whether the content is
right. Content checks live in normalization.
"""

from __future__ import annotations

import datetime as dt
import json
import re
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urljoin, urlparse

import httpx

from aga import config
from aga.manifest import (
    LockEntry,
    Source,
    load_complete,
    load_lock,
    load_sources,
    save_lock,
)
from aga.storage import HashingReader, s3_client

RETRIES = 5
#: Consecutive attempts with zero progress before giving up on a file. Generous because
#: a sleeping laptop looks like a stalled server.
MAX_STALLS = 40
#: Piece size for streaming into S3. One piece per connection is held in memory.
PART_SIZE = 32 * 1024 * 1024
USER_AGENT = "aga-pipeline/0.1"


class AcquisitionError(RuntimeError):
    pass


def _today() -> str:
    return dt.datetime.now(dt.UTC).strftime("%Y-%m-%d")


def _s3_key(source: Source, filename: str) -> str:
    return f"raw/{source.id}/{filename}"


def list_http_dir(url: str, client: httpx.Client) -> list[str]:
    """File names of every Parquet file in an Apache-style directory listing."""
    last: Exception | None = None
    for attempt in range(1, RETRIES + 1):
        try:
            html = client.get(url).raise_for_status().text
            break
        except httpx.HTTPError as exc:  # the EBI mirror drops connections
            last = exc
            time.sleep(min(60, 2**attempt))
    else:
        raise AcquisitionError(f"{url}: listing failed after {RETRIES} attempts: {last}")
    names = sorted(set(re.findall(r'href="([^"/?]+\.parquet)"', html)))
    if not names:
        raise AcquisitionError(f"no parquet files listed at {url}")
    return names


def _check_expected(source: Source, size: int, md5: str) -> None:
    if source.expected_size is not None and size != source.expected_size:
        raise AcquisitionError(f"{source.id}: size {size} != expected {source.expected_size}")
    if source.expected_md5 is not None and md5 != source.expected_md5:
        raise AcquisitionError(f"{source.id}: md5 {md5} != expected {source.expected_md5}")


def _head(url: str, http: httpx.Client, log) -> dict:
    """Size and ETag of the remote file: its identity for resuming."""
    for attempt in range(1, MAX_STALLS + 1):
        try:
            head = http.head(url).raise_for_status()
            return {"etag": head.headers.get("etag"), "size": int(head.headers["content-length"])}
        except httpx.HTTPError as exc:
            log(f"retry  HEAD {_short(url)}: {exc!r}", flush=True)
            time.sleep(min(60, 2**attempt))
    raise AcquisitionError(f"{url}: HEAD failed {MAX_STALLS} times")


def _fetch_range(url: str, start: int, end: int, identity: dict, http: httpx.Client, log) -> bytes:
    """Bytes ``start..end`` (inclusive) of the remote file, held in memory only.

    The EBI mirror drops connections constantly and the laptop may sleep, so a broken
    request is continued from the byte it reached (an HTTP Range request), never
    restarted. Gives up only after MAX_STALLS attempts in a row with no new bytes.
    """
    buf = bytearray()
    want, total, stalls = end - start + 1, identity["size"], 0
    while len(buf) < want:
        at = start + len(buf)
        before = len(buf)
        try:
            headers = {"Range": f"bytes={at}-{end}"}
            if identity["etag"]:
                headers["If-Range"] = identity["etag"]
            with http.stream("GET", url, headers=headers) as response:
                response.raise_for_status()
                if response.status_code != 206:
                    raise AcquisitionError(f"no partial content (HTTP {response.status_code})")
                if response.headers.get("content-encoding", "identity") != "identity":
                    raise AcquisitionError("server applied a content encoding; sizes unreliable")
                span = response.headers["content-range"]  # "bytes at-end/total"
                if not span.startswith(f"bytes {at}-") or int(span.rsplit("/", 1)[1]) != total:
                    raise AcquisitionError(f"unexpected Content-Range {span!r}")
                for chunk in response.iter_raw(chunk_size=1 << 20):
                    buf += chunk
        except (httpx.HTTPError, AcquisitionError) as exc:
            stalls = 0 if len(buf) > before else stalls + 1
            if stalls >= MAX_STALLS:
                log(f"FAILED {_short(url)}: {exc!r}", flush=True)
                raise AcquisitionError(
                    f"{url}: no progress in {MAX_STALLS} attempts: {exc}"
                ) from exc
            log(f"retry  {_short(url)} at {at:,}: {exc!r}", flush=True)
            time.sleep(min(60, 2 ** min(stalls + 1, 6)))
    if len(buf) != want:
        raise AcquisitionError(f"{url}: got {len(buf)} bytes for a {want}-byte range")
    return bytes(buf)


def _s3_retry(what: str, call, log):
    """Run an S3 call, retrying: a laptop that sleeps mid-call must not lose the transfer."""
    for attempt in range(1, MAX_STALLS + 1):
        try:
            return call()
        except Exception as exc:  # noqa: BLE001 - boto raises several unrelated types
            log(f"retry  {what}: {exc!r}", flush=True)
            time.sleep(min(60, 2**attempt))
    raise AcquisitionError(f"{what} failed {MAX_STALLS} times")


def _stream_to_s3(url: str, bucket: str, key: str, state_path: Path, http, s3, log) -> None:
    """Copy a remote file into S3 without writing its bytes to this computer.

    The file moves in PART_SIZE pieces: fetch one piece into memory, hand it to S3 as
    one part of a multipart upload, drop it. The parts S3 already holds are the record
    of progress, so an interrupted run continues where it stopped. The only thing kept
    locally is a few lines of bookkeeping (``state_path``): the upload id and the
    remote file's ETag and size, so a changed source file is never spliced onto an old
    partial upload.
    """
    identity = _head(url, http, log)
    total = identity["size"]
    state = json.loads(state_path.read_text()) if state_path.exists() else None
    if state and state["identity"] != identity:  # the source file changed: start over
        if not state.get("completed"):
            stale = state["upload_id"]
            _s3_retry(
                f"abort stale upload {key}",
                lambda: s3.abort_multipart_upload(Bucket=bucket, Key=key, UploadId=stale),
                log,
            )
        state = None
    if state and state.get("completed"):
        return  # uploaded on an earlier run; the caller still has to hash it
    if state is None:
        created = _s3_retry(
            f"start upload {key}",
            lambda: s3.create_multipart_upload(
                Bucket=bucket, Key=key, ServerSideEncryption="AES256"
            ),
            log,
        )
        state = {"identity": identity, "upload_id": created["UploadId"], "part_size": PART_SIZE}
        state_path.parent.mkdir(parents=True, exist_ok=True)
        state_path.write_text(json.dumps(state))
    upload_id, part_size = state["upload_id"], state["part_size"]
    n_parts = max(1, -(-total // part_size))

    def expected_len(number: int) -> int:
        return min(part_size, total - (number - 1) * part_size)

    def list_parts() -> dict[int, dict]:
        found, marker = {}, 0
        while True:
            page = s3.list_parts(
                Bucket=bucket, Key=key, UploadId=upload_id, PartNumberMarker=marker
            )
            for part in page.get("Parts", []):
                found[part["PartNumber"]] = part
            if not page.get("IsTruncated"):
                return found
            marker = page["NextPartNumberMarker"]

    have = _s3_retry(f"list parts {key}", list_parts, log)
    for number in range(1, n_parts + 1):
        if number in have and have[number]["Size"] == expected_len(number):
            continue
        start = (number - 1) * part_size
        body = _fetch_range(url, start, start + expected_len(number) - 1, identity, http, log)
        _s3_retry(
            f"upload part {number} of {key}",
            lambda body=body, number=number: s3.upload_part(
                Bucket=bucket, Key=key, UploadId=upload_id, PartNumber=number, Body=body
            ),
            log,
        )
    have = _s3_retry(f"list parts {key}", list_parts, log)
    if (
        sorted(have) != list(range(1, n_parts + 1))
        or sum(p["Size"] for p in have.values()) != total
    ):
        raise AcquisitionError(f"{key}: parts in S3 do not add up to the {total}-byte source")
    parts = [{"PartNumber": n, "ETag": have[n]["ETag"]} for n in sorted(have)]
    _s3_retry(
        f"complete upload {key}",
        lambda: s3.complete_multipart_upload(
            Bucket=bucket, Key=key, UploadId=upload_id, MultipartUpload={"Parts": parts}
        ),
        log,
    )
    state_path.write_text(json.dumps({**state, "completed": True}))


def _hash_in_s3(bucket: str, key: str, label: str, s3, log) -> HashingReader:
    """Read the object back from S3 once to compute its checksums.

    This hashes what S3 actually holds, which is the thing the pipeline will read.
    """

    def read() -> HashingReader:
        reader = HashingReader(s3.get_object(Bucket=bucket, Key=key)["Body"], label=label)
        while reader.read(1 << 22):
            pass
        return reader

    return _s3_retry(f"hash {key}", read, log)


def _short(url: str) -> str:
    return "/".join(url.rsplit("/", 2)[-2:])


def _fetch_http(
    source: Source, url: str, filename: str, http: httpx.Client, s3, log=print
) -> LockEntry:
    bucket, key = config.raw_bucket(), _s3_key(source, filename)
    state_path = config.DATA_DIR / "tmp_download" / source.id / (filename + ".upload.json")
    _stream_to_s3(url, bucket, key, state_path, http, s3, log)
    reader = _hash_in_s3(bucket, key, url, s3, log)
    _check_expected(source, reader.bytes_read, reader.md5)
    state_path.unlink(missing_ok=True)
    return _entry(source, filename, url, reader.bytes_read, reader.sha256, reader.md5, key, s3)


def _fetch_s3(source: Source, s3) -> LockEntry:
    parsed = urlparse(source.url)
    filename = parsed.path.rsplit("/", 1)[-1]
    bucket, key = config.raw_bucket(), _s3_key(source, filename)
    s3.copy({"Bucket": parsed.netloc, "Key": parsed.path.lstrip("/")}, bucket, key)
    # Server-side copy never showed us the bytes, so stream them once to hash.
    reader = HashingReader(s3.get_object(Bucket=bucket, Key=key)["Body"], label=source.url)
    while reader.read(1 << 22):
        pass
    _check_expected(source, reader.bytes_read, reader.md5)
    return _entry(
        source, filename, source.url, reader.bytes_read, reader.sha256, reader.md5, key, s3
    )


def _entry(
    source: Source, filename: str, url: str, size: int, sha256: str, md5: str, key: str, s3
) -> LockEntry:
    head = s3.head_object(Bucket=config.raw_bucket(), Key=key)
    if head["ContentLength"] != size:
        raise AcquisitionError(f"{key}: S3 holds {head['ContentLength']} bytes, hashed {size}")
    return LockEntry(
        source_id=source.id,
        filename=filename,
        url=url,
        access_date=_today(),
        version=source.version,
        license=source.license,
        build=source.build,
        size=size,
        sha256=sha256,
        md5=md5,
        s3_key=key,
        s3_version_id=head["VersionId"],
        publisher_checksum=f"md5:{source.expected_md5}" if source.expected_md5 else None,
    )


def _already_have(entry: LockEntry | None, s3) -> bool:
    """True if the manifest entry exists and S3 still holds that exact object version."""
    if entry is None:
        return False
    try:
        head = s3.head_object(
            Bucket=config.raw_bucket(), Key=entry.s3_key, VersionId=entry.s3_version_id
        )
    except s3.exceptions.ClientError:
        return False
    return head["ContentLength"] == entry.size


def acquire(only: list[str] | None = None, *, jobs: int = 4, log=print) -> None:
    """Fetch every declared source not already in the manifest. Safe to re-run.

    Sources are processed in the order given (or the order declared); files within the
    run are fetched ``jobs`` at a time because the EBI mirror is slow per connection.
    """
    sources = load_sources()
    if only:
        by_id = {s.id: s for s in sources}
        unknown = set(only) - by_id.keys()
        if unknown:
            raise AcquisitionError(f"unknown source ids: {sorted(unknown)}")
        sources = [by_id[i] for i in only]
    lock = load_lock()
    lock_guard = threading.Lock()
    s3 = s3_client()
    timeout = httpx.Timeout(30.0, read=20.0)  # a stalled EBI connection resumes quickly
    headers = {"User-Agent": USER_AGENT}
    with httpx.Client(timeout=timeout, headers=headers, follow_redirects=True) as http:
        work: list[tuple[Source, str, str]] = []
        expected_files: dict[str, int] = {}
        for source in sources:
            if source.kind == "http_dir":
                files = [(urljoin(source.url, n), n) for n in list_http_dir(source.url, http)]
            else:
                files = [(source.url, urlparse(source.url).path.rsplit("/", 1)[-1])]
            expected_files[source.id] = len(files)
            for url, filename in files:
                if _already_have(lock.get(f"{source.id}/{filename}"), s3):
                    log(f"have   {source.id}/{filename}", flush=True)
                else:
                    work.append((source, url, filename))

        def fetch(item: tuple[Source, str, str]) -> None:
            source, url, filename = item
            log(f"fetch  {source.id}/{filename}", flush=True)
            if source.kind == "s3":
                entry = _fetch_s3(source, s3)
            else:
                entry = _fetch_http(source, url, filename, http, s3, log)
            with lock_guard:
                lock[entry.key] = entry
                save_lock(lock)  # after every file, so an interrupted run loses nothing
            log(f"ok     {entry.key}  {entry.size:,} bytes  sha256 {entry.sha256[:16]}", flush=True)

        with ThreadPoolExecutor(max_workers=jobs) as pool:
            for _ in pool.map(fetch, work):  # re-raises the first failure
                pass
        # Only now, with every file of every requested source in hand, are the sources
        # marked complete. An interrupted run leaves them unreadable downstream.
        with lock_guard:
            complete = load_complete()
            for source in sources:
                complete[source.id] = expected_files[source.id]
                have = sum(1 for e in lock.values() if e.source_id == source.id)
                if have != expected_files[source.id]:
                    raise AcquisitionError(
                        f"{source.id}: {have} files in manifest, {expected_files[source.id]} listed"
                    )
            save_lock(lock, complete=complete)
