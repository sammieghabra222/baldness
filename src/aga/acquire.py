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


def _download_resumable(url: str, dest: Path, http: httpx.Client, log) -> None:
    """Download to a local scratch file, resuming after every dropped connection.

    The EBI mirror routinely drops or stalls connections partway through a file, and the
    laptop may sleep mid-transfer. Restarting from zero each time may never finish, so
    each retry asks only for the bytes still missing (an HTTP Range request).

    A partial file is only ever continued if the server still reports the same ETag and
    size it had when the partial was started (kept in a ``.meta`` sidecar); otherwise it
    is discarded. The finished file is hashed by the caller, and compared with the
    publisher's checksum where one exists.
    """
    meta_path = dest.with_name(dest.name + ".meta")
    dest.parent.mkdir(parents=True, exist_ok=True)
    head = None
    for attempt in range(1, MAX_STALLS + 1):
        try:
            head = http.head(url).raise_for_status()
            break
        except httpx.HTTPError as exc:
            log(f"retry  HEAD {_short(url)}: {exc!r}", flush=True)
            time.sleep(min(60, 2**attempt))
    if head is None:
        raise AcquisitionError(f"{url}: HEAD failed {MAX_STALLS} times")
    total = int(head.headers["content-length"])
    identity = {"etag": head.headers.get("etag"), "size": total}
    if not (dest.exists() and meta_path.exists() and json.loads(meta_path.read_text()) == identity):
        dest.unlink(missing_ok=True)
        meta_path.write_text(json.dumps(identity))
    stalls = 0
    while True:
        have = dest.stat().st_size if dest.exists() else 0
        if have == total:
            break
        if have > total:
            raise AcquisitionError(f"{url}: scratch file larger than the source")
        try:
            headers = {"Range": f"bytes={have}-"}
            if identity["etag"]:
                headers["If-Range"] = identity["etag"]
            with http.stream("GET", url, headers=headers) as response:
                response.raise_for_status()
                if response.status_code != 206:
                    raise AcquisitionError(f"no partial content (HTTP {response.status_code})")
                if response.headers.get("content-encoding", "identity") != "identity":
                    raise AcquisitionError("server applied a content encoding; sizes unreliable")
                span = response.headers["content-range"]  # "bytes have-last/total"
                if not span.startswith(f"bytes {have}-") or int(span.rsplit("/", 1)[1]) != total:
                    raise AcquisitionError(f"unexpected Content-Range {span!r}")
                with dest.open("ab") as out:
                    for chunk in response.iter_raw(chunk_size=1 << 20):
                        out.write(chunk)
        except (httpx.HTTPError, AcquisitionError) as exc:
            progressed = (dest.stat().st_size if dest.exists() else 0) > have
            stalls = 0 if progressed else stalls + 1
            if stalls >= MAX_STALLS:
                log(f"FAILED {_short(url)}: {exc!r}", flush=True)
                raise AcquisitionError(
                    f"{url}: no progress in {MAX_STALLS} attempts: {exc}"
                ) from exc
            log(f"retry  {_short(url)} at {have:,}: {exc!r}", flush=True)
            time.sleep(min(60, 2 ** min(stalls + 1, 6)))


def _short(url: str) -> str:
    return "/".join(url.rsplit("/", 2)[-2:])


def _fetch_http(
    source: Source, url: str, filename: str, http: httpx.Client, s3, log=print
) -> LockEntry:
    bucket, key = config.raw_bucket(), _s3_key(source, filename)
    scratch = config.DATA_DIR / "tmp_download" / source.id / filename
    try:
        _download_resumable(url, scratch, http, log)
        with scratch.open("rb") as fh:
            reader = HashingReader(fh, label=url)
            while reader.read(1 << 22):
                pass
        _check_expected(source, reader.bytes_read, reader.md5)
        _upload_with_retry(s3, scratch, bucket, key, log)
    except AcquisitionError:
        raise  # keep the scratch file and its .meta: the next run resumes from them
    scratch.unlink()  # raw bytes do not stay on the laptop once they are in S3
    scratch.with_name(scratch.name + ".meta").unlink(missing_ok=True)
    return _entry(source, filename, url, reader.bytes_read, reader.sha256, reader.md5, key, s3)


def _upload_with_retry(s3, scratch: Path, bucket: str, key: str, log) -> None:
    """Upload to S3, retrying: a laptop that sleeps mid-upload must not lose the download."""
    for attempt in range(1, MAX_STALLS + 1):
        try:
            s3.upload_file(str(scratch), bucket, key)
            return
        except Exception as exc:  # noqa: BLE001 - boto raises several unrelated types
            log(f"retry  upload {key}: {exc!r}", flush=True)
            time.sleep(min(60, 2**attempt))
    raise AcquisitionError(f"upload of {key} failed {MAX_STALLS} times")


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
