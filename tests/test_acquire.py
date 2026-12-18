from __future__ import annotations

import hashlib
import json

import httpx
import pytest

from aga import acquire
from aga.acquire import AcquisitionError

PAYLOAD = bytes(range(256)) * 400  # 102,400 bytes
URL = "https://example.org/dir/file.parquet"
PART = 40_000  # three parts: 40,000 + 40,000 + 22,400


class FlakyServer:
    """Serves Range requests a slice at a time and fails on a schedule."""

    def __init__(self, payload=PAYLOAD, slice_size=15_000, fail_on=(), etag='"v1"'):
        self.payload, self.slice_size, self.etag = payload, slice_size, etag
        self.fail_on = set(fail_on)
        self.gets = 0
        self.ranges: list[int] = []

    def __call__(self, request: httpx.Request) -> httpx.Response:
        headers = {"etag": self.etag, "content-length": str(len(self.payload))}
        if request.method == "HEAD":
            return httpx.Response(200, headers=headers)
        self.gets += 1
        if self.gets in self.fail_on:
            raise httpx.ReadTimeout("stalled", request=request)
        start, end = (int(x) for x in request.headers["range"].removeprefix("bytes=").split("-"))
        self.ranges.append(start)
        body = self.payload[start : min(end + 1, start + self.slice_size)]
        span = f"bytes {start}-{start + len(body) - 1}/{len(self.payload)}"
        return httpx.Response(
            206, stream=httpx.ByteStream(body), headers={"etag": self.etag, "content-range": span}
        )


class FakeS3:
    """Just enough of S3 multipart upload to test resuming."""

    def __init__(self, fail_uploads=()):
        self.uploads: dict[str, dict[int, bytes]] = {}
        self.objects: dict[str, bytes] = {}
        self.aborted: list[str] = []
        self.part_calls = 0
        self.fail_uploads = set(fail_uploads)

    def create_multipart_upload(self, **kw):
        upload_id = f"u{len(self.uploads) + 1}"
        self.uploads[upload_id] = {}
        return {"UploadId": upload_id}

    def upload_part(self, *, UploadId, PartNumber, Body, **kw):
        self.part_calls += 1
        if self.part_calls in self.fail_uploads:
            raise ConnectionError("asleep")
        self.uploads[UploadId][PartNumber] = Body
        return {"ETag": f"e{PartNumber}"}

    def list_parts(self, *, UploadId, **kw):
        parts = self.uploads[UploadId]
        return {
            "Parts": [
                {"PartNumber": n, "Size": len(b), "ETag": f"e{n}"} for n, b in sorted(parts.items())
            ]
        }

    def complete_multipart_upload(self, *, Key, UploadId, MultipartUpload, **kw):
        parts = self.uploads[UploadId]
        self.objects[Key] = b"".join(parts[p["PartNumber"]] for p in MultipartUpload["Parts"])

    def abort_multipart_upload(self, *, UploadId, **kw):
        self.aborted.append(UploadId)


@pytest.fixture(autouse=True)
def fast(monkeypatch):
    monkeypatch.setattr(acquire.time, "sleep", lambda s: None)
    monkeypatch.setattr(acquire, "PART_SIZE", PART)


def quiet(*a, **k):
    pass


def stream(server, s3, state_path, log=quiet):
    with httpx.Client(transport=httpx.MockTransport(server)) as http:
        acquire._stream_to_s3(URL, "bucket", "raw/k", state_path, http, s3, log)


def test_file_reaches_s3_intact_despite_dropped_connections(tmp_path):
    server, s3 = FlakyServer(fail_on={2, 5}), FakeS3()
    messages: list[str] = []
    stream(server, s3, tmp_path / "s.json", lambda *a, **k: messages.append(a[0]))
    assert hashlib.sha256(s3.objects["raw/k"]).digest() == hashlib.sha256(PAYLOAD).digest()
    assert sorted(set(server.ranges)) == server.ranges  # never went back to re-fetch bytes
    assert sum(m.startswith("retry") for m in messages) == 2


def test_no_file_bytes_are_written_to_disk(tmp_path):
    stream(FlakyServer(), FakeS3(), tmp_path / "s.json")
    files = [f for f in tmp_path.rglob("*") if f.is_file()]
    assert [f.name for f in files] == ["s.json"]
    assert files[0].stat().st_size < 300  # bookkeeping only


def test_interrupted_run_continues_from_the_parts_s3_already_holds(tmp_path):
    state, s3 = tmp_path / "s.json", FakeS3()
    # First run: part 1 arrives, then the server goes away for good.
    with pytest.raises(AcquisitionError, match="no progress"):
        stream(FlakyServer(fail_on=set(range(4, 500))), s3, state)
    assert list(s3.uploads["u1"]) == [1] and "raw/k" not in s3.objects
    server = FlakyServer()
    stream(server, s3, state)
    assert s3.objects["raw/k"] == PAYLOAD
    assert min(server.ranges) == PART  # part 1 was not downloaded again
    assert list(s3.uploads) == ["u1"]  # same upload continued


def test_partial_upload_is_abandoned_if_the_source_file_changed(tmp_path):
    state, s3 = tmp_path / "s.json", FakeS3()
    with pytest.raises(AcquisitionError):
        stream(FlakyServer(fail_on=set(range(4, 500)), etag='"old"'), s3, state)
    new_payload = PAYLOAD[::-1]
    stream(FlakyServer(payload=new_payload, etag='"new"'), s3, state)
    assert s3.objects["raw/k"] == new_payload  # no splice of old and new bytes
    assert s3.aborted == ["u1"]


def test_failed_part_upload_is_retried_without_refetching(tmp_path):
    server, s3 = FlakyServer(), FakeS3(fail_uploads={1, 2})
    stream(server, s3, tmp_path / "s.json")
    assert s3.objects["raw/k"] == PAYLOAD
    assert server.ranges.count(0) == 1


def test_completed_upload_is_not_repeated(tmp_path):
    state, s3 = tmp_path / "s.json", FakeS3()
    stream(FlakyServer(), s3, state)
    assert json.loads(state.read_text())["completed"] is True
    server = FlakyServer()
    stream(server, s3, state)  # e.g. the hashing step failed and the run was restarted
    assert server.gets == 0


def test_gives_up_only_after_repeated_zero_progress(tmp_path):
    server = FlakyServer(fail_on=set(range(1, 1000)))
    with pytest.raises(AcquisitionError, match="no progress"):
        stream(server, FakeS3(), tmp_path / "s.json")
    assert server.gets == acquire.MAX_STALLS


def test_s3_calls_are_retried():
    calls = []

    def flaky():
        calls.append(1)
        if len(calls) < 3:
            raise ConnectionError("asleep")
        return "done"

    assert acquire._s3_retry("x", flaky, quiet) == "done" and len(calls) == 3


def test_listing_keeps_only_parquet_files():
    html = (
        '<a href="../">up</a><a href="00000001.parquet">x</a>'
        '<a href="00000000.parquet">y</a><a href="_SUCCESS">s</a>'
    )
    with httpx.Client(
        transport=httpx.MockTransport(lambda r: httpx.Response(200, text=html))
    ) as http:
        assert acquire.list_http_dir(URL, http) == ["00000000.parquet", "00000001.parquet"]
    with httpx.Client(
        transport=httpx.MockTransport(lambda r: httpx.Response(200, text="none"))
    ) as http:
        with pytest.raises(AcquisitionError, match="no parquet"):
            acquire.list_http_dir(URL, http)
