from __future__ import annotations

import hashlib
import json

import httpx
import pytest

from aga import acquire
from aga.acquire import AcquisitionError

PAYLOAD = bytes(range(256)) * 400  # 102,400 bytes
URL = "https://example.org/dir/file.parquet"


class FlakyServer:
    """Serves Range requests a slice at a time and fails on a schedule."""

    def __init__(self, payload=PAYLOAD, slice_size=30_000, fail_on=(), etag='"v1"'):
        self.payload, self.slice_size, self.fail_on, self.etag = (
            payload,
            slice_size,
            set(fail_on),
            etag,
        )
        self.gets = 0
        self.ranges: list[int] = []

    def __call__(self, request: httpx.Request) -> httpx.Response:
        headers = {"etag": self.etag, "content-length": str(len(self.payload))}
        if request.method == "HEAD":
            return httpx.Response(200, headers=headers)
        self.gets += 1
        if self.gets in self.fail_on:
            raise httpx.ReadTimeout("stalled", request=request)
        start = int(request.headers["range"].removeprefix("bytes=").rstrip("-"))
        self.ranges.append(start)
        body = self.payload[start : start + self.slice_size]
        span = f"bytes {start}-{start + len(body) - 1}/{len(self.payload)}"
        return httpx.Response(
            206, stream=httpx.ByteStream(body), headers={"etag": self.etag, "content-range": span}
        )


@pytest.fixture(autouse=True)
def no_sleep(monkeypatch):
    monkeypatch.setattr(acquire.time, "sleep", lambda s: None)


def download(server, dest, messages=None):
    log = (
        (lambda *a, **k: messages.append(a[0])) if messages is not None else (lambda *a, **k: None)
    )
    with httpx.Client(transport=httpx.MockTransport(server)) as http:
        acquire._download_resumable(URL, dest, http, log)


def test_download_resumes_from_where_each_connection_broke(tmp_path):
    server = FlakyServer(fail_on={2, 3})
    dest = tmp_path / "f"
    messages: list[str] = []
    download(server, dest, messages)
    assert hashlib.sha256(dest.read_bytes()).digest() == hashlib.sha256(PAYLOAD).digest()
    assert server.ranges == [0, 30_000, 60_000, 90_000]  # never restarted from zero
    assert sum(m.startswith("retry") for m in messages) == 2
    assert (tmp_path / "f.meta").exists()  # kept until the upload succeeds


def test_partial_file_is_continued_by_a_later_run(tmp_path):
    dest = tmp_path / "f"
    with pytest.raises(AcquisitionError):
        download(FlakyServer(fail_on=set(range(2, 200))), dest)
    assert dest.stat().st_size == 30_000 and (tmp_path / "f.meta").exists()
    server = FlakyServer()
    download(server, dest)
    assert dest.read_bytes() == PAYLOAD
    assert server.ranges[0] == 30_000


def test_partial_file_is_discarded_if_the_source_changed(tmp_path):
    dest = tmp_path / "f"
    dest.write_bytes(b"x" * 30_000)  # stale bytes from an older version of the file
    (tmp_path / "f.meta").write_text(json.dumps({"etag": '"old"', "size": len(PAYLOAD)}))
    server = FlakyServer(etag='"v1"')
    download(server, dest)
    assert dest.read_bytes() == PAYLOAD
    assert server.ranges[0] == 0


def test_partial_file_without_provenance_is_discarded(tmp_path):
    dest = tmp_path / "f"
    dest.write_bytes(b"x" * 30_000)
    server = FlakyServer()
    download(server, dest)
    assert dest.read_bytes() == PAYLOAD and server.ranges[0] == 0


def test_gives_up_only_after_repeated_zero_progress(tmp_path):
    server = FlakyServer(fail_on=set(range(1, 1000)))
    with pytest.raises(AcquisitionError, match="no progress"):
        download(server, tmp_path / "f")
    assert server.gets == acquire.MAX_STALLS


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


def test_finished_download_is_not_fetched_again_if_the_upload_failed(tmp_path):
    dest = tmp_path / "f"
    download(FlakyServer(), dest)
    server = FlakyServer()
    download(server, dest)  # the next run, after a failed upload
    assert server.gets == 0 and dest.read_bytes() == PAYLOAD


def test_upload_is_retried(tmp_path):
    class S3:
        calls = 0

        def upload_file(self, *a):
            self.calls += 1
            if self.calls < 3:
                raise ConnectionError("asleep")

    s3 = S3()
    acquire._upload_with_retry(s3, tmp_path / "f", "b", "k", lambda *a, **k: None)
    assert s3.calls == 3
