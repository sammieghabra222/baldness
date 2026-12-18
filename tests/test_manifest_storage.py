from __future__ import annotations

import hashlib
import io

import pytest

from aga import manifest
from aga.manifest import LockEntry
from aga.storage import ChecksumMismatch, HashingReader


def write_sources(tmp_path, body: str):
    path = tmp_path / "sources.toml"
    path.write_text(body)
    return path


GOOD = """
[[source]]
id = "a"
kind = "http"
url = "https://example.org/a.tsv"
version = "v1"
license = "CC0 1.0"
build = "GRCh37"
expected_size = 10
"""


def test_load_sources_reads_declared_fields(tmp_path):
    (src,) = manifest.load_sources(write_sources(tmp_path, GOOD))
    assert (src.id, src.kind, src.build, src.expected_size) == ("a", "http", "GRCh37", 10)
    assert src.expected_md5 is None


@pytest.mark.parametrize(
    ("body", "match"),
    [
        (GOOD.replace('license = "CC0 1.0"\n', ""), "license"),  # licence is mandatory
        (GOOD.replace('version = "v1"\n', ""), "version"),
        (GOOD.replace('kind = "http"', 'kind = "ftp"'), "unknown kind"),
        (GOOD + GOOD, "duplicate source id"),
    ],
)
def test_load_sources_rejects_incomplete_or_ambiguous_declarations(tmp_path, body, match):
    with pytest.raises(ValueError, match=match):
        manifest.load_sources(write_sources(tmp_path, body))


def entry(source_id: str, filename: str) -> LockEntry:
    return LockEntry(
        source_id=source_id,
        filename=filename,
        url="https://example.org/" + filename,
        access_date="2026-12-17",
        version="v1",
        license="CC0 1.0",
        build="GRCh38",
        size=3,
        sha256="ab" * 32,
        md5="cd" * 16,
        s3_key=f"raw/{source_id}/{filename}",
        s3_version_id="v",
    )


def test_lock_round_trips_and_is_byte_stable(tmp_path):
    path = tmp_path / "manifest.lock.json"
    entries = {
        e.key: e for e in (entry("b", "2.parquet"), entry("a", "x"), entry("b", "1.parquet"))
    }
    manifest.save_lock(entries, path)
    first = path.read_bytes()
    loaded = manifest.load_lock(path)
    assert loaded == entries
    manifest.save_lock(dict(reversed(list(loaded.items()))), path)
    assert path.read_bytes() == first  # insertion order must not change the file
    done = {"b": 2}
    assert [e.filename for e in manifest.entries_for("b", loaded, done)] == [
        "1.parquet",
        "2.parquet",
    ]


def test_partially_fetched_source_cannot_be_read(tmp_path):
    path = tmp_path / "manifest.lock.json"
    entries = {e.key: e for e in (entry("b", "1.parquet"), entry("b", "2.parquet"))}
    manifest.save_lock(entries, path, complete={})
    lock = manifest.load_lock(path)
    with pytest.raises(KeyError, match="incomplete"):
        manifest.entries_for("b", lock, manifest.load_complete(path))  # never marked complete
    with pytest.raises(KeyError, match="incomplete"):
        manifest.entries_for("b", lock, {"b": 3})  # one of three files missing
    manifest.save_lock(entries, path, complete={"b": 2})
    assert len(manifest.entries_for("b", lock, manifest.load_complete(path))) == 2
    manifest.save_lock(entries, path)  # saving again must not forget completeness
    assert manifest.load_complete(path) == {"b": 2}


def test_reading_a_source_without_a_manifest_entry_is_refused(tmp_path):
    with pytest.raises(KeyError, match="must not be read"):
        manifest.entries_for("missing", {}, {})
    assert manifest.load_lock(tmp_path / "absent.json") == {}


def test_hashing_reader_hashes_what_passes_through():
    payload = b"immutable raw bytes" * 1000
    reader = HashingReader(io.BytesIO(payload), hashlib.sha256(payload).hexdigest(), "t")
    assert io.BufferedReader(reader, 4096).read() == payload
    assert reader.bytes_read == len(payload)
    assert reader.md5 == hashlib.md5(payload).hexdigest()
    reader.verify()


def test_hashing_reader_rejects_changed_bytes():
    payload = b"immutable raw bytes"
    reader = HashingReader(io.BytesIO(payload + b"!"), hashlib.sha256(payload).hexdigest(), "t")
    with pytest.raises(ChecksumMismatch, match="sha256"):
        io.BufferedReader(reader, 4096).read()


def test_hashing_reader_refuses_to_vouch_for_a_partial_read():
    payload = b"x" * 100
    reader = HashingReader(io.BytesIO(payload), hashlib.sha256(payload).hexdigest(), "t")
    reader.read(10)
    with pytest.raises(ChecksumMismatch, match="not fully read"):
        reader.verify()


class DroppingS3:
    """Serves an object in Range requests and breaks each connection after `per_conn` bytes."""

    def __init__(self, data: bytes, per_conn: int, short_by: int = 0):
        self.data, self.per_conn, self.short_by = data, per_conn, short_by
        self.ranges: list[int] = []

    def get_object(self, Bucket, Key, VersionId, Range=None):
        start = int(Range.removeprefix("bytes=").rstrip("-")) if Range else 0
        self.ranges.append(start)
        served = io.BytesIO(self.data[start : start + self.per_conn])

        class Body:
            def read(self, n):
                chunk = served.read(n)
                if not chunk:
                    raise TimeoutError("read timed out")
                return chunk

        return {"ContentLength": len(self.data) - start - self.short_by, "Body": Body()}


def test_s3_read_resumes_where_the_connection_dropped(monkeypatch):
    from aga import storage

    monkeypatch.setattr(storage.time, "sleep", lambda s: None)
    data = bytes(range(256)) * 40
    s3 = DroppingS3(data, per_conn=3000)
    body = storage.ResumingS3Body(s3, "b", "k", "v", len(data))
    reader = HashingReader(body, expected_sha256=hashlib.sha256(data).hexdigest(), label="k")
    assert io.BufferedReader(reader, buffer_size=1024).read() == data
    reader.verify()
    assert s3.ranges == [0, 3000, 6000, 9000]  # each reopen asks only for what is missing
    assert body.reopens == 3


def test_s3_read_gives_up_if_no_bytes_ever_arrive(monkeypatch):
    from aga import storage

    monkeypatch.setattr(storage.time, "sleep", lambda s: None)
    body = storage.ResumingS3Body(DroppingS3(b"abc", per_conn=0), "b", "k", "v", 3)
    with pytest.raises(TimeoutError):
        body.read(10)


def test_s3_object_of_the_wrong_size_is_refused(monkeypatch):
    from aga import storage

    body = storage.ResumingS3Body(DroppingS3(b"abcdef", 10, short_by=1), "b", "k", "v", 6)
    with pytest.raises(ChecksumMismatch, match="manifest size"):
        body.read(10)
