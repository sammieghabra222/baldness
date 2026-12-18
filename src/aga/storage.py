"""Reading raw data from S3, with the manifest as gatekeeper.

Raw objects are read by S3 version id (so a later overwrite cannot change what we read)
and hashed as they stream. If the bytes do not match the manifest's sha256 the read
fails at end of stream, before any result built from it is trusted.
"""

from __future__ import annotations

import hashlib
import io
import time
from typing import BinaryIO

import boto3

from aga import config
from aga.manifest import LockEntry


class ChecksumMismatch(RuntimeError):
    pass


class HashingReader(io.RawIOBase):
    """Wraps a binary stream, hashing every byte that passes through."""

    def __init__(self, raw: BinaryIO, expected_sha256: str | None = None, label: str = ""):
        self._raw = raw
        self._sha256 = hashlib.sha256()
        self._md5 = hashlib.md5()
        self._expected = expected_sha256
        self._label = label
        self.bytes_read = 0
        self._eof = False

    def readable(self) -> bool:
        return True

    def readinto(self, b) -> int:
        chunk = self._raw.read(len(b))
        n = len(chunk)
        if n == 0:
            self._eof = True
            self.verify()
            return 0
        b[:n] = chunk
        self._sha256.update(chunk)
        self._md5.update(chunk)
        self.bytes_read += n
        return n

    @property
    def sha256(self) -> str:
        return self._sha256.hexdigest()

    @property
    def md5(self) -> str:
        return self._md5.hexdigest()

    def verify(self) -> None:
        """Raise if the stream ended and the digest is not the expected one."""
        if self._expected is None:
            return
        if not self._eof:
            raise ChecksumMismatch(f"{self._label}: stream not fully read; cannot verify")
        if self.sha256 != self._expected:
            raise ChecksumMismatch(
                f"{self._label}: sha256 {self.sha256} != manifest {self._expected}"
            )


def s3_client():
    return boto3.client("s3")


class ResumingS3Body:
    """An S3 object's bytes as one stream that survives dropped connections.

    A long read breaks whenever the network blips or the laptop sleeps. Instead of
    failing a 30-minute job, the stream is reopened at the byte it had reached (an
    S3 Range request on the same object version). This cannot hide corruption: the
    caller hashes every byte and compares with the manifest at the end.
    """

    MAX_REOPENS_WITHOUT_PROGRESS = 20

    def __init__(self, client, bucket: str, key: str, version_id: str, size: int):
        self._client, self._bucket, self._key, self._version = client, bucket, key, version_id
        self._size = size
        self._offset = 0
        self._body = None
        self.reopens = 0

    def _open(self):
        kwargs = {"Bucket": self._bucket, "Key": self._key, "VersionId": self._version}
        if self._offset:
            kwargs["Range"] = f"bytes={self._offset}-"
        obj = self._client.get_object(**kwargs)
        if obj["ContentLength"] != self._size - self._offset:
            raise ChecksumMismatch(
                f"{self._key}: S3 offers {obj['ContentLength']} bytes from offset "
                f"{self._offset}, manifest size is {self._size}"
            )
        return obj["Body"]

    def read(self, n: int) -> bytes:
        if self._offset >= self._size:
            return b""
        failures = 0
        while True:
            try:
                if self._body is None:
                    self._body = self._open()
                chunk = self._body.read(n)
                if not chunk:
                    raise ConnectionError("stream ended before the object's full size")
                self._offset += len(chunk)
                return chunk
            except ChecksumMismatch:
                raise
            except Exception:  # noqa: BLE001 - botocore/urllib3 raise several unrelated types
                failures += 1
                self._body = None
                self.reopens += 1
                if failures >= self.MAX_REOPENS_WITHOUT_PROGRESS:
                    raise
                time.sleep(min(60, 2**failures))


def open_raw(entry: LockEntry, *, client=None) -> HashingReader:
    """Open a raw file for streaming. The caller must read it to the end."""
    client = client or s3_client()
    body = ResumingS3Body(
        client, config.raw_bucket(), entry.s3_key, entry.s3_version_id, entry.size
    )
    return HashingReader(body, expected_sha256=entry.sha256, label=entry.key)


def read_raw_bytes(entry: LockEntry, *, client=None) -> bytes:
    """Read a whole (small) raw file into memory, verifying its checksum."""
    reader = open_raw(entry, client=client)
    data = io.BufferedReader(reader, buffer_size=1 << 20).read()
    reader.verify()
    return data
