"""Reading raw data from S3, with the manifest as gatekeeper.

Raw objects are read by S3 version id (so a later overwrite cannot change what we read)
and hashed as they stream. If the bytes do not match the manifest's sha256 the read
fails at end of stream, before any result built from it is trusted.
"""

from __future__ import annotations

import hashlib
import io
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


def open_raw(entry: LockEntry, *, client=None) -> HashingReader:
    """Open a raw file for streaming. The caller must read it to the end."""
    client = client or s3_client()
    obj = client.get_object(
        Bucket=config.raw_bucket(), Key=entry.s3_key, VersionId=entry.s3_version_id
    )
    if obj["ContentLength"] != entry.size:
        raise ChecksumMismatch(
            f"{entry.key}: S3 size {obj['ContentLength']} != manifest {entry.size}"
        )
    return HashingReader(obj["Body"], expected_sha256=entry.sha256, label=entry.key)


def read_raw_bytes(entry: LockEntry, *, client=None) -> bytes:
    """Read a whole (small) raw file into memory, verifying its checksum."""
    reader = open_raw(entry, client=client)
    data = io.BufferedReader(reader, buffer_size=1 << 20).read()
    reader.verify()
    return data
