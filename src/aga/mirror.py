"""Mirror of derived tables in S3.

Derived tables (everything under ``data/normalized`` and ``data/loci``) are built on
this computer because the pipeline needs fast local reads, but the copy of record is in
S3 under ``derived/``. The local ``data/`` directory is a cache: delete it and either
rebuild from raw (``aga normalize``, ``aga loci``) or fetch it back (``aga pull``).

Unlike raw data, derived data is not immutable: a rebuild overwrites it. The bucket is
versioned, so earlier builds remain recoverable.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

from aga import config
from aga.storage import s3_client

PREFIX = "derived/"
MIRRORED = (
    config.NORMALIZED_DIR,
    config.LOCI_DIR,
    config.DATA_DIR / "consistency",
    config.DATA_DIR / "evidence",
    config.DATA_DIR / "evidence_chembl",  # share-alike layer: its own prefix in S3 too
)


class MirrorError(RuntimeError):
    pass


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while block := fh.read(1 << 22):
            digest.update(block)
    return digest.hexdigest()


def _key(path: Path, data_dir: Path) -> str:
    return PREFIX + path.relative_to(data_dir).as_posix()


def _remote(s3, bucket: str) -> dict[str, int]:
    found: dict[str, int] = {}
    for page in s3.get_paginator("list_objects_v2").paginate(Bucket=bucket, Prefix=PREFIX):
        for obj in page.get("Contents", []):
            found[obj["Key"]] = obj["Size"]
    return found


def push(dirs=None, *, data_dir: Path | None = None, s3=None, bucket=None, log=print) -> dict:
    """Upload every derived file that S3 does not already hold with the same content.

    Only complete stage outputs are pushed: a directory without its ``_SUCCESS.json``
    marker (a build that failed or is running) is skipped and reported.
    """
    data_dir = data_dir or config.DATA_DIR
    s3, bucket = s3 or s3_client(), bucket or config.raw_bucket()
    dirs = [d for d in (dirs or MIRRORED) if d.exists()]
    remote = _remote(s3, bucket)
    counts = {"uploaded": 0, "unchanged": 0, "skipped_incomplete": 0}
    for top in dirs:
        for path in sorted(p for p in top.rglob("*") if p.is_file()):
            stage_dir = path.parent
            marked = any(
                any(
                    f.name == "_SUCCESS.json" or f.name.endswith("report.json")
                    for f in d.glob("*.json")
                )
                for d in (stage_dir, *stage_dir.parents)
                if top in (d, *d.parents)
            )
            if not marked:
                counts["skipped_incomplete"] += 1
                continue
            key, sha = _key(path, data_dir), _sha256(path)
            if remote.get(key) == path.stat().st_size:
                head = s3.head_object(Bucket=bucket, Key=key)
                if head.get("Metadata", {}).get("sha256") == sha:
                    counts["unchanged"] += 1
                    continue
            s3.upload_file(
                str(path),
                bucket,
                key,
                ExtraArgs={"Metadata": {"sha256": sha}, "ServerSideEncryption": "AES256"},
            )
            counts["uploaded"] += 1
    log(f"mirror {counts}", flush=True)
    return counts


def pull(*, data_dir: Path | None = None, s3=None, bucket=None, log=print) -> dict:
    """Fetch derived files that are missing locally or differ, verifying each checksum."""
    data_dir = data_dir or config.DATA_DIR
    s3, bucket = s3 or s3_client(), bucket or config.raw_bucket()
    counts = {"downloaded": 0, "unchanged": 0}
    for key in sorted(_remote(s3, bucket)):
        path = data_dir / key.removeprefix(PREFIX)
        want = s3.head_object(Bucket=bucket, Key=key).get("Metadata", {}).get("sha256")
        if want is None:
            raise MirrorError(f"{key} has no recorded sha256; it was not written by `aga`")
        if path.exists() and _sha256(path) == want:
            counts["unchanged"] += 1
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_name(path.name + ".part")
        s3.download_file(bucket, key, str(tmp))
        if _sha256(tmp) != want:
            tmp.unlink()
            raise MirrorError(f"{key}: downloaded bytes do not match the recorded sha256")
        tmp.replace(path)
        counts["downloaded"] += 1
    log(f"pull {counts}", flush=True)
    return counts
