"""The raw-data manifest.

Two files:

* ``manifest/sources.toml`` declares what we intend to fetch (written by hand).
* ``manifest/manifest.lock.json`` records what was actually fetched (written by
  ``aga acquire``): one entry per file with URL, access date, version, checksum, size,
  licence and where it sits in S3.

Nothing downstream may read a raw file that has no lock entry.
"""

from __future__ import annotations

import json
import tomllib
from dataclasses import asdict, dataclass, field
from pathlib import Path

from aga import config

VALID_KINDS = {"http", "http_dir", "s3"}
REQUIRED_SOURCE_KEYS = {"id", "kind", "url", "version", "license"}


@dataclass(frozen=True)
class Source:
    id: str
    kind: str
    url: str
    version: str
    license: str
    build: str | None = None
    expected_size: int | None = None
    expected_md5: str | None = None
    note: str | None = None


@dataclass(frozen=True)
class LockEntry:
    """One fetched file."""

    source_id: str
    filename: str
    url: str
    access_date: str  # UTC, YYYY-MM-DD
    version: str
    license: str
    build: str | None
    size: int
    sha256: str
    md5: str
    s3_key: str
    s3_version_id: str
    publisher_checksum: str | None = field(default=None)  # "md5:<hex>" when one exists

    @property
    def key(self) -> str:
        return f"{self.source_id}/{self.filename}"


def load_sources(path: Path | None = None) -> list[Source]:
    path = path or config.SOURCES_TOML
    raw = tomllib.loads(path.read_text())
    sources: list[Source] = []
    seen: set[str] = set()
    for item in raw.get("source", []):
        missing = REQUIRED_SOURCE_KEYS - item.keys()
        if missing:
            raise ValueError(f"source {item.get('id', '?')} is missing {sorted(missing)}")
        if item["kind"] not in VALID_KINDS:
            raise ValueError(f"source {item['id']}: unknown kind {item['kind']!r}")
        if item["id"] in seen:
            raise ValueError(f"duplicate source id {item['id']!r}")
        seen.add(item["id"])
        sources.append(Source(**item))
    return sources


def load_lock(path: Path | None = None) -> dict[str, LockEntry]:
    path = path or config.MANIFEST_LOCK
    if not path.exists():
        return {}
    data = json.loads(path.read_text())
    return {e["source_id"] + "/" + e["filename"]: LockEntry(**e) for e in data["files"]}


def load_complete(path: Path | None = None) -> dict[str, int]:
    """Sources whose every file has been fetched, with the file count.

    A multi-file source that was interrupted has some files in the lock and looks
    usable. Reading it would silently analyse part of a table, so a source may only be
    read once acquisition has marked it complete.
    """
    path = path or config.MANIFEST_LOCK
    if not path.exists():
        return {}
    return json.loads(path.read_text()).get("complete_sources", {})


def save_lock(
    entries: dict[str, LockEntry],
    path: Path | None = None,
    complete: dict[str, int] | None = None,
) -> None:
    """Write the lock file sorted by key so re-runs produce identical bytes."""
    path = path or config.MANIFEST_LOCK
    if complete is None:
        complete = load_complete(path)
    files = [asdict(entries[k]) for k in sorted(entries)]
    payload = {"schema": 2, "complete_sources": dict(sorted(complete.items())), "files": files}
    path.write_text(json.dumps(payload, indent=1, sort_keys=True) + "\n")


def entries_for(
    source_id: str,
    lock: dict[str, LockEntry] | None = None,
    complete: dict[str, int] | None = None,
) -> list[LockEntry]:
    """All lock entries for a source, sorted by filename.

    Fails if the source was never fetched, or was fetched only in part.
    """
    lock = lock if lock is not None else load_lock()
    complete = complete if complete is not None else load_complete()
    found = sorted((e for e in lock.values() if e.source_id == source_id), key=lambda e: e.filename)
    if not found:
        raise KeyError(
            f"no manifest entry for source {source_id!r}; run `aga acquire` first. "
            "Raw data without a manifest entry must not be read."
        )
    if complete.get(source_id) != len(found):
        raise KeyError(
            f"source {source_id!r} is incomplete: {len(found)} files in the manifest, "
            f"{complete.get(source_id)} recorded as the full set. Re-run `aga acquire`."
        )
    return found
