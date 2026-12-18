"""Paths and machine-local settings."""

from __future__ import annotations

import os
import tomllib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SOURCES_TOML = REPO_ROOT / "manifest" / "sources.toml"
MANIFEST_LOCK = REPO_ROOT / "manifest" / "manifest.lock.json"
DATA_DIR = REPO_ROOT / "data"
NORMALIZED_DIR = DATA_DIR / "normalized"
LOCI_DIR = DATA_DIR / "loci"

#: The one genome build every normalized table is on.
CANONICAL_BUILD = "GRCh38"
#: The Open Targets release every Open Targets table must come from.
OPEN_TARGETS_RELEASE = "26.12"
#: Ensembl release behind the canonical gene index.
ENSEMBL_RELEASE = 116


def raw_bucket() -> str:
    """Name of the private S3 bucket holding raw data.

    Read from the AGA_RAW_BUCKET environment variable, else from the gitignored
    local.toml. There is deliberately no default: reading from the wrong bucket must
    be impossible.
    """
    env = os.environ.get("AGA_RAW_BUCKET")
    if env:
        return env
    local = REPO_ROOT / "local.toml"
    if not local.exists():
        raise RuntimeError("Set AGA_RAW_BUCKET or create local.toml with raw_bucket = '...'")
    return tomllib.loads(local.read_text())["raw_bucket"]
