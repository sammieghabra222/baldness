from __future__ import annotations

from pathlib import Path

import pytest

from aga.liftover import ChainMap

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture(scope="session")
def chain() -> ChainMap:
    """The real Ensembl GRCh37 -> GRCh38 chain file (285 KB, no usage restrictions)."""
    data = (FIXTURES / "GRCh37_to_GRCh38.chain.gz").read_bytes()
    return ChainMap.from_bytes(data, "GRCh37", "GRCh38")
