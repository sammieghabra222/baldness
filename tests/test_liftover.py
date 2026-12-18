from __future__ import annotations

import numpy as np
import pytest

from aga.genome import GenomeConventionError
from aga.liftover import (
    MAPPED,
    UNMAPPED_CHROM_CHANGED,
    UNMAPPED_GAP,
    UNMAPPED_NO_CHAIN,
    ChainMap,
)
from tests.conftest import FIXTURES

# Variants whose position in both builds was looked up on Ensembl on 2026-12-17.
KNOWN = [
    ("1", 2_023_854, 2_092_415),  # rs2292861
    ("1", 693_731, 758_351),  # rs12238997
    ("1", 9_952_607, 9_892_549),  # rs183171865
    ("X", 66_670_566, 67_450_724),  # rs28833542, near AR
    ("22", 51_237_712, 50_799_284),  # rs370652263
    ("1", 69_569, 69_569),  # rs2531267: same coordinate in both builds
]


@pytest.mark.parametrize(("chrom", "pos37", "pos38"), KNOWN)
def test_known_variants_convert_correctly(chain, chrom, pos37, pos38):
    new_pos, flipped, status = chain.lift(chrom, np.array([pos37]))
    assert status[0] == MAPPED
    assert new_pos[0] == pos38
    assert not flipped[0]


def test_agrees_with_independent_implementation(chain):
    """Cross-check 25,000 random positions against the `liftover` package."""
    from liftover import ChainFile

    other = ChainFile(str(FIXTURES / "GRCh37_to_GRCh38.chain.gz"), "hg19", "hg38", one_based=True)
    rng = np.random.default_rng(20261217)
    n_flipped = n_unmapped = 0
    for chrom, size in [("1", 249_250_621), ("7", 159_138_663), ("X", 155_270_560)]:
        positions = rng.integers(1, size, 8_000)
        new_pos, flipped, status = chain.lift(chrom, positions)
        for p, got, flip, st in zip(positions, new_pos, flipped, status, strict=True):
            hits = [h for h in other[chrom][int(p)] if h[0].removeprefix("chr") == chrom]
            if hits:
                assert st == MAPPED and got == hits[0][1], (chrom, p)
                assert flip == (hits[0][2] == "-"), (chrom, p)
            else:
                assert st != MAPPED and got == -1, (chrom, p)
        n_flipped += int(flipped.sum())
        n_unmapped += int((status != MAPPED).sum())
    # The sample must exercise both hard paths or the test proves little.
    assert n_flipped > 50
    assert n_unmapped > 500


MINI_CHAIN = b"""chain 1000 1 1000 + 100 400 1 2000 + 1100 1400 1
100 50 50
150

chain 900 1 1000 + 500 600 1 2000 - 200 300 2
100

chain 800 1 1000 + 700 800 2 3000 + 10 110 3
100

chain 700 chr1 1000 + 100 400 1 2000 + 1100 1400 4
300

chain 600 HSCHR1_1_CTG31 1000 + 0 10 CHR_HSCHR1_1_CTG31 1000 + 0 10 5
10
"""


@pytest.fixture
def mini() -> ChainMap:
    return ChainMap.from_bytes(MINI_CHAIN, "A", "B")


def test_forward_block_offsets(mini):
    # Source 0-based [100,200) -> target [1100,1200); gap of 50; [250,400) -> [1250,1400).
    new_pos, flipped, status = mini.lift("1", np.array([101, 200, 251, 400]))
    assert status.tolist() == [MAPPED] * 4
    assert new_pos.tolist() == [1101, 1200, 1251, 1400]
    assert not flipped.any()


def test_gap_and_outside_are_reported_not_moved(mini):
    new_pos, _, status = mini.lift("1", np.array([50, 201, 250, 401, 999]))
    assert status.tolist() == [UNMAPPED_GAP] * 5
    assert new_pos.tolist() == [-1] * 5


def test_reverse_strand_block_flips_and_mirrors(mini):
    # Source 0-based [500,600) maps to reverse-strand [200,300) of a 2000-long target.
    # Source 0-based 500 -> reverse 200 -> forward 2000-1-200 = 1799 -> 1-based 1800.
    new_pos, flipped, status = mini.lift("1", np.array([501, 600]))
    assert status.tolist() == [MAPPED, MAPPED]
    assert new_pos.tolist() == [1800, 1701]
    assert flipped.tolist() == [True, True]


def test_chromosome_change_is_rejected(mini):
    new_pos, _, status = mini.lift("1", np.array([750]))
    assert status[0] == UNMAPPED_CHROM_CHANGED
    assert new_pos[0] == -1


def test_chromosome_without_chains(mini):
    _, _, status = mini.lift("5", np.array([10]))
    assert status[0] == UNMAPPED_NO_CHAIN
    with pytest.raises(GenomeConventionError):
        mini.lift("chr1", np.array([10]))


def test_duplicate_named_and_patch_chains_are_ignored(mini):
    # The chr1 duplicate and the patch scaffold must not add blocks.
    assert mini.chromosomes == ("1",)


def test_overlapping_source_blocks_fail_on_load():
    overlapping = (
        b"chain 1 1 1000 + 0 100 1 1000 + 0 100 1\n100\n\n"
        b"chain 1 1 1000 + 50 150 1 1000 + 500 600 2\n100\n"
    )
    with pytest.raises(GenomeConventionError, match="overlap"):
        ChainMap.from_bytes(overlapping, "A", "B")
