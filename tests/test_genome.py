from __future__ import annotations

import math

import numpy as np
import polars as pl
import pytest

from aga import genome
from aga.genome import GenomeConventionError


@pytest.mark.parametrize(
    ("label", "want"),
    [
        (7, "7"),
        ("7", "7"),
        ("chr7", "7"),
        ("chrX", "X"),
        ("chrx", "X"),  # Open Targets 26.12 API spelling
        ("23", "X"),  # PLINK / BOLT-LMM
        ("chrmt", "MT"),
        ("M", "MT"),
        (" 12 ", "12"),
    ],
)
def test_normalize_chrom_accepts_known_spellings(label, want):
    assert genome.normalize_chrom(label) == want


@pytest.mark.parametrize("label", ["25", "0", "chrUn_gl000220", "HSCHR1_1_CTG31", "", "XY"])
def test_normalize_chrom_rejects_everything_else(label):
    # 25 (pseudo-autosomal) is rejected on purpose: callers must handle it explicitly.
    with pytest.raises(GenomeConventionError):
        genome.normalize_chrom(label)


def test_normalize_chrom_expr_matches_scalar_and_nulls_unknowns():
    labels = ["1", "chr2", "chrx", "23", "25", "junk"]
    out = pl.DataFrame({"c": labels}).select(genome.normalize_chrom_expr("c"))["c"].to_list()
    assert out == ["1", "2", "X", "X", None, None]


def test_reverse_complement():
    assert genome.reverse_complement("A") == "T"
    assert genome.reverse_complement("ACG") == "CGT"
    with pytest.raises(GenomeConventionError):
        genome.reverse_complement("Y")
    df = pl.DataFrame({"a": ["A", "ACG", "TTG"]})
    assert df.select(genome.reverse_complement_expr("a"))["a"].to_list() == ["T", "CGT", "CAA"]


def test_palindromic():
    assert genome.is_palindromic("A", "T")
    assert genome.is_palindromic("G", "C")
    assert not genome.is_palindromic("A", "G")
    assert not genome.is_palindromic("AT", "A")


def test_neglog10_p_matches_known_values_and_survives_the_far_tail():
    got = genome.neglog10_p_from_z(np.array([0.0, 1.959964, -1.959964, 5.326724]))
    assert got[0] == pytest.approx(0.0, abs=1e-12)
    assert got[1] == pytest.approx(-math.log10(0.05), abs=1e-5)
    assert got[2] == pytest.approx(got[1])  # two-sided
    assert got[3] == pytest.approx(7.0, abs=1e-4)
    # Yap's rs28833542: beta -0.256161, se 0.00408435, published p 9.0E-857.
    far = genome.neglog10_p_from_z(np.array([-0.256161 / 0.00408435]))[0]
    assert np.isfinite(far)
    assert far == pytest.approx(856.05, abs=0.1)


def test_par_regions_differ_by_build():
    df = pl.DataFrame(
        {"chrom": ["X", "X", "X", "1"], "pos": [2_699_000, 2_750_000, 60_000_000, 100]}
    )
    in37 = df.select(genome.in_par_expr("GRCh37"))["chrom"].to_list()
    in38 = df.select(genome.in_par_expr("GRCh38"))["chrom"].to_list()
    assert in37 == [True, False, False, False]
    assert in38 == [True, True, False, False]
    with pytest.raises(GenomeConventionError):
        genome.in_par_expr("hg19")
