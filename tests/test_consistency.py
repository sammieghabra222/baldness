from __future__ import annotations

import polars as pl
import pytest

from aga import consistency


def yap(rows):
    return pl.DataFrame(
        [
            {"chrom": "1", "pos": pos, "effect_allele": ea, "other_allele": oa, "eaf": f,
             "z": z, "neglog10_p": 50.0, "allele_status": status}
            for pos, ea, oa, f, z, status in rows
        ]
    )  # fmt: skip


def pan(rows):
    return pl.DataFrame(
        [
            {"chrom": "1", "pos": pos, "effect_allele": ea, "other_allele": oa, "eaf": f,
             "z": z, "neglog10_p": 40.0, "allele_status": "ok", "low_confidence": False}
            for pos, ea, oa, f, z in rows
        ]
    )  # fmt: skip


def test_variants_are_aligned_to_the_yap_effect_allele_before_comparison():
    y = yap([(100, "A", "G", 0.2, 9.0, "ok"), (200, "C", "T", 0.3, -8.0, "ok")])
    p = pan([(100, "A", "G", 0.21, 7.0), (200, "T", "C", 0.69, 6.0)])  # second one swapped
    out = consistency.compare_chromosome(y, p).sort("pos")
    assert out["allele_check"].to_list() == ["confirmed", "confirmed"]
    assert out["pan_alleles_swapped"].to_list() == [False, True]
    assert out["pan_eaf"].to_list() == pytest.approx([0.21, 0.31])
    assert out["pan_z"].to_list() == [7.0, -6.0]
    report = consistency.summarize(out, expected_sign=1)
    assert report["sign_agreement_among_those"] == 1.0
    assert report["frequency_agreement"] == 1.0
    consistency.assert_consistent(report, "test")


def test_allele_check_distinguishes_confirmed_conflict_and_unchecked():
    y = yap(
        [
            (100, "A", "G", 0.2, 9.0, "ok"),
            (200, "A", "C", 0.2, 9.0, "ok"),  # Pan-UKB has other alleles here
            (300, "A", "G", 0.2, 9.0, "ok"),  # Pan-UKB has nothing here
            (400, "A", "G", 0.2, 9.0, "ok"),  # matches only on the opposite strand
            (500, None, None, 0.2, 9.0, "placeholder"),  # unusable alleles: not compared
        ]
    )
    p = pan([(100, "G", "A", 0.8, -7.0), (200, "A", "G", 0.2, 7.0), (400, "T", "C", 0.2, 7.0)])
    out = consistency.compare_chromosome(y, p).sort("pos")
    assert out["pos"].to_list() == [100, 200, 300, 400]
    assert out["allele_check"].to_list() == ["confirmed", "conflict", "unchecked", "conflict"]
    assert out["matches_opposite_strand"].to_list() == [False, False, False, True]


def test_a_sign_convention_bug_is_caught():
    y = yap([(100 * i, "A", "G", 0.2, 9.0, "ok") for i in range(1, 21)])
    p = pan([(100 * i, "A", "G", 0.2, 7.0) for i in range(1, 21)])
    out = consistency.compare_chromosome(y, p)
    consistency.assert_consistent(consistency.summarize(out, 1), "pattern 4")
    # Pattern 1 is "no hair loss": the same data must then show the opposite sign.
    with pytest.raises(consistency.ConsistencyError, match="sign agreement 0.0000"):
        consistency.assert_consistent(consistency.summarize(out, -1), "pattern 1")


def test_an_effect_allele_mixup_is_caught_by_frequency():
    y = yap([(100 * i, "A", "G", 0.2, 9.0, "ok") for i in range(1, 21)])
    p = pan([(100 * i, "A", "G", 0.8, 7.0) for i in range(1, 21)])  # frequency of the other allele
    report = consistency.summarize(consistency.compare_chromosome(y, p), 1)
    assert report["frequency_looks_mirrored"] == 20
    with pytest.raises(consistency.ConsistencyError, match="frequency agreement"):
        consistency.assert_consistent(report, "test")


def test_a_check_that_tested_nothing_does_not_pass():
    y = yap([(100, "A", "G", 0.2, 9.0, "ok")])
    p = pan([(999, "A", "G", 0.2, 7.0)])
    report = consistency.summarize(consistency.compare_chromosome(y, p), 1)
    with pytest.raises(consistency.ConsistencyError, match="nothing was tested"):
        consistency.assert_consistent(report, "test")
