from __future__ import annotations

import gzip
import io

import polars as pl
import pytest

from aga import sumstats
from aga.parsers import panukb
from aga.parsers.panukb import PanUkbFormatError, PanUkbStats

# Files 1-3 carry six ancestries; file 4 carries four. Column ORDER therefore differs,
# which is the trap: the EUR beta is column 27 in one layout and 19 in the other.
ANC6 = ["AFR", "AMR", "CSA", "EAS", "EUR", "MID"]
ANC4 = ["AFR", "EAS", "EUR", "MID"]


def header(ancestries: list[str]) -> list[str]:
    cols = [
        "chr",
        "pos",
        "ref",
        "alt",
        "af_cases_meta",
        "af_controls_meta",
        "beta_meta",
        "se_meta",
        "neglog10_pval_meta",
        "neglog10_pval_heterogeneity",
    ]
    for stem in ("af_cases", "af_controls", "beta", "se", "neglog10_pval", "low_confidence"):
        cols += [f"{stem}_{a}" for a in ancestries]
    return cols


def make_rows(ancestries: list[str], records: list[dict]) -> bytes:
    cols = header(ancestries)
    lines = []
    for rec in records:
        # Every non-EUR cell gets a decoy value so reading the wrong column is visible.
        row = {c: "9.99" for c in cols}
        row.update({c: "false" for c in cols if c.startswith("low_confidence")})
        row.update({k: str(v) for k, v in rec.items()})
        lines.append("\t".join(row[c] for c in cols))
    return ("\n".join(lines) + "\n").encode()


RECORDS = [
    {
        "chr": "1",
        "pos": 2023854,
        "ref": "G",
        "alt": "A",
        "af_cases_EUR": 0.30,
        "af_controls_EUR": 0.31,
        "beta_EUR": 0.02,
        "se_EUR": 0.01,
        "neglog10_pval_EUR": 1.34,
        "low_confidence_EUR": "false",
    },
    {
        "chr": "X",
        "pos": 66670566,
        "ref": "C",
        "alt": "A",
        "af_cases_EUR": 0.06,
        "af_controls_EUR": 0.08,
        "beta_EUR": -0.4,
        "se_EUR": 0.01,
        "neglog10_pval_EUR": 300,
        "low_confidence_EUR": "false",
    },
    {
        "chr": "2",
        "pos": 5000000,
        "ref": "T",
        "alt": "TA",
        "af_cases_EUR": "NA",
        "af_controls_EUR": "NA",
        "beta_EUR": "NA",
        "se_EUR": "NA",
        "neglog10_pval_EUR": "NA",
        "low_confidence_EUR": "NA",
    },
    {
        "chr": "3",
        "pos": 5000000,
        "ref": "T",
        "alt": "C",
        "af_cases_EUR": 0.0001,
        "af_controls_EUR": 0.0001,
        "beta_EUR": 1.5,
        "se_EUR": 1.2,
        "neglog10_pval_EUR": 0.7,
        "low_confidence_EUR": "true",
    },
]


@pytest.mark.parametrize("ancestries", [ANC6, ANC4])
def test_eur_columns_are_found_by_name_in_both_layouts(chain, ancestries):
    cols = panukb.parse_header("\t".join(header(ancestries)).encode())
    assert len(cols) == (46 if ancestries is ANC6 else 34)
    raw = panukb.read_raw_chunk(make_rows(ancestries, RECORDS), cols)
    stats = PanUkbStats()
    out = panukb.normalize_chunk(raw, 4, chain, stats)
    sumstats.validate(out.select(list(sumstats.SCHEMA)), context="fixture")
    assert out["beta"].to_list() == [0.02, -0.4, 1.5]  # never the 9.99 decoys
    assert stats.rows == 4
    assert stats.rows_without_eur_result == 1
    assert stats.rows_low_confidence == 1
    assert out["low_confidence"].to_list() == [False, False, True]


def test_alt_is_the_effect_allele_and_positions_are_lifted(chain):
    cols = header(ANC6)
    out = panukb.normalize_chunk(
        panukb.read_raw_chunk(make_rows(ANC6, RECORDS), cols), 1, chain, PanUkbStats()
    )
    row = out.filter(pl.col("chrom") == "1").row(0, named=True)
    assert (row["effect_allele"], row["other_allele"]) == ("A", "G")
    assert (row["pos"], row["pos_source"]) == (2_092_415, 2_023_854)
    assert row["study"] == "panukb_2395_1"
    assert row["source_variant_id"] == "1:2023854:G:A"
    assert row["z"] == pytest.approx(2.0)
    x = out.filter(pl.col("chrom") == "X").row(0, named=True)
    assert x["pos"] == 67_450_724 and x["is_par"] is False


def test_pattern_1_sign_is_reversed_and_middle_patterns_have_none():
    assert panukb.RISK_SIGN == {1: -1, 2: None, 3: None, 4: 1}
    with pytest.raises(PanUkbFormatError):
        panukb.study_label(5)


def test_missing_required_column_fails():
    cols = [c for c in header(ANC6) if c != "beta_EUR"]
    with pytest.raises(PanUkbFormatError, match="beta_EUR"):
        panukb.parse_header("\t".join(cols).encode())


@pytest.mark.parametrize(
    ("override", "match"),
    [
        ({"chr": "23"}, "chromosome"),
        ({"chr": "chr1"}, "chromosome"),
        ({"alt": "N"}, "non-DNA"),
        ({"alt": "<DEL>"}, "non-DNA"),
        ({"low_confidence_EUR": "maybe"}, "low_confidence"),
    ],
)
def test_unexpected_values_fail_loudly(chain, override, match):
    rec = {**RECORDS[0], **override}
    raw = panukb.read_raw_chunk(make_rows(ANC6, [rec]), header(ANC6))
    with pytest.raises(PanUkbFormatError, match=match):
        panukb.normalize_chunk(raw, 1, chain, PanUkbStats())


def test_bgzip_style_multi_member_gzip_is_read_whole():
    # bgzip writes many concatenated gzip members. A reader that stops after the first
    # member would silently return a fraction of the file.
    part1, part2 = b"line1\nline2\n", b"line3\n"
    blob = gzip.compress(part1) + gzip.compress(part2)
    assert gzip.GzipFile(fileobj=io.BytesIO(blob)).read() == part1 + part2


def test_mirrored_insertion_and_deletion_are_kept_but_taken_out_of_joins():
    from aga import sumstats

    df = pl.DataFrame(
        {
            "chrom": ["1"] * 6,
            "pos": [100, 100, 200, 200, 300, 400],
            "effect_allele": ["AGATG", "A", "T", "T", "C", None],
            "other_allele": ["A", "AGATG", "C", "C", "G", None],
            "allele_status": ["ok", "ok", "ok", "ok", "ok", "placeholder"],
        }
    )
    out = sumstats.mark_mirror_pairs(df)
    assert out["allele_status"].to_list() == [
        "mirror_pair", "mirror_pair",  # insertion and matching deletion: both real
        "ok", "ok",  # the same variant twice in one orientation: still a duplicate
        "ok", "placeholder",
    ]  # fmt: skip
    dups = sumstats.duplicate_keys(out)
    assert dups["pos"].to_list() == [200, 200]  # only the true duplicate is rejected
