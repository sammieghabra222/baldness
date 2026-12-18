from __future__ import annotations

import io
import zipfile

import numpy as np
import polars as pl
import pytest

from aga import sumstats
from aga.parsers import yap
from aga.parsers.yap import YapFormatError, YapStats

# Rows modelled on the real file (values for the first and X rows are real).
ROWS = [
    # SNP, CHR, BP, GENPOS, A1, A0, A1FREQ, F_MISS, BETA, SE, P_INF, P
    (
        "rs3107975",
        1,
        55326,
        0,
        "C",
        "T",
        0.00146211,
        0.0240154,
        -0.0281347,
        0.040304,
        "4.9E-01",
        "4.6E-01",
    ),
    ("rs2292861", 1, 2023854, 0.03, "A", "G", 0.31, 0.001, 0.0102, 0.0034, "2.7E-03", "2.5E-03"),
    ("1:64904_T_G", 1, 64904, 0, "G", "T", 0.012, 0.002, 0.01, 0.02, "6.2E-01", "6.0E-01"),
    (
        "rs28833542:66670566:C:A",
        23,
        66670566,
        1.0,
        "A",
        "C",
        0.0780803,
        0,
        -0.256161,
        0.00408435,
        "9.0E-857",
        "1.4E-915",
    ),
    (
        "X:66358695:T:TA",
        23,
        66358695,
        1.0,
        "Y",
        "Z",
        0.21,
        0,
        0.31,
        0.0035,
        "1.0E-1951",
        "1.0E-1990",
    ),
    (
        "X:2699507:T:C",
        25,
        2699507,
        2.02169,
        "C",
        "T",
        0.000185071,
        0,
        -0.0610437,
        0.113938,
        "5.9E-01",
        "1.6E-01",
    ),
]


def tsv(rows) -> bytes:
    return "".join("\t".join(str(v) for v in r) + "\n" for r in rows).encode()


def raw_frame(rows=ROWS) -> pl.DataFrame:
    return yap.read_raw_chunk(tsv(rows))


def test_normalize_chunk_produces_valid_canonical_rows(chain):
    stats = YapStats()
    out = yap.normalize_chunk(raw_frame(), chain, stats)
    sumstats.validate(out, context="fixture")
    assert out.height == 6
    assert stats.rows == 6
    assert stats.rows_by_code == {1: 3, 23: 2, 25: 1}
    assert stats.lift_status == {"mapped": 6}
    assert set(out["build"]) == {"GRCh38"}
    assert set(out["source_build"]) == {"GRCh37"}


def test_positions_are_lifted_and_source_position_kept(chain):
    out = yap.normalize_chunk(raw_frame(), chain, YapStats())
    row = out.filter(pl.col("source_variant_id") == "rs2292861").row(0, named=True)
    assert (row["chrom"], row["pos"], row["pos_source"]) == ("1", 2_092_415, 2_023_854)
    ar = out.filter(pl.col("pos_source") == 66_670_566).row(0, named=True)
    assert (ar["chrom"], ar["pos"]) == ("X", 67_450_724)


def test_chromosome_codes_23_and_25_become_x_with_par_flag(chain):
    out = yap.normalize_chunk(raw_frame(), chain, YapStats())
    x = out.filter(pl.col("chrom") == "X").sort("pos")
    assert x["is_par"].to_list() == [True, False, False]
    assert x["effect_scale"].to_list() == [
        "score_1_4",  # pseudo-autosomal: men are diploid, ordinary scale
        "male_0_2_dosage:score_1_4",
        "male_0_2_dosage:score_1_4",
    ]
    assert set(out.filter(pl.col("chrom") != "X")["effect_scale"]) == {"score_1_4"}


def test_effect_allele_is_allele1_and_beta_is_not_rescaled(chain):
    out = yap.normalize_chunk(raw_frame(), chain, YapStats())
    ar = out.filter(pl.col("pos_source") == 66_670_566).row(0, named=True)
    assert (ar["effect_allele"], ar["other_allele"]) == ("A", "C")
    # Decisions D007: stored exactly as reported. Not halved, not doubled.
    assert ar["beta"] == -0.256161
    assert ar["se"] == 0.00408435
    assert ar["z"] == pytest.approx(-0.256161 / 0.00408435)
    assert ar["neglog10_p"] == pytest.approx(856.05, abs=0.1)


def test_positional_id_does_not_drive_allele_order(chain):
    # In "1:64904_T_G" the ID lists other_effect; the columns are authoritative.
    out = yap.normalize_chunk(raw_frame(), chain, YapStats())
    row = out.filter(pl.col("source_variant_id") == "1:64904_T_G").row(0, named=True)
    assert (row["effect_allele"], row["other_allele"]) == ("G", "T")


def test_placeholder_alleles_are_quarantined_not_guessed(chain):
    stats = YapStats()
    out = yap.normalize_chunk(raw_frame(), chain, stats)
    ph = out.filter(pl.col("allele_status") == "placeholder")
    assert stats.placeholder_rows == 1 and ph.height == 1
    row = ph.row(0, named=True)
    assert row["effect_allele"] is None and row["other_allele"] is None
    assert row["source_variant_id"] == "X:66358695:T:TA"
    assert np.isfinite(row["neglog10_p"]) and row["neglog10_p"] > 1000  # signal is kept


@pytest.mark.parametrize(
    ("a1", "a0", "code"),
    [
        ("Y", "Z", 1),  # placeholder on an autosome
        ("Y", "A", 23),  # half a placeholder pair
        ("Y", "Y", 23),  # same placeholder twice
        ("N", "A", 5),  # not DNA
        ("a", "G", 5),  # lower case
    ],
)
def test_unexpected_alleles_fail_loudly(chain, a1, a0, code):
    rows = [("bad", code, 2023854, 0, a1, a0, 0.2, 0, 0.1, 0.01, "1", "1")]
    with pytest.raises(YapFormatError, match="alleles"):
        yap.normalize_chunk(raw_frame(rows), chain, YapStats())


def test_unknown_chromosome_code_fails(chain):
    rows = [("bad", 24, 100000, 0, "A", "G", 0.2, 0, 0.1, 0.01, "1", "1")]
    with pytest.raises(YapFormatError, match="chromosome codes"):
        yap.normalize_chunk(raw_frame(rows), chain, YapStats())


def test_wrong_build_trips_the_sentinel(chain):
    # If the file were already GRCh38, rs2292861 would sit at 2,092,415 and the
    # GRCh37 sentinel position would hold some other variant that lifts elsewhere.
    class ShiftedChain:
        def lift(self, chrom, pos):
            new_pos, flipped, status = chain.lift(chrom, pos)
            return new_pos + 1, flipped, status

    with pytest.raises(YapFormatError, match="sentinel"):
        yap.normalize_chunk(raw_frame(), ShiftedChain(), YapStats())


def test_unmappable_rows_are_counted_and_dropped(chain):
    rows = [*ROWS, ("gap", 1, 125_000_000, 0, "A", "G", 0.2, 0, 0.1, 0.01, "1", "1")]  # centromere
    stats = YapStats()
    out = yap.normalize_chunk(raw_frame(rows), chain, stats)
    assert out.height == 6
    assert stats.rows == 7
    assert sum(v for k, v in stats.lift_status.items() if k != "mapped") == 1


def test_reverse_strand_liftover_complements_alleles():
    class FlipChain:
        def lift(self, chrom, pos):
            return pos.copy(), np.ones(pos.shape, bool), np.zeros(pos.shape, np.int8)

    rows = [("indel", 2, 5000, 0, "AC", "G", 0.2, 0, 0.1, 0.01, "1", "1")]
    out = yap.normalize_chunk(raw_frame(rows), FlipChain(), YapStats())
    row = out.row(0, named=True)
    assert (row["effect_allele"], row["other_allele"]) == ("GT", "C")
    assert row["strand_flipped"] is True


def make_zip(payload: bytes, name: str = "member.tab") -> bytes:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr(name, payload)
    return buf.getvalue()


def test_streaming_unzip_round_trips_and_checks_integrity():
    import zlib

    payload = tsv(ROWS) * 500
    data = make_zip(payload)
    crc = zlib.crc32(payload)
    got = b"".join(
        yap.iter_single_member_zip(
            io.BytesIO(data),
            expected_name="member.tab",
            expected_crc32=crc,
            expected_size=len(payload),
            chunk_size=1000,
        )
    )
    assert got == payload
    for kwargs, match in [
        (
            {"expected_name": "other", "expected_crc32": crc, "expected_size": len(payload)},
            "member",
        ),
        ({"expected_name": None, "expected_crc32": crc ^ 1, "expected_size": len(payload)}, "CRC"),
        ({"expected_name": None, "expected_crc32": crc, "expected_size": 1}, "size"),
    ]:
        with pytest.raises(YapFormatError, match=match):
            list(yap.iter_single_member_zip(io.BytesIO(data), **kwargs))
    with pytest.raises(YapFormatError, match="ended"):
        list(
            yap.iter_single_member_zip(
                io.BytesIO(data[: len(data) // 2]),
                expected_name=None,
                expected_crc32=None,
                expected_size=None,
            )
        )
    with pytest.raises(YapFormatError, match="not a zip"):
        list(
            yap.iter_single_member_zip(
                io.BytesIO(b"hello" * 20),
                expected_name=None,
                expected_crc32=None,
                expected_size=None,
            )
        )


def test_line_chunks_never_split_a_row():
    payload = tsv(ROWS) * 50
    pieces = [payload[i : i + 77] for i in range(0, len(payload), 77)]
    chunks = list(yap.iter_line_chunks(iter(pieces), target=500))
    assert b"".join(chunks) == payload
    assert len(chunks) > 3
    assert all(c.endswith(b"\n") for c in chunks)


def _scale_stats(x_coding_variance_factor: float) -> YapStats:
    """Simulate SEs for a trait with residual SD 1 under a given chrX coding."""
    rng = np.random.default_rng(1)
    p = rng.uniform(0.05, 0.95, 5000)
    base = np.sqrt(yap.N_SAMPLES * p * (1 - p))
    stats = YapStats()
    # q = SE * sqrt(N p (1-p)) with SE = sigma / sqrt(N * k * p(1-p)) => q = 1/sqrt(k)
    stats.scale_samples["autosome"] = [base / np.sqrt(yap.N_SAMPLES * 2 * p * (1 - p))]
    stats.scale_samples["x_nonpar"] = [
        base / np.sqrt(yap.N_SAMPLES * x_coding_variance_factor * p * (1 - p))
    ]
    stats.scale_samples["x_par"] = [base / np.sqrt(yap.N_SAMPLES * 2 * p * (1 - p))]
    return stats


def test_scale_test_accepts_male_0_2_coding():
    result = yap.scale_test(_scale_stats(4.0))
    assert result["autosome_sigma_if_2pq"] == pytest.approx(1.0)
    assert result["x_nonpar_sigma_if_4pq"] == pytest.approx(1.0)
    assert result["x_nonpar_sigma_if_2pq"] == pytest.approx(0.7071, abs=1e-3)
    yap.assert_scale(result)


def test_scale_test_rejects_male_0_1_coding():
    # If men were coded 0/1 the D007 premise would be false and the pipeline must stop.
    with pytest.raises(YapFormatError, match="scale test"):
        yap.assert_scale(yap.scale_test(_scale_stats(2.0)))
