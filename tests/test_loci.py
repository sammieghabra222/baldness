from __future__ import annotations

import polars as pl
import pytest

from aga import loci
from aga.loci import LocusError


def signal(sid, study, chrom, pos, *, source="opentargets_credible_set", method="PICS",
           conf=1, nlp=10.0, start=None, end=None):  # fmt: skip
    return {
        "signal_id": sid, "source": source, "study_id": study, "chrom": chrom,
        "lead_pos": pos, "lead_variant_id": f"{chrom}_{pos}_A_G", "method": method,
        "confidence": conf, "neglog10_p": nlp, "start": start or pos, "end": end or pos,
        "n_variants": 1,
    }  # fmt: skip


def frame(rows) -> pl.DataFrame:
    return pl.DataFrame(rows, schema=loci.SIGNAL_SCHEMA)


# The same association reported by three analyses of the same men, a separate
# association 2 Mb away, and one on another chromosome at the same coordinate.
ROWS = [
    signal("yap:a", "yap", "2", 1_000_000),
    signal("jiang4:a", "jiang4", "2", 1_020_000, method="SuSiE_inf", conf=3, nlp=40.0),
    signal("kichaev:a", "kichaev", "2", 1_200_000),
    signal("yap:b", "yap", "2", 3_500_000),
    signal("yap:c", "yap", "3", 1_000_000),
]


def test_same_association_from_several_studies_is_one_locus():
    assigned, out = loci.collapse(frame(ROWS), window_kb=250)
    assert out.height == 3
    first = out.row(0, named=True)
    assert first["locus_id"] == "2:1000000-1200000"
    assert first["n_signals"] == 3 and first["n_studies"] == 3
    assert first["studies"] == ["jiang4", "kichaev", "yap"]
    assert first["best_confidence"] == 3 and first["max_neglog10_p"] == 40.0
    assert first["methods"] == ["PICS", "SuSiE_inf"]
    by_signal = dict(zip(assigned["signal_id"], assigned["locus_id"], strict=True))
    assert by_signal["yap:a"] == by_signal["jiang4:a"] == by_signal["kichaev:a"]
    assert len(set(by_signal.values())) == 3


def test_same_coordinate_on_another_chromosome_is_never_merged():
    _, out = loci.collapse(frame(ROWS), window_kb=10_000)
    assert sorted(out["chrom"].to_list()) == ["2", "3"]


def test_window_boundary_is_inclusive_and_exact():
    rows = [signal("a", "s", "1", 1_000_000), signal("b", "s", "1", 1_250_000)]
    assert loci.collapse(frame(rows), 250)[1].height == 1
    assert loci.collapse(frame(rows), 249)[1].height == 2
    assert loci.collapse(frame(rows), 0)[1].height == 2


def test_linking_is_transitive_so_chains_merge():
    # Each neighbour is within 250 kb, the ends are 600 kb apart. This is the
    # over-merging behaviour the module docstring warns about; it must be explicit.
    rows = [signal(f"s{i}", "s", "1", 1_000_000 + i * 200_000) for i in range(4)]
    _, out = loci.collapse(frame(rows), 250)
    assert out.height == 1
    assert out["lead_span"][0] == 600_000


def test_shared_credible_set_variant_links_distant_signals():
    rows = [signal("a", "s1", "1", 1_000_000), signal("b", "s2", "1", 1_900_000)]
    assert loci.collapse(frame(rows), 250)[1].height == 2
    shared = pl.DataFrame(
        {"signal_id": ["a", "a", "b", "b"], "variant_id": ["v1", "v2", "v2", "v3"]}
    )
    assigned, out = loci.collapse(frame(rows), 250, shared)
    assert out.height == 1
    assert out["_links_from_sharing"][0] == 1
    assert assigned["locus_id"].n_unique() == 1


def test_result_does_not_depend_on_input_order():
    a_sig, a_loci = loci.collapse(frame(ROWS), 250)
    b_sig, b_loci = loci.collapse(frame(list(reversed(ROWS))), 250)
    assert a_sig.equals(b_sig) and a_loci.equals(b_loci)


def test_every_signal_lands_in_exactly_one_locus():
    assigned, out = loci.collapse(frame(ROWS), 250)
    assert assigned.height == len(ROWS)
    assert out["n_signals"].sum() == len(ROWS)
    assert assigned["locus_id"].null_count() == 0


@pytest.mark.parametrize(
    ("rows", "match"),
    [
        ([signal("a", "s", "1", 5), signal("a", "s", "1", 9)], "duplicate signal_id"),
        ([signal("a", "s", "chr1", 5)], "non-canonical"),
        ([signal("a", "s", "1", 5, start=6, end=9)], "outside their own span"),
    ],
)
def test_malformed_signals_fail(rows, match):
    with pytest.raises(LocusError, match=match):
        loci.collapse(frame(rows), 250)


def test_shared_variants_naming_unknown_signals_fail():
    shared = pl.DataFrame({"signal_id": ["zzz"], "variant_id": ["v"]})
    with pytest.raises(LocusError, match="not signals"):
        loci.collapse(frame(ROWS), 250, shared)


def test_distance_clumping_takes_strongest_first():
    variants = pl.DataFrame(
        {
            "chrom": ["X"] * 5 + ["1"],
            "pos": [100_000, 200_000, 300_000, 900_000, 950_000, 100_000],
            "neglog10_p": [9.0, 50.0, 8.0, 12.0, 30.0, 8.0],
        }
    )
    clumps = loci.clump_by_distance(variants, window_kb=250)
    assert clumps.select("chrom", "lead_pos", "n_variants", "start", "end").rows() == [
        ("1", 100_000, 1, 100_000, 100_000),
        ("X", 200_000, 3, 100_000, 300_000),
        ("X", 950_000, 2, 900_000, 950_000),
    ]


def test_summary_counts():
    assigned, out = loci.collapse(frame(ROWS), 250)
    summary = loci.summarize(assigned, out)
    assert summary["signals"] == 5 and summary["loci"] == 3
    assert summary["loci_with_one_signal"] == 2
    assert summary["per_study"]["yap"] == [3, 3]
    assert summary["max_signals_in_a_locus"] == 3


def test_clumping_refuses_unrankable_p_values():
    bad = pl.DataFrame({"chrom": ["1", "1"], "pos": [100, 200], "neglog10_p": [float("nan"), 50.0]})
    with pytest.raises(loci.LocusError, match="NaN"):
        loci.clump_by_distance(bad, 250)


def test_weak_raw_only_locus_next_to_a_stronger_one_is_flagged_not_removed():
    def sig(sid, source, pos, p):
        return {
            "signal_id": sid, "source": source, "study_id": "S", "chrom": "1", "lead_pos": pos,
            "lead_variant_id": f"1_{pos}", "method": "m", "confidence": None, "neglog10_p": p,
            "start": pos, "end": pos, "n_variants": 1,
        }  # fmt: skip

    rows = [
        sig("strong", "yap_raw_clump", 1_000_000, 300.0),
        sig("cs", "opentargets_credible_set", 1_010_000, None),
        sig("shoulder", "yap_raw_clump", 1_400_000, 9.0),  # 400 kb from the strong lead
        sig("alone", "yap_raw_clump", 5_000_000, 9.0),  # nothing near it
        sig("stronger_neighbour", "yap_raw_clump", 9_000_000, 50.0),  # raw-only but the stronger
        sig("weaker_neighbour", "yap_raw_clump", 9_300_000, 20.0),
    ]
    signals = pl.DataFrame(rows, schema=loci.SIGNAL_SCHEMA)
    assigned, out = loci.collapse(signals, 250)
    flagged = loci.flag_shoulders(assigned, out)
    assert flagged.height == out.height == 5  # nothing dropped or merged
    by_lead = {r["lead_min"]: r for r in flagged.iter_rows(named=True)}
    assert by_lead[1_400_000]["shoulder_of"] == by_lead[1_000_000]["locus_id"]
    assert by_lead[1_000_000]["raw_only"] is False and by_lead[1_000_000]["shoulder_of"] is None
    assert by_lead[5_000_000]["raw_only"] is True and by_lead[5_000_000]["shoulder_of"] is None
    assert by_lead[9_000_000]["shoulder_of"] is None
    assert by_lead[9_300_000]["shoulder_of"] == by_lead[9_000_000]["locus_id"]
