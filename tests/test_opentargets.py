from __future__ import annotations

import polars as pl
import pytest

from aga import loci, signals
from aga.parsers import opentargets as ot
from aga.parsers.opentargets import OpenTargetsFormatError


def study_row(study_id, diseases, study_type="gwas"):
    return {
        "studyId": study_id, "projectId": "GCST", "studyType": study_type,
        "traitFromSource": "Male-pattern baldness", "diseaseIds": diseases,
        "publicationFirstAuthor": "A", "publicationDate": "2018-12-20", "pubmedId": "1",
        "nSamples": 205327, "nCases": None, "hasSumstats": False, "cohorts": ["UKB"],
    }  # fmt: skip


STUDY_SCHEMA = {
    "studyId": pl.String, "projectId": pl.String, "studyType": pl.String,
    "traitFromSource": pl.String, "diseaseIds": pl.List(pl.String),
    "publicationFirstAuthor": pl.String, "publicationDate": pl.String, "pubmedId": pl.String,
    "nSamples": pl.Int32, "nCases": pl.Int32, "hasSumstats": pl.Boolean,
    "cohorts": pl.List(pl.String),
}  # fmt: skip

STUDIES = [
    study_row("GCST007020", ["EFO_0007825"]),
    study_row("GCST90043616", ["MONDO_0005339"]),
    study_row("GCST90043617", ["MONDO_0005339", "EFO_0007825"]),  # under both IDs
    study_row("GCST90043618", ["EFO_0007825", "MONDO_0005339"]),
    study_row("GCST90043619", ["MONDO_0005339", "EFO_0007825", "EFO_0000000"]),
    study_row("GCST_OTHER", ["EFO_0000001"]),  # unrelated trait
]


def study_frame(rows=STUDIES):
    return pl.DataFrame(rows, schema=STUDY_SCHEMA)


def cs_row(cs_id, study, lead, method="PICS", conf=1, chrom=None):
    return {
        "id": cs_id, "chromosome": chrom if chrom is not None else lead.split("_")[0],
        "locusStart": 1, "locusEnd": 2, "studyId": study, "studyType": "gwas",
        "leadVariantId": lead, "fineMappingMethod": method, "logBayesFactor": None,
        "confidence": conf, "purityMeanR2": None, "purityMinR2": None,
        "qualityControls": ["Study locus from curated top hit"],
    }  # fmt: skip


CS_SCHEMA = {
    "id": pl.String, "chromosome": pl.String, "locusStart": pl.Int32, "locusEnd": pl.Int32,
    "studyId": pl.String, "studyType": pl.String, "leadVariantId": pl.String,
    "fineMappingMethod": pl.String, "logBayesFactor": pl.Float64, "confidence": pl.Int8,
    "purityMeanR2": pl.Float64, "purityMinR2": pl.Float64,
    "qualityControls": pl.List(pl.String),
}  # fmt: skip

CREDIBLE_SETS = [
    cs_row("a", "GCST007020", "X_67450724_C_A"),
    cs_row("b", "GCST007020", "2_218880852_G_A"),
    cs_row("c", "GCST90043619", "2_218890000_T_C", method="SuSiE_inf", conf=3),
    cs_row("d", "GCST90043619", "4_124156708_C_T", conf=2),
    cs_row("e", "GCST_OTHER", "1_100_A_G"),
    cs_row("f", "GCST007020", "X_67081072_T_TATATGTGTATATATACATAA"),  # long indel allele
]


def cs_frame(rows=CREDIBLE_SETS):
    return pl.DataFrame(rows, schema=CS_SCHEMA)


def test_studies_are_the_union_of_both_disease_ids_without_duplicates():
    out = ot.select_studies(study_frame())
    assert out["study_id"].to_list() == [
        "GCST007020", "GCST90043616", "GCST90043617", "GCST90043618", "GCST90043619",
    ]  # fmt: skip
    both = out.filter(pl.col("study_id") == "GCST90043619")["disease_ids"][0].to_list()
    assert both == ["EFO_0007825", "MONDO_0005339"]  # unrelated IDs dropped, order fixed
    assert set(out["ot_release"]) == {"26.12"}


def test_missing_required_study_fails():
    rows = [r for r in STUDIES if r["studyId"] != "GCST007020"]
    with pytest.raises(OpenTargetsFormatError, match="GCST007020"):
        ot.select_studies(study_frame(rows))


def test_non_gwas_study_under_the_disease_fails():
    rows = [*STUDIES, study_row("QTL1", ["EFO_0007825"], study_type="eqtl")]
    with pytest.raises(OpenTargetsFormatError, match="non-GWAS"):
        ot.select_studies(study_frame(rows))


def test_credible_sets_are_filtered_and_normalized():
    out = ot.select_credible_sets(cs_frame(), ["GCST007020", "GCST90043619"])
    assert dict(out.schema) == ot.CREDIBLE_SET_SCHEMA
    assert out["credible_set_id"].to_list() == ["b", "c", "d", "f", "a"]  # genomic order
    x = out.filter(pl.col("credible_set_id") == "a").row(0, named=True)
    assert (x["chrom"], x["lead_pos"], x["from_top_hit"]) == ("X", 67450724, True)
    indel = out.filter(pl.col("credible_set_id") == "f").row(0, named=True)
    assert indel["lead_pos"] == 67081072
    assert set(out["build"]) == {"GRCh38"}


@pytest.mark.parametrize("spelling", ["chrx", "chrX", "X", "23"])
def test_any_known_spelling_of_chromosome_x_is_accepted(spelling):
    rows = [cs_row("a", "S", "X_67450724_C_A", chrom=spelling)]
    out = ot.select_credible_sets(cs_frame(rows), ["S"])
    assert out["chrom"].to_list() == ["X"]


@pytest.mark.parametrize(
    ("row", "match"),
    [
        (cs_row("a", "S", "X_67450724_C_A", chrom="chrUn"), "unreadable"),
        (cs_row("a", "S", "2_67450724_C_A", chrom="X"), "unreadable"),  # id disagrees
        (cs_row("a", "S", "X_notanumber_C_A"), "unreadable"),
        (cs_row("a", "S", "X_1_C_A", method="FINEMAP"), "method spellings"),
        (cs_row("a", "S", "X_1_C_A", conf=0), "confidence"),
        (cs_row("a", "S", "X_1_C_A", method="SuSiE_inf", conf=1), "disagree"),
        (cs_row("a", "S", "X_1_C_A", method="PICS", conf=3), "disagree"),
    ],
)
def test_malformed_credible_sets_fail(row, match):
    with pytest.raises(OpenTargetsFormatError, match=match):
        ot.select_credible_sets(cs_frame([row]), ["S"])


@pytest.mark.parametrize("spelling", ["SuSiE_inf", "SuSiE-inf"])
def test_method_spellings_from_different_releases_map_to_one_name(spelling):
    rows = [cs_row("a", "S", "1_5_C_A", method=spelling, conf=3)]
    assert ot.select_credible_sets(cs_frame(rows), ["S"])["method"].to_list() == ["SuSiE_inf"]


def test_duplicate_stable_key_fails():
    rows = [cs_row("a", "S", "1_5_C_A"), cs_row("b", "S", "1_5_C_A")]
    with pytest.raises(OpenTargetsFormatError, match="stable key"):
        ot.select_credible_sets(cs_frame(rows), ["S"])


def test_counts_must_match_what_was_verified():
    studies = ot.select_studies(study_frame())
    cs = ot.select_credible_sets(cs_frame(), studies["study_id"].to_list())
    observed = ot.observed_counts(studies, cs)
    assert observed == {
        "studies": 5, "credible_sets": 5, "susie_inf_sets": 1, "pics_sets": 4,
        "chrom_x_sets": 2, "yap_sets": 3, "yap_chrom_x_sets": 2,
    }  # fmt: skip
    with pytest.raises(OpenTargetsFormatError, match="not the data verified"):
        ot.assert_expected(observed)  # the fixture is not the real release


def l2g_frame(rows):
    return pl.DataFrame(
        [{"credibleSetId": c, "geneId": g, "score": s, "features": []} for c, g, s in rows],
        schema={
            "credibleSetId": pl.String,
            "geneId": pl.String,
            "score": pl.Float64,
            "features": pl.List(pl.Struct({"name": pl.String, "value": pl.Float32})),
        },  # fmt: skip
    )


def test_l2g_keeps_every_candidate_gene_with_its_rank():
    l2g = l2g_frame(
        [("a", "ENSG00000131080", 0.554), ("a", "ENSG00000169083", 0.536),
         ("b", "ENSG00000135925", 0.9), ("zz", "ENSG00000000001", 0.5)]
    )  # fmt: skip
    out = ot.rank_l2g(ot.select_l2g(l2g, ["a", "b"]))
    assert out.height == 3
    a = out.filter(pl.col("credible_set_id") == "a")
    # The AR / EDA2R near-tie stays visible: both genes, with ranks and the set size.
    assert a["gene_id"].to_list() == ["ENSG00000131080", "ENSG00000169083"]
    assert a["rank_in_credible_set"].to_list() == [1, 2]
    assert a["genes_scored"].to_list() == [2, 2]


@pytest.mark.parametrize(
    ("rows", "match"),
    [
        ([("a", "G1", 1.5)], "outside"),
        ([("a", "G1", 0.5), ("a", "G1", 0.4)], "scored twice"),
    ],
)
def test_malformed_l2g_fails(rows, match):
    with pytest.raises(OpenTargetsFormatError, match=match):
        ot.select_l2g(l2g_frame(rows), ["a"])


def test_credible_sets_become_signals_with_stable_ids():
    cs = ot.select_credible_sets(cs_frame(), ["GCST007020", "GCST90043619"])
    sig = signals.from_credible_sets(cs)
    loci.validate_signals(sig)
    assert "ot:GCST007020:X_67450724_C_A" in sig["signal_id"].to_list()
    assert sig.filter(pl.col("start") != pl.col("lead_pos")).height == 0  # span unknown
    members = pl.DataFrame(
        {"credible_set_id": ["b", "b", "b"], "pos": [218_870_000, 218_880_852, 218_905_000]}
    )
    with_span = signals.from_credible_sets(cs, members)
    b = with_span.filter(pl.col("lead_pos") == 218_880_852).row(0, named=True)
    assert (b["start"], b["end"], b["n_variants"]) == (218_870_000, 218_905_000, 3)


def test_yap_raw_clumps_become_signals_and_merge_with_credible_sets():
    yap = pl.DataFrame(
        {
            "chrom": ["X", "X", "X", "2", "7"],
            "pos": [67_450_000, 67_460_000, 20_000_000, 218_881_000, 5_000],
            "neglog10_p": [900.0, 50.0, 9.0, 30.0, 3.0],  # the last is not significant
        }
    )
    raw = signals.from_yap_raw(yap)
    assert raw["signal_id"].to_list() == [
        "yap_raw:2:218881000",
        "yap_raw:X:20000000",
        "yap_raw:X:67450000",
    ]
    assert set(raw["study_id"]) == {"GCST007020"} and set(raw["method"]) == {"distance_clump"}
    cs = ot.select_credible_sets(cs_frame(), ["GCST007020", "GCST90043619"])
    both = pl.concat([signals.from_credible_sets(cs), raw])
    assigned, out = loci.collapse(both, 250)
    # 2q35: Yap top hit + Jiang SuSiE + Yap raw clump are one locus, one study pair.
    wnt = out.filter(pl.col("chrom") == "2").row(0, named=True)
    assert wnt["n_signals"] == 3 and wnt["n_studies"] == 2
    assert wnt["sources"] == ["opentargets_credible_set", "yap_raw_clump"]
    only_raw = out.filter(pl.col("sources").list.len() == 1).filter(
        pl.col("sources").list.first() == "yap_raw_clump"
    )
    assert only_raw["locus_id"].to_list() == ["X:20000000-20000000"]


def test_yap_table_without_significant_rows_is_rejected():
    yap = pl.DataFrame({"chrom": ["1"], "pos": [5], "neglog10_p": [1.0]})
    with pytest.raises(signals.SignalError):
        signals.from_yap_raw(yap)


def test_l2g_rank_is_computed_across_files_not_within_each():
    part1 = ot.select_l2g(l2g_frame([("a", "G1", 0.9)]), ["a"])
    part2 = ot.select_l2g(l2g_frame([("a", "G2", 0.5)]), ["a"])
    out = ot.rank_l2g(pl.concat([part2, part1]))
    assert out["gene_id"].to_list() == ["G1", "G2"]
    assert out["rank_in_credible_set"].to_list() == [1, 2]
    assert out["genes_scored"].to_list() == [2, 2]
    with pytest.raises(OpenTargetsFormatError, match="twice across files"):
        ot.rank_l2g(pl.concat([part1, part1]))


def test_study_with_missing_type_is_not_assumed_to_be_gwas():
    rows = [*STUDIES, study_row("Q", ["EFO_0007825"], study_type=None)]
    with pytest.raises(OpenTargetsFormatError, match="non-GWAS"):
        ot.select_studies(study_frame(rows))


def member_frame(rows):
    schema = {
        "credibleSetId": pl.String, "variantId": pl.String, "posteriorProbability": pl.Float32,
        "r2Overall": pl.Float32, "pValueMantissa": pl.Float32, "pValueExponent": pl.Int32,
        "reportedBeta": pl.Float64, "reportedStandardError": pl.Float64,
    }  # fmt: skip
    full = [
        {"credibleSetId": c, "variantId": v, "posteriorProbability": pip, "r2Overall": None,
         "pValueMantissa": m, "pValueExponent": e, "reportedBeta": None,
         "reportedStandardError": None}
        for c, v, pip, m, e in rows
    ]  # fmt: skip
    return pl.DataFrame(full, schema=schema)


def our_sets():
    return ot.select_credible_sets(cs_frame(), ["GCST007020", "GCST90043619"])


def test_member_variants_are_parsed_with_log_space_p_values():
    members = member_frame(
        [("a", "X_67450724_C_A", 0.9, 1.5, -1951), ("a", "X_67450001_G_GTT", 0.1, None, None)]
    )
    out = ot.select_credible_set_variants(members, our_sets())
    assert out["pos"].to_list() == [67450001, 67450724]
    assert set(out["chrom"]) == {"X"}
    p = out.filter(pl.col("pos") == 67450724)["neglog10_p"][0]
    assert p == pytest.approx(1951 - 0.17609, abs=1e-4)  # far below what a float p can hold
    assert out.filter(pl.col("pos") == 67450001)["neglog10_p"][0] is None


@pytest.mark.parametrize(
    ("rows", "match"),
    [
        ([("a", "X_bad_C_A", 0.5, None, None)], "unreadable"),
        ([("a", "X_5_C_A", 0.5, None, None), ("a", "X_5_C_A", 0.5, None, None)], "twice"),
        ([("a", "X_5_C_A", 1.5, None, None)], "outside"),
        ([("zz", "X_5_C_A", 0.5, None, None)], "not ours"),
        ([("a", "2_5_C_A", 0.5, None, None)], "different chromosome"),
    ],
)
def test_malformed_member_variants_fail(rows, match):
    with pytest.raises(OpenTargetsFormatError, match=match):
        ot.select_credible_set_variants(member_frame(rows), our_sets())
