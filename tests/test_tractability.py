from __future__ import annotations

import polars as pl
import pytest

from aga import tractability as tr
from aga.geneids import GeneIdError
from aga.tractability import TractabilityError

G_APPROVED = "ENSG00000000001"  # approved small molecule, also weaker buckets
G_POCKET = "ENSG00000000002"  # only a predicted pocket; antibody location only
G_NOTHING = "ENSG00000000003"  # assessed, every bucket false
G_NONCODING = "ENSG00000000004"  # not in the tractability table at all
G_CLINIC_AB = "ENSG00000000005"  # phase 1 antibody; PROTAC only via weak buckets

GENES = pl.DataFrame(
    {
        "gene_id": [G_APPROVED, G_POCKET, G_NOTHING, G_NONCODING, G_CLINIC_AB],
        "symbol": ["APPR", "POCK", "NOTH", "LNC1", "CLAB"],
        "biotype": ["protein_coding"] * 3 + ["lncRNA", "protein_coding"],
        "hgnc_symbol": [None] * 5,
    }
)

TRUE = {
    G_APPROVED: {
        ("SM", "Approved Drug"),
        ("SM", "Druggable Family"),
        ("SM", "High-Quality Ligand"),
        ("PR", "Small Molecule Binder"),
        ("PR", "Database Ubiquitination"),
    },
    G_POCKET: {
        ("SM", "Med-Quality Pocket"),
        ("SM", "Druggable Family"),
        ("AB", "Human Protein Atlas loc"),
        ("AB", "GO CC high conf"),
    },
    G_NOTHING: set(),
    G_CLINIC_AB: {
        ("AB", "Phase 1 Clinical"),
        ("AB", "UniProt loc high conf"),
        ("PR", "Half-life Data"),
        ("OC", "Advanced Clinical"),
        ("OC", "Phase 1 Clinical"),
    },
}


def source(true=TRUE) -> pl.DataFrame:
    """A synthetic tractability table shaped like the real one: every bucket per gene."""
    rows = [
        {"targetId": g, "modality": b.modality, "category": b.bucket, "value": key(b) in hits}
        for g, hits in true.items()
        for b in tr.LADDER
    ]
    return pl.DataFrame(rows, schema=tr.TRACTABILITY_SCHEMA)


def key(b: tr.Bucket) -> tuple[str, str]:
    return (b.modality, b.bucket)


def by_gene(df: pl.DataFrame) -> dict:
    return {r["gene_id"]: r for r in df.to_dicts()}


# ---- vocabulary and ordering ---------------------------------------------------------


def test_ladder_matches_open_targets_bucket_set():
    assert len(tr.LADDER) == 28
    counts = {m: sum(1 for b in tr.LADDER if b.modality == m) for m in tr.MODALITIES}
    assert counts == {"SM": 8, "AB": 9, "PR": 8, "OC": 3}


def test_ranks_are_dense_and_clinical_precedent_comes_first():
    vocab = tr.ladder_frame()
    for code in tr.MODALITIES:
        rows = vocab.filter(pl.col("modality_code") == code).sort("rank")
        assert rows["rank"].to_list() == list(range(1, rows.height + 1))
        assert rows["category"].to_list()[:3] == [
            "approved_drug",
            "phase2_or_3_trial",
            "phase1_trial",
        ]
        # Tiers never improve as rank gets worse.
        tier_pos = [tr.TIER_ORDER.index(t) for t in rows["tier"].to_list()]
        assert tier_pos == sorted(tier_pos)
        assert tr.none_rank(code) == rows.height + 1


def test_small_molecule_order_is_the_documented_one():
    sm = tr.ladder_frame().filter(pl.col("modality_code") == "SM").sort("rank")
    assert sm["category"].to_list() == [
        "approved_drug",
        "phase2_or_3_trial",
        "phase1_trial",
        "crystal_structure_with_ligand",
        "high_quality_ligand",
        "high_quality_pocket",
        "medium_quality_pocket",
        "druggable_family",
    ]


def test_every_category_and_tier_has_an_explanation():
    exp = tr.explanations()
    for name, _prefix in tr.MODALITIES.values():
        for entry in exp["categories"][name]:
            assert entry["explanation"].strip()
            assert entry["tier"] in tr.TIER_ORDER
    assert set(exp["tiers"]) == set(tr.TIER_ORDER)
    assert "not" in exp["what_tractable_means"] and "direction" in exp["what_tractable_means"]


# ---- long table ----------------------------------------------------------------------


def test_long_keeps_every_row_and_value_as_provided():
    src = source()
    long = tr.build_long(src, GENES)
    assert long.height == src.height == 4 * 28
    assert tuple(long.columns) == tr.LONG_COLUMNS
    got = {
        (g, m, b)
        for g, m, b in long.filter("value").select("gene_id", "modality_code", "bucket").rows()
    }
    want = {(g, m, b) for g, hits in TRUE.items() for m, b in hits}
    assert got == want
    row = long.filter(
        (pl.col("gene_id") == G_APPROVED)
        & (pl.col("modality_code") == "SM")
        & (pl.col("bucket") == "Approved Drug")
    ).to_dicts()[0]
    assert row["modality"] == "small_molecule"
    assert row["category"] == "approved_drug"
    assert row["rank"] == 1
    assert row["tier"] == tr.TIER_CLINICAL
    assert row["symbol"] == "APPR"
    assert row["share_alike_origin"] is True


def test_long_rejects_unknown_bucket():
    src = source().with_columns(
        pl.when(pl.col("category") == "Druggable Family")
        .then(pl.lit("Brand New Bucket"))
        .otherwise(pl.col("category"))
        .alias("category")
    )
    with pytest.raises(TractabilityError, match="vocabulary changed"):
        tr.build_long(src, GENES)


def test_long_rejects_missing_bucket_for_one_gene():
    src = source().filter(
        ~((pl.col("targetId") == G_POCKET) & (pl.col("category") == "Half-life Data"))
    )
    with pytest.raises(TractabilityError, match="lack the full set"):
        tr.build_long(src, GENES)


def test_long_rejects_duplicates_nulls_and_unknown_genes():
    src = source()
    with pytest.raises(TractabilityError, match="duplicate"):
        tr.build_long(pl.concat([src, src.head(1)]), GENES)
    with_null = src.with_columns(
        pl.when(pl.int_range(pl.len()) == 0).then(None).otherwise(pl.col("value")).alias("value")
    )
    with pytest.raises(TractabilityError, match="null"):
        tr.build_long(with_null, GENES)
    with pytest.raises(GeneIdError, match="not in the gene index"):
        tr.build_long(src, GENES.filter(pl.col("gene_id") != G_POCKET))


def test_long_rejects_changed_schema():
    with pytest.raises(TractabilityError, match="expected Boolean"):
        tr.build_long(source().with_columns(pl.col("value").cast(pl.Int8)), GENES)
    with pytest.raises(TractabilityError, match="unexpected columns"):
        tr.build_long(source().with_columns(pl.lit(1).alias("extra")), GENES)


def test_unknown_gene_ids_counts_absent_and_null():
    ids = pl.Series([G_APPROVED, "ENSG00000999999", None, "ENSG00000999999"])
    assert tr.unknown_gene_ids(ids, GENES) == ["ENSG00000999999", "None"]


# ---- roll-up -------------------------------------------------------------------------


def test_rollup_takes_the_strongest_true_bucket_per_modality():
    rolled = by_gene(tr.rollup(tr.build_long(source(), GENES)))
    assert set(rolled) == set(TRUE)

    a = rolled[G_APPROVED]
    assert (a["sm_category"], a["sm_rank"], a["sm_tier"]) == ("approved_drug", 1, tr.TIER_CLINICAL)
    # All true buckets are listed, strongest first, with Open Targets' own names.
    assert a["sm_buckets_true"] == ["Approved Drug", "High-Quality Ligand", "Druggable Family"]
    # Two weak PROTAC buckets: the category is the earlier one in the ladder.
    assert a["protac_category"] == "ubiquitination_site_database"
    assert a["protac_tier"] == tr.TIER_INDIRECT
    assert a["ab_category"] == tr.NO_EVIDENCE

    p = rolled[G_POCKET]
    assert (p["sm_category"], p["sm_tier"]) == ("medium_quality_pocket", tr.TIER_INDIRECT)
    assert p["ab_category"] == "location_gene_ontology_high_confidence"
    assert p["ab_buckets_true"] == ["GO CC high conf", "Human Protein Atlas loc"]

    c = rolled[G_CLINIC_AB]
    assert (c["ab_category"], c["ab_rank"]) == ("phase1_trial", 3)
    assert c["other_clinical_category"] == "phase2_or_3_trial"
    assert c["protac_category"] == "protein_half_life_measured"


def test_rollup_all_false_is_no_evidence_with_worst_rank():
    n = by_gene(tr.rollup(tr.build_long(source(), GENES)))[G_NOTHING]
    for code, (_name, prefix) in tr.MODALITIES.items():
        assert n[f"{prefix}_category"] == tr.NO_EVIDENCE
        assert n[f"{prefix}_tier"] == tr.TIER_NONE
        assert n[f"{prefix}_rank"] == tr.none_rank(code)
        assert n[f"{prefix}_buckets_true"] == []


def test_rollup_modalities_are_independent():
    """Evidence for one kind of drug never leaks into another kind's category."""
    only_sm = {G_APPROVED: {("SM", "Approved Drug")}}
    r = by_gene(tr.rollup(tr.build_long(source(only_sm), GENES)))[G_APPROVED]
    assert r["sm_category"] == "approved_drug"
    assert (
        r["ab_category"] == r["protac_category"] == r["other_clinical_category"] == tr.NO_EVIDENCE
    )


def test_rollup_without_share_alike_buckets_drops_clinical_precedent():
    long = tr.build_long(source(), GENES)
    r = by_gene(tr.rollup(long, exclude_share_alike=True))
    # Approved Drug and High-Quality Ligand come from ChEMBL; Druggable Family does not.
    assert r[G_APPROVED]["sm_category"] == "druggable_family"
    assert r[G_APPROVED]["sm_buckets_true"] == ["Druggable Family"]
    assert r[G_CLINIC_AB]["ab_category"] == "location_uniprot_high_confidence"
    assert r[G_CLINIC_AB]["other_clinical_category"] == tr.NO_EVIDENCE
    # Human Protein Atlas is share-alike too; the Gene Ontology bucket remains.
    assert r[G_POCKET]["ab_buckets_true"] == ["GO CC high conf"]


# ---- annotations and the wide table --------------------------------------------------


def prioritisation() -> pl.DataFrame:
    base = {c: [None] * 5 for c in tr.PRIORITISATION_SCHEMA}
    base["targetId"] = GENES["gene_id"].to_list()
    base["isInMembrane"] = [0, 1, 0, None, 1]
    base["isSecreted"] = [0, 0, 1, None, 0]
    base["hasSafetyEvent"] = [-1, None, None, None, None]
    base["hasPocket"] = [0, 0, 0, None, 0]
    base["hasLigand"] = [1, 0, 0, None, 0]
    base["hasSmallMoleculeBinder"] = [1, 0, 0, None, 0]
    base["hasHighQualityChemicalProbes"] = [1, 0, None, None, None]
    base["maxClinicalStage"] = [1.0, None, None, None, 0.2]
    base["geneticConstraint"] = [-1.0, 0.5, None, None, 1.0]
    return pl.DataFrame(base, schema=tr.PRIORITISATION_SCHEMA)


def safety() -> pl.DataFrame:
    eff = pl.List(pl.Struct({"direction": pl.String, "dosing": pl.String}))
    return pl.DataFrame(
        {
            "targetId": [G_APPROVED] * 4,
            "event": ["gynecomastia", "gynecomastia", "liver complications", "receptor binding"],
            "datasource": [
                "Bowes et al. (2012)",
                "Lynch et al. (2017)",
                "Bowes et al. (2012)",
                "ToxCast",
            ],
            "effects": [
                [{"direction": tr.DIRECTION_INHIBITION, "dosing": "general"}],
                [{"direction": tr.DIRECTION_INHIBITION, "dosing": "acute"}],
                [{"direction": tr.DIRECTION_ACTIVATION, "dosing": "general"}],
                None,
            ],
        },
        schema={"targetId": pl.String, "event": pl.String, "datasource": pl.String, "effects": eff},
    )


def target() -> pl.DataFrame:
    cls = pl.List(pl.Struct({"id": pl.Int64, "label": pl.String, "level": pl.String}))
    loc = pl.List(pl.Struct({"location": pl.String, "source": pl.String}))
    return pl.DataFrame(
        {
            "id": GENES["gene_id"].to_list(),
            "targetClass": [
                [
                    {"id": 1, "label": "Nuclear receptor", "level": "l2"},
                    {"id": 1, "label": "Transcription factor", "level": "l1"},
                ],
                None,
                [],
                None,
                None,
            ],
            "subcellularLocations": [
                [
                    {"location": "Nucleus", "source": "uniprot"},
                    {"location": "Cytosol", "source": "HPA_main"},
                ],
                [{"location": "Plasma membrane", "source": "HPA_main"}],
                None,
                None,
                [{"location": "Secreted", "source": "uniprot"}],
            ],
        },
        schema={"id": pl.String, "targetClass": cls, "subcellularLocations": loc},
    )


def test_safety_counts_distinct_events_and_splits_by_direction():
    s = by_gene(tr.summarize_safety(safety()))[G_APPROVED]
    assert s["safety_event_count"] == 3  # gynecomastia reported twice counts once
    assert s["safety_row_count"] == 4
    assert s["safety_events"] == ["gynecomastia", "liver complications", "receptor binding"]
    assert s["safety_datasources"] == ["Bowes et al. (2012)", "Lynch et al. (2017)", "ToxCast"]
    assert s["safety_events_on_inhibition"] == ["gynecomastia"]
    assert s["safety_events_on_activation"] == ["liver complications"]


def test_safety_rejects_unknown_direction():
    bad = safety().with_columns(
        pl.lit([{"direction": "Sideways", "dosing": None}], dtype=safety().schema["effects"]).alias(
            "effects"
        )
    )
    with pytest.raises(TractabilityError, match="unknown effect directions"):
        tr.summarize_safety(bad)


def test_prioritisation_flags_become_nullable_booleans():
    prio, info = tr.tidy_prioritisation(prioritisation())
    p = by_gene(prio)
    assert p[G_POCKET]["is_membrane"] is True
    assert p[G_APPROVED]["is_membrane"] is False
    assert p[G_NONCODING]["is_membrane"] is None  # no data stays unknown, never False
    assert p[G_APPROVED]["has_safety_event"] is True
    assert p[G_POCKET]["has_safety_event"] is None
    assert p[G_APPROVED]["max_clinical_stage_score"] == 1.0
    assert "is_cancer_driver" not in "".join(prio.columns)
    assert set(info["dropped_fields"]) == set(tr.PRIORITISATION_DROPPED)
    assert set(prio.columns) == {"gene_id"} | {n for n, _m in tr.PRIORITISATION_KEPT.values()}


def test_prioritisation_rejects_out_of_range_values():
    bad = prioritisation().with_columns(pl.lit(2, dtype=pl.Int32).alias("isInMembrane"))
    with pytest.raises(TractabilityError, match="isInMembrane"):
        tr.tidy_prioritisation(bad)


def test_crosscheck_passes_when_flags_equal_buckets_and_fails_otherwise():
    long = tr.build_long(source(), GENES)
    out = tr.crosscheck_prioritisation(prioritisation(), long)
    assert all(v["mismatches"] == 0 for v in out.values())
    bad = prioritisation().with_columns(pl.lit(0, dtype=pl.Int32).alias("hasLigand"))
    with pytest.raises(TractabilityError, match="hasLigand disagrees"):
        tr.crosscheck_prioritisation(bad, long)


def test_target_summary_orders_classes_broadest_first():
    t = by_gene(tr.summarize_target(target()))
    assert t[G_APPROVED]["target_classes"] == ["Transcription factor", "Nuclear receptor"]
    assert t[G_APPROVED]["uniprot_locations"] == ["Nucleus"]
    assert t[G_APPROVED]["hpa_locations"] == ["Cytosol"]
    assert t[G_NOTHING]["target_classes"] == []
    assert t[G_CLINIC_AB]["uniprot_locations"] == ["Secreted"]


def wide() -> pl.DataFrame:
    long = tr.build_long(source(), GENES)
    prio, _ = tr.tidy_prioritisation(prioritisation())
    return tr.build_wide(
        GENES, tr.rollup(long), prio, tr.summarize_safety(safety()), tr.summarize_target(target())
    )


def test_wide_has_one_row_per_gene_and_separates_not_assessed_from_no_evidence():
    w = wide()
    assert w.height == GENES.height
    rows = by_gene(w)
    lnc = rows[G_NONCODING]
    assert lnc["in_tractability_table"] is False
    for _name, prefix in tr.MODALITIES.values():
        assert lnc[f"{prefix}_category"] == tr.NOT_ASSESSED
        assert lnc[f"{prefix}_tier"] == tr.NOT_ASSESSED
        assert lnc[f"{prefix}_rank"] is None
        assert lnc[f"{prefix}_buckets_true"] == []
    assert rows[G_NOTHING]["sm_category"] == tr.NO_EVIDENCE
    assert rows[G_NOTHING]["in_tractability_table"] is True
    assert rows[G_NOTHING]["safety_event_count"] == 0
    assert rows[G_NOTHING]["safety_events"] == []
    assert rows[G_APPROVED]["safety_event_count"] == 3


def test_rna_is_reported_as_not_assessed_for_every_gene():
    w = wide()
    assert w["rna_category"].unique().to_list() == [tr.RNA_CATEGORY]
    assert not [c for c in w.columns if c.startswith("rna_") and c != "rna_category"]
    assert "delivery" in tr.RNA_NOTE


def test_modalities_are_never_merged_into_one_score():
    cols = wide().columns
    assert not [c for c in cols if "overall" in c or "combined" in c or c == "tractability_score"]


def test_category_counts_cover_every_gene_once_per_modality():
    w = wide()
    counts = tr.category_counts(w)
    for name, _prefix in tr.MODALITIES.values():
        assert sum(counts[name]["by_category"].values()) == w.height
        assert sum(counts[name]["by_tier"].values()) == w.height
    assert counts["small_molecule"]["by_category"]["approved_drug"] == 1
    assert counts["small_molecule"]["by_category"][tr.NOT_ASSESSED] == 1
    assert counts["small_molecule"]["by_category"][tr.NO_EVIDENCE] == 2
    assert counts["antibody"]["by_tier"][tr.TIER_CLINICAL] == 1


def test_example_rows_fail_on_unresolved_symbol():
    w = wide()
    out = tr.example_rows(w, GENES, symbols=("APPR",))
    assert out["APPR"]["sm_category"] == "approved_drug"
    with pytest.raises(TractabilityError, match="did not resolve"):
        tr.example_rows(w, GENES, symbols=("NOPE",))


def test_disagreements_are_counted_not_corrected():
    w = wide()
    d = tr.disagreements(w)
    # G_APPROVED (small molecule) and G_CLINIC_AB (antibody, other) have clinical buckets.
    assert d["genes_with_a_clinical_bucket"] == 2
    assert d["clinical_bucket_but_no_max_clinical_stage"] == 0
    assert d["approved_bucket_but_max_clinical_stage_below_1"] == 0
    # G_POCKET: high-confidence antibody location, flagged membrane -> not a disagreement.
    assert d["antibody_high_confidence_location_genes"] == 1
    assert d["of_which_neither_is_membrane_nor_is_secreted"] == 0
    assert tr.build_long(source(), GENES).height == 4 * 28  # inputs untouched
