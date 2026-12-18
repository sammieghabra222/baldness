"""Candidate list: universe, quadrant rules, orderings, flags, notes, licence separation."""

import polars as pl
import pytest

from aga import candidates as cd
from aga.geneids import GENE_INDEX_SCHEMA

G = "ENSG000000000{:02d}".format
AAA, BBB, CCC, DDD, EEE, FFF, AND, XXX, MMM, ZZZ = (G(i) for i in range(1, 11))


def gene(gene_id, symbol, chrom="1"):
    return {
        "gene_id": gene_id,
        "symbol": symbol,
        "biotype": "protein_coding",
        "chrom": chrom,
        "start": 1,
        "end": 100,
        "strand": 1,
        "tss": 1,
        "symbol_is_unique": True,
        "hgnc_id": None,
        "hgnc_symbol": None,
    }


@pytest.fixture
def genes():
    rows = [
        gene(AAA, "AAA"),
        gene(BBB, "BBB"),
        gene(CCC, "CCC"),
        gene(DDD, "DDD"),
        gene(EEE, "EEE"),
        gene(FFF, "FFF"),
        gene(AND, "ANDRO"),
        gene(XXX, "XGENE", chrom="X"),
        gene(MMM, "MMM"),
        gene(ZZZ, "ZZZ"),
    ]
    return pl.DataFrame(rows, schema=GENE_INDEX_SCHEMA)


def genetic_row(gene_id, tier, l2g, *, n_regions=1, **over):
    base = {
        "gene_id": gene_id,
        "genetic_tier": tier,
        "tier_region_id": "1:1-2",
        "n_regions": n_regions,
        "n_credible_sets": 0 if tier == "G4" else 3,
        "best_l2g": l2g,
        "best_region_id": "1:1-2",
        "n_regions_where_top_gene": 0,
        "best_confidence": None if tier == "G4" else 3,
        "n_studies": 2,
        "n_publications": 2,
        "max_neglog10_p": 20.0,
        "has_burden_evidence": False,
        "on_chrom_x": False,
        "in_wide_region": False,
        "in_manual_block": False,
        "has_near_tie": False,
        "evidence_types": ["proximity_only" if tier == "G4" else "l2g"],
        "is_androgen_pathway": False,
    }
    return base | over


def regrowth_row(gene_id, best, lit, **over):
    counted = 0 if best is None else 2
    mouse = 2 if (best is not None and lit is None) else 0
    base = {
        "gene_id": gene_id,
        "n_r1": counted if best == "R1" else 0,
        "n_r2": counted if best == "R2" else 0,
        "n_r3": counted if best == "R3" else 0,
        "n_r4": counted if best == "R4" else 0,
        "n_r3_literature": counted - mouse if best == "R3" else 0,
        "n_r3_mouse_terms": mouse,
        "n_counted": counted,
        "n_not_counted": 3 if best is None else 0,
        "best_tier": best,
        "best_literature_tier": lit,
        "has_aga_context": False,
        "is_androgen_pathway_any": False,
        "directions": ["unclear"] if counted else [],
        "n_activity_helps_hair": 0,
        "n_activity_harms_hair": 0,
        "has_conflicting_direction": False,
        "has_negative_result": False,
        "n_sources": 1 if counted else 0,
        "n_literature_sources": 1 if lit else 0,
        "regrowth_summary": "summary",
    }
    return base | over


def tract_row(gene_id, *, sm="none", ab="none", protac="none", other="none", assessed=True):
    tiers = {"sm": sm, "ab": ab, "protac": protac, "other_clinical": other}
    row = {
        "gene_id": gene_id,
        "in_tractability_table": assessed,
        "rna_category": "not_assessed_by_open_targets",
        "is_membrane": None,
        "is_secreted": None,
        "has_safety_event": None,
        "safety_event_count": 0,
        "genetic_constraint": None,
    }
    for prefix, tier in tiers.items():
        tier = tier if assessed else "not_assessed"
        row[f"{prefix}_tier"] = tier
        row[f"{prefix}_category"] = "no_evidence" if tier == "none" else tier
    return row


@pytest.fixture
def frames(genes):
    genetic = pl.DataFrame(
        [
            genetic_row(AAA, "G1", 0.90),
            genetic_row(BBB, "G1", 0.95, has_near_tie=True),
            genetic_row(CCC, "G2", 0.99, n_regions=1),
            genetic_row(DDD, "G3", 0.40, n_regions=2),
            genetic_row(EEE, "G4", None, n_regions=1),
            genetic_row(FFF, "G4", None, n_regions=1),
            genetic_row(AND, "G1", 0.97, is_androgen_pathway=True),
            genetic_row(XXX, "G2", 0.99, n_regions=2, on_chrom_x=True, in_manual_block=True),
        ],
        schema=cd.GENETIC_REQUIRED,
    )
    gene_locus = pl.DataFrame(
        [
            {
                "gene_id": g,
                "region_id": "1:1-2",
                "top_competitor_gene_id": BBB if g == DDD else None,
                "top_competitor_symbol": "BBB" if g == DDD else None,
                "top_competitor_l2g": 0.95 if g == DDD else None,
            }
            for g in genetic["gene_id"].to_list()
        ],
        schema=cd.GENE_LOCUS_REQUIRED,
    )
    regrowth = pl.DataFrame(
        [
            regrowth_row(AAA, "R1", "R1", has_aga_context=True, has_negative_result=True),
            regrowth_row(BBB, None, None),  # items on file, nothing counted
            regrowth_row(DDD, "R2", "R2", has_conflicting_direction=True),
            regrowth_row(EEE, "R3", None),  # mouse database only
            regrowth_row(MMM, "R1", "R1"),  # regrowth only
            regrowth_row(ZZZ, None, None),  # nothing counted and no genetics: not listed
        ],
        schema=cd.REGROWTH_REQUIRED,
    )
    regrowth_evidence = pl.DataFrame(
        [
            {"gene_id": AAA, "evidence_kind": "clinical_trial_failed", "counted": True},
            {"gene_id": AAA, "evidence_kind": "clinical_trial_aga", "counted": True},
            {"gene_id": MMM, "evidence_kind": "clinical_trial_failed", "counted": False},
        ],
        schema=cd.REGROWTH_EVIDENCE_REQUIRED,
    )
    tractability = pl.DataFrame(
        [
            tract_row(AAA, sm="clinical_precedent", ab="indirect_or_predicted"),
            tract_row(BBB),
            tract_row(CCC, sm="direct_evidence", protac="indirect_or_predicted"),
            tract_row(DDD),
            tract_row(EEE, assessed=False),
            tract_row(FFF),
            tract_row(AND, sm="clinical_precedent"),
            tract_row(XXX),
            tract_row(MMM, other="clinical_precedent"),
            tract_row(ZZZ),
        ],
        schema=cd.TRACTABILITY_REQUIRED,
    )
    androgen = pl.DataFrame({"gene_id": [AND], "androgen_pathway_role": ["receptor"]})
    return {
        "genetic": genetic,
        "gene_locus": gene_locus,
        "regrowth": regrowth,
        "regrowth_evidence": regrowth_evidence,
        "tractability": tractability,
        "androgen": androgen,
    }


@pytest.fixture
def built(genes, frames):
    table, report = cd.build(genes, **frames)
    return table, report


def by_symbol(table):
    return {r["symbol"]: r for r in table.to_dicts()}


# ---- quadrant rule ----------------------------------------------------------------


def test_quadrant_rule():
    assert cd.quadrant(True, True) == cd.Q_BOTH
    assert cd.quadrant(True, False) == cd.Q_GENETICS
    assert cd.quadrant(False, True) == cd.Q_REGROWTH
    with pytest.raises(cd.CandidateError):
        cd.quadrant(False, False)


@pytest.mark.parametrize(
    ("tier", "lit", "expected"),
    [
        ("G1", "R1", cd.Q_BOTH),
        ("G2", "R4", cd.Q_BOTH),
        ("G2", None, cd.Q_GENETICS),
        ("G3", "R1", cd.Q_REGROWTH),
        (None, "R2", cd.Q_REGROWTH),
        ("G3", None, cd.Q_BELOW),
        ("G4", None, cd.Q_BELOW),
    ],
)
def test_strict_quadrant_rule(tier, lit, expected):
    assert cd.quadrant_strict(tier, lit) == expected


def test_universe_and_quadrants(built):
    table, report = built
    rows = by_symbol(table)
    # ZZZ has regrowth rows on file but nothing counted and no genetics: not a candidate.
    assert set(rows) == {"AAA", "BBB", "CCC", "DDD", "EEE", "FFF", "ANDRO", "XGENE", "MMM"}
    assert report["inputs"]["regrowth_genes_left_out_of_universe"] == 1
    assert rows["MMM"]["universe_source"] == cd.U_REGROWTH_ONLY
    assert rows["AAA"]["universe_source"] == cd.U_GENETIC
    assert rows["AAA"]["evidence_quadrant"] == cd.Q_BOTH
    # Items on file but none counted is NOT regrowth evidence.
    assert rows["BBB"]["evidence_quadrant"] == cd.Q_GENETICS
    assert rows["BBB"]["has_regrowth_evidence"] is False
    assert rows["BBB"]["regrowth_n_not_counted"] == 3
    assert rows["MMM"]["evidence_quadrant"] == cd.Q_REGROWTH
    # Inclusive: proximity-only genetics plus a mouse database entry still counts as both;
    # the strict quadrant shows how thin that is.
    assert rows["EEE"]["evidence_quadrant"] == cd.Q_BOTH
    assert rows["EEE"]["evidence_quadrant_strict"] == cd.Q_BELOW
    assert rows["DDD"]["evidence_quadrant_strict"] == cd.Q_REGROWTH
    assert report["evidence_quadrant"] == {cd.Q_BOTH: 3, cd.Q_GENETICS: 5, cd.Q_REGROWTH: 1}
    assert sum(report["evidence_quadrant_strict"].values()) == table.height
    assert report["genetic_tier"] == {"G1": 3, "G2": 2, "G3": 1, "G4": 2}


def test_no_column_mixes_the_axes(built):
    table, _ = built
    # The only orderings are on the genetic axis; nothing is called a score.
    assert not [c for c in table.columns if "score" in c or "combined" in c or "overall" in c]
    rows = by_symbol(table)
    # A regrowth-only gene has no genetic rank; regrowth evidence never moves a rank.
    assert rows["MMM"]["rank_genetic"] is None
    assert rows["BBB"]["rank_genetic"] < rows["AAA"]["rank_genetic"]


# ---- orderings --------------------------------------------------------------------


def test_rank_genetic_orders_by_tier_then_l2g_then_regions(built):
    table, _ = built
    rows = by_symbol(table)
    rank = {s: r["rank_genetic"] for s, r in rows.items()}
    # G1 by L2G: ANDRO 0.97, BBB 0.95, AAA 0.90. Tier beats L2G: CCC (G2, 0.99) comes after.
    assert (rank["ANDRO"], rank["BBB"], rank["AAA"]) == (1, 2, 3)
    # G2 tie on L2G broken by number of regions: XGENE (2) before CCC (1).
    assert (rank["XGENE"], rank["CCC"]) == (4, 5)
    assert rank["DDD"] == 6
    # Full ties share a rank: no alphabetical order passed off as evidence.
    assert rank["EEE"] == rank["FFF"] == 7
    assert rank["MMM"] is None


def test_rank_without_androgen_is_a_filter_not_a_penalty(built):
    table, report = built
    rows = by_symbol(table)
    assert rows["ANDRO"]["rank_genetic"] == 1  # still surfaced, at its own rank
    assert rows["ANDRO"]["rank_genetic_non_androgen"] is None
    assert rows["BBB"]["rank_genetic_non_androgen"] == 1
    assert rows["AAA"]["rank_genetic_non_androgen"] == 2
    assert rows["XGENE"]["rank_genetic_non_androgen"] == 3
    # The relative order of the remaining genes is unchanged.
    others = [r for r in table.to_dicts() if r["rank_genetic_non_androgen"] is not None]
    assert sorted(others, key=lambda r: r["rank_genetic"]) == sorted(
        others, key=lambda r: (r["rank_genetic_non_androgen"], r["rank_genetic"])
    )
    assert report["n_ranked"] == 8
    assert report["n_ranked_non_androgen"] == 7


def test_row_order_is_rank_then_regrowth_only(built):
    table, _ = built
    assert table["symbol"].to_list() == [
        "ANDRO",
        "BBB",
        "AAA",
        "XGENE",
        "CCC",
        "DDD",
        "EEE",
        "FFF",
        "MMM",
    ]


# ---- flags ------------------------------------------------------------------------


def test_flags(built):
    table, _ = built
    rows = by_symbol(table)
    assert rows["AAA"]["flags"] == ["negative_regrowth_result", "failed_clinical_trial"]
    assert rows["AAA"]["regrowth_n_failed_clinical_trials"] == 1
    assert rows["BBB"]["flags"] == ["near_tie"]
    assert rows["XGENE"]["flags"] == ["ar_block", "chrom_x"]
    assert rows["DDD"]["flags"] == ["conflicting_regrowth_direction"]
    assert rows["EEE"]["flags"] == [
        "proximity_only",
        "regrowth_mouse_database_only",
        "tractability_not_assessed",
    ]
    assert rows["ANDRO"]["flags"] == ["androgen_pathway"]
    # An uncounted failed-trial row does not flag the gene.
    assert rows["MMM"]["flags"] == []
    assert rows["MMM"]["regrowth_n_failed_clinical_trials"] == 0
    assert set(f for r in rows.values() for f in r["flags"]) <= set(cd.FLAGS)


# ---- note templates ---------------------------------------------------------------


def test_note_strong_genetics_without_regrowth_reads_differently(built):
    table, _ = built
    rows = by_symbol(table)
    with_both, genetics_only = (
        rows["AAA"]["plain_language_note"],
        rows["BBB"]["plain_language_note"],
    )
    assert "strongest tier (G1)" in with_both and "strongest tier (G1)" in genetics_only
    assert "Regrowth: NO counted evidence" in genetics_only
    assert "3 items on file not counted" in genetics_only
    assert "NO counted evidence" not in with_both
    assert "evidence in people" in with_both
    assert "1 clinical trial recorded as failed" in with_both
    assert "at least one about pattern baldness itself" in with_both


def test_note_has_four_parts_and_matches_fields(built):
    table, _ = built
    for row in table.to_dicts():
        note = row["plain_language_note"]
        assert note.count("Genetics:") == 1
        assert note.count("Regrowth:") == 1
        assert note.count("Druggability") == 1
        assert note.count("Main caveat:") == 1
        assert row["symbol"] in note
    rows = by_symbol(table)
    assert "score 0.90 on a 0 to 1 scale" in rows["AAA"]["plain_language_note"]
    assert "third tier (G3)" in rows["DDD"]["plain_language_note"]
    assert "best-scoring other gene there is BBB (0.95)" in rows["DDD"]["plain_language_note"]
    assert "weakest tier (G4)" in rows["FFF"]["plain_language_note"]
    assert (
        "only a mouse database entry (2 hair-related traits" in rows["EEE"]["plain_language_note"]
    )
    assert "Genetics: none." in rows["MMM"]["plain_language_note"]


def test_note_tractability_wording(built):
    table, _ = built
    rows = by_symbol(table)
    aaa = cd.tractability_sentence(rows["AAA"])
    assert aaa.startswith("Druggability by drug type: small molecule: a drug of this kind")
    assert "antibody: only indirect or predicted hints" in aaa
    assert "degrader: nothing" in aaa
    assert "other drug type" not in aaa  # only mentioned when something reached trials
    assert "small molecule: direct laboratory evidence" in cd.tractability_sentence(rows["CCC"])
    assert "records no evidence" in cd.tractability_sentence(rows["BBB"])
    assert "not assessed" in cd.tractability_sentence(rows["EEE"])
    assert "other drug type: a drug of this kind" in cd.tractability_sentence(rows["MMM"])


def test_note_caveat_priority(built):
    table, _ = built
    rows = by_symbol(table)
    assert "already-known androgen" in cd.caveat_sentence(rows["ANDRO"])
    assert "androgen receptor gene (AR)" in cd.caveat_sentence(rows["XGENE"])
    assert "scores almost as high" in cd.caveat_sentence(rows["BBB"])
    assert "same UK Biobank men" in cd.caveat_sentence(rows["AAA"])
    assert "no genetic signal" in cd.caveat_sentence(rows["MMM"])
    chrx_only = rows["XGENE"] | {"in_ar_block": False}
    assert "on the X chromosome" in cd.caveat_sentence(chrx_only)
    wide = rows["AAA"] | {"in_wide_region": True}
    assert "very wide" in cd.caveat_sentence(wide)


def test_note_is_deterministic(genes, frames):
    first, _ = cd.build(genes, **frames)
    second, _ = cd.build(genes, **frames)
    assert first.equals(second)


# ---- licence separation -----------------------------------------------------------


def test_candidate_table_has_no_pharmacology_columns(built):
    table, _ = built
    cd.assert_no_pharmacology_columns(table.columns)
    assert list(table.columns) == list(cd.CANDIDATE_SCHEMA)


@pytest.mark.parametrize(
    "column", ["n_drugs", "max_stage", "top_drugs", "aga_drug_names", "has_chemical_probe"]
)
def test_pharmacology_column_name_fails(column):
    assert column in cd.PHARMACOLOGY_COLUMNS
    with pytest.raises(cd.CandidateError, match="licence separation"):
        cd.assert_no_pharmacology_columns(["gene_id", "symbol", column])


def test_pharmacology_looking_column_name_fails():
    with pytest.raises(cd.CandidateError, match="licence separation"):
        cd.assert_no_pharmacology_columns(["gene_id", "best_chembl_id"])
    with pytest.raises(cd.CandidateError, match="licence separation"):
        cd.assert_no_pharmacology_columns(["gene_id", "approved_drug_count"])


def test_join_keys_are_allowed():
    cd.assert_no_pharmacology_columns(["gene_id", "symbol", "genetic_tier"])


def test_pharmacology_view_is_keyed_by_gene_and_separate(built):
    table, _ = built
    pharm = pl.DataFrame(
        {
            "gene_id": [AAA, ZZZ],
            "symbol": ["AAA", "ZZZ"],
            "n_drugs": [4, 1],
            "max_stage": ["APPROVAL", "PHASE_1"],
        },
        schema_overrides={"n_drugs": pl.UInt32},
    )
    view = cd.pharmacology_view(table, pharm)
    assert view.height == table.height  # one row per candidate; ZZZ is not a candidate
    assert view.columns == ["gene_id", "symbol", "has_pharmacology_record", "n_drugs", "max_stage"]
    rows = by_symbol(view)
    assert rows["AAA"]["has_pharmacology_record"] is True and rows["AAA"]["n_drugs"] == 4
    assert rows["BBB"]["has_pharmacology_record"] is False and rows["BBB"]["n_drugs"] is None
    # No genetic or regrowth column leaks into the share-alike file.
    assert not set(view.columns) & (set(cd.GENETIC_COLUMNS) | set(cd.REGROWTH_COLUMNS))
    # And the view itself would be rejected as a candidate table.
    with pytest.raises(cd.CandidateError):
        cd.assert_no_pharmacology_columns(view.columns)


# ---- missing axes and validation --------------------------------------------------


def test_missing_regrowth_axis_is_marked_not_built(genes, frames):
    frames |= {"regrowth": None, "regrowth_evidence": None}
    table, report = cd.build(genes, **frames)
    assert report["axes_not_built"] == ["regrowth"]
    assert table.height == 8  # genetic genes only
    assert set(table["evidence_quadrant"].to_list()) == {"regrowth axis not built"}
    assert all(a == ["regrowth"] for a in table["axes_not_built"].to_list())
    assert all(
        "Regrowth: this part of the analysis has not been built" in n
        for n in table["plain_language_note"].to_list()
    )
    assert "NO counted evidence" not in " ".join(table["plain_language_note"].to_list())
    md = cd.render_markdown(table, report | {"outputs": {}}, pharmacology_built=False)
    assert "NOT BUILT" in md and "regrowth" in md


def test_missing_tractability_axis_is_marked_not_built(genes, frames):
    frames |= {"tractability": None}
    table, report = cd.build(genes, **frames)
    assert report["axes_not_built"] == ["tractability"]
    assert table["sm_tier"].null_count() == table.height
    assert all(
        "Druggability: this part of the analysis has not been built" in n
        for n in table["plain_language_note"].to_list()
    )


def test_no_universe_fails(genes, frames):
    frames |= {"regrowth": None, "regrowth_evidence": None, "genetic": None, "gene_locus": None}
    with pytest.raises(cd.CandidateError, match="no universe"):
        cd.build(genes, **frames)


def test_unknown_gene_id_fails(genes, frames):
    frames["regrowth"] = pl.concat(
        [
            frames["regrowth"],
            pl.DataFrame([regrowth_row(G(99), "R1", "R1")], schema=cd.REGROWTH_REQUIRED),
        ]
    )
    with pytest.raises(ValueError, match="not in the gene index"):
        cd.build(genes, **frames)


def test_candidate_missing_from_tractability_fails(genes, frames):
    frames["tractability"] = frames["tractability"].filter(pl.col("gene_id") != MMM)
    with pytest.raises(cd.CandidateError, match="no row in gene_tractability"):
        cd.build(genes, **frames)


def test_unknown_tier_fails(genes, frames):
    frames["genetic"] = frames["genetic"].with_columns(
        pl.when(pl.col("gene_id") == AAA)
        .then(pl.lit("G9"))
        .otherwise("genetic_tier")
        .alias("genetic_tier")
    )
    with pytest.raises(cd.CandidateError, match="unknown genetic tiers"):
        cd.build(genes, **frames)


def test_androgen_label_disagreement_fails(genes, frames):
    frames["androgen"] = pl.DataFrame({"gene_id": [AAA], "androgen_pathway_role": ["receptor"]})
    with pytest.raises(cd.CandidateError, match="androgen-pathway label"):
        cd.build(genes, **frames)


# ---- markdown report --------------------------------------------------------------


def test_markdown_report(built):
    table, report = built
    md = cd.render_markdown(table, report, pharmacology_built=True)
    assert "Open Targets release 26.12" in md
    assert "Pharmacology is omitted from this file because of its licence" in md
    assert "No replication cohort" in md and "L2G is a model prediction" in md
    assert "Tiers are conventions" in md
    assert "## Top 40 by genetic rank, androgen-pathway genes excluded" in md
    assert "## Androgen-pathway genes" in md
    assert "quadrant in full (3 genes)" in md
    assert 'Notable "regrowth only" genes (1 of 1)' in md
    top = md.split("## Top 40")[1].split("## Androgen-pathway genes")[0]
    assert "| ANDRO |" not in top and "| 1 | BBB |" in top
    andro = md.split("## Androgen-pathway genes")[1].split("## The")[0]
    assert "| ANDRO | receptor |" in andro
    # No pharmacology vocabulary leaks into the CC0 report.
    assert not [c for c in cd.PHARMACOLOGY_COLUMNS if f"`{c}`" in md]
