"""Gene-level genetic evidence: region chaining, near-ties, tier rules, proximity.

Every frame here is synthetic and small enough to check by hand.
"""

from __future__ import annotations

import polars as pl
import pytest

from aga import gene_evidence as ge


def _loci(rows: list[tuple]) -> pl.DataFrame:
    """rows: (locus_id, chrom, lead_min, lead_max, max_neglog10_p, raw_only, shoulder_of)."""
    return pl.DataFrame(
        [
            {
                "locus_id": r[0],
                "chrom": r[1],
                "lead_min": r[2],
                "lead_max": r[3],
                "n_signals": 1,
                "studies": ["S1"] if r[5] else ["S1", "S2"],
                "best_confidence": None if r[5] else 3,
                "max_neglog10_p": r[4],
                "raw_only": r[5],
                "shoulder_of": r[6],
            }
            for r in rows
        ],
        schema_overrides={
            "best_confidence": pl.Int8,
            "shoulder_of": pl.String,
            "n_signals": pl.UInt32,
            "max_neglog10_p": pl.Float64,
        },
    )


def _genes(rows: list[tuple]) -> pl.DataFrame:
    """rows: (gene_id suffix, symbol, chrom, tss, biotype)."""
    return pl.DataFrame(
        [
            {
                "gene_id": f"ENSG{r[0]:011d}",
                "symbol": r[1],
                "biotype": r[4] if len(r) > 4 else "protein_coding",
                "chrom": r[2],
                "start": r[3],
                "end": r[3] + 1000,
                "strand": 1,
                "tss": r[3],
                "symbol_is_unique": True,
                "hgnc_id": None,
                "hgnc_symbol": None,
            }
            for r in rows
        ],
        schema_overrides={"hgnc_id": pl.String, "hgnc_symbol": pl.String, "strand": pl.Int8},
    )


def _scores(rows: list[tuple]) -> pl.DataFrame:
    """rows: (credible_set, gene suffix, l2g, rank, study, publication, confidence, region)."""
    return pl.DataFrame(
        [
            {
                "credible_set_id": r[0],
                "gene_id": f"ENSG{r[1]:011d}",
                "l2g_score": r[2],
                "rank_in_credible_set": r[3],
                "study_id": r[4],
                "publication": r[5],
                "confidence": r[6],
                "region_id": r[7],
            }
            for r in rows
        ],
        schema_overrides={"confidence": pl.Int8, "rank_in_credible_set": pl.Int32},
    )


def gid(n: int) -> str:
    return f"ENSG{n:011d}"


# --------------------------------------------------------------------------------------
# Regions
# --------------------------------------------------------------------------------------


def test_shoulder_chain_resolves_to_root():
    loci = _loci(
        [
            ("A", "1", 1_000_000, 1_100_000, 50.0, False, None),
            ("B", "1", 1_500_000, 1_500_000, 20.0, True, "A"),
            ("C", "1", 1_900_000, 1_900_000, 9.0, True, "B"),
            ("D", "2", 5_000_000, 5_000_000, 8.0, True, None),
        ]
    )
    assert ge.shoulder_roots(loci) == {"A": "A", "B": "A", "C": "A", "D": "D"}
    membership, regions = ge.build_regions(loci, manual_blocks={})
    assert dict(membership.iter_rows()) == {"A": "A", "B": "A", "C": "A", "D": "D"}
    assert regions.height == 2
    a = regions.row(by_predicate=pl.col("region_id") == "A", named=True)
    assert (a["start"], a["end"], a["lead_span"]) == (1_000_000, 1_900_000, 900_000)
    assert a["n_loci"] == 3 and a["n_signals"] == 3
    assert a["locus_ids"] == ["A", "B", "C"]
    assert a["studies"] == ["S1", "S2"] and a["n_studies"] == 2
    assert a["max_neglog10_p"] == 50.0 and a["best_confidence"] == 3
    assert a["is_wide"] is True  # 900 kb > 800 kb, although no single locus is wide
    assert a["raw_only"] is False
    d = regions.row(by_predicate=pl.col("region_id") == "D", named=True)
    assert d["is_wide"] is False and d["raw_only"] is True and d["best_confidence"] is None
    assert int(regions["n_loci"].sum()) == loci.height


def test_shoulder_cycle_and_dangling_pointer_fail():
    cyc = _loci(
        [
            ("A", "1", 1, 1, 9.0, True, "B"),
            ("B", "1", 2, 2, 9.0, True, "A"),
        ]
    )
    with pytest.raises(ge.GeneEvidenceError, match="cycle"):
        ge.shoulder_roots(cyc)
    dangling = _loci([("A", "1", 1, 1, 9.0, True, "ZZ")])
    with pytest.raises(ge.GeneEvidenceError, match="unknown loci"):
        ge.shoulder_roots(dangling)


def test_manual_block_merges_roots_and_is_named_by_strongest():
    loci = _loci(
        [
            ("X1", "X", 100, 200, 30.0, False, None),
            ("X2", "X", 500, 500, 99.0, False, None),
            ("X3", "X", 700, 700, 10.0, True, "X2"),
            ("X4", "X", 5_000, 5_000, 10.0, True, None),  # outside the block
            ("A1", "1", 150, 150, 10.0, True, None),  # same coordinates, other chromosome
        ]
    )
    membership, regions = ge.build_regions(loci, manual_blocks={"blk": ("X", 0, 1_000, 3)})
    m = dict(membership.iter_rows())
    assert m == {"X1": "X2", "X2": "X2", "X3": "X2", "X4": "X4", "A1": "A1"}
    blk = regions.row(by_predicate=pl.col("region_id") == "X2", named=True)
    assert blk["manual_block"] == "blk" and blk["n_loci"] == 3 and blk["is_chrom_x"]
    assert regions.filter(pl.col("manual_block").is_not_null()).height == 1


def test_manual_block_count_mismatch_and_straddle_fail():
    loci = _loci(
        [
            ("X1", "X", 100, 200, 30.0, False, None),
            ("X2", "X", 900, 1_100, 99.0, False, None),
        ]
    )
    with pytest.raises(ge.GeneEvidenceError, match="straddle"):
        ge.build_regions(loci, manual_blocks={"blk": ("X", 0, 1_000, 1)})
    with pytest.raises(ge.GeneEvidenceError, match="expected 5 loci"):
        ge.build_regions(loci, manual_blocks={"blk": ("X", 0, 2_000, 5)})


# --------------------------------------------------------------------------------------
# Near-ties and competitors
# --------------------------------------------------------------------------------------


def test_near_tie_keeps_both_genes_visible():
    scores = _scores(
        [
            ("cs1", 1, 0.62, 1, "S1", "P1", 1, "R"),
            ("cs1", 2, 0.58, 2, "S1", "P1", 1, "R"),
            ("cs2", 2, 0.40, 1, "S2", "P2", 1, "R"),
            ("cs1", 3, 0.10, 3, "S1", "P1", 1, "R"),
            ("cs9", 4, 0.90, 1, "S1", "P1", 3, "LONE"),
        ]
    )
    out = ge.l2g_gene_locus(scores).sort("gene_id")
    g1, g2, g3, g4 = out.to_dicts()
    assert g1["is_top_gene"] and not g2["is_top_gene"] and not g3["is_top_gene"]
    assert g1["top_competitor_gene_id"] == gid(2)
    assert g1["top_competitor_l2g"] == pytest.approx(0.58)
    assert g1["l2g_margin"] == pytest.approx(0.04) and g1["is_near_tie"]
    assert g2["top_competitor_gene_id"] == gid(1)
    assert g2["l2g_margin"] == pytest.approx(-0.04) and g2["is_near_tie"]
    assert g2["n_credible_sets"] == 2 and g2["n_rank1"] == 1
    assert g2["n_studies"] == 2 and g2["n_publications"] == 2
    assert g3["top_competitor_gene_id"] == gid(1) and not g3["is_near_tie"]
    # A gene alone in its region has no competitor and is not a near-tie.
    assert g4["is_top_gene"] and g4["top_competitor_gene_id"] is None
    assert g4["l2g_margin"] is None and g4["is_near_tie"] is False


def test_exact_tie_marks_both_as_top():
    scores = _scores(
        [
            ("cs1", 1, 0.7, 1, "S1", "P1", 1, "R"),
            ("cs2", 2, 0.7, 1, "S2", "P2", 1, "R"),
        ]
    )
    out = ge.l2g_gene_locus(scores).sort("gene_id")
    assert out["is_top_gene"].to_list() == [True, True]
    assert out["top_competitor_gene_id"].to_list() == [gid(2), gid(1)]
    assert out["is_near_tie"].to_list() == [True, True]


# --------------------------------------------------------------------------------------
# Tier rules
# --------------------------------------------------------------------------------------


TIER_SCORES = [
    # gene 1: SuSiE rank 1 at 0.7, plus a second publication at 0.55 -> G1
    ("a1", 1, 0.70, 1, "S1", "P1", 3, "RA"),
    ("a2", 1, 0.55, 2, "S2", "P2", 1, "RA"),
    # gene 2: SuSiE rank 1 at 0.7 in two STUDIES of ONE publication -> G2, not G1
    ("b1", 2, 0.70, 1, "S1", "P1", 3, "RB"),
    ("b2", 2, 0.80, 1, "S3", "P1", 3, "RB"),
    # gene 3: rank 1 at 0.9 from PICS only, two publications -> G2 (no SuSiE)
    ("c1", 3, 0.90, 1, "S2", "P2", 1, "RC"),
    ("c2", 3, 0.90, 1, "S4", "P3", 1, "RC"),
    # gene 4: SuSiE 0.9 but ranked second -> G3
    ("c1", 4, 0.85, 2, "S2", "P2", 3, "RC"),
    # gene 5: rank 1 but only 0.45 -> G3 at 0.5, G2 at 0.4
    ("d1", 5, 0.45, 1, "S1", "P1", 3, "RD"),
    ("d2", 5, 0.45, 1, "S2", "P2", 1, "RD"),
    # gene 6: the two G1 conditions are met in DIFFERENT regions -> not G1
    ("e1", 6, 0.70, 1, "S1", "P1", 3, "RE"),
    ("f1", 6, 0.70, 1, "S2", "P2", 1, "RF"),
]


def _tiers(threshold: float) -> dict[tuple[int, str], str]:
    out = ge.tier_per_gene_region(_scores(TIER_SCORES), threshold)
    return {(int(g[4:]), r): t for g, r, t in out.iter_rows()}


def test_tier_rules_at_default_threshold():
    t = _tiers(0.5)
    assert t[(1, "RA")] == "G1"
    assert t[(2, "RB")] == "G2"
    assert t[(3, "RC")] == "G2"
    assert t[(4, "RC")] == "G3"
    assert t[(5, "RD")] == "G3"
    assert t[(6, "RE")] == "G2" and t[(6, "RF")] == "G2"


def test_tier_rules_move_with_threshold():
    assert _tiers(0.4)[(5, "RD")] == "G1"
    # At 0.6 gene 1's second publication (0.55) no longer counts.
    assert _tiers(0.6)[(1, "RA")] == "G2"
    assert _tiers(0.95)[(3, "RC")] == "G3"


def test_gene_takes_best_tier_and_labels():
    genes = _genes(
        [
            (1, "AAA", "1", 1_000),
            (2, "BBB", "X", 2_000),
            (3, "CCC", "1", 900_000),
        ]
    )
    loci = _loci(
        [
            ("R1", "1", 1_000, 2_000, 40.0, False, None),
            ("R2", "1", 600_000, 600_000, 12.0, False, None),
            ("RX", "X", 2_000, 2_000, 300.0, False, None),
            ("RAW", "1", 1_000_000, 1_000_000, 8.0, True, None),
        ]
    )
    _, regions = ge.build_regions(loci, manual_blocks={})
    scores = _scores(
        [
            ("a1", 1, 0.70, 1, "S1", "P1", 3, "R1"),
            ("a2", 1, 0.60, 1, "S2", "P2", 1, "R1"),
            ("a3", 1, 0.95, 2, "S2", "P2", 1, "R2"),  # higher score, worse tier
            ("x1", 2, 0.80, 1, "S2", "P2", 1, "RX"),
        ]
    )
    gl = ge.build_gene_locus(scores, regions, genes)
    assert not gl.select("gene_id", "region_id").is_duplicated().any()
    androgen = pl.DataFrame({"gene_id": [gid(2)], "androgen_pathway_role": ["receptor"]})
    gg = ge.build_gene_genetic(gl, regions, genes, {gid(3)}, androgen)
    a, b, c = gg.sort("gene_id").to_dicts()
    assert a["genetic_tier"] == "G1" and a["tier_region_id"] == "R1"
    assert a["best_l2g"] == pytest.approx(0.95) and a["best_region_id"] == "R2"
    assert a["max_neglog10_p"] == 12.0  # describes the best-score region
    assert a["n_regions"] == 2 and a["n_credible_sets"] == 3
    assert a["n_regions_where_top_gene"] == 2 and a["best_confidence"] == 3
    assert a["evidence_types"] == ["l2g"] and not a["is_androgen_pathway"]
    # chrX: same tier scale, flagged; PICS only, so G2 at best.
    assert b["genetic_tier"] == "G2" and b["on_chrom_x"] and b["is_androgen_pathway"]
    assert b["androgen_pathway_role"] == "receptor"
    # Proximity-only gene near the raw-only region; burden flag is carried separately.
    assert c["genetic_tier"] == "G4" and c["best_l2g"] is None
    assert c["best_region_id"] == "RAW" and c["n_credible_sets"] == 0
    assert c["evidence_types"] == ["proximity_only", "rare_variant_burden"]
    assert c["has_burden_evidence"] and not a["has_burden_evidence"]
    assert ge.tier_counts(gg) == {"G1": 1, "G2": 1, "G3": 0, "G4": 1}


# --------------------------------------------------------------------------------------
# Proximity candidates
# --------------------------------------------------------------------------------------


def test_proximity_only_for_unscored_regions_and_blocks():
    genes = _genes(
        [
            (1, "IN", "1", 1_050_000),  # inside the unscored region
            (2, "NEAR", "1", 1_300_000),  # 200 kb past its end
            (3, "FAR", "1", 1_350_001),  # 250,001 bp past: out
            (4, "EDGE", "1", 750_000),  # exactly 250 kb before: in
            (5, "RNA", "1", 1_060_000, "lncRNA"),  # not protein coding
            (6, "OTHERCHR", "2", 1_050_000),
            (7, "SCORED", "3", 500),  # scored region: no proximity rows at all
            (8, "UNSCORED3", "3", 600),
            (9, "BLKSCORED", "X", 100),
            (10, "BLKNEW", "X", 300),
        ]
    )
    loci = _loci(
        [
            ("RAW", "1", 1_000_000, 1_100_000, 9.0, True, None),
            ("SC", "3", 400, 700, 20.0, False, None),
            ("XB", "X", 50, 400, 90.0, False, None),
        ]
    )
    _, regions = ge.build_regions(loci, manual_blocks={"blk": ("X", 0, 1_000, 1)})
    scores = _scores(
        [
            ("s1", 7, 0.8, 1, "S1", "P1", 3, "SC"),
            ("x1", 9, 0.8, 1, "S1", "P1", 1, "XB"),
        ]
    )
    gl = ge.build_gene_locus(scores, regions, genes)
    prox = gl.filter(pl.col("evidence_type") == "proximity_only")
    got = {
        r["symbol"]: (r["region_id"], r["tss_distance_bp"], r["proximity_rank"])
        for r in prox.to_dicts()
    }
    assert got == {
        "IN": ("RAW", 0, 1),
        "NEAR": ("RAW", 200_000, 2),
        "EDGE": ("RAW", 250_000, 3),
        "BLKNEW": ("XB", 0, 1),
    }
    assert set(prox["genetic_tier"]) == {"G4"}
    assert prox["best_l2g"].null_count() == prox.height  # never a score
    basis = dict(prox.select("symbol", "proximity_basis").iter_rows())
    assert basis["IN"] == "region_without_l2g"
    assert basis["BLKNEW"] == "unscored_gene_in_manual_block"
    # L2G rows carry no proximity fields.
    l2g_rows = gl.filter(pl.col("evidence_type") == "l2g")
    assert l2g_rows["proximity_rank"].null_count() == l2g_rows.height
    assert sorted(l2g_rows["symbol"]) == ["BLKSCORED", "SCORED"]


def test_unknown_gene_id_fails():
    genes = _genes([(1, "AAA", "1", 1_000)])
    loci = _loci([("R1", "1", 1_000, 2_000, 40.0, False, None)])
    _, regions = ge.build_regions(loci, manual_blocks={})
    scores = _scores([("a1", 99, 0.7, 1, "S1", "P1", 3, "R1")])
    with pytest.raises(ValueError, match="not in the gene index"):
        ge.build_gene_locus(scores, regions, genes)


# --------------------------------------------------------------------------------------
# Score table, burden, androgen list
# --------------------------------------------------------------------------------------


def test_score_table_maps_credible_sets_and_groups_publications():
    credible_sets = pl.DataFrame(
        {
            "credible_set_id": ["c1", "c2", "c3"],
            "study_id": ["S1", "S2", "S3"],
            "lead_variant_id": ["1_100_A_G", "1_100_A_G", "1_900_C_T"],
            "confidence": pl.Series([3, 3, 1], dtype=pl.Int8),
        }
    )
    signals = pl.DataFrame(
        {
            "signal_id": ["ot:S1:1_100_A_G", "ot:S2:1_100_A_G", "ot:S3:1_900_C_T"],
            "locus_id": ["L1", "L1", "L2"],
        }
    )
    membership = pl.DataFrame({"locus_id": ["L1", "L2"], "region_id": ["L1", "L1"]})
    studies = pl.DataFrame(
        {"study_id": ["S1", "S2", "S3"], "pubmed_id": ["111", "111", None]},
        schema_overrides={"pubmed_id": pl.String},
    )
    l2g = pl.DataFrame(
        {
            "credible_set_id": ["c1", "c2", "c3"],
            "gene_id": [gid(1)] * 3,
            "l2g_score": [0.6, 0.7, 0.8],
            "rank_in_credible_set": pl.Series([1, 1, 1], dtype=pl.Int32),
        }
    )
    scores = ge.score_table(l2g, credible_sets, signals, membership, studies)
    assert scores["region_id"].to_list() == ["L1", "L1", "L1"]
    # Two files of one paper are one publication; a study with no PubMed ID stands alone.
    assert scores["publication"].to_list() == ["111", "111", "S3"]

    with pytest.raises(ge.GeneEvidenceError, match="do not map"):
        ge.score_table(l2g, credible_sets, signals.head(2), membership, studies)
    orphan = l2g.with_columns(pl.lit("nope").alias("credible_set_id")).head(1)
    with pytest.raises(ge.GeneEvidenceError, match="unknown credible set"):
        ge.score_table(orphan, credible_sets, signals, membership, studies)


def test_filter_burden_checks_every_id_column_and_reports_empty():
    burden = pl.DataFrame(
        {
            "targetId": [gid(1), gid(2), gid(3), gid(4)],
            "diseaseId": ["EFO_1", "MONDO_0005339", "EFO_2", "EFO_3"],
            "diseaseFromSourceMappedId": ["EFO_1", "EFO_9", "EFO_0007825", "EFO_3"],
            "diseaseFromSource": ["asthma", "x", "y", "Male pattern baldness"],
        }
    )
    kept, report = ge.filter_burden(burden)
    assert sorted(kept["targetId"]) == [gid(2), gid(3)]
    assert report["rows_kept"] == 2 and report["genes_kept"] == 2
    assert report["rows_per_id_column"] == {"diseaseId": 1, "diseaseFromSourceMappedId": 1}
    assert report["rows_whose_source_trait_text_mentions_baldness"] == 1

    empty, report = ge.filter_burden(burden.head(1))
    assert empty.height == 0 and report["rows_kept"] == 0 and report["genes_kept"] == 0

    with pytest.raises(ge.GeneEvidenceError, match="schema changed"):
        ge.filter_burden(burden.drop("diseaseId"))


def test_androgen_pathway_list_fails_on_missing_symbol():
    rows = [(i + 1, s, "1", 1_000 * (i + 1)) for i, s in enumerate(ge.ANDROGEN_PATHWAY)]
    table = ge.androgen_pathway_table(_genes(rows))
    assert table.height == len(ge.ANDROGEN_PATHWAY)
    assert table["gene_id"].null_count() == 0
    assert table.filter(pl.col("input_symbol") == "AR")["androgen_pathway_role"][0] == "receptor"
    with pytest.raises(ge.GeneEvidenceError, match="did not resolve"):
        ge.androgen_pathway_table(_genes(rows[1:]))
