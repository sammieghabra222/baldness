"""Regrowth axis: strict loader, symbol mapping, counted rules, conflicts, summary text."""

import json
from collections import Counter

import polars as pl
import pytest

from aga import regrowth as rg
from aga.geneids import GENE_INDEX_SCHEMA, GeneIdError


def gene(gene_id, symbol, *, unique=True):
    return {
        "gene_id": gene_id,
        "symbol": symbol,
        "biotype": "protein_coding",
        "chrom": "1",
        "start": 1,
        "end": 100,
        "strand": 1,
        "tss": 1,
        "symbol_is_unique": unique,
        "hgnc_id": None,
        "hgnc_symbol": None,
    }


@pytest.fixture
def genes():
    return pl.DataFrame(
        [
            gene("ENSG00000000001", "AAA"),
            gene("ENSG00000000002", "BBB"),
            gene("ENSG00000000003", "CCC"),
            gene("ENSG00000000004", "DUP", unique=False),
            gene("ENSG00000000005", "DUP", unique=False),
            gene("ENSG00000000006", "MMM"),
        ],
        schema=GENE_INDEX_SCHEMA,
    )


def row(symbol="AAA", **over):
    base = {
        "gene_symbol": symbol,
        "tier": "R1",
        "evidence_kind": "clinical_trial_aga",
        "direction": "inhibition_promotes_growth",
        "context": "androgenetic_alopecia",
        "is_androgen_pathway": False,
        "model": "men with AGA, randomised controlled trial",
        "intervention": "drug X",
        "finding": f"Finding for {symbol}.",
        "source": {
            "pmid": "111",
            "doi": "10.1000/x",
            "url": "https://pubmed.ncbi.nlm.nih.gov/111/",
            "title": "A title",
            "year": 2020,
        },
        "supporting_quote": "a quote",
        "curator_note": "small n",
        "verification": "confirmed",
        "verification_note": "checked against the abstract",
        "verified_source_accessed": "https://example.org/record",
    }
    source = {**base["source"], **over.pop("source", {})}
    return {**base, **over, "source": source}


def unverified(r):
    return {k: v for k, v in r.items() if k not in rg.VERIFICATION_FIELDS}


def write(path, rows):
    path.write_text("".join(json.dumps(r) + "\n" for r in rows), encoding="utf-8")
    return path


def mouse_table(rows):
    full = []
    for r in rows:
        full.append(
            {
                "gene_id": "ENSG00000000006",
                "symbol": "MMM",
                "mouse_gene": "Mmm",
                "mp_id": "MP:0000414",
                "mp_label": "alopecia",
                "category": "hair_loss_or_absent",
                "counted": True,
                "is_vibrissa": False,
                "n_models": 2,
                "n_models_designed_null": 1,
                "example_alleles": "Mmm<tm1a>/Mmm<tm1a>",
                "n_pmids": 1,
                "example_pmids": "123",
                "direction": "loss_of_function_causes_hair_loss",
                "direction_note": "designed null allele",
                "source": "Open Targets 26.12 mouse_phenotype (MGI/IMPC)",
                "tier": "R3",
                "evidence_kind": "mouse_genetic",
                **r,
            }
        )
    return pl.DataFrame(full, schema=rg.MOUSE_REQUIRED_COLUMNS)


# ------------------------------------------------------------------------- loader


def test_loader_accepts_valid_file(tmp_path):
    path = write(tmp_path / "r1_x.verified.jsonl", [row(), row("BBB")])
    rows = rg.load_jsonl(path, verified=True)
    assert [r["gene_symbol"] for r in rows] == ["AAA", "BBB"]
    assert rows[1]["source_line"] == 2
    assert rows[0]["source_pmid"] == "111"
    assert rows[0]["source_year"] == 2020


@pytest.mark.parametrize(
    ("bad", "message"),
    [
        ({"tier": "R5"}, "tier"),
        ({"direction": "promotes_growth"}, "direction"),
        ({"context": "AGA"}, "context"),
        ({"evidence_kind": "Clinical Trial"}, "evidence_kind"),
        ({"is_androgen_pathway": "false"}, "is_androgen_pathway"),
        ({"finding": ""}, "finding"),
        ({"supporting_quote": "x" * 301}, "supporting_quote"),
        ({"verification": "verified"}, "verification"),
        ({"gene_symbol": "AAA / BBB"}, "gene_symbol"),
        ({"source": {"pmid": "PMID111"}}, "pmid"),
        ({"source": {"doi": "doi.org/10.1/x"}}, "doi"),
        ({"source": {"url": "pubmed 111"}}, "url"),
        ({"source": {"year": 20.5}}, "year"),
        ({"source": {"year": 1066}}, "year"),
        ({"unexpected": 1}, "unexpected"),
    ],
)
def test_loader_rejects_bad_value_with_file_and_line(tmp_path, bad, message):
    path = write(tmp_path / "r1_x.verified.jsonl", [row(), row("BBB", **bad)])
    with pytest.raises(rg.RegrowthFormatError, match=rf"r1_x\.verified\.jsonl:2: .*{message}"):
        rg.load_jsonl(path, verified=True)


def test_loader_rejects_missing_field_bad_json_blank_and_empty(tmp_path):
    r = row()
    del r["curator_note"]
    with pytest.raises(rg.RegrowthFormatError, match=r":1: missing field.*curator_note"):
        rg.load_jsonl(write(tmp_path / "a.jsonl", [r]), verified=True)

    r = row()
    del r["source"]["title"]
    with pytest.raises(rg.RegrowthFormatError, match=r":1: source must have exactly"):
        rg.load_jsonl(write(tmp_path / "b.jsonl", [r]), verified=True)

    bad = tmp_path / "c.jsonl"
    bad.write_text(json.dumps(row()) + "\n{not json\n")
    with pytest.raises(rg.RegrowthFormatError, match=r"c\.jsonl:2: not valid JSON"):
        rg.load_jsonl(bad, verified=True)

    blank = tmp_path / "d.jsonl"
    blank.write_text(json.dumps(row()) + "\n\n" + json.dumps(row("BBB")) + "\n")
    with pytest.raises(rg.RegrowthFormatError, match=r"d\.jsonl:2: blank line"):
        rg.load_jsonl(blank, verified=True)

    empty = tmp_path / "e.jsonl"
    empty.write_text("")
    with pytest.raises(rg.RegrowthFormatError, match="no rows"):
        rg.load_jsonl(empty, verified=True)


def test_loader_requires_verification_fields_only_in_verified_files(tmp_path):
    with pytest.raises(rg.RegrowthFormatError, match="missing field"):
        rg.load_jsonl(write(tmp_path / "a.jsonl", [unverified(row())]), verified=True)
    with pytest.raises(rg.RegrowthFormatError, match="carries verification"):
        rg.load_jsonl(write(tmp_path / "b.jsonl", [row()]), verified=False)
    rows = rg.load_jsonl(write(tmp_path / "c.jsonl", [unverified(row())]), verified=False)
    assert rows[0]["verification"] == "unverified"
    assert rows[0]["verification_note"] is None


def test_loader_rejects_tier_that_contradicts_file_name(tmp_path):
    path = write(tmp_path / "r2_x.verified.jsonl", [row()])
    with pytest.raises(rg.RegrowthFormatError, match="does not match the file name"):
        rg.load_jsonl(path, verified=True)


def test_loader_normalises_and_counts_harmless_variants(tmp_path):
    variants = Counter()
    path = write(
        tmp_path / "a.jsonl",
        [row(source={"pmid": 111, "year": "2020"}), row("BBB", source={"pmid": None, "doi": None})],
    )
    rows = rg.load_jsonl(path, verified=True, variants=variants)
    assert rows[0]["source_pmid"] == "111"
    assert rows[0]["source_year"] == 2020
    assert rows[1]["source_pmid"] is None
    assert variants == {"pmid_given_as_number": 1, "year_given_as_string": 1}


def test_curation_prefers_verified_and_flags_unverified_tiers(tmp_path):
    write(tmp_path / "r1_a.jsonl", [unverified(row())])
    write(tmp_path / "r1_a.verified.jsonl", [row(verification="corrected")])
    write(tmp_path / "r2_b.jsonl", [unverified(row("BBB", tier="R2"))])
    rows, report = rg.load_curation(tmp_path)
    assert [(r["gene_symbol"], r["verification"]) for r in rows] == [
        ("AAA", "corrected"),
        ("BBB", "unverified"),
    ]
    assert report["unverified_files"] == ["r2_b.jsonl"]


def test_curation_rejects_verified_file_that_lost_or_reordered_rows(tmp_path):
    write(tmp_path / "r1_a.jsonl", [unverified(row()), unverified(row("BBB"))])
    write(tmp_path / "r1_a.verified.jsonl", [row()])
    with pytest.raises(rg.RegrowthFormatError, match="1 rows but the curated file"):
        rg.load_curation(tmp_path)
    write(tmp_path / "r1_a.verified.jsonl", [row("BBB"), row()])
    with pytest.raises(rg.RegrowthFormatError, match="reordered"):
        rg.load_curation(tmp_path)


def test_curation_rejects_duplicates_and_stray_files(tmp_path):
    write(tmp_path / "r1_a.verified.jsonl", [row(), row()])
    with pytest.raises(rg.RegrowthFormatError, match=r":2: duplicate of r1_a\.verified\.jsonl:1"):
        rg.load_curation(tmp_path)
    write(tmp_path / "r1_a.verified.jsonl", [row()])
    (tmp_path / "notes.txt").write_text("x")
    with pytest.raises(rg.RegrowthFormatError, match="unexpected file"):
        rg.load_curation(tmp_path)


# ----------------------------------------------------------------- symbols, counted


def test_symbol_mapping_excludes_and_reports_ambiguous_and_unknown(tmp_path, genes):
    write(
        tmp_path / "r1_a.verified.jsonl",
        [row("AAA"), row("DUP"), row("NOPE"), row("BBB")],
    )
    rows, _ = rg.load_curation(tmp_path)
    table, report = rg.build_literature_evidence(rows, genes)
    assert table["gene_id"].to_list() == ["ENSG00000000001", "ENSG00000000002"]
    assert table["evidence_id"].to_list() == ["lit:r1_a:1", "lit:r1_a:4"]
    assert report["symbols_ambiguous"] == ["DUP"]
    assert report["symbols_unknown"] == ["NOPE"]
    assert report["rows_excluded_unresolved_symbol"] == 2
    assert [(x["gene_symbol"], x["line"]) for x in report["excluded_rows"]] == [
        ("DUP", 2),
        ("NOPE", 3),
    ]


def test_counted_rules(tmp_path, genes):
    statuses = ["confirmed", "corrected", "unsupported", "not_checkable"]
    write(
        tmp_path / "r1_a.verified.jsonl",
        [row(finding=f"finding {s}", verification=s) for s in statuses],
    )
    write(tmp_path / "r2_b.jsonl", [unverified(row("BBB", tier="R2"))])
    mouse = mouse_table([{}, {"mp_id": "MP:0002075", "category": "pigment_only", "counted": False}])
    built = rg.build(tmp_path, mouse, genes)
    ev = built["evidence"]
    counted = dict(zip(ev["evidence_id"], ev["counted"], strict=True))
    assert counted == {
        "lit:r1_a:1": True,
        "lit:r1_a:2": True,
        "lit:r1_a:3": False,
        "lit:r1_a:4": False,
        "lit:r2_b:1": False,
        "mouse:ENSG00000000006:MP:0000414": True,
        "mouse:ENSG00000000006:MP:0002075": False,
    }
    assert ev.filter(pl.col("counted"))["not_counted_reason"].null_count() == 3
    assert ev.filter(~pl.col("counted"))["not_counted_reason"].null_count() == 0
    assert ev.columns[: len(rg.EVIDENCE_SCHEMA)] == list(rg.EVIDENCE_SCHEMA)

    g = {r["symbol"]: r for r in built["genes"].iter_rows(named=True)}
    assert (g["AAA"]["n_r1"], g["AAA"]["n_not_counted"]) == (2, 2)
    assert g["AAA"]["has_unsupported_item"] and g["AAA"]["has_not_checkable_item"]
    # Unverified-only gene: on file, nothing counted, no best tier.
    assert g["BBB"]["n_counted"] == 0
    assert g["BBB"]["best_tier"] is None
    assert g["BBB"]["has_unverified_item"]
    assert "no counted regrowth evidence" in g["BBB"]["regrowth_summary"]
    assert (g["MMM"]["n_r3"], g["MMM"]["n_r3_mouse_terms"], g["MMM"]["n_r3_literature"]) == (
        1,
        1,
        0,
    )
    assert g["MMM"]["best_tier"] == "R3"
    assert g["MMM"]["best_literature_tier"] is None
    assert built["report"]["curation"]["unverified_files"] == ["r2_b.jsonl"]
    assert built["report"]["summary"]["genes_by_best_tier"] == {"R1": 1, "R2": 0, "R3": 1, "R4": 0}


def test_mouse_rows_are_recast_without_invented_sources(genes):
    ev = rg.build_mouse_evidence(mouse_table([{"is_vibrissa": True}]), genes)
    r = ev.row(0, named=True)
    assert r["origin"] == "open_targets_mouse_phenotype"
    assert r["verification"] == "not_applicable"
    assert r["source_pmid"] is None and r["source_url"] is None
    assert "MP:0000414" in r["finding"] and "whisker" in r["finding"]
    assert "not checked here" in r["curator_note"]


def test_mouse_table_is_validated(genes):
    with pytest.raises(GeneIdError, match="not in the gene index"):
        rg.build_mouse_evidence(mouse_table([{"gene_id": "ENSG00000999999"}]), genes)
    with pytest.raises(rg.RegrowthFormatError, match="duplicate"):
        rg.build_mouse_evidence(mouse_table([{}, {}]), genes)
    with pytest.raises(rg.RegrowthFormatError, match="unknown direction"):
        rg.build_mouse_evidence(mouse_table([{"direction": "bad"}]), genes)
    with pytest.raises(rg.RegrowthFormatError, match="missing column"):
        rg.build_mouse_evidence(mouse_table([{}]).drop("counted"), genes)


# -------------------------------------------------------------- conflicts, summary


def build_genes(tmp_path, genes, rows, name="r1_a.verified.jsonl"):
    write(tmp_path / name, rows)
    built = rg.build(tmp_path, mouse_table([{}]), genes)
    return {r["symbol"]: r for r in built["genes"].iter_rows(named=True)}


def test_conflict_detection(tmp_path, genes):
    g = build_genes(
        tmp_path,
        genes,
        [
            # AAA: inhibition and activation both reported to promote growth -> conflict
            row("AAA", finding="f1", direction="inhibition_promotes_growth"),
            row("AAA", finding="f2", direction="activation_promotes_growth"),
            # BBB: activation helps and loss of function loses hair -> same side
            row("BBB", finding="f1", direction="activation_promotes_growth"),
            row("BBB", finding="f2", direction="loss_of_function_causes_hair_loss"),
            row("BBB", finding="f3", direction="gain_of_function_causes_excess_hair"),
            row("BBB", finding="f4", direction="unclear"),
            # CCC: the opposing row is unsupported, so it must not create a conflict
            row("CCC", finding="f1", direction="inhibition_promotes_growth"),
            row(
                "CCC",
                finding="f2",
                direction="activation_promotes_growth",
                verification="unsupported",
            ),
        ],
    )
    assert g["AAA"]["has_conflicting_direction"]
    assert (g["AAA"]["n_activity_helps_hair"], g["AAA"]["n_activity_harms_hair"]) == (1, 1)
    assert not g["BBB"]["has_conflicting_direction"]
    assert (g["BBB"]["n_activity_helps_hair"], g["BBB"]["n_activity_harms_hair"]) == (3, 0)
    assert not g["CCC"]["has_conflicting_direction"]
    assert g["CCC"]["directions"] == ["inhibition_promotes_growth"]


def test_every_direction_is_classified_once():
    directional = rg.DIRECTIONS_ACTIVITY_HELPS | rg.DIRECTIONS_ACTIVITY_HARMS
    assert not rg.DIRECTIONS_ACTIVITY_HELPS & rg.DIRECTIONS_ACTIVITY_HARMS
    assert set(rg.DIRECTIONS) - directional == {"expressed_in_follicle", "no_effect", "unclear"}


def test_negative_result_sources_and_context(tmp_path, genes):
    g = build_genes(
        tmp_path,
        genes,
        [
            row("AAA", finding="f1"),
            row("AAA", finding="f2", direction="no_effect", evidence_kind="clinical_trial_failed"),
            # same paper, second finding: still one source
            row("BBB", finding="f1", context="normal_hair_biology"),
            row("BBB", finding="f2", context="other_alopecia", source={"pmid": "222"}),
            row("BBB", finding="f3", context="other", source={"pmid": None, "doi": None}),
            row("CCC", finding="f1", evidence_kind="clinical_trial_failed", direction="unclear"),
        ],
    )
    assert g["AAA"]["has_negative_result"] and g["AAA"]["has_aga_context"]
    assert g["AAA"]["n_sources"] == 1
    assert not g["BBB"]["has_negative_result"] and not g["BBB"]["has_aga_context"]
    assert g["BBB"]["n_sources"] == 3
    assert g["CCC"]["has_negative_result"]
    assert not g["MMM"]["has_aga_context"]
    assert (g["MMM"]["n_sources"], g["MMM"]["n_literature_sources"]) == (1, 0)


def test_summary_text_is_deterministic(tmp_path, genes):
    rows = [
        row("AAA", finding="f1"),
        row("AAA", finding="f2", direction="activation_promotes_growth", source={"pmid": "222"}),
        row("AAA", finding="f3", direction="no_effect", verification="corrected"),
        row("AAA", finding="f4", verification="not_checkable"),
        row("BBB", finding="f1", context="other", direction="expressed_in_follicle"),
    ]
    g = build_genes(tmp_path, genes, rows)
    assert g["AAA"]["regrowth_summary"] == (
        "Strongest counted evidence for AAA is R1 (human clinical or human genetic): 3 R1, 0 R2, "
        "0 R3, 0 R4 items from 2 sources; at least one is in the androgenetic alopecia context. "
        "Directions reported: inhibition promotes growth, activation promotes growth, no effect; "
        "these conflict (more gene activity helps hair in 1, harms hair in 1); "
        "includes a negative or failed result; 1 further item on file not counted."
    )
    assert g["BBB"]["regrowth_summary"] == (
        "Strongest counted evidence for BBB is R1 (human clinical or human genetic): 1 R1, 0 R2, "
        "0 R3, 0 R4 item from 1 source; none is in the androgenetic alopecia context. "
        "Directions reported: expressed in follicle."
    )
    assert g["MMM"]["regrowth_summary"] == (
        "Strongest counted evidence for MMM is R3 (animal): 0 R1, 0 R2, "
        "1 R3 (0 curated, 1 mouse phenotype term), 0 R4 item from 1 source; "
        "none is in the androgenetic alopecia context. "
        "Directions reported: loss of function causes hair loss."
    )
    assert build_genes(tmp_path, genes, rows) == g


def test_l2g_overlap_is_a_count_not_a_score(tmp_path, genes):
    write(tmp_path / "r1_a.verified.jsonl", [row("AAA"), row("BBB", verification="unsupported")])
    l2g = pl.DataFrame(
        {
            "gene_id": ["ENSG00000000001", "ENSG00000000002", "ENSG00000000003"],
            "l2g_score": [0.9] * 3,
        }
    )
    built = rg.build(tmp_path, mouse_table([{}]), genes, l2g)
    o = built["report"]["summary"]["l2g_overlap"]
    assert o["n_in_both"] == 1
    assert o["in_both_by_best_tier"] == {"R1": 1, "R2": 0, "R3": 0, "R4": 0}
    assert o["n_genes_with_l2g_and_no_counted_regrowth_evidence"] == 2
    assert not any("l2g" in c for c in built["genes"].columns)
