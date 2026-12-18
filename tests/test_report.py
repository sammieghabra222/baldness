"""Tests for the offline dashboard builder (aga.report).

Everything here runs on tiny synthetic tables written to a temp directory: no network,
no S3, no real data. The checks are the promises the dashboard makes:

- one self-contained file (nothing is fetched; citations are plain links);
- the embedded JSON parses;
- the share-alike (ChEMBL-derived) layer is a separate block and is absent, and its
  tables unopened, when ``include_chembl=False``;
- a missing input table does not break the build, a malformed one does;
- storage identifiers from the manifest never reach the HTML;
- the inline JavaScript is valid and, run in Node against a minimal stand-in for the
  browser, draws every view for every gene and region without throwing.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

import polars as pl
import pytest

from aga import report

G1, G2, G3 = "ENSG00000000001", "ENSG00000000002", "ENSG00000000003"
SECRET_BUCKET = "zz-secret-bucket-name"
SECRET_KEY = "raw/zz-secret-key/file.parquet"
SECRET_VERSION = "zzSecretVersionId123"
DRUG_NAME = "ZZTESTDRUGAMIDE"


def _w(df: pl.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.write_parquet(path)


def make_data(root: Path) -> report.ReportPaths:
    """Write a three-gene, two-region world with every table the dashboard reads."""
    d = root / "data"
    _w(
        pl.DataFrame(
            {
                "gene_id": [G1, G2, G3],
                "symbol": ["AAA1", "BBB2", "CCC3"],
                "biotype": ["protein_coding", "protein_coding", "lncRNA"],
                "chrom": ["1", "1", "X"],
                "start": [900_000, 1_200_000, 66_000_000],
                "end": [950_000, 1_260_000, 66_100_000],
                "strand": [1, -1, 1],
                "tss": [900_000, 1_260_000, 66_000_000],
            }
        ),
        d / "normalized/genes/genes.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "study_id": ["GCST1", "GCST2"],
                "trait": ["Male-pattern baldness", "Balding type 4"],
                "first_author": ["Alpha A", "Beta B"],
                "publication_date": ["2018-01-01", "2021-01-01"],
                "pubmed_id": ["111", "222"],
                "n_samples": [200_000, 150_000],
                "n_cases": [None, 20_000],
                "has_sumstats": [True, False],
                "cohorts": [["UKB"], ["UKB"]],
            },
            schema_overrides={"n_cases": pl.Int64},
        ),
        d / "normalized/opentargets/studies.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "credible_set_id": ["cs1", "cs2"],
                "study_id": ["GCST1", "GCST2"],
                "lead_variant_id": ["1_1000000_A_G", "1_1000500_C_T"],
                "quality_controls": [["out-of-sample LD"], []],
            },
            schema_overrides={"quality_controls": pl.List(pl.String)},
        ),
        d / "normalized/opentargets/credible_sets.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "credible_set_id": ["cs1", "cs1", "cs2"],
                "gene_id": [G1, G2, G1],
                "l2g_score": [0.81234, 0.75, 0.6],
                "rank_in_credible_set": [1, 2, 1],
            }
        ),
        d / "normalized/opentargets/l2g.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "credible_set_id": ["cs1", "cs1", "cs2"],
                "variant_id": ["1_1000000_A_G", "1_1000100_A_T", "1_1000500_C_T"],
                "pos": [1_000_000, 1_000_100, 1_000_500],
                "posterior_probability": [0.9, 0.001, 1.0],
                "neglog10_p": [120.5, 80.0, 30.0],
            }
        ),
        d / "normalized/opentargets_variants/credible_set_variants.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "signal_id": [
                    "ot:GCST1:1_1000000_A_G",
                    "ot:GCST2:1_1000500_C_T",
                    "yap_raw:1:1400000",
                    "yap_raw:X:66900000",
                ],
                "source": [
                    "opentargets_credible_set",
                    "opentargets_credible_set",
                    "yap_raw_clump",
                    "yap_raw_clump",
                ],
                "study_id": ["GCST1", "GCST2", "yap2018", "yap2018"],
                "chrom": ["1", "1", "1", "X"],
                "lead_pos": [1_000_000, 1_000_500, 1_400_000, 66_900_000],
                "lead_variant_id": ["1_1000000_A_G", "1_1000500_C_T", None, None],
                "method": ["SuSiE_inf", "PICS", "distance_clump", "distance_clump"],
                "confidence": [3, 1, None, None],
                "neglog10_p": [None, None, 12.5, 1500.0],
                "start": [999_000, 1_000_500, 1_390_000, 66_800_000],
                "end": [1_001_000, 1_000_500, 1_410_000, 67_000_000],
                "n_variants": [2, 1, 40, 900],
                "locus_id": [
                    "1:1000000-1000500",
                    "1:1000000-1000500",
                    "1:1400000-1400000",
                    "X:66900000-66900000",
                ],
            },
            schema_overrides={"confidence": pl.Int8},
        ),
        d / "loci/signals.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "locus_id": ["1:1000000-1000500", "1:1400000-1400000", "X:66900000-66900000"],
                "chrom": ["1", "1", "X"],
                "lead_min": [1_000_000, 1_400_000, 66_900_000],
                "lead_max": [1_000_500, 1_400_000, 66_900_000],
                "n_signals": [2, 1, 1],
                "n_studies": [2, 1, 1],
                "best_confidence": [3, None, None],
                "max_neglog10_p": [None, 12.5, 1500.0],
                "raw_only": [False, True, True],
                "shoulder_of": [None, "1:1000000-1000500", None],
            },
            schema_overrides={"best_confidence": pl.Int8},
        ),
        d / "loci/loci.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "region_id": ["1:1000000-1000500", "X:66900000-66900000"],
                "chrom": ["1", "X"],
                "start": [1_000_000, 66_900_000],
                "end": [1_400_000, 66_900_000],
                "lead_span": [400_000, 0],
                "n_loci": [2, 1],
                "n_signals": [3, 1],
                "n_studies": [3, 1],
                "max_neglog10_p": [12.5, 1500.0],
                "best_confidence": [3, None],
                "raw_only": [False, True],
                "is_wide": [False, False],
                "is_chrom_x": [False, True],
                "manual_block": [None, "chrX_AR_block"],
                "locus_ids": [["1:1000000-1000500", "1:1400000-1400000"], ["X:66900000-66900000"]],
            },
            schema_overrides={"best_confidence": pl.Int8, "manual_block": pl.String},
        ),
        d / "evidence/regions.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "gene_id": [G1, G2, G3],
                "symbol": ["AAA1", "BBB2", "CCC3"],
                "region_id": ["1:1000000-1000500", "1:1000000-1000500", "X:66900000-66900000"],
                "evidence_type": ["l2g", "l2g", "proximity_only"],
                "genetic_tier": ["G1", "G3", "G4"],
                "best_l2g": [0.81234, 0.75, None],
                "n_credible_sets": [2, 1, 0],
                "n_rank1": [2, 0, 0],
                "n_studies": [2, 1, 0],
                "n_publications": [2, 1, 0],
                "best_confidence": [3, 3, None],
                "is_top_gene": [True, False, None],
                "top_competitor_gene_id": [G2, G1, None],
                "top_competitor_symbol": ["BBB2", "AAA1", None],
                "top_competitor_l2g": [0.75, 0.81234, None],
                "l2g_margin": [0.06234, -0.06234, None],
                "is_near_tie": [True, True, None],
                "tss_distance_bp": [100_000, 0, 900_000],
                "proximity_rank": [None, None, 1],
                "proximity_basis": [None, None, "region_without_l2g"],
            },
            schema_overrides={"best_confidence": pl.Int8, "proximity_rank": pl.UInt32},
        ),
        d / "evidence/gene_locus.parquet",
    )
    n = 3
    cand = {
        "gene_id": [G1, G2, G3],
        "symbol": ["AAA1", "BBB2", "CCC3"],
        "biotype": ["protein_coding", "protein_coding", "lncRNA"],
        "chrom": ["1", "1", "X"],
        "universe_source": ["genetic_evidence"] * n,
        "evidence_quadrant": ["genetics + regrowth", "genetics only", "genetics only"],
        "evidence_quadrant_strict": ["genetics + regrowth", "below strict thresholds"] * 1
        + ["below strict thresholds"],
        "rank_genetic": [1, 2, 3],
        "rank_genetic_non_androgen": [None, 1, 2],
        "is_androgen_pathway": [True, False, False],
        "androgen_pathway_role": ["receptor", None, None],
        "on_chrom_x": [False, False, True],
        "flags": [["androgen_pathway", "near_tie"], ["near_tie"], ["chrom_x", "proximity_only"]],
        "plain_language_note": [
            "Genetics: top tier. Regrowth: one item. Druggability: yes. Main caveat: androgen.",
            "Genetics: scored. Regrowth: NO counted evidence. Druggability: none. Main caveat: x.",
            "Genetics: nearby only. Regrowth: NO counted evidence. Main caveat: chrX.",
        ],
        "has_genetic_evidence": [True] * n,
        "genetic_tier": ["G1", "G3", "G4"],
        "best_l2g": [0.81234, 0.75, None],
        "n_regions": [1, 1, 1],
        "n_credible_sets": [2, 1, 0],
        "n_publications": [2, 1, 0],
        "n_studies": [2, 1, 0],
        "max_neglog10_p": [12.5, 12.5, 1500.0],
        "best_region_id": ["1:1000000-1000500", "1:1000000-1000500", "X:66900000-66900000"],
        "has_near_tie": [True, True, False],
        "top_competitor_symbol": ["BBB2", "AAA1", None],
        "top_competitor_l2g": [0.75, 0.81234, None],
        "has_regrowth_evidence": [True, False, False],
        "regrowth_best_tier": ["R1", None, None],
        "regrowth_best_literature_tier": ["R1", None, None],
        "regrowth_n_r1": [1, 0, None],
        "regrowth_n_r2": [0, 0, None],
        "regrowth_n_r3": [1, 0, None],
        "regrowth_n_r4": [0, 0, None],
        "regrowth_n_r3_literature": [0, 0, None],
        "regrowth_n_r3_mouse_terms": [1, 0, None],
        "regrowth_n_counted": [2, 0, None],
        "regrowth_n_not_counted": [1, 1, None],
        "regrowth_n_literature_sources": [1, 0, None],
        "regrowth_has_aga_context": [True, False, None],
        "regrowth_n_activity_helps_hair": [0, 0, None],
        "regrowth_n_activity_harms_hair": [1, 0, None],
        "regrowth_has_conflicting_direction": [False, False, None],
        "regrowth_has_negative_result": [False, False, None],
        "regrowth_summary": ["Strongest counted evidence is R1.", None, None],
        "in_tractability_table": [True, True, False],
        "sm_category": ["approved_drug", "no_evidence", "not_assessed"],
        "sm_tier": ["clinical_precedent", "none", "not_assessed"],
        "ab_category": ["no_evidence", "location_uniprot_high_confidence", "not_assessed"],
        "ab_tier": ["none", "indirect_or_predicted", "not_assessed"],
        "protac_category": ["published_degrader_literature", "no_evidence", "not_assessed"],
        "protac_tier": ["direct_evidence", "none", "not_assessed"],
        "other_clinical_category": ["no_evidence", "no_evidence", "not_assessed"],
        "other_clinical_tier": ["none", "none", "not_assessed"],
        "is_membrane": [False, True, None],
        "is_secreted": [False, None, None],
        "safety_event_count": [2, 0, 0],
        "genetic_constraint": [-0.91234, 0.5, None],
        "axes_not_built": [[], [], []],
    }
    _w(
        pl.DataFrame(
            cand,
            schema_overrides={
                "rank_genetic_non_androgen": pl.UInt32,
                "axes_not_built": pl.List(pl.String),
                "regrowth_n_r1": pl.Int32,
            },
        ),
        d / "evidence/candidates.parquet",
    )
    lists = pl.List(pl.String)
    _w(
        pl.DataFrame(
            {
                "gene_id": [G1, G2, G3],
                "sm_buckets_true": [["Approved Drug", "Structure with Ligand"], [], None],
                "ab_buckets_true": [[], ["UniProt loc high conf"], None],
                "protac_buckets_true": [["Literature"], [], None],
                "other_clinical_buckets_true": [[], [], None],
                "mouse_ko_score": [-0.5, None, None],
                "paralog_identity_score": [-0.2, None, None],
                "safety_events": [["event one", "event two"], [], []],
                "safety_events_on_inhibition": [["event one"], [], []],
                "safety_events_on_activation": [[], [], []],
                "target_classes": [["Transcription factor", "Nuclear receptor"], [], []],
                "uniprot_locations": [["Nucleus"], ["Cell membrane"], []],
            },
            schema_overrides={
                c: lists
                for c in (
                    "sm_buckets_true",
                    "ab_buckets_true",
                    "protac_buckets_true",
                    "other_clinical_buckets_true",
                    "safety_events",
                    "safety_events_on_inhibition",
                    "safety_events_on_activation",
                    "target_classes",
                    "uniprot_locations",
                )
            },
        ),
        d / "evidence/gene_tractability.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "evidence_id": ["lit:r1:1", "lit:r2:1", "lit:r4:9", f"mouse:{G1}:MP:1"],
                "gene_id": [G1, G1, G2, G1],
                "symbol": ["AAA1", "AAA1", "BBB2", "AAA1"],
                "tier": ["R1", "R2", "R4", "R3"],
                "evidence_kind": [
                    "clinical_trial_aga",
                    "organ_culture",
                    "expression",
                    "mouse_genetic",
                ],
                "direction": [
                    "inhibition_promotes_growth",
                    "unclear",
                    "expressed_in_follicle",
                    "unclear",
                ],
                "context": ["androgenetic_alopecia", "other", "other", "normal_hair_biology"],
                "is_androgen_pathway": [True, False, False, False],
                "model": ["men 18-41", "cultured follicle", "scalp biopsy", "mouse"],
                "intervention": ["drug <b>x</b>", "compound", None, "knockout"],
                "finding": ["Hair count rose </script><script>alert(1)", "f2", "f3", "alopecia"],
                "source_pmid": ["12345", None, None, None],
                "source_doi": [None, "10.1000/abc", None, None],
                "source_url": [None, None, "https://example.org/paper", None],
                "source_title": ["A trial", "A culture study", "An atlas", "Mouse database"],
                "source_year": [1998, 2010, None, None],
                "supporting_quote": ["increased hair count", None, None, None],
                "curator_note": ["note", "note2", "note3", "db"],
                "verification": ["confirmed", "unsupported", "not_checkable", "not_applicable"],
                "verification_note": ["checked", "abstract disagrees", "paywalled", None],
                "origin": ["curated_literature"] * 3 + ["open_targets_mouse_phenotype"],
                "counted": [True, False, False, True],
                "not_counted_reason": [None, "unsupported", "not_checkable", None],
            },
            schema_overrides={"source_year": pl.Int32},
        ),
        d / "evidence/regrowth_evidence.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "gene_id": [G1],
                "mouse_gene": ["Aaa1"],
                "mp_id": ["MP:1"],
                "mp_label": ["alopecia"],
                "category": ["hair_loss_or_absent"],
                "counted": [True],
                "is_vibrissa": [False],
                "n_models": [2],
                "n_models_designed_null": [1],
                "example_alleles": ["Aaa1<tm1b>/Aaa1<tm1b>"],
                "direction": ["loss_of_function_causes_hair_loss"],
            }
        ),
        d / "evidence/regrowth_mouse.parquet",
    )
    # share-alike layer
    _w(
        pl.DataFrame(
            {
                "gene_id": [G1],
                "n_drugs": [1],
                "n_parent_drugs": [1],
                "n_drugs_single_protein": [1],
                "max_stage": ["APPROVAL"],
                "n_approved": [1],
                "modalities": [["Small molecule"]],
                "action_types": [["ANTAGONIST"]],
                "n_alopecia_drugs": [1],
                "n_aga_drugs": [1],
                "aga_drug_names": [[DRUG_NAME]],
                "top_drugs": [[DRUG_NAME]],
                "has_chemical_probe": [False],
                "n_probes": [0],
                "n_high_quality_probes": [0],
                "probe_names": [[]],
            },
            schema_overrides={"probe_names": lists},
        ),
        d / "evidence_chembl/gene_pharmacology.parquet",
    )
    _w(
        pl.DataFrame(
            {
                "gene_id": [G1],
                "drug_id": ["CHEMBL0"],
                "drug_name": [DRUG_NAME],
                "drug_type": ["Small molecule"],
                "mechanisms_of_action": [["Receptor antagonist"]],
                "action_types": [["ANTAGONIST"]],
                "target_types": [["single protein"]],
                "is_single_protein_target": [True],
                "curation": [["manual"]],
                "max_stage": ["APPROVAL"],
                "max_stage_rank": [11],
                "is_approved": [True],
                "withdrawal_evidence": [False],
                "has_aga_indication": [True],
                "aga_stage": ["PHASE_3"],
                "has_alopecia_indication": [True],
                "alopecia_best_stage": ["PHASE_3"],
                "hair_indications": [
                    [
                        {
                            "disease_id": "MONDO_0005339",
                            "disease_name": "androgenetic alopecia",
                            "category": "aga",
                            "stage": "PHASE_3",
                        }
                    ]
                ],
            }
        ),
        d / "evidence_chembl/gene_drug.parquet",
    )
    (d / "evidence_chembl/LICENSE_NOTE.txt").write_text("Share-alike notice for the test.")
    (d / "evidence_chembl/pharmacology_report.json").write_text(json.dumps({"release": "26.12"}))

    # reports
    (d / "loci/report.json").write_text(
        json.dumps(
            {
                "window_bp": 250_000,
                "window_sensitivity": [
                    {"window_bp": 50_000, "n_loci_distance_only": 5, "n_loci": 4},
                    {"window_bp": 250_000, "n_loci_distance_only": 3, "n_loci": 3},
                ],
            }
        )
    )
    (d / "evidence/genetic_report.json").write_text(json.dumps({"checks_passed": True}))
    (d / "evidence/regrowth_report.json").write_text(json.dumps({"n_literature_rows_loaded": 3}))
    (d / "evidence/tractability_report.json").write_text(json.dumps({"explanations": {}}))
    (d / "evidence/candidates_report.json").write_text(
        json.dumps({"flag_explanations": {"near_tie": "Another gene scores almost the same."}})
    )
    (d / "consistency").mkdir()
    (d / "consistency/report.json").write_text(
        json.dumps({"panukb_x": {"autosomes": {"yap_variants_compared": 10}}})
    )
    (d / "normalized/genes/_SUCCESS.json").write_text(json.dumps({"report": {"rows": 3}}))

    # Yap backdrop: two chromosomes, one bin each, plus a sub-threshold row.
    yap = d / "normalized/yap2018"
    _w(
        pl.DataFrame(
            {"chrom": ["1", "1"], "pos": [1_000_000, 5_000_000], "neglog10_p": [120.0, 1.0]}
        ),
        yap / "chrom=1.parquet",
    )
    _w(
        pl.DataFrame({"chrom": ["X"], "pos": [66_900_000], "neglog10_p": [1500.0]}),
        yap / "chrom=X.parquet",
    )
    (yap / "_SUCCESS.json").write_text(json.dumps({"report": {"rows": 3}}))

    glossary = root / "glossary.md"
    glossary.write_text(
        "# Glossary\n\n## Basics\n\n"
        "**Locus.** A place in the genome. *Misleads when* counted.\n\n"
        "**L2G (locus-to-gene).** A model score.\ncontinued line.\n\n"
        "**Credible set / fine-mapping.** A set of variants.\n\n"
        "An orphan paragraph that belongs to the entry above.\n"
    )
    lock = root / "manifest.lock.json"
    lock.write_text(
        json.dumps(
            {
                "schema": 1,
                "files": [
                    {
                        "source_id": "src_a",
                        "filename": "a.parquet",
                        "size": 1000,
                        "license": "CC0 1.0",
                        "version": "26.12",
                        "access_date": "2026-12-17",
                        "build": "GRCh38",
                        "url": "https://example.org/a.parquet",
                        "s3_key": SECRET_KEY,
                        "s3_version_id": SECRET_VERSION,
                        "bucket": SECRET_BUCKET,
                        "sha256": "0" * 64,
                    },
                    {
                        "source_id": "src_b",
                        "filename": "b.parquet",
                        "size": 500,
                        "license": "CC BY-SA 3.0",
                        "version": "26.12",
                        "access_date": "2026-12-18",
                        "s3_key": SECRET_KEY + "2",
                        "s3_version_id": SECRET_VERSION + "2",
                    },
                ],
            }
        )
    )
    return report.ReportPaths(
        data_dir=d, glossary=glossary, manifest_lock=lock, out=root / "out" / "dashboard.html"
    )


@pytest.fixture
def paths(tmp_path: Path) -> report.ReportPaths:
    return make_data(tmp_path)


def _quiet(_: str) -> None:
    pass


def build(paths: report.ReportPaths, **kw) -> tuple[dict, str]:
    summary = report.run(_quiet, paths=paths, **kw)
    return summary, paths.out.read_text(encoding="utf-8")


SCRIPT_RE = re.compile(r"<script([^>]*)>(.*?)</script>", re.S)


def json_blocks(html: str) -> dict[str, dict]:
    out = {}
    for attrs, body in SCRIPT_RE.findall(html):
        if 'type="application/json"' in attrs:
            out[re.search(r'id="([^"]+)"', attrs).group(1)] = json.loads(body)
    return out


def inline_js(html: str) -> str:
    code = [b for a, b in SCRIPT_RE.findall(html) if "application/json" not in a]
    assert len(code) == 1
    return code[0]


def assert_self_contained(html: str) -> None:
    """Nothing in the file may be fetched. Hyperlinks (<a href>) are allowed."""
    low = html.lower()
    assert "<script src" not in low and not re.search(r"<script[^>]*\ssrc\s*=", low)
    assert "<link" not in low
    assert "@import" not in low
    assert "<iframe" not in low and "<img" not in low and "<object" not in low
    assert "url(" not in low
    js = inline_js(html)
    for banned in ("fetch(", "XMLHttpRequest", "WebSocket", "sendBeacon", "EventSource", "import("):
        assert banned not in js, banned
    assert "default-src 'none'" in html
    # Every http(s) string in the code is either the SVG namespace or a citation link prefix.
    allowed = (
        "http://www.w3.org/2000/svg",
        "https://pubmed.ncbi.nlm.nih.gov/",
        "https://doi.org/",
    )
    for url in re.findall(r"https?://[^\s'\"<>)]+", js):
        assert url.startswith(allowed), url
    css = re.search(r"<style>(.*?)</style>", html, re.S).group(1)
    assert "http" not in css


# ------------------------------------------------------------------ build


def test_build_is_self_contained_and_json_parses(paths):
    summary, html = build(paths)
    assert html.startswith("<!DOCTYPE html>")
    assert_self_contained(html)
    blocks = json_blocks(html)
    assert set(blocks) == {"aga-data", "aga-chembl"}
    data = blocks["aga-data"]
    assert len(data["candidates"]["rows"]) == 3
    assert len(data["regions"]["rows"]) == 2
    assert len(data["loci"]["rows"]) == 3
    assert len(data["signals"]["rows"]) == 4
    assert len(data["evidence"]["rows"]) == 4
    assert data["meta"]["missing"] == []
    assert data["meta"]["include_chembl"] is True
    assert summary["bytes"] == len(html.encode("utf-8"))
    assert summary["missing_inputs"] == []
    assert summary["rows"]["candidates"] == 3
    assert summary["over_size_target"] is False


def test_build_is_deterministic(paths):
    _, a = build(paths)
    _, b = build(paths)
    assert a == b


def test_floats_are_rounded_and_unused_columns_dropped(paths):
    _, html = build(paths)
    data = json_blocks(html)["aga-data"]
    cols = data["candidates"]["cols"]
    row = dict(zip(cols, data["candidates"]["rows"][0], strict=True))
    assert row["best_l2g"] == 0.812
    assert row["genetic_constraint"] == -0.912
    assert "axes_not_built" not in cols
    assert "url" not in json.dumps(data["sources"])


def test_signals_get_a_labelled_p_value_and_low_pp_variants_are_counted(paths):
    summary, html = build(paths)
    data = json_blocks(html)["aga-data"]
    cols = data["signals"]["cols"]
    by_id = {r[0]: dict(zip(cols, r, strict=True)) for r in data["signals"]["rows"]}
    ot = by_id["ot:GCST1:1_1000000_A_G"]
    assert ot["neglog10_p"] == 120.5 and ot["p_source"] == "credible_set_lead"
    raw = by_id["yap_raw:1:1400000"]
    assert raw["neglog10_p"] == 12.5 and raw["p_source"] == "raw_scan"
    # one of three credible-set variants is under the 0.01 posterior cut
    assert summary["not_embedded"]["credible_set_variants_below_pp_0.01_not_embedded"] == 1
    assert len(data["variants"]["rows"]) == 2
    assert len(data["l2g"]["rows"]) == 3


def test_skyline_keeps_the_strongest_association_per_bin(paths):
    _, html = build(paths)
    data = json_blocks(html)["aga-data"]
    assert data["skyline"]["bins"] == {"1": [[2, 120.0]], "X": [[133, 1500.0]]}
    assert data["xzoom"]["bins"] == [[66_900_000 // report.XZOOM_BIN_BP, 1500.0]]


def test_html_special_characters_in_data_cannot_close_the_block(paths):
    _, html = build(paths)
    # The fixture has a finding containing "</script><script>alert(1)".
    assert "<script>alert(1)" not in html
    assert len(SCRIPT_RE.findall(html)) == 3
    data = json_blocks(html)["aga-data"]
    assert any("</script><script>alert(1)" in json.dumps(r) for r in data["evidence"]["rows"])


def test_manifest_storage_identifiers_never_reach_the_html(paths):
    _, html = build(paths)
    for secret in (SECRET_BUCKET, SECRET_KEY, SECRET_VERSION, "s3_key", "s3_version_id", "s3://"):
        assert secret not in html, secret
    sources = json_blocks(html)["aga-data"]["sources"]
    assert [s["source_id"] for s in sources] == ["src_a", "src_b"]
    assert sources[0]["bytes"] == 1000 and sources[0]["access_date"] == "2026-12-17"
    assert sources[1]["share_alike"] is True and sources[0]["share_alike"] is False


# ------------------------------------------------------------------ licence separation


def test_chembl_layer_is_a_separate_labelled_block(paths):
    _, html = build(paths)
    assert f'id="aga-chembl" data-licence="{report.CHEMBL_LABEL}"' in html
    blocks = json_blocks(html)
    assert blocks["aga-chembl"]["licence"] == "ChEMBL-derived, CC BY-SA 3.0"
    assert DRUG_NAME in json.dumps(blocks["aga-chembl"])
    # nothing from the share-alike tables is in the main block
    assert DRUG_NAME not in json.dumps(blocks["aga-data"])
    for key in ("pharmacology", "gene_drug"):
        assert key not in blocks["aga-data"]


def test_without_chembl_the_block_is_absent_and_the_tables_are_not_opened(paths):
    # Corrupt the share-alike files: a build without the layer must not even read them.
    for p in (paths.data_dir / "evidence_chembl").glob("*.parquet"):
        p.write_bytes(b"not a parquet file")
    summary, html = build(paths, include_chembl=False)
    assert "aga-chembl" not in html.replace("getElementById('aga-chembl')", "")
    assert DRUG_NAME not in html
    assert set(json_blocks(html)) == {"aga-data"}
    assert json_blocks(html)["aga-data"]["meta"]["include_chembl"] is False
    assert summary["chembl_rows"] is None and summary["include_chembl"] is False
    assert_self_contained(html)


def test_chembl_layer_is_restricted_to_candidate_genes(paths):
    p = paths.data_dir / "evidence_chembl/gene_pharmacology.parquet"
    df = pl.read_parquet(p)
    # G2 is a candidate, so add a row for a known gene that is NOT one: none exists in
    # the fixture, so drop G1 from the candidates instead and check its row disappears.
    cand_path = paths.data_dir / "evidence/candidates.parquet"
    pl.read_parquet(cand_path).filter(pl.col("gene_id") != G1).write_parquet(cand_path)
    _, html = build(paths)
    chembl = json_blocks(html)["aga-chembl"]
    assert chembl["pharmacology"]["rows"] == []
    assert chembl["pharmacology_rows_not_for_candidate_genes"] == df.height
    assert DRUG_NAME not in html


# ------------------------------------------------------------------ missing and bad inputs


def test_missing_tables_do_not_break_the_build(paths):
    d = paths.data_dir
    (d / "evidence/candidates.parquet").unlink()
    (d / "consistency/report.json").unlink()
    shutil.rmtree(d / "normalized/yap2018")
    shutil.rmtree(d / "evidence_chembl")
    paths.manifest_lock.unlink()
    summary, html = build(paths)
    data = json_blocks(html)["aga-data"]
    assert data["candidates"] is None and data["tractability"] is None
    assert data["skyline"] is None and data["xzoom"] is None
    assert data["sources"] is None
    assert data["reports"]["consistency"] is None
    missing = {m["path"] for m in summary["missing_inputs"]}
    assert {
        "evidence/candidates.parquet",
        "consistency/report.json",
        "normalized/yap2018",
        "manifest",
        "evidence_chembl/gene_pharmacology.parquet",
        "evidence_chembl/gene_drug.parquet",
    } <= missing
    assert json_blocks(html)["aga-chembl"]["pharmacology"] is None
    assert_self_contained(html)


def test_empty_data_dir_still_builds(tmp_path):
    p = report.ReportPaths(
        data_dir=tmp_path / "nothing",
        glossary=tmp_path / "no-glossary.md",
        manifest_lock=tmp_path / "no-lock.json",
        out=tmp_path / "d.html",
    )
    summary, html = build(p)
    assert len(summary["missing_inputs"]) >= len(report.TABLES)
    data = json_blocks(html)["aga-data"]
    assert data["meta"]["glossary"]["glossary_file_found"] is False
    assert data["glossary"], "built-in terms are still there"


def test_wrong_schema_stops_the_build(paths):
    p = paths.data_dir / "loci/loci.parquet"
    pl.read_parquet(p).drop("shoulder_of").write_parquet(p)
    with pytest.raises(report.ReportInputError, match="shoulder_of"):
        build(paths)


def test_unknown_gene_id_stops_the_build(paths):
    p = paths.data_dir / "evidence/regrowth_mouse.parquet"
    pl.read_parquet(p).with_columns(pl.lit("ENSG00000999999").alias("gene_id")).write_parquet(p)
    with pytest.raises(report.ReportInputError, match="not in the gene index"):
        build(paths)


def test_unknown_gene_id_in_chembl_layer_stops_the_build(paths):
    p = paths.data_dir / "evidence_chembl/gene_drug.parquet"
    pl.read_parquet(p).with_columns(pl.lit("ENSG00000999999").alias("gene_id")).write_parquet(p)
    with pytest.raises(report.ReportInputError, match="chembl/gene_drug"):
        build(paths)


def test_duplicate_keys_stop_the_build(paths):
    p = paths.data_dir / "evidence/candidates.parquet"
    df = pl.read_parquet(p)
    pl.concat([df, df.head(1)]).write_parquet(p)
    with pytest.raises(report.ReportInputError, match="duplicate"):
        build(paths)


def test_locus_outside_every_region_stops_the_build(paths):
    p = paths.data_dir / "evidence/regions.parquet"
    pl.read_parquet(p).filter(pl.col("chrom") != "X").write_parquet(p)
    with pytest.raises(report.ReportInputError, match="belong to no region"):
        build(paths)


def test_open_targets_signal_without_credible_set_stops_the_build(paths):
    p = paths.data_dir / "normalized/opentargets/credible_sets.parquet"
    pl.read_parquet(p).head(1).write_parquet(p)
    with pytest.raises(report.ReportInputError):
        build(paths)


# ------------------------------------------------------------------ glossary


def test_parse_glossary_keeps_all_text():
    text = (
        "# Title\n\n## One\n\n**Alpha / Beta (b).** First.\nmore.\n\n"
        "A trailing paragraph.\n\n## Two\n\n**Gamma:** Third.\n"
    )
    entries = report.parse_glossary(text)
    assert [(e["term"], e["section"]) for e in entries] == [
        ("Alpha / Beta (b)", "One"),
        ("Gamma", "Two"),
    ]
    assert entries[0]["text"] == "First. more. A trailing paragraph."
    assert report.term_keys("Alpha / Beta (b)") == [
        "alpha / beta (b)",
        "alpha / beta",
        "alpha",
        "beta (b)",
        "beta",
    ]


def test_glossary_file_wins_over_built_in_terms(paths):
    _, html = build(paths)
    data = json_blocks(html)["aga-data"]
    by_key = {k: e for e in data["glossary"] for k in e["keys"]}
    assert by_key["locus"]["section"] == "Basics"
    assert by_key["l2g"]["text"].startswith("A model score. continued line.")
    assert "orphan paragraph" in by_key["credible set"]["text"]
    assert by_key["genetic tier"]["section"] == "Used by this dashboard"
    info = data["meta"]["glossary"]
    assert info["entries_from_file"] == 3 and info["entries_built_in"] > 0


def test_every_glossary_key_used_by_the_javascript_exists_without_a_glossary_file(tmp_path):
    # render_html raises if dashboard.js asks for a term nobody defines; with no
    # glossary file at all, the built-in terms alone must cover every use.
    p = report.ReportPaths(
        tmp_path / "x", tmp_path / "g.md", tmp_path / "l.json", tmp_path / "o.html"
    )
    build(p)


def test_every_view_note_is_present_in_the_script():
    js = (report.ASSETS_DIR / "dashboard.js").read_text()
    # one "what this shows / how it can mislead" note per view at the very least
    assert js.count("note(") >= 8
    assert "What this shows." in js and "How it can mislead." in js


# ------------------------------------------------------------------ the JavaScript itself

NODE = shutil.which("node")

# A minimal stand-in for the browser: just enough DOM for the dashboard to build its
# element tree. It lays nothing out; it proves the code runs and what text it produces.
# The stub is JavaScript kept as one string; its long lines are deliberate.
# ruff: noqa: E501
DOM_STUB = r"""
const fs = require('fs');
const [dataFile, chemblFile, jsFile] = process.argv.slice(2);
class Node {
  constructor(tag) { this.tagName = tag; this.children = []; this.attrs = {}; this.listeners = {}; this._text = '';
    this.style = { setProperty(k, v) { this[k] = v; } }; this.parentNode = null; this.value = ''; this.clientWidth = 1000; this.offsetWidth = 200; this.offsetHeight = 50; }
  setAttribute(k, v) { this.attrs[k] = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  removeAttribute(k) { delete this.attrs[k]; }
  appendChild(c) { c.parentNode = this; this.children.push(c); return c; }
  replaceChildren() { this.children = []; this._text = ''; for (const c of arguments) this.appendChild(c); }
  addEventListener(t, f) { (this.listeners[t] = this.listeners[t] || []).push(f); }
  get firstChild() { return this.children[0] || null; }
  get textContent() { return this._text + this.children.map(c => c.textContent).join(' '); }
  set textContent(v) { this.children = []; this._text = String(v); }
  getBoundingClientRect() { return { left: 0, top: 0, right: 1000, bottom: 20, width: 1000, height: 20 }; }
  closest() { return null; }
  scrollIntoView() {}
  focus() {}
  walk(f) { f(this); for (const c of this.children) if (c.walk) c.walk(f); }
}
const nodes = {
  'aga-data': Object.assign(new Node('script'), { _text: fs.readFileSync(dataFile, 'utf8') }),
  'app': new Node('div'),
};
if (chemblFile !== '-') nodes['aga-chembl'] = Object.assign(new Node('script'), { _text: fs.readFileSync(chemblFile, 'utf8') });
global.document = {
  getElementById: id => nodes[id] || null,
  createElement: t => new Node(t), createElementNS: (ns, t) => new Node(t),
  createTextNode: s => Object.assign(new Node('#text'), { _text: String(s) }),
  documentElement: new Node('html'), addEventListener() {},
};
global.location = { hash: '' };
global.window = { addEventListener() {}, scrollTo() {}, innerWidth: 1200, innerHeight: 800, __AGA_STRICT__: true };
global.history = { replaceState() {} };
new Function(fs.readFileSync(jsFile, 'utf8'))();
const main = nodes.app.children.find(c => c.tagName === 'main');
const out = { views: {}, links: [], failed: [] };
function show(hash) {
  location.hash = hash;
  window.__AGA_ROUTE__();
  let bad = false;
  main.walk(n => { if (n.attrs.class === 'missing' && /failed to draw/.test(n.textContent)) bad = true; });
  if (bad) out.failed.push(hash);
  return main.textContent;
}
for (const v of ['overview', 'map', 'region', 'candidates', 'regrowth', 'data', 'glossary', 'nonsense'])
  out.views[v] = show('#/' + v);
for (const r of window.__AGA_IDS__.regions) out.views['region/' + r] = show('#/region/' + encodeURIComponent(r));
for (const g of window.__AGA_IDS__.genes) {
  out.views['gene/' + g] = show('#/gene/' + g);
  main.walk(n => { if (n.tagName === 'a' && /^http/.test(n.attrs.href || '')) out.links.push(n.attrs.href); });
}
out.views['gene/unknown'] = show('#/gene/ENSG_NOT_THERE');
// exercise the interactive paths: every listener on every element of every view
let fired = 0;
for (const v of ['map', 'candidates', 'regrowth', 'data', 'region/' + (window.__AGA_IDS__.regions[0] || '')]) {
  show('#/' + v);
  const targets = [];
  main.walk(n => { for (const t of ['pointermove', 'focus', 'pointerleave']) for (const f of (n.listeners[t] || [])) targets.push([n, f]); });
  for (const [n, f] of targets) { f({ target: n, clientX: 10, clientY: 10, stopPropagation() {}, preventDefault() {} }); fired++; }
}
out.fired = fired;
process.stdout.write(JSON.stringify(out));
"""


def run_in_node(html: str, tmp: Path) -> dict:
    tmp.mkdir(parents=True, exist_ok=True)
    blocks = {}
    for attrs, body in SCRIPT_RE.findall(html):
        if "application/json" in attrs:
            blocks[re.search(r'id="([^"]+)"', attrs).group(1)] = body
    (tmp / "data.json").write_text(blocks["aga-data"])
    chembl = "-"
    if "aga-chembl" in blocks:
        (tmp / "chembl.json").write_text(blocks["aga-chembl"])
        chembl = str(tmp / "chembl.json")
    (tmp / "dash.js").write_text(inline_js(html))
    (tmp / "stub.js").write_text(DOM_STUB)
    proc = subprocess.run(
        [NODE, str(tmp / "stub.js"), str(tmp / "data.json"), chembl, str(tmp / "dash.js")],
        capture_output=True,
        text=True,
        timeout=120,
    )
    assert proc.returncode == 0, proc.stderr[-3000:]
    return json.loads(proc.stdout)


needs_node = pytest.mark.skipif(NODE is None, reason="node is not installed")


@needs_node
def test_inline_javascript_passes_node_check(paths, tmp_path):
    _, html = build(paths)
    js = tmp_path / "inline.js"
    js.write_text(inline_js(html))
    proc = subprocess.run([NODE, "--check", str(js)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr


@needs_node
def test_every_view_draws_on_the_fixture(paths, tmp_path):
    _, html = build(paths)
    out = run_in_node(html, tmp_path / "node")
    assert out["failed"] == []
    assert out["fired"] > 0
    v = out["views"]
    for name in ("overview", "map", "region", "candidates", "regrowth", "data", "glossary"):
        assert "What this shows." in v[name] or name == "glossary", name
        assert "How it can mislead." in v[name] or name == "glossary", name
    assert "No replication cohort" in v["overview"]
    assert "AAA1" in v["candidates"] and "GENETIC AXIS" in v["candidates"]
    assert "REGROWTH AXIS" in v["candidates"]
    gene = v["gene/" + G1]
    assert "Genetic axis" in gene and "Regrowth axis" in gene and "Tractability" in gene
    assert report.CHEMBL_LABEL in gene and DRUG_NAME in gene
    assert "unsupported" in v["regrowth"] and "not checkable" in v["regrowth"].lower()
    assert "Gene not in the candidate list" in v["gene/unknown"]
    assert "Locus" in v["glossary"]
    # citations are ordinary links built from the PMID, DOI or URL of the row
    assert "https://pubmed.ncbi.nlm.nih.gov/12345/" in out["links"]
    assert "https://doi.org/10.1000/abc" in out["links"]
    for link in out["links"]:
        assert link.startswith(
            ("https://pubmed.ncbi.nlm.nih.gov/", "https://doi.org/", "https://example.org/")
        )


@needs_node
def test_views_say_so_when_chembl_is_left_out(paths, tmp_path):
    _, html = build(paths, include_chembl=False)
    out = run_in_node(html, tmp_path / "node")
    assert out["failed"] == []
    gene = out["views"]["gene/" + G1]
    assert DRUG_NAME not in gene
    assert "made without the ChEMBL-derived" in gene


@needs_node
def test_views_say_not_built_instead_of_breaking(paths, tmp_path):
    d = paths.data_dir
    (d / "consistency/report.json").unlink()
    (d / "loci/report.json").unlink()
    (d / "evidence/regrowth_evidence.parquet").unlink()
    (d / "evidence/regrowth_mouse.parquet").unlink()
    shutil.rmtree(d / "normalized/yap2018")
    shutil.rmtree(d / "evidence_chembl")
    _, html = build(paths)
    out = run_in_node(html, tmp_path / "node")
    assert out["failed"] == []
    assert "not run yet" in out["views"]["data"].lower()
    assert (
        "Not built yet" in out["views"]["regrowth"]
        or "not built" in out["views"]["regrowth"].lower()
    )


@needs_node
def test_views_draw_with_no_data_at_all(tmp_path):
    p = report.ReportPaths(
        tmp_path / "x", tmp_path / "g.md", tmp_path / "l.json", tmp_path / "o.html"
    )
    _, html = build(p)
    out = run_in_node(html, tmp_path / "node")
    assert out["failed"] == []
