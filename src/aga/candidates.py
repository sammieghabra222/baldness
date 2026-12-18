"""The candidate list: one row per gene, three kinds of evidence side by side.

What this does
--------------
Earlier steps each answer one question about a gene and write one table:

* **Genetic axis** (``aga.gene_evidence``): does DNA variation near this gene track with
  who goes bald, and how confidently do the data point at this gene and not a neighbour?
  Summarised as a tier, ``G1`` (strongest) to ``G4`` (the gene is merely nearby).
* **Regrowth axis** (``aga.regrowth``): has anyone shown that changing this gene's
  activity changes hair? Summarised as the kind of system the evidence comes from,
  ``R1`` (people) to ``R4`` (the gene is active in scalp, nothing more).
* **Tractability** (``aga.tractability``): is there precedent or supporting evidence
  that a drug of a given kind (small molecule, antibody, degrader) can be made against
  the protein?

This module puts those side by side, one row per gene, adds two explicit orderings and
a list of warning flags, and writes a short plain-language note per gene from fixed
templates. It is the Milestone 1 deliverable.

The universe
------------
Every gene with any genetic evidence (all tiers, including "merely nearby"), plus every
gene with counted regrowth evidence and no genetic evidence. The second group is there
so the two axes can be compared honestly: a gene with strong hair-biology evidence and
no genetic signal (many existing drug targets are like this) is informative.
``universe_source`` says which group a gene came in through.

The two axes are never combined
-------------------------------
There is no column that mixes genetic and regrowth evidence into one number, and no
overall score. Two things are provided instead:

* ``rank_genetic``: an ordering on the genetic axis alone, by genetic tier, then by the
  best L2G score (the Open Targets model's 0-1 score that this gene is the responsible
  one), then by the number of regions the gene appears in. Genes that tie on all three
  share a rank. Genes with no genetic evidence have no rank. ``rank_genetic_non_androgen``
  is the same ordering with androgen-pathway genes left out (a filter, not a penalty).
* ``evidence_quadrant``: a category, not a rank. ``genetics + regrowth``,
  ``genetics only`` or ``regrowth only``. The thresholds are deliberately inclusive:
  "genetics" means any genetic tier G1-G4, "regrowth" means at least one counted
  regrowth item of any kind, including a bare mouse-database entry.
  ``evidence_quadrant_strict`` applies stricter thresholds (genetics = G1 or G2;
  regrowth = at least one counted item from the curated literature) and adds the value
  ``below strict thresholds`` for genes that pass neither.

How it can mislead
------------------
* **No replication.** Every genetic dataset is the same UK Biobank men. Several studies
  or publications agreeing is a consistency check, not independent confirmation.
* **L2G is a model's prediction**, trained on other traits, with no scalp data. A high
  score is not a measurement that the gene is causal.
* **Tiers are conventions.** G1-G4 and R1-R4 are rule-based labels chosen by this
  project. Moving the L2G threshold from 0.5 to 0.4 or 0.6 moves G1 by about a quarter.
* **rank_genetic is not a ranking of drug targets.** It orders genes by how confidently
  the data assign them to an association. It ignores effect size and direction, and it
  says nothing about whether drugging the gene would help.
* **The inclusive quadrant is generous.** A gene that is merely near a signal (G4) and
  has one mouse coat term lands in ``genetics + regrowth``. Read the strict quadrant and
  the tier columns next to it.
* **Regrowth evidence reflects where people looked.** A gene with none has almost always
  not been studied in hair. Counted items include failed trials: counted is not positive.
* **Tractability is about chemistry and precedent**, for any disease and in any
  direction. "A drug reached trials" does not mean it was for hair, worked, or pushes
  the target the way hair needs.
* **The chrX block around AR** (the androgen receptor gene): genes there are inherited
  together, so the data cannot tell them apart from AR. They are flagged ``ar_block``
  but are not labelled androgen-pathway, so they stay in the non-androgen ordering.
* **The notes are template output.** They restate the columns in words; they contain no
  judgement that is not already in the columns.

Licence separation
------------------
``candidates.parquet`` is built only from the CC0-marked tables in ``data/evidence``.
Known pharmacology lives in the share-alike layer ``data/evidence_chembl`` and is never
copied in: :func:`assert_no_pharmacology_columns` fails the build if a pharmacology
column name appears. The same genes' pharmacology rows are written to
``data/evidence_chembl/candidates_pharmacology_view.parquet`` (keyed by ``gene_id``) to
be joined at display time only. One soft spot this module does not resolve: some
tractability categories (the clinical-precedent ones) are computed by Open Targets from
ChEMBL; see the tractability decision entry.

Missing inputs
--------------
If an upstream table is missing, the list is built from what exists. The missing axis is
named in ``axes_not_built`` on every row, in the report JSON, in the markdown report and
in every note. With neither the genetic nor the regrowth table there is no universe and
the build fails.
"""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import polars as pl

from aga import config
from aga import pharmacology as _pharm
from aga.gene_evidence import androgen_pathway_table
from aga.geneids import assert_known_gene_ids


class CandidateError(ValueError):
    pass


EVIDENCE_DIR = config.DATA_DIR / "evidence"
CHEMBL_DIR = config.DATA_DIR / "evidence_chembl"
REPORTS_DIR = config.REPO_ROOT / "reports"
GENES_PATH = config.NORMALIZED_DIR / "genes" / "genes.parquet"

IN_GENETIC = EVIDENCE_DIR / "gene_genetic.parquet"
IN_GENE_LOCUS = EVIDENCE_DIR / "gene_locus.parquet"
IN_REGROWTH = EVIDENCE_DIR / "gene_regrowth.parquet"
IN_REGROWTH_EVIDENCE = EVIDENCE_DIR / "regrowth_evidence.parquet"
IN_TRACTABILITY = EVIDENCE_DIR / "gene_tractability.parquet"
IN_PHARMACOLOGY = CHEMBL_DIR / "gene_pharmacology.parquet"

OUT_CANDIDATES = EVIDENCE_DIR / "candidates.parquet"
OUT_REPORT = EVIDENCE_DIR / "candidates_report.json"
OUT_MARKDOWN = REPORTS_DIR / "candidates.md"
OUT_PHARM_VIEW = CHEMBL_DIR / "candidates_pharmacology_view.parquet"

AXIS_GENETIC = "genetic"
AXIS_REGROWTH = "regrowth"
AXIS_TRACTABILITY = "tractability"
AXIS_PHARMACOLOGY = "pharmacology"
NOT_BUILT = "not built"

GENETIC_TIERS = ("G1", "G2", "G3", "G4")
REGROWTH_TIERS = ("R1", "R2", "R3", "R4")
#: Strict quadrant: the gene is ranked first by the model for at least one signal.
STRICT_GENETIC_TIERS = ("G1", "G2")

Q_BOTH = "genetics + regrowth"
Q_GENETICS = "genetics only"
Q_REGROWTH = "regrowth only"
Q_BELOW = "below strict thresholds"
QUADRANTS = (Q_BOTH, Q_GENETICS, Q_REGROWTH)
QUADRANTS_STRICT = (Q_BOTH, Q_GENETICS, Q_REGROWTH, Q_BELOW)

QUADRANT_THRESHOLDS = {
    "evidence_quadrant": {
        "genetics": "any genetic tier G1-G4 (G4 means only that the gene is within 250 kb "
        "of an association that has no gene score)",
        "regrowth": "at least one counted regrowth item of any tier, including a bare "
        "mouse phenotype database term",
    },
    "evidence_quadrant_strict": {
        "genetics": "genetic tier G1 or G2 (ranked first by L2G, at L2G >= 0.5, in at "
        "least one credible set)",
        "regrowth": "at least one counted item from the curated literature "
        "(regrowth_best_literature_tier is not null)",
        "otherwise": Q_BELOW,
    },
}

U_GENETIC = "genetic_evidence"
U_REGROWTH_ONLY = "regrowth_evidence_only"

FLAG_EXPLANATIONS = {
    "androgen_pathway": "on the hand-picked list of 20 androgen-pathway genes (a label, "
    "never a penalty)",
    "ar_block": "inside the chrX block around AR (62-70 Mb), where the data cannot "
    "separate neighbouring genes from AR",
    "chrom_x": "genetic evidence is on chrX: published top hits only, no statistical "
    "fine-mapping, effect sizes on a different scale; lower confidence",
    "wide_region": "its region's lead variants span more than 800 kb, so the top-scoring "
    "gene and the causal gene can differ",
    "near_tie": "in at least one region another gene's best L2G is within 0.1 of this gene's",
    "proximity_only": "genetic tier G4: the gene is only near an association; no model "
    "score backs it",
    "regrowth_mouse_database_only": "all counted regrowth evidence is mouse phenotype "
    "database terms; no curated experiment",
    "conflicting_regrowth_direction": "counted regrowth items disagree on whether more "
    "of this gene's activity helps or harms hair (often a difference of tissue or model)",
    "negative_regrowth_result": "a counted regrowth item reports no effect or a failure",
    "failed_clinical_trial": "a counted clinical-trial item for this target is labelled failed",
    "safety_events": "Open Targets records at least one safety event for the target "
    "(tracks how much a target was studied; absence is not a clean bill of health)",
    "tractability_not_assessed": "the gene is absent from Open Targets' tractability table",
}
FLAGS = tuple(FLAG_EXPLANATIONS)

#: (column prefix in the tractability table, plain name used in notes).
MODALITIES = (
    ("sm", "small molecule"),
    ("ab", "antibody"),
    ("protac", "degrader"),
    ("other_clinical", "other drug type"),
)
TRACT_TIERS = ("clinical_precedent", "direct_evidence", "indirect_or_predicted", "none")
TRACT_NOT_ASSESSED = "not_assessed"
TRACT_SHORT = {
    "clinical_precedent": "clinical",
    "direct_evidence": "direct",
    "indirect_or_predicted": "indirect",
    "none": "none",
    TRACT_NOT_ASSESSED: "n/a",
    None: NOT_BUILT,
}

REGROWTH_TIER_PLAIN = {
    "R1": "evidence in people (a clinical trial, a drug side effect or an inherited hair disorder)",
    "R2": "experiments on human hair follicles or follicle cells kept alive in a dish",
    "R3": "animal experiments",
    "R4": "measurements showing the gene is active in human scalp (nothing shows that "
    "changing it affects hair)",
}

GENETIC_REQUIRED = {
    "gene_id": pl.String,
    "genetic_tier": pl.String,
    "tier_region_id": pl.String,
    "n_regions": pl.UInt32,
    "n_credible_sets": pl.UInt32,
    "best_l2g": pl.Float64,
    "best_region_id": pl.String,
    "n_regions_where_top_gene": pl.UInt32,
    "best_confidence": pl.Int8,
    "n_studies": pl.UInt32,
    "n_publications": pl.UInt32,
    "max_neglog10_p": pl.Float64,
    "has_burden_evidence": pl.Boolean,
    "on_chrom_x": pl.Boolean,
    "in_wide_region": pl.Boolean,
    "in_manual_block": pl.Boolean,
    "has_near_tie": pl.Boolean,
    "evidence_types": pl.List(pl.String),
    "is_androgen_pathway": pl.Boolean,
}
GENE_LOCUS_REQUIRED = {
    "gene_id": pl.String,
    "region_id": pl.String,
    "top_competitor_gene_id": pl.String,
    "top_competitor_symbol": pl.String,
    "top_competitor_l2g": pl.Float64,
}
REGROWTH_REQUIRED = {
    "gene_id": pl.String,
    "n_r1": pl.Int32,
    "n_r2": pl.Int32,
    "n_r3": pl.Int32,
    "n_r4": pl.Int32,
    "n_r3_literature": pl.Int32,
    "n_r3_mouse_terms": pl.Int32,
    "n_counted": pl.Int32,
    "n_not_counted": pl.Int32,
    "best_tier": pl.String,
    "best_literature_tier": pl.String,
    "has_aga_context": pl.Boolean,
    "is_androgen_pathway_any": pl.Boolean,
    "directions": pl.List(pl.String),
    "n_activity_helps_hair": pl.Int32,
    "n_activity_harms_hair": pl.Int32,
    "has_conflicting_direction": pl.Boolean,
    "has_negative_result": pl.Boolean,
    "n_sources": pl.Int32,
    "n_literature_sources": pl.Int32,
    "regrowth_summary": pl.String,
}
REGROWTH_EVIDENCE_REQUIRED = {
    "gene_id": pl.String,
    "evidence_kind": pl.String,
    "counted": pl.Boolean,
}
TRACTABILITY_REQUIRED = {
    "gene_id": pl.String,
    "in_tractability_table": pl.Boolean,
    "sm_category": pl.String,
    "sm_tier": pl.String,
    "ab_category": pl.String,
    "ab_tier": pl.String,
    "protac_category": pl.String,
    "protac_tier": pl.String,
    "other_clinical_category": pl.String,
    "other_clinical_tier": pl.String,
    "rna_category": pl.String,
    "is_membrane": pl.Boolean,
    "is_secreted": pl.Boolean,
    "has_safety_event": pl.Boolean,
    "safety_event_count": pl.Int32,
    "genetic_constraint": pl.Float64,
}

_STR_LIST = pl.List(pl.String)
CANDIDATE_SCHEMA = {
    # identity and orderings
    "gene_id": pl.String,
    "symbol": pl.String,
    "biotype": pl.String,
    "chrom": pl.String,
    "universe_source": pl.String,
    "evidence_quadrant": pl.String,
    "evidence_quadrant_strict": pl.String,
    "rank_genetic": pl.UInt32,
    "rank_genetic_non_androgen": pl.UInt32,
    "is_androgen_pathway": pl.Boolean,
    "androgen_pathway_role": pl.String,
    "on_chrom_x": pl.Boolean,
    "in_wide_region": pl.Boolean,
    "in_ar_block": pl.Boolean,
    "flags": _STR_LIST,
    "plain_language_note": pl.String,
    "axes_not_built": _STR_LIST,
    # genetic axis
    "has_genetic_evidence": pl.Boolean,
    "genetic_tier": pl.String,
    "best_l2g": pl.Float64,
    "n_regions": pl.UInt32,
    "n_credible_sets": pl.UInt32,
    "n_regions_where_top_gene": pl.UInt32,
    "best_confidence": pl.Int8,
    "n_studies": pl.UInt32,
    "n_publications": pl.UInt32,
    "max_neglog10_p": pl.Float64,
    "tier_region_id": pl.String,
    "best_region_id": pl.String,
    "has_near_tie": pl.Boolean,
    "top_competitor_gene_id": pl.String,
    "top_competitor_symbol": pl.String,
    "top_competitor_l2g": pl.Float64,
    "genetic_evidence_types": _STR_LIST,
    "has_burden_evidence": pl.Boolean,
    # regrowth axis
    "has_regrowth_evidence": pl.Boolean,
    "regrowth_best_tier": pl.String,
    "regrowth_best_literature_tier": pl.String,
    "regrowth_n_r1": pl.Int32,
    "regrowth_n_r2": pl.Int32,
    "regrowth_n_r3": pl.Int32,
    "regrowth_n_r4": pl.Int32,
    "regrowth_n_r3_literature": pl.Int32,
    "regrowth_n_r3_mouse_terms": pl.Int32,
    "regrowth_n_counted": pl.Int32,
    "regrowth_n_not_counted": pl.Int32,
    "regrowth_n_sources": pl.Int32,
    "regrowth_n_literature_sources": pl.Int32,
    "regrowth_has_aga_context": pl.Boolean,
    "regrowth_directions": _STR_LIST,
    "regrowth_n_activity_helps_hair": pl.Int32,
    "regrowth_n_activity_harms_hair": pl.Int32,
    "regrowth_has_conflicting_direction": pl.Boolean,
    "regrowth_has_negative_result": pl.Boolean,
    "regrowth_n_failed_clinical_trials": pl.Int32,
    "regrowth_curator_androgen_flag": pl.Boolean,
    "regrowth_summary": pl.String,
    # tractability, one group per modality
    "in_tractability_table": pl.Boolean,
    "sm_category": pl.String,
    "sm_tier": pl.String,
    "ab_category": pl.String,
    "ab_tier": pl.String,
    "protac_category": pl.String,
    "protac_tier": pl.String,
    "other_clinical_category": pl.String,
    "other_clinical_tier": pl.String,
    "rna_category": pl.String,
    "is_membrane": pl.Boolean,
    "is_secreted": pl.Boolean,
    "has_safety_event": pl.Boolean,
    "safety_event_count": pl.Int32,
    "genetic_constraint": pl.Float64,
    "open_targets_release": pl.String,
}

GENETIC_COLUMNS = tuple(
    c
    for c in CANDIDATE_SCHEMA
    if c
    in {
        "genetic_tier",
        "best_l2g",
        "n_regions",
        "n_credible_sets",
        "n_regions_where_top_gene",
        "best_confidence",
        "n_studies",
        "n_publications",
        "max_neglog10_p",
        "tier_region_id",
        "best_region_id",
        "has_near_tie",
        "top_competitor_gene_id",
        "top_competitor_symbol",
        "top_competitor_l2g",
        "genetic_evidence_types",
        "has_burden_evidence",
        "rank_genetic",
        "rank_genetic_non_androgen",
    }
)
REGROWTH_COLUMNS = tuple(c for c in CANDIDATE_SCHEMA if c.startswith("regrowth_"))

# Licence separation. Any column name used by the share-alike pharmacology layer, other
# than the join key and the display symbol, must never appear in candidates.parquet. The
# name fragments catch a pharmacology column added later under a new name.
PHARMACOLOGY_SHARED_KEYS = frozenset({"gene_id", "symbol"})
PHARMACOLOGY_COLUMNS = (
    frozenset(_pharm.GENE_PHARMACOLOGY_SCHEMA) | frozenset(_pharm.GENE_DRUG_SCHEMA)
) - PHARMACOLOGY_SHARED_KEYS
PHARMACOLOGY_NAME_FRAGMENTS = ("drug", "chembl", "probe", "indication", "mechanism", "max_stage")


def assert_no_pharmacology_columns(columns: list[str] | tuple[str, ...]) -> None:
    """Fail if a column from the share-alike pharmacology layer is in the CC0 table.

    Checks exact names from the pharmacology schemas and a short list of name fragments.
    This guards column NAMES; it cannot detect pharmacology data copied in under an
    unrelated name, so the build also never reads the pharmacology tables when it
    assembles the candidate table.
    """
    exact = sorted(set(columns) & PHARMACOLOGY_COLUMNS)
    fragment = sorted(
        c for c in columns if any(f in c.lower() for f in PHARMACOLOGY_NAME_FRAGMENTS)
    )
    if exact or fragment:
        raise CandidateError(
            "licence separation violated: pharmacology columns in the candidate table: "
            f"exact names {exact}, pharmacology-looking names {fragment}. Pharmacology "
            "stays in data/evidence_chembl and is joined at display time only."
        )


# --------------------------------------------------------------------------------------
# Validation
# --------------------------------------------------------------------------------------


def _validate(
    df: pl.DataFrame, required: dict, name: str, genes: pl.DataFrame, *, unique: bool = True
) -> None:
    missing = sorted(set(required) - set(df.columns))
    if missing:
        raise CandidateError(f"{name}: missing columns {missing}")
    wrong = {c: str(df.schema[c]) for c, t in required.items() if df.schema[c] != t}
    if wrong:
        raise CandidateError(f"{name}: unexpected column types {wrong}")
    assert_known_gene_ids(df["gene_id"], genes, context=name)
    if unique and df["gene_id"].n_unique() != df.height:
        raise CandidateError(f"{name}: gene_id is not unique")


def _validate_genetic(genetic: pl.DataFrame) -> None:
    unknown = set(genetic["genetic_tier"].to_list()) - set(GENETIC_TIERS)
    if unknown:
        raise CandidateError(f"gene_genetic: unknown genetic tiers {sorted(map(str, unknown))}")
    scored = genetic.filter(pl.col("genetic_tier") != "G4")
    if scored["best_l2g"].null_count():
        raise CandidateError("gene_genetic: a G1-G3 gene has no L2G score")
    if genetic.filter(pl.col("n_regions") < 1).height:
        raise CandidateError("gene_genetic: a gene with zero regions")
    for col in ("on_chrom_x", "in_wide_region", "in_manual_block", "has_near_tie"):
        if genetic[col].null_count():
            raise CandidateError(f"gene_genetic: null in {col}")


def _validate_regrowth(regrowth: pl.DataFrame) -> None:
    unknown = set(regrowth["best_tier"].drop_nulls().to_list()) - set(REGROWTH_TIERS)
    unknown |= set(regrowth["best_literature_tier"].drop_nulls().to_list()) - set(REGROWTH_TIERS)
    if unknown:
        raise CandidateError(f"gene_regrowth: unknown regrowth tiers {sorted(unknown)}")
    bad = regrowth.filter((pl.col("n_counted") > 0) != pl.col("best_tier").is_not_null())
    if bad.height:
        raise CandidateError(
            f"gene_regrowth: {bad.height} genes where n_counted > 0 disagrees with best_tier"
        )
    bad = regrowth.filter(pl.col("best_literature_tier").is_not_null() & (pl.col("n_counted") == 0))
    if bad.height:
        raise CandidateError("gene_regrowth: a literature tier with nothing counted")


def _validate_tractability(tract: pl.DataFrame) -> None:
    allowed = set(TRACT_TIERS) | {TRACT_NOT_ASSESSED}
    for prefix, _ in MODALITIES:
        unknown = set(tract[f"{prefix}_tier"].to_list()) - allowed
        if unknown:
            raise CandidateError(
                f"gene_tractability: unknown {prefix}_tier {sorted(map(str, unknown))}"
            )


# --------------------------------------------------------------------------------------
# Rules: quadrants, orderings, flags
# --------------------------------------------------------------------------------------


def quadrant(has_genetic: bool, has_regrowth: bool) -> str:
    """Inclusive quadrant. A gene with neither cannot be in the universe, so this fails."""
    if has_genetic and has_regrowth:
        return Q_BOTH
    if has_genetic:
        return Q_GENETICS
    if has_regrowth:
        return Q_REGROWTH
    raise CandidateError("a gene with neither genetic nor counted regrowth evidence")


def quadrant_strict(genetic_tier: str | None, best_literature_tier: str | None) -> str:
    """Strict quadrant: genetics needs G1 or G2, regrowth needs curated literature."""
    g = genetic_tier in STRICT_GENETIC_TIERS
    r = best_literature_tier is not None
    if g and r:
        return Q_BOTH
    if g:
        return Q_GENETICS
    if r:
        return Q_REGROWTH
    return Q_BELOW


def genetic_sort_key(row: dict) -> tuple:
    """Tier, then best L2G (high first, missing last), then number of regions (high first)."""
    l2g = row["best_l2g"]
    return (
        GENETIC_TIERS.index(row["genetic_tier"]),
        1 if l2g is None else 0,
        0.0 if l2g is None else -l2g,
        -row["n_regions"],
    )


def assign_ranks(rows: list[dict], *, column: str, include) -> None:
    """Competition ranking (1, 2, 2, 4) on :func:`genetic_sort_key`, written in place.

    Genes that tie on tier, L2G and region count share a rank, so alphabetical order is
    never mistaken for evidence. Rows for which ``include`` is false get null.
    """
    eligible = sorted((r for r in rows if include(r)), key=genetic_sort_key)
    previous, rank = None, 0
    for position, row in enumerate(eligible, start=1):
        key = genetic_sort_key(row)
        if key != previous:
            rank, previous = position, key
        row[column] = rank
    for row in rows:
        if not include(row):
            row[column] = None


def flags_for(row: dict) -> list[str]:
    """Warning flags, in the fixed order of :data:`FLAGS`."""
    has_g = row["has_genetic_evidence"]
    on = {
        "androgen_pathway": row["is_androgen_pathway"],
        "ar_block": has_g and row["in_ar_block"],
        "chrom_x": has_g and row["on_chrom_x"],
        "wide_region": has_g and row["in_wide_region"],
        "near_tie": has_g and row["has_near_tie"],
        "proximity_only": row["genetic_tier"] == "G4",
        "regrowth_mouse_database_only": bool(row["has_regrowth_evidence"])
        and row["regrowth_best_literature_tier"] is None,
        "conflicting_regrowth_direction": row["regrowth_has_conflicting_direction"],
        "negative_regrowth_result": row["regrowth_has_negative_result"],
        "failed_clinical_trial": (row["regrowth_n_failed_clinical_trials"] or 0) > 0,
        "safety_events": row["has_safety_event"],
        "tractability_not_assessed": row["in_tractability_table"] is False,
    }
    return [f for f in FLAGS if on[f]]


# --------------------------------------------------------------------------------------
# Plain-language note (templates only)
# --------------------------------------------------------------------------------------


def _n(count: int, singular: str, plural: str | None = None) -> str:
    return f"{count} {singular if count == 1 else (plural or singular + 's')}"


def _join(items: list[str]) -> str:
    if len(items) <= 1:
        return "".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def genetic_sentence(row: dict, not_built: tuple[str, ...] = ()) -> str:
    """What the genetic evidence is and how strong, in words."""
    if AXIS_GENETIC in not_built:
        return "Genetics: this part of the analysis has not been built, so nothing can be said."
    s, tier = row["symbol"], row["genetic_tier"]
    if tier is None:
        return (
            f"Genetics: none. {s} is not near any DNA signal linked to baldness in this "
            "data; it is listed only because of the hair-biology evidence below."
        )
    regions = _n(row["n_regions"], "region of the genome", "regions of the genome")
    if tier == "G4":
        return (
            f"Genetics: weakest tier (G4). {s} simply lies within 250,000 DNA letters of a "
            f"signal linked to baldness ({regions}) and no prediction model backs it; most "
            "genes listed for this reason are bystanders."
        )
    score = f"{row['best_l2g']:.2f} on a 0 to 1 scale"
    if tier == "G1":
        return (
            f"Genetics: strongest tier (G1). A prediction model (Open Targets L2G) ranks {s} "
            "as the gene most likely responsible for a DNA signal linked to baldness "
            f"(score {score}), the signal was statistically narrowed down (fine-mapped), "
            f"and the gene is scored in data from {_n(row['n_publications'], 'publication')}"
            f" (largely the same men, so not independent confirmation); it appears in "
            f"{regions}."
        )
    if tier == "G2":
        return (
            f"Genetics: second tier (G2). A prediction model (Open Targets L2G) ranks {s} "
            "as the most likely responsible gene for at least one DNA signal linked to "
            f"baldness (score {score}), but without the stricter backing the top tier "
            f"requires; it appears in {regions}."
        )
    other = ""
    if row["top_competitor_symbol"] is not None and row["top_competitor_l2g"] is not None:
        other = (
            f"; the best-scoring other gene there is {row['top_competitor_symbol']} "
            f"({row['top_competitor_l2g']:.2f})"
        )
    return (
        f"Genetics: third tier (G3). {s} sits in {regions} linked to baldness and a "
        f"prediction model (Open Targets L2G) gives it a best score of {score}, but never "
        f"ranks it as the most likely responsible gene with a score of 0.5 or more{other}."
    )


def regrowth_sentence(row: dict, not_built: tuple[str, ...] = ()) -> str:
    """What regrowth evidence exists and of what kind, in words."""
    if AXIS_REGROWTH in not_built:
        return "Regrowth: this part of the analysis has not been built, so nothing can be said."
    if not row["has_regrowth_evidence"]:
        extra = ""
        if row["regrowth_n_not_counted"]:
            extra = (
                f" ({_n(row['regrowth_n_not_counted'], 'item')} on file not counted: "
                "unverifiable, or about coat colour and similar)"
            )
        return (
            "Regrowth: NO counted evidence that changing this gene's activity changes hair "
            f"growth{extra}, which almost always means nobody has tested it in hair, not "
            "that it was tested and failed."
        )
    lit = row["regrowth_best_literature_tier"]
    if lit is None:
        return (
            "Regrowth: only a mouse database entry ("
            f"{_n(row['regrowth_n_r3_mouse_terms'], 'hair-related trait')} recorded in mice "
            "with the gene altered); no experiment has been curated from the literature, and "
            "mouse coat hair often does not predict human scalp hair."
        )
    text = (
        f"Regrowth: the strongest kind is {lit}, {REGROWTH_TIER_PLAIN[lit]}; "
        f"{_n(row['regrowth_n_counted'] - row['regrowth_n_r3_mouse_terms'], 'curated finding')}"
        f" from {_n(row['regrowth_n_literature_sources'], 'source')}"
    )
    if row["regrowth_n_r3_mouse_terms"]:
        text += f" (plus {_n(row['regrowth_n_r3_mouse_terms'], 'mouse database term')})"
    text += (
        ", at least one about pattern baldness itself"
        if row["regrowth_has_aga_context"]
        else ", none about pattern baldness itself"
    )
    warnings = []
    failed = row["regrowth_n_failed_clinical_trials"] or 0
    if failed:
        warnings.append(f"{_n(failed, 'clinical trial')} recorded as failed")
    elif row["regrowth_has_negative_result"]:
        warnings.append("a no-effect result")
    if row["regrowth_has_conflicting_direction"]:
        warnings.append(
            "items that disagree on whether more of this gene's activity helps or harms hair"
        )
    if warnings:
        text += "; this includes " + _join(warnings)
    return text + "."


def tractability_sentence(row: dict, not_built: tuple[str, ...] = ()) -> str:
    """How druggable by which modality, in words."""
    if AXIS_TRACTABILITY in not_built:
        return "Druggability: this part of the analysis has not been built."
    if row["in_tractability_table"] is False:
        return "Druggability: not assessed by Open Targets for any drug type."
    by_tier: dict[str, list[str]] = {t: [] for t in TRACT_TIERS}
    for prefix, name in MODALITIES:
        tier = row[f"{prefix}_tier"]
        if prefix == "other_clinical" and tier != "clinical_precedent":
            continue  # this modality only exists as "something else reached trials"
        by_tier[tier].append(name)
    if not (
        by_tier["clinical_precedent"]
        or by_tier["direct_evidence"]
        or by_tier["indirect_or_predicted"]
    ):
        return (
            "Druggability: Open Targets records no evidence that a small molecule (a "
            "conventional chemical drug), an antibody or a degrader could be made against it."
        )
    parts = []
    if by_tier["clinical_precedent"]:
        parts.append(
            f"{_join(by_tier['clinical_precedent'])}: a drug of this kind against it has "
            "reached human trials or approval for some disease (not necessarily hair, and "
            "not necessarily acting in the direction hair needs)"
        )
    if by_tier["direct_evidence"]:
        parts.append(f"{_join(by_tier['direct_evidence'])}: direct laboratory evidence")
    if by_tier["indirect_or_predicted"]:
        parts.append(f"{_join(by_tier['indirect_or_predicted'])}: only indirect or predicted hints")
    if by_tier["none"]:
        parts.append(f"{_join(by_tier['none'])}: nothing")
    return "Druggability by drug type: " + "; ".join(parts) + "."


def caveat_sentence(row: dict, not_built: tuple[str, ...] = ()) -> str:
    """The single most important caveat, chosen by a fixed priority order."""
    if row["is_androgen_pathway"]:
        return (
            "Main caveat: this gene belongs to the already-known androgen (male hormone) "
            "pathway, which this project deliberately tries to look beyond."
        )
    if not row["has_genetic_evidence"]:
        return (
            "Main caveat: with no genetic signal, this shows the gene matters for hair in "
            "some setting, not that it is a cause of pattern baldness."
        )
    if row["in_ar_block"]:
        return (
            "Main caveat: it lies in the stretch of the X chromosome around the androgen "
            "receptor gene (AR), where neighbouring genes are inherited together, so the "
            "data cannot tell this gene's signal apart from AR's."
        )
    if row["on_chrom_x"]:
        return (
            "Main caveat: it is on the X chromosome, where the available data are coarser "
            "(no statistical narrowing-down of the signal), so the gene assignment is less "
            "certain."
        )
    if row["genetic_tier"] != "G4" and row["has_near_tie"]:
        return (
            "Main caveat: another gene in the same region scores almost as high, so the "
            "model cannot really choose between them."
        )
    if row["in_wide_region"]:
        return (
            "Main caveat: its region is very wide (over 800,000 DNA letters) and may hold "
            "more than one responsible gene."
        )
    return (
        "Main caveat: every genetic dataset here comes from the same UK Biobank men, so "
        "nothing has been confirmed in an independent group, and the link from signal to "
        "gene is a model's prediction, not a measurement."
    )


def plain_language_note(row: dict, not_built: tuple[str, ...] = ()) -> str:
    """Four sentences built only from the row's own fields: genetics, regrowth,
    druggability, main caveat. Nothing is added that is not already in a column."""
    return " ".join(
        f(row, not_built)
        for f in (genetic_sentence, regrowth_sentence, tractability_sentence, caveat_sentence)
    )


# --------------------------------------------------------------------------------------
# Assembly
# --------------------------------------------------------------------------------------


def failed_trial_counts(regrowth_evidence: pl.DataFrame) -> dict[str, int]:
    """Counted evidence items per gene whose kind is a clinical trial labelled failed."""
    kind = pl.col("evidence_kind")
    failed = regrowth_evidence.filter(
        pl.col("counted") & kind.str.contains("clinical_trial") & kind.str.contains("failed")
    )
    return dict(failed.group_by("gene_id").len().iter_rows())


def build(
    genes: pl.DataFrame,
    *,
    genetic: pl.DataFrame | None,
    gene_locus: pl.DataFrame | None,
    regrowth: pl.DataFrame | None,
    regrowth_evidence: pl.DataFrame | None,
    tractability: pl.DataFrame | None,
    androgen: pl.DataFrame,
) -> tuple[pl.DataFrame, dict]:
    """Assemble the candidate table and its report from the upstream tables.

    Any of the three axes may be ``None`` ("not built"). ``androgen`` is the resolved
    androgen-pathway list (gene_id, androgen_pathway_role), used so that genes with no
    genetic evidence get the same label as genes with it.
    """
    if (genetic is None) != (gene_locus is None):
        raise CandidateError("gene_genetic and gene_locus must both be present or both absent")
    if (regrowth is None) != (regrowth_evidence is None):
        raise CandidateError(
            "gene_regrowth and regrowth_evidence must both be present or both absent"
        )
    if genetic is None and regrowth is None:
        raise CandidateError("neither genetic nor regrowth evidence exists: no universe to list")
    not_built = tuple(
        axis
        for axis, table in (
            (AXIS_GENETIC, genetic),
            (AXIS_REGROWTH, regrowth),
            (AXIS_TRACTABILITY, tractability),
        )
        if table is None
    )

    gene_info = {
        r["gene_id"]: r for r in genes.select("gene_id", "symbol", "biotype", "chrom").to_dicts()
    }
    assert_known_gene_ids(androgen["gene_id"], genes, context="androgen pathway list")
    androgen_role = dict(androgen.select("gene_id", "androgen_pathway_role").iter_rows())

    g_rows: dict[str, dict] = {}
    competitor: dict[tuple[str, str], dict] = {}
    if genetic is not None:
        _validate(genetic, GENETIC_REQUIRED, "gene_genetic", genes)
        _validate(gene_locus, GENE_LOCUS_REQUIRED, "gene_locus", genes, unique=False)
        _validate_genetic(genetic)
        if gene_locus.select("gene_id", "region_id").is_duplicated().any():
            raise CandidateError("gene_locus: duplicate (gene_id, region_id)")
        g_rows = {r["gene_id"]: r for r in genetic.to_dicts()}
        competitor = {(r["gene_id"], r["region_id"]): r for r in gene_locus.to_dicts()}
        mismatch = sorted(
            gid for gid, r in g_rows.items() if r["is_androgen_pathway"] != (gid in androgen_role)
        )
        if mismatch:
            raise CandidateError(
                "androgen-pathway label in gene_genetic disagrees with the androgen list "
                f"for {mismatch[:5]}"
            )

    r_rows: dict[str, dict] = {}
    failed: dict[str, int] = {}
    n_regrowth_nothing_counted = 0
    if regrowth is not None:
        _validate(regrowth, REGROWTH_REQUIRED, "gene_regrowth", genes)
        _validate(
            regrowth_evidence, REGROWTH_EVIDENCE_REQUIRED, "regrowth_evidence", genes, unique=False
        )
        _validate_regrowth(regrowth)
        r_rows = {r["gene_id"]: r for r in regrowth.to_dicts()}
        failed = failed_trial_counts(regrowth_evidence)
        orphan = sorted(set(failed) - set(r_rows))
        if orphan:
            raise CandidateError(
                f"failed-trial evidence for genes not in gene_regrowth: {orphan[:5]}"
            )
        n_regrowth_nothing_counted = sum(1 for r in r_rows.values() if r["n_counted"] == 0)

    t_rows: dict[str, dict] = {}
    if tractability is not None:
        _validate(tractability, TRACTABILITY_REQUIRED, "gene_tractability", genes)
        _validate_tractability(tractability)

    counted_regrowth = {gid for gid, r in r_rows.items() if r["n_counted"] > 0}
    regrowth_only = counted_regrowth - set(g_rows)
    universe = sorted(set(g_rows) | regrowth_only)
    if tractability is not None:
        wanted = tractability.filter(pl.col("gene_id").is_in(universe))
        t_rows = {r["gene_id"]: r for r in wanted.select(list(TRACTABILITY_REQUIRED)).to_dicts()}
        absent = sorted(set(universe) - set(t_rows))
        if absent:
            raise CandidateError(
                f"{len(absent)} candidate genes have no row in gene_tractability "
                f"(it should cover the whole gene index), e.g. {absent[:3]}"
            )

    rows = []
    for gid in universe:
        info, g, r, t = gene_info[gid], g_rows.get(gid), r_rows.get(gid), t_rows.get(gid)
        has_r = gid in counted_regrowth
        row: dict = {c: None for c in CANDIDATE_SCHEMA}
        row.update(
            gene_id=gid,
            symbol=info["symbol"],
            biotype=info["biotype"],
            chrom=info["chrom"],
            universe_source=U_GENETIC if g else U_REGROWTH_ONLY,
            is_androgen_pathway=gid in androgen_role,
            androgen_pathway_role=androgen_role.get(gid),
            on_chrom_x=info["chrom"] == "X",
            axes_not_built=list(not_built),
            has_genetic_evidence=g is not None,
            has_regrowth_evidence=has_r,
            open_targets_release=config.OPEN_TARGETS_RELEASE,
        )
        if g:
            if g["on_chrom_x"] != row["on_chrom_x"]:
                raise CandidateError(f"{gid}: on_chrom_x disagrees with the gene index")
            comp = competitor.get((gid, g["best_region_id"]))
            if comp is None:
                raise CandidateError(f"{gid}: no gene_locus row for its best region")
            row.update(
                {
                    c: g[c]
                    for c in (
                        "genetic_tier",
                        "best_l2g",
                        "n_regions",
                        "n_credible_sets",
                        "n_regions_where_top_gene",
                        "best_confidence",
                        "n_studies",
                        "n_publications",
                        "max_neglog10_p",
                        "tier_region_id",
                        "best_region_id",
                        "has_near_tie",
                        "has_burden_evidence",
                        "in_wide_region",
                    )
                },
                in_ar_block=g["in_manual_block"],
                genetic_evidence_types=g["evidence_types"],
                top_competitor_gene_id=comp["top_competitor_gene_id"],
                top_competitor_symbol=comp["top_competitor_symbol"],
                top_competitor_l2g=comp["top_competitor_l2g"],
            )
        if r:
            row.update(
                regrowth_best_tier=r["best_tier"],
                regrowth_best_literature_tier=r["best_literature_tier"],
                regrowth_n_r1=r["n_r1"],
                regrowth_n_r2=r["n_r2"],
                regrowth_n_r3=r["n_r3"],
                regrowth_n_r4=r["n_r4"],
                regrowth_n_r3_literature=r["n_r3_literature"],
                regrowth_n_r3_mouse_terms=r["n_r3_mouse_terms"],
                regrowth_n_counted=r["n_counted"],
                regrowth_n_not_counted=r["n_not_counted"],
                regrowth_n_sources=r["n_sources"],
                regrowth_n_literature_sources=r["n_literature_sources"],
                regrowth_has_aga_context=r["has_aga_context"],
                regrowth_directions=r["directions"],
                regrowth_n_activity_helps_hair=r["n_activity_helps_hair"],
                regrowth_n_activity_harms_hair=r["n_activity_harms_hair"],
                regrowth_has_conflicting_direction=r["has_conflicting_direction"],
                regrowth_has_negative_result=r["has_negative_result"],
                regrowth_n_failed_clinical_trials=failed.get(gid, 0),
                regrowth_curator_androgen_flag=r["is_androgen_pathway_any"],
                regrowth_summary=r["regrowth_summary"],
            )
        elif regrowth is not None:
            # The axis was built and holds nothing for this gene: zero, not unknown.
            row.update(regrowth_n_counted=0, regrowth_n_not_counted=0)
        if t:
            row.update({c: t[c] for c in TRACTABILITY_REQUIRED if c != "gene_id"})
        if regrowth is None:
            row["evidence_quadrant"] = f"regrowth axis {NOT_BUILT}"
            row["evidence_quadrant_strict"] = f"regrowth axis {NOT_BUILT}"
        elif genetic is None:
            row["evidence_quadrant"] = f"genetic axis {NOT_BUILT}"
            row["evidence_quadrant_strict"] = f"genetic axis {NOT_BUILT}"
        else:
            row["evidence_quadrant"] = quadrant(g is not None, has_r)
            row["evidence_quadrant_strict"] = quadrant_strict(
                row["genetic_tier"], row["regrowth_best_literature_tier"]
            )
        rows.append(row)

    assign_ranks(rows, column="rank_genetic", include=lambda r: r["has_genetic_evidence"])
    assign_ranks(
        rows,
        column="rank_genetic_non_androgen",
        include=lambda r: r["has_genetic_evidence"] and not r["is_androgen_pathway"],
    )
    for row in rows:
        row["flags"] = flags_for(row)
        row["plain_language_note"] = plain_language_note(row, not_built)

    # Row order: genetic genes by rank (ties by symbol), then regrowth-only genes by the
    # kind of their best curated evidence. The second part is a display order, not a rank.
    def order(row: dict) -> tuple:
        if row["has_genetic_evidence"]:
            return (0, row["rank_genetic"], 0, 0, row["symbol"], row["gene_id"])
        return (1, 0, *regrowth_display_key(row), row["symbol"], row["gene_id"])

    rows.sort(key=order)
    table = pl.DataFrame(rows, schema=CANDIDATE_SCHEMA, orient="row")

    assert_no_pharmacology_columns(table.columns)
    if table.height != len(g_rows) + len(regrowth_only):
        raise CandidateError("candidate row count is not genetic genes + regrowth-only genes")
    if table["gene_id"].n_unique() != table.height:
        raise CandidateError("duplicate gene in the candidate table")
    assert_known_gene_ids(table["gene_id"], genes, context="candidates")
    for col in ("symbol", "plain_language_note", "evidence_quadrant", "is_androgen_pathway"):
        if table[col].null_count():
            raise CandidateError(f"candidates: null in {col}")
    if genetic is not None and regrowth is not None:
        if set(table["evidence_quadrant"].to_list()) - set(QUADRANTS):
            raise CandidateError("candidates: unknown quadrant value")
        if table.filter(
            (pl.col("universe_source") == U_REGROWTH_ONLY)
            != (pl.col("evidence_quadrant") == Q_REGROWTH)
        ).height:
            raise CandidateError("universe_source and evidence_quadrant disagree")

    report = summarise(table, not_built)
    report["inputs"] = {
        "gene_genetic_rows": None if genetic is None else genetic.height,
        "gene_regrowth_rows": None if regrowth is None else regrowth.height,
        "gene_regrowth_rows_with_nothing_counted": n_regrowth_nothing_counted,
        "gene_regrowth_rows_with_nothing_counted_note": "genes with regrowth items on file "
        "but none counted are not added to the universe; if they have genetic evidence "
        "they are listed with has_regrowth_evidence = false",
        "regrowth_genes_left_out_of_universe": len(
            [gid for gid, r in r_rows.items() if r["n_counted"] == 0 and gid not in g_rows]
        ),
        "gene_tractability_rows": None if tractability is None else tractability.height,
    }
    return table, report


def regrowth_display_key(row: dict) -> tuple:
    """Display order for genes without a genetic rank: curated tier, pattern-baldness
    context first, then number of literature sources. Not a ranking of merit."""
    lit = row["regrowth_best_literature_tier"]
    return (
        REGROWTH_TIERS.index(lit) if lit else len(REGROWTH_TIERS),
        0 if row["regrowth_has_aga_context"] else 1,
        -(row["regrowth_n_literature_sources"] or 0),
    )


def is_notable_regrowth_only(row: dict) -> bool:
    """Rule for the report's "notable regrowth only" table: no genetic evidence, and
    either curated evidence in people (R1) or a counted item about pattern baldness."""
    return row["evidence_quadrant"] == Q_REGROWTH and (
        row["regrowth_best_literature_tier"] == "R1" or bool(row["regrowth_has_aga_context"])
    )


def _count(table: pl.DataFrame, col: str, order: tuple = ()) -> dict:
    counts = Counter("null" if v is None else v for v in table[col].to_list())
    keys = [k for k in order if k in counts] + sorted(k for k in counts if k not in order)
    return {k: counts[k] for k in keys}


def summarise(table: pl.DataFrame, not_built: tuple[str, ...]) -> dict:
    """Counts for the report. Cross-tabulations are counts of genes, never scores."""
    genetic = table.filter(pl.col("has_genetic_evidence"))
    cross = (
        genetic.with_columns(
            pl.col("regrowth_best_literature_tier").fill_null(
                pl.when(pl.col("has_regrowth_evidence"))
                .then(pl.lit("mouse database only"))
                .otherwise(pl.lit("none"))
            )
        )
        .group_by("genetic_tier", "regrowth_best_literature_tier")
        .len()
        .sort("genetic_tier", "regrowth_best_literature_tier")
    )
    flag_counts = Counter(f for flags in table["flags"].to_list() for f in flags)
    tract = {}
    if AXIS_TRACTABILITY not in not_built:
        tract = {
            f"{prefix}_tier": _count(table, f"{prefix}_tier", (*TRACT_TIERS, TRACT_NOT_ASSESSED))
            for prefix, _ in MODALITIES
        }
    return {
        "open_targets_release": config.OPEN_TARGETS_RELEASE,
        "axes_not_built": list(not_built),
        "n_candidates": table.height,
        "universe_source": _count(table, "universe_source", (U_GENETIC, U_REGROWTH_ONLY)),
        "genetic_tier": _count(genetic, "genetic_tier", GENETIC_TIERS),
        "evidence_quadrant": _count(table, "evidence_quadrant", QUADRANTS),
        "evidence_quadrant_strict": _count(table, "evidence_quadrant_strict", QUADRANTS_STRICT),
        "quadrant_thresholds": QUADRANT_THRESHOLDS,
        "genetic_tier_by_best_curated_regrowth_tier": [
            {"genetic_tier": g, "regrowth": r, "genes": n} for g, r, n in cross.iter_rows()
        ],
        "androgen_pathway_genes": table.filter(pl.col("is_androgen_pathway"))
        .select("symbol", "gene_id", "genetic_tier", "evidence_quadrant")
        .sort("symbol")
        .to_dicts(),
        "n_ranked": genetic.height,
        "n_ranked_non_androgen": int(table["rank_genetic_non_androgen"].is_not_null().sum()),
        "n_distinct_rank_values": genetic["rank_genetic"].n_unique(),
        "flag_counts": {f: flag_counts.get(f, 0) for f in FLAGS},
        "flag_explanations": FLAG_EXPLANATIONS,
        "tractability_tier_counts": tract,
        "n_notable_regrowth_only": sum(1 for r in table.to_dicts() if is_notable_regrowth_only(r)),
        "licence": "candidates.parquet is built only from CC0-marked tables in data/evidence; "
        "no pharmacology column is present (asserted)",
    }


def pharmacology_view(table: pl.DataFrame, pharmacology: pl.DataFrame) -> pl.DataFrame:
    """The pharmacology rows of the candidate genes, one row per candidate gene.

    Share-alike. Contains only the join key, the display symbol and pharmacology columns;
    no genetic or regrowth column is copied in. ``has_pharmacology_record`` is false, and
    the other columns null, where the layer records no drug and no chemical probe (which
    means "nothing recorded", not "undruggable").
    """
    if pharmacology["gene_id"].n_unique() != pharmacology.height:
        raise CandidateError("gene_pharmacology: gene_id is not unique")
    pharm = pharmacology.drop("symbol").with_columns(pl.lit(True).alias("has_pharmacology_record"))
    view = (
        table.select("gene_id", "symbol")
        .join(pharm, on="gene_id", how="left", validate="1:1")
        .with_columns(pl.col("has_pharmacology_record").fill_null(False))
    )
    if view.height != table.height:
        raise CandidateError("pharmacology view lost or duplicated candidate genes")
    return view.select(
        "gene_id",
        "symbol",
        "has_pharmacology_record",
        pl.exclude("gene_id", "symbol", "has_pharmacology_record"),
    )


# --------------------------------------------------------------------------------------
# Markdown report
# --------------------------------------------------------------------------------------


def _cell(value) -> str:
    if value is None:
        return "-"
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.2f}"
    if isinstance(value, list):
        return ", ".join(map(str, value)) if value else "-"
    return str(value).replace("|", "/")


def md_table(headers: list[str], rows: list[list]) -> str:
    lines = ["| " + " | ".join(headers) + " |", "|" + "---|" * len(headers)]
    lines += ["| " + " | ".join(_cell(v) for v in row) + " |" for row in rows]
    return "\n".join(lines)


def _regrowth_cell(row: dict) -> str:
    if not row["has_regrowth_evidence"]:
        return "none"
    lit = row["regrowth_best_literature_tier"]
    if lit is None:
        return f"mouse database only ({_n(row['regrowth_n_r3_mouse_terms'], 'term')})"
    aga = ", incl. pattern baldness" if row["regrowth_has_aga_context"] else ""
    return f"{lit} ({_n(row['regrowth_n_literature_sources'], 'curated source')}{aga})"


def _tract_cell(row: dict) -> str:
    return " / ".join(TRACT_SHORT[row[f"{p}_tier"]] for p, _ in MODALITIES[:3])


GENETIC_HEADERS = [
    "Rank",
    "Gene",
    "Tier",
    "Best L2G",
    "Regions",
    "Publications",
    "Chr",
    "Regrowth evidence",
    "Small molecule / antibody / degrader",
    "Flags",
]


def _genetic_table(rows: list[dict], rank_col: str) -> str:
    return md_table(
        GENETIC_HEADERS,
        [
            [
                r[rank_col],
                r["symbol"],
                r["genetic_tier"],
                r["best_l2g"],
                r["n_regions"],
                r["n_publications"],
                r["chrom"],
                _regrowth_cell(r),
                _tract_cell(r),
                r["flags"],
            ]
            for r in rows
        ],
    )


def render_markdown(table: pl.DataFrame, report: dict, *, pharmacology_built: bool) -> str:
    """The readable report. Contains no pharmacology (licence), only CC0-derived columns."""
    rows = table.to_dicts()
    not_built = tuple(report["axes_not_built"])
    genetic = [r for r in rows if r["has_genetic_evidence"]]
    out: list[str] = []
    add = out.append

    add("# Candidate genes for androgenetic alopecia (Milestone 1)")
    add("")
    add(
        "Generated by `aga.candidates.run()`. Open Targets release "
        f"{report['open_targets_release']}, Ensembl {config.ENSEMBL_RELEASE}, genome build "
        f"{config.CANONICAL_BUILD}. Full table: "
        "`data/evidence/candidates.parquet` (one row per gene, with Ensembl gene IDs and a "
        "plain-language note for every gene)."
    )
    add("")
    if not_built:
        add(
            f"**NOT BUILT: the {_join(list(not_built))} part of the analysis was missing when "
            "this report was generated. Everything below that depends on it is absent, not "
            "negative.**"
        )
        add("")
    add(
        "**Pharmacology is omitted from this file because of its licence.** Known drugs per "
        "gene come from a share-alike (CC BY-SA) layer kept apart from the rest. "
        + (
            "If you have that layer, join "
            "`data/evidence_chembl/candidates_pharmacology_view.parquet` to the candidate table "
            "on `gene_id` when displaying it."
            if pharmacology_built
            else f"That layer was {NOT_BUILT} when this report was generated."
        )
    )
    add("")
    add("## How to read this")
    add("")
    add(
        f"The list holds {report['n_candidates']:,} genes. Each gene has three separate kinds "
        "of evidence, shown side by side and never added up:"
    )
    add("")
    add(
        "- **Genetic tier (G1-G4)**: how confidently the data assign the gene to a DNA signal "
        "that tracks with baldness. G1: a prediction model (Open Targets L2G, a 0-1 score) "
        "ranks the gene first for a statistically narrowed-down signal, with support from "
        "two or more publications. G2: ranked first for at least one signal. G3: scored, "
        "never ranked first at 0.5 or above. G4: merely within 250 kb of a signal that has "
        "no score."
    )
    add(
        "- **Regrowth evidence (R1-R4)**: the kind of system in which someone showed the gene "
        "matters for hair. R1 people, R2 human follicles in a dish, R3 animals, R4 the gene "
        'is active in scalp. "Mouse database only" means no curated experiment, just hair '
        "terms recorded for a mutant mouse."
    )
    add(
        "- **Tractability**: per drug type, the strongest kind of support that a drug could "
        "be made. `clinical` = a drug of that type against the target reached human trials "
        "or approval for any disease; `direct` = direct laboratory evidence; `indirect` = "
        "indirect or predicted only; `none`; `n/a` = not assessed. RNA-based drugs are not "
        "assessed by Open Targets for any gene."
    )
    add("")
    add(
        "**Rank** is `rank_genetic`: genetic tier, then best L2G, then number of regions. It "
        "uses the genetic axis only. Genes that tie share a rank. **Quadrant** is a category: "
        "does the gene have genetic evidence, regrowth evidence, or both."
    )
    add("")
    add("Quadrant thresholds:")
    add("")
    for name, rules in QUADRANT_THRESHOLDS.items():
        add(f"- `{name}`: " + "; ".join(f"{k} = {v}" for k, v in rules.items()) + ".")
    add("")
    add("## How this can mislead")
    add("")
    for line in (
        "**No replication cohort.** Every genetic dataset here is the same UK Biobank men. "
        "Several publications agreeing is a consistency check on the same people, not "
        "independent confirmation.",
        "**L2G is a model prediction.** It was trained on other traits, leans on distance to "
        "the gene, and has no scalp tissue data. A score of 0.9 is not a 90% measured chance.",
        "**Tiers are conventions.** G1-G4 and R1-R4 are rules this project chose. Moving the "
        "L2G cut from 0.5 to 0.4 or 0.6 changes the G1 count by about a quarter.",
        "**The rank is not a ranking of drug targets.** It orders genes by confidence of gene "
        "assignment. It ignores effect size and direction and says nothing about whether a "
        "drug on the gene would help.",
        "**The inclusive quadrant is generous.** A G4 gene with one mouse coat term counts as "
        '"genetics + regrowth". The strict quadrant and the tier columns show the difference.',
        "**No regrowth evidence usually means nobody looked.** And counted evidence includes "
        "failed trials and no-effect results.",
        "**Tractability is not benefit.** It says nothing about hair, about direction "
        "(switching a gene on is usually much harder than switching it off), or about "
        "reaching the scalp.",
        "**The X-chromosome block around AR.** Genes flagged `ar_block` are inherited together "
        "with the androgen receptor gene; the data cannot separate them from it. They are "
        "not on the androgen-pathway list, so they appear in the non-androgen table below; "
        "read them as probable echoes of AR.",
        "**Regions can be wide.** In a `wide_region` the top-scoring gene and the truly "
        "responsible gene can differ. `near_tie` means another gene scores within 0.1.",
    ):
        add(f"- {line}")
    add("")
    add("Flags used in the tables:")
    add("")
    for flag, text in FLAG_EXPLANATIONS.items():
        add(f"- `{flag}` ({report['flag_counts'][flag]:,} genes): {text}.")
    add("")

    add("## Counts")
    add("")
    add(
        md_table(
            ["Came in through", "Genes"], [[k, v] for k, v in report["universe_source"].items()]
        )
    )
    add("")
    if AXIS_GENETIC in not_built:
        add(f"Genetic tiers: genetic axis {NOT_BUILT}.")
    else:
        add(
            md_table(["Genetic tier", "Genes"], [[k, v] for k, v in report["genetic_tier"].items()])
        )
    add("")
    add(
        md_table(
            ["Quadrant", "Genes (inclusive)", "Genes (strict)"],
            [
                [
                    q,
                    report["evidence_quadrant"].get(q, 0 if q != Q_BELOW else None),
                    report["evidence_quadrant_strict"].get(q, 0),
                ]
                for q in sorted(
                    set(report["evidence_quadrant"])
                    | set(report["evidence_quadrant_strict"])
                    | set(QUADRANTS_STRICT),
                    key=lambda q: QUADRANTS_STRICT.index(q) if q in QUADRANTS_STRICT else 99,
                )
            ],
        )
    )
    add("")
    if not not_built or (AXIS_GENETIC not in not_built and AXIS_REGROWTH not in not_built):
        add(
            "Genes by genetic tier and by the best kind of curated regrowth evidence (a count "
            "of genes, not a score):"
        )
        add("")
        cols = [*REGROWTH_TIERS, "mouse database only", "none"]
        cross = {
            (c["genetic_tier"], c["regrowth"]): c["genes"]
            for c in report["genetic_tier_by_best_curated_regrowth_tier"]
        }
        add(
            md_table(
                ["Genetic tier", *cols],
                [[g, *[cross.get((g, c), 0) for c in cols]] for g in GENETIC_TIERS],
            )
        )
        add("")

    if AXIS_GENETIC in not_built:
        add(f"## Top genes by genetic rank\n\nGenetic axis {NOT_BUILT}.\n")
    else:
        top = sorted(
            (r for r in genetic if not r["is_androgen_pathway"]),
            key=lambda r: (r["rank_genetic_non_androgen"], r["symbol"]),
        )[:40]
        add("## Top 40 by genetic rank, androgen-pathway genes excluded")
        add("")
        add(
            "Rank shown is `rank_genetic_non_androgen`. Excluding androgen-pathway genes is a "
            "filter, not a penalty; they are listed in the next section."
        )
        add("")
        add(_genetic_table(top, "rank_genetic_non_androgen"))
        add("")
        add("Plain-language notes for the first 10 of these:")
        add("")
        for r in top[:10]:
            add(f"- **{r['symbol']}**: {r['plain_language_note']}")
        add("")

    andro = sorted(
        (r for r in rows if r["is_androgen_pathway"]),
        key=lambda r: (r["rank_genetic"] is None, r["rank_genetic"] or 0, r["symbol"]),
    )
    add("## Androgen-pathway genes")
    add("")
    add(
        "The hand-picked list of 20 androgen-pathway genes (receptor, 5-alpha-reductases, "
        "androgen synthesis, metabolism and transport, closest AR co-regulators). Only those "
        f"in the candidate universe are shown ({len(andro)}). Rank shown is `rank_genetic` "
        "among all genes; `-` means no genetic evidence."
    )
    add("")
    add(
        md_table(
            ["Gene", "Role", "Quadrant", *GENETIC_HEADERS[:1], *GENETIC_HEADERS[2:]],
            [
                [
                    r["symbol"],
                    r["androgen_pathway_role"],
                    r["evidence_quadrant"],
                    r["rank_genetic"],
                    r["genetic_tier"],
                    r["best_l2g"],
                    r["n_regions"],
                    r["n_publications"],
                    r["chrom"],
                    _regrowth_cell(r),
                    _tract_cell(r),
                    r["flags"],
                ]
                for r in andro
            ],
        )
    )
    add("")
    for r in andro:
        if r["has_genetic_evidence"]:
            add(f"- **{r['symbol']}**: {r['plain_language_note']}")
    add("")

    if AXIS_GENETIC in not_built or AXIS_REGROWTH in not_built:
        add(
            f"## Genetics + regrowth\n\nNot available: {_join(list(not_built))} axis {NOT_BUILT}.\n"
        )
    else:
        both = sorted(
            (r for r in rows if r["evidence_quadrant"] == Q_BOTH),
            key=lambda r: (r["rank_genetic"], r["symbol"]),
        )
        add(f'## The "genetics + regrowth" quadrant in full ({len(both)} genes)')
        add("")
        add(
            "Inclusive thresholds, so this includes genes whose only regrowth evidence is a "
            "mouse database entry and genes that are only near a signal. The Strict column "
            "gives the same gene's quadrant under the strict thresholds. Ordered by "
            "`rank_genetic`; the two kinds of evidence are shown side by side, not combined."
        )
        add("")
        add(
            md_table(
                [
                    "Rank",
                    "Gene",
                    "Tier",
                    "Best L2G",
                    "Regrowth evidence",
                    "Regrowth items R1/R2/R3/R4",
                    "Strict quadrant",
                    "Small molecule / antibody / degrader",
                    "Flags",
                ],
                [
                    [
                        r["rank_genetic"],
                        r["symbol"],
                        r["genetic_tier"],
                        r["best_l2g"],
                        _regrowth_cell(r),
                        f"{r['regrowth_n_r1']}/{r['regrowth_n_r2']}/{r['regrowth_n_r3']}/{r['regrowth_n_r4']}",
                        r["evidence_quadrant_strict"],
                        _tract_cell(r),
                        r["flags"],
                    ]
                    for r in both
                ],
            )
        )
        add("")
        strict_both = [r for r in both if r["evidence_quadrant_strict"] == Q_BOTH]
        add(
            f"Notes for the {len(strict_both)} genes that are also in this quadrant under the "
            "strict thresholds:"
        )
        add("")
        for r in strict_both:
            add(f"- **{r['symbol']}**: {r['plain_language_note']}")
        add("")

        notable = sorted(
            (r for r in rows if is_notable_regrowth_only(r)),
            key=lambda r: (*regrowth_display_key(r), r["symbol"]),
        )
        n_only = report["evidence_quadrant"].get(Q_REGROWTH, 0)
        add(f'## Notable "regrowth only" genes ({len(notable)} of {n_only})')
        add("")
        add(
            "Genes with hair-biology evidence and no genetic signal in this data. Shown here: "
            "those with curated evidence in people (R1) or at least one counted item about "
            "pattern baldness itself. The order (kind of evidence, pattern-baldness context "
            "first, number of sources) is for reading, not a ranking. Absence of a genetic "
            "signal does not make a gene a bad target: a drug can work on a gene whose DNA "
            "does not vary between people. It does mean the genetics give no support."
        )
        add("")
        add(
            md_table(
                [
                    "Gene",
                    "Regrowth evidence",
                    "Items R1/R2/R3/R4",
                    "Androgen pathway",
                    "Small molecule / antibody / degrader",
                    "Flags",
                ],
                [
                    [
                        r["symbol"],
                        _regrowth_cell(r),
                        f"{r['regrowth_n_r1']}/{r['regrowth_n_r2']}/{r['regrowth_n_r3']}/{r['regrowth_n_r4']}",
                        r["is_androgen_pathway"],
                        _tract_cell(r),
                        r["flags"],
                    ]
                    for r in notable
                ],
            )
        )
        add("")
    return "\n".join(out).rstrip() + "\n"


# --------------------------------------------------------------------------------------
# Entry point
# --------------------------------------------------------------------------------------


def _read_optional(path: Path, log) -> pl.DataFrame | None:
    if path.exists():
        return pl.read_parquet(path)
    log(f"WARNING: {path} is missing; that axis is reported as '{NOT_BUILT}'")
    return None


def run(log=print) -> dict:
    """Rebuild the candidate table, its report, the markdown report and the
    pharmacology view from the tables already in ``data/evidence``."""
    genes = pl.read_parquet(GENES_PATH)
    genetic = _read_optional(IN_GENETIC, log)
    gene_locus = _read_optional(IN_GENE_LOCUS, log)
    if genetic is None or gene_locus is None:
        genetic = gene_locus = None
    regrowth = _read_optional(IN_REGROWTH, log)
    regrowth_evidence = _read_optional(IN_REGROWTH_EVIDENCE, log)
    if regrowth is None or regrowth_evidence is None:
        regrowth = regrowth_evidence = None
    tractability = _read_optional(IN_TRACTABILITY, log)
    androgen = androgen_pathway_table(genes)

    table, report = build(
        genes,
        genetic=genetic,
        gene_locus=gene_locus,
        regrowth=regrowth,
        regrowth_evidence=regrowth_evidence,
        tractability=tractability,
        androgen=androgen,
    )

    # The pharmacology layer is opened only now, after the CC0 table is final.
    pharmacology = _read_optional(IN_PHARMACOLOGY, log)
    view = None
    if pharmacology is None:
        report["pharmacology_view"] = {"status": NOT_BUILT}
    else:
        assert_known_gene_ids(pharmacology["gene_id"], genes, context="gene_pharmacology")
        view = pharmacology_view(table, pharmacology)
        report["pharmacology_view"] = {
            "status": "built",
            "path": str(OUT_PHARM_VIEW.relative_to(config.REPO_ROOT)),
            "rows": view.height,
            "licence": "share-alike layer (treated as CC BY-SA 3.0); join on gene_id at "
            "display time only",
        }
    report["outputs"] = {
        "candidates": str(OUT_CANDIDATES.relative_to(config.REPO_ROOT)),
        "report": str(OUT_REPORT.relative_to(config.REPO_ROOT)),
        "markdown": str(OUT_MARKDOWN.relative_to(config.REPO_ROOT)),
        "columns": list(table.columns),
    }
    markdown = render_markdown(table, report, pharmacology_built=view is not None)

    assert_no_pharmacology_columns(table.columns)
    EVIDENCE_DIR.mkdir(parents=True, exist_ok=True)
    REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    table.write_parquet(OUT_CANDIDATES, compression="zstd")
    OUT_REPORT.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    OUT_MARKDOWN.write_text(markdown)
    if view is not None:
        view.write_parquet(OUT_PHARM_VIEW, compression="zstd")
    assert_no_pharmacology_columns(pl.read_parquet_schema(OUT_CANDIDATES).keys())

    if report["axes_not_built"]:
        log(f"WARNING: axes not built: {report['axes_not_built']}")
    log(f"candidates {report['n_candidates']:,}: {report['universe_source']}")
    log(f"genetic tier {report['genetic_tier']}")
    log(f"quadrant (inclusive) {report['evidence_quadrant']}")
    log(f"quadrant (strict) {report['evidence_quadrant_strict']}")
    log(
        f"ranked {report['n_ranked']:,} ({report['n_distinct_rank_values']:,} distinct rank "
        f"values); ranked without androgen-pathway genes {report['n_ranked_non_androgen']:,}"
    )
    log(f"flags {report['flag_counts']}")
    log(f"pharmacology view: {report['pharmacology_view']}")
    log(f"wrote {OUT_CANDIDATES}, {OUT_REPORT}, {OUT_MARKDOWN}")
    return report
